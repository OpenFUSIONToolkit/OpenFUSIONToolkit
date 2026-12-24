#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! ThinCurr Resistive Wall Mode (RWM) model for a wall, plasma modes, and coils

@authors Claire Johnson, Chris Hansen
@date December 2026
@ingroup doxy_oft_python
'''
import os
import tempfile
import warnings
import numpy as np
import scipy.linalg
import scipy.sparse
import scipy.sparse.linalg
from .sensor import save_sensors


class WallKrylov:
    r'''! Reduced model of the wall for a set of source fluxes, valid for a wide range of frequencies and growth rates

    The basis is the block Krylov space of \f$ R^{-1} L \f$ for a set of real source vectors, orthonormal in the inner
    product defined by \f$ R \f$ (dissipated power), and is extended as needed to reach the requested accuracy. Known
    eigenvectors can be added for wall modes that do not couple to the sources. The inductance matrix is only used
    through products with vectors.
    '''

    def __init__(self, apply_L, R, R_solve, sources, modes=None, max_size=1000):
        r'''! Initialize basis from the source vectors

        @param apply_L Function returning the product of the inductance matrix with real vectors `(n,:)`
        @param R Resistance matrix (sparse) `(n,n)`
        @param R_solve Function returning the solution of the resistance matrix for real vectors `(n,:)`
        @param sources Real source vectors `(n,nsources)`
        @param modes Eigenvalues `(nmodes,)` and eigenvectors `(n,nmodes)` of \f$ R^{-1} L \f$ to include (optional)
        @param max_size Maximum size of the basis
        '''
        self._apply_L = apply_L
        self._R = R
        self._R_solve = R_solve
        n, nsources = sources.shape
        self._max_size = min(max_size, n)
        self._basis = np.empty((n, self._max_size), order='F')
        # Projection of R^-1 L on the basis, for vectors it has been applied to
        self._proj = np.zeros((self._max_size, self._max_size))
        # Number of basis vectors, and number that R^-1 L has been applied to
        self._size = 0
        self._applied = 0
        if modes is not None:
            for value, vec in zip(modes[0], modes[1].T):
                self._add_vector(vec)
                self._proj[self._size-1,self._size-1] = value
            self._applied = self._size
        coeffs = [self._add_vector(vec) for vec in R_solve(sources).T]
        # Representation of R^-1*sources in the basis
        self._sources = np.zeros((self._size, nsources))
        for i, coeff in enumerate(coeffs):
            self._sources[:coeff.shape[0],i] = coeff
        # Apply to all of the sources, so that they are included in any reduced model
        self.extend(self._size)

    @property
    def size(self):
        '''! Current number of basis vectors that can be used in a reduced model'''
        return self._applied

    @property
    def min_size(self):
        '''! Smallest number of basis vectors that includes the sources'''
        return self._sources.shape[0]

    @property
    def complete(self):
        '''! Is the basis unable to grow, because it contains the exact solution for any frequency?'''
        return self._applied == self._size

    def _add_vector(self, vec):
        '''! Orthogonalize a vector to the basis, and add the remainder unless it is linearly dependent

        @param vec Vector to add `(n,)`
        @result Coefficients of the vector in the updated basis
        '''
        norm0 = np.sqrt(vec @ (self._R @ vec))
        basis = self._basis[:,:self._size]
        coeff = np.zeros((self._size,))
        for _ in range(2):  # Repeat to remove round off error
            delta = basis.T @ (self._R @ vec)
            vec = vec - basis @ delta
            coeff += delta
        norm = np.sqrt(vec @ (self._R @ vec))
        if norm <= 1.E-13*norm0 or self._size == vec.shape[0]:
            return coeff
        if self._size == self._max_size:
            raise RuntimeError('Wall solution did not converge with {0} basis vectors'.format(self._max_size))
        self._basis[:,self._size] = vec/norm
        self._size += 1
        return np.r_[coeff, norm]

    def extend(self, size):
        '''! Add blocks until at least `size` basis vectors can be used, or the basis is complete

        @param size Requested size, an exception is raised if this requires more than the maximum size
        '''
        while self._applied < size and not self.complete:
            block = slice(self._applied, self._size)
            new_vecs = self._R_solve(self._apply_L(self._basis[:,block]))
            for i, vec in zip(range(block.start, block.stop), new_vecs.T):
                coeff = self._add_vector(vec)
                self._proj[:coeff.shape[0],i] = coeff
            self._applied = block.stop

    def reduced(self, n):
        r'''! Get the reduced model for the first `n` basis vectors, from \ref min_size to \ref size

        In this basis the resistance matrix is the identity. The last matrix gives the part of \f$ R^{-1} L x \f$ outside
        of the reduced model, which sets the error.

        @param n Number of basis vectors
        @result Inductance matrix `(n,n)`
        @result Source vectors `(n,nsources)`
        @result Coupling to the remaining basis vectors `(:,n)`
        '''
        sources = np.zeros((n, self._sources.shape[1]))
        sources[:self._sources.shape[0],:] = self._sources
        proj = self._proj[:n,:n]
        return 0.5*(proj + proj.T), sources, self._proj[n:self._size,:n]

    def expand(self, coeffs):
        '''! Get full vectors from their coefficients in the basis

        @param coeffs Coefficients `(...,n,:)`
        @result Full vectors `(...,nw,:)`
        '''
        return self._basis[:,:coeffs.shape[-2]] @ coeffs

    def solve(self, omega, tol):
        r'''! Solve \f$ (R + i \omega L) x = b \f$ for every source vector at one or more frequencies

        The basis is extended until the relative error of each solution is below `tol`, measured in the norm defined by
        \f$ R \f$. The error is bounded by the residual, as \f$ L \f$ and \f$ R \f$ are symmetric and positive definite.

        @param omega Angular frequencies [rad/s] `(nfreq,)`
        @param tol Relative error tolerance
        @result Complex solutions `(nfreq,n,nsources)`
        '''
        omega = np.atleast_1d(omega)
        while True:
            L_red, sources, coupling = self.reduced(self.size)
            times, vecs = np.linalg.eigh(L_red)
            filters = 1.0/(1.0 + 1j*omega[:,None]*times[None,:])
            coeffs = vecs @ (filters[:,:,None]*(vecs.T @ sources)[None,:,:])
            error = np.abs(omega)[:,None]*np.linalg.norm(coupling @ coeffs, axis=1)
            if np.all(error <= tol*np.linalg.norm(coeffs, axis=1)):
                return self.expand(coeffs)
            self.extend(self.size+1)


class RWMmodel:
    r'''! Coupled wall and plasma mode model, driven by coils with prescribed currents

    The plasma is represented by one or more fixed current patterns (modes) on a surface inside the wall, with a
    response set by the Boozer stability (\f$ s \f$) and torque (\f$ \alpha \f$) parameters. The unknowns are the
    `nw` wall currents followed by the `nd` plasma mode amplitudes.

    @note Currents are in ThinCurr's internal units (\f$ \mu_0 I \f$), so a coil current of 1 corresponds to
    \f$ 1/\mu_0 \f$ A. Inductances, resistances, and sensor signals are scaled consistently.
    '''

    def __init__(self, tw_torus, tw_mode, mode_drive, tau_alfven, sensors=None):
        r'''! Calculate the inductance, resistance, and sensor matrices

        Both models must contain the same V-coils, in the same order, and no I-coils. Dense self-inductance matrices
        that were already computed (`compute_Lmat()`) are reused.

        @param tw_torus ThinCurr model of the wall and coils
        @param tw_mode ThinCurr model of the plasma surface and coils
        @param mode_drive Current pattern of each plasma mode on the elements of `tw_mode`, excluding coils `(nd,:)`
        @param tau_alfven Decay time of the slowest decaying plasma mode by itself, used to scale `Rd` [s]
        @param sensors List of sensors for `Msw`, `Msc`, and `Msp` (optional)
        '''
        if tw_torus.n_icoils > 0 or tw_mode.n_icoils > 0:
            raise ValueError('I-coils are not supported, define all coils as V-coils')
        if list(tw_torus.coils) != list(tw_mode.coils):
            raise ValueError('"tw_torus" and "tw_mode" must have the same coils in the same order')
        if tau_alfven <= 0.0:
            raise ValueError('"tau_alfven" must be positive')
        ## Number of wall elements
        self.nw = tw_torus.nelems - tw_torus.n_vcoils
        n_mode = tw_mode.nelems - tw_mode.n_vcoils
        mode_drive = np.atleast_2d(mode_drive)
        if mode_drive.shape[1] != n_mode:
            raise ValueError('"mode_drive" must have shape (nd,{0}), got {1}'.format(n_mode, mode_drive.shape))
        ## Number of plasma modes
        self.nd = mode_drive.shape[0]

        for tw_model in (tw_mode, tw_torus):
            if tw_model.Lmat is None:
                tw_model.compute_Mcoil()
                tw_model.compute_Lmat()
            tw_model.compute_Rmat()

        ## Wall-wall inductance matrix `(nw,nw)`
        self.Lw = tw_torus.Lmat[:self.nw,:self.nw]
        ## Wall-coil inductance matrix `(nw,n_vcoils)`
        self.Mwc = tw_torus.Lmat[:self.nw,self.nw:]
        ## Plasma-wall inductance matrix `(nd,nw)`
        self.Mdw = mode_drive @ tw_mode.cross_coupling(tw_torus)[:n_mode,:self.nw]
        ## Wall-plasma inductance matrix `(nw,nd)`
        self.Mwd = self.Mdw.T
        ## Plasma-plasma inductance matrix `(nd,nd)`
        self.Ld = mode_drive @ tw_mode.Lmat[:n_mode,:n_mode] @ mode_drive.T
        ## Plasma-coil inductance matrix `(nd,n_vcoils)`
        self.Mdc = mode_drive @ tw_mode.Lmat[:n_mode,n_mode:]

        ## Wall resistance matrix (sparse) `(nw,nw)`
        self.Rw = tw_torus.Rmat[:self.nw,:self.nw]
        ## Plasma resistance matrix, scaled to match `tau_alfven` `(nd,nd)`
        self.Rd = mode_drive @ (tw_mode.Rmat[:n_mode,:n_mode] @ mode_drive.T)
        # Decay rates of the plasma modes by themselves, in ascending order
        decay_rates = scipy.linalg.eigh(self.Rd, self.Ld, eigvals_only=True)
        self.Rd = self.Rd/(decay_rates[0]*tau_alfven)

        ## Sensor-wall coupling matrix `(nsensors,nw)`
        self.Msw = None
        ## Sensor-coil coupling matrix `(nsensors,n_vcoils)`
        self.Msc = None
        ## Sensor-plasma coupling matrix `(nsensors,nd)`
        self.Msp = None
        if sensors is not None:
            with tempfile.TemporaryDirectory() as tmp_dir:
                sensor_file = os.path.join(tmp_dir, 'floops.loc')
                save_sensors(sensors, sensor_file)
                Ms_mode, _, _ = tw_mode.compute_Msensor(sensor_file)
                Ms_torus, _, _ = tw_torus.compute_Msensor(sensor_file)
            self.Msp = (mode_drive @ Ms_mode[:n_mode,:]).T.copy()
            self.Msw = Ms_torus[:self.nw,:].T.copy()
            self.Msc = Ms_torus[self.nw:,:].T.copy()

        ## Boozer stability parameter, set by \ref compute_L_ef
        self.s = None
        ## Boozer torque parameter, set by \ref compute_L_ef
        self.a = None
        # Factorization of the wall resistance matrix and basis for wall solutions, created when first needed
        self._Rw_lu = None
        self._krylov = None
        self._krylov_coil_vec = None
        # Basis for eigenvalues, with the number of wall modes explicitly included and rate of the fastest decaying one
        self._eig_krylov = None
        self._eig_nmodes = 0
        self._eig_wall_rate = None

    @property
    def Lw_ef(self):
        '''! Effective wall-wall inductance for the current `s` and `a` (dense, computed on each access) `(nw,nw)`'''
        self._check_L_ef()
        return self.Lw + self.Mwd @ self._rho @ self.Mdw

    @staticmethod
    def _permeability(s, a):
        r'''! Plasma permeability \f$ p = -1/(s + i \alpha) \f$

        @param s Boozer stability parameter
        @param a Boozer torque parameter
        @result Complex permeability
        '''
        s, a = np.asarray(s), np.asarray(a)
        if np.any((s == 0.0) & (a == 0.0)):
            raise ValueError('The model is singular for s = a = 0')
        return -1.0/(s + 1j*a)

    def compute_L_ef(self, s, a):
        r'''! Compute effective inductance and sensor matrices, including the plasma response, for given Boozer parameters

        Sets `Lwd_ef`, `Ldw_ef`, `Ld_ef`, `Lwc_ef`, and `Ldc_ef` and, if the model has sensors, `Msw_ef`, `Msc_ef`, and
        `Msd_ef`. The parameters are used by \ref eigenvalues and \ref compute_fr until this is called again.

        @param s Boozer stability parameter
        @param a Boozer torque parameter
        '''
        # Reluctance matrix
        rho = (self._permeability(s, a) - 1.0)*np.linalg.inv(self.Ld)
        self.s = s
        self.a = a
        self._rho = rho

        self.Lwd_ef = self.Mwd + self.Mwd @ rho @ self.Ld
        self.Ldw_ef = self.Mdw + self.Ld @ rho @ self.Mdw
        self.Ld_ef = self.Ld + self.Ld @ rho @ self.Ld
        self.Lwc_ef = self.Mwc + self.Mwd @ rho @ self.Mdc
        self.Ldc_ef = self.Mdc + self.Ld @ rho @ self.Mdc

        if self.Msw is not None:
            self.Msw_ef = self.Msw + self.Msp @ rho @ self.Mdw
            self.Msc_ef = self.Msc + self.Msp @ rho @ self.Mdc
            self.Msd_ef = self.Msp + self.Msp @ rho @ self.Ld

    def _check_L_ef(self):
        '''! Check that stability parameters have been set'''
        if self.s is None:
            raise ValueError('Stability parameters not set, call `compute_L_ef()` first')

    def _build_eig_basis(self, nmodes):
        '''! Build basis for eigenvalue calculations

        @param nmodes Number of slowly decaying wall modes to include, as modes that do not couple to the plasma are
        otherwise missing
        '''
        Lw_op = scipy.sparse.linalg.LinearOperator((self.nw, self.nw), matvec=self._apply_Lw, dtype=float)
        Rw_inv = scipy.sparse.linalg.LinearOperator((self.nw, self.nw), matvec=self._solve_Rw, dtype=float)
        # Fixed start vector for reproducible results
        start = np.random.RandomState(0).uniform(-1.0, 1.0, self.nw)
        times, vecs = scipy.sparse.linalg.eigsh(Lw_op, nmodes, M=self.Rw, Minv=Rw_inv, which='LM', v0=start)
        self._eig_krylov = WallKrylov(self._apply_Lw, self.Rw, self._solve_Rw, self.Mwd, modes=(times, vecs),
                                      max_size=max(1000, 2*nmodes))
        self._eig_wall_rate = -1.0/times.min()

    def _reduced_eigs(self, s, a, k, size):
        r'''! Compute the leading eigenvalues in a reduced basis

        @param s Boozer stability parameter
        @param a Boozer torque parameter
        @param k Number of eigenvalues to compute
        @param size Number of basis vectors to use for the wall
        @result Eigenvalues, ordered by decreasing growth rate `(k,)`
        @result Eigenvectors, basis coefficients followed by plasma mode amplitudes `(size+nd,k)`
        @result Relative residual of each eigenvalue `(k,)`
        '''
        Lw_red, Mwd_red, coupling = self._eig_krylov.reduced(size)
        # Scale plasma modes so that the resistance matrix is the identity for all unknowns
        scale = np.linalg.inv(np.linalg.cholesky(self.Rd)).T
        Mwd_red = Mwd_red @ scale
        Ld_red = scale.T @ self.Ld @ scale
        plasma = np.r_[Mwd_red, Ld_red]
        mat = np.block([[Lw_red, Mwd_red], [Mwd_red.T, Ld_red]])
        mat = mat + (self._permeability(s, a) - 1.0)*(plasma @ np.linalg.solve(Ld_red, plasma.T))
        times, vecs = np.linalg.eig(mat)
        rates = -1.0/times
        order = np.argsort(-rates.real)[:k]
        rates, vecs = rates[order], vecs[:,order]
        resid = np.abs(rates)*np.linalg.norm(coupling @ vecs[:size,:], axis=0)/np.linalg.norm(vecs, axis=0)
        vecs[size:,:] = scale @ vecs[size:,:]
        return rates, vecs, resid

    def _solve_eigs(self, s, a, k, tol, size=0):
        r'''! Compute the leading eigenvalues, extending the basis as needed

        @param s Boozer stability parameter
        @param a Boozer torque parameter
        @param k Number of eigenvalues to compute
        @param tol Tolerance for the relative residual of each eigenvalue
        @param size Number of basis vectors to try first
        @result Eigenvalues, ordered by decreasing growth rate `(k,)`
        @result Eigenvectors, basis coefficients followed by plasma mode amplitudes `(:,k)`
        '''
        if not 0 < k < self.nw:
            raise ValueError('Number of eigenvalues must be between 1 and {0}'.format(self.nw-1))
        nmodes = min(k+10, self.nw-1)
        if self._eig_krylov is None or self._eig_nmodes < nmodes:
            self._eig_nmodes = nmodes
            self._build_eig_basis(nmodes)
        while True:
            krylov = self._eig_krylov
            size = max(size, krylov.min_size)
            krylov.extend(size)
            size = min(size, krylov.size)
            rates, vecs, resid = self._reduced_eigs(s, a, k, size)
            if resid.max() > tol and not (krylov.complete and size == krylov.size):
                try:
                    krylov.extend(size + max(size//4, 10))
                except RuntimeError:
                    warnings.warn('Eigenvalues did not converge for s={0}, a={1}: largest residual {2:.1E}'.format(
                        s, a, resid.max()))
                    return rates, vecs
                size = min(size + max(size//4, 10), krylov.size)
                continue
            # Uncoupled wall modes are only complete down to the fastest decaying one that was included
            if rates[-1].real < self._eig_wall_rate and self._eig_nmodes < self.nw-1:
                self._eig_nmodes = min(2*self._eig_nmodes, self.nw-1)
                self._build_eig_basis(self._eig_nmodes)
                continue
            return rates, vecs

    def eigenvalues(self, k=20, direct=False, tol=1.E-8):
        r'''! Compute eigenvalues and eigenvectors of \f$ dI/dt = -L_{ef}^{-1} R I \f$ with the largest real parts

        \ref compute_L_ef must be called first to set the stability parameters. Use \ref scan_eigs for many points.

        @param k Number of eigenvalues to compute
        @param direct Use the full dense matrices? This is much slower and uses more memory
        @param tol Tolerance for the relative residual of each eigenvalue for `direct=False`
        @result Eigenvalues ordered by decreasing growth rate, where the real part is the growth rate [1/s] and the
        imaginary part the frequency [rad/s] `(k,)`
        @result Eigenvectors with unit norm, wall currents followed by plasma mode amplitudes `(nw+nd,k)`
        '''
        self._check_L_ef()
        if direct:
            L_tmp = np.block([
                [self.Lw_ef, self.Lwd_ef],
                [self.Ldw_ef, self.Ld_ef]
            ])
            R_tmp = scipy.sparse.block_diag((self.Rw, self.Rd), format="csr")
            eig_vals, eig_vecs = scipy.sparse.linalg.eigs(-np.linalg.inv(L_tmp) @ R_tmp, k, tol=1.E-5, which='LR')
            order = np.argsort(-eig_vals.real)
            return eig_vals[order], eig_vecs[:,order]
        eig_vals, vecs = self._solve_eigs(self.s, self.a, k, tol)
        eig_vecs = np.r_[self._eig_krylov.expand(vecs[:-self.nd,:]), vecs[-self.nd:,:]]
        return eig_vals, eig_vecs/np.linalg.norm(eig_vecs, axis=0)

    def scan_eigs(self, s, a, k=20, tol=1.E-8):
        r'''! Compute the eigenvalues with the largest real parts for many stability parameters

        `s` and `a` may be scalars or arrays and are broadcast together, for example `s[:,None]` and `a[None,:]` for a
        grid. This does not use or change the parameters set by \ref compute_L_ef.

        The total plasma current of each mode, including the currents that shield or amplify the flux from the wall, is
        also returned. It is zero for modes of the wall that do not couple to the plasma, so it can be used to select the
        modes of interest. These are relative to the wall currents in the norm defined by the resistance matrix.

        @param s Boozer stability parameters
        @param a Boozer torque parameters
        @param k Number of eigenvalues to compute
        @param tol Tolerance for the relative residual of each eigenvalue
        @result Eigenvalues ordered by decreasing growth rate, where the real part is the growth rate [1/s] and the
        imaginary part the frequency [rad/s] `(...,k)`
        @result Total plasma currents, in units of each mode `(...,k,nd)`
        '''
        s, a = np.broadcast_arrays(np.asarray(s, dtype=float), np.asarray(a, dtype=float))
        perms = self._permeability(s, a)
        eig_vals = np.empty((s.size, k), dtype=complex)
        plasma = np.empty((s.size, k, self.nd), dtype=complex)
        size = 0
        for i, (s_i, a_i, perm) in enumerate(zip(s.ravel(), a.ravel(), perms.ravel())):
            # Start from a slightly smaller basis than the last point needed
            eig_vals[i,:], vecs = self._solve_eigs(s_i, a_i, k, tol, size=(4*size)//5)
            size = vecs.shape[0] - self.nd
            wall_vecs, mode_vecs = vecs[:size,:], vecs[size:,:]
            flux = self._eig_krylov.reduced(size)[1].T @ wall_vecs
            currents = (perm - 1.0)*np.linalg.solve(self.Ld, flux) + perm*mode_vecs
            plasma[i,:,:] = (currents/np.linalg.norm(wall_vecs, axis=0)).T
        return eig_vals.reshape(s.shape + (k,)), plasma.reshape(s.shape + (k, self.nd))

    def _solve_wall(self, omega, coil_vec, direct, tol):
        r'''! Solve the wall model, \f$ (R_w + i \omega L_w) x = b \f$, for the flux of each plasma mode and of the coils

        @param omega Angular frequencies [rad/s] `(nfreq,)`
        @param coil_vec Complex current in each coil `(n_vcoils,)`
        @param direct Factorize the dense matrix for each frequency instead of using a Krylov basis?
        @param tol Relative error tolerance for `direct=False`
        @result Solutions for `Mwd` `(nfreq,nw,nd)`
        @result Solutions for `Mwc @ coil_vec` `(nfreq,nw)`
        '''
        if direct:
            sources = np.c_[self.Mwd, self.Mwc @ coil_vec]
            solutions = np.empty((omega.shape[0],) + sources.shape, dtype=complex)
            Rw = self.Rw.tocoo()
            for i, omega_i in enumerate(omega):
                fr_op = np.multiply(self.Lw, 1j*omega_i, order='F')
                np.add.at(fr_op, (Rw.row, Rw.col), Rw.data)
                fr_lu = scipy.linalg.lu_factor(fr_op, overwrite_a=True)
                solutions[i] = scipy.linalg.lu_solve(fr_lu, sources)
            return solutions[:,:,:self.nd], solutions[:,:,self.nd]
        if self._krylov is None or not np.array_equal(coil_vec, self._krylov_coil_vec):
            coil_flux = self.Mwc @ coil_vec
            sources = np.c_[self.Mwd, coil_flux.real, coil_flux.imag]
            self._krylov = WallKrylov(self._apply_Lw, self.Rw, self._solve_Rw, sources)
            self._krylov_coil_vec = coil_vec.copy()
        solutions = self._krylov.solve(omega, tol)
        return solutions[:,:,:self.nd], solutions[:,:,self.nd] + 1j*solutions[:,:,self.nd+1]

    def _solve_Rw(self, vecs):
        '''! Solve the wall resistance matrix

        @param vecs Real wall voltages `(nw,:)`
        @result Wall currents `(nw,:)`
        '''
        if self._Rw_lu is None:
            self._Rw_lu = scipy.sparse.linalg.splu(self.Rw.tocsc())
        return self._Rw_lu.solve(vecs)

    def _apply_Lw(self, vecs):
        '''! Apply the wall inductance matrix, the only use of this matrix by the default (`direct=False`) solvers

        @param vecs Real wall currents `(nw,:)`
        @result Wall fluxes `(nw,:)`
        '''
        return self.Lw @ vecs

    def _solve_plasma(self, omega, s, a, coil_vec, wall_mode, wall_coil):
        r'''! Solve for the plasma response at one frequency, given the wall solutions from \ref _solve_wall

        With \f$ q \f$ the total plasma current, including the currents that shield or amplify the applied flux, the wall
        currents are \f$ x_w = -i \omega (x_{coil} + x_{mode} q) \f$. This leaves a small system for \f$ q \f$ and the
        mode amplitudes at each `s` and `a`.

        @param omega Angular frequency [rad/s]
        @param s Boozer stability parameter for each point `(npts,)`
        @param a Boozer torque parameter for each point `(npts,)`
        @param coil_vec Complex current in each coil `(n_vcoils,)`
        @param wall_mode Wall solutions for the flux of each plasma mode `(nw,nd)`
        @param wall_coil Wall solution for the flux of the coils `(nw,)`
        @result Total plasma currents, in units of each mode `(npts,nd)`
        @result Plasma mode amplitudes `(npts,nd)`
        '''
        perm = self._permeability(s, a)[:,None,None]
        rho = (perm - 1.0)*np.linalg.inv(self.Ld)
        # Flux in the plasma from the coils, with the wall currents they drive, and from wall currents driven by the plasma
        coil_flux = (self.Mdc @ coil_vec - 1j*omega*(self.Mdw @ wall_coil))[:,None]
        wall_flux = -1j*omega*(self.Mdw @ wall_mode)
        nd = self.nd
        mat = np.empty((perm.shape[0], 2*nd, 2*nd), dtype=complex)
        rhs = np.empty((perm.shape[0], 2*nd, 1), dtype=complex)
        # Total current: q = rho*flux + perm*x_d
        mat[:,:nd,:nd] = np.identity(nd) - rho @ wall_flux
        mat[:,:nd,nd:] = -perm*np.identity(nd)
        rhs[:,:nd,:] = rho @ coil_flux
        # Mode circuit equation: i*omega*perm*(flux + Ld*x_d) + Rd*x_d = 0
        mat[:,nd:,:nd] = 1j*omega*perm*wall_flux
        mat[:,nd:,nd:] = 1j*omega*perm*self.Ld + self.Rd
        rhs[:,nd:,:] = -1j*omega*perm*coil_flux
        result = np.linalg.solve(mat, rhs)[:,:,0]
        return result[:,:nd], result[:,nd:]

    def _check_coil_vec(self, coil_vec):
        '''! Check and convert coil currents

        @param coil_vec Complex current in each coil `(n_vcoils,)`
        @result Coil currents as a complex array
        '''
        coil_vec = np.asarray(coil_vec, dtype=complex)
        if coil_vec.shape != (self.Mwc.shape[1],):
            raise ValueError('"coil_vec" must have shape ({0},), got {1}'.format(self.Mwc.shape[1], coil_vec.shape))
        return coil_vec

    def compute_fr(self, omega, coil_vec, wall_only=False, direct=False, tol=1.E-10):
        r'''! Compute the frequency response to coil currents varying as \f$ e^{i \omega t} \f$

        \ref compute_L_ef must be called first to set the stability parameters, unless `wall_only=True`. The wall solver
        is reused by later calls with the same `coil_vec`. Use \ref scan_fr for sensor signals at many points.

        @param omega Angular frequency [rad/s]
        @param coil_vec Complex current in each coil `(n_vcoils,)`
        @param wall_only Compute the vacuum response of the wall, without the plasma?
        @param direct Use a direct solver for the wall? This is much slower and uses more memory
        @param tol Relative error tolerance of the wall solutions for `direct=False`
        @result Complex wall currents followed by plasma mode amplitudes (zero if `wall_only=True`) `(nw+nd,)`
        '''
        coil_vec = self._check_coil_vec(coil_vec)
        if not wall_only:
            self._check_L_ef()
        wall_mode, wall_coil = self._solve_wall(np.array([omega]), coil_vec, direct, tol)
        if wall_only:
            return np.r_[-1j*omega*wall_coil[0], np.zeros((self.nd,))]
        plasma, modes = self._solve_plasma(omega, np.array([self.s]), np.array([self.a]), coil_vec, wall_mode[0], wall_coil[0])
        return np.r_[-1j*omega*(wall_coil[0] + wall_mode[0] @ plasma[0]), modes[0]]

    def scan_fr(self, omega, coil_vec, s=None, a=None, wall_only=False, direct=False, tol=1.E-10):
        r'''! Compute sensor signals and plasma mode amplitudes for many frequencies and/or stability parameters

        `omega`, `s`, and `a` may be scalars or arrays and are broadcast together, for example `s[:,None]` and `a[None,:]`
        for a grid. Cost depends weakly on the number of frequencies, and very weakly on the number of stability points.
        This does not use or change the parameters set by \ref compute_L_ef.

        @param omega Angular frequencies [rad/s]
        @param coil_vec Complex current in each coil `(n_vcoils,)`
        @param s Boozer stability parameters (not used if `wall_only=True`)
        @param a Boozer torque parameters (not used if `wall_only=True`)
        @param wall_only Compute the vacuum response of the wall, without the plasma?
        @param direct Use a direct solver for the wall? This is much slower and uses more memory
        @param tol Relative error tolerance of the wall solutions for `direct=False`
        @result Complex sensor signals, including the coils `(...,nsensors)` (`None` if the model has no sensors)
        @result Complex plasma mode amplitudes (zero if `wall_only=True`) `(...,nd)`
        '''
        coil_vec = self._check_coil_vec(coil_vec)
        if wall_only:
            omega = np.asarray(omega, dtype=float)
            s = a = np.full(omega.shape, np.nan)
        elif s is None or a is None:
            raise ValueError('"s" and "a" are required unless `wall_only=True`')
        else:
            omega, s, a = np.broadcast_arrays(np.asarray(omega, dtype=float), s, a)
            self._permeability(s, a)  # Check values before starting
        shape = omega.shape
        omega, s, a = omega.ravel(), s.ravel(), a.ravel()
        modes = np.zeros((omega.shape[0], self.nd), dtype=complex)
        signals = None
        if self.Msw is not None:
            signals = np.empty((omega.shape[0], self.Msw.shape[0]), dtype=complex)

        freqs, freq_inds = np.unique(omega, return_inverse=True)
        for i, freq in enumerate(freqs):
            pts = np.flatnonzero(freq_inds == i)
            wall_mode, wall_coil = self._solve_wall(freqs[i:i+1], coil_vec, direct, tol)
            plasma = np.zeros((pts.shape[0], self.nd), dtype=complex)
            if not wall_only:
                plasma, modes[pts,:] = self._solve_plasma(freq, s[pts], a[pts], coil_vec, wall_mode[0], wall_coil[0])
            if signals is not None:
                coil_signal = self.Msc @ coil_vec - 1j*freq*(self.Msw @ wall_coil[0])
                mode_signal = self.Msp - 1j*freq*(self.Msw @ wall_mode[0])
                signals[pts,:] = coil_signal + plasma @ mode_signal.T
        if signals is not None:
            signals = signals.reshape(shape + (-1,))
        return signals, modes.reshape(shape + (self.nd,))
