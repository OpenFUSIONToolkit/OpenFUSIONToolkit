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
import numpy as np
import scipy.linalg
import scipy.sparse
import scipy.sparse.linalg
from .sensor import save_sensors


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

        ## Effective wall-wall inductance for the current `s` and `a`, set by \ref compute_L_ef
        self.Lw_ef = None

    def compute_L_ef(self, s, a):
        r'''! Compute effective inductance and sensor matrices, including the plasma response, for given Boozer parameters

        Sets `Lw_ef`, `Lwd_ef`, `Ldw_ef`, `Ld_ef`, `Lwc_ef`, and `Ldc_ef` and, if the model has sensors, `Msw_ef`,
        `Msc_ef`, and `Msd_ef`. These are used by \ref eigenvalues and \ref compute_fr until this is called again.

        @param s Boozer stability parameter
        @param a Boozer torque parameter
        '''
        if s == 0.0 and a == 0.0:
            raise ValueError('The model is singular for s = a = 0')
        # Permeability and reluctance matrices
        P = (-1.0/(s+a*1j))*np.identity(self.nd)
        rho = np.linalg.solve(self.Ld, P-np.identity(self.nd))

        self.Lw_ef = self.Lw + self.Mwd @ rho @ self.Mdw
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
        '''! Check that effective matrices have been computed'''
        if self.Lw_ef is None:
            raise ValueError('Effective inductance not computed, call `compute_L_ef()` first')

    def eigenvalues(self, k=20):
        r'''! Compute eigenvalues and eigenvectors of \f$ dI/dt = -L_{ef}^{-1} R I \f$ with the largest real parts

        \ref compute_L_ef must be called first to set the stability parameters.

        @param k Number of eigenvalues to compute
        @result Eigenvalues, where the real part is the growth rate [1/s] and the imaginary part the frequency [rad/s] `(k,)`
        @result Eigenvectors, wall currents followed by plasma mode amplitudes `(nw+nd,k)`
        '''
        self._check_L_ef()
        L_tmp = np.block([
            [self.Lw_ef, self.Lwd_ef],
            [self.Ldw_ef, self.Ld_ef]
        ])
        R_tmp = scipy.sparse.block_diag((self.Rw, self.Rd), format="csr")
        eig_vals, eig_vecs = scipy.sparse.linalg.eigs(-np.linalg.inv(L_tmp) @ R_tmp, k, tol=1.E-5, which='LR')
        return eig_vals, eig_vecs

    def compute_fr(self, omega, coil_vec, wall_only=False):
        r'''! Compute the frequency response to coil currents varying as \f$ e^{i \omega t} \f$

        \ref compute_L_ef must be called first to set the stability parameters, unless `wall_only=True`.

        @param omega Angular frequency [rad/s]
        @param coil_vec Complex current in each coil `(n_vcoils,)`
        @param wall_only Compute the vacuum response of the wall, without the plasma?
        @result Complex wall currents followed by plasma mode amplitudes (zero if `wall_only=True`) `(nw+nd,)`
        '''
        if wall_only:
            # Vacuum response: coils and wall without the plasma, independent of s and a
            fr_op = 1j*omega*self.Lw + self.Rw
            rhs = -1j*omega*self.Mwc.dot(coil_vec)
            result = np.linalg.solve(fr_op, rhs)
            return np.r_[result, np.zeros((self.nd,))]
        self._check_L_ef()
        fr_op = 1j*omega*np.block([
            [self.Lw_ef, self.Lwd_ef],
            [self.Ldw_ef, self.Ld_ef]
        ]) + scipy.sparse.block_diag((self.Rw, self.Rd), format="csr")
        rhs = -1j*omega*np.r_[self.Lwc_ef.dot(coil_vec), self.Ldc_ef.dot(coil_vec)]
        return np.linalg.solve(fr_op, rhs)
