#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Ideal MHD infinite-n ballooning stability for TokaMaker equilibria

Each flux surface is treated independently using only its contour, \f$ B_p \f$ on the contour
and the flux functions \f$ F, F', p' \f$. With \f$ \ell \f$ the poloidal arc length, the eikonal
\f$ S = \phi - \nu(\psi,\ell) \f$, \f$ \partial_\ell \nu = F/(R^2 B_p) \f$ and
\f$ \Lambda = \partial \nu / \partial \psi \f$ taken along \f$ \hat{n} = \nabla \psi / |\nabla \psi| \f$,

\f[ \frac{d \Lambda}{d \ell} = \frac{F}{R^3 B_p^2} \left( \frac{\mu_0 R p'}{B_p} + 2 \kappa_s
- \frac{2 n_R}{R} \right) + \frac{F' B^2}{R^2 B_p^3}, \f]

where \f$ \kappa_s = \nabla \cdot \hat{n} \f$ is the curvature of the contour (the Grad-Shafranov
equation eliminates \f$ \partial_n B_p \f$). The secular part of \f$ \Lambda \f$ grows by
\f$ 2 \pi dq/d\psi \f$ per poloidal turn. Marginal stability then follows from

\f[ \frac{d}{d\ell} \left( P \frac{dX}{d\ell} \right) + Q X = -\mu_0 \rho \omega^2 M X \f]

on the extended (covering) domain, with
\f$ P = 1/(R^2 B_p) + \Lambda^2 R^2 B_p^3 / B^2 \f$, \f$ M = P / B_p^2 \f$ and
\f$ Q = 2 \mu_0 p' \left[ \kappa_n / (R B_p^2) - \Lambda R \kappa_g / B \right] \f$, where
\f$ \kappa_n = -\left( B_p^2 \kappa_s + F^2 n_R / R^3 \right) / B^2 \f$ and
\f$ \kappa_g = F/(R B^2) dB/d\ell \f$ are the normal and geodesic field-line curvatures.
The problem is discretized with second-order finite differences in a periodic poloidal
angle and truncated at \f$ \pm \f$ `nturns` poloidal turns (Dirichlet), giving a symmetric
tridiagonal eigenproblem whose lowest eigenvalue \f$ \lambda = -\mu_0 \rho \gamma^2 \f$
sets stability (\f$ \lambda < 0 \f$ is unstable); stability alone follows from whether the
stiffness matrix has a positive-definite \f$ L D L^T \f$ factorization. Truncation is stabilizing, so
\f$ \lambda \f$ decreases monotonically toward its converged value as `nturns` grows.

@authors Chris Hansen
@date December 2026
@ingroup doxy_oft_python
'''
from warnings import warn
import numpy
from scipy.interpolate import CubicSpline
from scipy.linalg import eigh_tridiagonal
from scipy.linalg.lapack import dpttrf
from ..util import mu0


def _check_int(name, val, min_val):
    '''Raise ValueError unless `val` is an integer of at least `min_val`'''
    if not isinstance(val, (int, numpy.integer)) or val < min_val:
        raise ValueError('"{0}" must be an integer >= {1} (got {2})'.format(name, min_val, val))


def _periodic_deriv(f, kmax=None):
    '''Spectral derivative of a periodic function sampled uniformly on [0, 2*pi), optionally low-pass filtered'''
    fk = numpy.fft.rfft(f)
    k = numpy.arange(fk.shape[0])
    if kmax is not None:
        fk[k > kmax] = 0.0
    if f.shape[0] % 2 == 0:
        fk[-1] = 0.0
    return numpy.fft.irfft(1j*k*fk, n=f.shape[0])


def _periodic_integral(f):
    '''Mean and zero-mean antiderivative of a periodic function sampled uniformly on [0, 2*pi)'''
    fk = numpy.fft.rfft(f)
    mean = fk[0].real/f.shape[0]
    k = numpy.arange(fk.shape[0])
    fk[0] = 0.0
    if f.shape[0] % 2 == 0:
        fk[-1] = 0.0
    fk[1:] /= 1j*k[1:]
    return mean, numpy.fft.irfft(fk, n=f.shape[0])


def ballooning_surface(equil, psi_N, ntheta=256, bp_kmax=None, grad_eval=None, pp_scale=1.0):
    r'''! Compute ballooning coefficients over one poloidal turn of a flux surface

    The surface is parameterized by the polar angle \f$ u \f$ about the O-point (\f$ u=0 \f$ on the
    outboard midplane) and sampled at `ntheta` uniform points. On the covering domain the
    coefficients in \f$ u \f$ are \f$ P = P_0 + P_2 \Lambda^2 \f$, \f$ Q = Q_0 + Q_1 \Lambda \f$ and
    \f$ M = M_0 + M_2 \Lambda^2 \f$, with \f$ \Lambda(u + 2 \pi k) = \Lambda(u) + 2 \pi k \Lambda_s \f$.

    @param equil TokaMaker equilibrium (or @ref TokaMaker.TokaMaker "TokaMaker" object)
    @param psi_N Flux surface \f$ \hat{\psi} \f$
    @param ntheta Number of poloidal points (at least 8, so the default `bp_kmax` keeps a harmonic)
    @param bp_kmax Highest poloidal harmonic kept in \f$ dB/du \f$ (default: `ntheta//8`)
    @param grad_eval \f$ \nabla \psi \f$ interpolator from `equil.get_field_eval('dPSI')` (created if None)
    @param pp_scale Scale factor for \f$ p' \f$ at fixed surface geometry and \f$ dq/d\psi \f$ (\f$ F' \f$ is adjusted to hold
    \f$ dq/d\psi \f$, as in Greene and Chance's local equilibrium variation). To try many values on one surface, use
    @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_scale_pressure "ballooning_scale_pressure" instead
    @result Dictionary of coefficients over one turn, \f$ |q| \f$, \f$ d|q|/d\psi \f$ (unnormalized \f$ \psi \f$) and `psi_N`
    (raises ValueError if any coefficient is non-finite)
    '''
    _check_int('ntheta', ntheta, 8)
    if grad_eval is None:
        grad_eval = equil.get_field_eval('dPSI')
    if bp_kmax is None:
        bp_kmax = ntheta//8
    # Resample contour uniformly in polar angle about the O-point
    pts = equil.trace_surf(psi_N)
    if pts is None:
        raise ValueError('Failed to trace surface at psi_N = {0}'.format(psi_N))
    R0, Z0 = equil.o_point
    theta = numpy.arctan2(pts[:,1]-Z0, pts[:,0]-R0)
    theta0 = theta[0]
    theta = numpy.mod(theta-theta0, 2.0*numpy.pi)
    # The field-line tracer (fallback in `trace_surf`) can end next to its first point. Drop such points, as tracer error
    # between two nearly coincident knots makes the spline oscillate
    dtheta = 0.1*2.0*numpy.pi/pts.shape[0]
    keep = (theta > dtheta) & (theta < 2.0*numpy.pi-dtheta)
    keep[0] = True
    theta, inds = numpy.unique(theta[keep], return_index=True)
    pts = pts[keep,:][inds,:]
    spl = CubicSpline(theta0+numpy.r_[theta, 2.0*numpy.pi], numpy.vstack((pts, pts[:1,:])), bc_type='periodic')
    u = numpy.linspace(0.0, 2.0*numpy.pi, ntheta, endpoint=False)
    r = spl(u)
    R, Z = r[:,0], r[:,1]
    # Contour geometry (spectral derivatives)
    Ru, Zu = _periodic_deriv(R), _periodic_deriv(Z)
    Ruu, Zuu = _periodic_deriv(Ru), _periodic_deriv(Zu)
    lu = numpy.sqrt(Ru**2 + Zu**2)
    grad_psi = grad_eval.eval(r)
    sgn = numpy.sign(numpy.mean(Zu*grad_psi[:,0] - Ru*grad_psi[:,1]))
    nR = sgn*Zu/lu # Unit normal along grad(psi)
    kappa_s = sgn*(Ru*Zuu - Zu*Ruu)/lu**3 # div(n)
    Bp = numpy.sqrt(grad_psi[:,0]**2 + grad_psi[:,1]**2)/R
    # Flux functions (derivatives are w.r.t. unnormalized psi)
    _, F, Fp, _, Pp = equil.get_profiles(psi=numpy.r_[psi_N])
    F, Fp, Pp = F[0], Fp[0], Pp[0]
    B2 = Bp**2 + (F/R)**2
    # Integrated local shear and field-line curvatures
    dLam_p = lu*mu0*F/(R**2*Bp**3)
    dLam_f = lu*B2/(R**2*Bp**3)
    dLam = lu*F/(R**3*Bp**2)*(2.0*kappa_s - 2.0*nR/R) + Pp*dLam_p + Fp*dLam_f
    Lam_s, Lam = _periodic_integral(dLam)
    Lam -= Lam[0] # Lambda = 0 on outboard midplane
    # Change in Lambda per unit change in the p' scale, with F' adjusted to hold dq/dpsi (zero mean)
    _, Lam_pp = _periodic_integral(Pp*(dLam_p - dLam_f*numpy.mean(dLam_p)/numpy.mean(dLam_f)))
    Lam_pp -= Lam_pp[0]
    kappa_n = -(Bp**2*kappa_s + F**2*nR/R**3)/B2
    kappa_g = F/(R*B2)*_periodic_deriv(numpy.sqrt(B2), kmax=bp_kmax)/lu
    q = numpy.mean(lu*F/(R**2*Bp)) # Sign follows F
    coeffs = {
        'u': u, 'R': R, 'Z': Z,
        'Lambda': Lam, 'Lambda_s': Lam_s, 'Lambda_pp': Lam_pp,
        'P0': 1.0/(R**2*Bp*lu), 'P2': R**2*Bp**3/(B2*lu),
        'M0': lu/(R**2*Bp**3), 'M2': lu*R**2*Bp/B2,
        'Q0': 2.0*mu0*Pp*lu*kappa_n/(R*Bp**2), 'Q1': -2.0*mu0*Pp*lu*R*kappa_g/numpy.sqrt(B2),
        'q': abs(q), 'dqdpsi': numpy.sign(q)*Lam_s,
    }
    if pp_scale != 1.0:
        coeffs = ballooning_scale_pressure(coeffs, pp_scale)
    # One bad sample (eg. a point off the mesh, where the interpolator returns NaN) spreads through the spectral operations
    bad = [key for key, val in coeffs.items() if not numpy.all(numpy.isfinite(val))]
    if bad:
        raise ValueError('Non-finite ballooning coefficients ({0}) on surface psi_N = {1}: {2} non-finite grad(psi) '
            'samples, min(B_p) = {3:.3E} (surface off the mesh, or B_p = 0?)'.format(', '.join(bad), psi_N,
            numpy.count_nonzero(~numpy.isfinite(grad_psi).all(axis=1)), numpy.nanmin(Bp)))
    coeffs['psi_N'] = psi_N
    return coeffs


def ballooning_scale_pressure(coeffs, pp_scale):
    r'''! Scale \f$ p' \f$ in existing ballooning coefficients at fixed surface geometry and \f$ dq/d\psi \f$

    Equivalent to `pp_scale` in @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface", but
    without tracing the surface again, eg. to find the marginal pressure gradient on a surface.

    @param coeffs Surface coefficients from @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface"
    (not modified)
    @param pp_scale Scale factor for \f$ p' \f$, relative to its value in `coeffs`
    @result Dictionary of coefficients with \f$ p' \f$ scaled
    '''
    scaled = dict(coeffs)
    scaled['Lambda'] = coeffs['Lambda'] + (pp_scale-1.0)*coeffs['Lambda_pp']
    for key in ('Lambda_pp', 'Q0', 'Q1'): # Proportional to p'
        scaled[key] = pp_scale*coeffs[key]
    return scaled


def _ballooning_matrix(coeffs, nturns, theta_k, mass=True):
    '''Tridiagonal stiffness matrix (diagonal, off-diagonal) on interior nodes of the covering grid, and the lumped mass'''
    _check_int('nturns', nturns, 1)
    nt = coeffs['u'].shape[0]
    h = 2.0*numpy.pi/nt
    m = numpy.arange(-nturns*nt, nturns*nt+1)
    def tile(name, ind):
        return coeffs[name][numpy.mod(ind, nt)]
    def lam(ind):
        return tile('Lambda', ind) + coeffs['Lambda_s']*(ind*h - theta_k)
    mi = m[1:-1]
    with numpy.errstate(invalid='ignore', over='ignore'): # Non-finite results are caught below
        # P at half points from averaged neighboring nodes
        Pn = tile('P0', m) + tile('P2', m)*lam(m)**2
        P = 0.5*(Pn[:-1] + Pn[1:])
        diag = (P[:-1] + P[1:])/h**2 - tile('Q0', mi) - tile('Q1', mi)*lam(mi)
        off = -P[1:-1]/h**2
        M = tile('M0', mi) + tile('M2', mi)*lam(mi)**2 if mass else None
    # LAPACK's dpttrf can succeed on non-finite input, so never factor or solve without this check
    if not (numpy.all(numpy.isfinite(diag)) and numpy.all(numpy.isfinite(off)) and (M is None or numpy.all(numpy.isfinite(M)))):
        raise ValueError('Non-finite ballooning matrix (psi_N = {0}, theta_k = {1})'.format(coeffs.get('psi_N', 'unknown'), theta_k))
    return diag, off, M, m*h


def ballooning_eigenvalue(coeffs, nturns=10, theta_k=0.0, return_vector=False):
    r'''! Lowest eigenvalue of the ballooning equation on a flux surface

    @param coeffs Surface coefficients from @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface"
    @param nturns Number of poloidal turns on each side of \f$ u = 0 \f$
    @param theta_k Ballooning angle \f$ \theta_k \f$ (shifts \f$ \Lambda \rightarrow \Lambda - \Lambda_s \theta_k \f$)
    @param return_vector Also return the extended angle and eigenfunction
    @result \f$ \lambda = -\mu_0 \rho \gamma^2 \f$ (\f$ \lambda < 0 \f$ is unstable)[, \f$ u \f$, \f$ X(u) \f$]
    '''
    diag, off, M, u = _ballooning_matrix(coeffs, nturns, theta_k)
    # Symmetric scaling by M^{-1/2} (Dirichlet ends)
    Msq = numpy.sqrt(M)
    diag = diag/M
    off = off/(Msq[:-1]*Msq[1:])
    if return_vector:
        lam_min, vec = eigh_tridiagonal(diag, off, select='i', select_range=(0, 0))
        X = numpy.zeros(u.shape[0])
        X[1:-1] = vec[:,0]/Msq
        return lam_min[0], u, X/X[numpy.argmax(numpy.abs(X))]
    return eigh_tridiagonal(diag, off, eigvals_only=True, select='i', select_range=(0, 0))[0]


def ballooning_stable(coeffs, nturns=10, theta_k=0.0):
    r'''! Stability of the ballooning equation on a flux surface from a single factorization

    The (mass-independent) stiffness matrix is positive definite if and only if the lowest eigenvalue
    of @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_eigenvalue "ballooning_eigenvalue" is positive,
    which a single \f$ L D L^T \f$ factorization (LAPACK `dpttrf`) tests in \f$ O(N) \f$ operations.

    @param coeffs Surface coefficients from @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface"
    @param nturns Number of poloidal turns on each side of \f$ u = 0 \f$
    @param theta_k Ballooning angle \f$ \theta_k \f$ (shifts \f$ \Lambda \rightarrow \Lambda - \Lambda_s \theta_k \f$)
    @result True if stable (raises ValueError if the matrix is non-finite)
    '''
    diag, off, _, _ = _ballooning_matrix(coeffs, nturns, theta_k, mass=False)
    return dpttrf(diag, off)[2] == 0


def compute_ballooning_stability(equil, psi=None, npsi=20, psi_pad=0.02, ntheta=256, nturns=10, theta_k=(0.0,), rho=None, eigenvalues=True):
    r'''! Infinite-n ideal MHD ballooning stability on a set of flux surfaces

    @param equil TokaMaker equilibrium (or @ref TokaMaker.TokaMaker "TokaMaker" object)
    @param psi Explicit sampling locations in \f$ \hat{\psi} \f$
    @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
    @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
    @param ntheta Number of poloidal points per turn (at least 8)
    @param nturns Number of poloidal turns on each side of the outboard midplane
    @param theta_k Ballooning angles to scan (the minimum eigenvalue over all angles is returned)
    @param rho Mass density [kg/m^3], scalar or callable of \f$ \hat{\psi} \f$, to convert eigenvalues to growth rates
    @param eigenvalues Compute eigenvalues; if False, only test stability with a single factorization per surface and
    angle (@ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_stable "ballooning_stable"), returning `lambda` and `theta_k`
    as NaN and no `gamma`
    @result Dictionary with `psi_N`, `q`, `dq/dpsi`, `lambda` (\f$ -\mu_0 \rho \gamma^2 \f$),
    `theta_k` (angle of the lowest eigenvalue, meaningful only where unstable), `stable`, `valid` and, if `rho` is given
    (and `eigenvalues`), `gamma` [1/s] (0 for stable surfaces). Surfaces that could not be evaluated (eg. failed trace) give
    a warning and have `valid` and `stable` False and all other values NaN, so unstable surfaces are `valid & ~stable`
    '''
    # Check settings here, as errors raised for individual surfaces below only mark them as failed
    _check_int('ntheta', ntheta, 8)
    _check_int('nturns', nturns, 1)
    if psi is None:
        psi = numpy.linspace(psi_pad, 1.0-psi_pad, npsi)
    psi = numpy.atleast_1d(numpy.asarray(psi, dtype=numpy.float64))
    theta_k = numpy.atleast_1d(numpy.asarray(theta_k, dtype=numpy.float64))
    if theta_k.ndim != 1 or theta_k.shape[0] == 0 or not numpy.all(numpy.isfinite(theta_k)):
        raise ValueError('"theta_k" must be a non-empty 1D set of finite angles')
    grad_eval = equil.get_field_eval('dPSI')
    q, dqdpsi, eigs, thk = numpy.full((4,)+psi.shape, numpy.nan)
    stable = numpy.zeros(psi.shape, dtype=bool)
    valid = numpy.zeros(psi.shape, dtype=bool)
    errors = []
    for i, psi_N in enumerate(psi):
        try:
            coeffs = ballooning_surface(equil, psi_N, ntheta=ntheta, grad_eval=grad_eval)
            if eigenvalues:
                vals = [ballooning_eigenvalue(coeffs, nturns=nturns, theta_k=th) for th in theta_k]
                j = numpy.argmin(vals)
                eigs[i] = vals[j]
                thk[i] = theta_k[j]
                stable[i] = vals[j] > 0.0
            else:
                stable[i] = all(ballooning_stable(coeffs, nturns=nturns, theta_k=th) for th in theta_k)
        except (ValueError, numpy.linalg.LinAlgError) as err: # Keep results for the other surfaces
            errors.append('psi_N = {0}: {1}'.format(psi_N, err))
            continue
        q[i] = coeffs['q']
        dqdpsi[i] = coeffs['dqdpsi']
        valid[i] = True
    if errors:
        warn('Ballooning stability could not be evaluated on {0} of {1} surfaces:\n  {2}'.format(len(errors),
            psi.shape[0], '\n  '.join(errors)))
    results = {'psi_N': psi, 'q': q, 'dq/dpsi': dqdpsi, 'lambda': eigs, 'theta_k': thk, 'stable': stable, 'valid': valid}
    if rho is not None and eigenvalues:
        rho_vals = rho(psi) if callable(rho) else rho*numpy.ones(psi.shape)
        results['gamma'] = numpy.sqrt(numpy.maximum(-eigs, 0.0)/(mu0*rho_vals))
    return results
