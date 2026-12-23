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

where \f$ \kappa_s \f$ is the curvature of the contour in the \f$ (R,Z) \f$ plane (the Grad-Shafranov
equation eliminates \f$ \partial_n B_p \f$). The secular part of \f$ \Lambda \f$ grows by
\f$ 2 \pi dq/d\psi \f$ per poloidal turn. The displacement amplitude \f$ X \f$ along the field line then satisfies

\f[ \frac{d}{d\ell} \left( P \frac{dX}{d\ell} \right) + Q X = -\lambda M X, \quad \lambda = -\mu_0 \rho \gamma^2 \f]

on the extended (covering) domain, with
\f$ P = 1/(R^2 B_p) + \Lambda^2 R^2 B_p^3 / B^2 \f$, \f$ M = P / B_p^2 \f$ and
\f$ Q = 2 \mu_0 p' \left[ \kappa_n / (R B_p^2) - \Lambda R \kappa_g / B \right] \f$, where
\f$ \kappa_n = -\left( B_p^2 \kappa_s + F^2 n_R / R^3 \right) / B^2 \f$ and
\f$ \kappa_g = F/(R B^2) dB/d\ell \f$ are the normal and geodesic field-line curvatures
(J.W. Connor, R.J. Hastie and J.B. Taylor, Proc. R. Soc. Lond. A **365**, 1 (1979),
https://doi.org/10.1098/rspa.1979.0001).

The problem is discretized with second-order finite differences in a periodic poloidal
angle over \f$ \pm \f$ `nturns` poloidal turns, giving a symmetric tridiagonal eigenproblem whose lowest
eigenvalue sets stability (\f$ \lambda < 0 \f$ is unstable). Stability alone follows from whether the
stiffness matrix has a positive-definite \f$ L D L^T \f$ factorization.

At large \f$ |\Lambda| \f$ marginal solutions vary as \f$ |\Lambda|^{-1/2 \pm \sqrt{-D_I}} \f$, where \f$ D_I \f$ is the ideal
Mercier index (A.H. Glasser, J.M. Greene and J.L. Johnson, Phys. Fluids **18**, 875 (1975), https://doi.org/10.1063/1.861224):
 - If \f$ D_I > 0 \f$ solutions oscillate forever, so the surface is unstable for every \f$ \theta_k \f$
 - If \f$ D_I \leq 0 \f$ the ends of the domain are matched to the decaying solution

@section ballooning_limits Limits of the model and how an instability can be missed

`stable` means that no instability was found, with the settings used. An unstable surface can be reported as stable by:
 - **Too few ballooning angles.** A surface can be stable at \f$ \theta_k = 0 \f$ but unstable at other angles, most often at
   pressure gradients above the first stability boundary. "Second stability" found with \f$ \theta_k = 0 \f$ alone is therefore
   not reliable. @ref OpenFUSIONToolkit.TokaMaker.ballooning.compute_ballooning_stability "compute_ballooning_stability"
   scans 16 angles by default, but functions that take a single angle do not scan. More angles can be needed very close to the
   second stability boundary, where only a narrow range of angles is unstable
 - **Too few turns at low shear.** Modes get wider along the field line as the shear drops. By default `nturns` is set from the
   shear. A small explicit value can miss instabilities near the axis and near a minimum in \f$ q \f$
 - **Vanishing shear.** Very close to a minimum in \f$ q \f$ the number of turns needed exceeds the largest used by default (200).
   \f$ X = 0 \f$ is then used at the ends, which can only make the surface look more stable, and a warning is given if the surface
   is reported as stable. The infinite-n ballooning ordering itself breaks down where the shear vanishes
 - **Using the sign of the eigenvalue alone.** Just above the Mercier limit growth is extremely slow and the mode is too wide to fit
   in the domain, so \f$ \lambda \f$ can be positive with \f$ D_I > 0 \f$. Such surfaces have `stable` False. Use `stable` and
   `D_I`, not \f$ \lambda \f$, to judge stability
 - **Coarse poloidal resolution.** Low `ntheta` can shift the result either way at low shear or large pressure gradient. Check
   marginal results with a larger `ntheta`
 - **Physics outside the model.** Only ideal, infinite-n modes local to one surface are tested. A stable result says nothing about
   finite-n (eg. peeling-ballooning, kink), resistive or kinetic modes. Walls, rotation and anisotropic pressure are not
   included, and closed, nested surfaces with \f$ F \neq 0 \f$ are required (not dipole or mirror configurations)

Results should also be read with these points in mind:
 - \f$ \lambda \f$ on a stable surface is set by the length of the domain and is not a stability margin
 - Only perpendicular inertia is included in \f$ M \f$, so growth rates are upper estimates, while marginal points are unaffected
 - \f$ \psi \f$ decreases from the axis to the edge for \f$ I_p > 0 \f$, so \f$ dq/d\psi \f$ is **negative** for ordinary (positive) shear
 - \f$ \theta_k \f$ shifts only the secular part of \f$ \Lambda \f$. In the convention of Connor, Hastie and Taylor all of \f$ \Lambda \f$
   vanishes at \f$ \theta_k \f$, so values at a given angle differ, but a scan over \f$ 2 \pi \f$ covers the same modes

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

# Default number of poloidal turns (see `_default_turns`)
_min_turns = 5
_max_turns = 200
_lambda_end = 5.0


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


def _mercier(coeffs):
    r'''Ideal Mercier index D_I and, if D_I <= 0, W(u) such that P X' = Lambda W X for the decaying solution at large |Lambda|

    From an expansion of the marginal ballooning equation in 1/Lambda, with Q1 = dG/du
    '''
    s = coeffs['Lambda_s']
    _, G = _periodic_integral(coeffs['Q1'])
    dLam = s + _periodic_deriv(coeffs['Lambda'])
    a, b, c = [numpy.mean(G**n/coeffs['P2']) for n in range(3)]
    # s^2*(D_I + 1/4) stays finite at zero shear, where D_I is infinite
    s2_DI = a*(numpy.mean(coeffs['Q0'] - G*dLam) + c) + b*s - b**2 - 0.25*s**2
    if s == 0.0:
        return numpy.copysign(numpy.inf, s2_DI) if numpy.isfinite(s2_DI) else numpy.nan, None
    D_I = s2_DI/s**2
    if not D_I <= 0.0:
        return D_I, None
    return D_I, (b - s*(0.5 + numpy.sqrt(-D_I)))/a - G


def _default_turns(coeffs):
    '''Turns needed for the large-Lambda solution to hold at the ends, and whether that is within `_max_turns`

    The secular part of Lambda must reach `_lambda_end` in units where P0 and P2 are equal. With this value the first s-alpha
    stability boundary is within 0.3% of its converged value for shear from 0.005 to 2
    '''
    lam_turn = 2.0*numpy.pi*abs(coeffs['Lambda_s'])*numpy.sqrt(numpy.mean(coeffs['P2'])/numpy.mean(coeffs['P0']))
    if not numpy.isfinite(lam_turn):
        return _min_turns, True # Raises an error when the matrix is built
    if lam_turn*_max_turns < _lambda_end:
        return _max_turns, False
    return max(_min_turns, int(numpy.ceil(_lambda_end/lam_turn))), True


def ballooning_surface(equil, psi_N, ntheta=256, bp_kmax=None, grad_eval=None):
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
    @result Dictionary with `psi_N`, `u`, `R`, `Z`, the coefficients `P0`, `P2`, `Q0`, `Q1`, `M0`, `M2` and `Lambda` at each point,
    `Lambda_s` (\f$ \Lambda_s \f$), `Lambda_pp` (change in \f$ \Lambda \f$ per unit change in the \f$ p' \f$ scale, see
    @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_scale_pressure "ballooning_scale_pressure"), `q` (\f$ |q| \f$) and `dqdpsi`
    (\f$ d|q|/d\psi \f$ [1/(Wb/rad)], negative for ordinary shear with \f$ I_p > 0 \f$)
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
        raise ValueError('Failed to trace surface at psi_N = {0:.6g}'.format(psi_N))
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
    kappa_s = sgn*(Ru*Zuu - Zu*Ruu)/lu**3 # Curvature of the contour in the (R,Z) plane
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
    # One bad sample (eg. a point off the mesh, where the interpolator returns NaN) spreads through the spectral operations
    bad = [key for key, val in coeffs.items() if not numpy.all(numpy.isfinite(val))]
    if bad:
        raise ValueError('Non-finite ballooning coefficients ({0}) on surface psi_N = {1:.6g}: {2} non-finite grad(psi) '
            'samples, min(B_p) = {3:.3E} (surface off the mesh, B_p = 0, or F = 0?)'.format(', '.join(bad), psi_N,
            numpy.count_nonzero(~numpy.isfinite(grad_psi).all(axis=1)), numpy.nanmin(Bp)))
    coeffs['psi_N'] = psi_N
    return coeffs


def ballooning_scale_pressure(coeffs, pp_scale):
    r'''! Scale \f$ p' \f$ in existing ballooning coefficients at fixed surface geometry and \f$ dq/d\psi \f$

    \f$ F' \f$ is adjusted to hold \f$ dq/d\psi \f$, as in the local equilibrium variation of J.M. Greene and M.S. Chance, Nucl.
    Fusion **21**, 453 (1981), https://doi.org/10.1088/0029-5515/21/4/002. This gives a local margin on one surface (eg. the
    marginal pressure gradient). Raising the pressure of a full equilibrium also changes its shape and shear.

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


def ballooning_mercier(coeffs):
    r'''! Ideal Mercier index of a flux surface

    @param coeffs Surface coefficients from @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface"
    @result \f$ D_I \f$ (\f$ D_I > 0 \f$ is unstable, and is also ballooning unstable for every \f$ \theta_k \f$; infinite at zero shear)
    '''
    return _mercier(coeffs)[0]


def _ballooning_matrix(coeffs, nturns, theta_k, mass=True):
    '''Tridiagonal stiffness matrix (diagonal, off-diagonal), lumped mass, angles and Mercier index on the covering grid

    The end nodes are left out (X = 0) if there is no decaying solution to match to (D_I > 0), or the domain is too short
    '''
    matched = True
    if nturns is None:
        nturns, matched = _default_turns(coeffs)
    _check_int('nturns', nturns, 1)
    nt = coeffs['u'].shape[0]
    h = 2.0*numpy.pi/nt
    m = numpy.arange(-nturns*nt, nturns*nt+1)
    mi = numpy.mod(m, nt)
    with numpy.errstate(invalid='ignore', over='ignore', divide='ignore'): # Non-finite results are caught below
        D_I, W = _mercier(coeffs)
        lam = coeffs['Lambda'][mi] + coeffs['Lambda_s']*(m*h - theta_k)
        # P at half points from averaged neighboring nodes
        P = coeffs['P0'][mi] + coeffs['P2'][mi]*lam**2
        P = 0.5*(P[:-1] + P[1:])/h
        diag = -h*(coeffs['Q0'][mi] + coeffs['Q1'][mi]*lam)
        diag[[0,-1]] *= 0.5
        diag[:-1] += P
        diag[1:] += P
        off = -P
        M = h*(coeffs['M0'][mi] + coeffs['M2'][mi]*lam**2) if mass else None
        if matched and W is not None:
            if mass:
                M[[0,-1]] *= 0.5
            diag[0] += lam[0]*W[0]
            diag[-1] -= lam[-1]*W[0]
        else:
            m, diag, off = m[1:-1], diag[1:-1], off[1:-1]
            if mass:
                M = M[1:-1]
    # LAPACK's dpttrf can succeed on non-finite input, so never factor or solve without this check
    if numpy.isnan(D_I) or not (numpy.all(numpy.isfinite(diag)) and numpy.all(numpy.isfinite(off)) and
                                (M is None or numpy.all(numpy.isfinite(M)))):
        psi_N = '{0:.6g}'.format(coeffs['psi_N']) if 'psi_N' in coeffs else 'unknown'
        raise ValueError('Non-finite ballooning matrix (psi_N = {0}, theta_k = {1:.6g})'.format(psi_N, theta_k))
    return diag, off, M, m*h, D_I


def ballooning_eigenvalue(coeffs, nturns=None, theta_k=0.0, return_vector=False):
    r'''! Lowest eigenvalue of the ballooning equation on a flux surface at a single ballooning angle

    @note \f$ \lambda > 0 \f$ does not show that a surface is stable: other angles may be unstable, and \f$ \lambda \f$ can be
    positive on a Mercier unstable surface (see @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_mercier "ballooning_mercier")

    @param coeffs Surface coefficients from @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface"
    @param nturns Number of poloidal turns on each side of \f$ u = 0 \f$ (default: set from the shear, between 5 and 200)
    @param theta_k Ballooning angle \f$ \theta_k \f$ [rad] (shifts \f$ \Lambda \rightarrow \Lambda - \Lambda_s \theta_k \f$)
    @param return_vector Also return the extended angle and eigenfunction (peak value of 1)
    @result \f$ \lambda = -\mu_0 \rho \gamma^2 \f$ (\f$ \lambda < 0 \f$ is unstable)[, \f$ u \f$, \f$ X(u) \f$]
    '''
    diag, off, M, u, _ = _ballooning_matrix(coeffs, nturns, theta_k)
    # Symmetric scaling by M^{-1/2}
    Msq = numpy.sqrt(M)
    diag = diag/M
    off = off/(Msq[:-1]*Msq[1:])
    if return_vector:
        lam_min, vec = eigh_tridiagonal(diag, off, select='i', select_range=(0, 0))
        X = vec[:,0]/Msq
        return lam_min[0], u, X/X[numpy.argmax(numpy.abs(X))]
    return eigh_tridiagonal(diag, off, eigvals_only=True, select='i', select_range=(0, 0))[0]


def ballooning_stable(coeffs, nturns=None, theta_k=0.0):
    r'''! Stability of a flux surface at a single ballooning angle, without computing an eigenvalue

    False if the surface is Mercier unstable. Otherwise the (mass-independent) stiffness matrix is positive definite if and
    only if the lowest eigenvalue of @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_eigenvalue "ballooning_eigenvalue"
    is positive, which a single \f$ L D L^T \f$ factorization (LAPACK `dpttrf`) tests in \f$ O(N) \f$ operations.

    @note A surface that is stable at one angle may be unstable at others, so scan \f$ \theta_k \f$ over \f$ 2 \pi \f$ before
    calling it stable, in particular above the first stability boundary

    @param coeffs Surface coefficients from @ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_surface "ballooning_surface"
    @param nturns Number of poloidal turns on each side of \f$ u = 0 \f$ (default: set from the shear, between 5 and 200)
    @param theta_k Ballooning angle \f$ \theta_k \f$ [rad] (shifts \f$ \Lambda \rightarrow \Lambda - \Lambda_s \theta_k \f$)
    @result True if no instability was found at this angle (raises ValueError if the matrix is non-finite)
    '''
    diag, off, _, _, D_I = _ballooning_matrix(coeffs, nturns, theta_k, mass=False)
    return bool(D_I <= 0.0 and dpttrf(diag, off)[2] == 0)


def compute_ballooning_stability(equil, psi=None, npsi=20, psi_pad=0.02, ntheta=256, nturns=None, theta_k=None, rho=None, eigenvalues=True):
    r'''! Infinite-n ideal MHD ballooning stability on a set of flux surfaces

    `stable` means that no instability was found at any of the angles in `theta_k`. See "Limits of the model and how an
    instability can be missed" in @ref OpenFUSIONToolkit.TokaMaker.ballooning "ballooning" before relying on it.

    @param equil TokaMaker equilibrium (or @ref TokaMaker.TokaMaker "TokaMaker" object)
    @param psi Explicit sampling locations in \f$ \hat{\psi} \f$
    @param npsi Number of points for uniform sampling (ignored if `psi` is not None)
    @param psi_pad End padding (axis and edge) for uniform sampling (ignored if `psi` is not None)
    @param ntheta Number of poloidal points per turn (at least 8)
    @param nturns Number of poloidal turns on each side of the outboard midplane (default: set from the shear on each surface,
    between 5 and 200)
    @param theta_k Ballooning angles to scan [rad] (default: 16 uniform angles over \f$ 2 \pi \f$). Testing only 0 is faster, but
    can report unstable surfaces as stable
    @param rho Mass density [kg/m^3], scalar or callable of \f$ \hat{\psi} \f$, to convert eigenvalues to growth rates
    @param eigenvalues Compute eigenvalues; if False, only test stability with a single factorization per surface and
    angle (@ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_stable "ballooning_stable"), returning `lambda` and `theta_k`
    as NaN and no `gamma`
    @result Dictionary with `psi_N`, `q` (\f$ |q| \f$), `dq/dpsi` (\f$ d|q|/d\psi \f$ [1/(Wb/rad)], negative for ordinary shear with
    \f$ I_p > 0 \f$), `D_I` (Mercier index, unstable if positive), `lambda` (lowest \f$ -\mu_0 \rho \gamma^2 \f$ over all angles
    [T^2/m^2]), `theta_k` (angle of the lowest eigenvalue, meaningful only where unstable), `stable`, `valid` and, if `rho` is
    given (and `eigenvalues`), `gamma` [1/s] (0 where `lambda` is positive, including Mercier unstable surfaces whose growth is
    too slow to resolve). Surfaces that could not be evaluated (eg. failed trace) give a warning and have `valid` and `stable`
    False and all other values NaN, so unstable surfaces are `valid & ~stable`
    '''
    # Check settings here, as errors raised for individual surfaces below only mark them as failed
    _check_int('ntheta', ntheta, 8)
    if nturns is not None:
        _check_int('nturns', nturns, 1)
    if psi is None:
        psi = numpy.linspace(psi_pad, 1.0-psi_pad, npsi)
    psi = numpy.atleast_1d(numpy.asarray(psi, dtype=numpy.float64))
    if theta_k is None:
        theta_k = numpy.linspace(-numpy.pi, numpy.pi, 16, endpoint=False)
    theta_k = numpy.atleast_1d(numpy.asarray(theta_k, dtype=numpy.float64))
    if theta_k.ndim != 1 or theta_k.shape[0] == 0 or not numpy.all(numpy.isfinite(theta_k)):
        raise ValueError('"theta_k" must be a non-empty 1D set of finite angles')
    grad_eval = equil.get_field_eval('dPSI')
    q, dqdpsi, D_I, eigs, thk = numpy.full((5,)+psi.shape, numpy.nan)
    stable = numpy.zeros(psi.shape, dtype=bool)
    valid = numpy.zeros(psi.shape, dtype=bool)
    errors = []
    unresolved = []
    for i, psi_N in enumerate(psi):
        try:
            coeffs = ballooning_surface(equil, psi_N, ntheta=ntheta, grad_eval=grad_eval)
            if eigenvalues:
                vals = [ballooning_eigenvalue(coeffs, nturns=nturns, theta_k=th) for th in theta_k]
                j = numpy.argmin(vals)
                eigs[i] = vals[j]
                thk[i] = theta_k[j]
                stable[i] = vals[j] > 0.0 and ballooning_mercier(coeffs) <= 0.0
            else:
                stable[i] = all(ballooning_stable(coeffs, nturns=nturns, theta_k=th) for th in theta_k)
        except (ValueError, numpy.linalg.LinAlgError) as err: # Keep results for the other surfaces
            errors.append('psi_N = {0:.6g}: {1}'.format(psi_N, err))
            continue
        q[i] = coeffs['q']
        dqdpsi[i] = coeffs['dqdpsi']
        D_I[i] = ballooning_mercier(coeffs)
        valid[i] = True
        if stable[i] and nturns is None and not _default_turns(coeffs)[1]:
            unresolved.append('{0:.6g}'.format(psi_N))
    if errors:
        warn('Ballooning stability could not be evaluated on {0} of {1} surfaces:\n  {2}'.format(len(errors),
            psi.shape[0], '\n  '.join(errors)))
    if unresolved:
        warn('No instability found, but one could be missed because the magnetic shear is too low at psi_N = {0}'.format(
            ', '.join(unresolved)))
    results = {'psi_N': psi, 'q': q, 'dq/dpsi': dqdpsi, 'D_I': D_I, 'lambda': eigs, 'theta_k': thk, 'stable': stable, 'valid': valid}
    if rho is not None and eigenvalues:
        rho_vals = rho(psi) if callable(rho) else rho*numpy.ones(psi.shape)
        results['gamma'] = numpy.sqrt(numpy.maximum(-eigs, 0.0)/(mu0*rho_vals))
    return results
