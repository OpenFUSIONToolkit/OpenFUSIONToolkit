#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: infinite-n ideal MHD ballooning stability
import warnings
import pytest
import numpy as np
from scipy.optimize import brentq
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.util import create_isoflux
from OpenFUSIONToolkit.TokaMaker import ballooning
from OpenFUSIONToolkit.TokaMaker.ballooning import (ballooning_eigenvalue, ballooning_scale_pressure, ballooning_stable,
    ballooning_surface, compute_ballooning_stability)


def salpha_coeffs(s, alpha, ntheta=128):
    '''Coefficients of the s-alpha model, (d/dt)[(1+L^2) dX/dt] + alpha (cos t + L sin t) X = 0 with L = s t - alpha sin t'''
    u = np.linspace(0.0, 2.0*np.pi, ntheta, endpoint=False)
    one = np.ones(ntheta)
    return {'u': u, 'Lambda': -alpha*np.sin(u), 'Lambda_s': s, 'P0': one, 'P2': one, 'M0': one, 'M2': one,
            'Q0': alpha*np.cos(u), 'Q1': alpha*np.sin(u)}


def test_ballooning_salpha():
    '''Eigensolver on the analytic s-alpha model: first stability boundary at s = 1 and second stability at large alpha.

    The reference (alpha = 0.6097) is from Newcomb zero-counting of a shooting solution over the same 40 turns.

    Reference: J. W. Connor, R. J. Hastie and J. B. Taylor, Phys. Rev. Lett. 40, 396 (1978).
    '''
    alpha_crit = brentq(lambda a: ballooning_eigenvalue(salpha_coeffs(1.0, a), nturns=40), 0.4, 1.0, xtol=1.E-6)
    assert abs(alpha_crit-0.6097) < 1.E-3
    assert ballooning_eigenvalue(salpha_coeffs(0.4, 0.8), nturns=20) < 0.0
    assert ballooning_eigenvalue(salpha_coeffs(0.4, 1.5), nturns=20) > 0.0
    # The single-factorization test switches at the same alpha
    assert ballooning_stable(salpha_coeffs(1.0, alpha_crit-1.E-4), nturns=40)
    assert not ballooning_stable(salpha_coeffs(1.0, alpha_crit+1.E-4), nturns=40)


class UntouchableEquilibrium:
    '''Stand-in equilibrium that fails if used, to check validation happens before any tracing'''
    def __getattr__(self, name):
        raise AssertionError('Equilibrium accessed ("{0}") before input validation'.format(name))


class WrappedEquilibrium:
    '''Passes everything through to an equilibrium, for overriding single methods'''
    def __init__(self, equil):
        self._equil = equil

    def __getattr__(self, name):
        return getattr(self._equil, name)


class ClosedTraceEquilibrium(WrappedEquilibrium):
    '''Adds a closing point to each traced surface, offset in angle and radius from the first point (as the field-line
    tracer can)'''
    def __init__(self, equil, dtheta, dr):
        super().__init__(equil)
        self._offset = (dtheta, dr)

    def trace_surf(self, psi):
        pts = self._equil.trace_surf(psi)
        dtheta, dr = self._offset
        minor_r = pts[0,0]-self._equil.o_point[0]
        return np.vstack((pts, pts[0,:]+[dr, dtheta*minor_r]))


class NaNGradientEquilibrium(WrappedEquilibrium):
    '''Makes one grad(psi) sample per evaluation NaN (as for a point off the mesh)'''
    def get_field_eval(self, field_type):
        field_eval = self._equil.get_field_eval(field_type)
        class NaNEval:
            def eval(self, pts):
                vals = field_eval.eval(pts)
                vals[3,:] = np.nan
                return vals
        return NaNEval()


@pytest.mark.parametrize("bad", (np.nan, np.inf))
def test_ballooning_nonfinite(bad):
    '''Both solver modes reject non-finite coefficients and ballooning angles instead of reporting a result
    (LAPACK's dpttrf can return success on non-finite input)'''
    coeffs = salpha_coeffs(1.0, 0.5)
    coeffs['Q0'][5] = bad
    for solver in (ballooning_eigenvalue, ballooning_stable):
        with pytest.raises(ValueError, match='Non-finite'):
            solver(coeffs)
        with pytest.raises(ValueError, match='Non-finite'):
            solver(salpha_coeffs(1.0, 0.5), theta_k=bad)


@pytest.mark.parametrize("theta_k", ([], [np.nan], [np.inf], [0.0, np.nan]))
@pytest.mark.parametrize("eigenvalues", (True, False))
def test_ballooning_bad_theta_k(theta_k, eigenvalues):
    '''Empty or non-finite ballooning angle scans are rejected before any surface is traced'''
    with pytest.raises(ValueError, match='theta_k'):
        compute_ballooning_stability(UntouchableEquilibrium(), psi=[0.5], theta_k=theta_k, eigenvalues=eigenvalues)


@pytest.mark.parametrize("name, bad", [("nturns", val) for val in (-1, 0, 2.5, np.nan)] +
                                      [("ntheta", val) for val in (-4, 0, 7, 100.5, np.nan)])
def test_ballooning_bad_resolution(name, bad):
    '''Invalid resolution settings fail the call, instead of marking every surface as failed'''
    for eigenvalues in (True, False):
        with pytest.raises(ValueError, match='"{0}" must be an integer'.format(name)):
            compute_ballooning_stability(UntouchableEquilibrium(), psi=[0.5], eigenvalues=eigenvalues, **{name: bad})
    if name == 'ntheta':
        with pytest.raises(ValueError, match='"ntheta" must be an integer'):
            ballooning_surface(UntouchableEquilibrium(), 0.5, ntheta=bad)
    else:
        for solver in (ballooning_eigenvalue, ballooning_stable):
            with pytest.raises(ValueError, match='"nturns" must be an integer'):
                solver(salpha_coeffs(1.0, 0.5), nturns=bad)


class LegacyLinAlgError(Exception):
    '''Stand-in for numpy.linalg.LinAlgError in older numpy versions, where it is not a ValueError'''


@pytest.mark.parametrize("legacy", (False, True))
def test_ballooning_failed_eigensolve(monkeypatch, legacy):
    '''An eigensolver failure on one surface of a scan does not lose the results for the others'''
    if legacy:
        monkeypatch.setattr(np.linalg, 'LinAlgError', LegacyLinAlgError)
    eigh = ballooning.eigh_tridiagonal
    calls = []
    fail = []

    def surface(equil, psi_N, **kwargs):
        return dict(salpha_coeffs(1.0, 0.8), q=1.0+psi_N, dqdpsi=1.0, psi_N=psi_N)

    def solver(*args, **kwargs):
        calls.append(1)
        if len(calls) in fail:
            raise np.linalg.LinAlgError('eigensolver did not converge')
        return eigh(*args, **kwargs)

    class DummyEquilibrium:
        def get_field_eval(self, field_type):
            return None

    monkeypatch.setattr(ballooning, 'ballooning_surface', surface)
    monkeypatch.setattr(ballooning, 'eigh_tridiagonal', solver)
    psi = [0.3, 0.5, 0.7]
    ref = compute_ballooning_stability(DummyEquilibrium(), psi=psi, rho=1.E-7)
    assert np.all(ref['valid']) and np.all(ref['gamma'] > 0.0)
    calls.clear()
    fail.append(2)
    with pytest.warns(UserWarning, match='1 of 3 surfaces') as caught:
        results = compute_ballooning_stability(DummyEquilibrium(), psi=psi, rho=1.E-7)
    assert len(caught) == 1 and 'psi_N = 0.5: eigensolver did not converge' in str(caught[0].message)
    assert np.array_equal(results['valid'], [True, False, True])
    assert not results['stable'][1]
    for key in ('q', 'dq/dpsi', 'lambda', 'theta_k', 'gamma'):
        assert np.isnan(results[key][1])
        assert np.array_equal(results[key][[0,2]], ref[key][[0,2]])


def run_ballooning_case(mp_q):
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma', 0.015, 'plasma')
    gs_mesh.add_polygon(create_isoflux(80, 0.42, 0.0, 0.15, 1.4, 0.4), 'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=0.10752)
    mygs.set_targets(Ip=120.E3, Ip_ratio=1.0)
    mygs.init_psi()
    mygs.solve()
    psi = np.array([0.3, 0.55, 0.7, 0.9])
    results = compute_ballooning_stability(mygs, psi=psi, rho=1.E-7)
    results['stable_single'] = compute_ballooning_stability(mygs, psi=psi, eigenvalues=False)['stable']
    # Reference q and dq/dpsi from the q-profile
    dpsi = mygs.psinorm_to_absolute(1.0)-mygs.psinorm_to_absolute(0.0)
    h = 1.E-3
    _, q, _, _, _, _ = mygs.get_q(psi=np.r_[psi, psi-h, psi+h])
    n = psi.shape[0]
    results['q_ref'] = q[:n]
    results['dq_ref'] = (q[2*n:]-q[n:2*n])/(2.0*h*dpsi)
    # Scaling p' holds dq/dpsi fixed
    results['dq_scaled'] = ballooning_surface(mygs, 0.7, pp_scale=3.0)['dqdpsi']
    # Scaling existing coefficients matches a new surface with p' scaled, and p' scalings compose
    coeffs = ballooning_surface(mygs, 0.7)
    results['scaled_pairs'] = []
    for scale in (0.0, 0.5, 3.0):
        surf = ballooning_surface(mygs, 0.7, pp_scale=scale)
        results['scaled_pairs'].append((surf, ballooning_scale_pressure(coeffs, scale)))
    results['scaled_pairs'].append((surf, ballooning_scale_pressure(ballooning_scale_pressure(coeffs, 1.5), 2.0)))
    results['lambda_scaled'] = ballooning_eigenvalue(surf)
    # Traced points must not change when another surface is traced
    pts = mygs.trace_surf(0.5)
    pts_copy = pts.copy()
    for psi_N in (0.3, 0.7, 0.9):
        mygs.trace_surf(psi_N)
    results['trace_kept'] = np.array_equal(pts, pts_copy)
    # Nonzero ballooning angles (the equilibrium is up-down symmetric, so +/- theta_k should agree)
    results['lambda_thk'] = [compute_ballooning_stability(mygs, psi=psi[:2], theta_k=th)['lambda'] for th in (0.5, -0.5)]
    # Independent convergence in poloidal resolution and number of turns
    coeffs = ballooning_surface(mygs, 0.55)
    lam0 = ballooning_eigenvalue(coeffs)
    results['conv_ntheta'] = ballooning_eigenvalue(ballooning_surface(mygs, 0.55, ntheta=512))/lam0-1.0
    results['conv_nturns'] = ballooning_eigenvalue(coeffs, nturns=20)/lam0-1.0
    # A closing point next to the first one must not change the result
    results['closed'] = [ballooning_eigenvalue(ballooning_surface(ClosedTraceEquilibrium(mygs, dtheta, dr), 0.55))/lam0-1.0
        for dtheta in (-1.E-17, 0.0, 1.E-9, -1.E-9) for dr in (0.0, 1.E-6)]
    # A non-finite grad(psi) sample must not give a result
    try:
        ballooning_surface(NaNGradientEquilibrium(mygs), 0.5)
        results['nan_error'] = None
    except ValueError as err:
        results['nan_error'] = str(err)
    # Failed surfaces (outside the plasma, or non-finite) are flagged without losing the others
    results['partial'] = []
    for equil, psi_test in ((mygs, [0.3, 1.05, 0.9]), (NaNGradientEquilibrium(mygs), [0.5])):
        for eigenvalues in (True, False):
            with warnings.catch_warnings(record=True) as caught:
                warnings.simplefilter('always')
                partial = compute_ballooning_stability(equil, psi=psi_test, rho=1.E-7, eigenvalues=eigenvalues)
            results['partial'].append((partial, [str(w.message) for w in caught]))
    # Reversed toroidal field
    mygs.reset()
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=-0.10752)
    mygs.set_targets(Ip=120.E3, Ip_ratio=1.0)
    mygs.init_psi()
    mygs.solve()
    results['reversed'] = compute_ballooning_stability(mygs, psi=psi)
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ballooning_equilibrium():
    '''Ballooning stability of a shaped, high beta_p fixed-boundary equilibrium with q < 1: the core is
    (Mercier-like) unstable and the edge stable; q and dq/dpsi agree with the q-profile. Also checks nonzero
    ballooning angles, convergence in ntheta and nturns, insensitivity to a closing point in the traced surface,
    flagging of failed surfaces, and invariance under reversal of the toroidal field.
    '''
    results = mp_run(run_ballooning_case, ())
    assert results is not None
    assert np.allclose(results['q'], results['q_ref'], rtol=1.E-4)
    assert np.allclose(results['dq/dpsi'], results['dq_ref'], rtol=2.E-2)
    assert abs(results['dq_scaled']/results['dq/dpsi'][2]-1.0) < 1.E-10
    for surf, scaled in results['scaled_pairs']:
        assert surf.keys() == scaled.keys()
        for key, val in surf.items():
            assert np.allclose(scaled[key], val, rtol=1.E-10, atol=1.E-10*np.max(np.abs(val)))
    assert abs(results['lambda_scaled']/(-1.0173)-1.0) < 1.E-2
    assert results['trace_kept']
    assert np.array_equal(results['stable'], [False, False, True, True])
    assert np.array_equal(results['stable_single'], results['stable'])
    lam_exp = [-0.39484, -0.081513]
    assert np.allclose(results['lambda'][:2], lam_exp, rtol=1.E-2)
    assert np.allclose(results['gamma'], np.sqrt(np.maximum(-results['lambda'], 0.0)/(4.E-7*np.pi*1.E-7)))
    lam_p, lam_m = results['lambda_thk']
    assert np.allclose(lam_p, lam_m, rtol=2.E-2)
    assert np.all(results['lambda'][:2] < lam_p)
    assert abs(results['conv_ntheta']) < 2.E-3
    assert abs(results['conv_nturns']) < 1.E-6
    assert np.all(results['valid'])
    assert np.allclose(results['closed'], 0.0, atol=1.E-6)
    assert results['nan_error'] is not None and 'Non-finite' in results['nan_error'] and 'psi_N = 0.5' in results['nan_error']
    # Surface outside the plasma: flagged and NaN, with the other surfaces unchanged
    for eigenvalues, (partial, messages) in zip((True, False), results['partial'][:2]):
        assert len(messages) == 1 and '1 of 3 surfaces' in messages[0] and 'psi_N = 1.05' in messages[0]
        assert np.array_equal(partial['valid'], [True, False, True])
        assert np.array_equal(partial['stable'], [False, False, True])
        for key in ('q', 'dq/dpsi') + (('lambda', 'gamma') if eigenvalues else ()):
            assert np.isnan(partial[key][1])
            assert np.allclose(partial[key][[0,2]], results[key][[0,3]], rtol=1.E-10)
    # Non-finite coefficients: no surface may be reported as stable
    for partial, messages in results['partial'][2:]:
        assert len(messages) == 1 and 'Non-finite' in messages[0]
        assert not partial['valid'][0] and not partial['stable'][0] and np.isnan(partial['q'][0])
    for key in ('lambda', 'q', 'dq/dpsi'):
        assert np.allclose(results['reversed'][key], results[key], rtol=1.E-8)
    assert np.array_equal(results['reversed']['stable'], results['stable'])
