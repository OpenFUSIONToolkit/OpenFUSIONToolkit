#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: infinite-n ideal MHD ballooning stability
import pytest
import numpy as np
from scipy.optimize import brentq
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.util import create_isoflux
from OpenFUSIONToolkit.TokaMaker.ballooning import (ballooning_eigenvalue, ballooning_stable, ballooning_surface,
    compute_ballooning_stability)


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
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ballooning_equilibrium():
    '''Ballooning stability of a shaped, high beta_p fixed-boundary equilibrium with q < 1: the core is
    (Mercier-like) unstable and the edge stable; q and dq/dpsi agree with the q-profile.
    '''
    results = mp_run(run_ballooning_case, ())
    assert results is not None
    assert np.allclose(results['q'], results['q_ref'], rtol=1.E-4)
    assert np.allclose(results['dq/dpsi'], results['dq_ref'], rtol=2.E-2)
    assert abs(results['dq_scaled']/results['dq/dpsi'][2]-1.0) < 1.E-10
    assert np.array_equal(results['stable'], [False, False, True, True])
    assert np.array_equal(results['stable_single'], results['stable'])
    lam_exp = [-0.39484, -0.081513]
    assert np.allclose(results['lambda'][:2], lam_exp, rtol=1.E-2)
    assert np.allclose(results['gamma'], np.sqrt(np.maximum(-results['lambda'], 0.0)/(4.E-7*np.pi*1.E-7)))
