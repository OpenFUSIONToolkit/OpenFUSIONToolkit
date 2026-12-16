#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: user-specified limiter points (set_limiter_points) in mirror mode (WHAM)
import pytest
import numpy as np
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun

# WHAM limiter location used by the WHAM example (just inside the plasma region)
WHAM_LIM_PT = np.array([[0.0342,-0.761]])


def capture_error(results,key,fun,*args):
    # Record the type and message of the exception raised by fun(*args), or None if nothing is raised
    try:
        fun(*args)
    except Exception as e:
        results[key] = (type(e).__name__, str(e))
        return
    results[key] = None


def run_WHAM_limiter_case(mp_q):
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    results = {}
    mesh_pts,mesh_lc,mesh_reg,coil_dict,cond_dict = load_gs_mesh('WHAM_mesh.h5')
    # Limiter points cannot be set before the model is setup
    capture_error(results,'before_setup',mygs.set_limiter_points,WHAM_LIM_PT)
    mygs.settings.mirror_mode = True
    mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2)
    mygs.set_coil_currents({'mirror': -1.0, 'central': 0.0})
    mygs.set_profiles(pp_prof=create_power_flux_fun(40,4.0,1.0))
    mygs.set_targets(Ip=1.E-6)
    # Mirror mode has no mesh-based limiters, so initialization and solves require limiter points
    capture_error(results,'init_no_pts',mygs.init_psi)
    capture_error(results,'solve_no_pts',mygs.solve)
    # Invalid inputs are rejected without changing the stored points
    capture_error(results,'bad_shape',mygs.set_limiter_points,np.zeros((2,3)))
    capture_error(results,'non_finite',mygs.set_limiter_points,np.array([[np.nan,0.0]]))
    capture_error(results,'outside_mesh',mygs.set_limiter_points,np.array([WHAM_LIM_PT[0],[10.0,0.0]]))
    # Points must be in the plasma region: vacuum, coil, and just outside the wall (about 6 um)
    for key, pt in (('vacuum_pt',[0.3,1.5]),('coil_pt',[0.6,0.2]),('near_wall_pt',[0.03425,-0.761])):
        capture_error(results,key,mygs.set_limiter_points,np.array([pt]))
    capture_error(results,'init_after_bad',mygs.init_psi)
    # Valid limiter point: matches the WHAM example (isotropic pressure case)
    mygs.set_limiter_points(WHAM_LIM_PT)
    mygs.init_psi()
    mygs.alam = 0.0
    mygs.settings.nl_tol = 1.E-7
    mygs.update_settings()
    mygs.set_targets(pax=3.2E3)
    mygs.solve()
    results['lim_point'] = mygs.lim_point.tolist()
    results['Itor'] = mygs.get_stats()['Ip']
    results['W'] = mygs.get_stats()['W_MHD']
    # Removing all points makes the next solve fail again
    mygs.set_limiter_points(None)
    capture_error(results,'solve_cleared',mygs.solve)
    capture_error(results,'eig_td_cleared',mygs.eig_td)
    mp_q.put(results)
    oftpy_dump_cov()


def run_WHAM_limiter_file_case(lim_pt,mp_q):
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    results = {}
    mesh_pts,mesh_lc,mesh_reg,coil_dict,cond_dict = load_gs_mesh('WHAM_mesh.h5')
    with open('WHAM_limiter_test.txt','w') as fid:
        fid.write('1\n{0:.8E} {1:.8E}\n'.format(*lim_pt))
    mygs.settings.mirror_mode = True
    mygs.settings.limiter_file = 'WHAM_limiter_test.txt'
    # Points from "limiter_file" are checked during setup
    def setup():
        mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2)
    capture_error(results,'setup',setup)
    if results['setup'] is None:
        mygs.set_coil_currents({'mirror': -1.0, 'central': 0.0})
        mygs.set_profiles(pp_prof=create_power_flux_fun(40,4.0,1.0))
        mygs.set_targets(Ip=1.E-6)
        mygs.init_psi()
        mygs.alam = 0.0
        mygs.settings.nl_tol = 1.E-7
        mygs.update_settings()
        mygs.set_targets(pax=3.2E3)
        mygs.solve()
        results['lim_point'] = mygs.lim_point.tolist()
        results['Itor'] = mygs.get_stats()['Ip']
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_limiter_file_mirror():
    '''Points from limiter_file must also be in the plasma region, and are used like set_limiter_points'''
    # Just outside the wall (about 6 um), rejected at setup
    results = mp_run(run_WHAM_limiter_file_case,([0.03425,-0.761],),timeout=120)
    assert results is not None
    assert results['setup'] is not None
    assert 'from "limiter_file" is not in the plasma region' in results['setup'][1]
    # Same point as the WHAM example, matching the result with set_limiter_points
    results = mp_run(run_WHAM_limiter_file_case,(WHAM_LIM_PT[0].tolist(),),timeout=120)
    assert results is not None
    assert results['setup'] is None
    assert np.allclose(results['lim_point'],WHAM_LIM_PT[0])
    assert abs(results['Itor']-2.5259E4)/2.5259E4 < 1.E-3


@pytest.mark.coverage
def test_limiter_points_mirror():
    '''set_limiter_points sets the only limiters in mirror mode, with clear errors for misuse or missing points'''
    results = mp_run(run_WHAM_limiter_case,(),timeout=120)
    assert results is not None
    # Wrong call order
    assert results['before_setup'][0] == 'ValueError'
    assert 'after "setup_model"' in results['before_setup'][1]
    # No limiter points in mirror mode
    for key in ('init_no_pts','solve_no_pts','init_after_bad','solve_cleared'):
        assert results[key] is not None, key
        assert 'requires at least one limiter point' in results[key][1], key
    # Invalid points
    assert results['bad_shape'][0] == 'IndexError'
    assert results['non_finite'][0] == 'ValueError'
    assert results['outside_mesh'][0] == 'ValueError'
    assert 'outside the mesh' in results['outside_mesh'][1]
    for key in ('vacuum_pt','coil_pt','near_wall_pt'):
        assert results[key] is not None, key
        assert results[key][0] == 'ValueError', key
        assert 'not in the plasma region' in results[key][1], key
    # Linear stability also requires limiter points (unless ARPACK is unavailable, which is reported first)
    assert results['eig_td_cleared'] is not None
    assert ('requires at least one limiter point' in results['eig_td_cleared'][1]) or ('ARPACK' in results['eig_td_cleared'][1])
    # Equilibrium limited by the given point, matching the WHAM example
    assert np.allclose(results['lim_point'],WHAM_LIM_PT[0])
    assert abs(results['Itor']-2.5259E4)/2.5259E4 < 1.E-3
    assert abs(results['W']-2.4642E2)/2.4642E2 < 1.E-3
