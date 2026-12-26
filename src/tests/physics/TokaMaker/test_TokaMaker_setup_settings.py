#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: setup-only settings cannot be changed after setup_model(), but can after reset()
import os
import re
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
LIM_FILE = 'setup_settings_limiters.dat'
# New value for each setup-only setting (all differ from the defaults used for the first setup)
SETUP_ONLY = {
    'free_boundary': False,
    'lim_zmax': 0.5,
    'limiter_file': LIM_FILE,
    'dipole_mode': True,
    'mirror_mode': True,
}


def capture_error(results,key,fun,*args):
    # Record the type and message of the exception raised by fun(*args), or None if nothing is raised
    try:
        fun(*args)
    except Exception as e:
        results[key] = (type(e).__name__, str(e))
        return
    results[key] = None


def try_settings(mygs,results,key,new_vals):
    # Apply new_vals, record the result of update_settings(), then restore the old values and
    # record whether update_settings() accepts them again (it should, if nothing was stored)
    old_vals = {name: getattr(mygs.settings,name) for name in new_vals}
    for name, val in new_vals.items():
        setattr(mygs.settings,name,val)
    capture_error(results,key,mygs.update_settings)
    for name, val in old_vals.items():
        setattr(mygs.settings,name,val)
    capture_error(results,key+'_restored',mygs.update_settings)


def run_setup_settings_case(mp_q):
    with open(LIM_FILE,'w') as fid:
        fid.write('{0}\n'.format(WHAM_LIM_PT.shape[0]))
        for pt in WHAM_LIM_PT:
            fid.write('{0:.8E} {1:.8E}\n'.format(pt[0],pt[1]))
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    results = {}
    mesh_pts,mesh_lc,mesh_reg,coil_dict,cond_dict = load_gs_mesh('WHAM_mesh.h5')
    # First model: default settings (free boundary, mesh limiters, no limiter file)
    mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2)
    # Re-sending unchanged settings is allowed
    capture_error(results,'unchanged',mygs.update_settings)
    # Each setup-only setting is rejected on its own
    for name, val in SETUP_ONLY.items():
        try_settings(mygs,results,name,{name: val})
    # Several at once are all named, and other settings in the same call are not applied
    try_settings(mygs,results,'multiple',{'mirror_mode': True, 'lim_zmax': 0.5, 'nl_tol': 1.E-8})
    # Other settings can still be changed after setup
    try_settings(mygs,results,'changeable',{'mode': 1, 'lcfs_rule': 1, 'rmin': 0.01, 'nl_tol': 1.E-7, 'maxits': 50,
                                            'aa_depth': 5})
    # Anderson acceleration depth must be an integer from 0 to the compiled maximum (`gs_aa_max_depth`, 10 by default),
    # which the library names when rejecting a larger depth
    try_settings(mygs,results,'aa_depth_large',{'aa_depth': 2**31-1})
    match = re.search(r'must be between 0 and (\d+)', results['aa_depth_large'][1]) if results['aa_depth_large'] else None
    results['aa_depth_limit'] = int(match.group(1)) if match else None
    if match:
        try_settings(mygs,results,'aa_depth_max',{'aa_depth': results['aa_depth_limit']})
        try_settings(mygs,results,'aa_depth_over',{'aa_depth': results['aa_depth_limit']+1})
    for val in (-1, 2.5, True, 2**31):
        try_settings(mygs,results,'aa_depth_{0}'.format(val),{'aa_depth': val})
    # After reset() a new setup uses new values (mirror mode with the limiter point from a file)
    mygs.reset()
    mygs.settings.mirror_mode = True
    mygs.settings.limiter_file = LIM_FILE
    mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2)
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
    results['W'] = mygs.get_stats()['W_MHD']
    # Setup-only settings are again fixed for the new model
    try_settings(mygs,results,'mirror_off',{'mirror_mode': False, 'limiter_file': None})
    os.remove(LIM_FILE)
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_setup_only_settings():
    '''Changing a setup-only setting after setup_model() raises an error naming it, and reset() allows new values'''
    results = mp_run(run_setup_settings_case,(),timeout=120)
    assert results is not None
    assert results['unchanged'] is None
    # Rejected changes name the setting, and the rejected call stores nothing (restoring the old value is accepted)
    for name in list(SETUP_ONLY) + ['multiple','mirror_off']:
        assert results[name] is not None, name
        assert 'cannot be changed after setup_model()' in results[name][1], name
        assert results[name+'_restored'] is None, name
    for name in SETUP_ONLY:
        assert '"{0}"'.format(name) in results[name][1], name
        for other in SETUP_ONLY:
            if other != name:
                assert '"{0}"'.format(other) not in results[name][1], (name, other)
    assert '"lim_zmax", "mirror_mode"' in results['multiple'][1]
    assert 'nl_tol' not in results['multiple'][1]
    assert '"mirror_mode"' in results['mirror_off'][1]
    assert '"limiter_file"' in results['mirror_off'][1]
    # Settings that are not setup-only can be changed
    assert results['changeable'] is None
    assert results['changeable_restored'] is None
    assert results['aa_depth_limit'] is not None, results['aa_depth_large']
    assert results['aa_depth_limit'] >= 5
    assert results['aa_depth_max'] is None
    for val in (-1, 2.5, True, 2**31):
        key = 'aa_depth_{0}'.format(val)
        assert results[key] is not None, key
        assert results[key][0] == 'ValueError', key
        assert 'aa_depth' in results[key][1], key
        assert results[key+'_restored'] is None, key
    # Depths past the compiled maximum are rejected by the library (like other errors from update_settings())
    assert results['aa_depth_over'] is not None
    assert results['aa_depth_over_restored'] is None
    # The new setup after reset() used mirror mode (no mesh limiters) and the point from the limiter file,
    # matching the WHAM limiter point test
    assert np.allclose(results['lim_point'],WHAM_LIM_PT[0])
    assert abs(results['Itor']-2.5259E4)/2.5259E4 < 1.E-3
    assert abs(results['W']-2.4642E2)/2.4642E2 < 1.E-3
