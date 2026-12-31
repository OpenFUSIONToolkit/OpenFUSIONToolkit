#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# Marklin tests: field interpolators require one scale factor for each computed eigenstate and vacuum field
import pytest
import numpy as np
from marklin_testing import mp_run
from OpenFUSIONToolkit._interface import oftpy_dump_cov


def run_factor_lengths(mp_q):
    '''Return the type and message of the error for each combination of factors (`None` if accepted), and A and B at
    a point for two single fields and for their sum'''
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.Marklin import Marklin
    taylor_solver = Marklin(OFT_env(nthreads=-1))
    taylor_solver.setup_model(mesh_file='torus_test.h5', grid_order=1, order=2, minlev=1)
    taylor_solver.compute_eig(2)
    taylor_solver.compute_vac(1,np.array([[1.0,0.0,0.0]]),np.array([[0.0,1.5,0.0]]))
    calls = {
        'a_short': lambda: taylor_solver.get_ainterp(np.r_[1.0]),
        'a_long': lambda: taylor_solver.get_ainterp(np.r_[1.0,0.0,0.0]),
        'a_2d': lambda: taylor_solver.get_ainterp(np.ones((2,1))),
        'b_short': lambda: taylor_solver.get_binterp(hmode_facs=np.r_[1.0]),
        'b_long': lambda: taylor_solver.get_binterp(hmode_facs=np.r_[1.0,0.0,0.0]),
        'b_vac_short': lambda: taylor_solver.get_binterp(vac_facs=np.zeros((0,))),
        'b_vac_long': lambda: taylor_solver.get_binterp(vac_facs=np.r_[1.0,0.0]),
        'b_both_short': lambda: taylor_solver.get_binterp(hmode_facs=np.r_[1.0],vac_facs=np.r_[1.0]),
        'valid_a': lambda: taylor_solver.get_ainterp(np.r_[1.0,0.0]),
        'valid_a_list': lambda: taylor_solver.get_ainterp([1,0]),
        'valid_b': lambda: taylor_solver.get_binterp(hmode_facs=np.r_[1.0,0.0]),
        'valid_b_vac': lambda: taylor_solver.get_binterp(vac_facs=np.r_[1.0]),
        'valid_b_both': lambda: taylor_solver.get_binterp(hmode_facs=np.r_[1.0,0.0],vac_facs=np.r_[1.0]),
    }
    errors = {}
    for name, call in calls.items():
        try:
            call()
        except Exception as e:
            errors[name] = (type(e).__name__, str(e))
        else:
            errors[name] = None
    # Each factor applies to its own field
    pt = np.r_[1.0,0.05,0.05]
    fields = [
        [taylor_solver.get_ainterp(facs).eval(pt) for facs in (np.r_[1.0,0.0],np.r_[0.0,1.0],np.r_[1.0,1.0])],
        [taylor_solver.get_binterp(facs).eval(pt) for facs in (np.r_[1.0,0.0],np.r_[0.0,1.0],np.r_[1.0,1.0])],
        [taylor_solver.get_binterp(*facs).eval(pt) for facs in
            ((np.r_[1.0,0.0],None),(None,np.r_[1.0]),(np.r_[1.0,0.0],np.r_[1.0]))],
    ]
    mp_q.put([errors, fields])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_marklin_factor_lengths():
    '''Factor arrays that are too short would be read out of bounds, so any wrong length raises a `ValueError`'''
    results = mp_run(run_factor_lengths,())
    assert results is not None, "FAILED: process died!"
    errors, fields = results
    for name, error in errors.items():
        if name.startswith('valid'):
            assert error is None, (name, error)
        else:
            assert error is not None, name
            assert error[0] == 'ValueError', (name, error)
            assert ('"vac_facs"' if 'vac' in name else '"hmode_facs"') in error[1], (name, error)
            assert 'must have one value for each' in error[1], (name, error)
    for field1, field2, both in fields:
        assert np.linalg.norm(field1) > 0.0 and np.linalg.norm(field2) > 0.0
        assert np.allclose(field1+field2,both,rtol=0.0,atol=1.E-6*np.linalg.norm(both))
