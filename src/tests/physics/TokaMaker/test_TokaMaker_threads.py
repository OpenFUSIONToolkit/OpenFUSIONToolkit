#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: results are bitwise identical for any number of OpenMP threads
import numpy as np
import pytest
from tokamaker_testing import mp_run, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq
from oft_testing import thread_repro_env, skip_if_threaded_lu
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov


def run_ITER_threads_case(nthreads,mp_q):
    # ITER equilibrium solve followed by a few time steps, with all outputs returned for comparison
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=nthreads)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs)
    try:
        EQ_obj, nl_its = solve_ITER_eq(mygs)
    except ValueError:
        mp_q.put(None)
        return
    results = {'np': mygs.np, 'nl_its': nl_its, 'psi_eq': mygs.get_psi(False)}
    coil_currents, _ = mygs.get_coil_currents()
    results['coil_currents'] = np.array([coil_currents[key] for key in sorted(coil_currents)])
    stats = EQ_obj.get_stats(li_normalization='ITER')
    results['stats'] = np.array([stats[key] for key in sorted(stats) if np.isscalar(stats[key])],dtype=float)
    results['Lmat'] = mygs.get_coil_Lmat()
    # Time steps (Krylov solves with dot products, plasma and wall sources)
    mygs.set_saddles(None)
    mygs.set_isoflux(None)
    dt = 1.E-3
    mygs.setup_td(dt,1.E-13,1.E-11)
    sim_time = 0.0
    psi_td = []
    lin_its = []
    for _ in range(3):
        sim_time, _, _, lin_it, _ = mygs.step_td(sim_time,dt)
        psi_td.append(mygs.get_psi(False))
        lin_its.append(lin_it)
    results['psi_td'] = np.array(psi_td)
    results['lin_its'] = np.array(lin_its)
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_thread_repeatability():
    '''An ITER equilibrium and subsequent time steps are bitwise identical for 1, 2 and 4 threads'''
    skip_if_threaded_lu()
    results = []
    with thread_repro_env():
        for nthreads in (1,2,4):
            result = mp_run(run_ITER_threads_case,(nthreads,),timeout=120)
            assert result is not None
            results.append(result[0])
    # Vectors must be long enough to use several reduction chunks (oft_red_chunk = 2048)
    assert results[0]['np'] > 3*2048
    for result in results[1:]:
        for key, value in results[0].items():
            assert np.array_equal(result[key],value), 'Mismatch in "{0}"'.format(key)
