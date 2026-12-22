#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: fixed-boundary spheromak equilibrium (analytic Bessel-function eigenmode)
import pytest
import numpy as np
from tokamaker_testing import mp_run, validate_errors, build_sph_solver, spheromak_psi
from OpenFUSIONToolkit._interface import oftpy_dump_cov


def run_sph_case(mesh_resolution,fe_order,axis_regularity,mp_q):
    # Force-free with FF' linear in psi, so the equilibrium is an eigenmode of Delta*
    mygs, _, _ = build_sph_solver(fe_order,mesh_resolution=mesh_resolution,axis_regularity=axis_regularity)
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    psi_TM = mygs.get_psi(False)
    psi_eig_TM = spheromak_psi(mygs.r[:,0], mygs.r[:,1],1.0,1.0)
    # The eigenmode amplitude is arbitrary, so project onto the analytic mode before comparing
    psi_TM /= psi_TM.dot(psi_eig_TM)/psi_eig_TM.dot(psi_eig_TM)
    psi_err = np.linalg.norm(psi_TM-psi_eig_TM)/np.linalg.norm(psi_eig_TM)
    mp_q.put([psi_err])
    oftpy_dump_cov()


# Order and `axis_regularity` cases: order 2 with the default (off) only, higher orders with both settings
SPH_CASES = ((2,False),(3,False),(3,True),(4,False),(4,True))


def validate_sph(results,psi_err_exp):
    return validate_errors(results,(psi_err_exp,),('psi',))


@pytest.mark.coverage
@pytest.mark.parametrize("order,axis_regularity", SPH_CASES)
def test_spheromak_h1(order,axis_regularity):
    '''Fixed-boundary force-free spheromak in a square cylindrical domain on the coarsest mesh: the relative flux
    error against the analytic Bessel-function eigenmode must not exceed its recorded value.

    Reference: C. Hansen et al., Comput. Phys. Commun. 298, 109111 (2024), Sec. 4.1.1.
    '''
    errs = {(2,False): 2.039674417912789e-05,
            (3,False): 5.103597862537552e-07, (3,True): 5.32099481241787e-07,
            (4,False): 8.088772274705608e-09, (4,True): 8.182981545622264e-09}
    results = mp_run(run_sph_case,(0.05,order,axis_regularity))
    assert validate_sph(results,errs[(order,axis_regularity)])


@pytest.mark.parametrize("order,axis_regularity", SPH_CASES)
def test_spheromak_h2(order,axis_regularity):
    '''Spheromak eigenmode with the mesh size halved, checking convergence with resolution and element order'''
    errs = {(2,False): 2.5203856661960034e-06,
            (3,False): 3.279268054674832e-08, (3,True): 3.4358808093333226e-08,
            (4,False): 2.5185712724779513e-10, (4,True): 2.54615902174623e-10}
    results = mp_run(run_sph_case,(0.05/2.0,order,axis_regularity))
    assert validate_sph(results,errs[(order,axis_regularity)])


@pytest.mark.slow
@pytest.mark.parametrize("order,axis_regularity", SPH_CASES)
def test_spheromak_h3(order,axis_regularity):
    '''Spheromak eigenmode with the mesh size quartered, checking convergence with resolution and element order'''
    errs = {(2,False): 3.257155111957006e-07,
            (3,False): 2.090369020180253e-09, (3,True): 2.1403647889575244e-09,
            (4,False): 8.601148342547016e-12, (4,True): 8.489003679191966e-12}
    results = mp_run(run_sph_case,(0.05/4.0,order,axis_regularity))
    assert validate_sph(results,errs[(order,axis_regularity)])
