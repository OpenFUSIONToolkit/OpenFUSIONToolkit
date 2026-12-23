#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: coupled TokaMaker+MUG (MUGToksim) evolution of the ITER case with MHD in part of the mesh
import pytest
import numpy as np
from tokamaker_testing import mp_run, validate_dict, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import MUGToksim

# MHD properties of the inner vacuum vessel (VV1) in each case. 'solid' is heavy and viscous enough that it cannot move
MHD_REGIONS = {
    'none': {},
    'solid': {'VV1': {'density': 1.E13, 'viscosity': 1.E13}},
    'liquid': {'VV1': {'density': 9.8E3, 'viscosity': 1.E-3}}
}


def run_mugtok_case(case,mp_q):
    dt = 1.E-2
    nsteps = 2
    create_ITER_mesh(1.0)
    mygs = setup_ITER_gs(OFT_env(nthreads=-1),2)
    set_ITER_constraints(mygs)
    eq0, _ = solve_ITER_eq(mygs)
    psi0 = mygs.get_psi(False)
    # Drive the evolution with a 5% step in one PF coil current
    currents = dict(mygs.get_coil_currents()[0])
    currents['PF1'] *= 1.05
    # Reference evolution with TokaMaker alone, where all conductors are solid
    mygs.setup_td(dt,1.E-13,1.E-11)
    sim_time = 0.0
    for _ in range(nsteps):
        sim_time, _, _, _, nretry = mygs.step_td(sim_time,dt,coil_currents=currents)
        assert nretry == 0
    psi_td = mygs.get_psi(False)
    # Coupled evolution from the same equilibrium
    mygs.replace_eq(eq0)
    assert np.allclose(mygs.get_psi(False),psi0,rtol=0.0,atol=1.E-12)
    sim = MUGToksim(mygs)
    sim.setup(dt,3.E-8,3.E-6,MHD_REGIONS[case])
    sim_time = 0.0
    lin_its = []
    for _ in range(nsteps):
        sim_time, _, _, nlin, nretry = sim.step(sim_time,dt,coil_currents=currents)
        assert nretry == 0
        lin_its.append(nlin)
    _, vel = sim.get_field('velocity')
    _, F = sim.get_field('F')
    vv_nodes = np.zeros((mygs.np,),dtype=bool)
    vv_nodes[np.unique(sim.lc[sim.reg == mygs._cond_dict['VV1']['reg_id']])] = True
    mp_q.put([{
        'psi_err': np.linalg.norm(mygs.get_psi(False)-psi_td)/np.linalg.norm(psi_td-psi0),
        'vel_max': np.max(np.abs(vel)),
        'vel_max_outside': np.max(np.abs(vel[~vv_nodes])),
        'vel_norm': np.linalg.norm(vel),
        'F_err': np.max(np.abs(F-5.3*6.2))/(5.3*6.2),
        'lin_its': lin_its
    }])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize('case', ('none', 'solid', 'liquid'))
def test_mugtok_ITER(case):
    '''ITER equilibrium responding to a step in one PF coil current, evolved with MUGToksim and compared to TokaMaker

    Velocity and pressure are fixed outside the MHD region, so most (or, without an MHD region, all) of their Jacobian
    rows hold only a diagonal entry. Without an MHD region, or with one that cannot move, the change in flux must match
    `step_td()`. A liquid inner vessel must also flow, with a velocity matching a stored result.'''
    result = mp_run(run_mugtok_case,(case,),timeout=120)
    assert result is not None
    print(result)
    # Relative to the change in flux over two time steps; differences are 1E-4 to 8E-4, set by the solver tolerances
    assert result[0]['psi_err'] < 2.E-3
    # Nothing drives toroidal field changes, except the slow liquid flow (relative change of 1E-4)
    assert result[0]['F_err'] < (3.E-4 if case == 'liquid' else 2.E-5)
    assert result[0]['vel_max_outside'] == 0.0
    # The Jacobian is only the preconditioner here, so errors in it show up as extra linear iterations. Without MHD step 1
    # takes 14, and step 2 takes 5 to 12 in all cases. With MHD the count for step 1 is very sensitive to round-off (80 to
    # 550 for changes of 1E-12 in the coil current or between platforms), so that bound only catches a stalled solver
    assert result[0]['lin_its'][0] < (30 if case == 'none' else 1500)
    assert result[0]['lin_its'][1] < 25
    if case == 'none':
        assert result[0]['vel_max'] == 0.0
    elif case == 'solid':
        assert result[0]['vel_max'] < 1.E-10
    else:
        assert validate_dict(result,{'vel_norm': 1.52387E-1})
