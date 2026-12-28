#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: time-dependent setup and wall-mode circuits for a mesh with coils but no conducting regions
import pytest
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain


def run_td_noconductor_case(case,mp_q):
    # Build mesh with coils but no conducting regions
    gs_mesh = gs_Domain(rextent=1.0,zextents=[0.0,1.0])
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('coil1',0.1,'coil')
    gs_mesh.define_region('coil2',0.1,'coil')
    gs_mesh.add_rectangle(0.4,0.4,0.2,0.2,'plasma')
    gs_mesh.add_rectangle(0.8,0.8,0.1,0.1,'coil1')
    gs_mesh.add_rectangle(0.8,0.4,0.1,0.1,'coil2')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    coil_dict = gs_mesh.get_coils()
    cond_dict = gs_mesh.get_conductors()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2)
    mygs.set_coil_currents({'COIL1': 1.E3})
    mygs.vac_solve()
    if case.startswith('vcoil'):
        mygs.set_vcoils({'COIL2': 1.E-3})
    if case == 'vcoil_pre_no_opoint':
        # Without an O-point there is no plasma and the limiter point is never set
        mygs.set_psi(1.E-3*mygs.r[:,1])
    try:
        if case.startswith('wall'):
            from OpenFUSIONToolkit.TokaMaker.util import WallModeCircuit
            mygs.settings.mirror_mode = (case == 'wall_mirror')
            WallModeCircuit(mygs,2)
        else:
            # 'vcoil_pre*': plasma terms in the preconditioner, set up twice to also replace (delete) its operator
            pre_plasma = case.startswith('vcoil_pre')
            for _ in range(1+pre_plasma):
                mygs.setup_td(1.E-3,1.E-13,1.E-11,pre_plasma=pre_plasma)
            if case.startswith('vcoil'):
                mygs.step_td(0.0,1.E-3)
    except Exception as e:
        mp_q.put(str(e))
        oftpy_dump_cov()
        return
    mp_q.put('')
    oftpy_dump_cov()


@pytest.mark.coverage
def test_td_no_conductors():
    '''Time-dependent setup on a mesh with coils but no conducting regions or voltage-driven coils raises a clear
    error'''
    result = mp_run(run_td_noconductor_case,('td',))
    assert result is not None
    assert 'requires at least one conducting region' in result


@pytest.mark.coverage
@pytest.mark.parametrize('pre_plasma', (False, True))
def test_td_vcoil_only(pre_plasma):
    '''A voltage-driven coil is enough conducting structure for time-dependent setup and a time step to succeed, with
    and without plasma terms in the preconditioner'''
    result = mp_run(run_td_noconductor_case,('vcoil_pre' if pre_plasma else 'vcoil',))
    assert result == ''


@pytest.mark.coverage
def test_td_pre_plasma_no_opoint():
    '''Plasma terms in the preconditioner are skipped if there is no plasma, here for a flux without an O-point

    Without this the preconditioner reads invalid nodes, which only fails reliably with array bounds checks'''
    result = mp_run(run_td_noconductor_case,('vcoil_pre_no_opoint',))
    assert result == ''


@pytest.mark.coverage
def test_wall_circuit_unsupported():
    '''A wall-mode circuit (WallModeCircuit) needs conducting regions and is not available in mirror mode'''
    result = mp_run(run_td_noconductor_case,('wall',))
    assert result == 'No conducting regions'
    result = mp_run(run_td_noconductor_case,('wall_mirror',))
    assert result == 'Mirror mode not supported'
