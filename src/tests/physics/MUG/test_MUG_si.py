#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: opt-in semi-implicit velocity stabilization (xmhd_si, xmhd_si_sound,
# xmhd_si_full) for the 3-D mixed H(curl)+grad(H1) xMHD module (xmhd.F90).
import os
import pytest
from mug_testing import (
    test_dir, ALFVEN_TEMPLATE, alfven_setup, validate_alfven,
    sound_setup, validate_sound, read_results, validate_high_cfl_run,
    write_schur_xml, schur_mg_xml,
)
from oft_testing import run_OFT


SI_OPS_TEMPLATE = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc=F
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels=1
 nbase=1
 grid_order=1
/

&cube_options
 mesh_type=1
 ni=2,2,2
 rscale=1.,1.,1.
 shift=-0.5,-0.5,-0.5
 ref_per={ref_per}
/

&test_si_ops_options
 order={order}
 minlev={minlev}
 test_mode='{test_mode}'
 dt_test={dt_test}
/

&xmhd_options
 xmhd_jcb=T
 xmhd_advec=T
 xmhd_adv_den=T
 xmhd_adv_temp=T
 xmhd_hall=F
 xmhd_ohmic=F
 xmhd_visc_heat=F
 xmhd_upwind=F
 bbc='bc'
 vbc='all'
 nbc='d'
 tbc='d'
 dt={dt_test}
 eta=1.E-2
 nu_visc=1.E-2
 d_dens=1.E-2
 kappa_par=1.E-2
 kappa_perp=1.E-2
 mu_ion=2.
 te_factor=1.
 nsteps={nsteps}
 rst_freq={rst_freq}
 lin_tol=1.E-13
 nl_tol=1.E-6
 nclean=5000
 maxextrap=1
 ittarget=1000
 xmhd_mfnk=F
 xmhd_lin_bdf2=T
 xmhd_lin_euler_start=T
 xmhd_si={xmhd_si}
 xmhd_si_sound={xmhd_si_sound}
 xmhd_si_full=F
/
"""


#============================================================================
# Nonlinear Alfven wave: analytic, MFNK, SPD vs full, s=0.5 and s=1.0
@pytest.mark.parametrize("si_val,mf,si_full", (
    (0.5, False, False),
    (1.0, False, False),
    pytest.param(1.0, True, False, marks=pytest.mark.coverage),
    (1.0, False, True),
))
def test_alfven_si_nonlinear(si_val, mf, si_full):
    '''Nonlinear Alfven wave with xmhd_si > 0 under analytic and MFNK Newton, SPD and full forms.'''
    xml = write_schur_xml(schur_mg_xml(schur_type='ldu'))
    extra = ' xmhd_si={0}\n xmhd_si_full={1}\n'.format(si_val, 'T' if si_full else 'F')
    # At dt=8e-7 the O(dt^2) SI phase shift is ~2e-4, so errors stay close to the s=0 baseline
    berr_exp = 4.30E-02
    verr_exp = 2.15E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, mf=mf, xml=xml, extra_options=extra)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.parametrize("mf,petsc_flag", (
    (False, False),
    (True, False),
    pytest.param(False, True, marks=pytest.mark.coverage),
))
def test_alfven_si_mpi(mf, petsc_flag):
    '''Nonlinear Alfven wave with xmhd_si=1 and Block-Schur p-MG on 2 MPI ranks (native, MFNK, PETSc).'''
    xml = write_schur_xml(schur_mg_xml(schur_type='ldu'))
    berr_exp = 4.30E-02
    verr_exp = 2.15E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=mf, petsc=petsc_flag, xml=xml,
                        extra_options=' xmhd_si=1.0\n')
    assert validate_alfven(berr_exp, verr_exp)


#============================================================================
# Linearized Alfven wave: BDF2 and backward Euler, serial and 2-rank MPI
@pytest.mark.linear
@pytest.mark.parametrize("bdf2,mpi", (
    (True, False),
    (False, False),
    pytest.param(True, True, marks=pytest.mark.mpi),
))
def test_alfven_si_linear(bdf2, mpi):
    '''Linearized Alfven wave (xmhd_lin_run) with xmhd_si=1 under BDF2 and backward Euler.'''
    xml = write_schur_xml(schur_mg_xml(schur_type='ldu'))
    if bdf2:
        berr_exp = 4.30E-02
        verr_exp = 2.15E-02
    else:
        berr_exp = 5.75E-02
        verr_exp = 4.36E-02
    nlevels = 2 if mpi else 1
    minlev = 3 if mpi else 2
    assert alfven_setup('hcurl', 1, nlevels, 2, minlev, linear=True, bdf2=bdf2, xml=xml,
                        extra_options=' xmhd_si=1.0\n')
    assert validate_alfven(berr_exp, verr_exp, linear=True)


#============================================================================
# Sound wave: acoustic semi-implicit term (xmhd_si_sound), SPD/full, 1T/2T, NL & linear
@pytest.mark.parametrize("linear,si_full,two_temp", (
    (False, False, False),
    (False, True, False),
    pytest.param(False, False, True, marks=pytest.mark.coverage),
    pytest.param(True, False, False, marks=pytest.mark.linear),
))
def test_sound_si(linear, si_full, two_temp):
    '''Traveling sound wave with acoustic semi-implicit stabilization (xmhd_si_sound=1).'''
    xml = write_schur_xml(schur_mg_xml(schur_type='ldu'))
    extra = ' xmhd_si_sound=1.0\n xmhd_si_full={0}\n'.format('T' if si_full else 'F')
    # Tight bounds around measured O(dt^2)-shifted sound-wave errors
    if linear:
        nerr_exp = 2.56E-02
        terr_exp = 2.56E-02
        verr_exp = 2.47E-02
    else:
        nerr_exp = 2.17E-02
        terr_exp = 2.17E-02
        verr_exp = 2.06E-02
    assert sound_setup('hcurl', 1, 1, 2, 2, linear=linear, two_temp=two_temp, xml=xml, extra_options=extra)
    assert validate_sound(nerr_exp, terr_exp, verr_exp, linear=linear, two_temp=two_temp)


#============================================================================
# O(dt^2) temporal consistency check (order=3)
@pytest.mark.slow
def test_alfven_si_dt2_consistency():
    '''Verify O(dt^2) temporal consistency: halving dt reduces xmhd_si deviation from s=0 by ~4x.'''
    xml = write_schur_xml(schur_mg_xml(schur_type='ldu'))
    diffs = {}
    for dt_val, nsteps in ((1.0e-5, 10), (5.0e-6, 20)):
        assert alfven_setup('hcurl', 1, 1, 3, 2, '0,2,2', xml=xml,
                            dt=dt_val, nsteps=nsteps, rst_freq=nsteps, ittarget=1000)
        b0, v0 = read_results('alfven.results')
        assert alfven_setup('hcurl', 1, 1, 3, 2, '0,2,2', xml=xml,
                            dt=dt_val, nsteps=nsteps, rst_freq=nsteps, ittarget=1000,
                            extra_options=' xmhd_si=1.0\n')
        b1, v1 = read_results('alfven.results')
        diffs[nsteps] = (abs(b1 - b0), abs(v1 - v0))
    ratio_b = diffs[10][0] / diffs[20][0]
    ratio_v = diffs[10][1] / diffs[20][1]
    assert 3.0 < ratio_b < 5.0, "Expected ~4x O(dt^2) B-error reduction, got {0:.2f}x".format(ratio_b)
    assert 3.0 < ratio_v < 5.0, "Expected ~4x O(dt^2) V-error reduction, got {0:.2f}x".format(ratio_v)


#============================================================================
# High-CFL outer iteration reduction vs s=0
@pytest.mark.mpi
@pytest.mark.parametrize("linear", (
    pytest.param(True, marks=pytest.mark.linear),
    False,
))
def test_alfven_si_high_cfl_mpi(linear):
    '''High-CFL Alfven wave with Block-Schur p-MG on 2 MPI ranks: xmhd_si=1 cuts outer iterations sharply.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>4</its>
          <nrits>4</nrits>
          <pre type="block_jacobi">
            <nlocal>-1</nlocal>
            <solver type="ilu"></solver>
          </pre>
        </solver>
      </b_pre>
      <v_pre>
        <pre type="mg">
          <smoother direction="both">
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="add_schwarz">
                <overlap>1</overlap>
                <solver type="ilu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>4</its>
              <nrits>4</nrits>
              <pre type="add_schwarz">
                <overlap>1</overlap>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </v_pre>
    </pre>"""
    xml = write_schur_xml(body)
    mf = not linear
    # Match effective jac_dt = 5e-5 between linear (BE/BDF2) and nonlinear CN (dt/2)
    dt_val = 5.0e-5 if linear else 1.0e-4
    dt_str = '5.E-5' if linear else '1.E-4'
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', linear=linear, mf=mf, xml=xml,
                        dt=dt_str, nsteps=5, rst_freq=5, ittarget=1000,
                        extra_options=' gmres_maxits=400\n')
    lits_0 = validate_high_cfl_run(dt_val, 5)
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', linear=linear, mf=mf, xml=xml,
                        dt=dt_str, nsteps=5, rst_freq=5, ittarget=1000,
                        extra_options=' gmres_maxits=400\n xmhd_si=1.0\n')
    lits_si = validate_high_cfl_run(dt_val, 5)
    assert lits_si <= 50.0, "Expected low outer iterations with xmhd_si=1, got {0:.1f}".format(lits_si)
    assert lits_si < 0.5 * lits_0, "Expected >2x iteration reduction: s=0 ({0:.1f}) vs s=1 ({1:.1f})".format(
        lits_0, lits_si)


#============================================================================
# Operator-level verification: xmhd_si_full quadrature (complete Q),
# residual/Jacobian FD, curved-B0 nullspace + force-free symmetry, and BDF2 RHS
@pytest.mark.coverage
def test_si_full_and_fd_ops():
    '''Verify xmhd_si_full J0/grad(p0) terms (complete Q) via independent quadrature and residual/Jacobian FD.'''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(SI_OPS_TEMPLATE.format(
            ref_per='T,T,F', order=2, minlev=2, test_mode='ops', dt_test='2.E-5',
            nsteps='0', rst_freq='10', xmhd_si='0.0', xmhd_si_sound='0.0',
        ))
    ok, stdout = run_OFT('./test_MUG_si_ops oft.in', 1, 120, return_stdout=True)
    assert ok and ('SI_OPS_PASS' in stdout)


@pytest.mark.coverage
def test_si_p1_curved_and_force_free():
    '''Verify curved-B0 field-aligned flow nullspace K(alpha*B0)~0 and force-free K_full symmetry.'''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(SI_OPS_TEMPLATE.format(
            ref_per='T,T,T', order=3, minlev=3, test_mode='p1', dt_test='2.E-5',
            nsteps='0', rst_freq='10', xmhd_si='0.0', xmhd_si_sound='0.0',
        ))
    ok, stdout = run_OFT('./test_MUG_si_ops oft.in', 1, 120, return_stdout=True)
    assert ok and ('SI_OPS_PASS' in stdout)


@pytest.mark.linear
@pytest.mark.coverage
def test_si_bdf2_history_rhs():
    '''Verify linear BDF2 modified-mass RHS K*(V^{n+1} - (4*V^n - V^{n-1})/3) on steps 2 and 3.'''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(SI_OPS_TEMPLATE.format(
            ref_per='T,T,T', order=2, minlev=2, test_mode='bdf2', dt_test='5.E-6',
            nsteps='3', rst_freq='1', xmhd_si='1.0', xmhd_si_sound='0.5',
        ))
    ok, stdout = run_OFT('./test_MUG_si_ops oft.in oft_in_xmhd.xml', 1, 120, return_stdout=True)
    assert ok and ('SI_OPS_PASS' in stdout)


#============================================================================
# Input validation: negative, NaN, and Infinity xmhd_si / xmhd_si_sound must abort
@pytest.mark.parametrize("opt_name", ('xmhd_si', 'xmhd_si_sound'))
@pytest.mark.parametrize("bad_val", ('-0.5', 'NaN', 'Infinity'))
def test_si_invalid_abort(opt_name, bad_val):
    '''Negative, NaN, or Infinity xmhd_si / xmhd_si_sound must abort in xmhd_read_settings.'''
    os.chdir(test_dir)
    rep_options = " bbc='bc'\n nu_visc=1.E-3\n {0}={1}\n".format(opt_name, bad_val)
    with open('oft.in', 'w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(
            nbase=1, nlevels=1, order=2, minlev=2, nu_mhd='-1',
            linear='F', dt='8.E-7', eta='1.e-3', nsteps='1',
            rst_freq='1', rst_ind='0', lin_tol='1.E-13',
            nclean='5000', maxextrap='2', ittarget='100',
            mfnk='F', petsc='F', mesh_type=1, vbc='all', debug=0, test_options='',
            rep_options=rep_options, plot_t0='.9e-5', rst_start='0', rst_end='1',
        ))
    assert run_OFT('./test_alfven oft.in', 1, 60, expect_abort='must be finite and non-negative')
