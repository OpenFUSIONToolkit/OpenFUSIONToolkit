#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: physics-based Block-Schur preconditioner (<pre type="block_schur">)
# and shared parabolized SI operator (xmhd_si_ops) for the 3-D mixed
# H(curl)+grad(H1) xMHD module (xmhd.F90).
#
# Verifies curved-B0 Q(alpha*B0)=0 gauge invariance and negative gp0 clamping,
# factorization types (ldu, lower, upper, diag), built-in defaults & PETSc ILU,
# p-MG and h+p-MG on S_V and J_SS, nested Krylov+MG sub-solvers (GMRES and CG),
# native and PETSc MPI backends, MFNK, linearized runs, cell-mode overlapping
# Schwarz on sub-blocks, FP32 native ILU/LU sub-solvers, hyper-resistivity,
# two-temperature scalars, mixed projected velocity BCs, <pre type="jacobi">,
# <sv_scale>/<schur_type> validation, viscosity, gyroviscosity, and Hall/inertia.
import os
import math
import pytest
from oft_testing import run_OFT
from mug_testing import (
    test_dir, alfven_setup, validate_alfven, sound_setup, validate_sound,
    namelist_flag, write_schur_xml, schur_mg_xml, read_results, check_max_lits,
)
import test_MUG_visc
import test_MUG_gyro


SI_OPS_IN = """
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
 ref_per=F,F,F
/
"""


#============================================================================
# Shared parabolized SI operator unit test: curved-B0 Q(alpha*B0)=0 & gp0>=0
@pytest.mark.coverage
def test_si_ops_curved_b0_and_gp0():
    '''Verify xmhd_si_ops curved-B0 gauge invariance (requiring -(v.grad)B0), symmetry, flux match, and gp0>=0.'''
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(SI_OPS_IN)
    assert run_OFT('./test_MUG_si_ops', 1, 120)
    vals = read_results('si_ops.results')
    assert len(vals) == 5
    assert all(math.isfinite(val) for val in vals)
    assert vals[0] < 1.e-12  # K(alpha*B0)
    assert vals[1] < 1.e-12  # Flux(alpha*B0)
    assert vals[2] < 1.e-13  # Symmetry of full=.FALSE.
    assert vals[3] < 1.e-13  # Matrix vs flux (full=.FALSE.)
    assert vals[4] < 1.e-13  # Matrix vs flux (full=.TRUE.)


#============================================================================
# Alfven wave: factorization types, defaults, p-MG, MFNK, PETSc/Native MPI,
# linearized, cell-mode Schwarz, FP32 sub-solvers, and hyper-resistivity
@pytest.mark.parametrize("schur_type", (
    pytest.param('ldu', marks=pytest.mark.coverage),
    'lower',
    'upper',
    'diag',
))
def test_alfven_schur_types(schur_type):
    '''Nonlinear Alfven wave with all four Block-Schur factorization types (ldu, lower, upper, diag).'''
    xml = write_schur_xml(schur_mg_xml(schur_type=schur_type))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)
    assert check_max_lits(40)


@pytest.mark.mpi
@pytest.mark.parametrize("schur_type,petsc_flag", (
    ('lower', False),
    ('upper', False),
    ('ldu', False),
    ('diag', False),
    pytest.param('ldu', True, marks=pytest.mark.coverage),
))
def test_alfven_schur_mfnk_types_mpi(schur_type, petsc_flag):
    '''Matrix-free nonlinear Alfven wave on 2 MPI ranks with p-MG across all four Block-Schur types
    (and PETSc LDU), exercising off-diagonal-only coupling matrices with both coarse and fine monolithic J skipped.'''
    xml = write_schur_xml(schur_mg_xml(schur_type=schur_type))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=True, petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.parametrize("order,minlev,nu_mhd,petsc_flag,berr_exp,verr_exp", (
    (2, 2, '-1', False, 4.2660712289547556E-002, 2.124825E-02),
    pytest.param(3, 2, '0,2,2', False, 6.370534E-03, 2.357204E-03, marks=pytest.mark.slow),
    pytest.param(2, 2, '-1', True, 4.2660712289547556E-002, 2.124825E-02, marks=pytest.mark.coverage),
    pytest.param(3, 2, '0,2,2', True, 6.370534E-03, 2.357204E-03, marks=pytest.mark.slow),
))
def test_alfven_schur_defaults(order, minlev, nu_mhd, petsc_flag, berr_exp, verr_exp):
    '''Nonlinear Alfven wave using <pre type="block_schur"> with all sub-block solvers defaulted (native and PETSc).'''
    xml = write_schur_xml('    <pre type="block_schur"></pre>')
    ok, std_out = alfven_setup('hcurl', 1, 1, order, minlev, nu_mhd=nu_mhd,
                               petsc=petsc_flag, xml=xml, debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp)
    assert 'Block-Schur preconditioner destroyed' in std_out
    if petsc_flag:
        assert 'Block-Schur B PETSc subdomain factor: type=ilu, package=petsc' in std_out
        if order == minlev:
            assert 'Block-Schur V PETSc subdomain factor: type=ilu, package=petsc' in std_out
        assert 'PETSc subdomain factor: type=lu' not in std_out


def test_alfven_schur_petsc_lu_override():
    '''Verify explicit PETSc <solver type="lu"> override still uses LU while omitted sub-blocks default to ILU.'''
    body = """    <pre type="block_schur">
      <b_pre>
        <solver type="gmres">
          <its>4</its>
          <nrits>4</nrits>
          <pre type="block_jacobi">
            <nlocal>-1</nlocal>
            <solver type="lu"></solver>
          </pre>
        </solver>
      </b_pre>
    </pre>"""
    xml = write_schur_xml(body)
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    ok, std_out = alfven_setup('hcurl', 1, 1, 2, 2, petsc=True, xml=xml, debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp)
    assert 'Block-Schur B PETSc subdomain factor: type=lu,' in std_out
    assert 'Block-Schur V PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'Block-Schur preconditioner destroyed' in std_out


def test_alfven_schur_jacobi_pre():
    '''Verify <pre type="jacobi"> directly inside a Block-Schur sub-block works cleanly (B9).'''
    body = """    <pre type="block_schur">
      <schur_type>lower</schur_type>
      <b_pre>
        <pre type="jacobi"></pre>
      </b_pre>
    </pre>"""
    xml = write_schur_xml(body)
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


def test_alfven_schur_sv_scale_and_errors():
    '''Verify non-default <sv_scale> convergence and clean aborts for invalid <sv_scale>/<schur_type>.'''
    xml_ok = write_schur_xml(schur_mg_xml(sv_scale='0.5'))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml_ok)
    assert validate_alfven(berr_exp, verr_exp)
    assert check_max_lits(50)
    # Negative sv_scale
    xml_neg = write_schur_xml('    <pre type="block_schur"><sv_scale>-0.5</sv_scale></pre>')
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml_neg,
                        expect_abort='"sv_scale" must be finite and non-negative')
    # NaN sv_scale
    xml_nan = write_schur_xml('    <pre type="block_schur"><sv_scale>NaN</sv_scale></pre>')
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml_nan,
                        expect_abort='"sv_scale" must be finite and non-negative')
    # Invalid schur_type
    xml_bad = write_schur_xml('    <pre type="block_schur"><schur_type>bogus</schur_type></pre>')
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml_bad,
                        expect_abort='Invalid "schur_type"')


@pytest.mark.mpi
@pytest.mark.parametrize("mf,petsc_flag,v_wrap_gmres", (
    (False, False, False),
    (True, False, False),
    (False, True, False),
    (False, False, True),
    pytest.param(False, True, True, marks=pytest.mark.coverage),
))
def test_alfven_schur_pmg_mpi(mf, petsc_flag, v_wrap_gmres):
    '''Nonlinear Alfven wave with 2-level p-MG Block-Schur on 2 MPI ranks (analytic, MFNK, PETSc, nested GMRES+MG).'''
    use_b_mg = (not petsc_flag) and (not mf) and (not v_wrap_gmres)
    xml = write_schur_xml(schur_mg_xml(v_wrap_gmres=v_wrap_gmres, b_mg=use_b_mg))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=mf, petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)
    assert check_max_lits(40)


def test_alfven_schur_wrap_gmres_single_level_petsc():
    '''Single-level fallback for <solver type="gmres"><pre type="mg"> with PETSc enabled.'''
    xml = write_schur_xml(schur_mg_xml(v_wrap_gmres=True))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, petsc=True, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.parametrize("petsc_flag", (
    False,
    pytest.param(True, marks=pytest.mark.coverage),
))
def test_alfven_schur_wrap_cg_mg(petsc_flag):
    '''Nested <solver type="cg"><pre type="mg"> on symmetric/SPD-friendly Alfven S_V (native and PETSc).'''
    body = """    <pre type="block_schur">
      <schur_type>lower</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>-1</nlocal>
            <solver type="ilu"></solver>
          </pre>
        </solver>
      </b_pre>
      <v_pre>
        <solver type="cg">
          <its>4</its>
          <pre type="mg">
            <smoother direction="both">
              <solver type="cg">
                <its>2</its>
                <pre type="jacobi"></pre>
              </solver>
            </smoother>
            <coarse>
              <solver type="cg">
                <its>10</its>
                <pre type="jacobi"></pre>
              </solver>
            </coarse>
          </pre>
        </solver>
      </v_pre>
    </pre>"""
    xml = write_schur_xml(body)
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 1, '2,2', petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.parametrize("minlev", (1, 2))
def test_alfven_schur_wrap_native_false_abort_petsc(minlev):
    '''Explicit native="F" PETSc Krylov wrapper around incompatible <pre type="mg"> aborts cleanly.'''
    body = """    <pre type="block_schur">
      <v_pre>
        <solver type="gmres" native="F">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="mg">
            <smoother direction="both">
              <solver type="gmres">
                <its>2</its>
                <nrits>2</nrits>
                <pre type="block_jacobi">
                  <nlocal>1</nlocal>
                  <solver type="ilu"></solver>
                </pre>
              </solver>
            </smoother>
          </pre>
        </solver>
      </v_pre>
    </pre>"""
    xml = write_schur_xml(body)
    expected = 'in "v_pre" cannot wrap non-PETSc preconditioner from <pre type="mg">; omit `native` or set native="T"'
    assert alfven_setup('hcurl', 1, 1, 2, minlev, petsc=True, xml=xml, expect_abort=expected)


@pytest.mark.linear
@pytest.mark.mpi
@pytest.mark.parametrize("petsc_flag", (
    False,
    pytest.param(True, marks=pytest.mark.coverage),
))
def test_alfven_schur_linear_mpi(petsc_flag):
    '''Linearized BDF2 Alfven wave (xmhd_lin_run) with Block-Schur on 2 MPI ranks (native and PETSc).'''
    xml = write_schur_xml(schur_mg_xml())
    berr_exp = 4.267325E-02
    verr_exp = 2.124325E-02
    ok, std_out = alfven_setup('hcurl', 1, 2, 2, 3, linear=True, petsc=petsc_flag, xml=xml,
                               debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp, linear=True)
    assert check_max_lits(45)
    assert 'Block-Schur preconditioner destroyed' in std_out


@pytest.mark.linear
@pytest.mark.parametrize("schur_type", (
    pytest.param('lower', marks=pytest.mark.coverage),
    'upper',
    'ldu',
    'diag',
))
def test_alfven_schur_linear_rtol(schur_type):
    '''Linearized Alfven wave across all four Block-Schur types using relative linear tolerance lin_rtol.'''
    xml = write_schur_xml(schur_mg_xml(schur_type=schur_type))
    berr_exp = 4.267325E-02
    verr_exp = 2.124325E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, linear=True, lin_tol='1.E-20', xml=xml,
                        extra_options=' lin_rtol=1.E-8\n')
    assert validate_alfven(berr_exp, verr_exp, linear=True)


@pytest.mark.mpi
@pytest.mark.coverage
def test_alfven_schur_cell_mpi():
    '''Nonlinear Alfven wave with cell-mode native Schwarz inside Block-Schur on 2 MPI ranks.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="add_schwarz">
            <overlap_mode>cell</overlap_mode>
            <overlap>1</overlap>
            <adjacency>face</adjacency>
            <solver type="lu"></solver>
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
                <overlap_mode>cell</overlap_mode>
                <overlap>1</overlap>
                <adjacency>face</adjacency>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>1</its>
              <nrits>1</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </v_pre>
    </pre>"""
    xml = write_schur_xml(body)
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)
    assert check_max_lits(30)


@pytest.mark.mpi
@pytest.mark.coverage
def test_alfven_schur_fp32_mpi():
    '''Nonlinear Alfven wave using FP32 native ILU and FP32 LAPACK sub-solvers inside Block-Schur.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>-1</nlocal>
            <pre type="ilu">
              <package>native</package>
              <single_prec>T</single_prec>
            </pre>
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
                <pre type="ilu">
                  <package>native</package>
                  <single_prec>T</single_prec>
                </pre>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu">
                  <package>lapack</package>
                  <single_prec>T</single_prec>
                </solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </v_pre>
    </pre>"""
    xml = write_schur_xml(body)
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.slow
@pytest.mark.mpi
def test_alfven_schur_p3_mpi():
    '''Nonlinear Alfven wave with cubic elements and p-MG Block-Schur on 2 MPI ranks.'''
    xml = write_schur_xml(schur_mg_xml())
    berr_exp = 6.370534E-03
    verr_exp = 2.357204E-03
    assert alfven_setup('hcurl', 1, 2, 3, 3, '0,0,2,2', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
def test_alfven_schur_hyper_res():
    '''Nonlinear Alfven wave with hyper-resistivity (eta_hyper > 0), verifying 3-field B block (Bc, Bg, j2).'''
    xml = write_schur_xml(schur_mg_xml())
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, eta_hyper='1.E-8', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


#============================================================================
# Sound wave: scalar block (J_SS), two-temperature (Te), acoustic S_V, h+p-MG,
# and mixed projected velocity BCs (B1 + B3)
def test_sound_schur_defaults_petsc():
    '''Single-level sound wave with PETSc Block-Schur defaults: verifies ILU on B, V, S and driver cleanup.'''
    xml = write_schur_xml('    <pre type="block_schur"></pre>')
    nerr_exp = 2.013407E-02
    terr_exp = 2.011765E-02
    verr_exp = 1.919561E-02
    ok, std_out = sound_setup('hcurl', 1, 1, 2, 2, petsc=True, xml=xml, debug=1, return_stdout=True)
    assert ok
    assert validate_sound(nerr_exp, terr_exp, verr_exp)
    assert 'Block-Schur B PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'Block-Schur V PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'Block-Schur S PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'PETSc subdomain factor: type=lu' not in std_out
    assert 'Block-Schur preconditioner destroyed' in std_out


@pytest.mark.mpi
@pytest.mark.parametrize("two_temp,petsc_flag", (
    (False, False),
    (True, False),
    (False, True),
))
def test_sound_schur_scalars_mpi(two_temp, petsc_flag):
    '''Nonlinear sound wave with Block-Schur on 2 MPI ranks, covering single- and two-temperature scalars.'''
    xml = write_schur_xml(schur_mg_xml())
    nerr_exp = 2.013407E-02
    terr_exp = 2.011765E-02
    verr_exp = 1.919561E-02
    assert sound_setup('hcurl', 1, 2, 2, 3, petsc=petsc_flag, two_temp=two_temp, xml=xml)
    assert validate_sound(nerr_exp, terr_exp, verr_exp, two_temp=two_temp)
    assert check_max_lits(30)


@pytest.mark.mpi
@pytest.mark.coverage
def test_sound_schur_hpmg_walls_mpi():
    '''Nonlinear sound wave in a box with walls using geometric h+p-MG on both S_V and J_SS (2 MPI ranks).'''
    xml = write_schur_xml(schur_mg_xml(s_mg=True))
    nerr_exp = 7.398874E-01
    terr_exp = 7.431498E-01
    verr_exp = 4.300015E+00
    assert sound_setup('hcurl', 1, 3, 2, 2, '0,0,2,2', periodic=False, xml=xml)
    assert validate_sound(nerr_exp, terr_exp, verr_exp)
    assert check_max_lits(40)


@pytest.mark.mpi
def test_sound_schur_mixed_vbc_mg_mpi():
    '''Walled box with mixed free/Dirichlet/projected velocity BCs (<vel_bc>) and MG on S_V (B1 + B3).'''
    xml = write_schur_xml(schur_mg_xml(), extra_xmhd='    <vel_bc>0 1 2 2 0 1</vel_bc>')
    assert sound_setup('hcurl', 1, 3, 2, 2, '0,0,2,2', periodic=False, vbc='xml', xml=xml)
    vals = read_results('sound.results')
    assert len(vals) == 3
    assert all(math.isfinite(val) for val in vals)
    assert check_max_lits(50)


@pytest.mark.mpi
@pytest.mark.parametrize("schur_type,mf,petsc_flag", (
    ('lower', True, False),
    ('upper', True, False),
    ('ldu', True, False),
    ('diag', True, False),
    pytest.param('ldu', True, True, marks=pytest.mark.coverage),
    ('upper', False, False),
))
def test_sound_schur_coupling_mpi(schur_type, mf, petsc_flag):
    '''Nonlinear sound wave on 2 MPI ranks with p-MG testing J_VS and J_SV off-diagonal coupling under MFNK (native and PETSc) and analytic.'''
    xml = write_schur_xml(schur_mg_xml(schur_type=schur_type, s_mg=True))
    nerr_exp = 2.013407E-02
    terr_exp = 2.011765E-02
    verr_exp = 1.919561E-02
    assert sound_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=mf, petsc=petsc_flag, xml=xml)
    assert validate_sound(nerr_exp, terr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
def test_sound_schur_mfnk_ldu_nparts_mpi():
    '''Native MFNK LDU sound wave on 2 MPI ranks with multiple local partitions (nparts=2 per rank) and repeated
    preconditioner updates across timesteps, exercising concurrent native assembly and full_current refresh.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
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
              <pre type="block_jacobi">
                <nlocal>-1</nlocal>
                <solver type="ilu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </v_pre>
      <s_pre>
        <pre type="mg">
          <smoother direction="both">
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>-1</nlocal>
                <solver type="ilu"></solver>
              </pre>
            </solver>
          </smoother>
          <coarse>
            <solver type="gmres">
              <its>2</its>
              <nrits>2</nrits>
              <pre type="block_jacobi">
                <nlocal>1</nlocal>
                <solver type="lu"></solver>
              </pre>
            </solver>
          </coarse>
        </pre>
      </s_pre>
    </pre>"""
    xml = write_schur_xml(body)
    nerr_exp = 2.013407E-02
    terr_exp = 2.011765E-02
    verr_exp = 1.919561E-02
    ok, std_out = sound_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=True, nparts=2, xml=xml,
                              extra_options=' xmhd_prefreq=5\n nl_update=1\n',
                              debug=1, return_stdout=True)
    assert ok
    assert validate_sound(nerr_exp, terr_exp, verr_exp)
    assert std_out.count('Update xMHD Jacobians') >= 3


COUPLING_OPS_TEMPLATE = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc={petsc}
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={nlevels}
 nbase=1
 grid_order=1
/

&cube_options
 mesh_type=1
 ni=2,2,2
 rscale=1.,1.,1.
 shift=-0.5,-0.5,-0.5
 ref_per=F,F,F
/

&test_schur_coupling_options
 order=2
 minlev=2
 dt_test=2.E-5
 two_temp={two_temp}
/

&xmhd_options
 xmhd_jcb=T
 xmhd_advec=T
 xmhd_adv_den=T
 xmhd_adv_temp=T
 xmhd_hall=T
 xmhd_ohmic=T
 xmhd_visc_heat=T
 xmhd_upwind=F
 bbc='bc'
 vbc='norm'
 nbc='d'
 tbc='d'
 dt=2.E-5
 eta=1.E-2
 nu_visc=1.E-2
 d_dens=1.E-2
 kappa_par=1.E-2,1.E-2
 kappa_perp=1.E-2,1.E-2
 nsteps=0
 rst_freq=10
 lin_tol=1.E-10
 nl_tol=1.E-6
 nu_xmhd=0,2,2
 xmhd_nparts={nparts}
 xmhd_mfnk=T
/
"""


@pytest.mark.parametrize("nlevels,petsc_flag,two_temp", (
    (1, False, False),
    pytest.param(2, False, False, marks=pytest.mark.mpi),
    pytest.param(2, True, False, marks=(pytest.mark.mpi, pytest.mark.coverage)),
    pytest.param(2, False, True, marks=(pytest.mark.mpi, pytest.mark.coverage)),
))
def test_schur_coupling_ops(nlevels, petsc_flag, two_temp):
    '''Directly verify all four rectangular coupling operators (J_VB, J_VS, J_BV, J_SV) match
    the corresponding off-diagonal blocks of monolithic J at the same state, scaling, and BCs.'''
    os.chdir(test_dir)
    xml = write_schur_xml(schur_mg_xml(schur_type='ldu', s_mg=True))
    nprocs = 2 if nlevels > 1 else 1
    nparts = '2,2,2' if nlevels == 1 else '4,4,4'
    with open('oft.in', 'w+') as fid:
        fid.write(COUPLING_OPS_TEMPLATE.format(
            petsc=namelist_flag(petsc_flag),
            nlevels=nlevels,
            two_temp=namelist_flag(two_temp),
            nparts=nparts,
        ))
    ok, std_out = run_OFT('./test_MUG_schur_coupling oft.in {0}'.format(xml),
                          nprocs, 180, return_stdout=True)
    assert ok
    assert 'SCHUR_COUPLING_PASS' in std_out


#============================================================================
# Viscosity, gyroviscosity, and Hall / electron inertia physics checks
def test_visc_schur():
    '''Isotropic and parallel Braginskii viscosity damping with Block-Schur.'''
    xml = write_schur_xml(schur_mg_xml())
    assert test_MUG_visc.visc_case('iso', test_MUG_visc.nu_visc, -1., '0.,0.,1.', xml=xml)
    assert test_MUG_visc.validate_result(4.0*test_MUG_visc.nu_visc/3.0, 7.595011428105933E-003)
    assert test_MUG_visc.visc_case('kin', 0., test_MUG_visc.nu_visc, '0.,0.,1.', xml=xml)
    assert test_MUG_visc.validate_result(4.0*test_MUG_visc.nu_visc/3.0, 7.728128494748115E-003)


@pytest.mark.parametrize("linear", (False, pytest.param(True, marks=pytest.mark.linear)))
def test_gyro_hall_schur(linear):
    '''Combined gyroviscosity and Hall polarization rotation with Block-Schur (nonlinear and linear).'''
    xml = write_schur_xml(schur_mg_xml())
    if linear:
        err_exp = 1.941121E-03
    else:
        err_exp = 2.029630E-03
    assert test_MUG_gyro.gyro_case(1., hall=True, linear=linear, xml=xml)
    assert test_MUG_gyro.validate_result(1.0, err_exp, hall=True)


def test_hall_inertia_schur():
    '''Hall Alfven wave with strong electron inertia (me_factor=1000) and Block-Schur.'''
    xml = write_schur_xml(schur_mg_xml())
    assert test_MUG_gyro.gyro_case(-1., hall=True, me_factor=1000., xml=xml)
    assert test_MUG_gyro.validate_result(0.0, 9.079000E-04, hall=True, me_factor=1000.)
