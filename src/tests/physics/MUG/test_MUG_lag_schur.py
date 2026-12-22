#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: physics-based Block-Schur preconditioner (<pre type="block_schur">),
# semi-implicit velocity stabilization (xmhd_si, xmhd_si_sound, xmhd_si_full),
# Eisenstat-Walker Choice 2 forcing (ew_forcing), and relative linear tolerance
# (lin_rtol) for the 3-D Lagrange xMHD module (xmhd_lag.F90).
import math
import os
import pytest
from mug_testing import (
    test_dir, ALFVEN_TEMPLATE, SOUND_TEMPLATE, alfven_setup, validate_alfven,
    sound_setup, validate_sound, namelist_flag, mug_command,
)
from oft_testing import run_OFT
from OpenFUSIONToolkit.io import histfile
import test_MUG_revolved_lag
import test_MUG_solid_lag

SCHUR_LAG_XML_FILE = 'oft_in_xmhd_lag_schur_test.xml'


def write_lag_schur_xml(body, extra_xmhd=''):
    '''Write a <pre type="block_schur"> XML file in the MUG test directory.'''
    os.chdir(test_dir)
    xml_text = '<oft>\n  <xmhd>\n{0}{1}\n  </xmhd>\n</oft>\n'.format(extra_xmhd, body)
    with open(SCHUR_LAG_XML_FILE, 'w+') as fid:
        fid.write(xml_text)
    return SCHUR_LAG_XML_FILE


def schur_lag_mg_xml(schur_type='lower', v_wrap_gmres=False, s_mg=False, b_mg=False):
    '''Build a portable Block-Schur XML for xmhd_lag (coupled BJ(1) on B_pre) working with native and PETSc.'''
    b_block = """      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>1</nlocal>
            <solver type="ilu"></solver>
          </pre>
        </solver>
      </b_pre>"""
    if b_mg:
        b_block = """      <b_pre>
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
      </b_pre>"""
    v_mg = """        <pre type="mg">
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
        </pre>"""
    if v_wrap_gmres:
        v_block = """      <v_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
{0}
        </solver>
      </v_pre>""".format(v_mg)
    else:
        v_block = """      <v_pre>
{0}
      </v_pre>""".format(v_mg)
    s_block = ''
    if s_mg:
        s_block = """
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
      </s_pre>"""
    return """    <pre type="block_schur">
      <schur_type>{0}</schur_type>
{1}
{2}{3}
    </pre>""".format(schur_type, b_block, v_block, s_block)


def read_results(filename):
    '''Read floating-point error values written one per line by a MUG wave test.'''
    with open(filename, 'r') as fid:
        return [float(line) for line in fid if line.strip()]


def mean_lits_from_hist(filename='xmhd.hist'):
    '''Return mean outer linear iterations per step from xmhd.hist.'''
    hist = histfile(filename)
    lits = hist['lits']
    return float(sum(lits)) / float(len(lits))


#============================================================================
# Block-Schur: factorization types, defaults, p-MG, h+p-MG, MFNK, PETSc MPI,
# linearized + lin_rtol, cell-mode Schwarz, FP32, scalars, revolved, solid
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type", ('ldu', 'lower', 'upper', 'diag'))
def test_lag_alfven_schur_types(schur_type):
    '''Nonlinear Lagrange Alfven wave with all four Block-Schur factorization types.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type=schur_type))
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 1, 2, 2, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type", ('lower', 'upper', 'ldu', 'diag'))
def test_lag_alfven_schur_mfnk_types_mpi(schur_type):
    '''Matrix-free nonlinear Lagrange Alfven wave on 2 MPI ranks across all four Block-Schur types,
    exercising rectangular off-diagonal coupling matrices with monolithic J skipped.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type=schur_type))
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', mf=True, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
@pytest.mark.parametrize("order,minlev,nu_mhd,petsc_flag,berr_exp,verr_exp", (
    (2, 2, '-1', False, 3.279583E-02, 2.842441E-02),
    (3, 2, '0,2,2', False, 4.559155E-03, 3.517496E-03),
    (2, 2, '-1', True, 3.279583E-02, 2.842441E-02),
    (3, 2, '0,2,2', True, 4.559155E-03, 3.517496E-03),
))
def test_lag_alfven_schur_defaults(order, minlev, nu_mhd, petsc_flag, berr_exp, verr_exp):
    '''Nonlinear Lagrange Alfven wave using <pre type="block_schur"> with built-in sub-block defaults
    (coupled BJ(1, ILU) on J_BB, MG/BJ(1, ILU) on S_V, native and PETSc).'''
    xml = write_lag_schur_xml('    <pre type="block_schur"></pre>')
    ok, std_out = alfven_setup('lagrange', 1, 1, order, minlev, nu_mhd=nu_mhd,
                               petsc=petsc_flag, xml=xml, debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp)
    assert 'Block-Schur preconditioner destroyed' in std_out
    if petsc_flag:
        assert 'Block-Schur B PETSc subdomain factor: type=ilu, package=petsc' in std_out
        if order == minlev:
            assert 'Block-Schur V PETSc subdomain factor: type=ilu, package=petsc' in std_out
        assert 'PETSc subdomain factor: type=lu' not in std_out


@pytest.mark.coverage
def test_lag_alfven_schur_petsc_lu_override():
    '''Verify explicit PETSc <solver type="lu"> override still uses LU while omitted sub-blocks default to ILU.'''
    body = """    <pre type="block_schur">
      <b_pre>
        <solver type="gmres">
          <its>4</its>
          <nrits>4</nrits>
          <pre type="block_jacobi">
            <nlocal>1</nlocal>
            <solver type="lu"></solver>
          </pre>
        </solver>
      </b_pre>
    </pre>"""
    xml = write_lag_schur_xml(body)
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    ok, std_out = alfven_setup('lagrange', 1, 1, 2, 2, petsc=True, xml=xml, debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp)
    assert 'Block-Schur B PETSc subdomain factor: type=lu,' in std_out
    assert 'Block-Schur V PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'Block-Schur preconditioner destroyed' in std_out


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("mf,petsc_flag,v_wrap_gmres", (
    (False, False, False),
    (True, False, False),
    (False, True, False),
    (False, False, True),
    (False, True, True),
))
def test_lag_alfven_schur_pmg_mpi(mf, petsc_flag, v_wrap_gmres):
    '''Nonlinear Lagrange Alfven wave with 2-level p-MG Block-Schur on 2 MPI ranks (analytic with B-MG,
    MFNK, PETSc, and nested GMRES+MG on S_V under native and PETSc).'''
    use_b_mg = (not petsc_flag) and (not mf) and (not v_wrap_gmres)
    xml = write_lag_schur_xml(schur_lag_mg_xml(v_wrap_gmres=v_wrap_gmres, b_mg=use_b_mg))
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', mf=mf, petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
def test_lag_alfven_schur_wrap_gmres_single_level_petsc():
    '''Single-level fallback for <solver type="gmres"><pre type="mg"> with PETSc enabled.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(v_wrap_gmres=True))
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 1, 2, 2, petsc=True, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (False, True))
def test_lag_alfven_schur_wrap_cg_mg(petsc_flag):
    '''Nested <solver type="cg"><pre type="mg"> on symmetric/SPD-friendly Alfven S_V (native and PETSc).'''
    body = """    <pre type="block_schur">
      <schur_type>lower</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>1</nlocal>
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
    xml = write_lag_schur_xml(body)
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 1, 2, 1, '2,2', petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
@pytest.mark.parametrize("minlev", (1, 2))
def test_lag_alfven_schur_wrap_native_false_abort_petsc(minlev):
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
    xml = write_lag_schur_xml(body)
    expected = 'in "v_pre" cannot wrap non-PETSc preconditioner from <pre type="mg">; omit `native` or set native="T"'
    assert alfven_setup('lagrange', 1, 1, 2, minlev, petsc=True, xml=xml, expect_abort=expected)


@pytest.mark.coverage
def test_lag_alfven_schur_hpmg():
    '''Nonlinear Lagrange Alfven wave with geometric h+p-MG on both J_BB and S_V.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(b_mg=True))
    berr_exp = 6.723490E-03
    verr_exp = 4.733513E-03
    assert alfven_setup('lagrange', 2, 2, 2, 1, '2,2,2', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.linear
@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (False, True))
def test_lag_alfven_schur_linear_mpi(petsc_flag):
    '''Linearized BDF2 Lagrange Alfven wave (xmhd_lin_run) with Block-Schur on 2 MPI ranks (native and PETSc).'''
    xml = write_lag_schur_xml(schur_lag_mg_xml())
    berr_exp = 4.2445515350299369E-002
    verr_exp = 4.1907987520465033E-002
    ok, std_out = alfven_setup('lagrange', 1, 2, 2, 3, linear=True, petsc=petsc_flag, xml=xml,
                               debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp, linear=True)
    assert 'Block-Schur preconditioner destroyed' in std_out


@pytest.mark.linear
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type", ('lower', 'upper', 'ldu', 'diag'))
def test_lag_alfven_schur_linear_rtol(schur_type):
    '''Linearized Lagrange Alfven wave across all four Block-Schur types using relative linear tolerance lin_rtol.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type=schur_type))
    berr_exp = 4.2445515350299369E-002
    verr_exp = 4.1907987520465033E-002
    assert alfven_setup('lagrange', 1, 1, 2, 2, linear=True, lin_tol='1.E-20', xml=xml,
                        extra_options=' lin_rtol=1.E-8\n')
    assert validate_alfven(berr_exp, verr_exp, linear=True)


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_alfven_schur_cell_mpi():
    '''Nonlinear Lagrange Alfven wave with cell-mode native Schwarz inside Block-Schur on 2 MPI ranks.'''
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
    xml = write_lag_schur_xml(body)
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_alfven_schur_fp32_mpi():
    '''Nonlinear Lagrange Alfven wave using FP32 native ILU and FP32 LAPACK sub-solvers inside Block-Schur.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>1</nlocal>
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
    xml = write_lag_schur_xml(body)
    berr_exp = 3.279583E-02
    verr_exp = 2.842441E-02
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
def test_lag_sound_schur_defaults_petsc():
    '''Single-level Lagrange sound wave with PETSc Block-Schur defaults: verifies ILU on B, V, S and teardown.'''
    xml = write_lag_schur_xml('    <pre type="block_schur"></pre>')
    nerr_exp = 2.013377E-02
    terr_exp = 2.011735E-02
    verr_exp = 1.919536E-02
    ok, std_out = sound_setup('lagrange', 1, 1, 2, 2, petsc=True, xml=xml, debug=1, return_stdout=True)
    assert ok
    assert validate_sound(nerr_exp, terr_exp, verr_exp)
    assert 'Block-Schur B PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'Block-Schur V PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'Block-Schur S PETSc subdomain factor: type=ilu, package=petsc' in std_out
    assert 'PETSc subdomain factor: type=lu' not in std_out
    assert 'Block-Schur preconditioner destroyed' in std_out


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("two_temp,petsc_flag", (
    (False, False),
    (True, False),
    (False, True),
))
def test_lag_sound_schur_scalars_mpi(two_temp, petsc_flag):
    '''Nonlinear Lagrange sound wave with Block-Schur on 2 MPI ranks (single- and two-temp, native and PETSc).'''
    xml = write_lag_schur_xml(schur_lag_mg_xml())
    nerr_exp = 2.013377E-02
    terr_exp = 2.011735E-02
    verr_exp = 1.919536E-02
    assert sound_setup('lagrange', 1, 2, 2, 3, petsc=petsc_flag, two_temp=two_temp, xml=xml)
    assert validate_sound(nerr_exp, terr_exp, verr_exp, two_temp=two_temp)


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_sound_schur_hpmg_walls_mpi():
    '''Nonlinear Lagrange sound wave in a walled box with geometric h+p-MG on S_V and J_SS (2 MPI ranks).'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(s_mg=True))
    nerr_exp = 7.398874E-01
    terr_exp = 7.431498E-01
    verr_exp = 4.300015E+00
    assert sound_setup('lagrange', 1, 3, 2, 2, '0,0,2,2', periodic=False, xml=xml)
    assert validate_sound(nerr_exp, terr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type,mf", (
    ('lower', True),
    ('upper', True),
    ('ldu', True),
    ('diag', True),
))
def test_lag_sound_schur_coupling_mpi(schur_type, mf):
    '''Nonlinear Lagrange sound wave on 2 MPI ranks testing J_VS and J_SV rectangular coupling under MFNK.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type=schur_type, s_mg=True))
    nerr_exp = 2.013377E-02
    terr_exp = 2.011735E-02
    verr_exp = 1.919536E-02
    assert sound_setup('lagrange', 1, 2, 2, 2, '0,2,2', mf=mf, xml=xml)
    assert validate_sound(nerr_exp, terr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_sound_schur_mfnk_ldu_nparts_mpi():
    '''Native MFNK LDU Lagrange sound wave on 2 MPI ranks with multiple local partitions (nparts=2 per rank)
    and repeated preconditioner updates across timesteps, exercising concurrent rectangular assembly and
    full_current refresh under OpenMP.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>1</nlocal>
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
                <nlocal>1</nlocal>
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
    xml = write_lag_schur_xml(body)
    nerr_exp = 2.013377E-02
    terr_exp = 2.011735E-02
    verr_exp = 1.919536E-02
    ok, std_out = sound_setup('lagrange', 1, 2, 2, 2, '0,2,2', mf=True, nparts=2, xml=xml,
                              extra_options=' xmhd_prefreq=5\n nl_update=1\n', debug=1, return_stdout=True)
    assert ok
    assert validate_sound(nerr_exp, terr_exp, verr_exp)
    assert std_out.count('Update xMHD Jacobians') >= 3


@pytest.mark.coverage
@pytest.mark.parametrize("bbc,vbc,nbase,nlevels,minlev,nu_mhd,nproc", (
    ('bc', 'all', 2, 2, 1, '2,2,2', 1),
    ('ic', 'tang', 1, 1, 2, '-1', 1),
    pytest.param('bc', 'norm', 1, 2, 2, '0,2,2', 2, marks=pytest.mark.mpi),
))
def test_lag_revolved_schur(bbc, vbc, nbase, nlevels, minlev, nu_mhd, nproc):
    '''Z-pinch equilibrium on a rotationally periodic (revolved) wedge using Block-Schur with rotated
    vector-Lagrange MG interpolation on both J_BB and S_V.'''
    os.chdir(test_dir)
    test_MUG_revolved_lag.write_mesh('revolved_tet.h5', test_MUG_revolved_lag.x_wedge, 'tet')
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='ldu', b_mg=True, s_mg=True))
    with open('oft.in', 'w+') as fid:
        fid.write(test_MUG_revolved_lag.oft_in_template.format(
            bbc=bbc, vbc=vbc, nbase=nbase, nlevels=nlevels, minlev=minlev, nu_mhd=nu_mhd,
        ))
    if os.path.exists('revolved.results'):
        os.remove('revolved.results')
    assert run_OFT('./test_MUG_revolved_lag oft.in {0}'.format(xml), nproc, 600)
    assert test_MUG_revolved_lag.validate_result()


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_solid_schur_mpi():
    '''Solid resistive-wall region test on 2 MPI ranks using Block-Schur with solid-node BCs on J_BB, S_V, J_SS.'''
    os.chdir(test_dir)
    test_MUG_solid_lag.write_box_mesh('solid_box.h5')
    region_xml = (
        '    <region>\n'
        '      <id>2</id>\n'
        '      <eta>1.E-2</eta>\n'
        '      <type>2</type>\n'
        '    </region>\n'
    )
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='lower'), extra_xmhd=region_xml)
    with open('oft.in', 'w+') as fid:
        fid.write(test_MUG_solid_lag.oft_in_template.format(vbc='norm', nbc='n', tbc='n', nlevels=2))
    if os.path.exists('solid.results'):
        os.remove('solid.results')
    assert run_OFT('./test_MUG_solid_lag oft.in {0}'.format(xml), 2, 300)
    assert test_MUG_solid_lag.validate_result()


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_solid_high_eta_kdb_floor_mpi():
    '''Verify MAX(k_db, eta_local) divergence cleaning across a sharp 1e4x plasma-to-solid resistivity
    jump (eta_plasma=10, eta_solid=1e5, k_db=1): both analytic and MFNK Block-Schur must converge cleanly
    on 2 MPI ranks and agree across all recorded magnetic/kinetic/divergence history samples.'''
    os.chdir(test_dir)
    test_MUG_solid_lag.write_box_mesh('solid_box.h5')
    region_xml = (
        '    <region>\n'
        '      <id>2</id>\n'
        '      <eta>1.E5</eta>\n'
        '      <type>2</type>\n'
        '    </region>\n'
    )
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='lower', b_mg=True), extra_xmhd=region_xml)
    hist_by_mode = {}
    for mf in (False, True):
        content = test_MUG_solid_lag.oft_in_template.format(vbc='norm', nbc='n', tbc='n', nlevels=2)
        content = content.replace('eta=1.E-2', 'eta=1.E1\n k_db=1.\n xmhd_mfnk={0}'.format(namelist_flag(mf)))
        content = content.replace('nsteps=10', 'nsteps=4')
        with open('oft.in', 'w+') as fid:
            fid.write(content)
        if os.path.exists('solid.results'):
            os.remove('solid.results')
        assert run_OFT('./test_MUG_solid_lag oft.in {0}'.format(xml), 2, 300)
        assert test_MUG_solid_lag.validate_result()
        hist = histfile('xmhd.hist')
        assert len(hist['lits']) == 4
        hist_by_mode[mf] = {
            name: [float(val) for val in hist[name]]
            for name in ('men', 'ven', 'derr')
        }
    for name in ('men', 'ven', 'derr'):
        vals_a = hist_by_mode[False][name]
        vals_m = hist_by_mode[True][name]
        assert len(vals_a) == len(vals_m) and len(vals_a) >= 4
        for step_idx, (va, vm) in enumerate(zip(vals_a, vals_m)):
            assert abs(vm - va) <= 1.e-5 * max(abs(va), 1.e-14), (
                "Analytic vs MFNK {0} step {1} mismatch with MAX(k_db, eta_local): {2:.8E} vs {3:.8E}".format(
                    name, step_idx, va, vm
                )
            )


@pytest.mark.mpi
@pytest.mark.coverage
def test_lag_solid_high_eta_precond_indep_mpi():
    '''Verify the MAX(k_db, eta_local) cleaning physics on a high-resistivity solid case is independent of
    preconditioner choice: monolithic block-Jacobi LU and Block-Schur at matching fixed dt and tight
    tolerances produce identical recorded histories.'''
    os.chdir(test_dir)
    test_MUG_solid_lag.write_box_mesh('solid_box.h5')
    region_xml = (
        '    <region>\n'
        '      <id>2</id>\n'
        '      <eta>1.E5</eta>\n'
        '      <type>2</type>\n'
        '    </region>\n'
    )
    mono_body = """    <pre type="block_jacobi">
      <nlocal>1</nlocal>
      <solver type="lu"></solver>
    </pre>"""
    xml_mono = 'oft_in_xmhd_lag_mono_kdb_test.xml'
    with open(xml_mono, 'w+') as fid:
        fid.write('<oft>\n  <xmhd>\n{0}{1}\n  </xmhd>\n</oft>\n'.format(region_xml, mono_body))
    xml_schur = write_lag_schur_xml(schur_lag_mg_xml(schur_type='lower', b_mg=True), extra_xmhd=region_xml)
    hist_by_pre = {}
    for label, xml_file in (('mono', xml_mono), ('schur', xml_schur)):
        content = test_MUG_solid_lag.oft_in_template.format(vbc='norm', nbc='n', tbc='n', nlevels=2)
        content = content.replace('eta=1.E-2', 'eta=1.E1\n k_db=1.\n xmhd_mfnk=F')
        content = content.replace('lin_tol=1.E-9', 'lin_tol=1.E-13')
        content = content.replace('nl_tol=1.E-6', 'nl_tol=1.E-11')
        content = content.replace('ittarget=40', 'ittarget=1000')
        content = content.replace('nsteps=10', 'nsteps=4')
        with open('oft.in', 'w+') as fid:
            fid.write(content)
        if os.path.exists('solid.results'):
            os.remove('solid.results')
        assert run_OFT('./test_MUG_solid_lag oft.in {0}'.format(xml_file), 2, 300)
        assert test_MUG_solid_lag.validate_result()
        hist = histfile('xmhd.hist')
        assert len(hist['lits']) == 4
        hist_by_pre[label] = {
            name: [float(val) for val in hist[name]]
            for name in ('time', 'men', 'ven', 'derr')
        }
    for name in ('time', 'men', 'ven', 'derr'):
        vals_mono = hist_by_pre['mono'][name]
        vals_schur = hist_by_pre['schur'][name]
        assert len(vals_mono) == len(vals_schur) and len(vals_mono) >= 4
        for step_idx, (v0, v1) in enumerate(zip(vals_mono, vals_schur)):
            assert abs(v1 - v0) <= 1.e-6 * max(abs(v0), 1.e-14), (
                "Mono vs Block-Schur {0} step {1} mismatch: {2:.8E} vs {3:.8E}".format(
                    name, step_idx, v0, v1
                )
            )


KDB_VERIFY_TEMPLATE = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
 use_petsc=F
/

&mesh_options
 meshname='solid'
 cad_type=0
 nlevels=1
 nbase=1
 grid_order=1
/

&native_mesh_options
 filename='solid_box.h5'
/

&test_kdb_options
 order=2
 k_test={k_test}
 eta_plasma={eta_plasma}
 eta_solid={eta_solid}
 dt_test=1.E-5
/

&xmhd_options
 xmhd_jcb=F
 xmhd_advec=F
 xmhd_adv_den=F
 xmhd_adv_temp=F
 xmhd_hall=F
 xmhd_upwind=F
 bbc='bc'
 vbc='all'
 nbc='d'
 tbc='d'
 dt=1.E-5
 eta={eta_plasma}
 k_db={k_test}
 nu_visc=1.E-2
 d_dens=1.E-2
 kappa_par=1.E-2,1.E-2
 kappa_perp=1.E-2,1.E-2
 nsteps=0
 rst_freq=1000
 lin_tol=1.E-10
 nl_tol=1.E-6
 xmhd_mfnk=F
/
"""


@pytest.mark.coverage
@pytest.mark.parametrize("eta_plasma,eta_solid", (
    (0.1, 1.E4),
    (10.0, 1.E5),
))
def test_lag_kdb_floor_independent(eta_plasma, eta_solid):
    '''Independent verification of xmhd_k_db_eval coefficient table and manufactured curl-free grad-div
    cleaning operator in both residual and Jacobian across plasma and solid regions.'''
    os.chdir(test_dir)
    test_MUG_solid_lag.write_box_mesh('solid_box.h5')
    xml_file = 'oft_in_xmhd_lag_kdb_verify.xml'
    with open(xml_file, 'w+') as fid:
        fid.write(
            '<oft>\n  <xmhd>\n'
            '    <region>\n'
            '      <id>2</id>\n'
            '      <eta>{0}</eta>\n'
            '      <type>2</type>\n'
            '    </region>\n'
            '  </xmhd>\n</oft>\n'.format(eta_solid)
        )
    with open('oft.in', 'w+') as fid:
        fid.write(KDB_VERIFY_TEMPLATE.format(k_test='1.0', eta_plasma=eta_plasma, eta_solid=eta_solid))
    ok, std_out = run_OFT('./test_MUG_lag_kdb oft.in {0}'.format(xml_file), 1, 120, return_stdout=True)
    assert ok
    assert 'LAG_KDB_VERIFY_PASS' in std_out


#============================================================================
# Semi-implicit velocity stabilization (xmhd_si, xmhd_si_sound, xmhd_si_full)
@pytest.mark.coverage
@pytest.mark.parametrize("si_val,mf,si_full", (
    (0.5, False, False),
    (1.0, False, False),
    (1.0, True, False),
    (1.0, False, True),
))
def test_lag_alfven_si_nonlinear(si_val, mf, si_full):
    '''Nonlinear Lagrange Alfven wave with xmhd_si > 0 under analytic and MFNK Newton, SPD and full forms.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='ldu'))
    extra = ' xmhd_si={0}\n xmhd_si_full={1}\n'.format(si_val, 'T' if si_full else 'F')
    berr_exp = 3.35E-02
    verr_exp = 2.90E-02
    assert alfven_setup('lagrange', 1, 1, 2, 2, mf=mf, xml=xml, extra_options=extra)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("mf,petsc_flag", (
    (False, False),
    (True, False),
    (False, True),
))
def test_lag_alfven_si_mpi(mf, petsc_flag):
    '''Nonlinear Lagrange Alfven wave with xmhd_si=1 and Block-Schur p-MG on 2 MPI ranks (native, MFNK, PETSc).'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='ldu'))
    berr_exp = 3.35E-02
    verr_exp = 2.90E-02
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', mf=mf, petsc=petsc_flag, xml=xml,
                        extra_options=' xmhd_si=1.0\n')
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.linear
@pytest.mark.coverage
@pytest.mark.parametrize("bdf2,mpi", (
    (True, False),
    (False, False),
    pytest.param(True, True, marks=pytest.mark.mpi),
))
def test_lag_alfven_si_linear(bdf2, mpi):
    '''Linearized Lagrange Alfven wave (xmhd_lin_run) with xmhd_si=1 under BDF2 and backward Euler.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='ldu'))
    if bdf2:
        berr_exp = 4.30E-02
        verr_exp = 4.25E-02
    else:
        berr_exp = 1.65E-01
        verr_exp = 1.60E-01
    nlevels = 2 if mpi else 1
    minlev = 3 if mpi else 2
    assert alfven_setup('lagrange', 1, nlevels, 2, minlev, linear=True, bdf2=bdf2, xml=xml,
                        extra_options=' xmhd_si=1.0\n')
    assert validate_alfven(berr_exp, verr_exp, linear=True)


@pytest.mark.coverage
@pytest.mark.parametrize("linear,si_full", (
    (False, False),
    (False, True),
    pytest.param(True, False, marks=pytest.mark.linear),
))
def test_lag_sound_si(linear, si_full):
    '''Traveling Lagrange sound wave with acoustic semi-implicit stabilization (xmhd_si_sound=1).'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='ldu'))
    extra = ' xmhd_si_sound=1.0\n xmhd_si_full={0}\n'.format('T' if si_full else 'F')
    nerr_exp = 2.60E-02
    terr_exp = 2.60E-02
    verr_exp = 2.50E-02
    assert sound_setup('lagrange', 1, 1, 2, 2, linear=linear, xml=xml, extra_options=extra)
    assert validate_sound(nerr_exp, terr_exp, verr_exp, linear=linear)


@pytest.mark.coverage
def test_lag_alfven_si_dt2_consistency():
    '''Verify O(dt^2) temporal consistency in xmhd_lag: halving dt cuts xmhd_si deviation from s=0 by ~4x.'''
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='ldu'))
    diffs = {}
    for dt_val, nsteps in ((1.0e-5, 10), (5.0e-6, 20)):
        assert alfven_setup('lagrange', 1, 1, 3, 2, '0,2,2', xml=xml,
                            dt=dt_val, nsteps=nsteps, rst_freq=nsteps, ittarget=1000)
        b0, v0 = read_results('alfven.results')
        assert alfven_setup('lagrange', 1, 1, 3, 2, '0,2,2', xml=xml,
                            dt=dt_val, nsteps=nsteps, rst_freq=nsteps, ittarget=1000,
                            extra_options=' xmhd_si=1.0\n')
        b1, v1 = read_results('alfven.results')
        diffs[nsteps] = (abs(b1 - b0), abs(v1 - v0))
    ratio_b = diffs[10][0] / diffs[20][0]
    ratio_v = diffs[10][1] / diffs[20][1]
    assert 3.0 < ratio_b < 5.0, "Expected ~4x O(dt^2) B-error reduction, got {0:.2f}x".format(ratio_b)
    assert 3.0 < ratio_v < 5.0, "Expected ~4x O(dt^2) V-error reduction, got {0:.2f}x".format(ratio_v)


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("linear", (
    pytest.param(True, marks=pytest.mark.linear),
    False,
))
def test_lag_alfven_si_high_cfl_mpi(linear):
    '''High-CFL Lagrange Alfven wave with Block-Schur p-MG on 2 MPI ranks: xmhd_si=1 reduces outer iterations.'''
    body = """    <pre type="block_schur">
      <schur_type>ldu</schur_type>
      <b_pre>
        <solver type="gmres">
          <its>4</its>
          <nrits>4</nrits>
          <pre type="block_jacobi">
            <nlocal>1</nlocal>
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
    xml = write_lag_schur_xml(body)
    mf = not linear
    dt_val = '5.E-5' if linear else '1.E-4'
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', linear=linear, mf=mf, xml=xml,
                        dt=dt_val, nsteps=5, rst_freq=5, ittarget=1000,
                        extra_options=' gmres_maxits=400\n')
    lits_0 = mean_lits_from_hist()
    assert alfven_setup('lagrange', 1, 2, 2, 2, '0,2,2', linear=linear, mf=mf, xml=xml,
                        dt=dt_val, nsteps=5, rst_freq=5, ittarget=1000,
                        extra_options=' gmres_maxits=400\n xmhd_si=1.0\n')
    lits_si = mean_lits_from_hist()
    assert lits_si <= 50.0, "Expected low outer iterations with xmhd_si=1, got {0:.1f}".format(lits_si)
    assert lits_si < lits_0, "Expected fewer outer iterations with xmhd_si=1: s=0 ({0:.1f}) vs s=1 ({1:.1f})".format(
        lits_0, lits_si)


@pytest.mark.parametrize("opt_name", ('xmhd_si', 'xmhd_si_sound'))
def test_lag_si_negative_abort(opt_name):
    '''Negative xmhd_si or xmhd_si_sound must abort in xmhd_lag xmhd_read_settings.'''
    os.chdir(test_dir)
    rep_options = " bbc='bc'\n nu_visc=1.E-3\n k_db=1.\n {0}=-0.5\n".format(opt_name)
    with open('oft.in', 'w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(
            nbase=1, nlevels=1, order=2, minlev=2, nu_mhd='-1',
            linear='F', dt='8.E-7', eta='1.e-3', nsteps='1',
            rst_freq='1', rst_ind='0', lin_tol='1.E-13',
            nclean='5000', maxextrap='2', ittarget='100',
            mfnk='F', petsc='F', mesh_type=1, test_options='',
            rep_options=rep_options, plot_t0='.9e-5', rst_start='0', rst_end='1',
            debug=0,
        ))
    assert run_OFT('./test_alfven_lag oft.in', 1, 60, expect_abort='must be non-negative')


#============================================================================
# Eisenstat-Walker Choice 2 adaptive Newton forcing (ew_forcing) and lin_rtol
def run_lag_nonlinear_sound_ew(mf=False, petsc=False, use_schur=True, ew_forcing=False):
    '''Run a moderately nonlinear wall-bounded Lagrange sound wave requiring multiple Newton
    iterations per step and return (errors, total_lits, mean_nlits).'''
    os.chdir(test_dir)
    nbase = 1
    nlevels = 2
    order = 2
    minlev = 2
    nsteps = 5
    xml = write_lag_schur_xml(schur_lag_mg_xml(schur_type='lower', s_mg=True)) if use_schur else None
    rep_options = (
        " bbc='bc'\n"
        " nu_visc=1.E-3\n"
        " k_db=1.\n"
        " xmhd_advec=T\n"
        " xmhd_upwind=F\n"
        " gmres_maxits=400\n"
        " ew_forcing={0}\n"
    ).format(namelist_flag(ew_forcing))
    content = SOUND_TEMPLATE.format(
        nbase=nbase, nlevels=nlevels, order=order, minlev=minlev, nu_mhd='0,2,2',
        linear='F', dt='4.E-6', nsteps=str(nsteps), lin_tol='1.E-13',
        mfnk=namelist_flag(mf), petsc=namelist_flag(petsc),
        mesh_type=1, two_temp='F', rep_options=rep_options, ref_per='F,F,F',
        debug=0,
    )
    content = content.replace('delta=1.e-3', 'delta=0.15')
    content = content.replace('nl_tol=1.E-5', 'nl_tol=1.E-8')
    content = content.replace('xmhd_advec=F\n', '')
    with open('oft.in', 'w+') as fid:
        fid.write(content)
    assert run_OFT(mug_command('./test_sound_lag', nlevels, order, minlev, petsc, xml), 2, 300)
    errs = read_results('sound.results')
    assert len(errs) == 3, "Expected density, temperature and velocity errors, got {!r}".format(errs)
    assert all(math.isfinite(value) for value in errs), "Nonfinite sound errors {!r}".format(errs)
    hist = histfile('xmhd.hist')
    lits = [int(v) for v in hist['lits']]
    nlits = [int(v) for v in hist['nlits']]
    assert len(lits) == nsteps
    return errs, sum(lits), float(sum(nlits)) / float(len(nlits))


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("mf,petsc_flag,use_schur", (
    (False, False, True),
    (True, False, True),
    (False, True, True),
    (False, False, False),
))
def test_lag_ew_forcing_mpi(mf, petsc_flag, use_schur):
    '''Verify Eisenstat-Walker forcing in xmhd_lag matches fixed-tolerance accuracy while strictly
    reducing cumulative linear iterations across analytic, MFNK, PETSc MPI, and monolithic MG.'''
    errs_base, lits_base, nl_base = run_lag_nonlinear_sound_ew(
        mf=mf, petsc=petsc_flag, use_schur=use_schur, ew_forcing=False
    )
    errs_ew, lits_ew, _ = run_lag_nonlinear_sound_ew(
        mf=mf, petsc=petsc_flag, use_schur=use_schur, ew_forcing=True
    )
    assert nl_base >= 2.0, "Expected multi-iteration Newton baseline, got mean nlits={0:.2f}".format(nl_base)
    assert lits_ew < lits_base, (
        "Expected EW forcing to reduce cumulative linear iterations: base={0}, ew={1}".format(
            lits_base, lits_ew
        )
    )
    for eb, ee in zip(errs_base, errs_ew):
        assert abs(ee - eb) <= 1.e-4 * max(abs(eb), 1.e-12), (
            "EW solution mismatch vs baseline: base={0:.8E}, ew={1:.8E}".format(eb, ee)
        )


@pytest.mark.parametrize("opt_line,expected_msg", (
    ("ew_forcing=T\n ew_gamma=1.5", '"ew_gamma" must be in (0, 1]'),
    ("ew_forcing=T\n ew_alpha=1.0", '"ew_alpha" must be in (1, 2]'),
    ("ew_forcing=T\n ew_eta0=0.0", '"ew_eta0" must be in (0, 1)'),
    ("ew_forcing=T\n ew_eta_max=1.0", '"ew_eta_max" must be in (0, 1)'),
    ("lin_rtol=-1.E-6", '"lin_rtol" must be non-negative'),
    ("ew_forcing=T\n lin_rtol=0.2\n ew_eta_max=0.1",
     '"lin_rtol" must not exceed "ew_eta_max" when EW forcing is enabled'),
    ("lin_rtol=NaN", '"lin_rtol" must be finite'),
    ("ew_forcing=T\n ew_gamma=NaN", '"ew_gamma" must be finite'),
    ("ew_forcing=T\n ew_alpha=NaN", '"ew_alpha" must be finite'),
    ("ew_forcing=T\n ew_eta0=NaN", '"ew_eta0" must be finite'),
    ("ew_forcing=T\n ew_eta_max=Infinity", '"ew_eta_max" must be finite'),
))
def test_lag_ew_invalid_abort(opt_line, expected_msg):
    '''Invalid or nonfinite Eisenstat-Walker parameters or lin_rtol must abort in xmhd_lag xmhd_read_settings.'''
    os.chdir(test_dir)
    rep_options = " bbc='bc'\n nu_visc=1.E-3\n k_db=1.\n {0}\n".format(opt_line)
    with open('oft.in', 'w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(
            nbase=1, nlevels=1, order=2, minlev=2, nu_mhd='-1',
            linear='F', dt='8.E-7', eta='1.e-3', nsteps='1',
            rst_freq='1', rst_ind='0', lin_tol='1.E-13',
            nclean='5000', maxextrap='2', ittarget='100',
            mfnk='F', petsc='F', mesh_type=1, test_options='',
            rep_options=rep_options, plot_t0='.9e-5', rst_start='0', rst_end='1',
            debug=0,
        ))
    assert run_OFT('./test_alfven_lag oft.in', 1, 60, expect_abort=expected_msg)


@pytest.mark.parametrize("opt_line", (
    "ew_forcing=T\n lin_rtol=0.2\n ew_eta_max=0.2",
    "ew_forcing=F\n lin_rtol=0.9\n ew_eta_max=0.2",
))
def test_lag_ew_lin_rtol_edge_cases(opt_line):
    '''Allow lin_rtol == ew_eta_max with EW forcing enabled, and lin_rtol > ew_eta_max when EW forcing is disabled.'''
    os.chdir(test_dir)
    rep_options = " bbc='bc'\n nu_visc=1.E-3\n k_db=1.\n {0}\n".format(opt_line)
    with open('oft.in', 'w+') as fid:
        fid.write(ALFVEN_TEMPLATE.format(
            nbase=1, nlevels=1, order=2, minlev=2, nu_mhd='-1',
            linear='F', dt='8.E-7', eta='1.e-3', nsteps='1',
            rst_freq='1', rst_ind='0', lin_tol='1.E-13',
            nclean='5000', maxextrap='2', ittarget='100',
            mfnk='F', petsc='F', mesh_type=1, test_options='',
            rep_options=rep_options, plot_t0='.9e-5', rst_start='0', rst_end='1',
            debug=0,
        ))
    assert run_OFT('./test_alfven_lag oft.in oft_in_xmhd.xml', 1, 60)
