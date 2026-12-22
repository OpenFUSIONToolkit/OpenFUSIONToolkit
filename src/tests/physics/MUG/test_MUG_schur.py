#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# MUG tests: physics-based Block-Schur preconditioner (<pre type="block_schur">)
# for the 3-D mixed H(curl)+grad(H1) xMHD module (xmhd.F90).
#
# Verifies factorization types (ldu, lower, upper, diag), built-in defaults,
# p-MG and h+p-MG on S_V and J_SS, nested Krylov+MG sub-solvers, native and
# PETSc MPI backends, MFNK, linearized runs, cell-mode overlapping Schwarz on
# sub-blocks, FP32 native ILU/LU sub-solvers, hyper-resistivity (j2 in B block),
# two-temperature scalars, viscosity, gyroviscosity, and Hall/electron inertia.
import os
import pytest
from mug_testing import test_dir, alfven_setup, validate_alfven, sound_setup, validate_sound, namelist_flag
from oft_testing import run_OFT
import test_MUG_visc
import test_MUG_gyro

SCHUR_XML_FILE = 'oft_in_xmhd_schur_test.xml'


def write_schur_xml(body):
    '''Write a <pre type="block_schur"> XML file in the MUG test directory.'''
    os.chdir(test_dir)
    xml_text = '<oft>\n  <xmhd>\n{0}\n  </xmhd>\n</oft>\n'.format(body)
    with open(SCHUR_XML_FILE, 'w+') as fid:
        fid.write(xml_text)
    return SCHUR_XML_FILE


def schur_mg_xml(schur_type='lower', v_wrap_gmres=False, s_mg=False, b_mg=False):
    '''Build a portable Block-Schur XML working with both native and PETSc backends.'''
    b_block = """      <b_pre>
        <solver type="gmres">
          <its>2</its>
          <nrits>2</nrits>
          <pre type="block_jacobi">
            <nlocal>-1</nlocal>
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


#============================================================================
# Alfven wave: factorization types, defaults, p-MG, MFNK, PETSc/Native MPI,
# linearized, cell-mode Schwarz, FP32 sub-solvers, and hyper-resistivity
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type", ('ldu', 'lower', 'upper', 'diag'))
def test_alfven_schur_types(schur_type):
    '''Nonlinear Alfven wave with all four Block-Schur factorization types (ldu, lower, upper, diag).'''
    xml = write_schur_xml(schur_mg_xml(schur_type=schur_type))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type,petsc_flag", (
    ('lower', False),
    ('upper', False),
    ('ldu', False),
    ('diag', False),
    ('ldu', True),
))
def test_alfven_schur_mfnk_types_mpi(schur_type, petsc_flag):
    '''Matrix-free nonlinear Alfven wave on 2 MPI ranks with p-MG across all four Block-Schur types
    (and PETSc LDU), exercising off-diagonal-only coupling matrices with both coarse and fine monolithic J skipped.'''
    xml = write_schur_xml(schur_mg_xml(schur_type=schur_type))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=True, petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
@pytest.mark.parametrize("order,minlev,nu_mhd,petsc_flag,berr_exp,verr_exp", (
    (2, 2, '-1', False, 4.2660712289547556E-002, 2.124825E-02),
    (3, 2, '0,2,2', False, 6.370534E-03, 2.357204E-03),
    (2, 2, '-1', True, 4.2660712289547556E-002, 2.124825E-02),
    (3, 2, '0,2,2', True, 6.370534E-03, 2.357204E-03),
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


@pytest.mark.coverage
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


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("mf,petsc_flag,v_wrap_gmres", (
    (False, False, False),
    (True, False, False),
    (False, True, False),
    (False, False, True),
    (False, True, True),
))
def test_alfven_schur_pmg_mpi(mf, petsc_flag, v_wrap_gmres):
    '''Nonlinear Alfven wave with 2-level p-MG Block-Schur on 2 MPI ranks (analytic, MFNK, PETSc, nested GMRES+MG).'''
    use_b_mg = (not petsc_flag) and (not mf) and (not v_wrap_gmres)
    xml = write_schur_xml(schur_mg_xml(v_wrap_gmres=v_wrap_gmres, b_mg=use_b_mg))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=mf, petsc=petsc_flag, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
def test_alfven_schur_wrap_gmres_single_level_petsc():
    '''Single-level fallback for <solver type="gmres"><pre type="mg"> with PETSc enabled.'''
    xml = write_schur_xml(schur_mg_xml(v_wrap_gmres=True))
    berr_exp = 4.2660712289547556E-002
    verr_exp = 2.124825E-02
    assert alfven_setup('hcurl', 1, 1, 2, 2, petsc=True, xml=xml)
    assert validate_alfven(berr_exp, verr_exp)


@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (False, True))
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


@pytest.mark.coverage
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
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (False, True))
def test_alfven_schur_linear_mpi(petsc_flag):
    '''Linearized BDF2 Alfven wave (xmhd_lin_run) with Block-Schur on 2 MPI ranks (native and PETSc).'''
    xml = write_schur_xml(schur_mg_xml())
    berr_exp = 4.267325E-02
    verr_exp = 2.124325E-02
    ok, std_out = alfven_setup('hcurl', 1, 2, 2, 3, linear=True, petsc=petsc_flag, xml=xml,
                               debug=1, return_stdout=True)
    assert ok
    assert validate_alfven(berr_exp, verr_exp, linear=True)
    assert 'Block-Schur preconditioner destroyed' in std_out


@pytest.mark.linear
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type", ('lower', 'upper', 'ldu', 'diag'))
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
# Sound wave: scalar block (J_SS), two-temperature (Te), acoustic S_V, h+p-MG
@pytest.mark.coverage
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
@pytest.mark.coverage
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


@pytest.mark.mpi
@pytest.mark.coverage
@pytest.mark.parametrize("schur_type,mf,petsc_flag", (
    ('lower', True, False),
    ('upper', True, False),
    ('ldu', True, False),
    ('diag', True, False),
    ('ldu', True, True),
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
    assert sound_setup('hcurl', 1, 2, 2, 2, '0,2,2', mf=True, nparts=2, xml=xml,
                       extra_options=' xmhd_prefreq=5\n nl_update=1\n')
    assert validate_sound(nerr_exp, terr_exp, verr_exp)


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


@pytest.mark.coverage
@pytest.mark.parametrize("nlevels,petsc_flag,two_temp", (
    (1, False, False),
    pytest.param(2, False, False, marks=pytest.mark.mpi),
    pytest.param(2, True, False, marks=pytest.mark.mpi),
    pytest.param(2, False, True, marks=pytest.mark.mpi),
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
@pytest.mark.coverage
def test_visc_schur():
    '''Isotropic and parallel Braginskii viscosity damping with Block-Schur.'''
    xml = write_schur_xml(schur_mg_xml())
    assert test_MUG_visc.visc_case('iso', test_MUG_visc.nu_visc, -1., '0.,0.,1.', xml=xml)
    assert test_MUG_visc.validate_result(4.0*test_MUG_visc.nu_visc/3.0, 7.595011428105933E-003)
    assert test_MUG_visc.visc_case('kin', 0., test_MUG_visc.nu_visc, '0.,0.,1.', xml=xml)
    assert test_MUG_visc.validate_result(4.0*test_MUG_visc.nu_visc/3.0, 7.728128494748115E-003)


@pytest.mark.coverage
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
