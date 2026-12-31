#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import math
import os
import sys
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT

# Basic template for input file
oft_in_template = """
&runtime_options
 ppn={2}
 debug=0
 test_run=T
 use_petsc={0}
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels=3
 nbase={1}
 grid_order=1
/

&cube_options
 mesh_type=1
/
"""
#
xml_template = """
<oft>
  {0}
</oft>
"""

# Common setup function and process handling
def xml_setup(xml_file, petsc=False, nprocs=1, ppn=1, cell_parts=0, test_type=1, direct_ilu=False, expect_abort=None,
              superlu=False, superlu_single=False):
    os.chdir(test_dir)
    petsc_flag=('T' if petsc else 'F')
    nbase = 3
    if nprocs > 1:
        nbase = 2 # Distribute finest level for MPI runs
    with open('oft.in','w+') as fid:
        fid.write(oft_in_template.format(petsc_flag,nbase,ppn))
        if cell_parts > 0 or test_type != 1 or direct_ilu or superlu or superlu_single:
            direct_ilu_flag = 'T' if direct_ilu else 'F'
            superlu_flag = 'T' if superlu else 'F'
            superlu_single_flag = 'T' if superlu_single else 'F'
            fid.write("\n&test_solver_xml_options\n cell_parts={0}\n test_type={1}\n direct_ilu={2}\n need_superlu={3}\n need_superlu_single={4}\n/\n".format(
                cell_parts, test_type, direct_ilu_flag, superlu_flag, superlu_single_flag))
    if direct_ilu:
        return run_OFT("./test_solver_xml oft.in", nprocs, 60, expect_abort=expect_abort)
    with open('oft_in.xml','w+') as fid:
        fid.write(xml_template.format(xml_file))
    return run_OFT("./test_solver_xml oft.in oft_in.xml", nprocs, 60, expect_abort=expect_abort)

def validate_result(iteration_count,converged_error,its_tol=0.05):
    # `its_tol`: allowed relative difference in iteration count (always at least 2 iterations)
    fid = open('xml.results','r')
    its_test = int(fid.readline())
    if iteration_count is not None:
        if abs(iteration_count-its_test) >= max(3,its_tol*iteration_count):
            print("FAILED: Iteration count incorrect!")
            print("  Expected = {0}".format(iteration_count))
            print("  Actual =   {0}".format(its_test))
            return False
    error_test = float(fid.readline())
    if not (math.isfinite(error_test) and abs(converged_error-error_test) <= 1.E-6):
        print("FAILED: Residual error incorrect!")
        print("  Expected = {0}".format(converged_error))
        print("  Actual =   {0}".format(error_test))
        return False
    return True

@pytest.mark.parametrize("error,valid", (("1.0", True), ("1.1", False), ("NaN", False), ("Inf", False)))
def test_validate_result(tmp_path, monkeypatch, error, valid):
    '''Results that are not finite are rejected, as well as results that differ from the reference.'''
    monkeypatch.chdir(tmp_path)
    (tmp_path / 'xml.results').write_text('10\n{0}\n'.format(error))
    assert validate_result(10, 1.0) == valid

#============================================================================
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_gmres(petsc_flag):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
    </solver>
    """
    iteration_count = 530
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=petsc_flag)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_gmres_jacobi(petsc_flag):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="jacobi"></pre>
    </solver>
    """
    iteration_count = 492
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=petsc_flag)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_cg(petsc_flag):
    xml_file = """
    <solver type="cg">
        <its>-3</its>
    </solver>
    """
    iteration_count = 145
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=petsc_flag)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("petsc_flag", (True, False))
def test_cg_jacobi(petsc_flag):
    xml_file = """
    <solver type="cg">
        <its>-3</its>
        <pre type="jacobi"></pre>
    </solver>
    """
    iteration_count = 154
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=petsc_flag)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# PETSc additive Schwarz/block Jacobi with explicitly defined local subdomains
# (nlocal=-1 uses field-based subdomains)
@pytest.mark.parametrize("nlocal,overlap,iteration_count", (
    (-1, 0, 1),
    (2, 0, 100),
    pytest.param(2, 1, 1, marks=pytest.mark.coverage),
))
def test_gmres_petsc_asm(nlocal, overlap, iteration_count):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>{0}</nlocal>
            <overlap>{1}</overlap>
        </pre>
    </solver>
    """.format(nlocal, overlap)
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=True)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# PETSc additive Schwarz/block Jacobi with explicitly defined local subdomains (MPI)
# (full_node=1 uses node subdomains with PCGASM, but with ppn=1 each node is a single process)
@pytest.mark.mpi
@pytest.mark.parametrize("nlocal,overlap,full_node,iteration_count", (
    (-1, 0, 0, 38),
    (1, 1, 0, 8),
    (2, 0, 0, 61),
    (2, 1, 0, 15),
    (-1, 0, 1, 38),
    (1, 1, 1, 8),
))
def test_gmres_petsc_asm_mpi(nlocal, overlap, full_node, iteration_count):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>{0}</nlocal>
            <overlap>{1}</overlap>
            <full_node>{2}</full_node>
        </pre>
    </solver>
    """.format(nlocal, overlap, full_node)
    converged_error = 0.6394036978170452
    assert xml_setup(xml_file,petsc=True,nprocs=2)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# PETSc GASM with node subdomains spanning both processes (ppn=2), using a
# symmetric Jacobi sub-solver as the subdomain matrices are parallel
# (nlocal=-1 uses field-based subdomains; the XML input sets overlap=0 for nlocal=-1)
@pytest.mark.mpi
@pytest.mark.parametrize("nlocal,overlap,iteration_count", (
    (-1, 0, 42),
    pytest.param(1, 1, 39, marks=pytest.mark.coverage),
))
def test_gmres_petsc_gasm_node_mpi(nlocal, overlap, iteration_count):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>{0}</nlocal>
            <overlap>{1}</overlap>
            <full_node>1</full_node>
            <solver type="sjacobi"><its>2</its></solver>
        </pre>
    </solver>
    """.format(nlocal, overlap)
    converged_error = 0.6394036978170452
    assert xml_setup(xml_file,petsc=True,nprocs=2,ppn=2)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# PETSc GASM with LU sub-solvers (ppn=2). Without `nlocal` PETSc uses one subdomain per process, so any LU
# package can be used; with nlocal=1 the subdomain spans both processes.
GASM_LU_XML = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            {0}
            <full_node>1</full_node>
            <overlap>0</overlap>
            {1}
        </pre>
    </solver>
    """

@pytest.mark.mpi
@pytest.mark.parametrize("sub_solver", ('<solver type="lu"><package>petsc</package></solver>', ''),
                         ids=("petsc", "implicit"))
def test_gmres_petsc_gasm_local_lu_mpi(sub_solver):
    '''LU packages for local matrices are accepted for the default GASM subdomains (one per process).'''
    assert xml_setup(GASM_LU_XML.format('', sub_solver), petsc=True, nprocs=2, ppn=2)
    assert validate_result(None, 0.6394036978170452)

@pytest.mark.mpi
def test_gmres_petsc_gasm_node_lu_aborts_mpi():
    '''LU packages for local matrices are rejected for GASM subdomains spanning several processes.'''
    sub_solver = '<solver type="lu"><package>petsc</package></solver>'
    assert xml_setup(GASM_LU_XML.format('<nlocal>1</nlocal>', sub_solver), petsc=True, nprocs=2, ppn=2,
                     expect_abort='does not support distributed matrices')

#============================================================================
# PETSc ASM/BJ with <solver type="ilu"> omitting or leaving <package> empty
# must default to PETSc ILU(0)
@pytest.mark.parametrize("package_xml", (
    pytest.param("", id="omitted"),
    pytest.param("<package></package>", id="empty"),
    pytest.param("<package>   </package>", id="whitespace"),
))
def test_gmres_petsc_ilu_default_package(package_xml):
    '''PETSc GMRES with block-Jacobi ILU preconditioning when the <package> element is
    omitted or empty, verifying that ILU defaults to PETSc ILU(0).'''
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="block_jacobi">
            <nlocal>1</nlocal>
            <solver type="ilu">{0}</solver>
        </pre>
    </solver>
    """.format(package_xml)
    iteration_count = 58
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=True)
    assert validate_result(iteration_count,converged_error)

def test_petsc_direct_ilu_default_package():
    '''Programmatic `create_petsc_solver(solver, "ilu")` without XML must default its
    factorization package to PETSc ILU(0) rather than `DEF_LU_PACK`.'''
    assert xml_setup("", petsc=True, direct_ilu=True)
    assert validate_result(0, 2.6896212610371992E-02)

def test_petsc_lu_xml_type_aborts():
    '''PETSc `<solver type="lu">` rejects the removed `<type>` child element, requiring
    callers to select `lu` or `ilu` on the `<solver>` element itself.'''
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="block_jacobi">
            <nlocal>1</nlocal>
            <solver type="lu"><type>ilu</type></solver>
        </pre>
    </solver>
    """
    assert xml_setup(xml_file, petsc=True, expect_abort="`type` element is no longer supported")

#============================================================================
# PETSc LU packages, for <solver type="lu"> and <pre type="lu">
@pytest.mark.parametrize("package_xml", ("", "<package>petsc</package>"), ids=("default", "petsc"))
def test_petsc_lu_pre(package_xml):
    '''PETSc GMRES with an LU preconditioner is a direct solve with any package.'''
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="lu">{0}</pre>
    </solver>
    """.format(package_xml)
    assert xml_setup(xml_file, petsc=True)
    assert validate_result(1, 5.1147216970434615)

@pytest.mark.parametrize("xml_file", (
    pytest.param('<solver type="lu"><package>bad</package></solver>', id="solver"),
    pytest.param('<solver type="gmres"><its>-3</its><nrits>20</nrits>'
                 '<pre type="lu"><package>bad</package></pre></solver>', id="pre"),
))
def test_petsc_lu_bad_package_aborts(xml_file):
    '''The LU package is read and checked for both solvers and preconditioners.'''
    assert xml_setup(xml_file, petsc=True, expect_abort='Solver package "bad" is unknown or not available')

@pytest.mark.mpi
def test_petsc_lu_distributed_package_aborts():
    '''Packages without support for distributed matrices are rejected.'''
    xml_file = '<solver type="lu"><package>petsc</package></solver>'
    assert xml_setup(xml_file, petsc=True, nprocs=2, expect_abort="does not support distributed matrices")

#============================================================================
# Native overlapping Schwarz selected from XML: blocks within the process grown by one layer
# (plain additive combination counts overlap rows twice, hence more iterations; partition of
# unity weights avoid this)
@pytest.mark.parametrize("schwarz_type", ("restricted", "additive", "weighted"))
def test_gmres_schwarz(schwarz_type):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>4</nlocal>
            <overlap>1</overlap>
            <type>{0}</type>
            <pre type="ilu"></pre>
        </pre>
    </solver>
    """.format(schwarz_type)
    iteration_count = {"restricted": 58, "additive": 102, "weighted": 59}[schwarz_type]
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=False)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Native ILU(0) options from XML (restricted Schwarz sub-solver as above, with the "native" package
# named, as these options apply to it only and the default package is "mkl" in MKL builds): a
# small-pivot threshold leaves the factorization of this well-conditioned operator unchanged, while a
# diagonal shift factors a perturbed operator and so weakens the preconditioner; the threaded
# (level-scheduled) solve gives the same results up to rounding, so disabling it does not change
# the iteration count
@pytest.mark.parametrize("ilu_opts", ("pivot_tol", "diag_shift", "threaded"))
def test_gmres_schwarz_ilu_options(ilu_opts):
    opts = {"pivot_tol": "<pivot_tol>1.E-8</pivot_tol>",
            "diag_shift": "<pivot_tol>0.0</pivot_tol><diag_shift>0.5</diag_shift>",
            "threaded": "<threaded>F</threaded>"}[ilu_opts]
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>4</nlocal>
            <overlap>1</overlap>
            <type>restricted</type>
            <pre type="ilu"><package>native</package>{0}</pre>
        </pre>
    </solver>
    """.format(opts)
    iteration_count = {"pivot_tol": 58, "diag_shift": 111, "threaded": 58}[ilu_opts]
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=False)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# SuperLU ILUTP ("super" package) options from XML (restricted Schwarz sub-solver as above): the
# default drop tolerance (1E-3) keeps much more fill than ILU(0) and needs far fewer iterations (18
# against 58); a larger drop tolerance keeps less fill and needs more, and a tight fill bound (twice
# the non-zeros of the matrix) drops by size alone and is weaker than ILU(0); the MILU variant and
# natural column ordering are weaker on this operator; the pivoting options leave the
# factorization of this operator essentially unchanged. Skipped without SuperLU. The counts are the
# same with SuperLU 6 and 7; with the natural ordering the count depends most on the METIS partition
# of the 4 subdomains (26 with METIS built by build_libs.py, which enables its own random number
# generator, GKRAND; 33 with distribution METIS packages, which use the C library's).
@pytest.mark.parametrize("ilu_opts", ("default", "drop_tol", "fill_factor", "milu", "col_perm", "pivoting"))
def test_gmres_schwarz_ilut_options(ilu_opts):
    opts = {"default": "",
            "drop_tol": "<drop_tol>1.E-2</drop_tol>",
            "fill_factor": "<fill_factor>2.0</fill_factor>",
            "milu": "<milu>2</milu>",
            "col_perm": "<col_perm>0</col_perm>",
            "pivoting": "<fill_tol>1.E-4</fill_tol><pivot_thresh>1.0</pivot_thresh>"}[ilu_opts]
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>4</nlocal>
            <overlap>1</overlap>
            <type>restricted</type>
            <pre type="ilu"><package>super</package>{0}</pre>
        </pre>
    </solver>
    """.format(opts)
    iteration_count = {"default": 18, "drop_tol": 22, "fill_factor": 66,
                       "milu": 20, "col_perm": 26, "pivoting": 18}[ilu_opts]
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=False,superlu=True)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# SuperLU ILUTP sub-solver of block-Jacobi and restricted Schwarz (4 subdomains, as above) in double
# and single (FP32, <single_prec>T</single_prec>) precision: the FP32 factors drop the same entries
# (the tolerances are relative, so the FP32 scaling does not change them) and need as many
# iterations as the FP64 ones. Skipped without SuperLU, and FP32 also without its FP32 routines.
# Block-Jacobi without overlap depends strongly on the METIS partition of the 4 blocks: the counts are
# those with METIS built by build_libs.py (GKRAND); distribution METIS packages give 62.
@pytest.mark.parametrize("single_prec", ("F", "T"))
@pytest.mark.parametrize("pre_type", ("block_jacobi", "add_schwarz"))
def test_gmres_ilut_single_prec(pre_type, single_prec):
    overlap_line = {"block_jacobi": "",
                    "add_schwarz": "\n            <overlap>1</overlap><type>restricted</type>"}[pre_type]
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="{0}">
            <nlocal>4</nlocal>{1}
            <pre type="ilu">
                <package>super</package>
                <single_prec>{2}</single_prec>
            </pre>
        </pre>
    </solver>
    """.format(pre_type, overlap_line, single_prec)
    iteration_count = {"block_jacobi": 69, "add_schwarz": 18}[pre_type]
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=False,superlu=True,superlu_single=(single_prec == "T"))
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Native ILU(0) on the whole process-local subdomain (Schwarz with one block, applied from serial
# code, where the level-scheduled solve may use all threads) with and without threading (the
# "native" package named, see above): the threaded solve is the same as the serial one up to
# rounding (eg. from fused multiply-add contraction), so the iteration count is the same
@pytest.mark.parametrize("threaded", ("T", "F"))
def test_gmres_schwarz_ilu_threaded(threaded):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>1</nlocal>
            <overlap>1</overlap>
            <type>restricted</type>
            <pre type="ilu"><package>native</package><threaded>{0}</threaded></pre>
        </pre>
    </solver>
    """.format(threaded)
    iteration_count = 58
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=False)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Native overlapping Schwarz selected from XML: one subdomain per process grown by one layer
# across processes
@pytest.mark.mpi
@pytest.mark.parametrize("schwarz_type", ("restricted", "additive", "weighted"))
def test_gmres_schwarz_mpi2(schwarz_type):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>1</nlocal>
            <overlap>1</overlap>
            <type>{0}</type>
            <pre type="ilu"></pre>
        </pre>
    </solver>
    """.format(schwarz_type)
    iteration_count = {"restricted": 30, "additive": 42, "weighted": 31}[schwarz_type]
    converged_error = 0.6394036978170452
    assert xml_setup(xml_file,petsc=False,nprocs=2)
    assert validate_result(iteration_count,converged_error)

#============================================================================
# Native Schwarz in cell mode selected from XML: 4 blocks (from the cell overlap builder
# attached to the matrix) grown by one layer of face-adjacent cells (with ILU sub-solves the
# counts are close to graph mode; the overlap trends are checked in test_cell_schwarz)
@pytest.mark.parametrize("schwarz_type", ("restricted", "additive", "weighted"))
def test_gmres_schwarz_cell(schwarz_type):
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <overlap>1</overlap>
            <overlap_mode>cell</overlap_mode>
            <adjacency>face</adjacency>
            <base_layers>2</base_layers>
            <type>{0}</type>
            <pre type="ilu"></pre>
        </pre>
    </solver>
    """.format(schwarz_type)
    iteration_count = {"restricted": 58, "additive": 100, "weighted": 60}[schwarz_type]
    converged_error = 5.1147216970434615
    # The additive count depends on round-off: 94 to 107 seen with different compilers and threads
    its_tol = 0.1 if schwarz_type == "additive" else 0.05
    assert xml_setup(xml_file,petsc=False,cell_parts=4)
    assert validate_result(iteration_count,converged_error,its_tol)

#============================================================================
# Native Schwarz in cell mode with field based blocks selected from XML: on this single field
# system one group per field (`nlocal=-1`), or the field in group 2 of 2 (`nlocal=-2`, group 1
# empty), gives the blocks of the cell overlap builder, and so the counts of test_gmres_schwarz_cell
# (field based blocks of coupled fields are checked in test_cell_schwarz_fields)
@pytest.mark.parametrize("nlocal,groups", ((-1, None), (-2, 2)))
@pytest.mark.parametrize("schwarz_type", ("restricted", "weighted"))
def test_gmres_schwarz_cell_fields(schwarz_type, nlocal, groups):
    groups_node = "" if groups is None else "<groups>{0}</groups>".format(groups)
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="add_schwarz">
            <nlocal>{1}</nlocal>
            {2}
            <overlap>1</overlap>
            <overlap_mode>cell</overlap_mode>
            <adjacency>face</adjacency>
            <base_layers>2</base_layers>
            <type>{0}</type>
            <pre type="ilu"></pre>
        </pre>
    </solver>
    """.format(schwarz_type, nlocal, groups_node)
    iteration_count = {"restricted": 58, "weighted": 60}[schwarz_type]
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file,petsc=False,cell_parts=4)
    assert validate_result(iteration_count,converged_error)


#============================================================================
# Test native block-Jacobi and graph-mode Schwarz custom field groupings
def _bjacobi_xml(nlocal, groups=None, pre_type="block_jacobi", extra=""):
    if groups is not None:
        groups_line = "\n            <groups>{0}</groups>".format(groups)
    else:
        groups_line = ""
    return """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="{2}">
            <nlocal>{0}</nlocal>{1}{3}
            <solver type="lu"></solver>
        </pre>
    </solver>
    """.format(nlocal, groups_line, pre_type, extra)


def test_gmres_bjacobi_groups():
    '''Verify custom block-Jacobi field groupings on a 3-field coupled system in serial.

    Compares per-field splitting (nlocal=-1 and nlocal=-3 with groups 1 2 3), partial grouping
    coupling the strongly-linked fields (nlocal=-2 with groups 1 1 2), empty-group skipping
    (nlocal=-2 with groups 1 1 1 and 2 2 2, plus graph-mode Schwarz with overlap=1), and coupled
    nlocal=1 against solution energy and expected iteration ordering.
    '''
    def run_case(xml_str):
        assert xml_setup(xml_str, petsc=False, test_type=2)
        with open('xml.results', 'r') as fid:
            return int(fid.readline()), float(fid.readline())

    its_split, uu_split = run_case(_bjacobi_xml(-1))
    its_explicit_split, uu_explicit_split = run_case(_bjacobi_xml(-3, "1 2 3"))
    its_grouped, uu_grouped = run_case(_bjacobi_xml(-2, "1 1 2"))
    its_empty2, uu_empty2 = run_case(_bjacobi_xml(-2, "1 1 1"))
    its_empty1, uu_empty1 = run_case(_bjacobi_xml(-2, "2 2 2"))
    its_sw_empty, uu_sw_empty = run_case(_bjacobi_xml(-2, "1 1 1", pre_type="add_schwarz",
                                                      extra="\n            <overlap>1</overlap>\n            <type>additive</type>"))
    its_coupled, uu_coupled = run_case(_bjacobi_xml(1))

    for uu in (uu_split, uu_explicit_split, uu_grouped, uu_empty2, uu_empty1, uu_sw_empty):
        assert abs(uu - uu_coupled) < 1.E-6
    assert its_coupled == 1
    assert its_empty2 == 1
    assert its_empty1 == 1
    assert its_sw_empty == 1
    assert its_explicit_split == its_split
    assert 1 < its_grouped < its_split


@pytest.mark.mpi
def test_gmres_bjacobi_groups_mpi():
    '''Verify custom block-Jacobi field groupings on a 3-field coupled system under MPI.

    Checks that empty-group skipping (nlocal=-2, groups 1 1 1) matches nlocal=1, explicit per-field
    groups (nlocal=-3, groups 1 2 3) match nlocal=-1, and partial grouping (nlocal=-2, groups 1 1 2)
    reduces iterations relative to full per-field splitting while converging to the same energy.
    '''
    def run_case(xml_str):
        assert xml_setup(xml_str, petsc=False, nprocs=2, test_type=2)
        with open('xml.results', 'r') as fid:
            return int(fid.readline()), float(fid.readline())

    its_split, uu_split = run_case(_bjacobi_xml(-1))
    its_explicit_split, uu_explicit_split = run_case(_bjacobi_xml(-3, "1 2 3"))
    its_grouped, uu_grouped = run_case(_bjacobi_xml(-2, "1 1 2"))
    its_empty, uu_empty = run_case(_bjacobi_xml(-2, "1 1 1"))
    its_coupled, uu_coupled = run_case(_bjacobi_xml(1))

    for uu in (uu_split, uu_explicit_split, uu_grouped, uu_empty):
        assert abs(uu - uu_coupled) < 1.E-6
    assert its_empty == its_coupled
    assert its_explicit_split == its_split
    assert its_coupled < its_grouped < its_split


@pytest.mark.parametrize("nlocal,groups,expected_err", (
    (-2, None, 'Field groups ("groups") required for nlocal<-1'),
    (-2, "1 2", 'A field group ("groups") must be given for every field'),
    (-2, "0 1 2", 'Field groups ("groups") must lie in 1..-nlocal'),
    (-2, "1 2 3", 'Field groups ("groups") must lie in 1..-nlocal'),
))
def test_gmres_bjacobi_groups_invalid(nlocal, groups, expected_err):
    '''Verify that invalid or incomplete <groups> specifications abort with clear errors.'''
    assert xml_setup(_bjacobi_xml(nlocal, groups), petsc=False, test_type=2, expect_abort=expected_err)


#============================================================================
# Native LU and ILU single-precision (FP32) XML configuration tests. The block-Jacobi counts depend
# on the METIS partition of the 4 blocks: they are those with METIS built by build_libs.py (GKRAND),
# as in CI; distribution METIS packages give 78 (ILU) and 62 (LU).
@pytest.mark.parametrize("pre_type,overlap_line,iteration_count", (
    ("block_jacobi", "", 92),
    ("add_schwarz", "\n            <overlap>1</overlap>", 58),
))
def test_gmres_native_ilu_single_prec(pre_type, overlap_line, iteration_count):
    '''Verify native ILU(0) with <single_prec>T</single_prec> inside block-Jacobi and Schwarz.'''
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="{0}">
            <nlocal>4</nlocal>{1}
            <pre type="ilu">
                <package>native</package>
                <single_prec>T</single_prec>
            </pre>
        </pre>
    </solver>
    """.format(pre_type, overlap_line)
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file, petsc=False)
    assert validate_result(iteration_count, converged_error)


def test_gmres_native_lu_single_prec():
    '''Verify native LAPACK LU with <single_prec>T</single_prec> inside block-Jacobi.'''
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="block_jacobi">
            <nlocal>4</nlocal>
            <solver type="lu">
                <package>lapack</package>
                <single_prec>T</single_prec>
            </solver>
        </pre>
    </solver>
    """
    iteration_count = 69
    converged_error = 5.1147216970434615
    assert xml_setup(xml_file, petsc=False)
    assert validate_result(iteration_count, converged_error)

#============================================================================
# SuperLU ILUTP sub-solver of Schwarz (one subdomain per process grown by one layer across
# processes, as above) and of block-Jacobi with boundary overlap (full local matrix) on 2 processes,
# in double and single (FP32) precision (same iteration counts). Skipped without SuperLU, and FP32
# also without its FP32 routines.
@pytest.mark.mpi
@pytest.mark.parametrize("single_prec", ("F", "T"))
@pytest.mark.parametrize("pre_type", ("add_schwarz", "block_jacobi"))
def test_gmres_ilut_mpi2(pre_type, single_prec):
    pre_opts = {"add_schwarz": "<overlap>1</overlap><type>restricted</type>",
                "block_jacobi": "<boverlap>T</boverlap>"}[pre_type]
    xml_file = """
    <solver type="gmres">
        <its>-3</its>
        <nrits>20</nrits>
        <pre type="{0}">
            <nlocal>1</nlocal>
            {1}
            <pre type="ilu"><package>super</package><drop_tol>1.E-3</drop_tol><single_prec>{2}</single_prec></pre>
        </pre>
    </solver>
    """.format(pre_type, pre_opts, single_prec)
    iteration_count = {"add_schwarz": 9, "block_jacobi": 21}[pre_type]
    converged_error = 0.6394036978170452
    assert xml_setup(xml_file,petsc=False,nprocs=2,superlu=True,superlu_single=(single_prec == "T"))
    assert validate_result(iteration_count,converged_error)
