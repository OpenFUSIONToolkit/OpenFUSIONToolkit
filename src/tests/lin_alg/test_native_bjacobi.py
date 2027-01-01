#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import os
import sys
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT

# LU packages: 1 SuperLU, 2 SuperLU-DIST, 3 MUMPS, 4 UMFPACK, 5 MKL, 6 STRUMPACK, 7 LAPACK, 8 cuDSS
cudss = pytest.param(8, marks=pytest.mark.gpu)
LU_solvers = (1,2,3,4,5,6,cudss)
dist_LU_solvers = (2,3,6)
# ILU packages: 0 native ILU(0), 1 SuperLU ILUTP (default options), 5 MKL ILU(0)
ILU_solvers = (0,1,5)
FP32_LU_solvers = (1,2,7,cudss)
# FP32 ILU packages: 0 native ILU(0), 1 SuperLU ILUTP (skipped without single-precision SuperLU)
FP32_ILU_solvers = (0,1)
row_perm_LU_solvers = (2,3,5,6,cudss)

# Basic template for input file
oft_in_template = """
&runtime_options
 ppn=1
 debug=0
 test_run=T
/

&mesh_options
 meshname='cube'
 cad_type=92
 nlevels={0}
 nbase={7}
 grid_order=1
/

&cube_options
 mesh_type=1
{5}
/

&test_bj_options
 nlocal={1}
 sol_type={2}
 use_ilu={3}
 dist_lu={4}
 direct_pre={8}
 single_prec={9}
 row_perm={10}
 grnd_dir={6}
/
"""

# Common setup function and process handling
def native_bjacobi_setup(nprocs=1, nlocal=1, sol_type=1, use_ilu='F', dist_lu='F', ref_per='F,F,F', direct_pre='F', single_prec='F', row_perm='T', expect_abort=None):
    nbase = 3
    # For periodic grids center the cube and place the grounding point on a (non-periodic) z-face,
    # using a coarser grid to limit the cost of the repeated factorizations
    if ref_per == 'F,F,F':
        per_lines = ''
        grnd_dir = 0
    else:
        per_lines = ' ref_per={0}\n shift=-0.5,-0.5,-0.5'.format(ref_per)
        grnd_dir = 3
        nbase = 2
    nlevels = nbase
    if nprocs > 1:
        nlevels = nbase+1
    #
    os.chdir(test_dir)
    with open('oft.in','w+') as fid:
        fid.write(oft_in_template.format(nlevels, nlocal, sol_type, use_ilu, dist_lu, per_lines, grnd_dir, nbase, direct_pre, single_prec, row_perm))
    return run_OFT("./test_native_bjacobi", nprocs, 60, expect_abort=expect_abort)

def validate_result(iteration_count,converged_error):
    #
    fid = open('bjacobi.results','r')
    its_test = int(fid.readline())
    if iteration_count is not None:
        if its_test>iteration_count*1.05:
            print("FAILED: Iteration count incorrect!")
            print("  Expected = {0}".format(iteration_count))
            print("  Actual =   {0}".format(its_test))
            return False
    error_test = float(fid.readline())
    if abs(converged_error-error_test) > 1.E-6:
        print("FAILED: Residual error incorrect!")
        print("  Expected = {0}".format(converged_error))
        print("  Actual =   {0}".format(error_test))
        return False
    return True

def ilu_count(solver_type, ilu0_count, ilut_count):
    # Expected iterations for an ILU package: the ILU(0) packages share counts.
    # With several blocks or MPI ranks the counts depend on the METIS partition: these are for METIS
    # as built by build_libs.py (GKRAND=ON); distribution packages use the C library's rand() and
    # partition differently. ILUTP (default options) is close to an exact factorization of each block,
    # so its counts should stay close to those of the matching LU case.
    if solver_type == 1:
        return ilut_count
    return ilu0_count

#============================================================================
#
def check_solver(nprocs,nlocal,sol_type,iteration_count,converged_error,use_ilu='F',dist_lu='F',ref_per='F,F,F',direct_pre='F',single_prec='F',row_perm='T'):
    assert native_bjacobi_setup(nprocs,nlocal,sol_type,use_ilu=use_ilu,dist_lu=dist_lu,ref_per=ref_per,direct_pre=direct_pre,single_prec=single_prec,row_perm=row_perm)
    assert validate_result(iteration_count,converged_error)

# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_base(solver_type):
    iteration_count = 1
    converged_error = 1.4688646289584524
    check_solver(1, 1, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_base_nlocal2(solver_type):
    iteration_count = 41
    converged_error = 1.4688646289584524
    check_solver(1, 2, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_base_nlocal2_part(solver_type):
    iteration_count = 46
    converged_error = 1.4688646289584524
    check_solver(1, -2, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_mpi2(solver_type):
    iteration_count = 50
    converged_error = 1.4688646289584524
    check_solver(2, 1, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_mpi2_nlocal2(solver_type):
    iteration_count = 56
    converged_error = 1.4688646289584524
    check_solver(2, 2, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_mpi2_nlocal2_part(solver_type):
    iteration_count = 57
    converged_error = 1.4688646289584524
    check_solver(2, -2, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_mpi4(solver_type):
    iteration_count = 60
    converged_error = 1.4688646289584524
    check_solver(4, 1, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_mpi4_nlocal2(solver_type):
    iteration_count = 65
    converged_error = 1.4688646289584524
    check_solver(4, 2, solver_type, iteration_count, converged_error)
# Test runner for base test case
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_mpi4_nlocal2_part(solver_type):
    iteration_count = 65
    converged_error = 1.4688646289584524
    check_solver(4, -2, solver_type, iteration_count, converged_error)

# Test runner for direct solve of the full distributed system (serial falls back to local)
@pytest.mark.parametrize("nprocs", (1,2,4))
@pytest.mark.parametrize("solver_type", dist_LU_solvers)
def test_LU_dist(solver_type,nprocs):
    iteration_count = 1
    converged_error = 1.4688646289584524
    check_solver(nprocs, 1, solver_type, iteration_count, converged_error, dist_lu='T')

# LU factorization without pre-factorization row permutation (eg. MC64), as used for preconditioning
@pytest.mark.parametrize("solver_type", row_perm_LU_solvers)
def test_LU_base_norowperm(solver_type):
    iteration_count = 1
    converged_error = 1.4688646289584524
    check_solver(1, 1, solver_type, iteration_count, converged_error, row_perm='F')
@pytest.mark.parametrize("solver_type", row_perm_LU_solvers)
def test_LU_mpi2_nlocal2_norowperm(solver_type):
    iteration_count = 56
    converged_error = 1.4688646289584524
    check_solver(2, 2, solver_type, iteration_count, converged_error, row_perm='F')
# Full distributed system (serial falls back to local) including refactorization checks
@pytest.mark.parametrize("nprocs", (1,2,4))
@pytest.mark.parametrize("solver_type", dist_LU_solvers)
def test_LU_dist_norowperm(solver_type,nprocs):
    iteration_count = 1
    converged_error = 1.4688646289584524
    check_solver(nprocs, 1, solver_type, iteration_count, converged_error, dist_lu='T', row_perm='F')

# Periodic grid (x and y): block-Jacobi with nlocal=1 factors the locally-owned submatrix,
# which excludes the redundant rows of periodic images
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_periodic_bjacobi(solver_type):
    iteration_count = 1
    converged_error = 3.7946416900090698
    check_solver(1, 1, solver_type, iteration_count, converged_error, ref_per='T,T,F')
# Periodic grid (x and y) using the LU solver directly as the preconditioner (serial local
# factorization, including refactorization checks), which must give the same solution
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", LU_solvers)
def test_LU_periodic(solver_type):
    iteration_count = 1
    converged_error = 3.7946416900090698
    check_solver(1, 1, solver_type, iteration_count, converged_error, dist_lu='T', ref_per='T,T,F')


# Periodic grid (x and y): block-Jacobi with nlocal=1 and an ILU sub-solver
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_periodic_bjacobi(solver_type):
    iteration_count = ilu_count(solver_type, 60, 9)
    converged_error = 3.7946416900090698
    check_solver(1, 1, solver_type, iteration_count, converged_error, use_ilu='T', ref_per='T,T,F')
# Periodic grid (x and y) using the ILU solver directly as the preconditioner, which factors
# the same locally-owned submatrix as block-Jacobi
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_periodic(solver_type):
    iteration_count = ilu_count(solver_type, 60, 9)
    converged_error = 3.7946416900090698
    check_solver(1, 1, solver_type, iteration_count, converged_error, use_ilu='T', direct_pre='T', ref_per='T,T,F')

# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_base(solver_type):
    iteration_count = ilu_count(solver_type, 40, 8)
    converged_error = 1.4688646289584524
    check_solver(1, 1, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_base_nlocal2(solver_type):
    iteration_count = ilu_count(solver_type, 59, 42)
    converged_error = 1.4688646289584524
    check_solver(1, 2, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_base_nlocal2_part(solver_type):
    iteration_count = ilu_count(solver_type, 61, 46)
    converged_error = 1.4688646289584524
    check_solver(1, -2, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_mpi2(solver_type):
    iteration_count = ilu_count(solver_type, 64, 50)
    converged_error = 1.4688646289584524
    check_solver(2, 1, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_mpi2_nlocal2(solver_type):
    iteration_count = ilu_count(solver_type, 69, 55)
    converged_error = 1.4688646289584524
    check_solver(2, 2, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_mpi2_nlocal2_part(solver_type):
    iteration_count = ilu_count(solver_type, 67, 57)
    converged_error = 1.4688646289584524
    check_solver(2, -2, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_mpi4(solver_type):
    iteration_count = ilu_count(solver_type, 68, 60)
    converged_error = 1.4688646289584524
    check_solver(4, 1, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_mpi4_nlocal2(solver_type):
    iteration_count = ilu_count(solver_type, 73, 65)
    converged_error = 1.4688646289584524
    check_solver(4, 2, solver_type, iteration_count, converged_error, use_ilu='T')
# Test runner for base test case
@pytest.mark.parametrize("solver_type", ILU_solvers)
def test_ILU_mpi4_nlocal2_part(solver_type):
    iteration_count = ilu_count(solver_type, 70, 64)
    converged_error = 1.4688646289584524
    check_solver(4, -2, solver_type, iteration_count, converged_error, use_ilu='T')

# Single-precision (FP32) LU and native ILU(0) preconditioner tests
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", FP32_LU_solvers)
def test_LU_base_fp32(solver_type):
    iteration_count = 3
    converged_error = 1.4688646289584524
    check_solver(1, 1, solver_type, iteration_count, converged_error, single_prec='T')

@pytest.mark.parametrize("solver_type", FP32_LU_solvers)
def test_LU_base_nlocal2_fp32(solver_type):
    iteration_count = 42
    converged_error = 1.4688646289584524
    check_solver(1, 2, solver_type, iteration_count, converged_error, single_prec='T')

@pytest.mark.coverage
@pytest.mark.parametrize("nprocs", (1, 2))
def test_LU_dist_fp32(nprocs):
    iteration_count = 3
    converged_error = 1.4688646289584524
    check_solver(nprocs, 1, 2, iteration_count, converged_error, dist_lu='T', single_prec='T')

@pytest.mark.parametrize("nprocs", (1, 2))
def test_LU_dist_fp32_norowperm(nprocs):
    iteration_count = 3
    converged_error = 1.4688646289584524
    check_solver(nprocs, 1, 2, iteration_count, converged_error, dist_lu='T', single_prec='T', row_perm='F')

@pytest.mark.coverage
def test_LU_periodic_fp32():
    iteration_count = 3
    converged_error = 3.7946416900090698
    check_solver(1, 1, 7, iteration_count, converged_error, dist_lu='T', ref_per='T,T,F', single_prec='T')

# Single-process FP32 ILU runs also check that a matrix scaled far below the FP32 range gives the
# same (scaled) solution; FP32 ILUTP needs as many iterations as the FP64 one
@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", FP32_ILU_solvers)
def test_ILU_base_fp32(solver_type):
    iteration_count = ilu_count(solver_type, 40, 8)
    converged_error = 1.4688646289584524
    check_solver(1, 1, solver_type, iteration_count, converged_error, use_ilu='T', single_prec='T')

@pytest.mark.coverage
@pytest.mark.parametrize("solver_type", FP32_ILU_solvers)
def test_ILU_mpi2_fp32(solver_type):
    iteration_count = ilu_count(solver_type, 64, 50)
    converged_error = 1.4688646289584524
    check_solver(2, 1, solver_type, iteration_count, converged_error, use_ilu='T', single_prec='T')

@pytest.mark.parametrize("solver_type", FP32_ILU_solvers)
def test_ILU_periodic_fp32(solver_type):
    iteration_count = ilu_count(solver_type, 60, 9)
    converged_error = 3.7946416900090698
    check_solver(1, 1, solver_type, iteration_count, converged_error, use_ilu='T', direct_pre='T', ref_per='T,T,F', single_prec='T')

@pytest.mark.coverage
@pytest.mark.parametrize("solver_type,use_ilu,expected_msg", (
    (3, 'F', 'Single-precision (FP32) not yet supported for MUMPS'),
    (4, 'F', 'Single-precision (FP32) not supported by UMFPACK'),
    (5, 'F', 'Single-precision (FP32) not yet supported for MKL-PARDISO'),
    (5, 'T', 'Single-precision (FP32) not supported for MKL ILU0'),
    (6, 'F', 'Single-precision (FP32) not yet supported for STRUMPACK'),
))
def test_fp32_unsupported(solver_type, use_ilu, expected_msg):
    assert native_bjacobi_setup(1, 1, solver_type, use_ilu=use_ilu, single_prec='T', expect_abort=expected_msg)
