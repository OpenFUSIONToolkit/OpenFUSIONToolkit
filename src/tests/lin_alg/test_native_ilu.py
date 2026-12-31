#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
import os
import sys
import subprocess
import pytest
test_dir = os.path.abspath(os.path.dirname(__file__))
sys.path.append(os.path.abspath(os.path.join(test_dir, '..')))
from oft_testing import run_OFT, env_flag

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
 nbase={3}
 grid_order=1
/

&cube_options
 mesh_type=1
/

&test_ilu_options
 case_id={1}
 order={2}
 ilu_pkg='{4}'
/
"""

# ILU packages run on the operator tests: native ILU(0), SuperLU ILUTP and MKL ILU(0) (the last two
# skipped by the test program when OFT is built without SuperLU or MKL)
ILU_packages = ('native', 'super', 'mkl')

def write_input(nprocs, case_id, order=2, package='native'):
    # Distributed runs decompose the base mesh and refine once more
    nlevels = 3
    if nprocs > 1:
        nlevels = 4
    os.chdir(test_dir)
    with open('oft.in', 'w+') as fid:
        fid.write(oft_in_template.format(nlevels, case_id, order, 3, package))

def run_ilu(nprocs, case_id, nthreads=None, package='native'):
    write_input(nprocs, case_id, package=package)
    # Thread count for this run only (other tests use the caller's OMP_NUM_THREADS)
    omp_save = os.environ.get('OMP_NUM_THREADS')
    if nthreads is not None:
        os.environ['OMP_NUM_THREADS'] = str(nthreads)
    try:
        if not run_OFT("./test_native_ilu", nprocs, 60):
            return None
    finally:
        if omp_save is None:
            os.environ.pop('OMP_NUM_THREADS', None)
        else:
            os.environ['OMP_NUM_THREADS'] = omp_save
    with open('ilu.results', 'r') as fid:
        nfail = int(fid.readline())
        its = [int(val) for val in fid.readline().split()]
    if nfail != 0:
        print("FAILED: {0} ILU checks failed".format(nfail))
        return None
    return its

@pytest.mark.coverage
def test_ilu_local():
    '''ILU(0) on matrices built directly: one application solves banded systems with no dropped fill
    to round-off (ILU(0) is then the exact LU factorization), refactoring after value changes and after
    switching to matrices with a different pattern or size (detected automatically, or requested with
    update(full_update=.TRUE.)), matrices without a pattern whose structure is rebuilt in place with
    the same size (detected from the structure itself on update() without full_update), matrices
    without a global size (nrg=0, factored as local), sign-preserving replacement of small and zero
    pivots (checked against
    the solution with the replaced pivot), the diagonal shift (exact solve of the shifted matrix),
    deep copies of a factored solver, and single-precision (FP32) factors: the kernel factors match
    the double-precision ones to FP32 round-off and do not change when the matrix and scale factor are
    scaled by a power of 2, and the solver with single_prec solves badly scaled banded systems to FP32
    accuracy.'''
    assert run_ilu(1, 1) is not None

@pytest.mark.mpi
def test_ilu_local_mpi2():
    '''Local ILU(0) checks run independently on each of 2 processes.'''
    assert run_ilu(2, 1) is not None

@pytest.mark.parametrize("package", ILU_packages)
def test_ilu_poisson(package):
    '''GMRES on the Poisson equation preconditioned by ILU (native ILU(0) or SuperLU ILUTP) applied
    directly to the operator and by block-Jacobi with boundary overlap (ILU of the full local operator)
    on a single process; both must converge (true residual checked).'''
    its = run_ilu(1, 2, package=package)
    assert its is not None
    print("Iterations: ", its)
    assert min(its) > 0

@pytest.mark.mpi
@pytest.mark.parametrize("package", ILU_packages)
@pytest.mark.parametrize("nprocs", (2, 4))
def test_ilu_poisson_mpi(nprocs, package):
    '''GMRES on the Poisson equation preconditioned by block-Jacobi with boundary overlap: the ILU
    sub-solver factors the full local matrix of the distributed operator, which block-Jacobi requests
    explicitly (true residual checked).'''
    its = run_ilu(nprocs, 2, package=package)
    assert its is not None
    print("Iterations: ", its)
    assert its[1] > 0

@pytest.mark.parametrize("package", ILU_packages)
def test_ilu_direct_serial(package):
    '''ILU applied directly to the operator on a single process (not distributed) is allowed.'''
    its = run_ilu(1, 3, package=package)
    assert its is not None
    assert its[0] > 0

@pytest.mark.mpi
@pytest.mark.parametrize("package", ILU_packages)
def test_ilu_direct_mpi2_abort(package):
    '''ILU applied directly to an operator distributed across 2 processes aborts with a message
    asking for block-Jacobi or Schwarz, instead of factoring local values that lack contributions
    from other processes.'''
    if not env_flag('OFT_HAVE_MPI'):
        pytest.skip("Not compiled with MPI")
    write_input(2, 3, package=package)
    command = "mpirun --map-by :OVERSUBSCRIBE -np 2 ./test_native_ilu"
    timeout = 60
    if env_flag('OFT_DEBUG_TEST'):
        timeout *= 4
    result = subprocess.run(command, shell=True, stdout=subprocess.PIPE, stderr=subprocess.PIPE,
                            timeout=timeout)
    std_out = result.stdout.decode()
    std_err = result.stderr.decode()
    print(std_out)
    print(std_err)
    if std_out.find('SKIP TEST') > -1:
        pytest.skip("Configuration not supported")
    assert result.returncode != 0
    assert std_err.find('distributed across processes') > -1

@pytest.mark.coverage
@pytest.mark.parametrize("nthreads", (1, 2, 4))
def test_ilu_threaded(nthreads):
    '''Level-scheduled (OpenMP threaded) ILU(0) solve on a non-symmetric variant of the quadratic
    Lagrange Laplacian, run with 1, 2 and 4 threads: the schedules group rows by dependency level
    (checked against the matrix structure), the scheduled solve is used exactly when more than one
    thread is available, and its solutions are the same as those of the serial solve up to rounding
    (same operations in the same order for each row, but fused multiply-add contraction may differ;
    relative max-norm difference at most 1E-12, 1E-4 with FP32 factors) for real, complex and
    single-precision (FP32) factors, with and without replaced pivots and a diagonal shift, and 2 to 4
    threads. A repeated threaded solve with the same number of threads gives the same solution
    bitwise. Inside a parallel region the solve runs serially (bitwise equal to the serial solve),
    patterns without a diagonal entry in every row are never threaded, and the threaded ILU(0)
    solver matches the serial one up to rounding, also with single_prec.'''
    its = run_ilu(1, 5, nthreads)
    assert its is not None

@pytest.mark.mpi
def test_ilu_schwarz_mpi2():
    '''GMRES on the Poisson equation preconditioned by Schwarz (one subdomain per process, overlap 1)
    with ILU(0) on 2 processes and 2 threads, with and without the threaded solve: iteration
    counts must be equal and solutions the same up to rounding. Also reports wall times (end-to-end
    timing harness; larger cases are run by hand by raising nlevels and order in oft.in).'''
    its = run_ilu(2, 6, 2)
    assert its is not None
    print("Iterations: ", its)
    assert its[0] > 0 and its[0] == its[1]

def test_ilu_timing():
    '''Timing harness for the ILU(0) factorization and solve (Laplacian, quadratic Lagrange
    elements, one process) on a small mesh; checks that it runs and reports the timings, including
    the factorization and the serial and level-scheduled solves for 1, 2, 4, ... threads (up to
    OMP_NUM_THREADS).
    Larger cases are run by hand by raising nlevels and nbase (equal, for one process) and order
    in oft.in.'''
    write_input(1, 4)
    assert run_OFT("./test_native_ilu", 1, 60)
    with open('ilu_timing.results', 'r') as fid:
        nr, nnz = [int(val) for val in fid.readline().split()[:2]]
        tfactor, tsolve = [float(val) for val in fid.readline().split()[1:]]
    print("nr = {0}, nnz = {1}: factor {2:.3e} s, solve {3:.3e} s".format(nr, nnz, tfactor, tsolve))
    assert nr > 0 and nnz > 0
    assert tsolve > 0.0

@pytest.mark.coverage
def test_ilu_superlu():
    '''SuperLU ILUTP ("super" package) on matrices built directly: without dropping it is a complete
    LU (residual at round-off where ILU(0) is not), also for several right hand sides and matrices
    without a pattern, and does not modify the matrix values; refactoring after value changes and
    after changes of the numerical options reuses the column permutation and elimination tree and
    matches a new factorization bitwise; pattern and size changes, update(full_update=.TRUE.) and
    column permutation changes redo the symbolic setup; zero pivots are replaced and counted; copies
    of a factored solver factor anew and are deleted independently (no shared SuperLU factors); a
    matrix without a pattern rebuilt in place with the same size is refactored with a new symbolic
    setup; and changing the package of an initialized ILU solver (super/native) or LU solver
    (super/lapack) frees the storage of the previous package and solves exactly with the new one,
    for the LU solver also with three right hand sides whose additional storage (sec_rhs) is
    allocated by the caller and kept across the change. Skipped without SuperLU.'''
    assert run_ilu(1, 7) is not None

@pytest.mark.parametrize("nthreads", (2, 4))
def test_ilu_superlu_concurrent(nthreads):
    '''SuperLU ILUTP ("super") sub-solvers of block-Jacobi with 4 blocks on the quadratic Lagrange
    Laplacian, factored concurrently by nthreads threads (block sub-solvers are factored in parallel
    when check_thread allows it, ie. for SuperLU 5.2 and later) and one at a time, for each column
    ordering (natural, minimum degree on A'A and A'+A, COLAMD): over 10 repeated full factorizations
    (including the column ordering) the fill of the factors must equal the single-thread one and the
    preconditioned vector must be the same up to rounding (relative max-norm difference at most
    1E-12). With the default drop tolerance a different column ordering, eg. from a race in the
    ordering routines, changes both. Skipped without SuperLU.'''
    assert run_ilu(1, 11, nthreads) is not None

@pytest.mark.coverage
def test_ilu_superlu_fp32():
    '''Single-precision (FP32) SuperLU ILUTP ("super" package with single_prec) on matrices built
    directly: without dropping it solves to FP32 accuracy (and not to double round-off); with dropping
    it agrees with the double-precision ILUTP to FP32 round-off with the same fill; scaling the matrix
    by a power of 2 far below the FP32 range scales the solution exactly (the matrix is divided by its
    largest magnitude before the FP32 conversion); refactoring after value and option changes matches
    a new FP32 factorization bitwise; pattern and size changes and update(full_update=.TRUE.) redo the
    symbolic setup; several right hand sides (outside the FP32 range, and zero) are solved together;
    zero pivots are replaced and counted; the precision can be changed after deleting the solver; and
    copies of a factored solver factor anew and are deleted independently. Skipped without the
    single-precision SuperLU routines.'''
    assert run_ilu(1, 9) is not None

@pytest.mark.coverage
def test_ilu_mkl():
    '''MKL ILU(0) ("mkl" package) on matrices built directly, with the package-independent checks of
    test_ilu_local: one application solves banded systems with no dropped fill to round-off,
    refactoring after value changes and after switching to matrices with a different pattern or size
    (the factor storage and its copy of the structure are rebuilt), copies of a factored solver
    factor anew instead of sharing the MKL factors (deleting the original leaves the copy usable),
    and matrices without a pattern, also rebuilt in place with the same size. Skipped without MKL.'''
    assert run_ilu(1, 10) is not None

@pytest.mark.gpu
@pytest.mark.parametrize("nthreads", (1, 4))
def test_lu_cudss(nthreads):
    '''Direct LU solver with cuDSS ("cudss" package) on matrices built directly: solves to round-off after
    value changes (with the existing analysis), and after pattern or size changes that are not announced;
    1 to 5 right hand sides; without row permutation, for a matrix that needs row exchanges, and if the
    entries that need them move; rows with very different units; very large but accurate solutions of a
    nearly singular matrix; the solution stays that of the factored matrix if the matrix changes without
    an update; solutions are refined if pivots were replaced; FP32 factors are refined to double
    precision, also for values outside the FP32 range, and solutions for which this fails are reported;
    copies of a factored solver factor anew and are deleted independently; the package can be changed to
    and from "lapack"; and solvers can be used by several threads at once. Skipped without cuDSS.'''
    assert run_ilu(1, 12, nthreads) is not None

@pytest.mark.gpu
def test_lu_cudss_singular():
    '''cuDSS replaces small pivots instead of reporting a singular matrix. A solve with the (singular)
    Laplacian with natural boundary conditions must stop with a clear message. Skipped without cuDSS.'''
    write_input(1, 13)
    assert run_OFT("./test_native_ilu", 1, 60, expect_abort='matrix is singular')

@pytest.mark.gpu
def test_lu_cudss_no_gpu():
    '''The "cudss" package stops with a clear message if there is no GPU (hidden from CUDA here, so this
    also runs on hosts without one). Skipped without cuDSS.'''
    write_input(1, 12)
    assert run_OFT("CUDA_VISIBLE_DEVICES= ./test_native_ilu", 1, 60, expect_abort='no NVIDIA GPU available')

def test_ilu_compare():
    '''Comparison harness for native ILU(0) and SuperLU ILUTP at drop tolerances 1E-2, 1E-3 and 1E-4
    (the last also with a larger fill bound) and MILU variants on the quadratic Lagrange Laplacian
    (one process): all preconditioned GMRES solves converge, ILUTP with the default drop tolerance
    (1E-3) needs fewer iterations than ILU(0), a larger drop tolerance does not need fewer, and a
    smaller one with a larger fill bound does not need more. The single-precision (FP32) ILU(0) and
    ILUTP (drop tolerances 1E-3 and 1E-4; ILUTP only with the single-precision SuperLU routines) need
    about as many iterations as their double-precision counterparts, with about the same fill.
    Reports factorization and solve times and the fill of the factors; larger cases are run by hand
    by raising nlevels, nbase and order in oft.in. Skipped without SuperLU.'''
    write_input(1, 8)
    assert run_OFT("./test_native_ilu", 1, 120)
    with open('ilu.results', 'r') as fid:
        assert int(fid.readline()) == 0
    with open('ilu_compare.results', 'r') as fid:
        nr, nnz = [int(val) for val in fid.readline().split()]
        rows = {}
        for line in fid:
            if line.strip():
                vals = line.split()
                rows[int(vals[0])] = (int(vals[4]), int(vals[5]))
    its = [rows[k][1] for k in range(1, 9)]
    print("nr = {0}, nnz = {1}, iterations: {2}".format(nr, nnz, [rows[k][1] for k in sorted(rows)]))
    assert min(its) > 0
    # Configurations 1-5: native ILU(0), then ILUTP (SILU) with drop_tol 1E-2, 1E-3, 1E-4 and 1E-4 with
    # fill_factor 30 (with the default bound of 10, 1E-4 can reach the bound on larger meshes, where
    # entries are then dropped by size alone and the preconditioner weakens)
    assert its[2] < its[0]
    assert its[4] <= its[2] <= its[1]
    # Configurations 9-11: FP32 native ILU(0), ILUTP with drop_tol 1E-3, and 1E-4 with fill_factor 30,
    # against their FP64 counterparts 1, 3 and 5 (ILUTP ones missing without single-precision SuperLU)
    for k32, k64 in ((9, 1), (10, 3), (11, 5)):
        if k32 not in rows:
            continue
        nnz32, its32 = rows[k32]
        nnz64, its64 = rows[k64]
        assert abs(its32 - its64) <= max(2, 0.1*its64)
        assert abs(nnz32 - nnz64) <= 0.02*nnz64
