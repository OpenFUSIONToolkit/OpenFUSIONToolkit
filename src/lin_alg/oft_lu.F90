!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_lu.F90
!
!> Native module for direct and incomplete LU solves.
!!
!! Direct solves (@ref oft_lusolver), available packages:
!! - "lapack": LAPACK (dgetrf, dgetrs; dense)
!! - "super": SuperLU (dgstrf, dgstrs)
!! - "superd": SuperLU-DIST
!! - "umfpack": UMFPACK
!! - "mumps": MUMPS
!! - "strumpack": STRUMPACK
!! - "mkl": PARDISO (MKL interface)
!! - "cudss": cuDSS (NVIDIA GPUs)
!!
!! Incomplete LU solves (@ref oft_ilusolver), available packages:
!! - "native": ILU(0) with the native kernels of @ref oft_native_kernels (default without MKL)
!! - "mkl": ILU(0) from MKL (dcsrilu0; default with MKL)
!! - "super": threshold-based incomplete LU (ILUTP) from SuperLU (dgsitrf, dgstrs)
!!
!! @note Local solves are supported by all packages. Solves of the full distributed
!! system are supported by SuperLU-DIST, MUMPS, and STRUMPACK (if built with MPI support)
!! (see @ref oft_lusolver::distributed). Incomplete LU solves are local only
!! (distributed matrices must be factored inside a "block_jacobi" or "add_schwarz"
!! preconditioner).
!!
!! @authors Chris Hansen
!! @date May 2014
!! @ingroup doxy_oft_lin_alg
!------------------------------------------------------------------------------
MODULE oft_lu
USE, INTRINSIC :: iso_c_binding, ONLY: c_bool, c_int, c_int64_t, c_float, c_double, c_ptr, c_null_ptr, c_f_pointer, &
  c_loc, c_associated
USE oft_local
USE oft_base
USE oft_device, ONLY: oft_dev_array, oft_dev_use, oft_dev_use_vec, oft_dev_create, oft_dev_delete, oft_dev_get, &
  oft_dev_to_device, oft_dev_host_changed
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_graph, OFT_ACCESS_READ, OFT_ACCESS_WRITE, OFT_ACCESS_READWRITE
USE oft_solver_base, ONLY: oft_solver
USE oft_native_la, ONLY: oft_native_matrix, oft_native_submatrix, native_matrix_cast, native_pattern_diag, &
  native_pattern_ilu_sched, oft_native_dense_matrix, oft_native_dense_cmatrix, oft_native_vector
USE oft_native_kernels_dev, ONLY: nkd_norm_inf, nkd_copy
USE oft_native_kernels_dev_lu, ONLY: nkd_lu_rhs, nkd_lu_sol
USE oft_gpu_lib, ONLY: gpu_chol_factor, gpu_chol_inverse, gpu_lu_factor, gpu_lu_solve, gpu_lib_error
USE oft_native_kernels, ONLY: nk_ilu0_factor, nk_ilu0_solve, nk_ilu0_sched_values, &
  native_ilu_sched, native_ilu_sched_build, native_ilu_sched_free, native_ilu_sched_stats, &
  native_ilu_sched_active
IMPLICIT NONE
#include "local.h"
#ifdef HAVE_MUMPS
#include "dmumps_struc.h"
#endif
#ifdef HAVE_MKL_PARDISO
#define HAVE_MKL
#endif
#ifdef HAVE_MKL
#define DEF_LU_PACK "mkl"
#define DEF_ILU_PACK "mkl"
#else
#define DEF_ILU_PACK "native"
#endif
#if !defined(DEF_LU_PACK) && defined(HAVE_STRUMPACK)
#define DEF_LU_PACK "strumpack"
#endif
#if !defined(DEF_LU_PACK) && defined(HAVE_UMFPACK)
#define DEF_LU_PACK "umfpack"
#endif
#if !defined(DEF_LU_PACK) && defined(HAVE_MUMPS)
#define DEF_LU_PACK "mumps"
#endif
#if !defined(DEF_LU_PACK) && defined(HAVE_SUPERLU)
#define DEF_LU_PACK "super"
#endif
#if !defined(DEF_LU_PACK) && defined(HAVE_SUPERLU_DIST)
#define DEF_LU_PACK "superd"
#endif
#if !defined(DEF_LU_PACK)
#define DEF_LU_PACK "none"
#endif
PRIVATE
PUBLIC lapack_matinv, lapack_cholesky, native_dense_cholesky_inv, native_dense_lu_solve
#ifdef HAVE_CUDSS
PUBLIC oft_cudss_stats
#endif
!------------------------------------------------------------------------------
!> Native ILU(0) preconditioner information object
!!
!! The factorization and solve are the `nk_ilu0_factor` and `nk_ilu0_solve` kernels
!! of @ref oft_native_kernels (IKJ ILU(0), see Y. Saad, "Iterative Methods for Sparse
!! Linear Systems", 2nd ed., SIAM (2003), Sec. 10.3). The factors are
!! stored in the CSR layout of the matrix (`kr`/`lc`), with the unit-diagonal L to the
!! left of each diagonal entry, U to its right and the inverted pivot in the diagonal
!! entry itself, in double precision (`fac`) or, with `single_prec`, in single
!! precision (`fac_r4`, factors of the matrix divided by the solver's scale factor).
!! The diagonal locations come from the matrix's pattern
!! (@ref oft_native_la::native_pattern_diag "native_pattern_diag", shared by all
!! matrices and solvers using the pattern), or from a private index for matrices
!! without one. The level schedules used by the threaded solve are likewise those
!! of the pattern (@ref oft_native_la::native_pattern_ilu_sched
!! "native_pattern_ilu_sched") or private ones; they depend on the structure only,
!! so they serve both precisions. Owned storage is allocatable so that copies of a
!! solver (eg. `ALLOCATE(..., source=)` in block-Jacobi) are independent deep copies.
!------------------------------------------------------------------------------
TYPE :: native_ilu_struc
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: fac !< Factor values in the CSR layout of the matrix [nnz]
  REAL(r4), ALLOCATABLE, DIMENSION(:) :: fac_r4 !< Single-precision factor values (`single_prec`), laid out as `fac` [nnz]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: dloc !< Diagonal locations, for matrices without a pattern only [nr]
  !> Diagonal locations of the matrix pattern [nr] (reference only, owned by the pattern;
  !! valid while the solver's symbolic key matches the matrix)
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: pdloc => NULL()
  !> Level schedules, for matrices without a pattern only (threaded solver only) [1]
  !!
  !! NVHPC workaround: an array of size 1, as polymorphic copies (`ALLOCATE(..., source=)`)
  !! made by nvfortran (26.5 and 26.9) mark an unallocated scalar component as allocated,
  !! and share some of the arrays inside an allocated one with the original
  TYPE(native_ilu_sched), ALLOCATABLE, DIMENSION(:) :: sched
  !> Level schedules of the matrix pattern (reference only, owned by the pattern; valid
  !! while the solver's symbolic key matches the matrix)
  TYPE(native_ilu_sched), POINTER :: psched => NULL()
  !> Factor values reordered for the threaded solve [nnz] (only while it is used)
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: sfac
  !> Single-precision factor values reordered for the threaded solve [nnz] (only while it is used)
  REAL(r4), ALLOCATABLE, DIMENSION(:) :: sfac_r4
END TYPE native_ilu_struc
!------------------------------------------------------------------------------
!> Matrix structure a factorization was set up for (symbolic setup is redone when it changes)
!!
!! Identified by the matrix's non-zero pattern (@ref oft_native_pattern::id, which is
!! never reused) when the matrix has one, otherwise by the contents of its row pointer
!! and column list (copied here), together with the number of rows and non-zeros.
!! Comparing contents rather than addresses also detects a structure rebuilt in place
!! (or in arrays reallocated at the same addresses) with the same size; it costs one
!! pass over the structure per check, for matrices without a pattern only.
!------------------------------------------------------------------------------
TYPE :: lu_symbolic_key
  INTEGER(i8) :: pattern_id = -1 !< Id of the matrix pattern (0 if the matrix has none, -1 if not set up)
  INTEGER(i4) :: nr = -1 !< Number of rows
  INTEGER(i4) :: nnz = -1 !< Number of non-zeros
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: kr !< Copy of the row pointer (matrices without a pattern) [nr+1]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: lc !< Copy of the column list (matrices without a pattern) [nnz]
END TYPE lu_symbolic_key
!------------------------------------------------------------------------------
!> SuperLU solver information
!------------------------------------------------------------------------------
TYPE :: superlu_struc
  INTEGER(i4) :: col_perm = -1 !< Column permutation to use (-1 for default)
#ifdef OFT_MPI_F08
  TYPE(mpi_comm) :: comm = MPI_COMM_NULL !< Private MPI communicator for SuperLU-DIST
#else
  INTEGER(i4) :: comm = MPI_COMM_NULL !< Private MPI communicator for SuperLU-DIST
#endif
  TYPE(C_PTR) :: f_factors = C_NULL_PTR !< SuperLU factors pointer
  TYPE(C_PTR) :: grid_handle = C_NULL_PTR !< SuperLU-DIST processor grid pointer
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: kr => NULL() !< Row pointer (0-based indices)
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: lc => NULL() !< Col pointer (0-based indices)
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: csc_map => NULL() !< Col pointer (0-based indices)
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: csc_vals => NULL() !< Col pointer (0-based indices)
  REAL(r4), POINTER, CONTIGUOUS, DIMENSION(:) :: csc_vals_r4 => NULL() !< Single-precision CSC values (SuperLU-DIST local)
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: lc_orig => NULL() !< Unpermuted copy of `lc` (SuperLU-DIST only)
END TYPE superlu_struc
!------------------------------------------------------------------------------
!> SuperLU incomplete LU (ILUTP) solver information ("super" package of @ref oft_ilusolver)
!!
!! The 0-based index copies are rebuilt with the symbolic setup. They are allocatable,
!! so copies of a solver are independent. The factor handle cannot be copied: it is
!! only used and freed by the structure that created it (identified by its address in
!! `owner`), and a copy factors anew on its next application instead. The handle is
!! created, used and freed by the SuperLU interface of one precision (`single`), as
!! the double- and single-precision factors are not interchangeable.
!------------------------------------------------------------------------------
TYPE :: superlu_ilu_struc
  INTEGER(i4) :: col_perm = -2 !< Column permutation of the current symbolic setup (-2 if none)
  LOGICAL :: single = .FALSE. !< Precision of `f_factors` (`.TRUE.` for single-precision factors)
  TYPE(C_PTR) :: f_factors = C_NULL_PTR !< SuperLU factor handle
  TYPE(C_PTR) :: owner = C_NULL_PTR !< Address of the structure that created `f_factors`
  INTEGER(c_int), ALLOCATABLE, DIMENSION(:) :: kr !< Row pointer (0-based indices) [nr+1]
  INTEGER(c_int), ALLOCATABLE, DIMENSION(:) :: lc !< Column indices (0-based indices) [nnz]
END TYPE superlu_ilu_struc
!------------------------------------------------------------------------------
!> MKL ILU(0) solver information ("mkl" package of @ref oft_ilusolver)
!!
!! The factors are held by the MKL interface (`oft_mkl_ilu_c`), together with private
!! copies of the matrix structure. As for @ref superlu_ilu_struc, the factor handle
!! cannot be copied: it is only used and freed by the structure that created it
!! (identified by its address in `owner`), and a copy factors anew on its next
!! application instead.
!------------------------------------------------------------------------------
TYPE :: mkl_ilu_struc
  TYPE(C_PTR) :: f_factors = C_NULL_PTR !< MKL ILU(0) factor handle
  TYPE(C_PTR) :: owner = C_NULL_PTR !< Address of the structure that created `f_factors`
END TYPE mkl_ilu_struc
!------------------------------------------------------------------------------
!> STRUMPACK solver information
!!
!! Numerical options left at their default values (`-1`) use the STRUMPACK defaults.
!!
!! @note When compression is enabled it is applied to the frontal matrices, so the
!! factorization (and each solve) is approximate. This is intended for use as a
!! preconditioner (eg. block-Jacobi sub-solver). STRUMPACK's iterative refinement and
!! Krylov outer solvers are not supported, so `iter_refine` must be `.FALSE.`.
!!
!! @note A refactorization with the same non-zero pattern (`update(.FALSE.)`) reuses the
!! fill-reducing reordering and MC64 matching/scaling computed at the last full
!! factorization, for both local and distributed (`distributed`) solves. STRUMPACK only
!! pivots within each front, so after large changes in matrix values the solution can be
!! inaccurate unless a full factorization is requested with `update(.TRUE.)`, even though
!! the non-zero pattern has not changed. A full factorization is also performed
!! automatically if the non-zero pattern or any of the options below has changed since
!! the last factorization.
!!
!! @note If `use_gpu` is set, offload is enabled in builds for AMD GPUs (`OFT_GPU_BACKEND=amd`) and
!! STRUMPACK was built with HIP, factorizations use the GPU for matrices of sufficient size (see
!! @ref oft_device::oft_dev_use "oft_dev_use"), one at a time. If STRUMPACK was also built with MAGMA
!! the factors stay on the GPU, which is then used for solves too. Everything uses the CPU for
!! factorizations with compression and distributed ones.
!------------------------------------------------------------------------------
TYPE :: strumpack_struc
  INTEGER(i4) :: comp_type = -1 !< Compression type (0 -> none, 1 -> HSS, 2 -> BLR, -1 -> default [none])
  INTEGER(i4) :: leaf_size = -1 !< Size of leaf/tile blocks for compression
  INTEGER(i4) :: max_rank = -1 !< Maximum rank of compressed blocks
  INTEGER(i4) :: min_sep_size = -1 !< Minimum separator size for compression
  LOGICAL :: verbose = .FALSE. !< Print STRUMPACK compression/factorization information
  LOGICAL :: use_gpu = .FALSE. !< Factor (and solve) on the GPU if offload is enabled and supported?
  REAL(r8) :: comp_rel_tol = -1.d0 !< Relative compression tolerance
  REAL(r8) :: comp_abs_tol = -1.d0 !< Absolute compression tolerance
  TYPE(C_PTR) :: f_factors = C_NULL_PTR !< STRUMPACK factorization pointer
  INTEGER(i4), POINTER, DIMENSION(:) :: kr => NULL() !< Row pointer (0-based indices)
  INTEGER(i4), POINTER, DIMENSION(:) :: lc => NULL() !< Column indices (0-based indices)
END TYPE strumpack_struc
!------------------------------------------------------------------------------
!> Data for cuDSS solves with vectors on the GPU
!------------------------------------------------------------------------------
TYPE :: cudss_dev_struc
  LOGICAL :: current = .FALSE. !< Scale factors are those of the current factorization?
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: rscale => NULL() !< Row scale factors [n]
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: cscale => NULL() !< Column scale factors [n]
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: b => NULL() !< Scaled right hand side (double precision, only used on the GPU) [n]
  REAL(r4), POINTER, CONTIGUOUS, DIMENSION(:) :: b4 => NULL() !< Scaled right hand side (single precision, only used on the GPU) [n]
  REAL(r4), POINTER, CONTIGUOUS, DIMENSION(:) :: x4 => NULL() !< Solution of the scaled system (single precision, only used on the GPU) [n]
  TYPE(oft_dev_array) :: dev_rscale !< Device copy of `rscale`
  TYPE(oft_dev_array) :: dev_cscale !< Device copy of `cscale`
  TYPE(oft_dev_array) :: dev_b !< Device copy of `b`
  TYPE(oft_dev_array) :: dev_b4 !< Device copy of `b4`
  TYPE(oft_dev_array) :: dev_x4 !< Device copy of `x4`
END TYPE cudss_dev_struc
!------------------------------------------------------------------------------
!> Size of cuDSS solutions relative to the right hand side from which to compute the residual (scaled system)
REAL(r8), PARAMETER :: cudss_max_growth = 1.d12
!------------------------------------------------------------------------------
!> NVIDIA cuDSS solver information
!!
!! The factors, and copies of the matrix and right hand sides, are held on the GPU by the
!! cuDSS interface (`cudss_bridge.c`). As for @ref superlu_ilu_struc, the handle cannot be
!! copied: it is only used and freed by the structure that created it (identified by its
!! address in `owner`), and a copy of a solver starts again without one.
!!
!! @note A refactorization with the same non-zero pattern (`update(.FALSE.)`) reuses the
!! ordering of the last full factorization, and its row permutation if there is one. Rows
!! and columns are always scaled anew. cuDSS only pivots within blocks: if pivots are too
!! small and `row_perm` is set, the analysis is repeated with a row permutation (matching and
!! scaling), which is then kept until the next full factorization or until more pivots are too
!! small with it than at first. A full factorization is also performed automatically if the
!! non-zero pattern or `row_perm` has changed since the last factorization.
!!
!! @note In double precision, solutions are refined if pivots were replaced, even without
!! `iter_refine` (as PARDISO does).
!------------------------------------------------------------------------------
TYPE :: cudss_struc
  TYPE(cudss_dev_struc), POINTER :: dev => NULL() !< Data for solves with vectors on the GPU, if used
  LOGICAL :: verbose = .FALSE. !< Print factor size, memory use and times?
  LOGICAL :: warned = .FALSE. !< Inaccurate solution reported since the last factorization?
  INTEGER(i4) :: nreplaced = 0 !< Number of pivots replaced in the last factorization
  !> Values of the last factored matrix (the matrix may be changed without a new factorization) [nnz]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: vals
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: row_scale !< Scale factors for rows of the last factored matrix [nr]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: col_scale !< Scale factors for columns of the last factored matrix [nr]
  TYPE(C_PTR) :: f_factors = C_NULL_PTR !< cuDSS solver handle
  TYPE(C_PTR) :: owner = C_NULL_PTR !< Address of the structure that created `f_factors`
END TYPE cudss_struc
!------------------------------------------------------------------------------
!> Pardiso solver information
!------------------------------------------------------------------------------
TYPE :: pardiso_struc
  INTEGER(i4) :: mtype = 11 !< Matrix type (1 -> real/symmetric, 11 -> real/nonsymmetric)
  INTEGER(i4) :: msglvl = 0 !< Controls message output (0 -> no output, 1 -> print some stats)
  INTEGER(i8) :: pt(64) = 0 !< Handle to internal data structure
  INTEGER(i4) :: iparm(64) = 0 !< This array is used to pass various parameters to Intel MKL PARDISO
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: perm => NULL() !< Permutation vector
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: kr => NULL() !< Private copy of the row pointer (1-based), see @ref pardiso_set_graph
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: lc => NULL() !< Private copy of the column indices (1-based), see @ref pardiso_set_graph
  TYPE(C_PTR) :: f_factors = C_NULL_PTR !< ILU0 factors pointer
END TYPE pardiso_struc
!------------------------------------------------------------------------------
!> Row-distributed matrix information for parallel direct solves
!!
!! Each process holds the full rows corresponding to its locally-owned vector
!! entries, which are numbered contiguously in rank order.
!------------------------------------------------------------------------------
TYPE :: lu_dist_struc
  LOGICAL :: active = .FALSE. !< Is a distributed solve being performed?
#ifdef OFT_MPI_F08
  TYPE(mpi_comm) :: comm = MPI_COMM_NULL !< Private MPI communicator for solver package
#else
  INTEGER(i4) :: comm = MPI_COMM_NULL !< Private MPI communicator for solver package
#endif
  INTEGER(i4) :: ng = 0 !< Global number of rows
  INTEGER(i4) :: nloc = 0 !< Number of locally-owned rows
  INTEGER(i4) :: offset = 0 !< Number of rows owned by lower ranks
  INTEGER(i4) :: nnz = 0 !< Number of non-zeros in locally-owned rows
  INTEGER(i4) :: nproc_con = 0 !< Number of neighboring processes
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: proc_con => NULL() !< Ranks of neighboring processes [nproc_con]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: counts => NULL() !< Number of rows owned by each process [nprocs]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: displs => NULL() !< Number of rows owned by lower ranks for each process [nprocs]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: rows => NULL() !< Global indices (1-based) of locally-owned rows [nloc]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: kr => NULL() !< Row pointer (1-based) [nloc+1]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: lc => NULL() !< Global column indices (1-based) [nnz]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: irn => NULL() !< Global row indices (1-based) [nnz]
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: vals => NULL() !< Matrix values [nnz]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: loc_src => NULL() !< Local matrix entries in locally-owned rows
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: loc_dst => NULL() !< Location of `loc_src` entries in `vals`
  TYPE(oft_1d_int), POINTER, DIMENSION(:) :: send_map => NULL() !< Local matrix entries to send to each neighbor
  TYPE(oft_1d_int), POINTER, DIMENSION(:) :: recv_map => NULL() !< Location in `vals` of entries received from each neighbor
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: src_kr => NULL() !< Row pointer of native matrix used in setup [nr+1]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: src_lc => NULL() !< Column indices of native matrix used in setup [nnz]
  !---Distributed solution returned by the solver package ("mumps" only)
  LOGICAL :: sol_map_valid = .FALSE. !< Is the solution redistribution map current?
  INTEGER(i4) :: nsol = 0 !< Number of solution entries returned on this process
  REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_loc => NULL() !< Solution entries returned on this process [nsol]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: isol_loc => NULL() !< Global indices (1-based) of `sol_loc` entries [nsol]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_perm => NULL() !< `sol_loc` entries ordered by destination process [nsol]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_scounts => NULL() !< Solution entries sent to each process [nprocs]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_sdispls => NULL() !< Offsets of entries sent to each process [nprocs]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_rcounts => NULL() !< Solution entries received from each process [nprocs]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_rdispls => NULL() !< Offsets of entries received from each process [nprocs]
  INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: sol_ridx => NULL() !< Locally-owned row of each received entry [nloc]
END TYPE lu_dist_struc
!------------------------------------------------------------------------------
!> LU solver class
!------------------------------------------------------------------------------
TYPE, PUBLIC, EXTENDS(oft_solver) :: oft_lusolver
  LOGICAL :: refactor = .TRUE. !< Refactor solution on next application
  LOGICAL :: update_graph = .TRUE. !< Perform full factorization including symbolic steps
  !> Factor the full local matrix of a distributed matrix (`Mfull`, refreshed with
  !! `update_slice`) instead of its local values. Set by @ref oft_native_solvers::oft_bjprecond
  !! "block-Jacobi" with `boundary_overlap`. Distributed matrices are rejected otherwise,
  !! except when the locally-owned submatrix is factored (redundant periodic rows, see
  !! @ref lu_use_slice), which takes precedence over this flag.
  LOGICAL :: full_local = .FALSE.
  LOGICAL(kind=c_bool) :: iter_refine = .FALSE. !< Perform iterative refinement
  LOGICAL :: single_prec = .FALSE. !< Factor and solve in single precision (FP32)
  LOGICAL, PRIVATE :: factor_single = .FALSE. !< Precision mode of currently allocated factors
  REAL(r8), PRIVATE :: a_scale = 1.d0 !< Matrix scale factor for single-precision factorization
  !> Factor the full distributed system across all processes ("superd", "mumps", and "strumpack" only).
  !! Ignored when the system is not distributed (eg. serial runs or local blocks). Changes to the
  !! matrix's sparsity pattern are detected automatically and trigger a full factorization.
  LOGICAL :: distributed = .FALSE.
  !> Permute rows to place large entries on the diagonal before factorization ("superd" [MC64],
  !! "strumpack" [MC64 matching and scaling], "mkl" [weighted matching and scaling, `iparm(11)` and `iparm(13)`],
  !! "cudss" [matching and scaling, only if pivots are too small without it],
  !! and "mumps" [`ICNTL(6)`] only).
  !! Disabling the row permutation is often advantageous when the solver is used as a preconditioner.
  LOGICAL(kind=c_bool) :: row_perm = .TRUE.
  INTEGER(i4) :: nrhs = 1 !< Number of right hand sides
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: ipiv => NULL() !< Row pivot array ("lapack" only)
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:,:) :: atmp => NULL() !< Local dense matrix ("lapack" only)
  REAL(r4), POINTER, CONTIGUOUS, DIMENSION(:,:) :: atmp_r4 => NULL() !< Local single-precision dense matrix ("lapack" only)
  REAL(r8), POINTER, DIMENSION(:,:) :: sec_rhs => NULL() !< Storage for additional RHS data
  CHARACTER(LEN=9) :: package = DEF_LU_PACK !< Factorization package
  !> Package the solver was initialized with (owner of the package storage, freed by
  !! `delete`). A change of `package` while initialized reinitializes the solver.
  CHARACTER(LEN=9), PRIVATE :: init_package = ''
#if defined( HAVE_SUPERLU ) || defined( HAVE_SUPERLU_DIST ) || defined( HAVE_UMFPACK )
  TYPE(superlu_struc) :: superlu_struct !< SuperLU solver information
#endif
#ifdef HAVE_STRUMPACK
  TYPE(strumpack_struc) :: strumpack_struct !< STRUMPACK solver information
#endif
#ifdef HAVE_MKL
  TYPE(pardiso_struc) :: pardiso_struct !< MKL/PARDISO solver information
#endif
#ifdef HAVE_MUMPS
  TYPE(DMUMPS_STRUC) :: mumps_struct !< MUMPS solver information
#endif
#ifdef HAVE_CUDSS
  TYPE(cudss_struc) :: cudss_struct !< cuDSS solver information
  TYPE(lu_symbolic_key), PRIVATE :: cudss_key !< Matrix structure the cuDSS analysis was done for
#endif
  TYPE(lu_dist_struc) :: dist !< Distributed matrix information
  !> Submatrix of locally-owned rows/columns, factored in place of the full local matrix
  !! when it contains redundant rows from periodicity (see @ref lu_use_slice)
  TYPE(oft_native_submatrix), POINTER :: A_slice => NULL()
CONTAINS
  !> Solve linear system
  PROCEDURE :: apply => lusolver_apply
  !> Setup solver from XML node
  PROCEDURE :: setup_from_xml => lusolver_setup_xml
  !> Update solver with new settings/operators and refactor
  PROCEDURE :: update => lusolver_update
  !> Check thread safety
  PROCEDURE :: check_thread => lusolver_check_thread
  !> Clean-up internal storage
  PROCEDURE :: delete => lusolver_delete
END TYPE oft_lusolver
!------------------------------------------------------------------------------
!> ILU solver class
!!
!! Packages (`package`):
!! - "native": ILU(0) with the native kernels (no fill outside the matrix pattern).
!!   Options: `pivot_tol`, `diag_shift`, `threaded` and `single_prec`.
!! - "mkl": ILU(0) from MKL. No options (`single_prec` is not supported).
!! - "super": threshold-based ILU with partial pivoting (ILUTP) from SuperLU
!!   (`dgsitrf`, the factorization of the `dgsisx` driver, without its equilibration
!!   and MC64 row permutation). Options: `drop_tol`, `fill_factor`, `milu`,
!!   `col_perm`, `fill_tol`, `pivot_thresh` and `single_prec` (`sgsitrf`, which
!!   requires a SuperLU library with single-precision routines, `HAVE_SUPERLU_SINGLE`).
!!   Requires OFT to be built with SuperLU. The factorization and solve are
!!   thread-safe for SuperLU 5 and later; for older versions calls are serialized and
!!   @ref ilusolver_check_thread "check_thread" returns `.FALSE.`.
!!
!! With `single_prec` ("native" and "super") the matrix is divided by its largest
!! magnitude (`a_scale`) and factored in single precision (FP32); each right hand side
!! is divided by its own largest magnitude for the FP32 solve, and the solution is
!! scaled back in double precision. This keeps the factorization within the FP32 range
!! for matrices of any scale. The "super" tolerances (`drop_tol`, `fill_tol`) are
!! relative to the magnitudes of the matrix columns, so the scaling does not change
!! them, but a `drop_tol` near or below FP32 round-off (about 1E-7) keeps entries that
!! are round-off noise. The precision cannot be changed while the solver is
!! initialized (delete it first).
!!
!! The symbolic setup (and for "super" the column ordering) is redone on first use,
!! on `update(full_update=.TRUE.)`, whenever the non-zero pattern or size of the
!! matrix changes (for matrices without a pattern object, whenever the contents of
!! their row pointer or column list change) and when `package` is changed, which also
!! frees the storage of the previous package; the numerical factorization is redone
!! after any call to `update`.
!! For "super" a numerical refactorization reuses the column permutation and
!! elimination tree (`SamePattern`), which depend on the pattern only, so it gives
!! the same factors as a full factorization of the new values (dropping is applied
!! anew to the new values).
!!
!! If the matrix contains redundant rows from periodicity, the locally-owned
!! submatrix is factored instead, for all packages (see @ref lu_use_slice).
!------------------------------------------------------------------------------
TYPE, PUBLIC, EXTENDS(oft_solver) :: oft_ilusolver
  LOGICAL :: refactor = .TRUE. !< Refactor solution on next application
  LOGICAL :: update_graph = .TRUE. !< Perform full factorization including symbolic steps
  LOGICAL :: single_prec = .FALSE. !< Factor and solve in single precision (FP32)
  LOGICAL, PRIVATE :: factor_single = .FALSE. !< Precision mode of currently allocated factors
  REAL(r8), PRIVATE :: a_scale = 1.d0 !< Matrix scale factor for single-precision factorization
  !> Factor the full local matrix of a distributed matrix (`Mfull`, refreshed with
  !! `update_slice`) instead of its local values. Set by @ref oft_native_solvers::oft_bjprecond
  !! "block-Jacobi" with `boundary_overlap`. Distributed matrices are rejected otherwise,
  !! except when the locally-owned submatrix is factored (redundant periodic rows, see
  !! @ref lu_use_slice), which takes precedence over this flag.
  LOGICAL :: full_local = .FALSE.
  INTEGER(i4) :: nrhs = 1 !< Number of right hand sides
  !> Relative small-pivot threshold ("native" only): a pivot smaller in magnitude than
  !! `pivot_tol` times the largest magnitude in its row of the matrix is replaced by
  !! that value, keeping its sign (0 to only catch exact zero pivots)
  REAL(r8) :: pivot_tol = 1.d-12
  !> Diagonal shift ("native" only): factor \f$ A + \alpha \mathrm{diag}(A) \f$ instead of \f$ A \f$
  REAL(r8) :: diag_shift = 0.d0
  !> Use the level-scheduled (OpenMP threaded) solve ("native" only; the factorization
  !! is serial). Results are the same either way up to rounding (eg. from fused
  !! multiply-add contraction), in double and in single precision, with the same
  !! operations in the same order for each row; the threaded solve is only
  !! used when called outside of a parallel region and when the level structure of the
  !! matrix makes it worthwhile (see @ref oft_native_kernels_base::native_ilu_sched_build
  !! "native_ilu_sched_build"). Disabling takes effect at the next application;
  !! enabling at the next symbolic setup (eg. `update(full_update=.TRUE.)`), where the
  !! schedules are fetched (only when more than one thread is available).
  LOGICAL :: threaded = .TRUE.
  !> Drop tolerance ("super" only, SuperLU `ILU_DropTol`): entries of the factors smaller
  !! than `drop_tol` in relative magnitude are dropped (see the SuperLU documentation for
  !! the exact rules). With 0 only the fill bound of `fill_factor` drops entries, so a large
  !! enough `fill_factor` gives a complete LU factorization.
  REAL(r8) :: drop_tol = 1.d-3
  !> Fill factor ("super" only, SuperLU `ILU_FillFactor`): bound on the growth of the
  !! number of non-zeros of the factors relative to the matrix (column-wise area rule)
  REAL(r8) :: fill_factor = 10.d0
  !> Modified ILU variant ("super" only, SuperLU `ILU_MILU`): 0 -> standard ILU,
  !! 1/2/3 -> SMILU_1/2/3 (dropped entries are added to the diagonal: their sum,
  !! the magnitude of their sum, or the sum of their magnitudes)
  INTEGER(i4) :: milu = 0
  !> Column permutation ("super" only, as for @ref oft_lusolver): -1 -> default (COLAMD),
  !! 0 -> natural ordering, 1 -> minimum degree on A'*A, 2 -> minimum degree on A'+A,
  !! 3 -> approximate minimum degree (COLAMD). Changes take effect at the next symbolic setup.
  INTEGER(i4) :: col_perm = -1
  !> Zero pivot replacement threshold ("super" only, SuperLU `ILU_FillTol`)
  REAL(r8) :: fill_tol = 1.d-2
  !> Diagonal pivoting threshold ("super" only, SuperLU `DiagPivotThresh`): 0 -> always
  !! keep the diagonal pivot, 1 -> partial pivoting
  REAL(r8) :: pivot_thresh = 0.1d0
  !> Number of pivots replaced in the last factorization ("native": small pivots, see
  !! `pivot_tol`; "super": zero pivots, see `fill_tol`)
  INTEGER(i4) :: npivot_replaced = 0
  !> Number of non-zeros of the factors (L+U, diagonal counted once) in the last factorization
  INTEGER(i8) :: nnz_factor = 0
  REAL(r8), POINTER, DIMENSION(:,:) :: sec_rhs => NULL() !< Storage for additional RHS data
  CHARACTER(LEN=7) :: package = DEF_ILU_PACK !< Factorization package
  !> Package of the current setup. A change of `package` while initialized redoes
  !! the symbolic setup, which frees the storage of all packages.
  CHARACTER(LEN=7), PRIVATE :: setup_package = ''
  TYPE(lu_symbolic_key) :: sym_key !< Matrix structure the factor storage was set up for
  TYPE(native_ilu_struc) :: native_struct !< Data for native iLU solver
#if defined( HAVE_SUPERLU )
  TYPE(superlu_ilu_struc) :: superlu_ilu !< SuperLU ILUTP solver information
#endif
#ifdef HAVE_MKL
  TYPE(mkl_ilu_struc) :: mkl_ilu !< MKL ILU(0) solver information
#endif
  !> Submatrix of locally-owned rows/columns, factored in place of the full local matrix
  !! when it contains redundant rows from periodicity (see @ref lu_use_slice)
  TYPE(oft_native_submatrix), POINTER :: A_slice => NULL()
CONTAINS
  !> Solve linear system
  PROCEDURE :: apply => ilusolver_apply
  !> Setup solver from XML node
  PROCEDURE :: setup_from_xml => ilusolver_setup_xml
  !> Update solver with new settings/operators and refactor
  PROCEDURE :: update => ilusolver_update
  !> Check thread safety
  PROCEDURE :: check_thread => ilusolver_check_thread
  !> Clean-up internal storage
  PROCEDURE :: delete => ilusolver_delete
END TYPE oft_ilusolver
INTERFACE
#ifdef HAVE_SUPERLU
!------------------------------------------------------------------------------
!> Interface to dgssv from SuperLU
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dgssv(iopt,n,nnz,nrhs,values,colind, &
    rowptr,b,ldb,f_factors,col_perm,iter_refine,info) BIND(C,NAME="oft_superlu_dgssv_c")
  IMPORT c_bool, c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> performs LU decomposition for the
  !! first time, 2 -> performs triangular solve, 3 -> refactor matrix with the
  !! same non-zero pattern, 4 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve (nrhs=1 only)
  REAL(c_double), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind [n+1]
  REAL(c_double), DIMENSION(n), INTENT(inout) :: b !< Right hand side -> overwritten with solution [n]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Lowest dimension of vector `b` [n]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU internal data storage
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method (0 -> natural ordering,
  !! 1 -> min degree on A'*A, 2 -> min degree on A'+A, 3 -> approx min degree
  !! for unsymmetric matrices)
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  INTEGER(c_int), INTENT(out) :: info !< Solver return status (not currently used)
  END SUBROUTINE oft_superlu_dgssv
#ifdef HAVE_SUPERLU_SINGLE
!------------------------------------------------------------------------------
!> Interface to single-precision sgssv from SuperLU
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_sgssv(iopt,n,nnz,nrhs,values,colind, &
    rowptr,b,ldb,f_factors,col_perm,iter_refine,info) BIND(C,NAME="oft_superlu_sgssv_c")
  IMPORT c_bool, c_int, c_float, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> factor, 2 -> solve, 3 -> refactor, 4 -> free)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_float), DIMENSION(*), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Column indices in CRS format [nnz]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Row pointer into colind [n+1]
  REAL(c_float), DIMENSION(*), INTENT(inout) :: b !< Right hand side -> overwritten with solution [ldb,nrhs]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Leading dimension of vector `b` [n]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU internal data storage
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  INTEGER(c_int), INTENT(out) :: info !< Solver return status
  END SUBROUTINE oft_superlu_sgssv
#endif
!------------------------------------------------------------------------------
!> Interface to the incomplete LU factorization (ILUTP, dgsitrf) and solve of SuperLU
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dgsisx(iopt,n,nnz,nrhs,values,colind,rowptr,b,ldb,f_factors, &
    col_perm,drop_tol,fill_factor,fill_tol,pivot_thresh,milu,nnz_lu,info) BIND(C,NAME="oft_superlu_dgsisx_c")
  IMPORT c_int, c_int64_t, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> factorization (an existing
  !! one is freed first), 2 -> triangular solve, 3 -> refactor a matrix with the same non-zero
  !! pattern, 4 -> free all the storage)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve (iopt 2)
  REAL(c_double), DIMENSION(*), INTENT(in) :: values !< Matrix values in CSR format [nnz] (iopt 1/3)
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Column indices in CSR format, 0-based [nnz] (iopt 1/3)
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Row pointer into colind, 0-based [n+1] (iopt 1/3)
  REAL(c_double), DIMENSION(*), INTENT(inout) :: b !< Right hand sides -> overwritten with solutions [ldb,nrhs] (iopt 2)
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Leading dimension of `b`
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU internal data storage (C_NULL_PTR after
  !! iopt 4 and after a failed factorization)
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method (iopt 1; -1 -> default,
  !! 0 -> natural ordering, 1 -> min degree on A'*A, 2 -> min degree on A'+A, 3 -> COLAMD)
  REAL(c_double), VALUE, INTENT(in) :: drop_tol !< Drop tolerance (`ILU_DropTol`)
  REAL(c_double), VALUE, INTENT(in) :: fill_factor !< Fill factor bound (`ILU_FillFactor`)
  REAL(c_double), VALUE, INTENT(in) :: fill_tol !< Zero pivot replacement threshold (`ILU_FillTol`)
  REAL(c_double), VALUE, INTENT(in) :: pivot_thresh !< Diagonal pivoting threshold (`DiagPivotThresh`)
  INTEGER(c_int), VALUE, INTENT(in) :: milu !< Modified ILU variant (`ILU_MILU`; 0 -> SILU, 1-3 -> SMILU_1-3)
  INTEGER(c_int64_t), INTENT(out) :: nnz_lu !< Non-zeros of L+U (iopt 1/3)
  INTEGER(c_int), INTENT(out) :: info !< Return status (0 -> success, <0 -> invalid argument,
  !! 1..n -> number of zero pivots replaced (iopt 1/3), >n -> memory allocation failure (iopt 1/3))
  END SUBROUTINE oft_superlu_dgsisx
#ifdef HAVE_SUPERLU_SINGLE
!------------------------------------------------------------------------------
!> Interface to the single-precision incomplete LU factorization (ILUTP, sgsitrf) and
!! solve of SuperLU
!!
!! Arguments as for @ref oft_superlu_dgsisx, with single-precision values and right
!! hand sides. Factor handles are not interchangeable with those of
!! @ref oft_superlu_dgsisx.
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_sgsisx(iopt,n,nnz,nrhs,values,colind,rowptr,b,ldb,f_factors, &
    col_perm,drop_tol,fill_factor,fill_tol,pivot_thresh,milu,nnz_lu,info) BIND(C,NAME="oft_superlu_sgsisx_c")
  IMPORT c_int, c_int64_t, c_float, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> factorization (an existing
  !! one is freed first), 2 -> triangular solve, 3 -> refactor a matrix with the same non-zero
  !! pattern, 4 -> free all the storage)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve (iopt 2)
  REAL(c_float), DIMENSION(*), INTENT(in) :: values !< Matrix values in CSR format [nnz] (iopt 1/3)
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Column indices in CSR format, 0-based [nnz] (iopt 1/3)
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Row pointer into colind, 0-based [n+1] (iopt 1/3)
  REAL(c_float), DIMENSION(*), INTENT(inout) :: b !< Right hand sides -> overwritten with solutions [ldb,nrhs] (iopt 2)
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Leading dimension of `b`
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU internal data storage (C_NULL_PTR after
  !! iopt 4 and after a failed factorization)
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method (iopt 1)
  REAL(c_double), VALUE, INTENT(in) :: drop_tol !< Drop tolerance (`ILU_DropTol`)
  REAL(c_double), VALUE, INTENT(in) :: fill_factor !< Fill factor bound (`ILU_FillFactor`)
  REAL(c_double), VALUE, INTENT(in) :: fill_tol !< Zero pivot replacement threshold (`ILU_FillTol`)
  REAL(c_double), VALUE, INTENT(in) :: pivot_thresh !< Diagonal pivoting threshold (`DiagPivotThresh`)
  INTEGER(c_int), VALUE, INTENT(in) :: milu !< Modified ILU variant (`ILU_MILU`; 0 -> SILU, 1-3 -> SMILU_1-3)
  INTEGER(c_int64_t), INTENT(out) :: nnz_lu !< Non-zeros of L+U (iopt 1/3)
  INTEGER(c_int), INTENT(out) :: info !< Return status (as for @ref oft_superlu_dgsisx)
  END SUBROUTINE oft_superlu_sgsisx
#endif
#endif
#ifdef HAVE_SUPERLU_DIST
!------------------------------------------------------------------------------
!> Interface to dgssv from SuperLU-DIST (local only)
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dist_dgssv(iopt,n,nnz,nrhs,values,colind, &
    rowptr,b,ldb,grid_handle,f_factors,col_perm,iter_refine,row_perm,info) BIND(C,NAME="oft_superlu_dist_dgssv_c")
  IMPORT c_bool, c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> performs LU decomposition for the
  !! first time, 2 -> performs triangular solve, 3 -> refactor matrix with the
  !! same non-zero pattern, 4 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve (nrhs=1 only)
  REAL(c_double), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind [n+1]
  REAL(c_double), DIMENSION(n), INTENT(inout) :: b !< Right hand side -> overwritten with solution [n]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Lowest dimension of vector `b` [n]
  TYPE(c_ptr), VALUE, INTENT(in) :: grid_handle !< Pointer to SuperLU-DIST communication object
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU-DIST internal data storage
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method (0 -> natural ordering,
  !! 1 -> min degree on A'*A, 2 -> min degree on A'+A, 3 -> approx min degree
  !! for unsymmetric matrices)
  LOGICAL(c_bool), VALUE, INTENT(in) :: row_perm !< Permute rows (MC64) before factorization?
  INTEGER(c_int), INTENT(inout) :: info !< Solver return status (not currently used)
  END SUBROUTINE oft_superlu_dist_dgssv
!------------------------------------------------------------------------------
!> Interface to dgssv from SuperLU
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dist_slugrid(iopt,slu_comm,nprow,npcol,grid_handle,info) BIND(C,NAME="oft_superlu_dist_slugrid_c")
  IMPORT c_int, c_double, c_ptr
#ifdef OFT_MPI_F08
  IMPORT mpi_comm
#endif
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> Setup grid, 2 -> Clear/Release grid)
#ifdef OFT_MPI_F08
  TYPE(mpi_comm), INTENT(in) :: slu_comm !< MPI communicator for processor grid (must be MPI_COMM_SELF)
#else
  INTEGER(c_int), INTENT(in) :: slu_comm
#endif
  INTEGER(c_int), VALUE, INTENT(in) :: nprow !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: npcol !< Number of non-zeros
  TYPE(c_ptr), INTENT(inout) :: grid_handle !< Pointer to SuperLU-DIST processor grid
  INTEGER(c_int), INTENT(inout) :: info !< Solver return status (not currently used)
  END SUBROUTINE oft_superlu_dist_slugrid
!------------------------------------------------------------------------------
!> Interface to pdgssvx from SuperLU-DIST (row-distributed matrix)
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dist_pdgssvx(iopt,n,nnz_loc,m_loc,fst_row,nrhs,values,colind, &
    rowptr,b,ldb,grid_handle,f_factors,iter_refine,row_perm,info) BIND(C,NAME="oft_superlu_dist_pdgssvx_c")
  IMPORT c_bool, c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> performs LU decomposition with
  !! a new non-zero pattern, 2 -> performs triangular solve, 3 -> refactor matrix with the
  !! same non-zero pattern, 4 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Global number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz_loc !< Number of non-zeros in local rows
  INTEGER(c_int), VALUE, INTENT(in) :: m_loc !< Number of local rows
  INTEGER(c_int), VALUE, INTENT(in) :: fst_row !< Global index of first local row (0-based)
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_double), DIMENSION(*), INTENT(in) :: values !< Local matrix values in CRS format [nnz_loc]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Global column indices (1-based) in CRS format [nnz_loc]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Row pointer (1-based) into colind [m_loc+1]
  REAL(c_double), DIMENSION(*), INTENT(inout) :: b !< Local rows of RHS -> overwritten with solution [ldb,nrhs]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Leading dimension of `b` (>= m_loc)
  TYPE(c_ptr), VALUE, INTENT(in) :: grid_handle !< Pointer to SuperLU-DIST processor grid
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU-DIST internal data storage
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  LOGICAL(c_bool), VALUE, INTENT(in) :: row_perm !< Permute rows (MC64) before factorization?
  INTEGER(c_int), INTENT(out) :: info !< Solver return status
  END SUBROUTINE oft_superlu_dist_pdgssvx
#ifdef HAVE_SUPERLU_DIST_SINGLE
!------------------------------------------------------------------------------
!> Interface to single-precision sgssv from SuperLU-DIST (local only)
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dist_sgssv(iopt,n,nnz,nrhs,values,colind, &
    rowptr,b,ldb,grid_handle,f_factors,col_perm,iter_refine,row_perm,info) BIND(C,NAME="oft_superlu_dist_sgssv_c")
  IMPORT c_bool, c_int, c_float, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> factor, 2 -> solve, 3 -> refactor, 4 -> free)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_float), DIMENSION(*), INTENT(in) :: values !< Matrix values in CSC format [nnz]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Row indices in CSC format [nnz]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Column pointer into colind [n+1]
  REAL(c_float), DIMENSION(*), INTENT(inout) :: b !< Right hand side -> overwritten with solution [ldb,nrhs]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Leading dimension of vector `b` [n]
  TYPE(c_ptr), VALUE, INTENT(in) :: grid_handle !< Pointer to SuperLU-DIST communication object
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU-DIST internal data storage
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  LOGICAL(c_bool), VALUE, INTENT(in) :: row_perm !< Permute rows (MC64) before factorization?
  INTEGER(c_int), INTENT(inout) :: info !< Solver return status
  END SUBROUTINE oft_superlu_dist_sgssv
!------------------------------------------------------------------------------
!> Interface to single-precision psgssvx from SuperLU-DIST (row-distributed matrix)
!------------------------------------------------------------------------------
  SUBROUTINE oft_superlu_dist_psgssvx(iopt,n,nnz_loc,m_loc,fst_row,nrhs,values,a_scale,colind, &
    rowptr,b,ldb,grid_handle,f_factors,iter_refine,row_perm,info) BIND(C,NAME="oft_superlu_dist_psgssvx_c")
  IMPORT c_bool, c_int, c_float, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> factor, 2 -> solve, 3 -> refactor, 4 -> free)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Global number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz_loc !< Number of non-zeros in local rows
  INTEGER(c_int), VALUE, INTENT(in) :: m_loc !< Number of local rows
  INTEGER(c_int), VALUE, INTENT(in) :: fst_row !< Global index of first local row (0-based)
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_double), DIMENSION(*), INTENT(in) :: values !< Local matrix values in CRS format [nnz_loc] (scaled and cast to FP32 in C)
  REAL(c_double), VALUE, INTENT(in) :: a_scale !< Global matrix max-abs scale factor for FP32 conversion
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Global column indices (1-based) in CRS format [nnz_loc]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Row pointer (1-based) into colind [m_loc+1]
  REAL(c_float), DIMENSION(*), INTENT(inout) :: b !< Local rows of RHS -> overwritten with solution [ldb,nrhs]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Leading dimension of `b` (>= m_loc)
  TYPE(c_ptr), VALUE, INTENT(in) :: grid_handle !< Pointer to SuperLU-DIST processor grid
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to SuperLU-DIST internal data storage
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  LOGICAL(c_bool), VALUE, INTENT(in) :: row_perm !< Permute rows (MC64) before factorization?
  INTEGER(c_int), INTENT(out) :: info !< Solver return status
  END SUBROUTINE oft_superlu_dist_psgssvx
#endif
#endif
#ifdef HAVE_STRUMPACK
!------------------------------------------------------------------------------
!> Interface to sparse (multifrontal) LU factorization from STRUMPACK
!------------------------------------------------------------------------------
  SUBROUTINE oft_strumpack_sparse(iopt,n,nnz,nrhs,values,colind,rowptr,b,ldb, &
    f_factors,comp_type,rel_tol,abs_tol,leaf_size,max_rank,min_sep_size, &
    verbose,matching,gpu,info) BIND(C,NAME="oft_strumpack_sparse_c")
  IMPORT c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> performs LU decomposition for the
  !! first time, 2 -> performs solve, 3 -> refactor matrix with the
  !! same non-zero pattern [full factorization if options changed], 4 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_double), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format (0-based) [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind (0-based) [n+1]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Lowest dimension of vector `b` [n]
  REAL(c_double), DIMENSION(ldb,nrhs), INTENT(inout) :: b !< Right hand side -> overwritten with solution [ldb,nrhs]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to STRUMPACK internal data storage
  INTEGER(c_int), VALUE, INTENT(in) :: comp_type !< Compression type (0 -> none, 1 -> HSS, 2 -> BLR, -1 -> default)
  REAL(c_double), VALUE, INTENT(in) :: rel_tol !< Relative compression tolerance (<=0 -> default)
  REAL(c_double), VALUE, INTENT(in) :: abs_tol !< Absolute compression tolerance (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: leaf_size !< Size of leaf/tile blocks (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: max_rank !< Maximum rank of compressed blocks (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: min_sep_size !< Minimum separator size for compression (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: verbose !< Print STRUMPACK information (0 -> no, 1 -> yes)
  INTEGER(c_int), VALUE, INTENT(in) :: matching !< Row permutation from MC64 matching (0 -> none, 1 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: gpu !< Device number of GPU to use (-1 -> use the CPU)
  INTEGER(c_int), INTENT(out) :: info !< Solver return status (0 -> success)
  END SUBROUTINE oft_strumpack_sparse
#ifdef HAVE_STRUMPACK_MPI
!------------------------------------------------------------------------------
!> Interface to distributed sparse (multifrontal) LU factorization from STRUMPACK
!!
!! Must be called collectively by all processes, with locally-owned rows in CRS format
!------------------------------------------------------------------------------
  SUBROUTINE oft_strumpack_dist(iopt,n,nnz_loc,m_loc,values,colind,rowptr,dist,b, &
    comm,f_factors,comp_type,rel_tol,abs_tol,leaf_size,max_rank,min_sep_size, &
    verbose,matching,info) BIND(C,NAME="oft_strumpack_dist_c")
  IMPORT c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> performs LU decomposition for the
  !! first time, 2 -> performs solve, 3 -> refactor matrix with the
  !! same non-zero pattern [full factorization if options changed], 4 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Global number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz_loc !< Number of non-zeros in locally-owned rows
  INTEGER(c_int), VALUE, INTENT(in) :: m_loc !< Number of locally-owned rows
  REAL(c_double), DIMENSION(*), INTENT(in) :: values !< Matrix values in CRS format [nnz_loc]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: colind !< Global column indices in CRS format (1-based) [nnz_loc]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: rowptr !< Local row pointer into colind (1-based) [m_loc+1]
  INTEGER(c_int), DIMENSION(*), INTENT(in) :: dist !< First global row (0-based) on each process [nprocs+1]
  REAL(c_double), DIMENSION(*), INTENT(inout) :: b !< Right hand side -> overwritten with solution [m_loc]
  INTEGER(c_int), INTENT(in) :: comm !< Fortran MPI communicator handle
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to STRUMPACK internal data storage
  INTEGER(c_int), VALUE, INTENT(in) :: comp_type !< Compression type (0 -> none, 1 -> HSS, 2 -> BLR, -1 -> default)
  REAL(c_double), VALUE, INTENT(in) :: rel_tol !< Relative compression tolerance (<=0 -> default)
  REAL(c_double), VALUE, INTENT(in) :: abs_tol !< Absolute compression tolerance (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: leaf_size !< Size of leaf/tile blocks (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: max_rank !< Maximum rank of compressed blocks (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: min_sep_size !< Minimum separator size for compression (<=0 -> default)
  INTEGER(c_int), VALUE, INTENT(in) :: verbose !< Print STRUMPACK information (0 -> no, 1 -> yes)
  INTEGER(c_int), VALUE, INTENT(in) :: matching !< Row permutation from MC64 matching (0 -> none, 1 -> default)
  INTEGER(c_int), INTENT(out) :: info !< Solver return status (0 -> success)
  END SUBROUTINE oft_strumpack_dist
#endif
#endif
!------------------------------------------------------------------------------
!> Interface to dgssv from UMFPACK
!------------------------------------------------------------------------------
#ifdef HAVE_UMFPACK
  SUBROUTINE oft_umfpack_dgssv(iopt,n,nnz,nrhs,values,colind, &
    rowptr,b,ldb,f_factors,col_perm,iter_refine,info) BIND(C,NAME="oft_umfpack_dgssv_c")
  IMPORT c_bool, c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !<  Operation control (1 -> performs LU decomposition for the
  !! first time, 2 -> performs triangular solve, 3 -> refactor matrix with the
  !! same non-zero pattern, 4 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve (nrhs=1 only)
  REAL(c_double), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind [n+1]
  REAL(c_double), DIMENSION(n), INTENT(inout) :: b !< Right hand side -> overwritten with solution [n]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Lowest dimension of vector `b` [n]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to UMFPACK internal data storage
  INTEGER(c_int), VALUE, INTENT(in) :: col_perm !< Column permutation method (0 -> natural ordering,
  !! 1 -> min degree on A'*A, 2 -> min degree on A'+A, 3 -> approx min degree
  !! for unsymmetric matrices)
  LOGICAL(c_bool), VALUE, INTENT(in) :: iter_refine !< Perform iterative refinement?
  INTEGER(c_int), INTENT(inout) :: info !< Solver return status (not currently used)
  END SUBROUTINE oft_umfpack_dgssv
#endif
#ifdef HAVE_CUDSS
!------------------------------------------------------------------------------
!> Interface to double-precision sparse LU factorization from NVIDIA cuDSS
!------------------------------------------------------------------------------
  SUBROUTINE oft_cudss_dgssv(iopt,n,nnz,nrhs,values,colind,rowptr,b,ldb, &
    f_factors,refine,row_perm,node_rank,info) BIND(C,NAME="oft_cudss_dgssv_c")
  IMPORT c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> analyze and factor a new matrix,
  !! 2 -> solve, 3 -> factor new values with the same non-zero pattern, 4 -> free all storage)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_double), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format (1-based) [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind (1-based) [n+1]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Lowest dimension of vector `b` [n]
  REAL(c_double), DIMENSION(ldb,nrhs), INTENT(inout) :: b !< Right hand side -> overwritten with solution [ldb,nrhs]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< cuDSS solver handle
  INTEGER(c_int), VALUE, INTENT(in) :: refine !< Perform iterative refinement? (ignored in single precision)
  INTEGER(c_int), VALUE, INTENT(in) :: row_perm !< Permute large entries to the diagonal if pivots are too small without it?
  INTEGER(c_int), VALUE, INTENT(in) :: node_rank !< Rank of this process on its node, or number of the GPU to use (see @ref cudss_gpu_index)
  INTEGER(c_int), INTENT(out) :: info !< Solver return status (0 -> success, see @ref cudss_check)
  END SUBROUTINE oft_cudss_dgssv
!------------------------------------------------------------------------------
!> Interface to single-precision sparse LU factorization from NVIDIA cuDSS
!------------------------------------------------------------------------------
  SUBROUTINE oft_cudss_sgssv(iopt,n,nnz,nrhs,values,colind,rowptr,b,ldb, &
    f_factors,refine,row_perm,node_rank,info) BIND(C,NAME="oft_cudss_sgssv_c")
  IMPORT c_int, c_float, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> analyze and factor a new matrix,
  !! 2 -> solve, 3 -> factor new values with the same non-zero pattern, 4 -> free all storage)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of RHS to solve
  REAL(c_float), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format (1-based) [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind (1-based) [n+1]
  INTEGER(c_int), VALUE, INTENT(in) :: ldb !< Lowest dimension of vector `b` [n]
  REAL(c_float), DIMENSION(ldb,nrhs), INTENT(inout) :: b !< Right hand side -> overwritten with solution [ldb,nrhs]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< cuDSS solver handle
  INTEGER(c_int), VALUE, INTENT(in) :: refine !< Perform iterative refinement? (ignored in single precision)
  INTEGER(c_int), VALUE, INTENT(in) :: row_perm !< Permute large entries to the diagonal if pivots are too small without it?
  INTEGER(c_int), VALUE, INTENT(in) :: node_rank !< Rank of this process on its node, or number of the GPU to use (see @ref cudss_gpu_index)
  INTEGER(c_int), INTENT(out) :: info !< Solver return status (0 -> success, see @ref cudss_check)
  END SUBROUTINE oft_cudss_sgssv
!------------------------------------------------------------------------------
!> Factors by which rows and columns of the last matrix factored by a cuDSS solver were multiplied
!------------------------------------------------------------------------------
  SUBROUTINE oft_cudss_scales(f_factors,row_scale,col_scale) BIND(C,NAME="oft_cudss_scales_c")
  IMPORT c_ptr, c_double
  TYPE(c_ptr), VALUE, INTENT(in) :: f_factors !< cuDSS solver handle
  REAL(c_double), INTENT(inout) :: row_scale(*) !< Factors for rows [n]
  REAL(c_double), INTENT(inout) :: col_scale(*) !< Factors for columns [n]
  END SUBROUTINE oft_cudss_scales
!------------------------------------------------------------------------------
!> Size, memory use and accumulated times of a cuDSS solver
!------------------------------------------------------------------------------
  SUBROUTINE oft_cudss_stats(f_factors,stats) BIND(C,NAME="oft_cudss_stats_c")
  IMPORT c_double, c_ptr
  TYPE(c_ptr), VALUE, INTENT(in) :: f_factors !< cuDSS solver handle
  !> Non-zeros of the factors, GPU memory held and peak estimate [bytes], replaced pivots,
  !! number of analyses, factorizations and solves, time of each and of transfers [s], and
  !! data transferred [bytes]
  REAL(c_double), INTENT(out) :: stats(12)
  END SUBROUTINE oft_cudss_stats
!------------------------------------------------------------------------------
!> Solve with cuDSS for a right hand side on the GPU, which must be scaled by the caller
!------------------------------------------------------------------------------
  SUBROUTINE oft_cudss_solve_dev(f_factors,single,n,b,x,refine,info) BIND(C,NAME="oft_cudss_solve_dev_c")
  IMPORT c_int, c_ptr
  TYPE(c_ptr), VALUE, INTENT(in) :: f_factors !< cuDSS solver handle
  INTEGER(c_int), VALUE, INTENT(in) :: single !< Are vectors and factors in single precision?
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  TYPE(c_ptr), VALUE, INTENT(in) :: b !< Device address of the scaled right hand side [n]
  TYPE(c_ptr), VALUE, INTENT(in) :: x !< Device address for the solution of the scaled system [n]
  INTEGER(c_int), VALUE, INTENT(in) :: refine !< Perform iterative refinement? (ignored in single precision)
  INTEGER(c_int), INTENT(out) :: info !< Solver return status (0 -> success, see @ref cudss_check)
  END SUBROUTINE oft_cudss_solve_dev
#endif
#ifdef HAVE_MKL
!------------------------------------------------------------------------------
!> Interface to MKL iLU0 solver
!------------------------------------------------------------------------------
  SUBROUTINE oft_mkl_ilu(iopt,n,nnz,values,colind, &
    rowptr,b,f_factors,info) BIND(C,NAME="oft_mkl_ilu_c")
  IMPORT c_int, c_double, c_ptr
  INTEGER(c_int), VALUE, INTENT(in) :: iopt !< Operation control (1 -> performs iLU0 decomposition,
  !! reallocating the factor storage if the size changed, 2 -> performs triangular solve,
  !! 3 -> free all the storage in the end)
  INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of rows
  INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
  REAL(c_double), DIMENSION(nnz), INTENT(in) :: values !< Matrix values in CRS format [nnz]
  INTEGER(c_int), DIMENSION(nnz), INTENT(in) :: colind !< Column indices in CRS format [nnz]
  INTEGER(c_int), DIMENSION(n+1), INTENT(in) :: rowptr !< Row pointer into colind [n+1]
  REAL(c_double), DIMENSION(n), INTENT(inout) :: b !< Right hand side -> overwritten with solution [n]
  TYPE(c_ptr), INTENT(inout) :: f_factors !< Pointer to MKL internal data storage
  !> Return status (0 -> success; < 0 -> error from `dcsrilu0` or of the call;
  !! > 1000 -> Sparse BLAS error, 1000 plus its `sparse_status_t`)
  INTEGER(c_int), INTENT(inout) :: info
  END SUBROUTINE oft_mkl_ilu
#endif
END INTERFACE
INTERFACE lapack_matinv
  MODULE PROCEDURE lapack_matinv_real
  MODULE PROCEDURE lapack_matinv_complex
  MODULE PROCEDURE lapack_matinv_complex4
END INTERFACE lapack_matinv
INTERFACE lapack_cholesky
  MODULE PROCEDURE lapack_cholesky_real
  MODULE PROCEDURE lapack_cholesky_real4
  ! MODULE PROCEDURE lapack_cholesky_complex
END INTERFACE lapack_cholesky
CONTAINS
!------------------------------------------------------------------------------
!> Convert csr graph to csc storage
!------------------------------------------------------------------------------
SUBROUTINE convert_csr_to_csc(csr_graph,csc_graph,map)
TYPE(oft_graph), INTENT(inout) :: csr_graph !< Original graph in csr format
TYPE(oft_graph), INTENT(inout) :: csc_graph !< Resulting graph in csc format
INTEGER(i4), INTENT(inout) :: map(:) !< Mapping from csr entries to csc entries
INTEGER(i4) :: i,j,k
INTEGER(i4), POINTER :: kr_tmp(:)
DEBUG_STACK_PUSH
!---Convert to CSC format
csc_graph%nr=csr_graph%nr; csc_graph%nc=csr_graph%nc
csc_graph%nrg=-1; csc_graph%ncg=-1
csc_graph%nnz=csr_graph%nnz
!---
ALLOCATE(csc_graph%kr(csc_graph%nr+1))
csc_graph%kr=0
DO i=1,csr_graph%nr
  DO j=csr_graph%kr(i),csr_graph%kr(i+1)-1
    csc_graph%kr(csr_graph%lc(j))=csc_graph%kr(csr_graph%lc(j))+1
  END DO
END DO
!---
csc_graph%kr(csc_graph%nr+1)=csc_graph%nnz+1
DO i=csc_graph%nr,1,-1 ! cumulative point to point count
  csc_graph%kr(i)=csc_graph%kr(i+1)-csc_graph%kr(i)
END DO
IF(csc_graph%kr(1)/=1)CALL oft_abort('Bad element to element count', &
'convert_csr_to_csc',__FILE__)
!---
ALLOCATE(kr_tmp(csc_graph%nr))
ALLOCATE(csc_graph%lc(csc_graph%nnz))
kr_tmp=0
DO i=1,csr_graph%nr
  DO j=csr_graph%kr(i),csr_graph%kr(i+1)-1
    k=csc_graph%kr(csr_graph%lc(j))+kr_tmp(csr_graph%lc(j))
    csc_graph%lc(k)=i
    map(k)=j!csr_map(j)
    kr_tmp(csr_graph%lc(j))=kr_tmp(csr_graph%lc(j))+1
  END DO
END DO
DEALLOCATE(kr_tmp)
DEBUG_STACK_POP
END SUBROUTINE convert_csr_to_csc
!------------------------------------------------------------------------------
!> Solve a linear system using a direct solve
!!
!! @note Do not call with `superd`/`mumps` inside an OpenMP parallel region, even an inactive one (can deadlock on macOS)
!------------------------------------------------------------------------------
RECURSIVE SUBROUTINE lusolver_apply(self,u,g)
CLASS(oft_lusolver), INTENT(inout) :: self
CLASS(oft_vector), INTENT(inout) :: u !< Guess/Solution field
CLASS(oft_vector), INTENT(inout) :: g !< RHS/Residual field
!---
INTEGER(i4) :: mode,nrhs,ldb,ierr,i,j,k,info
INTEGER(i4), POINTER :: csr_map(:),kr_tmp(:)
LOGICAL :: graph_changed
REAL(r4) :: r4_dummy(1)
REAL(r4), ALLOCATABLE, DIMENSION(:) :: mat_vals_r4
REAL(r4), ALLOCATABLE, DIMENSION(:,:) :: vals_r4
REAL(r8) :: sol_scale
REAL(r8), ALLOCATABLE, DIMENSION(:) :: b_scale
REAL(r8), POINTER, DIMENSION(:) :: csc_vals,vtmp
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: mat_vals !< Matrix values (`M` or `Mfull`, contiguous: passed to explicit-shape arguments without copies)
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: vals,b !< RHS/solution work arrays (contiguous: passed to explicit-shape and implicit-interface arguments without copies)
!> Dense factors and pivots ("lapack"), as local contiguous pointers: passed to LAPACK without
!! copies (the components themselves are packed into matrix-sized temporaries by some
!! compilers, eg. gfortran, which can overflow the stack of OpenMP threads)
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: dmat
REAL(r4), CONTIGUOUS, POINTER, DIMENSION(:,:) :: dmat_r4
INTEGER(i4), CONTIGUOUS, POINTER, DIMENSION(:) :: piv
CLASS(oft_native_matrix), POINTER :: A_native
CLASS(oft_matrix), POINTER :: A_tmp
REAL(r8), POINTER, DIMENSION(:,:) :: rhs_tmp
TYPE(oft_timer) :: mytimer
TYPE(oft_graph) :: csr_graph
TYPE(oft_graph) :: csc_graph
DEBUG_STACK_PUSH
IF(TRIM(self%package)=='pardiso')self%package='mkl'
IF((oft_env%pm.AND.oft_env%head_proc))WRITE(*,*)'Starting LU solver: ',self%package,self%refactor
IF(.NOT.native_matrix_cast(A_native,self%A))CALL oft_abort('Native matrix required', &
  'lusolver_apply',__FILE__)
!---Check call threading for MUMPS
IF(self%package(1:5)=='mumps')THEN
  IF(omp_get_num_threads()>1)CALL oft_abort('MUMPS used by multiple threads', &
    'lusolver_apply',__FILE__)
END IF
#ifdef HAVE_CUDSS
!---GPU data belongs to another solver (this one is a copy): start again
IF(self%initialized.AND.(.NOT.cudss_owned(self%cudss_struct)))CALL cudss_reset_copy(self)
#endif
IF(self%initialized.AND.(self%single_prec.NEQV.self%factor_single))CALL oft_abort( &
  'Cannot change single_prec after solver initialization; delete and reinitialize solver', &
  'lusolver_apply',__FILE__)
!---Package changed since initialization: free the storage of the old package (owned by
!---the package that created it) and reinitialize. The matrix and the additional RHS
!---storage belong to the caller and are kept (delete frees `sec_rhs`).
IF(self%initialized.AND.(TRIM(self%package)/=TRIM(self%init_package)))THEN
  A_tmp=>self%A
  rhs_tmp=>self%sec_rhs
  NULLIFY(self%sec_rhs)
  CALL self%delete
  self%A=>A_tmp
  self%sec_rhs=>rhs_tmp
END IF
!---Check for distributed solve
IF(.NOT.self%initialized)THEN
  self%init_package=self%package
  self%dist%active=.FALSE.
  IF(self%distributed.AND.(oft_env%nprocs>1).AND.ASSOCIATED(g%stitch_info))THEN
    self%dist%active=.NOT.(g%stitch_info%skip.OR.g%stitch_info%full)
  END IF
END IF
IF(self%dist%active)THEN
  CALL lusolver_apply_dist(self,A_native,u,g)
  DEBUG_STACK_POP
  RETURN
END IF
!---Factor only locally-owned rows/columns if the matrix contains redundant rows (periodicity).
!---The solver package state refers to the submatrix's arrays, so a new non-zero pattern (or a
!---replaced matrix) requires the solver to be reinitialized with a rebuilt submatrix.
IF(self%initialized.AND.ASSOCIATED(self%A_slice))THEN
  IF((self%refactor.AND.self%update_graph).OR.(.NOT.ASSOCIATED(self%A_slice%parent,A_native)))THEN
    !---Keep the caller's matrix and additional RHS storage (see above)
    A_tmp=>self%A
    rhs_tmp=>self%sec_rhs
    NULLIFY(self%sec_rhs)
    CALL self%delete
    self%A=>A_tmp
    self%sec_rhs=>rhs_tmp
    self%init_package=self%package ! Reset by delete, needed to free the new factors
  END IF
END IF
IF(.NOT.self%initialized)THEN
  IF(lu_use_slice(A_native,g))CALL lu_slice_setup(self%A_slice,A_native,u)
ELSE IF(ASSOCIATED(self%A_slice).AND.self%refactor)THEN
  CALL lu_slice_update(self%A_slice)
END IF
IF(ASSOCIATED(self%A_slice))THEN
  IF(self%nrhs>1)CALL oft_abort('Multiple RHS not supported with redundant (periodic) rows', &
    'lusolver_apply',__FILE__)
  A_native=>self%A_slice
END IF
CALL lu_get_values(A_native,self%full_local.AND.(.NOT.ASSOCIATED(self%A_slice)),self%refactor, &
  mat_vals,'lusolver_apply')
!---Initialize solvers
IF(.NOT.self%initialized)THEN
  self%factor_single=self%single_prec
  !---
  SELECT CASE(TRIM(self%package))
    CASE DEFAULT
      CALL oft_abort('Unknown LU package','lusolver_apply', __FILE__)
    CASE("lapack")
      ! Do nothing
    CASE("super")
#ifdef HAVE_SUPERLU
      IF(self%factor_single)THEN
#ifndef HAVE_SUPERLU_SINGLE
        CALL oft_abort('Single-precision (FP32) not available in compiled SuperLU','lusolver_apply',__FILE__)
#endif
      END IF
      CALL lu_csr_graph0(A_native,self%superlu_struct)
#else
      CALL oft_abort('OFT not compiled with SUPERLU','lusolver_apply',__FILE__)
#endif
    CASE("superd")
#ifdef HAVE_SUPERLU_DIST
      IF(self%factor_single)THEN
#ifndef HAVE_SUPERLU_DIST_SINGLE
        CALL oft_abort('Single-precision (FP32) not available in compiled SuperLU-DIST','lusolver_apply',__FILE__)
#endif
      END IF
      ! CSC graph is built at the first factorization
      mode=1
      nrhs=1
      CALL MPI_Comm_dup(MPI_COMM_SELF,self%superlu_struct%comm,ierr)
      CALL oft_superlu_dist_slugrid(mode,self%superlu_struct%comm,nrhs,nrhs,self%superlu_struct%grid_handle,ierr)
#else
      CALL oft_abort('OFT not compiled with SUPERLU-DIST','lusolver_apply',__FILE__)
#endif
    CASE("umfpack")
#ifdef HAVE_UMFPACK
      IF(self%factor_single)CALL oft_abort('Single-precision (FP32) not supported by UMFPACK', &
        'lusolver_apply',__FILE__)
      CALL lu_csr_graph0(A_native,self%superlu_struct)
#else
      CALL oft_abort('OFT not compiled with UMFPACK','lusolver_apply',__FILE__)
#endif
    CASE("strumpack")
#if !defined(HAVE_STRUMPACK)
      CALL oft_abort('OFT not compiled with STRUMPACK','lusolver_apply',__FILE__)
#else
      IF(self%factor_single)CALL oft_abort('Single-precision (FP32) not yet supported for STRUMPACK', &
        'lusolver_apply',__FILE__)
#endif
    CASE("mkl")
#ifdef HAVE_MKL
      IF(self%factor_single)CALL oft_abort('Single-precision (FP32) not yet supported for MKL-PARDISO', &
        'lusolver_apply',__FILE__)
      self%pardiso_struct%pt=0
      self%pardiso_struct%iparm=0
      call pardisoinit(self%pardiso_struct%pt,self%pardiso_struct%mtype,self%pardiso_struct%iparm)
      ALLOCATE(self%pardiso_struct%perm(A_native%nr))
      self%pardiso_struct%iparm(1)=1
      self%pardiso_struct%iparm(27)=1
      IF(.NOT.self%row_perm)THEN
        !---Disable weighted matching (row permutation) and the scaling computed with it
        self%pardiso_struct%iparm(11)=0
        self%pardiso_struct%iparm(13)=0
      END IF
      CALL pardiso_set_graph(self%pardiso_struct,A_native)
#else
      CALL oft_abort('OFT not compiled with MKL-PARDISO','lusolver_apply',__FILE__)
#endif
    CASE("mumps")
#ifdef HAVE_MUMPS
      IF(self%factor_single)CALL oft_abort('Single-precision (FP32) not yet supported for MUMPS', &
        'lusolver_apply',__FILE__)
      self%mumps_struct%job = -1
#ifdef OFT_MPI_F08
      self%mumps_struct%comm = MPI_COMM_SELF%MPI_VAL
#else
      self%mumps_struct%comm = MPI_COMM_SELF
#endif
      self%mumps_struct%sym = 0
      self%mumps_struct%par = 1
      CALL dmumps(self%mumps_struct)
      self%mumps_struct%icntl((/5,18/))=0 ! Set centralized assembly
      self%mumps_struct%icntl((/20,21/))=0 ! Set centralized dense RHS
      self%mumps_struct%icntl(3:4)=-1 ! Surpress information messages
      IF(.NOT.self%row_perm)self%mumps_struct%icntl(6)=0 ! Disable permutation to zero-free diagonal (MC64)
      self%mumps_struct%n=A_native%nr
      self%mumps_struct%nz=A_native%nnz
      self%mumps_struct%jcn=>A_native%lc
      self%mumps_struct%A=>mat_vals
      ALLOCATE(self%mumps_struct%irn(A_native%nnz))
      DO i=1,A_native%nr
        self%mumps_struct%irn(A_native%kr(i):A_native%kr(i+1)-1)=i
      END DO
#else
      CALL oft_abort('OFT not compiled with MUMPS','lusolver_apply',__FILE__)
#endif
    CASE("cudss")
#if !defined(HAVE_CUDSS)
      CALL oft_abort('OFT not compiled with cuDSS','lusolver_apply',__FILE__)
#endif
  END SELECT
  self%initialized=.TRUE.
END IF
!---Scale of the matrix for single precision
IF(self%factor_single.AND.self%refactor)THEN
  self%a_scale=0.d0
  DO i=1,A_native%nnz
    self%a_scale=MAX(self%a_scale,ABS(mat_vals(i)))
  END DO
  IF(self%a_scale==0.d0)self%a_scale=1.d0
END IF
#if defined(HAVE_CUDSS) && defined(OFT_GPU_NVIDIA)
!---Solve with vectors on the GPU, if possible
IF(cudss_use_dev(self,u,g))THEN
  IF(self%refactor)CALL cudss_factor(self,A_native,mat_vals)
  IF(cudss_solve_dev(self,u,g))THEN
    DEBUG_STACK_POP
    RETURN
  END IF
END IF
#endif
!---Call factorization
ALLOCATE(vals(A_native%nr,self%nrhs))
nrhs=1
vtmp=>vals(:,1)
IF(ASSOCIATED(self%A_slice))THEN
  CALL g%get_slice(vtmp)
ELSE
  CALL g%get_local(vtmp)
END IF
IF(self%nrhs>1)THEN
  IF(.NOT.ASSOCIATED(self%sec_rhs))CALL oft_abort('Additional RHS storage ("sec_rhs") not set', &
    'lusolver_apply',__FILE__)
  nrhs=self%nrhs
  DO i=2,self%nrhs
    DO j=1,A_native%nr
      vals(j,i) = self%sec_rhs(j,i-1)
    END DO
  END DO
END IF
ldb=A_native%nr
IF(self%factor_single)THEN
  ALLOCATE(vals_r4(A_native%nr,nrhs),b_scale(nrhs))
  DO i=1,nrhs
    b_scale(i)=0.d0
    DO j=1,A_native%nr
      b_scale(i)=MAX(b_scale(i),ABS(vals(j,i)))
    END DO
    IF(b_scale(i)>0.d0)THEN
      DO j=1,A_native%nr
        vals_r4(j,i)=REAL(vals(j,i)/b_scale(i),r4)
      END DO
    ELSE
      DO j=1,A_native%nr
        vals_r4(j,i)=0.0_r4
      END DO
    END IF
  END DO
END IF
r4_dummy(1)=0.0_r4
! NULLIFY(vals)
! CALL g%get_local(vals)
SELECT CASE(TRIM(self%package))
  CASE("super")
#ifdef HAVE_SUPERLU
    IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_SINGLE
      IF(self%refactor)THEN
        mode=3
        IF(self%update_graph)mode=1
        ALLOCATE(mat_vals_r4(A_native%nnz))
        DO i=1,A_native%nnz
          mat_vals_r4(i)=REAL(mat_vals(i)/self%a_scale,r4)
        END DO
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
        !$omp critical (superlu_solve)
#endif
        CALL oft_superlu_sgssv(mode,A_native%nr,A_native%nnz,nrhs, &
          mat_vals_r4,self%superlu_struct%lc,self%superlu_struct%kr,vals_r4,ldb, &
          self%superlu_struct%f_factors,self%superlu_struct%col_perm,self%iter_refine,ierr)
        IF(ierr/=0)CALL oft_abort('Factorization failed (SuperLU FP32)','lusolver_apply',__FILE__)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
        !$omp end critical (superlu_solve)
#endif
        DEALLOCATE(mat_vals_r4)
        self%refactor=.FALSE.
        self%update_graph=.FALSE.
      END IF
      mode=2
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
      !$omp critical (superlu_solve)
#endif
      CALL oft_superlu_sgssv(mode,A_native%nr,A_native%nnz,nrhs, &
        r4_dummy,self%superlu_struct%lc,self%superlu_struct%kr,vals_r4,ldb, &
        self%superlu_struct%f_factors,self%superlu_struct%col_perm,self%iter_refine,ierr)
      IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU FP32)','lusolver_apply',__FILE__)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
      !$omp end critical (superlu_solve)
#endif
#endif
    ELSE
      IF(self%refactor)THEN
        mode=3
        IF(self%update_graph)mode=1
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
        !$omp critical (superlu_solve)
#endif
        CALL oft_superlu_dgssv(mode,A_native%nr,A_native%nnz,nrhs, &
          mat_vals,self%superlu_struct%lc,self%superlu_struct%kr,vals,ldb, &
          self%superlu_struct%f_factors,self%superlu_struct%col_perm,self%iter_refine,ierr)
        IF(ierr/=0)CALL oft_abort('Factorization failed (SuperLU)','lusolver_apply',__FILE__)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
        !$omp end critical (superlu_solve)
#endif
        self%refactor=.FALSE.
        self%update_graph=.FALSE.
      END IF
      mode=2
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
      !$omp critical (superlu_solve)
#endif
      CALL oft_superlu_dgssv(mode,A_native%nr,A_native%nnz,nrhs, &
        mat_vals,self%superlu_struct%lc,self%superlu_struct%kr,vals,ldb, &
        self%superlu_struct%f_factors,self%superlu_struct%col_perm,self%iter_refine,ierr)
      IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU)','lusolver_apply',__FILE__)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
      !$omp end critical (superlu_solve)
#endif
    END IF
#else
    CALL oft_abort('OFT not compiled with SuperLU','lusolver_apply',__FILE__)
#endif
CASE("superd")
#ifdef HAVE_SUPERLU_DIST
    IF(self%refactor)THEN
      IF(self%update_graph.OR.(.NOT.ASSOCIATED(self%superlu_struct%lc_orig)))THEN
        !---Build CSC graph and perform full factorization
        IF(ASSOCIATED(self%superlu_struct%lc_orig))THEN
          IF(ASSOCIATED(self%superlu_struct%csc_vals))DEALLOCATE(self%superlu_struct%csc_vals)
          IF(ASSOCIATED(self%superlu_struct%csc_vals_r4))DEALLOCATE(self%superlu_struct%csc_vals_r4)
          DEALLOCATE(self%superlu_struct%csc_map)
          DEALLOCATE(self%superlu_struct%kr,self%superlu_struct%lc,self%superlu_struct%lc_orig)
        END IF
        csr_graph%nr=A_native%nr; csr_graph%nc=A_native%nc; csr_graph%nnz=A_native%nnz
        csr_graph%kr=>A_native%kr; csr_graph%lc=>A_native%lc
        ALLOCATE(self%superlu_struct%csc_map(A_native%nnz))
        IF(self%factor_single)THEN
          ALLOCATE(self%superlu_struct%csc_vals_r4(A_native%nnz))
        ELSE
          ALLOCATE(self%superlu_struct%csc_vals(A_native%nnz))
        END IF
        CALL convert_csr_to_csc(csr_graph,csc_graph,self%superlu_struct%csc_map)
        DO i=1,A_native%nr+1
          csc_graph%kr(i)=csc_graph%kr(i)-1
        END DO
        DO i=1,A_native%nnz
          csc_graph%lc(i)=csc_graph%lc(i)-1
        END DO
        self%superlu_struct%kr=>csc_graph%kr; self%superlu_struct%lc=>csc_graph%lc
        ALLOCATE(self%superlu_struct%lc_orig(A_native%nnz))
        DO i=1,A_native%nnz
          self%superlu_struct%lc_orig(i)=self%superlu_struct%lc(i)
        END DO
        mode=1
      ELSE
        !---Restore row indices, which the previous factorization (pdgssvx_ABglobal)
        !---overwrote with their row-permuted values, and refactor with the same pattern
        DO i=1,A_native%nnz
          self%superlu_struct%lc(i)=self%superlu_struct%lc_orig(i)
        END DO
        mode=3
      END IF
      IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_DIST_SINGLE
        DO i=1,A_native%nnz
          self%superlu_struct%csc_vals_r4(i)=REAL(mat_vals(self%superlu_struct%csc_map(i))/self%a_scale,r4)
        END DO
        CALL oft_superlu_dist_sgssv(mode,A_native%nr,A_native%nnz,nrhs, &
          self%superlu_struct%csc_vals_r4,self%superlu_struct%lc,self%superlu_struct%kr,vals_r4,ldb, &
          self%superlu_struct%grid_handle,self%superlu_struct%f_factors, &
          self%superlu_struct%col_perm,self%iter_refine,self%row_perm,ierr)
        IF(ierr/=0)CALL oft_abort('Factorization failed (SuperLU-DIST FP32)','lusolver_apply',__FILE__)
#endif
      ELSE
        DO i=1,A_native%nnz
          self%superlu_struct%csc_vals(i)=mat_vals(self%superlu_struct%csc_map(i))
        END DO
        !!$omp critical (superlu_solve)
        CALL oft_superlu_dist_dgssv(mode,A_native%nr,A_native%nnz,nrhs, &
          self%superlu_struct%csc_vals,self%superlu_struct%lc,self%superlu_struct%kr,vals,ldb, &
          self%superlu_struct%grid_handle,self%superlu_struct%f_factors, &
          self%superlu_struct%col_perm,self%iter_refine,self%row_perm,ierr)
        !!$omp end critical (superlu_solve)
        IF(ierr/=0)CALL oft_abort('Factorization failed (SuperLU-DIST)','lusolver_apply',__FILE__)
      END IF
      self%refactor=.FALSE.
      self%update_graph=.FALSE.
    END IF
    mode=2
    IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_DIST_SINGLE
      CALL oft_superlu_dist_sgssv(mode,A_native%nr,A_native%nnz,nrhs, &
        self%superlu_struct%csc_vals_r4,self%superlu_struct%lc,self%superlu_struct%kr,vals_r4,ldb, &
        self%superlu_struct%grid_handle,self%superlu_struct%f_factors, &
        self%superlu_struct%col_perm,self%iter_refine,self%row_perm,ierr)
      IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU-DIST FP32)','lusolver_apply',__FILE__)
#endif
    ELSE
      !!$omp critical (superlu_solve)
      CALL oft_superlu_dist_dgssv(mode,A_native%nr,A_native%nnz,nrhs, &
        self%superlu_struct%csc_vals,self%superlu_struct%lc,self%superlu_struct%kr,vals,ldb, &
        self%superlu_struct%grid_handle,self%superlu_struct%f_factors, &
        self%superlu_struct%col_perm,self%iter_refine,self%row_perm,ierr)
      !!$omp end critical (superlu_solve)
      IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU-DIST)','lusolver_apply',__FILE__)
    END IF
#else
    CALL oft_abort('OFT not compiled with SuperLU-DIST','lusolver_apply',__FILE__)
#endif
  CASE("umfpack")
#ifdef HAVE_UMFPACK
    IF(self%refactor)THEN
      mode=3
      IF(self%update_graph)mode=1
      !!$omp critical (umfpack_solve)
      CALL oft_umfpack_dgssv(mode,A_native%nr,A_native%nnz,nrhs, &
        mat_vals,self%superlu_struct%lc,self%superlu_struct%kr,vals,ldb, &
        self%superlu_struct%f_factors,self%superlu_struct%col_perm,self%iter_refine,ierr)
      IF(ierr/=0)CALL oft_abort('Factorization failed (UMFPACK)','lusolver_apply',__FILE__)
      !!$omp end critical (umfpack_solve)
      self%refactor=.FALSE.
      self%update_graph=.FALSE.
    END IF
    mode=2
    !!$omp critical (umfpack_solve)
    CALL oft_umfpack_dgssv(mode,A_native%nr,A_native%nnz,nrhs, &
      mat_vals,self%superlu_struct%lc,self%superlu_struct%kr,vals,ldb, &
      self%superlu_struct%f_factors,self%superlu_struct%col_perm,self%iter_refine,ierr)
    IF(ierr/=0)CALL oft_abort('Solve failed (UMFPACK)','lusolver_apply',__FILE__)
    !!$omp end critical (umfpack_solve)
#else
    CALL oft_abort('OFT not compiled with UMFPACK','lusolver_apply',__FILE__)
#endif
  CASE("strumpack")
#ifdef HAVE_STRUMPACK
    IF(self%iter_refine)CALL oft_abort('Iterative refinement not supported (STRUMPACK)','lusolver_apply',__FILE__)
    IF(self%refactor)THEN
      !---Full factorization if requested or the non-zero pattern has changed
      CALL strumpack_set_graph(self%strumpack_struct,A_native,graph_changed)
      mode=3
      IF(self%update_graph.OR.graph_changed)mode=1
      CALL strumpack_sparse_call(self%strumpack_struct,mode,A_native%nr,A_native%nnz,nrhs, &
        mat_vals,vals,ldb,self%row_perm,ierr)
      IF(ierr/=0)CALL oft_abort('Factorization failed (STRUMPACK)','lusolver_apply',__FILE__)
      self%refactor=.FALSE.
      self%update_graph=.FALSE.
    END IF
    mode=2
    CALL strumpack_sparse_call(self%strumpack_struct,mode,A_native%nr,A_native%nnz,nrhs, &
      mat_vals,vals,ldb,self%row_perm,ierr)
    IF(ierr/=0)CALL oft_abort('Solve failed (STRUMPACK)','lusolver_apply',__FILE__)
#else
    CALL oft_abort('OFT not compiled with STRUMPACK','lusolver_apply',__FILE__)
#endif
  CASE("mkl")
#ifdef HAVE_MKL
    ALLOCATE(b(A_native%nr,self%nrhs))
    !---Explicit loops: the pointer-to-pointer assignment `b=vals` is evaluated in a stack
    !   temporary of the size of the RHS (possible aliasing), which can overflow the stack of
    !   OpenMP threads (block sub-solvers are factored in parallel), eg. with Intel compilers
    DO j=1,self%nrhs
      DO i=1,A_native%nr
        b(i,j)=vals(i,j)
      END DO
    END DO
    IF(self%refactor)THEN
      !---Update matrix
      mode=22
      IF(self%update_graph)THEN
        mode=12
        CALL pardiso_set_graph(self%pardiso_struct,A_native)
      END IF
      CALL pardiso(self%pardiso_struct%pt,1,1,self%pardiso_struct%mtype,mode,A_native%nr, &
        mat_vals,self%pardiso_struct%kr,self%pardiso_struct%lc,self%pardiso_struct%perm, &
        nrhs,self%pardiso_struct%iparm,self%pardiso_struct%msglvl,b,vals,ierr)
      IF(ierr/=0)CALL oft_abort('Factorization failed (MKL-PARDISO)','lusolver_apply',__FILE__)
      !---Only disable the matrix checker, user-supplied parameters (iparm(1)=1) must be kept for
      !   all later phases as default parameters (iparm(1)=0) would override `row_perm` (iparm(13))
      !   and `iter_refine` (iparm(8))
      self%pardiso_struct%iparm(27)=0
      self%refactor=.FALSE.
      self%update_graph=.FALSE.
    END IF
    mode=33
    !---Maximum number of iterative refinement steps (0 -> only when perturbed pivots are
    !   encountered during factorization, which cannot be disabled)
    IF(self%iter_refine)THEN
      self%pardiso_struct%iparm(8)=2
    ELSE
      self%pardiso_struct%iparm(8)=0
    END IF
    CALL pardiso(self%pardiso_struct%pt,1,1,self%pardiso_struct%mtype,mode,A_native%nr, &
      mat_vals,self%pardiso_struct%kr,self%pardiso_struct%lc,self%pardiso_struct%perm, &
      nrhs,self%pardiso_struct%iparm,self%pardiso_struct%msglvl,b,vals,ierr)
    IF(ierr/=0)CALL oft_abort('Solve failed (MKL-PARDISO)','lusolver_apply',__FILE__)
    DEALLOCATE(b)
#else
    CALL oft_abort('OFT not compiled with MKL-PARDISO','lusolver_apply',__FILE__)
#endif
  CASE("mumps")
#ifdef HAVE_MUMPS
    IF(self%refactor)THEN
      ! (1 for analysis, 2 for factorization, 4 for both)
      self%mumps_struct%job = 2
      IF(self%update_graph)self%mumps_struct%job = 4
      CALL dmumps(self%mumps_struct)
      IF(self%mumps_struct%infog(1)<0)CALL oft_abort('Factorization failed (MUMPS)','lusolver_apply',__FILE__)
      self%refactor=.FALSE.
      self%update_graph=.FALSE.
    END IF
    CALL c_f_pointer(C_LOC(vals),self%mumps_struct%rhs,[nrhs*A_native%nr])
    ! self%mumps_struct%rhs => vals(1:A_native%nr,1:nrhs)
    self%mumps_struct%lrhs = A_native%nr
    self%mumps_struct%nrhs = nrhs
    !---
    self%mumps_struct%job = 3 ! Solve phase
    CALL dmumps(self%mumps_struct)
    IF(self%mumps_struct%infog(1)<0)CALL oft_abort('Solve failed (MUMPS)','lusolver_apply',__FILE__)
#else
    CALL oft_abort('OFT not compiled with MUMPS','lusolver_apply',__FILE__)
#endif
  CASE("cudss")
#ifdef HAVE_CUDSS
    IF(self%refactor)CALL cudss_factor(self,A_native,mat_vals)
    mode=2
    !---Keep the RHS for refinement (FP32, below) or the check of the solution (FP64)
    IF(self%iter_refine.OR.(.NOT.self%factor_single))THEN
      ALLOCATE(b(A_native%nr,nrhs))
      DO j=1,nrhs
        DO i=1,A_native%nr
          b(i,j)=vals(i,j)
        END DO
      END DO
    END IF
    IF(self%factor_single)THEN
      CALL oft_cudss_sgssv(mode,A_native%nr,A_native%nnz,nrhs,r4_dummy,A_native%lc,A_native%kr, &
        vals_r4,ldb,self%cudss_struct%f_factors,0,MERGE(1,0,LOGICAL(self%row_perm)),cudss_gpu_index(),ierr)
    ELSE
      CALL oft_cudss_dgssv(mode,A_native%nr,A_native%nnz,nrhs,mat_vals,A_native%lc,A_native%kr, &
        vals,ldb,self%cudss_struct%f_factors,MERGE(1,0,LOGICAL(self%iter_refine)), &
        MERGE(1,0,LOGICAL(self%row_perm)),cudss_gpu_index(),ierr)
    END IF
    CALL cudss_check('Solve',ierr)
    IF(.NOT.self%factor_single)THEN
      CALL cudss_check_singular(self%cudss_struct,A_native,nrhs,b,vals)
      DEALLOCATE(b)
    END IF
#else
    CALL oft_abort('OFT not compiled with cuDSS','lusolver_apply',__FILE__)
#endif
  CASE("lapack")
    IF(self%factor_single)THEN
      IF(.NOT.ASSOCIATED(self%atmp_r4))THEN
        ALLOCATE(self%ipiv(A_native%nr))
        ALLOCATE(self%atmp_r4(A_native%nr,A_native%nc))
      END IF
      IF(self%refactor)THEN
        !---Update matrix
        DO j=1,A_native%nc
          DO i=1,A_native%nr
            self%atmp_r4(i,j)=0.0_r4
          END DO
        END DO
        DO i=1,A_native%nr
          DO j=A_native%kr(i),A_native%kr(i+1)-1
            self%atmp_r4(i,A_native%lc(j))=REAL(mat_vals(j)/self%a_scale,r4)
          END DO
        END DO
        dmat_r4=>self%atmp_r4; piv=>self%ipiv
        CALL sgetrf(A_native%nr,A_native%nr,dmat_r4,A_native%nr,piv,info)
        IF(info/=0)CALL oft_abort('Factorization failed (LAPACK FP32)','lusolver_apply',__FILE__)
        self%refactor=.FALSE.
        self%update_graph=.FALSE.
      END IF
      dmat_r4=>self%atmp_r4; piv=>self%ipiv
      CALL sgetrs('N',A_native%nr,nrhs,dmat_r4,A_native%nr,piv,vals_r4,ldb,info)
      IF(info/=0)CALL oft_abort('Solve failed (LAPACK FP32)','lusolver_apply',__FILE__)
    ELSE
      IF(.NOT.ASSOCIATED(self%atmp))THEN
        ALLOCATE(self%ipiv(A_native%nr))
        ALLOCATE(self%atmp(A_native%nr,A_native%nc))
      END IF
      IF(self%refactor)THEN
        !---Update matrix
        DO j=1,A_native%nc
          DO i=1,A_native%nr
            self%atmp(i,j)=0.d0
          END DO
        END DO
        DO i=1,A_native%nr
          DO j=A_native%kr(i),A_native%kr(i+1)-1
            self%atmp(i,A_native%lc(j))=mat_vals(j)
          END DO
        END DO
        dmat=>self%atmp; piv=>self%ipiv
        CALL dgetrf(A_native%nr,A_native%nr,dmat,A_native%nr,piv,info)
        IF(info/=0)CALL oft_abort('Factorization failed (LAPACK)','lusolver_apply',__FILE__)
        self%refactor=.FALSE.
        self%update_graph=.FALSE.
      END IF
      dmat=>self%atmp; piv=>self%ipiv
      CALL dgetrs('N',A_native%nr,nrhs,dmat,A_native%nr,piv,vals,ldb,info)
      IF(info/=0)CALL oft_abort('Solve failed (LAPACK)','lusolver_apply',__FILE__)
    END IF
  CASE DEFAULT
    CALL oft_abort('Unknown factorization package','lusolver_apply',__FILE__)
END SELECT
IF(self%factor_single)THEN
  DO i=1,nrhs
    !---Otherwise `vals` is still the RHS, which is the solution if it is zero, and keeps any NaN
    IF(b_scale(i)>0.d0)THEN
      sol_scale=b_scale(i)/self%a_scale
      DO j=1,A_native%nr
        vals(j,i)=REAL(vals_r4(j,i),r8)*sol_scale
      END DO
    END IF
  END DO
  DEALLOCATE(vals_r4,b_scale)
#ifdef HAVE_CUDSS
  IF((TRIM(self%package)=='cudss').AND.self%iter_refine)THEN
    CALL cudss_refine_fp32(self,A_native,nrhs,b,vals)
    DEALLOCATE(b)
  END IF
#endif
END IF
IF(ASSOCIATED(self%A_slice))THEN
  CALL u%restore_slice(vals(:,1))
ELSE
  CALL u%restore_local(vals(:,1))
END IF
IF(self%nrhs>1)THEN
  DO i=2,self%nrhs
    DO j=1,A_native%nr
      self%sec_rhs(j,i-1) = vals(j,i)
    END DO
  END DO
END IF
DEALLOCATE(vals)
DEBUG_STACK_POP
END SUBROUTINE lusolver_apply
!------------------------------------------------------------------------------
!> Store the 0-based CSR graph of a native matrix for SuperLU and UMFPACK
!!
!! Filled with explicit loops: array expressions such as `A%kr-1` may be evaluated
!! in stack temporaries of the size of the matrix, which can overflow the stack of
!! OpenMP threads (block sub-solvers are factored in parallel), eg. with Intel compilers.
!------------------------------------------------------------------------------
SUBROUTINE lu_csr_graph0(A,lu)
CLASS(oft_native_matrix), INTENT(in) :: A !< Matrix to factor
TYPE(superlu_struc), INTENT(inout) :: lu !< SuperLU/UMFPACK information (`kr` and `lc` allocated)
INTEGER(i4) :: i
ALLOCATE(lu%kr(A%nr+1),lu%lc(A%nnz))
DO i=1,A%nr+1
  lu%kr(i)=A%kr(i)-1
END DO
DO i=1,A%nnz
  lu%lc(i)=A%lc(i)-1
END DO
END SUBROUTINE lu_csr_graph0
!------------------------------------------------------------------------------
!> Set the private copy of the matrix graph passed to MKL PARDISO
!!
!! PARDISO overwrites its `ia` and `ja` arguments while it runs (converting them to
!! 0-based indices in place and restoring them on return), so they must not be read
!! by anything else during a call. Matrix graphs are shared (between matrices with
!! the same pattern, and between submatrices extracted with the same rows and
!! columns, see @ref native_extraction_get), so solvers working
!! concurrently on matrices with a shared graph (eg. the blocks of a block-Jacobi or
!! Schwarz preconditioner) would corrupt each other's indices. Each solver passes
!! its own copy instead.
!------------------------------------------------------------------------------
SUBROUTINE pardiso_set_graph(pstruct,A_native)
TYPE(pardiso_struc), INTENT(inout) :: pstruct !< PARDISO solver information
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
INTEGER(i4) :: i
IF(ASSOCIATED(pstruct%kr))DEALLOCATE(pstruct%kr,pstruct%lc)
ALLOCATE(pstruct%kr(A_native%nr+1),pstruct%lc(A_native%nnz))
!---Explicit loops: a pointer-to-pointer array assignment may be evaluated in a stack
!   temporary of the size of the matrix (possible aliasing), which can overflow the stack of
!   OpenMP threads (block sub-solvers are factored in parallel), eg. with Intel compilers
DO i=1,A_native%nr+1
  pstruct%kr(i)=A_native%kr(i)
END DO
DO i=1,A_native%nnz
  pstruct%lc(i)=A_native%lc(i)
END DO
END SUBROUTINE pardiso_set_graph
!------------------------------------------------------------------------------
!> Update solver after changing settings/operators
!!
!! The factorization is redone on the next application, including the symbolic steps if
!! `full_update` is `.TRUE.`. A pending request for the symbolic steps (including the one for the
!! first factorization) is kept if `full_update` is `.FALSE.`.
!!
!! The symbolic steps include the ordering and, for some packages, a row permutation and scaling
!! chosen from the matrix values. Repeating them can be needed for accuracy after large changes.
!!
!! @warning Updates are for new values of the same matrix, whose structure (size and non-zero
!! pattern) must not change, even with `full_update`: some packages keep the original structure and
!! then give wrong results without an error. Entries of the pattern may be zero at first and become
!! non-zero later. For a matrix with a different structure, `delete` the solver and set up a new one.
!------------------------------------------------------------------------------
recursive subroutine lusolver_update(self,full_update)
class(oft_lusolver), intent(inout) :: self
LOGICAL, optional, intent(in) :: full_update !< Repeat symbolic steps for the current values? (optional)
self%refactor=.TRUE.
IF(PRESENT(full_update))THEN
  IF(full_update)self%update_graph=.TRUE.
END IF
end subroutine lusolver_update
!------------------------------------------------------------------------------
!> Setup solver from XML definition
!------------------------------------------------------------------------------
subroutine lusolver_setup_xml(self,solver_node,level)
CLASS(oft_lusolver), INTENT(inout) :: self
TYPE(xml_node), INTENT(in) :: solver_node !< XML node containing solver definition
INTEGER(i4), OPTIONAL, INTENT(in) :: level !< Level in MG hierarchy (optional)
!---
INTEGER(i4) :: nnodes,nread
TYPE(xml_node) :: current_node
!---
CHARACTER(LEN=:), ALLOCATABLE :: factor_package
CHARACTER(LEN=3) :: fac_type
INTEGER(i4) :: ierr
LOGICAL :: row_perm
DEBUG_STACK_PUSH
!---
CALL xml_get_element(solver_node,"package",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,factor_package,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `package` node","lusolver_setup_xml",__FILE__)
  IF(ALLOCATED(factor_package))THEN
    IF(LEN(factor_package)>LEN(self%package))CALL oft_abort('Factorization package name too long','lusolver_setup_xml',__FILE__)
    self%package=factor_package
  END IF
END IF
CALL xml_get_element(solver_node,"distributed",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%distributed,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `distributed` node","lusolver_setup_xml",__FILE__)
END IF
CALL xml_get_element(solver_node,"single_prec",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%single_prec,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `single_prec` node","lusolver_setup_xml",__FILE__)
END IF
CALL xml_get_element(solver_node,"row_perm",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,row_perm,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `row_perm` node","lusolver_setup_xml",__FILE__)
  self%row_perm=row_perm
END IF
#ifdef HAVE_STRUMPACK
!---STRUMPACK options
CALL xml_get_element(solver_node,"strumpack",current_node,ierr)
IF(ierr==0)CALL strumpack_setup_xml(self%strumpack_struct,current_node)
#endif
#ifdef HAVE_CUDSS
!---cuDSS options
CALL xml_get_element(solver_node,"cudss",current_node,ierr)
IF(ierr==0)CALL cudss_setup_xml(self,current_node)
#endif
IF(oft_debug_print(1))THEN
  WRITE(*,'(A)')'LU solver setup:'
  WRITE(*,'(2X,2A)')'- Package:  ',self%package
  WRITE(*,'(2X,A,L1)')'- Distributed:  ',self%distributed
  WRITE(*,'(2X,A,L1)')'- Single prec:  ',self%single_prec
  WRITE(*,'(2X,A,L1)')'- Row perm:  ',LOGICAL(self%row_perm)
#ifdef HAVE_STRUMPACK
  IF(TRIM(self%package)=='strumpack')THEN
    WRITE(*,'(2X,A,I4)')     '- Comp type:   ',self%strumpack_struct%comp_type
    WRITE(*,'(2X,A,ES11.3)') '- Comp rtol:   ',self%strumpack_struct%comp_rel_tol
    WRITE(*,'(2X,A,ES11.3)') '- Comp atol:   ',self%strumpack_struct%comp_abs_tol
    WRITE(*,'(2X,A,I6)')     '- Leaf size:   ',self%strumpack_struct%leaf_size
    WRITE(*,'(2X,A,I6)')     '- Max rank:    ',self%strumpack_struct%max_rank
    WRITE(*,'(2X,A,I6)')     '- Min sep size:',self%strumpack_struct%min_sep_size
  END IF
#endif
END IF
DEBUG_STACK_POP
end subroutine lusolver_setup_xml
#ifdef HAVE_STRUMPACK
!------------------------------------------------------------------------------
!> Read STRUMPACK solver options from XML definition
!!
!! Supported elements: `comp_type` {none, hss, blr}, `comp_rel_tol`, `comp_abs_tol`,
!! `leaf_size`, `max_rank`, `min_sep_size`, `verbose`, `use_gpu`
!------------------------------------------------------------------------------
subroutine strumpack_setup_xml(self,strumpack_node)
TYPE(strumpack_struc), INTENT(inout) :: self
TYPE(xml_node), INTENT(in) :: strumpack_node !< XML node containing STRUMPACK options
!---
TYPE(xml_node) :: current_node
CHARACTER(LEN=:), ALLOCATABLE :: comp_type
INTEGER(i4) :: ierr
DEBUG_STACK_PUSH
CALL xml_get_element(strumpack_node,"comp_type",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,comp_type,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `comp_type` node","strumpack_setup_xml",__FILE__)
  SELECT CASE(TRIM(comp_type))
    CASE("none")
      self%comp_type=0
    CASE("hss")
      self%comp_type=1
    CASE("blr")
      self%comp_type=2
    CASE DEFAULT
      CALL oft_abort('Unknown compression type, must be one of {none, hss, blr}','strumpack_setup_xml',__FILE__)
  END SELECT
END IF
CALL xml_get_element(strumpack_node,"comp_rel_tol",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%comp_rel_tol,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `comp_rel_tol` node","strumpack_setup_xml",__FILE__)
END IF
CALL xml_get_element(strumpack_node,"comp_abs_tol",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%comp_abs_tol,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `comp_abs_tol` node","strumpack_setup_xml",__FILE__)
END IF
CALL xml_get_element(strumpack_node,"leaf_size",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%leaf_size,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `leaf_size` node","strumpack_setup_xml",__FILE__)
END IF
CALL xml_get_element(strumpack_node,"max_rank",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%max_rank,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `max_rank` node","strumpack_setup_xml",__FILE__)
END IF
CALL xml_get_element(strumpack_node,"min_sep_size",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%min_sep_size,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `min_sep_size` node","strumpack_setup_xml",__FILE__)
END IF
CALL xml_get_element(strumpack_node,"verbose",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%verbose,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `verbose` node","strumpack_setup_xml",__FILE__)
END IF
CALL xml_get_element(strumpack_node,"use_gpu",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%use_gpu,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `use_gpu` node","strumpack_setup_xml",__FILE__)
END IF
DEBUG_STACK_POP
end subroutine strumpack_setup_xml
!------------------------------------------------------------------------------
!> Store a 0-based copy of the matrix graph for STRUMPACK
!------------------------------------------------------------------------------
SUBROUTINE strumpack_set_graph(self,A,changed)
TYPE(strumpack_struc), INTENT(inout) :: self
CLASS(oft_native_matrix), INTENT(in) :: A !< Matrix
LOGICAL, INTENT(out) :: changed !< Graph differs from the stored copy?
DEBUG_STACK_PUSH
changed=.TRUE.
IF(ASSOCIATED(self%kr))THEN
  IF((SIZE(self%kr)==A%nr+1).AND.(SIZE(self%lc)==A%nnz))THEN
    changed=ANY(self%kr/=A%kr(1:A%nr+1)-1)
    IF(.NOT.changed)changed=ANY(self%lc/=A%lc(1:A%nnz)-1)
  ELSE
    DEALLOCATE(self%kr,self%lc)
  END IF
END IF
IF(changed)THEN
  IF(.NOT.ASSOCIATED(self%kr))ALLOCATE(self%kr(A%nr+1),self%lc(A%nnz))
  self%kr=A%kr(1:A%nr+1)-1
  self%lc=A%lc(1:A%nnz)-1
END IF
DEBUG_STACK_POP
END SUBROUTINE strumpack_set_graph
!------------------------------------------------------------------------------
!> Call STRUMPACK sparse solver interface using stored graph and options
!------------------------------------------------------------------------------
SUBROUTINE strumpack_sparse_call(self,mode,n,nnz,nrhs,values,b,ldb,row_perm,info)
TYPE(strumpack_struc), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: mode !< Operation (see @ref oft_strumpack_sparse)
INTEGER(i4), INTENT(in) :: n !< Number of rows
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), INTENT(in) :: nrhs !< Number of RHS
REAL(r8), INTENT(in) :: values(nnz) !< Matrix values in CRS format [nnz]
INTEGER(i4), INTENT(in) :: ldb !< Lowest dimension of `b`
REAL(r8), INTENT(inout) :: b(ldb,nrhs) !< Right hand side -> overwritten with solution [ldb,nrhs]
LOGICAL(c_bool), INTENT(in) :: row_perm !< Permute rows (MC64 matching) before factorization?
INTEGER(i4), INTENT(out) :: info !< Solver return status (0 -> success)
INTEGER(i4) :: idummy(1),gpu
DEBUG_STACK_PUSH
gpu=-1
#ifdef HAVE_STRUMPACK_GPU
IF(self%use_gpu.AND.oft_dev_use(n))gpu=oft_env%gpu_device
#endif
IF(mode==4)THEN
  idummy=0
  CALL oft_strumpack_sparse(mode,0,0,0,values,idummy,idummy,b,1,self%f_factors, &
    self%comp_type,self%comp_rel_tol,self%comp_abs_tol,self%leaf_size,self%max_rank, &
    self%min_sep_size,MERGE(1,0,self%verbose),MERGE(1,0,LOGICAL(row_perm)),gpu,info)
ELSE
  CALL oft_strumpack_sparse(mode,n,nnz,nrhs,values,self%lc,self%kr,b,ldb,self%f_factors, &
    self%comp_type,self%comp_rel_tol,self%comp_abs_tol,self%leaf_size,self%max_rank, &
    self%min_sep_size,MERGE(1,0,self%verbose),MERGE(1,0,LOGICAL(row_perm)),gpu,info)
END IF
DEBUG_STACK_POP
END SUBROUTINE strumpack_sparse_call
#endif
#ifdef HAVE_CUDSS
!------------------------------------------------------------------------------
!> Read cuDSS solver options from XML definition
!------------------------------------------------------------------------------
SUBROUTINE cudss_setup_xml(self,cudss_node)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
TYPE(xml_node), INTENT(in) :: cudss_node !< XML node containing cuDSS options
INTEGER(i4) :: ierr
LOGICAL :: iter_refine
TYPE(xml_node) :: current_node
DEBUG_STACK_PUSH
CALL xml_get_element(cudss_node,"iter_refine",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,iter_refine,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `iter_refine` node","cudss_setup_xml",__FILE__)
  self%iter_refine=iter_refine
END IF
CALL xml_get_element(cudss_node,"verbose",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%cudss_struct%verbose,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `verbose` node","cudss_setup_xml",__FILE__)
END IF
DEBUG_STACK_POP
END SUBROUTINE cudss_setup_xml
!------------------------------------------------------------------------------
!> Stop with a clear message if a cuDSS call failed (`INFO_*` values in `cudss_bridge.c`,
!! which also prints details)
!------------------------------------------------------------------------------
SUBROUTINE cudss_check(stage,info)
CHARACTER(LEN=*), INTENT(in) :: stage !< Operation (for error messages)
INTEGER(i4), INTENT(in) :: info !< Return status (0 -> success)
SELECT CASE(info)
  CASE(0)
    RETURN
  CASE(1)
    CALL oft_abort(stage//' failed (cuDSS): no NVIDIA GPU available','cudss_check',__FILE__)
  CASE(2)
    CALL oft_abort(stage//' failed (cuDSS): not enough GPU memory','cudss_check',__FILE__)
  CASE(3)
    CALL oft_abort(stage//' failed (cuDSS): matrix is singular or nearly singular','cudss_check',__FILE__)
  CASE(-1)
    CALL oft_abort(stage//' failed (cuDSS): invalid call','cudss_check',__FILE__)
  CASE DEFAULT
    CALL oft_abort(stage//' failed (cuDSS)','cudss_check',__FILE__)
END SELECT
END SUBROUTINE cudss_check
!------------------------------------------------------------------------------
!> Keep the values and scale factors of a matrix that was just factored by cuDSS
!!
!! Solutions are compared to this matrix and not to the current one, as factors may be used
!! after the matrix has changed (eg. a preconditioner that is only updated now and then).
!------------------------------------------------------------------------------
SUBROUTINE cudss_keep_matrix(cstruct,A_native,mat_vals)
TYPE(cudss_struc), INTENT(inout) :: cstruct !< cuDSS information
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Factored matrix
REAL(r8), CONTIGUOUS, INTENT(in) :: mat_vals(:) !< Matrix values
INTEGER(i4) :: i
REAL(r8) :: stats(12)
IF(ALLOCATED(cstruct%vals))THEN
  IF((SIZE(cstruct%vals)/=A_native%nnz).OR.(SIZE(cstruct%row_scale)/=A_native%nr)) &
    DEALLOCATE(cstruct%vals,cstruct%row_scale,cstruct%col_scale)
END IF
IF(.NOT.ALLOCATED(cstruct%vals))ALLOCATE(cstruct%vals(A_native%nnz),cstruct%row_scale(A_native%nr), &
  cstruct%col_scale(A_native%nr))
!$omp parallel do if(.NOT.omp_in_parallel())
DO i=1,A_native%nnz
  cstruct%vals(i)=mat_vals(i)
END DO
CALL oft_cudss_scales(cstruct%f_factors,cstruct%row_scale,cstruct%col_scale)
CALL oft_cudss_stats(cstruct%f_factors,stats)
cstruct%nreplaced=INT(stats(4),i4)
cstruct%warned=.FALSE.
END SUBROUTINE cudss_keep_matrix
!------------------------------------------------------------------------------
!> Stop if double-precision solutions from cuDSS show that the matrix is singular
!!
!! cuDSS does not report singular matrices: small pivots are replaced, or kept if they are just
!! above its threshold. Solutions are then dominated by the null space, so they are very large
!! and do not satisfy the equations. The residual is only computed for large solutions and if
!! pivots were replaced. In the second case the solution was already refined, which makes the
!! residual small unless the matrix is singular or nearly so. Otherwise a higher limit is used, as
!! round-off in an accurate solution also leaves a residual that grows with its size.
!! A solution that exists in spite of a singular matrix is accepted.
!!
!! All sizes are those of the scaled system that was factored, whose largest entries are about 1
!! in each row and column. Otherwise round-off in equations with large units could exceed the
!! whole right hand side of the others.
!------------------------------------------------------------------------------
SUBROUTINE cudss_check_singular(cstruct,A_native,nrhs,b,x)
TYPE(cudss_struc), INTENT(in) :: cstruct !< cuDSS information
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Factored matrix (only its structure is used)
INTEGER(i4), INTENT(in) :: nrhs !< Number of RHS
REAL(r8), CONTIGUOUS, INTENT(in) :: b(:,:) !< Right hand sides
REAL(r8), CONTIGUOUS, INTENT(in) :: x(:,:) !< Solutions
REAL(r8), PARAMETER :: max_resid = 1.d-1 !< Largest accepted residual, relative to `b` (the residual of a zero solution)
REAL(r8), PARAMETER :: max_resid_replaced = 1.d-3 !< Same, if pivots were replaced
INTEGER(i4) :: i,j,k
REAL(r8) :: tmp,bmax,xmax,rmax,rlimit
rlimit=MERGE(max_resid_replaced,max_resid,cstruct%nreplaced>0)
DO k=1,nrhs
  bmax=0.d0
  xmax=0.d0
  DO i=1,A_native%nr
    bmax=MAX(bmax,ABS(b(i,k))*cstruct%row_scale(i))
    xmax=MAX(xmax,ABS(x(i,k))/cstruct%col_scale(i))
  END DO
  IF((xmax<=cudss_max_growth*bmax).AND.(cstruct%nreplaced==0))CYCLE
  rmax=0.d0
  DO i=1,A_native%nr
    tmp=b(i,k)
    DO j=A_native%kr(i),A_native%kr(i+1)-1
      tmp=tmp-cstruct%vals(j)*x(A_native%lc(j),k)
    END DO
    rmax=MAX(rmax,ABS(tmp)*cstruct%row_scale(i))
  END DO
  IF(rmax>rlimit*bmax)CALL cudss_check('Solve',3)
END DO
END SUBROUTINE cudss_check_singular
!------------------------------------------------------------------------------
!> Factor a matrix with cuDSS, with the symbolic steps if requested (`update_graph`) or if the
!! non-zero pattern has changed
!------------------------------------------------------------------------------
SUBROUTINE cudss_factor(self,A_native,mat_vals)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
REAL(r8), CONTIGUOUS, INTENT(in) :: mat_vals(:) !< Matrix values
INTEGER(i4) :: i,mode,ierr
REAL(r8) :: r8_dummy(1,1)
REAL(r4) :: r4_dummy(1,1)
REAL(r4), ALLOCATABLE, DIMENSION(:) :: mat_vals_r4
DEBUG_STACK_PUSH
mode=3
IF(self%update_graph.OR.(.NOT.lu_key_matches(self%cudss_key,A_native)))mode=1
IF(self%factor_single)THEN
  ALLOCATE(mat_vals_r4(A_native%nnz))
  DO i=1,A_native%nnz
    mat_vals_r4(i)=REAL(mat_vals(i)/self%a_scale,r4)
  END DO
  CALL oft_cudss_sgssv(mode,A_native%nr,A_native%nnz,1,mat_vals_r4,A_native%lc,A_native%kr, &
    r4_dummy,1,self%cudss_struct%f_factors,0,MERGE(1,0,LOGICAL(self%row_perm)),cudss_gpu_index(),ierr)
  DEALLOCATE(mat_vals_r4)
ELSE
  CALL oft_cudss_dgssv(mode,A_native%nr,A_native%nnz,1,mat_vals,A_native%lc,A_native%kr, &
    r8_dummy,1,self%cudss_struct%f_factors,0,MERGE(1,0,LOGICAL(self%row_perm)),cudss_gpu_index(),ierr)
END IF
CALL cudss_check('Factorization',ierr)
CALL cudss_claim(self%cudss_struct)
CALL cudss_keep_matrix(self%cudss_struct,A_native,mat_vals)
IF(ASSOCIATED(self%cudss_struct%dev))self%cudss_struct%dev%current=.FALSE.
IF(mode==1)CALL lu_key_set(self%cudss_key,A_native)
IF(self%cudss_struct%verbose)CALL cudss_report(self%cudss_struct,A_native%nr,A_native%nnz)
self%refactor=.FALSE.
self%update_graph=.FALSE.
DEBUG_STACK_POP
END SUBROUTINE cudss_factor
#ifdef OFT_GPU_NVIDIA
!------------------------------------------------------------------------------
!> Can cuDSS use the vectors of a solve on the GPU?
!!
!! The right hand side has to be moved to the GPU in any case, so this does not depend on where its
!! values are.
!!
!! @result Use @ref cudss_solve_dev?
!------------------------------------------------------------------------------
FUNCTION cudss_use_dev(self,u,g) RESULT(use_dev)
CLASS(oft_lusolver), INTENT(in) :: self !< Solver object
CLASS(oft_vector), INTENT(in) :: u !< Solution
CLASS(oft_vector), INTENT(in) :: g !< Right hand side
LOGICAL :: use_dev
use_dev=(TRIM(self%package)=='cudss').AND.oft_dev_use_vec(g%n)
IF(.NOT.use_dev)RETURN
!---Refinement in single precision and the submatrix for periodic rows need the host
use_dev=(self%nrhs==1).AND.(.NOT.ASSOCIATED(self%A_slice)).AND.(.NOT.(self%factor_single.AND.self%iter_refine)) &
  .AND.(.NOT.omp_in_parallel())
SELECT TYPE(u)
CLASS IS(oft_native_vector)
CLASS DEFAULT
  use_dev=.FALSE.
END SELECT
SELECT TYPE(g)
CLASS IS(oft_native_vector)
CLASS DEFAULT
  use_dev=.FALSE.
END SELECT
END FUNCTION cudss_use_dev
!------------------------------------------------------------------------------
!> Solve with cuDSS using the values of the vectors on the GPU, see @ref cudss_use_dev
!!
!! The solution is left on the GPU. Nothing is moved if the right hand side is there already.
!!
!! @result Solved? Otherwise the solution has to be checked on the host, by solving there again
!! (see @ref cudss_check_singular)
!------------------------------------------------------------------------------
FUNCTION cudss_solve_dev(self,u,g) RESULT(solved)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
CLASS(oft_vector), INTENT(inout) :: u !< Solution
CLASS(oft_vector), INTENT(inout) :: g !< Right hand side
LOGICAL :: solved
INTEGER(i4) :: n,nbad,ierr
REAL(r8) :: gmax,xmax
REAL(r4), POINTER, CONTIGUOUS, DIMENSION(:) :: b4,x4
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: gvals,uvals,b,rscale,cscale
TYPE(cudss_dev_struc), POINTER :: dev
DEBUG_STACK_PUSH
solved=.FALSE.
!---Every solution is checked on the host if pivots were replaced
IF((.NOT.self%factor_single).AND.(self%cudss_struct%nreplaced>0))THEN
  DEBUG_STACK_POP
  RETURN
END IF
n=g%n
CALL cudss_dev_setup(self%cudss_struct,n,self%factor_single)
dev=>self%cudss_struct%dev
CALL oft_dev_get(dev%dev_rscale,rscale)
CALL oft_dev_get(dev%dev_cscale,cscale)
NULLIFY(gvals,uvals)
SELECT TYPE(g)
CLASS IS(oft_native_vector)
  CALL g%borrow_device(gvals,OFT_ACCESS_READ)
END SELECT
SELECT TYPE(u)
CLASS IS(oft_native_vector)
  CALL u%borrow_device(uvals,OFT_ACCESS_WRITE)
END SELECT
xmax=0.d0
IF(self%factor_single)THEN
  CALL oft_dev_get(dev%dev_b4,b4)
  CALL oft_dev_get(dev%dev_x4,x4)
  gmax=nkd_norm_inf(n,gvals)
  IF(gmax>0.d0)THEN
    CALL nkd_lu_rhs(n,gmax,rscale,gvals,b4)
    CALL call_r4(b4,x4)
    CALL cudss_check('Solve',ierr)
    CALL nkd_lu_sol(n,gmax/self%a_scale,cscale,x4,uvals,nbad)
  ELSE
    !---Right hand side is the solution if it is zero, and keeps any NaN (as in @ref lusolver_apply)
    nbad=0
    CALL nkd_copy(n,gvals,uvals)
  END IF
ELSE
  CALL oft_dev_get(dev%dev_b,b)
  CALL nkd_lu_rhs(n,rscale,gvals,b,gmax)
  CALL call_r8(b,uvals)
  CALL cudss_check('Solve',ierr)
  CALL nkd_lu_sol(n,cscale,uvals,xmax,nbad)
END IF
SELECT TYPE(g)
CLASS IS(oft_native_vector)
  CALL g%release_device(gvals,OFT_ACCESS_READ)
END SELECT
SELECT TYPE(u)
CLASS IS(oft_native_vector)
  CALL u%release_device(uvals,OFT_ACCESS_WRITE)
END SELECT
solved=(nbad==0).AND.(self%factor_single.OR.(xmax<=cudss_max_growth*gmax))
DEBUG_STACK_POP
CONTAINS
!> Solve in double precision with device addresses of the vectors
SUBROUTINE call_r8(b,x)
REAL(r8), TARGET, INTENT(in) :: b(n) !< Scaled right hand side [n]
REAL(r8), TARGET, INTENT(inout) :: x(n) !< Solution of the scaled system [n]
!$omp target data map(to: b) map(from: x)
!$omp target data use_device_addr(b,x)
CALL oft_cudss_solve_dev(self%cudss_struct%f_factors,0,n,C_LOC(b),C_LOC(x),MERGE(1,0,LOGICAL(self%iter_refine)),ierr)
!$omp end target data
!$omp end target data
END SUBROUTINE call_r8
!> Solve in single precision with device addresses of the vectors
SUBROUTINE call_r4(b,x)
REAL(r4), TARGET, INTENT(in) :: b(n) !< Scaled right hand side [n]
REAL(r4), TARGET, INTENT(inout) :: x(n) !< Solution of the scaled system [n]
!$omp target data map(to: b) map(from: x)
!$omp target data use_device_addr(b,x)
CALL oft_cudss_solve_dev(self%cudss_struct%f_factors,1,n,C_LOC(b),C_LOC(x),0,ierr)
!$omp end target data
!$omp end target data
END SUBROUTINE call_r4
END FUNCTION cudss_solve_dev
!------------------------------------------------------------------------------
!> Create work arrays for solves on the GPU, and get the scale factors of the current matrix
!------------------------------------------------------------------------------
SUBROUTINE cudss_dev_setup(cstruct,n,single)
TYPE(cudss_struc), INTENT(inout) :: cstruct !< cuDSS information
INTEGER(i4), INTENT(in) :: n !< Number of rows
LOGICAL, INTENT(in) :: single !< Single precision factors?
IF(ASSOCIATED(cstruct%dev))THEN
  IF(SIZE(cstruct%dev%rscale)/=n)CALL cudss_dev_delete(cstruct)
END IF
IF(.NOT.ASSOCIATED(cstruct%dev))THEN
  ALLOCATE(cstruct%dev)
  ALLOCATE(cstruct%dev%rscale(n),cstruct%dev%cscale(n))
  CALL oft_dev_create(cstruct%dev%dev_rscale,cstruct%dev%rscale)
  CALL oft_dev_create(cstruct%dev%dev_cscale,cstruct%dev%cscale)
  IF(single)THEN
    ALLOCATE(cstruct%dev%b4(n),cstruct%dev%x4(n))
    CALL oft_dev_create(cstruct%dev%dev_b4,cstruct%dev%b4)
    CALL oft_dev_create(cstruct%dev%dev_x4,cstruct%dev%x4)
  ELSE
    ALLOCATE(cstruct%dev%b(n))
    CALL oft_dev_create(cstruct%dev%dev_b,cstruct%dev%b)
  END IF
END IF
IF(.NOT.cstruct%dev%current)THEN
  CALL oft_cudss_scales(cstruct%f_factors,cstruct%dev%rscale,cstruct%dev%cscale)
  CALL oft_dev_host_changed(cstruct%dev%dev_rscale)
  CALL oft_dev_host_changed(cstruct%dev%dev_cscale)
  CALL oft_dev_to_device(cstruct%dev%dev_rscale)
  CALL oft_dev_to_device(cstruct%dev%dev_cscale)
  cstruct%dev%current=.TRUE.
END IF
END SUBROUTINE cudss_dev_setup
#endif
!------------------------------------------------------------------------------
!> Free the data for solves with vectors on the GPU
!------------------------------------------------------------------------------
SUBROUTINE cudss_dev_delete(cstruct)
TYPE(cudss_struc), INTENT(inout) :: cstruct !< cuDSS information
IF(.NOT.ASSOCIATED(cstruct%dev))RETURN
CALL oft_dev_delete(cstruct%dev%dev_rscale)
CALL oft_dev_delete(cstruct%dev%dev_cscale)
CALL oft_dev_delete(cstruct%dev%dev_b)
CALL oft_dev_delete(cstruct%dev%dev_b4)
CALL oft_dev_delete(cstruct%dev%dev_x4)
IF(ASSOCIATED(cstruct%dev%rscale))DEALLOCATE(cstruct%dev%rscale,cstruct%dev%cscale)
IF(ASSOCIATED(cstruct%dev%b))DEALLOCATE(cstruct%dev%b)
IF(ASSOCIATED(cstruct%dev%b4))DEALLOCATE(cstruct%dev%b4,cstruct%dev%x4)
DEALLOCATE(cstruct%dev)
END SUBROUTINE cudss_dev_delete
!------------------------------------------------------------------------------
!> Get the number that selects the GPU for cuDSS (modulo the number of GPUs)
!!
!! @result GPU used for offload (see @ref oft_base::oft_init "oft_init") if enabled, so that all
!! work of a process is on the same GPU, otherwise the rank of this process on its node
!------------------------------------------------------------------------------
FUNCTION cudss_gpu_index() RESULT(ind)
INTEGER(i4) :: ind
ind=oft_env%node_rank
IF(oft_env%gpu_device>=0)ind=oft_env%gpu_device
END FUNCTION cudss_gpu_index
!------------------------------------------------------------------------------
!> Check if the cuDSS handle of a structure was created by it (or there is none)
!!
!! @result Handle owned (or none)?
!------------------------------------------------------------------------------
FUNCTION cudss_owned(cstruct) RESULT(owned)
TYPE(cudss_struc), TARGET, INTENT(in) :: cstruct !< cuDSS information
LOGICAL :: owned
owned=.TRUE.
IF(.NOT.c_associated(cstruct%f_factors))RETURN
owned=c_associated(cstruct%owner,C_LOC(cstruct))
END FUNCTION cudss_owned
!------------------------------------------------------------------------------
!> Record a structure as the owner of its cuDSS handle
!------------------------------------------------------------------------------
SUBROUTINE cudss_claim(cstruct)
TYPE(cudss_struc), TARGET, INTENT(inout) :: cstruct !< cuDSS information
cstruct%owner=C_LOC(cstruct)
END SUBROUTINE cudss_claim
!------------------------------------------------------------------------------
!> Free the copy of the factored matrix, and end the ownership of the cuDSS handle
!------------------------------------------------------------------------------
SUBROUTINE cudss_forget_matrix(cstruct)
TYPE(cudss_struc), INTENT(inout) :: cstruct !< cuDSS information
IF(ALLOCATED(cstruct%vals))DEALLOCATE(cstruct%vals,cstruct%row_scale,cstruct%col_scale)
cstruct%nreplaced=0
cstruct%warned=.FALSE.
cstruct%owner=C_NULL_PTR
END SUBROUTINE cudss_forget_matrix
!------------------------------------------------------------------------------
!> Return a copy of an initialized solver to its uninitialized state, without freeing
!! anything that belongs to the original (GPU data and the locally-owned submatrix)
!------------------------------------------------------------------------------
SUBROUTINE cudss_reset_copy(self)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
self%cudss_struct%f_factors=C_NULL_PTR
CALL cudss_forget_matrix(self%cudss_struct)
NULLIFY(self%cudss_struct%dev)
CALL lu_key_reset(self%cudss_key)
NULLIFY(self%A_slice)
self%initialized=.FALSE.
self%init_package=''
self%factor_single=.FALSE.
self%a_scale=1.d0
self%refactor=.TRUE.
self%update_graph=.TRUE.
END SUBROUTINE cudss_reset_copy
!------------------------------------------------------------------------------
!> Print the factor size, memory use and accumulated times of a cuDSS solver
!------------------------------------------------------------------------------
SUBROUTINE cudss_report(cstruct,nr,nnz)
TYPE(cudss_struc), INTENT(in) :: cstruct !< cuDSS information
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
REAL(r8) :: stats(12)
CALL oft_cudss_stats(cstruct%f_factors,stats)
!$omp critical (cudss_print)
WRITE(*,'(A,I0,A,I0,A,I0,A,2(F0.3,A),I0,A)')'cuDSS: ',nr,' rows, ',nnz,' non-zeros, ', &
  INT(stats(1),i8),' in factors, GPU memory ',1.d-9*stats(2),' GB (peak ',1.d-9*stats(3),' GB), ', &
  INT(stats(4),i8),' pivots replaced'
WRITE(*,'(A,3(I0,A,ES10.3,A),ES10.3,A,F0.3,A)')'cuDSS totals: ',INT(stats(5),i4),' analyses ', &
  stats(8),' s, ',INT(stats(6),i4),' factorizations ',stats(9),' s, ',INT(stats(7),i4),' solves ', &
  stats(10),' s, transfers ',stats(11),' s, ',1.d-9*stats(12),' GB'
!$omp end critical (cudss_print)
END SUBROUTINE cudss_report
!------------------------------------------------------------------------------
!> Iterative refinement of solutions from single-precision (FP32) cuDSS factors
!!
!! cuDSS computes residuals in the precision of the matrix, which cannot improve on FP32
!! accuracy, so they are computed here in double precision on the host. Each right hand
!! side is refined until its residual stops falling by at least a factor of 2, and a
!! correction that makes it larger is undone. As in double precision, the solution is that of
!! the factored matrix, even if the matrix has changed since then, and residuals are those of
!! the scaled system.
!!
!! A warning is printed for the first solution after each factorization whose residual is still
!! too large, as for matrices that are too ill-conditioned for single-precision factors.
!------------------------------------------------------------------------------
SUBROUTINE cudss_refine_fp32(self,A_native,nrhs,b,x)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Factored matrix (only its structure is used)
INTEGER(i4), INTENT(in) :: nrhs !< Number of RHS
REAL(r8), CONTIGUOUS, INTENT(in) :: b(:,:) !< Right hand sides
REAL(r8), CONTIGUOUS, INTENT(inout) :: x(:,:) !< Solutions
INTEGER(i4), PARAMETER :: max_steps = 10
REAL(r8), PARAMETER :: tol = 1.d-15 !< Residual (relative to the RHS) at which to stop
REAL(r8), PARAMETER :: warn_resid = 1.d-8 !< Residual (relative to the RHS) above which to warn
INTEGER(i4) :: i,j,k,step,ierr
LOGICAL :: done(nrhs)
REAL(r8) :: tmp,rnorm,bnorm(nrhs),rlast(nrhs),dscale(nrhs)
REAL(r4) :: r4_dummy(1)
REAL(r4), ALLOCATABLE, DIMENSION(:,:) :: dx
REAL(r8), ALLOCATABLE, DIMENSION(:) :: r
CHARACTER(LEN=10) :: res_str
DEBUG_STACK_PUSH
ALLOCATE(r(A_native%nr),dx(A_native%nr,nrhs))
r4_dummy(1)=0.0_r4
done=.FALSE.
rlast=HUGE(1.d0)
dscale=0.d0
DO k=1,nrhs
  bnorm(k)=0.d0
  DO i=1,A_native%nr
    bnorm(k)=MAX(bnorm(k),ABS(b(i,k))*self%cudss_struct%row_scale(i))
  END DO
END DO
DO step=0,max_steps
  DO k=1,nrhs
    IF(.NOT.done(k))THEN
      rnorm=0.d0
      !$omp parallel do private(j,tmp) reduction(max:rnorm) if(.NOT.omp_in_parallel())
      DO i=1,A_native%nr
        tmp=b(i,k)
        DO j=A_native%kr(i),A_native%kr(i+1)-1
          tmp=tmp-self%cudss_struct%vals(j)*x(A_native%lc(j),k)
        END DO
        r(i)=tmp
        rnorm=MAX(rnorm,ABS(tmp)*self%cudss_struct%row_scale(i))
      END DO
      IF(rnorm>rlast(k))THEN
        !---Undo the last correction
        DO i=1,A_native%nr
          x(i,k)=x(i,k)-REAL(dx(i,k),r8)*dscale(k)
        END DO
      END IF
      done(k)=(rnorm<=tol*bnorm(k)).OR.(rnorm>0.5d0*rlast(k))
      rlast(k)=MIN(rnorm,rlast(k)) ! Residual of the current solution
    END IF
    IF(done(k))THEN
      dscale(k)=0.d0
      DO i=1,A_native%nr
        dx(i,k)=0.0_r4
      END DO
    ELSE
      dscale(k)=rnorm/self%a_scale
      DO i=1,A_native%nr
        dx(i,k)=REAL(r(i)/rnorm,r4)
      END DO
    END IF
  END DO
  IF(ALL(done).OR.(step==max_steps))EXIT
  CALL oft_cudss_sgssv(2,A_native%nr,A_native%nnz,nrhs,r4_dummy,A_native%lc,A_native%kr, &
    dx,A_native%nr,self%cudss_struct%f_factors,0,MERGE(1,0,LOGICAL(self%row_perm)),cudss_gpu_index(),ierr)
  CALL cudss_check('Solve',ierr)
  DO k=1,nrhs
    DO i=1,A_native%nr
      x(i,k)=x(i,k)+REAL(dx(i,k),r8)*dscale(k)
    END DO
  END DO
END DO
!---Report solutions that did not converge, once for each factorization
DO k=1,nrhs
  IF(self%cudss_struct%warned)EXIT
  IF(rlast(k)>warn_resid*bnorm(k))THEN
    WRITE(res_str,'(ES10.2)')rlast(k)/bnorm(k)
    CALL oft_warn('Inaccurate solution from cuDSS with single-precision factors: relative residual'// &
      res_str//' after refinement')
    self%cudss_struct%warned=.TRUE.
  END IF
END DO
DEALLOCATE(r,dx)
DEBUG_STACK_POP
END SUBROUTINE cudss_refine_fp32
#endif
!------------------------------------------------------------------------------
!> Check for thread safety
!!
!! "super" is thread safe for SuperLU 5.2.0 and later, including its column orderings
!! (see @ref ilusolver_check_thread); calls to older or unknown versions are serialized
!! (`superlu_solve` critical section). Calls to "cudss" are serialized by its interface.
!------------------------------------------------------------------------------
recursive function lusolver_check_thread(self) result(thread_safe)
class(oft_lusolver), intent(inout) :: self
logical :: thread_safe
thread_safe=.TRUE.
IF(self%package(1:5)=='mumps')thread_safe=.FALSE.
IF(self%package(1:6)=='superd')thread_safe=.FALSE.
IF(self%package(1:9)=='strumpack')thread_safe=.FALSE.
end function lusolver_check_thread
!------------------------------------------------------------------------------
!> Destroy direct solver and deallocate all internal storage
!------------------------------------------------------------------------------
subroutine lusolver_delete(self,propogate)
class(oft_lusolver), intent(inout) :: self
LOGICAL, optional, intent(in) :: propogate !< Update matrix non-zero pattern? (optional)
INTEGER(i4) :: mode,nrhs,ierr,ldb,nr
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: ivals
REAL(r4), ALLOCATABLE, DIMENSION(:) :: r4vals
REAL(r8), ALLOCATABLE, DIMENSION(:) :: rvals
self%refactor=.TRUE.
self%update_graph=.TRUE.
#ifdef HAVE_CUDSS
!---GPU data belongs to another solver (this one is a copy)
IF(self%initialized.AND.(.NOT.cudss_owned(self%cudss_struct)))CALL cudss_reset_copy(self)
#endif
IF(.NOT.self%initialized)THEN
  NULLIFY(self%A)
  self%factor_single=.FALSE.
  self%a_scale=1.d0
  RETURN
END IF
IF(self%dist%active)THEN
  CALL lusolver_delete_dist(self)
  IF(ASSOCIATED(self%sec_rhs))DEALLOCATE(self%sec_rhs)
  NULLIFY(self%A)
  self%initialized=.FALSE.
  self%init_package=''
  self%factor_single=.FALSE.
  self%a_scale=1.d0
  RETURN
END IF
nrhs=0
ldb=0
!---Size of factored matrix (locally-owned submatrix if used)
nr=0
IF(ASSOCIATED(self%A_slice))THEN
  nr=self%A_slice%nr
ELSE IF(ASSOCIATED(self%A))THEN
  nr=self%A%nr
END IF
ALLOCATE(ivals(1),rvals(1),r4vals(1))
!---Storage is owned by the package the solver was initialized with (`package` may
!---have been changed since)
SELECT CASE(TRIM(self%init_package))
#ifdef HAVE_SUPERLU
  CASE("super")
    mode=4
    IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_SINGLE
      CALL oft_superlu_sgssv(mode,nrhs,nrhs,nrhs,r4vals,ivals,ivals, &
        r4vals,ldb,self%superlu_struct%f_factors,nrhs,self%iter_refine,ierr)
#endif
    ELSE
      CALL oft_superlu_dgssv(mode,nrhs,nrhs,nrhs,rvals,ivals,ivals, &
        rvals,ldb,self%superlu_struct%f_factors,nrhs,self%iter_refine,ierr)
    END IF
    DEALLOCATE(self%superlu_struct%kr,self%superlu_struct%lc)
    self%superlu_struct%f_factors=C_NULL_PTR
#endif
#ifdef HAVE_SUPERLU_DIST
  CASE("superd")
    mode=4
    !---Size of the factored system from the solver's own graph: the matrix (self%A) may
    !   already have been deleted, and SuperLU-DIST needs the size to free its factors
    IF(ASSOCIATED(self%superlu_struct%kr))nr=SIZE(self%superlu_struct%kr)-1
    IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_DIST_SINGLE
      CALL oft_superlu_dist_sgssv(mode,nr,nrhs,nrhs,r4vals,ivals,ivals, &
        r4vals,ldb,self%superlu_struct%grid_handle,self%superlu_struct%f_factors,nrhs,self%iter_refine,self%row_perm,ierr)
#endif
    ELSE
      CALL oft_superlu_dist_dgssv(mode,nr,nrhs,nrhs,rvals,ivals,ivals, &
        rvals,ldb,self%superlu_struct%grid_handle,self%superlu_struct%f_factors,nrhs,self%iter_refine,self%row_perm,ierr)
    END IF
    self%superlu_struct%f_factors=C_NULL_PTR
    mode=2
    nrhs=1
    CALL oft_superlu_dist_slugrid(mode,self%superlu_struct%comm,nrhs,nrhs,self%superlu_struct%grid_handle,ierr)
    self%superlu_struct%grid_handle=C_NULL_PTR
    CALL MPI_COMM_FREE(self%superlu_struct%comm, ierr)
    IF(ASSOCIATED(self%superlu_struct%lc_orig))THEN
      IF(ASSOCIATED(self%superlu_struct%csc_vals))DEALLOCATE(self%superlu_struct%csc_vals)
      IF(ASSOCIATED(self%superlu_struct%csc_vals_r4))DEALLOCATE(self%superlu_struct%csc_vals_r4)
      DEALLOCATE(self%superlu_struct%csc_map)
      DEALLOCATE(self%superlu_struct%kr,self%superlu_struct%lc,self%superlu_struct%lc_orig)
    END IF
    self%superlu_struct%comm=MPI_COMM_NULL
#endif
#ifdef HAVE_UMFPACK
  CASE("umfpack")
    mode=4
    CALL oft_umfpack_dgssv(mode,nrhs,nrhs,nrhs,rvals,ivals,ivals, &
      rvals,ldb,self%superlu_struct%f_factors,nrhs,self%iter_refine,ierr)
    DEALLOCATE(self%superlu_struct%kr,self%superlu_struct%lc)
    self%superlu_struct%f_factors=C_NULL_PTR
#endif
#ifdef HAVE_STRUMPACK
  CASE("strumpack")
    mode=4
    CALL strumpack_sparse_call(self%strumpack_struct,mode,nrhs,nrhs,nrhs,rvals,rvals,1,self%row_perm,ierr)
    IF(ASSOCIATED(self%strumpack_struct%kr))DEALLOCATE(self%strumpack_struct%kr,self%strumpack_struct%lc)
    self%strumpack_struct%f_factors=C_NULL_PTR
#endif
#ifdef HAVE_MUMPS
  CASE("mumps")
    self%mumps_struct%job = -2
    CALL dmumps(self%mumps_struct)
    !---User-supplied arrays are not freed by MUMPS
    IF(ASSOCIATED(self%mumps_struct%irn))DEALLOCATE(self%mumps_struct%irn)
    NULLIFY(self%mumps_struct%jcn,self%mumps_struct%A,self%mumps_struct%rhs)
#endif
#ifdef HAVE_CUDSS
  CASE("cudss")
    IF(self%cudss_struct%verbose.AND.c_associated(self%cudss_struct%f_factors)) &
      CALL cudss_report(self%cudss_struct,self%cudss_key%nr,self%cudss_key%nnz)
    mode=4
    ivals=0; rvals=0.d0
    CALL oft_cudss_dgssv(mode,0,0,0,rvals,ivals,ivals,rvals,1,self%cudss_struct%f_factors,0,0,0,ierr)
    CALL cudss_forget_matrix(self%cudss_struct)
    CALL cudss_dev_delete(self%cudss_struct)
    CALL lu_key_reset(self%cudss_key)
#endif
#ifdef HAVE_MKL
  CASE("mkl")
    mode=-1
    IF(ASSOCIATED(self%pardiso_struct%kr))nr=SIZE(self%pardiso_struct%kr)-1
    CALL pardiso(self%pardiso_struct%pt,1,1,self%pardiso_struct%mtype,mode,nr, &
      rvals,ivals,ivals,self%pardiso_struct%perm, &
      1,self%pardiso_struct%iparm,self%pardiso_struct%msglvl,rvals,rvals,ierr)
    IF(ASSOCIATED(self%pardiso_struct%kr))DEALLOCATE(self%pardiso_struct%kr,self%pardiso_struct%lc)
    IF(ASSOCIATED(self%pardiso_struct%perm))DEALLOCATE(self%pardiso_struct%perm)
#endif
  CASE("lapack")
    IF(ASSOCIATED(self%ipiv))DEALLOCATE(self%ipiv)
    IF(ASSOCIATED(self%atmp))DEALLOCATE(self%atmp)
    IF(ASSOCIATED(self%atmp_r4))DEALLOCATE(self%atmp_r4)
END SELECT
DEALLOCATE(ivals,rvals,r4vals)
IF(ASSOCIATED(self%sec_rhs))DEALLOCATE(self%sec_rhs)
IF(ASSOCIATED(self%A_slice))THEN
  CALL self%A_slice%delete
  DEALLOCATE(self%A_slice)
END IF
NULLIFY(self%A)
self%initialized=.FALSE.
self%init_package=''
self%factor_single=.FALSE.
self%a_scale=1.d0
end subroutine lusolver_delete
!------------------------------------------------------------------------------
!> Get the values to factor for a direct or incomplete LU solver
!!
!! With `full_local` the full local matrix (`Mfull`) is used, refreshed with
!! `update_slice` if out of date. Otherwise the matrix must not be distributed
!! across processes, as its local values do not include contributions from other
!! processes on shared rows. Locally-owned submatrices (@ref lu_use_slice) are not
!! distributed, so they always pass this check.
!------------------------------------------------------------------------------
SUBROUTINE lu_get_values(A_native,full_local,refresh,mat_vals,caller)
CLASS(oft_native_matrix), INTENT(inout) :: A_native !< Matrix to factor
LOGICAL, INTENT(in) :: full_local !< Use the full local matrix?
LOGICAL, INTENT(in) :: refresh !< Refresh the full local matrix if out of date?
REAL(r8), CONTIGUOUS, POINTER, INTENT(out) :: mat_vals(:) !< Values to factor
CHARACTER(LEN=*), INTENT(in) :: caller !< Calling routine (for error messages)
!---The values are read on the host (here and directly from `M` by callers)
CALL A_native%sync_host()
IF(full_local)THEN
  IF(refresh.AND.(.NOT.A_native%full_current))CALL A_native%update_slice
  IF(.NOT.ASSOCIATED(A_native%Mfull))CALL oft_abort('Full local matrix not available', &
    caller,__FILE__)
  mat_vals=>A_native%Mfull
ELSE
  !---Only checked when the global size is set (`nrg` is 0 for matrices built without it)
  IF((.NOT.A_native%force_local).AND.(oft_env%nprocs>1).AND.(A_native%nrg>0))THEN
    IF(INT(A_native%nr,i8)/=A_native%nrg)CALL oft_abort( &
      'Matrix is distributed across processes; use this solver inside a "block_jacobi" '// &
      'or "add_schwarz" preconditioner',caller,__FILE__)
  END IF
  mat_vals=>A_native%M
END IF
END SUBROUTINE lu_get_values
!------------------------------------------------------------------------------
!> Check if a factorization's symbolic setup matches the structure of a matrix
!!
!! @result Structure matches `key`?
!------------------------------------------------------------------------------
FUNCTION lu_key_matches(key,A_native) RESULT(match)
TYPE(lu_symbolic_key), INTENT(in) :: key !< Structure used for the existing setup
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
LOGICAL :: match
INTEGER(i4) :: i
match=(key%nr==A_native%nr).AND.(key%nnz==A_native%nnz)
IF(.NOT.match)RETURN
IF(ASSOCIATED(A_native%pattern))THEN
  match=(key%pattern_id==A_native%pattern%id)
ELSE
  !---Compare the structure itself (explicit loops, see @ref lu_key_set)
  match=(key%pattern_id==0).AND.ALLOCATED(key%kr).AND.ALLOCATED(key%lc)
  IF(.NOT.match)RETURN
  DO i=1,A_native%nr+1
    IF(key%kr(i)/=A_native%kr(i))THEN
      match=.FALSE.
      RETURN
    END IF
  END DO
  DO i=1,A_native%nnz
    IF(key%lc(i)/=A_native%lc(i))THEN
      match=.FALSE.
      RETURN
    END IF
  END DO
END IF
END FUNCTION lu_key_matches
!------------------------------------------------------------------------------
!> Record the structure of a matrix for a factorization's symbolic setup
!!
!! For matrices without a pattern the row pointer and column list are copied with
!! explicit loops: array assignments between pointer arrays may be evaluated in stack
!! temporaries of the size of the matrix, which can overflow the stack of OpenMP
!! threads (block sub-solvers are set up in parallel), eg. with Intel compilers.
!------------------------------------------------------------------------------
SUBROUTINE lu_key_set(key,A_native)
TYPE(lu_symbolic_key), INTENT(inout) :: key !< Structure used for the setup
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
INTEGER(i4) :: i
CALL lu_key_reset(key)
key%nr=A_native%nr
key%nnz=A_native%nnz
IF(ASSOCIATED(A_native%pattern))THEN
  key%pattern_id=A_native%pattern%id
ELSE
  key%pattern_id=0
  ALLOCATE(key%kr(A_native%nr+1),key%lc(A_native%nnz))
  DO i=1,A_native%nr+1
    key%kr(i)=A_native%kr(i)
  END DO
  DO i=1,A_native%nnz
    key%lc(i)=A_native%lc(i)
  END DO
END IF
END SUBROUTINE lu_key_set
!------------------------------------------------------------------------------
!> Reset a symbolic key to "not set up", freeing its structure copies
!------------------------------------------------------------------------------
SUBROUTINE lu_key_reset(key)
TYPE(lu_symbolic_key), INTENT(inout) :: key !< Key to reset
key%pattern_id=-1
key%nr=-1
key%nnz=-1
IF(ALLOCATED(key%kr))DEALLOCATE(key%kr)
IF(ALLOCATED(key%lc))DEALLOCATE(key%lc)
END SUBROUTINE lu_key_reset
!------------------------------------------------------------------------------
!> Check that a CSR matrix has a diagonal entry in every row and sorted columns
!!
!! Required by the ILU(0) factorizations, which eliminate in column order and (for
!! the "native" package) store the inverted pivots in the diagonal entries. Aborts
!! naming the first offending row.
!------------------------------------------------------------------------------
SUBROUTINE ilu_check_structure(A_native)
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
INTEGER(i4) :: i,j,ndiag
INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: dloc
CHARACTER(LEN=OFT_ERROR_SLEN) :: msg
IF(A_native%nr/=A_native%nc)CALL oft_abort('ILU requires a square matrix','ilu_check_structure',__FILE__)
NULLIFY(dloc)
IF(ASSOCIATED(A_native%pattern))dloc=>native_pattern_diag(A_native%pattern)
DO i=1,A_native%nr
  !---Sorted (strictly increasing) columns
  DO j=A_native%kr(i),A_native%kr(i+1)-2
    IF(A_native%lc(j)>=A_native%lc(j+1))THEN
      WRITE(msg,'(A,I0,A)')'ILU requires sorted, unique column indices (row ',i,')'
      CALL oft_abort(msg,'ilu_check_structure',__FILE__)
    END IF
  END DO
  !---Diagonal entry
  IF(ASSOCIATED(dloc))THEN
    ndiag=MIN(dloc(i),1)
  ELSE
    ndiag=COUNT(A_native%lc(A_native%kr(i):A_native%kr(i+1)-1)==i)
  END IF
  IF(ndiag<1)THEN
    WRITE(msg,'(A,I0,A)')'ILU requires a diagonal entry in every row (missing in row ',i,')'
    CALL oft_abort(msg,'ilu_check_structure',__FILE__)
  END IF
END DO
END SUBROUTINE ilu_check_structure
!------------------------------------------------------------------------------
!> Check if a local (non-distributed) factorization should use only the locally-owned
!! rows/columns of the matrix
!!
!! On periodic grids the local matrix contains redundant rows/columns for periodic
!! images of owned entries, which make the full local matrix singular. In this case the
!! locally-owned submatrix of the stitched matrix is factored instead, matching
!! @ref oft_native_solvers::oft_bjprecond with `nlocal=1`.
!------------------------------------------------------------------------------
FUNCTION lu_use_slice(A,g) RESULT(use_slice)
CLASS(oft_native_matrix), INTENT(in) :: A !< Native matrix to factor
CLASS(oft_vector), INTENT(in) :: g !< Vector in the row space of `A`
LOGICAL :: use_slice
INTEGER(i4) :: i
use_slice=.FALSE.
IF(.NOT.ASSOCIATED(g%stitch_info))RETURN
IF(g%stitch_info%skip)RETURN
IF(.NOT.ASSOCIATED(A%i_map))RETURN
DO i=1,A%ni
  IF(A%i_map(i)%per)use_slice=.TRUE.
END DO
END FUNCTION lu_use_slice
!------------------------------------------------------------------------------
!> Create the locally-owned submatrix of a matrix with redundant (periodic) rows
!!
!! Matrix values may have been modified directly (without resetting `full_current`), so
!! the stitched matrix is always recomputed.
!------------------------------------------------------------------------------
SUBROUTINE lu_slice_setup(A_slice,A,u)
TYPE(oft_native_submatrix), POINTER, INTENT(inout) :: A_slice !< Submatrix (allocated here)
CLASS(oft_native_matrix), INTENT(inout) :: A !< Parent matrix
CLASS(oft_vector), INTENT(inout) :: u !< Vector in the row space of `A`
ALLOCATE(A_slice)
A%full_current=.FALSE.
CALL A_slice%setup(A,u)
END SUBROUTINE lu_slice_setup
!------------------------------------------------------------------------------
!> Update the values of a locally-owned submatrix from its parent matrix
!!
!! Matrix values may have been modified directly (without resetting `full_current`), so
!! the stitched matrix is always recomputed.
!------------------------------------------------------------------------------
SUBROUTINE lu_slice_update(A_slice)
TYPE(oft_native_submatrix), INTENT(inout) :: A_slice !< Submatrix to update
A_slice%parent%full_current=.FALSE.
CALL A_slice%update_slice
END SUBROUTINE lu_slice_update
!------------------------------------------------------------------------------
!> Solve the full distributed linear system using a parallel direct solver
!!
!! The system is factored across all processes using SuperLU-DIST, MUMPS, or
!! STRUMPACK with rows distributed by ownership (see @ref lu_dist_setup).
!------------------------------------------------------------------------------
SUBROUTINE lusolver_apply_dist(self,A_native,u,g)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
CLASS(oft_native_matrix), INTENT(inout) :: A_native !< Native matrix to factor
CLASS(oft_vector), INTENT(inout) :: u !< Guess/Solution field
CLASS(oft_vector), INTENT(inout) :: g !< RHS/Residual field
#ifdef HAVE_MPI
INTEGER(i4) :: i,mode,nrhs,ldb,ierr,nprow,npcol
LOGICAL :: new_graph
REAL(r4) :: r4dummy(1)
REAL(r4), ALLOCATABLE, DIMENSION(:) :: bvals_r4
REAL(r8) :: rdummy(1),a_scale_loc,b_scale_loc,b_scale,sol_scale
REAL(r8), POINTER, DIMENSION(:) :: bvals
DEBUG_STACK_PUSH
IF(self%nrhs>1)CALL oft_abort('Multiple RHS not supported for distributed solves', &
  'lusolver_apply_dist',__FILE__)
!---Initialize solvers
IF(.NOT.self%initialized)THEN
  self%factor_single=self%single_prec
  IF(self%factor_single)THEN
    SELECT CASE(TRIM(self%package))
      CASE("superd")
#ifndef HAVE_SUPERLU_DIST_SINGLE
        CALL oft_abort('Single-precision (FP32) not available in compiled SuperLU-DIST', &
          'lusolver_apply_dist',__FILE__)
#endif
      CASE("mumps")
        CALL oft_abort('Single-precision (FP32) not yet supported for MUMPS', &
          'lusolver_apply_dist',__FILE__)
      CASE("strumpack")
        CALL oft_abort('Single-precision (FP32) not yet supported for STRUMPACK', &
          'lusolver_apply_dist',__FILE__)
      CASE DEFAULT
        CALL oft_abort('Distributed solves require "superd", "mumps", or "strumpack" package', &
          'lusolver_apply_dist',__FILE__)
    END SELECT
  END IF
  CALL MPI_Comm_dup(oft_env%COMM,self%dist%comm,ierr)
  SELECT CASE(TRIM(self%package))
    CASE("superd")
#ifdef HAVE_SUPERLU_DIST
      !---Use the most square processor grid available
      nprow=INT(SQRT(REAL(oft_env%nprocs,8)),4)
      DO WHILE(MOD(oft_env%nprocs,nprow)/=0)
        nprow=nprow-1
      END DO
      npcol=oft_env%nprocs/nprow
      mode=1
      CALL oft_superlu_dist_slugrid(mode,self%dist%comm,nprow,npcol,self%superlu_struct%grid_handle,ierr)
#else
      CALL oft_abort('OFT not compiled with SUPERLU-DIST','lusolver_apply_dist',__FILE__)
#endif
    CASE("mumps")
#ifdef HAVE_MUMPS
      self%mumps_struct%job = -1
#ifdef OFT_MPI_F08
      self%mumps_struct%comm = self%dist%comm%MPI_VAL
#else
      self%mumps_struct%comm = self%dist%comm
#endif
      self%mumps_struct%sym = 0
      self%mumps_struct%par = 1
      CALL dmumps(self%mumps_struct)
      self%mumps_struct%icntl(3:4)=-1 ! Surpress information messages
      self%mumps_struct%icntl(5)=0 ! Assembled matrix
      self%mumps_struct%icntl(18)=3 ! Distributed matrix entries
      self%mumps_struct%icntl(20)=10 ! Distributed dense RHS
      self%mumps_struct%icntl(21)=1 ! Distributed solution
      !---No permutation to zero-free diagonal (ICNTL(6)) is applied by MUMPS to distributed matrices
#else
      CALL oft_abort('OFT not compiled with MUMPS','lusolver_apply_dist',__FILE__)
#endif
    CASE("strumpack")
#ifdef HAVE_STRUMPACK_MPI
      IF(self%iter_refine)CALL oft_abort('Iterative refinement not supported (STRUMPACK)', &
        'lusolver_apply_dist',__FILE__)
#else
      CALL oft_abort('OFT not compiled with MPI support for STRUMPACK','lusolver_apply_dist',__FILE__)
#endif
    CASE DEFAULT
      CALL oft_abort('Distributed solves require "superd", "mumps", or "strumpack" package', &
        'lusolver_apply_dist',__FILE__)
  END SELECT
  self%initialized=.TRUE.
END IF
r4dummy(1)=0.0_r4
!---Factor matrix
IF(self%refactor)THEN
  !---Full setup if requested, not yet performed, or the non-zero pattern has changed
  new_graph=self%update_graph
  IF(.NOT.new_graph)new_graph=lu_dist_graph_changed(self%dist,A_native)
  IF(new_graph)CALL lu_dist_setup(self%dist,A_native,g)
  CALL A_native%sync_host()
  CALL lu_dist_update(self%dist,A_native)
  SELECT CASE(TRIM(self%package))
    CASE("superd")
#ifdef HAVE_SUPERLU_DIST
      mode=3
      IF(new_graph)mode=1
      nrhs=0
      ldb=MAX(1,self%dist%nloc)
      IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_DIST_SINGLE
        a_scale_loc=0.d0
        DO i=1,self%dist%nnz
          a_scale_loc=MAX(a_scale_loc,ABS(self%dist%vals(i)))
        END DO
        CALL MPI_Allreduce(a_scale_loc,self%a_scale,1,OFT_MPI_R8,MPI_MAX,self%dist%comm,ierr)
        IF(self%a_scale==0.d0)self%a_scale=1.d0
        CALL oft_superlu_dist_psgssvx(mode,self%dist%ng,self%dist%nnz,self%dist%nloc,self%dist%offset, &
          nrhs,self%dist%vals,self%a_scale,self%dist%lc,self%dist%kr,r4dummy,ldb,self%superlu_struct%grid_handle, &
          self%superlu_struct%f_factors,self%iter_refine,self%row_perm,ierr)
        IF(ierr/=0)CALL oft_abort('Factorization failed (SuperLU-DIST FP32)','lusolver_apply_dist',__FILE__)
#endif
      ELSE
        CALL oft_superlu_dist_pdgssvx(mode,self%dist%ng,self%dist%nnz,self%dist%nloc,self%dist%offset, &
          nrhs,self%dist%vals,self%dist%lc,self%dist%kr,rdummy,ldb,self%superlu_struct%grid_handle, &
          self%superlu_struct%f_factors,self%iter_refine,self%row_perm,ierr)
        IF(ierr/=0)CALL oft_abort('Factorization failed (SuperLU-DIST)','lusolver_apply_dist',__FILE__)
      END IF
#endif
    CASE("mumps")
#ifdef HAVE_MUMPS
      IF(new_graph)THEN
        self%mumps_struct%n=self%dist%ng
        self%mumps_struct%nnz_loc=INT(self%dist%nnz,8)
        self%mumps_struct%irn_loc=>self%dist%irn
        self%mumps_struct%jcn_loc=>self%dist%lc
        self%mumps_struct%job=4 ! Analysis and factorization
      ELSE
        self%mumps_struct%job=2 ! Factorization only
      END IF
      self%mumps_struct%a_loc=>self%dist%vals
      CALL dmumps(self%mumps_struct)
      IF(self%mumps_struct%infog(1)<0)CALL oft_abort('Factorization failed (MUMPS)', &
        'lusolver_apply_dist',__FILE__)
      !---Allocate storage for distributed solution, whose layout is set by the factorization
      IF(ASSOCIATED(self%dist%sol_loc))DEALLOCATE(self%dist%sol_loc,self%dist%isol_loc)
      self%dist%nsol=self%mumps_struct%info(23)
      ALLOCATE(self%dist%sol_loc(MAX(1,self%dist%nsol)),self%dist%isol_loc(MAX(1,self%dist%nsol)))
      self%dist%sol_map_valid=.FALSE.
#endif
    CASE("strumpack")
#ifdef HAVE_STRUMPACK_MPI
      mode=3
      IF(new_graph)mode=1
      CALL strumpack_dist_call(self,mode,rdummy,ierr)
      IF(ierr/=0)CALL oft_abort('Factorization failed (STRUMPACK)','lusolver_apply_dist',__FILE__)
#endif
  END SELECT
  self%refactor=.FALSE.
  self%update_graph=.FALSE.
END IF
!---Solve using locally-owned rows
NULLIFY(bvals)
CALL g%get_slice(bvals)
SELECT CASE(TRIM(self%package))
  CASE("superd")
#ifdef HAVE_SUPERLU_DIST
    mode=2
    nrhs=1
    ldb=MAX(1,self%dist%nloc)
    IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_DIST_SINGLE
      b_scale_loc=0.d0
      DO i=1,self%dist%nloc
        b_scale_loc=MAX(b_scale_loc,ABS(bvals(i)))
      END DO
      CALL MPI_Allreduce(b_scale_loc,b_scale,1,OFT_MPI_R8,MPI_MAX,self%dist%comm,ierr)
      ALLOCATE(bvals_r4(ldb))
      IF(b_scale>0.d0)THEN
        DO i=1,self%dist%nloc
          bvals_r4(i)=REAL(bvals(i)/b_scale,r4)
        END DO
        IF(self%dist%nloc==0)bvals_r4(1)=0.0_r4
      ELSE
        DO i=1,ldb
          bvals_r4(i)=0.0_r4
        END DO
      END IF
      CALL oft_superlu_dist_psgssvx(mode,self%dist%ng,self%dist%nnz,self%dist%nloc,self%dist%offset, &
        nrhs,self%dist%vals,self%a_scale,self%dist%lc,self%dist%kr,bvals_r4,ldb,self%superlu_struct%grid_handle, &
        self%superlu_struct%f_factors,self%iter_refine,self%row_perm,ierr)
      IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU-DIST FP32)','lusolver_apply_dist',__FILE__)
      IF(b_scale>0.d0)THEN
        sol_scale=b_scale/self%a_scale
        DO i=1,self%dist%nloc
          bvals(i)=REAL(bvals_r4(i),r8)*sol_scale
        END DO
      ELSE
        DO i=1,self%dist%nloc
          bvals(i)=0.d0
        END DO
      END IF
      DEALLOCATE(bvals_r4)
#endif
    ELSE
      CALL oft_superlu_dist_pdgssvx(mode,self%dist%ng,self%dist%nnz,self%dist%nloc,self%dist%offset, &
        nrhs,self%dist%vals,self%dist%lc,self%dist%kr,bvals,ldb,self%superlu_struct%grid_handle, &
        self%superlu_struct%f_factors,self%iter_refine,self%row_perm,ierr)
      IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU-DIST)','lusolver_apply_dist',__FILE__)
    END IF
#endif
  CASE("mumps")
#ifdef HAVE_MUMPS
    !---Solution is distributed by MUMPS and then sent to the owning processes
    self%mumps_struct%nrhs=1
    self%mumps_struct%nloc_rhs=self%dist%nloc
    self%mumps_struct%lrhs_loc=MAX(1,self%dist%nloc)
    self%mumps_struct%irhs_loc=>self%dist%rows
    self%mumps_struct%rhs_loc=>bvals
    self%mumps_struct%lsol_loc=MAX(1,self%dist%nsol)
    self%mumps_struct%sol_loc=>self%dist%sol_loc
    self%mumps_struct%isol_loc=>self%dist%isol_loc
    self%mumps_struct%job=3 ! Solve phase
    CALL dmumps(self%mumps_struct)
    IF(self%mumps_struct%infog(1)<0)CALL oft_abort('Solve failed (MUMPS)','lusolver_apply_dist',__FILE__)
    NULLIFY(self%mumps_struct%rhs_loc,self%mumps_struct%irhs_loc)
    NULLIFY(self%mumps_struct%sol_loc,self%mumps_struct%isol_loc)
    CALL lu_dist_sol_scatter(self%dist,bvals)
#endif
  CASE("strumpack")
#ifdef HAVE_STRUMPACK_MPI
    mode=2
    CALL strumpack_dist_call(self,mode,bvals,ierr)
    IF(ierr/=0)CALL oft_abort('Solve failed (STRUMPACK)','lusolver_apply_dist',__FILE__)
#endif
END SELECT
CALL u%restore_slice(bvals)
DEALLOCATE(bvals)
DEBUG_STACK_POP
#else
CALL oft_abort('Distributed solves require MPI','lusolver_apply_dist',__FILE__)
#endif
END SUBROUTINE lusolver_apply_dist
!------------------------------------------------------------------------------
!> Destroy distributed direct solver and deallocate all internal storage
!------------------------------------------------------------------------------
SUBROUTINE lusolver_delete_dist(self)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
#ifdef HAVE_MPI
INTEGER(i4) :: mode,nrhs,ldb,ierr,ivals(1)
REAL(r4) :: r4vals(1)
REAL(r8) :: rvals(1)
DEBUG_STACK_PUSH
!---Storage is owned by the package the solver was initialized with
SELECT CASE(TRIM(self%init_package))
#ifdef HAVE_SUPERLU_DIST
  CASE("superd")
    nrhs=0
    ldb=1
    IF(C_ASSOCIATED(self%superlu_struct%f_factors))THEN
      mode=4
      IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_DIST_SINGLE
        CALL oft_superlu_dist_psgssvx(mode,nrhs,nrhs,nrhs,nrhs,nrhs,rvals,1.d0,ivals,ivals,r4vals,ldb, &
          self%superlu_struct%grid_handle,self%superlu_struct%f_factors,self%iter_refine,self%row_perm,ierr)
#endif
      ELSE
        CALL oft_superlu_dist_pdgssvx(mode,nrhs,nrhs,nrhs,nrhs,nrhs,rvals,ivals,ivals,rvals,ldb, &
          self%superlu_struct%grid_handle,self%superlu_struct%f_factors,self%iter_refine,self%row_perm,ierr)
      END IF
      self%superlu_struct%f_factors=C_NULL_PTR
    END IF
    IF(C_ASSOCIATED(self%superlu_struct%grid_handle))THEN
      mode=2
      nrhs=1
      CALL oft_superlu_dist_slugrid(mode,self%dist%comm,nrhs,nrhs,self%superlu_struct%grid_handle,ierr)
      self%superlu_struct%grid_handle=C_NULL_PTR
    END IF
#endif
#ifdef HAVE_MUMPS
  CASE("mumps")
    self%mumps_struct%job = -2
    CALL dmumps(self%mumps_struct)
    NULLIFY(self%mumps_struct%irn_loc,self%mumps_struct%jcn_loc,self%mumps_struct%a_loc)
#endif
#ifdef HAVE_STRUMPACK_MPI
  CASE("strumpack")
    IF(C_ASSOCIATED(self%strumpack_struct%f_factors))THEN
      mode=4
      CALL strumpack_dist_call(self,mode,rvals,ierr)
    END IF
#endif
END SELECT
CALL MPI_Comm_free(self%dist%comm,ierr)
self%dist%comm=MPI_COMM_NULL
CALL lu_dist_delete(self%dist)
self%dist%active=.FALSE.
DEBUG_STACK_POP
#endif
END SUBROUTINE lusolver_delete_dist
#ifdef HAVE_STRUMPACK_MPI
!------------------------------------------------------------------------------
!> Call distributed STRUMPACK interface using stored row distribution and options
!------------------------------------------------------------------------------
SUBROUTINE strumpack_dist_call(self,mode,b,info)
CLASS(oft_lusolver), INTENT(inout) :: self !< Solver object
INTEGER(i4), INTENT(in) :: mode !< Operation (see @ref oft_strumpack_dist)
REAL(r8), INTENT(inout) :: b(*) !< Locally-owned rows of RHS -> overwritten with solution (`mode=2`)
INTEGER(i4), INTENT(out) :: info !< Solver return status (0 -> success)
INTEGER(i4) :: fcomm,idummy(1)
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: dist_rows
DEBUG_STACK_PUSH
#ifdef OFT_MPI_F08
fcomm=self%dist%comm%MPI_VAL
#else
fcomm=self%dist%comm
#endif
idummy=0
SELECT CASE(mode)
  CASE(1,3)
    !---Row distribution (first row on each process and total)
    ALLOCATE(dist_rows(oft_env%nprocs+1))
    dist_rows(1:oft_env%nprocs)=self%dist%displs
    dist_rows(oft_env%nprocs+1)=self%dist%ng
    CALL oft_strumpack_dist(mode,self%dist%ng,self%dist%nnz,self%dist%nloc,self%dist%vals, &
      self%dist%lc,self%dist%kr,dist_rows,b,fcomm, &
      self%strumpack_struct%f_factors,self%strumpack_struct%comp_type,self%strumpack_struct%comp_rel_tol, &
      self%strumpack_struct%comp_abs_tol,self%strumpack_struct%leaf_size,self%strumpack_struct%max_rank, &
      self%strumpack_struct%min_sep_size,MERGE(1,0,self%strumpack_struct%verbose),MERGE(1,0,LOGICAL(self%row_perm)),info)
    DEALLOCATE(dist_rows)
  CASE(2)
    CALL oft_strumpack_dist(mode,self%dist%ng,self%dist%nnz,self%dist%nloc,self%dist%vals, &
      self%dist%lc,self%dist%kr,idummy,b,fcomm, &
      self%strumpack_struct%f_factors,self%strumpack_struct%comp_type,self%strumpack_struct%comp_rel_tol, &
      self%strumpack_struct%comp_abs_tol,self%strumpack_struct%leaf_size,self%strumpack_struct%max_rank, &
      self%strumpack_struct%min_sep_size,MERGE(1,0,self%strumpack_struct%verbose),MERGE(1,0,LOGICAL(self%row_perm)),info)
  CASE DEFAULT
    CALL oft_strumpack_dist(mode,0,0,0,b,idummy,idummy,idummy,b,fcomm, &
      self%strumpack_struct%f_factors,self%strumpack_struct%comp_type,self%strumpack_struct%comp_rel_tol, &
      self%strumpack_struct%comp_abs_tol,self%strumpack_struct%leaf_size,self%strumpack_struct%max_rank, &
      self%strumpack_struct%min_sep_size,MERGE(1,0,self%strumpack_struct%verbose),MERGE(1,0,LOGICAL(self%row_perm)),info)
END SELECT
DEBUG_STACK_POP
END SUBROUTINE strumpack_dist_call
#endif
!------------------------------------------------------------------------------
!> Setup row-distributed representation of a native matrix
!!
!! Each process takes ownership of the rows corresponding to its locally-owned
!! vector entries, which are numbered contiguously in rank order. Contributions
!! to these rows from other processes (partial sums and couplings to entries not
!! present locally) are gathered from neighboring processes. The resulting
!! communication pattern is saved for value updates in @ref lu_dist_update.
!!
!! @note All communication uses the private communicator `self%comm`, which must be set
!------------------------------------------------------------------------------
SUBROUTINE lu_dist_setup(self,A,g)
TYPE(lu_dist_struc), INTENT(inout) :: self !< Distributed matrix structure
CLASS(oft_native_matrix), INTENT(in) :: A !< Native matrix
CLASS(oft_vector), INTENT(inout) :: g !< Vector defining row ownership and linkage
#ifdef HAVE_MPI
INTEGER(i4), PARAMETER :: tag_count = 7301, tag_pattern = 7302
INTEGER(i4) :: i,j,k,m,jp,jn,last_col,nlocal_cand,ncand,ierr
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: gind,owner,con_ind,nsend,nrecv,cand_row,cand_col, &
  cand_id,cand_dst,row_ptr,row_fill,sort_col
INTEGER(i8) :: ng8
REAL(r8), POINTER, DIMENSION(:) :: vtmp
CLASS(oft_vector), POINTER :: tmp_vec
TYPE(oft_1d_int), ALLOCATABLE, DIMENSION(:) :: send_ij,recv_ij
#ifdef OFT_MPI_F08
TYPE(mpi_request), ALLOCATABLE, DIMENSION(:) :: reqs
#else
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: reqs
#endif
DEBUG_STACK_PUSH
CALL lu_dist_delete(self)
IF(A%nr/=g%n)CALL oft_abort('Matrix and vector sizes do not match','lu_dist_setup',__FILE__)
!---Number locally-owned rows contiguously in rank order
self%nloc=g%nslice
ALLOCATE(self%counts(oft_env%nprocs),self%displs(oft_env%nprocs))
CALL MPI_Allgather(self%nloc,1,OFT_MPI_I4,self%counts,1,OFT_MPI_I4,self%comm,ierr)
ng8=SUM(INT(self%counts,8))
IF(ng8>INT(HUGE(self%ng),8))CALL oft_abort('Global system too large for 32-bit indexing', &
  'lu_dist_setup',__FILE__)
self%ng=INT(ng8,4)
self%displs(1)=0
DO i=2,oft_env%nprocs
  self%displs(i)=self%displs(i-1)+self%counts(i-1)
END DO
self%offset=self%displs(oft_env%rank+1)
ALLOCATE(self%rows(self%nloc))
DO i=1,self%nloc
  self%rows(i)=self%offset+i
END DO
!---Propagate global indices from owners to all local copies
ALLOCATE(vtmp(self%nloc))
vtmp=REAL(self%rows,8)
CALL g%new(tmp_vec)
CALL tmp_vec%restore_slice(vtmp)
DEALLOCATE(vtmp)
NULLIFY(vtmp)
CALL tmp_vec%get_local(vtmp)
CALL tmp_vec%delete
DEALLOCATE(tmp_vec)
ALLOCATE(gind(A%nr))
gind=NINT(vtmp,4)
DEALLOCATE(vtmp)
IF(ANY(gind<1).OR.ANY(gind>self%ng))CALL oft_abort('Invalid global row index','lu_dist_setup',__FILE__)
!---Determine owner of each local row
ALLOCATE(owner(A%nr))
DO i=1,A%nr
  owner(i)=lu_dist_owner(self%displs,gind(i))
END DO
!---Map neighboring ranks to connection index
self%nproc_con=g%stitch_info%nproc_con
ALLOCATE(self%proc_con(self%nproc_con))
ALLOCATE(con_ind(0:oft_env%nprocs-1))
con_ind=0
DO j=1,self%nproc_con
  self%proc_con(j)=g%stitch_info%proc_con(j)
  con_ind(self%proc_con(j))=j
END DO
!---Count entries in locally-owned rows and rows owned by each neighbor
ALLOCATE(nsend(self%nproc_con),nrecv(self%nproc_con))
nsend=0
nrecv=0
nlocal_cand=0
DO i=1,A%nr
  IF(owner(i)==oft_env%rank)THEN
    nlocal_cand=nlocal_cand+A%kr(i+1)-A%kr(i)
  ELSE
    j=con_ind(owner(i))
    IF(j==0)CALL oft_abort('Row owner is not a neighboring process','lu_dist_setup',__FILE__)
    nsend(j)=nsend(j)+A%kr(i+1)-A%kr(i)
  END IF
END DO
ALLOCATE(reqs(2*self%nproc_con))
DO j=1,self%nproc_con
  CALL MPI_Irecv(nrecv(j),1,OFT_MPI_I4,self%proc_con(j),tag_count,self%comm,reqs(j),ierr)
  CALL MPI_Isend(nsend(j),1,OFT_MPI_I4,self%proc_con(j),tag_count,self%comm, &
    reqs(self%nproc_con+j),ierr)
END DO
CALL MPI_Waitall(2*self%nproc_con,reqs,MPI_STATUSES_IGNORE,ierr)
!---Build candidate entries for locally-owned rows and send lists for other rows
ncand=nlocal_cand+SUM(nrecv)
ALLOCATE(cand_row(ncand),cand_col(ncand),self%loc_src(nlocal_cand))
ALLOCATE(self%send_map(self%nproc_con),send_ij(self%nproc_con))
DO j=1,self%nproc_con
  self%send_map(j)%n=nsend(j)
  ALLOCATE(self%send_map(j)%v(nsend(j)),send_ij(j)%v(2*nsend(j)))
END DO
nsend=0
k=0
DO i=1,A%nr
  IF(owner(i)==oft_env%rank)THEN
    DO m=A%kr(i),A%kr(i+1)-1
      k=k+1
      self%loc_src(k)=m
      cand_row(k)=gind(i)-self%offset
      cand_col(k)=gind(A%lc(m))
    END DO
  ELSE
    j=con_ind(owner(i))
    DO m=A%kr(i),A%kr(i+1)-1
      nsend(j)=nsend(j)+1
      self%send_map(j)%v(nsend(j))=m
      send_ij(j)%v(2*nsend(j)-1)=gind(i)
      send_ij(j)%v(2*nsend(j))=gind(A%lc(m))
    END DO
  END IF
END DO
DEALLOCATE(gind,owner,con_ind)
!---Exchange (row,column) pattern with neighbors
ALLOCATE(self%recv_map(self%nproc_con),recv_ij(self%nproc_con))
DO j=1,self%nproc_con
  self%recv_map(j)%n=nrecv(j)
  ALLOCATE(self%recv_map(j)%v(nrecv(j)),recv_ij(j)%v(2*nrecv(j)))
END DO
reqs=MPI_REQUEST_NULL
DO j=1,self%nproc_con
  IF(nrecv(j)>0)CALL MPI_Irecv(recv_ij(j)%v,2*nrecv(j),OFT_MPI_I4,self%proc_con(j),tag_pattern, &
    self%comm,reqs(j),ierr)
  IF(nsend(j)>0)CALL MPI_Isend(send_ij(j)%v,2*nsend(j),OFT_MPI_I4,self%proc_con(j),tag_pattern, &
    self%comm,reqs(self%nproc_con+j),ierr)
END DO
CALL MPI_Waitall(2*self%nproc_con,reqs,MPI_STATUSES_IGNORE,ierr)
DEALLOCATE(reqs)
k=nlocal_cand
DO j=1,self%nproc_con
  DO m=1,nrecv(j)
    k=k+1
    cand_row(k)=recv_ij(j)%v(2*m-1)-self%offset
    cand_col(k)=recv_ij(j)%v(2*m)
  END DO
  DEALLOCATE(send_ij(j)%v,recv_ij(j)%v)
END DO
DEALLOCATE(send_ij,recv_ij)
IF(ANY(cand_row<1).OR.ANY(cand_row>self%nloc))CALL oft_abort('Received entry for row not owned locally', &
  'lu_dist_setup',__FILE__)
!---Bucket candidates by row
ALLOCATE(row_ptr(self%nloc+1),row_fill(self%nloc),sort_col(ncand),cand_id(ncand),cand_dst(ncand))
row_ptr=0
DO k=1,ncand
  row_ptr(cand_row(k)+1)=row_ptr(cand_row(k)+1)+1
END DO
row_ptr(1)=1
DO i=1,self%nloc
  row_ptr(i+1)=row_ptr(i+1)+row_ptr(i)
END DO
row_fill=row_ptr(1:self%nloc)
DO k=1,ncand
  i=cand_row(k)
  sort_col(row_fill(i))=cand_col(k)
  cand_id(row_fill(i))=k
  row_fill(i)=row_fill(i)+1
END DO
DEALLOCATE(cand_row,cand_col,row_fill)
!---Sort columns in each row and merge duplicate entries
ALLOCATE(self%kr(self%nloc+1))
self%nnz=0
DO i=1,self%nloc
  jp=row_ptr(i)
  jn=row_ptr(i+1)-jp
  IF(jn>1)CALL sort_array(sort_col(jp:jp+jn-1),cand_id(jp:jp+jn-1),jn)
  self%kr(i)=self%nnz+1
  last_col=-1
  DO m=jp,jp+jn-1
    IF(sort_col(m)/=last_col)THEN
      self%nnz=self%nnz+1
      sort_col(self%nnz)=sort_col(m) ! Compact in place (nnz <= m)
      last_col=sort_col(m)
    END IF
    cand_dst(cand_id(m))=self%nnz
  END DO
END DO
self%kr(self%nloc+1)=self%nnz+1
ALLOCATE(self%lc(self%nnz),self%irn(self%nnz),self%vals(self%nnz))
self%lc=sort_col(1:self%nnz)
DO i=1,self%nloc
  self%irn(self%kr(i):self%kr(i+1)-1)=self%rows(i)
END DO
!---Save destinations for local and received values
ALLOCATE(self%loc_dst(nlocal_cand))
self%loc_dst=cand_dst(1:nlocal_cand)
k=nlocal_cand
DO j=1,self%nproc_con
  self%recv_map(j)%v=cand_dst(k+1:k+nrecv(j))
  k=k+nrecv(j)
END DO
DEALLOCATE(row_ptr,sort_col,cand_id,cand_dst,nsend,nrecv)
!---Save native matrix graph to detect changes in non-zero pattern
ALLOCATE(self%src_kr(A%nr+1),self%src_lc(A%nnz))
self%src_kr=A%kr(1:A%nr+1)
self%src_lc=A%lc(1:A%nnz)
DEBUG_STACK_POP
#endif
END SUBROUTINE lu_dist_setup
!------------------------------------------------------------------------------
!> Update values of row-distributed matrix from a native matrix
!!
!! Uses communication pattern constructed by @ref lu_dist_setup
!------------------------------------------------------------------------------
SUBROUTINE lu_dist_update(self,A)
TYPE(lu_dist_struc), INTENT(inout) :: self !< Distributed matrix structure
CLASS(oft_native_matrix), INTENT(in) :: A !< Native matrix
#ifdef HAVE_MPI
INTEGER(i4), PARAMETER :: tag_vals = 7303
INTEGER(i4) :: j,k,ierr
TYPE(oft_1d_real), ALLOCATABLE, DIMENSION(:) :: sbuf,rbuf
#ifdef OFT_MPI_F08
TYPE(mpi_request), ALLOCATABLE, DIMENSION(:) :: reqs
#else
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: reqs
#endif
DEBUG_STACK_PUSH
ALLOCATE(sbuf(self%nproc_con),rbuf(self%nproc_con),reqs(2*self%nproc_con))
reqs=MPI_REQUEST_NULL
DO j=1,self%nproc_con
  rbuf(j)%n=self%recv_map(j)%n
  ALLOCATE(rbuf(j)%v(rbuf(j)%n))
  IF(rbuf(j)%n>0)CALL MPI_Irecv(rbuf(j)%v,rbuf(j)%n,OFT_MPI_R8,self%proc_con(j),tag_vals, &
    self%comm,reqs(j),ierr)
END DO
DO j=1,self%nproc_con
  sbuf(j)%n=self%send_map(j)%n
  ALLOCATE(sbuf(j)%v(sbuf(j)%n))
  DO k=1,sbuf(j)%n
    sbuf(j)%v(k)=A%M(self%send_map(j)%v(k))
  END DO
  IF(sbuf(j)%n>0)CALL MPI_Isend(sbuf(j)%v,sbuf(j)%n,OFT_MPI_R8,self%proc_con(j),tag_vals, &
    self%comm,reqs(self%nproc_con+j),ierr)
END DO
!---Add local contributions (unstitched partial sums)
self%vals=0.d0
DO k=1,SIZE(self%loc_src)
  self%vals(self%loc_dst(k))=self%vals(self%loc_dst(k))+A%M(self%loc_src(k))
END DO
!---Add contributions from neighbors
CALL MPI_Waitall(2*self%nproc_con,reqs,MPI_STATUSES_IGNORE,ierr)
DO j=1,self%nproc_con
  DO k=1,rbuf(j)%n
    self%vals(self%recv_map(j)%v(k))=self%vals(self%recv_map(j)%v(k))+rbuf(j)%v(k)
  END DO
  DEALLOCATE(rbuf(j)%v,sbuf(j)%v)
END DO
DEALLOCATE(sbuf,rbuf,reqs)
DEBUG_STACK_POP
#endif
END SUBROUTINE lu_dist_update
!------------------------------------------------------------------------------
!> Get the process that owns a given global row
!------------------------------------------------------------------------------
PURE FUNCTION lu_dist_owner(displs,grow) RESULT(owner)
INTEGER(i4), INTENT(in) :: displs(:) !< Number of rows owned by lower ranks for each process [nprocs]
INTEGER(i4), INTENT(in) :: grow !< Global row index (1-based)
INTEGER(i4) :: owner !< Rank of owning process
INTEGER(i4) :: lo,hi,mid
lo=1
hi=SIZE(displs)
DO WHILE(lo<hi)
  mid=(lo+hi+1)/2
  IF(displs(mid)<grow)THEN
    lo=mid
  ELSE
    hi=mid-1
  END IF
END DO
owner=lo-1
END FUNCTION lu_dist_owner
!------------------------------------------------------------------------------
!> Check if the non-zero pattern of a native matrix differs from the one used in @ref lu_dist_setup
!!
!! @note Collective over `self%comm`; the result is true on all processes if the pattern
!! has changed on any process or setup has not been performed
!------------------------------------------------------------------------------
FUNCTION lu_dist_graph_changed(self,A) RESULT(changed)
TYPE(lu_dist_struc), INTENT(in) :: self !< Distributed matrix structure
CLASS(oft_native_matrix), INTENT(in) :: A !< Native matrix
LOGICAL :: changed !< Has the pattern changed?
#ifdef HAVE_MPI
LOGICAL :: changed_loc
INTEGER(i4) :: ierr
DEBUG_STACK_PUSH
changed_loc=.TRUE.
IF(ASSOCIATED(self%src_kr))THEN
  IF((SIZE(self%src_kr)==A%nr+1).AND.(SIZE(self%src_lc)==A%nnz))THEN
    changed_loc=ANY(self%src_kr/=A%kr(1:A%nr+1))
    IF(.NOT.changed_loc)changed_loc=ANY(self%src_lc/=A%lc(1:A%nnz))
  END IF
END IF
CALL MPI_Allreduce(changed_loc,changed,1,OFT_MPI_LOGICAL,MPI_LOR,self%comm,ierr)
DEBUG_STACK_POP
#else
changed=.TRUE.
#endif
END FUNCTION lu_dist_graph_changed
!------------------------------------------------------------------------------
!> Send entries of a distributed solution returned by the solver package to the owning processes
!!
!! The redistribution map is built on the first call after each factorization, once the global
!! indices of the returned entries (`isol_loc`) have been set by the solver package.
!------------------------------------------------------------------------------
SUBROUTINE lu_dist_sol_scatter(self,b)
TYPE(lu_dist_struc), INTENT(inout) :: self !< Distributed matrix structure
REAL(r8), INTENT(inout) :: b(:) !< Locally-owned rows of solution [nloc]
#ifdef HAVE_MPI
INTEGER(i4) :: i,k,ierr
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: dest,fill,isbuf,irbuf
REAL(r8), ALLOCATABLE, DIMENSION(:) :: sbuf,rbuf
DEBUG_STACK_PUSH
IF(.NOT.self%sol_map_valid)THEN
  CALL lu_dist_sol_map_delete(self)
  ALLOCATE(self%sol_perm(self%nsol),self%sol_ridx(self%nloc))
  ALLOCATE(self%sol_scounts(oft_env%nprocs),self%sol_sdispls(oft_env%nprocs))
  ALLOCATE(self%sol_rcounts(oft_env%nprocs),self%sol_rdispls(oft_env%nprocs))
  !---Order returned entries by owning process
  ALLOCATE(dest(self%nsol),fill(oft_env%nprocs))
  self%sol_scounts=0
  DO k=1,self%nsol
    dest(k)=lu_dist_owner(self%displs,self%isol_loc(k))+1
    self%sol_scounts(dest(k))=self%sol_scounts(dest(k))+1
  END DO
  self%sol_sdispls(1)=0
  DO i=2,oft_env%nprocs
    self%sol_sdispls(i)=self%sol_sdispls(i-1)+self%sol_scounts(i-1)
  END DO
  fill=self%sol_sdispls
  DO k=1,self%nsol
    fill(dest(k))=fill(dest(k))+1
    self%sol_perm(fill(dest(k)))=k
  END DO
  DEALLOCATE(dest,fill)
  !---Exchange global indices to map received entries to locally-owned rows
  CALL MPI_Alltoall(self%sol_scounts,1,OFT_MPI_I4,self%sol_rcounts,1,OFT_MPI_I4,self%comm,ierr)
  IF(SUM(self%sol_rcounts)/=self%nloc)CALL oft_abort('Incomplete distributed solution', &
    'lu_dist_sol_scatter',__FILE__)
  self%sol_rdispls(1)=0
  DO i=2,oft_env%nprocs
    self%sol_rdispls(i)=self%sol_rdispls(i-1)+self%sol_rcounts(i-1)
  END DO
  ALLOCATE(isbuf(MAX(1,self%nsol)),irbuf(MAX(1,self%nloc)))
  isbuf(1:self%nsol)=self%isol_loc(self%sol_perm)
  CALL MPI_Alltoallv(isbuf,self%sol_scounts,self%sol_sdispls,OFT_MPI_I4, &
    irbuf,self%sol_rcounts,self%sol_rdispls,OFT_MPI_I4,self%comm,ierr)
  self%sol_ridx=irbuf(1:self%nloc)-self%offset
  DEALLOCATE(isbuf,irbuf)
  IF(ANY(self%sol_ridx<1).OR.ANY(self%sol_ridx>self%nloc))CALL oft_abort( &
    'Received solution entry for row not owned locally','lu_dist_sol_scatter',__FILE__)
  self%sol_map_valid=.TRUE.
END IF
!---Send solution entries to owning processes
ALLOCATE(sbuf(MAX(1,self%nsol)),rbuf(MAX(1,self%nloc)))
sbuf(1:self%nsol)=self%sol_loc(self%sol_perm)
CALL MPI_Alltoallv(sbuf,self%sol_scounts,self%sol_sdispls,OFT_MPI_R8, &
  rbuf,self%sol_rcounts,self%sol_rdispls,OFT_MPI_R8,self%comm,ierr)
b(self%sol_ridx)=rbuf(1:self%nloc)
DEALLOCATE(sbuf,rbuf)
DEBUG_STACK_POP
#endif
END SUBROUTINE lu_dist_sol_scatter
!------------------------------------------------------------------------------
!> Deallocate solution redistribution map built by @ref lu_dist_sol_scatter
!------------------------------------------------------------------------------
SUBROUTINE lu_dist_sol_map_delete(self)
TYPE(lu_dist_struc), INTENT(inout) :: self !< Distributed matrix structure
IF(ASSOCIATED(self%sol_perm))DEALLOCATE(self%sol_perm)
IF(ASSOCIATED(self%sol_scounts))DEALLOCATE(self%sol_scounts)
IF(ASSOCIATED(self%sol_sdispls))DEALLOCATE(self%sol_sdispls)
IF(ASSOCIATED(self%sol_rcounts))DEALLOCATE(self%sol_rcounts)
IF(ASSOCIATED(self%sol_rdispls))DEALLOCATE(self%sol_rdispls)
IF(ASSOCIATED(self%sol_ridx))DEALLOCATE(self%sol_ridx)
self%sol_map_valid=.FALSE.
END SUBROUTINE lu_dist_sol_map_delete
!------------------------------------------------------------------------------
!> Deallocate internal storage for row-distributed matrix
!!
!! @note The private communicator is not freed
!------------------------------------------------------------------------------
SUBROUTINE lu_dist_delete(self)
TYPE(lu_dist_struc), INTENT(inout) :: self !< Distributed matrix structure
INTEGER(i4) :: j
IF(ASSOCIATED(self%proc_con))DEALLOCATE(self%proc_con)
IF(ASSOCIATED(self%counts))DEALLOCATE(self%counts)
IF(ASSOCIATED(self%displs))DEALLOCATE(self%displs)
IF(ASSOCIATED(self%rows))DEALLOCATE(self%rows)
IF(ASSOCIATED(self%kr))DEALLOCATE(self%kr)
IF(ASSOCIATED(self%lc))DEALLOCATE(self%lc)
IF(ASSOCIATED(self%irn))DEALLOCATE(self%irn)
IF(ASSOCIATED(self%vals))DEALLOCATE(self%vals)
IF(ASSOCIATED(self%loc_src))DEALLOCATE(self%loc_src)
IF(ASSOCIATED(self%loc_dst))DEALLOCATE(self%loc_dst)
IF(ASSOCIATED(self%send_map))THEN
  DO j=1,SIZE(self%send_map)
    IF(ASSOCIATED(self%send_map(j)%v))DEALLOCATE(self%send_map(j)%v)
  END DO
  DEALLOCATE(self%send_map)
END IF
IF(ASSOCIATED(self%recv_map))THEN
  DO j=1,SIZE(self%recv_map)
    IF(ASSOCIATED(self%recv_map(j)%v))DEALLOCATE(self%recv_map(j)%v)
  END DO
  DEALLOCATE(self%recv_map)
END IF
IF(ASSOCIATED(self%src_kr))DEALLOCATE(self%src_kr)
IF(ASSOCIATED(self%src_lc))DEALLOCATE(self%src_lc)
IF(ASSOCIATED(self%sol_loc))DEALLOCATE(self%sol_loc)
IF(ASSOCIATED(self%isol_loc))DEALLOCATE(self%isol_loc)
CALL lu_dist_sol_map_delete(self)
self%nsol=0
self%ng=0
self%nloc=0
self%offset=0
self%nnz=0
self%nproc_con=0
END SUBROUTINE lu_dist_delete
!------------------------------------------------------------------------------
!> Apply ILU preconditioner (approximate solve of the linear system)
!!
!! The factor storage is set up (symbolic setup) on first use, on
!! `update(full_update=.TRUE.)` and whenever the non-zero pattern or size of the
!! matrix changes; the factorization is redone after any call to `update`. For
!! "super" the symbolic setup is also redone when `col_perm` changes, and a copy of
!! a factored solver factors anew (the SuperLU factors cannot be shared).
!!
!! If the matrix contains redundant rows from periodicity, the locally-owned
!! submatrix is factored instead (see @ref lu_use_slice); it is rebuilt when the
!! matrix, or its non-zero pattern, is replaced.
!------------------------------------------------------------------------------
RECURSIVE SUBROUTINE ilusolver_apply(self,u,g)
CLASS(oft_ilusolver), INTENT(inout) :: self
CLASS(oft_vector), INTENT(inout) :: u !< Guess/Solution field
CLASS(oft_vector), INTENT(inout) :: g !< RHS/Residual field
!---
INTEGER(i4) :: i,j,ierr,nrhs
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:) :: mat_vals,uvals,gvals
REAL(r8), POINTER, DIMENSION(:) :: vtmp
REAL(r8), CONTIGUOUS, POINTER, DIMENSION(:,:) :: vals
CLASS(oft_native_matrix), POINTER :: A_native
CLASS(oft_matrix), POINTER :: A_tmp
CHARACTER(LEN=OFT_ERROR_SLEN) :: msg
DEBUG_STACK_PUSH
IF(TRIM(self%package)=='pardiso')self%package='mkl'
IF(oft_debug_print(3))WRITE(*,'(2X,3A,L1)')'Starting ILU solver: ',TRIM(self%package),' ',self%refactor
IF(.NOT.native_matrix_cast(A_native,self%A))CALL oft_abort('Native matrix required', &
  'ilusolver_apply',__FILE__)
IF(self%initialized.AND.(self%single_prec.NEQV.self%factor_single))CALL oft_abort( &
  'Cannot change single_prec after solver initialization; delete and reinitialize solver', &
  'ilusolver_apply',__FILE__)
!---Factor only locally-owned rows/columns if the matrix contains redundant rows (periodicity),
!---reinitializing for a new non-zero pattern or a replaced matrix (see @ref lusolver_apply).
!---The submatrix holds a reference to the pattern it was extracted from, so comparing the
!---pattern pointers detects a changed structure of the parent.
IF(self%initialized.AND.ASSOCIATED(self%A_slice))THEN
  IF((self%refactor.AND.self%update_graph).OR.(.NOT.ASSOCIATED(self%A_slice%parent,A_native)) &
    .OR.(.NOT.ASSOCIATED(self%A_slice%parent_pattern,A_native%pattern)))THEN
    A_tmp=>self%A
    CALL self%delete
    self%A=>A_tmp
  END IF
END IF
IF(.NOT.self%initialized)THEN
  IF(lu_use_slice(A_native,g))CALL lu_slice_setup(self%A_slice,A_native,u)
ELSE IF(ASSOCIATED(self%A_slice).AND.self%refactor)THEN
  CALL lu_slice_update(self%A_slice)
END IF
IF(ASSOCIATED(self%A_slice))THEN
  IF(self%nrhs>1)CALL oft_abort('Multiple RHS not supported with redundant (periodic) rows', &
    'ilusolver_apply',__FILE__)
  A_native=>self%A_slice
END IF
!---Check package, on initialization and when it was changed since the current setup
!---(the symbolic setup is then redone, freeing the storage of the previous package)
IF((.NOT.self%initialized).OR.(TRIM(self%package)/=TRIM(self%setup_package)))THEN
  IF(.NOT.self%initialized)self%factor_single=self%single_prec
  SELECT CASE(TRIM(self%package))
    CASE("native")
      ! Nothing to do
    CASE("mkl")
#if !defined(HAVE_MKL)
      CALL oft_abort('OFT not compiled with MKL-PARDISO','ilusolver_apply',__FILE__)
#else
      IF(self%factor_single)CALL oft_abort('Single-precision (FP32) not supported for MKL ILU0', &
        'ilusolver_apply',__FILE__)
#endif
    CASE("super")
#if !defined(HAVE_SUPERLU)
      CALL oft_abort('OFT not compiled with SuperLU (required by ILU package "super")', &
        'ilusolver_apply',__FILE__)
#elif !defined(HAVE_SUPERLU_SINGLE)
      IF(self%factor_single)CALL oft_abort('Single-precision (FP32) not available in compiled SuperLU', &
        'ilusolver_apply',__FILE__)
#endif
    CASE DEFAULT
      CALL oft_abort('Unknown ILU package','ilusolver_apply', __FILE__)
  END SELECT
  self%setup_package=self%package
  self%update_graph=.TRUE.
  self%initialized=.TRUE.
END IF
#ifdef HAVE_MKL
IF(TRIM(self%package)=='mkl')THEN
  !---Factors created by another solver (this one is a copy): factor anew
  IF(.NOT.ilu_mkl_owned(self%mkl_ilu))THEN
    self%mkl_ilu%f_factors=C_NULL_PTR
    self%mkl_ilu%owner=C_NULL_PTR
    self%refactor=.TRUE.
  END IF
END IF
#endif
#ifdef HAVE_SUPERLU
IF(TRIM(self%package)=='super')THEN
  !---Factors created by another solver (this one is a copy): factor anew
  IF(.NOT.ilu_superlu_owned(self%superlu_ilu))THEN
    self%superlu_ilu%f_factors=C_NULL_PTR
    self%superlu_ilu%owner=C_NULL_PTR
    self%refactor=.TRUE.
  END IF
  !---Column ordering is part of the symbolic setup
  IF(self%col_perm/=self%superlu_ilu%col_perm)self%update_graph=.TRUE.
END IF
#endif
!---Symbolic setup for a new matrix structure
IF(self%update_graph.OR.(.NOT.lu_key_matches(self%sym_key,A_native)))THEN
  IF(TRIM(self%package)=='super')THEN
    IF(A_native%nr/=A_native%nc)CALL oft_abort('ILU requires a square matrix','ilusolver_apply',__FILE__)
  ELSE
    CALL ilu_check_structure(A_native)
  END IF
  !---Storage of all packages (sized for the previous structure, or left by a previous package)
  CALL ilu_free_storage(self)
  SELECT CASE(TRIM(self%package))
    CASE("native")
      IF(self%factor_single)THEN
        ALLOCATE(self%native_struct%fac_r4(A_native%nnz))
      ELSE
        ALLOCATE(self%native_struct%fac(A_native%nnz))
      END IF
      IF(ASSOCIATED(A_native%pattern))THEN
        self%native_struct%pdloc=>native_pattern_diag(A_native%pattern)
      ELSE
        ALLOCATE(self%native_struct%dloc(A_native%nr))
        DO i=1,A_native%nr
          DO j=A_native%kr(i),A_native%kr(i+1)-1
            IF(A_native%lc(j)==i)self%native_struct%dloc(i)=j
          END DO
        END DO
      END IF
      !---Level schedules, only where the threaded solve can be used
      IF(self%threaded.AND.(omp_get_max_threads()>1).AND.(.NOT.omp_in_parallel()))THEN
        IF(ASSOCIATED(A_native%pattern))THEN
          self%native_struct%psched=>native_pattern_ilu_sched(A_native%pattern)
        ELSE
          ALLOCATE(self%native_struct%sched(1))
          CALL native_ilu_sched_build(A_native%nr,A_native%kr,A_native%lc,self%native_struct%sched(1))
        END IF
        IF(oft_debug_print(2))THEN
          WRITE(*,'(2X,A,I0,A,I0,A)')'ILU(0) level schedules (',A_native%nr,' rows, ',A_native%nnz,' non-zeros):'
          IF(ASSOCIATED(self%native_struct%psched))THEN
            CALL native_ilu_sched_stats(self%native_struct%psched,'    ')
          ELSE
            CALL native_ilu_sched_stats(self%native_struct%sched(1),'    ')
          END IF
        END IF
      END IF
    CASE("mkl")
      ! Factor storage is (re)allocated by the factorization
    CASE("super")
#ifdef HAVE_SUPERLU
      !---Full factorization (new column ordering) with new 0-based index copies. Explicit
      !   loops: array expressions such as `A_native%kr-1` may be evaluated in stack
      !   temporaries of the size of the matrix, which can overflow the stack of OpenMP
      !   threads (block sub-solvers are factored in parallel), eg. with Intel compilers
      ALLOCATE(self%superlu_ilu%kr(A_native%nr+1))
      ALLOCATE(self%superlu_ilu%lc(A_native%nnz))
      DO i=1,A_native%nr+1
        self%superlu_ilu%kr(i)=A_native%kr(i)-1
      END DO
      DO i=1,A_native%nnz
        self%superlu_ilu%lc(i)=A_native%lc(i)-1
      END DO
      self%superlu_ilu%col_perm=self%col_perm
#endif
  END SELECT
  CALL lu_key_set(self%sym_key,A_native)
  self%update_graph=.FALSE.
  self%refactor=.TRUE.
END IF
!---Numerical factorization
CALL lu_get_values(A_native,self%full_local.AND.(.NOT.ASSOCIATED(self%A_slice)),self%refactor, &
  mat_vals,'ilusolver_apply')
IF(self%refactor)THEN
  IF(self%factor_single)THEN
    !---Scale matrix to unit maximum magnitude for the FP32 conversion
    self%a_scale=0.d0
    DO i=1,A_native%nnz
      self%a_scale=MAX(self%a_scale,ABS(mat_vals(i)))
    END DO
    IF(self%a_scale==0.d0)self%a_scale=1.d0
  END IF
  SELECT CASE(TRIM(self%package))
    CASE("native")
      IF(.NOT.self%threaded)THEN
        CALL ilu_native_factor(self,A_native,mat_vals,ierr)
      ELSE IF(ASSOCIATED(self%native_struct%psched))THEN
        CALL ilu_native_factor(self,A_native,mat_vals,ierr,self%native_struct%psched)
      ELSE IF(ALLOCATED(self%native_struct%sched))THEN
        CALL ilu_native_factor(self,A_native,mat_vals,ierr,self%native_struct%sched(1))
      ELSE
        CALL ilu_native_factor(self,A_native,mat_vals,ierr)
      END IF
      IF(ierr/=0)THEN
        IF(ierr>0)THEN
          WRITE(msg,'(A,I0,A)')'Zero pivot in row ',ierr,' (try increasing "pivot_tol" or "diag_shift")'
        ELSE
          WRITE(msg,'(A,I0)')'Non-finite pivot in row ',-ierr
        END IF
        CALL oft_abort(msg,'ilusolver_apply',__FILE__)
      END IF
      IF(self%npivot_replaced>0)CALL ilu_pivot_warning('ILU(0): replaced ',' small pivot(s) of ', &
        self%npivot_replaced,A_native%nr)
      self%nnz_factor=A_native%nnz
    CASE("mkl")
#ifdef HAVE_MKL
      ALLOCATE(vtmp(A_native%nr)) ! RHS argument (not used by the factorization)
      ierr=0
      CALL oft_mkl_ilu(1,A_native%nr,A_native%nnz,mat_vals,A_native%lc, &
        A_native%kr,vtmp,self%mkl_ilu%f_factors,ierr)
      DEALLOCATE(vtmp)
      CALL ilu_mkl_claim(self%mkl_ilu)
      IF(ierr/=0)THEN
        WRITE(msg,'(A,I0,A)')'Factorization failed (MKL error ',ierr,')'
        CALL oft_abort(msg,'ilusolver_apply',__FILE__)
      END IF
      self%nnz_factor=A_native%nnz
#endif
    CASE("super")
#ifdef HAVE_SUPERLU
      CALL ilu_superlu_factor(self,A_native,mat_vals)
#endif
  END SELECT
  self%refactor=.FALSE.
END IF
!---Approximate solve
IF(self%nrhs>1)THEN
  IF(.NOT.ASSOCIATED(self%sec_rhs))CALL oft_abort('Additional RHS storage ("sec_rhs") not set', &
    'ilusolver_apply',__FILE__)
  nrhs=self%nrhs
  ALLOCATE(vals(A_native%nr,nrhs))
  vtmp=>vals(:,1)
  CALL g%get_local(vtmp)
  !---Explicit loops for copies between pointer arrays (see the index copies above)
  DO i=2,nrhs
    DO j=1,A_native%nr
      vals(j,i)=self%sec_rhs(j,i-1)
    END DO
  END DO
  CALL ilusolver_solve(self,A_native,nrhs,vals)
  CALL u%restore_local(vals(:,1))
  DO i=2,nrhs
    DO j=1,A_native%nr
      self%sec_rhs(j,i-1)=vals(j,i)
    END DO
  END DO
  DEALLOCATE(vals)
ELSE IF(ASSOCIATED(self%A_slice))THEN
  !---Solve for the locally-owned entries only
  ALLOCATE(vals(A_native%nr,1))
  vtmp=>vals(:,1)
  CALL g%get_slice(vtmp)
  CALL ilusolver_solve(self,A_native,1,vals)
  CALL u%restore_slice(vals(:,1))
  DEALLOCATE(vals)
ELSE
  !---Solve in place in the local values of u (no copies for native vectors)
  NULLIFY(uvals,gvals)
  CALL g%borrow_local(gvals,OFT_ACCESS_READ)
  CALL u%borrow_local(uvals,OFT_ACCESS_WRITE)
  DO i=1,A_native%nr
    uvals(i)=gvals(i)
  END DO
  CALL g%release_local(gvals,OFT_ACCESS_READ,sync=.FALSE.)
  vals(1:A_native%nr,1:1)=>uvals
  CALL ilusolver_solve(self,A_native,1,vals)
  CALL u%release_local(uvals,OFT_ACCESS_WRITE,sync=.TRUE.)
END IF
DEBUG_STACK_POP
END SUBROUTINE ilusolver_apply
!------------------------------------------------------------------------------
!> Approximate solve with existing ILU factors (in place)
!!
!! The factors must be current for `A_native` (checked by the caller with the
!! symbolic key). Multiple right hand sides are solved one at a time, except for
!! "super", which solves them together.
!!
!! With single-precision factors (`single_prec`, "native" and "super") each right
!! hand side is scaled to unit maximum magnitude and converted to FP32 for the solve,
!! and the solution is scaled back with the matrix scale factor of the factorization.
!------------------------------------------------------------------------------
SUBROUTINE ilusolver_solve(self,A_native,nrhs,x)
CLASS(oft_ilusolver), INTENT(inout) :: self
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Factored matrix
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
REAL(r8), INTENT(inout) :: x(A_native%nr,nrhs) !< Input: RHS, Output: Solution
INTEGER(i4) :: i,j,ierr
REAL(r8) :: b_scale,sol_scale
REAL(r4), ALLOCATABLE, DIMENSION(:) :: x_r4
CHARACTER(LEN=OFT_ERROR_SLEN) :: msg
SELECT CASE(TRIM(self%package))
  CASE("native")
    IF(self%factor_single)THEN
      ALLOCATE(x_r4(A_native%nr))
      DO i=1,nrhs
        b_scale=0.d0
        DO j=1,A_native%nr
          b_scale=MAX(b_scale,ABS(x(j,i)))
        END DO
        IF(b_scale>0.d0)THEN
          DO j=1,A_native%nr
            x_r4(j)=REAL(x(j,i)/b_scale,r4)
          END DO
          IF(.NOT.(self%threaded.AND.ALLOCATED(self%native_struct%sfac_r4)))THEN
            CALL ilu_native_solve_r4(self%native_struct,A_native,x_r4)
          ELSE IF(ASSOCIATED(self%native_struct%psched))THEN
            CALL ilu_native_solve_r4(self%native_struct,A_native,x_r4,self%native_struct%psched)
          ELSE IF(ALLOCATED(self%native_struct%sched))THEN
            CALL ilu_native_solve_r4(self%native_struct,A_native,x_r4,self%native_struct%sched(1))
          ELSE
            CALL ilu_native_solve_r4(self%native_struct,A_native,x_r4)
          END IF
          sol_scale=b_scale/self%a_scale
          DO j=1,A_native%nr
            x(j,i)=REAL(x_r4(j),r8)*sol_scale
          END DO
        ELSE
          DO j=1,A_native%nr
            x(j,i)=0.d0
          END DO
        END IF
      END DO
      DEALLOCATE(x_r4)
    ELSE
      DO i=1,nrhs
        IF(.NOT.(self%threaded.AND.ALLOCATED(self%native_struct%sfac)))THEN
          CALL ilu_native_solve(self%native_struct,A_native,x(:,i))
        ELSE IF(ASSOCIATED(self%native_struct%psched))THEN
          CALL ilu_native_solve(self%native_struct,A_native,x(:,i),self%native_struct%psched)
        ELSE IF(ALLOCATED(self%native_struct%sched))THEN
          CALL ilu_native_solve(self%native_struct,A_native,x(:,i),self%native_struct%sched(1))
        ELSE
          CALL ilu_native_solve(self%native_struct,A_native,x(:,i))
        END IF
      END DO
    END IF
  CASE("mkl")
#ifdef HAVE_MKL
    DO i=1,nrhs
      ierr=0
      CALL oft_mkl_ilu(2,A_native%nr,A_native%nnz,A_native%M,A_native%lc, &
        A_native%kr,x(:,i),self%mkl_ilu%f_factors,ierr)
      IF(ierr/=0)THEN
        WRITE(msg,'(A,I0,A)')'Solve failed (MKL error ',ierr,')'
        CALL oft_abort(msg,'ilusolver_solve',__FILE__)
      END IF
    END DO
#endif
  CASE("super")
#ifdef HAVE_SUPERLU
    CALL ilu_superlu_solve(self%superlu_ilu,A_native%nr,nrhs,x,self%a_scale)
#endif
  CASE DEFAULT
    CALL oft_abort('Unknown factorization package','ilusolver_solve',__FILE__)
END SELECT
END SUBROUTINE ilusolver_solve
!------------------------------------------------------------------------------
!> Native ILU(0) factorization with the diagonal index of the solver, and the reordered
!! factor copy when the threaded solve is used with the given schedules
!!
!! With `single_prec` the factors are computed in single precision from the matrix
!! values divided by the solver's scale factor (set by the caller).
!------------------------------------------------------------------------------
SUBROUTINE ilu_native_factor(self,A_native,mat_vals,ierr,sched)
CLASS(oft_ilusolver), INTENT(inout) :: self
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
REAL(r8), CONTIGUOUS, INTENT(in) :: mat_vals(:) !< Values to factor [nnz]
INTEGER(i4), INTENT(out) :: ierr !< Error flag from @ref oft_native_kernels::nk_ilu0_factor "nk_ilu0_factor"
TYPE(native_ilu_sched), OPTIONAL, INTENT(in) :: sched !< Level schedules of the threaded solve (optional)
LOGICAL :: use_sched
IF(self%factor_single)THEN
  IF(ASSOCIATED(self%native_struct%pdloc))THEN
    CALL nk_ilu0_factor(A_native%nr,A_native%kr,A_native%lc,self%native_struct%pdloc,mat_vals, &
      self%pivot_tol,self%diag_shift,self%native_struct%fac_r4,self%npivot_replaced,ierr,self%a_scale)
  ELSE
    CALL nk_ilu0_factor(A_native%nr,A_native%kr,A_native%lc,self%native_struct%dloc,mat_vals, &
      self%pivot_tol,self%diag_shift,self%native_struct%fac_r4,self%npivot_replaced,ierr,self%a_scale)
  END IF
ELSE
  IF(ASSOCIATED(self%native_struct%pdloc))THEN
    CALL nk_ilu0_factor(A_native%nr,A_native%kr,A_native%lc,self%native_struct%pdloc,mat_vals, &
      self%pivot_tol,self%diag_shift,self%native_struct%fac,self%npivot_replaced,ierr)
  ELSE
    CALL nk_ilu0_factor(A_native%nr,A_native%kr,A_native%lc,self%native_struct%dloc,mat_vals, &
      self%pivot_tol,self%diag_shift,self%native_struct%fac,self%npivot_replaced,ierr)
  END IF
END IF
!---Reordered copy of the factors, only while the threaded solve is used
use_sched=.FALSE.
IF(PRESENT(sched))use_sched=(ierr==0).AND.native_ilu_sched_active(sched,A_native%nr)
IF(.NOT.use_sched)THEN
  IF(ALLOCATED(self%native_struct%sfac))DEALLOCATE(self%native_struct%sfac)
  IF(ALLOCATED(self%native_struct%sfac_r4))DEALLOCATE(self%native_struct%sfac_r4)
ELSE IF(self%factor_single)THEN
  IF(.NOT.ALLOCATED(self%native_struct%sfac_r4))ALLOCATE(self%native_struct%sfac_r4(A_native%nnz))
  IF(ASSOCIATED(self%native_struct%pdloc))THEN
    CALL nk_ilu0_sched_values(A_native%nr,A_native%kr,self%native_struct%pdloc, &
      self%native_struct%fac_r4,sched,self%native_struct%sfac_r4)
  ELSE
    CALL nk_ilu0_sched_values(A_native%nr,A_native%kr,self%native_struct%dloc, &
      self%native_struct%fac_r4,sched,self%native_struct%sfac_r4)
  END IF
ELSE
  IF(.NOT.ALLOCATED(self%native_struct%sfac))ALLOCATE(self%native_struct%sfac(A_native%nnz))
  IF(ASSOCIATED(self%native_struct%pdloc))THEN
    CALL nk_ilu0_sched_values(A_native%nr,A_native%kr,self%native_struct%pdloc, &
      self%native_struct%fac,sched,self%native_struct%sfac)
  ELSE
    CALL nk_ilu0_sched_values(A_native%nr,A_native%kr,self%native_struct%dloc, &
      self%native_struct%fac,sched,self%native_struct%sfac)
  END IF
END IF
END SUBROUTINE ilu_native_factor
!------------------------------------------------------------------------------
!> Native ILU(0) solve with the diagonal index of the solver (and optional schedules)
!------------------------------------------------------------------------------
SUBROUTINE ilu_native_solve(nstruct,A_native,x,sched)
TYPE(native_ilu_struc), INTENT(in) :: nstruct !< Native ILU(0) storage
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Factored matrix
REAL(r8), INTENT(inout) :: x(A_native%nr) !< Input: RHS, Output: Solution
TYPE(native_ilu_sched), OPTIONAL, INTENT(in) :: sched !< Level schedules (optional, requires `nstruct%sfac`)
IF(PRESENT(sched))THEN
  IF(ASSOCIATED(nstruct%pdloc))THEN
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%pdloc,nstruct%fac,x,sched,nstruct%sfac)
  ELSE
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%dloc,nstruct%fac,x,sched,nstruct%sfac)
  END IF
ELSE
  IF(ASSOCIATED(nstruct%pdloc))THEN
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%pdloc,nstruct%fac,x)
  ELSE
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%dloc,nstruct%fac,x)
  END IF
END IF
END SUBROUTINE ilu_native_solve
!------------------------------------------------------------------------------
!> Native ILU(0) solve with single-precision factors (see @ref ilu_native_solve)
!------------------------------------------------------------------------------
SUBROUTINE ilu_native_solve_r4(nstruct,A_native,x,sched)
TYPE(native_ilu_struc), INTENT(in) :: nstruct !< Native ILU(0) storage
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Factored matrix
REAL(r4), INTENT(inout) :: x(A_native%nr) !< Input: scaled RHS, Output: scaled solution
TYPE(native_ilu_sched), OPTIONAL, INTENT(in) :: sched !< Level schedules (optional, requires `nstruct%sfac_r4`)
IF(PRESENT(sched))THEN
  IF(ASSOCIATED(nstruct%pdloc))THEN
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%pdloc,nstruct%fac_r4,x,sched,nstruct%sfac_r4)
  ELSE
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%dloc,nstruct%fac_r4,x,sched,nstruct%sfac_r4)
  END IF
ELSE
  IF(ASSOCIATED(nstruct%pdloc))THEN
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%pdloc,nstruct%fac_r4,x)
  ELSE
    CALL nk_ilu0_solve(A_native%nr,A_native%kr,A_native%lc,nstruct%dloc,nstruct%fac_r4,x)
  END IF
END IF
END SUBROUTINE ilu_native_solve_r4
!------------------------------------------------------------------------------
!> Free the factor storage of all ILU packages
!!
!! Each package frees only what it allocated, and factors created by another solver
!! (this one is a copy) are dropped without being freed (see @ref superlu_ilu_struc
!! and @ref mkl_ilu_struc), so this is safe whichever package was used last.
!------------------------------------------------------------------------------
SUBROUTINE ilu_free_storage(self)
CLASS(oft_ilusolver), INTENT(inout) :: self
CALL ilu_native_free(self%native_struct)
#ifdef HAVE_MKL
CALL ilusolver_mkl_free(self)
#endif
#ifdef HAVE_SUPERLU
CALL ilu_superlu_free(self%superlu_ilu)
#endif
END SUBROUTINE ilu_free_storage
!------------------------------------------------------------------------------
!> Free native ILU(0) factor storage
!------------------------------------------------------------------------------
SUBROUTINE ilu_native_free(nstruct)
TYPE(native_ilu_struc), INTENT(inout) :: nstruct !< Native ILU(0) storage
IF(ALLOCATED(nstruct%fac))DEALLOCATE(nstruct%fac)
IF(ALLOCATED(nstruct%fac_r4))DEALLOCATE(nstruct%fac_r4)
IF(ALLOCATED(nstruct%dloc))DEALLOCATE(nstruct%dloc)
IF(ALLOCATED(nstruct%sfac))DEALLOCATE(nstruct%sfac)
IF(ALLOCATED(nstruct%sfac_r4))DEALLOCATE(nstruct%sfac_r4)
NULLIFY(nstruct%pdloc)
IF(ALLOCATED(nstruct%sched))THEN
  CALL native_ilu_sched_free(nstruct%sched(1))
  DEALLOCATE(nstruct%sched)
END IF
NULLIFY(nstruct%psched)
END SUBROUTINE ilu_native_free
#ifdef HAVE_MKL
!------------------------------------------------------------------------------
!> Free MKL ILU(0) factor storage
!------------------------------------------------------------------------------
SUBROUTINE ilusolver_mkl_free(self)
CLASS(oft_ilusolver), INTENT(inout) :: self
INTEGER(i4) :: ierr,ivals(2)
REAL(r8) :: rvals(1)
!---Factors of another solver (this one is a copy) are only dropped
IF(c_associated(self%mkl_ilu%f_factors).AND.ilu_mkl_owned(self%mkl_ilu))THEN
  ivals=0; rvals=0.d0; ierr=0
  CALL oft_mkl_ilu(3,1,1,rvals,ivals,ivals,rvals,self%mkl_ilu%f_factors,ierr)
END IF
self%mkl_ilu%f_factors=C_NULL_PTR
self%mkl_ilu%owner=C_NULL_PTR
END SUBROUTINE ilusolver_mkl_free
!------------------------------------------------------------------------------
!> Are the MKL ILU(0) factors of a structure owned by it (see @ref mkl_ilu_struc)?
!!
!! @result Factors owned (or none)?
!------------------------------------------------------------------------------
FUNCTION ilu_mkl_owned(mstruct) RESULT(owned)
TYPE(mkl_ilu_struc), TARGET, INTENT(in) :: mstruct !< MKL ILU(0) information
LOGICAL :: owned
owned=.TRUE.
IF(.NOT.c_associated(mstruct%f_factors))RETURN
owned=c_associated(mstruct%owner,C_LOC(mstruct))
END FUNCTION ilu_mkl_owned
!------------------------------------------------------------------------------
!> Record a structure as the owner of its MKL ILU(0) factors (if any)
!------------------------------------------------------------------------------
SUBROUTINE ilu_mkl_claim(mstruct)
TYPE(mkl_ilu_struc), TARGET, INTENT(inout) :: mstruct !< MKL ILU(0) information
IF(c_associated(mstruct%f_factors))THEN
  mstruct%owner=C_LOC(mstruct)
ELSE
  mstruct%owner=C_NULL_PTR
END IF
END SUBROUTINE ilu_mkl_claim
#endif
#ifdef HAVE_SUPERLU
!------------------------------------------------------------------------------
!> Check the options of the "super" ILU package (before each factorization)
!------------------------------------------------------------------------------
SUBROUTINE ilu_superlu_check_options(self)
CLASS(oft_ilusolver), INTENT(in) :: self
IF(self%drop_tol<0.d0)CALL oft_abort('"drop_tol" must be non-negative','ilu_superlu_check_options',__FILE__)
IF(self%fill_factor<=0.d0)CALL oft_abort('"fill_factor" must be positive','ilu_superlu_check_options',__FILE__)
IF(self%fill_tol<0.d0)CALL oft_abort('"fill_tol" must be non-negative','ilu_superlu_check_options',__FILE__)
IF((self%pivot_thresh<0.d0).OR.(self%pivot_thresh>1.d0))CALL oft_abort('"pivot_thresh" must be in [0,1]', &
  'ilu_superlu_check_options',__FILE__)
IF((self%milu<0).OR.(self%milu>3))CALL oft_abort('"milu" must be 0, 1, 2 or 3','ilu_superlu_check_options',__FILE__)
IF((self%col_perm<-1).OR.(self%col_perm>3))CALL oft_abort('"col_perm" must be -1, 0, 1, 2 or 3', &
  'ilu_superlu_check_options',__FILE__)
END SUBROUTINE ilu_superlu_check_options
!------------------------------------------------------------------------------
!> Check if the SuperLU factors of a structure were created by it (or there are none)
!!
!! A copy of a structure (eg. by `ALLOCATE(..., source=)` or intrinsic assignment)
!! holds the factor handle of the original, which it must neither use nor free.
!!
!! @result Factors owned (or none)?
!------------------------------------------------------------------------------
FUNCTION ilu_superlu_owned(sstruct) RESULT(owned)
TYPE(superlu_ilu_struc), TARGET, INTENT(in) :: sstruct !< SuperLU ILU information
LOGICAL :: owned
owned=.TRUE.
IF(.NOT.c_associated(sstruct%f_factors))RETURN
owned=c_associated(sstruct%owner,C_LOC(sstruct))
END FUNCTION ilu_superlu_owned
!------------------------------------------------------------------------------
!> Record a structure as the owner of its SuperLU factors (if any)
!------------------------------------------------------------------------------
SUBROUTINE ilu_superlu_claim(sstruct)
TYPE(superlu_ilu_struc), TARGET, INTENT(inout) :: sstruct !< SuperLU ILU information
IF(c_associated(sstruct%f_factors))THEN
  sstruct%owner=C_LOC(sstruct)
ELSE
  sstruct%owner=C_NULL_PTR
END IF
END SUBROUTINE ilu_superlu_claim
!------------------------------------------------------------------------------
!> SuperLU ILUTP factorization: full factorization if there are no factors, otherwise
!! a refactorization reusing the column permutation and elimination tree
!!
!! With `single_prec` the factorization is computed in single precision (`sgsitrf`)
!! from the matrix values divided by the solver's scale factor (set by the caller).
!! Factors of the other precision (never expected, as the precision is fixed while
!! the solver is initialized) are freed and a full factorization is done.
!!
!! Aborts on invalid options or a failed factorization, and warns (once per process)
!! when zero pivots were replaced.
!------------------------------------------------------------------------------
SUBROUTINE ilu_superlu_factor(self,A_native,mat_vals)
CLASS(oft_ilusolver), INTENT(inout) :: self !< Solver
CLASS(oft_native_matrix), INTENT(in) :: A_native !< Matrix to factor
REAL(r8), CONTIGUOUS, INTENT(in) :: mat_vals(:) !< Values to factor [nnz]
INTEGER(c_int) :: mode,ierr
INTEGER(i4) :: i
INTEGER(c_int64_t) :: nnz_lu
REAL(c_double) :: rdum(1)
REAL(c_float) :: r4dum(1)
REAL(c_float), ALLOCATABLE, DIMENSION(:) :: vals_r4
CHARACTER(LEN=OFT_ERROR_SLEN) :: msg
CALL ilu_superlu_check_options(self)
IF(c_associated(self%superlu_ilu%f_factors).AND.(self%superlu_ilu%single.NEQV.self%factor_single))THEN
  CALL ilu_superlu_free_factors(self%superlu_ilu)
END IF
mode=3
IF(.NOT.c_associated(self%superlu_ilu%f_factors))mode=1
IF(self%factor_single)THEN
#ifdef HAVE_SUPERLU_SINGLE
  !---Scaled FP32 copy of the values (only needed during the factorization)
  ALLOCATE(vals_r4(A_native%nnz))
  DO i=1,A_native%nnz
    vals_r4(i)=REAL(mat_vals(i)/self%a_scale,c_float)
  END DO
  r4dum=0.0_c_float
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp critical (superlu_solve)
#endif
  CALL oft_superlu_sgsisx(mode,A_native%nr,A_native%nnz,0,vals_r4,self%superlu_ilu%lc, &
    self%superlu_ilu%kr,r4dum,1,self%superlu_ilu%f_factors,self%superlu_ilu%col_perm,self%drop_tol, &
    self%fill_factor,self%fill_tol,self%pivot_thresh,self%milu,nnz_lu,ierr)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp end critical (superlu_solve)
#endif
  DEALLOCATE(vals_r4)
#else
  CALL oft_abort('Single-precision (FP32) not available in compiled SuperLU','ilu_superlu_factor',__FILE__)
#endif
ELSE
  rdum=0.d0
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp critical (superlu_solve)
#endif
  CALL oft_superlu_dgsisx(mode,A_native%nr,A_native%nnz,0,mat_vals,self%superlu_ilu%lc, &
    self%superlu_ilu%kr,rdum,1,self%superlu_ilu%f_factors,self%superlu_ilu%col_perm,self%drop_tol, &
    self%fill_factor,self%fill_tol,self%pivot_thresh,self%milu,nnz_lu,ierr)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp end critical (superlu_solve)
#endif
END IF
self%superlu_ilu%single=self%factor_single
CALL ilu_superlu_claim(self%superlu_ilu)
IF(ierr<0)THEN
  CALL oft_abort('Invalid arguments to the SuperLU ILU factorization','ilu_superlu_factor',__FILE__)
ELSE IF(ierr>A_native%nr)THEN
  WRITE(msg,'(A,I0,A)')'SuperLU ILU factorization failed (memory allocation, ',ierr-A_native%nr,' bytes)'
  CALL oft_abort(msg,'ilu_superlu_factor',__FILE__)
END IF
self%npivot_replaced=ierr
self%nnz_factor=nnz_lu
IF(ierr>0)CALL ilu_pivot_warning('ILUT (SuperLU): replaced ',' zero pivot(s) of ',ierr,A_native%nr)
IF(oft_debug_print(2))WRITE(*,'(2X,A,A,I0,A,I0,A,F8.3)')'SuperLU ILU factors (', &
  MERGE('FP32','FP64',self%factor_single),'): nnz(L+U) = ',nnz_lu,' (nnz(A) = ',A_native%nnz, &
  '), fill ratio = ',REAL(nnz_lu,r8)/REAL(MAX(A_native%nnz,1),r8)
END SUBROUTINE ilu_superlu_factor
!------------------------------------------------------------------------------
!> Approximate solve with existing SuperLU ILUTP factors (in place)
!!
!! Single-precision factors (`sstruct%single`) solve all right hand sides together
!! in FP32, each scaled to unit maximum magnitude, and the solutions are scaled back
!! with the matrix scale factor of the factorization (see @ref ilusolver_solve).
!------------------------------------------------------------------------------
SUBROUTINE ilu_superlu_solve(sstruct,nr,nrhs,x,a_scale)
TYPE(superlu_ilu_struc), INTENT(inout) :: sstruct !< SuperLU ILU information
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
REAL(r8), INTENT(inout) :: x(nr,nrhs) !< Input: RHS, Output: Solution
REAL(r8), INTENT(in) :: a_scale !< Matrix scale factor of single-precision factors
INTEGER(c_int) :: ierr,idum(1)
INTEGER(i4) :: i,j
INTEGER(c_int64_t) :: nnz_lu
REAL(c_double) :: rdum(1)
REAL(c_float) :: r4dum(1)
REAL(r8) :: sol_scale
REAL(r8), ALLOCATABLE, DIMENSION(:) :: b_scale
REAL(c_float), ALLOCATABLE, DIMENSION(:,:) :: x_r4
IF(.NOT.c_associated(sstruct%f_factors))CALL oft_abort('No SuperLU ILU factors','ilu_superlu_solve',__FILE__)
idum=0
IF(sstruct%single)THEN
#ifdef HAVE_SUPERLU_SINGLE
  ALLOCATE(x_r4(nr,nrhs),b_scale(nrhs))
  DO i=1,nrhs
    b_scale(i)=0.d0
    DO j=1,nr
      b_scale(i)=MAX(b_scale(i),ABS(x(j,i)))
    END DO
    IF(b_scale(i)>0.d0)THEN
      DO j=1,nr
        x_r4(j,i)=REAL(x(j,i)/b_scale(i),c_float)
      END DO
    ELSE
      x_r4(:,i)=0.0_c_float
    END IF
  END DO
  r4dum=0.0_c_float
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp critical (superlu_solve)
#endif
  CALL oft_superlu_sgsisx(2,nr,0,nrhs,r4dum,idum,idum,x_r4,nr,sstruct%f_factors,0,0.d0,1.d0,0.d0, &
    0.d0,0,nnz_lu,ierr)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp end critical (superlu_solve)
#endif
  DO i=1,nrhs
    sol_scale=b_scale(i)/a_scale
    DO j=1,nr
      x(j,i)=REAL(x_r4(j,i),r8)*sol_scale
    END DO
  END DO
  DEALLOCATE(x_r4,b_scale)
#else
  ierr=-1
#endif
ELSE
  rdum=0.d0
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp critical (superlu_solve)
#endif
  CALL oft_superlu_dgsisx(2,nr,0,nrhs,rdum,idum,idum,x,nr,sstruct%f_factors,0,0.d0,1.d0,0.d0, &
    0.d0,0,nnz_lu,ierr)
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp end critical (superlu_solve)
#endif
END IF
IF(ierr/=0)CALL oft_abort('Solve failed (SuperLU ILU)','ilu_superlu_solve',__FILE__)
END SUBROUTINE ilu_superlu_solve
!------------------------------------------------------------------------------
!> Free SuperLU ILUTP factors (if created by this structure) with the interface of
!! their precision, keeping the index copies
!------------------------------------------------------------------------------
SUBROUTINE ilu_superlu_free_factors(sstruct)
TYPE(superlu_ilu_struc), INTENT(inout) :: sstruct !< SuperLU ILU information
INTEGER(c_int) :: ierr,idum(1)
INTEGER(c_int64_t) :: nnz_lu
REAL(c_double) :: rdum(1)
REAL(c_float) :: r4dum(1)
IF(c_associated(sstruct%f_factors).AND.ilu_superlu_owned(sstruct))THEN
  idum=0; rdum=0.d0; r4dum=0.0_c_float
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp critical (superlu_solve)
#endif
  IF(sstruct%single)THEN
#ifdef HAVE_SUPERLU_SINGLE
    CALL oft_superlu_sgsisx(4,0,0,0,r4dum,idum,idum,r4dum,1,sstruct%f_factors,0,0.d0,1.d0,0.d0, &
      0.d0,0,nnz_lu,ierr)
#endif
  ELSE
    CALL oft_superlu_dgsisx(4,0,0,0,rdum,idum,idum,rdum,1,sstruct%f_factors,0,0.d0,1.d0,0.d0, &
      0.d0,0,nnz_lu,ierr)
  END IF
#if !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5
  !$omp end critical (superlu_solve)
#endif
END IF
sstruct%f_factors=C_NULL_PTR
sstruct%owner=C_NULL_PTR
sstruct%single=.FALSE.
END SUBROUTINE ilu_superlu_free_factors
!------------------------------------------------------------------------------
!> Free SuperLU ILUTP factors (if created by this structure) and index copies
!------------------------------------------------------------------------------
SUBROUTINE ilu_superlu_free(sstruct)
TYPE(superlu_ilu_struc), INTENT(inout) :: sstruct !< SuperLU ILU information
CALL ilu_superlu_free_factors(sstruct)
sstruct%col_perm=-2
IF(ALLOCATED(sstruct%kr))DEALLOCATE(sstruct%kr)
IF(ALLOCATED(sstruct%lc))DEALLOCATE(sstruct%lc)
END SUBROUTINE ilu_superlu_free
#endif
!------------------------------------------------------------------------------
!> Report replaced ILU pivots (once per process, for all ILU solvers)
!------------------------------------------------------------------------------
SUBROUTINE ilu_pivot_warning(prefix,what,nreplaced,nr)
CHARACTER(LEN=*), INTENT(in) :: prefix !< Message start (before the count)
CHARACTER(LEN=*), INTENT(in) :: what !< Message text between the count and the number of rows
INTEGER(i4), INTENT(in) :: nreplaced !< Number of replaced pivots
INTEGER(i4), INTENT(in) :: nr !< Number of rows
LOGICAL, SAVE :: warned = .FALSE.
LOGICAL :: do_warn
CHARACTER(LEN=OFT_ERROR_SLEN) :: msg
do_warn=.FALSE.
!$omp critical (oft_ilu_pivot_warning)
IF(.NOT.warned)THEN
  warned=.TRUE.
  do_warn=.TRUE.
END IF
!$omp end critical (oft_ilu_pivot_warning)
IF(do_warn)THEN
  WRITE(msg,'(A,I0,A,I0,A)')prefix,nreplaced,what,nr,' rows (further replacements are not reported)'
  CALL oft_warn(msg)
END IF
END SUBROUTINE ilu_pivot_warning
!------------------------------------------------------------------------------
!> Update solver after changing settings/operators
!!
!! The factorization is redone on the next application, including the symbolic
!! setup if `full_update` is `.TRUE.`. Unlike for LU, the matrix structure may change:
!! this is detected automatically, with or without `full_update`.
!------------------------------------------------------------------------------
recursive subroutine ilusolver_update(self,full_update)
class(oft_ilusolver), intent(inout) :: self
LOGICAL, optional, intent(in) :: full_update !< Repeat symbolic setup? (optional)
self%refactor=.TRUE.
IF(PRESENT(full_update))THEN
  IF(full_update)self%update_graph=.TRUE.
END IF
end subroutine ilusolver_update
!------------------------------------------------------------------------------
!> Setup solver from XML definition
!!
!! Options: `package` (factorization package: "native", "mkl" or "super");
!! for "native" and "super": `single_prec` (factor and solve in single precision);
!! for "native" only: `pivot_tol` (relative small-pivot threshold), `diag_shift`
!! (relative diagonal shift) and `threaded` (use the level-scheduled threaded solve,
!! default `T`); for
!! "super" only: `drop_tol` (drop tolerance), `fill_factor` (fill bound), `milu`
!! (modified ILU variant, 0-3), `col_perm` (column permutation, -1-3), `fill_tol`
!! (zero pivot replacement threshold) and `pivot_thresh` (diagonal pivoting
!! threshold). See @ref oft_ilusolver for their meaning and defaults.
!------------------------------------------------------------------------------
subroutine ilusolver_setup_xml(self,solver_node,level)
CLASS(oft_ilusolver), INTENT(inout) :: self
TYPE(xml_node), INTENT(in) :: solver_node !< XML node containing solver definition
INTEGER(i4), OPTIONAL, INTENT(in) :: level !< Level in MG hierarchy (optional)
!---
TYPE(xml_node) :: current_node
CHARACTER(LEN=:), ALLOCATABLE :: factor_package
INTEGER(i4) :: ierr,itmp
REAL(r8) :: rtmp
DEBUG_STACK_PUSH
!---
CALL xml_get_element(solver_node,"package",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,factor_package,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `package` node","ilusolver_setup_xml",__FILE__)
  IF(ALLOCATED(factor_package))THEN
    IF(LEN(factor_package)>7)CALL oft_abort('Factorization package name too long','ilusolver_setup_xml',__FILE__)
    self%package=factor_package
  END IF
END IF
CALL xml_get_element(solver_node,"single_prec",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%single_prec,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `single_prec` node","ilusolver_setup_xml",__FILE__)
END IF
CALL xml_get_element(solver_node,"pivot_tol",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,rtmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `pivot_tol` node","ilusolver_setup_xml",__FILE__)
  IF(rtmp<0.d0)CALL oft_abort('"pivot_tol" must be non-negative','ilusolver_setup_xml',__FILE__)
  self%pivot_tol=rtmp
END IF
CALL xml_get_element(solver_node,"diag_shift",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,rtmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `diag_shift` node","ilusolver_setup_xml",__FILE__)
  self%diag_shift=rtmp
END IF
CALL xml_get_element(solver_node,"threaded",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,self%threaded,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `threaded` node","ilusolver_setup_xml",__FILE__)
END IF
!---SuperLU ("super") options
CALL xml_get_element(solver_node,"drop_tol",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,rtmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `drop_tol` node","ilusolver_setup_xml",__FILE__)
  IF(rtmp<0.d0)CALL oft_abort('"drop_tol" must be non-negative','ilusolver_setup_xml',__FILE__)
  self%drop_tol=rtmp
END IF
CALL xml_get_element(solver_node,"fill_factor",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,rtmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `fill_factor` node","ilusolver_setup_xml",__FILE__)
  IF(rtmp<=0.d0)CALL oft_abort('"fill_factor" must be positive','ilusolver_setup_xml',__FILE__)
  self%fill_factor=rtmp
END IF
CALL xml_get_element(solver_node,"milu",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,itmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `milu` node","ilusolver_setup_xml",__FILE__)
  IF((itmp<0).OR.(itmp>3))CALL oft_abort('"milu" must be 0, 1, 2 or 3','ilusolver_setup_xml',__FILE__)
  self%milu=itmp
END IF
CALL xml_get_element(solver_node,"col_perm",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,itmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `col_perm` node","ilusolver_setup_xml",__FILE__)
  IF((itmp<-1).OR.(itmp>3))CALL oft_abort('"col_perm" must be -1, 0, 1, 2 or 3','ilusolver_setup_xml',__FILE__)
  self%col_perm=itmp
END IF
CALL xml_get_element(solver_node,"fill_tol",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,rtmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `fill_tol` node","ilusolver_setup_xml",__FILE__)
  IF(rtmp<0.d0)CALL oft_abort('"fill_tol" must be non-negative','ilusolver_setup_xml',__FILE__)
  self%fill_tol=rtmp
END IF
CALL xml_get_element(solver_node,"pivot_thresh",current_node,ierr)
IF(ierr==0)THEN
  CALL xml_read_content(current_node,rtmp,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `pivot_thresh` node","ilusolver_setup_xml",__FILE__)
  IF((rtmp<0.d0).OR.(rtmp>1.d0))CALL oft_abort('"pivot_thresh" must be in [0,1]','ilusolver_setup_xml',__FILE__)
  self%pivot_thresh=rtmp
END IF
IF(oft_debug_print(1))THEN
  WRITE(*,'(A)')'ILU solver setup:'
  WRITE(*,'(2X,2A)')'- Package:      ',self%package
  WRITE(*,'(2X,A,L1)')'- Single prec:  ',self%single_prec
  WRITE(*,'(2X,A,ES11.3)')'- Pivot tol:    ',self%pivot_tol
  WRITE(*,'(2X,A,ES11.3)')'- Diag shift:   ',self%diag_shift
  WRITE(*,'(2X,A,L1)')'- Threaded:     ',self%threaded
  WRITE(*,'(2X,A,ES11.3)')'- Drop tol:     ',self%drop_tol
  WRITE(*,'(2X,A,ES11.3)')'- Fill factor:  ',self%fill_factor
  WRITE(*,'(2X,A,I0)')'- MILU:         ',self%milu
  WRITE(*,'(2X,A,I0)')'- Col perm:     ',self%col_perm
  WRITE(*,'(2X,A,ES11.3)')'- Fill tol:     ',self%fill_tol
  WRITE(*,'(2X,A,ES11.3)')'- Pivot thresh: ',self%pivot_thresh
END IF
DEBUG_STACK_POP
end subroutine ilusolver_setup_xml
!------------------------------------------------------------------------------
!> Check for thread safety
!!
!! Different solvers may be applied concurrently from different threads. SuperLU 5
!! and later keep no global state in the factorization and solve ("super" package),
!! including the column orderings computed by `get_perm_c` (the minimum degree
!! orderings of `mmd.c`, whose f2c-generated routines used `static` locals up to
!! SuperLU 4.3, COLAMD and the natural ordering): checked in the sources of 5.2.0
!! to 7.0.1. The version is only known from 5.2.0 (`SUPERLU_MAJOR_VERSION`); calls to
!! older or unknown versions are serialized (`superlu_solve` critical section, shared
!! with @ref oft_lusolver) and the solver reports itself as not thread safe.
!!
!! @result Thread safe?
!------------------------------------------------------------------------------
recursive function ilusolver_check_thread(self) result(thread_safe)
class(oft_ilusolver), intent(inout) :: self
logical :: thread_safe
thread_safe=.TRUE.
#if defined( HAVE_SUPERLU ) && ( !defined( SUPERLU_VER_MAJOR ) || SUPERLU_VER_MAJOR < 5 )
IF(TRIM(self%package)=='super')thread_safe=.FALSE.
#endif
end function ilusolver_check_thread
!------------------------------------------------------------------------------
!> Destroy ILU solver and deallocate all internal storage
!------------------------------------------------------------------------------
subroutine ilusolver_delete(self,propogate)
class(oft_ilusolver), intent(inout) :: self
LOGICAL, optional, intent(in) :: propogate !< Update matrix non-zero pattern? (optional)
self%refactor=.TRUE.
self%update_graph=.TRUE.
CALL lu_key_reset(self%sym_key)
!---Storage of all packages, unconditionally (`package` may have been changed since the
!---setup; each package frees only what it owns)
CALL ilu_free_storage(self)
self%setup_package=''
self%nnz_factor=0
IF(.NOT.self%initialized)THEN
  NULLIFY(self%A)
  self%factor_single=.FALSE.
  self%a_scale=1.d0
  RETURN
END IF
IF(ASSOCIATED(self%A_slice))THEN
  CALL self%A_slice%delete
  DEALLOCATE(self%A_slice)
END IF
NULLIFY(self%A)
self%initialized=.FALSE.
self%factor_single=.FALSE.
self%a_scale=1.d0
end subroutine ilusolver_delete
!---------------------------------------------------------------------------------
!> Invert a general real matrix in place using LAPACK (double precision)
!---------------------------------------------------------------------------------
SUBROUTINE lapack_matinv_real(nrows,Amat,error,pm)
INTEGER(4), INTENT(in) :: nrows !< Number of rows/columns
REAL(8), INTENT(inout) :: Amat(nrows,nrows) !< Matrix to invert
INTEGER(4), INTENT(out) :: error !< Error flag
LOGICAL, OPTIONAL, INTENT(in) :: pm !< Print progress messages? (default: `oft_env%pm`)
!---
INTEGER(4) :: N,LWORK,info
REAL(8) :: elapsed_time
INTEGER(4), ALLOCATABLE, DIMENSION(:) :: ipiv
REAL(8), ALLOCATABLE, DIMENSION(:) :: rwork
LOGICAL :: pm_loc
TYPE(oft_timer) :: stimer
pm_loc=oft_env%pm
IF(PRESENT(pm))pm_loc=pm
!---Invert Mmat
IF(pm_loc)THEN
  WRITE(*,*)'Inverting real matrix'
  CALL stimer%tick
END IF
N = nrows
ALLOCATE(ipiv(N),rwork(1))
CALL dgetrf(N,N,Amat,N,ipiv,info)
IF(info/=0)THEN
  WRITE(*,*)'DGETRF',info
  error=info
  DEALLOCATE(ipiv,rwork)
  RETURN
END IF
lwork=-1
CALL dgetri(N,Amat,N,ipiv,rwork,lwork,info)
IF(info/=0)THEN
  WRITE(*,*)'DGETRI workspace query',info
  error=info
  DEALLOCATE(ipiv,rwork)
  RETURN
END IF
lwork=MAX(INT(rwork(1),4),N)
IF(oft_debug_print(1).AND.pm_loc)WRITE(*,*)'  Block size = ',lwork/N
DEALLOCATE(rwork)
ALLOCATE(rwork(lwork))
CALL dgetri(N,Amat,N,ipiv,rwork,lwork,info)
error=info
IF(info/=0)WRITE(*,*)'DGETRI',info
DEALLOCATE(ipiv,rwork)
IF(pm_loc)THEN
  elapsed_time=stimer%tock()
  WRITE(*,*)'  Time = ',elapsed_time
END IF
END SUBROUTINE lapack_matinv_real
!---------------------------------------------------------------------------------
!> Invert a general complex matrix in place using LAPACK (double precision)
!---------------------------------------------------------------------------------
SUBROUTINE lapack_matinv_complex(nrows,Amat,error,pm)
INTEGER(i4), INTENT(in) :: nrows !< Number of rows/columns
DOUBLE COMPLEX, INTENT(inout) :: Amat(nrows,nrows) !< Matrix to invert
INTEGER(4), INTENT(out) :: error !< Error flag
LOGICAL, OPTIONAL, INTENT(in) :: pm !< Print progress messages? (default: `oft_env%pm`)
!---
INTEGER(i4) :: N,LWORK,info
REAL(r8) :: elapsed_timer
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: ipiv
DOUBLE COMPLEX, ALLOCATABLE, DIMENSION(:) :: rwork
LOGICAL :: pm_loc
TYPE(oft_timer) :: stimer
pm_loc=oft_env%pm
IF(PRESENT(pm))pm_loc=pm
!---Invert Mmat
IF(pm_loc)THEN
  WRITE(*,*)'Inverting complex matrix'
  CALL stimer%tick
END IF
N = nrows
ALLOCATE(ipiv(N),rwork(1))
CALL zgetrf(N,N,Amat,N,ipiv,info)
IF(info/=0)THEN
  WRITE(*,*)'ZGETRF',info
  error=info
  DEALLOCATE(ipiv,rwork)
  RETURN
END IF
lwork=-1
CALL zgetri(N,Amat,N,ipiv,rwork,lwork,info)
IF(info/=0)THEN
  WRITE(*,*)'ZGETRI workspace query',info
  error=info
  DEALLOCATE(ipiv,rwork)
  RETURN
END IF
lwork=MAX(INT(REAL(rwork(1),r8),4),N)
IF(oft_debug_print(1).AND.pm_loc)WRITE(*,*)'  Block size = ',lwork/N
DEALLOCATE(rwork)
ALLOCATE(rwork(lwork))
CALL zgetri(N,Amat,N,ipiv,rwork,lwork,info)
error=info
IF(info/=0)WRITE(*,*)'ZGETRI',info
DEALLOCATE(ipiv,rwork)
IF(pm_loc)THEN
  elapsed_timer=stimer%tock()
  WRITE(*,*)'  Time = ',elapsed_timer
END IF
END SUBROUTINE lapack_matinv_complex
!---------------------------------------------------------------------------------
!> Invert a general complex matrix in place using LAPACK (single precision)
!---------------------------------------------------------------------------------
SUBROUTINE lapack_matinv_complex4(nrows,Amat,error,pm)
INTEGER(i4), INTENT(in) :: nrows !< Number of rows/columns
COMPLEX(c4), INTENT(inout) :: Amat(nrows,nrows) !< Matrix to invert
INTEGER(4), INTENT(out) :: error !< Error flag
LOGICAL, OPTIONAL, INTENT(in) :: pm !< Print progress messages? (default: `oft_env%pm`)
!---
INTEGER(i4) :: N,LWORK,info
REAL(r8) :: elapsed_timer
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: ipiv
COMPLEX(c4), ALLOCATABLE, DIMENSION(:) :: rwork
LOGICAL :: pm_loc
TYPE(oft_timer) :: stimer
pm_loc=oft_env%pm
IF(PRESENT(pm))pm_loc=pm
!---Invert Mmat
IF(pm_loc)THEN
  WRITE(*,*)'Inverting complex matrix (single precision)'
  CALL stimer%tick
END IF
N = nrows
ALLOCATE(ipiv(N),rwork(1))
CALL cgetrf(N,N,Amat,N,ipiv,info)
IF(info/=0)THEN
  WRITE(*,*)'CGETRF',info
  error=info
  DEALLOCATE(ipiv,rwork)
  RETURN
END IF
lwork=-1
CALL cgetri(N,Amat,N,ipiv,rwork,lwork,info)
IF(info/=0)THEN
  WRITE(*,*)'CGETRI workspace query',info
  error=info
  DEALLOCATE(ipiv,rwork)
  RETURN
END IF
lwork=MAX(INT(REAL(rwork(1),r4),4),N)
IF(oft_debug_print(1).AND.pm_loc)WRITE(*,*)'  Block size = ',lwork/N
DEALLOCATE(rwork)
ALLOCATE(rwork(lwork))
CALL cgetri(N,Amat,N,ipiv,rwork,lwork,info)
error=info
IF(info/=0)WRITE(*,*)'CGETRI',info
DEALLOCATE(ipiv,rwork)
IF(pm_loc)THEN
  elapsed_timer=stimer%tock()
  WRITE(*,*)'  Time = ',elapsed_timer
END IF
END SUBROUTINE lapack_matinv_complex4
!---------------------------------------------------------------------------------
!> Invert a symmetric positive-definite real matrix in place using a Cholesky
!! factorization (double precision)
!---------------------------------------------------------------------------------
SUBROUTINE lapack_cholesky_real(nrows,Amat,error)
INTEGER(4), INTENT(in) :: nrows !< Number of rows/columns
REAL(8), INTENT(inout) :: Amat(nrows,nrows) !< Matrix to invert
INTEGER(4), INTENT(out) :: error !< Error flag
!---
INTEGER(4) :: N,info,i,j
REAL(8) :: elapsed_time
TYPE(oft_timer) :: stimer
!---Invert Mmat
IF(oft_env%pm)THEN
  WRITE(*,*)'Inverting real matrix'
  CALL stimer%tick
END IF
N = nrows
CALL dpotrf('U',N,Amat,N,info)
IF(info/=0)THEN
  error=info
  RETURN
END IF
CALL dpotri('U',N,Amat,N,info)
DO i=1,N
  DO j=1,i-1
    Amat(i,j)=Amat(j,i)
  END DO
END DO
error=info
IF(oft_env%pm)THEN
  elapsed_time=stimer%tock()
  WRITE(*,*)'  Time = ',elapsed_time
END IF
END SUBROUTINE lapack_cholesky_real
!---------------------------------------------------------------------------------
!> Invert a symmetric positive-definite real matrix in place using a Cholesky
!! factorization (single precision)
!---------------------------------------------------------------------------------
SUBROUTINE lapack_cholesky_real4(nrows,Amat,error)
INTEGER(4), INTENT(in) :: nrows !< Number of rows/columns
REAL(r4), INTENT(inout) :: Amat(nrows,nrows) !< Matrix to invert
INTEGER(4), INTENT(out) :: error !< Error flag
!---
INTEGER(4) :: N,info,i,j
REAL(8) :: elapsed_time
TYPE(oft_timer) :: stimer
!---Invert Mmat
IF(oft_env%pm)THEN
  WRITE(*,*)'Inverting real matrix (single precision)'
  CALL stimer%tick
END IF
N = nrows
CALL spotrf('U',N,Amat,N,info)
IF(info/=0)THEN
  error=info
  RETURN
END IF
CALL spotri('U',N,Amat,N,info)
DO i=1,N
  DO j=1,i-1
    Amat(i,j)=Amat(j,i)
  END DO
END DO
error=info
IF(oft_env%pm)THEN
  elapsed_time=stimer%tock()
  WRITE(*,*)'  Time = ',elapsed_time
END IF
END SUBROUTINE lapack_cholesky_real4
!---------------------------------------------------------------------------------
!> Invert a symmetric positive-definite dense matrix in place
!!
!! Runs on the GPU if `mat%offload` is set and offload is enabled for matrices of this size (see
!! @ref oft_device::oft_dev_use "oft_dev_use"), and leaves the inverse there. Otherwise uses
!! @ref lapack_cholesky.
!---------------------------------------------------------------------------------
SUBROUTINE native_dense_cholesky_inv(mat,error)
CLASS(oft_native_dense_matrix), INTENT(inout) :: mat !< Matrix, replaced by its full inverse (only the upper triangle is used)
INTEGER(i4), INTENT(out) :: error !< Error flag
REAL(r8) :: elapsed_time
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:,:) :: vals
TYPE(oft_timer) :: stimer
DEBUG_STACK_PUSH
IF(mat%nr/=mat%nc)CALL oft_abort('Matrix is not square','native_dense_cholesky_inv',__FILE__)
IF(mat%offload.AND.(mat%nr>0).AND.oft_dev_use(mat%nr))THEN
  IF(oft_env%pm)THEN
    WRITE(*,*)'Inverting real matrix (GPU)'
    CALL stimer%tick
  END IF
  CALL mat%borrow_device(vals,OFT_ACCESS_READWRITE)
  CALL gpu_chol_factor(mat%nr,vals,error)
  IF(error==0)CALL gpu_chol_inverse(mat%nr,vals,error)
  CALL mat%release_device(vals,OFT_ACCESS_READWRITE)
  IF(error/=0)CALL oft_warn('Cholesky inverse on GPU: '//TRIM(gpu_lib_error(error)))
  IF(oft_env%pm)THEN
    elapsed_time=stimer%tock()
    WRITE(*,*)'  Time = ',elapsed_time
  END IF
ELSE
  CALL mat%borrow_vals(vals,OFT_ACCESS_READWRITE)
  CALL lapack_cholesky(mat%nr,vals,error)
  CALL mat%release_vals(vals,OFT_ACCESS_READWRITE)
END IF
DEBUG_STACK_POP
END SUBROUTINE native_dense_cholesky_inv
!---------------------------------------------------------------------------------
!> Factor a complex dense matrix in place, and solve with the factors
!!
!! LU is also used for complex symmetric matrices, as it is faster than the symmetric factorization in
!! threaded LAPACK libraries. Runs on the GPU under the same conditions as @ref native_dense_cholesky_inv.
!---------------------------------------------------------------------------------
SUBROUTINE native_dense_lu_solve(mat,nrhs,x,error)
CLASS(oft_native_dense_cmatrix), INTENT(inout) :: mat !< Matrix, replaced by its LU factors (row exchanges are not returned)
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
COMPLEX(c8), INTENT(inout) :: x(mat%nr,nrhs) !< Right hand sides, replaced by the solutions [mat%nr,nrhs]
INTEGER(i4), INTENT(out) :: error !< Error flag
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: ipiv
INTEGER(i8), ALLOCATABLE, DIMENSION(:) :: ipiv8
COMPLEX(c8), POINTER, CONTIGUOUS, DIMENSION(:,:) :: vals
DEBUG_STACK_PUSH
IF(mat%nr/=mat%nc)CALL oft_abort('Matrix is not square','native_dense_lu_solve',__FILE__)
IF(mat%offload.AND.(mat%nr>0).AND.oft_dev_use(mat%nr))THEN
  ALLOCATE(ipiv8(mat%nr))
  CALL mat%borrow_device(vals,OFT_ACCESS_READWRITE)
  CALL gpu_lu_factor(mat%nr,vals,ipiv8,error)
  IF(error==0)CALL gpu_lu_solve(mat%nr,nrhs,vals,ipiv8,x,error)
  CALL mat%release_device(vals,OFT_ACCESS_READWRITE)
  IF(error/=0)CALL oft_warn('LU solve on GPU: '//TRIM(gpu_lib_error(error)))
  DEALLOCATE(ipiv8)
ELSE
  ALLOCATE(ipiv(mat%nr))
  CALL mat%borrow_vals(vals,OFT_ACCESS_READWRITE)
  CALL zgetrf(mat%nr,mat%nr,vals,mat%nr,ipiv,error)
  IF(error==0)CALL zgetrs('N',mat%nr,nrhs,vals,mat%nr,ipiv,x,mat%nr,error)
  CALL mat%release_vals(vals,OFT_ACCESS_READWRITE)
  DEALLOCATE(ipiv)
END IF
DEBUG_STACK_POP
END SUBROUTINE native_dense_lu_solve
END MODULE oft_lu
