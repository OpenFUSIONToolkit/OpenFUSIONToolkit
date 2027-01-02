!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_native_device.F90
!
!> Regression tests for host and device copies of native vectors and matrices
!!
!! Every operation of the native types is applied to objects whose host or device copy is
!! stale, and the values of both copies are compared with those of objects that were never
!! used on the device. If stale copies are filled with NaN (always with the `shadow` backend, or
!! with `OFT_GPU_FILL_STALE`), an operation that uses one, or does not record a change, fails. Without GPU offload the same operations are
!! checked on the host only. Iterative solvers must give the same solution on the device, without moving vectors
!! between iterations. Results are checked in test_native_device.py.
!!
!! The tests are in test_native_device_ops.inc, which is used for real and complex values.
!!
!! @date December 2026
!! @ingroup testing
!--------------------------------------------------------------------------------
! Device kernels. They are in their own module, as target regions must not see oft_base (see
! oft_device_kernels)
MODULE test_native_device_kernels
USE oft_local
IMPLICIT NONE
CONTAINS
! x = a*x (device kernel)
SUBROUTINE k_scale_r(n,a,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
REAL(r8), INTENT(inout) :: x(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(tofrom: x)
#else
!$omp parallel do
#endif
DO i=1,n
  x(i)=a*x(i)
END DO
END SUBROUTINE k_scale_r
! y = x (device kernel)
SUBROUTINE k_copy_r(n,x,y)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: x(n)
REAL(r8), INTENT(out) :: y(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(from: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=x(i)
END DO
END SUBROUTINE k_copy_r
! x = a*x (device kernel)
SUBROUTINE k_scale_c(n,a,x)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: a
COMPLEX(c8), INTENT(inout) :: x(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(tofrom: x)
#else
!$omp parallel do
#endif
DO i=1,n
  x(i)=a*x(i)
END DO
END SUBROUTINE k_scale_c
! y = x (device kernel)
SUBROUTINE k_copy_c(n,x,y)
INTEGER(i4), INTENT(in) :: n
COMPLEX(c8), INTENT(in) :: x(n)
COMPLEX(c8), INTENT(out) :: y(n)
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(from: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=x(i)
END DO
END SUBROUTINE k_copy_c
! Compare a pattern on the device with its host arrays
FUNCTION pattern_matches(nr,nnz,kr,lc,kr_ref,lc_ref) RESULT(passed)
INTEGER(i4), INTENT(in) :: nr,nnz
INTEGER(i4), INTENT(in) :: kr(nr+1),lc(nnz),kr_ref(nr+1),lc_ref(nnz)
LOGICAL :: passed
INTEGER(i4) :: i,ndiff
ndiff=0
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: kr,kr_ref) map(tofrom: ndiff) reduction(+:ndiff)
#else
!$omp parallel do reduction(+:ndiff)
#endif
DO i=1,nr+1
  IF(kr(i)/=kr_ref(i))ndiff=ndiff+1
END DO
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: lc,lc_ref) map(tofrom: ndiff) reduction(+:ndiff)
#else
!$omp parallel do reduction(+:ndiff)
#endif
DO i=1,nnz
  IF(lc(i)/=lc_ref(i))ndiff=ndiff+1
END DO
passed=(ndiff==0)
END FUNCTION pattern_matches
END MODULE test_native_device_kernels
MODULE test_native_device_checks
USE oft_base
USE oft_device
IMPLICIT NONE
INTEGER(i4) :: nfail = 0 ! Number of failed checks
INTEGER(i4) :: ncheck = 0 ! Number of checks
CONTAINS
! Count a check and report it if it failed
SUBROUTINE check(passed,msg)
LOGICAL, INTENT(in) :: passed
CHARACTER(LEN=*), INTENT(in) :: msg
ncheck=ncheck+1
IF(passed)RETURN
nfail=nfail+1
WRITE(*,'(2A)')'FAILED: ',msg
END SUBROUTINE check
! Check number of uploads and downloads since the last call
SUBROUTINE check_transfers(nup,ndown,msg)
INTEGER(i4), INTENT(in) :: nup,ndown
CHARACTER(LEN=*), INTENT(in) :: msg
CALL check((oft_dev_stats%nupload==nup).AND.(oft_dev_stats%ndownload==ndown),msg)
IF((oft_dev_stats%nupload/=nup).OR.(oft_dev_stats%ndownload/=ndown))WRITE(*,'(A,2I6,A,2I6)') &
  '  Transfers to and from the device:',INT(oft_dev_stats%nupload,i4),INT(oft_dev_stats%ndownload,i4),', expected:',nup,ndown
CALL oft_dev_reset_stats
END SUBROUTINE check_transfers
! Is a value neither NaN nor infinite? Uses the exponent bits, as compilers may assume there are no NaNs
FUNCTION is_number(x) RESULT(valid)
REAL(r8), INTENT(in) :: x
LOGICAL :: valid
INTEGER(i8), PARAMETER :: mask = INT(z'7FF0000000000000',i8)
valid=(IAND(TRANSFER(x,0_i8),mask)/=mask)
END FUNCTION is_number
! Do two values agree to rounding (threaded sums may be added in any order)?
FUNCTION close_to(x,y) RESULT(passed)
REAL(r8), INTENT(in) :: x,y
LOGICAL :: passed
passed=is_number(x).AND.is_number(y)
IF(passed)passed=(ABS(x-y)<=1.d-12*MAX(ABS(y),1.d0))
END FUNCTION close_to
END MODULE test_native_device_checks
!---Tests for real values
MODULE test_native_device_real
USE oft_base
USE oft_device
USE oft_la_base
USE oft_native_la
USE oft_stitching, ONLY: oft_seam, destory_seam, oft_stitch_active
USE test_native_device_checks
USE oft_lu, ONLY: native_dense_cholesky_inv
USE oft_native_solvers, ONLY: oft_native_gmres_solver, oft_diag_scale, oft_identity_inv
USE test_native_device_kernels, ONLY: k_scale => k_scale_r, k_copy => k_copy_r
#define VT REAL(r8)
#define VCLS oft_vector
#define VNAT oft_native_vector
#define VPTR oft_vector_ptr
#define MCLS oft_matrix
#define MNAT oft_native_matrix
#define DNAT oft_native_dense_matrix
#define GMRES oft_native_gmres_solver
#define DIAGPRE oft_diag_scale
#define NPRE 2
#define PREFIX 'real '
#include "test_native_device_ops.inc"
#undef VT
#undef VCLS
#undef VNAT
#undef VPTR
#undef MCLS
#undef MNAT
#undef DNAT
#undef GMRES
#undef DIAGPRE
#undef NPRE
#undef PREFIX
END MODULE test_native_device_real
!---Tests for complex values
MODULE test_native_device_complex
USE oft_base
USE oft_device
USE oft_la_base
USE oft_native_la
USE oft_stitching, ONLY: oft_seam, destory_seam, oft_stitch_active
USE test_native_device_checks
USE oft_lu, ONLY: native_dense_lu_solve
USE oft_native_solvers, ONLY: oft_native_gmres_csolver, oft_diag_cscale
USE test_native_device_kernels, ONLY: k_scale => k_scale_c, k_copy => k_copy_c
#define TEST_COMPLEX
#define VT COMPLEX(c8)
#define VCLS oft_cvector
#define VNAT oft_native_cvector
#define VPTR oft_cvector_ptr
#define MCLS oft_cmatrix
#define MNAT oft_native_cmatrix
#define DNAT oft_native_dense_cmatrix
#define GMRES oft_native_gmres_csolver
#define DIAGPRE oft_diag_cscale
#define NPRE 1
#define PREFIX 'complex '
#include "test_native_device_ops.inc"
END MODULE test_native_device_complex

PROGRAM test_native_device
USE oft_base
USE oft_device
USE oft_io, ONLY: hdf5_rst, hdf5_read
USE oft_mesh_cube, ONLY: mesh_cube_id
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base
USE oft_native_la
USE oft_lu, ONLY: oft_lusolver, oft_ilusolver
USE oft_solver_base, ONLY: oft_solver
#ifdef HAVE_CUDSS
USE oft_lu, ONLY: oft_cudss_stats
#endif
USE oft_stitching, ONLY: oft_seam, seam_list, destory_seam, oft_stitch_active
USE oft_la_utils, ONLY: create_vector, create_matrix
USE fem_base, ONLY: oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: oft_lag_getlop
USE oft_native_solvers, ONLY: oft_native_cg_solver, oft_diag_scale, oft_identity_inv, oft_bjprecond
USE test_native_device_checks
USE test_native_device_kernels, ONLY: k_scale_r, k_copy_r, pattern_matches
USE test_native_device_real, ONLY: put_r => put, compare_r => compare, test_vectors_r => test_vectors, &
  test_sizes_r => test_vector_sizes, test_gmres_r => test_gmres, near_check, &
  test_transfers_r => test_vector_transfers, test_matrices_r => test_matrices, &
  test_dense_r => test_dense, test_dense_factor_r => test_dense_factor
USE test_native_device_complex, ONLY: put_c => put, compare_c => compare, test_vectors_c => test_vectors, &
  test_sizes_c => test_vector_sizes, test_gmres_c => test_gmres, &
  test_transfers_c => test_vector_transfers, test_matrices_c => test_matrices, test_dense_c => test_dense, &
  test_dense_factor_c => test_dense_factor
IMPLICIT NONE
INTEGER(i4) :: io_unit,ierr
INTEGER(i4) :: test_id = 1
TYPE(oft_seam), TARGET :: lseam
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_lagrange
TYPE(oft_ml_fem_comp_type), TARGET :: ML_oft_vlagrange
CLASS(oft_vector), POINTER :: u,ub
CLASS(oft_matrix), POINTER :: lop => NULL()
NAMELIST/test_native_device_options/test_id
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_native_device_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "test_native_device_options"','test_native_device',__FILE__)
CALL multigrid_construct(mg_mesh)
IF(mg_mesh%mesh%cad_type/=mesh_cube_id)CALL oft_abort('Wrong mesh type, test for CUBE only.','main',__FILE__)
CALL oft_lag_setup(mg_mesh,2,ML_oft_lagrange,ML_vlag_obj=ML_oft_vlagrange,minlev=-1)
CALL ML_oft_lagrange%vec_create(u)
CALL ML_oft_vlagrange%vec_create(ub)
CALL oft_lag_getlop(ML_oft_lagrange%current_level,lop,'none')
SELECT TYPE(lop)
CLASS IS(oft_native_matrix)
  SELECT CASE(test_id)
  CASE(1) ! Vectors
    CALL test_vectors_r(ub)
    CALL test_vectors_c(ub)
    !---Without shared values, for which stitching does nothing
    lseam%full=.TRUE.
    ub%stitch_info=>lseam
    CALL test_vectors_r(ub)
    CALL test_vectors_c(ub)
    CALL test_mixed_vectors
    CALL test_restart
    CALL test_local_vectors
    IF(oft_env%use_gpu)THEN
      CALL test_transfers_r(u)
      CALL test_transfers_c(u)
    END IF
  CASE(2) ! Matrices
    IF(oft_env%use_gpu)THEN
      CALL test_pattern(lop)
      CALL test_min_size(lop)
    END IF
    CALL test_matrices_r(u,lop)
    CALL test_matrices_c(u,lop)
    CALL test_mixed_matrices(lop)
    CALL test_full(lop)
    IF(oft_env%nprocs==1)THEN
      CALL test_save(lop)
      CALL test_factor(lop)
    END IF
  CASE(3) ! Dense matrices
    CALL test_dense_r
    CALL test_dense_c
    CALL test_mixed_dense
    CALL test_dense_factor_r
    CALL test_dense_factor_c
  CASE(4:7)
    CALL test_misuse(lop,test_id)
  CASE(8) ! Vectors of different sizes
    CALL test_sizes_r
    CALL test_sizes_c
  CASE(9) ! Iterative solvers
    CALL test_gmres_r(lop,u)
    CALL test_gmres_c(lop,u)
    CALL test_cg(lop)
  CASE(10) ! LU solvers
    CALL test_lu(lop,.FALSE.)
    CALL test_lu(lop,.TRUE.)
#ifdef HAVE_CUDSS
    IF(oft_env%use_gpu.AND.(oft_env%nprocs==1))CALL test_lu_checks
#endif
  CASE(11) ! Block-Jacobi with one process owning all rows
    CALL test_single_owner
  END SELECT
CLASS DEFAULT
  CALL oft_abort('Native matrix required','test_native_device',__FILE__)
END SELECT
nfail=oft_mpi_sum(nfail)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='native_device.results')
  WRITE(io_unit,*)nfail,ncheck
  CLOSE(io_unit)
END IF
CALL oft_finalize
CONTAINS
! Vector operations with real and complex arguments
SUBROUTINE test_mixed_vectors
INTEGER(i4) :: iop,ix,iy,k,smax
COMPLEX(c8) :: s(2),s2(2),c(2)
CHARACTER(LEN=40) :: msg
CLASS(oft_vector), POINTER :: y,yr
CLASS(oft_cvector), POINTER :: x,xr
TYPE(oft_vector_ptr) :: list(2)
TYPE(oft_cvector_ptr) :: clist(2)
smax=MERGE(3,0,oft_env%use_gpu)
c=[(0.7d0,0.2d0),(-0.4d0,0.1d0)]
DO iop=1,10
  DO ix=0,smax
    DO iy=0,smax
      CALL u%new(x); CALL u%new(xr); CALL u%new(y); CALL u%new(yr)
      CALL put_c(x,xr,1,ix)
      CALL put_r(y,yr,2,iy)
      s=(0.d0,0.d0)
      DO k=1,2
        IF(k==2)THEN ! Repeat with reference
          list(1)%f=>yr; clist(1)%f=>xr
        ELSE
          list(1)%f=>y; clist(1)%f=>x
        END IF
        list(2)%f=>list(1)%f; clist(2)%f=>clist(1)%f
        SELECT CASE(iop)
        CASE(1)
          CALL clist(1)%f%add(c(1),c(2),list(1)%f)
        CASE(2)
          CALL clist(1)%f%add(c(1),c(2),list(1)%f,c(1),list(2)%f)
        CASE(3)
          CALL clist(1)%f%mult(list(1)%f)
        CASE(4)
          CALL clist(1)%f%copy(list(1)%f)
        CASE(5)
          s(k)=clist(1)%f%dot(list(1)%f)
        CASE(6)
          s2=clist(1)%f%mdot(list,2)
          s(k)=SUM(s2)
        CASE(7)
          s(k)=list(1)%f%dot(clist(1)%f)
        CASE(8)
          s2=list(1)%f%mdot(clist,2)
          s(k)=SUM(s2)
        CASE(9)
          CALL clist(1)%f%add((0.d0,0.d0),c(2),list(1)%f)
        CASE(10)
          CALL clist(1)%f%add((0.d0,0.d0),c(2),list(1)%f,c(1),list(2)%f)
        END SELECT
      END DO
      WRITE(msg,'(A,3I2)')'mixed vector operation',iop,ix,iy
      CALL check(close_to(REAL(s(1),r8),REAL(s(2),r8)).AND.close_to(AIMAG(s(1)),AIMAG(s(2))),TRIM(msg)//' (result)')
      CALL compare_c(x,xr,TRIM(msg),rounding=oft_env%use_gpu.AND.ANY(iop==[1,2,3,9,10])) ! See `rounded`
      CALL compare_r(y,yr,TRIM(msg))
      CALL x%delete; CALL xr%delete; CALL y%delete; CALL yr%delete
      DEALLOCATE(x,xr,y,yr)
    END DO
  END DO
END DO
END SUBROUTINE test_mixed_vectors
! Products of real matrices with complex vectors, and complex matrices with real vectors
SUBROUTINE test_mixed_matrices(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: iop,iv,k,smax,idev
CHARACTER(LEN=40) :: msg
CLASS(oft_matrix), POINTER :: a
CLASS(oft_cmatrix), POINTER :: b
CLASS(oft_vector), POINTER :: x,xr
CLASS(oft_cvector), POINTER :: cx,cxr,y,yr
REAL(r8), POINTER, CONTIGUOUS :: va(:),vs(:)
COMPLEX(c8), POINTER, CONTIGUOUS :: vb(:)
smax=MERGE(3,0,oft_env%use_gpu)
DO idev=0,MERGE(2,0,oft_env%use_gpu) ! Products on the host, and on the device with library and OpenMP kernel
native_dev_use_lib=(idev<2)
DO iop=1,4
  DO iv=0,smax
    CALL u%new(x); CALL u%new(xr); CALL u%new(cx); CALL u%new(cxr); CALL u%new(y); CALL u%new(yr)
    CALL native_matrix_share(source,a)
    CALL native_matrix_share(source,b)
    CALL put_r(x,xr,1,iv)
    CALL put_c(cx,cxr,2,iv)
    CALL put_c(y,yr,3,iv)
    CALL source%borrow_vals(vs,OFT_ACCESS_READ)
    DO k=1,2 ! With stale host values, then with current values
      SELECT TYPE(a)
      CLASS IS(oft_native_matrix)
        CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
        va=vs
        a%offload=(idev>0).AND.(k==1)
        CALL a%release_vals(va,OFT_ACCESS_WRITE)
        IF((k==1).AND.oft_env%use_gpu)THEN
          CALL a%borrow_device(va,OFT_ACCESS_READWRITE)
          CALL a%release_device(va,OFT_ACCESS_READWRITE)
        END IF
      END SELECT
      SELECT TYPE(b)
      CLASS IS(oft_native_cmatrix)
        CALL b%borrow_vals(vb,OFT_ACCESS_WRITE)
        vb=CMPLX(vs,1.d0,c8)
        b%offload=(idev>0).AND.(k==1)
        CALL b%release_vals(vb,OFT_ACCESS_WRITE)
        IF((k==1).AND.oft_env%use_gpu)THEN
          CALL b%borrow_device(vb,OFT_ACCESS_READWRITE)
          CALL b%release_device(vb,OFT_ACCESS_READWRITE)
        END IF
      END SELECT
      SELECT CASE(iop+4*(k-1))
      CASE(1)
        CALL a%apply(cx,y)
      CASE(2)
        CALL a%applyt(cx,y)
      CASE(3)
        CALL b%apply(x,y)
      CASE(4)
        CALL b%applyt(x,y)
      CASE(5)
        CALL a%apply(cxr,yr)
      CASE(6)
        CALL a%applyt(cxr,yr)
      CASE(7)
        CALL b%apply(xr,yr)
      CASE(8)
        CALL b%applyt(xr,yr)
      END SELECT
    END DO
    CALL source%release_vals(vs,OFT_ACCESS_READ)
    WRITE(msg,'(A,3I2)')'mixed matrix product',idev,iop,iv
    CALL compare_c(y,yr,TRIM(msg),rounding=(idev>0))
    CALL a%delete; CALL b%delete
    CALL x%delete; CALL xr%delete; CALL cx%delete; CALL cxr%delete; CALL y%delete; CALL yr%delete
    DEALLOCATE(a,b,x,xr,cx,cxr,y,yr)
  END DO
END DO
END DO
native_dev_use_lib=.TRUE.
END SUBROUTINE test_mixed_matrices
! Products of dense matrices with vectors of the other type
SUBROUTINE test_mixed_dense
INTEGER(i4), PARAMETER :: n=20
INTEGER(i4) :: i,j,iop,k,idev
REAL(r8) :: xs(n,3)
COMPLEX(c8) :: cxs(n,3),ys(n,3),ysr(n,3)
REAL(r8), POINTER, CONTIGUOUS :: xl(:)
COMPLEX(c8), POINTER, CONTIGUOUS :: cxl(:)
TYPE(oft_native_dense_matrix), TARGET :: a
TYPE(oft_native_dense_cmatrix), TARGET :: b
TYPE(oft_seam), TARGET :: seam
TYPE(oft_native_vector) :: vec
CLASS(oft_vector), POINTER :: x,xr
CLASS(oft_cvector), POINTER :: cx,cxr,y,yr
REAL(r8), POINTER, CONTIGUOUS :: va(:,:)
COMPLEX(c8), POINTER, CONTIGUOUS :: vb(:,:)
seam%full=.TRUE.
CALL native_vector_setup_local(vec,n,seam)
a%nr=n; a%nc=n; b%nr=n; b%nc=n
ALLOCATE(a%M(n,n),b%M(n,n))
CALL vec%new(x); CALL vec%new(xr); CALL vec%new(cx); CALL vec%new(cxr); CALL vec%new(y); CALL vec%new(yr)
CALL put_r(x,xr,1,0)
CALL put_c(cx,cxr,2,0)
DO idev=0,MERGE(1,0,oft_env%use_gpu) ! Products on the host, then on the device
DO iop=1,4
  DO k=1,2 ! With stale host values, then with current values
    CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
    CALL b%borrow_vals(vb,OFT_ACCESS_WRITE)
    DO j=1,n
      DO i=1,n
        va(i,j)=SIN(1.d0*i+3.d0*j)
        vb(i,j)=CMPLX(va(i,j),1.d0,c8)
      END DO
    END DO
    CALL a%release_vals(va,OFT_ACCESS_WRITE)
    CALL b%release_vals(vb,OFT_ACCESS_WRITE)
    IF((k==1).AND.oft_env%use_gpu)THEN
      CALL a%borrow_device(va,OFT_ACCESS_READWRITE)
      CALL a%release_device(va,OFT_ACCESS_READWRITE)
      CALL b%borrow_device(vb,OFT_ACCESS_READWRITE)
      CALL b%release_device(vb,OFT_ACCESS_READWRITE)
    END IF
    a%offload=(idev==1).AND.(k==1)
    b%offload=a%offload
    SELECT CASE(iop+4*(k-1))
    CASE(1)
      CALL a%apply(cx,y)
    CASE(2)
      CALL a%applyt(cx,y)
    CASE(3)
      CALL b%apply(x,y)
    CASE(4)
      CALL b%applyt(x,y)
    CASE(5)
      CALL a%apply(cxr,yr)
    CASE(6)
      CALL a%applyt(cxr,yr)
    CASE(7)
      CALL b%apply(xr,yr)
    CASE(8)
      CALL b%applyt(xr,yr)
    END SELECT
  END DO
  CALL compare_c(y,yr,'mixed dense product',rounding=(idev==1))
END DO
!---Several vectors, compared with products of the matrix values
CALL xr%borrow_local(xl,OFT_ACCESS_READ)
CALL cxr%borrow_local(cxl,OFT_ACCESS_READ)
DO i=1,3
  xs(:,i)=xl*i
  cxs(:,i)=cxl-1.d0*i
END DO
CALL xr%release_local(xl,OFT_ACCESS_READ,.FALSE.)
CALL cxr%release_local(cxl,OFT_ACCESS_READ,.FALSE.)
a%offload=(idev==1)
b%offload=(idev==1)
DO iop=1,4
  CALL a%sync_host
  CALL b%sync_host
  SELECT CASE(iop)
  CASE(1)
    CALL a%apply_multi(3,cxs,ys)
    ysr=MATMUL(a%M,cxs)
  CASE(2)
    CALL a%apply_multi(3,cxs,ys,trans=.TRUE.)
    ysr=MATMUL(TRANSPOSE(a%M),cxs)
  CASE(3)
    CALL b%apply_multi(3,xs,ys)
    ysr=MATMUL(b%M,xs)
  CASE(4)
    CALL b%apply_multi(3,xs,ys,trans=.TRUE.)
    ysr=MATMUL(TRANSPOSE(b%M),xs)
  END SELECT
  CALL check(MAXVAL(ABS(ys-ysr))<=1.d-13*MAXVAL(ABS(ysr)),'mixed dense products with several vectors')
END DO
END DO
CALL a%delete; CALL b%delete
CALL x%delete; CALL xr%delete; CALL cx%delete; CALL cxr%delete; CALL y%delete; CALL yr%delete
CALL vec%delete
DEALLOCATE(x,xr,cx,cxr,y,yr)
END SUBROUTINE test_mixed_dense
! Vectors written to and read from restart structures
SUBROUTINE test_restart
INTEGER(i4) :: i
INTEGER(i8), ALLOCATABLE :: ig(:)
CLASS(oft_vector), POINTER :: x,r
CLASS(oft_native_vector), POINTER :: xn,rn
TYPE(hdf5_rst) :: rst,rst_ref
CALL u%new(x); CALL u%new(r)
CALL put_r(x,r,1,MERGE(1,0,oft_env%use_gpu))
IF(.NOT.native_vector_cast(xn,x))CALL oft_abort('Native vector required','test_restart',__FILE__)
IF(.NOT.native_vector_cast(rn,r))CALL oft_abort('Native vector required','test_restart',__FILE__)
ALLOCATE(ig(x%n))
DO i=1,x%n
  ig(i)=x%map(1)%offsetg+x%map(1)%lge(i)
END DO
CALL native_vector_slice_push(xn,ig,rst)
CALL native_vector_slice_push(rn,ig,rst_ref)
CALL check(SUM(TRANSFER(rst%data,[0_i8]))==SUM(TRANSFER(rst_ref%data,[0_i8])),'restart data')
CALL put_r(x,r,2,MERGE(1,0,oft_env%use_gpu))
CALL native_vector_slice_pop(xn,ig,rst)
CALL native_vector_slice_pop(rn,ig,rst_ref)
CALL compare_r(x,r,'vector from restart data')
DEALLOCATE(rst%data,rst_ref%data,ig)
CALL x%delete; CALL r%delete
DEALLOCATE(x,r)
END SUBROUTINE test_restart
! Stand-alone local vectors
SUBROUTINE test_local_vectors
INTEGER(i4) :: i
INTEGER(i8) :: nbytes
TYPE(oft_seam), TARGET :: seam
TYPE(oft_native_vector), TARGET :: vec
REAL(r8), POINTER, CONTIGUOUS :: vd(:),v0(:)
seam%full=.TRUE.
nbytes=oft_dev_stats%bytes_alloc
DO i=1,3
  CALL native_vector_setup_local(vec,10*i,seam)
  CALL check((vec%n==10*i).AND.(vec%nslice==10*i).AND.(vec%ng==10*i).AND.(SIZE(vec%v)==10*i),'size of local vector')
  CALL vec%set(1.d0)
  CALL check(close_to(vec%dot(vec),10.d0*i),'dot product of local vector')
  IF(oft_env%use_gpu)THEN
    CALL vec%borrow_device(vd,OFT_ACCESS_READWRITE)
    CALL k_scale_r(vec%n,2.d0,vd)
    CALL vec%release_device(vd,OFT_ACCESS_READWRITE)
    CALL check(oft_dev_stats%bytes_alloc==nbytes+80*i,'device memory of local vector')
    CALL oft_dev_reset_stats
    CALL vec%stitch(1)
    CALL check_transfers(0,0,'stitch of local vector')
    CALL check(close_to(vec%sum(),20.d0*i),'device values of local vector')
  END IF
END DO
v0=>vec%v
CALL native_vector_setup_local(vec,30,seam)
CALL check(ASSOCIATED(v0,vec%v),'storage of local vector with the same size')
CALL vec%delete
CALL check(oft_dev_stats%bytes_alloc==nbytes,'device memory of deleted local vector')
END SUBROUTINE test_local_vectors
! Full local values and submatrices follow changes of the matrix
SUBROUTINE test_full(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: i,k,smax
INTEGER(i8) :: nbytes
CLASS(oft_matrix), POINTER :: a,r
TYPE(oft_native_submatrix), TARGET :: sub,subr
REAL(r8), POINTER, CONTIGUOUS :: va(:),vr(:),vd(:),vs(:)
smax=MERGE(3,1,oft_env%use_gpu)
nbytes=oft_dev_stats%bytes_alloc
CALL native_matrix_share(source,a)
CALL native_matrix_share(source,r)
CALL source%borrow_vals(vs,OFT_ACCESS_READ)
SELECT TYPE(a)
CLASS IS(oft_native_matrix)
SELECT TYPE(r)
CLASS IS(oft_native_matrix)
  CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
  CALL r%borrow_vals(vr,OFT_ACCESS_WRITE)
  va=vs; vr=vs
  CALL a%release_vals(va,OFT_ACCESS_WRITE)
  CALL r%release_vals(vr,OFT_ACCESS_WRITE)
  CALL native_matrix_setup_full(a,u)
  CALL native_matrix_setup_full(r,u)
  CALL sub%setup(a,u)
  CALL subr%setup(r,u)
  DO k=1,smax
    DO i=1,3 ! Change by borrowed values, on the device, and by a matrix operation
      IF(i==2)THEN
        IF(oft_env%use_gpu)THEN
          CALL a%borrow_device(vd,OFT_ACCESS_READWRITE)
          CALL k_scale_r(a%nnz,2.d0,vd)
          CALL a%release_device(vd,OFT_ACCESS_READWRITE)
        ELSE
          CALL a%borrow_vals(va,OFT_ACCESS_READWRITE)
          va=2.d0*va
          CALL a%release_vals(va,OFT_ACCESS_READWRITE)
        END IF
      ELSE IF(i==1)THEN
        CALL a%borrow_vals(va,OFT_ACCESS_READWRITE)
        va=2.d0*va
        CALL a%release_vals(va,OFT_ACCESS_READWRITE)
      ELSE
        CALL a%zero_rows(1,[k])
      END IF
      IF(i<3)THEN
        r%M=2.d0*r%M
      ELSE
        CALL r%zero_rows(1,[k])
      END IF
      r%full_current=.FALSE.
      CALL r%borrow_vals(vr,OFT_ACCESS_READ,full=.TRUE.)
      CALL check(ASSOCIATED(vr,r%Mfull),'pointer to full values')
      IF(oft_env%use_gpu)THEN
        ALLOCATE(va(a%nnz))
        CALL a%borrow_device(vd,OFT_ACCESS_READ,full=.TRUE.)
        CALL k_copy_r(a%nnz,vd,va)
        CALL a%release_device(vd,OFT_ACCESS_READ)
        CALL check(ALL(TRANSFER(va,[0_i8])==TRANSFER(vr,[0_i8])),'full values on the device')
        DEALLOCATE(va)
      END IF
      CALL a%borrow_vals(va,OFT_ACCESS_READ,full=.TRUE.)
      CALL check(ALL(TRANSFER(va,[0_i8])==TRANSFER(vr,[0_i8])),'full values on the host')
      CALL a%release_vals(va,OFT_ACCESS_READ)
      CALL r%release_vals(vr,OFT_ACCESS_READ)
      !---Submatrix values are replaced, whichever of their copies is stale
      IF(oft_env%use_gpu)THEN
        CALL sub%borrow_device(vd,MERGE(OFT_ACCESS_READ,OFT_ACCESS_READWRITE,k==1))
        CALL sub%release_device(vd,MERGE(OFT_ACCESS_READ,OFT_ACCESS_READWRITE,k==1))
      END IF
      CALL sub%update_slice
      CALL subr%update_slice
      CALL subr%borrow_vals(vr,OFT_ACCESS_READ)
      IF(oft_env%use_gpu)THEN
        ALLOCATE(va(sub%nnz))
        CALL sub%borrow_device(vd,OFT_ACCESS_READ)
        CALL k_copy_r(sub%nnz,vd,va)
        CALL sub%release_device(vd,OFT_ACCESS_READ)
        CALL check(ALL(TRANSFER(va,[0_i8])==TRANSFER(vr,[0_i8])),'submatrix values on the device')
        DEALLOCATE(va)
      END IF
      CALL sub%borrow_vals(va,OFT_ACCESS_READ)
      CALL check(ALL(TRANSFER(va,[0_i8])==TRANSFER(vr,[0_i8])),'submatrix values on the host')
      CALL sub%release_vals(va,OFT_ACCESS_READ)
      CALL subr%release_vals(vr,OFT_ACCESS_READ)
    END DO
  END DO
END SELECT
END SELECT
CALL source%release_vals(vs,OFT_ACCESS_READ)
CALL sub%delete; CALL subr%delete
CALL a%delete; CALL r%delete
DEALLOCATE(a,r)
CALL check(oft_dev_stats%bytes_alloc==nbytes,'device memory after submatrix and full values')
END SUBROUTINE test_full
! Matrix saved to a file
SUBROUTINE test_save(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
CLASS(oft_matrix), POINTER :: a
REAL(r8), POINTER, CONTIGUOUS :: vd(:)
REAL(r8), ALLOCATABLE :: vals(:)
CALL native_matrix_share(source,a)
SELECT TYPE(a)
CLASS IS(oft_native_matrix)
  CALL a%borrow_vals(vd,OFT_ACCESS_WRITE)
  vd=1.d0
  CALL a%release_vals(vd,OFT_ACCESS_WRITE)
  IF(oft_env%use_gpu)THEN
    CALL a%borrow_device(vd,OFT_ACCESS_READWRITE)
    CALL a%release_device(vd,OFT_ACCESS_READWRITE)
  END IF
  CALL a%save('native_device.h5','mat')
  ALLOCATE(vals(a%nnz))
  vals=0.d0
  CALL hdf5_read(vals,'native_device.h5','mat/M')
  CALL check(ALL(TRANSFER(vals,[0_i8])==TRANSFER(1.d0,0_i8)),'saved matrix')
END SELECT
CALL a%delete
DEALLOCATE(a)
END SUBROUTINE test_save
! LU and ILU factorizations use the current values of a matrix that was changed on the device
SUBROUTINE test_factor(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: i,j,k
REAL(r8), POINTER, CONTIGUOUS :: va(:),vr(:)
CLASS(oft_matrix), POINTER :: a,r
CLASS(oft_vector), POINTER :: b,x,xr
TYPE(oft_lusolver) :: lu(2)
TYPE(oft_ilusolver) :: ilu(2)
CALL native_matrix_share(source,a)
CALL native_matrix_share(source,r)
CALL u%new(b); CALL u%new(x); CALL u%new(xr)
lu(1)%A=>a; lu(2)%A=>r
ilu(1)%A=>a; ilu(2)%A=>r
ilu%package='native'
DO k=1,2 ! First factorization, then new values
  SELECT TYPE(a)
  CLASS IS(oft_native_matrix)
    SELECT TYPE(r)
    CLASS IS(oft_native_matrix)
      CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
      CALL r%borrow_vals(vr,OFT_ACCESS_WRITE)
      DO i=1,r%nr
        DO j=r%kr(i),r%kr(i+1)-1
          vr(j)=COS(0.21d0*j*k)
          IF(r%lc(j)==i)vr(j)=2.d2*k
        END DO
      END DO
      va=vr
      IF(oft_env%use_gpu)va=0.5d0*vr
      CALL a%release_vals(va,OFT_ACCESS_WRITE)
      CALL r%release_vals(vr,OFT_ACCESS_WRITE)
      IF(oft_env%use_gpu)THEN
        CALL a%borrow_device(va,OFT_ACCESS_READWRITE)
        CALL k_scale_r(a%nnz,2.d0,va)
        CALL a%release_device(va,OFT_ACCESS_READWRITE)
      END IF
    END SELECT
  END SELECT
  DO i=1,2
    CALL lu(i)%update(.FALSE.)
    CALL ilu(i)%update(.FALSE.)
  END DO
  CALL b%set(1.d0)
  CALL lu(1)%apply(x,b)
  CALL b%set(1.d0)
  CALL lu(2)%apply(xr,b)
  CALL check_solution(x,xr,'LU solution')
  CALL b%set(1.d0)
  CALL ilu(1)%apply(x,b)
  CALL b%set(1.d0)
  CALL ilu(2)%apply(xr,b)
  CALL check_solution(x,xr,'ILU solution')
END DO
DO i=1,2
  CALL lu(i)%delete
  CALL ilu(i)%delete
END DO
CALL a%delete; CALL r%delete
CALL b%delete; CALL x%delete; CALL xr%delete
DEALLOCATE(a,r,b,x,xr)
END SUBROUTINE test_factor
! Compare a solution with its reference, allowing for round-off in threaded solvers
SUBROUTINE check_solution(x,xr,msg)
CLASS(oft_vector), INTENT(inout) :: x,xr
CHARACTER(LEN=*), INTENT(in) :: msg
REAL(r8), POINTER, DIMENSION(:) :: vx,vr
REAL(r8) :: err,ref
NULLIFY(vx,vr)
CALL x%get_local(vx)
CALL xr%get_local(vr)
err=SUM(ABS(vx-vr))
ref=SUM(ABS(vr))
CALL check((ref>0.d0).AND.(err<1.d-12*ref),msg)
DEALLOCATE(vx,vr)
END SUBROUTINE check_solution
! A pattern is copied to the device once for all matrices and threads that use it
SUBROUTINE test_pattern(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: i
CLASS(oft_matrix), POINTER :: a
INTEGER(i4), POINTER, CONTIGUOUS :: kr(:),lc(:)
LOGICAL :: passed
INTEGER(i8) :: nbytes
TYPE(oft_native_pattern), POINTER :: pattern
TYPE(oft_native_matrix), TARGET :: diag
!---Device copy is removed with the last matrix that uses the pattern
nbytes=oft_dev_stats%bytes_alloc
diag%nr=10; diag%nc=10
ALLOCATE(diag%kr(11),diag%lc(10),diag%M(10))
diag%kr=[(i,i=1,11)]
diag%lc=[(i,i=1,10)]
CALL native_matrix_adopt_pattern(diag)
CALL native_pattern_borrow_device(diag%pattern,kr,lc)
CALL check(oft_dev_stats%bytes_alloc==nbytes+84,'memory of a pattern')
CALL diag%delete
CALL check(oft_dev_stats%bytes_alloc==nbytes,'memory of a deleted pattern')
!---Pattern shared by two matrices
CALL native_matrix_share(source,a)
CALL oft_dev_reset_stats
passed=.TRUE.
!$omp parallel do private(pattern,kr,lc) reduction(.AND.:passed)
DO i=1,20
  pattern=>source%pattern
  IF(MOD(i,2)==0)THEN
    SELECT TYPE(a)
    CLASS IS(oft_native_matrix)
      pattern=>a%pattern
    END SELECT
  END IF
  CALL native_pattern_borrow_device(pattern,kr,lc)
  passed=passed.AND.pattern_matches(source%nr,source%nnz,kr,lc,source%kr,source%lc)
END DO
CALL check(passed,'pattern on the device')
CALL check_transfers(2,0,'transfers of a shared pattern')
CALL a%delete
DEALLOCATE(a)
CALL check(oft_dev_stats%bytes_alloc==4*INT(source%nr+1+source%nnz,i8),'memory of a shared pattern')
END SUBROUTINE test_pattern
! Products with fewer rows than the limit stay on the host
SUBROUTINE test_min_size(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: i,limit
INTEGER(i8) :: nbytes
CLASS(oft_vector), POINTER :: x,y
CALL u%new(x); CALL u%new(y)
CALL x%set(1.d0)
limit=oft_env%gpu_min_size
nbytes=oft_dev_stats%bytes_alloc
source%offload=.TRUE.
DO i=1,0,-1
  oft_env%gpu_min_size=source%nr+i
  CALL source%apply(x,y)
  CALL check((oft_dev_stats%bytes_alloc==nbytes).EQV.(i==1),'offload by number of rows')
END DO
source%offload=.FALSE.
oft_env%gpu_min_size=limit
CALL x%delete; CALL y%delete
DEALLOCATE(x,y)
END SUBROUTINE test_min_size
! Conjugate gradients with a matrix that uses the device, see `test_gmres`
SUBROUTINE test_cg(source)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4) :: i,k,ipre,irun
INTEGER(i8) :: ntrans(2,2)
CHARACTER(LEN=40) :: msg
CLASS(oft_vector), POINTER :: x,xr,g,g0
CLASS(oft_matrix), POINTER :: a
REAL(r8), POINTER, CONTIGUOUS :: vs(:),va(:)
TYPE(oft_native_cg_solver) :: solver
CALL u%new(xr); CALL u%new(g0); CALL u%new(g)
CALL put_r(g0,g,1,0)
CALL g%delete
DEALLOCATE(g)
CALL native_matrix_share(source,a)
CALL source%borrow_vals(vs,OFT_ACCESS_READ)
SELECT TYPE(a)
CLASS IS(oft_native_matrix)
  CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
  DO i=1,source%nr ! Remove the null space of the Laplacian
    DO k=source%kr(i),source%kr(i+1)-1
      va(k)=vs(k)*MERGE(1.01d0,1.d0,source%lc(k)==i)
    END DO
  END DO
  CALL a%release_vals(va,OFT_ACCESS_WRITE)
  CALL source%release_vals(vs,OFT_ACCESS_READ)
  CALL a%assemble(xr)
  DO ipre=0,2
    WRITE(msg,'(A,I2)')'CG, preconditioner',ipre
    DO irun=0,MERGE(3,0,oft_env%use_gpu) ! Host, device, and 8 and 35 iterations on the device
      IF((irun>1).AND.(oft_env%nprocs>1))EXIT
      a%offload=(irun>0)
      solver%A=>a
      NULLIFY(solver%pre)
      IF(ipre==1)ALLOCATE(oft_diag_scale::solver%pre)
      IF(ipre==2)ALLOCATE(oft_identity_inv::solver%pre)
      IF(ipre>0)solver%pre%A=>a
      solver%its=4000; solver%atol=0.d0; solver%rtol=1.d-12
      IF(irun>1)THEN
        solver%its=MERGE(8,35,irun==2); solver%rtol=0.d0
      END IF
      CALL u%new(x); CALL u%new(g) ! Not on the device yet
      CALL g0%borrow_local(va,OFT_ACCESS_READ)
      CALL g%restore_local(va)
      CALL g0%release_local(va,OFT_ACCESS_READ,.FALSE.)
      CALL x%set(0.d0)
      CALL oft_dev_reset_stats
      CALL solver%apply(x,g)
      SELECT CASE(irun)
      CASE(0)
        CALL check(solver%cits>0.AND.solver%cits<4000,TRIM(msg)//' on the host')
        CALL check_transfers(0,0,TRIM(msg)//' without transfers')
        CALL xr%copy(x)
      CASE(1)
        CALL check(solver%cits>0.AND.solver%cits<4000,TRIM(msg)//' on the device')
        CALL near_check(x,xr,1.d-9,TRIM(msg)//' solution')
      CASE DEFAULT
        ntrans(:,irun-1)=[oft_dev_stats%nupload,oft_dev_stats%ndownload]
      END SELECT
      CALL solver%delete
      CALL x%delete; CALL g%delete
      DEALLOCATE(x,g)
    END DO
    IF((.NOT.oft_env%use_gpu).OR.(oft_env%nprocs>1))CYCLE
    CALL check(ALL(ntrans(:,1)==ntrans(:,2)),TRIM(msg)//' without transfers between iterations')
    CALL check((ntrans(1,2)<=8).AND.(ntrans(2,2)<=1),TRIM(msg)//' with few transfers')
    IF(ANY(ntrans(:,1)/=ntrans(:,2)).OR.(ntrans(1,2)>8))WRITE(*,*)'Transfers: ',ntrans
  END DO
END SELECT
CALL a%delete
CALL xr%delete; CALL g0%delete
DEALLOCATE(a,xr,g0)
END SUBROUTINE test_cg
! LU solver (cuDSS if available), directly and in block-Jacobi with one block, with vectors on the host and on the
! device. The solutions must agree, and nothing may be moved once the vectors are on the device
SUBROUTINE test_lu(source,single)
CLASS(oft_native_matrix), INTENT(inout) :: source
LOGICAL, INTENT(in) :: single
INTEGER(i4) :: i,k,isolve,irun,limit
REAL(r8) :: tol
LOGICAL :: dev_solve
CHARACTER(LEN=60) :: msg
CLASS(oft_vector), POINTER :: x,xr,g,g0
CLASS(oft_matrix), POINTER :: a
CLASS(oft_solver), POINTER :: solver
REAL(r8), POINTER, CONTIGUOUS :: vs(:),va(:)
TYPE(oft_lusolver) :: lu
lu%package='lapack'
dev_solve=.FALSE.
#if defined(HAVE_CUDSS)
IF(oft_env%use_gpu)lu%package='cudss'
#if defined(OFT_GPU_NVIDIA)
dev_solve=oft_env%use_gpu
#endif
#endif
lu%single_prec=single
tol=MERGE(1.d-3,1.d-10,single)
limit=oft_env%gpu_min_vec_size
CALL u%new(xr); CALL u%new(g0); CALL u%new(g)
CALL put_r(g0,g,1,0)
CALL g%delete
DEALLOCATE(g)
CALL native_matrix_share(source,a)
CALL source%borrow_vals(vs,OFT_ACCESS_READ)
SELECT TYPE(a)
CLASS IS(oft_native_matrix)
  DO isolve=1,2
    WRITE(msg,'(3A)')TRIM(lu%package),MERGE(' FP32',' FP64',single),MERGE(' in block-Jacobi','                ',isolve==2)
    IF((isolve==1).AND.(oft_env%nprocs>1))CYCLE
    IF(isolve==1)THEN
      ALLOCATE(solver, source=lu)
    ELSE
      ALLOCATE(oft_bjprecond::solver)
      SELECT TYPE(solver)
      CLASS IS(oft_bjprecond)
        solver%nlocal=1
        ALLOCATE(solver%pre, source=lu)
      END SELECT
    END IF
    solver%A=>a
    DO k=1,3 ! New values, without repeating the analysis
      CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
      DO i=1,source%nnz
        va(i)=vs(i)*(1.d0+0.02d0*k*COS(REAL(i,r8)))
      END DO
      DO i=1,source%nr
        va(source%kr(i):source%kr(i+1)-1)=va(source%kr(i):source%kr(i+1)-1) &
          *MERGE(1.5d0,1.d0,source%lc(source%kr(i):source%kr(i+1)-1)==i)
      END DO
      CALL a%release_vals(va,OFT_ACCESS_WRITE)
      CALL a%assemble(xr)
      CALL solver%update(.FALSE.)
      DO irun=0,MERGE(4,0,oft_env%use_gpu) ! Host, device (3 times), and host as the vectors are too small
        oft_env%gpu_min_vec_size=MERGE(0,u%n+1,(irun>0).AND.(irun<4))
        IF(irun<2)THEN
          CALL u%new(x); CALL u%new(g)
          CALL g0%borrow_local(va,OFT_ACCESS_READ)
          CALL g%restore_local(va)
          CALL g0%release_local(va,OFT_ACCESS_READ,.FALSE.)
          IF(irun==1)THEN ! Leave the values only on the device, as in a Krylov solver
            SELECT TYPE(g)
            CLASS IS(oft_native_vector)
              CALL g%borrow_device(va,OFT_ACCESS_READWRITE)
              CALL g%release_device(va,OFT_ACCESS_READWRITE)
            END SELECT
          END IF
        END IF
        IF(irun>0)CALL x%set(0.d0)
        CALL oft_dev_reset_stats
        CALL solver%apply(x,g)
        IF(irun==0)THEN
          CALL xr%copy(x)
          IF(oft_env%nprocs==1)THEN ! Not an exact solver with several processes
            CALL a%apply(x,g)
            CALL near_check(g,g0,tol,TRIM(msg)//' residual')
          END IF
          CALL x%delete; CALL g%delete
          DEALLOCATE(x,g)
          CYCLE
        END IF
        IF(dev_solve.AND.(oft_env%nprocs==1))THEN
          IF(irun==2.OR.irun==3)CALL check_transfers(0,0,TRIM(msg)//' without transfers')
          IF(irun==4)THEN ! Only the right hand side is needed on the host
            CALL check((oft_dev_stats%nupload==0).AND.(oft_dev_stats%ndownload>0),TRIM(msg)//' below the size limit')
          END IF
        END IF
        CALL near_check(x,xr,tol,TRIM(msg)//' solution')
      END DO
      IF(oft_env%use_gpu)THEN
        CALL x%delete; CALL g%delete
        DEALLOCATE(x,g)
      END IF
#ifdef HAVE_CUDSS
      IF(isolve==1)CALL check_analyses(solver,TRIM(msg))
      SELECT TYPE(solver)
      CLASS IS(oft_bjprecond)
        CALL check_analyses(solver%solvers(1)%s,TRIM(msg))
      END SELECT
#endif
    END DO
    IF(single.AND.(oft_env%nprocs==1))CALL check_nan(solver,TRIM(msg))
    CALL solver%delete
    DEALLOCATE(solver)
  END DO
END SELECT
CALL source%release_vals(vs,OFT_ACCESS_READ)
oft_env%gpu_min_vec_size=limit
CALL a%delete
CALL xr%delete; CALL g0%delete
DEALLOCATE(a,xr,g0)
END SUBROUTINE test_lu
! Block-Jacobi with one block on 2 processes, where the first owns all rows of a tridiagonal matrix and the
! second only holds copies of three of them. Both must take part in the same exchanges, and get the solution
SUBROUTINE test_single_owner
INTEGER(i4), PARAMETER :: n=12,ioff=4
INTEGER(i4) :: i,j,nloc,nnz
LOGICAL :: owner
TYPE(oft_seam), TARGET :: seam
TYPE(oft_map), TARGET :: map
TYPE(oft_graph), TARGET :: graph
TYPE(seam_list) :: seams(1)
TYPE(map_list) :: maps(1)
TYPE(oft_graph_ptr) :: graphs(1,1)
TYPE(oft_bjprecond) :: solver
CLASS(oft_vector), POINTER :: x,xr,g
CLASS(oft_matrix), POINTER :: a
REAL(r8), POINTER, CONTIGUOUS :: va(:)
IF(oft_env%nprocs/=2)CALL oft_abort('Test requires 2 processes','test_single_owner',__FILE__)
owner=(oft_env%rank==0)
nloc=MERGE(n,3,owner)
!---Rows ioff+1 to ioff+3 are shared
seam%nproc_con=u%stitch_info%nproc_con
seam%proc_split=u%stitch_info%proc_split
seam%proc_con=>u%stitch_info%proc_con
seam%send_reqs=>u%stitch_info%send_reqs
seam%recv_reqs=>u%stitch_info%recv_reqs
seam%nbe=3; seam%nbemax=3; seam%nle=3
ALLOCATE(seam%be(nloc),seam%lbe(3),seam%leo(3),seam%kle(0:2),seam%lle(2,3))
seam%lbe=[(MERGE(ioff,0,owner)+i,i=1,3)]
seam%be=.FALSE.
seam%be(seam%lbe)=.TRUE.
seam%leo=owner
seam%kle=[1,1,4]
DO i=1,3
  seam%lle(:,i)=[i,-1]
END DO
map%n=nloc; map%ng=n; map%nslice=MERGE(n,0,owner)
ALLOCATE(map%slice(map%nslice),map%lge(nloc))
map%slice=[(i,i=1,map%nslice)]
map%lge=[(INT(i+MERGE(0,ioff,owner),i8),i=1,nloc)]
seams(1)%s=>seam
maps(1)%m=>map
CALL create_vector(x,seams,maps,native=.TRUE.)
CALL x%new(xr); CALL x%new(g)
!---Tridiagonal matrix, as a sum of contributions from both processes
graph%nr=nloc; graph%nc=nloc; graph%nrg=n; graph%ncg=n
ALLOCATE(graph%kr(nloc+1),graph%lc(3*nloc))
nnz=0
DO i=1,nloc
  graph%kr(i)=nnz+1
  DO j=MAX(1,i-1),MIN(nloc,i+1)
    nnz=nnz+1
    graph%lc(nnz)=j
  END DO
END DO
graph%kr(nloc+1)=nnz+1
graph%nnz=nnz
graphs(1,1)%g=>graph
CALL create_matrix(a,graphs,x,x,native=.TRUE.)
SELECT TYPE(a)
CLASS IS(oft_native_matrix)
  CALL a%borrow_vals(va,OFT_ACCESS_WRITE)
  DO i=1,a%nr
    DO j=a%kr(i),a%kr(i+1)-1
      va(j)=MERGE(3.d0,-1.d0,a%lc(j)==i)
    END DO
  END DO
  CALL a%release_vals(va,OFT_ACCESS_WRITE)
  a%offload=oft_env%use_gpu
END SELECT
CALL a%assemble(x)
!---Solution is known
CALL xr%borrow_local(va,OFT_ACCESS_WRITE)
DO i=1,nloc
  va(i)=SIN(REAL(map%lge(i),r8))
END DO
CALL xr%release_local(va,OFT_ACCESS_WRITE,.FALSE.)
CALL a%apply(xr,g)
solver%A=>a
solver%nlocal=1
ALLOCATE(oft_lusolver::solver%pre)
SELECT TYPE(pre=>solver%pre)
CLASS IS(oft_lusolver)
  pre%package='lapack'
END SELECT
DO i=1,2
  CALL x%set(0.d0)
  CALL solver%apply(x,g)
  CALL near_check(x,xr,1.d-12,'block-Jacobi with one process owning all rows')
END DO
CALL solver%delete
CALL a%delete
CALL x%delete; CALL xr%delete; CALL g%delete
DEALLOCATE(a,x,xr,g)
END SUBROUTINE test_single_owner
! A zero right hand side has the solution zero, but one without valid numbers must not
SUBROUTINE check_nan(solver,msg)
CLASS(oft_solver), INTENT(inout) :: solver
CHARACTER(LEN=*), INTENT(in) :: msg
INTEGER(i4) :: irun,itest
CLASS(oft_vector), POINTER :: x,g
REAL(r8), POINTER, CONTIGUOUS :: vals(:)
CALL u%new(x); CALL u%new(g)
DO irun=0,MERGE(1,0,oft_env%use_gpu) ! Host and device
  oft_env%gpu_min_vec_size=MERGE(0,u%n+1,irun==1)
  DO itest=1,2
    CALL g%borrow_local(vals,OFT_ACCESS_WRITE)
    vals=0.d0
    IF(itest==2)vals=TRANSFER(INT(z'7FF8000000000000',i8),1.d0)
    CALL g%release_local(vals,OFT_ACCESS_WRITE,.FALSE.)
    CALL x%set(1.d0)
    CALL solver%apply(x,g)
    CALL x%borrow_local(vals,OFT_ACCESS_READ)
    IF(itest==1)THEN
      CALL check(ALL(vals==0.d0),msg//' with a zero right hand side')
    ELSE
      CALL check(.NOT.ALL(ABS(vals)<1.d99),msg//' hides invalid numbers')
    END IF
    CALL x%release_local(vals,OFT_ACCESS_READ,.FALSE.)
  END DO
END DO
CALL x%delete; CALL g%delete
DEALLOCATE(x,g)
END SUBROUTINE check_nan
#ifdef HAVE_CUDSS
! Only one analysis for matrices with the same pattern
SUBROUTINE check_analyses(solver,msg)
CLASS(oft_solver), INTENT(in) :: solver
CHARACTER(LEN=*), INTENT(in) :: msg
REAL(r8) :: stats(12)
SELECT TYPE(solver)
CLASS IS(oft_lusolver)
  IF(TRIM(solver%package)/='cudss')RETURN
  CALL oft_cudss_stats(solver%cudss_struct%f_factors,stats)
  CALL check(NINT(stats(5))==1,msg//' repeats the analysis')
END SELECT
END SUBROUTINE check_analyses
#endif
#ifdef HAVE_CUDSS
! Solutions that cuDSS has to check on the host, with vectors on the device: both have a usable
! solution and must not stop. 1: singular matrix with a right hand side in its range (a pivot is
! replaced), 2: nearly singular matrix (the solution is very large, but no pivot is replaced)
SUBROUTINE test_lu_checks()
INTEGER(i4) :: i,k,n,itest,limit
REAL(r8) :: rmax,xmax,gmax
REAL(r8), POINTER, CONTIGUOUS :: xvals(:)
CLASS(oft_vector), POINTER :: x,g,r
TYPE(oft_native_matrix), TARGET :: b
TYPE(oft_lusolver) :: lu
CHARACTER(LEN=20) :: msg
n=u%n
b%nr=n; b%nc=n; b%nrg=n; b%ncg=n; b%nnz=3*n-2
b%nrslice=n; b%ncslice=n
b%ni=1; b%nj=1
ALLOCATE(b%kr(n+1),b%lc(b%nnz),b%M(b%nnz))
SELECT TYPE(u)
CLASS IS(oft_native_vector)
  b%i_map=>u%map; b%j_map=>u%map
END SELECT
limit=oft_env%gpu_min_vec_size
oft_env%gpu_min_vec_size=0
lu%package='cudss'
lu%A=>b
CALL u%new(x); CALL u%new(g); CALL u%new(r)
DO itest=1,2
  WRITE(msg,'(A,I1)')'cuDSS solution ',itest
  !---One-dimensional Laplacian with natural boundary conditions, and a very small shift
  k=0
  DO i=1,n
    b%kr(i)=k+1
    IF(i>1)THEN
      k=k+1; b%lc(k)=i-1; b%M(k)=-1.d0
    END IF
    k=k+1; b%lc(k)=i; b%M(k)=MERGE(1.d0,2.d0,(i==1).OR.(i==n))+MERGE(2.d-13,0.d0,itest==2)
    IF(i<n)THEN
      k=k+1; b%lc(k)=i+1; b%M(k)=-1.d0
    END IF
  END DO
  b%kr(n+1)=k+1
  CALL b%host_changed()
  CALL g%borrow_local(xvals,OFT_ACCESS_WRITE)
  xvals=MERGE(1.d0,0.d0,itest==2)
  IF(itest==1)THEN
    xvals(1)=1.d0; xvals(n)=-1.d0
  END IF
  CALL g%release_local(xvals,OFT_ACCESS_WRITE,.FALSE.)
  CALL lu%update(.FALSE.)
  CALL x%set(0.d0)
  CALL lu%apply(x,g)
  CALL check((lu%cudss_struct%nreplaced>0).EQV.(itest==1),msg//' has wrong number of replaced pivots')
  !---Residual relative to the size of its terms
  CALL b%apply(x,r)
  CALL r%add(1.d0,-1.d0,g)
  xmax=norm_max(x); gmax=norm_max(g); rmax=norm_max(r)
  CALL check((xmax>1.d12*gmax).EQV.(itest==2),msg//' has wrong size')
  CALL check(rmax<1.d-14*REAL(n,r8)*(gmax+4.d0*xmax),msg//' is inaccurate')
END DO
CALL lu%delete
CALL x%delete; CALL g%delete; CALL r%delete
DEALLOCATE(x,g,r)
oft_env%gpu_min_vec_size=limit
END SUBROUTINE test_lu_checks
! Largest magnitude of a vector
FUNCTION norm_max(x) RESULT(xmax)
CLASS(oft_vector), INTENT(inout) :: x
REAL(r8) :: xmax
REAL(r8), POINTER, CONTIGUOUS :: vals(:)
CALL x%borrow_local(vals,OFT_ACCESS_READ)
xmax=MAXVAL(ABS(vals))
CALL x%release_local(vals,OFT_ACCESS_READ,.FALSE.)
END FUNCTION norm_max
#endif
! Misuse that must stop the run
SUBROUTINE test_misuse(source,test_id)
CLASS(oft_native_matrix), INTENT(inout) :: source
INTEGER(i4), INTENT(in) :: test_id
REAL(r8), POINTER, CONTIGUOUS :: vals(:)
SELECT CASE(test_id)
CASE(4)
  CALL source%borrow_vals(vals,OFT_ACCESS_ACCUMULATE) ! Mode is not available
CASE(5)
  CALL source%borrow_vals(vals,OFT_ACCESS_WRITE,full=.TRUE.) ! Read only
CASE(6)
  ALLOCATE(vals(source%nnz))
  CALL source%release_vals(vals,OFT_ACCESS_READ) ! Not borrowed
CASE(7)
  SELECT TYPE(u)
  CLASS IS(oft_native_vector)
    CALL u%borrow_device(vals,OFT_ACCESS_READ) ! Offload is not enabled
  END SELECT
END SELECT
END SUBROUTINE test_misuse
END PROGRAM test_native_device
