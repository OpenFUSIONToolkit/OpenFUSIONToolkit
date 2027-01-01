!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file gpu_lib.F90
!
!> Interface to the GPU vendor's linear algebra libraries
!!
!! Array arguments that are already on the device are used in place, all others are moved for
!! the duration of the call. Every call waits for completion. Calls from several
!! threads are serialized.
!!
!! | Backend | Libraries |
!! |---------|-----------|
!! | `nvidia` | cuSPARSE, cuBLAS and cuSOLVER, through `gpu_nvidia_bridge.c` |
!! | `amd` | rocSPARSE, rocBLAS and rocSOLVER, through `gpu_amd_bridge.c` |
!! | `shadow` | The same operations on the CPU |
!!
!! Functions return an error flag, which @ref gpu_lib_error converts to a message.
!!
!! @warning This module must not use @ref oft_base, see @ref oft_device_kernels
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_lin_alg
!---------------------------------------------------------------------------------
MODULE oft_gpu_lib
USE, INTRINSIC :: iso_c_binding, ONLY: c_int, c_int64_t, c_ptr, c_null_ptr, c_associated, c_loc
#ifdef OFT_GPU_OFFLOAD
USE omp_lib, ONLY: omp_get_default_device
#endif
USE oft_local, ONLY: i4, i8, r8, c8
USE oft_native_kernels_dev, ONLY: nkd_csr_matvec, nkd_dense_mirror, nkd_dense_identity
IMPLICIT NONE
PRIVATE
!---------------------------------------------------------------------------------
!> Library data for products with one CSR matrix
!!
!! Holds the analysis of the matrix structure, which is made by the first product and used
!! by all later ones. Free it with @ref gpu_csr_free before the matrix is removed from the
!! device. As for @ref oft_device::oft_dev_array "oft_dev_array", copies of an object that holds a
!! plan do not own it, and the object must stay at one address.
!---------------------------------------------------------------------------------
TYPE, PUBLIC :: gpu_csr_plan
  PRIVATE
  TYPE(c_ptr) :: handle = c_null_ptr !< Library object
  TYPE(c_ptr) :: owner = c_null_ptr !< Address of the plan that created `handle` (detects copies)
END TYPE gpu_csr_plan
!---------------------------------------------------------------------------------
!> CSR matrix-vector product with a vendor library, \f$ y = M x \f$
!!
!! Complex matrices need complex vectors.
!---------------------------------------------------------------------------------
INTERFACE gpu_csr_matvec
  MODULE PROCEDURE csr_matvec_rr
  MODULE PROCEDURE csr_matvec_rc
  MODULE PROCEDURE csr_matvec_cc
END INTERFACE gpu_csr_matvec
!---------------------------------------------------------------------------------
!> Product of a dense matrix with one or more vectors, \f$ Y = A X \f$ or \f$ Y = A^T X \f$
!---------------------------------------------------------------------------------
INTERFACE gpu_dense_mult
  MODULE PROCEDURE dense_mult_rr
  MODULE PROCEDURE dense_mult_rc
  MODULE PROCEDURE dense_mult_cr
  MODULE PROCEDURE dense_mult_cc
END INTERFACE gpu_dense_mult
!---------------------------------------------------------------------------------
!> Cholesky factorization \f$ A = U^H U \f$ of a dense symmetric or Hermitian matrix in place
!---------------------------------------------------------------------------------
INTERFACE gpu_chol_factor
  MODULE PROCEDURE chol_factor_r
  MODULE PROCEDURE chol_factor_c
END INTERFACE gpu_chol_factor
!---------------------------------------------------------------------------------
!> Solve \f$ A X = B \f$ with a factor from @ref gpu_chol_factor
!---------------------------------------------------------------------------------
INTERFACE gpu_chol_solve
  MODULE PROCEDURE chol_solve_r
  MODULE PROCEDURE chol_solve_c
END INTERFACE gpu_chol_solve
!---------------------------------------------------------------------------------
!> Replace a factor from @ref gpu_chol_factor by the full inverse (both triangles)
!---------------------------------------------------------------------------------
INTERFACE gpu_chol_inverse
  MODULE PROCEDURE chol_inverse_r
  MODULE PROCEDURE chol_inverse_c
END INTERFACE gpu_chol_inverse
!---------------------------------------------------------------------------------
!> LU factorization of a dense matrix in place, with row pivoting
!---------------------------------------------------------------------------------
INTERFACE gpu_lu_factor
  MODULE PROCEDURE lu_factor_r
  MODULE PROCEDURE lu_factor_c
END INTERFACE gpu_lu_factor
!---------------------------------------------------------------------------------
!> Solve \f$ A X = B \f$ with factors from @ref gpu_lu_factor
!---------------------------------------------------------------------------------
INTERFACE gpu_lu_solve
  MODULE PROCEDURE lu_solve_r
  MODULE PROCEDURE lu_solve_c
END INTERFACE gpu_lu_solve
!---------------------------------------------------------------------------------
!> Compute the inverse with factors from @ref gpu_lu_factor
!!
!! There is no library function to do this in place, so it needs memory for a second matrix.
!---------------------------------------------------------------------------------
INTERFACE gpu_lu_inverse
  MODULE PROCEDURE lu_inverse_r
  MODULE PROCEDURE lu_inverse_c
END INTERFACE gpu_lu_inverse
#ifdef OFT_GPU_OFFLOAD
!---Interfaces to "gpu_nvidia_bridge.c" and "gpu_amd_bridge.c" (all arrays are device addresses)
INTERFACE
!------------------------------------------------------------------------------
!> Create library data for one CSR matrix
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_csr_create_c(handle,device,nr,nc,nnz,cmplx,kr,lc,vals) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_int
    TYPE(c_ptr), INTENT(out) :: handle !< Library object
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int), VALUE, INTENT(in) :: nr !< Number of rows
    INTEGER(c_int), VALUE, INTENT(in) :: nc !< Number of columns
    INTEGER(c_int), VALUE, INTENT(in) :: nnz !< Number of non-zeros
    INTEGER(c_int), VALUE, INTENT(in) :: cmplx !< Complex values (1/0)
    TYPE(c_ptr), VALUE, INTENT(in) :: kr !< Row pointer
    TYPE(c_ptr), VALUE, INTENT(in) :: lc !< Column list
    TYPE(c_ptr), VALUE, INTENT(in) :: vals !< Matrix values
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_gpu_csr_create_c
!------------------------------------------------------------------------------
!> CSR matrix-vector product
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_csr_apply_c(handle,device,cmplx,x,y) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_int
    TYPE(c_ptr), VALUE, INTENT(in) :: handle !< Library object
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int), VALUE, INTENT(in) :: cmplx !< Complex vectors (1/0)
    TYPE(c_ptr), VALUE, INTENT(in) :: x !< Source vector
    TYPE(c_ptr), VALUE, INTENT(in) :: y !< Result
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_gpu_csr_apply_c
!------------------------------------------------------------------------------
!> Free library data of a CSR matrix
!------------------------------------------------------------------------------
  SUBROUTINE oft_gpu_csr_free_c(handle) BIND(C)
    IMPORT c_ptr
    TYPE(c_ptr), INTENT(inout) :: handle !< Library object (null on return)
  END SUBROUTINE oft_gpu_csr_free_c
!------------------------------------------------------------------------------
!> Product of a dense matrix with one or more vectors
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_dense_mult_c(device,cmat,cvec,trans,nr,nc,nrhs,a,x,y) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_int
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int), VALUE, INTENT(in) :: cmat !< Complex matrix (1/0)
    INTEGER(c_int), VALUE, INTENT(in) :: cvec !< Complex vectors (1/0)
    INTEGER(c_int), VALUE, INTENT(in) :: trans !< Use transposed matrix (1/0)
    INTEGER(c_int), VALUE, INTENT(in) :: nr !< Number of rows
    INTEGER(c_int), VALUE, INTENT(in) :: nc !< Number of columns
    INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of vectors
    TYPE(c_ptr), VALUE, INTENT(in) :: a !< Matrix
    TYPE(c_ptr), VALUE, INTENT(in) :: x !< Source vectors
    TYPE(c_ptr), VALUE, INTENT(in) :: y !< Results
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_gpu_dense_mult_c
!------------------------------------------------------------------------------
!> Free device memory
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_free_memory_c(device) RESULT(nbytes) BIND(C)
    IMPORT c_int, c_int64_t
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int64_t) :: nbytes !< Size in bytes (-1 if unknown)
  END FUNCTION oft_gpu_free_memory_c
!------------------------------------------------------------------------------
!> Factor a dense matrix in place
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_factor_c(device,cmplx,n,a,ipiv) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_int
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int), VALUE, INTENT(in) :: cmplx !< Complex values (1/0)
    INTEGER(c_int), VALUE, INTENT(in) :: n !< Size of matrix
    TYPE(c_ptr), VALUE, INTENT(in) :: a !< Matrix
    TYPE(c_ptr), VALUE, INTENT(in) :: ipiv !< Pivots of LU factorization (null for Cholesky)
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_gpu_factor_c
!------------------------------------------------------------------------------
!> Solve with a factored dense matrix
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_solve_c(device,cmplx,n,nrhs,a,ipiv,b) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_int
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int), VALUE, INTENT(in) :: cmplx !< Complex values (1/0)
    INTEGER(c_int), VALUE, INTENT(in) :: n !< Size of matrix
    INTEGER(c_int), VALUE, INTENT(in) :: nrhs !< Number of right hand sides
    TYPE(c_ptr), VALUE, INTENT(in) :: a !< Factors
    TYPE(c_ptr), VALUE, INTENT(in) :: ipiv !< Pivots of LU factorization (null for Cholesky)
    TYPE(c_ptr), VALUE, INTENT(in) :: b !< Right hand sides and solutions
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_gpu_solve_c
!------------------------------------------------------------------------------
!> Upper triangle of the inverse from a Cholesky factor
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_chol_inverse_c(device,cmplx,n,a) RESULT(ierr) BIND(C)
    IMPORT c_ptr, c_int
    INTEGER(c_int), VALUE, INTENT(in) :: device !< Device number
    INTEGER(c_int), VALUE, INTENT(in) :: cmplx !< Complex values (1/0)
    INTEGER(c_int), VALUE, INTENT(in) :: n !< Size of matrix
    TYPE(c_ptr), VALUE, INTENT(in) :: a !< Factor and inverse
    INTEGER(c_int) :: ierr !< Error flag
  END FUNCTION oft_gpu_chol_inverse_c
!------------------------------------------------------------------------------
!> Largest device work space used by factorizations
!------------------------------------------------------------------------------
  FUNCTION oft_gpu_max_work_c() RESULT(nbytes) BIND(C)
    IMPORT c_int64_t
    INTEGER(c_int64_t) :: nbytes !< Size in bytes
  END FUNCTION oft_gpu_max_work_c
END INTERFACE
#endif
PUBLIC gpu_lib_error, gpu_csr_matvec, gpu_csr_free, gpu_dense_mult
PUBLIC gpu_chol_factor, gpu_chol_solve, gpu_chol_inverse, gpu_lu_factor, gpu_lu_solve, gpu_lu_inverse, gpu_max_work, gpu_free_memory
CONTAINS
!---------------------------------------------------------------------------------
!> Get the message for an error flag of this module
!---------------------------------------------------------------------------------
FUNCTION gpu_lib_error(ierr) RESULT(msg)
INTEGER(i4), INTENT(in) :: ierr !< Error flag
CHARACTER(LEN=60) :: msg !< Message
SELECT CASE(ierr)
CASE(0)
  msg='No error'
CASE(2)
  msg='Not enough GPU memory'
CASE(3)
  msg='Matrix is singular or not positive definite'
CASE DEFAULT
  msg='GPU library call failed'
END SELECT
END FUNCTION gpu_lib_error
!---------------------------------------------------------------------------------
!> Free the library data of a CSR matrix
!!
!! Does nothing if there is none. On a copy of the object that created it this only
!! resets the copy.
!---------------------------------------------------------------------------------
SUBROUTINE gpu_csr_free(plan)
TYPE(gpu_csr_plan), TARGET, INTENT(inout) :: plan !< Library data
#ifdef OFT_GPU_OFFLOAD
IF(C_ASSOCIATED(plan%handle))THEN
  !$omp critical (oft_gpu_lib_call)
  IF(C_ASSOCIATED(plan%owner,C_LOC(plan)))CALL oft_gpu_csr_free_c(plan%handle)
  !$omp end critical (oft_gpu_lib_call)
END IF
#endif
plan%handle=c_null_ptr
plan%owner=c_null_ptr
END SUBROUTINE gpu_csr_free
#ifdef OFT_GPU_OFFLOAD
!---------------------------------------------------------------------------------
!> CSR matrix-vector product with the vendor library, from device addresses
!---------------------------------------------------------------------------------
SUBROUTINE csr_matvec_dev(plan,nr,nc,nnz,cmat,cvec,kr,lc,vals,x,y,ierr)
TYPE(gpu_csr_plan), TARGET, INTENT(inout) :: plan !< Library data (created on first use)
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nc !< Number of columns
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), INTENT(in) :: cmat !< Complex matrix (1/0)
INTEGER(i4), INTENT(in) :: cvec !< Complex vectors (1/0)
TYPE(c_ptr), INTENT(in) :: kr !< Row pointer
TYPE(c_ptr), INTENT(in) :: lc !< Column list
TYPE(c_ptr), INTENT(in) :: vals !< Matrix values
TYPE(c_ptr), INTENT(in) :: x !< Source vector
TYPE(c_ptr), INTENT(in) :: y !< Result
INTEGER(i4), INTENT(out) :: ierr !< Error flag
INTEGER(i4) :: device
device=omp_get_default_device()
ierr=0
!$omp critical (oft_gpu_lib_call)
IF(.NOT.C_ASSOCIATED(plan%handle))THEN
  ierr=oft_gpu_csr_create_c(plan%handle,device,nr,nc,nnz,cmat,kr,lc,vals)
  plan%owner=C_LOC(plan)
END IF
IF(ierr==0)ierr=oft_gpu_csr_apply_c(plan%handle,device,cvec,x,y)
!$omp end critical (oft_gpu_lib_call)
END SUBROUTINE csr_matvec_dev
#endif
!---------------------------------------------------------------------------------
!> CSR matrix-vector product (real matrix, real vectors)
!---------------------------------------------------------------------------------
SUBROUTINE csr_matvec_rr(plan,nr,nc,nnz,kr,lc,vals,x,y,ierr)
TYPE(gpu_csr_plan), TARGET, INTENT(inout) :: plan !< Library data of this matrix
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nc !< Number of columns
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), TARGET, INTENT(in) :: kr(nr+1) !< Row pointer, must have a device copy [nr+1]
INTEGER(i4), TARGET, INTENT(in) :: lc(nnz) !< Column list, must have a device copy [nnz]
REAL(r8), TARGET, INTENT(in) :: vals(nnz) !< Matrix values, must have a device copy [nnz]
REAL(r8), TARGET, INTENT(in) :: x(nc) !< Source vector [nc]
REAL(r8), TARGET, INTENT(inout) :: y(nr) !< Result [nr]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: kr,lc,vals,x) map(from: y)
!$omp target data use_device_addr(kr,lc,vals,x,y)
CALL csr_matvec_dev(plan,nr,nc,nnz,0,0,C_LOC(kr),C_LOC(lc),C_LOC(vals),C_LOC(x),C_LOC(y),ierr)
!$omp end target data
!$omp end target data
#else
CALL nkd_csr_matvec(nr,nc,nnz,kr,lc,vals,x,y)
ierr=0
#endif
END SUBROUTINE csr_matvec_rr
!---------------------------------------------------------------------------------
!> CSR matrix-vector product (real matrix, complex vectors)
!---------------------------------------------------------------------------------
SUBROUTINE csr_matvec_rc(plan,nr,nc,nnz,kr,lc,vals,x,y,ierr)
TYPE(gpu_csr_plan), TARGET, INTENT(inout) :: plan !< Library data of this matrix
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nc !< Number of columns
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), TARGET, INTENT(in) :: kr(nr+1) !< Row pointer, must have a device copy [nr+1]
INTEGER(i4), TARGET, INTENT(in) :: lc(nnz) !< Column list, must have a device copy [nnz]
REAL(r8), TARGET, INTENT(in) :: vals(nnz) !< Matrix values, must have a device copy [nnz]
COMPLEX(c8), TARGET, INTENT(in) :: x(nc) !< Source vector [nc]
COMPLEX(c8), TARGET, INTENT(inout) :: y(nr) !< Result [nr]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: kr,lc,vals,x) map(from: y)
!$omp target data use_device_addr(kr,lc,vals,x,y)
CALL csr_matvec_dev(plan,nr,nc,nnz,0,1,C_LOC(kr),C_LOC(lc),C_LOC(vals),C_LOC(x),C_LOC(y),ierr)
!$omp end target data
!$omp end target data
#else
CALL nkd_csr_matvec(nr,nc,nnz,kr,lc,vals,x,y)
ierr=0
#endif
END SUBROUTINE csr_matvec_rc
!---------------------------------------------------------------------------------
!> CSR matrix-vector product (complex matrix, complex vectors)
!---------------------------------------------------------------------------------
SUBROUTINE csr_matvec_cc(plan,nr,nc,nnz,kr,lc,vals,x,y,ierr)
TYPE(gpu_csr_plan), TARGET, INTENT(inout) :: plan !< Library data of this matrix
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nc !< Number of columns
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), TARGET, INTENT(in) :: kr(nr+1) !< Row pointer, must have a device copy [nr+1]
INTEGER(i4), TARGET, INTENT(in) :: lc(nnz) !< Column list, must have a device copy [nnz]
COMPLEX(c8), TARGET, INTENT(in) :: vals(nnz) !< Matrix values, must have a device copy [nnz]
COMPLEX(c8), TARGET, INTENT(in) :: x(nc) !< Source vector [nc]
COMPLEX(c8), TARGET, INTENT(inout) :: y(nr) !< Result [nr]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: kr,lc,vals,x) map(from: y)
!$omp target data use_device_addr(kr,lc,vals,x,y)
CALL csr_matvec_dev(plan,nr,nc,nnz,1,1,C_LOC(kr),C_LOC(lc),C_LOC(vals),C_LOC(x),C_LOC(y),ierr)
!$omp end target data
!$omp end target data
#else
CALL nkd_csr_matvec(nr,nc,nnz,kr,lc,vals,x,y)
ierr=0
#endif
END SUBROUTINE csr_matvec_cc
!---------------------------------------------------------------------------------
!> Product of a dense matrix with one or more vectors (real matrix, real vectors)
!---------------------------------------------------------------------------------
SUBROUTINE dense_mult_rr(trans,nr,nc,nrhs,a,x,y,ierr)
LOGICAL, INTENT(in) :: trans !< Use the transposed matrix (without conjugation)?
INTEGER(i4), INTENT(in) :: nr !< Number of rows of `a`
INTEGER(i4), INTENT(in) :: nc !< Number of columns of `a`
INTEGER(i4), INTENT(in) :: nrhs !< Number of vectors
REAL(r8), TARGET, INTENT(in) :: a(nr,nc) !< Matrix values [nr,nc]
REAL(r8), TARGET, INTENT(in) :: x(MERGE(nr,nc,trans),nrhs) !< Source vectors [nc,nrhs], or [nr,nrhs] if `trans`
REAL(r8), TARGET, INTENT(inout) :: y(MERGE(nc,nr,trans),nrhs) !< Results [nr,nrhs], or [nc,nrhs] if `trans`
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,x) map(from: y)
!$omp target data use_device_addr(a,x,y)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_dense_mult_c(omp_get_default_device(),0,0,MERGE(1,0,trans),nr,nc,nrhs,C_LOC(a),C_LOC(x),C_LOC(y))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
IF(trans)THEN
  y=MATMUL(TRANSPOSE(a),x)
ELSE
  y=MATMUL(a,x)
END IF
ierr=0
#endif
END SUBROUTINE dense_mult_rr
!---------------------------------------------------------------------------------
!> Product of a dense matrix with one or more vectors (real matrix, complex vectors)
!---------------------------------------------------------------------------------
SUBROUTINE dense_mult_rc(trans,nr,nc,nrhs,a,x,y,ierr)
LOGICAL, INTENT(in) :: trans !< Use the transposed matrix (without conjugation)?
INTEGER(i4), INTENT(in) :: nr !< Number of rows of `a`
INTEGER(i4), INTENT(in) :: nc !< Number of columns of `a`
INTEGER(i4), INTENT(in) :: nrhs !< Number of vectors
REAL(r8), TARGET, INTENT(in) :: a(nr,nc) !< Matrix values [nr,nc]
COMPLEX(c8), TARGET, INTENT(in) :: x(MERGE(nr,nc,trans),nrhs) !< Source vectors [nc,nrhs], or [nr,nrhs] if `trans`
COMPLEX(c8), TARGET, INTENT(inout) :: y(MERGE(nc,nr,trans),nrhs) !< Results [nr,nrhs], or [nc,nrhs] if `trans`
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,x) map(from: y)
!$omp target data use_device_addr(a,x,y)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_dense_mult_c(omp_get_default_device(),0,1,MERGE(1,0,trans),nr,nc,nrhs,C_LOC(a),C_LOC(x),C_LOC(y))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
IF(trans)THEN
  y=MATMUL(TRANSPOSE(a),x)
ELSE
  y=MATMUL(a,x)
END IF
ierr=0
#endif
END SUBROUTINE dense_mult_rc
!---------------------------------------------------------------------------------
!> Product of a dense matrix with one or more vectors (complex matrix, real vectors)
!---------------------------------------------------------------------------------
SUBROUTINE dense_mult_cr(trans,nr,nc,nrhs,a,x,y,ierr)
LOGICAL, INTENT(in) :: trans !< Use the transposed matrix (without conjugation)?
INTEGER(i4), INTENT(in) :: nr !< Number of rows of `a`
INTEGER(i4), INTENT(in) :: nc !< Number of columns of `a`
INTEGER(i4), INTENT(in) :: nrhs !< Number of vectors
COMPLEX(c8), TARGET, INTENT(in) :: a(nr,nc) !< Matrix values [nr,nc]
REAL(r8), TARGET, INTENT(in) :: x(MERGE(nr,nc,trans),nrhs) !< Source vectors [nc,nrhs], or [nr,nrhs] if `trans`
COMPLEX(c8), TARGET, INTENT(inout) :: y(MERGE(nc,nr,trans),nrhs) !< Results [nr,nrhs], or [nc,nrhs] if `trans`
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,x) map(from: y)
!$omp target data use_device_addr(a,x,y)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_dense_mult_c(omp_get_default_device(),1,0,MERGE(1,0,trans),nr,nc,nrhs,C_LOC(a),C_LOC(x),C_LOC(y))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
IF(trans)THEN
  y=MATMUL(TRANSPOSE(a),x)
ELSE
  y=MATMUL(a,x)
END IF
ierr=0
#endif
END SUBROUTINE dense_mult_cr
!---------------------------------------------------------------------------------
!> Product of a dense matrix with one or more vectors (complex matrix, complex vectors)
!---------------------------------------------------------------------------------
SUBROUTINE dense_mult_cc(trans,nr,nc,nrhs,a,x,y,ierr)
LOGICAL, INTENT(in) :: trans !< Use the transposed matrix (without conjugation)?
INTEGER(i4), INTENT(in) :: nr !< Number of rows of `a`
INTEGER(i4), INTENT(in) :: nc !< Number of columns of `a`
INTEGER(i4), INTENT(in) :: nrhs !< Number of vectors
COMPLEX(c8), TARGET, INTENT(in) :: a(nr,nc) !< Matrix values [nr,nc]
COMPLEX(c8), TARGET, INTENT(in) :: x(MERGE(nr,nc,trans),nrhs) !< Source vectors [nc,nrhs], or [nr,nrhs] if `trans`
COMPLEX(c8), TARGET, INTENT(inout) :: y(MERGE(nc,nr,trans),nrhs) !< Results [nr,nrhs], or [nc,nrhs] if `trans`
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,x) map(from: y)
!$omp target data use_device_addr(a,x,y)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_dense_mult_c(omp_get_default_device(),1,1,MERGE(1,0,trans),nr,nc,nrhs,C_LOC(a),C_LOC(x),C_LOC(y))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
IF(trans)THEN
  y=MATMUL(TRANSPOSE(a),x)
ELSE
  y=MATMUL(a,x)
END IF
ierr=0
#endif
END SUBROUTINE dense_mult_cc
!---------------------------------------------------------------------------------
!> Largest device work space used by factorizations so far, in addition to the matrix
!---------------------------------------------------------------------------------
FUNCTION gpu_max_work() RESULT(nbytes)
INTEGER(i8) :: nbytes !< Size in bytes
#ifdef OFT_GPU_OFFLOAD
nbytes=oft_gpu_max_work_c()
#else
nbytes=0
#endif
END FUNCTION gpu_max_work
!---------------------------------------------------------------------------------
!> Free GPU memory, to check if large arrays fit before they are created
!!
!! Memory that the NVHPC runtime keeps for later use is not included. For GPUs that share the memory
!! of the host this is at most the memory that is available on the host.
!---------------------------------------------------------------------------------
FUNCTION gpu_free_memory() RESULT(nbytes)
INTEGER(i8) :: nbytes !< Size in bytes (-1 if unknown, eg. without a GPU)
#ifdef OFT_GPU_OFFLOAD
nbytes=oft_gpu_free_memory_c(omp_get_default_device())
#else
nbytes=-1
#endif
END FUNCTION gpu_free_memory
#ifndef OFT_GPU_OFFLOAD
!---------------------------------------------------------------------------------
!> Convert the return value of a LAPACK function to an error flag of this module
!---------------------------------------------------------------------------------
FUNCTION lapack_error(info) RESULT(ierr)
INTEGER(i4), INTENT(in) :: info !< Return value of LAPACK
INTEGER(i4) :: ierr !< Error flag
ierr=0
IF(info>0)ierr=3
IF(info<0)ierr=4
END FUNCTION lapack_error
#endif
!---------------------------------------------------------------------------------
!> Cholesky factorization of a real matrix
!---------------------------------------------------------------------------------
SUBROUTINE chol_factor_r(n,a,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
REAL(r8), TARGET, INTENT(inout) :: a(n,n) !< Matrix, replaced by its factor (only the upper triangle is used) [n,n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(tofrom: a)
!$omp target data use_device_addr(a)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_factor_c(omp_get_default_device(),0,n,C_LOC(a),c_null_ptr)
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
CALL dpotrf('U',n,a,n,ierr)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE chol_factor_r
!---------------------------------------------------------------------------------
!> Solve with the Cholesky factor of a real matrix
!---------------------------------------------------------------------------------
SUBROUTINE chol_solve_r(n,nrhs,a,b,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
REAL(r8), TARGET, INTENT(in) :: a(n,n) !< Factor from @ref gpu_chol_factor [n,n]
REAL(r8), TARGET, INTENT(inout) :: b(n,nrhs) !< Right hand sides, replaced by the solutions [n,nrhs]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a) map(tofrom: b)
!$omp target data use_device_addr(a,b)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_solve_c(omp_get_default_device(),0,n,nrhs,C_LOC(a),c_null_ptr,C_LOC(b))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
CALL dpotrs('U',n,nrhs,a,n,b,n,ierr)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE chol_solve_r
!---------------------------------------------------------------------------------
!> Inverse from the Cholesky factor of a real matrix
!---------------------------------------------------------------------------------
SUBROUTINE chol_inverse_r(n,a,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
REAL(r8), TARGET, INTENT(inout) :: a(n,n) !< Factor from @ref gpu_chol_factor, replaced by the full inverse [n,n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(tofrom: a)
!$omp target data use_device_addr(a)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_chol_inverse_c(omp_get_default_device(),0,n,C_LOC(a))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
IF(ierr==0)CALL nkd_dense_mirror(n,a)
!$omp end target data
#else
CALL dpotri('U',n,a,n,ierr)
ierr=lapack_error(ierr)
IF(ierr==0)CALL nkd_dense_mirror(n,a)
#endif
END SUBROUTINE chol_inverse_r
!---------------------------------------------------------------------------------
!> LU factorization of a real matrix
!---------------------------------------------------------------------------------
SUBROUTINE lu_factor_r(n,a,ipiv,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
REAL(r8), TARGET, INTENT(inout) :: a(n,n) !< Matrix, replaced by its factors [n,n]
INTEGER(i8), TARGET, INTENT(inout) :: ipiv(n) !< Pivots (8-byte integers, as used by the libraries) [n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifndef OFT_GPU_OFFLOAD
INTEGER(i4), ALLOCATABLE :: piv(:)
#endif
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(tofrom: a) map(from: ipiv)
!$omp target data use_device_addr(a,ipiv)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_factor_c(omp_get_default_device(),0,n,C_LOC(a),C_LOC(ipiv))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
ALLOCATE(piv(n))
CALL dgetrf(n,n,a,n,piv,ierr)
ipiv=piv
DEALLOCATE(piv)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE lu_factor_r
!---------------------------------------------------------------------------------
!> Solve with the LU factors of a real matrix
!---------------------------------------------------------------------------------
SUBROUTINE lu_solve_r(n,nrhs,a,ipiv,b,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
REAL(r8), TARGET, INTENT(in) :: a(n,n) !< Factors from @ref gpu_lu_factor [n,n]
INTEGER(i8), TARGET, INTENT(in) :: ipiv(n) !< Pivots from @ref gpu_lu_factor [n]
REAL(r8), TARGET, INTENT(inout) :: b(n,nrhs) !< Right hand sides, replaced by the solutions [n,nrhs]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,ipiv) map(tofrom: b)
!$omp target data use_device_addr(a,ipiv,b)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_solve_c(omp_get_default_device(),0,n,nrhs,C_LOC(a),C_LOC(ipiv),C_LOC(b))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
CALL dgetrs('N',n,nrhs,a,n,INT(ipiv,i4),b,n,ierr)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE lu_solve_r
!---------------------------------------------------------------------------------
!> Inverse from the LU factors of a real matrix
!---------------------------------------------------------------------------------
SUBROUTINE lu_inverse_r(n,a,ipiv,ainv,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
REAL(r8), INTENT(in) :: a(n,n) !< Factors from @ref gpu_lu_factor [n,n]
INTEGER(i8), INTENT(in) :: ipiv(n) !< Pivots from @ref gpu_lu_factor [n]
REAL(r8), INTENT(inout) :: ainv(n,n) !< Inverse [n,n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,ipiv) map(from: ainv)
#endif
CALL nkd_dense_identity(n,ainv)
CALL gpu_lu_solve(n,n,a,ipiv,ainv,ierr)
#ifdef OFT_GPU_OFFLOAD
!$omp end target data
#endif
END SUBROUTINE lu_inverse_r
!---------------------------------------------------------------------------------
!> Cholesky factorization of a complex matrix
!---------------------------------------------------------------------------------
SUBROUTINE chol_factor_c(n,a,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
COMPLEX(c8), TARGET, INTENT(inout) :: a(n,n) !< Matrix, replaced by its factor (only the upper triangle is used) [n,n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(tofrom: a)
!$omp target data use_device_addr(a)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_factor_c(omp_get_default_device(),1,n,C_LOC(a),c_null_ptr)
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
CALL zpotrf('U',n,a,n,ierr)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE chol_factor_c
!---------------------------------------------------------------------------------
!> Solve with the Cholesky factor of a complex matrix
!---------------------------------------------------------------------------------
SUBROUTINE chol_solve_c(n,nrhs,a,b,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
COMPLEX(c8), TARGET, INTENT(in) :: a(n,n) !< Factor from @ref gpu_chol_factor [n,n]
COMPLEX(c8), TARGET, INTENT(inout) :: b(n,nrhs) !< Right hand sides, replaced by the solutions [n,nrhs]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a) map(tofrom: b)
!$omp target data use_device_addr(a,b)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_solve_c(omp_get_default_device(),1,n,nrhs,C_LOC(a),c_null_ptr,C_LOC(b))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
CALL zpotrs('U',n,nrhs,a,n,b,n,ierr)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE chol_solve_c
!---------------------------------------------------------------------------------
!> Inverse from the Cholesky factor of a complex matrix
!---------------------------------------------------------------------------------
SUBROUTINE chol_inverse_c(n,a,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
COMPLEX(c8), TARGET, INTENT(inout) :: a(n,n) !< Factor from @ref gpu_chol_factor, replaced by the full inverse [n,n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(tofrom: a)
!$omp target data use_device_addr(a)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_chol_inverse_c(omp_get_default_device(),1,n,C_LOC(a))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
IF(ierr==0)CALL nkd_dense_mirror(n,a)
!$omp end target data
#else
CALL zpotri('U',n,a,n,ierr)
ierr=lapack_error(ierr)
IF(ierr==0)CALL nkd_dense_mirror(n,a)
#endif
END SUBROUTINE chol_inverse_c
!---------------------------------------------------------------------------------
!> LU factorization of a complex matrix
!---------------------------------------------------------------------------------
SUBROUTINE lu_factor_c(n,a,ipiv,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
COMPLEX(c8), TARGET, INTENT(inout) :: a(n,n) !< Matrix, replaced by its factors [n,n]
INTEGER(i8), TARGET, INTENT(inout) :: ipiv(n) !< Pivots (8-byte integers, as used by the libraries) [n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifndef OFT_GPU_OFFLOAD
INTEGER(i4), ALLOCATABLE :: piv(:)
#endif
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(tofrom: a) map(from: ipiv)
!$omp target data use_device_addr(a,ipiv)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_factor_c(omp_get_default_device(),1,n,C_LOC(a),C_LOC(ipiv))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
ALLOCATE(piv(n))
CALL zgetrf(n,n,a,n,piv,ierr)
ipiv=piv
DEALLOCATE(piv)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE lu_factor_c
!---------------------------------------------------------------------------------
!> Solve with the LU factors of a complex matrix
!---------------------------------------------------------------------------------
SUBROUTINE lu_solve_c(n,nrhs,a,ipiv,b,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
INTEGER(i4), INTENT(in) :: nrhs !< Number of right hand sides
COMPLEX(c8), TARGET, INTENT(in) :: a(n,n) !< Factors from @ref gpu_lu_factor [n,n]
INTEGER(i8), TARGET, INTENT(in) :: ipiv(n) !< Pivots from @ref gpu_lu_factor [n]
COMPLEX(c8), TARGET, INTENT(inout) :: b(n,nrhs) !< Right hand sides, replaced by the solutions [n,nrhs]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,ipiv) map(tofrom: b)
!$omp target data use_device_addr(a,ipiv,b)
!$omp critical (oft_gpu_lib_call)
ierr=oft_gpu_solve_c(omp_get_default_device(),1,n,nrhs,C_LOC(a),C_LOC(ipiv),C_LOC(b))
!$omp end critical (oft_gpu_lib_call)
!$omp end target data
!$omp end target data
#else
CALL zgetrs('N',n,nrhs,a,n,INT(ipiv,i4),b,n,ierr)
ierr=lapack_error(ierr)
#endif
END SUBROUTINE lu_solve_c
!---------------------------------------------------------------------------------
!> Inverse from the LU factors of a complex matrix
!---------------------------------------------------------------------------------
SUBROUTINE lu_inverse_c(n,a,ipiv,ainv,ierr)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
COMPLEX(c8), INTENT(in) :: a(n,n) !< Factors from @ref gpu_lu_factor [n,n]
INTEGER(i8), INTENT(in) :: ipiv(n) !< Pivots from @ref gpu_lu_factor [n]
COMPLEX(c8), INTENT(inout) :: ainv(n,n) !< Inverse [n,n]
INTEGER(i4), INTENT(out) :: ierr !< Error flag
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(to: a,ipiv) map(from: ainv)
#endif
CALL nkd_dense_identity(n,ainv)
CALL gpu_lu_solve(n,n,a,ipiv,ainv,ierr)
#ifdef OFT_GPU_OFFLOAD
!$omp end target data
#endif
END SUBROUTINE lu_inverse_c
END MODULE oft_gpu_lib
