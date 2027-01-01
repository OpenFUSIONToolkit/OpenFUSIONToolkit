!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file native_kernels_dev.F90
!
!> Plain-array device kernels for the native linear algebra backend
!!
!! Counterparts of the kernels in @ref native_kernels.F90 "native_kernels.F90" that run on a
!! GPU. Array arguments that are already on the device are used in place, all others are moved
!! by the `map` clauses for the duration of the call, so each kernel works for data in either
!! place. Backends without OpenMP offload (`shadow`) run the same loops on the host.
!!
!! Real, complex and mixed real/complex versions are generated from
!! `native_kernels_dev.inc` (products), `native_kernels_dev_vec.inc` and
!! `native_kernels_dev_upd.inc` (vectors), as described in `native_kernels.F90`. The module to
!! use is @ref oft_native_kernels_dev.
!!
!! @warning These modules must only use @ref oft_local, see @ref oft_device_kernels. Procedures
!! without a target region may use others.
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_native_la
!---------------------------------------------------------------------------------
!> Device products with real matrix and real vectors
MODULE oft_native_kernels_dev_rr
#define KA REAL(r8)
#define KB REAL(r8)
#define KR REAL(r8)
#define KRZERO 0.d0
#define KBPTR native_rvals_ptr
#define KCONJ(a) a
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
#undef KBPTR
#undef KCONJ
END MODULE oft_native_kernels_dev_rr
!> Device products with real matrix and complex vectors
MODULE oft_native_kernels_dev_rc
#define KA REAL(r8)
#define KB COMPLEX(c8)
#define KR COMPLEX(c8)
#define KRZERO (0.d0,0.d0)
#define KBPTR native_cvals_ptr
#define KCONJ(a) a
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
#undef KBPTR
#undef KCONJ
END MODULE oft_native_kernels_dev_rc
!> Device products with complex matrix and real source vector
MODULE oft_native_kernels_dev_cr
#define KA COMPLEX(c8)
#define KB REAL(r8)
#define KR COMPLEX(c8)
#define KRZERO (0.d0,0.d0)
#define KBPTR native_rvals_ptr
#define KCONJ(a) CONJG(a)
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
#undef KBPTR
#undef KCONJ
END MODULE oft_native_kernels_dev_cr
!> Device products with complex matrix and complex vectors
MODULE oft_native_kernels_dev_cc
#define KA COMPLEX(c8)
#define KB COMPLEX(c8)
#define KR COMPLEX(c8)
#define KRZERO (0.d0,0.d0)
#define KBPTR native_cvals_ptr
#define KCONJ(a) CONJG(a)
#include "native_kernels_dev.inc"
#undef KA
#undef KB
#undef KR
#undef KRZERO
#undef KBPTR
#undef KCONJ
END MODULE oft_native_kernels_dev_cc
!> Device kernels for real vectors
MODULE oft_native_kernels_dev_vec_r8
#define KT REAL(r8)
#define KZERO 0.d0
#define KPTR native_rvals_ptr
#define KIM(a) 0.d0
#define KMAKE(ar,ai) (ar)
#include "native_kernels_dev_vec.inc"
#undef KT
#undef KZERO
#undef KPTR
#undef KIM
#undef KMAKE
END MODULE oft_native_kernels_dev_vec_r8
!> Device kernels for complex vectors
MODULE oft_native_kernels_dev_vec_c8
#define KT COMPLEX(c8)
#define KZERO (0.d0,0.d0)
#define KPTR native_cvals_ptr
#define KIM(a) AIMAG(a)
#define KMAKE(ar,ai) CMPLX(ar,ai,c8)
#include "native_kernels_dev_vec.inc"
#undef KT
#undef KZERO
#undef KPTR
#undef KIM
#undef KMAKE
END MODULE oft_native_kernels_dev_vec_c8
!> Device updates of real vectors
MODULE oft_native_kernels_dev_upd_rr
#define KY REAL(r8)
#define KX REAL(r8)
#define KTOY(a) a
#define KIM(a) 0.d0
#define KMAKE(ar,ai) (ar)
#include "native_kernels_dev_upd.inc"
#undef KY
#undef KX
#undef KTOY
#undef KIM
#undef KMAKE
END MODULE oft_native_kernels_dev_upd_rr
!> Device updates of complex vectors with real vectors
MODULE oft_native_kernels_dev_upd_cr
#define KY COMPLEX(c8)
#define KX REAL(r8)
#define KTOY(a) CMPLX(a,0.d0,c8)
#define KIM(a) AIMAG(a)
#define KMAKE(ar,ai) CMPLX(ar,ai,c8)
#include "native_kernels_dev_upd.inc"
#undef KY
#undef KX
#undef KTOY
#undef KIM
#undef KMAKE
END MODULE oft_native_kernels_dev_upd_cr
!> Device updates of complex vectors
MODULE oft_native_kernels_dev_upd_cc
#define KY COMPLEX(c8)
#define KX COMPLEX(c8)
#define KTOY(a) a
#define KIM(a) AIMAG(a)
#define KMAKE(ar,ai) CMPLX(ar,ai,c8)
#include "native_kernels_dev_upd.inc"
#undef KY
#undef KX
#undef KTOY
#undef KIM
#undef KMAKE
END MODULE oft_native_kernels_dev_upd_cc
!---------------------------------------------------------------------------------
!> Device kernels for real dense matrices
!---------------------------------------------------------------------------------
MODULE oft_native_kernels_dev_dense_r8
USE oft_local, ONLY: i4, r8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_dense_mirror, nkd_dense_identity
INTERFACE nkd_dense_mirror
  MODULE PROCEDURE k_dense_mirror
END INTERFACE nkd_dense_mirror
INTERFACE nkd_dense_identity
  MODULE PROCEDURE k_dense_identity
END INTERFACE nkd_dense_identity
CONTAINS
!---------------------------------------------------------------------------------
!> Set the lower triangle of a symmetric matrix from its upper triangle
!---------------------------------------------------------------------------------
SUBROUTINE k_dense_mirror(n,a)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
REAL(r8), INTENT(inout) :: a(n,n) !< Matrix [n,n]
INTEGER(i4) :: i,j
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) map(tofrom: a)
#else
!$omp parallel do private(i)
#endif
DO j=1,n
  DO i=1,n
    IF(i>j)a(i,j)=a(j,i)
  END DO
END DO
END SUBROUTINE k_dense_mirror
!---------------------------------------------------------------------------------
!> Set a real matrix to the identity matrix
!---------------------------------------------------------------------------------
SUBROUTINE k_dense_identity(n,a)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
REAL(r8), INTENT(out) :: a(n,n) !< Matrix [n,n]
INTEGER(i4) :: i,j
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) map(from: a)
#else
!$omp parallel do private(i)
#endif
DO j=1,n
  DO i=1,n
    a(i,j)=0.d0
    IF(i==j)a(i,j)=1.d0
  END DO
END DO
END SUBROUTINE k_dense_identity
END MODULE oft_native_kernels_dev_dense_r8
!---------------------------------------------------------------------------------
!> Device kernels for complex dense matrices
!---------------------------------------------------------------------------------
MODULE oft_native_kernels_dev_dense_c8
USE oft_local, ONLY: i4, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_dense_mirror, nkd_dense_identity
INTERFACE nkd_dense_mirror
  MODULE PROCEDURE k_dense_mirror
END INTERFACE nkd_dense_mirror
INTERFACE nkd_dense_identity
  MODULE PROCEDURE k_dense_identity
END INTERFACE nkd_dense_identity
CONTAINS
!---------------------------------------------------------------------------------
!> Set the lower triangle of a Hermitian matrix from its upper triangle
!---------------------------------------------------------------------------------
SUBROUTINE k_dense_mirror(n,a)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
COMPLEX(c8), INTENT(inout) :: a(n,n) !< Matrix [n,n]
INTEGER(i4) :: i,j
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) map(tofrom: a)
#else
!$omp parallel do private(i)
#endif
DO j=1,n
  DO i=1,n
    IF(i>j)a(i,j)=CONJG(a(j,i))
  END DO
END DO
END SUBROUTINE k_dense_mirror
!---------------------------------------------------------------------------------
!> Set a complex matrix to the identity matrix
!---------------------------------------------------------------------------------
SUBROUTINE k_dense_identity(n,a)
INTEGER(i4), INTENT(in) :: n !< Size of matrix
COMPLEX(c8), INTENT(out) :: a(n,n) !< Matrix [n,n]
INTEGER(i4) :: i,j
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) map(from: a)
#else
!$omp parallel do private(i)
#endif
DO j=1,n
  DO i=1,n
    a(i,j)=0.d0
    IF(i==j)a(i,j)=1.d0
  END DO
END DO
END SUBROUTINE k_dense_identity
END MODULE oft_native_kernels_dev_dense_c8
!---------------------------------------------------------------------------------
!> Device kernels that scale the vectors of LU solves (see @ref oft_lu::cudss_solve_dev
!! "cudss_solve_dev")
!!
!! The factors are of a matrix with scaled rows and columns, and may be in single precision.
!---------------------------------------------------------------------------------
MODULE oft_native_kernels_dev_lu
USE oft_local, ONLY: i4, r4, r8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_lu_rhs, nkd_lu_sol
!---------------------------------------------------------------------------------
!> Scale the right hand side for a solve
!---------------------------------------------------------------------------------
INTERFACE nkd_lu_rhs
  MODULE PROCEDURE lu_rhs_r8
  MODULE PROCEDURE lu_rhs_r4
END INTERFACE nkd_lu_rhs
!---------------------------------------------------------------------------------
!> Scale and check the solution of a solve
!---------------------------------------------------------------------------------
INTERFACE nkd_lu_sol
  MODULE PROCEDURE lu_sol_r8
  MODULE PROCEDURE lu_sol_r4
END INTERFACE nkd_lu_sol
CONTAINS
!---------------------------------------------------------------------------------
!> Scale the right hand side for a solve in double precision
!---------------------------------------------------------------------------------
SUBROUTINE lu_rhs_r8(n,scale,g,b,gmax)
INTEGER(i4), INTENT(in) :: n !< Number of rows
REAL(r8), INTENT(in) :: scale(n) !< Row scale factors [n]
REAL(r8), INTENT(in) :: g(n) !< Right hand side [n]
REAL(r8), INTENT(out) :: b(n) !< Scaled right hand side [n]
REAL(r8), INTENT(out) :: gmax !< Largest magnitude in `b`
INTEGER(i4) :: i
gmax=0.d0
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: scale,g) map(from: b) map(tofrom: gmax) reduction(max:gmax)
#else
!$omp parallel do reduction(max:gmax)
#endif
DO i=1,n
  b(i)=scale(i)*g(i)
  gmax=MAX(gmax,ABS(b(i)))
END DO
END SUBROUTINE lu_rhs_r8
!---------------------------------------------------------------------------------
!> Scale the right hand side for a solve in single precision
!---------------------------------------------------------------------------------
SUBROUTINE lu_rhs_r4(n,gmax,scale,g,b)
INTEGER(i4), INTENT(in) :: n !< Number of rows
REAL(r8), INTENT(in) :: gmax !< Largest magnitude in `g`, to divide by
REAL(r8), INTENT(in) :: scale(n) !< Row scale factors [n]
REAL(r8), INTENT(in) :: g(n) !< Right hand side [n]
REAL(r4), INTENT(out) :: b(n) !< Scaled right hand side [n]
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: scale,g) map(from: b)
#else
!$omp parallel do
#endif
DO i=1,n
  b(i)=REAL(scale(i)*(g(i)/gmax),r4)
END DO
END SUBROUTINE lu_rhs_r4
!---------------------------------------------------------------------------------
!> Scale and check the solution of a solve in double precision, in place
!---------------------------------------------------------------------------------
SUBROUTINE lu_sol_r8(n,scale,x,xmax,nbad)
INTEGER(i4), INTENT(in) :: n !< Number of rows
REAL(r8), INTENT(in) :: scale(n) !< Column scale factors [n]
REAL(r8), INTENT(inout) :: x(n) !< Solution of the scaled system, replaced by the solution [n]
REAL(r8), INTENT(out) :: xmax !< Largest finite magnitude in the solution of the scaled system
INTEGER(i4), INTENT(out) :: nbad !< Number of values that are not finite
INTEGER(i4) :: i
REAL(r8) :: tmp
xmax=0.d0
nbad=0
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(tmp) map(to: scale) map(tofrom: x,xmax,nbad) &
!$omp& reduction(max:xmax) reduction(+:nbad)
#else
!$omp parallel do private(tmp) reduction(max:xmax) reduction(+:nbad)
#endif
DO i=1,n
  tmp=scale(i)*x(i)
  IF(ABS(tmp)<=HUGE(tmp))THEN
    xmax=MAX(xmax,ABS(x(i)))
  ELSE
    nbad=nbad+1
  END IF
  x(i)=tmp
END DO
END SUBROUTINE lu_sol_r8
!---------------------------------------------------------------------------------
!> Scale and check the solution of a solve in single precision
!---------------------------------------------------------------------------------
SUBROUTINE lu_sol_r4(n,fac,scale,x4,x,nbad)
INTEGER(i4), INTENT(in) :: n !< Number of rows
REAL(r8), INTENT(in) :: fac !< Factor for all values
REAL(r8), INTENT(in) :: scale(n) !< Column scale factors [n]
REAL(r4), INTENT(in) :: x4(n) !< Solution of the scaled system [n]
REAL(r8), INTENT(out) :: x(n) !< Solution [n]
INTEGER(i4), INTENT(out) :: nbad !< Number of values that are not finite
INTEGER(i4) :: i
REAL(r8) :: tmp
nbad=0
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(tmp) map(to: scale,x4) map(from: x) map(tofrom: nbad) &
!$omp& reduction(+:nbad)
#else
!$omp parallel do private(tmp) reduction(+:nbad)
#endif
DO i=1,n
  tmp=scale(i)*REAL(x4(i),r8)
  IF(.NOT.(ABS(tmp)<=HUGE(tmp)))nbad=nbad+1
  x(i)=tmp*fac
END DO
END SUBROUTINE lu_sol_r4
END MODULE oft_native_kernels_dev_lu
!---------------------------------------------------------------------------------
!> Device kernels of the native linear algebra backend, for all value types
!---------------------------------------------------------------------------------
MODULE oft_native_kernels_dev
USE oft_native_kernels_dev_rr
USE oft_native_kernels_dev_rc
USE oft_native_kernels_dev_cr
USE oft_native_kernels_dev_cc
USE oft_native_kernels_dev_vec_r8
USE oft_native_kernels_dev_vec_c8
USE oft_native_kernels_dev_upd_rr
USE oft_native_kernels_dev_upd_cr
USE oft_native_kernels_dev_upd_cc
USE oft_native_kernels_dev_dense_r8
USE oft_native_kernels_dev_dense_c8
IMPLICIT NONE
PUBLIC
END MODULE oft_native_kernels_dev
