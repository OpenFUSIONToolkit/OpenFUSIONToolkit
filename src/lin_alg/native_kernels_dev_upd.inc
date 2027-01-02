!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Module body template for device update kernels (destination y, source x), included by
! native_kernels_dev.F90
!
! Required macros (undefined by the including file after each instantiation):
!   KY      - Destination (and scalar) type (eg. COMPLEX(c8))
!   KX      - Source type (eg. REAL(r8)), must be convertible to KY without loss
!   KTOY    - Function-like macro converting a KX value to KY
!   KIM     - Function-like macro giving the imaginary part of a KY value
!   KMAKE   - Function-like macro making a KY value from real and imaginary parts
!
! Complex scalars are passed to device code in parts, see native_kernels_dev_vec.inc
!---------------------------------------------------------------------------------
USE oft_local, ONLY: i4, r8, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_copy, nkd_axpby, nkd_axpbypcz, nkd_mult, nkd_div
INTERFACE nkd_copy
  MODULE PROCEDURE k_copy
END INTERFACE nkd_copy
INTERFACE nkd_axpby
  MODULE PROCEDURE k_axpby
END INTERFACE nkd_axpby
INTERFACE nkd_axpbypcz
  MODULE PROCEDURE k_axpbypcz
END INTERFACE nkd_axpbypcz
INTERFACE nkd_mult
  MODULE PROCEDURE k_mult
END INTERFACE nkd_mult
INTERFACE nkd_div
  MODULE PROCEDURE k_div
END INTERFACE nkd_div
CONTAINS
!---------------------------------------------------------------------------------
!> Copy on the device, \f$ y_i = x_i \f$
!---------------------------------------------------------------------------------
SUBROUTINE k_copy(n,x,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KX, INTENT(in) :: x(n) !< Source array [n]
KY, INTENT(out) :: y(n) !< Destination array [n]
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(from: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=KTOY(x(i))
END DO
END SUBROUTINE k_copy
!---------------------------------------------------------------------------------
!> Scaled update on the device, \f$ y = \gamma y + \alpha x \f$
!!
!! The destination is not read when \f$ \gamma = 0 \f$, as in
!! @ref oft_native_kernels_upd_rr::k_axpby "nk_axpby".
!---------------------------------------------------------------------------------
SUBROUTINE k_axpby(n,gamma,alpha,x,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KY, INTENT(in) :: gamma !< Scale of destination
KY, INTENT(in) :: alpha !< Scale of source
KX, INTENT(in) :: x(n) !< Source array [n]
KY, INTENT(inout) :: y(n) !< Destination array [n]
REAL(r8) :: gr,gi,ar,ai
INTEGER(i4) :: i
gr=REAL(gamma,r8)
gi=KIM(gamma)
ar=REAL(alpha,r8)
ai=KIM(alpha)
IF((gr==0.d0).AND.(gi==0.d0))THEN
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(from: y)
#else
!$omp parallel do
#endif
  DO i=1,n
    y(i)=KMAKE(ar,ai)*x(i)
  END DO
ELSE
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
#else
!$omp parallel do
#endif
  DO i=1,n
    y(i)=KMAKE(gr,gi)*y(i)+KMAKE(ar,ai)*x(i)
  END DO
END IF
END SUBROUTINE k_axpby
!---------------------------------------------------------------------------------
!> Scaled update with two sources on the device, \f$ y = \gamma y + \alpha x + \beta z \f$
!!
!! The destination is not read when \f$ \gamma = 0 \f$, as in
!! @ref oft_native_kernels_upd_rr::k_axpbypcz "nk_axpbypcz".
!---------------------------------------------------------------------------------
SUBROUTINE k_axpbypcz(n,gamma,alpha,x,beta,z,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KY, INTENT(in) :: gamma !< Scale of destination
KY, INTENT(in) :: alpha !< Scale of first source
KX, INTENT(in) :: x(n) !< First source array [n]
KY, INTENT(in) :: beta !< Scale of second source
KX, INTENT(in) :: z(n) !< Second source array [n]
KY, INTENT(inout) :: y(n) !< Destination array [n]
REAL(r8) :: gr,gi,ar,ai,br,bi
INTEGER(i4) :: i
gr=REAL(gamma,r8)
gi=KIM(gamma)
ar=REAL(alpha,r8)
ai=KIM(alpha)
br=REAL(beta,r8)
bi=KIM(beta)
IF((gr==0.d0).AND.(gi==0.d0))THEN
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x,z) map(from: y)
#else
!$omp parallel do
#endif
  DO i=1,n
    y(i)=KMAKE(ar,ai)*x(i)+KMAKE(br,bi)*z(i)
  END DO
ELSE
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x,z) map(tofrom: y)
#else
!$omp parallel do
#endif
  DO i=1,n
    y(i)=KMAKE(gr,gi)*y(i)+KMAKE(ar,ai)*x(i)+KMAKE(br,bi)*z(i)
  END DO
END IF
END SUBROUTINE k_axpbypcz
!---------------------------------------------------------------------------------
!> Elementwise product on the device, \f$ y_i = y_i x_i \f$
!---------------------------------------------------------------------------------
SUBROUTINE k_mult(n,x,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KX, INTENT(in) :: x(n) !< Source array [n]
KY, INTENT(inout) :: y(n) !< Destination array [n]
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=y(i)*x(i)
END DO
END SUBROUTINE k_mult
!---------------------------------------------------------------------------------
!> Elementwise division on the device, \f$ y_i = y_i / x_i \f$
!---------------------------------------------------------------------------------
SUBROUTINE k_div(n,x,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KX, INTENT(in) :: x(n) !< Source array [n]
KY, INTENT(inout) :: y(n) !< Destination array [n]
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(tofrom: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=y(i)/x(i)
END DO
END SUBROUTINE k_div
