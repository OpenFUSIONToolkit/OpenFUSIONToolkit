!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Module body template for device vector kernels of one value type, included by
! native_kernels_dev.F90
!
! Required macros (undefined by the including file after each instantiation):
!   KT      - Value type (eg. COMPLEX(c8))
!   KZERO   - Zero of type KT
!   KPTR    - Pointer container type from oft_native_kernels_base (eg. native_cvals_ptr)
!   KIM     - Function-like macro giving the imaginary part of a KT value
!   KMAKE   - Function-like macro making a KT value from real and imaginary parts
!
! Complex scalars are passed to device code as real and imaginary parts, as NVHPC changes
! COMPLEX(8) scalars that are `firstprivate` in target regions.
!---------------------------------------------------------------------------------
USE, INTRINSIC :: iso_c_binding, ONLY: c_int8_t
USE oft_local, ONLY: i4, r8, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_set, nkd_scale, nkd_maxpy, nkd_norm_inf, nkd_owned_sum, nkd_owned_norm1
INTERFACE nkd_set
  MODULE PROCEDURE k_set
END INTERFACE nkd_set
INTERFACE nkd_scale
  MODULE PROCEDURE k_scale
END INTERFACE nkd_scale
INTERFACE nkd_maxpy
  MODULE PROCEDURE k_maxpy
END INTERFACE nkd_maxpy
INTERFACE nkd_norm_inf
  MODULE PROCEDURE k_norm_inf
END INTERFACE nkd_norm_inf
INTERFACE nkd_owned_sum
  MODULE PROCEDURE k_owned_sum
END INTERFACE nkd_owned_sum
INTERFACE nkd_owned_norm1
  MODULE PROCEDURE k_owned_norm1
END INTERFACE nkd_owned_norm1
CONTAINS
!---------------------------------------------------------------------------------
!> Set all entries to a scalar on the device
!---------------------------------------------------------------------------------
SUBROUTINE k_set(n,alpha,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KT, INTENT(in) :: alpha !< Value
KT, INTENT(out) :: y(n) !< Array [n]
REAL(r8) :: ar,ai
INTEGER(i4) :: i
ar=REAL(alpha,r8)
ai=KIM(alpha)
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(from: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=KMAKE(ar,ai)
END DO
END SUBROUTINE k_set
!---------------------------------------------------------------------------------
!> Scale all entries on the device, \f$ y = \alpha y \f$
!---------------------------------------------------------------------------------
SUBROUTINE k_scale(n,alpha,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KT, INTENT(in) :: alpha !< Scale factor
KT, INTENT(inout) :: y(n) !< Array [n]
REAL(r8) :: ar,ai
INTEGER(i4) :: i
ar=REAL(alpha,r8)
ai=KIM(alpha)
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(tofrom: y)
#else
!$omp parallel do
#endif
DO i=1,n
  y(i)=KMAKE(ar,ai)*y(i)
END DO
END SUBROUTINE k_scale
!---------------------------------------------------------------------------------
!> Add a linear combination of arrays on the device, \f$ y = y + \sum_k \alpha_k x_k \f$
!!
!! Up to 16 arrays are added by each kernel (see @ref k_maxpy16), as starting a kernel takes
!! longer than adding an array with less than about 100,000 entries.
!---------------------------------------------------------------------------------
SUBROUTINE k_maxpy(n,m,alpha,x,y)
USE oft_native_kernels_base, ONLY: KPTR
INTEGER(i4), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(in) :: m !< Number of arrays to add
KT, INTENT(in) :: alpha(m) !< Scale factors [m]
TYPE(KPTR), INTENT(in) :: x(m) !< Arrays to add, each [n] [m]
KT, INTENT(inout) :: y(n) !< Destination array [n]
KT :: al(16)
INTEGER(i4) :: ib,k,mb,ii(16)
DO ib=0,m-1,16
  mb=MIN(16,m-ib)
  DO k=1,16 ! Unused arguments repeat the last array
    ii(k)=ib+MIN(k,mb)
    al(k)=alpha(ii(k))
  END DO
  CALL k_maxpy16(n,mb,al,x(ii(1))%v,x(ii(2))%v,x(ii(3))%v,x(ii(4))%v, &
    x(ii(5))%v,x(ii(6))%v,x(ii(7))%v,x(ii(8))%v, &
    x(ii(9))%v,x(ii(10))%v,x(ii(11))%v,x(ii(12))%v, &
    x(ii(13))%v,x(ii(14))%v,x(ii(15))%v,x(ii(16))%v,y)
END DO
END SUBROUTINE k_maxpy
!---------------------------------------------------------------------------------
!> Add a linear combination of up to 16 arrays on the device
!---------------------------------------------------------------------------------
SUBROUTINE k_maxpy16(n,m,alpha,x1,x2,x3,x4,x5,x6,x7,x8, &
  x9,x10,x11,x12,x13,x14,x15,x16,y)
INTEGER(i4), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(in) :: m !< Number of arrays to add
KT, INTENT(in) :: alpha(16) !< Scale factors [16]
KT, INTENT(in) :: x1(n) !< Array 1 [n]
KT, INTENT(in) :: x2(n) !< Array 2 [n]
KT, INTENT(in) :: x3(n) !< Array 3 [n]
KT, INTENT(in) :: x4(n) !< Array 4 [n]
KT, INTENT(in) :: x5(n) !< Array 5 [n]
KT, INTENT(in) :: x6(n) !< Array 6 [n]
KT, INTENT(in) :: x7(n) !< Array 7 [n]
KT, INTENT(in) :: x8(n) !< Array 8 [n]
KT, INTENT(in) :: x9(n) !< Array 9 [n]
KT, INTENT(in) :: x10(n) !< Array 10 [n]
KT, INTENT(in) :: x11(n) !< Array 11 [n]
KT, INTENT(in) :: x12(n) !< Array 12 [n]
KT, INTENT(in) :: x13(n) !< Array 13 [n]
KT, INTENT(in) :: x14(n) !< Array 14 [n]
KT, INTENT(in) :: x15(n) !< Array 15 [n]
KT, INTENT(in) :: x16(n) !< Array 16 [n]
KT, INTENT(inout) :: y(n) !< Destination array [n]
KT :: tmp
INTEGER(i4) :: i
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(tmp) map(tofrom: y) &
!$omp map(to: alpha,x1,x2,x3,x4,x5,x6,x7,x8,x9,x10,x11,x12,x13,x14,x15,x16)
#else
!$omp parallel do private(tmp)
#endif
DO i=1,n
  tmp=y(i)+alpha(1)*x1(i)
  IF(m>=2)tmp=tmp+alpha(2)*x2(i)
  IF(m>=3)tmp=tmp+alpha(3)*x3(i)
  IF(m>=4)tmp=tmp+alpha(4)*x4(i)
  IF(m>=5)tmp=tmp+alpha(5)*x5(i)
  IF(m>=6)tmp=tmp+alpha(6)*x6(i)
  IF(m>=7)tmp=tmp+alpha(7)*x7(i)
  IF(m>=8)tmp=tmp+alpha(8)*x8(i)
  IF(m>=9)tmp=tmp+alpha(9)*x9(i)
  IF(m>=10)tmp=tmp+alpha(10)*x10(i)
  IF(m>=11)tmp=tmp+alpha(11)*x11(i)
  IF(m>=12)tmp=tmp+alpha(12)*x12(i)
  IF(m>=13)tmp=tmp+alpha(13)*x13(i)
  IF(m>=14)tmp=tmp+alpha(14)*x14(i)
  IF(m>=15)tmp=tmp+alpha(15)*x15(i)
  IF(m>=16)tmp=tmp+alpha(16)*x16(i)
  y(i)=tmp
END DO
END SUBROUTINE k_maxpy16
!---------------------------------------------------------------------------------
!> Compute maximum absolute value on the device
!---------------------------------------------------------------------------------
FUNCTION k_norm_inf(n,x) RESULT(norm)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KT, INTENT(in) :: x(n) !< Array [n]
REAL(r8) :: norm !< Maximum absolute value (0 if `n==0`)
INTEGER(i4) :: i
norm=0.d0
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(tofrom: norm) reduction(MAX:norm)
#else
!$omp parallel do reduction(MAX:norm)
#endif
DO i=1,n
  norm=MAX(norm,ABS(x(i)))
END DO
END FUNCTION k_norm_inf
!---------------------------------------------------------------------------------
!> Sum owned entries on the device, see @ref oft_native_kernels_vec_r8::k_owned_sum "nk_owned_sum"
!---------------------------------------------------------------------------------
FUNCTION k_owned_sum(n,x,nw,w) RESULT(c)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KT, INTENT(in) :: x(n) !< Array [n]
INTEGER(i4), INTENT(in) :: nw !< Number of weights (`n`, or 0 if all entries are owned)
INTEGER(c_int8_t), INTENT(in) :: w(nw) !< Ownership weight (1/0) of each entry [nw]
KT :: c !< Local sum
INTEGER(i4) :: i
c=KZERO
IF(nw>0)THEN
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x,w) map(tofrom: c) reduction(+:c)
#else
!$omp parallel do reduction(+:c)
#endif
  DO i=1,n
    c=c+x(i)*REAL(w(i),r8)
  END DO
ELSE
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(tofrom: c) reduction(+:c)
#else
!$omp parallel do reduction(+:c)
#endif
  DO i=1,n
    c=c+x(i)
  END DO
END IF
END FUNCTION k_owned_sum
!---------------------------------------------------------------------------------
!> Sum absolute values of owned entries on the device
!---------------------------------------------------------------------------------
FUNCTION k_owned_norm1(n,x,nw,w) RESULT(c)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KT, INTENT(in) :: x(n) !< Array [n]
INTEGER(i4), INTENT(in) :: nw !< Number of weights (`n`, or 0 if all entries are owned)
INTEGER(c_int8_t), INTENT(in) :: w(nw) !< Ownership weight (1/0) of each entry [nw]
REAL(r8) :: c !< Local 1-norm
INTEGER(i4) :: i
c=0.d0
IF(nw>0)THEN
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x,w) map(tofrom: c) reduction(+:c)
#else
!$omp parallel do reduction(+:c)
#endif
  DO i=1,n
    c=c+ABS(x(i))*REAL(w(i),r8)
  END DO
ELSE
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: x) map(tofrom: c) reduction(+:c)
#else
!$omp parallel do reduction(+:c)
#endif
  DO i=1,n
    c=c+ABS(x(i))
  END DO
END IF
END FUNCTION k_owned_norm1
