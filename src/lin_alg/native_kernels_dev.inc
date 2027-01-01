!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Module body template for device product kernels, included by native_kernels_dev.F90. The
! macros KA, KB, KR, KRZERO, KBPTR and KCONJ are described in native_kernels_prod.inc
!---------------------------------------------------------------------------------
USE, INTRINSIC :: iso_c_binding, ONLY: c_int8_t
USE oft_local, ONLY: i4, r8, c8
IMPLICIT NONE
PRIVATE
PUBLIC :: nkd_csr_matvec, nkd_owned_dot, nkd_owned_mdot
INTERFACE nkd_csr_matvec
  MODULE PROCEDURE k_csr_matvec
END INTERFACE nkd_csr_matvec
INTERFACE nkd_owned_dot
  MODULE PROCEDURE k_owned_dot
END INTERFACE nkd_owned_dot
INTERFACE nkd_owned_mdot
  MODULE PROCEDURE k_owned_mdot
END INTERFACE nkd_owned_mdot
INTEGER(i4), PARAMETER :: mdot_np = 16384 !< Number of partial sums for each product in @ref k_owned_mdot
INTEGER(i4), PARAMETER :: mdot_nq = 256 !< Number of sums for each product that are added on the host
CONTAINS
!---------------------------------------------------------------------------------
!> CSR matrix-vector product on the device, \f$ y = M x \f$
!!
!! Every entry of `y` is overwritten.
!---------------------------------------------------------------------------------
SUBROUTINE k_csr_matvec(nr,nc,nnz,kr,lc,vals,x,y)
INTEGER(i4), INTENT(in) :: nr !< Number of rows
INTEGER(i4), INTENT(in) :: nc !< Number of columns
INTEGER(i4), INTENT(in) :: nnz !< Number of non-zeros
INTEGER(i4), INTENT(in) :: kr(nr+1) !< CSR row pointer [nr+1]
INTEGER(i4), INTENT(in) :: lc(nnz) !< CSR column indices [nnz]
KA, INTENT(in) :: vals(nnz) !< CSR values [nnz]
KB, INTENT(in) :: x(nc) !< Source vector [nc]
KR, INTENT(out) :: y(nr) !< Result [nr]
INTEGER(i4) :: i,j
KR :: tmp
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(j,tmp) map(to: kr,lc,vals,x) map(from: y)
#else
!$omp parallel do private(j,tmp)
#endif
DO i=1,nr
  tmp=KRZERO
  DO j=kr(i),kr(i+1)-1
    tmp=tmp+vals(j)*x(lc(j))
  END DO
  y(i)=tmp
END DO
END SUBROUTINE k_csr_matvec
!---------------------------------------------------------------------------------
!> Dot product over owned entries on the device, see
!! @ref oft_native_kernels_prod_rr::k_owned_dot "nk_owned_dot"
!---------------------------------------------------------------------------------
FUNCTION k_owned_dot(n,a,x,nw,w) RESULT(c)
INTEGER(i4), INTENT(in) :: n !< Number of entries
KA, INTENT(in) :: a(n) !< Left operand [n]
KB, INTENT(in) :: x(n) !< Right operand [n]
INTEGER(i4), INTENT(in) :: nw !< Number of weights (`n`, or 0 if all entries are owned)
INTEGER(c_int8_t), INTENT(in) :: w(nw) !< Ownership weight (1/0) of each entry [nw]
KR :: c !< Local dot product
INTEGER(i4) :: i
c=KRZERO
IF(nw>0)THEN
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: a,x,w) map(tofrom: c) reduction(+:c)
#else
!$omp parallel do reduction(+:c)
#endif
  DO i=1,n
    c=c+KCONJ(a(i))*x(i)*REAL(w(i),r8)
  END DO
ELSE
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do map(to: a,x) map(tofrom: c) reduction(+:c)
#else
!$omp parallel do reduction(+:c)
#endif
  DO i=1,n
    c=c+KCONJ(a(i))*x(i)
  END DO
END IF
END FUNCTION k_owned_dot
!---------------------------------------------------------------------------------
!> Dot products of one array with several others over owned entries on the device
!!
!! Up to 16 products are computed by each call of @ref k_owned_mdot16. The sums do not use
!! OpenMP reductions: each reduction variable adds a transfer of about 15 us with NVHPC, which
!! is more than the time for the sum of an array with less than about 350,000 entries, and
!! reductions of arrays are not supported by all compilers.
!---------------------------------------------------------------------------------
SUBROUTINE k_owned_mdot(n,m,a,x,nw,w,c)
USE oft_native_kernels_base, ONLY: KBPTR
INTEGER(i4), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(in) :: m !< Number of right operands
KA, INTENT(in) :: a(n) !< Left operand [n]
TYPE(KBPTR), INTENT(in) :: x(m) !< Right operands, each [n] [m]
INTEGER(i4), INTENT(in) :: nw !< Number of weights (`n`, or 0 if all entries are owned)
INTEGER(c_int8_t), INTENT(in) :: w(nw) !< Ownership weight (1/0) of each entry [nw]
KR, INTENT(out) :: c(m) !< Local dot products [m]
KR, ALLOCATABLE :: p(:,:),q(:,:)
INTEGER(i4) :: ib,k,mb,np,nq,ii(16)
np=MIN(mdot_np,n)
nq=MIN(mdot_nq,np)
ALLOCATE(p(np,MIN(m,16)),q(nq,MIN(m,16)))
DO ib=0,m-1,16
  mb=MIN(16,m-ib)
  DO k=1,16 ! Unused arguments repeat the last array
    ii(k)=ib+MIN(k,mb)
  END DO
  CALL k_owned_mdot16(n,mb,a,x(ii(1))%v,x(ii(2))%v,x(ii(3))%v,x(ii(4))%v, &
    x(ii(5))%v,x(ii(6))%v,x(ii(7))%v,x(ii(8))%v, &
    x(ii(9))%v,x(ii(10))%v,x(ii(11))%v,x(ii(12))%v, &
    x(ii(13))%v,x(ii(14))%v,x(ii(15))%v,x(ii(16))%v,nw,w,np,nq,p,q)
  DO k=1,mb
    c(ib+k)=SUM(q(:,k))
  END DO
END DO
DEALLOCATE(p,q)
END SUBROUTINE k_owned_mdot
!---------------------------------------------------------------------------------
!> Partial sums for dot products of one array with up to 16 others on the device
!!
!! Partial sum `j` adds entries `j`, `j+np`, `j+2*np`, ..., so neighboring threads read
!! neighboring entries. The `np` partial sums are then reduced to `nq`, which are few
!! enough to be moved to the host in about the time of a scalar. The result does not depend
!! on how the work is divided between threads.
!---------------------------------------------------------------------------------
SUBROUTINE k_owned_mdot16(n,m,a,x1,x2,x3,x4,x5,x6,x7,x8, &
  x9,x10,x11,x12,x13,x14,x15,x16,nw,w,np,nq,p,q)
INTEGER(i4), INTENT(in) :: n !< Number of entries
INTEGER(i4), INTENT(in) :: m !< Number of right operands
KA, INTENT(in) :: a(n) !< Left operand [n]
KB, INTENT(in) :: x1(n) !< Right operand 1 [n]
KB, INTENT(in) :: x2(n) !< Right operand 2 [n]
KB, INTENT(in) :: x3(n) !< Right operand 3 [n]
KB, INTENT(in) :: x4(n) !< Right operand 4 [n]
KB, INTENT(in) :: x5(n) !< Right operand 5 [n]
KB, INTENT(in) :: x6(n) !< Right operand 6 [n]
KB, INTENT(in) :: x7(n) !< Right operand 7 [n]
KB, INTENT(in) :: x8(n) !< Right operand 8 [n]
KB, INTENT(in) :: x9(n) !< Right operand 9 [n]
KB, INTENT(in) :: x10(n) !< Right operand 10 [n]
KB, INTENT(in) :: x11(n) !< Right operand 11 [n]
KB, INTENT(in) :: x12(n) !< Right operand 12 [n]
KB, INTENT(in) :: x13(n) !< Right operand 13 [n]
KB, INTENT(in) :: x14(n) !< Right operand 14 [n]
KB, INTENT(in) :: x15(n) !< Right operand 15 [n]
KB, INTENT(in) :: x16(n) !< Right operand 16 [n]
INTEGER(i4), INTENT(in) :: nw !< Number of weights (`n`, or 0 if all entries are owned)
INTEGER(c_int8_t), INTENT(in) :: w(nw) !< Ownership weight (1/0) of each entry [nw]
INTEGER(i4), INTENT(in) :: np !< Number of partial sums
INTEGER(i4), INTENT(in) :: nq !< Number of sums returned to the host
KR, INTENT(inout) :: p(np,m) !< Work array, only used on the device [np,m]
KR, INTENT(inout) :: q(nq,m) !< Sums to be added for each product [nq,m]
KA :: at
KR :: tmp,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15,s16
INTEGER(i4) :: i,j,k
#ifdef OFT_GPU_OFFLOAD
!$omp target data map(alloc: p)
#endif
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do private(i,at,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15,s16) &
!$omp map(to: a,w,x1,x2,x3,x4,x5,x6,x7,x8,x9,x10,x11,x12,x13,x14,x15,x16) map(from: p)
#else
!$omp parallel do private(i,at,s1,s2,s3,s4,s5,s6,s7,s8,s9,s10,s11,s12,s13,s14,s15,s16)
#endif
DO j=1,np
  s1=KRZERO
  s2=KRZERO
  s3=KRZERO
  s4=KRZERO
  s5=KRZERO
  s6=KRZERO
  s7=KRZERO
  s8=KRZERO
  s9=KRZERO
  s10=KRZERO
  s11=KRZERO
  s12=KRZERO
  s13=KRZERO
  s14=KRZERO
  s15=KRZERO
  s16=KRZERO
  DO i=j,n,np
    at=KCONJ(a(i))
    IF(nw>0)at=at*REAL(w(i),r8)
    s1=s1+at*x1(i)
    IF(m>=2)s2=s2+at*x2(i)
    IF(m>=3)s3=s3+at*x3(i)
    IF(m>=4)s4=s4+at*x4(i)
    IF(m>=5)s5=s5+at*x5(i)
    IF(m>=6)s6=s6+at*x6(i)
    IF(m>=7)s7=s7+at*x7(i)
    IF(m>=8)s8=s8+at*x8(i)
    IF(m>=9)s9=s9+at*x9(i)
    IF(m>=10)s10=s10+at*x10(i)
    IF(m>=11)s11=s11+at*x11(i)
    IF(m>=12)s12=s12+at*x12(i)
    IF(m>=13)s13=s13+at*x13(i)
    IF(m>=14)s14=s14+at*x14(i)
    IF(m>=15)s15=s15+at*x15(i)
    IF(m>=16)s16=s16+at*x16(i)
  END DO
  p(j,1)=s1
  IF(m>=2)p(j,2)=s2
  IF(m>=3)p(j,3)=s3
  IF(m>=4)p(j,4)=s4
  IF(m>=5)p(j,5)=s5
  IF(m>=6)p(j,6)=s6
  IF(m>=7)p(j,7)=s7
  IF(m>=8)p(j,8)=s8
  IF(m>=9)p(j,9)=s9
  IF(m>=10)p(j,10)=s10
  IF(m>=11)p(j,11)=s11
  IF(m>=12)p(j,12)=s12
  IF(m>=13)p(j,13)=s13
  IF(m>=14)p(j,14)=s14
  IF(m>=15)p(j,15)=s15
  IF(m>=16)p(j,16)=s16
END DO
#ifdef OFT_GPU_OFFLOAD
!$omp target teams distribute parallel do collapse(2) private(i,tmp) map(to: p) map(from: q)
#else
!$omp parallel do collapse(2) private(i,tmp)
#endif
DO k=1,m
  DO j=1,nq
    tmp=KRZERO
    DO i=j,np,nq
      tmp=tmp+p(i,k)
    END DO
    q(j,k)=tmp
  END DO
END DO
#ifdef OFT_GPU_OFFLOAD
!$omp end target data
#endif
END SUBROUTINE k_owned_mdot16
