! Tests for one value type of test_gpu_lib.F90, which defines the macros used here (`VT`: value type)
IMPLICIT NONE
PRIVATE
INTEGER(i4) :: nfail = 0 ! Number of failed checks
INTEGER(i4) :: ncheck = 0 ! Number of checks
PUBLIC test_factor, nfail, ncheck
CONTAINS
! Count a check and report it if it failed
SUBROUTINE check(passed,msg)
LOGICAL, INTENT(in) :: passed
CHARACTER(LEN=*), INTENT(in) :: msg
ncheck=ncheck+1
IF(passed)RETURN
nfail=nfail+1
WRITE(*,'(3A)')'FAILED: ',PREFIX,msg
END SUBROUTINE check
! Check that `x` is the solution of A*X = B
SUBROUTINE check_solution(a,x,b,msg)
VT, INTENT(in) :: a(:,:),x(:,:),b(:,:)
CHARACTER(LEN=*), INTENT(in) :: msg
CALL check(ALL(ABS(MATMUL(a,x)-b)<=1.d-11*MAXVAL(ABS(b))),msg)
END SUBROUTINE check_solution
! Factorizations, solutions and inverses for matrices of size `n`
SUBROUTINE test_factor(n)
INTEGER(i4), INTENT(in) :: n
INTEGER(i4), PARAMETER :: nrhs = 3
INTEGER(i4) :: i,j,ierr,idev
VT :: s(n,n),g(n,n),b(n,nrhs),x(n,nrhs),eye(n,n)
VT, ALLOCATABLE :: f(:,:),finv(:,:)
INTEGER(i8) :: ipiv(n)
VT, POINTER, CONTIGUOUS :: h(:,:),h1(:),d1(:),d(:,:)
TYPE(oft_dev_array), TARGET :: dev
!---Positive definite and general matrices
DO j=1,n
  DO i=1,n
    s(i,j)=EXP(-0.05d0*ABS(i-j))
    g(i,j)=SIN(1.3d0*i+0.7d0*j*j)+MERGE(3.d0,0.d0,MOD(i,n)+1==j) ! Needs row exchanges
#ifdef TEST_COMPLEX
    s(i,j)=s(i,j)*EXP(CMPLX(0.d0,0.1d0*(i-j),c8))
    g(i,j)=g(i,j)*(1.d0,0.5d0)+CMPLX(0.d0,COS(0.3d0*i*j),c8)
#endif
    eye(i,j)=MERGE(1.d0,0.d0,i==j)
  END DO
END DO
DO j=1,nrhs
  b(:,j)=[(COS(1.d0*i*j),i=1,n)]
#ifdef TEST_COMPLEX
  b(:,j)=b(:,j)*(0.5d0,1.d0)
#endif
END DO
ALLOCATE(f(n,n),finv(n,n))
!---Arrays on the host. Values in the lower triangle must not be used by Cholesky
f=s
DO j=1,n
  f(j+1:n,j)=1.d3
END DO
CALL gpu_chol_factor(n,f,ierr)
CALL check(ierr==0,'Cholesky factorization')
x=b
CALL gpu_chol_solve(n,nrhs,f,x,ierr)
CALL check(ierr==0,'Cholesky solve')
CALL check_solution(s,x,b,'Cholesky solution')
CALL gpu_chol_inverse(n,f,ierr)
CALL check(ierr==0,'Cholesky inverse')
CALL check_solution(s,f,eye,'inverse from Cholesky factor')
f=g
CALL gpu_lu_factor(n,f,ipiv,ierr)
CALL check(ierr==0,'LU factorization')
IF(n>1)CALL check(ANY(ipiv/=[(INT(i,i8),i=1,n)]),'row exchanges')
x=b
CALL gpu_lu_solve(n,nrhs,f,ipiv,x,ierr)
CALL check(ierr==0,'LU solve')
CALL check_solution(g,x,b,'LU solution')
CALL gpu_lu_inverse(n,f,ipiv,finv,ierr)
CALL check(ierr==0,'LU inverse')
CALL check_solution(g,finv,eye,'inverse from LU factors')
!---Matrices that cannot be factored
f=-s
CALL gpu_chol_factor(n,f,ierr)
CALL check(gpu_lib_error(ierr)=='Matrix is singular or not positive definite','negative matrix')
f=0.d0
CALL gpu_lu_factor(n,f,ipiv,ierr)
CALL check(gpu_lib_error(ierr)=='Matrix is singular or not positive definite','singular matrix')
CALL check(gpu_lib_error(0)=='No error','message without an error')
!---Matrix that stays on the device: values are not moved by any of the calls
ALLOCATE(h(n,n))
h1(1:n*n)=>h
DO idev=1,2 ! Cholesky, LU
  CALL oft_dev_create(dev,h1)
  IF(idev==1)THEN
    h=s
  ELSE
    h=g
  END IF
  CALL oft_dev_host_changed(dev)
  CALL oft_dev_to_device(dev)
  CALL oft_dev_get(dev,d1)
  d(1:n,1:n)=>d1
  x=b
  IF(idev==1)THEN
    CALL gpu_chol_factor(n,d,ierr)
    CALL oft_dev_device_changed(dev)
#ifdef OFT_GPU_OFFLOAD
    h=0.d0 ! Must not be used
#endif
    CALL gpu_chol_solve(n,nrhs,d,x,ierr)
    CALL check_solution(s,x,b,'Cholesky solution on the device')
    CALL gpu_chol_inverse(n,d,ierr)
    CALL gpu_dense_mult(.FALSE.,n,n,nrhs,d,b,x,ierr)
    CALL check_solution(s,x,b,'product with inverse on the device')
    CALL oft_dev_to_host(dev)
    CALL check_solution(s,h,eye,'inverse moved to the host')
  ELSE
    CALL gpu_lu_factor(n,d,ipiv,ierr)
    CALL oft_dev_device_changed(dev)
#ifdef OFT_GPU_OFFLOAD
    h=0.d0
#endif
    CALL gpu_lu_solve(n,nrhs,d,ipiv,x,ierr)
    CALL check_solution(g,x,b,'LU solution on the device')
  END IF
  CALL oft_dev_delete(dev)
END DO
DEALLOCATE(h,f,finv)
END SUBROUTINE test_factor
