!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_anderson.F90
!
!> Regression tests for Anderson acceleration (@ref oft_anderson_mod::oft_anderson "oft_anderson", used for the
!! TokaMaker nonlinear iteration) on linear fixed-point problems \f$ G(x) = D x + b \f$ (diagonal \f$ D \f$),
!! with an iterate of two vectors (as in TokaMaker, where lagged fields are accelerated with the flux):
!! - With no history the update is the relaxed (Picard) update
!! - Convergence to the fixed point in fewer iterations than the relaxed iteration
!! - Nearly dependent history columns (scalar \f$ D \f$): finite updates and convergence
!! - A non-finite extrapolation: the history is discarded, the relaxed update is used and acceleration resumes
!! - A repeated residual with full history: the zero difference is not stored and the update matches one computed
!!   directly from the stored iterates and residuals
!! - Depth 0: every update is the relaxed update
!------------------------------------------------------------------------------
PROGRAM test_anderson
USE oft_base
USE oft_la_base, ONLY: oft_vector, oft_vector_ptr
USE oft_native_la, ONLY: oft_native_vector, native_vector_create_local, native_vector_destroy_local
USE oft_anderson_mod, ONLY: oft_anderson
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_value, ieee_positive_inf
IMPLICIT NONE
INTEGER(i4), PARAMETER :: n = 40
REAL(r8), PARAMETER :: beta(2) = [0.8d0,1.d0] !< Mixing for each vector (flux under-relaxed, lagged field not)
INTEGER(i4) :: io_unit,nfail,its_picard,its_aa,its_dep
REAL(r8) :: d(n,2),b(n,2)
CALL oft_init
nfail=0
CALL test_relaxed()
!---Diagonal entries spread over (0.5,0.99): Picard converges slowly
CALL set_problem(.FALSE.)
its_picard=solve(0)
its_aa=solve(5)
CALL check(its_aa>0,'Anderson iteration converged')
CALL check(its_picard>0,'Picard iteration converged')
CALL check(3*its_aa<its_picard,'Anderson iteration at least 3x faster than Picard')
!---Scalar contraction: all differences are parallel (Gram matrix of rank 1)
CALL set_problem(.TRUE.)
its_dep=solve(5)
CALL check(its_dep>0,'Anderson iteration converged with dependent history columns')
CALL test_nonfinite()
CALL test_repeated()
CALL test_depth0()
IF(oft_env%head_proc)THEN
  WRITE(*,*)'Iterations (Picard, Anderson, Anderson dependent):',its_picard,its_aa,its_dep
  OPEN(NEWUNIT=io_unit,FILE='anderson.results')
  WRITE(io_unit,*)nfail
  CLOSE(io_unit)
END IF
CALL oft_finalize
CONTAINS
!> Record a check
SUBROUTINE check(pass,name)
LOGICAL, INTENT(in) :: pass
CHARACTER(LEN=*), INTENT(in) :: name
IF(pass)THEN
  WRITE(*,'(2A)')'PASSED: ',name
ELSE
  WRITE(*,'(2A)')'FAILED: ',name
  nfail=nfail+1
END IF
END SUBROUTINE check
!> Pointer to the values of a native vector
FUNCTION vals(vec) RESULT(v)
CLASS(oft_vector), INTENT(in) :: vec
REAL(r8), POINTER :: v(:)
NULLIFY(v)
SELECT TYPE(vec)
  CLASS IS(oft_native_vector)
    v=>vec%v
END SELECT
END FUNCTION vals
!> Set the values of a native vector
SUBROUTINE setv(vec,a)
CLASS(oft_vector), INTENT(inout) :: vec
REAL(r8), INTENT(in) :: a(n)
SELECT TYPE(vec)
  CLASS IS(oft_native_vector)
    vec%v=a
END SELECT
END SUBROUTINE setv
!> Fixed-point problem: diagonal entries of the two vectors and constant terms
SUBROUTINE set_problem(scalar)
LOGICAL, INTENT(in) :: scalar
INTEGER(i4) :: i
DO i=1,n
  IF(scalar)THEN
    d(i,:)=0.9d0
  ELSE
    d(i,1)=0.5d0+0.49d0*REAL(i-1,r8)/REAL(n-1,r8)
    d(i,2)=0.9d0-0.3d0*REAL(i-1,r8)/REAL(n-1,r8)
  END IF
  b(i,1)=1.d0+0.5d0*SIN(REAL(i,r8))
  b(i,2)=-1.d0+0.2d0*COS(REAL(i,r8))
END DO
END SUBROUTINE set_problem
!> Solve from x = 0 with a given depth (0: relaxed iteration), returning the iteration count (-1 if not converged,
!! or if a non-finite update or a fallback occurred, the solution is not the fixed point, or the stored Gram matrix
!! does not match the stored differences)
FUNCTION solve(depth) RESULT(its)
INTEGER(i4), INTENT(in) :: depth
INTEGER(i4) :: its
INTEGER(i4) :: i,k
REAL(r8) :: res,err
TYPE(oft_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL native_vector_create_local(x(k)%f,n)
  CALL native_vector_create_local(g(k)%f,n)
END DO
IF(depth>0)CALL aa%setup(g,depth,beta,1.d-10)
its=-1
DO i=1,10000
  res=0.d0
  DO k=1,2
    CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
    res=MAX(res,MAXVAL(ABS(vals(g(k)%f)-vals(x(k)%f))))
  END DO
  IF(res<1.d-11)THEN
    its=i
    EXIT
  END IF
  IF(depth>0)THEN
    CALL aa%mix(x,g)
  ELSE
    DO k=1,2
      CALL g(k)%f%add(beta(k),1.d0-beta(k),x(k)%f)
    END DO
  END IF
  DO k=1,2
    IF(ANY(vals(g(k)%f)/=vals(g(k)%f)).OR.ANY(ABS(vals(g(k)%f))>1.d10))its=-2
    CALL x(k)%f%add(0.d0,1.d0,g(k)%f)
  END DO
  IF(its==-2)EXIT
END DO
!---Converged to the fixed point x = b/(1-d)?
IF(its>0)THEN
  err=0.d0
  DO k=1,2
    err=MAX(err,MAXVAL(ABS(vals(x(k)%f)-b(:,k)/(1.d0-d(:,k)))))
  END DO
  IF(err>1.d-9)its=-3
END IF
IF(depth>0)THEN
  IF(aa%nfallback/=0)its=-4
  !---Gram matrix kept between calls (updated by row) matches the stored differences
  IF((aa%nhist==0).OR.(gram_err(aa)>1.d-12))its=-5
  CALL aa%delete
END IF
DO k=1,2
  CALL native_vector_destroy_local(x(k)%f)
  CALL native_vector_destroy_local(g(k)%f)
END DO
END FUNCTION solve
!> With no history (and after a reset) the update is exactly the relaxed update x + beta*(G(x) - x)
SUBROUTINE test_relaxed()
INTEGER(i4) :: i,j,k
REAL(r8) :: ref(n,2),err
TYPE(oft_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL native_vector_create_local(x(k)%f,n)
  CALL native_vector_create_local(g(k)%f,n)
END DO
CALL aa%setup(g,5,beta,1.d-10)
CALL set_problem(.FALSE.)
DO i=1,3
  DO k=1,2
    CALL setv(x(k)%f,COS(REAL(i*k,r8)*[(REAL(j,r8),j=1,n)]))
    CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
    ref(:,k)=vals(x(k)%f)+beta(k)*(vals(g(k)%f)-vals(x(k)%f))
  END DO
  IF(i==3)CALL aa%reset ! Second call has history (not the relaxed update), third follows a reset
  CALL aa%mix(x,g)
  IF(i==2)CYCLE
  err=0.d0
  DO k=1,2
    err=MAX(err,MAXVAL(ABS(vals(g(k)%f)-ref(:,k))))
  END DO
  CALL check(err<1.d-14,'Relaxed update without history')
END DO
CALL aa%delete
DO k=1,2
  CALL native_vector_destroy_local(x(k)%f)
  CALL native_vector_destroy_local(g(k)%f)
END DO
END SUBROUTINE test_relaxed
!> A non-finite extrapolation (a stored difference made infinite) falls back to the relaxed update, discards the
!! history and acceleration resumes on the next calls
SUBROUTINE test_nonfinite()
INTEGER(i4) :: i,k
REAL(r8) :: ref(n,2),err
LOGICAL :: finite
TYPE(oft_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL native_vector_create_local(x(k)%f,n)
  CALL native_vector_create_local(g(k)%f,n)
END DO
CALL set_problem(.FALSE.)
CALL aa%setup(g,5,beta,1.d-10)
DO i=1,4
  DO k=1,2
    CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
  END DO
  CALL aa%mix(x,g)
  DO k=1,2
    CALL x(k)%f%add(0.d0,1.d0,g(k)%f)
  END DO
END DO
CALL check(aa%nhist==3,'History stored before non-finite extrapolation')
!---Corrupt the newest stored difference so that the extrapolation overflows
CALL setv(aa%dg(aa%newest,1)%f,SPREAD(ieee_value(1.d0,ieee_positive_inf),1,n))
DO k=1,2
  CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
  ref(:,k)=vals(x(k)%f)+beta(k)*(vals(g(k)%f)-vals(x(k)%f))
END DO
CALL aa%mix(x,g)
err=0.d0
finite=.TRUE.
DO k=1,2
  err=MAX(err,MAXVAL(ABS(vals(g(k)%f)-ref(:,k))))
  finite=finite.AND.ALL(ABS(vals(g(k)%f))<=HUGE(1.d0))
END DO
CALL check(aa%nfallback==1,'Non-finite extrapolation counted')
CALL check(aa%nhist==0,'History discarded after non-finite extrapolation')
CALL check(finite.AND.(err<1.d-14),'Relaxed update after non-finite extrapolation')
!---Acceleration resumes: history is rebuilt and the iteration converges
DO i=1,200
  DO k=1,2
    CALL x(k)%f%add(0.d0,1.d0,g(k)%f)
    CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
  END DO
  err=MAX(MAXVAL(ABS(vals(g(1)%f)-vals(x(1)%f))),MAXVAL(ABS(vals(g(2)%f)-vals(x(2)%f))))
  IF(err<1.d-11)EXIT
  CALL aa%mix(x,g)
  IF(i==2)CALL check(aa%nhist==1,'History rebuilt after non-finite extrapolation')
END DO
CALL check((err<1.d-11).AND.(aa%nfallback==1),'Converged after non-finite extrapolation')
CALL aa%delete
DO k=1,2
  CALL native_vector_destroy_local(x(k)%f)
  CALL native_vector_destroy_local(g(k)%f)
END DO
END SUBROUTINE test_nonfinite
!> Residuals f1, f2, f3, f3, f5 with depth 2 (history full from the third call): the zero difference of the
!! repeated residual is not stored, and the fourth and fifth updates match the Anderson update computed directly
!! from the last two nonzero differences of the iterates and residuals
SUBROUTINE test_repeated()
INTEGER(i4) :: i,j,k
INTEGER(i4) :: cols(2,5)
REAL(r8) :: xs(n,2,5),fs(n,2,5),ref(n,2),err,gerr
TYPE(oft_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL native_vector_create_local(x(k)%f,n)
  CALL native_vector_create_local(g(k)%f,n)
END DO
CALL aa%setup(g,2,beta,1.d-10)
DO i=1,5
  DO k=1,2
    xs(:,k,i)=SIN(REAL(i+3*k,r8)*[(REAL(j,r8),j=1,n)])
    fs(:,k,i)=COS(REAL(2*i+k,r8)*[(REAL(j,r8),j=1,n)])/REAL(i,r8)
  END DO
END DO
fs(:,:,4)=fs(:,:,3)
!---Differences (between calls j-1 and j) used for the reference update of calls 4 and 5
cols(:,3)=[2,3]
cols(:,4)=[2,3]
cols(:,5)=[3,5]
DO i=1,5
  DO k=1,2
    CALL setv(x(k)%f,xs(:,k,i))
    CALL setv(g(k)%f,xs(:,k,i)+fs(:,k,i))
  END DO
  CALL aa%mix(x,g)
  IF(i<3)CYCLE
  CALL anderson_ref(xs,fs,i,cols(:,i),ref)
  err=0.d0
  DO k=1,2
    err=MAX(err,MAXVAL(ABS(vals(g(k)%f)-ref(:,k))))
  END DO
  gerr=gram_err(aa)
  IF(i==3)THEN
    CYCLE
  ELSE IF(i==4)THEN
    CALL check((aa%nhist==2).AND.(gerr<1.d-12),'History and Gram matrix kept after repeated residual')
    CALL check(err<1.d-12,'Update after repeated residual matches direct calculation')
  ELSE
    CALL check((aa%nhist==2).AND.(gerr<1.d-12),'History and Gram matrix after repeated residual and new difference')
    CALL check(err<1.d-12,'Update after new difference matches direct calculation')
  END IF
END DO
CALL check(aa%nfallback==0,'No fallback with repeated residual')
CALL aa%delete
DO k=1,2
  CALL native_vector_destroy_local(x(k)%f)
  CALL native_vector_destroy_local(g(k)%f)
END DO
END SUBROUTINE test_repeated
!> Anderson update of call `i` computed directly,
!! \f$ x_i + \beta f_i - \sum_l \gamma_l (\Delta x_l + \beta \Delta f_l) \f$, with the differences ending at
!! calls `cols` and \f$ \gamma \f$ from the normal equations of \f$ \min \| f_i - \sum_l \gamma_l \Delta f_l \| \f$
SUBROUTINE anderson_ref(xs,fs,i,cols,ref)
REAL(r8), INTENT(in) :: xs(:,:,:),fs(:,:,:)
INTEGER(i4), INTENT(in) :: i,cols(2)
REAL(r8), INTENT(out) :: ref(n,2)
INTEGER(i4) :: k,l,m
REAL(r8) :: a(2,2),r(2),gam(2),det,dfs(n,2,2),dxs(n,2,2)
DO l=1,2
  dfs(:,:,l)=fs(:,:,cols(l))-fs(:,:,cols(l)-1)
  dxs(:,:,l)=xs(:,:,cols(l))-xs(:,:,cols(l)-1)
END DO
DO l=1,2
  r(l)=SUM(dfs(:,:,l)*fs(:,:,i))
  DO m=1,2
    a(l,m)=SUM(dfs(:,:,l)*dfs(:,:,m))
  END DO
END DO
det=a(1,1)*a(2,2)-a(1,2)*a(2,1)
gam(1)=(a(2,2)*r(1)-a(1,2)*r(2))/det
gam(2)=(a(1,1)*r(2)-a(2,1)*r(1))/det
DO k=1,2
  ref(:,k)=xs(:,k,i)+beta(k)*fs(:,k,i)
  DO l=1,2
    ref(:,k)=ref(:,k)-gam(l)*(dxs(:,k,l)+beta(k)*dfs(:,k,l))
  END DO
END DO
END SUBROUTINE anderson_ref
!> Largest difference between the stored Gram matrix and the inner products of the stored differences
FUNCTION gram_err(aa) RESULT(err)
TYPE(oft_anderson), INTENT(in) :: aa
REAL(r8) :: err
INTEGER(i4) :: i,j,k
err=0.d0
DO i=1,aa%nhist
  DO j=1,aa%nhist
    err=MAX(err,ABS(aa%gram(i,j)-SUM([(aa%df(i,k)%f%dot(aa%df(j,k)%f),k=1,2)])))
  END DO
END DO
END FUNCTION gram_err
!> With depth 0 consecutive updates are relaxed updates (no history is stored)
SUBROUTINE test_depth0()
INTEGER(i4) :: i,j,k
REAL(r8) :: ref(n,2),err
TYPE(oft_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL native_vector_create_local(x(k)%f,n)
  CALL native_vector_create_local(g(k)%f,n)
END DO
CALL aa%setup(g,0,beta,1.d-10)
CALL set_problem(.FALSE.)
err=0.d0
DO i=1,3
  DO k=1,2
    CALL setv(x(k)%f,COS(REAL(i*k,r8)*[(REAL(j,r8),j=1,n)]))
    CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
    ref(:,k)=vals(x(k)%f)+beta(k)*(vals(g(k)%f)-vals(x(k)%f))
  END DO
  CALL aa%mix(x,g)
  DO k=1,2
    err=MAX(err,MAXVAL(ABS(vals(g(k)%f)-ref(:,k))))
  END DO
END DO
CALL check((err<1.d-14).AND.(aa%nhist==0),'Relaxed updates with depth 0')
CALL aa%delete
DO k=1,2
  CALL native_vector_destroy_local(x(k)%f)
  CALL native_vector_destroy_local(g(k)%f)
END DO
END SUBROUTINE test_depth0
END PROGRAM test_anderson
