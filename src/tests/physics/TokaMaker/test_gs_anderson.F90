!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_gs_anderson.F90
!
!> Regression tests for the Anderson acceleration of the TokaMaker nonlinear iteration
!! (@ref oft_gs::gs_anderson "gs_anderson") on linear fixed-point problems \f$ G(x) = D x + b \f$ (diagonal \f$ D \f$),
!! with an iterate of two vectors (as in gs_solve, where lagged fields are accelerated with the flux):
!! - With no history the update is the relaxed (Picard) update
!! - Convergence to the fixed point in fewer iterations than the relaxed iteration
!! - Nearly dependent history columns (scalar \f$ D \f$): finite updates and convergence
!! - A non-finite extrapolation: the history is discarded, the relaxed update is used and acceleration resumes
!! - The history depth of a solve (@ref oft_gs::gs_aa_depth_limit "gs_aa_depth_limit"): a short solve gives the same
!!   updates as the first updates of a longer solve, and one less stored difference would change them
!------------------------------------------------------------------------------
PROGRAM test_gs_anderson
USE oft_base
USE oft_la_base, ONLY: oft_vector, oft_vector_ptr
USE oft_native_la, ONLY: oft_native_vector
USE oft_gs, ONLY: gs_anderson, gs_aa_depth_limit, gs_aa_max_depth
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
CALL test_depth_limit()
IF(oft_env%head_proc)THEN
  WRITE(*,*)'Iterations (Picard, Anderson, Anderson dependent):',its_picard,its_aa,its_dep
  OPEN(NEWUNIT=io_unit,FILE='gs_anderson.results')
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
!> Create a local native vector of length `n`
SUBROUTINE create_local_vec(vec)
CLASS(oft_vector), POINTER, INTENT(out) :: vec
ALLOCATE(oft_native_vector::vec)
SELECT TYPE(this=>vec)
  CLASS IS(oft_native_vector)
    this%n=n; this%ng=n
    this%nslice=this%n
    ALLOCATE(this%v(this%n))
    this%v=0.d0
    ALLOCATE(this%stitch_info)
    ALLOCATE(this%stitch_info%be(this%n))
    this%stitch_info%full=.TRUE.
    this%stitch_info%nbe=0
    this%stitch_info%be=.FALSE.
END SELECT
END SUBROUTINE create_local_vec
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
!! or if a non-finite update or a fallback occurred, or the solution is not the fixed point)
FUNCTION solve(depth) RESULT(its)
INTEGER(i4), INTENT(in) :: depth
INTEGER(i4) :: its
INTEGER(i4) :: i,k
REAL(r8) :: res,err
TYPE(gs_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL create_local_vec(x(k)%f)
  CALL create_local_vec(g(k)%f)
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
  CALL aa%delete
END IF
DO k=1,2
  CALL x(k)%f%delete
  CALL g(k)%f%delete
  DEALLOCATE(x(k)%f,g(k)%f)
END DO
END FUNCTION solve
!> With no history (and after a reset) the update is exactly the relaxed update x + beta*(G(x) - x)
SUBROUTINE test_relaxed()
INTEGER(i4) :: i,j,k
REAL(r8) :: ref(n,2),err
TYPE(gs_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL create_local_vec(x(k)%f)
  CALL create_local_vec(g(k)%f)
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
  CALL x(k)%f%delete
  CALL g(k)%f%delete
  DEALLOCATE(x(k)%f,g(k)%f)
END DO
END SUBROUTINE test_relaxed
!> A non-finite extrapolation (a stored difference made infinite) falls back to the relaxed update, discards the
!! history and acceleration resumes on the next calls
SUBROUTINE test_nonfinite()
INTEGER(i4) :: i,k
REAL(r8) :: ref(n,2),err
LOGICAL :: finite
TYPE(gs_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL create_local_vec(x(k)%f)
  CALL create_local_vec(g(k)%f)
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
  CALL x(k)%f%delete
  CALL g(k)%f%delete
  DEALLOCATE(x(k)%f,g(k)%f)
END DO
END SUBROUTINE test_nonfinite
!> Iterate after `nupd` updates from x = 0, with the history reset before the update of each iteration before
!! `aa_start` (as in gs_picard_solve) and `depth` stored differences (0: relaxed iteration)
SUBROUTINE iterate(depth,aa_start,nupd,xout)
INTEGER(i4), INTENT(in) :: depth
INTEGER(i4), INTENT(in) :: aa_start
INTEGER(i4), INTENT(in) :: nupd
REAL(r8), INTENT(out) :: xout(n,2)
INTEGER(i4) :: i,k
TYPE(gs_anderson) :: aa
TYPE(oft_vector_ptr) :: x(2),g(2)
DO k=1,2
  CALL create_local_vec(x(k)%f)
  CALL create_local_vec(g(k)%f)
END DO
IF(depth>0)CALL aa%setup(g,depth,beta,1.d-10)
DO i=1,nupd
  DO k=1,2
    CALL setv(g(k)%f,d(:,k)*vals(x(k)%f)+b(:,k))
  END DO
  IF(depth>0)THEN
    IF(i<aa_start)CALL aa%reset
    CALL aa%mix(x,g)
  ELSE
    DO k=1,2
      CALL g(k)%f%add(beta(k),1.d0-beta(k),x(k)%f)
    END DO
  END IF
  DO k=1,2
    CALL x(k)%f%add(0.d0,1.d0,g(k)%f)
  END DO
END DO
DO k=1,2
  xout(:,k)=vals(x(k)%f)
END DO
IF(depth>0)CALL aa%delete
DO k=1,2
  CALL x(k)%f%delete
  CALL g(k)%f%delete
  DEALLOCATE(x(k)%f,g(k)%f)
END DO
END SUBROUTINE iterate
!> History depth of a solve with `maxits` updates: the updates equal the first `maxits` updates of a longer solve
!! (requested depth stored), so no usable difference is dropped, and one less stored difference changes them, so no
!! storage is unused
SUBROUTINE test_depth_limit()
INTEGER(i4), PARAMETER :: depths(3) = [1,2,5]
INTEGER(i4) :: aa_start,maxits,j,mdepth,nsame,nminimal
REAL(r8) :: x_long(n,2),x_short(n,2)
CALL set_problem(.FALSE.)
nsame=0
nminimal=0
DO aa_start=1,4
  DO maxits=1,6
    DO j=1,SIZE(depths)
      mdepth=gs_aa_depth_limit(depths(j),maxits,aa_start)
      CALL iterate(MIN(depths(j),gs_aa_max_depth),aa_start,maxits,x_long)
      CALL iterate(MAX(mdepth,0),aa_start,maxits,x_short)
      IF(MAXVAL(ABS(x_short-x_long))>1.d-10)THEN
        WRITE(*,'(A,3I4)')'Short solve differs (aa_start, maxits, depth):',aa_start,maxits,depths(j)
        nsame=nsame+1
      END IF
      IF(mdepth>0)THEN
        CALL iterate(mdepth-1,aa_start,maxits,x_short)
        IF(MAXVAL(ABS(x_short-x_long))<1.d-6)THEN
          WRITE(*,'(A,3I4)')'Unused history storage (aa_start, maxits, depth):',aa_start,maxits,depths(j)
          nminimal=nminimal+1
        END IF
      END IF
    END DO
  END DO
END DO
CALL check(gs_aa_depth_limit(5,3,3)==1,'One stored difference for 3 iterations (default start)')
CALL check(nsame==0,'Short solve updates match the first updates of a longer solve')
CALL check(nminimal==0,'Every stored difference is used')
END SUBROUTINE test_depth_limit
END PROGRAM test_gs_anderson
