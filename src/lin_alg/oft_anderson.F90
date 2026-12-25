!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_anderson.F90
!
!> Anderson acceleration of fixed-point iterations (@ref oft_anderson_mod::oft_anderson "oft_anderson")
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_lin_alg
!------------------------------------------------------------------------------
MODULE oft_anderson_mod
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
USE oft_local
USE oft_base
USE oft_la_base, ONLY: oft_vector, oft_vector_ptr
IMPLICIT NONE
#include "local.h"
PRIVATE
!> Residual differences with norm below this times \f$ \| x \| + \| G(x) \| \f$ (the rounding level of the
!! residual \f$ G(x) - x \f$) are not stored
REAL(r8), PARAMETER :: anderson_df_floor = 1.d1*EPSILON(1.d0)
!------------------------------------------------------------------------------
!> Anderson acceleration (type-II) of a fixed-point iteration \f$ x = G(x) \f$
!!
!! Anderson (1965); the type-II form follows Fang and Saad (2009) and Walker and Ni (2011). For iterate
!! \f$ x_k \f$, update \f$ g_k = G(x_k) \f$ and residual \f$ f_k = g_k - x_k \f$ the next iterate is
!! \f$ x_{k+1} = x_k + \beta f_k - \sum_i \gamma_i (\Delta x_i + \beta \Delta f_i) \f$, where
!! \f$ \Delta x_i \f$ and \f$ \Delta f_i \f$ are differences of successive iterates and residuals and
!! \f$ \gamma \f$ minimizes \f$ \| f_k - \sum_i \gamma_i \Delta f_i \|_2 \f$ (the residual of the combination,
!! linearized) over the most recent `depth` differences. With no history this is the relaxed update
!! \f$ x_k + \beta f_k \f$.
!!
!! The iterate may consist of several vectors, which share the coefficients and the residual norm but may have
!! different mixing parameters (\f$ \beta \f$ is then diagonal). Differences are normalized by
!! \f$ \| \Delta f_i \| \f$ and the least-squares problem is solved through the eigendecomposition of their Gram
!! matrix (kept between calls), discarding directions with eigenvalues below `rcond` times the largest. A new
!! difference that is not finite, or at the rounding level of the residual (eg. a repeated residual), is not stored:
!! normalizing it would amplify rounding errors in the iterate difference without bound. If the least-squares solve fails
!! or the accelerated update is not finite, the history is discarded and the relaxed update is used instead
!! (counted in `nfallback`). With `depth = 0` every update is the relaxed update.
!------------------------------------------------------------------------------
TYPE, PUBLIC :: oft_anderson
  INTEGER(i4) :: depth = 0 !< Maximum number of stored differences
  INTEGER(i4) :: nvec = 0 !< Number of vectors in iterate
  INTEGER(i4) :: nhist = 0 !< Number of stored differences (slots 1 to `nhist`)
  INTEGER(i4) :: newest = 0 !< Slot of most recent difference
  INTEGER(i4) :: nfallback = 0 !< Number of accelerated updates replaced by the relaxed update
  LOGICAL :: have_prev = .FALSE. !< Previous iterate and residual are stored?
  REAL(r8) :: rcond = 1.d-10 !< Relative eigenvalue cutoff for the Gram matrix
  REAL(r8), POINTER, DIMENSION(:) :: beta => NULL() !< Mixing parameter for each vector [nvec]
  REAL(r8), POINTER, DIMENSION(:,:) :: gram => NULL() !< Gram matrix of stored residual differences [depth,depth]
  TYPE(oft_vector_ptr), POINTER, DIMENSION(:) :: f => NULL() !< Current residual [nvec]
  TYPE(oft_vector_ptr), POINTER, DIMENSION(:) :: f_prev => NULL() !< Previous residual [nvec]
  TYPE(oft_vector_ptr), POINTER, DIMENSION(:) :: x_prev => NULL() !< Previous iterate [nvec]
  TYPE(oft_vector_ptr), POINTER, DIMENSION(:,:) :: df => NULL() !< Normalized residual differences [depth,nvec]
  TYPE(oft_vector_ptr), POINTER, DIMENSION(:,:) :: dg => NULL() !< Normalized update differences [depth,nvec]
CONTAINS
  !> Allocate storage
  PROCEDURE :: setup => anderson_setup
  !> Discard history
  PROCEDURE :: reset => anderson_reset
  !> Compute accelerated update
  PROCEDURE :: mix => anderson_mix
  !> Free storage
  PROCEDURE :: delete => anderson_delete
END TYPE oft_anderson
CONTAINS
!------------------------------------------------------------------------------
!> Allocate storage for Anderson acceleration
!------------------------------------------------------------------------------
SUBROUTINE anderson_setup(self,templates,depth,beta,rcond)
CLASS(oft_anderson), INTENT(inout) :: self !< Anderson acceleration object
TYPE(oft_vector_ptr), INTENT(in) :: templates(:) !< Template vectors for each part of the iterate
INTEGER(i4), INTENT(in) :: depth !< Maximum number of stored differences (0: relaxed update only)
REAL(r8), INTENT(in) :: beta(:) !< Mixing parameter for each part of the iterate
REAL(r8), INTENT(in) :: rcond !< Relative eigenvalue cutoff for the Gram matrix
INTEGER(i4) :: i,j
DEBUG_STACK_PUSH
IF(depth<0)CALL oft_abort('Depth must be non-negative','anderson_setup',__FILE__)
IF(SIZE(beta)/=SIZE(templates))CALL oft_abort('Size of beta does not match number of vectors','anderson_setup', &
  __FILE__)
CALL self%delete
self%depth=depth
self%nvec=SIZE(templates)
ALLOCATE(self%beta(self%nvec))
self%beta=beta
self%rcond=rcond
self%nfallback=0
ALLOCATE(self%gram(depth,depth))
self%gram=0.d0
ALLOCATE(self%f(self%nvec),self%f_prev(self%nvec),self%x_prev(self%nvec))
ALLOCATE(self%df(depth,self%nvec),self%dg(depth,self%nvec))
DO j=1,self%nvec
  CALL templates(j)%f%new(self%f(j)%f)
  CALL templates(j)%f%new(self%f_prev(j)%f)
  CALL templates(j)%f%new(self%x_prev(j)%f)
  DO i=1,depth
    CALL templates(j)%f%new(self%df(i,j)%f)
    CALL templates(j)%f%new(self%dg(i,j)%f)
  END DO
END DO
CALL self%reset
DEBUG_STACK_POP
END SUBROUTINE anderson_setup
!------------------------------------------------------------------------------
!> Discard Anderson acceleration history
!------------------------------------------------------------------------------
SUBROUTINE anderson_reset(self)
CLASS(oft_anderson), INTENT(inout) :: self !< Anderson acceleration object
self%nhist=0
self%newest=0
self%have_prev=.FALSE.
END SUBROUTINE anderson_reset
!------------------------------------------------------------------------------
!> Compute Anderson-accelerated update
!!
!! On input `g` is the update \f$ G(x) \f$ of iterate `x`, on output it is the next iterate.
!------------------------------------------------------------------------------
SUBROUTINE anderson_mix(self,x,g)
CLASS(oft_anderson), INTENT(inout) :: self !< Anderson acceleration object
TYPE(oft_vector_ptr), INTENT(in) :: x(:) !< Current iterate
TYPE(oft_vector_ptr), INTENT(in) :: g(:) !< Update (input), next iterate (output)
INTEGER(i4) :: i,j,k,m,info,lwork
REAL(r8) :: dfnorm,dffloor,emax,gnorm
REAL(r8), ALLOCATABLE :: gram(:,:),evals(:),work(:),rhs(:),gam(:)
CLASS(oft_vector), POINTER :: tmp
DEBUG_STACK_PUSH
!---Residual of current iterate
DO k=1,self%nvec
  CALL self%f(k)%f%add(0.d0,1.d0,g(k)%f,-1.d0,x(k)%f)
END DO
!---Add newest difference (normalized by residual difference) and its row of the Gram matrix. The candidate is
!---formed in the storage of the previous residual and iterate (replaced below), and swapped into the history only
!---if it is nonzero and finite, so that the stored differences and the Gram matrix are never left inconsistent
IF(self%have_prev.AND.(self%depth>0))THEN
  dfnorm=0.d0
  dffloor=0.d0
  gnorm=0.d0
  DO k=1,self%nvec
    CALL self%f_prev(k)%f%add(-1.d0,1.d0,self%f(k)%f)
    dfnorm=dfnorm+self%f_prev(k)%f%dot(self%f_prev(k)%f)
    dffloor=dffloor+x(k)%f%dot(x(k)%f)
    gnorm=gnorm+g(k)%f%dot(g(k)%f)
  END DO
  dfnorm=SQRT(dfnorm)
  dffloor=anderson_df_floor*(SQRT(dffloor)+SQRT(gnorm))
  IF((dfnorm>dffloor).AND.ieee_is_finite(dfnorm))THEN
    j=MOD(self%newest,self%depth)+1
    DO k=1,self%nvec
      CALL self%x_prev(k)%f%add(-1.d0,1.d0,x(k)%f)
      CALL self%x_prev(k)%f%add(1.d0,self%beta(k),self%f_prev(k)%f)
      CALL self%f_prev(k)%f%scale(1.d0/dfnorm)
      CALL self%x_prev(k)%f%scale(1.d0/dfnorm)
      tmp=>self%df(j,k)%f
      self%df(j,k)%f=>self%f_prev(k)%f
      self%f_prev(k)%f=>tmp
      tmp=>self%dg(j,k)%f
      self%dg(j,k)%f=>self%x_prev(k)%f
      self%x_prev(k)%f=>tmp
    END DO
    self%newest=j
    self%nhist=MIN(self%nhist+1,self%depth)
    m=self%nhist
    self%gram(j,1:m)=0.d0
    DO k=1,self%nvec
      self%gram(j,1:m)=self%gram(j,1:m)+self%df(j,k)%f%mdot(self%df(1:m,k),m)
    END DO
    self%gram(1:m,j)=self%gram(j,1:m)
  END IF
END IF
DO k=1,self%nvec
  CALL self%f_prev(k)%f%add(0.d0,1.d0,self%f(k)%f)
  CALL self%x_prev(k)%f%add(0.d0,1.d0,x(k)%f)
  !---Relaxed update
  CALL g(k)%f%add(0.d0,1.d0,x(k)%f,self%beta(k),self%f(k)%f)
END DO
self%have_prev=.TRUE.
m=self%nhist
IF(m==0)THEN
  DEBUG_STACK_POP
  RETURN
END IF
!---Least-squares coefficients from (truncated) eigendecomposition of Gram matrix
ALLOCATE(gram(m,m),evals(m),rhs(m),gam(m))
rhs=0.d0
DO k=1,self%nvec
  rhs=rhs+self%f(k)%f%mdot(self%df(1:m,k),m)
END DO
gram=self%gram(1:m,1:m)
ALLOCATE(work(1))
CALL dsyev('V','U',m,gram,m,evals,work,-1,info)
lwork=INT(work(1),4)
DEALLOCATE(work)
ALLOCATE(work(lwork))
CALL dsyev('V','U',m,gram,m,evals,work,lwork,info)
DEALLOCATE(work)
IF(info==0)THEN
  emax=MAXVAL(evals)
  gam=0.d0
  DO i=1,m
    IF(evals(i)<=self%rcond*emax)CYCLE
    gam=gam+gram(:,i)*DOT_PRODUCT(gram(:,i),rhs)/evals(i)
  END DO
  !---Accelerated update
  gnorm=0.d0
  DO k=1,self%nvec
    CALL g(k)%f%maxpy(-gam,self%dg(1:m,k),m)
    gnorm=gnorm+g(k)%f%norm(1) ! 1-norm: NaN or Inf in any entry, without overflow of squares
  END DO
END IF
DEALLOCATE(gram,evals,rhs,gam)
!---Failed least-squares solve or non-finite extrapolation: discard the history and use the relaxed update
IF(info/=0)THEN
  CALL anderson_fallback
ELSE IF(.NOT.ieee_is_finite(gnorm))THEN
  DO k=1,self%nvec
    CALL g(k)%f%add(0.d0,1.d0,x(k)%f,self%beta(k),self%f(k)%f)
  END DO
  CALL anderson_fallback
END IF
DEBUG_STACK_POP
CONTAINS
!> Discard the history and count the fallback
SUBROUTINE anderson_fallback
CALL self%reset
self%nfallback=self%nfallback+1
END SUBROUTINE anderson_fallback
END SUBROUTINE anderson_mix
!------------------------------------------------------------------------------
!> Free storage for Anderson acceleration
!------------------------------------------------------------------------------
SUBROUTINE anderson_delete(self)
CLASS(oft_anderson), INTENT(inout) :: self !< Anderson acceleration object
INTEGER(i4) :: i,j
DEBUG_STACK_PUSH
IF(ASSOCIATED(self%f))THEN
  DO j=1,self%nvec
    CALL self%f(j)%f%delete
    CALL self%f_prev(j)%f%delete
    CALL self%x_prev(j)%f%delete
    DEALLOCATE(self%f(j)%f,self%f_prev(j)%f,self%x_prev(j)%f)
    DO i=1,self%depth
      CALL self%df(i,j)%f%delete
      CALL self%dg(i,j)%f%delete
      DEALLOCATE(self%df(i,j)%f,self%dg(i,j)%f)
    END DO
  END DO
  DEALLOCATE(self%f,self%f_prev,self%x_prev,self%df,self%dg)
END IF
IF(ASSOCIATED(self%beta))DEALLOCATE(self%beta)
IF(ASSOCIATED(self%gram))DEALLOCATE(self%gram)
self%depth=0
self%nvec=0
CALL self%reset
DEBUG_STACK_POP
END SUBROUTINE anderson_delete
END MODULE oft_anderson_mod
