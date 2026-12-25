!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_arpack.F90
!
!> Regression tests for ARPACK interface. Tests are performed
!! on a unit cube at different polynomial orders.
!!
!! The current test cases are:
!! - Compute eigenvalues of Lagrange Poisson system
!!
!! @authors Chris Hansen
!! @date August 2017
!! @ingroup testing
!--------------------------------------------------------------------------------
PROGRAM test_arpack
#if defined( HAVE_ARPACK )
USE oft_base
!--Grid
USE oft_mesh_cube, ONLY: mesh_cube_id
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---Linear Algebra
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_deriv_matrices, ONLY: create_diagmatrix, oft_sum_matrix
USE oft_solver_utils, ONLY: create_native_pre
USE oft_arpack, ONLY: oft_irlm_eigsolver, oft_iram_eigsolver, arpack_solve_status, arpack_extract_error
!---Lagrange FE space
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_lop_eigs, oft_lag_getlop, oft_lag_zerob
IMPLICIT NONE
INTEGER(i4) :: iounit,ierr
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_lagrange
TYPE(oft_lag_zerob), TARGET :: lag_zerob
INTEGER(i4) :: order=1
INTEGER(i4) :: minlev=1
NAMELIST/test_arpack_options/order,minlev
!------------------------------------------------------------------------------
! Initialize enviroment
!------------------------------------------------------------------------------
CALL oft_init
!---Read in options
OPEN(NEWUNIT=iounit,FILE=oft_env%ifile)
READ(iounit,test_arpack_options,IOSTAT=ierr)
CLOSE(iounit)
!---Setup grid
CALL multigrid_construct(mg_mesh)
IF(mg_mesh%mesh%cad_type/=mesh_cube_id)CALL oft_abort('Wrong mesh type, test for CUBE only.','main',__FILE__)
!------------------------------------------------------------------------------
! Run tests
!------------------------------------------------------------------------------
oft_env%pm=.FALSE.
CALL oft_lag_setup(mg_mesh,order,ML_oft_lagrange,minlev=minlev)
lag_zerob%ML_lag_rep=>ML_oft_lagrange
CALL test_lop_eig()
CALL test_partial_convergence()
CALL test_solve_status()
!---Finalize enviroment
CALL oft_finalize
CONTAINS
!------------------------------------------------------------------------------
!> Compute eigenvalues and smoothing coefficients for the operator LAG::LOP
!------------------------------------------------------------------------------
SUBROUTINE test_lop_eig()
INTEGER(i4) :: i
REAL(r8) :: lam1,lam2
CLASS(oft_vector), POINTER :: u => NULL()
CLASS(oft_matrix), POINTER :: md => NULL()
CLASS(oft_matrix), POINTER :: lop => NULL()
TYPE(oft_irlm_eigsolver) :: arsolver1
TYPE(oft_iram_eigsolver) :: arsolver2
!------------------------------------------------------------------------------
! Compute optimal smoother coefficients
!------------------------------------------------------------------------------
IF(oft_env%head_proc)OPEN(NEWUNIT=iounit,FILE='arpack.results')
DO i=ML_oft_lagrange%nlevels-order+1,ML_oft_lagrange%nlevels
  CALL ML_oft_lagrange%set_level(i)
  !---Create fields
  CALL ML_oft_lagrange%vec_create(u)
  !---Create matrices
  CALL oft_lag_getlop(ML_oft_lagrange%current_level,lop,'zerob')
  CALL create_diagmatrix(md,lop%D)
  !---Test Lanzcos solver
  arsolver1%A=>lop
  arsolver1%M=>md
  arsolver1%tol=1.E-5_r8
  arsolver1%bc=>lag_zerob
  arsolver1%mode=2
  CALL create_native_pre(arsolver1%Minv, "jacobi")
  arsolver1%Minv%A=>lop
  CALL arsolver1%max(u,lam1)
  !---Test Arnoldi solver
  arsolver2%A=>lop
  arsolver2%M=>md
  arsolver2%tol=1.E-5_r8
  arsolver2%bc=>lag_zerob
  arsolver2%mode=2
  arsolver2%Minv=>arsolver1%Minv
  CALL arsolver2%max(u,lam2)
  IF(oft_env%head_proc)WRITE(iounit,*)lam1,lam2
  !---Delete field and matrices
  CALL u%delete
  CALL md%delete
  CALL lop%delete
  DEALLOCATE(u,md,lop)
END DO
!---Output
IF(oft_env%head_proc)CLOSE(iounit)
END SUBROUTINE test_lop_eig
!------------------------------------------------------------------------------
! Request more eigenpairs than can converge with both solvers, for cases where some (loose tolerance) and
! none (tight tolerance and one iteration) converge. Each case is run for the operator and its negative, where
! all eigenvalues are below the zeros used to fill the unconverged slots
!------------------------------------------------------------------------------
SUBROUTINE test_partial_convergence()
INTEGER(i4) :: i,j
INTEGER(i4), PARAMETER :: its(2)=[4,1]
REAL(r8), PARAMETER :: tols(2)=[1.E-4_r8,1.E-14_r8]
REAL(r8) :: lam
CLASS(oft_vector), POINTER :: u => NULL()
CLASS(oft_matrix), POINTER :: md => NULL()
CLASS(oft_matrix), POINTER :: lop => NULL()
TYPE(oft_sum_matrix), TARGET :: op
TYPE(oft_irlm_eigsolver) :: arsolver1
TYPE(oft_iram_eigsolver) :: arsolver2
CALL ML_oft_lagrange%set_level(ML_oft_lagrange%nlevels)
CALL ML_oft_lagrange%vec_create(u)
CALL oft_lag_getlop(ML_oft_lagrange%current_level,lop,'zerob')
CALL create_diagmatrix(md,lop%D)
op%nr=lop%nr; op%nrg=lop%nrg
op%nc=lop%nc; op%ncg=lop%ncg
op%J=>lop
op%K=>lop
op%alam=0.d0
CALL create_native_pre(arsolver1%Minv, "jacobi")
arsolver1%Minv%A=>lop
arsolver1%A=>op
arsolver1%M=>md
arsolver1%nev=6
arsolver1%bc=>lag_zerob
arsolver1%mode=2
arsolver2%Minv=>arsolver1%Minv
arsolver2%A=>op
arsolver2%M=>md
arsolver2%nev=6
arsolver2%bc=>lag_zerob
arsolver2%mode=2
IF(oft_env%head_proc)OPEN(NEWUNIT=iounit,FILE='arpack_partial.results')
DO i=1,2
  DO j=1,2
    op%beta=REAL(3-2*j,r8)
    !---Lanczos solver
    arsolver1%tol=tols(i)
    arsolver1%its=its(i)
    CALL u%set(0.d0)
    CALL arsolver1%apply(u,lam)
    CALL write_result(op,md,u,lam,arsolver1%nconv,arsolver1%nev,arsolver1%info,arsolver1%eig_val,arsolver1%eig_vec)
    !---Arnoldi solver
    arsolver2%tol=tols(i)
    arsolver2%its=its(i)
    CALL u%set(0.d0)
    CALL arsolver2%apply(u,lam)
    CALL write_result(op,md,u,lam,arsolver2%nconv,arsolver2%nev,arsolver2%info,arsolver2%eig_val,arsolver2%eig_vec)
  END DO
END DO
IF(oft_env%head_proc)CLOSE(iounit)
CALL arsolver1%delete
CALL arsolver2%delete
CALL u%delete
CALL md%delete
CALL lop%delete
DEALLOCATE(u,md,lop)
END SUBROUTINE test_partial_convergence
!------------------------------------------------------------------------------
! Write the status, the largest value in the unconverged slots, and the returned eigenvalue with the norm of its
! eigenvector and relative residual |A*u - lam*M*u|/|A*u|
!------------------------------------------------------------------------------
SUBROUTINE write_result(op,md,u,lam,nconv,nev,info,eig_val,eig_vec)
CLASS(oft_matrix), INTENT(inout) :: op,md
CLASS(oft_vector), INTENT(inout) :: u
REAL(r8), INTENT(in) :: lam
INTEGER(i4), INTENT(in) :: nconv,nev,info
REAL(r8), INTENT(in) :: eig_val(:,:),eig_vec(:,:)
REAL(r8) :: fill,unorm,anorm,resid
CLASS(oft_vector), POINTER :: au,mu
fill=0.d0
IF(nconv<nev)fill=MAX(MAXVAL(ABS(eig_val(:,nconv+1:))),MAXVAL(ABS(eig_vec(:,nconv+1:))))
fill=oft_mpi_max(fill)
CALL u%new(au)
CALL u%new(mu)
CALL op%apply(u,au)
CALL md%apply(u,mu)
CALL lag_zerob%apply(au)
CALL lag_zerob%apply(mu)
unorm=SQRT(u%dot(u))
anorm=SQRT(au%dot(au))
CALL au%add(1.d0,-lam,mu)
resid=0.d0
IF(anorm>0.d0)resid=SQRT(au%dot(au))/anorm
IF(oft_env%head_proc)WRITE(iounit,'(3I8,4ES24.15)')nconv,nev,info,fill,lam,unorm,resid
CALL au%delete
CALL mu%delete
DEALLOCATE(au,mu)
END SUBROUTINE write_result
!------------------------------------------------------------------------------
! Combine iteration and extraction return codes, including the positive extraction error from dneupd (Schur
! reordering) that a real solve does not reliably produce
!------------------------------------------------------------------------------
SUBROUTINE test_solve_status()
INTEGER(i4) :: i,info,nconv
! Iteration code, extraction code, converged count, requested count, expected status, expected valid count
INTEGER(i4), PARAMETER :: cases(6,8)=RESHAPE([ &
  0,0,4,4,0,4, & ! Converged
  0,0,5,4,0,4, & ! Extra converged value (split complex pair)
  1,0,2,4,1,2, & ! Partial convergence at the iteration limit
  1,0,0,4,1,0, & ! Nothing converged
  0,1,4,4,arpack_extract_error,0, & ! Positive extraction error after full convergence
  1,1,2,4,arpack_extract_error,0, & ! Positive extraction error after partial convergence
  0,-15,4,4,arpack_extract_error,0, & ! Negative extraction error
  -9,0,0,4,-9,0],[6,8]) ! Iteration error
LOGICAL :: passed
passed=(arpack_extract_error<0)
DO i=1,8
  CALL arpack_solve_status(cases(1,i),cases(2,i),cases(3,i),cases(4,i),info,nconv)
  IF((info/=cases(5,i)).OR.(nconv/=cases(6,i)))THEN
    passed=.FALSE.
    IF(oft_env%head_proc)WRITE(*,*)'Incorrect solver status for case ',i,info,nconv
  END IF
END DO
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=iounit,FILE='arpack_status.results')
  WRITE(iounit,*)passed
  CLOSE(iounit)
END IF
END SUBROUTINE test_solve_status
#else
WRITE(*,*)'SKIP TEST'
STOP
#endif
END PROGRAM test_arpack
