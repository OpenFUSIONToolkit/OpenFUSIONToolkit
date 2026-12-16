!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_hcurl.F90
!
!> Regression tests for vector H(Curl) finite elements. Tests are performed
!! on a unit cube at different polynomial orders.
!!
!! The current test cases are:
!! - Solve the equation \f$ \nabla \times \nabla \times B = K \hat{I} \f$
!!
!! @authors Chris Hansen
!! @date April 2013
!! @ingroup testing
!------------------------------------------------------------------------------
program test_hcurl
USE oft_base
USE oft_mesh_cube, ONLY: mesh_cube_id
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE fem_base, ONLY: oft_ml_fem_type
USE fem_utils, ONLY: fem_mg_interp_error
USE oft_hcurl_basis, ONLY: oft_hcurl_setup
USE oft_hcurl_operators, ONLY: oft_hcurl_getkop, oft_hcurl_getwop, oft_hcurl_zerob, &
  hcurl_setup_interp, hcurl_mloptions, hcurl_getwop_pre, oft_hcurl_rinterp
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_matrix_ptr
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
IMPLICIT NONE
INTEGER(i4) :: minlev
INTEGER(i4) :: mg_minlev = -1
INTEGER(i4) :: order,ierr,io_unit
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_hcurl
TYPE(oft_hcurl_zerob), TARGET :: hcurl_zerob
LOGICAL :: mg_test
LOGICAL :: interp_test = .FALSE.
NAMELIST/test_hcurl_options/order,mg_test,mg_minlev,interp_test
!---Initialize enviroment
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_hcurl_options,IOSTAT=ierr)
CLOSE(io_unit)
!---Setup grid
CALL multigrid_construct(mg_mesh)
IF(mg_mesh%mesh%cad_type/=mesh_cube_id)CALL oft_abort('Wrong mesh type, test for CUBE only.','main',__FILE__)
!---
minlev=2
IF(oft_env%nprocs>1)minlev=mg_mesh%nbase+1
IF(mg_mesh%mesh%type==3)minlev=mg_mesh%mgmax
IF(mg_minlev>0)minlev=mg_minlev
CALL oft_hcurl_setup(mg_mesh,order,ML_oft_hcurl,minlev=minlev)
hcurl_zerob%ML_hcurl_rep=>ML_oft_hcurl
IF(mg_test.OR.interp_test)THEN
  CALL hcurl_setup_interp(ML_oft_hcurl)
  IF(mg_test)CALL hcurl_mloptions(ML_oft_hcurl)
END IF
!---Run tests
oft_env%pm=.FALSE.
IF(interp_test)THEN
  CALL test_interp
ELSE IF(mg_test)THEN
  CALL test_wopmg
ELSE
  CALL test_wop
END IF
!---Finalize enviroment
CALL oft_finalize
CONTAINS
!---------------------------------------------------------------------------------
!> Solve the equation \f$ \nabla \times \nabla \times B = K \hat{I} \f$, where
!! \f$ K \f$ is the helicity matrix and \f$ \hat{I} \f$ is the identity vector
!! using H(Curl) elements.
!---------------------------------------------------------------------------------
SUBROUTINE test_wop
!---Create solver objects
CLASS(oft_solver), POINTER :: winv => NULL()
!---Local variables
REAL(r8) :: uu
CLASS(oft_vector), POINTER :: u,v
CLASS(oft_matrix), POINTER :: wop => NULL()
CLASS(oft_matrix), POINTER :: kop => NULL()
!---Set FE level
CALL ML_oft_hcurl%set_level(ML_oft_hcurl%nlevels)
!---Create solver fields
CALL ML_oft_hcurl%vec_create(u)
CALL ML_oft_hcurl%vec_create(v)
!---Get FE operators
CALL oft_hcurl_getwop(ML_oft_hcurl%current_level,wop,'zerob')
CALL oft_hcurl_getkop(ML_oft_hcurl%current_level,kop,'none')
!---Setup matrix solver
CALL create_cg_solver(winv)
winv%A=>wop
winv%its=-3
CALL create_diag_pre(winv%pre)
!---Solve
CALL u%set(1.d0)
CALL kop%apply(u,v)
CALL hcurl_zerob%apply(v)
CALL u%set(0.d0)
CALL winv%apply(u,v)
CALL kop%apply(u,v)
uu=u%dot(v)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl.results')
  WRITE(io_unit,*)winv%cits
  WRITE(io_unit,*)uu
  CLOSE(io_unit)
END IF
!---Destroy vectors
CALL u%delete
CALL v%delete
DEALLOCATE(u,v)
!---Destroy matrices
CALL kop%delete
CALL wop%delete
DEALLOCATE(kop,wop)
!---Destory preconditioner
CALL winv%pre%delete
!---Destory solver
CALL winv%delete
END SUBROUTINE test_wop
!---------------------------------------------------------------------------------
!> Same as \ref test_hcurl::test_wop "test_wop" but use MG preconditioning.
!---------------------------------------------------------------------------------
SUBROUTINE test_wopmg
!---Solver object
CLASS(oft_solver), POINTER :: winv => NULL()
!---Local variables
REAL(r8) :: uu
INTEGER(i4) :: i,nlevels
CLASS(oft_vector), POINTER :: u,v
CLASS(oft_matrix), POINTER :: wop => NULL()
CLASS(oft_matrix), POINTER :: kop => NULL()
TYPE(oft_matrix_ptr), POINTER :: ml_wop(:) => NULL()
!------------------------------------------------------------------------------
! Create ML Matrices
!------------------------------------------------------------------------------
nlevels=ML_oft_hcurl%nlevels-minlev+1
CALL ML_oft_hcurl%set_level(ML_oft_hcurl%nlevels)
!---Create solver fields
CALL ML_oft_hcurl%vec_create(u)
CALL ML_oft_hcurl%vec_create(v)
!---Get FE operators
CALL oft_hcurl_getkop(ML_oft_hcurl%current_level,kop,'none')
!------------------------------------------------------------------------------
! Setup matrix solver
!------------------------------------------------------------------------------
CALL create_cg_solver(winv,force_native=.TRUE.)
winv%its=-3
!---Setup MG preconditioner
CALL hcurl_getwop_pre(ML_oft_hcurl,winv%pre,ml_wop,nlevels=nlevels)
wop=>ml_wop(nlevels)%M
winv%A=>wop
!------------------------------------------------------------------------------
! Solve system
!------------------------------------------------------------------------------
CALL u%set(1.d0)
CALL kop%apply(u,v)
CALL hcurl_zerob%apply(v)
CALL u%set(0.d0)
CALL winv%apply(u,v)
CALL kop%apply(u,v)
uu=u%dot(v)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl.results')
  WRITE(io_unit,*)winv%cits
  WRITE(io_unit,*)uu
  CLOSE(io_unit)
END IF
!---Destroy vectors
CALL u%delete
CALL v%delete
DEALLOCATE(u,v)
!---Destroy matrices
CALL wop%delete
CALL kop%delete
DEALLOCATE(wop,kop)
!---Destory preconditioner
CALL winv%pre%delete
DEALLOCATE(winv%pre)
!---Destory solver
CALL winv%delete
END SUBROUTINE test_wopmg
!---------------------------------------------------------------------------------
!> Interpolate a coarse field to the finest geometric level and verify the fine
!! field matches the coarse field throughout each cell
!---------------------------------------------------------------------------------
SUBROUTINE test_interp
INTEGER(i4) :: i,lev
REAL(r8) :: err
REAL(r8), POINTER :: vals(:) => NULL()
CLASS(oft_vector), POINTER :: uc,uf
TYPE(oft_hcurl_rinterp) :: fine_field,cors_field
lev=mg_mesh%mgdim
!---Coarse field with values set from global DOF indices
CALL ML_oft_hcurl%set_level(lev-1)
CALL ML_oft_hcurl%vec_create(uc)
CALL uc%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=SIN(REAL(ML_oft_hcurl%current_level%global%le(i),8)*0.37d0+0.1d0)
END DO
CALL uc%restore_local(vals)
DEALLOCATE(vals)
!---Interpolate to fine level
CALL ML_oft_hcurl%set_level(lev)
CALL ML_oft_hcurl%vec_create(uf)
CALL ML_oft_hcurl%interp_matrices(lev)%m%apply(uc,uf)
!---Compare fields
cors_field%u=>uc
CALL cors_field%setup(ML_oft_hcurl%levels(lev-1)%fe)
fine_field%u=>uf
CALL fine_field%setup(ML_oft_hcurl%levels(lev)%fe)
err=fem_mg_interp_error(fine_field,cors_field,mg_mesh%meshes(lev),mg_mesh%meshes(lev-1),3)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl.results')
  WRITE(io_unit,*)err
  CLOSE(io_unit)
END IF
CALL cors_field%delete
CALL fine_field%delete
CALL uc%delete
CALL uf%delete
DEALLOCATE(uc,uf)
END SUBROUTINE test_interp
end program test_hcurl
