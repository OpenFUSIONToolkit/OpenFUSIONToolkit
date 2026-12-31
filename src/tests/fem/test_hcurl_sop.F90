!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_hcurl_sop.F90
!
!> Regression tests for surface operators for vector H(Curl) finite elements.
!! Tests are performed on a unit cube at different polynomial orders.
!!
!! The current test cases are:
!! - Solve the equation \f$ \nabla \times \nabla \times A = 0 \f$, with
!! \f$ \nabla \times A \times \hat{n} = \hat{x} \times \hat{n} \f$ on the boundary
!! - Outward flux of a vector field through the boundary, which depends on the
!! direction of the boundary mesh normals
!! - Boundary term of the first case computed with a H(Curl) + Grad(H^1) basis
!!
!! @authors Chris Hansen
!! @date April 2013
!! @ingroup testing
!------------------------------------------------------------------------------
! Module procedure, since pointing to an internal procedure requires an executable
! stack with some compilers
!------------------------------------------------------------------------------
MODULE test_hcurl_sop_fields
USE oft_local, ONLY: r8,i4
IMPLICIT NONE
CONTAINS
!---------------------------------------------------------------------------------
!> Vector from the center of the unit cube
!---------------------------------------------------------------------------------
SUBROUTINE center_field(pt,val,n)
REAL(r8), INTENT(in) :: pt(3)
REAL(r8), INTENT(out) :: val(n)
INTEGER(i4), INTENT(in) :: n
val=pt(1:n)-0.5d0
END SUBROUTINE center_field
END MODULE test_hcurl_sop_fields
!------------------------------------------------------------------------------
program test_hcurl_sop
USE oft_base
USE test_hcurl_sop_fields, ONLY: center_field
USE oft_quadrature, ONLY: oft_quad_type
USE oft_mesh_cube, ONLY: mesh_cube_id
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE fem_base, ONLY: oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_blag_operators, ONLY: oft_blag_nproject
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: oft_hcurl_getkop, oft_hcurl_getwop, &
  oft_hcurl_cinterp, oft_hcurl_bcurl
USE oft_hcurl_grad_operators, ONLY: oft_hcurl_grad_cross_sint
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE oft_vector_inits, ONLY: uniform_field, poss_vec_field
USE diagnostic, ONLY: vec_energy, vec_surf_int
IMPLICIT NONE
INTEGER(i4) :: order,ierr,io_unit
REAL(r8) :: fluxes(2)
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_hcurl,ML_oft_bhcurl,ML_oft_lagrange,ML_oft_blagrange
TYPE(oft_ml_fem_type), TARGET :: ML_oft_h1,ML_h1grad
TYPE(oft_ml_fem_comp_type) :: ML_hcurl_grad
NAMELIST/test_hcurl_options/order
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
CALL oft_hcurl_setup(mg_mesh,order,ML_oft_hcurl,ML_oft_bhcurl)
CALL oft_lag_setup(mg_mesh,order,ML_oft_lagrange,ML_blag_obj=ML_oft_blagrange,minlev=-1)
CALL oft_h1_setup(mg_mesh,order+1,ML_oft_h1,minlev=-1)
CALL oft_hcurl_grad_setup(ML_oft_hcurl,ML_oft_h1,ML_hcurl_grad,ML_h1grad,-1)
!---Run tests
oft_env%pm=.FALSE.
CALL test_flux
CALL test_wop
!---Finalize enviroment
CALL oft_finalize
CONTAINS
!---------------------------------------------------------------------------------
!> Compute the outward flux of \f$ r - r_{center} \f$, which is 3 for the unit cube
!!
!! Every boundary face has a positive contribution if its normal points outward,
!! so a single inverted face changes the result.
!---------------------------------------------------------------------------------
SUBROUTINE test_flux
CLASS(oft_vector), POINTER :: u
TYPE(poss_vec_field) :: rfield
rfield%func=>center_field
rfield%mesh=>mg_mesh%mesh
!---Direct integration
fluxes(1)=vec_surf_int(mg_mesh%mesh,rfield,2)
!---Sum of projections (Lagrange basis functions add up to one)
CALL ML_oft_blagrange%set_level(ML_oft_blagrange%nlevels)
CALL ML_oft_blagrange%vec_create(u)
CALL oft_blag_nproject(ML_oft_blagrange%current_level,mg_mesh%mesh,rfield,u)
fluxes(2)=u%sum()
CALL u%delete
DEALLOCATE(u)
END SUBROUTINE test_flux
!---------------------------------------------------------------------------------
!> Integrate the x-component of a vector field
!---------------------------------------------------------------------------------
FUNCTION x_int(field,quad_order) RESULT(val)
CLASS(fem_interp), INTENT(inout) :: field
INTEGER(i4), INTENT(in) :: quad_order
REAL(r8) :: val,vol,goptmp(3,4),bcc(3)
INTEGER(i4) :: i,m
TYPE(oft_quad_type) :: quad
CALL mg_mesh%mesh%quad_rule(quad_order,quad)
val=0.d0
DO i=1,mg_mesh%mesh%nc
  DO m=1,quad%np
    CALL mg_mesh%mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
    CALL field%interp(i,quad%pts(:,m),goptmp,bcc)
    val=val+bcc(1)*vol*quad%wts(m)
  END DO
END DO
val=oft_mpi_sum(val)
CALL quad%delete
END FUNCTION x_int
!---------------------------------------------------------------------------------
!> Solve the equation \f$ \nabla \times \nabla \times B = K \hat{I} \f$, where
!! \f$ K \f$ is the helicity matrix and \f$ \hat{I} \f$ is the identity vector
!! using H(Curl) elements.
!---------------------------------------------------------------------------------
SUBROUTINE test_wop
!---Create solver objects
CLASS(oft_solver), POINTER :: winv
!---Local variables
REAL(r8) :: uu,bx,cross_err
REAL(r8), POINTER, DIMENSION(:) :: vvals,wvals
CLASS(oft_vector), POINTER :: u,v,w
CLASS(oft_matrix), POINTER :: wop => NULL()
TYPE(oft_hcurl_cinterp) :: Bfield
TYPE(uniform_field) :: xfield
!---Set FE level
CALL ML_oft_hcurl%set_level(ML_oft_hcurl%nlevels)
CALL ML_oft_bhcurl%set_level(ML_oft_bhcurl%nlevels)
!---Create solver fields
CALL ML_oft_hcurl%vec_create(u)
CALL ML_oft_hcurl%vec_create(v)
!---Get FE operators
CALL oft_hcurl_getwop(ML_oft_hcurl%current_level,wop,'none')
!---Compute RHS
CALL oft_hcurl_bcurl(ML_oft_hcurl%current_level,ML_oft_bhcurl%current_level,xfield,v)
!---The same boundary term computed for the H(Curl) + Grad(H^1) basis must match, including its sign
CALL ML_hcurl_grad%vec_create(w)
CALL oft_hcurl_grad_cross_sint(ML_hcurl_grad%current_level,xfield,w)
NULLIFY(vvals,wvals)
CALL v%get_local(vvals)
CALL w%get_local(wvals,1)
cross_err=oft_mpi_max(MAXVAL(ABS(wvals-vvals)))/oft_mpi_max(MAXVAL(ABS(vvals)))
CALL w%delete
DEALLOCATE(w,vvals,wvals)
!---Setup matrix solver
CALL create_cg_solver(winv)
winv%A=>wop
winv%its=-3
CALL create_diag_pre(winv%pre)
!---Solve
CALL u%set(0.d0)
CALL winv%apply(u,v)
!---Check results
Bfield%u=>u
CALL Bfield%setup(ML_oft_hcurl%current_level)
uu=vec_energy(mg_mesh%mesh,Bfield,ML_oft_hcurl%current_level%quad%order)
bx=x_int(Bfield,ML_oft_hcurl%current_level%quad%order)
!---Report results
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl.results')
  WRITE(io_unit,*)winv%cits
  WRITE(io_unit,*)uu
  WRITE(io_unit,*)bx
  WRITE(io_unit,*)fluxes
  WRITE(io_unit,*)cross_err
  CLOSE(io_unit)
END IF
!---Destroy vectors
CALL u%delete
CALL v%delete
DEALLOCATE(u,v)
!---Destroy matrix
CALL wop%delete
DEALLOCATE(wop)
!---Destory preconditioner
CALL winv%pre%delete
!---Destory solver
CALL winv%delete
END SUBROUTINE test_wop
end program test_hcurl_sop
