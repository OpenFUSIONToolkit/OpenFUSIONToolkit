!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_hcurl_grad.F90
!
!> Regression tests for vector H(Curl) + Grad(H^1) finite elements. Tests are performed
!! on a unit cube at different polynomial orders.
!!
!! The current test cases are:
!! - Solve the equation \f$ M B = M \hat{I} \f$
!! - L2 projection of an analytic field with vanishing tangential boundary
!!   component using the `'zerob'` mass matrix
!! - Divergence (@ref oft_hcurl_grad_operators::oft_hcurl_grad_dinterp
!!   "oft_hcurl_grad_dinterp") and face jump error (`hcurl_grad_jump_error`) of
!!   the gradient of a quadratic scalar and of the L2 projection of a polynomial
!!   vector field with a nonzero H(Curl) component, as well as a finite difference
!!   check of the H(Curl) basis divergence (`oft_hcurl_deval`). These tests also
!!   support the sphere mesh to test curved (`grid_order=2`) and non-affine cells
!!
!! @authors Chris Hansen
!! @date April 2013
!! @ingroup testing
!------------------------------------------------------------------------------
!------------------------------------------------------------------------------
! Analytic vector field with vanishing tangential component on the boundary of
! the unit cube, used to test projection with the 'zerob' mass matrix
!------------------------------------------------------------------------------
MODULE test_hcurl_grad_helpers
USE oft_base
USE fem_utils, ONLY: fem_interp
IMPLICIT NONE
TYPE, EXTENDS(fem_interp) :: tang_zero_field
CONTAINS
  PROCEDURE :: interp => tang_zero_field_interp
END TYPE tang_zero_field
TYPE, EXTENDS(fem_interp) :: quad_scalar_field
CONTAINS
  PROCEDURE :: interp => quad_scalar_field_interp
END TYPE quad_scalar_field
TYPE, EXTENDS(fem_interp) :: poly_vec_field
  INTEGER(i4) :: degree = 1 !< Polynomial degree of the field (1 or 2)
  LOGICAL :: div = .FALSE. !< Evaluate the divergence instead of the field
CONTAINS
  PROCEDURE :: interp => poly_vec_field_interp
END TYPE poly_vec_field
CONTAINS
SUBROUTINE tang_zero_field_interp(self,cell,f,gop,val)
CLASS(tang_zero_field), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3),s(3)
pt=self%mesh%log2phys(cell,f)
s=SIN(pi*pt)
val(1)=s(2)*s(3)*(1.d0+pt(1))
val(2)=s(1)*s(3)*(1.d0+pt(2)**2)
val(3)=s(1)*s(2)*COS(pt(3))
END SUBROUTINE tang_zero_field_interp
!------------------------------------------------------------------------------
! Quadratic scalar \f$ \phi = x^2 + 2 y^2 + 3 z^2 + x y + y z \f$, with
! \f$ \nabla^2 \phi = 12 \f$, used to test the divergence of Grad(H^1) fields
!------------------------------------------------------------------------------
SUBROUTINE quad_scalar_field_interp(self,cell,f,gop,val)
CLASS(quad_scalar_field), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3)
pt=self%mesh%log2phys(cell,f)
val(1)=pt(1)**2 + 2.d0*pt(2)**2 + 3.d0*pt(3)**2 + pt(1)*pt(2) + pt(2)*pt(3)
END SUBROUTINE quad_scalar_field_interp
!------------------------------------------------------------------------------
! Polynomial vector field with nonzero curl and divergence
!
! \f$ B = (2x + y - z, x + 3y + 2z, x - y + z) \f$, with \f$ \nabla \cdot B = 6 \f$, plus
! \f$ (xy + z^2, yz + x^2, xz + y^2) \f$, which adds \f$ x + y + z \f$ to the divergence,
! if `degree >= 2`
!------------------------------------------------------------------------------
SUBROUTINE poly_vec_field_interp(self,cell,f,gop,val)
CLASS(poly_vec_field), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3)
pt=self%mesh%log2phys(cell,f)
IF(self%div)THEN
  val(1)=6.d0
  IF(self%degree>=2)val(1)=val(1)+SUM(pt)
ELSE
  val(1)=2.d0*pt(1) + pt(2) - pt(3)
  val(2)=pt(1) + 3.d0*pt(2) + 2.d0*pt(3)
  val(3)=pt(1) - pt(2) + pt(3)
  IF(self%degree>=2)THEN
    val(1)=val(1) + pt(1)*pt(2) + pt(3)**2
    val(2)=val(2) + pt(2)*pt(3) + pt(1)**2
    val(3)=val(3) + pt(1)*pt(3) + pt(2)**2
  END IF
END IF
END SUBROUTINE poly_vec_field_interp
END MODULE test_hcurl_grad_helpers
program test_hcurl_grad
USE oft_base
USE oft_mesh_cube, ONLY: mesh_cube_id
USE oft_mesh_sphere, ONLY: mesh_sphere_id
USE oft_quadrature, ONLY: oft_quad_type
USE oft_mesh_type, ONLY: cell_is_curved
! USE oft_io
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
!---
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_matrix_ptr
USE oft_solver_base, ONLY: oft_solver
USE oft_native_solvers, ONLY: oft_native_gmres_solver
USE oft_solver_utils, ONLY: create_native_mlpre, create_cg_solver, create_diag_pre
!---
USE fem_base, ONLY: oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE fem_utils, ONLY: fem_interp, fem_mg_interp_error
!---Grad(H^1) FE space
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp, oft_h1_getmop, oft_h1_project, oft_h1_rinterp
!---H(Curl) FE space
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup, oft_hcurl_fem, oft_hcurl_eval, &
  oft_hcurl_deval
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_getmop, hcurl_grad_setup_interp, hcurl_grad_getmop_pre, hcurl_grad_mloptions, &
  oft_hcurl_grad_rinterp, oft_hcurl_grad_gzerop, oft_hcurl_grad_zerob, oft_hcurl_grad_project, oft_ml_hcurl_grad_vecspace, &
  oft_hcurl_grad_dinterp, hcurl_grad_jump_error
USE test_hcurl_grad_helpers, ONLY: tang_zero_field, quad_scalar_field, poly_vec_field
IMPLICIT NONE
INTEGER(i4) :: order,ierr,io_unit,minlev
INTEGER(i4) :: mg_minlev = -1
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_h1,ML_h1grad
TYPE(oft_ml_fem_type), TARGET :: ML_oft_hcurl
TYPE(oft_ml_fem_comp_type), TARGET :: ML_hcurl_grad
TYPE(oft_hcurl_grad_gzerop), TARGET :: hcurl_grad_gzerop
TYPE(oft_hcurl_grad_zerob), TARGET :: hcurl_grad_zerob
LOGICAL :: mg_test,zerob_test,adjoint_test,div_test
LOGICAL :: interp_test = .FALSE.
NAMELIST/test_hcurl_grad_options/order,mg_test,zerob_test,adjoint_test,div_test,mg_minlev,interp_test
!---Initialize enviroment
CALL oft_init
!---Read in options
mg_test=.FALSE.
zerob_test=.FALSE.
adjoint_test=.FALSE.
div_test=.FALSE.
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_hcurl_grad_options,IOSTAT=ierr)
CLOSE(io_unit)
!---Setup grid
CALL multigrid_construct(mg_mesh)
IF(div_test)THEN
  IF((mg_mesh%mesh%cad_type/=mesh_cube_id).AND.(mg_mesh%mesh%cad_type/=mesh_sphere_id)) &
    CALL oft_abort('Wrong mesh type, test for CUBE or SPHERE only.','main',__FILE__)
ELSE
  IF(mg_mesh%mesh%cad_type/=mesh_cube_id)CALL oft_abort('Wrong mesh type, test for CUBE only.','main',__FILE__)
END IF
!------------------------------------------------------------------------------
! Build FE structures
!------------------------------------------------------------------------------
minlev=2
IF(oft_env%nprocs>1)minlev=mg_mesh%nbase+1
IF(mg_mesh%mesh%type==3)minlev=mg_mesh%mgdim
IF(mg_minlev>0)minlev=mg_minlev
!--- Grad(H^1) subspace
CALL oft_h1_setup(mg_mesh,order+1,ML_oft_h1,minlev=minlev)
IF(mg_test.OR.adjoint_test.OR.interp_test)CALL h1_setup_interp(ML_oft_h1)
!--- H(Curl) subspace
CALL oft_hcurl_setup(mg_mesh,order,ML_oft_hcurl,minlev=minlev)
IF(mg_test.OR.adjoint_test.OR.interp_test)CALL hcurl_setup_interp(ML_oft_hcurl)
!--- Full H(Curl) space
CALL oft_hcurl_grad_setup(ML_oft_hcurl,ML_oft_h1,ML_hcurl_grad,ML_h1grad,minlev=minlev)
hcurl_grad_gzerop%ML_hcurl_grad_rep=>ML_hcurl_grad
hcurl_grad_zerob%ML_hcurl_grad_rep=>ML_hcurl_grad
IF(mg_test.OR.adjoint_test.OR.interp_test)THEN
  CALL hcurl_grad_setup_interp(ML_hcurl_grad,ML_oft_h1,create_full=.TRUE.)
END IF
IF(mg_test)CALL hcurl_grad_mloptions
!---Run tests
oft_env%pm=.FALSE.
IF(interp_test)THEN
  CALL test_interp
ELSE IF(div_test)THEN
  CALL test_div
ELSE IF(adjoint_test)THEN
  CALL test_mg_adjoint
ELSE IF(zerob_test)THEN
  CALL test_mop_zerob
ELSE IF(mg_test)THEN
  CALL test_mopmg
ELSE
  CALL test_mop
END IF
!---Finalize enviroment
CALL oft_finalize
CONTAINS
!---------------------------------------------------------------------------------
!> Solve the equation \f$ \nabla \times \nabla \times B = K \hat{I} \f$, where
!! \f$ K \f$ is the helicity matrix and \f$ \hat{I} \f$ is the identity vector
!! using H(Curl) elements.
!---------------------------------------------------------------------------------
SUBROUTINE test_mop
!---Create solver objects
CLASS(oft_solver), POINTER :: winv => NULL()
!---Local variables
REAL(r8) :: uu
CLASS(oft_vector), POINTER :: u,v
CLASS(oft_matrix), POINTER :: mop => NULL()
!---Set FE level
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels,propogate=.TRUE.)
!---Create solver fields
CALL ML_hcurl_grad%vec_create(u)
CALL ML_hcurl_grad%vec_create(v)
!---Get FE operators
CALL hcurl_grad_getmop(ML_hcurl_grad%current_level,mop,'none')
!---Setup matrix solver
CALL create_cg_solver(winv)
winv%A=>mop
winv%its=-3
winv%rtol=1.d-10
CALL create_diag_pre(winv%pre)
!---Solve
CALL u%set(1.d0)
CALL hcurl_grad_gzerop%apply(u)
CALL mop%apply(u,v)
CALL u%set(0.d0)
CALL winv%apply(u,v)
uu=u%dot(u)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl_grad.results')
  WRITE(io_unit,*)winv%cits
  WRITE(io_unit,*)uu/(u%ng-mg_mesh%mesh%global%np)
  CLOSE(io_unit)
END IF
!---Destroy vectors
CALL u%delete
CALL v%delete
END SUBROUTINE test_mop
!---------------------------------------------------------------------------------
!> Solve the equation \f$ \nabla \times \nabla \times B = K \hat{I} \f$, where
!! \f$ K \f$ is the helicity matrix and \f$ \hat{I} \f$ is the identity vector
!! using H(Curl) elements.
!---------------------------------------------------------------------------------
SUBROUTINE test_mopmg
!---Create solver objects
! TYPE(oft_native_gmres_solver) :: winv
CLASS(oft_solver), POINTER :: winv => NULL()
CLASS(oft_solver), POINTER :: pre
TYPE(oft_matrix_ptr), POINTER :: mats(:) => NULL()
!---Local variables
INTEGER(i4) :: i,nlevels
REAL(r8) :: uu,r,rsq
REAL(r8), POINTER :: bvout(:,:)
REAL(r8), POINTER :: vals(:) => NULL()
CLASS(oft_vector), POINTER :: u,v,x,y
CLASS(oft_matrix), POINTER :: mop => NULL()
TYPE(oft_hcurl_grad_rinterp) :: field
!---Set FE level
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels,propogate=.TRUE.)
!---Create solver fields
CALL ML_hcurl_grad%vec_create(u)
CALL ML_hcurl_grad%vec_create(v)
!---Setup matrix solver
nlevels=ML_hcurl_grad%nlevels-ML_hcurl_grad%minlev
CALL create_cg_solver(winv,force_native=.TRUE.)
winv%its=-3
winv%rtol=1.d-10
CALL hcurl_grad_getmop_pre(ML_hcurl_grad,winv%pre,mats,nlevels=nlevels)
mop=>mats(nlevels)%M
winv%A=>mop
!---Solve
CALL u%set(1.d0)
CALL hcurl_grad_gzerop%apply(u)
CALL mop%apply(u,v)
CALL u%set(0.d0)
CALL winv%apply(u,v)
uu=u%dot(u)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl_grad.results')
  WRITE(io_unit,*)winv%cits
  WRITE(io_unit,*)uu/(u%ng-mg_mesh%mesh%global%np)
  CLOSE(io_unit)
END IF
!---Destroy vectors
CALL u%delete
CALL v%delete
END SUBROUTINE test_mopmg
!---------------------------------------------------------------------------------
! L2 project an analytic field with vanishing tangential boundary component
! using the 'zerob' mass matrix and compute the relative projection error
!---------------------------------------------------------------------------------
SUBROUTINE test_mop_zerob
CLASS(oft_solver), POINTER :: winv => NULL()
INTEGER(i4) :: i,m
REAL(r8) :: res_norm,rhs_norm,err_sq,ref_sq,vol,det,goptmp(3,4),bh(3),bex(3)
LOGICAL :: curved
CLASS(oft_vector), POINTER :: u,v,w,rhs
CLASS(oft_matrix), POINTER :: mop => NULL()
TYPE(tang_zero_field) :: field_ex
TYPE(oft_hcurl_grad_rinterp) :: field_h
CLASS(oft_hcurl_fem), POINTER :: hcurl_rep
!---Set FE level
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels,propogate=.TRUE.)
!---Create solver fields
CALL ML_hcurl_grad%vec_create(u)
CALL ML_hcurl_grad%vec_create(v)
CALL ML_hcurl_grad%vec_create(w)
CALL ML_hcurl_grad%vec_create(rhs)
!---Get FE operators
CALL hcurl_grad_getmop(ML_hcurl_grad%current_level,mop,'zerob')
!---Setup matrix solver
CALL create_cg_solver(winv)
winv%A=>mop
winv%its=-3
winv%rtol=1.d-12
CALL create_diag_pre(winv%pre)
!---Build RHS with boundary and vertex Grad(H^1) entries zeroed
field_ex%mesh=>mg_mesh%mesh
CALL oft_hcurl_grad_project(ML_hcurl_grad%current_level,field_ex,v)
CALL hcurl_grad_zerob%apply(v)
CALL hcurl_grad_gzerop%apply(v)
rhs_norm=v%norm(2)
CALL rhs%add(0.d0,1.d0,v)
!---Solve
CALL u%set(0.d0)
CALL winv%apply(u,v)
!---Check true residual
CALL mop%apply(u,w)
CALL w%add(1.d0,-1.d0,rhs)
res_norm=w%norm(2)/rhs_norm
!---Compute relative L2 projection error
field_h%u=>u
CALL field_h%setup(ML_hcurl_grad%current_level)
SELECT TYPE(this=>ML_oft_hcurl%current_level)
  CLASS IS(oft_hcurl_fem)
    hcurl_rep=>this
  CLASS DEFAULT
    CALL oft_abort('Invalid H(Curl) space','test_mop_zerob',__FILE__)
END SELECT
err_sq=0.d0; ref_sq=0.d0
DO i=1,mg_mesh%mesh%nc
  curved=cell_is_curved(mg_mesh%mesh,i)
  DO m=1,hcurl_rep%quad%np
    IF(curved.OR.m==1)CALL mg_mesh%mesh%jacobian(i,hcurl_rep%quad%pts(:,m),goptmp,vol)
    det=vol*hcurl_rep%quad%wts(m)
    CALL field_h%interp(i,hcurl_rep%quad%pts(:,m),goptmp,bh)
    CALL field_ex%interp(i,hcurl_rep%quad%pts(:,m),goptmp,bex)
    err_sq=err_sq+SUM((bh-bex)**2)*det
    ref_sq=ref_sq+SUM(bex**2)*det
  END DO
END DO
err_sq=oft_mpi_sum(err_sq)
ref_sq=oft_mpi_sum(ref_sq)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl_grad.results')
  WRITE(io_unit,*)winv%cits
  WRITE(io_unit,*)res_norm
  WRITE(io_unit,*)SQRT(err_sq/ref_sq)
  CLOSE(io_unit)
END IF
!---Destroy vectors
CALL field_h%delete
CALL u%delete
CALL v%delete
CALL w%delete
CALL rhs%delete
END SUBROUTINE test_mop_zerob
!---------------------------------------------------------------------------------
! Verify exact adjointness <y_f, P x_c> == <R y_f, x_c> across geometric MG level
!---------------------------------------------------------------------------------
SUBROUTINE test_mg_adjoint
TYPE(oft_ml_hcurl_grad_vecspace) :: ml_vs
CLASS(oft_vector), POINTER :: xc,yc,xf,yf,yf_ref
REAL(r8) :: lhs,rhs,rel_err,yf_err
REAL(r8), POINTER :: vals(:) => NULL()
INTEGER(i4) :: i
ml_vs%ML_FE_rep=>ML_hcurl_grad
!---Create coarse and fine test vectors across the top geometric level
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels-1,propogate=.TRUE.)
CALL ML_hcurl_grad%vec_create(xc)
CALL ML_hcurl_grad%vec_create(yc)
CALL xc%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=SIN(REAL(i,r8)*0.37d0 + 0.1d0)
END DO
CALL xc%restore_local(vals,add=.TRUE.)
DEALLOCATE(vals)
CALL hcurl_grad_gzerop%apply(xc)
!---Fine level vectors
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels,propogate=.TRUE.)
CALL ML_hcurl_grad%vec_create(xf)
CALL ML_hcurl_grad%vec_create(yf)
CALL ML_hcurl_grad%vec_create(yf_ref)
CALL yf%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=COS(REAL(i,r8)*0.53d0 + 0.2d0)
END DO
CALL yf%restore_local(vals,add=.TRUE.)
DEALLOCATE(vals)
CALL yf_ref%copy(yf)
!---Compute <y_f, interp(x_c)>
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels-1,propogate=.TRUE.)
CALL ml_vs%interp(xc,xf)
lhs=yf%dot(xf)
!---Compute <inject(y_f), x_c> and verify y_f is unchanged
CALL ml_vs%inject(yf,yc)
rhs=yc%dot(xc)
rel_err=ABS(lhs-rhs)/MAX(ABS(lhs),ABS(rhs),1.d-30)
CALL yf_ref%add(1.d0,-1.d0,yf)
yf_err=yf_ref%norm(2)/MAX(yf%norm(2),1.d-30)
rel_err=MAX(rel_err,yf_err)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl_grad.results')
  WRITE(io_unit,*)rel_err
  CLOSE(io_unit)
END IF
CALL xc%delete
CALL yc%delete
CALL xf%delete
CALL yf%delete
CALL yf_ref%delete
DEALLOCATE(xc,yc,xf,yf,yf_ref)
END SUBROUTINE test_mg_adjoint
!---------------------------------------------------------------------------------
!> Interpolate coarse fields to the finest geometric level and verify the fine
!! fields match the coarse fields throughout each cell
!!
!! Checks both the Grad(H^1) scalar potential and the full H(Curl) + Grad(H^1)
!! vector field (including the gradient subspace correction)
!---------------------------------------------------------------------------------
SUBROUTINE test_interp
TYPE(oft_ml_hcurl_grad_vecspace) :: ml_vs
INTEGER(i4) :: i,j,lev
REAL(r8) :: err,verr
REAL(r8), POINTER :: vals(:) => NULL()
CLASS(oft_vector), POINTER :: uc,uf
TYPE(oft_h1_rinterp) :: fine_scalar,cors_scalar
TYPE(oft_hcurl_grad_rinterp) :: fine_field,cors_field
lev=mg_mesh%mgdim
!---Grad(H^1) potential
CALL ML_h1grad%set_level(lev-1)
CALL ML_h1grad%vec_create(uc)
CALL uc%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=SIN(REAL(ML_h1grad%current_level%global%le(i),8)*0.37d0+0.1d0)
END DO
CALL uc%restore_local(vals)
DEALLOCATE(vals)
CALL ML_h1grad%set_level(lev)
CALL ML_h1grad%vec_create(uf)
CALL ML_h1grad%interp_matrices(lev)%m%apply(uc,uf)
cors_scalar%u=>uc
CALL cors_scalar%setup(ML_h1grad%levels(lev-1)%fe)
fine_scalar%u=>uf
CALL fine_scalar%setup(ML_h1grad%levels(lev)%fe)
err=fem_mg_interp_error(fine_scalar,cors_scalar,mg_mesh%meshes(lev),mg_mesh%meshes(lev-1),1)
CALL cors_scalar%delete
CALL fine_scalar%delete
CALL uc%delete
CALL uf%delete
DEALLOCATE(uc,uf)
!---Full H(Curl) + Grad(H^1) field
ml_vs%ML_FE_rep=>ML_hcurl_grad
CALL ML_hcurl_grad%set_level(lev-1,propogate=.TRUE.)
CALL ML_hcurl_grad%vec_create(uc)
DO j=1,2
  CALL uc%get_local(vals,j)
  DO i=1,SIZE(vals)
    vals(i)=SIN(REAL(ML_hcurl_grad%ml_fields(j)%ml%current_level%global%le(i),8)*0.37d0+0.1d0*j)
  END DO
  CALL uc%restore_local(vals,j)
  DEALLOCATE(vals)
END DO
CALL ML_hcurl_grad%set_level(lev,propogate=.TRUE.)
CALL ML_hcurl_grad%vec_create(uf)
CALL ML_hcurl_grad%set_level(lev-1,propogate=.TRUE.)
CALL ml_vs%interp(uc,uf)
cors_field%u=>uc
CALL cors_field%setup(ML_oft_hcurl%levels(lev-1)%fe,ML_h1grad%levels(lev-1)%fe)
fine_field%u=>uf
CALL fine_field%setup(ML_oft_hcurl%levels(lev)%fe,ML_h1grad%levels(lev)%fe)
verr=fem_mg_interp_error(fine_field,cors_field,mg_mesh%meshes(lev),mg_mesh%meshes(lev-1),3)
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl_grad.results')
  WRITE(io_unit,*)err
  WRITE(io_unit,*)verr
  CLOSE(io_unit)
END IF
CALL cors_field%delete
CALL fine_field%delete
CALL uc%delete
CALL uf%delete
DEALLOCATE(uc,uf)
END SUBROUTINE test_interp
!---------------------------------------------------------------------------------
! Test the divergence and face jump errors of H(Curl) + Grad(H^1) fields
!
! 1. B = Grad(phi_h), where phi_h is the L2 projection of a quadratic scalar onto the
!    Grad(H^1) space. The divergence is compared with the exact Laplacian of the scalar,
!    which is exactly reproduced on affine cells, and converges with refinement on curved
!    and non-affine cells only if the grid curvature correction is applied
! 2. The L2 projection of a polynomial vector field of degree min(order,2) onto the full
!    space, which has a nonzero H(Curl) component. The divergence is compared with the
!    exact divergence of the field, which is exactly reproduced on affine cells
! 3. A finite difference check of the divergence of each H(Curl) basis function
!---------------------------------------------------------------------------------
SUBROUTINE test_div
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_vector), POINTER :: u,phi,rhs
CLASS(oft_matrix), POINTER :: mop => NULL()
TYPE(quad_scalar_field) :: phi_ex
TYPE(poly_vec_field) :: bvec_ex,divb_ex
REAL(r8), POINTER :: vals(:) => NULL()
REAL(r8) :: div_err(2),jump_err(2),fd_err
INTEGER(i4) :: cits(2)
!---Set FE level
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels,propogate=.TRUE.)
!---L2 project scalar onto Grad(H^1) space
CALL ML_h1grad%vec_create(phi)
CALL ML_h1grad%vec_create(rhs)
CALL oft_h1_getmop(ML_h1grad%current_level,mop,'none')
CALL create_cg_solver(minv)
minv%A=>mop
minv%its=-3
minv%rtol=1.d-12
CALL create_diag_pre(minv%pre)
phi_ex%mesh=>mg_mesh%mesh
CALL oft_h1_project(ML_h1grad%current_level,phi_ex,rhs)
CALL phi%set(0.d0)
CALL minv%apply(phi,rhs)
cits(1)=minv%cits
!---Set B = Grad(phi_h) (H(Curl) component is zero)
CALL ML_hcurl_grad%vec_create(u)
CALL u%set(0.d0)
CALL phi%get_local(vals)
CALL u%restore_local(vals,2)
DEALLOCATE(vals)
div_err(1)=rel_div_error(u)
jump_err(1)=hcurl_grad_jump_error(ML_hcurl_grad%current_level,u,2*order+2)
!---Cleanup scalar solve
CALL phi%delete
CALL rhs%delete
CALL mop%delete
DEALLOCATE(phi,rhs,mop)
CALL minv%pre%delete
DEALLOCATE(minv%pre)
CALL minv%delete
DEALLOCATE(minv)
!---L2 project polynomial vector field onto the full space
bvec_ex%mesh=>mg_mesh%mesh
bvec_ex%degree=MIN(order,2)
divb_ex=bvec_ex
divb_ex%div=.TRUE.
CALL ML_hcurl_grad%vec_create(rhs)
CALL hcurl_grad_getmop(ML_hcurl_grad%current_level,mop,'none')
CALL create_cg_solver(minv)
minv%A=>mop
minv%its=-3
minv%rtol=1.d-12
CALL create_diag_pre(minv%pre)
CALL oft_hcurl_grad_project(ML_hcurl_grad%current_level,bvec_ex,rhs)
CALL hcurl_grad_gzerop%apply(rhs)
CALL u%set(0.d0)
CALL minv%apply(u,rhs)
cits(2)=minv%cits
div_err(2)=rel_div_error(u,divb_ex)
jump_err(2)=hcurl_grad_jump_error(ML_hcurl_grad%current_level,u,2*order+2)
!---Finite difference check of H(Curl) basis divergence
fd_err=hcurl_div_fd_error()
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='hcurl_grad.results')
  WRITE(io_unit,*)cits(1)
  WRITE(io_unit,*)div_err(1)
  WRITE(io_unit,*)jump_err(1)
  WRITE(io_unit,*)cits(2)
  WRITE(io_unit,*)div_err(2)
  WRITE(io_unit,*)jump_err(2)
  WRITE(io_unit,*)fd_err
  CLOSE(io_unit)
END IF
!---Cleanup
CALL u%delete
CALL rhs%delete
CALL mop%delete
DEALLOCATE(u,rhs,mop)
CALL minv%pre%delete
DEALLOCATE(minv%pre)
CALL minv%delete
DEALLOCATE(minv)
END SUBROUTINE test_div
!---------------------------------------------------------------------------------
! Compute the relative L2 error in the divergence of a H(Curl) + Grad(H^1) field,
! relative to an exact divergence (`div_ex`) or the constant Laplacian of the quadratic
! scalar used in @ref test_div if `div_ex` is not present
!---------------------------------------------------------------------------------
FUNCTION rel_div_error(u,div_ex) RESULT(error)
CLASS(oft_vector), TARGET, INTENT(inout) :: u
CLASS(fem_interp), OPTIONAL, INTENT(inout) :: div_ex
REAL(r8) :: error
TYPE(oft_hcurl_grad_dinterp) :: divfield
TYPE(oft_quad_type) :: quad
REAL(r8) :: err_sq,ref_sq,vol,det,goptmp(3,4),divb(1),divb_ex(1)
REAL(r8), PARAMETER :: lap_ex = 12.d0
INTEGER(i4) :: i,m
divfield%u=>u
CALL divfield%setup(ML_hcurl_grad%current_level)
CALL mg_mesh%mesh%quad_rule(2*order+2,quad)
err_sq=0.d0; ref_sq=0.d0
divb_ex=lap_ex
DO i=1,mg_mesh%mesh%nc
  DO m=1,quad%np
    CALL mg_mesh%mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
    det=vol*quad%wts(m)
    CALL divfield%interp(i,quad%pts(:,m),goptmp,divb)
    IF(PRESENT(div_ex))CALL div_ex%interp(i,quad%pts(:,m),goptmp,divb_ex)
    err_sq=err_sq+((divb(1)-divb_ex(1))**2)*det
    ref_sq=ref_sq+(divb_ex(1)**2)*det
  END DO
END DO
err_sq=oft_mpi_sum(err_sq)
ref_sq=oft_mpi_sum(ref_sq)
error=SQRT(err_sq/ref_sq)
CALL quad%delete
CALL divfield%delete
END FUNCTION rel_div_error
!---------------------------------------------------------------------------------
! Compare the divergence of each H(Curl) basis function (without the grid curvature
! term) with a fourth-order finite difference approximation using fixed logical
! gradients, \f$ \sum_k \partial \mathbf{v} / \partial u_k \cdot \nabla u_k \f$, and
! return the maximum error relative to the largest divergence or squared logical gradient
! (as the lowest order functions are divergence-free)
!---------------------------------------------------------------------------------
FUNCTION hcurl_div_fd_error() RESULT(error)
REAL(r8) :: error
CLASS(oft_hcurl_fem), POINTER :: hcurl_rep
INTEGER(i4) :: i,j,k,l,m,nlog
REAL(r8) :: f(4),fp(4),goptmp(3,4),vol,divv,divfd,vtmp(3),max_div
REAL(r8), PARAMETER :: h = 1.d-3
REAL(r8), PARAMETER :: fd_pts(4) = (/2.d0,1.d0,-1.d0,-2.d0/)
REAL(r8), PARAMETER :: fd_wts(4) = (/-1.d0,8.d0,-8.d0,1.d0/)/(12.d0*h)
SELECT TYPE(this=>ML_oft_hcurl%current_level)
  CLASS IS(oft_hcurl_fem)
    hcurl_rep=>this
  CLASS DEFAULT
    CALL oft_abort('Invalid H(Curl) space','hcurl_div_fd_error',__FILE__)
END SELECT
nlog=4
IF(mg_mesh%mesh%type==3)nlog=3
error=0.d0; max_div=0.d0
DO i=1,MIN(mg_mesh%mesh%nc,20)
  DO m=1,hcurl_rep%quad%np,MAX(1,hcurl_rep%quad%np/3)
    f=0.d0
    f(1:nlog)=hcurl_rep%quad%pts(1:nlog,m)
    CALL mg_mesh%mesh%jacobian(i,f,goptmp,vol)
    max_div=MAX(max_div,MAXVAL(SUM(goptmp(:,1:nlog)**2,DIM=1)))
    DO j=1,hcurl_rep%nce
      CALL oft_hcurl_deval(hcurl_rep,i,j,f,goptmp,divv)
      divfd=0.d0
      DO k=1,nlog
        DO l=1,4
          fp=f
          fp(k)=f(k)+fd_pts(l)*h
          CALL oft_hcurl_eval(hcurl_rep,i,j,fp,vtmp,goptmp)
          divfd=divfd+fd_wts(l)*DOT_PRODUCT(vtmp,goptmp(:,k))
        END DO
      END DO
      error=MAX(error,ABS(divv-divfd))
      max_div=MAX(max_div,ABS(divv))
    END DO
  END DO
END DO
error=oft_mpi_max(error)
max_div=oft_mpi_max(max_div)
error=error/max_div
END FUNCTION hcurl_div_fd_error
end program test_hcurl_grad
