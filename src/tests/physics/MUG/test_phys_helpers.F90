!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_alfven.F90
!
!> Module for initializing a traveling alfven wave
!------------------------------------------------------------------------------
MODULE test_phys_helpers
USE oft_base
USE oft_mesh_type, ONLY: oft_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE fem_base, ONLY: oft_afem_type, oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_operators, ONLY: oft_lag_vproject, oft_lag_vgetmop, oft_lag_project, oft_lag_getmop
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_getmop, oft_hcurl_grad_project
USE diagnostic, ONLY: vec_energy
USE mhd_utils, ONLY: mu0
IMPLICIT NONE
!------------------------------------------------------------------------------
!> Interpolation class for sound wave initialization
!------------------------------------------------------------------------------
type, extends(fem_interp) :: sound_eig
  character(LEN=1) :: field = 'n' !< Field component to initialize
  logical :: diff = .FALSE. !< Compute deviation from equilibrium
  real(r8) :: k_dir(3) = (/0.d0,0.d0,1.d0/) !< Direction of wave propogation
  real(r8) :: r0(3) = (/0.d0,0.d0,0.d0/)  !< Zero-phase position
  real(r8) :: lam = 2.d0 !< Wavelength
  real(r8) :: delta = 1.d-3 !< Relative size of perturbation (<<1)
contains
  !> Reconstruct sound wave fields
  procedure :: interp => sound_eig_interp
end type sound_eig
!------------------------------------------------------------------------------
!> Interpolation class for alfven wave initialization
!------------------------------------------------------------------------------
type, extends(fem_interp) :: alfven_eig
  real(r8) :: v_dir(3) = (/1.d0,0.d0,0.d0/) !< Direction of velocity perturbation
  real(r8) :: k_dir(3) = (/0.d0,0.d0,1.d0/) !< Direction of wave propogation
  real(r8) :: r0(3) = (/0.d0,0.d0,0.d0/)  !< Zero-phase position
  real(r8) :: lam = 2.d0 !< Wavelength
contains
  !> Reconstruct alfven wave fields
  procedure :: interp => alfven_eig_interp
end type alfven_eig
CONTAINS
!------------------------------------------------------------------------------
!> Interpolate the desired component of a traveling sound wave
!------------------------------------------------------------------------------
subroutine sound_eig_interp(self,cell,f,gop,val)
class(sound_eig), intent(inout) :: self
integer(i4), intent(in) :: cell
real(r8), intent(in) :: f(:)
real(r8), intent(in) :: gop(3,4)
real(r8), intent(out) :: val(:)
real(r8) :: pt(3),i,ar,az,s,c
!---
pt=self%mesh%log2phys(cell,f)
IF(self%field=='n')THEN
  val=(1.d0+self%delta*SIN(DOT_PRODUCT(pt-self%r0,self%k_dir)*2.d0*pi/self%lam))**(3.d0/5.d0)
  IF(self%diff)val=val-1.d0
ELSE IF(self%field=='t')THEN
  val=(1.d0+self%delta*SIN(DOT_PRODUCT(pt-self%r0,self%k_dir)*2.d0*pi/self%lam))**(2.d0/5.d0)
  IF(self%diff)val=val-1.d0
ELSE IF(self%field=='v')THEN
  val=self%delta*self%k_dir*SIN(DOT_PRODUCT(pt-self%r0,self%k_dir)*2.d0*pi/self%lam)
ELSE
  CALL oft_abort('Unknown field component','sound_eig_interp',__FILE__)
END IF
end subroutine sound_eig_interp
!------------------------------------------------------------------------------
!> Interpolate the vector perturbation of a traveling alfven wave
!------------------------------------------------------------------------------
subroutine alfven_eig_interp(self,cell,f,gop,val)
class(alfven_eig), intent(inout) :: self
integer(i4), intent(in) :: cell
real(r8), intent(in) :: f(:)
real(r8), intent(in) :: gop(3,4)
real(r8), intent(out) :: val(:)
real(r8) :: pt(3),i,ar,az,s,c
!---
pt=self%mesh%log2phys(cell,f)
val=self%v_dir*SIN(DOT_PRODUCT(pt-self%r0,self%k_dir)*2.d0*pi/self%lam)
end subroutine alfven_eig_interp
!------------------------------------------------------------------------------
!> Project a vector Lagrange field onto sine and cosine plane-wave modes
!!
!! For each Cartesian direction e_i, computes the L2 projection coefficient of
!! the field onto e_i sin(2 pi k.r/lam) and e_i cos(2 pi k.r/lam)
!------------------------------------------------------------------------------
subroutine lag_vec_mode_proj(fe_rep,mesh,field,k_dir,lam,quad_order,proj)
class(oft_afem_type), target, intent(inout) :: fe_rep !< Scalar Lagrange FE representation
class(oft_mesh), target, intent(inout) :: mesh !< Mesh
class(oft_vector), intent(inout) :: field !< Field to project
real(r8), intent(in) :: k_dir(3) !< Direction of wave propogation
real(r8), intent(in) :: lam !< Wavelength
integer(i4), intent(in) :: quad_order !< Quadrature order for mode normalization
real(r8), intent(out) :: proj(2,3) !< Projections [sin/cos,component]
integer(i4) :: i,j
class(oft_vector), pointer :: rhs
type(alfven_eig) :: mode
!---
CALL field%new(rhs)
mode%mesh=>mesh
mode%k_dir=k_dir
mode%lam=lam
DO i=1,3
  mode%v_dir=0.d0
  mode%v_dir(i)=1.d0
  DO j=1,2
    mode%r0=0.d0
    IF(j==2)mode%r0=-k_dir*lam/4.d0 ! Quarter wavelength shift gives cosine
    CALL oft_lag_vproject(fe_rep,mode,rhs)
    proj(j,i)=field%dot(rhs)/vec_energy(mesh,mode,quad_order)
  END DO
END DO
CALL rhs%delete
DEALLOCATE(rhs)
end subroutine lag_vec_mode_proj
!------------------------------------------------------------------------------
!> L2-project a vector field interpolator onto H(curl) + grad(H^1)
!------------------------------------------------------------------------------
SUBROUTINE project_hcurl_field(ml_hcurl_grad,fld,out_vec)
TYPE(oft_ml_fem_comp_type), INTENT(inout) :: ml_hcurl_grad !< Multilevel H(curl)+grad(H^1) FE space
CLASS(fem_interp), INTENT(inout) :: fld !< Field interpolator
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec !< Projected FE vector
CLASS(oft_matrix), POINTER :: mop_fe => NULL()
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_vector), POINTER :: rhs => NULL()
LOGICAL :: pm_save
CALL hcurl_grad_getmop(ml_hcurl_grad%current_level,mop_fe,'none')
CALL create_cg_solver(minv)
minv%A => mop_fe
minv%its = -3
minv%rtol = 1.d-12
minv%atol = 1.d-14
minv%pm = .FALSE.
CALL create_diag_pre(minv%pre)
CALL ml_hcurl_grad%vec_create(out_vec)
CALL ml_hcurl_grad%vec_create(rhs)
CALL oft_hcurl_grad_project(ml_hcurl_grad%current_level,fld,rhs)
CALL out_vec%set(0.d0)
pm_save = oft_env%pm
oft_env%pm = .FALSE.
CALL minv%apply(out_vec,rhs)
oft_env%pm = pm_save
CALL rhs%delete; DEALLOCATE(rhs)
CALL minv%delete(.TRUE.); DEALLOCATE(minv)
CALL mop_fe%delete; DEALLOCATE(mop_fe)
END SUBROUTINE project_hcurl_field
!------------------------------------------------------------------------------
!> L2-project a 3-component vector field interpolator onto vector Lagrange
!------------------------------------------------------------------------------
SUBROUTINE project_vlag_field(ml_lag,ml_vlag,fld,out_vec)
TYPE(oft_ml_fem_type), INTENT(inout) :: ml_lag !< Multilevel scalar Lagrange FE space
TYPE(oft_ml_fem_comp_type), INTENT(inout) :: ml_vlag !< Multilevel vector Lagrange FE space
CLASS(fem_interp), INTENT(inout) :: fld !< Field interpolator
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec !< Projected FE vector
CLASS(oft_matrix), POINTER :: mop_fe => NULL()
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_vector), POINTER :: rhs => NULL()
LOGICAL :: pm_save
CALL oft_lag_vgetmop(ml_vlag%current_level,mop_fe,'none')
CALL create_cg_solver(minv)
minv%A => mop_fe
minv%its = -3
minv%rtol = 1.d-12
minv%atol = 1.d-14
minv%pm = .FALSE.
CALL create_diag_pre(minv%pre)
CALL ml_vlag%vec_create(out_vec)
CALL ml_vlag%vec_create(rhs)
CALL oft_lag_vproject(ml_lag%current_level,fld,rhs)
CALL out_vec%set(0.d0)
pm_save = oft_env%pm
oft_env%pm = .FALSE.
CALL minv%apply(out_vec,rhs)
oft_env%pm = pm_save
CALL rhs%delete; DEALLOCATE(rhs)
CALL minv%delete(.TRUE.); DEALLOCATE(minv)
CALL mop_fe%delete; DEALLOCATE(mop_fe)
END SUBROUTINE project_vlag_field
!------------------------------------------------------------------------------
!> L2-project a scalar field interpolator onto scalar Lagrange
!------------------------------------------------------------------------------
SUBROUTINE project_lag_field(ml_lag,fld,out_vec)
TYPE(oft_ml_fem_type), INTENT(inout) :: ml_lag !< Multilevel scalar Lagrange FE space
CLASS(fem_interp), INTENT(inout) :: fld !< Field interpolator
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec !< Projected FE vector
CLASS(oft_matrix), POINTER :: mop_fe => NULL()
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_vector), POINTER :: rhs => NULL()
LOGICAL :: pm_save
CALL oft_lag_getmop(ml_lag%current_level,mop_fe,'none')
CALL create_cg_solver(minv)
minv%A => mop_fe
minv%its = -3
minv%rtol = 1.d-12
minv%atol = 1.d-14
minv%pm = .FALSE.
CALL create_diag_pre(minv%pre)
CALL ml_lag%vec_create(out_vec)
CALL ml_lag%vec_create(rhs)
CALL oft_lag_project(ml_lag%current_level,fld,rhs)
CALL out_vec%set(0.d0)
pm_save = oft_env%pm
oft_env%pm = .FALSE.
CALL minv%apply(out_vec,rhs)
oft_env%pm = pm_save
CALL rhs%delete; DEALLOCATE(rhs)
CALL minv%delete(.TRUE.); DEALLOCATE(minv)
CALL mop_fe%delete; DEALLOCATE(mop_fe)
END SUBROUTINE project_lag_field
END MODULE test_phys_helpers
