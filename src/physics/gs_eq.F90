!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file gs_eq.F90
!
!> Classes and subroutines used for synthetic diagnostics.
!!
!! @authors Chris Hansen
!! @date April 2014
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE gs_eq
USE oft_base
USE oft_io, ONLY: hdf5_read, hdf5_field_get_sizes, hdf5_file, hdf5_open_file, hdf5_close_file
USE oft_mesh_type, ONLY: oft_mesh, bmesh_findcell
USE oft_mesh_local, ONLY: bmesh_local_init
USE oft_mesh_global, ONLY: smesh_global_init
USE oft_mesh_global_util, ONLY: mesh_global_resolution, bmesh_global_orient
USE oft_trimesh_type, ONLY: oft_trimesh
!---
USE fem_base, ONLY: oft_afem_type, oft_bfem_type
USE fem_utils, ONLY: fem_interp
USE oft_lag_basis, ONLY: oft_lag_setup_bmesh, oft_scalar_bfem
USE oft_blag_operators, ONLY: oft_lag_brinterp, oft_lag_bvrinterp
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> Grad-Shafranov equilibrium field
!------------------------------------------------------------------------------
TYPE, PUBLIC, EXTENDS(fem_interp) :: oft_gs_eq
  INTEGER(i4) :: cyl_axis = 3 !< Axis of cylindrical coorinate system
  INTEGER(i4) :: order = 1 !< Order of FE representation on input mesh
  INTEGER(i4) :: interp_mode = 1 !< Interpolation mode (1 -> 'B', 2 -> 'P')
  INTEGER(i4), POINTER, DIMENSION(:) :: pcell => NULL() !< Previous 2D cell
  INTEGER(i4), POINTER, DIMENSION(:) :: cell_tri => NULL() !< Current 2D cell
  REAL(r8) :: pmin = 0.d0 !< Minimum pressure
  REAL(r8) :: pmax = 0.d0 !< Maximum pressure
  REAL(r8), POINTER, DIMENSION(:) :: Pvals => NULL() !< Nodal pressure values
  REAL(r8), POINTER, DIMENSION(:,:) :: Bvals => NULL() !< Nodal B-Field values
  CHARACTER(LEN=OFT_PATH_SLEN) :: grid_file = 'none' !< File containing 2D grid
  CHARACTER(LEN=OFT_PATH_SLEN) :: field_file = 'none' !< File containing field data
  CHARACTER(LEN=OFT_PATH_SLEN) :: eq_file = 'none' !< File containing field data
  TYPE(oft_trimesh) :: tmesh !< 2D triangular grid
  CLASS(oft_afem_type), POINTER :: lagrange => NULL() !< FE representation on 2D grid
  TYPE(oft_lag_brinterp) :: P_interp !< Pressure field interpolation object
  TYPE(oft_lag_bvrinterp) :: B_interp !< B-Field interpolation object
CONTAINS
  !> Load GS solution from file and setup interpolation
  PROCEDURE :: setup => gs_setup
  !> Reconstruct field at a given point in the 3D mesh
  PROCEDURE :: interp => gs_interp
  !> Delete reconstruction object, 2D mesh and FE representation
  PROCEDURE :: delete => gs_delete
END TYPE oft_gs_eq
CONTAINS
!------------------------------------------------------------------------------
!> Setup interpolator for Grad-Shafranov fields
!!
!! Load equilibrium from file and constructs mesh and FE objects
!------------------------------------------------------------------------------
SUBROUTINE gs_setup(self,mesh)
CLASS(oft_gs_eq), INTENT(inout) :: self
class(oft_mesh), target, intent(inout) :: mesh
INTEGER(i4) :: i,io_unit
LOGICAL :: success
REAL(r8), POINTER :: vals_tmp(:)
TYPE(hdf5_file) :: fh
DEBUG_STACK_PUSH
self%mesh=>mesh
IF(TRIM(self%eq_file)/='none')THEN
  !---Load GS grid
  CALL self%tmesh%setup(-1,.FALSE.)
  CALL self%tmesh%load_from_file(TRIM(self%eq_file))
  call mesh_global_resolution(self%tmesh)
  self%tmesh%dim=2
  CALL smesh_global_init(self%tmesh)
  call bmesh_global_orient(self%tmesh)
  ! CALL bmesh_local_init(self%tmesh)
  !---Load GS fields
  CALL hdf5_open_file(fh,TRIM(self%eq_file),readonly=.TRUE.,success=success)
  IF(.NOT.success)CALL oft_abort('Unable to open equilibrium file "'//TRIM(self%eq_file)//'"', &
    'gs_setup',__FILE__)
  CALL hdf5_read(self%order,TRIM(self%eq_file),'tokamaker/FE_ORDER',handle=fh)
  CALL oft_lag_setup_bmesh(self%lagrange,self%tmesh,self%order)
  ALLOCATE(self%Bvals(3,self%lagrange%ne),self%Pvals(self%lagrange%ne))
  vals_tmp=>self%Bvals(1,:)
  CALL hdf5_read(vals_tmp,TRIM(self%eq_file),'tokamaker/BR',handle=fh)
  vals_tmp=>self%Bvals(2,:)
  CALL hdf5_read(vals_tmp,TRIM(self%eq_file),'tokamaker/BT',handle=fh)
  vals_tmp=>self%Bvals(3,:)
  CALL hdf5_read(vals_tmp,TRIM(self%eq_file),'tokamaker/BZ',handle=fh)
  vals_tmp=>self%Pvals
  CALL hdf5_read(vals_tmp,TRIM(self%eq_file),'tokamaker/P',handle=fh)
  CALL hdf5_close_file(fh)
ELSE
  !---Load GS grid
  CALL self%tmesh%load_from_file(TRIM(self%grid_file),ascii=.TRUE.)
  CALL bmesh_local_init(self%tmesh)
  !---Load GS field (order)
  OPEN(NEWUNIT=io_unit,FILE=TRIM(self%field_file))
  READ(io_unit,*)self%order
  ! ALLOCATE(self%lagrange)
  CALL oft_lag_setup_bmesh(self%lagrange,self%tmesh,self%order)
  !---Load GS field (B,P)
  ALLOCATE(self%Bvals(3,self%lagrange%ne),self%Pvals(self%lagrange%ne))
  DO i=1,self%lagrange%ne
    READ(io_unit,*)self%Bvals(:,i),self%Pvals(i)
  END DO
  CLOSE(io_unit)
END IF
!---
self%pmin=MINVAL(self%Pvals)
self%pmax=MAXVAL(self%Pvals)
!
self%P_interp%vals=>self%Pvals
self%B_interp%vals=>self%Bvals
SELECT TYPE(this=>self%lagrange)
CLASS IS(oft_scalar_bfem)
  self%P_interp%lag_rep=>this
  self%B_interp%lag_rep=>this
END SELECT
!---
IF(.NOT.ASSOCIATED(self%pcell))THEN
  ALLOCATE(self%pcell(0:oft_env%nthreads-1),self%cell_tri(0:oft_env%nthreads-1))
  self%pcell=0
  self%cell_tri=0
END IF
!---
IF(oft_debug_print(1))THEN
  WRITE(*,*)'G-S Equilibrium loaded: ',self%field_file
  WRITE(*,*)'  Order:    ',self%order
  WRITE(*,*)'  Pressure: ',self%pmin,self%pmax
END IF
DEBUG_STACK_POP
END SUBROUTINE gs_setup
!------------------------------------------------------------------------------
!> Reconstruct a Grad-Shafranov field
!------------------------------------------------------------------------------
subroutine gs_interp(self,cell,f,gop,val)
class(oft_gs_eq), intent(inout) :: self
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [1]
real(r8), parameter :: gs_eq_axis_tol=1.d-8 !< Tolerance for points considered on the R=0 axis
real(r8) :: rz(2),f_tri(3),goptmp(3,3),pt(3),b_axi(3),rhat(2),that(2)
DEBUG_STACK_PUSH
!---
IF(.NOT.ASSOCIATED(self%Bvals))CALL oft_abort('Setup has not been called!', &
'gs_interp',__FILE__)
!---Get (R,Z) position
pt=self%mesh%log2phys(cell,f)
IF(self%cyl_axis==1)THEN
  rz(1)=SQRT(SUM(pt([2,3])**2))
  rz(2)=pt(1)
  rhat=pt([2,3])
ELSE IF(self%cyl_axis==2)THEN
  rz(1)=SQRT(SUM(pt([1,3])**2))
  rz(2)=pt(2)
  rhat=pt([1,3])
ELSE IF(self%cyl_axis==3)THEN
  rz(1)=SQRT(SUM(pt([1,2])**2))
  rz(2)=pt(3)
  rhat=pt([1,2])
END IF
!---Radial unit vector; on the axis (R=0) the horizontal field vanishes (regular limit)
IF(rz(1)>gs_eq_axis_tol)THEN
  rhat=rhat/rz(1)
ELSE
  rhat=0.d0
END IF
that=[-rhat(2),rhat(1)]
!---Get logical position on TRI-MESH
IF(cell/=self%pcell(oft_tid))self%cell_tri(oft_tid)=0
self%pcell(oft_tid)=cell
CALL bmesh_findcell(self%tmesh,self%cell_tri(oft_tid),rz,f_tri)
!---Evaluate requested field
SELECT CASE(self%interp_mode)
  CASE(1)
    CALL self%B_interp%interp(self%cell_tri(oft_tid),f_tri,goptmp,b_axi)
    IF(self%cyl_axis==1)THEN
      val([2,3])=b_axi(1)*rhat + b_axi(2)*that
      val(1)=b_axi(3)
    ELSE IF(self%cyl_axis==2)THEN
      val([1,3])=b_axi(1)*rhat - b_axi(2)*that
      val(2)=b_axi(3)
    ELSE IF(self%cyl_axis==3)THEN
      val([1,2])=b_axi(1)*rhat + b_axi(2)*that
      val(3)=b_axi(3)
    END IF
  CASE(2)
    CALL self%P_interp%interp(self%cell_tri(oft_tid),f_tri,goptmp,val)
  CASE DEFAULT
    CALL oft_abort('Invalid interpolation type','gs_interp',__FILE__)
END SELECT
DEBUG_STACK_POP
end subroutine gs_interp
!------------------------------------------------------------------------------
!> Destroy temporary internal storage
!------------------------------------------------------------------------------
subroutine gs_delete(self)
class(oft_gs_eq), intent(inout) :: self
IF(.NOT.ASSOCIATED(self%lagrange))RETURN
DEBUG_STACK_PUSH
!---Destroy 2D mesh
CALL self%mesh%delete
!---Destroy 2D FE representation
CALL self%lagrange%delete
!---Destroy interpolation objects (destroys B,P)
CALL self%P_interp%delete
CALL self%B_interp%delete
!---Destroy thread locals
DEALLOCATE(self%pcell,self%cell_tri)
DEBUG_STACK_POP
end subroutine gs_delete
END MODULE gs_eq
