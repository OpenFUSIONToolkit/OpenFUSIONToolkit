!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
!> @file fem_utils.F90
!
!> FEM utility classes and functions
!! - FEM interpolator classes
!! - Field averaging
!!
!! @authors Chris Hansen
!! @date March 2013
!! @ingroup doxy_oft_fem
!------------------------------------------------------------------------------
module fem_utils
USE oft_base
USE oft_quadrature
USE oft_mesh_type, ONLY: oft_mesh, oft_bmesh, cell_is_curved
USE oft_mesh_local, ONLY: mesh_local_partition
USE oft_mesh_local_util, ONLY: oriented_cell
USE oft_stitching, ONLY: oft_global_stitch
USE oft_la_base, ONLY: oft_matrix
USE fem_base, ONLY: oft_afem_type, oft_fem_type, oft_bfem_type
USE fem_composite, ONLY: oft_fem_comp_type
IMPLICIT NONE
#include "local.h"
PRIVATE fem_partition_impl, comp_fem_partition_impl
!------------------------------------------------------------------------------
!> Base class for interpolation of a FE field
!------------------------------------------------------------------------------
type, abstract :: fem_interp
  integer(i4) :: dim = 0 !< Dimension of field
  class(oft_mesh), pointer :: mesh => NULL() !< Mesh for interpolation
  class(fem_interp), pointer :: parent => NULL() !< Parent interpolator
contains
  !> Reconstruct field
  procedure(oft_fem_interp), deferred :: interp
  !> Delete reconstruction object
  procedure :: delete => fem_interp_delete
end type fem_interp
!---
abstract interface
!------------------------------------------------------------------------------
!> Protoype for FE interpolation method
!------------------------------------------------------------------------------
  subroutine oft_fem_interp(self,cell,f,gop,val)
    import fem_interp, i4, r8
    class(fem_interp), intent(inout) :: self
    integer(i4), intent(in) :: cell
    real(r8), intent(in) :: f(:)
    real(r8), intent(in) :: gop(3,4)
    real(r8), intent(out) :: val(:)
  end subroutine oft_fem_interp
end interface
!------------------------------------------------------------------------------
!> Base class for interpolation of a FE field
!------------------------------------------------------------------------------
type, abstract :: bfem_interp
  integer(i4) :: dim = 0 !< Dimension of field
  class(oft_bmesh), pointer :: mesh => NULL() !< Mesh for interpolation
  class(bfem_interp), pointer :: parent => NULL() !< Parent interpolator
contains
  !> Reconstruct field
  procedure(oft_bfem_interp), deferred :: interp
  !> Delete reconstruction object
  procedure :: delete => bfem_interp_delete
end type bfem_interp
!---
abstract interface
!------------------------------------------------------------------------------
!> Protoype for FE interpolation method
!------------------------------------------------------------------------------
  subroutine oft_bfem_interp(self,cell,f,gop,val)
    import bfem_interp, i4, r8
    class(bfem_interp), intent(inout) :: self
    integer(i4), intent(in) :: cell
    real(r8), intent(in) :: f(:)
    real(r8), intent(in) :: gop(3,3)
    real(r8), intent(out) :: val(:)
  end subroutine oft_bfem_interp
end interface
!------------------------------------------------------------------------------
!> Interpolator for cell centered fields
!------------------------------------------------------------------------------
type, extends(fem_interp) :: cc_interp
  real(r8), contiguous, pointer :: bcc(:,:) => NULL() !< Field values in each cell
contains
  !> Reconstruct field
  procedure :: interp => cc_interp_apply
end type cc_interp
!------------------------------------------------------------------------------
!> Interpolator for difference between two fields
!------------------------------------------------------------------------------
type, extends(fem_interp) :: diff_interp
  class(fem_interp), pointer :: a => NULL() !< Field 1
  class(fem_interp), pointer :: b => NULL() !< Field 2
contains
  !> Reconstruct field
  procedure :: interp => diff_interp_apply
end type diff_interp
!------------------------------------------------------------------------------
!> Interpolator for difference between two 2d fields
!------------------------------------------------------------------------------
type, extends(bfem_interp) :: diff_interp_2d
  class(bfem_interp), pointer :: a => NULL() !< Field 1
  class(bfem_interp), pointer :: b => NULL() !< Field 2
contains
  !> Reconstruct field
  procedure :: interp => diff_interp_apply_2d
end type diff_interp_2d
!------------------------------------------------------------------------------
!> Interpolator for dot-product of two fields
!------------------------------------------------------------------------------
type, extends(fem_interp) :: dot_interp
  class(fem_interp), pointer :: a => NULL() !< Field 1
  class(fem_interp), pointer :: b => NULL() !< Field 2
contains
  !> Reconstruct field
  procedure :: interp => dot_interp_apply
end type dot_interp
!------------------------------------------------------------------------------
!> Interpolator for cross-product of two fields
!------------------------------------------------------------------------------
type, extends(fem_interp) :: cross_interp
  class(fem_interp), pointer :: a => NULL() !< Field 1
  class(fem_interp), pointer :: b => NULL() !< Field 2
contains
  !> Reconstruct field
  procedure :: interp => cross_interp_apply
end type cross_interp
!------------------------------------------------------------------------------
!> Interpolator for the product of a vector and tensor field
!------------------------------------------------------------------------------
type, extends(fem_interp) :: tensor_dot_interp
  INTEGER(i4) :: bshape = 1 !< Number of rows in tensor B
  REAL(r8), POINTER :: bvals(:) => NULL()  !< Internal storage for intepolated B
  class(fem_interp), pointer :: a => NULL() !< Vector field
  class(fem_interp), pointer :: b => NULL() !< Tensor field
contains
  !> Setup reconstruction object
  procedure :: setup => tensor_dot_interp_setup
  !> Reconstruct field
  procedure :: interp => tensor_dot_interp_apply
  !> Delete reconstruction object
  procedure :: delete => tensor_dot_interp_delete
end type tensor_dot_interp
contains
!------------------------------------------------------------------------------
!> Reconstruct a cell centered field
!------------------------------------------------------------------------------
subroutine cc_interp_apply(self,cell,f,gop,val)
class(cc_interp), intent(inout) :: self
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [SIZE(val)] (entries beyond SIZE(bcc,1) are zeroed)
integer(i4) :: n
DEBUG_STACK_PUSH
!---
n=MIN(SIZE(val),SIZE(self%bcc,1))
val(1:n)=self%bcc(1:n,cell)
IF(SIZE(val)>n)val(n+1:)=0.d0
DEBUG_STACK_POP
end subroutine cc_interp_apply
!------------------------------------------------------------------------------
!> Reconstruct the difference between two fields
!------------------------------------------------------------------------------
subroutine diff_interp_apply(self,cell,f,gop,val)
class(diff_interp), intent(inout) :: self
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [1]
real(r8), allocatable, dimension(:) :: aval,bval
DEBUG_STACK_PUSH
IF(self%dim<=0)CALL oft_abort("Field dimension must be specified.", &
  "diff_interp_apply",__FILE__)
ALLOCATE(aval(self%dim),bval(self%dim))
CALL self%a%interp(cell,f,gop,aval)
CALL self%b%interp(cell,f,gop,bval)
val=aval-bval
DEALLOCATE(aval,bval)
DEBUG_STACK_POP
end subroutine diff_interp_apply
!------------------------------------------------------------------------------
!> Reconstruct the difference between two 2d fields
!------------------------------------------------------------------------------
subroutine diff_interp_apply_2d(self,cell,f,gop,val)
  class(diff_interp_2d), intent(inout) :: self
  integer(i4), intent(in) :: cell !< Cell for interpolation
  real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
  real(r8), intent(in) :: gop(3,3) !< Logical gradient vectors at f [3,4]
  real(r8), intent(out) :: val(:) !< Reconstructed field at f [1]
  real(r8):: aval(self%dim),bval(self%dim)
  DEBUG_STACK_PUSH
  IF(self%dim<=0)CALL oft_abort("Field dimension must be specified.", &
    "diff_interp_apply_2d",__FILE__)
  CALL self%a%interp(cell,f,gop,aval)
  CALL self%b%interp(cell,f,gop,bval)
  val=aval-bval
  DEBUG_STACK_POP
  end subroutine diff_interp_apply_2d
!------------------------------------------------------------------------------
!> Reconstruct the dot-product of two fields
!------------------------------------------------------------------------------
subroutine dot_interp_apply(self,cell,f,gop,val)
class(dot_interp), intent(inout) :: self
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [1]
real(r8) :: aval(3),bval(3)
DEBUG_STACK_PUSH
CALL self%a%interp(cell,f,gop,aval)
CALL self%b%interp(cell,f,gop,bval)
val(1)=DOT_PRODUCT(aval,bval)
DEBUG_STACK_POP
end subroutine dot_interp_apply
!------------------------------------------------------------------------------
!> Reconstruct the cross-product of two fields
!------------------------------------------------------------------------------
subroutine cross_interp_apply(self,cell,f,gop,val)
class(cross_interp), intent(inout) :: self
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [1]
real(r8) :: aval(3),bval(3)
DEBUG_STACK_PUSH
CALL self%a%interp(cell,f,gop,aval)
CALL self%b%interp(cell,f,gop,bval)
val=cross_product(aval,bval)
DEBUG_STACK_POP
end subroutine cross_interp_apply
!------------------------------------------------------------------------------
!> Reconstruct the product of a vector and tensor field
!------------------------------------------------------------------------------
subroutine tensor_dot_interp_apply(self,cell,f,gop,val)
class(tensor_dot_interp), intent(inout) :: self
integer(i4), intent(in) :: cell !< Cell for interpolation
real(r8), intent(in) :: f(:) !< Position in cell in logical coord [4]
real(r8), intent(in) :: gop(3,4) !< Logical gradient vectors at f [3,4]
real(r8), intent(out) :: val(:) !< Reconstructed field at f [1]
real(r8) :: aval(3)
DEBUG_STACK_PUSH
CALL self%a%interp(cell,f,gop,aval)
CALL self%b%interp(cell,f,gop,self%bvals)
val=MATMUL(aval,RESHAPE(self%bvals,(/3,self%bshape/)))
DEBUG_STACK_POP
end subroutine tensor_dot_interp_apply
!------------------------------------------------------------------------------
!> Setup composite interpolator for a matrix-vector product
!!
!! Allocates local interpolation objects. Setup of component fields must be
!! called separately before the interpolator may be used
!------------------------------------------------------------------------------
subroutine tensor_dot_interp_setup(self,mesh)
class(tensor_dot_interp), intent(inout) :: self
class(oft_mesh), target, intent(inout) :: mesh
self%mesh=>mesh
IF(.NOT.ASSOCIATED(self%bvals))ALLOCATE(self%bvals(3*self%bshape))
end subroutine tensor_dot_interp_setup
!------------------------------------------------------------------------------
!> Destroy temporary internal storage
!------------------------------------------------------------------------------
subroutine tensor_dot_interp_delete(self)
class(tensor_dot_interp), intent(inout) :: self
IF(ASSOCIATED(self%bvals))DEALLOCATE(self%bvals)
end subroutine tensor_dot_interp_delete
!------------------------------------------------------------------------------
!> Dummy destroy function
!------------------------------------------------------------------------------
subroutine fem_interp_delete(self)
class(fem_interp), intent(inout) :: self
call oft_warn('Finalize called on general interpolator, this may indicate an error.')
end subroutine fem_interp_delete
!------------------------------------------------------------------------------
!> Dummy destroy function
!------------------------------------------------------------------------------
subroutine bfem_interp_delete(self)
class(bfem_interp), intent(inout) :: self
call oft_warn('Finalize called on general interpolator, this may indicate an error.')
end subroutine bfem_interp_delete
!------------------------------------------------------------------------------
!> Average a FE interpolator field to cell centers, by volume averaging
!------------------------------------------------------------------------------
subroutine fem_avg_bcc(mesh,field,bcc,order,n)
CLASS(oft_mesh), INTENT(in) :: mesh
CLASS(fem_interp), INTENT(inout) :: field !< Source field intepolator
REAL(r8), INTENT(inout) :: bcc(:,:) !< Averaged field over each cell
INTEGER(i4), INTENT(in) :: order !< Desired integration order
INTEGER(i4), OPTIONAL, INTENT(in) :: n !< Dimension of field (optional)
INTEGER(i4) :: i,m,nf
REAL(r8) :: v,f(4),goptmp(3,4)
REAL(r8), ALLOCATABLE :: dets(:),bcctmp(:)
LOGICAL :: curved
TYPE(oft_quad_type) :: quad
DEBUG_STACK_PUSH
nf=1
IF(PRESENT(n))nf=n
CALL mesh%quad_rule(order,quad)
!---Construct operators
!$omp parallel private(dets,curved,goptmp,m,v,bcctmp)
ALLOCATE(dets(quad%np),bcctmp(nf))
!$omp do
DO i=1,mesh%nc
  bcc(:,i)=0.d0
  ! Get reconstructed operators
  curved=cell_is_curved(mesh,i)
  IF(.NOT.curved)CALL mesh%jacobian(i,quad%pts(:,1),goptmp,v)
  DO m=1,quad%np
    IF(curved)CALL mesh%jacobian(i,quad%pts(:,m),goptmp,v)
    dets(m)=v*quad%wts(m)
    CALL field%interp(i,quad%pts(:,m),goptmp,bcctmp)
    bcc(:,i)=bcc(:,i)+bcctmp*dets(m)
  END DO
  bcc(:,i)=bcc(:,i)/SUM(dets)
END DO
DEALLOCATE(dets,bcctmp)
!$omp end parallel
CALL quad%delete
DEBUG_STACK_POP
end subroutine fem_avg_bcc
!------------------------------------------------------------------------------
!> Partition FE weights based on geometric connectivity
!------------------------------------------------------------------------------
subroutine fem_partition(self,part,nparts)
CLASS(oft_fem_type), INTENT(inout) :: self !< Finite element structure
INTEGER(i4), INTENT(inout) :: part(:) !< Weight partitioning [self%ne]
INTEGER(i4), INTENT(in) :: nparts !< Number of partitions
DEBUG_STACK_PUSH
CALL fem_partition_impl(self,part,nparts)
DEBUG_STACK_POP
END SUBROUTINE fem_partition
!------------------------------------------------------------------------------
!> Partition FE weights based on geometric connectivity, also returning the
!! partition of the mesh cells
!!
!! The weight and cell partitions come from the same call to
!! @ref oft_mesh_local::mesh_local_partition "mesh_local_partition", so the part of
!! each weight is the part of its geometric entity as voted by the cells.
!------------------------------------------------------------------------------
SUBROUTINE fem_partition_cells(self,part,nparts,cpart)
CLASS(oft_fem_type), INTENT(inout) :: self !< Finite element structure
INTEGER(i4), INTENT(inout) :: part(:) !< Weight partitioning [self%ne]
INTEGER(i4), INTENT(in) :: nparts !< Number of partitions
INTEGER(i4), INTENT(out) :: cpart(:) !< Cell partitioning [self%mesh%nc]
DEBUG_STACK_PUSH
CALL fem_partition_impl(self,part,nparts,cpart)
DEBUG_STACK_POP
END SUBROUTINE fem_partition_cells
!------------------------------------------------------------------------------
!> Implementation of @ref fem_partition and @ref fem_partition_cells
!------------------------------------------------------------------------------
SUBROUTINE fem_partition_impl(self,part,nparts,cpart)
CLASS(oft_fem_type), INTENT(inout) :: self !< Finite element structure
INTEGER(i4), INTENT(inout) :: part(:) !< Weight partitioning [self%ne]
INTEGER(i4), INTENT(in) :: nparts !< Number of partitions
INTEGER(i4), OPTIONAL, INTENT(out) :: cpart(:) !< Cell partitioning [self%mesh%nc] (optional)
INTEGER(i4) :: i,j,k,nloc,offset,mycounts(4)
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: tloc
TYPE(oft_1d_int), ALLOCATABLE, DIMENSION(:) :: tloc_p,tloc_e,tloc_f,tloc_c
DEBUG_STACK_PUSH
IF(oft_debug_print(2))WRITE(*,'(2X,A,I8)')'Partitioning FE weights',nparts
!---Partition mesh
ALLOCATE(tloc_p(nparts),tloc_e(nparts))
ALLOCATE(tloc_f(nparts),tloc_c(nparts))
CALL mesh_local_partition(self%mesh,tloc_p,tloc_e,tloc_f,tloc_c,nparts,cpart)
!---Ownership
!$omp parallel do private(i,j,k,nloc,mycounts,offset,tloc)
DO k=1,nparts
  mycounts=(/tloc_p(k)%n,tloc_e(k)%n,tloc_f(k)%n,tloc_c(k)%n/)
  nloc=SUM(mycounts*self%gstruct)
  ALLOCATE(tloc(nloc))
  nloc=0
  offset=0
  do j=1,tloc_p(k)%n
    do i=1,self%gstruct(1)
      nloc=nloc+1
      tloc(nloc)=(tloc_p(k)%v(j)-1)*self%gstruct(1)+i
    end do
  end do
  offset=self%gstruct(1)*self%mesh%np
  do j=1,tloc_e(k)%n
    do i=1,self%gstruct(2)
      nloc=nloc+1
      tloc(nloc)=(tloc_e(k)%v(j)-1)*self%gstruct(2)+i+offset
    end do
  end do
  offset=offset+self%gstruct(2)*self%mesh%ne
  do j=1,tloc_f(k)%n
    do i=1,self%gstruct(3)
      nloc=nloc+1
      tloc(nloc)=(tloc_f(k)%v(j)-1)*self%gstruct(3)+i+offset
    end do
  end do
  offset=offset+self%gstruct(3)*self%mesh%nf
  do j=1,tloc_c(k)%n
    do i=1,self%gstruct(4)
      nloc=nloc+1
      tloc(nloc)=(tloc_c(k)%v(j)-1)*self%gstruct(4)+i+offset
    end do
  end do
  do i=1,nloc
    part(tloc(i))=k
  end do
  DEALLOCATE(tloc)
  DEALLOCATE(tloc_p(k)%v,tloc_e(k)%v,tloc_f(k)%v,tloc_c(k)%v)
END DO
DEALLOCATE(tloc_p,tloc_e,tloc_f,tloc_c)
DEBUG_STACK_POP
END SUBROUTINE fem_partition_impl
!------------------------------------------------------------------------------
!> Partition FE weights based on geometric connectivity
!------------------------------------------------------------------------------
subroutine comp_fem_partition(self_comp,part,nparts)
CLASS(oft_fem_comp_type), INTENT(inout) :: self_comp !< Finite element structure
INTEGER(i4), INTENT(inout) :: part(:) !< Weight partitioning [self%ne]
INTEGER(i4), INTENT(in) :: nparts !< Number of partitions
DEBUG_STACK_PUSH
CALL comp_fem_partition_impl(self_comp,part,nparts)
DEBUG_STACK_POP
END SUBROUTINE comp_fem_partition
!------------------------------------------------------------------------------
!> Partition composite FE weights based on geometric connectivity, also returning
!! the partition of the mesh cells
!!
!! The weight and cell partitions come from the same call to
!! @ref oft_mesh_local::mesh_local_partition "mesh_local_partition" on the mesh of
!! the first field, so the part of each weight is the part of its geometric entity
!! as voted by the cells.
!------------------------------------------------------------------------------
SUBROUTINE comp_fem_partition_cells(self_comp,part,nparts,cpart)
CLASS(oft_fem_comp_type), INTENT(inout) :: self_comp !< Finite element structure
INTEGER(i4), INTENT(inout) :: part(:) !< Weight partitioning [sum of field ne]
INTEGER(i4), INTENT(in) :: nparts !< Number of partitions
INTEGER(i4), INTENT(out) :: cpart(:) !< Cell partitioning [mesh%nc]
DEBUG_STACK_PUSH
CALL comp_fem_partition_impl(self_comp,part,nparts,cpart)
DEBUG_STACK_POP
END SUBROUTINE comp_fem_partition_cells
!------------------------------------------------------------------------------
!> Implementation of @ref comp_fem_partition and @ref comp_fem_partition_cells
!------------------------------------------------------------------------------
SUBROUTINE comp_fem_partition_impl(self_comp,part,nparts,cpart)
CLASS(oft_fem_comp_type), INTENT(inout) :: self_comp !< Finite element structure
INTEGER(i4), INTENT(inout) :: part(:) !< Weight partitioning [sum of field ne]
INTEGER(i4), INTENT(in) :: nparts !< Number of partitions
INTEGER(i4), OPTIONAL, INTENT(out) :: cpart(:) !< Cell partitioning [mesh%nc] (optional)
INTEGER(i4) :: i,j,k,ifield,nloc,offset,goffset,mycounts(4)
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: tloc
TYPE(oft_1d_int), ALLOCATABLE, DIMENSION(:) :: tloc_p,tloc_e,tloc_f,tloc_c
DEBUG_STACK_PUSH
IF(oft_debug_print(2))WRITE(*,'(2X,A,I4)')'Partitioning composite FE weights',nparts
!---Partition mesh
ALLOCATE(tloc_p(nparts),tloc_e(nparts))
ALLOCATE(tloc_f(nparts),tloc_c(nparts))
SELECT TYPE(this=>self_comp%fields(1)%fe)
CLASS IS(oft_fem_type)
  CALL mesh_local_partition(this%mesh,tloc_p,tloc_e,tloc_f,tloc_c,nparts,cpart)
CLASS DEFAULT
  CALL oft_abort("Invalid FE representation for partitioning", &
    "comp_fem_partition",__FILE__)
END SELECT
!---Ownership
!$omp parallel do private(i,j,k,ifield,nloc,mycounts,offset,goffset,tloc)
DO k=1,nparts
  mycounts=(/tloc_p(k)%n,tloc_e(k)%n,tloc_f(k)%n,tloc_c(k)%n/)
  goffset=0
  DO ifield=1,self_comp%nfields
    SELECT TYPE(this=>self_comp%fields(ifield)%fe)
    CLASS IS(oft_fem_type)
      nloc=SUM(mycounts*this%gstruct)
      ALLOCATE(tloc(nloc))
      tloc=-1
      nloc=0
      offset=0
      do j=1,tloc_p(k)%n
        do i=1,this%gstruct(1)
          nloc=nloc+1
          tloc(nloc)=(tloc_p(k)%v(j)-1)*this%gstruct(1)+i
        end do
      end do
      offset=this%gstruct(1)*this%mesh%np
      do j=1,tloc_e(k)%n
        do i=1,this%gstruct(2)
          nloc=nloc+1
          tloc(nloc)=(tloc_e(k)%v(j)-1)*this%gstruct(2)+i+offset
        end do
      end do
      offset=offset+this%gstruct(2)*this%mesh%ne
      do j=1,tloc_f(k)%n
        do i=1,this%gstruct(3)
          nloc=nloc+1
          tloc(nloc)=(tloc_f(k)%v(j)-1)*this%gstruct(3)+i+offset
        end do
      end do
      offset=offset+this%gstruct(3)*this%mesh%nf
      do j=1,tloc_c(k)%n
        do i=1,this%gstruct(4)
          nloc=nloc+1
          tloc(nloc)=(tloc_c(k)%v(j)-1)*this%gstruct(4)+i+offset
        end do
      end do
      do i=1,nloc
        part(goffset+tloc(i))=k
      end do
      goffset=goffset+this%ne
      DEALLOCATE(tloc)
    CLASS DEFAULT
      CALL oft_abort("Invalid FE representation for partitioning", &
        "comp_fem_partition",__FILE__)
    END SELECT
  END DO
  DEALLOCATE(tloc_p(k)%v,tloc_e(k)%v,tloc_f(k)%v,tloc_c(k)%v)
END DO
DEALLOCATE(tloc_p,tloc_e,tloc_f,tloc_c)
DEBUG_STACK_POP
END SUBROUTINE comp_fem_partition_impl
!------------------------------------------------------------------------------
!> Set diagonal elements to one on owned rows according to BC flag
!------------------------------------------------------------------------------
subroutine fem_map_flag(fem_obj,vert_flag,edge_flag,face_flag,fe_flag)
CLASS(oft_fem_type), INTENT(INOUT) :: fem_obj !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: vert_flag !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: edge_flag !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: face_flag !< Needs docs
LOGICAL, DIMENSION(:), INTENT(INOUT) :: fe_flag !< Needs docs
INTEGER(4) :: i,j,offset
REAL(8), ALLOCATABLE, DIMENSION(:) :: flag_tmp
ALLOCATE(flag_tmp(fem_obj%ne))
flag_tmp=0.d0
!---Point DOFs
do i=1,fem_obj%mesh%np
  IF(vert_flag(i))THEN
    offset=(i-1)*fem_obj%gstruct(1)
    do j=1,fem_obj%gstruct(1)
      flag_tmp(j+offset) = 1.d0
    end do
  END IF
end do
!---Edge DOFs
do i=1,fem_obj%mesh%ne
  IF(edge_flag(i))THEN
    offset=(i-1)*fem_obj%gstruct(2) + fem_obj%mesh%np*fem_obj%gstruct(1)
    do j=1,fem_obj%gstruct(2)
      flag_tmp(j+offset) = 1.d0
    end do
  END IF
end do
!---Face DOFs
do i=1,fem_obj%mesh%nf
  IF(face_flag(i))THEN
    offset=(i-1)*fem_obj%gstruct(3) + fem_obj%mesh%ne*fem_obj%gstruct(2) &
      + fem_obj%mesh%np*fem_obj%gstruct(1)
    do j=1,fem_obj%gstruct(3)
      flag_tmp(j+offset) = 1.d0
    end do
  END IF
end do
CALL oft_global_stitch(fem_obj%linkage,flag_tmp,1)
fe_flag=(flag_tmp>0.5d0)
DEALLOCATE(flag_tmp)
end subroutine fem_map_flag
!------------------------------------------------------------------------------
!> Set diagonal elements to one on owned rows according to BC flag
!------------------------------------------------------------------------------
subroutine bfem_map_flag(fem_obj,vert_flag,edge_flag,fe_flag)
CLASS(oft_bfem_type), INTENT(INOUT) :: fem_obj !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: vert_flag !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: edge_flag !< Needs docs
LOGICAL, DIMENSION(:), INTENT(INOUT) :: fe_flag !< Needs docs
INTEGER(4) :: i,j,offset
REAL(8), ALLOCATABLE, DIMENSION(:) :: flag_tmp
ALLOCATE(flag_tmp(fem_obj%ne))
flag_tmp=0.d0
!---Point DOFs
do i=1,fem_obj%mesh%np
  IF(vert_flag(i))THEN
    offset=(i-1)*fem_obj%gstruct(1)
    do j=1,fem_obj%gstruct(1)
      flag_tmp(j+offset) = 1.d0
    end do
  END IF
end do
!---Edge DOFs
do i=1,fem_obj%mesh%ne
  IF(edge_flag(i))THEN
    offset=(i-1)*fem_obj%gstruct(2) + fem_obj%mesh%np*fem_obj%gstruct(1)
    do j=1,fem_obj%gstruct(2)
      flag_tmp(j+offset) = 1.d0
    end do
  END IF
end do
CALL oft_global_stitch(fem_obj%linkage,flag_tmp,1)
fe_flag=(flag_tmp>0.5d0)
DEALLOCATE(flag_tmp)
end subroutine bfem_map_flag
!------------------------------------------------------------------------------
!> Set diagonal elements to one on owned rows according to BC flag
!------------------------------------------------------------------------------
subroutine fem_dirichlet_diag(fem_obj,mat,flag,iblock)
CLASS(oft_afem_type), INTENT(INOUT) :: fem_obj !< Needs docs
CLASS(oft_matrix), INTENT(INOUT) :: mat !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: flag !< Needs docs
INTEGER(i4), OPTIONAL, INTENT(in) :: iblock !< Needs docs
INTEGER(i4) :: i,j,jtmp(1)
REAL(r8) :: dtmp(1,1)
!---Set diagonal entries for dirichlet terms
dtmp=1.d0
DO i=1,fem_obj%ne
  IF(fem_obj%be(i).OR.(.NOT.flag(i)))CYCLE
  jtmp=i
  CALL mat%add_values(jtmp,jtmp,dtmp,1,1,iblock,iblock)
END DO
DO i=1,fem_obj%nbe
  IF(.NOT.fem_obj%linkage%leo(i))CYCLE
  j=fem_obj%lbe(i)
  IF(flag(j))THEN
    jtmp=j
    CALL mat%add_values(jtmp,jtmp,dtmp,1,1,iblock,iblock)
  END IF
END DO
end subroutine fem_dirichlet_diag
!------------------------------------------------------------------------------
!> Replace values in local vector according to BC flag
!------------------------------------------------------------------------------
subroutine fem_dirichlet_vec(fem_obj,vecin,vecout,flag)
CLASS(oft_afem_type), INTENT(INOUT) :: fem_obj !< Needs docs
REAL(r8), DIMENSION(:), INTENT(INOUT) :: vecin !< Needs docs
REAL(r8), DIMENSION(:), INTENT(INOUT) :: vecout !< Needs docs
LOGICAL, DIMENSION(:), INTENT(IN) :: flag !< Needs docs
INTEGER(i4) :: i,j
!$omp parallel do if(fem_obj%ne>OFT_OMP_VTHRESH)
DO i=1,fem_obj%ne
  IF(flag(i))THEN
    vecout(i)=0.d0
    IF(.NOT.fem_obj%be(i))vecout(i)=vecin(i)
  END IF
END DO
DO i=1,fem_obj%nbe
  j=fem_obj%lbe(i)
  IF(.NOT.fem_obj%linkage%leo(i))CYCLE
  IF(flag(j))vecout(j)=vecin(j)
END DO
end subroutine fem_dirichlet_vec
!------------------------------------------------------------------------------
!> Compute the maximum difference between a FE field on a geometrically refined
!! mesh and the same field on its parent mesh
!!
!! Intended to verify geometric multigrid interpolation. Fine level cell `i` must be
!! a child of coarse level cell `(i-1)/8+1`, as produced by uniform refinement. Fields
!! are compared at quadrature points in each fine cell, with the corresponding
!! logical position in the parent cell found by Newton iteration.
!!
!! @note The cached cell orientation used for basis evaluation on tetrahedral meshes
!! (`oriented_cell`) is reset before each evaluation, as it is shared by all meshes.
!!
!! @returns Maximum absolute difference over all points, components and processors (`HUGE` if
!! either field is NaN at any point)
!------------------------------------------------------------------------------
FUNCTION fem_mg_interp_error(fine_field,cors_field,fmesh,cmesh,nvals,order) RESULT(err)
USE, INTRINSIC :: IEEE_ARITHMETIC, ONLY: IEEE_IS_NAN
CLASS(fem_interp), INTENT(inout) :: fine_field !< Field on fine mesh
CLASS(fem_interp), INTENT(inout) :: cors_field !< Field on coarse mesh
CLASS(oft_mesh), INTENT(inout) :: fmesh !< Fine mesh
CLASS(oft_mesh), INTENT(inout) :: cmesh !< Coarse (parent) mesh
INTEGER(i4), INTENT(in) :: nvals !< Number of field components
INTEGER(i4), OPTIONAL, INTENT(in) :: order !< Order of quadrature rule for sample points (default: 3)
REAL(r8) :: err
INTEGER(i4) :: i,k,m,pcell,nlog,qorder
REAL(r8) :: f(4),fc(4),pt(3),dx(3),gop(3,4),gopc(3,4),v
REAL(r8), ALLOCATABLE, DIMENSION(:) :: vf,vc
TYPE(oft_quad_type) :: quad
DEBUG_STACK_PUSH
qorder=3
IF(PRESENT(order))qorder=order
nlog=4
IF(cmesh%type==3)nlog=3
CALL fmesh%quad_rule(qorder,quad)
ALLOCATE(vf(nvals),vc(nvals))
err=0.d0
DO i=1,fmesh%nc
  pcell=(i-1)/8+1
  DO m=1,quad%np
    f=0.d0
    f(1:SIZE(quad%pts,1))=quad%pts(:,m)
    CALL fmesh%jacobian(i,f,gop,v)
    pt=fmesh%log2phys(i,f)
    !---Locate point in parent cell
    fc=0.d0
    CALL cmesh%phys2log(pcell,pt,fc)
    DO k=1,4
      CALL cmesh%jacobian(pcell,fc,gopc,v)
      dx=pt-cmesh%log2phys(pcell,fc)
      fc(1:nlog)=fc(1:nlog)+MATMUL(dx,gopc(:,1:nlog))
    END DO
    CALL cmesh%jacobian(pcell,fc,gopc,v)
    !---Compare fields (reset cached cell orientation, which is not specific to a mesh)
    oriented_cell=-1
    CALL fine_field%interp(i,f,gop,vf)
    oriented_cell=-1
    CALL cors_field%interp(pcell,fc,gopc,vc)
    IF(ANY(IEEE_IS_NAN(vf)).OR.ANY(IEEE_IS_NAN(vc)))THEN
      err=HUGE(err)
    ELSE
      err=MAX(err,MAXVAL(ABS(vf-vc)))
    END IF
  END DO
END DO
DEALLOCATE(vf,vc)
CALL quad%delete
err=oft_mpi_max(err)
DEBUG_STACK_POP
END FUNCTION fem_mg_interp_error
end module fem_utils
