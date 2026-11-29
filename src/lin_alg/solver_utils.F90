!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_solver_utils.F90
!
!> Matrix and vector management routines
!!
!! @authors Chris Hansen
!! @date December 2012
!! @ingroup doxy_oft_lin_alg
!------------------------------------------------------------------------------
MODULE oft_solver_utils
USE oft_base
USE oft_stitching, ONLY: oft_seam, seam_list, oft_global_stitch, &
  oft_stitch_check
USE oft_la_base, ONLY: oft_vector, oft_map, map_list, oft_matrix, oft_matrix_ptr, &
  oft_graph, oft_graph_ptr, oft_matrix_map, oft_ml_vecspace
USE oft_native_la, ONLY: oft_native_vector, oft_native_matrix
USE oft_solver_base, ONLY: oft_solver, oft_solver_bc
USE oft_native_solvers, ONLY: oft_native_cg_solver, native_cg_solver_cast, &
  oft_native_gmres_solver, native_gmres_solver_cast, oft_jblock_precond, &
  oft_ml_precond, jblock_precond_cast, &
  ml_precond_cast, oft_diag_scale, diag_scale_cast, oft_bjprecond, oft_schwarz_precond
USE oft_lu, ONLY: oft_lusolver, oft_ilusolver
#ifdef HAVE_PETSC
USE oft_petsc_la, ONLY: oft_petsc_vector, oft_petsc_vector_cast, oft_petsc_matrix, oft_petsc_matrix_cast
USE oft_petsc_solvers, ONLY: oft_petsc_sjacobi_solver, oft_petsc_cg_solver, oft_petsc_gmres_solver, &
  oft_petsc_diagprecond, petsc_cg_solver_cast, petsc_gmres_solver_cast, petsc_sjacobi_solver_cast, &
  petsc_diagprecond_cast, oft_petsc_asprecond, oft_petsc_direct_solver, petsc_direct_solver_cast, &
  oft_petsc_luprecond, oft_petsc_iluprecond
#endif
IMPLICIT NONE
#include "local.h"
CONTAINS
!------------------------------------------------------------------------------
!> Construct Multi-Grid preconditioner
!!
!! This subroutine is a wrapper around specific subroutines for construction
!! from an XML specification or standard native/PETSc preconditioners
!------------------------------------------------------------------------------
subroutine create_mlpre(pre,Mats,levels,nlevels,ml_vecspace,bc,stype,df,nu,xml_root)
class(oft_solver), pointer, intent(out) :: pre !< Preconditioner object
TYPE(oft_matrix_ptr), INTENT(in) :: Mats(:) !< Operator matrices [nlevels]
integer(i4), intent(in) :: levels(:) !< List of level indices [nlevels]
integer(i4), intent(in) :: nlevels !< Number of levels
class(oft_ml_vecspace), target, optional, intent(in) :: ml_vecspace !< Multi-level vectorspace
class(oft_solver_bc), target, optional, intent(in) :: bc !< Boundary condition subroutine (optional)
integer(i4), optional, intent(in) :: stype !< Smoother type (optional)
real(r8), optional, intent(in) :: df(:) !< Smoother damping factors [nlevels] (optional)
integer(i4), optional, intent(in) :: nu(:) !< Number of smoother iterations [nlevels] (optional)
TYPE(xml_node), optional, intent(in) :: xml_root !< Preconditioner definition node (optional)
!---
NULLIFY(pre)
IF(ASSOCIATED(oft_env%xml).AND.PRESENT(xml_root))THEN
  IF(xml_root%associated())THEN
    !---Create preconditioner
    CALL create_ml_xml(pre,Mats,levels,nlevels=nlevels, &
      ml_vecspace=ml_vecspace,pre_node=xml_root,bc=bc)
  END IF
END IF
IF(.NOT.ASSOCIATED(pre))THEN
  IF(use_petsc)THEN
    CALL create_petsc_mlpre(pre,Mats,levels,nlevels=nlevels, &
      bc=bc,ml_vecspace=ml_vecspace,stype=stype,nu=nu,df=df)
  ELSE
    CALL create_native_mlpre(pre,Mats,levels,nlevels=nlevels, &
      bc=bc,ml_vecspace=ml_vecspace,stype=stype,nu=nu,df=df)
  END IF
END IF
end subroutine create_mlpre
!------------------------------------------------------------------------------
!> Construct native Multi-Grid preconditioner
!------------------------------------------------------------------------------
subroutine create_native_mlpre(pre,Mats,levels,nlevels,ml_vecspace,bc,stype,df,nu)
class(oft_solver), pointer, intent(out) :: pre !< Preconditioner object
TYPE(oft_matrix_ptr), INTENT(in) :: Mats(:) !< Operator matrices [nlevels]
integer(i4), intent(in) :: levels(:) !< List of level indices [nlevels]
integer(i4), intent(in) :: nlevels !< Number of levels
class(oft_ml_vecspace), target, optional, intent(in) :: ml_vecspace !< Multi-level vectorspace
class(oft_solver_bc), target, optional, intent(in) :: bc !< Bondary condition (optional)
integer(i4), optional, intent(in) :: stype !< Smoother type (optional)
real(r8), optional, intent(in) :: df(:) !< Smoother damping factors [nlevels] (optional)
integer(i4), optional, intent(in) :: nu(:) !< Number of smoother iterations [nlevels] (optional)
integer(i4) :: i,smoother
class(oft_ml_precond), pointer :: this_ml
type(oft_jblock_precond), pointer :: this_jac
type(oft_native_cg_solver), pointer :: this_cg
type(oft_native_gmres_solver), pointer :: this_gmres
type(oft_diag_scale), pointer :: this_diag
DEBUG_STACK_PUSH
!---
smoother=1 ! Default to jacobi
IF(PRESENT(stype))smoother=stype
SELECT CASE(smoother)
  CASE(1)
    IF(.NOT.(PRESENT(df).AND.PRESENT(nu)))THEN
      CALL oft_abort('Jacobi smoother requires (df, nu)!','create_native_mlpre',__FILE__)
    END IF
    IF(oft_debug_print(1))WRITE(*,*)'Creating MG-Jacobi',df,nu
  CASE(2)
    IF(.NOT.PRESENT(nu))THEN
      CALL oft_abort('GMRES smoother requires (nu)!','create_native_mlpre',__FILE__)
    END IF
    IF(oft_debug_print(1))WRITE(*,*)'Creating MG-GMRES',nu
  CASE(3)
    IF(.NOT.PRESENT(nu))THEN
      CALL oft_abort('CG smoother requires (nu)!','create_native_mlpre',__FILE__)
    END IF
    IF(oft_debug_print(1))WRITE(*,*)'Creating MG-CG',nu
  CASE DEFAULT
    CALL oft_abort('Unknown smoother type!','create_native_mlpre',__FILE__)
END SELECT
!---Set smoother
ALLOCATE(oft_ml_precond::pre)
SELECT TYPE(pre)
  TYPE IS(oft_ml_precond)
    this_ml=>pre
  CLASS DEFAULT
    CALL oft_abort('Error in precon allocation!','create_native_mlpre',__FILE__)
END SELECT
!---Setup MG smoother
this_ml%ml_vecspace=>ml_vecspace
this_ml%level=ABS(levels(nlevels))
!---Allocate top-level smoother
SELECT CASE(smoother)
  CASE(1) ! Jacobi
    ALLOCATE(oft_jblock_precond::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.jblock_precond_cast(this_jac,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_jac".','create_native_mlpre',__FILE__)
    this_jac%A=>Mats(nlevels)%M
    IF(PRESENT(bc))this_jac%bc=>bc
    this_jac%df=df(nlevels)
    this_jac%its=nu(nlevels)
  CASE(2) ! FGMRES
    ALLOCATE(oft_native_gmres_solver::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.native_gmres_solver_cast(this_gmres,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_gmres".','create_native_mlpre',__FILE__)
    this_gmres%A=>Mats(nlevels)%M
    IF(PRESENT(bc))this_gmres%bc=>bc
    this_gmres%nrits=nu(nlevels)
    this_gmres%its=nu(nlevels)
    !---
    ALLOCATE(oft_diag_scale::this_gmres%pre)
    IF(.NOT.diag_scale_cast(this_diag,this_gmres%pre)) &
      CALL oft_abort('Failed to allocate "this_diag".','create_native_mlpre',__FILE__)
    this_diag%A=>Mats(nlevels)%M
  CASE(3) ! CG
    ALLOCATE(oft_native_cg_solver::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.native_cg_solver_cast(this_cg,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_cg".','create_native_mlpre',__FILE__)
    this_cg%A=>Mats(nlevels)%M
    IF(PRESENT(bc))this_cg%bc=>bc
    this_cg%its=nu(nlevels)
END SELECT
this_ml%smooth_down=>this_ml%smooth_up
this_ml%symmetric=.TRUE.
!---Build ML preconditioner
DO i=nlevels-1,1,-1
  !---Set smoother
  ALLOCATE(oft_ml_precond::this_ml%base_solve)
  IF(.NOT.ml_precond_cast(this_ml,this_ml%base_solve)) &
    CALL oft_abort('Failed to allocate "this_ml".','create_native_mlpre',__FILE__)
  !---Setup MG smoother
  this_ml%ml_vecspace=>ml_vecspace
  this_ml%level=ABS(levels(i))
  IF(levels(i)<0)CYCLE
  !---Allocate level smoother
  SELECT CASE(smoother)
    CASE(1)
      ALLOCATE(oft_jblock_precond::this_ml%smooth_up)
      !---Setup top-level smoother
      IF(.NOT.jblock_precond_cast(this_jac,this_ml%smooth_up)) &
        CALL oft_abort('Failed to allocate "this_jac".','create_native_mlpre',__FILE__)
      this_jac%A=>Mats(i)%M
      IF(PRESENT(bc))this_jac%bc=>bc
      this_jac%df=df(i)
      this_jac%its=nu(i)
      this_ml%smooth_down=>this_ml%smooth_up
      this_ml%symmetric=.TRUE.
    CASE(2) ! FGMRES
      ALLOCATE(oft_native_gmres_solver::this_ml%smooth_up)
      !---Setup top-level smoother
      IF(.NOT.native_gmres_solver_cast(this_gmres,this_ml%smooth_up)) &
        CALL oft_abort('Failed to allocate "this_gmres".','create_native_mlpre',__FILE__)
      this_gmres%A=>Mats(i)%M
      IF(PRESENT(bc))this_gmres%bc=>bc
      this_gmres%nrits=MIN(20,nu(i))
      this_gmres%its=nu(i)
      !---
      ALLOCATE(oft_diag_scale::this_gmres%pre)
      IF(.NOT.diag_scale_cast(this_diag,this_gmres%pre)) &
        CALL oft_abort('Failed to allocate "this_diag".','create_native_mlpre',__FILE__)
      this_diag%A=>Mats(i)%M
      IF(i>1)THEN
        this_ml%smooth_down=>this_ml%smooth_up
        this_ml%symmetric=.TRUE.
      END IF
    CASE(3) ! CG
      ALLOCATE(oft_native_cg_solver::this_ml%smooth_up)
      !---Setup top-level smoother
      IF(.NOT.native_cg_solver_cast(this_cg,this_ml%smooth_up)) &
        CALL oft_abort('Failed to allocate "this_cg".','create_native_mlpre',__FILE__)
      this_cg%A=>Mats(i)%M
      IF(PRESENT(bc))this_cg%bc=>bc
      this_cg%its=nu(i)
      IF(i>1)THEN
        this_ml%smooth_down=>this_ml%smooth_up
        this_ml%symmetric=.TRUE.
      END IF
  END SELECT
END DO
DEBUG_STACK_POP
end subroutine create_native_mlpre
!------------------------------------------------------------------------------
!> Construct PETSc Multi-Grid preconditioner using native mechanics
!------------------------------------------------------------------------------
subroutine create_petsc_mlpre(pre,Mats,levels,nlevels,ml_vecspace,bc,stype,df,nu)
class(oft_solver), pointer, intent(out) :: pre !< Preconditioner object
TYPE(oft_matrix_ptr), INTENT(in) :: Mats(:) !< Operator matrices [nlevels]
integer(i4), intent(in) :: levels(:) !< List of level indices [nlevels]
integer(i4), intent(in) :: nlevels !< Number of levels
class(oft_ml_vecspace), target, optional, intent(in) :: ml_vecspace !< Multi-level vectorspace
class(oft_solver_bc), target, optional, intent(in) :: bc !< Bondary condition (optional)
integer(i4), optional, intent(in) :: stype !< Smoother type (optional)
real(r8), optional, intent(in) :: df(:) !< Smoother damping factors [nlevels] (optional)
integer(i4), optional, intent(in) :: nu(:) !< Number of smoother iterations [nlevels] (optional)
#ifdef HAVE_PETSC
!---
integer(i4) :: i,smoother
!---
class(oft_ml_precond), pointer :: this_ml
type(oft_petsc_sjacobi_solver), pointer :: this_jac
type(oft_petsc_cg_solver), pointer :: this_cg
type(oft_petsc_gmres_solver), pointer :: this_gmres
type(oft_petsc_diagprecond), pointer :: this_diag
type(oft_petsc_direct_solver), pointer :: this_direct
DEBUG_STACK_PUSH
!---
smoother=1 ! Default to jacobi
IF(PRESENT(stype))smoother=ABS(stype)
SELECT CASE(smoother)
  CASE(1)
    IF(.NOT.(PRESENT(df).AND.PRESENT(nu)))THEN
      CALL oft_abort('Jacobi smoother requires (df, nu)!','create_petsc_mlpre',__FILE__)
    END IF
    IF(oft_debug_print(1))WRITE(*,*)'Creating MG-Jacobi',df,nu
  CASE(2)
    IF(.NOT.PRESENT(nu))THEN
      CALL oft_abort('GMRES smoother requires (nu)!','create_petsc_mlpre',__FILE__)
    END IF
    IF(oft_debug_print(1))WRITE(*,*)'Creating MG-GMRES',nu
  CASE(3)
    IF(.NOT.PRESENT(nu))THEN
      CALL oft_abort('CG smoother requires (nu)!','create_petsc_mlpre',__FILE__)
    END IF
    IF(oft_debug_print(1))WRITE(*,*)'Creating MG-CG',nu
  CASE DEFAULT
    CALL oft_abort('Unknown smoother type!','create_petsc_mlpre',__FILE__)
END SELECT
!---Set smoother
allocate(oft_ml_precond::pre)
SELECT TYPE(pre)
  TYPE IS(oft_ml_precond)
    this_ml=>pre
  CLASS DEFAULT
    CALL oft_abort('Error in precon allocation!','create_petsc_mlpre',__FILE__)
END SELECT
!---Setup MG smoother
this_ml%ml_vecspace=>ml_vecspace
this_ml%level=ABS(levels(nlevels))
IF(PRESENT(bc))this_ml%bc=>bc
!---Allocate top-level smoother
SELECT CASE(smoother)
  CASE(1) ! Jacobi
    ALLOCATE(oft_petsc_sjacobi_solver::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.petsc_sjacobi_solver_cast(this_jac,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_jac".','create_petsc_mlpre',__FILE__)
    this_jac%A=>Mats(nlevels)%M
    this_jac%df=df(nlevels)
    this_jac%its=nu(nlevels)
    IF(PRESENT(bc))this_jac%bc=>bc
  CASE(2) ! FGMRES
    ALLOCATE(oft_petsc_gmres_solver::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.petsc_gmres_solver_cast(this_gmres,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_gmres".','create_petsc_mlpre',__FILE__)
    this_gmres%A=>Mats(nlevels)%M
    this_gmres%nrits=nu(nlevels)
    this_gmres%its=nu(nlevels)
    !---
    ALLOCATE(oft_petsc_diagprecond::this_gmres%pre)
  CASE(3) ! CG
    ALLOCATE(oft_petsc_cg_solver::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.petsc_cg_solver_cast(this_cg,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_cg".','create_petsc_mlpre',__FILE__)
    this_cg%A=>Mats(nlevels)%M
    this_cg%its=nu(nlevels)
    !---
    ALLOCATE(oft_petsc_diagprecond::this_cg%pre)
    IF(.NOT.petsc_diagprecond_cast(this_diag,this_cg%pre)) &
      CALL oft_abort('Failed to allocate "this_diag".','create_petsc_mlpre',__FILE__)
END SELECT
this_ml%smooth_down=>this_ml%smooth_up
this_ml%symmetric=.TRUE.
!---Build ML preconditioner
DO i=nlevels-1,1,-1
  !---Set smoother
  ALLOCATE(oft_ml_precond::this_ml%base_solve)
  IF(.NOT.ml_precond_cast(this_ml,this_ml%base_solve)) &
    CALL oft_abort('Failed to allocate "this_ml".','create_petsc_mlpre',__FILE__)
  !---Setup MG smoother
  this_ml%ml_vecspace=>ml_vecspace
  this_ml%level=ABS(levels(i))
  IF(levels(i)<0)CYCLE
  IF(PRESENT(bc))this_ml%bc=>bc
  IF(i==1.AND.stype<0)THEN
    ALLOCATE(oft_petsc_direct_solver::this_ml%smooth_up)
    !---Setup top-level smoother
    IF(.NOT.petsc_direct_solver_cast(this_direct,this_ml%smooth_up)) &
      CALL oft_abort('Failed to allocate "this_direct".','create_petsc_mlpre',__FILE__)
    this_direct%A=>Mats(i)%M
    this_direct%its=nu(i)
  ELSE
  !---Allocate level smoother
  SELECT CASE(smoother)
    CASE(1)
      ALLOCATE(oft_petsc_sjacobi_solver::this_ml%smooth_up)
      !---Setup top-level smoother
      IF(.NOT.petsc_sjacobi_solver_cast(this_jac,this_ml%smooth_up)) &
        CALL oft_abort('Failed to allocate "this_jac".','create_petsc_mlpre',__FILE__)
      this_jac%A=>Mats(i)%M
      this_jac%df=df(i)
      this_jac%its=nu(i)
      this_ml%smooth_down=>this_ml%smooth_up
      this_ml%symmetric=.TRUE.
      IF(PRESENT(bc))this_jac%bc=>bc
    CASE(2) ! FGMRES
      ALLOCATE(oft_petsc_gmres_solver::this_ml%smooth_up)
      !---Setup top-level smoother
      IF(.NOT.petsc_gmres_solver_cast(this_gmres,this_ml%smooth_up)) &
        CALL oft_abort('Failed to allocate "this_gmres".','create_petsc_mlpre',__FILE__)
      this_gmres%A=>Mats(i)%M
      this_gmres%nrits=MIN(20,nu(i))
      this_gmres%its=nu(i)
      !---
      ALLOCATE(oft_petsc_diagprecond::this_gmres%pre)
      IF(i>1)THEN
        this_ml%smooth_down=>this_ml%smooth_up
        this_ml%symmetric=.TRUE.
      END IF
    CASE(3) ! CG
      ALLOCATE(oft_petsc_cg_solver::this_ml%smooth_up)
      !---Setup top-level smoother
      IF(.NOT.petsc_cg_solver_cast(this_cg,this_ml%smooth_up)) &
        CALL oft_abort('Failed to allocate "this_cg".','create_petsc_mlpre',__FILE__)
      this_cg%A=>Mats(i)%M
      this_cg%its=nu(i)
      !---
      ALLOCATE(oft_petsc_diagprecond::this_cg%pre)
      IF(.NOT.petsc_diagprecond_cast(this_diag,this_cg%pre)) &
        CALL oft_abort('Failed to allocate "this_diag".','create_petsc_mlpre',__FILE__)
      IF(i>1)THEN
        this_ml%smooth_down=>this_ml%smooth_up
        this_ml%symmetric=.TRUE.
      END IF
  END SELECT
  END IF
END DO
DEBUG_STACK_POP
#else
CALL oft_abort("Not compiled with PETSc", "create_petsc_mlpre", __FILE__)
#endif
end subroutine create_petsc_mlpre
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_native_solver(solver,solver_type)
CLASS(oft_solver), POINTER, INTENT(out) :: solver
CHARACTER(LEN=*), INTENT(in) :: solver_type
DEBUG_STACK_PUSH
SELECT CASE(TRIM(solver_type))
  CASE("cg")
    ALLOCATE(oft_native_cg_solver::solver)
  CASE("gmres")
    ALLOCATE(oft_native_gmres_solver::solver)
  CASE("sjacobi")
    ALLOCATE(oft_jblock_precond::solver)
  CASE("lu")
    ALLOCATE(oft_lusolver::solver)
  CASE("ilu")
    ALLOCATE(oft_ilusolver::solver)
  CASE DEFAULT
    CALL oft_abort("Invalid solver type.","create_native_solver",__FILE__)
END SELECT
DEBUG_STACK_POP
end subroutine create_native_solver
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_petsc_solver(solver,solver_type)
CLASS(oft_solver), POINTER, INTENT(out) :: solver
CHARACTER(LEN=*), INTENT(in) :: solver_type
#ifdef HAVE_PETSC
DEBUG_STACK_PUSH
SELECT CASE(TRIM(solver_type))
  CASE("cg")
    ALLOCATE(oft_petsc_cg_solver::solver)
  CASE("gmres")
    ALLOCATE(oft_petsc_gmres_solver::solver)
  CASE("sjacobi")
    ALLOCATE(oft_petsc_sjacobi_solver::solver)
  CASE("lu")
    ALLOCATE(oft_petsc_direct_solver::solver)
  CASE("ilu")
    ALLOCATE(oft_petsc_direct_solver::solver)
    !---Default to an incomplete factorization (can be overridden by `type`/`package` in XML)
    SELECT TYPE(solver)
      TYPE IS(oft_petsc_direct_solver)
        solver%pre_factor%type='ilu'
        solver%pre_factor%package='petsc'
    END SELECT
  CASE DEFAULT
    CALL oft_abort("Invalid solver type.","create_petsc_solver",__FILE__)
END SELECT
DEBUG_STACK_POP
#else
  CALL oft_abort("Not compiled with PETSc", "create_petsc_solver", __FILE__)
#endif
end subroutine create_petsc_solver
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_cg_solver(solver,force_native)
CLASS(oft_solver), POINTER, INTENT(out) :: solver
LOGICAL, OPTIONAL, INTENT(in) :: force_native
LOGICAL :: native_solver
DEBUG_STACK_PUSH
native_solver=.FALSE.
IF(PRESENT(force_native))native_solver=force_native
IF(use_petsc.AND.(.NOT.native_solver))THEN
  CALL create_petsc_solver(solver,"cg")
ELSE
  CALL create_native_solver(solver,"cg")
END IF
DEBUG_STACK_POP
end subroutine create_cg_solver
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_gmres_solver(solver,nrits,force_native)
CLASS(oft_solver), POINTER, INTENT(out) :: solver
INTEGER(i4), OPTIONAL, INTENT(in) :: nrits
LOGICAL, OPTIONAL, INTENT(in) :: force_native
LOGICAL :: native_solver
DEBUG_STACK_PUSH
native_solver=.FALSE.
IF(PRESENT(force_native))native_solver=force_native
IF(use_petsc.AND.(.NOT.native_solver))THEN
#ifdef HAVE_PETSC
  ALLOCATE(oft_petsc_gmres_solver::solver)
  IF(PRESENT(nrits))THEN
    SELECT TYPE(this=>solver)
      CLASS IS(oft_petsc_gmres_solver)
        this%nrits=nrits
    END SELECT
  END IF
#endif
ELSE
  ALLOCATE(oft_native_gmres_solver::solver)
  IF(PRESENT(nrits))THEN
    SELECT TYPE(this=>solver)
      CLASS IS(oft_native_gmres_solver)
        this%nrits=nrits
    END SELECT
  END IF
END IF
DEBUG_STACK_POP
end subroutine create_gmres_solver
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
RECURSIVE SUBROUTINE create_solver_xml(solver,solver_node,level)
CLASS(oft_solver), POINTER, INTENT(out) :: solver
TYPE(xml_node), INTENT(in) :: solver_node
INTEGER(i4), OPTIONAL, INTENT(in) :: level
!---
INTEGER(i4) :: nread,nnodes,ierr
TYPE(xml_node) :: pre_node
!---
integer(i4) :: i,val_level
CHARACTER(LEN=:), ALLOCATABLE :: solver_type
LOGICAL :: force_native,native_solver,petsc_solver
DEBUG_STACK_PUSH
val_level=1
IF(PRESENT(level))val_level=level
native_solver=.FALSE.
!---
CALL xml_read_attribute(solver_node,"type",solver_type,iostat=ierr)
IF(ierr/=0)CALL oft_xml_abort("Error reading solver type.","create_solver_xml",__FILE__)
IF(oft_debug_print(2))WRITE(*,*)'Found solver: ',solver_type
force_native=.FALSE.
IF(xml_hasAttribute(solver_node,"native"))THEN
  CALL xml_read_attribute(solver_node,"native",force_native,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading `native` attribute.","create_solver_xml",__FILE__)
  ! force_native=((temp_string(1:1)=='t').OR.(temp_string(1:1)=='T'))
END IF
!---
petsc_solver=use_petsc.AND.(.NOT.force_native)
SELECT CASE(solver_type)
  CASE("cg")
    IF(petsc_solver)THEN
      CALL create_petsc_solver(solver,"cg")
    ELSE
      CALL create_native_solver(solver,"cg")
      native_solver=.TRUE.
    END IF
  CASE("gmres")
    IF(petsc_solver)THEN
      CALL create_petsc_solver(solver,"gmres")
    ELSE
      CALL create_native_solver(solver,"gmres")
      native_solver=.TRUE.
    END IF
  CASE("sjacobi")
    IF(petsc_solver)THEN
      CALL create_petsc_solver(solver,"sjacobi")
    ELSE
      CALL create_native_solver(solver,"sjacobi")
      native_solver=.TRUE.
    END IF
  CASE("block_jacobi")
    IF(use_petsc)THEN
      CALL create_petsc_pre(solver,"block_jacobi")
    ELSE
      CALL create_native_pre(solver,"block_jacobi")
      native_solver=.TRUE.
    END IF
  CASE("add_schwarz")
    IF(use_petsc)THEN
      CALL create_petsc_pre(solver,"add_schwarz")
    ELSE
      CALL create_native_pre(solver,"add_schwarz")
      native_solver=.TRUE.
    END IF
  CASE("lu")
    IF(use_petsc)THEN
      CALL create_petsc_solver(solver,"lu")
    ELSE
      CALL create_native_solver(solver,"lu")
      native_solver=.TRUE.
    END IF
  CASE("ilu")
    IF(use_petsc)THEN
      CALL create_petsc_solver(solver,"ilu")
    ELSE
      CALL create_native_solver(solver,"ilu")
      native_solver=.TRUE.
    END IF
  CASE DEFAULT
    CALL oft_abort("Invalid solver type.","create_solver_xml",__FILE__)
END SELECT
DEALLOCATE(solver_type)
!---
CALL solver%setup_from_xml(solver_node,val_level)
!---
CALL xml_get_element(solver_node,"pre",pre_node,ierr)
IF(ierr==0)THEN
  CALL create_pre_xml(solver%pre,pre_node,native_solver,val_level)
ELSE
  CALL xml_get_element(solver_node,"solver",pre_node,ierr)
  IF(ierr==0)THEN
    CALL create_solver_xml(solver%pre,pre_node,val_level)
  END IF
END IF
DEBUG_STACK_POP
end subroutine create_solver_xml
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_native_pre(pre,pre_type)
CLASS(oft_solver), POINTER, INTENT(out) :: pre
CHARACTER(LEN=*), INTENT(in) :: pre_type
DEBUG_STACK_PUSH
SELECT CASE(TRIM(pre_type))
  CASE("jacobi")
    ALLOCATE(oft_diag_scale::pre)
  CASE("block_jacobi")
    ALLOCATE(oft_bjprecond::pre)
  CASE("add_schwarz")
    ALLOCATE(oft_schwarz_precond::pre)
  CASE("lu")
    ALLOCATE(oft_lusolver::pre)
  CASE("ilu")
    ALLOCATE(oft_ilusolver::pre)
  CASE DEFAULT
    CALL oft_abort("Invalid preconditioner type.","create_native_pre",__FILE__)
END SELECT
DEBUG_STACK_POP
end subroutine create_native_pre
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_petsc_pre(pre,pre_type)
CLASS(oft_solver), POINTER, INTENT(out) :: pre
CHARACTER(LEN=*), INTENT(in) :: pre_type
#ifdef HAVE_PETSC
DEBUG_STACK_PUSH
SELECT CASE(TRIM(pre_type))
  CASE("jacobi")
    ALLOCATE(oft_petsc_diagprecond::pre)
  CASE("block_jacobi")
    ALLOCATE(oft_petsc_asprecond::pre)
    SELECT TYPE(this=>pre)
      CLASS IS(oft_petsc_asprecond)
        this%overlap=0
    END SELECT
  CASE("add_schwarz")
    ALLOCATE(oft_petsc_asprecond::pre)
  CASE("lu")
    ALLOCATE(oft_petsc_luprecond::pre)
  CASE("ilu")
    ALLOCATE(oft_petsc_iluprecond::pre)
  CASE DEFAULT
    CALL oft_abort("Invalid preconditioner type.","create_petsc_pre",__FILE__)
END SELECT
DEBUG_STACK_POP
#else
  CALL oft_abort("Not compiled with PETSc", "create_petsc_pre", __FILE__)
#endif
end subroutine create_petsc_pre
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_diag_pre(pre)
CLASS(oft_solver), POINTER, INTENT(out) :: pre
LOGICAL :: native_solver
DEBUG_STACK_PUSH
IF(use_petsc)THEN
  CALL create_petsc_pre(pre,"jacobi")
ELSE
  CALL create_native_pre(pre,"jacobi")
END IF
DEBUG_STACK_POP
end subroutine create_diag_pre
!------------------------------------------------------------------------------
!> Create ILU(0) preconditioner (native or MKL)
!------------------------------------------------------------------------------
SUBROUTINE create_ilu_pre(pre)
CLASS(oft_solver), POINTER, INTENT(out) :: pre
LOGICAL :: native_solver
DEBUG_STACK_PUSH
IF(use_petsc)THEN
  CALL create_petsc_pre(pre,"ilu")
ELSE
  CALL create_native_pre(pre,"ilu")
END IF
DEBUG_STACK_POP
end subroutine create_ilu_pre
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE create_bjacobi_pre(pre,nlocal)
CLASS(oft_solver), POINTER, INTENT(out) :: pre
INTEGER(i4), INTENT(in) :: nlocal
DEBUG_STACK_PUSH
IF(use_petsc)THEN
#ifdef HAVE_PETSC
  ALLOCATE(oft_petsc_asprecond::pre)
  SELECT TYPE(this=>pre)
    CLASS IS(oft_petsc_asprecond)
      this%overlap=0
      this%n_local=nlocal
  END SELECT
#endif
ELSE
  ALLOCATE(oft_bjprecond::pre)
  SELECT TYPE(this=>pre)
    CLASS IS(oft_bjprecond)
      this%nlocal=nlocal
  END SELECT
  ALLOCATE(oft_lusolver::pre%pre)
END IF
DEBUG_STACK_POP
end subroutine create_bjacobi_pre
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
RECURSIVE SUBROUTINE create_pre_xml(pre,pre_node,native_solver,level)
CLASS(oft_solver), POINTER, INTENT(out) :: pre
TYPE(xml_node), INTENT(in) :: pre_node
LOGICAL, INTENT(in) :: native_solver
INTEGER(i4), OPTIONAL, INTENT(in) :: level
!---
INTEGER(i4) :: nread,nnodes,ierr
TYPE(xml_node) :: solver_node
!---
integer(i4) :: i,val_level,smoother
logical :: switch
CHARACTER(LEN=:), ALLOCATABLE :: pre_type
DEBUG_STACK_PUSH
val_level=1
IF(PRESENT(level))val_level=level
!---
CALL xml_read_attribute(pre_node,"type",pre_type,iostat=ierr)
IF(ierr/=0)CALL oft_xml_abort("Error reading preconditioner type.","create_pre_xml",__FILE__)
IF(oft_debug_print(2))WRITE(*,*)'Found preconditioner: ',pre_type
!---
SELECT CASE(pre_type)
  CASE("jacobi")
    IF(use_petsc)THEN
      CALL create_petsc_pre(pre,"jacobi")
    ELSE
      CALL create_native_pre(pre,"jacobi")
    END IF
  CASE("block_jacobi")
    IF(use_petsc)THEN
      CALL create_petsc_pre(pre,"block_jacobi")
    ELSE
      CALL create_native_pre(pre,"block_jacobi")
    END IF
  CASE("add_schwarz")
    IF(use_petsc)THEN
      CALL create_petsc_pre(pre,"add_schwarz")
    ELSE
      CALL create_native_pre(pre,"add_schwarz")
    END IF
  CASE("lu")
    IF(use_petsc)THEN
      IF(native_solver)THEN
        CALL oft_abort("LU precon requires PETSc parent solver.","create_pre_xml",__FILE__)
      END IF
      CALL create_petsc_pre(pre,"lu")
    ELSE
      CALL create_native_pre(pre,"lu")
    END IF
  CASE("ilu")
    IF(use_petsc)THEN
      IF(native_solver)THEN
        CALL oft_abort("ILU precon requires PETSc parent solver.","create_pre_xml",__FILE__)
      END IF
      CALL create_petsc_pre(pre,"ilu")
    ELSE
      CALL create_native_pre(pre,"ilu")
    END IF
  CASE DEFAULT
    CALL oft_abort("Invalid precon type.","create_pre_xml",__FILE__)
END SELECT
DEALLOCATE(pre_type)
!---
CALL pre%setup_from_xml(pre_node,val_level)
!---
CALL xml_get_element(pre_node,"solver",solver_node,ierr)
IF(ierr==0)THEN
  CALL create_solver_xml(pre%pre,solver_node,val_level)
ELSE
  CALL xml_get_element(pre_node,"pre",solver_node,ierr)
  IF(ierr==0)THEN
    CALL create_pre_xml(pre%pre,solver_node,native_solver,val_level)
  END IF
END IF
DEBUG_STACK_POP
end subroutine create_pre_xml
!------------------------------------------------------------------------------
!> Construct PETSc Multi-Grid preconditioner using native mechanics
!------------------------------------------------------------------------------
subroutine create_ml_xml(pre,Mats,levels,nlevels,ml_vecspace,pre_node,bc)
class(oft_solver), pointer, intent(out) :: pre !< Preconditioner object
TYPE(oft_matrix_ptr), INTENT(in) :: Mats(:) !< Operator matrices [nlevels]
integer(i4), intent(in) :: levels(:) !< List of level indices [nlevels]
integer(i4), intent(in) :: nlevels !< Number of levels
class(oft_ml_vecspace), target, intent(in) :: ml_vecspace !< Multi-level vectorspace
TYPE(xml_node), INTENT(in) :: pre_node !< Preconditioner XML element
class(oft_solver_bc), target, optional, intent(in) :: bc !< Boundary condition (optional)
!---
integer(i4) :: i,ierr,nnodes
class(oft_ml_precond), pointer :: this_ml
LOGICAL :: symmetric,up_present,down_present,coarse_present
CHARACTER(LEN=:), ALLOCATABLE :: dir_type
TYPE(xml_node) :: up_node,down_node,coarse_node,solver_node,tmp_node
TYPE(xml_node), POINTER :: current_node
TYPE(xml_nodelist) :: current_nodes
DEBUG_STACK_PUSH
!---
symmetric=.FALSE.
up_present=.FALSE.
down_present=.FALSE.
coarse_present=.FALSE.
IF(oft_debug_print(1))WRITE(*,*)'Creating MG smoother'
!---
CALL xml_get_element(pre_node,"smoother",current_nodes,ierr)
IF(current_nodes%n==0)CALL oft_abort("Object contains no smoother definitions.","create_ml_xml",__FILE__)
DO i=1,current_nodes%n
  current_node=>current_nodes%nodes(i)
  CALL xml_read_attribute(current_node,"direction",dir_type,iostat=ierr)
  IF(ierr/=0)CALL oft_xml_abort("Error reading direction attribute.","create_ml_xml",__FILE__)
  IF(oft_debug_print(2))WRITE(*,*)'Found smoother: ',dir_type
  SELECT CASE(dir_type)
    CASE("up")
      up_present=.TRUE.
      CALL xml_get_element(current_node,"solver",up_node,ierr)
    CASE("down")
      down_present=.TRUE.
      CALL xml_get_element(current_node,"solver",down_node,ierr)
    CASE("both")
      symmetric=.TRUE.
      up_present=.TRUE.
      CALL xml_get_element(current_node,"solver",up_node,ierr)
      EXIT
    CASE DEFAULT
      CALL oft_abort("Invalid smoother direction.","create_ml_xml",__FILE__)
  END SELECT
  DEALLOCATE(dir_type)
END DO
IF(ASSOCIATED(current_nodes%nodes))DEALLOCATE(current_nodes%nodes)
!---
CALL xml_get_element(pre_node,"coarse",tmp_node,ierr)
IF(ierr==0)THEN
  IF(oft_debug_print(2))WRITE(*,*)'Found coarse solver'
  coarse_present=.TRUE.
  CALL xml_get_element(tmp_node,"solver",coarse_node,ierr)
END IF
!---Set smoother
ALLOCATE(oft_ml_precond::pre)
SELECT TYPE(pre)
  TYPE IS(oft_ml_precond)
    this_ml=>pre
    CALL xml_read_attribute(pre_node,"report",pre%report_err,iostat=ierr)
  CLASS DEFAULT
    CALL oft_abort('Error in precon allocation!','create_petsc_mlpre',__FILE__)
END SELECT
!---Setup MG smoother
this_ml%ml_vecspace=>ml_vecspace
this_ml%level=ABS(levels(nlevels))
IF(PRESENT(bc))this_ml%bc=>bc
!---Allocate top-level smoother
IF(up_present)THEN
  CALL create_solver_xml(this_ml%smooth_up,up_node,this_ml%level)
  this_ml%smooth_up%A=>Mats(nlevels)%M
  IF(PRESENT(bc))this_ml%smooth_up%bc=>bc
  IF(ASSOCIATED(this_ml%smooth_up%pre))this_ml%smooth_up%pre%A=>Mats(nlevels)%M
END IF
IF(down_present)THEN
  CALL create_solver_xml(this_ml%smooth_down,down_node,this_ml%level)
  this_ml%smooth_down%A=>Mats(nlevels)%M
  IF(PRESENT(bc))this_ml%smooth_down%bc=>bc
  IF(ASSOCIATED(this_ml%smooth_down%pre))this_ml%smooth_down%pre%A=>Mats(nlevels)%M
END IF
IF(symmetric)THEN
  this_ml%symmetric=.TRUE.
  this_ml%smooth_down=>this_ml%smooth_up
END IF
!---Build ML preconditioner
DO i=nlevels-1,1,-1
  !---Set smoother
  ALLOCATE(oft_ml_precond::this_ml%base_solve)
  IF(.NOT.ml_precond_cast(this_ml,this_ml%base_solve)) &
    CALL oft_abort('Failed to allocate "this_ml".','create_petsc_mlpre',__FILE__)
  !---Setup MG smoother
  this_ml%ml_vecspace=>ml_vecspace
  this_ml%level=ABS(levels(i))
  IF(levels(i)<0)CYCLE
  IF(i==1.AND.coarse_present)THEN
    CALL create_solver_xml(this_ml%smooth_up,coarse_node,this_ml%level)
    this_ml%smooth_up%A=>Mats(i)%M
    IF(PRESENT(bc))this_ml%smooth_up%bc=>bc
    IF(ASSOCIATED(this_ml%smooth_up%pre))this_ml%smooth_up%pre%A=>Mats(i)%M
  ELSE
    IF(up_present)THEN
      CALL create_solver_xml(this_ml%smooth_up,up_node,this_ml%level)
      this_ml%smooth_up%A=>Mats(i)%M
      IF(PRESENT(bc))this_ml%smooth_up%bc=>bc
      IF(ASSOCIATED(this_ml%smooth_up%pre))this_ml%smooth_up%pre%A=>Mats(i)%M
    END IF
    IF(down_present)THEN
      CALL create_solver_xml(this_ml%smooth_down,down_node,this_ml%level)
      this_ml%smooth_down%A=>Mats(i)%M
      IF(PRESENT(bc))this_ml%smooth_down%bc=>bc
      IF(ASSOCIATED(this_ml%smooth_down%pre))this_ml%smooth_down%pre%A=>Mats(i)%M
    END IF
    IF(symmetric)THEN
      this_ml%symmetric=.TRUE.
      this_ml%smooth_down=>this_ml%smooth_up
    END IF
  END IF
END DO
DEBUG_STACK_POP
end subroutine create_ml_xml
END MODULE oft_solver_utils
