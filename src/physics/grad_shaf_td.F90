!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_gs_td.F90
!
!> Time-dependent G-S equilibria
!!
!! @authors Chris Hansen
!! @date May 2023
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE oft_gs_td
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
USE oft_base
USE oft_sort, ONLY: sort_array, search_array
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell
USE oft_mesh_local_util, ONLY: mesh_local_findedge
USE oft_quadrature, ONLY: oft_quad_type
USE oft_gauss_quadrature, ONLY: set_quad_1d
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_graph, oft_graph_ptr, oft_vector_ptr
USE oft_la_utils, ONLY: create_matrix, graph_add_dense_blocks, graph_add_full_col
USE oft_solver_base, ONLY: oft_solver
USE oft_deriv_matrices, ONLY: oft_noop_matrix, oft_mf_matrix
USE oft_native_la, ONLY: oft_native_matrix, oft_native_pattern, native_pattern_release
USE oft_native_solvers, ONLY: oft_nksolver, oft_native_gmres_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE oft_lu, ONLY: oft_lusolver
#ifdef HAVE_ARPACK
USE oft_arpack, ONLY: oft_iram_eigsolver
#endif
USE fem_utils, ONLY: bfem_map_flag
USE oft_lag_basis, ONLY: oft_blag_geval, oft_blag_eval, oft_blag_npos, &
  oft_scalar_bfem
USE oft_blag_operators, ONLY: oft_lag_brinterp, oft_lag_bginterp
USE oft_lu, ONLY: lapack_matinv
USE axi_green, ONLY: green
USE oft_gs, ONLY: gs_epsilon, flux_func, gs_factory, gs_equil, gs_update_bounds, &
    gs_test_bounds, gs_mat_create, compute_bcmat, set_bcmat, build_dels, &
    gs_plasma_rule_setup, gs_plasma_cell_quad, gs_plasma_cell_lcfs_quad, gs_iron_mu, &
    gs_coil_source_set, gs_vacuum_solve
USE mhd_utils, ONLY: mu0
IMPLICIT NONE
#include "local.h"
integer(i4), parameter :: maxextrap = 2
!---Status of the target equations in a static residual evaluation (see static_param_solve)
integer(i4), parameter, public :: static_eval_ok = 0 !< Target equations solved
integer(i4), parameter, public :: static_eval_singular = 1 !< Singular equations for the scale factors and VSC current
integer(i4), parameter, public :: static_eval_fit = 2 !< Coil current fit failed
integer(i4), parameter, public :: static_eval_nonfinite = 3 !< Non-finite scale factor or coil current
real(r8), parameter :: static_eval_invalid = 1.d60 !< Residual value returned if the target equations cannot be solved
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: oft_tmaker_td_mfop
    real(r8) :: dt = 1.E-3_r8 !< Time step size [s]
    real(r8) :: f_scale = 1.d0 !< Scale factor for \f$ F*F' \f$ term
    real(r8) :: p_scale = 1.d0 !< Scale factor for \f$ P' \f$ term
    real(r8) :: ip = 0.d0 !< Plasma current at present step
    real(r8) :: estored = 0.d0 !< Stored energy at present step
    real(r8) :: ip_target = -1.d0 !< Target plasma current
    real(r8) :: ip_ratio_target = -1.d0 !< Ip ratio target
    logical :: static = .FALSE. !< Static solve with the targets of @ref oft_gs::gs_solve "gs_solve" (see @ref static_setup_mfop)
    logical :: fit_coils = .FALSE. !< Set coil currents from the shape target fit (static solves only)
    logical :: soft = .FALSE. !< Global targets are soft constraints in the target fit (static solves only)
    integer(i4) :: p_con = 0 !< Pressure scale constraint (static solves only): 0 fixed, 1 R0, 2 Dflux, 3 Stored energy, 4 Axis pressure, 5 Ip ratio
    integer(i4) :: soft_saddle = 0 !< Index of saddle target added for soft R0/Z0 targets (static solves only)
    real(r8) :: R0_target = -1.d0 !< Magnetic axis radial target in use (static solves only)
    real(r8) :: Z0_target = -1.d99 !< Magnetic axis vertical target in use (static solves only)
    real(r8) :: f_fixed = 0.d0 !< \f$ F*F' \f$ scale without a current target (static solves only)
    real(r8) :: p_fixed = 0.d0 !< \f$ P' \f$ scale without a pressure target (static solves only)
    real(r8) :: vcont_set = 0.d0 !< VSC current set by the targets (static solves only; added to the initial VSC current without shape targets)
    integer(i4) :: eval_status = static_eval_ok !< Status of the target equations in the last evaluation (static solves only)
    logical :: dflux_met = .TRUE. !< Diamagnetic flux target reached in the last evaluation (static solves only)
    real(r8), pointer, dimension(:) :: coil_target => NULL() !< Coil currents set by the targets (static solves only)
    real(r8), pointer, dimension(:,:) :: saddle_save => NULL() !< Saddle targets before adding the soft R0/Z0 target
    CLASS(oft_vector), POINTER :: psi_bc => NULL() !< Flux from fixed boundary values (static, fixed-boundary R0/Z0 targets)
    CLASS(oft_vector), POINTER :: psi_vcont => NULL() !< Flux of unit VSC current (static solves only)
    CLASS(oft_vector), POINTER :: rhs_bc => NULL() !< Fixed boundary values of the flux (static iron solves with psi_bc)
    logical :: iron = .FALSE. !< Iron permeability set from the present flux (static solves only, see @ref static_iron_refresh)
    logical :: iron_frozen = .FALSE. !< Keep the G-S operator and coil fluxes of the targets in this evaluation (Jacobian products of static iron solves)
    integer(i4) :: niron_refresh = 0 !< Number of rebuilds of the G-S operator and coil fluxes for new iron permeabilities
    real(r8), pointer, dimension(:) :: mu0_cell => NULL() !< Permeability of each cell in the vacuum operator (static iron solves)
    real(r8), pointer, dimension(:) :: iron_mu => NULL() !< Permeability of each region in the G-S operator and fit coil fluxes (static iron solves)
    TYPE(oft_vector_ptr), pointer, dimension(:) :: psi_fit => NULL() !< Coil fluxes for the present iron permeability, used by the targets (static iron solves)
    TYPE(oft_vector_ptr), pointer, dimension(:) :: coil_src => NULL() !< Source of unit current in each coil (static iron solves)
    logical :: iron_cols_set = .FALSE. !< Add the permeability columns (`iron_cols`) in Jacobian products (static iron solves)
    integer(i4), pointer, dimension(:) :: iron_regs => NULL() !< Iron region indices (static iron solves)
    TYPE(oft_vector_ptr), pointer, dimension(:) :: iron_cols => NULL() !< Change of the residual with the permeability of each iron region used by the targets (static iron solves)
    real(8), pointer, dimension(:) :: eta_reg => NULL() !< Resistivity by region
    CLASS(flux_func), POINTER :: F => NULL() !< Flux function for \f$ F*F' \f$ term
    CLASS(flux_func), POINTER :: P => NULL() !< Flux function for \f$ P' \f$ term
    TYPE(gs_factory), POINTER :: gs_device => NULL() !< Factory/device object
    TYPE(gs_equil), POINTER :: gs_equil => NULL() !< Equilibrium object
    CLASS(oft_matrix), POINTER :: vac_op => NULL() !< Vacuum time-advance operator
contains
    !> Setup operator, allocating internal storage
    procedure :: setup => setup_mfop
    !> Update operator with new targets, etc.
    procedure :: update => update_mfop
    !> Delete operator, deallocating internal storage
    procedure :: delete => delete_mfop
    !> Apply operator
    procedure :: apply_real => apply_mfop
    !
    ! procedure :: update_lims => update_lims
end type oft_tmaker_td_mfop
!---------------------------------------------------------------------------------
!> Residual for the matrix-free Jacobian of a static iron solve
!!
!! Evaluates the residual (@ref apply_mfop) without rebuilding the G-S operator and the coil fluxes used by the
!! targets for the permeability of the evaluation point (see @ref static_iron_refresh), which keeps their values
!! at the last residual evaluation by the Newton solver (the linearization point). The change of the G-S operator
!! in the flux rows (@ref static_iron_apply) still uses the permeability of the evaluation point, and the change of
!! the targets with the permeability is added from the columns computed in @ref static_iron_rebase.
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: oft_tmaker_td_jfop
    TYPE(oft_tmaker_td_mfop), POINTER :: mfop => NULL() !< Residual operator
contains
    !> Apply operator
    procedure :: apply_real => apply_jfop
end type oft_tmaker_td_jfop
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: tMaker_td_mat
    integer(4), pointer, dimension(:) :: lim_nodes => NULL() !< List of nodes defining limiter flux
    integer(4), pointer, dimension(:) :: ax_nodes => NULL() !< List of nodes defining O-point flux
    real(8), pointer, dimension(:,:) :: lim_vals => NULL() !< Basis function values for limiter nodes
    real(8), pointer, dimension(:,:) :: ax_vals => NULL() !< Basis function values for O-point nodes
    class(oft_matrix), pointer :: mat => NULL() !< Plasma contribution to the Jacobian (FE space only)
    type(oft_tmaker_td_mfop), pointer :: mfop => NULL() !< Time-advance operator (provides vacuum operator and coils)
contains
    !> Apply the operator
    procedure :: apply_real => apply_gs_mat
    !> Delete operator, deallocating internal storage
    procedure :: delete => delete_gs_mat
end type tMaker_td_mat
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: eig_wrapper
    class(oft_matrix), pointer :: rhs_mat => NULL() !< Needs Docs
    class(oft_solver), pointer :: lhs_inv => NULL() !< Needs Docs
contains
    !> Apply the operator
    procedure :: apply_real => apply_wrap
end type eig_wrapper
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
type :: oft_tmaker_td
    CLASS(oft_vector), POINTER :: rhs => NULL() !< Temporary RHS vector
    CLASS(oft_vector), POINTER :: psi_sol => NULL() !< Current solution vector
    CLASS(oft_vector), POINTER :: psi_tmp => NULL() !< Temporary storage vector
    CLASS(oft_vector), POINTER :: tmp_vec => NULL() !< Temporary storage vector
    TYPE(oft_tmaker_td_mfop), POINTER :: mfop => NULL() !< Time-advance operator
    TYPE(oft_mf_matrix), POINTER :: mfmat => NULL() !< Matrix free Jacobian operator
    TYPE(oft_tmaker_td_jfop), POINTER :: jfop => NULL() !< Residual for the Jacobian of static iron solves
    TYPE(tMaker_td_mat), POINTER :: adv_op => NULL() !< Preconditioner operator
    type(oft_native_gmres_solver), POINTER :: mf_solver => NULL() !< Outer linear solver
    type(oft_native_gmres_solver), POINTER :: pre_solver => NULL() !< Full preconditioner
    TYPE(oft_lusolver), POINTER :: vac_pre => NULL() !< Preconditioner using vacuum operator
    type(oft_nksolver) :: nksolver !< Newton-Krylov solver for time-advance
    integer(i4) :: nextrap !< Needs Docs
    real(r8), allocatable, dimension(:) :: extrapt !< Needs Docs
    type(oft_vector_ptr), allocatable, dimension(:) :: extrap_fields !< Needs Docs
    real(8) :: mfop_time !< Needs Docs
contains
    !> Apply the matrix
    procedure :: setup => setup_gs_td
    !> Needs Docs
    procedure :: delete => delete_gs_td
    !> Needs Docs
    procedure :: step => step_gs_td
end type oft_tmaker_td
TYPE(oft_tmaker_td), POINTER :: active_tMaker_td => NULL()
!$omp threadprivate(active_tMaker_td)
CONTAINS
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine setup_gs_td(self,eq_in,dt,lin_tol,nl_tol,pre_plasma,static_targets)
class(oft_tmaker_td), intent(inout) :: self !< NL operator object
TYPE(gs_equil), TARGET, INTENT(inout) :: eq_in !< Needs Docs
REAL(8), INTENT(in) :: dt !< Needs Docs
REAL(8), INTENT(in) :: lin_tol !< Needs Docs
REAL(8), INTENT(in) :: nl_tol !< Needs Docs
LOGICAL, INTENT(in) :: pre_plasma !< Needs Docs
!> Solve the static equilibrium with the targets of @ref oft_gs::gs_solve "gs_solve" (default: .FALSE., see
!! @ref static_setup_mfop). Only for a static solve (single step without conductors or Vcoils).
LOGICAL, OPTIONAL, INTENT(in) :: static_targets
INTEGER(4) :: i,j,k,ierr,io_unit,npts,iostat
LOGICAL :: file_exists
LOGICAL, ALLOCATABLE, DIMENSION(:) :: vel_bc
REAL(8) :: err_tmp,ip_target,p_scale,f_scale,time_val,pt(2)
REAL(8), ALLOCATABLE, DIMENSION(:) :: np_count,res_in
REAL(8), ALLOCATABLE, DIMENSION(:,:) :: pts
REAL(8), POINTER, DIMENSION(:) :: vals_out,vals2,rhs_tmp
CLASS(oft_vector), POINTER :: psi_tmp
!---
IF(ASSOCIATED(self%mfop))CALL self%delete()
!------------------------------------------------------------------------------
! Create operator
!------------------------------------------------------------------------------
ALLOCATE(self%mfop)
self%mfop%dt=dt
CALL self%mfop%setup(eq_in)
IF(PRESENT(static_targets))THEN
    IF(static_targets)CALL static_setup_mfop(self%mfop)
END IF
!------------------------------------------------------------------------------
! Create Solver fields
!------------------------------------------------------------------------------
NULLIFY(vals_out,psi_tmp)
call eq_in%device%fe_rep%vec_create(psi_tmp)
IF(eq_in%device%ncoils>0)THEN
    call eq_in%device%aug_vec%new(self%psi_sol)
    call eq_in%device%aug_vec%new(self%rhs)
    call eq_in%device%aug_vec%new(self%psi_tmp)
    call eq_in%device%aug_vec%new(self%tmp_vec)
    !---
    call psi_tmp%add(0.d0,1.d0,eq_in%psi)
    CALL self%psi_sol%get_local(vals_out,2)
    eq_in%coil_currs = eq_in%coil_currs + eq_in%device%coil_vcont*eq_in%vcontrol_val
    eq_in%vcontrol_val=0.d0
    DO i=1,eq_in%device%ncoils
        CALL psi_tmp%add(1.d0,-eq_in%coil_currs(i),eq_in%device%psi_coil(i)%f)
        vals_out(i)=eq_in%coil_currs(i)
    END DO
    CALL self%psi_sol%restore_local(vals_out,2)
    DEALLOCATE(vals_out)
ELSE
    call eq_in%device%fe_rep%vec_create(self%psi_sol)
    call eq_in%device%fe_rep%vec_create(self%rhs)
    call eq_in%device%fe_rep%vec_create(self%psi_tmp)
    call eq_in%device%fe_rep%vec_create(self%tmp_vec)
    !---
    call psi_tmp%add(0.d0,1.d0,eq_in%psi)
END IF
call psi_tmp%get_local(vals_out)
CALL self%psi_sol%restore_local(vals_out,1)
DEALLOCATE(vals_out)
CALL psi_tmp%delete()
DEALLOCATE(psi_tmp)
!------------------------------------------------------------------------------
! Create extrapolation fields (Unused)
!------------------------------------------------------------------------------
IF(maxextrap>0)THEN
    ALLOCATE(self%extrap_fields(maxextrap),self%extrapt(maxextrap))
    DO i=1,maxextrap
        IF(eq_in%device%ncoils>0)THEN
            CALL eq_in%device%aug_vec%new(self%extrap_fields(i)%f)
        ELSE
            CALL eq_in%device%fe_rep%vec_create(self%extrap_fields(i)%f)
        END IF
        self%extrapt(i)=0.d0
    END DO
    self%nextrap=0
END IF
!
ALLOCATE(self%vac_pre)
self%vac_pre%A=>self%mfop%vac_op
!
ALLOCATE(self%mfmat)
IF(self%mfop%iron)THEN ! Static iron solves: Jacobian with the coil fluxes of the linearization point
    ALLOCATE(self%jfop)
    self%jfop%mfop=>self%mfop
    CALL self%mfmat%setup(self%psi_tmp,self%jfop)
ELSE
    CALL self%mfmat%setup(self%psi_tmp,self%mfop)
END IF
! CALL self%mfmat%utyp%delete()
! DEALLOCATE(self%mfmat%utyp)
ALLOCATE(self%mf_solver)
self%mfmat%b0=1.d-5
self%mf_solver%A=>self%mfmat
self%mf_solver%its=100
self%mf_solver%nrits=20
self%mf_solver%atol=lin_tol
self%mf_solver%itplot=1
self%mf_solver%pm=oft_env%pm
! Setup preconditioner
! CALL create_diag_pre(self%mf_solver%pre)
! self%mf_solver%pre%A=>dels
IF(pre_plasma.AND.(self%mfop%gs_device%region_info%nnonaxi<=0))THEN
    ALLOCATE(self%adv_op)
    CALL build_jop(self%mfop,self%adv_op,self%psi_sol)
    ALLOCATE(self%pre_solver)
    self%pre_solver%A=>self%adv_op
    self%pre_solver%its=5
    self%pre_solver%nrits=5
    self%pre_solver%pre=>self%vac_pre
    !
    self%mf_solver%pre=>self%pre_solver
ELSE
    self%mf_solver%pre=>self%vac_pre
END IF
!
self%nksolver%A=>self%mfop
self%nksolver%J_inv=>self%mf_solver
self%nksolver%its=20
self%nksolver%atol=nl_tol
self%nksolver%rtol=1.d-20 ! Disable relative tolerance
self%nksolver%backtrack=.FALSE.
self%nksolver%J_update=>tMaker_td_mfnk_update
self%nksolver%up_freq=1
end subroutine setup_gs_td
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine delete_gs_td(self)
class(oft_tmaker_td), intent(inout) :: self !< NL operator object
INTEGER(4) :: i
DEBUG_STACK_PUSH
!
self%mfop_time=0.d0
!
IF(ASSOCIATED(self%mfop))THEN
    CALL self%mfop%delete()
    DEALLOCATE(self%mfop)
END IF
!
IF(ASSOCIATED(self%rhs))THEN
    CALL self%rhs%delete()
    CALL self%psi_tmp%delete()
    CALL self%tmp_vec%delete()
    DEALLOCATE(self%rhs,self%psi_tmp,self%tmp_vec)
    NULLIFY(self%psi_sol)
    !
    IF(ALLOCATED(self%extrap_fields))THEN
        DO i=1,SIZE(self%extrap_fields)
            IF(.NOT.ASSOCIATED(self%extrap_fields(i)%f))CYCLE
            CALL self%extrap_fields(i)%f%delete()
            DEALLOCATE(self%extrap_fields(i)%f)
        END DO
        DEALLOCATE(self%extrap_fields,self%extrapt)
    END IF
    !
    CALL self%mfmat%delete()
    DEALLOCATE(self%mfmat)
    IF(ASSOCIATED(self%jfop))DEALLOCATE(self%jfop)
    IF(ASSOCIATED(self%adv_op))THEN
        CALL self%adv_op%delete()
        DEALLOCATE(self%adv_op)
    END IF
    !
    CALL self%vac_pre%delete()
    CALL self%mf_solver%delete()
    DEALLOCATE(self%mf_solver,self%vac_pre)
    IF(ASSOCIATED(self%pre_solver))THEN
        CALL self%pre_solver%delete()
        DEALLOCATE(self%pre_solver)
    END IF
    !
    CALL self%nksolver%delete()
END IF
DEBUG_STACK_POP
end subroutine delete_gs_td
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine step_gs_td(self,coil_currents,coil_voltages,time,dt,nl_its,lin_its,nretry)
class(oft_tmaker_td), target, intent(inout) :: self !< NL operator object
REAL(r8), INTENT(in) :: coil_currents(:)
REAL(r8), INTENT(in) :: coil_voltages(:)
REAL(8), INTENT(inout) :: time,dt
INTEGER(4), INTENT(out) :: nl_its,lin_its,nretry
INTEGER(4) :: i,j,k,ierr
LOGICAL :: failed
REAL(r8), POINTER :: vals_out(:),currs_tmp(:)
active_tMaker_td=>self
! Move VSC current to coils
self%mfop%gs_equil%coil_currs = self%mfop%gs_equil%coil_currs + self%mfop%gs_device%coil_vcont*self%mfop%gs_equil%vcontrol_val
self%mfop%gs_equil%vcontrol_val = 0.d0
! Update time-advance operator
CALL self%mfop%update()
! Update operators if the timestep has changed
IF(dt/=self%mfop%dt)THEN
    dt=ABS(dt)
    self%mfop%dt=dt
    CALL build_vac_op(self%mfop,self%mfop%vac_op)
    IF(ASSOCIATED(self%adv_op))CALL build_jop(self%mfop,self%adv_op,self%psi_sol)
    CALL self%vac_pre%update(.TRUE.)
END IF
!
! Advance B
!
CALL self%psi_tmp%add(0.d0,1.d0,self%psi_sol)
CALL apply_rhs(self%mfop,self%psi_sol,self%rhs)
!CALL self%mfop%gs_device%zerob_bc%apply(self%rhs) ! TODO: Is this needed?
! ! Extrapolate solution (linear)
! DO j=maxextrap,2,-1
!   CALL extrap_fields(j)%f%add(0.d0,1.d0,extrap_fields(j-1)%f)
!   extrapt(j)=extrapt(j-1)
! END DO
! IF(nextrap<maxextrap)nextrap=nextrap+1
! CALL extrap_fields(1)%f%add(0.d0,1.d0,psi_sol)
! extrapt(1)=time_val
NULLIFY(currs_tmp)
failed=.FALSE.
DO j=1,4
    ! CALL vector_extrapolate(extrapt,extrap_fields,nextrap,time_val+self%dt,psi_sol)
    !---Apply BCs (fixed boundary: keep boundary values of psi from apply_rhs)
    IF(self%mfop%gs_device%free)CALL self%mfop%gs_device%zerob_bc%apply(self%rhs)
    IF(self%mfop%gs_device%ncoils>0)THEN
        ! Set Icoil BCs and add voltage to RHS
        CALL self%rhs%get_local(currs_tmp,2)
        DO i=1,self%mfop%gs_device%ncoils
            IF(self%mfop%static)THEN
                currs_tmp(i)=0.d0 ! Residual is the difference from the target currents (see static_param_solve)
            ELSE IF(self%mfop%gs_device%Rcoils(i)<=0.d0)THEN
                currs_tmp(i)=coil_currents(i)
            ELSE
                currs_tmp(i)=currs_tmp(i)+self%mfop%dt*coil_voltages(i)
            END IF
        END DO
        CALL self%rhs%restore_local(currs_tmp,2)
        ! Set Icoil BCs in guess vector
        CALL self%psi_sol%get_local(currs_tmp,2)
        DO i=1,self%mfop%gs_device%ncoils
            currs_tmp(i)=coil_currents(i)
        END DO
        CALL self%psi_sol%restore_local(currs_tmp,2)
    END IF
    !---MFNK iteration
    CALL self%nksolver%apply(self%psi_sol,self%rhs)
    IF(self%nksolver%cits<0)THEN
        CALL self%psi_sol%add(0.d0,1.d0,self%psi_tmp)
        !---Static solves: target equations that cannot be solved do not depend on the time step
        IF(self%mfop%static.AND.(self%mfop%eval_status/=static_eval_ok))THEN
            failed=.TRUE.
            EXIT
        END IF
        self%mfop%dt=self%mfop%dt/2.d0
        CALL build_vac_op(self%mfop,self%mfop%vac_op)
        IF(ASSOCIATED(self%adv_op))CALL build_jop(self%mfop,self%adv_op,self%psi_sol)
        CALL self%vac_pre%update(.TRUE.)
        CALL apply_rhs(self%mfop,self%psi_sol,self%rhs)
        IF(self%mfop%gs_device%free)CALL self%mfop%gs_device%zerob_bc%apply(self%rhs) ! TODO: Is this needed?
        CYCLE
    ELSE
        EXIT
    END IF
END DO
IF(ASSOCIATED(currs_tmp))DEALLOCATE(currs_tmp)
!
time=time+self%mfop%dt
dt=self%mfop%dt
nl_its=self%nksolver%nlits
lin_its=self%nksolver%lits
failed=failed.OR.(j>4)
nretry=j-1
!---Update psi and coil currents
NULLIFY(vals_out)
CALL self%psi_sol%get_local(vals_out,1)
CALL self%mfop%gs_equil%psi%restore_local(vals_out)
IF(self%mfop%gs_device%ncoils>0)THEN ! Coil block only exists in the augmented space
  CALL self%psi_sol%get_local(vals_out,2)
  ! self%mfop%gs_equil%vcontrol_val=vals_out(self%mfop%gs_device%ncoils+1)
  ! WRITE(*,'(A,I4,2ES14.6)')'vCHK',0,self%mfop%gs_equil%vcontrol_val/mu0,vals_out(self%mfop%gs_device%ncoils+1)/mu0
  DO i=1,self%mfop%gs_device%ncoils
      ! WRITE(*,'(A,I4,2ES14.6)')'CHK',i,self%mfop%gs_equil%coil_currs(i)/mu0,vals_out(i)/mu0
    self%mfop%gs_equil%coil_currs(i)=vals_out(i)
    CALL self%mfop%gs_equil%psi%add(1.d0,self%mfop%gs_equil%coil_currs(i),self%mfop%gs_device%psi_coil(i)%f)
    ! +self%mfop%gs_equil%vcontrol_val*self%mfop%gs_device%coil_vcont(i)
  END DO
END IF
DEALLOCATE(vals_out)
!
IF(failed)THEN
    nretry=-MAX(nretry,1)
ELSE
    self%mfop%gs_equil%ffp_scale=self%mfop%f_scale
    self%mfop%gs_equil%p_scale=self%mfop%p_scale
END IF
! WRITE(*,'(4ES14.6,3I4)')time_val,self%mfop%ip,self%mfop%gs_equil%o_point(2),err_tmp, &
! nksolver%nlits,nksolver%lits,j
! IF(self%mfop%ip<1.d-6)THEN
!     self%mfop%p_scale=0.d0
!     self%mfop%f_scale=0.d0
!     self%mfop%ip_target=-1.d0
! END IF
end subroutine step_gs_td
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine eig_gs_td(eq_in,neigs,eigs,eig_vecs,omega,include_bounds,eta_plasma)
TYPE(gs_equil), TARGET, INTENT(inout) :: eq_in
INTEGER(4), INTENT(in) :: neigs
REAL(r8), INTENT(out) :: eigs(:,:),eig_vecs(:,:)
REAL(r8), INTENT(in) :: omega
LOGICAL, INTENT(in) :: include_bounds
REAL(r8), INTENT(in) :: eta_plasma
#ifdef HAVE_ARPACK
CLASS(oft_matrix), POINTER :: lhs_mat,rhs_mat
CLASS(oft_vector), POINTER :: eig_vec
TYPE(oft_lusolver), TARGET :: adv_pre
TYPE(oft_iram_eigsolver) :: arsolver
TYPE(eig_wrapper), TARGET :: wrap_mat
INTEGER(4) :: i,j
INTEGER(4), ALLOCATABLE, DIMENSION(:) :: sort_tmp
REAL(8) :: lam0,sigma_plasma
REAL(8), ALLOCATABLE, DIMENSION(:) :: eig_tmp
type(oft_tmaker_td_mfop) :: eig_mfop !< NL operator object
!
CALL eig_mfop%setup(eq_in)

!---Build linearized opertors
NULLIFY(lhs_mat,rhs_mat)
sigma_plasma=0.d0
IF(eta_plasma>0.d0)sigma_plasma=1.d0/eta_plasma
CALL build_linearized(eig_mfop,lhs_mat,rhs_mat,eig_mfop%gs_equil%psi,omega,include_bounds,sigma_plasma)
wrap_mat%rhs_mat=>rhs_mat
wrap_mat%lhs_inv=>adv_pre
adv_pre%A=>lhs_mat

!---Setup Arnoldi eig value solver
arsolver%mode=1
arsolver%A=>wrap_mat
arsolver%tol=1.E-8_r8
arsolver%nev=neigs
arsolver%which='LM'
CALL eq_in%device%fe_rep%vec_create(eig_vec)
CALL arsolver%apply(eig_vec,lam0)

IF(arsolver%info>=0)THEN
  !---Sort eigenvalues
  ALLOCATE(sort_tmp(arsolver%nev),eig_tmp(arsolver%nev))
  eig_tmp=1.d0/arsolver%eig_val(1,1:arsolver%nev)+omega
  sort_tmp=[(i,i=1,arsolver%nev)]
  CALL sort_array(eig_tmp,sort_tmp,arsolver%nev)
  DEALLOCATE(eig_tmp)
  !---Copy output
  DO i=1,neigs
    j = sort_tmp(i)
    eigs(:,i)=1.d0/arsolver%eig_val(:,j)+omega
    eig_vecs(:,i)=arsolver%eig_vec(:,j)
  END DO
  DEALLOCATE(sort_tmp)
ELSE
    eigs=-1.d99
    eig_vecs=0.d0
END IF

!---Cleanup
CALL adv_pre%delete
CALL arsolver%delete
CALL lhs_mat%delete
CALL rhs_mat%delete
CALL eig_vec%delete
DEALLOCATE(lhs_mat,rhs_mat,eig_vec,eig_mfop%eta_reg)
CALL eig_mfop%delete()
#else
eigs=0.d0
eig_vecs=0.d0
#endif
end subroutine eig_gs_td
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine apply_rhs(self,a,b)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
integer(i4) :: i,m,jr,jc
integer(i4), allocatable :: j(:)
real(r8) :: vol,det,goptmp(3,3),elapsed_time,pt(3),eta_tmp,psi_tmp,eta_source,psi_lim,psi_max,cond_norm
real(8) :: max_tmp,lim_tmp,vcont_val,nturns
real(r8), allocatable :: rop(:),gop(:,:),lop(:,:),vals_loc(:),reg_source(:)
real(r8), pointer, dimension(:) :: pol_vals,rhs_vals
logical :: curved
CLASS(oft_bmesh), POINTER :: mesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep
DEBUG_STACK_PUSH
mesh=>self%gs_device%mesh
lag_rep=>self%gs_device%fe_rep
!------------------------------------------------------------------------------
! Get local vector values
!------------------------------------------------------------------------------
NULLIFY(pol_vals,rhs_vals)
CALL a%get_local(pol_vals)
IF(self%gs_device%ncoils>0)THEN
    DO i=1,self%gs_device%ncoils
        CALL self%gs_device%psi_coil(i)%f%get_local(rhs_vals)
        ! vcont_val=pol_vals(lag_rep%ne+self%gs_device%ncoils+1)*self%gs_device%coil_vcont(i)
        pol_vals(1:lag_rep%ne)=pol_vals(1:lag_rep%ne)+pol_vals(lag_rep%ne+i)*rhs_vals
    END DO
    DEALLOCATE(rhs_vals)
END IF
CALL b%set(0.d0)
CALL b%get_local(rhs_vals)
IF(self%gs_device%ncoils>0)THEN
    DO i=1,self%gs_device%ncoils
        IF(self%gs_device%Rcoils(i)<=0.d0)THEN
            rhs_vals(lag_rep%ne+i)=pol_vals(lag_rep%ne+i)
        ! ELSE
        !     rhs_vals(lag_rep%ne+i)=DOT_PRODUCT(pol_vals(lag_rep%ne+1:lag_rep%ne+self%gs_device%ncoils),self%gs_device%Lcoils(1:self%gs_device%ncoils,i))
        END IF
    END DO
END IF
!
ALLOCATE(reg_source(mesh%nreg))
reg_source=0.d0
IF(ASSOCIATED(self%gs_device%region_info%nonaxi_vals))THEN
    DO i=1,mesh%nreg
        IF(self%gs_device%region_info%reg_map(i)==0)CYCLE
        reg_source(i)=DOT_PRODUCT(pol_vals,self%gs_device%region_info%nonaxi_vals(:,i))
    END DO
END IF
!------------------------------------------------------------------------------
! Operator integration
!------------------------------------------------------------------------------
!$omp parallel private(j,vals_loc,rop,gop,det,curved,goptmp,m,vol,jr,jc,pt,eta_tmp,psi_tmp,eta_source,nturns,cond_norm)
allocate(j(lag_rep%nce),vals_loc(lag_rep%nce+self%gs_device%ncoils)) ! Local DOF and matrix indices
allocate(rop(lag_rep%nce),gop(3,lag_rep%nce)) ! Reconstructed gradient operator
!$omp do schedule(static)
do i=1,mesh%nc
    !---Skip cell if in 'ignore' region
    IF(self%gs_device%ignore_rmask(mesh%reg(i))) CYCLE
    IF(mesh%reg(i)==1)CYCLE
    !---Get local to global DOF mapping
    call lag_rep%ncdofs(i,j)
    !---Get local reconstructed operators
    vals_loc=0.d0
    do m=1,lag_rep%quad%np ! Loop over quadrature points
        call mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
        det=vol*lag_rep%quad%wts(m)
        pt=mesh%log2phys(i,lag_rep%quad%pts(:,m))
        psi_tmp=0.d0
        do jr=1,lag_rep%nce ! Loop over degrees of freedom
            call oft_blag_eval(lag_rep,i,jr,lag_rep%quad%pts(:,m),rop(jr))
            psi_tmp = psi_tmp + pol_vals(j(jr))*rop(jr)
        end do
        eta_source=0.d0
        eta_tmp=self%eta_reg(mesh%reg(i))
        IF(eta_tmp>0.d0)THEN
            eta_source=(psi_tmp/eta_tmp/(pt(1)+gs_epsilon) + reg_source(mesh%reg(i)))*det
        END IF
        do jr=1,lag_rep%nce
            vals_loc(jr) = vals_loc(jr) + rop(jr)*eta_source
        end do
        DO jr=1,self%gs_device%ncoils
            IF(self%gs_device%Rcoils(jr)<=0.d0)CYCLE
            nturns = self%gs_device%coil_nturns(mesh%reg(i),jr)
            IF(ABS(nturns)>1.d-8)THEN
                IF(ASSOCIATED(self%gs_device%dist_coil(jr)%v))THEN
                    cond_norm=0.d0
                    do jc=1,lag_rep%nce ! Loop over degrees of freedom
                        cond_norm = cond_norm + self%gs_device%dist_coil(jr)%v(j(jc))*rop(jc)
                    end do
                ELSE
                    cond_norm=1.d0
                END IF
                vals_loc(lag_rep%nce+jr)=vals_loc(lag_rep%nce+jr)+mu0*2.d0*pi*psi_tmp*nturns*cond_norm*det
            END IF
        END DO
    end do
    do jr=1,lag_rep%nce
        !$omp atomic
        rhs_vals(j(jr)) = rhs_vals(j(jr)) + vals_loc(jr)
    end do
    do jr=1,self%gs_device%ncoils
        IF(self%gs_device%Rcoils(jr)<=0.d0)CYCLE
        !$omp atomic
        rhs_vals(lag_rep%ne+jr) = rhs_vals(lag_rep%ne+jr) + vals_loc(lag_rep%nce+jr)
    end do
end do
deallocate(j,vals_loc,rop,gop)
!$omp end parallel
DO i=1,lag_rep%nbe
    rhs_vals(lag_rep%lbe(i))=pol_vals(lag_rep%lbe(i))
END DO
CALL b%restore_local(rhs_vals,add=.TRUE.)
DEALLOCATE(pol_vals,rhs_vals,reg_source)
DEBUG_STACK_POP
end subroutine apply_rhs
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine setup_mfop(self,eq_in)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
TYPE(gs_equil), TARGET, INTENT(inout) :: eq_in
INTEGER(4) :: i,j,k
DEBUG_STACK_PUSH
self%gs_equil=>eq_in
self%gs_device=>eq_in%device
self%ip_target=self%gs_equil%Ip_target
self%ip_ratio_target=self%gs_equil%Ip_ratio_target
self%f_scale=self%gs_equil%ffp_scale
self%p_scale=self%gs_equil%p_scale
!
self%F=>self%gs_equil%I
self%P=>self%gs_equil%P
IF(self%F%coord()/=0.OR.self%P%coord()/=0)CALL oft_abort( &
  'Toroidal flux profiles not supported in time-dependent solves','setup_mfop',__FILE__)
!
ALLOCATE(self%eta_reg(self%gs_device%mesh%nreg))
self%eta_reg=-1.d0
DO i=1,self%gs_device%ncond_regs
    j=self%gs_device%cond_regions(i)%id
    self%eta_reg(j)=self%gs_device%cond_regions(i)%eta
END DO
!
CALL build_vac_op(self,self%vac_op)
DEBUG_STACK_POP
end subroutine setup_mfop
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine update_mfop(self)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
INTEGER(4) :: i,j,k
DEBUG_STACK_PUSH
! Point to profiles in case they changed
self%F=>self%gs_equil%I
self%P=>self%gs_equil%P
! Update current target and sync scale factors
self%ip_target=self%gs_equil%Ip_target
self%ip_ratio_target=self%gs_equil%Ip_ratio_target
self%f_scale=self%gs_equil%ffp_scale
self%p_scale=self%gs_equil%p_scale
DEBUG_STACK_POP
end subroutine update_mfop
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine delete_mfop(self)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
DEBUG_STACK_PUSH
!
self%dt=-1.d0
self%ip=-1.d0
self%estored=-1.d0
self%ip_target=-1.d0
self%ip_ratio_target=-1.d0
IF(self%static)CALL static_delete_mfop(self)
!
IF(ASSOCIATED(self%eta_reg))DEALLOCATE(self%eta_reg)
! TODO: Deallocate in the future, need to check if same as GS_EQ
NULLIFY(self%F,self%P)
NULLIFY(self%gs_device)
!
IF(ASSOCIATED(self%vac_op))THEN
    CALL self%vac_op%delete()
    DEALLOCATE(self%vac_op)
END IF
DEBUG_STACK_POP
end subroutine delete_mfop
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine apply_mfop(self,a,b)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
integer(i4) :: i,m,jr,jc,cell
integer(i4), allocatable :: j(:)
real(r8) :: vol,det,goptmp(3,3),elapsed_time,pt(3),alam_new,psi_tmp,diag(3),f(3),vcont_val
real(r8) :: dpsi_tmp(2),p_source,f_source,psi_lim,psi_max,eta_source,max_tmp,lim_tmp,ps,fs
real(r8), allocatable :: rop(:),gop(:,:),lop(:,:),vals_loc(:,:),dfl_vals(:,:,:),mu_reg(:)
integer(i4), allocatable :: dfl_n(:)
real(r8), pointer, dimension(:) :: pol_vals,rhs_vals,alam_vals,coil_vals
class(oft_vector), pointer :: ptmp
type(oft_lag_brinterp) :: psi_interp
logical :: curved,in_bounds
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
type(oft_timer) :: mytimer
CLASS(oft_bmesh), POINTER :: mesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep
DEBUG_STACK_PUSH
mesh=>self%gs_device%mesh
lag_rep=>self%gs_device%fe_rep
CALL mytimer%tick()
!------------------------------------------------------------------------------
! Get local vector values
!------------------------------------------------------------------------------
NULLIFY(pol_vals,rhs_vals,ptmp)
CALL a%get_local(pol_vals)
!---
! self%gs_equil%psi=>a ! HERE
IF(self%gs_device%ncoils>0)THEN
    DO i=1,self%gs_device%ncoils
        CALL self%gs_device%psi_coil(i)%f%get_local(rhs_vals)
        ! vcont_val=pol_vals(lag_rep%ne+self%gs_device%ncoils+1)*self%gs_device%coil_vcont(i)
        pol_vals(1:lag_rep%ne)=pol_vals(1:lag_rep%ne)+pol_vals(lag_rep%ne+i)*rhs_vals
        ! IF(self%gs_device%Rcoils(i)>0.d0)WRITE(*,*)'CHK',pol_vals(lag_rep%ne+i)/mu0
    END DO
    DEALLOCATE(rhs_vals)
END IF
CALL self%gs_equil%psi%restore_local(pol_vals(1:lag_rep%ne))
CALL gs_update_bounds(self%gs_equil,track_opoint=.TRUE.)
!---Static iron solves: permeability set by the present flux (see static_iron_refresh)
IF(self%iron)THEN
    ALLOCATE(mu_reg(mesh%nreg))
    CALL gs_iron_mu(self%gs_device,self%gs_equil%psi,self%gs_equil%psiscale,mu_reg)
    IF(ANY(mu_reg/=self%iron_mu).AND.(.NOT.self%iron_frozen))CALL static_iron_refresh(self,mu_reg)
END IF
!
self%F%plasma_bounds=self%gs_equil%plasma_bounds
self%P%plasma_bounds=self%gs_equil%plasma_bounds
CALL b%set(0.d0)
CALL b%get_local(rhs_vals)
ALLOCATE(alam_vals(b%n))
alam_vals=0.d0
!------------------------------------------------------------------------------
! Operator integration
!------------------------------------------------------------------------------
diag=0.d0
!---Rule for the plasma integrals at the LCFS, as in the static source (gs_source)
CALL gs_plasma_rule_setup(self%gs_equil,rule,ncut_max,clipped)
!---Static solves: unit source terms, scale factors are set by the targets (static_param_solve)
IF(self%static)THEN
    ps=1.d0
    fs=1.d0
    IF(self%p_con==2)THEN ! Integrand values for the diamagnetic flux target
        ALLOCATE(dfl_vals(2,MAX(ncut_max,lag_rep%quad%np),mesh%nc),dfl_n(mesh%nc))
        dfl_n=0
    END IF
ELSE
    ps=self%p_scale
    fs=self%f_scale
END IF
!$omp parallel private(j,vals_loc,rop,gop,det,curved,goptmp,m,vol,jr,jc,pt, &
!$omp psi_tmp,dpsi_tmp,p_source,f_source,eta_source,in_bounds,cut_pts,cut_wts,qpts,qwts,nq) &
!$omp reduction(+:diag)
allocate(j(lag_rep%nce),vals_loc(lag_rep%nce,2)) ! Local DOF and matrix indices
allocate(rop(lag_rep%nce),gop(3,lag_rep%nce)) ! Reconstructed gradient operator
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!$omp do schedule(static)
!ordered
do i=1,mesh%nc
    IF(mesh%reg(i)/=1)CYCLE
    !---Get local to global DOF mapping
    call lag_rep%ncdofs(i,j)
    !---Get local reconstructed operators
    vals_loc=0.d0
    CALL gs_plasma_cell_quad(self%gs_equil,i,rule,pol_vals,cut_pts,cut_wts,nq,qpts,qwts)
    do m=1,nq ! Loop over quadrature points
        call mesh%jacobian(i,qpts(:,m),goptmp,vol)
        det=vol*qwts(m)
        pt=mesh%log2phys(i,qpts(:,m))
        IF(.NOT.(clipped.OR.gs_test_bounds(self%gs_equil,pt)))CYCLE
        psi_tmp=0.d0!; dpsi_tmp=0.d0
        do jr=1,lag_rep%nce ! Loop over degrees of freedom
            call oft_blag_eval(lag_rep,i,jr,qpts(:,m),rop(jr))
            psi_tmp = psi_tmp + pol_vals(j(jr))*rop(jr)
        end do
        IF(clipped)psi_tmp=MAX(psi_tmp,self%gs_equil%plasma_bounds(1)) ! Linearized boundary (see gs_source)
        IF(psi_tmp<self%gs_equil%plasma_bounds(1))CYCLE
        !---Compute local matrix contributions
        p_source=ps*pt(1)*self%P%Fp(psi_tmp)
        f_source=fs*0.5d0*self%F%fp(psi_tmp)/(pt(1)+gs_epsilon)
        diag=diag+[f_source,p_source,ps*self%P%F(psi_tmp)*pt(1)]*det
        IF(ALLOCATED(dfl_n))THEN
            dfl_n(i)=dfl_n(i)+1
            dfl_vals(:,dfl_n(i),i)=[self%F%f(psi_tmp),det/(pt(1)+gs_epsilon)]
        END IF
        do jr=1,lag_rep%nce
            vals_loc(jr,1) = vals_loc(jr,1) - rop(jr)*self%dt*p_source*det
            vals_loc(jr,2) = vals_loc(jr,2) - rop(jr)*self%dt*f_source*det
        end do
    end do !eta_source=psi_tmp*det/eta_tmp/(pt(1)+gs_epsilon)
    !!$omp ordered
    do jr=1,lag_rep%nce
        !$omp atomic
        rhs_vals(j(jr)) = rhs_vals(j(jr)) + vals_loc(jr,1)
        !$omp atomic
        alam_vals(j(jr)) = alam_vals(j(jr)) + vals_loc(jr,2)
    end do
    !!$omp end ordered
end do
deallocate(j,vals_loc,rop,gop,cut_pts,cut_wts)
!$omp end parallel
DO i=1,lag_rep%nbe
    rhs_vals(lag_rep%lbe(i))=0.d0
    alam_vals(lag_rep%lbe(i))=0.d0
END DO
IF(self%static)THEN
    !---Static solves: scale factors and coil currents from the targets
    IF(ALLOCATED(dfl_n))THEN
        CALL static_param_solve(self,a,rhs_vals,alam_vals,diag,dfl_vals,dfl_n)
        DEALLOCATE(dfl_vals,dfl_n)
    ELSE
        CALL static_param_solve(self,a,rhs_vals,alam_vals,diag)
    END IF
    !---The scale factors and coil currents are unchanged if the target equations could not be solved (see below)
    rhs_vals=rhs_vals*self%p_scale+alam_vals*self%f_scale
    diag(1)=diag(1)*self%f_scale
    diag(2:3)=diag(2:3)*self%p_scale
ELSE IF(self%ip_target>0.d0.AND.diag(1)>1.d-8)THEN
    IF(self%ip_ratio_target>-1.d98)THEN
        f_source = self%ip_target/diag(1)/(1.d0+1.d0/self%ip_ratio_target)
        p_source = self%ip_target/diag(2)/(self%ip_ratio_target+1.d0)
        rhs_vals=rhs_vals*p_source+alam_vals*f_source
        self%f_scale=f_source*self%f_scale
        diag(1)=diag(1)*f_source
        self%p_scale=p_source*self%p_scale
        diag(2)=diag(2)*p_source
    ELSE
        f_source=(self%ip_target-diag(2))/diag(1)
        rhs_vals=rhs_vals+alam_vals*f_source
        self%f_scale=f_source*self%f_scale
        diag(1)=diag(1)*f_source
    END IF
ELSE
    rhs_vals=rhs_vals+alam_vals
END IF
!---Static iron solves: change of the G-S operator from the permeability of the vacuum operator
IF(self%iron)CALL static_iron_apply(self,mu_reg,pol_vals,rhs_vals)
CALL b%restore_local(rhs_vals,add=.TRUE.)
CALL b%new(ptmp)
CALL self%vac_op%apply(a,ptmp)
CALL b%add(1.d0,1.d0,ptmp)
CALL ptmp%delete
DEALLOCATE(ptmp)
!---Static solves: coil rows hold the difference from the coil currents set by the targets
IF(self%static.AND.(self%gs_device%ncoils>0))THEN
    NULLIFY(coil_vals)
    CALL b%get_local(coil_vals,2)
    coil_vals(1:self%gs_device%ncoils)=coil_vals(1:self%gs_device%ncoils)-self%coil_target
    CALL b%restore_local(coil_vals,2)
    DEALLOCATE(coil_vals)
END IF
!---Static iron solves (Jacobian products): change of the targets with the permeability (see static_iron_rebase)
IF(self%iron)THEN
    IF(self%iron_frozen.AND.self%iron_cols_set)THEN
        DO i=1,SIZE(self%iron_regs)
            CALL b%add(1.d0,mu_reg(self%iron_regs(i))-self%iron_mu(self%iron_regs(i)),self%iron_cols(i)%f)
        END DO
    END IF
    DEALLOCATE(mu_reg)
END IF
!---Static solves: a state where the target equations cannot be solved is not a solution (large residual, so the line
!   search rejects it)
IF(self%static.AND.(self%eval_status/=static_eval_ok))CALL b%set(static_eval_invalid)
self%ip=(diag(1)+diag(2))/mu0
self%estored=diag(2)/mu0*3.d0/2.d0
! eta_source=b%dot(b)
! WRITE(*,*)'CHK',eta_source
! WRITE(*,*)self%ip
DEALLOCATE(pol_vals,rhs_vals,alam_vals)
!---Report time
! IF(oft_debug_print(1))THEN

! self%mfop_time=self%mfop_time+mytimer%tock()
!   WRITE(*,'(4X,A,ES11.4)')'Assembly time = ',elapsed_time
! END IF
DEBUG_STACK_POP
end subroutine apply_mfop
!------------------------------------------------------------------------------
!> Apply the residual for the matrix-free Jacobian of a static iron solve (see @ref oft_tmaker_td_jfop)
!------------------------------------------------------------------------------
subroutine apply_jfop(self,a,b)
class(oft_tmaker_td_jfop), intent(inout) :: self !< Operator object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Residual
self%mfop%iron_frozen=.TRUE.
CALL self%mfop%apply(a,b)
self%mfop%iron_frozen=.FALSE.
end subroutine apply_jfop
!------------------------------------------------------------------------------
!> Set up a static solve with the targets of @ref oft_gs::gs_solve "gs_solve"
!!
!! The residual then solves for the same fixed point as the Picard iteration of @ref oft_gs::gs_solve "gs_solve".
!! At each evaluation the \f$ F*F' \f$ and \f$ P' \f$ scale factors, the VSC current and the coil currents are
!! set from the present flux with the same constraint equations that each Picard iteration uses
!! (see @ref static_param_solve), and the coil rows of the residual hold the difference between the coil currents
!! and those values. Conflicting global targets are resolved, with warnings, in the same order as
!! @ref oft_gs::gs_solve "gs_solve". The ramp of the R0 target over the first iterations of the Picard
!! iteration is not used.
!------------------------------------------------------------------------------
subroutine static_setup_mfop(self)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
LOGICAL :: r0,z0,estore,dflux,pax,ratio,pm_save
INTEGER(i4) :: i
REAL(r8), POINTER, DIMENSION(:) :: vals_tmp
REAL(r8), POINTER, DIMENSION(:,:) :: saddle_tmp
CLASS(oft_vector), POINTER :: rhs_bc
TYPE(gs_equil), POINTER :: equil
TYPE(gs_factory), POINTER :: device
DEBUG_STACK_PUSH
equil=>self%gs_equil
device=>self%gs_device
self%static=.TRUE.
self%f_fixed=equil%ffp_scale
self%p_fixed=equil%p_scale
self%soft=ALL(device%target_weights(1:2)>0.d0)
!---Resolve conflicting targets (as in gs_solve)
r0=(equil%R0_target>0.d0)
z0=(equil%Z0_target>-1.d98)
estore=(equil%estore_target>0.d0)
dflux=(equil%dflux_target>-1.d98)
pax=(equil%pax_target>0.d0)
ratio=(equil%Ip_ratio_target>-1.d98)
IF(r0.AND.(estore.OR.dflux.OR.pax.OR.ratio))THEN
    CALL oft_warn("Conflicting pressure targets specified, ignoring R0_target")
    r0=.FALSE.
END IF
IF(estore.AND.(dflux.OR.pax.OR.ratio))THEN
    CALL oft_warn("Conflicting pressure targets specified, ignoring estore_target")
    estore=.FALSE.
END IF
IF(dflux.AND.(pax.OR.ratio))THEN
    CALL oft_warn("Conflicting pressure targets specified, ignoring dflux_target")
    dflux=.FALSE.
END IF
IF(pax.AND.ratio)THEN
    CALL oft_warn("Conflicting pressure targets specified, ignoring pax_target")
    pax=.FALSE.
END IF
IF(z0.AND.(.NOT.self%soft).AND.(equil%isoflux_ntargets>0.OR.equil%flux_ntargets>0))THEN
    CALL oft_warn("Z0_target and isoflux_targets specified, ignoring Z0_target")
    z0=.FALSE.
END IF
self%p_con=0
IF(r0)self%p_con=1
IF(dflux)self%p_con=2
IF(estore)self%p_con=3
IF(pax)self%p_con=4
IF(ratio)self%p_con=5
self%R0_target=-1.d0
IF(r0)self%R0_target=equil%R0_target
self%Z0_target=-1.d99
IF(z0)self%Z0_target=equil%Z0_target
!---Soft R0/Z0 targets are a saddle target in the coil fit (as in gs_solve)
self%soft_saddle=0
IF(self%soft.AND.(r0.OR.z0))THEN
    NULLIFY(saddle_tmp)
    IF(equil%saddle_ntargets>0)saddle_tmp=>equil%saddle_targets
    self%saddle_save=>saddle_tmp
    equil%saddle_ntargets=equil%saddle_ntargets+1
    ALLOCATE(equil%saddle_targets(3,equil%saddle_ntargets))
    IF(equil%saddle_ntargets>1)equil%saddle_targets(:,1:equil%saddle_ntargets-1)=saddle_tmp
    equil%saddle_targets(:,equil%saddle_ntargets)=[equil%o_point(1),equil%o_point(2),device%target_weights(3)]
    self%soft_saddle=equil%saddle_ntargets
END IF
self%fit_coils=(equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0)
!---Iron regions: permeability set by the present flux (see static_iron_refresh)
self%iron=(device%niron_regs>0).AND.ASSOCIATED(device%mu_cell).AND.ASSOCIATED(device%mag_suscep)
!---Coil currents set by the targets, and flux of unit VSC current
IF(device%ncoils>0)THEN
    ALLOCATE(self%coil_target(device%ncoils))
    self%coil_target=equil%coil_currs
    CALL device%fe_rep%vec_create(self%psi_vcont)
    DO i=1,device%ncoils
        CALL self%psi_vcont%add(1.d0,device%coil_vcont(i),device%psi_coil(i)%f)
    END DO
END IF
!---Flux solves (plasma flux of unit scale factors) use the G-S solve's LU solver
IF(r0.OR.z0.OR.self%soft)THEN
    IF(.NOT.ASSOCIATED(device%lu_solver%A))THEN
        device%lu_solver%A=>device%dels
        ALLOCATE(device%lu_solver%sec_rhs(equil%psi%n,2))
    END IF
    !---Flux from fixed boundary values (as in gs_solve)
    IF(.NOT.device%free)THEN
        NULLIFY(rhs_bc)
        CALL equil%psi%new(rhs_bc)
        CALL equil%psi%new(self%psi_bc)
        CALL rhs_bc%add(0.d0,1.d0,equil%psi)
        CALL self%psi_bc%add(0.d0,1.d0,rhs_bc)
        CALL device%zerob_bc%apply(self%psi_bc)
        CALL rhs_bc%add(1.d0,-1.d0,self%psi_bc)
        IF(self%iron)THEN ! Boundary values for rebuilds of psi_bc
            CALL equil%psi%new(self%rhs_bc)
            CALL self%rhs_bc%add(0.d0,1.d0,rhs_bc)
        END IF
        CALL self%psi_bc%set(0.d0)
        pm_save=oft_env%pm; oft_env%pm=.FALSE.
        CALL device%lu_solver%apply(self%psi_bc,rhs_bc)
        oft_env%pm=pm_save
        CALL rhs_bc%delete()
        DEALLOCATE(rhs_bc)
    END IF
END IF
!---Iron regions: storage for coil fluxes and sources (operator and coil fluxes are rebuilt at the first evaluation)
IF(self%iron)THEN
    self%niron_refresh=0
    ALLOCATE(self%mu0_cell(device%mesh%nc),self%iron_mu(device%mesh%nreg))
    self%mu0_cell=device%mu_cell
    self%iron_mu=-1.d0
    ALLOCATE(self%iron_regs(COUNT(device%mag_suscep>-1.d98)))
    self%iron_regs=PACK([(i,i=1,device%mesh%nreg)],device%mag_suscep>-1.d98)
    self%iron_cols_set=.FALSE.
    IF(device%ncoils>0)THEN
        ALLOCATE(self%psi_fit(device%ncoils),self%coil_src(device%ncoils))
        DO i=1,device%ncoils
            CALL device%fe_rep%vec_create(self%psi_fit(i)%f)
            CALL self%psi_fit(i)%f%add(0.d0,1.d0,device%psi_coil(i)%f)
            CALL device%fe_rep%vec_create(self%coil_src(i)%f)
            CALL gs_coil_source_set(device,i,self%coil_src(i)%f)
        END DO
    END IF
END IF
DEBUG_STACK_POP
end subroutine static_setup_mfop
!------------------------------------------------------------------------------
!> Delete storage of a static solve and remove the saddle target added for soft R0/Z0 targets
!------------------------------------------------------------------------------
subroutine static_delete_mfop(self)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
INTEGER(i4) :: i
DEBUG_STACK_PUSH
IF(self%soft_saddle>0)THEN
    DEALLOCATE(self%gs_equil%saddle_targets)
    self%gs_equil%saddle_ntargets=self%gs_equil%saddle_ntargets-1
    IF(self%gs_equil%saddle_ntargets>0)self%gs_equil%saddle_targets=>self%saddle_save
    NULLIFY(self%saddle_save)
    self%soft_saddle=0
END IF
IF(ASSOCIATED(self%coil_target))DEALLOCATE(self%coil_target)
IF(ASSOCIATED(self%psi_vcont))THEN
    CALL self%psi_vcont%delete()
    DEALLOCATE(self%psi_vcont)
END IF
IF(ASSOCIATED(self%psi_bc))THEN
    CALL self%psi_bc%delete()
    DEALLOCATE(self%psi_bc)
END IF
IF(ASSOCIATED(self%rhs_bc))THEN
    CALL self%rhs_bc%delete()
    DEALLOCATE(self%rhs_bc)
END IF
IF(ASSOCIATED(self%psi_fit))THEN
    DO i=1,SIZE(self%psi_fit)
        CALL self%psi_fit(i)%f%delete()
        DEALLOCATE(self%psi_fit(i)%f)
        CALL self%coil_src(i)%f%delete()
        DEALLOCATE(self%coil_src(i)%f)
    END DO
    DEALLOCATE(self%psi_fit,self%coil_src)
END IF
IF(ASSOCIATED(self%iron_cols))THEN
    DO i=1,SIZE(self%iron_cols)
        CALL self%iron_cols(i)%f%delete()
        DEALLOCATE(self%iron_cols(i)%f)
    END DO
    DEALLOCATE(self%iron_cols)
END IF
IF(ASSOCIATED(self%iron_regs))DEALLOCATE(self%iron_regs)
IF(ASSOCIATED(self%mu0_cell))DEALLOCATE(self%mu0_cell)
IF(ASSOCIATED(self%iron_mu))DEALLOCATE(self%iron_mu)
self%iron_cols_set=.FALSE.
self%iron=.FALSE.
self%static=.FALSE.
self%fit_coils=.FALSE.
self%soft=.FALSE.
self%p_con=0
DEBUG_STACK_POP
end subroutine static_delete_mfop
!------------------------------------------------------------------------------
!> Set the scale factors and coil currents of a static solve from the present flux
!!
!! Builds the same constraint equations as each iteration of @ref oft_gs::gs_solve "gs_solve" for the
!! \f$ F*F' \f$ scale (Ip target, or fixed), the \f$ P' \f$ scale (R0, diamagnetic flux, stored energy, axis
!! pressure or Ip ratio target, or fixed) and the VSC current (Z0 target, or zero), and solves them for the
!! integrals of the present (unit scale) source. R0 and Z0 targets, and soft targets, use the plasma flux of each
!! unit source (one LU solve each). The diamagnetic flux, which is nonlinear in the \f$ F*F' \f$ scale, is solved
!! for that scale by Newton's method. The coil currents are those of the least-squares target fit
!! (@ref oft_gs::gs_fit_isoflux "gs_fit_isoflux") for the non-coil flux, with the plasma flux of the unit sources
!! as free parameters for soft targets, or the present coil currents plus the VSC current without shape targets.
!! At a solution the results match the Picard fixed point.
!!
!! If these equations cannot be solved `eval_status` is set, and the scale factors, VSC current and coil currents
!! keep their previous values. A diamagnetic flux target that is not reached for the present flux does not make the
!! evaluation invalid, as it may be reached for another flux, but `dflux_met` is set to `.FALSE.`
!------------------------------------------------------------------------------
subroutine static_param_solve(self,a,p_vals,f_vals,diag,dfl_vals,dfl_n)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
class(oft_vector), intent(inout) :: a !< Present solution (non-coil flux and coil currents)
real(r8), intent(in) :: p_vals(:) !< Unit \f$ P' \f$ source term (residual form, scaled by -dt)
real(r8), intent(in) :: f_vals(:) !< Unit \f$ F*F' \f$ source term (residual form, scaled by -dt)
real(r8), intent(in) :: diag(3) !< Unit source integrals (\f$ F*F' \f$ current, \f$ P' \f$ current, \f$ \int P R dA \f$)
real(r8), optional, intent(in) :: dfl_vals(:,:,:) !< \f$ F*F' \f$ function and weight of each source point (Dflux target)
integer(i4), optional, intent(in) :: dfl_n(:) !< Number of source points in each cell (Dflux target)
INTEGER(i4) :: i,ierr,ne,ncoils
REAL(r8) :: itor_f,itor_p,param_mat(3,3),param_rhs(3),mat_save(2,2),pt(2),gf(3),gp(3),gvc(3),gvac(3),f_dflux,vcont_prev
REAL(r8), ALLOCATABLE, DIMENSION(:) :: target_prev
REAL(r8), POINTER, DIMENSION(:) :: vals
LOGICAL :: need_flux,pm_save
CLASS(oft_vector), POINTER :: psi_f,psi_p,psi_tmp
TYPE(oft_vector_ptr) :: param_psi(2)
TYPE(oft_vector_ptr), ALLOCATABLE, DIMENSION(:) :: coil_save
TYPE(gs_equil), POINTER :: equil
TYPE(gs_factory), POINTER :: device
DEBUG_STACK_PUSH
equil=>self%gs_equil
device=>self%gs_device
ne=device%fe_rep%ne
ncoils=device%ncoils
!---Values to keep if the target equations cannot be solved
self%eval_status=static_eval_ok
self%dflux_met=.TRUE.
vcont_prev=self%vcont_set
IF(ncoils>0)THEN
    ALLOCATE(target_prev(ncoils))
    target_prev=self%coil_target
END IF
!---Static iron solves: the targets use the coil fluxes for the present permeability (restored below)
IF(self%iron.AND.(ncoils>0))THEN
    ALLOCATE(coil_save(ncoils))
    DO i=1,ncoils
        coil_save(i)%f=>device%psi_coil(i)%f
        device%psi_coil(i)%f=>self%psi_fit(i)%f
    END DO
END IF
itor_f=diag(1)*equil%psiscale
itor_p=diag(2)*equil%psiscale
NULLIFY(vals,psi_f,psi_p,psi_tmp)
!---Target location for R0/Z0 targets
pt=equil%o_point
IF(self%R0_target>0.d0)pt(1)=self%R0_target
IF(self%Z0_target>-1.d98)pt(2)=self%Z0_target
!---Plasma flux of the unit source terms
need_flux=self%soft.OR.(self%R0_target>0.d0).OR.(self%Z0_target>-1.d98)
IF(need_flux)THEN
    CALL equil%psi%new(psi_f)
    CALL equil%psi%new(psi_p)
    CALL equil%psi%new(psi_tmp)
    pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL psi_tmp%restore_local(-f_vals(1:ne)/self%dt)
    CALL device%zerob_bc%apply(psi_tmp)
    CALL device%lu_solver%apply(psi_f,psi_tmp)
    CALL psi_tmp%restore_local(-p_vals(1:ne)/self%dt)
    CALL device%zerob_bc%apply(psi_tmp)
    CALL device%lu_solver%apply(psi_p,psi_tmp)
    oft_env%pm=pm_save
END IF
!---Coil currents from the shape target fit of the non-coil flux (hard global targets)
IF(self%fit_coils.AND.(.NOT.self%soft))CALL static_coil_fit(self,a)
!---F*F' scale
param_mat=0.d0
param_rhs=0.d0
IF(equil%Ip_target>0.d0)THEN
    param_mat(1,:)=[itor_f,itor_p,0.d0]
    param_rhs(1)=equil%Ip_target
ELSE
    param_mat(1,1)=1.d0
    param_rhs(1)=self%f_fixed
END IF
!---Vacuum flux gradients for R0/Z0 targets (without the VSC current, as in gs_solve)
IF((.NOT.self%soft).AND.((self%R0_target>0.d0).OR.(self%Z0_target>-1.d98)))THEN
    CALL psi_tmp%set(0.d0)
    IF(ASSOCIATED(self%psi_bc))CALL psi_tmp%add(0.d0,1.d0,self%psi_bc)
    DO i=1,ncoils
        IF(self%fit_coils)THEN ! Fitted coil currents
            CALL psi_tmp%add(1.d0,self%coil_target(i)-device%coil_vcont(i)*self%vcont_set,device%psi_coil(i)%f)
        ELSE ! Present coil currents
            CALL psi_tmp%add(1.d0,equil%coil_currs(i),device%psi_coil(i)%f)
        END IF
    END DO
    gvac=static_grad(self,psi_tmp,pt)
    gf=static_grad(self,psi_f,pt)
    gp=static_grad(self,psi_p,pt)
    gvc=0.d0
    IF(ncoils>0)gvc=static_grad(self,self%psi_vcont,pt)
END IF
!---P' scale
SELECT CASE(self%p_con)
CASE(1) ! R0 target (soft: saddle target in the coil fit)
    IF(.NOT.self%soft)THEN
        param_mat(2,:)=[gf(1),gp(1),gvc(1)]
        param_rhs(2)=-gvac(1)
    END IF
CASE(2) ! Diamagnetic flux target, nonlinear in the F*F' scale
    CALL static_dflux_scale(self,dfl_vals,dfl_n,f_dflux,self%dflux_met)
    param_mat(2,1)=1.d0
    param_rhs(2)=f_dflux
CASE(3) ! Stored energy target
    param_mat(2,2)=2.d0*pi*equil%psiscale*diag(3)*3.d0/2.d0
    param_rhs(2)=equil%estore_target
CASE(4) ! Axis pressure target
    param_mat(2,2)=self%P%f(equil%plasma_bounds(2))
    param_rhs(2)=equil%pax_target
CASE(5) ! Ip ratio target
    param_mat(2,:)=[itor_f,-itor_p*equil%Ip_ratio_target,0.d0]
    param_rhs(2)=0.d0
CASE DEFAULT
    param_mat(2,2)=1.d0
    param_rhs(2)=self%p_fixed
END SELECT
!---VSC current
IF((self%Z0_target>-1.d98).AND.(.NOT.self%soft))THEN
    param_mat(3,:)=[gf(2),gp(2),gvc(2)]
    param_rhs(3)=-gvac(2)
ELSE
    param_mat(3,3)=1.d0
    param_rhs(3)=0.d0
END IF
IF(self%soft)THEN
    !---Soft targets: scale factors are free parameters of the coil fit
    IF(self%soft_saddle>0)equil%saddle_targets(1:2,self%soft_saddle)=pt
    mat_save=param_mat(1:2,1:2)
    param_psi(1)%f=>psi_f
    param_psi(2)%f=>psi_p
    CALL static_coil_fit(self,a,mat_save,param_rhs(1:2),param_psi)
ELSE
    pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL lapack_matinv(3,param_mat,ierr)
    oft_env%pm=pm_save
    IF(ierr/=0)THEN
        IF(self%eval_status==static_eval_ok)self%eval_status=static_eval_singular
    ELSE
        param_rhs=MATMUL(param_mat,param_rhs)
        !---Fixed coils: present currents plus VSC current
        IF((.NOT.self%fit_coils).AND.(ncoils>0))THEN
            self%coil_target=equil%coil_currs+device%coil_vcont(1:ncoils)*param_rhs(3)
            self%vcont_set=param_rhs(3)
        END IF
    END IF
END IF
!---Accept the new values, or restore the previous ones if the equations could not be solved
IF(self%eval_status==static_eval_ok)THEN
    IF(.NOT.ALL(ieee_is_finite(param_rhs)))self%eval_status=static_eval_nonfinite
    IF(ncoils>0)THEN
        IF(.NOT.ALL(ieee_is_finite(self%coil_target)))self%eval_status=static_eval_nonfinite
    END IF
END IF
IF(self%eval_status==static_eval_ok)THEN
    self%f_scale=param_rhs(1)
    self%p_scale=param_rhs(2)
ELSE
    self%vcont_set=vcont_prev
    IF(ncoils>0)self%coil_target=target_prev
END IF
IF(ALLOCATED(target_prev))DEALLOCATE(target_prev)
IF(need_flux)THEN
    CALL psi_f%delete()
    CALL psi_p%delete()
    CALL psi_tmp%delete()
    DEALLOCATE(psi_f,psi_p,psi_tmp)
END IF
IF(ALLOCATED(coil_save))THEN
    DO i=1,ncoils
        device%psi_coil(i)%f=>coil_save(i)%f
    END DO
    DEALLOCATE(coil_save)
END IF
DEBUG_STACK_POP
end subroutine static_param_solve
!------------------------------------------------------------------------------
!> Coil currents of a static solve from the least-squares target fit (@ref oft_gs::gs_fit_isoflux "gs_fit_isoflux")
!!
!! For hard global targets the fit uses the non-coil flux, which is the first block of `a`. For soft targets it
!! uses the flux from fixed boundary values, with the plasma flux of the unit source terms as free parameters
!! (as in @ref oft_gs::gs_solve "gs_solve"). The equilibrium's coil currents, VSC current and flux are restored.
!! If the fit fails `eval_status` is set and the coil current targets are not changed.
!------------------------------------------------------------------------------
subroutine static_coil_fit(self,a,plasma_terms,plasma_targets,plasma_psi)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
class(oft_vector), intent(inout) :: a !< Present solution (non-coil flux and coil currents)
real(r8), optional, intent(in) :: plasma_terms(:,:) !< Plasma target terms for soft targets
real(r8), optional, intent(inout) :: plasma_targets(:) !< Plasma target values for soft targets (scale factors on output)
type(oft_vector_ptr), optional, intent(inout) :: plasma_psi(:) !< Plasma flux of the unit source terms for soft targets
INTEGER(i4) :: i,ierr,ncoils
REAL(r8) :: vcont_save
REAL(r8), POINTER, DIMENSION(:) :: vals
REAL(r8), ALLOCATABLE, DIMENSION(:) :: coil_save
CLASS(oft_vector), POINTER :: psi_full
DEBUG_STACK_PUSH
ncoils=self%gs_device%ncoils
NULLIFY(vals,psi_full)
!---Save full flux (set in apply_mfop), used for the gradient weights of the isoflux targets
CALL self%gs_equil%psi%new(psi_full)
CALL psi_full%add(0.d0,1.d0,self%gs_equil%psi)
ALLOCATE(coil_save(ncoils))
coil_save=self%gs_equil%coil_currs
vcont_save=self%gs_equil%vcontrol_val
IF(PRESENT(plasma_terms))THEN
    CALL self%gs_equil%psi%set(0.d0)
    IF(ASSOCIATED(self%psi_bc))CALL self%gs_equil%psi%add(0.d0,1.d0,self%psi_bc)
    CALL self%gs_equil%fit_isoflux(psi_full,ierr,plasma_terms,plasma_targets,plasma_psi)
ELSE
    CALL a%get_local(vals,1)
    CALL self%gs_equil%psi%restore_local(vals)
    DEALLOCATE(vals)
    IF(self%iron)THEN
        !---Non-coil flux for the coil fluxes of the present permeability (set in static_param_solve)
        CALL self%gs_equil%psi%add(0.d0,1.d0,psi_full)
        CALL a%get_local(vals,2)
        DO i=1,ncoils
            CALL self%gs_equil%psi%add(1.d0,-vals(i),self%gs_device%psi_coil(i)%f)
        END DO
        DEALLOCATE(vals)
    END IF
    CALL self%gs_equil%fit_isoflux(psi_full,ierr)
END IF
IF(ierr/=0)THEN
    self%eval_status=static_eval_fit
ELSE
    self%coil_target=self%gs_equil%coil_currs+self%gs_device%coil_vcont(1:ncoils)*self%gs_equil%vcontrol_val
    self%vcont_set=self%gs_equil%vcontrol_val
END IF
!---Restore equilibrium state
self%gs_equil%coil_currs=coil_save
self%gs_equil%vcontrol_val=vcont_save
CALL self%gs_equil%psi%add(0.d0,1.d0,psi_full)
CALL psi_full%delete()
DEALLOCATE(psi_full,coil_save)
DEBUG_STACK_POP
end subroutine static_coil_fit
!------------------------------------------------------------------------------
!> Rebuild the G-S operator and the coil fluxes used by the targets for new iron permeabilities (static solves)
!!
!! In a static solve with iron regions the permeability of each iron region is the value set by the B-H curve
!! for the present flux (@ref oft_gs::gs_iron_mu "gs_iron_mu"), without the relaxation of
!! @ref oft_gs::gs_update_mu "gs_update_mu". The residual then includes the change of the G-S operator from the
!! permeability of the vacuum operator (@ref static_iron_apply), and the targets use the G-S operator
!! (`device%dels`, for the plasma flux of the unit sources) and the coil fluxes (`psi_fit`) for the present
!! permeability, as @ref oft_gs::gs_solve "gs_solve" does after @ref oft_gs::gs_update_mu "gs_update_mu". The
!! unknowns keep the coil fluxes at the start of the solve (`device%psi_coil`), so a converged solution is a fixed
!! point of the Picard iteration with the permeability updated from the flux. Each rebuild costs one matrix
!! assembly and factorization and one linear solve per coil.
!------------------------------------------------------------------------------
subroutine static_iron_refresh(self,mu_reg)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
real(r8), intent(in) :: mu_reg(:) !< Relative permeability of each region [nreg]
INTEGER(i4) :: i
LOGICAL :: pm_save
CLASS(oft_vector), POINTER :: rhs_tmp
TYPE(gs_factory), POINTER :: device
DEBUG_STACK_PUSH
device=>self%gs_device
DO i=1,device%mesh%nc
    IF(device%mag_suscep(device%mesh%reg(i))<-1.d98)CYCLE
    device%mu_cell(i)=mu_reg(device%mesh%reg(i))
END DO
pm_save=oft_env%pm; oft_env%pm=.FALSE.
IF(device%free)THEN
    CALL build_dels(device%dels,device,'free')
ELSE
    CALL build_dels(device%dels,device,'zerob')
END IF
device%lu_solver%refactor=.TRUE.
DO i=1,device%ncoils
    CALL gs_vacuum_solve(device,self%psi_fit(i)%f,self%coil_src(i)%f)
END DO
IF(ASSOCIATED(self%psi_vcont))THEN
    CALL self%psi_vcont%set(0.d0)
    DO i=1,device%ncoils
        CALL self%psi_vcont%add(1.d0,device%coil_vcont(i),self%psi_fit(i)%f)
    END DO
END IF
IF(ASSOCIATED(self%rhs_bc))THEN
    NULLIFY(rhs_tmp)
    CALL self%rhs_bc%new(rhs_tmp)
    CALL rhs_tmp%add(0.d0,1.d0,self%rhs_bc)
    CALL self%psi_bc%set(0.d0)
    CALL device%lu_solver%apply(self%psi_bc,rhs_tmp)
    CALL rhs_tmp%delete()
    DEALLOCATE(rhs_tmp)
END IF
oft_env%pm=pm_save
self%iron_mu=mu_reg
self%niron_refresh=self%niron_refresh+1
DEBUG_STACK_POP
end subroutine static_iron_refresh
!------------------------------------------------------------------------------
!> Change the unknowns and vacuum operator of a static iron solve to the permeability of the present iterate
!!
!! Called at each Newton iteration, after the residual evaluation at the iterate (which rebuilds the G-S operator
!! and `psi_fit` for its permeability, see @ref static_iron_refresh). The non-coil flux of the iterate and of the
!! saved initial guess is changed to use `psi_fit` as the coil fluxes (\f$ \psi_{nc} \leftarrow \psi_{nc} +
!! \sum_i I_i (\psi_{coil,i} - \psi_{fit,i}) \f$), `psi_fit` is copied to the coil fluxes of the device, and the
!! vacuum operator and its preconditioner are rebuilt for that permeability (`mu0_cell`, which the vacuum operator
!! always uses, see @ref build_vac_op). The residual, which depends only on the total flux and the
!! coil currents, is unchanged, but the vacuum operator and preconditioner then include the present permeability,
!! and the flux rows no longer depend on the coil currents through the change of permeability.
!!
!! The Jacobian products (@ref oft_tmaker_td_jfop) do not rebuild the G-S operator and `psi_fit` (one matrix
!! factorization and one solve per coil). Instead, the change of the residual with the permeability of each iron
!! region used by the targets is computed here by finite differences (one rebuild per iron region), and these
!! columns are added in the Jacobian products, which gives the full Jacobian for a few rebuilds per Newton
!! iteration. They are not needed (or computed) with fixed coil currents and no `R0`, `Z0` or soft targets.
!------------------------------------------------------------------------------
subroutine static_iron_rebase(self,a)
class(oft_tmaker_td), intent(inout) :: self !< Time-dependent solver object
class(oft_vector), intent(inout) :: a !< Present iterate (non-coil flux and coil currents)
INTEGER(i4) :: i
TYPE(gs_factory), POINTER :: device
DEBUG_STACK_PUSH
device=>self%mfop%gs_device
IF(device%ncoils>0)THEN
    CALL rebase_vec(a)
    CALL rebase_vec(self%psi_tmp)
    DO i=1,device%ncoils
        CALL device%psi_coil(i)%f%add(0.d0,1.d0,self%mfop%psi_fit(i)%f)
    END DO
END IF
self%mfop%mu0_cell=device%mu_cell
CALL build_vac_op(self%mfop,self%mfop%vac_op)
CALL self%vac_pre%update(.TRUE.)
!---The targets depend on the permeability only through the coil fluxes and G-S operator they use
IF(self%mfop%fit_coils.OR.self%mfop%soft.OR.(self%mfop%R0_target>0.d0).OR.(self%mfop%Z0_target>-1.d98))THEN
    CALL iron_columns()
ELSE
    self%mfop%iron_cols_set=.FALSE.
END IF
DEBUG_STACK_POP
CONTAINS
!> Change of the residual at the iterate with the permeability of each iron region used by the targets
subroutine iron_columns()
INTEGER(i4) :: k
REAL(r8) :: dmu
REAL(r8), ALLOCATABLE, DIMENSION(:) :: mu_k,mu_p
CLASS(oft_vector), POINTER :: r0
TYPE(oft_tmaker_td_mfop), POINTER :: mfop
mfop=>self%mfop
IF(.NOT.ASSOCIATED(mfop%iron_cols))THEN
    ALLOCATE(mfop%iron_cols(SIZE(mfop%iron_regs)))
    DO k=1,SIZE(mfop%iron_regs)
        CALL a%new(mfop%iron_cols(k)%f)
    END DO
END IF
NULLIFY(r0)
CALL a%new(r0)
ALLOCATE(mu_k(SIZE(mfop%iron_mu)),mu_p(SIZE(mfop%iron_mu)))
mu_k=mfop%iron_mu
mfop%iron_cols_set=.FALSE.
mfop%iron_frozen=.TRUE.
CALL mfop%apply(a,r0)
DO k=1,SIZE(mfop%iron_regs)
    dmu=1.d-6*mu_k(mfop%iron_regs(k))
    mu_p=mu_k
    mu_p(mfop%iron_regs(k))=mu_k(mfop%iron_regs(k))+dmu
    CALL static_iron_refresh(mfop,mu_p)
    CALL mfop%apply(a,mfop%iron_cols(k)%f)
    CALL mfop%iron_cols(k)%f%add(1.d0/dmu,-1.d0/dmu,r0)
END DO
CALL static_iron_refresh(mfop,mu_k)
mfop%iron_frozen=.FALSE.
mfop%iron_cols_set=.TRUE.
CALL r0%delete()
DEALLOCATE(r0,mu_k,mu_p)
end subroutine iron_columns
!> Change the non-coil flux of one vector to the coil fluxes in `psi_fit`
subroutine rebase_vec(vec)
class(oft_vector), intent(inout) :: vec !< Vector to change (non-coil flux and coil currents)
INTEGER(i4) :: k
REAL(r8), POINTER, DIMENSION(:) :: psi_vals,coil_vals,old_vals,new_vals
NULLIFY(psi_vals,coil_vals,old_vals,new_vals)
CALL vec%get_local(psi_vals,1)
CALL vec%get_local(coil_vals,2)
DO k=1,device%ncoils
    CALL device%psi_coil(k)%f%get_local(old_vals)
    CALL self%mfop%psi_fit(k)%f%get_local(new_vals)
    psi_vals=psi_vals+coil_vals(k)*(old_vals-new_vals)
END DO
CALL vec%restore_local(psi_vals,1)
DEALLOCATE(psi_vals,coil_vals,old_vals,new_vals)
end subroutine rebase_vec
end subroutine static_iron_rebase
!------------------------------------------------------------------------------
!> Add the change of the G-S operator from the permeability of the vacuum operator (static iron solves)
!!
!! Adds \f$ dt \sum_c (1/\mu_c - 1/\mu_{0,c}) K_c \psi \f$ to the flux rows (except boundary rows), where
!! \f$ K_c \f$ is the element matrix of \f$ \nabla \cdot (1/R) \nabla \f$ of each iron cell (as in
!! @ref oft_gs::build_dels "build_dels"), \f$ \mu_c \f$ is the permeability of its region and
!! \f$ \mu_{0,c} \f$ that in the vacuum operator.
!------------------------------------------------------------------------------
subroutine static_iron_apply(self,mu_reg,psi_vals,b_vals)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
real(r8), intent(in) :: mu_reg(:) !< Relative permeability of each region [nreg]
real(r8), intent(in) :: psi_vals(:) !< Total flux (local values, first block)
real(r8), intent(inout) :: b_vals(:) !< Residual (local values, first block updated)
INTEGER(i4) :: i,m,jr,jc
INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: j
REAL(r8) :: vol,det,goptmp(3,3),pt(3),fac
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: gop,lop
CLASS(oft_bmesh), POINTER :: mesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep
DEBUG_STACK_PUSH
mesh=>self%gs_device%mesh
lag_rep=>self%gs_device%fe_rep
ALLOCATE(j(lag_rep%nce),gop(3,lag_rep%nce),lop(lag_rep%nce,lag_rep%nce))
DO i=1,mesh%nc
    IF(self%gs_device%mag_suscep(mesh%reg(i))<-1.d98)CYCLE
    fac=1.d0/mu_reg(mesh%reg(i))-1.d0/self%mu0_cell(i)
    IF(fac==0.d0)CYCLE
    lop=0.d0
    DO m=1,lag_rep%quad%np
        CALL mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
        det=vol*lag_rep%quad%wts(m)
        pt=mesh%log2phys(i,lag_rep%quad%pts(:,m))
        DO jc=1,lag_rep%nce
            CALL oft_blag_geval(lag_rep,i,jc,lag_rep%quad%pts(:,m),gop(:,jc),goptmp)
        END DO
        DO jr=1,lag_rep%nce
            DO jc=1,lag_rep%nce
                lop(jr,jc)=lop(jr,jc)+DOT_PRODUCT(gop(1:2,jr),gop(1:2,jc))*det/(pt(1)+gs_epsilon)
            END DO
        END DO
    END DO
    CALL lag_rep%ncdofs(i,j)
    DO jr=1,lag_rep%nce
        IF(lag_rep%be(j(jr)))CYCLE
        b_vals(j(jr))=b_vals(j(jr))+self%dt*fac*DOT_PRODUCT(lop(jr,:),psi_vals(j))
    END DO
END DO
DEALLOCATE(j,gop,lop)
DEBUG_STACK_POP
end subroutine static_iron_apply
!------------------------------------------------------------------------------
!> Gradient of a flux field at a point
!------------------------------------------------------------------------------
function static_grad(self,psi,pt) result(gpsi)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
class(oft_vector), target, intent(inout) :: psi !< Flux field
real(r8), intent(in) :: pt(2) !< Location [R,Z]
real(r8) :: gpsi(3)
INTEGER(i4) :: cell
REAL(r8) :: f(3),goptmp(3,3),v
TYPE(oft_lag_bginterp) :: psi_geval
cell=0
CALL bmesh_findcell(self%gs_device%fe_rep%mesh,cell,pt,f)
CALL self%gs_device%fe_rep%mesh%jacobian(cell,f,goptmp,v)
psi_geval%u=>psi
CALL psi_geval%setup(self%gs_device%fe_rep)
CALL psi_geval%interp(cell,f,goptmp,gpsi)
CALL psi_geval%delete()
end function static_grad
!------------------------------------------------------------------------------
!> \f$ F*F' \f$ scale factor that gives the diamagnetic flux target for the present flux
!!
!! Solves \f$ \Phi_{dia}(s) = \sum_k w_k (\textrm{sign}(F_0) \sqrt{s f_k + F_0^2} - F_0) \f$ = target by Newton's
!! method, where \f$ f_k \f$ and \f$ w_k \f$ are the \f$ F*F' \f$ flux function and quadrature weight (divided by R)
!! at each source point (as in @ref oft_gs::gs_source "gs_source"). The scale is limited so \f$ F^2 \f$ does not fall
!! below \f$ (F_0/10)^2 \f$ at any flux in the plasma, as in @ref oft_gs::gs_solve "gs_solve". If no such scale reaches
!! the target (or the flux does not depend on it) the last scale is returned with `met=.FALSE.`
!------------------------------------------------------------------------------
subroutine static_dflux_scale(self,dfl_vals,dfl_n,fscale,met)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
real(r8), intent(in) :: dfl_vals(:,:,:) !< \f$ F*F' \f$ function and weight of each source point
integer(i4), intent(in) :: dfl_n(:) !< Number of source points in each cell
real(r8), intent(out) :: fscale !< Scale factor
logical, intent(out) :: met !< Is the target reached?
INTEGER(i4) :: i,k,it
REAL(r8) :: f0,sgn,res,dres,fsamp,frange(2),srange(2),sprev,tol
f0=self%F%f_offset
sgn=SIGN(1.d0,f0)
!---Range of f at the source points and over the plasma, and of scale factors that keep F^2 above its floor
frange=0.d0
DO i=1,SIZE(dfl_n)
    DO k=1,dfl_n(i)
        frange=[MIN(frange(1),dfl_vals(1,k,i)),MAX(frange(2),dfl_vals(1,k,i))]
    END DO
END DO
DO i=0,100
    fsamp=self%F%f(self%gs_equil%plasma_bounds(1) &
        + (self%gs_equil%plasma_bounds(2)-self%gs_equil%plasma_bounds(1))*REAL(i,8)/1.d2)
    frange=[MIN(frange(1),fsamp),MAX(frange(2),fsamp)]
END DO
srange=[-1.d99,1.d99]
IF(frange(2)>0.d0)srange(1)=-0.99d0*f0**2/frange(2)
IF(frange(1)<0.d0)srange(2)=-0.99d0*f0**2/frange(1)
!---Newton iteration within that range
fscale=MIN(MAX(self%f_scale,srange(1)),srange(2))
DO it=1,50
    CALL dflux_res()
    IF(ABS(dres)<1.d-30)EXIT ! Does not depend on the scale factor (no F*F' source)
    sprev=fscale
    fscale=MIN(MAX(fscale-res/dres,srange(1)),srange(2))
    IF(ABS(fscale-sprev)<=1.d-14*MAX(ABS(fscale),1.d-14))EXIT
END DO
!---Compare the diamagnetic flux for this scale factor to the target
CALL dflux_res()
met=ABS(res)<=tol
CONTAINS
!> Difference from the target, its derivative, and the tolerance for a target that is reached
subroutine dflux_res()
REAL(r8) :: arg,phi_vac
res=0.d0
dres=0.d0
phi_vac=0.d0
DO i=1,SIZE(dfl_n)
    DO k=1,dfl_n(i)
        arg=MAX(fscale*dfl_vals(1,k,i)+f0**2,1.d-30)
        res=res+dfl_vals(2,k,i)*(sgn*SQRT(arg)-f0)
        dres=dres+dfl_vals(2,k,i)*sgn*dfl_vals(1,k,i)/(2.d0*SQRT(arg))
        phi_vac=phi_vac+dfl_vals(2,k,i)*ABS(f0)
    END DO
END DO
res=res*self%gs_equil%psiscale-self%gs_equil%dflux_target
dres=dres*self%gs_equil%psiscale
!---Relative to the target, or to the vacuum toroidal flux in the plasma for targets near zero
tol=1.d-6*ABS(self%gs_equil%dflux_target)+1.d-10*ABS(phi_vac*self%gs_equil%psiscale)
end subroutine dflux_res
end subroutine static_dflux_scale
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine apply_gs_mat(self,a,b)
class(tMaker_td_mat), intent(inout) :: self !< NL operator object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
integer(4) :: i,n,ne
real(8), pointer, dimension(:) :: avals,bvals,cvals
class(oft_vector), pointer :: fe_a,fe_b
DEBUG_STACK_PUSH
!---Vacuum, conductor, coil, and boundary terms (augmented space if coils are present)
CALL self%mfop%vac_op%apply(a,b)
!---Total poloidal flux in the FE space, including coil contributions (as in apply_mfop)
ne=self%mfop%gs_device%fe_rep%ne
NULLIFY(avals,bvals,cvals,fe_a,fe_b)
CALL a%get_local(avals)
DO i=1,self%mfop%gs_device%ncoils
    CALL self%mfop%gs_device%psi_coil(i)%f%get_local(cvals)
    avals(1:ne)=avals(1:ne)+avals(ne+i)*cvals
END DO
!---Plasma contribution
CALL self%mfop%gs_device%fe_rep%vec_create(fe_a)
CALL self%mfop%gs_device%fe_rep%vec_create(fe_b)
CALL fe_a%restore_local(avals(1:ne))
CALL self%mat%apply(fe_a,fe_b)
CALL fe_b%get_local(cvals)
n=SIZE(self%lim_vals,DIM=2)
DO i=1,n
    cvals=cvals+self%lim_vals(:,i)*avals(self%lim_nodes(i))
    cvals=cvals+self%ax_vals(:,i)*avals(self%ax_nodes(i))
END DO
CALL b%get_local(bvals)
bvals(1:ne)=bvals(1:ne)+cvals
CALL b%restore_local(bvals)
CALL fe_a%delete()
CALL fe_b%delete()
DEALLOCATE(avals,bvals,cvals,fe_a,fe_b)
DEBUG_STACK_POP
end subroutine apply_gs_mat
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine delete_gs_mat(self)
class(tMaker_td_mat), intent(inout) :: self !< NL operator object
IF(ASSOCIATED(self%mat))THEN
    CALL self%mat%delete()
    DEALLOCATE(self%mat)
END IF
NULLIFY(self%mfop)
IF(ASSOCIATED(self%lim_nodes))DEALLOCATE(self%lim_nodes)
IF(ASSOCIATED(self%lim_vals))DEALLOCATE(self%lim_vals)
IF(ASSOCIATED(self%ax_nodes))DEALLOCATE(self%ax_nodes)
IF(ASSOCIATED(self%ax_vals))DEALLOCATE(self%ax_vals)
end subroutine delete_gs_mat
! !------------------------------------------------------------------------------
! !> Needs docs
! !------------------------------------------------------------------------------
! subroutine update_lims(self,a)
! class(oft_tmaker_td), intent(inout) :: self !< NL operator object
! class(oft_vector), target, intent(inout) :: a !< Source field
! integer(i4) :: i,m,jr,jc,ilim,imax,itmp
! integer(i4), allocatable :: j(:)
! real(r8) :: vol,det,goptmp(3,3),elapsed_time,pt(3),eta_tmp,psi_tmp,ip_p,ip_f
! real(r8) :: dpsi_tmp(2),p_source,f_source,psi_lim,psi_max,eta_source,max_tmp,lim_tmp
! real(r8), allocatable :: rop(:),gop(:,:),lop(:,:),vals_loc(:)
! real(r8), pointer, dimension(:) :: pol_vals,rhs_vals,pvals
! class(oft_vector), pointer :: ptmp
! logical :: curved
! ! type(oft_timer) :: mytimer
! DEBUG_STACK_PUSH
! ! WRITE(*,*)'Hi'
! ! IF(oft_debug_print(1))THEN
! !   WRITE(*,'(2X,A)')'Constructing Poloidal flux time-advance operator'
! !   CALL mytimer%tick()
! ! END IF
! !------------------------------------------------------------------------------
! ! Get local vector values
! !------------------------------------------------------------------------------
! IF(self%allow_xpoints)THEN
!     self%gs_eq%psi=>a
!     CALL gs_update_bounds(self%gs_eq)
! ELSE
! NULLIFY(pol_vals,rhs_vals,ptmp,pvals)
! CALL a%get_local(pol_vals)
! !---Get O-point and limiter
! psi_max=-1.d99; psi_lim=1.d99
! !$omp parallel private(i,j,jr,max_tmp,lim_tmp,itmp)
! allocate(j(oft_blagrange%nce))
! max_tmp=-1.d99; lim_tmp=1.d99
! itmp=0
! !$omp do
! DO i=1,oft_blagrange%mesh%nc
!     IF(oft_blagrange%mesh%reg(i)==1)THEN
!     call oft_blagrange%ncdofs(i,j)
!     do jr=1,oft_blagrange%nce
!         IF(pol_vals(j(jr))>max_tmp)THEN
!         max_tmp=pol_vals(j(jr))
!         itmp=j(jr)
!         END IF
!     end do
!     END IF
! END DO
! !$omp critical
! IF(max_tmp>psi_max)THEN
!     psi_max=max_tmp
!     imax=itmp
! END IF
! !$omp end critical
! !$omp barrier
! !$omp do
! DO i=1,self%gs_eq%nlimiter_nds
!     IF(ABS(psi_max-pol_vals(self%gs_eq%limiter_nds(i)))<ABS(psi_max-lim_tmp))THEN
!     lim_tmp=pol_vals(self%gs_eq%limiter_nds(i))
!     itmp=self%gs_eq%limiter_nds(i)
!     END IF
! END DO
! !DO i=1,oft_blagrange%mesh%nc
! !  IF(oft_blagrange%mesh%reg(i)==8)THEN
! !    call oft_blagrange%ncdofs(i,j)
! !    do jr=1,oft_blagrange%nce
! !      IF(ABS(psi_max-pol_vals(j(jr)))<ABS(psi_max-lim_tmp))lim_tmp=pol_vals(j(jr))
! !    end do
! !  END IF
! !END DO
! !$omp critical
! IF(ABS(psi_max-lim_tmp)<ABS(psi_max-psi_lim))THEN
!     psi_lim=lim_tmp
!     ilim=itmp
! END IF
! !$omp end critical
! deallocate(j)
! !$omp end parallel
! ! WRITE(*,*)'Psi',psi_max,psi_lim
! IF(ABS(psi_max-psi_lim)<1.d-8)THEN
!     psi_max=psi_lim+1.d-8
!     ! DEALLOCATE(pol_vals)
!     ! RETURN
! END IF
! DEALLOCATE(pol_vals)
! self%gs_eq%plasma_bounds=[psi_lim,psi_max]
! END IF
! ! self%psi_max=psi_max
! ! self%psi_lim=psi_lim
! self%F%plasma_bounds=self%gs_eq%plasma_bounds ![psi_lim,psi_max]
! self%P%plasma_bounds=self%gs_eq%plasma_bounds ![psi_lim,psi_max]
! !---Report time
! ! IF(oft_debug_print(1))THEN
! !   elapsed_time=mytimer%tock()
! !   WRITE(*,'(4X,A,ES11.4)')'Assembly time = ',elapsed_time
! ! END IF
! DEBUG_STACK_POP
! end subroutine update_lims
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
SUBROUTINE tMaker_td_mfnk_update(a)
CLASS(oft_vector), TARGET, INTENT(inout) :: a
! CALL active_tMaker_td%mfop%update_lims(a)
!---Static iron solves: unknowns and vacuum operator for the permeability of the present iterate
IF(active_tMaker_td%mfop%iron)CALL static_iron_rebase(active_tMaker_td,a)
CALL active_tMaker_td%mfmat%update(a)
! CALL build_jop(active_tMaker_td%mfop,adv_op,a)
!CALL active_tMaker_td%adv_solver%update(.TRUE.)
END SUBROUTINE tMaker_td_mfnk_update
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine build_jop(self,mat,a)
class(oft_tmaker_td_mfop), target, intent(inout) :: self
class(tMaker_td_mat), intent(inout) :: mat
class(oft_vector), target, intent(inout) :: a
integer(i4) :: i,m,jr,jc,cell
integer(i4), allocatable :: j(:)
real(r8) :: vol,det,goptmp(3,3),elapsed_time,pt(3),gs_source,ftmp(3)
real(r8) :: psi_lim,psi_max,psi_tmp,max_tmp,lim_tmp,psi_norm,vcont_val
real(r8), allocatable :: rop(:),lop(:,:),lim_loc(:),ax_loc(:)
real(r8), allocatable :: lim_weights(:),ax_weights(:)
logical :: curved,in_bounds
real(r8), pointer, dimension(:) :: pol_vals,rhs_vals
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
CLASS(oft_vector), POINTER :: oft_lag_vec
type(oft_timer) :: mytimer
CLASS(oft_bmesh), POINTER :: mesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep
DEBUG_STACK_PUSH
!CALL build_vac_op(mat)
!RETURN
mesh=>self%gs_device%mesh
lag_rep=>self%gs_device%fe_rep
IF(oft_debug_print(1))THEN
    WRITE(*,'(2X,A)')'Constructing Toroidal flux time-advance operator'
    CALL mytimer%tick()
END IF
!------------------------------------------------------------------------------
! Allocate matrix
!------------------------------------------------------------------------------
IF(.NOT.ASSOCIATED(mat%mat))THEN
    CALL gs_mat_create(self%gs_device%fe_rep,mat%mat)
    ALLOCATE(mat%lim_nodes(lag_rep%nce),mat%lim_vals(lag_rep%ne,lag_rep%nce))
    ALLOCATE(mat%ax_nodes(lag_rep%nce),mat%ax_vals(lag_rep%ne,lag_rep%nce))
    mat%lim_vals=0.d0
    mat%ax_vals=0.d0
ELSE
    CALL mat%mat%zero
    mat%lim_vals=0.d0
    mat%ax_vals=0.d0
END IF
mat%mfop=>self
NULLIFY(pol_vals)
CALL a%get_local(pol_vals)
!---Update plasma boundary
! self%gs_equil%psi=>a
IF(self%gs_device%ncoils>0)THEN
    NULLIFY(rhs_vals)
    DO i=1,self%gs_device%ncoils
        CALL self%gs_device%psi_coil(i)%f%get_local(rhs_vals)
        vcont_val=pol_vals(lag_rep%ne+self%gs_device%ncoils+1)*self%gs_device%coil_vcont(i)
        pol_vals(1:lag_rep%ne)=pol_vals(1:lag_rep%ne)+(pol_vals(lag_rep%ne+i)+vcont_val)*rhs_vals
    END DO
    DEALLOCATE(rhs_vals)
END IF
CALL self%gs_equil%psi%restore_local(pol_vals(1:self%gs_equil%psi%n))
CALL gs_update_bounds(self%gs_equil,track_opoint=.TRUE.)
allocate(lim_weights(lag_rep%nce))
cell=0
CALL bmesh_findcell(mesh,cell,self%gs_equil%lim_point,ftmp)
call lag_rep%ncdofs(cell,mat%lim_nodes)
do jc=1,lag_rep%nce ! Loop over degrees of freedom
  call oft_blag_eval(lag_rep,cell,jc,ftmp,lim_weights(jc))
end do
allocate(ax_weights(lag_rep%nce))
cell=0
CALL bmesh_findcell(mesh,cell,self%gs_equil%o_point,ftmp)
call lag_rep%ncdofs(cell,mat%ax_nodes)
do jc=1,lag_rep%nce ! Loop over degrees of freedom
  call oft_blag_eval(lag_rep,cell,jc,ftmp,ax_weights(jc))
end do
! !---
! self%gs_eq%psi=>a !psi_sol
! CALL gs_update_bounds(self%gs_eq)
! lim_tmp=1.d99
! DO i=1,mesh%np
!     IF(SQRT(SUM((self%gs_eq%lim_point-mesh%r(1:2,i))**2))<lim_tmp)THEN
!         mat%lim_node=i
!         lim_tmp=SQRT(SUM((self%gs_eq%lim_point-mesh%r(1:2,i))**2))
!     END IF
! END DO
! WRITE(*,*)mat%lim_node
self%F%plasma_bounds=self%gs_equil%plasma_bounds
self%P%plasma_bounds=self%gs_equil%plasma_bounds
psi_norm=self%gs_equil%plasma_bounds(2)-self%gs_equil%plasma_bounds(1)
!---Rule for the plasma integrals at the LCFS, as in the residual (apply_mfop)
CALL gs_plasma_rule_setup(self%gs_equil,rule,ncut_max,clipped)
!------------------------------------------------------------------------------
! Operator integration
!------------------------------------------------------------------------------
!$omp parallel private(j,rop,det,lop,curved,goptmp,m,vol,jc,jr,pt,psi_tmp, &
!$omp in_bounds,gs_source,lim_loc,ax_loc,cut_pts,cut_wts,qpts,qwts,nq)
allocate(j(lag_rep%nce)) ! Local DOF and matrix indices
allocate(rop(lag_rep%nce))
allocate(lop(lag_rep%nce,lag_rep%nce),lim_loc(lag_rep%nce),ax_loc(lag_rep%nce))
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!$omp do schedule(static)
!ordered
do i=1,mesh%nc
    IF(mesh%reg(i)/=1)CYCLE ! Plasma terms only (vacuum and conductor terms are in vac_op)
    !---Get local to global DOF mapping
    call lag_rep%ncdofs(i,j)
    !---Get local reconstructed operators
    lop=0.d0; lim_loc=0.d0; ax_loc=0.d0
    do m=1,lag_rep%quad%np ! Loop over quadrature points
        call mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
        det=vol*lag_rep%quad%wts(m)
        pt=mesh%log2phys(i,lag_rep%quad%pts(:,m))
        psi_tmp=0.d0
        do jc=1,lag_rep%nce ! Loop over degrees of freedom
            call oft_blag_eval(lag_rep,i,jc,lag_rep%quad%pts(:,m),rop(jc))
            psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
        end do
        gs_source=0.d0
        IF(.NOT.clipped)THEN ! Point test (cut cells: source terms added below)
            in_bounds=gs_test_bounds(self%gs_equil,pt).AND.(psi_tmp>self%gs_equil%plasma_bounds(1))
            IF(in_bounds)THEN
                gs_source=self%dt*(self%p_scale*pt(1)*pt(1)*self%P%Fpp(psi_tmp) &
                + self%f_scale*0.5d0*self%F%fpp(psi_tmp))
            END IF
        END IF
        IF(gs_source==0.d0)CYCLE ! No plasma here (psi_norm may be zero without a plasma)
        !---Compute local matrix contributions
        do jr=1,lag_rep%nce
            ax_loc(jr) = ax_loc(jr) + &
              rop(jr)*gs_source*(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm*det/(pt(1)+gs_epsilon)
            lim_loc(jr) = lim_loc(jr) + &
              rop(jr)*gs_source*(1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)*det/(pt(1)+gs_epsilon)
            do jc=1,lag_rep%nce
            lop(jr,jc) = lop(jr,jc) - rop(jr)*rop(jc)*gs_source*det/(pt(1)+gs_epsilon)
            end do
        end do
    end do
    !---Plasma source terms with cut cells: points of the plasma part of the cell; quadrature weights held fixed.
    !   Where psi is at or below psi_LCFS the residual holds the flux functions at their LCFS values (apply_mfop),
    !   so it does not vary with psi there and those points add nothing.
    IF(clipped)THEN
        CALL gs_plasma_cell_quad(self%gs_equil,i,rule,pol_vals,cut_pts,cut_wts,nq,qpts,qwts)
        DO m=1,nq
            CALL mesh%jacobian(i,qpts(:,m),goptmp,vol)
            det=vol*qwts(m)
            pt=mesh%log2phys(i,qpts(:,m))
            psi_tmp=0.d0
            DO jc=1,lag_rep%nce
                CALL oft_blag_eval(lag_rep,i,jc,qpts(:,m),rop(jc))
                psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
            END DO
            IF(psi_tmp<=self%gs_equil%plasma_bounds(1))CYCLE
            gs_source=self%dt*(self%p_scale*pt(1)*pt(1)*self%P%Fpp(psi_tmp) &
              + self%f_scale*0.5d0*self%F%fpp(psi_tmp))
            IF(gs_source==0.d0)CYCLE
            DO jr=1,lag_rep%nce
                ax_loc(jr) = ax_loc(jr) + &
                  rop(jr)*gs_source*(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm*det/(pt(1)+gs_epsilon)
                lim_loc(jr) = lim_loc(jr) + &
                  rop(jr)*gs_source*(1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)*det/(pt(1)+gs_epsilon)
                DO jc=1,lag_rep%nce
                    lop(jr,jc) = lop(jr,jc) - rop(jr)*rop(jc)*gs_source*det/(pt(1)+gs_epsilon)
                END DO
            END DO
        END DO
    END IF
    !---Apply bc to local matrix
    DO jr=1,lag_rep%nce
        IF(lag_rep%be(j(jr)))THEN
            lop(jr,:)=0.d0
            lim_loc(jr)=0.d0
            ax_loc(jr)=0.d0
        END IF
    END DO
    !---Add local values to global matrix
    !!$omp ordered
    call mat%mat%atomic_add_values(j,j,lop,lag_rep%nce,lag_rep%nce)
    DO jc=1,lag_rep%nce
    DO jr=1,lag_rep%nce
        !$omp atomic
        mat%lim_vals(j(jr),jc)=mat%lim_vals(j(jr),jc)+lim_loc(jr)*lim_weights(jc)
        !$omp atomic
        mat%ax_vals(j(jr),jc)=mat%ax_vals(j(jr),jc)+ax_loc(jr)*ax_weights(jc)
    END DO
    END DO
    !!$omp end ordered
end do
deallocate(j,rop,lop,lim_loc,ax_loc,cut_pts,cut_wts)
!$omp end parallel
DEALLOCATE(pol_vals,lim_weights,ax_weights)
!---Plasma bounds are fixed in full-domain mode
IF(self%gs_device%full_domain)THEN
    mat%lim_vals=0.d0
    mat%ax_vals=0.d0
END IF
! !---Set diagonal entries for dirichlet rows
! ALLOCATE(lop(1,1),j(1))
! lop(1,1)=1.d0
! DO i=1,lag_rep%nbe
!   IF(.NOT.lag_rep%linkage%leo(i))CYCLE
!   j=lag_rep%lbe(i)
!   call mat%add_values(j,j,lop,1,1)
! END DO
! DEALLOCATE(j,lop)
!---Assemble matrix
CALL lag_rep%vec_create(oft_lag_vec)
CALL mat%mat%assemble(oft_lag_vec)
CALL oft_lag_vec%delete
DEALLOCATE(oft_lag_vec)
!---Report time
IF(oft_debug_print(1))THEN
    elapsed_time=mytimer%tock()
    WRITE(*,'(4X,A,ES11.4)')'Assembly time = ',elapsed_time
END IF
DEBUG_STACK_POP
end subroutine build_jop
!------------------------------------------------------------------------------
!> Build the vacuum time-advance operator (with the permeability `mu0_cell` in static iron solves)
!------------------------------------------------------------------------------
subroutine build_vac_op(self,mat)
class(oft_tmaker_td_mfop), intent(inout) :: self !< NL operator object
class(oft_matrix), pointer, intent(inout) :: mat !< Vacuum operator (output)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: mu_save
!---Static iron solves: permeability of the coil fluxes of the unknowns (see static_iron_rebase)
IF(ASSOCIATED(self%mu0_cell))THEN
    ALLOCATE(mu_save(SIZE(self%mu0_cell)))
    mu_save=self%gs_device%mu_cell
    self%gs_device%mu_cell=self%mu0_cell
END IF
IF(self%gs_device%free)THEN
    CALL build_dels(mat,self%gs_device,'free',self%dt,self%dt)
ELSE
    CALL build_dels(mat,self%gs_device,'zerob',self%dt,self%dt)
END IF
IF(ALLOCATED(mu_save))THEN
    self%gs_device%mu_cell=mu_save
    DEALLOCATE(mu_save)
END IF
end subroutine build_vac_op
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine build_linearized(self,lhs_mat,rhs_mat,a,sigma,include_bounds,sigma_plasma)
class(oft_tmaker_td_mfop), intent(inout) :: self
class(oft_matrix), pointer, intent(inout) :: rhs_mat,lhs_mat
class(oft_vector), target, intent(inout) :: a
real(8), intent(in) :: sigma
LOGICAL, INTENT(in) :: include_bounds
real(8), intent(in) :: sigma_plasma
integer(i4) :: i,m,jr,jc,rowtmp(1),lim_node,ax_node,cell,nnonaxi
integer(i4), allocatable :: j(:),bnd_nodes(:)
real(r8) :: vol,det,goptmp(3,3),elapsed_time,pt(3),eta_source,gs_source,ax_tmp,ftmp(3)
real(r8) :: psi_lim,psi_max,psi_tmp,max_tmp,lim_tmp,psi_norm,lim_source,ax_source
real(r8), allocatable :: rop(:),gop(:,:),lhs_vals(:,:),rhs_vals(:,:),lim_loc(:),ax_loc(:)
real(r8), allocatable :: lim_weights(:),ax_weights(:)
logical :: curved,in_bounds
integer(i4), allocatable, dimension(:) :: dense_flag
real(r8), pointer, dimension(:) :: eta_vals,pol_vals,lim_vals,ax_vals,nonaxi_tmp
real(r8), pointer, dimension(:,:) :: nonaxi_vals
type(oft_1d_int), pointer, dimension(:) :: bc_nodes
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
TYPE(oft_quad_type) :: lcfs_quad
REAL(r8), ALLOCATABLE :: lcfs_pts(:,:),lcfs_wts(:)
REAL(r8) :: lcfs_src
INTEGER(i4) :: nlcfs,kv,jv(3)
CLASS(oft_vector), POINTER :: oft_lag_vec
TYPE(oft_graph_ptr) :: graphs(1,1)
TYPE(oft_graph), TARGET :: graph1,graph2
TYPE(oft_native_pattern), POINTER :: pattern
LOGICAL :: same_graph
type(oft_timer) :: mytimer
CLASS(oft_bmesh), POINTER :: smesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep
DEBUG_STACK_PUSH
smesh=>self%gs_device%mesh
lag_rep=>self%gs_device%fe_rep
IF(oft_debug_print(1))THEN
    WRITE(*,'(2X,A)')'Constructing Toroidal flux time-advance operator'
    CALL mytimer%tick()
END IF
NULLIFY(pol_vals,eta_vals)
! CALL eta_vec%get_local(eta_vals)
CALL a%get_local(pol_vals)
!---Update plasma boundary
self%gs_equil%psi=>a
! CALL self%gs_equil%psi%restore_local(pol_vals(1:self%gs_equil%psi%n))
CALL gs_update_bounds(self%gs_equil,track_opoint=.TRUE.)
allocate(bnd_nodes(2*lag_rep%nce),lim_weights(lag_rep%nce),ax_weights(lag_rep%nce))
IF(include_bounds)THEN
    cell=0
    CALL bmesh_findcell(smesh,cell,self%gs_equil%lim_point,ftmp)
    call lag_rep%ncdofs(cell,bnd_nodes(1:lag_rep%nce))
    do jc=1,lag_rep%nce ! Loop over degrees of freedom
    call oft_blag_eval(lag_rep,cell,jc,ftmp,lim_weights(jc))
    end do
    cell=0
    CALL bmesh_findcell(smesh,cell,self%gs_equil%o_point,ftmp)
    call lag_rep%ncdofs(cell,bnd_nodes(lag_rep%nce+1:2*lag_rep%nce))
    do jc=1,lag_rep%nce ! Loop over degrees of freedom
    call oft_blag_eval(lag_rep,cell,jc,ftmp,ax_weights(jc))
    end do
END IF
!---
nnonaxi=self%gs_device%region_info%nnonaxi
!------------------------------------------------------------------------------
! Allocate matrix
!------------------------------------------------------------------------------
IF(.NOT.ASSOCIATED(lhs_mat))THEN
    CALL lag_rep%vec_create(oft_lag_vec)
    !---
    graph1%nr=lag_rep%ne
    graph1%nrg=lag_rep%global%ne
    graph1%nc=lag_rep%ne
    graph1%ncg=lag_rep%global%ne
    graph1%nnz=lag_rep%nee
    graph1%kr=>lag_rep%kee
    graph1%lc=>lag_rep%lee
    !---Add dense blocks for non-contiguous regions
    IF(nnonaxi>0)THEN
        !---Add dense blocks
        ALLOCATE(dense_flag(lag_rep%ne))
        dense_flag=0
        DO m=1,self%gs_device%region_info%nnonaxi
            dense_flag(self%gs_device%region_info%noaxi_nodes(m)%v)=m
        END DO
        CALL graph_add_dense_blocks(graph1,graph2,dense_flag,self%gs_device%region_info%noaxi_nodes)
        NULLIFY(graph1%kr,graph1%lc)
        graph1%nnz=graph2%nnz
        graph1%kr=>graph2%kr
        graph1%lc=>graph2%lc
        DEALLOCATE(dense_flag)
    END IF
    !---Create matrix (keeping its pattern for the LHS if the graph is not augmented)
    graphs(1,1)%g=>graph1
    NULLIFY(pattern)
    same_graph=(.NOT.self%gs_device%free).AND.(.NOT.include_bounds)
    IF(same_graph)THEN
      CALL create_matrix(rhs_mat,graphs,oft_lag_vec,oft_lag_vec,pattern=pattern)
    ELSE
      CALL create_matrix(rhs_mat,graphs,oft_lag_vec,oft_lag_vec)
    END IF
    NULLIFY(graphs(1,1)%g)
    !---Add dense block for boundary
    IF(self%gs_device%free)THEN
        ALLOCATE(bc_nodes(1))
        bc_nodes(1)%n=lag_rep%nbe
        bc_nodes(1)%v=>lag_rep%lbe
        ALLOCATE(dense_flag(lag_rep%ne))
        dense_flag=0
        dense_flag(bc_nodes(1)%v)=1
        !---Add dense blocks
        CALL graph_add_dense_blocks(graph1,graph2,dense_flag,bc_nodes)
        NULLIFY(graph1%kr,graph1%lc)
        graph1%nnz=graph2%nnz
        graph1%kr=>graph2%kr
        graph1%lc=>graph2%lc
        DEALLOCATE(dense_flag)
    END IF
    !---Add dense blocks
    IF(include_bounds)THEN
        CALL graph_add_full_col(graph1,graph2,2*lag_rep%nce,bnd_nodes)
        NULLIFY(graph1%kr,graph1%lc)
        graph1%nnz=graph2%nnz
        graph1%kr=>graph2%kr
        graph1%lc=>graph2%lc
    END IF
    !---Create matrix (sharing the RHS pattern if the graph is unchanged)
    graphs(1,1)%g=>graph1
    IF(same_graph)THEN
      CALL create_matrix(lhs_mat,graphs,oft_lag_vec,oft_lag_vec,pattern=pattern)
      CALL native_pattern_release(pattern)
    ELSE
      CALL create_matrix(lhs_mat,graphs,oft_lag_vec,oft_lag_vec)
    END IF
    ALLOCATE(lim_vals(a%n),ax_vals(a%n))
    lim_vals=0.d0; ax_vals=0.d0
    NULLIFY(graphs(1,1)%g)
    !---Cleanup
    CALL oft_lag_vec%delete
    DEALLOCATE(oft_lag_vec)
ELSE
    CALL oft_abort("Matrices should not be allocated","build_linearized",__FILE__)
    ! CALL rhs_mat%zero
    ! CALL lhs_mat%mat%zero
    ! lhs_mat%lim_vals=0.d0
END IF
! WRITE(*,*)mat%lim_node
self%F%plasma_bounds=self%gs_equil%plasma_bounds
self%P%plasma_bounds=self%gs_equil%plasma_bounds
psi_norm=self%gs_equil%plasma_bounds(2)-self%gs_equil%plasma_bounds(1)
!------------------------------------------------------------------------------
! Operator integration
!------------------------------------------------------------------------------
IF(nnonaxi>0)THEN
    ALLOCATE(nonaxi_vals(self%gs_device%region_info%block_max+1,nnonaxi))
    nonaxi_vals=0.d0
END IF
!---Rule for the plasma integrals at the LCFS, as in the equilibrium (gs_source)
CALL gs_plasma_rule_setup(self%gs_equil,rule,ncut_max,clipped)
!---LCFS term (motion of the plasma part with psi - psi_LCFS) only with the bounding-flux terms: with psi_LCFS
!   held fixed, the boundary of a diverted plasma would move through the X-point, where 1/|grad psi| diverges
IF(clipped.AND.include_bounds)CALL set_quad_1d(lcfs_quad,lag_rep%order+2)
!$omp parallel private(j,rop,gop,det,lhs_vals,rhs_vals,curved,goptmp,m,vol,jc,jr,pt,psi_tmp, &
!$omp in_bounds,eta_source,gs_source,lim_loc,lim_source,ax_source,ax_loc,nonaxi_tmp, &
!$omp cut_pts,cut_wts,qpts,qwts,nq,lcfs_pts,lcfs_wts,lcfs_src,nlcfs,kv,jv)
allocate(j(lag_rep%nce)) ! Local DOF and matrix indices
allocate(rop(lag_rep%nce),gop(3,lag_rep%nce)) ! Reconstructed gradient operator
allocate(lhs_vals(lag_rep%nce,lag_rep%nce),lim_loc(lag_rep%nce))
allocate(rhs_vals(lag_rep%nce,lag_rep%nce),ax_loc(lag_rep%nce))
IF(nnonaxi>0)allocate(nonaxi_tmp(lag_rep%nce))
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
IF(clipped.AND.include_bounds)ALLOCATE(lcfs_pts(3,lcfs_quad%np),lcfs_wts(lcfs_quad%np))
!$omp do schedule(static)
!ordered
do i=1,lag_rep%mesh%nc
    ! IF(smesh%reg(i)==1)CYCLE
    !---Get local to global DOF mapping
    call lag_rep%ncdofs(i,j)
    !---Get local reconstructed operators
    lhs_vals=0.d0; lim_loc=0.d0; ax_loc=0.d0; rhs_vals=0.d0
    IF(nnonaxi>0)nonaxi_tmp=0.d0
    do m=1,lag_rep%quad%np ! Loop over quadrature points
        call lag_rep%mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
        det=vol*lag_rep%quad%wts(m)
        pt=smesh%log2phys(i,lag_rep%quad%pts(:,m))
        psi_tmp=0.d0
        do jc=1,lag_rep%nce ! Loop over degrees of freedom
            call oft_blag_eval(lag_rep,i,jc,lag_rep%quad%pts(:,m),rop(jc))
            call oft_blag_geval(lag_rep,i,jc,lag_rep%quad%pts(:,m),gop(:,jc),goptmp)
            psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
        end do
        eta_source=0.d0; gs_source=0.d0; lim_source=0.d0; ax_source=0.d0
        IF(smesh%reg(i)==1)THEN
            IF(.NOT.clipped)THEN ! Point test (cut cells: source terms added below)
                in_bounds=gs_test_bounds(self%gs_equil,pt).AND.(psi_tmp>self%gs_equil%plasma_bounds(1))
                IF(in_bounds)THEN
                    gs_source=(self%p_scale*pt(1)*pt(1)*self%P%Fpp(psi_tmp) &
                        + self%f_scale*0.5d0*self%F%fpp(psi_tmp))
                    lim_source=gs_source*(1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)
                    ax_source=gs_source*(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm
                END IF
            END IF
            eta_source=sigma_plasma
        ELSE IF(smesh%reg(i)>1.AND.(self%eta_reg(smesh%reg(i))>0.d0))THEN
            eta_source=1.d0/self%eta_reg(smesh%reg(i))
        END IF
        !---Compute local matrix contributions
        do jr=1,lag_rep%nce
            lim_loc(jr) = lim_loc(jr) + rop(jr)*lim_source*det/(pt(1)+gs_epsilon)
            ax_loc(jr) = ax_loc(jr) + rop(jr)*ax_source*det/(pt(1)+gs_epsilon)
            do jc=1,lag_rep%nce
                lhs_vals(jr,jc) = lhs_vals(jr,jc) + (DOT_PRODUCT(gop(1:2,jr),gop(1:2,jc)) &
                    - rop(jr)*rop(jc)*gs_source)*det/(pt(1)+gs_epsilon)
                rhs_vals(jr,jc) = rhs_vals(jr,jc) + rop(jr)*rop(jc)*eta_source*det/(pt(1)+gs_epsilon)
            end do
            IF(nnonaxi>0.AND.self%gs_device%region_info%reg_map(smesh%reg(i))>0)THEN
                nonaxi_tmp(jr)=nonaxi_tmp(jr) + rop(jr)*eta_source*det/(pt(1)+gs_epsilon)
            END IF
        end do
        IF(nnonaxi>0.AND.self%gs_device%region_info%reg_map(smesh%reg(i))>0)THEN
            !$omp atomic
            nonaxi_vals(self%gs_device%region_info%block_max+1,self%gs_device%region_info%reg_map(smesh%reg(i))) = &
              nonaxi_vals(self%gs_device%region_info%block_max+1,self%gs_device%region_info%reg_map(smesh%reg(i))) + det
        END IF
    end do
    !---Plasma source terms with cut cells: points of the plasma part of the cell. Where psi is at or below
    !   psi_LCFS the source holds the flux functions at their LCFS values (gs_source), so it does not vary with
    !   psi, psi_LCFS or psi_axis there and those points add nothing; the variation of the plasma part itself is
    !   the LCFS term below
    IF(clipped.AND.(smesh%reg(i)==1))THEN
        CALL gs_plasma_cell_quad(self%gs_equil,i,rule,pol_vals,cut_pts,cut_wts,nq,qpts,qwts)
        DO m=1,nq
            CALL lag_rep%mesh%jacobian(i,qpts(:,m),goptmp,vol)
            det=vol*qwts(m)
            pt=smesh%log2phys(i,qpts(:,m))
            psi_tmp=0.d0
            DO jc=1,lag_rep%nce
                CALL oft_blag_eval(lag_rep,i,jc,qpts(:,m),rop(jc))
                psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
            END DO
            IF(psi_tmp<=self%gs_equil%plasma_bounds(1))CYCLE
            gs_source=(self%p_scale*pt(1)*pt(1)*self%P%Fpp(psi_tmp) &
                + self%f_scale*0.5d0*self%F%fpp(psi_tmp))
            lim_source=gs_source*(1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)
            ax_source=gs_source*(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm
            DO jr=1,lag_rep%nce
                lim_loc(jr) = lim_loc(jr) + rop(jr)*lim_source*det/(pt(1)+gs_epsilon)
                ax_loc(jr) = ax_loc(jr) + rop(jr)*ax_source*det/(pt(1)+gs_epsilon)
                DO jc=1,lag_rep%nce
                    lhs_vals(jr,jc) = lhs_vals(jr,jc) - rop(jr)*rop(jc)*gs_source*det/(pt(1)+gs_epsilon)
                END DO
            END DO
        END DO
        !---LCFS term: the plasma part moves with psi - psi_LCFS (linear interpolant L of its vertex values), so
        !   the source varies by the contour integral of (source at the LCFS)*dL/|grad L| along L = 0
        !   (gs_plasma_cell_lcfs_quad). dL = sum_k lambda_k dpsi_k - dpsi_LCFS: vertex columns and limiter term.
        nlcfs=0
        IF(include_bounds)CALL gs_plasma_cell_lcfs_quad(self%gs_equil,i,pol_vals(smesh%lc(:,i)),lcfs_quad, &
          nlcfs,lcfs_pts,lcfs_wts)
        IF(nlcfs>0)THEN
            DO kv=1,3 ! Local indices of the vertex DOFs
                jv(kv)=0
                DO jc=1,lag_rep%nce
                    IF(j(jc)==smesh%lc(kv,i))jv(kv)=jc
                END DO
                IF(jv(kv)==0)CALL oft_abort('Vertex DOF not found','build_linearized',__FILE__)
            END DO
            DO m=1,nlcfs
                CALL lag_rep%mesh%jacobian(i,lcfs_pts(:,m),goptmp,vol)
                pt=smesh%log2phys(i,lcfs_pts(:,m))
                psi_tmp=0.d0
                DO jc=1,lag_rep%nce
                    CALL oft_blag_eval(lag_rep,i,jc,lcfs_pts(:,m),rop(jc))
                    psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
                END DO
                psi_tmp=MAX(psi_tmp,self%gs_equil%plasma_bounds(1))
                lcfs_src=(self%p_scale*pt(1)*pt(1)*self%P%Fp(psi_tmp) &
                    + self%f_scale*0.5d0*self%F%fp(psi_tmp))/(pt(1)+gs_epsilon)*2.d0*vol*lcfs_wts(m)
                DO jr=1,lag_rep%nce
                    DO kv=1,3
                        lhs_vals(jr,jv(kv)) = lhs_vals(jr,jv(kv)) - rop(jr)*lcfs_pts(kv,m)*lcfs_src
                    END DO
                    lim_loc(jr) = lim_loc(jr) + rop(jr)*lcfs_src
                END DO
            END DO
        END IF
    END IF
    !---Apply bc to local matrix
    DO jr=1,lag_rep%nce
        IF(lag_rep%be(j(jr)))THEN
            rhs_vals(jr,:)=0.d0
            rhs_vals(:,jr)=0.d0
            lhs_vals(jr,:)=0.d0
            ! lhs_vals(:,jr)=0.d0
            lim_loc(jr)=0.d0
            ax_loc(jr)=0.d0
        END IF
    END DO
    lhs_vals=lhs_vals-sigma*rhs_vals
    !---Add local values to global matrix
    !!$omp ordered
    call rhs_mat%atomic_add_values(j,j,rhs_vals,lag_rep%nce,lag_rep%nce)
    call lhs_mat%atomic_add_values(j,j,lhs_vals,lag_rep%nce,lag_rep%nce)
    DO jr=1,lag_rep%nce
        !$omp atomic
        lim_vals(j(jr))=lim_vals(j(jr))+lim_loc(jr)
        !$omp atomic
        ax_vals(j(jr))=ax_vals(j(jr))+ax_loc(jr)
    END DO
    IF(nnonaxi>0.AND.self%gs_device%region_info%reg_map(smesh%reg(i))>0)THEN
        DO jr=1,lag_rep%nce
          !$omp atomic
          nonaxi_vals(self%gs_device%region_info%node_mark(smesh%reg(i),j(jr)),self%gs_device%region_info%reg_map(smesh%reg(i))) = &
            nonaxi_vals(self%gs_device%region_info%node_mark(smesh%reg(i),j(jr)),self%gs_device%region_info%reg_map(smesh%reg(i))) &
            + nonaxi_tmp(jr)
        END DO
    END IF
    !!$omp end ordered
end do
IF(nnonaxi>0)THEN
    !$omp do schedule(dynamic,1)
    !ordered
    do i=1,lag_rep%mesh%nc
        IF(self%gs_device%region_info%reg_map(smesh%reg(i))==0)CYCLE
        !---Get local to global DOF mapping
        call lag_rep%ncdofs(i,j)
        !---Get local reconstructed operators
        lim_loc=0.d0
        do m=1,lag_rep%quad%np ! Loop over quadrature points
            call lag_rep%mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
            det=vol*lag_rep%quad%wts(m)
            do jc=1,lag_rep%nce ! Loop over degrees of freedom
                call oft_blag_eval(lag_rep,i,jc,lag_rep%quad%pts(:,m),rop(jc))
                lim_loc(jc) = lim_loc(jc) + rop(jc)*det
            end do
        end do
        lim_loc=-lim_loc/nonaxi_vals(self%gs_device%region_info%block_max+1,self%gs_device%region_info%reg_map(smesh%reg(i)))
        !---Add local values to global matrix
        m=self%gs_device%region_info%reg_map(smesh%reg(i))
        !!$omp ordered
        do jc=1,lag_rep%nce
            call rhs_mat%atomic_add_values(j(jc:jc),self%gs_device%region_info%noaxi_nodes(m)%v, &
              lim_loc(jc)*nonaxi_vals(:,m),1,self%gs_device%region_info%noaxi_nodes(m)%n)
            call lhs_mat%atomic_add_values(j(jc:jc),self%gs_device%region_info%noaxi_nodes(m)%v, &
              -sigma*lim_loc(jc)*nonaxi_vals(:,m),1,self%gs_device%region_info%noaxi_nodes(m)%n)
        end do
        !!$omp end ordered
    end do
END IF
deallocate(j,rop,gop,lhs_vals,lim_loc,ax_loc,rhs_vals,cut_pts,cut_wts)
IF(nnonaxi>0)deallocate(nonaxi_tmp)
IF(clipped.AND.include_bounds)DEALLOCATE(lcfs_pts,lcfs_wts)
!$omp end parallel
IF(clipped.AND.include_bounds)CALL lcfs_quad%delete()
DEALLOCATE(pol_vals)
IF(nnonaxi>0)DEALLOCATE(nonaxi_vals)
IF(include_bounds)THEN
  ALLOCATE(j(1),lhs_vals(1,1))
  DO jr=1,lag_rep%nce
    j=bnd_nodes(jr)
    DO i=1,lag_rep%ne
        lhs_vals=lim_vals(i)*lim_weights(jr)
        rowtmp=i
        CALL lhs_mat%add_values(rowtmp,j,lhs_vals,1,1)
    END DO
    j=bnd_nodes(lag_rep%nce+jr)
    DO i=1,lag_rep%ne
        lhs_vals=ax_vals(i)*ax_weights(jr)
        rowtmp=i
        CALL lhs_mat%add_values(rowtmp,j,lhs_vals,1,1)
    END DO
  END DO
  DEALLOCATE(j,lhs_vals)
END IF
DEALLOCATE(bnd_nodes,lim_weights,ax_weights)
DEALLOCATE(lim_vals,ax_vals)
CALL set_bcmat(self%gs_device,lhs_mat)
!---Assemble matrix
CALL lag_rep%vec_create(oft_lag_vec)
CALL rhs_mat%assemble(oft_lag_vec)
CALL lhs_mat%assemble(oft_lag_vec)
CALL oft_lag_vec%delete
DEALLOCATE(oft_lag_vec)
!---Report time
IF(oft_debug_print(1))THEN
    elapsed_time=mytimer%tock()
    WRITE(*,'(4X,A,ES11.4)')'Assembly time = ',elapsed_time
END IF
DEBUG_STACK_POP
end subroutine build_linearized
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine apply_wrap(self,a,b)
class(eig_wrapper), intent(inout) :: self !< NL operator object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result of metric function
class(oft_vector), pointer :: tmp_vec
CALL a%new(tmp_vec)
CALL self%rhs_mat%apply(a,tmp_vec)
CALL self%lhs_inv%apply(b,tmp_vec)
CALL tmp_vec%delete()
DEALLOCATE(tmp_vec)
DEBUG_STACK_POP
end subroutine apply_wrap
end module oft_gs_td
