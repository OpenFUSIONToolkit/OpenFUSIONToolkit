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
USE oft_base
USE oft_sort, ONLY: sort_array, search_array
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell
USE oft_mesh_local_util, ONLY: mesh_local_findedge
USE oft_quadrature, ONLY: oft_quad_type
USE oft_gauss_quadrature, ONLY: set_quad_1d
USE oft_stitching, ONLY: seam_list
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_graph, oft_graph_ptr, oft_vector_ptr, map_list
USE oft_la_utils, ONLY: create_matrix, graph_add_dense_blocks, graph_add_full_col, create_vector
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
USE oft_blag_operators, ONLY: oft_lag_brinterp
USE axi_green, ONLY: green
USE oft_gs, ONLY: gs_epsilon, flux_func, gs_factory, gs_equil, gs_update_bounds, &
    gs_test_bounds, gs_mat_create, compute_bcmat, set_bcmat, build_dels, &
    gs_plasma_rule_setup, gs_plasma_cell_quad, gs_plasma_cell_lcfs_quad
USE mhd_utils, ONLY: mu0
IMPLICIT NONE
#include "local.h"
integer(i4), parameter :: maxextrap = 2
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
!> Needs docs
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: tMaker_td_mat
    integer(4), pointer, dimension(:) :: lim_nodes => NULL() !< List of nodes defining limiter flux
    integer(4), pointer, dimension(:) :: ax_nodes => NULL() !< List of nodes defining O-point flux
    real(8), pointer, dimension(:,:) :: lim_vals => NULL() !< Basis function values for limiter nodes
    real(8), pointer, dimension(:,:) :: ax_vals => NULL() !< Basis function values for O-point nodes
    real(8), pointer, dimension(:) :: lim_wts => NULL() !< Interpolation weights of \f$ \psi_{LCFS} \f$ at `lim_nodes`
    real(8), pointer, dimension(:) :: ax_wts => NULL() !< Interpolation weights of \f$ \psi_{axis} \f$ at `ax_nodes`
    class(oft_matrix), pointer :: mat => NULL() !< Plasma contribution to the Jacobian (FE space only)
    type(oft_tmaker_td_mfop), pointer :: mfop => NULL() !< Time-advance operator (provides vacuum operator and coils)
contains
    !> Apply the operator
    procedure :: apply_real => apply_gs_mat
    !> Delete operator, deallocating internal storage
    procedure :: delete => delete_gs_mat
end type tMaker_td_mat
!---------------------------------------------------------------------------------
!> Shift-invert operator for the linearized system without plasma inertia
!!
!! Applies \f$ (K - \sigma M_{\sigma})^{-1} M_{\sigma} \f$, optionally projected onto the flux constraint
!! \f$ w^T x = 0 \f$ (see eig_gs_td)
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: eig_wrapper
    class(oft_matrix), pointer :: rhs_mat => NULL() !< Conductor matrix \f$ M_{\sigma} \f$
    class(oft_solver), pointer :: lhs_inv => NULL() !< Solver for \f$ K - \sigma M_{\sigma} \f$
    class(oft_vector), pointer :: con_vec => NULL() !< Flux constraint \f$ w_i = \int_P \phi_i / R dA \f$ (if used)
    class(oft_vector), pointer :: con_sol => NULL() !< \f$ L^{-1} w \f$ for the flux constraint
    real(r8) :: con_denom = 0.d0 !< \f$ w^T L^{-1} w \f$
contains
    !> Apply the operator
    procedure :: apply_real => apply_wrap
end type eig_wrapper
!---------------------------------------------------------------------------------
!> Plasma bound terms of the linearized G-S operator, returned by @ref build_linearized
!!
!! The source depends on \f$ \psi_{LCFS} \f$ and \f$ \psi_{axis} \f$ through the normalized flux, and they
!! are interpolations of \f$ \psi \f$ at `lim_point` and `o_point`. The full operator is then
!! \f$ A = A_0 + U V^T \f$, where \f$ A_0 \f$ is the assembled sparse matrix, the columns of \f$ U \f$ are
!! `lim_vals` and `ax_vals` and the columns of \f$ V \f$ hold `lim_wts` at `lim_nodes` and `ax_wts` at
!! `ax_nodes` (zero elsewhere).
!---------------------------------------------------------------------------------
TYPE :: gs_lin_bounds
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: lim_nodes !< DOFs of the cell holding `lim_point` [nce]
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: ax_nodes !< DOFs of the cell holding `o_point` [nce]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: lim_wts !< Basis function values at `lim_point` [nce]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: ax_wts !< Basis function values at `o_point` [nce]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: lim_vals !< Operator column for \f$ \psi_{LCFS} \f$ [ne]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: ax_vals !< Operator column for \f$ \psi_{axis} \f$ [ne]
END TYPE gs_lin_bounds
!---------------------------------------------------------------------------------
!> Solver for \f$ A = A_0 + U V^T \f$ from a solver for \f$ A_0 \f$ (`pre`) and the rank-2 bound terms
!! (see @ref gs_lin_bounds), by the Woodbury identity
!!
!! \f$ A^{-1} b = x_0 - Y C^{-1} V^T x_0 \f$, with \f$ x_0 = A_0^{-1} b \f$, \f$ Y = A_0^{-1} U \f$ and
!! \f$ C = I + V^T Y \f$. \f$ Y \f$ and \f$ C^{-1} \f$ are computed by @ref gs_woodbury_setup, so each
!! solve needs one solve with \f$ A_0 \f$ and two vector updates.
!---------------------------------------------------------------------------------
TYPE, EXTENDS(oft_solver) :: gs_woodbury_solver
  REAL(r8) :: cinv(2,2) = 0.d0 !< Inverse of the capacitance matrix \f$ C = I + V^T Y \f$
  TYPE(oft_vector_ptr) :: v(2) !< Columns of \f$ V \f$ (interpolation weights of \f$ \psi_{LCFS} \f$ and \f$ \psi_{axis} \f$)
  TYPE(oft_vector_ptr) :: y(2) !< Columns of \f$ Y = A_0^{-1} U \f$
CONTAINS
  !> Solve \f$ A u = g \f$
  PROCEDURE :: apply => gs_woodbury_apply
  !> Destroy the solver (and `pre` if requested)
  PROCEDURE :: delete => gs_woodbury_delete
END TYPE gs_woodbury_solver
!---------------------------------------------------------------------------------
!> Direct preconditioner for the time-advance Jacobian (@ref tMaker_td_mat)
!!
!! The vacuum/conductor/coil operator and the sparse plasma Jacobian (with its coil columns) are assembled in
!! the pattern of the vacuum operator and factored, and the bound terms are applied by a Woodbury correction,
!! so this is the exact inverse of the operator applied by @ref apply_gs_mat.
!---------------------------------------------------------------------------------
TYPE, EXTENDS(oft_solver) :: tMaker_td_dpre
  CLASS(oft_matrix), POINTER :: jac => NULL() !< Assembled operator (without the bound terms)
  TYPE(oft_lusolver) :: lu !< Factorization of `jac`
  TYPE(gs_woodbury_solver) :: wood !< Woodbury correction for the bound terms
CONTAINS
  !> Apply the preconditioner
  PROCEDURE :: apply => td_dpre_apply
  !> Destroy the preconditioner
  PROCEDURE :: delete => td_dpre_delete
END TYPE tMaker_td_dpre
!---------------------------------------------------------------------------------
!> Shift-invert operator for the linearized system with plasma inertia
!!
!! The quadratic eigenvalue problem \f$ K x = \mu M_{\sigma} x - \mu^2 M_{\rho} x \f$, with
!! \f$ \mu = -\gamma \f$, is written for \f$ z = [x, \mu x] \f$ as \f$ A z = \mu B z \f$ with
!! \f$ A = [[K, 0], [0, I]] \f$ and \f$ B = [[M_{\sigma}, -M_{\rho}], [I, 0]] \f$. This operator
!! applies \f$ (A - \sigma B)^{-1} B \f$, which needs only a solver for the flux block
!! \f$ K - \sigma M_{\sigma} + \sigma^2 M_{\rho} \f$.
!---------------------------------------------------------------------------------
type, extends(oft_noop_matrix) :: eig_wrapper_inertia
    real(r8) :: sigma = 0.d0 !< Shift \f$ \sigma \f$
    class(oft_matrix), pointer :: rhs_mat => NULL() !< Conductor matrix \f$ M_{\sigma} \f$
    class(oft_matrix), pointer :: mass_mat => NULL() !< Plasma inertia matrix \f$ M_{\rho} \f$
    class(oft_solver), pointer :: lhs_inv => NULL() !< Solver for \f$ K - \sigma M_{\sigma} + \sigma^2 M_{\rho} \f$
    class(oft_vector), pointer :: fe_vec => NULL() !< Template vector for the flux block
    class(oft_vector), pointer :: con_vec => NULL() !< Flux constraint \f$ w_i = \int_P \phi_i / R dA \f$ (if used)
    class(oft_vector), pointer :: con_sol => NULL() !< \f$ L^{-1} w \f$ for the flux constraint
    real(r8) :: con_denom = 0.d0 !< \f$ w^T L^{-1} w \f$
contains
    !> Apply the operator
    procedure :: apply_real => apply_wrap_inertia
end type eig_wrapper_inertia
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
    TYPE(tMaker_td_mat), POINTER :: adv_op => NULL() !< Preconditioner operator
    type(oft_native_gmres_solver), POINTER :: mf_solver => NULL() !< Outer linear solver
    TYPE(oft_lusolver), POINTER :: vac_pre => NULL() !< Preconditioner using vacuum operator
    TYPE(tMaker_td_dpre), POINTER :: dpre => NULL() !< Direct preconditioner with plasma terms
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
subroutine setup_gs_td(self,eq_in,dt,lin_tol,nl_tol,pre_plasma)
class(oft_tmaker_td), intent(inout) :: self !< NL operator object
TYPE(gs_equil), TARGET, INTENT(inout) :: eq_in !< Needs Docs
REAL(8), INTENT(in) :: dt !< Needs Docs
REAL(8), INTENT(in) :: lin_tol !< Needs Docs
REAL(8), INTENT(in) :: nl_tol !< Needs Docs
LOGICAL, INTENT(in) :: pre_plasma !< Include the plasma in the preconditioner (direct solve of the linearized operator at setup)?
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
CALL self%mfmat%setup(self%psi_tmp,self%mfop)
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
!---With plasma terms: direct solve of the linearized operator at setup (@ref tMaker_td_dpre)
IF(pre_plasma.AND.(self%mfop%gs_device%region_info%nnonaxi<=0))THEN
    ALLOCATE(self%adv_op)
    CALL build_jop(self%mfop,self%adv_op,self%psi_sol)
    ALLOCATE(self%dpre)
    CALL td_dpre_build(self%dpre,self%adv_op,self%psi_sol)
    self%mf_solver%pre=>self%dpre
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
    IF(ASSOCIATED(self%adv_op))THEN
        CALL self%adv_op%delete()
        DEALLOCATE(self%adv_op)
    END IF
    !
    CALL self%vac_pre%delete()
    CALL self%mf_solver%delete()
    DEALLOCATE(self%mf_solver,self%vac_pre)
    IF(ASSOCIATED(self%dpre))THEN
        CALL self%dpre%delete()
        DEALLOCATE(self%dpre)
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
    IF(ASSOCIATED(self%dpre))CALL td_dpre_build(self%dpre,self%adv_op,self%psi_sol)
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
DO j=1,4
    ! CALL vector_extrapolate(extrapt,extrap_fields,nextrap,time_val+self%dt,psi_sol)
    !---Apply BCs
    CALL self%mfop%gs_device%zerob_bc%apply(self%rhs)
    IF(self%mfop%gs_device%ncoils>0)THEN
        ! Set Icoil BCs and add voltage to RHS
        CALL self%rhs%get_local(currs_tmp,2)
        DO i=1,self%mfop%gs_device%ncoils
            IF(self%mfop%gs_device%Rcoils(i)<=0.d0)THEN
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
        self%mfop%dt=self%mfop%dt/2.d0
        CALL build_vac_op(self%mfop,self%mfop%vac_op)
        IF(ASSOCIATED(self%adv_op))CALL build_jop(self%mfop,self%adv_op,self%psi_sol)
        IF(ASSOCIATED(self%dpre))CALL td_dpre_build(self%dpre,self%adv_op,self%psi_sol)
        CALL self%vac_pre%update(.TRUE.)
        CALL apply_rhs(self%mfop,self%psi_sol,self%rhs)
        CALL self%mfop%gs_device%zerob_bc%apply(self%rhs) ! TODO: Is this needed?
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
IF(j>4)THEN
    nretry=-nretry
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
!> Compute eigenvalues/eigenvectors of the linearized plasma-conductor system
!!
!! Without inertia the generalized problem \f$ K x = \mu M_{\sigma} x \f$ is solved. If a mass density
!! profile is given, plasma inertia from the motion normal to the flux surfaces (inside the LCFS) is
!! included and the quadratic problem \f$ K x = \mu M_{\sigma} x - \mu^2 M_{\rho} x \f$ is solved instead
!! (see eig_wrapper_inertia). In both cases \f$ \mu = -\gamma \f$ is the decay rate, and the
!! eigenvalues closest to the shift `omega` are returned, sorted by increasing real part. Modes that did
!! not converge are returned last, with a decay rate of 1E99 and a zero eigenvector.
!!
!! With `flux_constraint` the eigenvectors are also constrained by \f$ w^T x = 0 \f$, with
!! \f$ w_i = \int_P \phi_i / R \, dA \f$ over the plasma, through a Lagrange multiplier.
!------------------------------------------------------------------------------
subroutine eig_gs_td(eq_in,neigs,eigs,eig_vecs,omega,include_bounds,eta_plasma,rho_prof,grad_floor,flux_constraint,ierr)
TYPE(gs_equil), TARGET, INTENT(inout) :: eq_in !< Equilibrium to linearize about
INTEGER(4), INTENT(in) :: neigs !< Number of eigenvalues to compute
REAL(r8), INTENT(out) :: eigs(:,:) !< Decay rates [2,neigs] (real, imaginary)
REAL(r8), INTENT(out) :: eig_vecs(:,:) !< Flux eigenvectors (real part for complex pairs) [psi%n,neigs]
REAL(r8), INTENT(in) :: omega !< Shift (decay rate around which to search)
LOGICAL, INTENT(in) :: include_bounds !< Include bounding flux terms for constant normalized profiles?
REAL(r8), INTENT(in) :: eta_plasma !< Plasma resistivity for damping term (negative to disable)
REAL(r8), OPTIONAL, INTENT(in) :: rho_prof(:,:) !< Mass density profile [2,n] (\f$ \hat{\psi} \f$, \f$ \rho \f$ [kg/m^3])
REAL(r8), OPTIONAL, INTENT(in) :: grad_floor !< Floor for \f$ |\nabla \psi| \f$, relative to its plasma maximum
LOGICAL, OPTIONAL, INTENT(in) :: flux_constraint !< Constrain \f$ \int_P \delta\psi / R dA = 0 \f$ over the plasma? (default: false)
INTEGER(i4), OPTIONAL, INTENT(out) :: ierr !< Error flag (0: success, 1: eigensolver error, 2: no plasma for the flux constraint, 3: flux constraint singular at this shift, 4: bound terms singular at this shift)
#ifdef HAVE_ARPACK
CLASS(oft_matrix), POINTER :: lhs_mat,rhs_mat,mass_mat
CLASS(oft_vector), POINTER :: eig_vec,fe_tmp
CLASS(oft_solver), POINTER :: lhs_inv
TYPE(oft_lusolver), TARGET :: adv_pre
TYPE(gs_woodbury_solver), TARGET :: wood_inv
TYPE(gs_lin_bounds) :: bnd
TYPE(oft_vector_ptr) :: uv(2,2)
TYPE(oft_iram_eigsolver) :: arsolver
TYPE(eig_wrapper), TARGET :: wrap_mat
TYPE(eig_wrapper_inertia), TARGET :: wrap_inertia
TYPE(seam_list), POINTER, DIMENSION(:) :: stitch_tmp
TYPE(map_list), POINTER, DIMENSION(:) :: map_tmp
INTEGER(4) :: i,j,col,nev_out,ierr_loc
INTEGER(4), ALLOCATABLE, DIMENSION(:) :: sort_tmp
REAL(8) :: lam0,sigma_plasma,denom,gfloor,con_norm,t0,t_build,t_setup
REAL(8), ALLOCATABLE, DIMENSION(:) :: eig_tmp
REAL(8), ALLOCATABLE, DIMENSION(:,:) :: mu_vals
REAL(8), POINTER, DIMENSION(:) :: vals
REAL(8), ALLOCATABLE, TARGET, DIMENSION(:) :: con_vals
CLASS(oft_vector), POINTER :: con_tmp,con_vec,con_sol
LOGICAL :: do_mass,do_con,use_wood
type(oft_tmaker_td_mfop) :: eig_mfop !< NL operator object
!
ierr_loc=0
do_mass=.FALSE.
IF(PRESENT(rho_prof))do_mass=(SIZE(rho_prof,DIM=2)>0)
gfloor=1.d-2
IF(PRESENT(grad_floor))gfloor=grad_floor
do_con=.FALSE.
IF(PRESENT(flux_constraint))do_con=flux_constraint
CALL eig_mfop%setup(eq_in)
use_wood=include_bounds

!---Build linearized opertors
t0=omp_get_wtime()
NULLIFY(lhs_mat,rhs_mat,mass_mat,eig_vec,vals,con_vec,con_sol,fe_tmp)
IF(do_con)THEN
  ALLOCATE(con_vals(eq_in%device%fe_rep%ne))
  con_vals=0.d0
END IF
sigma_plasma=0.d0
IF(eta_plasma>0.d0)sigma_plasma=1.d0/eta_plasma
!---With include_bounds the bound terms are returned as a rank-2 update of the sparse operator (applied by a
!   Woodbury solver below) instead of dense columns, which would make its factorization much more expensive
IF(use_wood)THEN
  CALL build_ops(bnd)
  lhs_inv=>wood_inv
ELSE
  CALL build_ops()
  lhs_inv=>adv_pre
END IF
t_build=omp_get_wtime()-t0
IF(do_mass)THEN
  wrap_inertia%sigma=omega
  wrap_inertia%rhs_mat=>rhs_mat
  wrap_inertia%mass_mat=>mass_mat
  wrap_inertia%lhs_inv=>lhs_inv
  CALL eq_in%device%fe_rep%vec_create(wrap_inertia%fe_vec)
  !---State vector [x, mu*x]
  ALLOCATE(stitch_tmp(2),map_tmp(2))
  DO i=1,2
    stitch_tmp(i)%s=>eq_in%device%fe_rep%linkage
    map_tmp(i)%m=>eq_in%device%fe_rep%map
  END DO
  CALL create_vector(eig_vec,stitch_tmp,map_tmp)
  DEALLOCATE(stitch_tmp,map_tmp)
  arsolver%A=>wrap_inertia
ELSE
  wrap_mat%rhs_mat=>rhs_mat
  wrap_mat%lhs_inv=>lhs_inv
  CALL eq_in%device%fe_rep%vec_create(eig_vec)
  arsolver%A=>wrap_mat
END IF
!---Factor the sparse operator (on its first solve) and set up the bound-term correction
t0=omp_get_wtime()
adv_pre%A=>lhs_mat
IF(use_wood)THEN
  wood_inv%pre=>adv_pre
  CALL eq_in%device%fe_rep%vec_create(fe_tmp)
  CALL gs_bounds_vecs(bnd,fe_tmp,uv(:,1),uv(:,2))
  CALL gs_woodbury_setup(wood_inv,uv(:,1),uv(:,2),ierr_loc)
  IF(ierr_loc/=0)ierr_loc=4
  CALL fe_tmp%delete()
  DEALLOCATE(fe_tmp)
  DO i=1,2
    DO j=1,2
      CALL uv(i,j)%f%delete()
      DEALLOCATE(uv(i,j)%f)
    END DO
  END DO
END IF
!---Flux constraint w^T x = 0, with w_i = int_P phi_i/R dA (a Lagrange multiplier on the flux block): each
!   solve L u = r becomes u = L^{-1} r - (w^T L^{-1} r / w^T L^{-1} w) L^{-1} w, so L^{-1} w is precomputed
IF(do_con)THEN
  CALL eq_in%device%fe_rep%vec_create(con_vec)
  CALL eq_in%device%fe_rep%vec_create(con_sol)
  CALL eq_in%device%fe_rep%vec_create(con_tmp)
  vals=>con_vals
  CALL con_vec%restore_local(vals)
  CALL con_tmp%restore_local(vals)
  NULLIFY(vals)
  CALL con_sol%set(0.d0)
  !---The projection needs w /= 0 (a plasma) and w^T L^{-1} w /= 0. The latter vanishes only when the shift is
  !   an eigenvalue of the constrained system (the bordered matrix [[L, w], [w^T, 0]] is then singular), just
  !   as L is singular at an eigenvalue of the unconstrained one
  con_norm=SQRT(con_vec%dot(con_vec))
  IF(ierr_loc/=0)THEN
    CONTINUE ! Bound-term correction failed
  ELSE IF(con_norm<=0.d0)THEN
    ierr_loc=2
  ELSE
    CALL lhs_inv%apply(con_sol,con_tmp)
    denom=con_vec%dot(con_sol)
    con_norm=con_norm*SQRT(con_sol%dot(con_sol))
    IF((.NOT.(ABS(denom)<=HUGE(denom))).OR.(.NOT.(con_norm<=HUGE(con_norm))))THEN ! NaN or Inf
      ierr_loc=3
    ELSE IF(ABS(denom)<=1.d-12*con_norm)THEN
      ierr_loc=3
    END IF
  END IF
  IF(do_mass)THEN
    wrap_inertia%con_vec=>con_vec
    wrap_inertia%con_sol=>con_sol
    wrap_inertia%con_denom=denom
  ELSE
    wrap_mat%con_vec=>con_vec
    wrap_mat%con_sol=>con_sol
    wrap_mat%con_denom=denom
  END IF
  CALL con_tmp%delete()
  DEALLOCATE(con_tmp,con_vals)
END IF

!---Setup Arnoldi eig value solver
arsolver%mode=1
arsolver%tol=1.E-8_r8
arsolver%nev=neigs
arsolver%which='LM'
arsolver%its=MAX(50*neigs,300) ! The default (10*neigs) is too few for small neigs
IF(do_mass)THEN ! Alfvenic and conductor time scales: use a larger subspace
  arsolver%ncv=MIN(MAX(4*neigs,20),eig_vec%ng)
END IF
IF(ierr_loc==0)THEN
  IF(.NOT.use_wood)THEN ! Factor here (otherwise done by the first solve), so it is timed as setup
    CALL eq_in%device%fe_rep%vec_create(fe_tmp)
    CALL eq_in%device%fe_rep%vec_create(con_tmp)
    CALL con_tmp%set(0.d0)
    CALL adv_pre%apply(fe_tmp,con_tmp)
    CALL fe_tmp%delete()
    CALL con_tmp%delete()
    DEALLOCATE(fe_tmp,con_tmp)
  END IF
  t_setup=omp_get_wtime()-t0
  t0=omp_get_wtime()
  CALL arsolver%apply(eig_vec,lam0)
  IF(arsolver%info<0)ierr_loc=1
  IF(oft_env%pm.AND.oft_env%head_proc)THEN
    WRITE(*,'(2X,A,3ES11.3)')'Stability timing (build, factor, Arnoldi) [s] = ',t_build,t_setup,omp_get_wtime()-t0
  END IF
END IF

IF(ierr_loc==0)THEN
  !---Map eigenvalues of the shift-invert operator, 1/(mu-omega), back to mu. ARPACK may increase nev by one
  !   to keep a complex pair together, but only the requested number of eigenpairs is stored, and only the
  !   first arsolver%nconv of them converged
  nev_out=SIZE(arsolver%eig_val,DIM=2)
  ALLOCATE(sort_tmp(nev_out),eig_tmp(nev_out),mu_vals(2,nev_out))
  DO i=1,nev_out
    denom=arsolver%eig_val(1,i)**2+arsolver%eig_val(2,i)**2
    IF((i<=arsolver%nconv).AND.(denom>0.d0))THEN
      mu_vals(1,i)=arsolver%eig_val(1,i)/denom+omega
      mu_vals(2,i)=-arsolver%eig_val(2,i)/denom
    ELSE ! Not converged
      mu_vals(:,i)=[1.d99,0.d0]
    END IF
  END DO
  eig_tmp=mu_vals(1,:)
  sort_tmp=[(i,i=1,nev_out)]
  CALL sort_array(eig_tmp,sort_tmp,nev_out)
  DEALLOCATE(eig_tmp)
  !---Copy output
  DO i=1,neigs
    j = sort_tmp(i)
    eigs(:,i)=mu_vals(:,j)
    ! ARPACK stores a complex pair (positive imaginary part first) as the real and imaginary parts
    ! of the first member's eigenvector: use the real part for both members
    col=j
    IF((arsolver%eig_val(2,j)<0.d0).AND.(j>1))col=j-1
    IF(mu_vals(1,j)>1.d98)THEN ! Not converged
      eig_vecs(:,i)=0.d0
    ELSE IF(do_mass)THEN
      vals=>arsolver%eig_vec(:,col)
      CALL eig_vec%restore_slice(vals)
      NULLIFY(vals)
      CALL eig_vec%get_local(vals,1)
      denom=SQRT(SUM(vals**2))
      IF(denom>0.d0)vals=vals/denom
      eig_vecs(:,i)=vals
      DEALLOCATE(vals)
    ELSE
      eig_vecs(:,i)=arsolver%eig_vec(:,col)
    END IF
  END DO
  DEALLOCATE(sort_tmp,mu_vals)
ELSE
    eigs=-1.d99
    eig_vecs=0.d0
END IF
IF(PRESENT(ierr))ierr=ierr_loc

!---Cleanup
IF(use_wood)CALL wood_inv%delete
CALL adv_pre%delete
CALL arsolver%delete
CALL lhs_mat%delete
CALL rhs_mat%delete
CALL eig_vec%delete
DEALLOCATE(lhs_mat,rhs_mat,eig_vec,eig_mfop%eta_reg)
IF(do_mass)THEN
  CALL mass_mat%delete
  CALL wrap_inertia%fe_vec%delete
  DEALLOCATE(mass_mat,wrap_inertia%fe_vec)
END IF
IF(do_con)THEN
  CALL con_vec%delete
  CALL con_sol%delete
  DEALLOCATE(con_vec,con_sol)
END IF
CALL eig_mfop%delete()
#else
eigs=0.d0
eig_vecs=0.d0
IF(PRESENT(ierr))ierr=1
#endif
#ifdef HAVE_ARPACK
CONTAINS
!---Build the linearized operators, with the bound terms returned in `b` if present
SUBROUTINE build_ops(b)
TYPE(gs_lin_bounds), OPTIONAL, INTENT(out) :: b
IF(do_mass)THEN
  IF(do_con)THEN
    CALL build_linearized(eig_mfop,lhs_mat,rhs_mat,eig_mfop%gs_equil%psi,omega,include_bounds,sigma_plasma, &
      mass_mat=mass_mat,rho_prof=rho_prof,grad_floor=gfloor,con_vals=con_vals,bounds=b)
  ELSE
    CALL build_linearized(eig_mfop,lhs_mat,rhs_mat,eig_mfop%gs_equil%psi,omega,include_bounds,sigma_plasma, &
      mass_mat=mass_mat,rho_prof=rho_prof,grad_floor=gfloor,bounds=b)
  END IF
ELSE
  IF(do_con)THEN
    CALL build_linearized(eig_mfop,lhs_mat,rhs_mat,eig_mfop%gs_equil%psi,omega,include_bounds,sigma_plasma, &
      con_vals=con_vals,bounds=b)
  ELSE
    CALL build_linearized(eig_mfop,lhs_mat,rhs_mat,eig_mfop%gs_equil%psi,omega,include_bounds,sigma_plasma, &
      bounds=b)
  END IF
END IF
END SUBROUTINE build_ops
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
real(r8) :: dpsi_tmp(2),p_source,f_source,psi_lim,psi_max,eta_source,max_tmp,lim_tmp
real(r8), allocatable :: rop(:),gop(:,:),lop(:,:),vals_loc(:,:)
real(r8), pointer, dimension(:) :: pol_vals,rhs_vals,alam_vals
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
        p_source=self%p_scale*pt(1)*self%P%Fp(psi_tmp)
        f_source=self%f_scale*0.5d0*self%F%fp(psi_tmp)/(pt(1)+gs_epsilon)
        diag=diag+[f_source,p_source,self%p_scale*self%P%F(psi_tmp)*pt(1)]*det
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
IF(self%ip_target>0.d0.AND.diag(1)>1.d-8)THEN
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
CALL b%restore_local(rhs_vals,add=.TRUE.)
CALL b%new(ptmp)
CALL self%vac_op%apply(a,ptmp)
CALL b%add(1.d0,1.d0,ptmp)
CALL ptmp%delete
DEALLOCATE(ptmp)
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
IF(ASSOCIATED(self%lim_wts))DEALLOCATE(self%lim_wts)
IF(ASSOCIATED(self%ax_wts))DEALLOCATE(self%ax_wts)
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
    ALLOCATE(mat%lim_wts(lag_rep%nce),mat%ax_wts(lag_rep%nce))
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
mat%lim_wts=lim_weights
mat%ax_wts=ax_weights
DEALLOCATE(pol_vals,lim_weights,ax_weights)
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
!> Needs docs
!------------------------------------------------------------------------------
subroutine build_vac_op(self,mat)
class(oft_tmaker_td_mfop), intent(inout) :: self
class(oft_matrix), pointer, intent(inout) :: mat
CALL build_dels(mat,self%gs_device,'free',self%dt,self%dt)
end subroutine build_vac_op
!------------------------------------------------------------------------------
!> Build the operators for the linearized plasma-conductor system
!!
!! The LHS is \f$ K - \sigma M_{\sigma} \f$, where \f$ K \f$ is the linearized G-S operator and
!! \f$ M_{\sigma} \f$ (the RHS) holds the conductor (and optional plasma) conductivity. If `mass_mat`
!! and `rho_prof` are present, the plasma inertia matrix from motion normal to the flux surfaces
!! \f$ M_{\rho} = \mu_0 \int_{P} \rho R \phi_i \phi_j / max(|\nabla \psi_0|^2, \epsilon^2) dA \f$
!! is also built over the plasma region \f$ P \f$ and \f$ \sigma^2 M_{\rho} \f$ is added to the LHS.
!!
!! With `include_bounds` the dependence of the source on \f$ \psi_{LCFS} \f$ and \f$ \psi_{axis} \f$ is
!! added to the LHS as dense columns, along with the motion of the cut-cell LCFS. If `bounds` is present the
!! LCFS motion is added to the LHS (its sparse vertex terms), but the bound terms are returned in `bounds` as a
!! rank-2 update instead of dense columns, whatever `include_bounds` is (see @ref gs_lin_bounds).
!------------------------------------------------------------------------------
subroutine build_linearized(self,lhs_mat,rhs_mat,a,sigma,include_bounds,sigma_plasma,mass_mat,rho_prof,grad_floor,con_vals,bounds)
class(oft_tmaker_td_mfop), intent(inout) :: self !< Time-dependent operator holding the equilibrium
class(oft_matrix), pointer, intent(inout) :: rhs_mat !< Conductivity matrix \f$ M_{\sigma} \f$ (must be unallocated)
class(oft_matrix), pointer, intent(inout) :: lhs_mat !< Shifted operator (must be unallocated)
class(oft_vector), target, intent(inout) :: a !< Equilibrium flux
real(8), intent(in) :: sigma !< Shift \f$ \sigma \f$
LOGICAL, INTENT(in) :: include_bounds !< Include the plasma bound terms (dense columns unless `bounds` is present)?
real(8), intent(in) :: sigma_plasma !< Plasma conductivity for damping term
class(oft_matrix), pointer, optional, intent(inout) :: mass_mat !< Inertia matrix \f$ M_{\rho} \f$ (must be unallocated)
real(8), optional, intent(in) :: rho_prof(:,:) !< Mass density profile [2,n] (\f$ \hat{\psi} \f$, \f$ \rho \f$ [kg/m^3])
real(8), optional, intent(in) :: grad_floor !< Floor for \f$ |\nabla \psi_0| \f$, relative to its maximum in the plasma
real(8), optional, intent(inout) :: con_vals(:) !< Flux constraint \f$ \int_P \phi_i / R dA \f$ (zeroed on input)
TYPE(gs_lin_bounds), OPTIONAL, INTENT(out) :: bounds !< Plasma bound terms, returned instead of dense columns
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
LOGICAL :: same_graph,lcfs_terms,dense_cols,do_mass,do_con
REAL(r8) :: gp2_floor,mass_source,dpsi(2),con_source
REAL(r8), ALLOCATABLE :: mass_vals(:,:),con_loc(:)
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
do_mass=.FALSE.
IF(PRESENT(mass_mat))do_mass=PRESENT(rho_prof).AND.PRESENT(grad_floor)
do_con=PRESENT(con_vals)
NULLIFY(pol_vals,eta_vals)
! CALL eta_vec%get_local(eta_vals)
CALL a%get_local(pol_vals)
!---Update plasma boundary
self%gs_equil%psi=>a
! CALL self%gs_equil%psi%restore_local(pol_vals(1:self%gs_equil%psi%n))
CALL gs_update_bounds(self%gs_equil,track_opoint=.TRUE.)
!---Bound terms (and the cut-cell LCFS motion) with include_bounds or when returned; dense columns only if not returned
lcfs_terms=include_bounds.OR.PRESENT(bounds)
dense_cols=include_bounds.AND.(.NOT.PRESENT(bounds))
allocate(bnd_nodes(2*lag_rep%nce),lim_weights(lag_rep%nce),ax_weights(lag_rep%nce))
IF(lcfs_terms)THEN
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
    same_graph=(.NOT.self%gs_device%free).AND.(.NOT.dense_cols)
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
    IF(dense_cols)THEN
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
!---Inertia matrix and floor for |grad(psi)|^2 (relative to its maximum in the plasma)
gp2_floor=0.d0
IF(do_mass)THEN
    IF(ASSOCIATED(mass_mat))CALL oft_abort("Mass matrix should not be allocated","build_linearized",__FILE__)
    CALL gs_mat_create(lag_rep,mass_mat)
    gp2_floor=(grad_floor**2)*plasma_max_grad2(self,pol_vals)
END IF
!---LCFS term (motion of the plasma part with psi - psi_LCFS) only with the bounding-flux terms: with psi_LCFS
!   held fixed, the boundary of a diverted plasma would move through the X-point, where 1/|grad psi| diverges
IF(clipped.AND.lcfs_terms)CALL set_quad_1d(lcfs_quad,lag_rep%order+2)
!$omp parallel private(j,rop,gop,det,lhs_vals,rhs_vals,curved,goptmp,m,vol,jc,jr,pt,psi_tmp, &
!$omp in_bounds,eta_source,gs_source,lim_loc,lim_source,ax_source,ax_loc,nonaxi_tmp, &
!$omp cut_pts,cut_wts,qpts,qwts,nq,lcfs_pts,lcfs_wts,lcfs_src,nlcfs,kv,jv,mass_vals,mass_source,dpsi,con_loc,con_source)
allocate(j(lag_rep%nce)) ! Local DOF and matrix indices
allocate(rop(lag_rep%nce),gop(3,lag_rep%nce)) ! Reconstructed gradient operator
allocate(lhs_vals(lag_rep%nce,lag_rep%nce),lim_loc(lag_rep%nce))
allocate(rhs_vals(lag_rep%nce,lag_rep%nce),ax_loc(lag_rep%nce))
allocate(mass_vals(lag_rep%nce,lag_rep%nce),con_loc(lag_rep%nce))
IF(nnonaxi>0)allocate(nonaxi_tmp(lag_rep%nce))
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
IF(clipped.AND.lcfs_terms)ALLOCATE(lcfs_pts(3,lcfs_quad%np),lcfs_wts(lcfs_quad%np))
!$omp do schedule(static)
!ordered
do i=1,lag_rep%mesh%nc
    ! IF(smesh%reg(i)==1)CYCLE
    !---Get local to global DOF mapping
    call lag_rep%ncdofs(i,j)
    !---Get local reconstructed operators
    lhs_vals=0.d0; lim_loc=0.d0; ax_loc=0.d0; rhs_vals=0.d0; mass_vals=0.d0; con_loc=0.d0
    IF(nnonaxi>0)nonaxi_tmp=0.d0
    do m=1,lag_rep%quad%np ! Loop over quadrature points
        call lag_rep%mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
        det=vol*lag_rep%quad%wts(m)
        pt=smesh%log2phys(i,lag_rep%quad%pts(:,m))
        psi_tmp=0.d0; dpsi=0.d0
        do jc=1,lag_rep%nce ! Loop over degrees of freedom
            call oft_blag_eval(lag_rep,i,jc,lag_rep%quad%pts(:,m),rop(jc))
            call oft_blag_geval(lag_rep,i,jc,lag_rep%quad%pts(:,m),gop(:,jc),goptmp)
            psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
            dpsi=dpsi+pol_vals(j(jc))*gop(1:2,jc)
        end do
        eta_source=0.d0; gs_source=0.d0; lim_source=0.d0; ax_source=0.d0; mass_source=0.d0; con_source=0.d0
        IF(smesh%reg(i)==1)THEN
            IF(.NOT.clipped)THEN ! Point test (cut cells: source terms added below)
                in_bounds=gs_test_bounds(self%gs_equil,pt).AND.(psi_tmp>self%gs_equil%plasma_bounds(1))
                IF(in_bounds)THEN
                    gs_source=(self%p_scale*pt(1)*pt(1)*self%P%Fpp(psi_tmp) &
                        + self%f_scale*0.5d0*self%F%fpp(psi_tmp))
                    lim_source=gs_source*(1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)
                    ax_source=gs_source*(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm
                    IF(do_mass)mass_source=mu0*pt(1)*rho_prof_eval(rho_prof, &
                      1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)/MAX(SUM(dpsi**2),gp2_floor)
                    IF(do_con)con_source=1.d0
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
            con_loc(jr) = con_loc(jr) + rop(jr)*con_source*det/(pt(1)+gs_epsilon)
            do jc=1,lag_rep%nce
                lhs_vals(jr,jc) = lhs_vals(jr,jc) + (DOT_PRODUCT(gop(1:2,jr),gop(1:2,jc)) &
                    - rop(jr)*rop(jc)*gs_source)*det/(pt(1)+gs_epsilon)
                rhs_vals(jr,jc) = rhs_vals(jr,jc) + rop(jr)*rop(jc)*eta_source*det/(pt(1)+gs_epsilon)
                mass_vals(jr,jc) = mass_vals(jr,jc) + rop(jr)*rop(jc)*mass_source*det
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
            psi_tmp=0.d0; dpsi=0.d0
            DO jc=1,lag_rep%nce
                CALL oft_blag_eval(lag_rep,i,jc,qpts(:,m),rop(jc))
                psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
                IF(do_mass)THEN
                    CALL oft_blag_geval(lag_rep,i,jc,qpts(:,m),gop(:,jc),goptmp)
                    dpsi=dpsi+pol_vals(j(jc))*gop(1:2,jc)
                END IF
            END DO
            IF(psi_tmp<=self%gs_equil%plasma_bounds(1))CYCLE
            gs_source=(self%p_scale*pt(1)*pt(1)*self%P%Fpp(psi_tmp) &
                + self%f_scale*0.5d0*self%F%fpp(psi_tmp))
            lim_source=gs_source*(1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)
            ax_source=gs_source*(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm
            mass_source=0.d0
            IF(do_mass)mass_source=mu0*pt(1)*rho_prof_eval(rho_prof, &
              1.d0-(psi_tmp-self%gs_equil%plasma_bounds(1))/psi_norm)/MAX(SUM(dpsi**2),gp2_floor)
            DO jr=1,lag_rep%nce
                lim_loc(jr) = lim_loc(jr) + rop(jr)*lim_source*det/(pt(1)+gs_epsilon)
                ax_loc(jr) = ax_loc(jr) + rop(jr)*ax_source*det/(pt(1)+gs_epsilon)
                IF(do_con)con_loc(jr) = con_loc(jr) + rop(jr)*det/(pt(1)+gs_epsilon)
                DO jc=1,lag_rep%nce
                    lhs_vals(jr,jc) = lhs_vals(jr,jc) - rop(jr)*rop(jc)*gs_source*det/(pt(1)+gs_epsilon)
                    mass_vals(jr,jc) = mass_vals(jr,jc) + rop(jr)*rop(jc)*mass_source*det
                END DO
            END DO
        END DO
        !---LCFS term: the plasma part moves with psi - psi_LCFS (linear interpolant L of its vertex values), so
        !   the source varies by the contour integral of (source at the LCFS)*dL/|grad L| along L = 0
        !   (gs_plasma_cell_lcfs_quad). dL = sum_k lambda_k dpsi_k - dpsi_LCFS: vertex columns and limiter term.
        nlcfs=0
        IF(lcfs_terms)CALL gs_plasma_cell_lcfs_quad(self%gs_equil,i,pol_vals(smesh%lc(:,i)),lcfs_quad, &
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
            mass_vals(jr,:)=0.d0
            mass_vals(:,jr)=0.d0
            con_loc(jr)=0.d0
            lhs_vals(jr,:)=0.d0
            ! lhs_vals(:,jr)=0.d0
            lim_loc(jr)=0.d0
            ax_loc(jr)=0.d0
        END IF
    END DO
    lhs_vals=lhs_vals-sigma*rhs_vals
    IF(do_mass)lhs_vals=lhs_vals+(sigma**2)*mass_vals
    !---Add local values to global matrix
    !!$omp ordered
    call rhs_mat%atomic_add_values(j,j,rhs_vals,lag_rep%nce,lag_rep%nce)
    IF(do_mass)call mass_mat%atomic_add_values(j,j,mass_vals,lag_rep%nce,lag_rep%nce)
    call lhs_mat%atomic_add_values(j,j,lhs_vals,lag_rep%nce,lag_rep%nce)
    DO jr=1,lag_rep%nce
        !$omp atomic
        lim_vals(j(jr))=lim_vals(j(jr))+lim_loc(jr)
        !$omp atomic
        ax_vals(j(jr))=ax_vals(j(jr))+ax_loc(jr)
        IF(do_con)THEN
            !$omp atomic
            con_vals(j(jr))=con_vals(j(jr))+con_loc(jr)
        END IF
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
deallocate(j,rop,gop,lhs_vals,lim_loc,ax_loc,rhs_vals,mass_vals,con_loc,cut_pts,cut_wts)
IF(nnonaxi>0)deallocate(nonaxi_tmp)
IF(clipped.AND.lcfs_terms)DEALLOCATE(lcfs_pts,lcfs_wts)
!$omp end parallel
IF(clipped.AND.lcfs_terms)CALL lcfs_quad%delete()
DEALLOCATE(pol_vals)
IF(nnonaxi>0)DEALLOCATE(nonaxi_vals)
IF(dense_cols)THEN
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
IF(PRESENT(bounds))THEN
  bounds%lim_nodes=bnd_nodes(1:lag_rep%nce)
  bounds%ax_nodes=bnd_nodes(lag_rep%nce+1:2*lag_rep%nce)
  bounds%lim_wts=lim_weights
  bounds%ax_wts=ax_weights
  bounds%lim_vals=lim_vals
  bounds%ax_vals=ax_vals
END IF
DEALLOCATE(bnd_nodes,lim_weights,ax_weights)
DEALLOCATE(lim_vals,ax_vals)
CALL set_bcmat(self%gs_device,lhs_mat)
!---Assemble matrix
CALL lag_rep%vec_create(oft_lag_vec)
CALL rhs_mat%assemble(oft_lag_vec)
CALL lhs_mat%assemble(oft_lag_vec)
IF(do_mass)CALL mass_mat%assemble(oft_lag_vec)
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
!---Flux constraint: project onto w^T b = 0 (Lagrange multiplier on the flux block)
IF(ASSOCIATED(self%con_vec))CALL b%add(1.d0,-self%con_vec%dot(b)/self%con_denom,self%con_sol)
CALL tmp_vec%delete()
DEALLOCATE(tmp_vec)
DEBUG_STACK_POP
end subroutine apply_wrap
!------------------------------------------------------------------------------
!> Apply the shift-invert operator for the system with plasma inertia
!!
!! For \f$ a = [x, y] \f$ computes \f$ b = [w, x + \sigma w] \f$, where
!! \f$ (K - \sigma M_{\sigma} + \sigma^2 M_{\rho}) w = M_{\sigma} x - M_{\rho} (y + \sigma x) \f$
!------------------------------------------------------------------------------
subroutine apply_wrap_inertia(self,a,b)
class(eig_wrapper_inertia), intent(inout) :: self !< Operator object
class(oft_vector), target, intent(inout) :: a !< Source field
class(oft_vector), intent(inout) :: b !< Result
real(r8), pointer, dimension(:) :: vals
class(oft_vector), pointer :: x,y,t1,t2
DEBUG_STACK_PUSH
NULLIFY(vals)
CALL self%fe_vec%new(x)
CALL self%fe_vec%new(y)
CALL self%fe_vec%new(t1)
CALL self%fe_vec%new(t2)
CALL a%get_local(vals,1)
CALL x%restore_local(vals)
CALL a%get_local(vals,2)
CALL y%restore_local(vals)
!---Flux block: RHS = M_sigma*x - M_rho*(y + sigma*x)
CALL self%rhs_mat%apply(x,t1)
CALL y%add(1.d0,self%sigma,x)
CALL self%mass_mat%apply(y,t2)
CALL t1%add(1.d0,-1.d0,t2)
CALL t2%set(0.d0)
CALL self%lhs_inv%apply(t2,t1)
!---Flux constraint: project onto w^T w1 = 0 (Lagrange multiplier on the flux block)
IF(ASSOCIATED(self%con_vec))CALL t2%add(1.d0,-self%con_vec%dot(t2)/self%con_denom,self%con_sol)
CALL t2%get_local(vals)
CALL b%restore_local(vals,1)
!---Velocity block: x + sigma*w
CALL x%add(1.d0,self%sigma,t2)
CALL x%get_local(vals)
CALL b%restore_local(vals,2)
DEALLOCATE(vals)
CALL x%delete()
CALL y%delete()
CALL t1%delete()
CALL t2%delete()
DEALLOCATE(x,y,t1,t2)
DEBUG_STACK_POP
end subroutine apply_wrap_inertia
!------------------------------------------------------------------------------
!> Set up a Woodbury solver for \f$ A_0 + U V^T \f$ (rank 2)
!!
!! `self%pre` must already be a solver for \f$ A_0 \f$ (eg. its LU factorization, which is then computed by the
!! two solves for \f$ Y = A_0^{-1} U \f$). The columns of \f$ V \f$ are copied.
!------------------------------------------------------------------------------
SUBROUTINE gs_woodbury_setup(self,u,v,ierr)
CLASS(gs_woodbury_solver), INTENT(inout) :: self !< Solver object
TYPE(oft_vector_ptr), INTENT(inout) :: u(2) !< Columns of \f$ U \f$
TYPE(oft_vector_ptr), INTENT(inout) :: v(2) !< Columns of \f$ V \f$
INTEGER(i4), INTENT(out) :: ierr !< Error flag (0 on success, 1 if \f$ C \f$ is singular)
INTEGER(i4) :: i,k
REAL(r8) :: cmat(2,2),det
DEBUG_STACK_PUSH
ierr=0
DO k=1,2
  IF(.NOT.ASSOCIATED(self%v(k)%f))CALL v(k)%f%new(self%v(k)%f)
  IF(.NOT.ASSOCIATED(self%y(k)%f))CALL u(k)%f%new(self%y(k)%f)
  CALL self%v(k)%f%add(0.d0,1.d0,v(k)%f)
  !---Columns of Y = A0^-1 U
  CALL self%y(k)%f%set(0.d0)
  CALL self%pre%apply(self%y(k)%f,u(k)%f)
END DO
!---Capacitance matrix C = I + V^T Y and its inverse
DO k=1,2
  DO i=1,2
    cmat(i,k)=self%v(i)%f%dot(self%y(k)%f)
  END DO
  cmat(k,k)=cmat(k,k)+1.d0
END DO
det=cmat(1,1)*cmat(2,2)-cmat(1,2)*cmat(2,1)
IF((.NOT.(ABS(det)<=HUGE(det))).OR.(ABS(det)<=1.d-14*MAXVAL(ABS(cmat))**2))THEN
  ierr=1
  self%cinv=0.d0
ELSE
  self%cinv(1,1)=cmat(2,2)/det
  self%cinv(2,2)=cmat(1,1)/det
  self%cinv(1,2)=-cmat(1,2)/det
  self%cinv(2,1)=-cmat(2,1)/det
END IF
self%initialized=.TRUE.
DEBUG_STACK_POP
END SUBROUTINE gs_woodbury_setup
!------------------------------------------------------------------------------
!> Columns of \f$ U \f$ and \f$ V \f$ of the bound terms (see @ref gs_lin_bounds) as FE vectors
!------------------------------------------------------------------------------
SUBROUTINE gs_bounds_vecs(bounds,template,u,v)
TYPE(gs_lin_bounds), INTENT(in) :: bounds !< Bound terms
CLASS(oft_vector), INTENT(inout) :: template !< Template vector of the FE space
TYPE(oft_vector_ptr), INTENT(inout) :: u(2) !< Columns of \f$ U \f$ (created)
TYPE(oft_vector_ptr), INTENT(inout) :: v(2) !< Columns of \f$ V \f$ (created)
INTEGER(i4) :: i,k
REAL(r8), POINTER, DIMENSION(:) :: vals
DEBUG_STACK_PUSH
DO k=1,2
  CALL template%new(u(k)%f)
  CALL template%new(v(k)%f)
END DO
ALLOCATE(vals(template%n))
vals=bounds%lim_vals
CALL u(1)%f%restore_local(vals)
vals=bounds%ax_vals
CALL u(2)%f%restore_local(vals)
vals=0.d0
DO i=1,SIZE(bounds%lim_nodes)
  vals(bounds%lim_nodes(i))=vals(bounds%lim_nodes(i))+bounds%lim_wts(i)
END DO
CALL v(1)%f%restore_local(vals)
vals=0.d0
DO i=1,SIZE(bounds%ax_nodes)
  vals(bounds%ax_nodes(i))=vals(bounds%ax_nodes(i))+bounds%ax_wts(i)
END DO
CALL v(2)%f%restore_local(vals)
DEALLOCATE(vals)
DEBUG_STACK_POP
END SUBROUTINE gs_bounds_vecs
!------------------------------------------------------------------------------
!> Solve \f$ (A_0 + U V^T) u = g \f$ by the Woodbury identity
!------------------------------------------------------------------------------
SUBROUTINE gs_woodbury_apply(self,u,g)
CLASS(gs_woodbury_solver), INTENT(inout) :: self !< Solver object
CLASS(oft_vector), INTENT(inout) :: u !< Solution
CLASS(oft_vector), INTENT(inout) :: g !< Right-hand side
REAL(r8) :: t(2)
DEBUG_STACK_PUSH
CALL self%pre%apply(u,g)
t=MATMUL(self%cinv,[self%v(1)%f%dot(u),self%v(2)%f%dot(u)])
CALL u%add(1.d0,-t(1),self%y(1)%f)
CALL u%add(1.d0,-t(2),self%y(2)%f)
DEBUG_STACK_POP
END SUBROUTINE gs_woodbury_apply
!------------------------------------------------------------------------------
!> Destroy a Woodbury solver (its solver for \f$ A_0 \f$, `pre`, only if `propogate` is true)
!------------------------------------------------------------------------------
SUBROUTINE gs_woodbury_delete(self,propogate)
CLASS(gs_woodbury_solver), INTENT(inout) :: self !< Solver object
LOGICAL, OPTIONAL, INTENT(in) :: propogate !< Also delete and deallocate `pre`?
INTEGER(i4) :: k
DEBUG_STACK_PUSH
IF(PRESENT(propogate))THEN
  IF(propogate.AND.ASSOCIATED(self%pre))THEN
    CALL self%pre%delete(propogate)
    DEALLOCATE(self%pre)
  END IF
END IF
DO k=1,2
  IF(ASSOCIATED(self%v(k)%f))THEN
    CALL self%v(k)%f%delete()
    DEALLOCATE(self%v(k)%f)
  END IF
  IF(ASSOCIATED(self%y(k)%f))THEN
    CALL self%y(k)%f%delete()
    DEALLOCATE(self%y(k)%f)
  END IF
END DO
self%cinv=0.d0
NULLIFY(self%pre)
self%initialized=.FALSE.
DEBUG_STACK_POP
END SUBROUTINE gs_woodbury_delete
!------------------------------------------------------------------------------
!> Build (or rebuild) the direct preconditioner from the plasma Jacobian of @ref build_jop
!------------------------------------------------------------------------------
SUBROUTINE td_dpre_build(self,adv_op,template)
CLASS(tMaker_td_dpre), TARGET, INTENT(inout) :: self !< Preconditioner object
TYPE(tMaker_td_mat), INTENT(inout) :: adv_op !< Time-advance Jacobian (plasma terms from @ref build_jop)
CLASS(oft_vector), INTENT(inout) :: template !< Template vector of the solution space
INTEGER(i4) :: i,k,n,ne,ncoils,ierr,ii(1),jj(1)
REAL(r8) :: vk,t0
REAL(r8), POINTER, DIMENSION(:) :: vals,cvals
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: rvals
TYPE(oft_vector_ptr) :: u(2),v(2)
CLASS(oft_vector), POINTER :: fe_a,fe_b
TYPE(gs_factory), POINTER :: device
DEBUG_STACK_PUSH
t0=omp_get_wtime()
device=>adv_op%mfop%gs_device
ne=device%fe_rep%ne
ncoils=0
IF(template%n>ne)ncoils=device%ncoils
!---Vacuum/conductor/coil operator
IF(ASSOCIATED(self%jac))THEN
  CALL self%wood%delete()
  CALL self%lu%delete()
  CALL self%jac%delete()
  DEALLOCATE(self%jac)
END IF
CALL build_dels(self%jac,device,'free',adv_op%mfop%dt,adv_op%mfop%dt)
!---Sparse plasma Jacobian (FE block)
SELECT TYPE(pmat=>adv_op%mat)
CLASS IS(oft_native_matrix)
  DO i=1,pmat%nr
    n=pmat%kr(i+1)-pmat%kr(i)
    IF(n<=0)CYCLE
    ALLOCATE(rvals(1,n))
    rvals(1,:)=pmat%M(pmat%kr(i):pmat%kr(i+1)-1)
    ii=i
    CALL self%jac%add_values(ii,pmat%lc(pmat%kr(i):pmat%kr(i+1)-1),rvals,1,n)
    DEALLOCATE(rvals)
  END DO
CLASS DEFAULT
  CALL oft_abort('Native matrix required','td_dpre_build',__FILE__)
END SELECT
!---Coil columns of the plasma Jacobian (the plasma sees the total flux, including the coils)
NULLIFY(vals,cvals,fe_a,fe_b)
CALL device%fe_rep%vec_create(fe_a)
CALL device%fe_rep%vec_create(fe_b)
ALLOCATE(rvals(1,1))
DO k=1,ncoils
  CALL adv_op%mat%apply(device%psi_coil(k)%f,fe_b)
  CALL fe_b%get_local(vals)
  jj=ne+k
  DO i=1,ne
    IF(vals(i)==0.d0)CYCLE
    ii=i
    rvals=vals(i)
    CALL self%jac%add_values(ii,jj,rvals,1,1)
  END DO
END DO
DEALLOCATE(rvals)
CALL template%new(u(1)%f) ! Scratch for the diagonal (assemble overwrites its argument)
CALL self%jac%assemble(u(1)%f)
CALL u(1)%f%delete()
DEALLOCATE(u(1)%f)
self%lu%A=>self%jac
!---Bound terms: U = [u; 0], V = [v; v^T psi_coil_k] (the bound fluxes are interpolated from the total flux)
DO k=1,2
  CALL template%new(u(k)%f)
  CALL template%new(v(k)%f)
END DO
ALLOCATE(cvals(template%n))
DO k=1,2
  cvals=0.d0
  IF(k==1)THEN
    cvals(1:ne)=SUM(adv_op%lim_vals,DIM=2) ! Partition of unity: sum of the weights is one
  ELSE
    cvals(1:ne)=SUM(adv_op%ax_vals,DIM=2)
  END IF
  CALL u(k)%f%restore_local(cvals)
  cvals=0.d0
  IF(k==1)THEN
    DO i=1,SIZE(adv_op%lim_nodes)
      cvals(adv_op%lim_nodes(i))=cvals(adv_op%lim_nodes(i))+adv_op%lim_wts(i)
    END DO
  ELSE
    DO i=1,SIZE(adv_op%ax_nodes)
      cvals(adv_op%ax_nodes(i))=cvals(adv_op%ax_nodes(i))+adv_op%ax_wts(i)
    END DO
  END IF
  CALL fe_a%restore_local(cvals(1:ne))
  DO i=1,ncoils
    cvals(ne+i)=fe_a%dot(device%psi_coil(i)%f)
  END DO
  CALL v(k)%f%restore_local(cvals)
END DO
DEALLOCATE(cvals)
IF(ASSOCIATED(vals))DEALLOCATE(vals)
self%wood%pre=>self%lu
CALL gs_woodbury_setup(self%wood,u,v,ierr)
IF(ierr/=0)CALL oft_warn('Singular bound-term correction in TD preconditioner: bound terms ignored')
DO k=1,2
  CALL u(k)%f%delete()
  CALL v(k)%f%delete()
  DEALLOCATE(u(k)%f,v(k)%f)
END DO
CALL fe_a%delete()
CALL fe_b%delete()
DEALLOCATE(fe_a,fe_b)
self%initialized=.TRUE.
IF(oft_env%pm.AND.oft_env%head_proc)WRITE(*,'(2X,A,ES11.3)')'Direct TD preconditioner setup [s] = ',omp_get_wtime()-t0
DEBUG_STACK_POP
END SUBROUTINE td_dpre_build
!------------------------------------------------------------------------------
!> Apply the direct preconditioner
!------------------------------------------------------------------------------
SUBROUTINE td_dpre_apply(self,u,g)
CLASS(tMaker_td_dpre), INTENT(inout) :: self !< Preconditioner object
CLASS(oft_vector), INTENT(inout) :: u !< Solution
CLASS(oft_vector), INTENT(inout) :: g !< Right-hand side
DEBUG_STACK_PUSH
CALL self%wood%apply(u,g)
DEBUG_STACK_POP
END SUBROUTINE td_dpre_apply
!------------------------------------------------------------------------------
!> Destroy the direct preconditioner
!------------------------------------------------------------------------------
SUBROUTINE td_dpre_delete(self,propogate)
CLASS(tMaker_td_dpre), INTENT(inout) :: self !< Preconditioner object
LOGICAL, OPTIONAL, INTENT(in) :: propogate !< Unused
DEBUG_STACK_PUSH
CALL self%wood%delete()
CALL self%lu%delete()
IF(ASSOCIATED(self%jac))THEN
  CALL self%jac%delete()
  DEALLOCATE(self%jac)
END IF
self%initialized=.FALSE.
DEBUG_STACK_POP
END SUBROUTINE td_dpre_delete
!------------------------------------------------------------------------------
!> Evaluate a piecewise-linear mass density profile (constant beyond its end points)
!------------------------------------------------------------------------------
PURE FUNCTION rho_prof_eval(rho_prof,psi_n) RESULT(rho)
REAL(r8), INTENT(in) :: rho_prof(:,:) !< Profile [2,n] (\f$ \hat{\psi} \f$ increasing, \f$ \rho \f$)
REAL(r8), INTENT(in) :: psi_n !< Normalized flux (0 on axis, 1 at the LCFS)
REAL(r8) :: rho
INTEGER(i4) :: i,n
n=SIZE(rho_prof,DIM=2)
IF(psi_n<=rho_prof(1,1))THEN
  rho=rho_prof(2,1)
ELSE IF(psi_n>=rho_prof(1,n))THEN
  rho=rho_prof(2,n)
ELSE
  rho=rho_prof(2,n)
  DO i=2,n
    IF(psi_n<=rho_prof(1,i))THEN
      rho=rho_prof(2,i-1)+(rho_prof(2,i)-rho_prof(2,i-1))*(psi_n-rho_prof(1,i-1)) &
        /(rho_prof(1,i)-rho_prof(1,i-1))
      EXIT
    END IF
  END DO
END IF
END FUNCTION rho_prof_eval
!------------------------------------------------------------------------------
!> Maximum of \f$ |\nabla \psi|^2 \f$ over the quadrature points in the plasma
!------------------------------------------------------------------------------
FUNCTION plasma_max_grad2(self,pol_vals) RESULT(gmax)
class(oft_tmaker_td_mfop), intent(inout) :: self !< Time-dependent operator holding the equilibrium
real(r8), intent(in) :: pol_vals(:) !< Flux values
real(r8) :: gmax
integer(i4) :: i,m,jc
integer(i4), allocatable :: j(:)
real(r8) :: vol,goptmp(3,3),pt(3),psi_tmp,dpsi(2)
real(r8), allocatable :: rop(:),gop(:,:)
CLASS(oft_bmesh), POINTER :: smesh
CLASS(oft_scalar_bfem), POINTER :: lag_rep
smesh=>self%gs_device%mesh
lag_rep=>self%gs_device%fe_rep
gmax=0.d0
!$omp parallel private(j,rop,gop,goptmp,m,vol,jc,pt,psi_tmp,dpsi) reduction(max:gmax)
allocate(j(lag_rep%nce),rop(lag_rep%nce),gop(3,lag_rep%nce))
!$omp do schedule(static)
do i=1,smesh%nc
    IF(smesh%reg(i)/=1)CYCLE
    call lag_rep%ncdofs(i,j)
    do m=1,lag_rep%quad%np
        call smesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
        pt=smesh%log2phys(i,lag_rep%quad%pts(:,m))
        psi_tmp=0.d0; dpsi=0.d0
        do jc=1,lag_rep%nce
            call oft_blag_eval(lag_rep,i,jc,lag_rep%quad%pts(:,m),rop(jc))
            call oft_blag_geval(lag_rep,i,jc,lag_rep%quad%pts(:,m),gop(:,jc),goptmp)
            psi_tmp=psi_tmp+pol_vals(j(jc))*rop(jc)
            dpsi=dpsi+pol_vals(j(jc))*gop(1:2,jc)
        end do
        IF(psi_tmp<=self%gs_equil%plasma_bounds(1))CYCLE
        IF(.NOT.gs_test_bounds(self%gs_equil,pt))CYCLE
        gmax=MAX(gmax,SUM(dpsi**2))
    end do
end do
deallocate(j,rop,gop)
!$omp end parallel
end FUNCTION plasma_max_grad2
end module oft_gs_td
