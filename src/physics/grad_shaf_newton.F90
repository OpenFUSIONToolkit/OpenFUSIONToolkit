!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file grad_shaf_newton.F90
!
!> First-order (Newton) linearization of the nonlinear Grad-Shafranov solve
!!
!! The nonlinear solve (@ref oft_gs::gs_solve "gs_solve") converges to a fixed point of its Picard step,
!! which solves \f$ K (\psi - \psi_{vac}) = \alpha b_{F}(\psi) + \beta b_{P}(\psi) \f$ (\f$ K \f$ the
!! \f$ \Delta^*/R \f$ operator `dels`, \f$ \alpha \f$ = `ffp_scale`, \f$ \beta \f$ = `p_scale`) together with
!! the global targets and coil fits. A @ref gs_newton object linearizes these equations about a (converged)
!! equilibrium once, and each @ref gs_newton_step then takes one Newton step from that equilibrium with the
!! present inputs (profiles, scale factors, targets, coil currents). The change in the result under a
!! perturbed input is the exact first-order change of the converged equilibrium, which the frozen-source step
!! (@ref oft_gs::gs_lin_solve "gs_lin_solve") only approximates.
!!
!! The linearized operator is \f$ A = K - J \f$, with \f$ J \f$ the derivative of the plasma source. Its
!! sparse part \f$ A_0 \f$ (@ref oft_gs_td::build_linearized "build_linearized") is factored once, and the
!! dependence of the source on the bounding fluxes \f$ \psi_{LCFS} \f$ and \f$ \psi_{axis} \f$ is the rank-2
!! update \f$ A = A_0 + U V^T \f$, applied with the Woodbury identity. Each step then needs one source evaluation
!! and two back-solves (four with soft targets), as the responses to the coil currents and the constant part of
!! the step are computed once.
!!
!! Rows of the targets that depend on \f$ \psi \f$ through plasma integrals (\f$ I_p \f$, \f$ I_p \f$ ratio,
!! stored energy, axis pressure, diamagnetic flux) use their exact functional derivatives, including the bound
!! terms and the motion of the cut-cell LCFS. Coil fits (isoflux, flux, saddle and Mirnov targets) keep the
!! vacuum coil fluxes as test functions, as the Picard step does, so a converged equilibrium is a fixed point of
!! the step. The \f$ 1/|\nabla \psi| \f$ isoflux weights (`isoflux_grad_wt_lim`) are evaluated at the
!! linearization point as the Picard step evaluates them, and their derivatives are included. With soft targets the
!! test functions of the scale factors (the frozen responses \f$ K^{-1} b_{F,P} \f$) depend on \f$ \psi \f$,
!! and their derivative is neglected (Gauss-Newton), which is small where the fit residuals are.
!!
!! Neglected (the derivative is then approximate): the motion of the X-point half-planes of the cut-cell rule,
!! the motion of the O-point in a soft \f$ R_0 \f$ or \f$ Z_0 \f$ target set without the other (it is included
!! for hard targets), and the soft-target test function derivatives above. Not supported (@ref gs_newton_setup
!! returns an error): fixed-boundary, dipole and mirror equilibria, the F' mode (`mode=0`), anisotropic
!! pressure, profiles other than flat and piecewise-linear ones on \f$ \hat{\psi} \f$, time-dependent (eddy
!! current) solves and "ignore" regions.
!!
!! On the ITER test equilibrium the linearized source agrees with a finite difference of
!! @ref oft_gs::gs_source "gs_source" to about \f$ 5 \times 10^{-4} \f$ (relative), and Newton columns agree with
!! symmetric finite differences of converged solves to \f$ 10^{-5} \f$ (isoflux coil fits) to
!! \f$ 10^{-3} \f$ (fixed coils, soft targets).
!!
!! @authors Chris Hansen
!! @date December 2026
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE oft_gs_newton
USE oft_base
USE oft_mesh_type, ONLY: bmesh_findcell, cell_is_curved
USE oft_quadrature, ONLY: oft_quad_type
USE oft_gauss_quadrature, ONLY: set_quad_1d
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_lu, ONLY: oft_lusolver, lapack_matinv
USE oft_lag_basis, ONLY: oft_blag_eval, oft_blag_eval_all, oft_blag_geval
USE oft_blag_operators, ONLY: oft_lag_bg2interp
USE oft_gs, ONLY: gs_epsilon, gs_factory, gs_equil, gs_update_bounds, gs_source, gs_resolve_targets, gs_lcfs_cut_cells, &
  gs_test_bounds, gs_plasma_rule_setup, gs_plasma_cell_quad, gs_plasma_cell_lcfs_quad
USE oft_gs_profiles, ONLY: zero_flux_func, flat_flux_func, linterp_flux_func, mlinterp_flux_func
USE oft_gs_td, ONLY: oft_tmaker_td_mfop, build_linearized, gs_lin_bounds
IMPLICIT NONE
#include "local.h"
PRIVATE
!------------------------------------------------------------------------------
!> Newton linearization of the nonlinear G-S solve about an equilibrium
!------------------------------------------------------------------------------
TYPE, PUBLIC :: gs_newton
  LOGICAL :: initialized = .FALSE. !< Linearization set up?
  LOGICAL :: soft = .FALSE. !< Scale factors fit jointly with the coils (soft global targets)?
  LOGICAL :: fit_coils = .FALSE. !< Coil currents fit to isoflux, flux and saddle targets?
  INTEGER(i4) :: n = 0 !< Number of \f$ \psi \f$ DOFs
  INTEGER(i4) :: ncoils = 0 !< Number of coils
  REAL(r8) :: alpha0 = 0.d0 !< `ffp_scale` of the linearization point
  REAL(r8) :: beta0 = 0.d0 !< `p_scale` of the linearization point
  REAL(r8) :: gamma0 = 0.d0 !< `vcontrol_val` of the linearization point
  REAL(r8) :: cinv(2,2) = 0.d0 !< Inverse of the Woodbury capacitance matrix \f$ I + V^T A_0^{-1} U \f$
  REAL(r8) :: t_setup = 0.d0 !< Time of the last setup [s]
  CHARACTER(LEN=200) :: err_msg = '' !< Reason the last setup failed
  LOGICAL, ALLOCATABLE, DIMENSION(:) :: unk_fixed !< Unknowns held at their bounds [3+ncoils]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: c0 !< Coil currents of the linearization point
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: cmask !< Coils included in the vacuum flux (1 or 0)
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: psi0 !< \f$ \psi \f$ of the linearization point
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: vb !< Interpolation weights of \f$ \psi_{LCFS} \f$ and \f$ \psi_{axis} \f$ (\f$ V \f$) [n,2]
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: yb !< \f$ A_0^{-1} U \f$ [n,2]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: wc !< \f$ \psi_0 - A^{-1} K \psi_0 \f$
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: uk !< \f$ A^{-1} K \psi_{coil,k} \f$ [n,ncoils]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: ug !< \f$ A^{-1} K \psi_{vcont} \f$
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: psi_vcont !< \f$ \psi_{vcont} \f$
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: psi_coil !< \f$ \psi_{coil,k} \f$ [n,ncoils]
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: grads !< Gradients of the plasma integrals (see @ref gs_newton_grads) [n,4]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: gpax !< Gradient of the axis pressure (without `p_scale`)
  CLASS(gs_equil), POINTER :: equil => NULL() !< Equilibrium of the last setup or step
  TYPE(gs_factory), POINTER :: device => NULL() !< Device of the linearization point
  CLASS(oft_matrix), POINTER :: a0 => NULL() !< Sparse part of the linearized operator
  CLASS(oft_matrix), POINTER :: m0 => NULL() !< Conductor mass matrix (unused)
  CLASS(oft_vector), POINTER :: xv => NULL() !< Work vector
  CLASS(oft_vector), POINTER :: bv => NULL() !< Work vector
  TYPE(oft_lusolver) :: solver !< Factorization of \f$ A_0 \f$
CONTAINS
  !> Set up the linearization about the present equilibrium
  PROCEDURE :: setup => gs_newton_setup
  !> Take a Newton step from the linearization point with the present inputs
  PROCEDURE :: step => gs_newton_step
  !> Destroy the linearization
  PROCEDURE :: delete => gs_newton_delete
END TYPE gs_newton
!---Unknowns of the step
INTEGER(i4), PARAMETER :: ia = 1 !< Index of `ffp_scale` in the unknowns
INTEGER(i4), PARAMETER :: ib = 2 !< Index of `p_scale` in the unknowns
INTEGER(i4), PARAMETER :: ig = 3 !< Index of `vcontrol_val` in the unknowns (coils follow)
!---Plasma integrals in `grads`
INTEGER(i4), PARAMETER :: g_itor_ffp = 1 !< \f$ I_{FF'} \f$ (without `ffp_scale`)
INTEGER(i4), PARAMETER :: g_itor_p = 2 !< \f$ I_{P'} \f$ (without `p_scale`)
INTEGER(i4), PARAMETER :: g_estore = 3 !< Stored energy integral (without `p_scale` and the factor 3/2)
INTEGER(i4), PARAMETER :: g_dflux = 4 !< Diamagnetic flux (at `ffp_scale` of the linearization point)
!---Row types
INTEGER(i4), PARAMETER :: row_fit = 1 !< Coil-fit target (value functional of \f$ \psi \f$)
INTEGER(i4), PARAMETER :: row_reg = 2 !< Coil regularization
INTEGER(i4), PARAMETER :: row_glob = 3 !< Global target
!------------------------------------------------------------------------------
!> Linearized residual rows of a step
!!
!! Each row is \f$ r = \sum_i c_i y_i + g \cdot (\psi - \psi_0) + c_0 \f$ in the unknowns \f$ y \f$
!! (`ffp_scale`, `p_scale`, `vcontrol_val`, coil currents) and the new \f$ \psi \f$.
!------------------------------------------------------------------------------
TYPE :: newton_rows
  INTEGER(i4) :: nrows = 0 !< Number of rows
  INTEGER(i4) :: nglob = 0 !< Number of global target rows (first rows)
  INTEGER(i4), ALLOCATABLE, DIMENSION(:) :: rtype !< Row type
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: g !< \f$ g \f$ [n,nrows]
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: ca !< \f$ c_i \f$ [nrows,nunk]
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: c0 !< \f$ c_0 \f$ [nrows]
  INTEGER(i4) :: iso0 = 0 !< Row index before the first isoflux row
  INTEGER(i4) :: niso_wt = 0 !< Number of gradient-weighted isoflux rows (0 without gradient weighting)
  !> Gradients of the logarithm of the isoflux weights \f$ \nabla_\psi \ln w_j \f$ [n,niso_wt]
  REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: dlw
END TYPE newton_rows
!------------------------------------------------------------------------------
!> Source quantities at the linearization point with the present inputs
!------------------------------------------------------------------------------
TYPE :: newton_source
  REAL(r8) :: alpha = 0.d0 !< `ffp_scale` the source was evaluated with
  REAL(r8) :: itor_ffp = 0.d0 !< \f$ I_{FF'} \f$
  REAL(r8) :: itor_p = 0.d0 !< \f$ I_{P'} \f$
  REAL(r8) :: estore = 0.d0 !< Stored energy integral
  REAL(r8) :: dflux = 0.d0 !< Diamagnetic flux
  REAL(r8) :: dflux_d = 0.d0 !< Derivative of `dflux` with respect to `ffp_scale`
  REAL(r8) :: pax = 0.d0 !< Axis pressure (without `p_scale`)
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: bf !< \f$ F F' \f$ load (without `ffp_scale`, boundary zeroed)
  REAL(r8), ALLOCATABLE, DIMENSION(:) :: bp !< \f$ P' \f$ load (without `p_scale`, boundary zeroed)
END TYPE newton_source
PUBLIC gs_newton_supported
CONTAINS
!------------------------------------------------------------------------------
!> Check whether an equilibrium can be linearized by @ref gs_newton
!!
!! @returns `.TRUE.` if supported, otherwise `.FALSE.` with the reason in `msg`
!------------------------------------------------------------------------------
FUNCTION gs_newton_supported(equil,msg) RESULT(supported)
CLASS(gs_equil), INTENT(inout) :: equil !< Equilibrium
CHARACTER(LEN=*), INTENT(out) :: msg !< Reason if not supported
LOGICAL :: supported
TYPE(gs_factory), POINTER :: device
INTEGER(i4) :: nfit
supported=.FALSE.
device=>equil%device
msg=''
IF(.NOT.device%free)THEN
  msg='fixed-boundary equilibria are not supported'
ELSE IF(device%dipole_mode.OR.device%mirror_mode)THEN
  msg='dipole and mirror equilibria are not supported'
ELSE IF(equil%mode/=1)THEN
  msg='only the F*F'' profile mode (mode=1) is supported'
ELSE IF(.NOT.equil%has_plasma)THEN
  msg='vacuum equilibria are not supported'
ELSE IF(ASSOCIATED(equil%P_ani))THEN
  msg='anisotropic pressure is not supported'
ELSE IF(ASSOCIATED(equil%torflux))THEN
  msg='profiles on toroidal flux are not supported'
ELSE IF(.NOT.(profile_supported(equil%I).AND.profile_supported(equil%P)))THEN
  msg='only flat and piecewise-linear ("linterp") profiles are supported'
ELSE IF(device%dt>0.d0)THEN
  msg='time-dependent (eddy current) solves are not supported'
ELSE IF((device%dt==0.d0).AND.ANY(device%Rcoils(1:device%ncoils)>0.d0))THEN
  msg='voltage-driven coils with dt=0 are not supported'
ELSE IF(ANY(device%ignore_rmask))THEN
  msg='"ignore" regions are not supported'
ELSE IF(device%lcfs_rule/=gs_lcfs_cut_cells)THEN
  ! The motion of the LCFS enters the derivative only through the cut-cell rule (lcfs_rule=1)
  msg='only the cut-cell LCFS rule (lcfs_rule=1) is supported'
ELSE IF(TRIM(device%lu_solver%package)=='none')THEN
  msg='an LU solver is required'
ELSE IF(equil%plasma_bounds(1)<-1.d98)THEN
  msg='the equilibrium has no closed flux surfaces'
ELSE
  nfit=equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets
  IF(ALL(device%target_weights>0.d0))THEN
    IF((equil%R0_target>0.d0).OR.(equil%Z0_target>-1.d98))nfit=nfit+1
  END IF
  IF(ANY(device%target_weights>0.d0))THEN
    IF(.NOT.ALL(device%target_weights(1:2)>0.d0))THEN
      msg='soft targets require positive FF'' and P'' target weights'
    ELSE IF(nfit==0)THEN
      msg='soft targets require isoflux, flux or saddle targets'
    ELSE IF((device%target_weights(3)<=0.d0).AND.((equil%R0_target>0.d0).OR.(equil%Z0_target>-1.d98)))THEN
      msg='soft targets with R0 or Z0 targets require a positive O-point target weight'
    ELSE IF((equil%Ip_target<=0.d0).OR.((equil%R0_target<=0.d0).AND.(equil%dflux_target<-1.d98) &
      .AND.(equil%estore_target<=0.d0).AND.(equil%pax_target<=0.d0).AND.(equil%Ip_ratio_target<-1.d98)))THEN
      ! Without a target, the soft row of a scale factor holds it at its previous value, so it is set only through
      ! the other targets and the coil fit; that split is too weakly determined for the Gauss-Newton test functions
      msg='soft targets require an Ip target and a second global target (Ip ratio, P_ax, stored energy, Dflux or R0)'
    ELSE
      supported=.TRUE.
    END IF
  ELSE
    supported=.TRUE.
  END IF
END IF
CONTAINS
!---Profiles with exact second derivatives on normalized poloidal flux
FUNCTION profile_supported(prof) RESULT(ok)
CLASS(*), INTENT(in) :: prof
LOGICAL :: ok
ok=.FALSE.
SELECT TYPE(prof)
TYPE IS(zero_flux_func)
  ok=.TRUE.
TYPE IS(flat_flux_func)
  ok=.TRUE.
TYPE IS(linterp_flux_func)
  ok=.NOT.ASSOCIATED(prof%phi_wrapper)
TYPE IS(mlinterp_flux_func)
  ok=.NOT.ASSOCIATED(prof%phi_wrapper)
END SELECT
END FUNCTION profile_supported
END FUNCTION gs_newton_supported
!------------------------------------------------------------------------------
!> Set up the Newton linearization about the present equilibrium of `equil`
!!
!! The equilibrium should be converged (@ref oft_gs::gs_solve "gs_solve") with the inputs a step will be
!! compared against: the step from it with unchanged inputs then returns it. Assembles and factors the
!! linearized operator and computes everything a step reuses.
!------------------------------------------------------------------------------
SUBROUTINE gs_newton_setup(self,equil,ierr)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
CLASS(gs_equil), TARGET, INTENT(inout) :: equil !< Equilibrium (converged)
INTEGER(i4), INTENT(out) :: ierr !< Error flag (0 on success, -11 if not supported)
TYPE(oft_tmaker_td_mfop) :: mfop
TYPE(gs_lin_bounds) :: bnd
TYPE(gs_factory), POINTER :: device
INTEGER(i4) :: i,k,nunk
REAL(r8) :: cmat(2,2),t0
REAL(r8), ALLOCATABLE, DIMENSION(:) :: tmp,tmp2
t0=omp_get_wtime()
CALL self%delete
ierr=0
self%equil=>equil
device=>equil%device
self%device=>device
!---Targets, bounds and profiles of the present psi (as the Picard step starts)
CALL gs_resolve_targets(device,equil)
equil%o_point(1)=-1.d0
CALL gs_update_bounds(equil)
IF(.NOT.gs_newton_supported(equil,self%err_msg))THEN
  ierr=-11
  RETURN
END IF
!---Reject a state without closed flux surfaces before the profiles are normalized (gs_update_bounds collapses
!---the bounds when no O-point is found)
ierr=check_bounds(equil)
IF(ierr/=0)RETURN
equil%prof_failed=.FALSE.
CALL equil%I%update(equil)
CALL equil%P%update(equil)
IF(equil%prof_failed)THEN
  ierr=-10
  RETURN
END IF
self%n=equil%psi%n
self%ncoils=device%ncoils
self%alpha0=equil%ffp_scale
self%beta0=equil%p_scale
self%gamma0=equil%vcontrol_val
ALLOCATE(self%c0(self%ncoils),self%cmask(self%ncoils))
self%c0=equil%coil_currs(1:self%ncoils)
self%cmask=0.d0
DO k=1,self%ncoils
  IF((device%Rcoils(k)<=0.d0).OR.(device%dt<0.d0))self%cmask(k)=1.d0
END DO
self%soft=ANY(device%target_weights>0.d0)
self%fit_coils=(equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0)
IF(self%soft)self%fit_coils=.TRUE. ! Checked by gs_newton_supported
CALL equil%psi%new(self%xv)
CALL equil%psi%new(self%bv)
ALLOCATE(self%psi0(self%n))
CALL vec_get(equil%psi,self%psi0)
IF(.NOT.ASSOCIATED(device%lu_solver%A))THEN
  device%lu_solver%A=>device%dels
  ALLOCATE(device%lu_solver%sec_rhs(equil%psi%n,2))
END IF
!---Linearized operator (sparse part) and bound terms
mfop%gs_equil=>equil
mfop%gs_device=>device
mfop%F=>equil%I
mfop%P=>equil%P
mfop%f_scale=equil%ffp_scale
mfop%p_scale=equil%p_scale
ALLOCATE(mfop%eta_reg(device%mesh%nreg))
mfop%eta_reg=-1.d0
NULLIFY(self%a0,self%m0)
CALL build_linearized(mfop,self%a0,self%m0,equil%psi,0.d0,.FALSE.,0.d0,ierr=ierr,bounds=bnd)
DEALLOCATE(mfop%eta_reg)
IF(ierr/=0)THEN ! No closed flux surfaces (checked above, so not expected)
  self%err_msg='the equilibrium has no closed flux surfaces'
  ierr=-11
  RETURN
END IF
ALLOCATE(self%vb(self%n,2),self%yb(self%n,2))
self%vb=0.d0
DO i=1,SIZE(bnd%lim_nodes)
  self%vb(bnd%lim_nodes(i),1)=self%vb(bnd%lim_nodes(i),1)+bnd%lim_wts(i)
  self%vb(bnd%ax_nodes(i),2)=self%vb(bnd%ax_nodes(i),2)+bnd%ax_wts(i)
END DO
!---Factor A0 (on the first solve) and set up the Woodbury correction
self%solver%A=>self%a0
self%solver%package=device%lu_solver%package
CALL a0_solve(self,bnd%lim_vals,self%yb(:,1))
CALL a0_solve(self,bnd%ax_vals,self%yb(:,2))
cmat(1,1)=1.d0+DOT_PRODUCT(self%vb(:,1),self%yb(:,1))
cmat(1,2)=DOT_PRODUCT(self%vb(:,1),self%yb(:,2))
cmat(2,1)=DOT_PRODUCT(self%vb(:,2),self%yb(:,1))
cmat(2,2)=1.d0+DOT_PRODUCT(self%vb(:,2),self%yb(:,2))
CALL lapack_matinv(2,cmat,ierr,pm=.FALSE.)
IF(ierr/=0)THEN
  self%err_msg='singular bound-term correction'
  ierr=-6
  RETURN
END IF
self%cinv=cmat
!---Constant part of the step and coil responses
ALLOCATE(tmp(self%n),tmp2(self%n))
ALLOCATE(self%wc(self%n),self%uk(self%n,self%ncoils),self%ug(self%n))
ALLOCATE(self%psi_coil(self%n,self%ncoils),self%psi_vcont(self%n))
CALL k_apply(self,self%psi0,tmp)
CALL a_solve(self,tmp,self%wc)
self%wc=self%psi0-self%wc
self%ug=0.d0
self%psi_vcont=0.d0
DO k=1,self%ncoils
  CALL vec_get(device%psi_coil(k)%f,tmp2)
  self%psi_coil(:,k)=tmp2
  self%psi_vcont=self%psi_vcont+device%coil_vcont(k)*tmp2
  CALL k_apply(self,tmp2,tmp)
  CALL a_solve(self,tmp,self%uk(:,k))
  self%ug=self%ug+device%coil_vcont(k)*self%uk(:,k)
END DO
!---Gradients of the plasma integrals
ALLOCATE(self%grads(self%n,4),self%gpax(self%n))
CALL gs_newton_grads(equil,self%psi0,self%vb,self%alpha0,self%grads)
self%gpax=equil%P%f(equil%plasma_bounds(2))/(equil%plasma_bounds(2)-equil%plasma_bounds(1)) &
  *(self%vb(:,2)-self%vb(:,1))
!---Coils held at active bounds
nunk=3+self%ncoils
ALLOCATE(self%unk_fixed(nunk))
self%unk_fixed=.FALSE.
IF(self%fit_coils.AND.ASSOCIATED(device%coil_bounds))THEN
  DO k=1,self%ncoils
    self%unk_fixed(3+k)=at_bound(-self%c0(k),device%coil_bounds(:,k))
  END DO
  self%unk_fixed(ig)=at_bound(-self%gamma0,device%coil_bounds(:,self%ncoils+1))
END IF
DEALLOCATE(tmp,tmp2)
self%initialized=.TRUE.
self%t_setup=omp_get_wtime()-t0
IF(oft_debug_print(1))WRITE(*,'(2A,ES11.3)')oft_indent,'Newton linearization setup time = ',self%t_setup
CONTAINS
!---Is a fit unknown at one of its bounds?
FUNCTION at_bound(val,bounds) RESULT(active)
REAL(r8), INTENT(in) :: val,bounds(2)
LOGICAL :: active
active=(ABS(val-bounds(1))<=1.d-10*(ABS(bounds(1))+1.d0)) &
  .OR.(ABS(val-bounds(2))<=1.d-10*(ABS(bounds(2))+1.d0))
END FUNCTION at_bound
END SUBROUTINE gs_newton_setup
!------------------------------------------------------------------------------
!> Take one Newton step from the linearization point with the present inputs
!!
!! Inputs are the profiles, the input scale factors and targets of `equil_in` and, when they are not fit, the
!! coil currents. `equil_in` need not be the object the linearization was set up with (eg. a copy of it), but
!! its profiles, targets and coil fit settings must be of the same kind. The new \f$ \psi \f$, scale factors, `vcontrol_val` and fit coil currents are stored in
!! the equilibrium, whose bounds and flux functions are then updated as after a solve.
!------------------------------------------------------------------------------
SUBROUTINE gs_newton_step(self,equil_in,ierr)
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
CLASS(gs_equil), TARGET, INTENT(inout) :: equil_in !< Equilibrium (of the device of the linearization point)
INTEGER(i4), INTENT(out) :: ierr !< Error flag (0 on success, see @ref oft_gs::gs_err_reason "gs_err_reason")
TYPE(newton_source) :: src
TYPE(newton_rows) :: rows
TYPE(gs_factory), POINTER :: device
CLASS(gs_equil), POINTER :: equil
INTEGER(i4) :: i,j,k,nunk,neq

REAL(r8), ALLOCATABLE, DIMENSION(:) :: v0,db0,rhs,yv,psi_new,tf,tp
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: bvec,lin,gt,mat,dlwb
REAL(r8), ALLOCATABLE, DIMENSION(:) :: dlw0
ierr=0
IF(.NOT.self%initialized)CALL oft_abort('Linearization not set up','gs_newton_step',__FILE__)
IF(.NOT.ASSOCIATED(equil_in%device,self%device))CALL oft_abort('Equilibrium of a different device', &
  'gs_newton_step',__FILE__)
IF(equil_in%psi%n/=self%n)CALL oft_abort('Equilibrium size mismatch','gs_newton_step',__FILE__)
self%equil=>equil_in
equil=>self%equil
device=>equil%device
nunk=3+self%ncoils
!---Resolve conflicting targets as the nonlinear solve does, and check that the present settings are still
!---supported and select the same kind of fit as at the setup (the linearization depends on it)
CALL gs_resolve_targets(device,equil)
IF(.NOT.gs_newton_supported(equil,self%err_msg))THEN
  ierr=-11
ELSE IF(ANY(device%target_weights>0.d0).NEQV.self%soft)THEN
  self%err_msg='the soft/hard kind of the global targets changed since the setup'
  ierr=-11
ELSE IF((equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0).NEQV.self%fit_coils)THEN
  IF(.NOT.self%soft)THEN
    self%err_msg='the coil fit targets were added or removed since the setup'
    ierr=-11
  END IF
END IF
IF(ierr/=0)THEN
  device%ierr=ierr
  RETURN
END IF
!---Source at the linearization point with the present inputs
CALL eval_source(self,src)
!---Basis of the new psi: psi = v0 + sum_i y_i b_i
ALLOCATE(bvec(self%n,nunk),v0(self%n),db0(self%n))
CALL a_solve(self,src%bf,bvec(:,ia))
CALL a_solve(self,src%bp,bvec(:,ib))
bvec(:,ig)=self%ug
bvec(:,4:nunk)=self%uk
v0=self%wc
IF(.NOT.self%fit_coils)THEN ! Fixed coil currents are inputs (in the constant part)
  DO k=1,self%ncoils
    v0=v0+self%cmask(k)*equil%coil_currs(k)*self%uk(:,k)
  END DO
  bvec(:,4:nunk)=0.d0
END IF
db0=v0-self%psi0
!---Linearized residual rows
CALL build_rows(self,src,rows)
ALLOCATE(lin(rows%nrows,0:nunk))
lin(:,1:nunk)=rows%ca+MATMUL(TRANSPOSE(rows%g),bvec)
lin(:,0)=rows%c0+MATMUL(db0,rows%g)
!---Equations
ALLOCATE(mat(nunk,nunk),rhs(nunk),yv(nunk))
mat=0.d0
rhs=0.d0
IF(.NOT.self%fit_coils)THEN
  !---Global target rows, coils fixed
  DO i=1,3
    mat(i,1:3)=lin(i,1:3)
    rhs(i)=-lin(i,0)
  END DO
  DO k=1,self%ncoils
    mat(3+k,3+k)=1.d0
    rhs(3+k)=equil%coil_currs(k)
  END DO
ELSE
  !---Test functions of the least-squares fit (frozen responses)
  ALLOCATE(gt(rows%nrows,nunk))
  gt=rows%ca
  DO i=1,rows%nrows
    IF(rows%rtype(i)/=row_fit)CYCLE
    gt(i,ig)=DOT_PRODUCT(rows%g(:,i),self%psi_vcont)
    DO k=1,self%ncoils
      gt(i,3+k)=DOT_PRODUCT(rows%g(:,i),self%psi_coil(:,k))
    END DO
  END DO
  IF(self%soft)THEN
    ALLOCATE(tf(self%n),tp(self%n))
    CALL k_solve(self,src%bf,tf)
    CALL k_solve(self,src%bp,tp)
    DO i=1,rows%nrows
      IF(rows%rtype(i)/=row_fit)CYCLE
      gt(i,ia)=DOT_PRODUCT(rows%g(:,i),tf)
      gt(i,ib)=DOT_PRODUCT(rows%g(:,i),tp)
    END DO
    DEALLOCATE(tf,tp)
    neq=0
  ELSE
    !---Hard global targets: first two rows exactly, the third (vcontrol) is fit
    DO i=1,2
      mat(i,:)=lin(i,1:nunk)
      rhs(i)=-lin(i,0)
    END DO
    gt(:,ia:ib)=0.d0
    neq=2
  END IF
  IF(rows%niso_wt>0)THEN
    ALLOCATE(dlwb(rows%niso_wt,nunk),dlw0(rows%niso_wt))
    dlwb=MATMUL(TRANSPOSE(rows%dlw),bvec)
    dlw0=MATMUL(db0,rows%dlw)
  END IF
  !---Normal equations of the fit
  DO j=neq+1,nunk
    IF(self%unk_fixed(j))THEN
      mat(j,j)=1.d0
      IF(j==ig)THEN
        rhs(j)=self%gamma0
      ELSE
        rhs(j)=self%c0(j-3)
      END IF
      CYCLE
    END IF
    DO i=1,rows%nrows
      IF((.NOT.self%soft).AND.(rows%rtype(i)==row_glob))CYCLE
      mat(j,:)=mat(j,:)+gt(i,j)*lin(i,1:nunk)
      rhs(j)=rhs(j)-gt(i,j)*lin(i,0)
    END DO
    !---Gradient-weighted isoflux rows: the weight w_i scales both the test function and the residual of the
    !---row, so the normal equations gain 2 sum_i d(ln w_i) gt_i r_i, with r_i the residual at the linearization
    !---point and d(ln w_i) = dlw_i.(psi - psi0)
    DO k=1,rows%niso_wt
      i=rows%iso0+k
      mat(j,:)=mat(j,:)+2.d0*gt(i,j)*rows%c0(i)*dlwb(k,:)
      rhs(j)=rhs(j)-2.d0*gt(i,j)*rows%c0(i)*dlw0(k)
    END DO
  END DO
  DEALLOCATE(gt)
  IF(rows%niso_wt>0)DEALLOCATE(dlwb,dlw0)
END IF
CALL lapack_matinv(nunk,mat,ierr,pm=.FALSE.)
IF(ierr/=0)THEN
  ierr=-6
ELSE
  yv=MATMUL(mat,rhs)
  !---New state
  ALLOCATE(psi_new(self%n))
  psi_new=v0+MATMUL(bvec,yv)
  equil%ffp_scale=yv(ia)
  equil%p_scale=yv(ib)
  equil%vcontrol_val=yv(ig)
  IF(self%fit_coils)equil%coil_currs(1:self%ncoils)=yv(4:nunk)
  CALL equil%psi%restore_local(psi_new)
  IF(.NOT.(ALL(ieee_is_finite(psi_new)).AND.ALL(ieee_is_finite(yv))))THEN
    ierr=-10
  ELSE IF(MAXVAL(ABS(psi_new))<gs_epsilon)THEN
    ierr=-2
  ELSE
    CALL gs_update_bounds(equil)
    ierr=check_bounds(equil)
    IF(ierr==0)THEN
      equil%prof_failed=.FALSE.
      CALL equil%I%update(equil)
      CALL equil%P%update(equil)
      IF(equil%prof_failed)ierr=-10
    END IF
  END IF
  DEALLOCATE(psi_new)
END IF
device%ierr=ierr
DEALLOCATE(bvec,v0,db0,lin,mat,rhs,yv,src%bf,src%bp)
CALL rows_delete(rows)
END SUBROUTINE gs_newton_step
!------------------------------------------------------------------------------
!> Check the plasma bounds and O-point of a Newton state, as @ref oft_gs::gs_solve "gs_solve" does
!!
!! @returns 0 if valid, -10 if not finite, -3 if the closed flux volume is lost (bounds collapsed or reversed)
!! or -4 if the O-point is inside `rmin`
!------------------------------------------------------------------------------
FUNCTION check_bounds(equil) RESULT(ierr)
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
CLASS(gs_equil), INTENT(in) :: equil !< Equilibrium
INTEGER(i4) :: ierr
ierr=0
IF(.NOT.(ALL(ieee_is_finite(equil%plasma_bounds)).AND.ALL(ieee_is_finite(equil%o_point))))THEN
  ierr=-10
ELSE IF(equil%plasma_bounds(2)<=equil%plasma_bounds(1))THEN
  ierr=-3
ELSE IF(equil%o_point(1)<equil%device%rmin)THEN
  ierr=-4
END IF
END FUNCTION check_bounds
!------------------------------------------------------------------------------
!> Destroy a Newton linearization
!------------------------------------------------------------------------------
SUBROUTINE gs_newton_delete(self)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
IF(ASSOCIATED(self%a0))THEN
  CALL self%solver%delete
  CALL self%a0%delete
  DEALLOCATE(self%a0)
END IF
IF(ASSOCIATED(self%m0))THEN
  CALL self%m0%delete
  DEALLOCATE(self%m0)
END IF
IF(ASSOCIATED(self%xv))THEN
  CALL self%xv%delete
  CALL self%bv%delete
  DEALLOCATE(self%xv,self%bv)
END IF
IF(ALLOCATED(self%unk_fixed))DEALLOCATE(self%unk_fixed)
IF(ALLOCATED(self%c0))DEALLOCATE(self%c0)
IF(ALLOCATED(self%cmask))DEALLOCATE(self%cmask)
IF(ALLOCATED(self%psi0))DEALLOCATE(self%psi0)
IF(ALLOCATED(self%vb))DEALLOCATE(self%vb)
IF(ALLOCATED(self%yb))DEALLOCATE(self%yb)
IF(ALLOCATED(self%wc))DEALLOCATE(self%wc)
IF(ALLOCATED(self%uk))DEALLOCATE(self%uk)
IF(ALLOCATED(self%ug))DEALLOCATE(self%ug)
IF(ALLOCATED(self%psi_vcont))DEALLOCATE(self%psi_vcont)
IF(ALLOCATED(self%psi_coil))DEALLOCATE(self%psi_coil)
IF(ALLOCATED(self%grads))DEALLOCATE(self%grads)
IF(ALLOCATED(self%gpax))DEALLOCATE(self%gpax)
NULLIFY(self%a0,self%m0,self%equil,self%device)
self%initialized=.FALSE.
self%soft=.FALSE.
self%fit_coils=.FALSE.
self%err_msg=''
END SUBROUTINE gs_newton_delete
!------------------------------------------------------------------------------
!> Solve \f$ A_0 x = b \f$ with the factored sparse part of the linearized operator
!------------------------------------------------------------------------------
SUBROUTINE a0_solve(self,b,x)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
REAL(r8), INTENT(in) :: b(:) !< Right-hand side
REAL(r8), INTENT(out) :: x(:) !< Solution
LOGICAL :: pm_save
CALL self%bv%restore_local(b)
CALL self%xv%set(0.d0)
pm_save=oft_env%pm; oft_env%pm=.FALSE.
CALL self%solver%apply(self%xv,self%bv)
oft_env%pm=pm_save
CALL vec_get(self%xv,x)
END SUBROUTINE a0_solve
!------------------------------------------------------------------------------
!> Solve \f$ A x = b \f$, \f$ A = A_0 + U V^T \f$ (Woodbury identity)
!------------------------------------------------------------------------------
SUBROUTINE a_solve(self,b,x)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
REAL(r8), INTENT(in) :: b(:) !< Right-hand side
REAL(r8), INTENT(out) :: x(:) !< Solution
REAL(r8) :: t(2)
CALL a0_solve(self,b,x)
t=MATMUL(self%cinv,MATMUL(x,self%vb))
x=x-MATMUL(self%yb,t)
END SUBROUTINE a_solve
!------------------------------------------------------------------------------
!> Solve \f$ K x = b \f$ with the factored \f$ \Delta^*/R \f$ operator of the device
!------------------------------------------------------------------------------
SUBROUTINE k_solve(self,b,x)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
REAL(r8), INTENT(in) :: b(:) !< Right-hand side
REAL(r8), INTENT(out) :: x(:) !< Solution
LOGICAL :: pm_save
CALL self%bv%restore_local(b)
CALL self%xv%set(0.d0)
pm_save=oft_env%pm; oft_env%pm=.FALSE.
CALL self%device%lu_solver%apply(self%xv,self%bv)
oft_env%pm=pm_save
CALL vec_get(self%xv,x)
END SUBROUTINE k_solve
!------------------------------------------------------------------------------
!> Compute \f$ y = K x \f$
!------------------------------------------------------------------------------
SUBROUTINE k_apply(self,x,y)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
REAL(r8), INTENT(in) :: x(:) !< Input
REAL(r8), INTENT(out) :: y(:) !< Result
CALL self%xv%restore_local(x)
CALL self%device%dels%apply(self%xv,self%bv)
CALL vec_get(self%bv,y)
END SUBROUTINE k_apply
!------------------------------------------------------------------------------
!> Evaluate the plasma source at the linearization point with the present inputs
!!
!! Resets \f$ \psi \f$ to the linearization point and updates bounds and flux functions, as the Picard
!! step does before it evaluates the source.
!------------------------------------------------------------------------------
SUBROUTINE eval_source(self,src)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
TYPE(newton_source), INTENT(inout) :: src !< Source quantities
CLASS(oft_vector), POINTER :: rhs,b2,b3
CLASS(gs_equil), POINTER :: equil
REAL(r8) :: itor_tmp(5)
equil=>self%equil
CALL equil%psi%restore_local(self%psi0)
equil%skip_targets=.FALSE.
equil%o_point(1)=-1.d0
CALL gs_update_bounds(equil)
CALL equil%I%update(equil)
CALL equil%P%update(equil)
CALL equil%psi%new(rhs)
CALL equil%psi%new(b2)
CALL equil%psi%new(b3)
CALL gs_source(equil,equil%psi,rhs,b2,b3,src%itor_ffp,src%itor_p,src%estore,src%dflux,src%dflux_d)
src%alpha=equil%ffp_scale
IF(ABS(equil%ffp_scale)>=1.d-8)THEN
  CALL b2%scale(1.d0/equil%ffp_scale)
ELSE
  !---The FF' load is assembled times ffp_scale, so at (near) zero scale it cannot be recovered by division:
  !---assemble the unit load at ffp_scale = 1 instead. The plasma integrals other than the diamagnetic flux do
  !---not depend on the scale (mode 1), and the diamagnetic flux and its derivative are kept at the actual scale
  equil%ffp_scale=1.d0
  CALL gs_source(equil,equil%psi,rhs,b2,b3,itor_tmp(1),itor_tmp(2),itor_tmp(3),itor_tmp(4),itor_tmp(5))
  equil%ffp_scale=src%alpha
END IF
CALL equil%device%zerob_bc%apply(b2)
CALL equil%device%zerob_bc%apply(b3)
ALLOCATE(src%bf(self%n),src%bp(self%n))
CALL vec_get(b2,src%bf)
CALL vec_get(b3,src%bp)
src%pax=equil%P%f(equil%plasma_bounds(2))
CALL rhs%delete
CALL b2%delete
CALL b3%delete
DEALLOCATE(rhs,b2,b3)
END SUBROUTINE eval_source
!------------------------------------------------------------------------------
!> Build the linearized residual rows of a step
!!
!! Global target rows first (`nglob`): with hard targets the three rows of the Picard step, with soft targets
!! its two weighted scale-factor rows. Then, if the coils are fit, the weighted isoflux, flux, saddle and Mirnov
!! targets and the coil regularization, as in @ref oft_gs::gs_fit_isoflux "gs_fit_isoflux".
!------------------------------------------------------------------------------
SUBROUTINE build_rows(self,src,rows)
CLASS(gs_newton), INTENT(inout) :: self !< Linearization object
TYPE(newton_source), INTENT(in) :: src !< Source quantities
TYPE(newton_rows), INTENT(inout) :: rows !< Rows
CLASS(gs_equil), POINTER :: equil
TYPE(gs_factory), POINTER :: device
INTEGER(i4) :: i,j,r,nunk,nfit,cell,nsad,jmax
LOGICAL :: hold(2)
REAL(r8) :: pt(2),wt,wt_max,wt_min,gpsi(2),w(2)
REAL(r8), ALLOCATABLE, DIMENSION(:) :: wt_tmp,gsum
REAL(r8), ALLOCATABLE, DIMENSION(:,:) :: dgv
LOGICAL :: soft_sad
equil=>self%equil
device=>equil%device
nunk=3+self%ncoils
!---Count rows
nsad=equil%saddle_ntargets
soft_sad=.FALSE.
IF(ALL(device%target_weights>0.d0).AND.((equil%R0_target>0.d0).OR.(equil%Z0_target>-1.d98)))THEN
  soft_sad=.TRUE.
  nsad=nsad+1
END IF
nfit=0
IF(self%fit_coils)nfit=equil%isoflux_ntargets+equil%flux_ntargets+2*nsad+equil%mirnov_ntargets+equil%nregularize
rows%nglob=3
IF(self%soft)rows%nglob=2
rows%nrows=rows%nglob+nfit
ALLOCATE(rows%rtype(rows%nrows),rows%g(self%n,rows%nrows),rows%ca(rows%nrows,nunk),rows%c0(rows%nrows))
rows%rtype=row_fit
rows%rtype(1:rows%nglob)=row_glob
rows%g=0.d0
rows%ca=0.d0
rows%c0=0.d0
ALLOCATE(gsum(self%n))
!---Point of the R0 and Z0 targets
pt=equil%o_point
IF(equil%R0_target>0.d0)pt(1)=equil%R0_target
IF(equil%Z0_target>-1.d98)pt(2)=equil%Z0_target
cell=0
hold=.FALSE.
!---Row 1: plasma current or FF' scale
IF(equil%Ip_target>0.d0)THEN
  rows%ca(1,ia)=src%itor_ffp
  rows%ca(1,ib)=src%itor_p
  rows%g(:,1)=self%alpha0*self%grads(:,g_itor_ffp)+self%beta0*self%grads(:,g_itor_p)
  rows%c0(1)=-equil%Ip_target
ELSE
  rows%ca(1,ia)=1.d0
  rows%c0(1)=-equil%ffp_scale
  hold(1)=.TRUE.
END IF
!---Row 2: pressure target (priority as in the Picard step)
IF((equil%R0_target>0.d0).AND.(.NOT.self%soft))THEN
  ! With coil fits the Picard row holds d(f)/dR = 0 for f = psi - vcontrol*psi_vcont + gp*psi_vcont, as the fit
  ! replaces the provisional vcontrol gp of the 3x3 solve: gp = 0 without a Z0 target, otherwise gp is also set
  ! by the Z0 row d(f)/dZ = 0. Eliminating gp from the two rows leaves the single row
  ! psi_vcont_Z(pt)*d(f)/dR - psi_vcont_R(pt)*d(f)/dZ = 0 (the point is fixed with both targets)
  IF(self%fit_coils.AND.(equil%Z0_target>-1.d98))THEN
    gsum=0.d0
    CALL add_point_grad(gsum,pt,[1.d0,0.d0])
    gpsi(1)=DOT_PRODUCT(gsum,self%psi_vcont)
    gsum=0.d0
    CALL add_point_grad(gsum,pt,[0.d0,1.d0])
    gpsi(2)=DOT_PRODUCT(gsum,self%psi_vcont)
    CALL add_point_grad(rows%g(:,2),pt,[gpsi(2),-gpsi(1)])
  ELSE
    CALL add_point_grad(rows%g(:,2),pt,[1.d0,0.d0])
  END IF
  rows%c0(2)=DOT_PRODUCT(rows%g(:,2),self%psi0)
  IF(self%fit_coils)rows%ca(2,ig)=-DOT_PRODUCT(rows%g(:,2),self%psi_vcont)
  ! Without a Z0 target the point follows the O-point (of the total psi) vertically:
  ! d(f_R)(pt) + f_RZ(pt)*dZ_o, with f = psi - vcontrol*psi_vcont with coil fits
  IF(equil%Z0_target<-1.d98)THEN
    IF(self%fit_coils)THEN
      CALL add_opoint_motion(rows%g(:,2),2,self%gamma0)
    ELSE
      CALL add_opoint_motion(rows%g(:,2),2)
    END IF
  END IF
ELSE IF(equil%R0_target>0.d0)THEN
  CONTINUE ! Soft R0 target: saddle row below, zero global row
ELSE IF((equil%dflux_target>-1.d98).AND.(src%dflux_d/=0.d0))THEN
  ! The Picard row limits its step in ffp_scale, but the limit is inactive at a converged equilibrium
  rows%ca(2,ia)=src%dflux_d
  rows%g(:,2)=self%grads(:,g_dflux)
  rows%c0(2)=src%dflux-src%dflux_d*src%alpha-equil%dflux_target
ELSE IF(equil%dflux_target>-1.d98)THEN
  ! No F*F' source: hold the scale factor row 1 leaves free, as the Picard row does (ffp_scale when row 1
  ! sets Ip, otherwise p_scale, as row 1 already holds ffp_scale)
  IF(equil%Ip_target>0.d0)THEN
    rows%ca(2,ia)=1.d0
    rows%c0(2)=-equil%ffp_scale
  ELSE
    rows%ca(2,ib)=1.d0
    rows%c0(2)=-equil%p_scale
  END IF
  hold(2)=.TRUE.
ELSE IF(equil%estore_target>0.d0)THEN
  rows%ca(2,ib)=1.5d0*src%estore
  rows%g(:,2)=1.5d0*self%beta0*self%grads(:,g_estore)
  rows%c0(2)=-equil%estore_target
ELSE IF(equil%pax_target>0.d0)THEN
  rows%ca(2,ib)=src%pax
  rows%g(:,2)=self%beta0*self%gpax
  rows%c0(2)=-equil%pax_target
ELSE IF(equil%Ip_ratio_target>-1.d98)THEN
  rows%ca(2,ia)=src%itor_ffp
  rows%ca(2,ib)=-src%itor_p*equil%Ip_ratio_target
  rows%g(:,2)=self%alpha0*self%grads(:,g_itor_ffp)-self%beta0*equil%Ip_ratio_target*self%grads(:,g_itor_p)
ELSE
  rows%ca(2,ib)=1.d0
  rows%c0(2)=-equil%p_scale
  hold(2)=.TRUE.
END IF
!---Row 3 (hard targets): vertical position or vcontrol
IF(.NOT.self%soft)THEN
  IF(equil%Z0_target>-1.d98)THEN
    CALL add_point_grad(rows%g(:,3),pt,[0.d0,1.d0])
    rows%c0(3)=DOT_PRODUCT(rows%g(:,3),self%psi0)
    ! Without an R0 target the point follows the O-point radially: d(psi_Z)(pt) + psi_RZ(pt)*dR_o
    IF(equil%R0_target<=0.d0)CALL add_opoint_motion(rows%g(:,3),1)
  ELSE
    rows%ca(3,ig)=1.d0
  END IF
ELSE
  !---Soft targets: weighted rows
  DO i=1,2
    rows%ca(i,:)=rows%ca(i,:)*device%target_weights(i)
    rows%g(:,i)=rows%g(:,i)*device%target_weights(i)
    rows%c0(i)=rows%c0(i)*device%target_weights(i)
  END DO
  !---A row that holds a scale factor holds it at its value of the previous iteration in the Picard step, so with
  !---soft targets (a least-squares penalty) it has no effect on the converged equilibrium: drop it. With hard
  !---targets the row keeps the scale factor at its input value, as the nonlinear solve does
  DO i=1,2
    IF(hold(i))THEN
      rows%ca(i,:)=0.d0
      rows%g(:,i)=0.d0
      rows%c0(i)=0.d0
    END IF
  END DO
END IF
IF(.NOT.self%fit_coils)THEN
  DEALLOCATE(gsum)
  RETURN
END IF
!---Coil fit rows (weighted value functionals of psi)
r=rows%nglob
ALLOCATE(wt_tmp(equil%isoflux_ntargets))
wt_tmp=1.d0
rows%iso0=r
IF(device%isoflux_grad_wt_lim>0.d0)THEN
  !---Weights w_j = t_j M/max(lim M, g_j), with g_j = |grad(psi)| at the target and M = max_j g_j. Also store
  !---the gradients of ln(w_j) with respect to psi: zero where the weight is clamped, otherwise
  !---grad(M)/M - grad(g_j)/g_j, with grad(g_j) = (psi_R grad(psi_R) + psi_Z grad(psi_Z))/g_j at the target
  rows%niso_wt=equil%isoflux_ntargets
  ALLOCATE(rows%dlw(self%n,rows%niso_wt),dgv(self%n,rows%niso_wt))
  DO j=1,equil%isoflux_ntargets
    gsum=0.d0
    CALL add_point_grad(gsum,equil%isoflux_targets(1:2,j),[1.d0,0.d0])
    gpsi(1)=DOT_PRODUCT(gsum,self%psi0)
    dgv(:,j)=gpsi(1)*gsum
    gsum=0.d0
    CALL add_point_grad(gsum,equil%isoflux_targets(1:2,j),[0.d0,1.d0])
    gpsi(2)=DOT_PRODUCT(gsum,self%psi0)
    dgv(:,j)=dgv(:,j)+gpsi(2)*gsum
    wt_tmp(j)=SQRT(SUM(gpsi**2))
    IF(wt_tmp(j)>0.d0)dgv(:,j)=dgv(:,j)/wt_tmp(j)
  END DO
END IF
wt_max=MAXVAL(wt_tmp)
wt_min=device%isoflux_grad_wt_lim*wt_max
IF(rows%niso_wt>0)THEN
  jmax=MAXLOC(wt_tmp,DIM=1)
  DO j=1,equil%isoflux_ntargets
    IF(wt_tmp(j)>wt_min)THEN
      rows%dlw(:,j)=dgv(:,jmax)/wt_max-dgv(:,j)/wt_tmp(j)
    ELSE
      rows%dlw(:,j)=0.d0 ! Clamped weight (constant)
    END IF
  END DO
  DEALLOCATE(dgv)
END IF
DO j=1,equil%isoflux_ntargets
  r=r+1
  wt=equil%isoflux_targets(3,j)*wt_max/MAX(wt_min,wt_tmp(j))
  CALL add_point_val(rows%g(:,r),equil%isoflux_targets(1:2,j),wt)
  CALL add_point_val(rows%g(:,r),equil%isoflux_targets(4:5,j),-wt)
END DO
DEALLOCATE(wt_tmp)
DO j=1,equil%flux_ntargets
  r=r+1
  CALL add_point_val(rows%g(:,r),equil%flux_targets(1:2,j),equil%flux_targets(4,j))
  rows%c0(r)=-equil%flux_targets(3,j)*equil%flux_targets(4,j)
END DO
DO j=1,nsad
  IF(j<=equil%saddle_ntargets)THEN
    w=equil%saddle_targets(3,j)
    CALL add_point_grad(rows%g(:,r+1),equil%saddle_targets(1:2,j),[w(1),0.d0])
    CALL add_point_grad(rows%g(:,r+2),equil%saddle_targets(1:2,j),[0.d0,w(2)])
  ELSE ! O-point target as a saddle target (soft targets)
    w=device%target_weights(3)
    CALL add_point_grad(rows%g(:,r+1),pt,[w(1),0.d0])
    CALL add_point_grad(rows%g(:,r+2),pt,[0.d0,w(2)])
  END IF
  r=r+2
END DO
DO j=1,equil%mirnov_ntargets
  r=r+1
  wt=equil%mirnov_targets(6,j)/equil%mirnov_targets(1,j)
  CALL add_point_grad(rows%g(:,r),equil%mirnov_targets(1:2,j), &
    [equil%mirnov_targets(4,j)*wt,-equil%mirnov_targets(3,j)*wt])
  rows%c0(r)=-equil%mirnov_targets(5,j)*equil%mirnov_targets(6,j)
END DO
!---Value at the linearization point (rows are r = g.psi + c0)
DO i=rows%nglob+1,r
  rows%c0(i)=rows%c0(i)+DOT_PRODUCT(rows%g(:,i),self%psi0)
END DO
!---Regularization
DO i=1,equil%nregularize
  r=r+1
  rows%rtype(r)=row_reg
  rows%ca(r,4:nunk)=equil%coil_reg_mat(i,1:self%ncoils)
  rows%ca(r,ig)=equil%coil_reg_mat(i,self%ncoils+1)
  rows%c0(r)=-equil%coil_reg_targets(i)
END DO
DEALLOCATE(gsum)
CONTAINS
!---Add psi_RZ(pt) times the motion of O-point coordinate `comp` (1: R, 2: Z) to row v. At the O-point
!---grad(psi) = 0, so dx_o = -H^-1 grad(dpsi)(x_o), with H the Hessian of psi
SUBROUTINE add_opoint_motion(v,comp,vcont)
REAL(r8), INTENT(inout) :: v(:)
INTEGER(i4), INTENT(in) :: comp
REAL(r8), OPTIONAL, INTENT(in) :: vcont !< Remove this multiple of the vcontrol flux from psi_RZ(pt)
INTEGER(i4) :: k
REAL(r8) :: d2o(6),d2p(6),d2v(6),hdet
CALL psi_hessian(equil%psi,equil%o_point,d2o)
CALL psi_hessian(equil%psi,pt,d2p)
IF(PRESENT(vcont))THEN
  DO k=1,self%ncoils
    IF(device%coil_vcont(k)==0.d0)CYCLE
    CALL psi_hessian(device%psi_coil(k)%f,pt,d2v)
    d2p=d2p-vcont*device%coil_vcont(k)*d2v
  END DO
END IF
hdet=d2o(1)*d2o(4)-d2o(2)**2
IF(ABS(hdet)<=0.d0)RETURN
IF(comp==1)THEN ! dR_o = -(psi_ZZ dpsi_R - psi_RZ dpsi_Z)/det
  CALL add_point_grad(v,equil%o_point,d2p(2)*[-d2o(4),d2o(2)]/hdet)
ELSE ! dZ_o = -(psi_RR dpsi_Z - psi_RZ dpsi_R)/det
  CALL add_point_grad(v,equil%o_point,d2p(2)*[d2o(2),-d2o(1)]/hdet)
END IF
END SUBROUTINE add_opoint_motion
!---Hessian [RR, RZ, -, ZZ, -, -] of the flux u at point p
SUBROUTINE psi_hessian(u,p,d2)
CLASS(oft_vector), TARGET, INTENT(inout) :: u
REAL(r8), INTENT(in) :: p(2)
REAL(r8), INTENT(out) :: d2(6)
TYPE(oft_lag_bg2interp) :: psi_g2eval
REAL(r8) :: f(3),goptmp(3,3),vol
psi_g2eval%u=>u
CALL psi_g2eval%setup(device%fe_rep)
CALL bmesh_findcell(device%fe_rep%mesh,cell,p,f)
CALL device%fe_rep%mesh%jacobian(cell,f,goptmp,vol)
CALL psi_g2eval%interp(cell,f,goptmp,d2)
CALL psi_g2eval%delete
END SUBROUTINE psi_hessian
!---Add w times the basis functions at point p to row v
SUBROUTINE add_point_val(v,p,w)
REAL(r8), INTENT(inout) :: v(:)
REAL(r8), INTENT(in) :: p(2),w
INTEGER(i4) :: jc
INTEGER(i4), ALLOCATABLE :: dofs(:)
REAL(r8) :: f(3),val
ALLOCATE(dofs(device%fe_rep%nce))
CALL bmesh_findcell(device%fe_rep%mesh,cell,p,f)
CALL device%fe_rep%ncdofs(cell,dofs)
DO jc=1,device%fe_rep%nce
  CALL oft_blag_eval(device%fe_rep,cell,jc,f,val)
  v(dofs(jc))=v(dofs(jc))+w*val
END DO
DEALLOCATE(dofs)
END SUBROUTINE add_point_val
!---Add w.grad of the basis functions at point p to row v
SUBROUTINE add_point_grad(v,p,w)
REAL(r8), INTENT(inout) :: v(:)
REAL(r8), INTENT(in) :: p(2),w(2)
INTEGER(i4) :: jc
INTEGER(i4), ALLOCATABLE :: dofs(:)
REAL(r8) :: f(3),goptmp(3,3),vol,gval(3)
ALLOCATE(dofs(device%fe_rep%nce))
CALL bmesh_findcell(device%fe_rep%mesh,cell,p,f)
CALL device%fe_rep%mesh%jacobian(cell,f,goptmp,vol)
CALL device%fe_rep%ncdofs(cell,dofs)
DO jc=1,device%fe_rep%nce
  CALL oft_blag_geval(device%fe_rep,cell,jc,f,gval,goptmp)
  v(dofs(jc))=v(dofs(jc))+w(1)*gval(1)+w(2)*gval(2)
END DO
DEALLOCATE(dofs)
END SUBROUTINE add_point_grad
END SUBROUTINE build_rows
!------------------------------------------------------------------------------
!> Destroy rows
!------------------------------------------------------------------------------
SUBROUTINE rows_delete(rows)
TYPE(newton_rows), INTENT(inout) :: rows !< Rows
IF(ALLOCATED(rows%rtype))DEALLOCATE(rows%rtype,rows%g,rows%ca,rows%c0)
IF(ALLOCATED(rows%dlw))DEALLOCATE(rows%dlw)
rows%niso_wt=0
rows%nrows=0
rows%nglob=0
END SUBROUTINE rows_delete
!------------------------------------------------------------------------------
!> Gradients of the plasma integrals of @ref oft_gs::gs_source "gs_source" with respect to the nodal
!! \f$ \psi \f$
!!
!! Columns of `grads`: \f$ I_{FF'} \f$ (`itor_ffp`), \f$ I_{P'} \f$ (`itor_press`), the stored energy integral
!! (`estore`) and the diamagnetic flux (`dflux_ffp`, at `ffp_scale` = `alpha`). The flux functions are
!! \f$ f'(\psi) = g(\hat{\psi}) \f$ and \f$ f = (\psi_{axis}-\psi_{LCFS}) G(\hat{\psi}) \f$, so the bound
!! terms are \f$ \partial f'/\partial \psi_{LCFS} = -f''(1-\hat{\psi}) \f$,
!! \f$ \partial f'/\partial \psi_{axis} = -f''\hat{\psi} \f$, \f$ \partial f/\partial \psi_{LCFS} = -(f'(1-\hat{\psi}) + G) \f$ and
!! \f$ \partial f/\partial \psi_{axis} = G - f'\hat{\psi} \f$, applied through the interpolation weights `vb`.
!! With cut cells the motion of the plasma part of each cell crossed by the LCFS is included, as in
!! @ref oft_gs_td::build_linearized "build_linearized".
!------------------------------------------------------------------------------
SUBROUTINE gs_newton_grads(equil,psi_vals,vb,alpha,grads)
CLASS(gs_equil), INTENT(inout) :: equil !< Equilibrium (bounds and flux functions of `psi_vals`)
REAL(r8), INTENT(in) :: psi_vals(:) !< \f$ \psi \f$
REAL(r8), INTENT(in) :: vb(:,:) !< Interpolation weights of the bounds [n,2]
REAL(r8), INTENT(in) :: alpha !< `ffp_scale` for the diamagnetic flux
REAL(r8), INTENT(out) :: grads(:,:) !< Gradients [n,4]
TYPE(gs_factory), POINTER :: device
TYPE(oft_quad_type) :: lcfs_quad
INTEGER(i4) :: j,m,l,kv,ki,nq,ncut_max,rule,nlcfs
INTEGER(i4), ALLOCATABLE :: j_lag(:)
REAL(r8) :: pb(2),dpsi,psitmp,psihat,v,wq,pt(3),goptmp(3,3),rr,f0,sgn
REAL(r8) :: fi(3),fp(3),c(3,4),gb(2,4),h(4),ftmp,dddf
REAL(r8), ALLOCATABLE :: rop(:)
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), ALLOCATABLE :: lcfs_pts(:,:),lcfs_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
LOGICAL :: clipped,curved
device=>equil%device
pb=equil%plasma_bounds
dpsi=pb(2)-pb(1)
f0=equil%I%f_offset
sgn=SIGN(1.d0,f0)
grads=0.d0
gb=0.d0
CALL gs_plasma_rule_setup(equil,rule,ncut_max,clipped)
IF(clipped)CALL set_quad_1d(lcfs_quad,device%fe_rep%order+2)
!$omp parallel private(j,m,l,kv,ki,nq,j_lag,psitmp,psihat,v,wq,pt,goptmp,rr,fi,fp,c,h,ftmp,dddf,rop, &
!$omp cut_pts,cut_wts,lcfs_pts,lcfs_wts,qpts,qwts,curved,nlcfs) reduction(+:gb)
ALLOCATE(j_lag(device%fe_rep%nce),rop(device%fe_rep%nce))
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max))
IF(clipped)ALLOCATE(lcfs_pts(3,lcfs_quad%np),lcfs_wts(lcfs_quad%np))
!$omp do schedule(static)
DO j=1,device%fe_rep%mesh%nc
  IF(device%fe_rep%mesh%reg(j)/=1)CYCLE
  CALL device%fe_rep%ncdofs(j,j_lag)
  curved=cell_is_curved(device%fe_rep%mesh,j)
  CALL gs_plasma_cell_quad(equil,j,rule,psi_vals,cut_pts,cut_wts,nq,qpts,qwts)
  DO m=1,nq
    IF(curved.OR.(m==1))CALL device%fe_rep%mesh%jacobian(j,qpts(:,m),goptmp,v)
    wq=v*qwts(m)
    pt=device%fe_rep%mesh%log2phys(j,qpts(:,m))
    IF(.NOT.clipped)THEN
      IF(.NOT.gs_test_bounds(equil,pt))CYCLE
    END IF
    CALL oft_blag_eval_all(device%fe_rep,j,qpts(:,m),rop)
    psitmp=0.d0
    DO l=1,device%fe_rep%nce
      psitmp=psitmp+psi_vals(j_lag(l))*rop(l)
    END DO
    ! Held at the LCFS values (clipped) or outside: no variation
    IF(psitmp<=pb(1))CYCLE
    rr=pt(1)
    psihat=(psitmp-pb(1))/dpsi
    fi=[equil%I%f(psitmp),equil%I%fp(psitmp),equil%I%fpp(psitmp)]
    fp=[equil%P%f(psitmp),equil%P%fp(psitmp),equil%P%fpp(psitmp)]
    !---Coefficients of d(psi), d(psi_LCFS), d(psi_axis) for each integral
    c(:,1)=0.5d0*fi(3)/(rr+gs_epsilon)*wq*[1.d0,-(1.d0-psihat),-psihat]
    c(:,2)=rr*fp(3)*wq*[1.d0,-(1.d0-psihat),-psihat]
    c(:,3)=rr*wq*[fp(2),-(fp(2)*(1.d0-psihat)+fp(1)/dpsi),fp(1)/dpsi-fp(2)*psihat]
    c(:,4)=0.d0
    ftmp=SQRT(alpha*fi(1)+f0**2)
    IF(ftmp>0.d0)THEN
      dddf=sgn*alpha/(2.d0*ftmp*(rr+gs_epsilon))*wq
      c(:,4)=dddf*[fi(2),-(fi(2)*(1.d0-psihat)+fi(1)/dpsi),fi(1)/dpsi-fi(2)*psihat]
    END IF
    DO l=1,device%fe_rep%nce
      DO kv=1,4
        !$omp atomic
        grads(j_lag(l),kv)=grads(j_lag(l),kv)+c(1,kv)*rop(l)
      END DO
    END DO
    gb=gb+c(2:3,:)
  END DO
  !---Motion of the plasma part of cut cells: contour integral of the integrand along the LCFS
  IF(clipped)THEN
    CALL gs_plasma_cell_lcfs_quad(equil,j,psi_vals(device%fe_rep%mesh%lc(:,j)),lcfs_quad,nlcfs,lcfs_pts,lcfs_wts)
    DO m=1,nlcfs
      CALL device%fe_rep%mesh%jacobian(j,lcfs_pts(:,m),goptmp,v)
      pt=device%fe_rep%mesh%log2phys(j,lcfs_pts(:,m))
      CALL oft_blag_eval_all(device%fe_rep,j,lcfs_pts(:,m),rop)
      psitmp=0.d0
      DO l=1,device%fe_rep%nce
        psitmp=psitmp+psi_vals(j_lag(l))*rop(l)
      END DO
      psitmp=MAX(psitmp,pb(1))
      rr=pt(1)
      fi=[equil%I%f(psitmp),equil%I%fp(psitmp),0.d0]
      fp=[equil%P%f(psitmp),equil%P%fp(psitmp),0.d0]
      wq=2.d0*v*lcfs_wts(m)
      h(1)=0.5d0*fi(2)/(rr+gs_epsilon)*wq
      h(2)=rr*fp(2)*wq
      h(3)=rr*fp(1)*wq
      h(4)=(sgn*SQRT(alpha*fi(1)+f0**2)-f0)/(rr+gs_epsilon)*wq
      DO kv=1,3
        l=device%fe_rep%mesh%lc(kv,j)
        DO ki=1,4
          !$omp atomic
          grads(l,ki)=grads(l,ki)+h(ki)*lcfs_pts(kv,m)
        END DO
      END DO
      gb(1,:)=gb(1,:)-h
    END DO
  END IF
END DO
DEALLOCATE(j_lag,rop,cut_pts,cut_wts)
IF(clipped)DEALLOCATE(lcfs_pts,lcfs_wts)
!$omp end parallel
IF(clipped)CALL lcfs_quad%delete()
!---Bound terms and scale factors (as in gs_source)
DO kv=1,4
  grads(:,kv)=grads(:,kv)+gb(1,kv)*vb(:,1)+gb(2,kv)*vb(:,2)
END DO
grads=grads*equil%psiscale
grads(:,g_estore)=grads(:,g_estore)*2.d0*pi
END SUBROUTINE gs_newton_grads
!------------------------------------------------------------------------------
!> Copy the local values of a vector into an array
!------------------------------------------------------------------------------
SUBROUTINE vec_get(vec,x)
CLASS(oft_vector), INTENT(inout) :: vec !< Vector
REAL(r8), INTENT(out) :: x(:) !< Values
REAL(r8), POINTER, DIMENSION(:) :: vtmp
NULLIFY(vtmp)
CALL vec%get_local(vtmp)
x=vtmp
DEALLOCATE(vtmp)
END SUBROUTINE vec_get
END MODULE oft_gs_newton
