!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Operator-level verification tests for 3-D xMHD semi-implicit stabilization
! (xmhd_si, xmhd_si_sound, xmhd_si_full) and shared xmhd_si_ops kernels:
!   mode='kernel' (default when test_si_ops_options is omitted):
!                 negative gp0 clamping, curved-B0 Q(alpha*B0)=0 gauge invariance,
!                 symmetry/PSD of full=.FALSE., and matrix-flux equivalence.
!   mode='ops'  : independent quadrature of xmhd_si_full J0 and grad(p0) terms with
!                 complete Q(v) = (B0.grad)v - B0(div v) - (v.grad)B0, and
!                 residual-vs-Jacobian centered FD sweep over h = 1e-3, 1e-4, 1e-5.
!   mode='p1'   : curved-B0 field-aligned flow nullspace K(alpha*B0) ~ 0 and
!                 force-free equilibrium symmetry <u, K_full v> ~ <v, K_full u>
!                 through full xmhd operator assembly (xmhd_project_b_vlag + xmhd_si_ops).
!   mode='bdf2' : linear BDF2 history-state RHS test verifying K*(V^{n+1} - (4*V^n - V^{n-1})/3)
!                 on both the first BDF2 step after backward Euler startup and a subsequent step.
MODULE si_test_fields
USE oft_base
USE fem_utils, ONLY: fem_interp
IMPLICIT NONE

TYPE, EXTENDS(fem_interp) :: si_smooth_field
  CHARACTER(LEN=8) :: kind = 'b0'
  REAL(r8) :: amp = 1.d0
CONTAINS
  PROCEDURE :: interp => si_smooth_interp
END TYPE si_smooth_field

CONTAINS

SUBROUTINE si_smooth_interp(self,cell,f,gop,val)
CLASS(si_smooth_field), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3),x,y,z,env
pt = self%mesh%log2phys(cell,f)
x = 2.d0*pi*pt(1)
y = 2.d0*pi*pt(2)
z = 2.d0*pi*pt(3)
! Smooth wall-vanishing envelope along z in [-0.5, 0.5]
env = SIN(pi*(pt(3) + 0.5d0))
SELECT CASE(TRIM(self%kind))
  CASE('b0')
    ! Divergence-free nonuniform curved B0 with nonzero grad(B0) and curl(B0) everywhere
    val(1) = self%amp*SIN(y)
    val(2) = self%amp*COS(z)
    val(3) = self%amp*(1.d0 + 0.35d0*COS(x))
  CASE('abc')
    ! Exact triply periodic force-free ABC equilibrium: div(B0)=0, curl(B0) = (2*pi)*B0
    val(1) = self%amp*(SIN(z) + COS(y))
    val(2) = self%amp*(SIN(x) + COS(z))
    val(3) = self%amp*(SIN(y) + COS(x))
  CASE('n0')
    val(1) = self%amp*(1.d0 + 0.25d0*SIN(x) + 0.15d0*COS(y))
  CASE('t0')
    val(1) = self%amp*(1.d0 + 0.20d0*COS(y) + 0.12d0*SIN(z))
  CASE('const')
    val(1) = self%amp
  CASE('v0')
    val(1) = self%amp*SIN(z)*env
    val(2) = self%amp*COS(x)*env
    val(3) = self%amp*SIN(y)*env
  CASE('v1')
    ! Distinct smooth velocity field to separate u_eval from u_ref
    val(1) = self%amp*(0.6d0*COS(y) - 0.3d0*SIN(x))*env
    val(2) = self%amp*(0.5d0*SIN(z) + 0.4d0*COS(y))*env
    val(3) = self%amp*(0.7d0*COS(x) + 0.2d0*SIN(z))*env
  CASE('w')
    ! Trial velocity exciting div(w), Q(w), (w.grad)B0, J0 x Q(w), and w . grad(p0)
    val(1) = self%amp*(COS(x) + 0.5d0*SIN(y))*env
    val(2) = self%amp*(SIN(y) + 0.4d0*COS(z))*env
    val(3) = self%amp*(COS(z) + 0.3d0*SIN(x))*env
  CASE('ua')
    ! Smooth periodic trial velocity A for force-free symmetry and non-parallel reference
    val(1) = self%amp*(COS(x) + 0.6d0*SIN(y) - 0.4d0*COS(z))
    val(2) = self%amp*(0.5d0*COS(y) + SIN(z) + 0.3d0*SIN(x))
    val(3) = self%amp*(0.7d0*SIN(x) - 0.5d0*COS(z) + 0.2d0*COS(y))
  CASE('ub')
    ! Smooth periodic trial velocity B linearly independent from ua
    val(1) = self%amp*(0.4d0*SIN(x) - 0.8d0*COS(y) + 0.5d0*SIN(z))
    val(2) = self%amp*(0.9d0*SIN(y) + 0.3d0*COS(x) - 0.6d0*COS(z))
    val(3) = self%amp*(-0.5d0*COS(x) + 0.7d0*SIN(y) + 0.4d0*SIN(z))
  CASE('dv')
    ! Periodic perturbation for BDF2 history-state variation (no wall envelope)
    val(1) = self%amp*(COS(x) + 0.5d0*SIN(y) + 0.25d0*COS(z))
    val(2) = self%amp*(SIN(y) + 0.4d0*COS(z) - 0.30d0*SIN(x))
    val(3) = self%amp*(COS(z) + 0.3d0*SIN(x) + 0.20d0*SIN(y))
  CASE('db')
    ! Divergence-free periodic B perturbation for linear BDF2 startup
    val(1) = self%amp*COS(z)
    val(2) = self%amp*SIN(x)
    val(3) = self%amp*COS(y)
  CASE('dn')
    val(1) = self%amp*(0.4d0*COS(x) - 0.3d0*SIN(y) + 0.2d0*COS(z))
  CASE('dt')
    val(1) = self%amp*(0.3d0*SIN(y) + 0.25d0*COS(z) - 0.2d0*SIN(x))
  CASE DEFAULT
    CALL oft_abort('Unknown smooth field kind','si_smooth_interp',__FILE__)
END SELECT
END SUBROUTINE si_smooth_interp
END MODULE si_test_fields

PROGRAM test_MUG_si_ops
USE oft_base
USE oft_quadrature
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_mesh_type, ONLY: oft_mesh, cell_is_curved
USE oft_la_base, ONLY: oft_vector, oft_local_mat, OFT_ACCESS_ACCUMULATE
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_fem, oft_3D_lagrange_cast, &
  oft_lag_eval_all, oft_lag_geval_all, oft_lag_npos
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_ginterp, &
  oft_lag_vrinterp, oft_lag_vdinterp
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup, oft_hcurl_fem, &
  oft_3D_hcurl_cast
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, &
  oft_hcurl_grad_rinterp, oft_hcurl_grad_cinterp
USE mhd_utils, ONLY: mu0, proton_mass, elec_charge
USE xmhd_si_ops, ONLY: xmhd_si_coeffs, xmhd_si_local, xmhd_si_flux
USE xmhd, ONLY: xmhd_run, xmhd_lin_run, xmhd_minlev, xmhd_sub_fields, &
  xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
  xmhd_ML_lagrange, xmhd_ML_vlagrange, oft_xmhd_push, &
  oft_xmhd_create, oft_xmhd_ops, xmhd_set_ops, jac_dt, xmhd_linear, &
  xmhd_si, xmhd_si_sound, xmhd_si_full, xmhd_si_ref, xmhd_update_si_b_vlag, &
  ML_xmhd_rep, oft_xmhd_massmatrix, vel_scale, den_scale, temp_scale
USE test_phys_helpers, ONLY: project_hcurl_field, project_vlag_field, project_lag_field
USE si_test_fields, ONLY: si_smooth_field
IMPLICIT NONE

TYPE(multigrid_mesh) :: mg_mesh
CLASS(oft_mesh), POINTER :: mesh => NULL()
CLASS(oft_scalar_fem), POINTER :: lag_fe => NULL()
CLASS(oft_hcurl_fem), POINTER :: hcurl_fe => NULL()
CLASS(oft_vector), POINTER :: b_vec,v_vec,n_vec,t_vec,v1_vec,w_vec,ub_vec
CLASS(oft_vector), POINTER :: db_vec,dv_vec,dn_vec,dt_vec
CLASS(oft_vector), POINTER :: u_ref,u_eval,w_full,ub_full,up,um,fp,fm,f0p,f0m,df_si,dj_si,tmp1,tmp2
CLASS(oft_vector), POINTER :: du0,du1,du2,du3,u_eq,dv_full,k_dv,rhs_si,rhs_0,dva,dvb,diff_v
TYPE(xmhd_sub_fields) :: init_fields,pert_fields
TYPE(oft_xmhd_massmatrix) :: xmhd_mop
INTEGER(i4) :: io_unit,ierr,icase,ih,istep
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = 2
CHARACTER(LEN=8) :: test_mode = 'kernel'
REAL(r8) :: dt_test = 2.d-5
REAL(r8) :: b0_amp = 0.2d0
REAL(r8) :: n0_amp = 1.d20
REAL(r8) :: t0_amp = 5.d2
REAL(r8) :: v0_amp = 2.d4
REAL(r8) :: s_a,s_s,h_val,rel_err,cos_sim,sig_norm,ref_norm,bc_leak,nonv_leak,ratio_k,db0_ratio
REAL(r8) :: par_jac_ratio,par_res_ratio,sym_ab,sym_ba,sym_rel,j0_ratio,h_vals(3)
REAL(r8), ALLOCATABLE :: r_mag(:,:),r_snd(:,:),r_ref(:,:),v_diff(:,:)
LOGICAL :: s_full,ok_all
NAMELIST/test_si_ops_options/order,minlev,test_mode,dt_test

CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_si_ops_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)test_mode = 'kernel'

CALL multigrid_construct(mg_mesh)
IF(TRIM(test_mode)=='kernel')THEN
  CALL run_kernel_check(mg_mesh)
  CALL oft_finalize
  STOP
END IF
mesh => mg_mesh%mesh

! Build FE hierarchy matching MUG 3-D xMHD
ALLOCATE(xmhd_ML_lagrange,xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh,order,xmhd_ML_lagrange,ML_vlag_obj=xmhd_ML_vlagrange,minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
ALLOCATE(xmhd_ML_H1)
CALL oft_h1_setup(mg_mesh,order+1,xmhd_ML_H1,minlev=minlev)
CALL h1_setup_interp(xmhd_ML_H1)
ALLOCATE(xmhd_ML_hcurl)
CALL oft_hcurl_setup(mg_mesh,order,xmhd_ML_hcurl,minlev=minlev)
CALL hcurl_setup_interp(xmhd_ML_hcurl)
ALLOCATE(xmhd_ML_hcurl_grad,xmhd_ML_H1grad)
CALL oft_hcurl_grad_setup(xmhd_ML_hcurl,xmhd_ML_H1,xmhd_ML_hcurl_grad,xmhd_ML_H1grad,minlev)
CALL hcurl_grad_setup_interp(xmhd_ML_hcurl_grad,xmhd_ML_H1)
xmhd_minlev = minlev
IF(.NOT.oft_3D_lagrange_cast(lag_fe,xmhd_ML_lagrange%current_level)) &
  CALL oft_abort('Invalid Lagrange FE object','test_MUG_si_ops',__FILE__)
IF(.NOT.oft_3D_hcurl_cast(hcurl_fe,xmhd_ML_hcurl%current_level)) &
  CALL oft_abort('Invalid H(curl) FE object','test_MUG_si_ops',__FILE__)

ok_all = .TRUE.

IF(TRIM(test_mode)=='ops')THEN
  ! Project smooth nonuniform fields onto the FE spaces
  CALL project_smooth_hcurl('b0',b0_amp,b_vec)
  CALL project_smooth_vlag('v0',v0_amp,v_vec)
  CALL project_smooth_lag('n0',n0_amp,n_vec)
  CALL project_smooth_lag('t0',t0_amp,t_vec)
  ! Initialize xMHD operators via a 0-step nonlinear setup pass
  init_fields%B => b_vec
  init_fields%V => v_vec
  init_fields%Ne => n_vec
  init_fields%Ti => t_vec
  CALL xmhd_run(init_fields)
  ! Save scaled reference state u_ref
  CALL oft_xmhd_create(u_ref)
  CALL init_fields%V%scale(1.d0/vel_scale)
  CALL init_fields%Ne%scale(1.d0/den_scale)
  CALL init_fields%Ti%scale(1.d0/temp_scale)
  CALL oft_xmhd_push(init_fields,u_ref)
  CALL init_fields%V%scale(vel_scale)
  CALL init_fields%Ne%scale(den_scale)
  CALL init_fields%Ti%scale(temp_scale)
  ! Build distinct evaluation state u_eval with a different smooth velocity V1
  CALL project_smooth_vlag('v1',v0_amp,v1_vec)
  CALL oft_xmhd_create(u_eval)
  CALL u_eval%add(0.d0,1.d0,u_ref)
  CALL v1_vec%scale(1.d0/vel_scale)
  init_fields%V => v1_vec
  CALL init_fields%Ne%scale(1.d0/den_scale)
  CALL init_fields%Ti%scale(1.d0/temp_scale)
  CALL oft_xmhd_push(init_fields,u_eval)
  CALL init_fields%Ne%scale(den_scale)
  CALL init_fields%Ti%scale(temp_scale)
  init_fields%V => v_vec
  ! Build velocity-only trial/perturbation vector w_full restricted to free velocity DoFs
  CALL project_smooth_vlag('w',v0_amp,w_vec)
  CALL zero_bc_vlag(w_vec)
  CALL oft_xmhd_create(w_full)
  CALL w_full%set(0.d0)
  CALL w_vec%scale(1.d0/vel_scale)
  CALL push_vel_only(w_vec,w_full)
  CALL w_vec%scale(vel_scale)
  ! Allocate work vectors
  CALL oft_xmhd_create(up); CALL oft_xmhd_create(um)
  CALL oft_xmhd_create(fp); CALL oft_xmhd_create(fm)
  CALL oft_xmhd_create(f0p); CALL oft_xmhd_create(f0m)
  CALL oft_xmhd_create(df_si); CALL oft_xmhd_create(dj_si)
  CALL oft_xmhd_create(tmp1); CALL oft_xmhd_create(tmp2)
  ! Freeze reference state and timestep
  xmhd_si_ref => u_ref
  jac_dt = dt_test
  oft_xmhd_ops%A%dt = dt_test
  !----------------------------------------------------------------------------
  ! Check 1: Full operator terms (xmhd_si_full=T minus xmhd_si_full=F)
  ! compared against independent quadrature of J0 x Q(w) (with complete Q(w)
  ! including -(w.grad)B0) and w . grad(p0)
  !----------------------------------------------------------------------------
  ALLOCATE(r_mag(lag_fe%ne,3),r_snd(lag_fe%ne,3),r_ref(lag_fe%ne,3),v_diff(lag_fe%ne,3))
  CALL compute_indep_full_quad(b_vec,n_vec,t_vec,w_vec,dt_test,r_mag,r_snd,db0_ratio)
  WRITE(*,'(A,ES11.3)')'FULL_QUAD_DB0_RATIO =',db0_ratio
  IF(db0_ratio<1.d-1)ok_all=.FALSE.
  ! Build state u_trial with B,n,T from u_ref and V = w_full
  CALL up%add(0.d0,1.d0,u_ref)
  CALL copy_vel_block(w_full,up)
  DO icase=1,3
    SELECT CASE(icase)
      CASE(1) ! Magnetic-only
        s_a = 1.d0; s_s = 0.d0; r_ref = r_mag
      CASE(2) ! Acoustic-only
        s_a = 0.d0; s_s = 1.d0; r_ref = r_snd
      CASE(3) ! Combined magnetic + acoustic
        s_a = 1.d0; s_s = 1.d0; r_ref = r_mag + r_snd
    END SELECT
    xmhd_si = s_a; xmhd_si_sound = s_s
    xmhd_si_full = .FALSE.
    CALL oft_xmhd_ops%A%apply(up,f0p)
    CALL xmhd_set_ops(u_eval)
    CALL oft_xmhd_ops%J%apply(w_full,tmp1)
    xmhd_si_full = .TRUE.
    CALL oft_xmhd_ops%A%apply(up,fp)
    CALL xmhd_set_ops(u_eval)
    CALL oft_xmhd_ops%J%apply(w_full,tmp2)
    ! Residual difference: full - spd
    CALL df_si%add(0.d0,1.d0,fp,-1.d0,f0p)
    CALL extract_vel_array(df_si,v_diff)
    CALL compare_vel_arrays(v_diff,r_ref,sig_norm,ref_norm,rel_err,cos_sim,bc_leak)
    CALL nonvel_norm(df_si,nonv_leak)
    WRITE(*,'(A,I1,A,ES11.3,A,ES11.3,A,F14.11,A,ES10.2)') &
      'FULL_QUAD_RES case=',icase,' ref=',ref_norm,' rel_err=',rel_err,' cos=',cos_sim,' bc=',bc_leak
    IF((ref_norm<1.d-10).OR.(sig_norm<1.d-10).OR.(rel_err>1.d-11).OR. &
       (cos_sim<1.d0-1.d-11).OR.(bc_leak>1.d-14).OR.(nonv_leak>1.d-14))ok_all=.FALSE.
    ! Jacobian difference: (J_full - J_spd) * w
    CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
    CALL extract_vel_array(dj_si,v_diff)
    CALL compare_vel_arrays(v_diff,r_ref,sig_norm,ref_norm,rel_err,cos_sim,bc_leak)
    CALL nonvel_norm(dj_si,nonv_leak)
    WRITE(*,'(A,I1,A,ES11.3,A,ES11.3,A,F14.11,A,ES10.2)') &
      'FULL_QUAD_JAC case=',icase,' ref=',ref_norm,' rel_err=',rel_err,' cos=',cos_sim,' bc=',bc_leak
    IF((ref_norm<1.d-10).OR.(sig_norm<1.d-10).OR.(rel_err>1.d-11).OR. &
       (cos_sim<1.d0-1.d-11).OR.(bc_leak>1.d-14).OR.(nonv_leak>1.d-14))ok_all=.FALSE.
  END DO
  DEALLOCATE(r_mag,r_snd,r_ref,v_diff)
  !----------------------------------------------------------------------------
  ! Check 2: Residual vs Jacobian agreement across h = 1e-3, 1e-4, 1e-5
  ! Subtracting SI-disabled action on both sides isolates K_ref * w, which is
  ! strictly linear in V for frozen xmhd_si_ref so centered FD matches to
  ! O(eps_mach / h) roundoff at all three perturbation sizes.
  !----------------------------------------------------------------------------
  h_vals = (/1.d-3, 1.d-4, 1.d-5/)
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_eval)
  CALL oft_xmhd_ops%J%apply(w_full,tmp1)
  DO icase=1,3
    SELECT CASE(icase)
      CASE(1) ! Magnetic-only SPD (includes -(v.grad)B0)
        s_a = 1.d0; s_s = 0.d0; s_full = .FALSE.
      CASE(2) ! Acoustic-only SPD
        s_a = 0.d0; s_s = 1.d0; s_full = .FALSE.
      CASE(3) ! Combined magnetic + acoustic, full
        s_a = 1.d0; s_s = 1.d0; s_full = .TRUE.
    END SELECT
    xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
    CALL xmhd_set_ops(u_eval)
    CALL oft_xmhd_ops%J%apply(w_full,tmp2)
    CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
    ref_norm = SQRT(dj_si%dot(dj_si))
    CALL nonvel_norm(dj_si,nonv_leak)
    IF((ref_norm<1.d-10).OR.(nonv_leak>1.d-14))ok_all=.FALSE.
    DO ih=1,3
      h_val = h_vals(ih)
      CALL up%add(0.d0,1.d0,u_eval,h_val,w_full)
      CALL um%add(0.d0,1.d0,u_eval,-h_val,w_full)
      ! SI-enabled residual at u_eval +/- h*w
      xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
      CALL oft_xmhd_ops%A%apply(up,fp)
      CALL oft_xmhd_ops%A%apply(um,fm)
      ! SI-disabled residual at u_eval +/- h*w
      xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
      CALL oft_xmhd_ops%A%apply(up,f0p)
      CALL oft_xmhd_ops%A%apply(um,f0m)
      ! Isolated centered FD: ((F_SI(u+hw)-F_0(u+hw)) - (F_SI(u-hw)-F_0(u-hw))) / (2*h)
      CALL fp%add(1.d0,-1.d0,f0p)
      CALL fm%add(1.d0,-1.d0,f0m)
      CALL df_si%add(0.d0,1.d0/(2.d0*h_val),fp,-1.d0/(2.d0*h_val),fm)
      CALL diff_vec_err(df_si,dj_si,rel_err,cos_sim)
      CALL nonvel_norm(df_si,nonv_leak)
      WRITE(*,'(A,I1,A,ES8.1,A,ES11.3,A,F14.11,A,ES10.2)') &
        'FD_JAC_CHECK case=',icase,' h=',h_val,' rel_err=',rel_err,' cos=',cos_sim,' nonv=',nonv_leak
      IF((rel_err>1.d-9).OR.(cos_sim<1.d0-1.d-9).OR.(nonv_leak>1.d-11*ref_norm))ok_all=.FALSE.
    END DO
  END DO
  NULLIFY(xmhd_si_ref)

ELSE IF(TRIM(test_mode)=='p1')THEN
  !----------------------------------------------------------------------------
  ! P1 Acceptance Checks on triply periodic ABC force-free equilibrium:
  !   B0 = amp*(sin(2*pi*z)+cos(2*pi*y), sin(2*pi*x)+cos(2*pi*z), sin(2*pi*y)+cos(2*pi*x))
  !   div(B0) = 0, curl(B0) = (2*pi)*B0 (curved, force-free), uniform n0, T0 (grad(p0) = 0).
  !   A. Field-aligned flow nullspace: ||K(alpha*B0)|| / ||K(v_perp)|| << 1 through
  !      full xmhd Jacobian (xmhd_set_ops) and residual (oft_xmhd_ops%A%apply).
  !   B. Force-free equilibrium symmetry of K_full: <ua, K_full ub> ~ <ub, K_full ua>
  !      on two independent smooth periodic velocities ua, ub (with large J0 signal).
  !----------------------------------------------------------------------------
  CALL project_smooth_hcurl('abc',b0_amp,b_vec)
  CALL project_b_to_vlag(b_vec,v0_amp/b0_amp,v_vec) ! Discrete parallel flow alpha * B0
  CALL project_smooth_lag('const',n0_amp,n_vec)
  CALL project_smooth_lag('const',t0_amp,t_vec)
  init_fields%B => b_vec
  init_fields%V => v_vec
  init_fields%Ne => n_vec
  init_fields%Ti => t_vec
  CALL xmhd_run(init_fields)
  ! Save scaled reference state u_ref
  CALL oft_xmhd_create(u_ref)
  CALL init_fields%V%scale(1.d0/vel_scale)
  CALL init_fields%Ne%scale(1.d0/den_scale)
  CALL init_fields%Ti%scale(1.d0/temp_scale)
  CALL oft_xmhd_push(init_fields,u_ref)
  CALL init_fields%V%scale(vel_scale)
  CALL init_fields%Ne%scale(den_scale)
  CALL init_fields%Ti%scale(temp_scale)
  ! Build velocity-only test vectors: v_par = alpha*B0, ua, ub (all scaled by vel_scale)
  CALL oft_xmhd_create(u_eval) ! holds v_par velocity-only
  CALL u_eval%set(0.d0)
  CALL v_vec%scale(1.d0/vel_scale)
  CALL push_vel_only(v_vec,u_eval)
  CALL v_vec%scale(vel_scale)
  CALL project_smooth_vlag('ua',v0_amp,w_vec)
  CALL oft_xmhd_create(w_full)
  CALL w_full%set(0.d0)
  CALL w_vec%scale(1.d0/vel_scale)
  CALL push_vel_only(w_vec,w_full)
  CALL w_vec%scale(vel_scale)
  CALL project_smooth_vlag('ub',v0_amp,ub_vec)
  CALL oft_xmhd_create(ub_full)
  CALL ub_full%set(0.d0)
  CALL ub_vec%scale(1.d0/vel_scale)
  CALL push_vel_only(ub_vec,ub_full)
  CALL ub_vec%scale(vel_scale)
  CALL oft_xmhd_create(up); CALL oft_xmhd_create(fp); CALL oft_xmhd_create(f0p)
  CALL oft_xmhd_create(df_si); CALL oft_xmhd_create(dj_si)
  CALL oft_xmhd_create(tmp1); CALL oft_xmhd_create(tmp2)
  ! Freeze reference state and timestep
  xmhd_si_ref => u_ref
  jac_dt = dt_test
  oft_xmhd_ops%A%dt = dt_test
  ! Baseline SI=0 Jacobian
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(u_eval,tmp1) ! J0 * v_par
  CALL oft_xmhd_ops%J%apply(w_full,f0p)  ! J0 * ua
  ! Principal magnetic SI Jacobian (xmhd_si=1, xmhd_si_full=F)
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_update_si_b_vlag(u_ref)
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(u_eval,tmp2) ! J_prin * v_par
  CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1) ! K_prin * v_par
  sig_norm = SQRT(dj_si%dot(dj_si))
  CALL oft_xmhd_ops%J%apply(w_full,fp) ! J_prin * ua
  CALL df_si%add(0.d0,1.d0,fp,-1.d0,f0p) ! K_prin * ua
  ref_norm = SQRT(df_si%dot(df_si))
  par_jac_ratio = (sig_norm/SQRT(u_eval%dot(u_eval)))/(ref_norm/SQRT(w_full%dot(w_full)))
  ! Same nullspace check through nonlinear residual A%apply
  CALL up%add(0.d0,1.d0,u_ref)
  CALL copy_vel_block(u_eval,up)
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL oft_xmhd_ops%A%apply(up,tmp2)
  xmhd_si = 0.d0
  CALL oft_xmhd_ops%A%apply(up,tmp1)
  CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1) ! F_SI(v_par) - F_0(v_par)
  sig_norm = SQRT(dj_si%dot(dj_si))
  CALL up%add(0.d0,1.d0,u_ref)
  CALL copy_vel_block(w_full,up)
  xmhd_si = 1.d0
  CALL oft_xmhd_ops%A%apply(up,tmp2)
  xmhd_si = 0.d0
  CALL oft_xmhd_ops%A%apply(up,tmp1)
  CALL df_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1) ! F_SI(ua) - F_0(ua)
  ref_norm = SQRT(df_si%dot(df_si))
  par_res_ratio = (sig_norm/SQRT(u_eval%dot(u_eval)))/(ref_norm/SQRT(w_full%dot(w_full)))
  ! Full magnetic SI Jacobian (xmhd_si=1, xmhd_si_full=T): verify self-adjointness on force-free ABC
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(w_full,f0p)  ! J0 * ua
  CALL oft_xmhd_ops%J%apply(ub_full,tmp1) ! J0 * ub
  ! Capture principal <ua, K_prin ub> to measure the J0 contribution
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(ub_full,tmp2)
  CALL df_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1) ! K_prin * ub
  sig_norm = w_full%dot(df_si) ! <ua, K_prin ub>
  ! Full operator K_full * ua and K_full * ub
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .TRUE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(w_full,fp)
  CALL dj_si%add(0.d0,1.d0,fp,-1.d0,f0p)   ! K_full * ua
  CALL oft_xmhd_ops%J%apply(ub_full,tmp2)
  CALL df_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1) ! K_full * ub
  sym_ab = w_full%dot(df_si)  ! <ua, K_full ub>
  sym_ba = ub_full%dot(dj_si) ! <ub, K_full ua>
  sym_rel = ABS(sym_ab - sym_ba)/(MAX(ABS(sym_ab),ABS(sym_ba)) + 1.d-30)
  j0_ratio = ABS(sym_ab - sig_norm)/(ABS(sym_ab) + 1.d-30)
  WRITE(*,'(A,ES11.3,A,ES11.3)')'P1_NULLSPACE jac_ratio=',par_jac_ratio,' res_ratio=',par_res_ratio
  WRITE(*,'(A,ES11.3,A,ES11.3,A,ES11.3,A,ES11.3)') &
    'P1_FORCE_FREE_SYM ab=',sym_ab,' ba=',sym_ba,' sym_rel=',sym_rel,' j0_frac=',j0_ratio
  IF((par_jac_ratio>6.d-2).OR.(par_res_ratio>6.d-2))ok_all=.FALSE.
  IF((sym_rel>1.d-2).OR.(j0_ratio<1.d-1))ok_all=.FALSE.
  NULLIFY(xmhd_si_ref)

ELSE IF(TRIM(test_mode)=='bdf2')THEN
  !----------------------------------------------------------------------------
  ! Check 3: Linear BDF2 history-state regression test
  ! Run xmhd_lin_run (BDF2 + backward Euler startup, nsteps=3, rst_freq=1),
  ! then verify for both Step 2 (first BDF2 after BE) and Step 3 (subsequent BDF2):
  !   1. K*(V^n - V^{n-1}) is measurably nonzero
  !   2. Holding V^n fixed and varying V^{n-1} by dV changes (RHS_SI - RHS_0) by -K*dV/3
  !   3. The actual xmhd_lin_run step solution satisfies J_SI * u^{n+1} = (M + K) * H^n
  !----------------------------------------------------------------------------
  CALL project_smooth_hcurl('b0',b0_amp,b_vec)
  CALL project_smooth_vlag('v0',v0_amp,v_vec)
  CALL project_smooth_lag('n0',n0_amp,n_vec)
  CALL project_smooth_lag('t0',t0_amp,t_vec)
  CALL project_smooth_hcurl('db',1.d-3*b0_amp,db_vec)
  CALL project_smooth_vlag('dv',1.d-3*v0_amp,dv_vec)
  CALL project_smooth_lag('dn',1.d-3*n0_amp,dn_vec)
  CALL project_smooth_lag('dt',1.d-3*t0_amp,dt_vec)
  init_fields%B => b_vec
  init_fields%V => v_vec
  init_fields%Ne => n_vec
  init_fields%Ti => t_vec
  pert_fields%B => db_vec
  pert_fields%V => dv_vec
  pert_fields%Ne => dn_vec
  pert_fields%Ti => dt_vec
  CALL xmhd_lin_run(init_fields,pert_fields)
  ! Load saved equilibrium u_eq and time levels du0..du3 from restart files
  CALL oft_xmhd_create(u_eq)
  CALL oft_xmhd_create(du0); CALL oft_xmhd_create(du1)
  CALL oft_xmhd_create(du2); CALL oft_xmhd_create(du3)
  CALL ML_xmhd_rep%current_level%vec_load(u_eq,'xMHD_00000.rst','U0')
  CALL ML_xmhd_rep%current_level%vec_load(du0,'xMHD_00000.rst','U')
  CALL ML_xmhd_rep%current_level%vec_load(du1,'xMHD_00001.rst','U')
  CALL ML_xmhd_rep%current_level%vec_load(du2,'xMHD_00002.rst','U')
  CALL ML_xmhd_rep%current_level%vec_load(du3,'xMHD_00003.rst','U')
  ! Build smooth velocity-only variation dv_full for V^{n-1}
  CALL project_smooth_vlag('dv',1.d-3*v0_amp,w_vec)
  CALL oft_xmhd_create(dv_full)
  CALL dv_full%set(0.d0)
  CALL w_vec%scale(1.d0/vel_scale)
  CALL push_vel_only(w_vec,dv_full)
  CALL oft_xmhd_create(k_dv); CALL oft_xmhd_create(rhs_si); CALL oft_xmhd_create(rhs_0)
  CALL oft_xmhd_create(dva); CALL oft_xmhd_create(dvb); CALL oft_xmhd_create(diff_v)
  CALL oft_xmhd_create(tmp1); CALL oft_xmhd_create(tmp2)
  CALL oft_xmhd_create(up); CALL oft_xmhd_create(um)
  ! Save configured SI settings and assemble K * dv_full = (J_SI - J_0) * dv_full at jac_dt = 2/3*dt
  s_a = xmhd_si; s_s = xmhd_si_sound; s_full = xmhd_si_full
  xmhd_linear = .TRUE.
  xmhd_si_ref => NULL()
  jac_dt = dt_test*2.d0/3.d0
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_eq)
  CALL oft_xmhd_ops%J%apply(dv_full,tmp1)
  xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
  CALL xmhd_set_ops(u_eq)
  CALL oft_xmhd_ops%J%apply(dv_full,tmp2)
  CALL k_dv%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
  xmhd_mop%u0 => u_eq
  DO istep=2,3
    IF(istep==2)THEN
      CALL up%add(0.d0,1.d0,du1)
      CALL um%add(0.d0,1.d0,du0)
      CALL tmp2%add(0.d0,1.d0,du2)
    ELSE
      CALL up%add(0.d0,1.d0,du2)
      CALL um%add(0.d0,1.d0,du1)
      CALL tmp2%add(0.d0,1.d0,du3)
    END IF
    ! Check K*(V^n - V^{n-1}) is measurably nonzero
    CALL diff_v%add(0.d0,1.d0,up,-1.d0,um)
    xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
    CALL xmhd_mop%apply(diff_v,rhs_si)
    xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
    CALL xmhd_mop%apply(diff_v,rhs_0)
    CALL dvb%add(0.d0,1.d0,rhs_si,-1.d0,rhs_0) ! K*(V^n - V^{n-1})
    CALL xmhd_mop%apply(up,tmp1) ! M*u^n
    ratio_k = vel_norm(dvb)/(vel_norm(tmp1) + 1.d-30)
    ! History A: H_a = (4*u^n - u^{n-1})/3
    CALL diff_v%add(0.d0,4.d0/3.d0,up,-1.d0/3.d0,um)
    xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
    CALL xmhd_mop%apply(diff_v,rhs_si)
    xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
    CALL xmhd_mop%apply(diff_v,rhs_0)
    CALL dva%add(0.d0,1.d0,rhs_si,-1.d0,rhs_0) ! K*H_a
    ! Verify actual xmhd_lin_run solution satisfies J_SI * u^{n+1} = rhs_si on velocity block
    xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
    CALL oft_xmhd_ops%J%apply(tmp2,tmp1)
    CALL vel_rel_err(tmp1,rhs_si,sig_norm)
    ! History B: hold V^n fixed, vary V^{n-1} -> V^{n-1} + dv_full
    CALL diff_v%add(0.d0,4.d0/3.d0,up,-1.d0/3.d0,um)
    CALL diff_v%add(1.d0,-1.d0/3.d0,dv_full)
    xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
    CALL xmhd_mop%apply(diff_v,rhs_si)
    xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
    CALL xmhd_mop%apply(diff_v,rhs_0)
    CALL dvb%add(0.d0,1.d0,rhs_si,-1.d0,rhs_0) ! K*H_b
    ! Difference dvb - dva must equal -(1/3) * K * dv_full
    CALL diff_v%add(0.d0,1.d0,dvb,-1.d0,dva)
    CALL tmp1%add(0.d0,-1.d0/3.d0,k_dv)
    CALL diff_vec_err(diff_v,tmp1,rel_err,cos_sim)
    WRITE(*,'(A,I1,A,ES11.3,A,ES11.3,A,F14.11,A,ES11.3)') &
      'BDF2_HIST step=',istep,' K_dV_ratio=',ratio_k,' rhs_err=',rel_err,' cos=',cos_sim,' sol_verr=',sig_norm
    IF((ratio_k<1.d-3).OR.(rel_err>1.d-11).OR.(cos_sim<1.d0-1.d-11).OR.(sig_norm>1.d-8))ok_all=.FALSE.
  END DO
ELSE
  CALL oft_abort('Unknown test_mode','test_MUG_si_ops',__FILE__)
END IF

IF(ok_all)THEN
  WRITE(*,'(A)')'SI_OPS_PASS'
ELSE
  CALL oft_abort('Semi-implicit operator verification failed','test_MUG_si_ops',__FILE__)
END IF
CALL oft_finalize

CONTAINS

SUBROUTINE project_smooth_hcurl(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
TYPE(si_smooth_field) :: fld
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL project_hcurl_field(xmhd_ML_hcurl_grad,fld,out_vec)
END SUBROUTINE project_smooth_hcurl

SUBROUTINE project_smooth_vlag(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
TYPE(si_smooth_field) :: fld
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL project_vlag_field(xmhd_ML_lagrange,xmhd_ML_vlagrange,fld,out_vec)
END SUBROUTINE project_smooth_vlag

SUBROUTINE project_smooth_lag(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
TYPE(si_smooth_field) :: fld
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL project_lag_field(xmhd_ML_lagrange,fld,out_vec)
END SUBROUTINE project_smooth_lag

SUBROUTINE project_b_to_vlag(bvec,alpha,out_vec)
CLASS(oft_vector), TARGET, INTENT(inout) :: bvec
REAL(r8), INTENT(in) :: alpha
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
TYPE(oft_hcurl_grad_rinterp) :: b_int
b_int%u => bvec
CALL b_int%setup(xmhd_ML_hcurl_grad%current_level)
CALL project_vlag_field(xmhd_ML_lagrange,xmhd_ML_vlagrange,b_int,out_vec)
CALL out_vec%scale(alpha)
CALL b_int%delete()
END SUBROUTINE project_b_to_vlag

SUBROUTINE zero_bc_vlag(vvec)
CLASS(oft_vector), INTENT(inout) :: vvec
INTEGER(i4) :: j,ii
REAL(r8), POINTER :: lvals(:) => NULL()
DO j=1,3
  CALL vvec%get_local(lvals,j)
  DO ii=1,lag_fe%ne
    IF(oft_xmhd_ops%v_bc_type(ii)/=0)lvals(ii)=0.d0
  END DO
  CALL vvec%restore_local(lvals,j)
END DO
DEALLOCATE(lvals)
END SUBROUTINE zero_bc_vlag

SUBROUTINE push_vel_only(vvec,uvec)
CLASS(oft_vector), INTENT(inout) :: vvec,uvec
INTEGER(i4) :: j
REAL(r8), POINTER :: svals(:) => NULL()
DO j=1,3
  CALL vvec%get_slice(svals,j)
  CALL uvec%restore_slice(svals,2+j)
END DO
DEALLOCATE(svals)
END SUBROUTINE push_vel_only

SUBROUTINE copy_vel_block(src,dst)
CLASS(oft_vector), INTENT(inout) :: src,dst
INTEGER(i4) :: j
REAL(r8), POINTER :: svals(:) => NULL()
DO j=3,5
  CALL src%get_slice(svals,j)
  CALL dst%restore_slice(svals,j)
END DO
DEALLOCATE(svals)
END SUBROUTINE copy_vel_block

SUBROUTINE extract_vel_array(uvec,arr)
CLASS(oft_vector), INTENT(inout) :: uvec
REAL(r8), INTENT(out) :: arr(lag_fe%ne,3)
INTEGER(i4) :: j
REAL(r8), POINTER :: lvals(:) => NULL()
DO j=1,3
  CALL uvec%get_local(lvals,2+j)
  arr(:,j) = lvals
END DO
DEALLOCATE(lvals)
END SUBROUTINE extract_vel_array

SUBROUTINE compare_vel_arrays(a,b,norm_a,norm_b,rel_e,csim,bc_max)
REAL(r8), INTENT(in) :: a(lag_fe%ne,3),b(lag_fe%ne,3)
REAL(r8), INTENT(out) :: norm_a,norm_b,rel_e,csim,bc_max
INTEGER(i4) :: ii,j
REAL(r8) :: da2,db2,dd2,ab
da2 = 0.d0; db2 = 0.d0; dd2 = 0.d0; ab = 0.d0; bc_max = 0.d0
DO ii=1,lag_fe%ne
  IF(oft_xmhd_ops%v_bc_type(ii)/=0)THEN
    DO j=1,3
      bc_max = MAX(bc_max,ABS(a(ii,j)))
    END DO
    CYCLE
  END IF
  DO j=1,3
    da2 = da2 + a(ii,j)**2
    db2 = db2 + b(ii,j)**2
    dd2 = dd2 + (a(ii,j) - b(ii,j))**2
    ab = ab + a(ii,j)*b(ii,j)
  END DO
END DO
norm_a = SQRT(da2)
norm_b = SQRT(db2)
rel_e = SQRT(dd2)/(norm_b + 1.d-30)
csim = ab/(norm_a*norm_b + 1.d-30)
END SUBROUTINE compare_vel_arrays

SUBROUTINE nonvel_norm(uvec,nrm)
CLASS(oft_vector), INTENT(inout) :: uvec
REAL(r8), INTENT(out) :: nrm
INTEGER(i4) :: j
REAL(r8), POINTER :: svals(:) => NULL()
nrm = 0.d0
DO j=1,ML_xmhd_rep%current_level%nfields
  IF((j>=3).AND.(j<=5))CYCLE
  CALL uvec%get_slice(svals,j)
  nrm = nrm + SUM(svals**2)
  DEALLOCATE(svals)
END DO
nrm = SQRT(nrm)
END SUBROUTINE nonvel_norm

SUBROUTINE diff_vec_err(a,b,rel_e,csim)
CLASS(oft_vector), INTENT(inout) :: a,b
REAL(r8), INTENT(out) :: rel_e,csim
CLASS(oft_vector), POINTER :: d
REAL(r8) :: na,nb,nd,ab
CALL a%new(d)
CALL d%add(0.d0,1.d0,a,-1.d0,b)
na = SQRT(a%dot(a))
nb = SQRT(b%dot(b))
nd = SQRT(d%dot(d))
ab = a%dot(b)
rel_e = nd/(nb + 1.d-30)
csim = ab/(na*nb + 1.d-30)
CALL d%delete; DEALLOCATE(d)
END SUBROUTINE diff_vec_err

FUNCTION vel_norm(uvec) RESULT(nrm)
CLASS(oft_vector), INTENT(inout) :: uvec
REAL(r8) :: nrm
INTEGER(i4) :: j
REAL(r8), POINTER :: svals(:) => NULL()
nrm = 0.d0
DO j=3,5
  CALL uvec%get_slice(svals,j)
  nrm = nrm + SUM(svals**2)
  DEALLOCATE(svals)
END DO
nrm = SQRT(nrm)
END FUNCTION vel_norm

SUBROUTINE vel_rel_err(a,b,rel_e)
CLASS(oft_vector), INTENT(inout) :: a,b
REAL(r8), INTENT(out) :: rel_e
INTEGER(i4) :: j
REAL(r8) :: dd,nb
REAL(r8), POINTER :: sa(:) => NULL(), sb(:) => NULL()
dd = 0.d0; nb = 0.d0
DO j=3,5
  CALL a%get_slice(sa,j)
  CALL b%get_slice(sb,j)
  dd = dd + SUM((sa - sb)**2)
  nb = nb + SUM(sb**2)
  DEALLOCATE(sa,sb)
END DO
rel_e = SQRT(dd)/(SQRT(nb) + 1.d-30)
END SUBROUTINE vel_rel_err

! Independent quadrature of the full-only J0 x Q(w) (with complete Q(w) including
! -(w.grad)B0 from L2-projected B0) and w . grad(p0) weak forms
SUBROUTINE compute_indep_full_quad(b0v,n0v,t0v,wv,dt_in,rmag,rsnd,db0_frac)
CLASS(oft_vector), TARGET, INTENT(inout) :: b0v,n0v,t0v,wv
REAL(r8), INTENT(in) :: dt_in
REAL(r8), INTENT(out) :: rmag(lag_fe%ne,3),rsnd(lag_fe%ne,3),db0_frac
TYPE(oft_hcurl_grad_rinterp) :: b_int
TYPE(oft_hcurl_grad_cinterp) :: j_int
TYPE(oft_lag_rinterp) :: n_int,t_int
TYPE(oft_lag_ginterp) :: dn_int,dt_int
TYPE(oft_lag_vrinterp) :: w_int
TYPE(oft_lag_vdinterp) :: dw_int,db0_int
CLASS(oft_vector), POINTER :: b0_vlag => NULL()
TYPE(oft_quad_type), POINTER :: quad
INTEGER(i4) :: ic,m,jr
INTEGER(i4), ALLOCATABLE :: j_lag(:)
REAL(r8), ALLOCATABLE :: rop(:),gop(:,:),rmag_trunc(:,:)
REAL(r8) :: goptmp(3,4),vol,det,b0q(3),j0q(3),n0q(1),t0q(1),dnq(3),dtq(3),wq(3)
REAL(r8) :: dw_flat(9),dwq(3,3),db0_flat(9),db0q(3,3)
REAL(r8) :: divw,qw(3),qw_trunc(3),jqw(3),jqw_trunc(3),dp0(3),ca,cs,w_dp0,m_ion_loc,te_fac
quad => hcurl_fe%quad
b_int%u => b0v; CALL b_int%setup(xmhd_ML_hcurl_grad%current_level)
j_int%u => b0v; CALL j_int%setup(xmhd_ML_hcurl_grad%current_level)
! L2-project B0 onto vector Lagrange to evaluate dB0(dir, comp) independently
CALL project_vlag_field(xmhd_ML_lagrange,xmhd_ML_vlagrange,b_int,b0_vlag)
db0_int%u => b0_vlag; CALL db0_int%setup(xmhd_ML_lagrange%current_level)
n_int%u => n0v; CALL n_int%setup(xmhd_ML_lagrange%current_level)
t_int%u => t0v; CALL t_int%setup(xmhd_ML_lagrange%current_level)
dn_int%u => n0v; CALL dn_int%setup(xmhd_ML_lagrange%current_level)
dt_int%u => t0v; CALL dt_int%setup(xmhd_ML_lagrange%current_level)
w_int%u => wv; CALL w_int%setup(xmhd_ML_lagrange%current_level)
dw_int%u => wv; CALL dw_int%setup(xmhd_ML_lagrange%current_level)
ALLOCATE(j_lag(lag_fe%nce),rop(lag_fe%nce),gop(3,lag_fe%nce),rmag_trunc(lag_fe%ne,3))
rmag = 0.d0; rmag_trunc = 0.d0; rsnd = 0.d0
m_ion_loc = 2.d0*proton_mass ! Matches mu_ion=2 in oft.in
te_fac = 1.d0 ! Single-temperature default te_factor=1 -> Ti + Te = 2*Ti
DO ic=1,mesh%nc
  CALL lag_fe%ncdofs(ic,j_lag)
  DO m=1,quad%np
    IF(cell_is_curved(mesh,ic).OR.(m==1))CALL mesh%jacobian(ic,quad%pts(:,m),goptmp,vol)
    det = vol*quad%wts(m)
    CALL oft_lag_eval_all(lag_fe,ic,quad%pts(:,m),rop)
    CALL oft_lag_geval_all(lag_fe,ic,quad%pts(:,m),gop,goptmp)
    CALL b_int%interp(ic,quad%pts(:,m),goptmp,b0q)
    CALL j_int%interp(ic,quad%pts(:,m),goptmp,j0q)
    CALL db0_int%interp(ic,quad%pts(:,m),goptmp,db0_flat)
    CALL n_int%interp(ic,quad%pts(:,m),goptmp,n0q)
    CALL t_int%interp(ic,quad%pts(:,m),goptmp,t0q)
    CALL dn_int%interp(ic,quad%pts(:,m),goptmp,dnq)
    CALL dt_int%interp(ic,quad%pts(:,m),goptmp,dtq)
    CALL w_int%interp(ic,quad%pts(:,m),goptmp,wq)
    CALL dw_int%interp(ic,quad%pts(:,m),goptmp,dw_flat)
    dwq = RESHAPE(dw_flat,(/3,3/))
    db0q = RESHAPE(db0_flat,(/3,3/))
    divw = dwq(1,1) + dwq(2,2) + dwq(3,3)
    qw_trunc = MATMUL(b0q,dwq) - b0q*divw
    qw = qw_trunc - MATMUL(wq,db0q)
    jqw = cross_product(j0q,qw)
    jqw_trunc = cross_product(j0q,qw_trunc)
    dp0 = elec_charge*((1.d0 + te_fac)*t0q(1)*dnq + n0q(1)*(1.d0 + te_fac)*dtq)
    w_dp0 = DOT_PRODUCT(wq,dp0)
    ca = (dt_in**2)*det/(n0q(1)*m_ion_loc*mu0)
    cs = (dt_in**2)*det/(n0q(1)*m_ion_loc)
    DO jr=1,lag_fe%nce
      rmag(j_lag(jr),:) = rmag(j_lag(jr),:) - rop(jr)*ca*jqw/vel_scale
      rmag_trunc(j_lag(jr),:) = rmag_trunc(j_lag(jr),:) - rop(jr)*ca*jqw_trunc/vel_scale
      rsnd(j_lag(jr),:) = rsnd(j_lag(jr),:) + gop(:,jr)*cs*w_dp0/vel_scale
    END DO
  END DO
END DO
! Zero Dirichlet boundary velocity rows and stitch periodic seams via oft_vector accumulation
CALL stitch_vel_array(rmag)
CALL stitch_vel_array(rmag_trunc)
CALL stitch_vel_array(rsnd)
db0_frac = SQRT(SUM((rmag - rmag_trunc)**2))/(SQRT(SUM(rmag**2)) + 1.d-30)
DEALLOCATE(j_lag,rop,gop,rmag_trunc)
CALL b_int%delete; CALL j_int%delete; CALL db0_int%delete
CALL b0_vlag%delete; DEALLOCATE(b0_vlag)
CALL n_int%delete; CALL t_int%delete
CALL dn_int%delete; CALL dt_int%delete
CALL w_int%delete; CALL dw_int%delete
END SUBROUTINE compute_indep_full_quad

SUBROUTINE stitch_vel_array(arr)
REAL(r8), INTENT(inout) :: arr(lag_fe%ne,3)
CLASS(oft_vector), POINTER :: tmpv
REAL(r8), POINTER, CONTIGUOUS :: acc(:) => NULL()
REAL(r8), POINTER :: lvals(:) => NULL()
INTEGER(i4) :: ii,j
DO ii=1,lag_fe%ne
  IF(oft_xmhd_ops%v_bc_type(ii)/=0)arr(ii,:)=0.d0
END DO
CALL xmhd_ML_vlagrange%vec_create(tmpv)
CALL tmpv%set(0.d0)
DO j=1,3
  CALL tmpv%borrow_local(acc,OFT_ACCESS_ACCUMULATE,j)
  acc = arr(:,j)
  CALL tmpv%release_local(acc,OFT_ACCESS_ACCUMULATE,(j==3),j)
END DO
DO j=1,3
  CALL tmpv%get_local(lvals,j)
  arr(:,j) = lvals
END DO
DEALLOCATE(lvals)
CALL tmpv%delete; DEALLOCATE(tmpv)
END SUBROUTINE stitch_vel_array

SUBROUTINE run_kernel_check(mg_in)
TYPE(multigrid_mesh), INTENT(inout) :: mg_in
TYPE(oft_ml_fem_type), TARGET :: ML_lagrange
CLASS(oft_scalar_fem), POINTER :: lag_rep
TYPE(oft_local_mat) :: mtmp_prin(3,3),mtmp_full(3,3)
INTEGER(i4) :: ic,m,jr,jc,vi,vj,nce,out_unit
INTEGER(i4), ALLOCATABLE :: j_lag(:)
REAL(r8) :: det,vol,goptmp(3,4),pt(3),floc(4),ca,cs,gp0,dp0(3)
REAL(r8) :: B0(3),dB0(3,3),J0(3),V_loc(3),dV_loc(3,3),fvec(3),fmat(3,3)
REAL(r8) :: err_par_mat,err_par_flux,err_sym,err_flux_prin,err_flux_full
REAL(r8) :: norm_k,norm_vpar,norm_kv,quad_form,min_quad
REAL(r8), ALLOCATABLE :: rop(:),gop(:,:),gopt(:,:)
REAL(r8), ALLOCATABLE :: vpar_cell(:,:),vgen_cell(:,:)
REAL(r8), ALLOCATABLE :: kv_par(:,:),rf_par(:,:),kv_gen(:,:),rf_gen(:,:)
REAL(r8), PARAMETER :: alpha_par = 2.5d0
CALL oft_lag_setup(mg_in,2,ML_lagrange,minlev=1)
IF(.NOT.oft_3D_lagrange_cast(lag_rep,ML_lagrange%current_level)) &
  CALL oft_abort("Invalid Lagrange FE object","test_MUG_si_ops",__FILE__)
! Check 1: Negative temperature must clamp gp0 >= 0
CALL xmhd_si_coeffs(1.d19,-5.d0,-2.d0,(/0.d0,0.d0,0.d0/),(/0.d0,0.d0,0.d0/),(/0.d0,0.d0,0.d0/), &
  .TRUE.,.TRUE.,.TRUE.,.TRUE.,2.d0*proton_mass,5.d0/3.d0,elec_charge,1.d-5,1.d0,1.d0,1.d0, &
  ca,cs,gp0,dp0)
IF(gp0/=0.d0)CALL oft_abort("Negative temperature did not clamp gp0 to zero","test_MUG_si_ops",__FILE__)
IF((ca<=0.d0).OR.(cs<=0.d0))CALL oft_abort("Expected positive ca and cs","test_MUG_si_ops",__FILE__)
! Check 2: Curved divergence-free quadratic B0 on every cell
! B0(x,y,z) = (y^2 + 0.3, -x^2 + 0.5, x*y + 0.2), div(B0) = 0 identically
nce=lag_rep%nce
ALLOCATE(j_lag(nce),rop(nce),gop(3,nce),gopt(nce,3))
ALLOCATE(vpar_cell(nce,3),vgen_cell(nce,3))
ALLOCATE(kv_par(nce,3),rf_par(nce,3),kv_gen(nce,3),rf_gen(nce,3))
DO vj=1,3
  DO vi=1,3
    ALLOCATE(mtmp_prin(vi,vj)%m(nce,nce))
    ALLOCATE(mtmp_full(vi,vj)%m(nce,nce))
  END DO
END DO
err_par_mat=0.d0
err_par_flux=0.d0
err_sym=0.d0
err_flux_prin=0.d0
err_flux_full=0.d0
min_quad=HUGE(1.d0)
DO ic=1,lag_rep%mesh%nc
  CALL lag_rep%ncdofs(ic,j_lag)
  DO jc=1,nce
    CALL oft_lag_npos(lag_rep,ic,jc,floc)
    pt=lag_rep%mesh%log2phys(ic,floc)
    vpar_cell(jc,1)=alpha_par*(pt(2)**2 + 0.3d0)
    vpar_cell(jc,2)=alpha_par*(-pt(1)**2 + 0.5d0)
    vpar_cell(jc,3)=alpha_par*(pt(1)*pt(2) + 0.2d0)
    vgen_cell(jc,1)=pt(1) + 2.d0*pt(2)**2 + 0.1d0
    vgen_cell(jc,2)=-pt(2) + pt(3) - 0.2d0
    vgen_cell(jc,3)=0.5d0*pt(1)*pt(3) - pt(2)**2 + 0.4d0
  END DO
  DO vj=1,3
    DO vi=1,3
      mtmp_prin(vi,vj)%m=0.d0
      mtmp_full(vi,vj)%m=0.d0
    END DO
  END DO
  rf_par=0.d0
  rf_gen=0.d0
  DO m=1,lag_rep%quad%np
    CALL lag_rep%mesh%jacobian(ic,lag_rep%quad%pts(:,m),goptmp,vol)
    det=vol*lag_rep%quad%wts(m)
    pt=lag_rep%mesh%log2phys(ic,lag_rep%quad%pts(:,m))
    CALL oft_lag_eval_all(lag_rep,ic,lag_rep%quad%pts(:,m),rop)
    CALL oft_lag_geval_all(lag_rep,ic,lag_rep%quad%pts(:,m),gop,goptmp)
    gopt=TRANSPOSE(gop)
    B0=(/pt(2)**2 + 0.3d0, -pt(1)**2 + 0.5d0, pt(1)*pt(2) + 0.2d0/)
    dB0=0.d0
    dB0(2,1)=2.d0*pt(2)
    dB0(1,2)=-2.d0*pt(1)
    dB0(1,3)=pt(2)
    dB0(2,3)=pt(1)
    J0=(/dB0(2,3)-dB0(3,2), dB0(3,1)-dB0(1,3), dB0(1,2)-dB0(2,1)/)
    CALL xmhd_si_coeffs(1.d19,100.d0,100.d0,(/1.d18,-2.d18,0.5d18/), &
      (/10.d0,-5.d0,2.d0/),(/8.d0,-3.d0,4.d0/), &
      .TRUE.,.TRUE.,.TRUE.,.TRUE.,2.d0*proton_mass,5.d0/3.d0,elec_charge, &
      1.d-5,det,1.d0,1.d0,ca,cs,gp0,dp0)
    CALL xmhd_si_local(nce,rop,gop,gopt,B0,dB0,J0,ca,cs,gp0,dp0,.FALSE.,mtmp_prin)
    CALL xmhd_si_local(nce,rop,gop,gopt,B0,dB0,J0,ca,cs,gp0,dp0,.TRUE.,mtmp_full)
    DO vj=1,3
      V_loc(vj)=DOT_PRODUCT(rop,vpar_cell(:,vj))
      dV_loc(:,vj)=MATMUL(gop,vpar_cell(:,vj))
    END DO
    CALL xmhd_si_flux(V_loc,dV_loc,B0,dB0,J0,ca,cs,gp0,dp0,.FALSE.,fvec,fmat)
    DO vj=1,3
      DO jr=1,nce
        rf_par(jr,vj)=rf_par(jr,vj)+rop(jr)*fvec(vj)+DOT_PRODUCT(gopt(jr,:),fmat(:,vj))
      END DO
    END DO
    DO vj=1,3
      V_loc(vj)=DOT_PRODUCT(rop,vgen_cell(:,vj))
      dV_loc(:,vj)=MATMUL(gop,vgen_cell(:,vj))
    END DO
    CALL xmhd_si_flux(V_loc,dV_loc,B0,dB0,J0,ca,cs,gp0,dp0,.FALSE.,fvec,fmat)
    DO vj=1,3
      DO jr=1,nce
        rf_gen(jr,vj)=rf_gen(jr,vj)+rop(jr)*fvec(vj)+DOT_PRODUCT(gopt(jr,:),fmat(:,vj))
      END DO
    END DO
  END DO
  norm_k=0.d0
  DO vj=1,3
    DO vi=1,3
      norm_k=MAX(norm_k,MAXVAL(ABS(mtmp_prin(vi,vj)%m)))
      err_sym=MAX(err_sym,MAXVAL(ABS(mtmp_prin(vi,vj)%m-TRANSPOSE(mtmp_prin(vj,vi)%m))))
    END DO
  END DO
  norm_vpar=MAXVAL(ABS(vpar_cell))
  kv_par=0.d0
  kv_gen=0.d0
  DO vi=1,3
    DO vj=1,3
      kv_par(:,vi)=kv_par(:,vi)+MATMUL(mtmp_prin(vi,vj)%m,vpar_cell(:,vj))
      kv_gen(:,vi)=kv_gen(:,vi)+MATMUL(mtmp_prin(vi,vj)%m,vgen_cell(:,vj))
    END DO
  END DO
  err_par_mat=MAX(err_par_mat,MAXVAL(ABS(kv_par))/(norm_k*norm_vpar))
  err_par_flux=MAX(err_par_flux,MAXVAL(ABS(rf_par))/(norm_k*norm_vpar))
  norm_kv=MAXVAL(ABS(kv_gen))
  err_flux_prin=MAX(err_flux_prin,MAXVAL(ABS(kv_gen-rf_gen))/norm_kv)
  quad_form=SUM(vgen_cell*kv_gen)
  min_quad=MIN(min_quad,quad_form)
  rf_gen=0.d0
  DO m=1,lag_rep%quad%np
    CALL lag_rep%mesh%jacobian(ic,lag_rep%quad%pts(:,m),goptmp,vol)
    det=vol*lag_rep%quad%wts(m)
    pt=lag_rep%mesh%log2phys(ic,lag_rep%quad%pts(:,m))
    CALL oft_lag_eval_all(lag_rep,ic,lag_rep%quad%pts(:,m),rop)
    CALL oft_lag_geval_all(lag_rep,ic,lag_rep%quad%pts(:,m),gop,goptmp)
    gopt=TRANSPOSE(gop)
    B0=(/pt(2)**2 + 0.3d0, -pt(1)**2 + 0.5d0, pt(1)*pt(2) + 0.2d0/)
    dB0=0.d0
    dB0(2,1)=2.d0*pt(2)
    dB0(1,2)=-2.d0*pt(1)
    dB0(1,3)=pt(2)
    dB0(2,3)=pt(1)
    J0=(/dB0(2,3)-dB0(3,2), dB0(3,1)-dB0(1,3), dB0(1,2)-dB0(2,1)/)
    CALL xmhd_si_coeffs(1.d19,100.d0,100.d0,(/1.d18,-2.d18,0.5d18/), &
      (/10.d0,-5.d0,2.d0/),(/8.d0,-3.d0,4.d0/), &
      .TRUE.,.TRUE.,.TRUE.,.TRUE.,2.d0*proton_mass,5.d0/3.d0,elec_charge, &
      1.d-5,det,1.d0,1.d0,ca,cs,gp0,dp0)
    DO vj=1,3
      V_loc(vj)=DOT_PRODUCT(rop,vgen_cell(:,vj))
      dV_loc(:,vj)=MATMUL(gop,vgen_cell(:,vj))
    END DO
    CALL xmhd_si_flux(V_loc,dV_loc,B0,dB0,J0,ca,cs,gp0,dp0,.TRUE.,fvec,fmat)
    DO vj=1,3
      DO jr=1,nce
        rf_gen(jr,vj)=rf_gen(jr,vj)+rop(jr)*fvec(vj)+DOT_PRODUCT(gopt(jr,:),fmat(:,vj))
      END DO
    END DO
  END DO
  kv_gen=0.d0
  DO vi=1,3
    DO vj=1,3
      kv_gen(:,vi)=kv_gen(:,vi)+MATMUL(mtmp_full(vi,vj)%m,vgen_cell(:,vj))
    END DO
  END DO
  err_flux_full=MAX(err_flux_full,MAXVAL(ABS(kv_gen-rf_gen))/MAXVAL(ABS(kv_gen)))
END DO
err_sym=err_sym/norm_k
IF(oft_env%head_proc)THEN
  WRITE(*,'(A,ES12.4)')'  K(alpha*B0) rel err  = ',err_par_mat
  WRITE(*,'(A,ES12.4)')'  F(alpha*B0) rel err  = ',err_par_flux
  WRITE(*,'(A,ES12.4)')'  Symmetry rel err     = ',err_sym
  WRITE(*,'(A,ES12.4)')'  Flux prin rel err    = ',err_flux_prin
  WRITE(*,'(A,ES12.4)')'  Flux full rel err    = ',err_flux_full
  WRITE(*,'(A,ES12.4)')'  Min v^T K v          = ',min_quad
  OPEN(NEWUNIT=out_unit,FILE='si_ops.results')
  WRITE(out_unit,*)err_par_mat
  WRITE(out_unit,*)err_par_flux
  WRITE(out_unit,*)err_sym
  WRITE(out_unit,*)err_flux_prin
  WRITE(out_unit,*)err_flux_full
  CLOSE(out_unit)
END IF
IF(err_par_mat>1.d-12)CALL oft_abort("K(alpha*B0) failed gauge invariance on curved B0","test_MUG_si_ops",__FILE__)
IF(err_par_flux>1.d-12)CALL oft_abort("Flux(alpha*B0) failed gauge invariance on curved B0","test_MUG_si_ops",__FILE__)
IF(err_sym>1.d-13)CALL oft_abort("Principal SI matrix is not symmetric","test_MUG_si_ops",__FILE__)
IF(min_quad<=0.d0)CALL oft_abort("Principal SI quadratic form not positive","test_MUG_si_ops",__FILE__)
IF(err_flux_prin>1.d-13)CALL oft_abort("Principal SI matrix-flux mismatch","test_MUG_si_ops",__FILE__)
IF(err_flux_full>1.d-13)CALL oft_abort("Full SI matrix-flux mismatch","test_MUG_si_ops",__FILE__)
DO vj=1,3
  DO vi=1,3
    DEALLOCATE(mtmp_prin(vi,vj)%m,mtmp_full(vi,vj)%m)
  END DO
END DO
DEALLOCATE(j_lag,rop,gop,gopt,vpar_cell,vgen_cell,kv_par,rf_par,kv_gen,rf_gen)
END SUBROUTINE run_kernel_check

END PROGRAM test_MUG_si_ops
