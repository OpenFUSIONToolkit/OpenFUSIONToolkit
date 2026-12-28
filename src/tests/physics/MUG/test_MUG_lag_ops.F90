!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Operator-level verification tests for 3-D Lagrange xMHD (xmhd_lag.F90):
!   test_mode='p1'       : curved-B0 field-aligned flow nullspace K(alpha*B0) ~ 0 and
!                          force-free ABC equilibrium symmetry <ua, K_full ub> ~ <ub, K_full ua>
!                          through full xmhd_lag Jacobian and residual assembly (complete Q(v)).
!   test_mode='ops'      : independent quadrature of xmhd_si_full J0 x Q(w) (with complete Q(w)
!                          including -(w.grad)B0 from vector-Lagrange dB0) and w . grad(p0),
!                          plus centered FD sweep (h = 1e-3, 1e-4, 1e-5) verifying residual vs
!                          Jacobian consistency across SPD and full SI configurations.
!   test_mode='coupling' : 0-step MFNK LDU Block-Schur verifying fine monolithic J is skipped
!                          and J_VB, J_VS, J_BV, J_SV rectangular coupling blocks match
!                          monolithic J to < 1e-12 across two distinct states and timesteps.
!---------------------------------------------------------------------------------
MODULE lag_ops_fields
USE oft_base
USE fem_utils, ONLY: fem_interp
IMPLICIT NONE

TYPE, EXTENDS(fem_interp) :: lag_smooth_field
  CHARACTER(LEN=8) :: kind = 'b0'
  REAL(r8) :: amp = 1.d0
CONTAINS
  PROCEDURE :: interp => lag_smooth_interp
END TYPE lag_smooth_field

CONTAINS

SUBROUTINE lag_smooth_interp(self,cell,f,gop,val)
CLASS(lag_smooth_field), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3),x,y,z,env
pt = self%mesh%log2phys(cell,f)
x = 2.d0*pi*pt(1)
y = 2.d0*pi*pt(2)
z = 2.d0*pi*pt(3)
env = SIN(pi*(pt(3) + 0.5d0))
SELECT CASE(TRIM(self%kind))
  CASE('b0')
    ! Divergence-free nonuniform curved B0 with nonzero grad(B0) and curl(B0)
    val(1) = self%amp*SIN(y)
    val(2) = self%amp*COS(z)
    val(3) = self%amp*(1.d0 + 0.35d0*COS(x))
  CASE('abc')
    ! Triply periodic force-free ABC equilibrium: div(B0)=0, curl(B0) = (2*pi)*B0
    val(1) = self%amp*(SIN(z) + COS(y))
    val(2) = self%amp*(SIN(x) + COS(z))
    val(3) = self%amp*(SIN(y) + COS(x))
  CASE('b1')
    val(1) = self%amp*(0.7d0*COS(y) - 0.25d0*SIN(z))
    val(2) = self%amp*(0.4d0*SIN(z) + 0.35d0*COS(x))
    val(3) = self%amp*(1.2d0 - 0.30d0*SIN(x) + 0.20d0*COS(y))
  CASE('n0')
    val(1) = self%amp*(1.d0 + 0.25d0*SIN(x) + 0.15d0*COS(y))
  CASE('t0')
    val(1) = self%amp*(1.d0 + 0.20d0*COS(y) + 0.12d0*SIN(z))
  CASE('te0')
    val(1) = self%amp*(0.9d0 + 0.18d0*SIN(x) - 0.14d0*COS(z) + 0.10d0*SIN(y))
  CASE('n1')
    val(1) = self%amp*(1.1d0 - 0.20d0*COS(x) + 0.18d0*SIN(y) + 0.12d0*COS(z))
  CASE('t1')
    val(1) = self%amp*(1.15d0 + 0.15d0*SIN(y) - 0.16d0*COS(z) + 0.10d0*SIN(x))
  CASE('te1')
    val(1) = self%amp*(1.05d0 - 0.17d0*COS(x) + 0.15d0*SIN(z) - 0.09d0*COS(y))
  CASE('const')
    val(1) = self%amp
  CASE('v0')
    val(1) = self%amp*SIN(z)*env
    val(2) = self%amp*COS(x)*env
    val(3) = self%amp*SIN(y)*env
  CASE('v1')
    val(1) = self%amp*(0.6d0*COS(y) - 0.3d0*SIN(x))*env
    val(2) = self%amp*(0.5d0*SIN(z) + 0.4d0*COS(y))*env
    val(3) = self%amp*(0.7d0*COS(x) + 0.2d0*SIN(z))*env
  CASE('v0_c')
    val(1) = self%amp*(0.4d0*SIN(z) + 0.2d0*COS(x))
    val(2) = self%amp*(0.5d0*COS(x) + 0.3d0*SIN(y))
    val(3) = self%amp*(0.3d0*SIN(y) - 0.25d0*COS(z))
  CASE('v1_c')
    val(1) = self%amp*(0.55d0*COS(y) - 0.35d0*SIN(x))
    val(2) = self%amp*(0.45d0*SIN(z) + 0.40d0*COS(y))
    val(3) = self%amp*(0.65d0*COS(x) + 0.25d0*SIN(z))
  CASE('w')
    val(1) = self%amp*(COS(x) + 0.5d0*SIN(y))*env
    val(2) = self%amp*(SIN(y) + 0.4d0*COS(z))*env
    val(3) = self%amp*(COS(z) + 0.3d0*SIN(x))*env
  CASE('ua')
    val(1) = self%amp*(COS(x) + 0.6d0*SIN(y) - 0.4d0*COS(z))
    val(2) = self%amp*(0.5d0*COS(y) + SIN(z) + 0.3d0*SIN(x))
    val(3) = self%amp*(0.7d0*SIN(x) - 0.5d0*COS(z) + 0.2d0*COS(y))
  CASE('ub')
    val(1) = self%amp*(0.4d0*SIN(x) - 0.8d0*COS(y) + 0.5d0*SIN(z))
    val(2) = self%amp*(0.9d0*SIN(y) + 0.3d0*COS(x) - 0.6d0*COS(z))
    val(3) = self%amp*(-0.5d0*COS(x) + 0.7d0*SIN(y) + 0.4d0*SIN(z))
  CASE('zb')
    val(1) = self%amp*(0.8d0 + 0.4d0*COS(x) + 0.3d0*SIN(y))
    val(2) = self%amp*(0.6d0 - 0.3d0*SIN(y) + 0.5d0*COS(z))
    val(3) = self%amp*(0.7d0 + 0.2d0*COS(z) - 0.4d0*SIN(x))
  CASE('zv')
    val(1) = self%amp*(0.9d0 + 0.5d0*COS(x) + 0.4d0*SIN(y))
    val(2) = self%amp*(0.7d0 + 0.6d0*SIN(y) - 0.3d0*COS(z))
    val(3) = self%amp*(0.8d0 + 0.4d0*COS(z) + 0.5d0*SIN(x))
  CASE('zn')
    val(1) = self%amp*(0.75d0 + 0.35d0*COS(x) - 0.25d0*SIN(y) + 0.20d0*COS(z))
  CASE('zt')
    val(1) = self%amp*(0.65d0 - 0.30d0*SIN(y) + 0.40d0*COS(z) + 0.15d0*SIN(x))
  CASE('zte')
    val(1) = self%amp*(0.55d0 + 0.25d0*COS(z) + 0.35d0*SIN(x) - 0.20d0*COS(y))
  CASE DEFAULT
    CALL oft_abort('Unknown smooth field kind','lag_smooth_interp',__FILE__)
END SELECT
END SUBROUTINE lag_smooth_interp
END MODULE lag_ops_fields

PROGRAM test_MUG_lag_ops
USE oft_base
USE oft_quadrature
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_mesh_type, ONLY: oft_mesh, cell_is_curved
USE oft_la_base, ONLY: oft_vector, OFT_ACCESS_ACCUMULATE, OFT_ACCESS_READ, OFT_ACCESS_WRITE
USE oft_native_la, ONLY: oft_native_vector
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_fem, oft_3D_lagrange_cast, &
  oft_lag_eval_all, oft_lag_geval_all
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_rinterp, oft_lag_ginterp, &
  oft_lag_vrinterp, oft_lag_vdinterp, oft_lag_vcinterp
USE mhd_utils, ONLY: mu0, proton_mass, elec_charge
USE xmhd_lag, ONLY: xmhd_run, xmhd_minlev, xmhd_sub_fields, &
  xmhd_ML_lagrange, xmhd_ML_vlagrange, oft_xmhd_push, &
  oft_xmhd_create, oft_xmhd_ops, xmhd_set_ops, jac_dt, &
  xmhd_si, xmhd_si_sound, xmhd_si_full, xmhd_si_ref, &
  ML_xmhd_rep, ML_schur_B, ML_schur_V, ML_schur_S, &
  vel_scale, den_scale, temp_scale
USE test_phys_helpers, ONLY: project_vlag_field, project_lag_field
USE lag_ops_fields, ONLY: lag_smooth_field
IMPLICIT NONE

TYPE(multigrid_mesh) :: mg_mesh
CLASS(oft_mesh), POINTER :: mesh => NULL()
CLASS(oft_scalar_fem), POINTER :: lag_fe => NULL()
CLASS(oft_vector), POINTER :: b_vec,v_vec,n_vec,t_vec,te_vec,v1_vec,w_vec,ub_vec
CLASS(oft_vector), POINTER :: u_ref,u_eval,u_eval2,w_full,ub_full,up,um,fp,fm,f0p,f0m,df_si,dj_si,tmp1,tmp2
CLASS(oft_vector), POINTER :: y_full,w_trial,z_B,z_V,z_S
CLASS(oft_vector), POINTER :: y_V_ref,y_V_rect,y_B_ref,y_B_rect,y_S_ref,y_S_rect
CLASS(oft_vector), POINTER :: y_vb_prev,y_vs_prev,y_bv_prev,y_sv_prev
TYPE(xmhd_sub_fields) :: init_fields
INTEGER(i4) :: io_unit,ierr,icase,ih,istate,ns
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = 2
LOGICAL :: two_temp = .FALSE.
CHARACTER(LEN=12) :: test_mode = 'p1'
REAL(r8) :: dt_test = 2.d-5
REAL(r8) :: b0_amp = 0.2d0
REAL(r8) :: n0_amp = 1.d20
REAL(r8) :: t0_amp = 5.d2
REAL(r8) :: v0_amp = 2.d4
REAL(r8) :: s_a,s_s,h_val,rel_err,cos_sim,sig_norm,ref_norm,bc_leak,nonv_leak,db0_ratio,chg_err
REAL(r8) :: par_jac_ratio,par_res_ratio,sym_ab,sym_ba,sym_rel,j0_ratio,h_vals(3)
REAL(r8), ALLOCATABLE :: r_mag(:,:),r_snd(:,:),r_ref(:,:),v_diff(:,:)
INTEGER(i4), PARAMETER :: b_full_idx(3) = (/1, 2, 3/)
INTEGER(i4), PARAMETER :: b_sub_idx(3) = (/1, 2, 3/)
INTEGER(i4), PARAMETER :: v_full_idx(3) = (/4, 5, 6/)
INTEGER(i4), PARAMETER :: v_sub_idx(3) = (/1, 2, 3/)
INTEGER(i4) :: s_full_idx(3),s_sub_idx(3)
LOGICAL :: s_full,ok_all
NAMELIST/test_lag_ops_options/order,minlev,test_mode,dt_test,two_temp

CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_lag_ops_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "test_lag_ops_options"','test_MUG_lag_ops',__FILE__)

CALL multigrid_construct(mg_mesh)
mesh => mg_mesh%mesh

! Build Lagrange FE hierarchy
ALLOCATE(xmhd_ML_lagrange,xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh,order,xmhd_ML_lagrange,ML_vlag_obj=xmhd_ML_vlagrange,minlev=minlev)
CALL lag_setup_interp(xmhd_ML_lagrange)
xmhd_minlev = minlev
IF(.NOT.oft_3D_lagrange_cast(lag_fe,xmhd_ML_lagrange%current_level)) &
  CALL oft_abort('Invalid Lagrange FE object','test_MUG_lag_ops',__FILE__)

ok_all = .TRUE.
NULLIFY(te_vec)

IF(TRIM(test_mode)=='p1')THEN
  !----------------------------------------------------------------------------
  ! P1 checks on triply periodic ABC force-free equilibrium in xmhd_lag:
  !   B0 = amp*(sin(2*pi*z)+cos(2*pi*y), sin(2*pi*x)+cos(2*pi*z), sin(2*pi*y)+cos(2*pi*x))
  !   div(B0) = 0, curl(B0) = (2*pi)*B0, uniform n0, T0 (grad(p0) = 0).
  !   Because B0 is already vector Lagrange, v_par = alpha * B0 lies in the exact
  !   same discrete space as B0, so (B0.grad)v_par - (v_par.grad)B0 = 0 pointwise.
  !----------------------------------------------------------------------------
  CALL project_smooth_vlag('abc',b0_amp,b_vec)
  CALL xmhd_ML_vlagrange%vec_create(v_vec)
  CALL v_vec%add(0.d0,v0_amp/b0_amp,b_vec)
  CALL project_smooth_lag('const',n0_amp,n_vec)
  CALL project_smooth_lag('const',t0_amp,t_vec)
  init_fields%B => b_vec
  init_fields%V => v_vec
  init_fields%Ne => n_vec
  init_fields%Ti => t_vec
  CALL xmhd_run(init_fields)
  CALL oft_xmhd_create(u_ref)
  CALL pack_scaled_state(b_vec,v_vec,n_vec,t_vec,te_vec,u_ref)
  ! Build velocity-only test vectors: v_par, ua, ub (scaled by vel_scale)
  CALL oft_xmhd_create(u_eval)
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
  xmhd_si_ref => u_ref
  jac_dt = dt_test
  oft_xmhd_ops%A%dt = dt_test
  ! Baseline SI=0 Jacobian
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(u_eval,tmp1)
  CALL oft_xmhd_ops%J%apply(w_full,f0p)
  ! Principal magnetic SI Jacobian (xmhd_si=1, xmhd_si_full=F)
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(u_eval,tmp2)
  CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
  sig_norm = SQRT(dj_si%dot(dj_si))
  CALL oft_xmhd_ops%J%apply(w_full,fp)
  CALL df_si%add(0.d0,1.d0,fp,-1.d0,f0p)
  ref_norm = SQRT(df_si%dot(df_si))
  par_jac_ratio = (sig_norm/SQRT(u_eval%dot(u_eval)))/(ref_norm/SQRT(w_full%dot(w_full)))
  ! Same nullspace check through nonlinear residual A%apply
  CALL up%add(0.d0,1.d0,u_ref)
  CALL copy_vel_block(u_eval,up)
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL oft_xmhd_ops%A%apply(up,tmp2)
  xmhd_si = 0.d0
  CALL oft_xmhd_ops%A%apply(up,tmp1)
  CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
  sig_norm = SQRT(dj_si%dot(dj_si))
  CALL up%add(0.d0,1.d0,u_ref)
  CALL copy_vel_block(w_full,up)
  xmhd_si = 1.d0
  CALL oft_xmhd_ops%A%apply(up,tmp2)
  xmhd_si = 0.d0
  CALL oft_xmhd_ops%A%apply(up,tmp1)
  CALL df_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
  ref_norm = SQRT(df_si%dot(df_si))
  par_res_ratio = (sig_norm/SQRT(u_eval%dot(u_eval)))/(ref_norm/SQRT(w_full%dot(w_full)))
  ! Force-free symmetry of K_full on ABC equilibrium
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(w_full,f0p)
  CALL oft_xmhd_ops%J%apply(ub_full,tmp1)
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(ub_full,tmp2)
  CALL df_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
  sig_norm = w_full%dot(df_si)
  xmhd_si = 1.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .TRUE.
  CALL xmhd_set_ops(u_ref)
  CALL oft_xmhd_ops%J%apply(w_full,fp)
  CALL dj_si%add(0.d0,1.d0,fp,-1.d0,f0p)
  CALL oft_xmhd_ops%J%apply(ub_full,tmp2)
  CALL df_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
  sym_ab = w_full%dot(df_si)
  sym_ba = ub_full%dot(dj_si)
  sym_rel = ABS(sym_ab - sym_ba)/(MAX(ABS(sym_ab),ABS(sym_ba)) + 1.d-30)
  j0_ratio = ABS(sym_ab - sig_norm)/(ABS(sym_ab) + 1.d-30)
  WRITE(*,'(A,ES11.3,A,ES11.3)')'LAG_P1_NULLSPACE jac_ratio=',par_jac_ratio,' res_ratio=',par_res_ratio
  WRITE(*,'(A,ES11.3,A,ES11.3,A,ES11.3,A,ES11.3)') &
    'LAG_P1_FORCE_FREE_SYM ab=',sym_ab,' ba=',sym_ba,' sym_rel=',sym_rel,' j0_frac=',j0_ratio
  IF((par_jac_ratio>6.d-2).OR.(par_res_ratio>6.d-2))ok_all=.FALSE.
  IF((sym_rel>1.d-2).OR.(j0_ratio<1.d-1))ok_all=.FALSE.
  NULLIFY(xmhd_si_ref)

ELSE IF(TRIM(test_mode)=='ops')THEN
  !----------------------------------------------------------------------------
  ! Independent quadrature of xmhd_si_full (J0 x Q(w) with complete Q(w) and
  ! w . grad(p0)) plus centered FD sweep (h = 1e-3, 1e-4, 1e-5)
  !----------------------------------------------------------------------------
  CALL project_smooth_vlag('b0',b0_amp,b_vec)
  CALL project_smooth_vlag('v0',v0_amp,v_vec)
  CALL project_smooth_lag('n0',n0_amp,n_vec)
  CALL project_smooth_lag('t0',t0_amp,t_vec)
  init_fields%B => b_vec
  init_fields%V => v_vec
  init_fields%Ne => n_vec
  init_fields%Ti => t_vec
  CALL xmhd_run(init_fields)
  CALL oft_xmhd_create(u_ref)
  CALL pack_scaled_state(b_vec,v_vec,n_vec,t_vec,te_vec,u_ref)
  CALL project_smooth_vlag('v1',v0_amp,v1_vec)
  CALL oft_xmhd_create(u_eval)
  CALL pack_scaled_state(b_vec,v1_vec,n_vec,t_vec,te_vec,u_eval)
  CALL project_smooth_vlag('w',v0_amp,w_vec)
  CALL zero_bc_vlag(w_vec)
  CALL oft_xmhd_create(w_full)
  CALL w_full%set(0.d0)
  CALL w_vec%scale(1.d0/vel_scale)
  CALL push_vel_only(w_vec,w_full)
  CALL w_vec%scale(vel_scale)
  CALL oft_xmhd_create(up); CALL oft_xmhd_create(um)
  CALL oft_xmhd_create(fp); CALL oft_xmhd_create(fm)
  CALL oft_xmhd_create(f0p); CALL oft_xmhd_create(f0m)
  CALL oft_xmhd_create(df_si); CALL oft_xmhd_create(dj_si)
  CALL oft_xmhd_create(tmp1); CALL oft_xmhd_create(tmp2)
  xmhd_si_ref => u_ref
  jac_dt = dt_test
  oft_xmhd_ops%A%dt = dt_test
  ! Check 1: independent quadrature of full-only terms with nonzero dB0
  ALLOCATE(r_mag(lag_fe%ne,3),r_snd(lag_fe%ne,3),r_ref(lag_fe%ne,3),v_diff(lag_fe%ne,3))
  CALL compute_indep_full_quad(b_vec,n_vec,t_vec,w_vec,dt_test,r_mag,r_snd,db0_ratio)
  WRITE(*,'(A,ES11.3)')'LAG_FULL_QUAD_DB0_RATIO =',db0_ratio
  IF(db0_ratio<1.d-1)ok_all=.FALSE.
  CALL up%add(0.d0,1.d0,u_ref)
  CALL copy_vel_block(w_full,up)
  DO icase=1,3
    SELECT CASE(icase)
      CASE(1)
        s_a = 1.d0; s_s = 0.d0; r_ref = r_mag
      CASE(2)
        s_a = 0.d0; s_s = 1.d0; r_ref = r_snd
      CASE(3)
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
    CALL df_si%add(0.d0,1.d0,fp,-1.d0,f0p)
    CALL extract_vel_array(df_si,v_diff)
    CALL compare_vel_arrays(v_diff,r_ref,sig_norm,ref_norm,rel_err,cos_sim,bc_leak)
    CALL nonvel_norm(df_si,nonv_leak)
    WRITE(*,'(A,I1,A,ES11.3,A,ES11.3,A,F14.11,A,ES10.2)') &
      'LAG_FULL_QUAD_RES case=',icase,' ref=',ref_norm,' rel_err=',rel_err,' cos=',cos_sim,' bc=',bc_leak
    IF((ref_norm<1.d-10).OR.(sig_norm<1.d-10).OR.(rel_err>1.d-11).OR. &
       (cos_sim<1.d0-1.d-11).OR.(bc_leak>1.d-14).OR.(nonv_leak>1.d-14))ok_all=.FALSE.
    CALL dj_si%add(0.d0,1.d0,tmp2,-1.d0,tmp1)
    CALL extract_vel_array(dj_si,v_diff)
    CALL compare_vel_arrays(v_diff,r_ref,sig_norm,ref_norm,rel_err,cos_sim,bc_leak)
    CALL nonvel_norm(dj_si,nonv_leak)
    WRITE(*,'(A,I1,A,ES11.3,A,ES11.3,A,F14.11,A,ES10.2)') &
      'LAG_FULL_QUAD_JAC case=',icase,' ref=',ref_norm,' rel_err=',rel_err,' cos=',cos_sim,' bc=',bc_leak
    IF((ref_norm<1.d-10).OR.(sig_norm<1.d-10).OR.(rel_err>1.d-11).OR. &
       (cos_sim<1.d0-1.d-11).OR.(bc_leak>1.d-14).OR.(nonv_leak>1.d-14))ok_all=.FALSE.
  END DO
  DEALLOCATE(r_mag,r_snd,r_ref,v_diff)
  ! Check 2: residual vs Jacobian centered FD sweep over h = 1e-3, 1e-4, 1e-5
  h_vals = (/1.d-3, 1.d-4, 1.d-5/)
  xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
  CALL xmhd_set_ops(u_eval)
  CALL oft_xmhd_ops%J%apply(w_full,tmp1)
  DO icase=1,3
    SELECT CASE(icase)
      CASE(1)
        s_a = 1.d0; s_s = 0.d0; s_full = .FALSE.
      CASE(2)
        s_a = 0.d0; s_s = 1.d0; s_full = .FALSE.
      CASE(3)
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
      xmhd_si = s_a; xmhd_si_sound = s_s; xmhd_si_full = s_full
      CALL oft_xmhd_ops%A%apply(up,fp)
      CALL oft_xmhd_ops%A%apply(um,fm)
      xmhd_si = 0.d0; xmhd_si_sound = 0.d0; xmhd_si_full = .FALSE.
      CALL oft_xmhd_ops%A%apply(up,f0p)
      CALL oft_xmhd_ops%A%apply(um,f0m)
      CALL fp%add(1.d0,-1.d0,f0p)
      CALL fm%add(1.d0,-1.d0,f0m)
      CALL df_si%add(0.d0,1.d0/(2.d0*h_val),fp,-1.d0/(2.d0*h_val),fm)
      CALL diff_vec_err(df_si,dj_si,rel_err,cos_sim)
      CALL nonvel_norm(df_si,nonv_leak)
      WRITE(*,'(A,I1,A,ES8.1,A,ES11.3,A,F14.11,A,ES10.2)') &
        'LAG_FD_JAC_CHECK case=',icase,' h=',h_val,' rel_err=',rel_err,' cos=',cos_sim,' nonv=',nonv_leak
      IF((rel_err>1.d-9).OR.(cos_sim<1.d0-1.d-9).OR.(nonv_leak>1.d-11*ref_norm))ok_all=.FALSE.
    END DO
  END DO
  NULLIFY(xmhd_si_ref)

ELSE IF(TRIM(test_mode)=='coupling')THEN
  !----------------------------------------------------------------------------
  ! Direct rectangular vs monolithic coupling blocks (J_VB, J_VS, J_BV, J_SV)
  !----------------------------------------------------------------------------
  CALL project_smooth_vlag('b0',0.25d0,b_vec)
  CALL project_smooth_vlag('v0_c',v0_amp,v_vec)
  CALL project_smooth_lag('n0',n0_amp,n_vec)
  CALL project_smooth_lag('t0',t0_amp,t_vec)
  init_fields%B => b_vec
  init_fields%V => v_vec
  init_fields%Ne => n_vec
  init_fields%Ti => t_vec
  IF(two_temp)THEN
    CALL project_smooth_lag('te0',t0_amp,te_vec)
    init_fields%Te => te_vec
    ns = 3
    s_full_idx = (/7, 8, 9/)
    s_sub_idx = (/1, 2, 3/)
  ELSE
    NULLIFY(init_fields%Te)
    ns = 2
    s_full_idx(1:2) = (/7, 8/)
    s_sub_idx(1:2) = (/1, 2/)
  END IF
  CALL xmhd_run(init_fields)
  IF(ASSOCIATED(oft_xmhd_ops%J)) &
    CALL oft_abort('Expected fine monolithic J to be skipped under MFNK Block-Schur','test_MUG_lag_ops',__FILE__)
  IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_VB)) &
    CALL oft_abort('Expected J_VB to be allocated for LDU Block-Schur','test_MUG_lag_ops',__FILE__)
  IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_VS)) &
    CALL oft_abort('Expected J_VS to be allocated for LDU Block-Schur','test_MUG_lag_ops',__FILE__)
  IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_BV)) &
    CALL oft_abort('Expected J_BV to be allocated for LDU Block-Schur','test_MUG_lag_ops',__FILE__)
  IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_SV)) &
    CALL oft_abort('Expected J_SV to be allocated for LDU Block-Schur','test_MUG_lag_ops',__FILE__)
  CALL ML_xmhd_rep%current_level%mat_create(oft_xmhd_ops%J)
  ! Build two distinct scaled evaluation states
  CALL oft_xmhd_create(u_eval)
  CALL pack_scaled_state(b_vec,v_vec,n_vec,t_vec,te_vec,u_eval)
  CALL b_vec%delete; CALL v_vec%delete; CALL n_vec%delete; CALL t_vec%delete
  DEALLOCATE(b_vec,v_vec,n_vec,t_vec)
  IF(two_temp)THEN
    CALL te_vec%delete; DEALLOCATE(te_vec)
  END IF
  CALL project_smooth_vlag('b1',0.25d0,b_vec)
  CALL project_smooth_vlag('v1_c',v0_amp,v_vec)
  CALL project_smooth_lag('n1',n0_amp,n_vec)
  CALL project_smooth_lag('t1',t0_amp,t_vec)
  IF(two_temp)CALL project_smooth_lag('te1',t0_amp,te_vec)
  CALL oft_xmhd_create(u_eval2)
  CALL pack_scaled_state(b_vec,v_vec,n_vec,t_vec,te_vec,u_eval2)
  CALL b_vec%delete; CALL v_vec%delete; CALL n_vec%delete; CALL t_vec%delete
  DEALLOCATE(b_vec,v_vec,n_vec,t_vec)
  IF(two_temp)THEN
    CALL te_vec%delete; DEALLOCATE(te_vec)
  END IF
  ! Build nonzero trial vectors
  CALL project_smooth_vlag('zb',1.d0,b_vec)
  CALL project_smooth_vlag('zv',1.d0,v_vec)
  CALL project_smooth_lag('zn',1.d0,n_vec)
  CALL project_smooth_lag('zt',1.d0,t_vec)
  IF(two_temp)CALL project_smooth_lag('zte',1.d0,te_vec)
  CALL oft_xmhd_create(w_trial)
  init_fields%B => b_vec; init_fields%V => v_vec
  init_fields%Ne => n_vec; init_fields%Ti => t_vec
  IF(two_temp)THEN
    init_fields%Te => te_vec
  ELSE
    NULLIFY(init_fields%Te)
  END IF
  CALL oft_xmhd_push(init_fields,w_trial)
  CALL ML_schur_B%vec_create(z_B)
  CALL ML_schur_V%vec_create(z_V)
  CALL ML_schur_S%vec_create(z_S)
  CALL copy_vec_blocks(w_trial,b_full_idx,z_B,b_sub_idx,.TRUE.)
  CALL copy_vec_blocks(w_trial,v_full_idx,z_V,v_sub_idx,.TRUE.)
  CALL copy_vec_blocks(w_trial,s_full_idx(1:ns),z_S,s_sub_idx(1:ns),.TRUE.)
  CALL oft_xmhd_create(w_full); CALL oft_xmhd_create(y_full)
  CALL ML_schur_V%vec_create(y_V_ref); CALL ML_schur_V%vec_create(y_V_rect)
  CALL ML_schur_B%vec_create(y_B_ref); CALL ML_schur_B%vec_create(y_B_rect)
  CALL ML_schur_S%vec_create(y_S_ref); CALL ML_schur_S%vec_create(y_S_rect)
  CALL ML_schur_V%vec_create(y_vb_prev); CALL ML_schur_V%vec_create(y_vs_prev)
  CALL ML_schur_B%vec_create(y_bv_prev); CALL ML_schur_S%vec_create(y_sv_prev)
  DO istate=1,2
    IF(istate==1)THEN
      jac_dt = dt_test
      CALL xmhd_set_ops(u_eval)
    ELSE
      jac_dt = 2.d0*dt_test
      CALL xmhd_set_ops(u_eval2)
    END IF
    ! J_VB * z_B vs V-block of J * (z_B, 0, 0)
    CALL w_full%set(0.d0)
    CALL copy_vec_blocks(z_B,b_sub_idx,w_full,b_full_idx,.TRUE.)
    CALL oft_xmhd_ops%J%apply(w_full,y_full)
    CALL copy_vec_blocks(y_full,v_full_idx,y_V_ref,v_sub_idx,.TRUE.)
    CALL oft_xmhd_ops%J_VB%apply(z_B,y_V_rect)
    CALL compare_vecs(y_V_rect,y_V_ref,ref_norm,rel_err)
    IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
      'LAG_COUPLING_JVB state=',istate,' ref=',ref_norm,' rel_err=',rel_err
    IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
    IF(istate==1)THEN
      CALL y_vb_prev%add(0.d0,1.d0,y_V_rect)
    ELSE
      CALL compare_vecs(y_V_rect,y_vb_prev,ref_norm,chg_err)
      IF(chg_err<1.d-4)ok_all=.FALSE.
    END IF
    ! J_VS * z_S vs V-block of J * (0, 0, z_S)
    CALL w_full%set(0.d0)
    CALL copy_vec_blocks(z_S,s_sub_idx(1:ns),w_full,s_full_idx(1:ns),.TRUE.)
    CALL oft_xmhd_ops%J%apply(w_full,y_full)
    CALL copy_vec_blocks(y_full,v_full_idx,y_V_ref,v_sub_idx,.TRUE.)
    CALL oft_xmhd_ops%J_VS%apply(z_S,y_V_rect)
    CALL compare_vecs(y_V_rect,y_V_ref,ref_norm,rel_err)
    IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
      'LAG_COUPLING_JVS state=',istate,' ref=',ref_norm,' rel_err=',rel_err
    IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
    IF(istate==1)THEN
      CALL y_vs_prev%add(0.d0,1.d0,y_V_rect)
    ELSE
      CALL compare_vecs(y_V_rect,y_vs_prev,ref_norm,chg_err)
      IF(chg_err<1.d-4)ok_all=.FALSE.
    END IF
    ! J_BV * z_V and J_SV * z_V vs B-block and S-block of J * (0, z_V, 0)
    CALL w_full%set(0.d0)
    CALL copy_vec_blocks(z_V,v_sub_idx,w_full,v_full_idx,.TRUE.)
    CALL oft_xmhd_ops%J%apply(w_full,y_full)
    CALL copy_vec_blocks(y_full,b_full_idx,y_B_ref,b_sub_idx,.TRUE.)
    CALL oft_xmhd_ops%J_BV%apply(z_V,y_B_rect)
    CALL compare_vecs(y_B_rect,y_B_ref,ref_norm,rel_err)
    IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
      'LAG_COUPLING_JBV state=',istate,' ref=',ref_norm,' rel_err=',rel_err
    IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
    IF(istate==1)THEN
      CALL y_bv_prev%add(0.d0,1.d0,y_B_rect)
    ELSE
      CALL compare_vecs(y_B_rect,y_bv_prev,ref_norm,chg_err)
      IF(chg_err<1.d-4)ok_all=.FALSE.
    END IF
    CALL copy_vec_blocks(y_full,s_full_idx(1:ns),y_S_ref,s_sub_idx(1:ns),.TRUE.)
    CALL oft_xmhd_ops%J_SV%apply(z_V,y_S_rect)
    CALL compare_vecs(y_S_rect,y_S_ref,ref_norm,rel_err)
    IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
      'LAG_COUPLING_JSV state=',istate,' ref=',ref_norm,' rel_err=',rel_err
    IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
    IF(istate==1)THEN
      CALL y_sv_prev%add(0.d0,1.d0,y_S_rect)
    ELSE
      CALL compare_vecs(y_S_rect,y_sv_prev,ref_norm,chg_err)
      IF(chg_err<1.d-4)ok_all=.FALSE.
    END IF
  END DO
ELSE
  CALL oft_abort('Unknown test_mode','test_MUG_lag_ops',__FILE__)
END IF

IF(ok_all)THEN
  IF(oft_env%head_proc)WRITE(*,'(A)')'LAG_OPS_PASS'
ELSE
  CALL oft_abort('Lagrange xMHD operator verification failed','test_MUG_lag_ops',__FILE__)
END IF
CALL oft_finalize

CONTAINS

SUBROUTINE project_smooth_vlag(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
TYPE(lag_smooth_field) :: fld
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL project_vlag_field(xmhd_ML_lagrange,xmhd_ML_vlagrange,fld,out_vec)
END SUBROUTINE project_smooth_vlag

SUBROUTINE project_smooth_lag(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
TYPE(lag_smooth_field) :: fld
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL project_lag_field(xmhd_ML_lagrange,fld,out_vec)
END SUBROUTINE project_smooth_lag

SUBROUTINE pack_scaled_state(b_in,v_in,n_in,t_in,te_in,u_out)
CLASS(oft_vector), POINTER, INTENT(inout) :: b_in,v_in,n_in,t_in,te_in
CLASS(oft_vector), INTENT(inout) :: u_out
TYPE(xmhd_sub_fields) :: flds
flds%B => b_in
flds%V => v_in
flds%Ne => n_in
flds%Ti => t_in
IF(ASSOCIATED(te_in))THEN
  flds%Te => te_in
ELSE
  NULLIFY(flds%Te)
END IF
CALL v_in%scale(1.d0/vel_scale)
CALL n_in%scale(1.d0/den_scale)
CALL t_in%scale(1.d0/temp_scale)
IF(ASSOCIATED(te_in))CALL te_in%scale(1.d0/temp_scale)
CALL oft_xmhd_push(flds,u_out)
CALL v_in%scale(vel_scale)
CALL n_in%scale(den_scale)
CALL t_in%scale(temp_scale)
IF(ASSOCIATED(te_in))CALL te_in%scale(temp_scale)
END SUBROUTINE pack_scaled_state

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
  CALL uvec%restore_slice(svals,3+j)
END DO
DEALLOCATE(svals)
END SUBROUTINE push_vel_only

SUBROUTINE copy_vel_block(src,dst)
CLASS(oft_vector), INTENT(inout) :: src,dst
INTEGER(i4) :: j
REAL(r8), POINTER :: svals(:) => NULL()
DO j=1,3
  CALL src%get_slice(svals,3+j)
  CALL dst%restore_slice(svals,3+j)
END DO
DEALLOCATE(svals)
END SUBROUTINE copy_vel_block

SUBROUTINE extract_vel_array(uvec,arr)
CLASS(oft_vector), INTENT(inout) :: uvec
REAL(r8), INTENT(out) :: arr(lag_fe%ne,3)
INTEGER(i4) :: j
REAL(r8), POINTER :: lvals(:) => NULL()
DO j=1,3
  CALL uvec%get_local(lvals,3+j)
  arr(:,j) = lvals
END DO
DEALLOCATE(lvals)
END SUBROUTINE extract_vel_array

SUBROUTINE compare_vel_arrays(a,b,norm_a,norm_b,rel_e,csim,bc_nrm)
REAL(r8), INTENT(in) :: a(lag_fe%ne,3),b(lag_fe%ne,3)
REAL(r8), INTENT(out) :: norm_a,norm_b,rel_e,csim,bc_nrm
INTEGER(i4) :: ii
REAL(r8) :: da2,db2,dd2,ab,bc2
da2 = 0.d0; db2 = 0.d0; dd2 = 0.d0; ab = 0.d0; bc2 = 0.d0
DO ii=1,lag_fe%ne
  IF(oft_xmhd_ops%v_bc_type(ii)/=0)THEN
    bc2 = bc2 + SUM(a(ii,:)**2)
  ELSE
    da2 = da2 + SUM(a(ii,:)**2)
    db2 = db2 + SUM(b(ii,:)**2)
    dd2 = dd2 + SUM((a(ii,:) - b(ii,:))**2)
    ab = ab + DOT_PRODUCT(a(ii,:),b(ii,:))
  END IF
END DO
norm_a = SQRT(da2)
norm_b = SQRT(db2)
rel_e = SQRT(dd2)/(norm_b + 1.d-30)
csim = ab/(norm_a*norm_b + 1.d-30)
bc_nrm = SQRT(bc2)
END SUBROUTINE compare_vel_arrays

SUBROUTINE nonvel_norm(uvec,nrm)
CLASS(oft_vector), INTENT(inout) :: uvec
REAL(r8), INTENT(out) :: nrm
INTEGER(i4) :: j
REAL(r8), POINTER :: svals(:) => NULL()
nrm = 0.d0
DO j=1,ML_xmhd_rep%current_level%nfields
  IF((j>=4).AND.(j<=6))CYCLE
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

SUBROUTINE compare_vecs(v_test,v_ref,ref_nrm,rel_e)
CLASS(oft_vector), INTENT(inout) :: v_test,v_ref
REAL(r8), INTENT(out) :: ref_nrm,rel_e
CLASS(oft_vector), POINTER :: diff
REAL(r8) :: diff_nrm
CALL v_ref%new(diff)
CALL diff%add(0.d0,1.d0,v_test,-1.d0,v_ref)
ref_nrm = SQRT(MAX(0.d0,v_ref%dot(v_ref)))
diff_nrm = SQRT(MAX(0.d0,diff%dot(diff)))
IF(ref_nrm>0.d0)THEN
  rel_e = diff_nrm/ref_nrm
ELSE
  rel_e = diff_nrm
END IF
CALL diff%delete; DEALLOCATE(diff)
END SUBROUTINE compare_vecs

SUBROUTINE copy_vec_blocks(src,src_idx,dst,dst_idx,flush_dst)
CLASS(oft_vector), INTENT(inout) :: src
INTEGER(i4), INTENT(in) :: src_idx(:)
CLASS(oft_vector), INTENT(inout) :: dst
INTEGER(i4), INTENT(in) :: dst_idx(:)
LOGICAL, INTENT(in) :: flush_dst
INTEGER(i4) :: j,nblk
REAL(r8), POINTER, CONTIGUOUS :: src_p(:),dst_p(:)
LOGICAL :: native_copy
nblk = SIZE(src_idx)
native_copy = .FALSE.
SELECT TYPE(s=>src)
  CLASS IS(oft_native_vector)
    SELECT TYPE(d=>dst)
      CLASS IS(oft_native_vector)
        native_copy = .TRUE.
    END SELECT
END SELECT
IF(native_copy)THEN
  DO j=1,nblk
    CALL src%borrow_local(src_p,OFT_ACCESS_READ,src_idx(j))
    CALL dst%borrow_local(dst_p,OFT_ACCESS_WRITE,dst_idx(j))
    dst_p = src_p
    CALL dst%release_local(dst_p,OFT_ACCESS_WRITE,.FALSE.,dst_idx(j))
    CALL src%release_local(src_p,OFT_ACCESS_READ,.FALSE.,src_idx(j))
  END DO
ELSE
  DO j=1,nblk
    CALL src%borrow_local(src_p,OFT_ACCESS_READ,src_idx(j))
    CALL dst%restore_local(src_p,iblock=dst_idx(j),wait=(.NOT.(flush_dst.AND.(j==nblk))))
    CALL src%release_local(src_p,OFT_ACCESS_READ,.FALSE.,src_idx(j))
  END DO
END IF
END SUBROUTINE copy_vec_blocks

SUBROUTINE stitch_vel_array(arr)
REAL(r8), INTENT(inout) :: arr(lag_fe%ne,3)
CLASS(oft_vector), POINTER :: vtmp => NULL()
REAL(r8), POINTER, CONTIGUOUS :: vacc(:) => NULL()
REAL(r8), POINTER :: lvals(:) => NULL()
INTEGER(i4) :: j,ii
CALL xmhd_ML_vlagrange%vec_create(vtmp)
CALL vtmp%set(0.d0)
DO j=1,3
  CALL vtmp%borrow_local(vacc,OFT_ACCESS_ACCUMULATE,j)
  vacc = arr(:,j)
  CALL vtmp%release_local(vacc,OFT_ACCESS_ACCUMULATE,(j==3),j)
END DO
DO j=1,3
  CALL vtmp%get_local(lvals,j)
  DO ii=1,lag_fe%ne
    IF(oft_xmhd_ops%v_bc_type(ii)/=0)THEN
      arr(ii,j) = 0.d0
    ELSE
      arr(ii,j) = lvals(ii)
    END IF
  END DO
END DO
DEALLOCATE(lvals)
CALL vtmp%delete; DEALLOCATE(vtmp)
END SUBROUTINE stitch_vel_array

! Independent quadrature of full-only J0 x Q(w) (complete Q(w) using direct vector-Lagrange dB0)
! and w . grad(p0) weak forms
SUBROUTINE compute_indep_full_quad(b0v,n0v,t0v,wv,dt_in,rmag,rsnd,db0_frac)
CLASS(oft_vector), TARGET, INTENT(inout) :: b0v,n0v,t0v,wv
REAL(r8), INTENT(in) :: dt_in
REAL(r8), INTENT(out) :: rmag(lag_fe%ne,3),rsnd(lag_fe%ne,3),db0_frac
TYPE(oft_lag_vrinterp) :: b_int,w_int
TYPE(oft_lag_vcinterp) :: j_int
TYPE(oft_lag_vdinterp) :: db0_int,dw_int
TYPE(oft_lag_rinterp) :: n_int,t_int
TYPE(oft_lag_ginterp) :: dn_int,dt_int
TYPE(oft_quad_type), POINTER :: quad
INTEGER(i4) :: ic,m,jr
INTEGER(i4), ALLOCATABLE :: j_lag(:)
REAL(r8), ALLOCATABLE :: rop(:),gop(:,:),rmag_trunc(:,:)
REAL(r8) :: goptmp(3,4),vol,det,b0q(3),j0q(3),n0q(1),t0q(1),dnq(3),dtq(3),wq(3)
REAL(r8) :: dw_flat(9),dwq(3,3),db0_flat(9),db0q(3,3)
REAL(r8) :: divw,qw(3),qw_trunc(3),jqw(3),jqw_trunc(3),dp0(3),ca,cs,w_dp0,m_ion_loc,te_fac
REAL(r8) :: n_full,n_diff,dummy1,dummy2,dummy3
quad => lag_fe%quad
b_int%u => b0v; CALL b_int%setup(xmhd_ML_lagrange%current_level)
j_int%u => b0v; CALL j_int%setup(xmhd_ML_lagrange%current_level)
db0_int%u => b0v; CALL db0_int%setup(xmhd_ML_lagrange%current_level)
n_int%u => n0v; CALL n_int%setup(xmhd_ML_lagrange%current_level)
t_int%u => t0v; CALL t_int%setup(xmhd_ML_lagrange%current_level)
dn_int%u => n0v; CALL dn_int%setup(xmhd_ML_lagrange%current_level)
dt_int%u => t0v; CALL dt_int%setup(xmhd_ML_lagrange%current_level)
w_int%u => wv; CALL w_int%setup(xmhd_ML_lagrange%current_level)
dw_int%u => wv; CALL dw_int%setup(xmhd_ML_lagrange%current_level)
ALLOCATE(j_lag(lag_fe%nce),rop(lag_fe%nce),gop(3,lag_fe%nce),rmag_trunc(lag_fe%ne,3))
rmag = 0.d0; rmag_trunc = 0.d0; rsnd = 0.d0
m_ion_loc = 2.d0*proton_mass
te_fac = 1.d0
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
CALL stitch_vel_array(rmag)
CALL stitch_vel_array(rmag_trunc)
CALL stitch_vel_array(rsnd)
CALL compare_vel_arrays(rmag_trunc,rmag,dummy1,n_full,n_diff,dummy2,dummy3)
db0_frac = n_diff
CALL b_int%delete; CALL j_int%delete; CALL db0_int%delete
CALL n_int%delete; CALL t_int%delete; CALL dn_int%delete; CALL dt_int%delete
CALL w_int%delete; CALL dw_int%delete
DEALLOCATE(j_lag,rop,gop,rmag_trunc)
END SUBROUTINE compute_indep_full_quad

END PROGRAM test_MUG_lag_ops
