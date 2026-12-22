!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Direct operator verification for Block-Schur off-diagonal coupling matrices
! (J_VB, J_VS, J_BV, J_SV) in 3-D xMHD (xmhd.F90):
!   1. Initializes via a 0-step MFNK Block-Schur LDU xmhd_run so fine monolithic J
!      is skipped and all four rectangular coupling blocks are allocated via the
!      production path (xmhd_create_coupling_mat).
!   2. Allocates monolithic J alongside the four rectangular blocks and assembles
!      all five simultaneously at two distinct nonzero states and timesteps via
!      xmhd_set_ops (with magnetic, velocity, and scalar equations active, automatic
!      scaling, and wall BCs).
!   3. Applies monolithic J to single-block nonzero vectors (only B, only S, only V)
!      and verifies matching output blocks agree with J_VB, J_VS, J_BV, J_SV products
!      to machine tolerance (< 1e-12 relative error) with nontrivial norms, and that
!      repeated xmhd_set_ops updates refresh all four rectangular matrices cleanly.
MODULE schur_coupling_fields
USE oft_base
USE fem_utils, ONLY: fem_interp
IMPLICIT NONE

TYPE, EXTENDS(fem_interp) :: coupling_smooth_field
  CHARACTER(LEN=4) :: kind = 'b0'
  REAL(r8) :: amp = 1.d0
CONTAINS
  PROCEDURE :: interp => coupling_smooth_interp
END TYPE coupling_smooth_field

CONTAINS

SUBROUTINE coupling_smooth_interp(self,cell,f,gop,val)
CLASS(coupling_smooth_field), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3),x,y,z
pt = self%mesh%log2phys(cell,f)
x = 2.d0*pi*pt(1)
y = 2.d0*pi*pt(2)
z = 2.d0*pi*pt(3)
SELECT CASE(TRIM(self%kind))
  CASE('b0')
    val(1) = self%amp*(0.6d0*SIN(y) + 0.2d0*COS(z))
    val(2) = self%amp*(0.5d0*COS(z) - 0.3d0*SIN(x))
    val(3) = self%amp*(1.d0 + 0.35d0*COS(x) + 0.15d0*SIN(y))
  CASE('v0')
    val(1) = self%amp*(0.4d0*SIN(z) + 0.2d0*COS(x))
    val(2) = self%amp*(0.5d0*COS(x) + 0.3d0*SIN(y))
    val(3) = self%amp*(0.3d0*SIN(y) - 0.25d0*COS(z))
  CASE('n0')
    val(1) = self%amp*(1.d0 + 0.25d0*SIN(x) + 0.15d0*COS(y) + 0.10d0*SIN(z))
  CASE('t0')
    val(1) = self%amp*(1.d0 + 0.20d0*COS(y) + 0.12d0*SIN(z) - 0.08d0*COS(x))
  CASE('te0')
    val(1) = self%amp*(0.9d0 + 0.18d0*SIN(x) - 0.14d0*COS(z) + 0.10d0*SIN(y))
  CASE('b1')
    val(1) = self%amp*(0.7d0*COS(y) - 0.25d0*SIN(z))
    val(2) = self%amp*(0.4d0*SIN(z) + 0.35d0*COS(x))
    val(3) = self%amp*(1.2d0 - 0.30d0*SIN(x) + 0.20d0*COS(y))
  CASE('v1')
    val(1) = self%amp*(0.55d0*COS(y) - 0.35d0*SIN(x))
    val(2) = self%amp*(0.45d0*SIN(z) + 0.40d0*COS(y))
    val(3) = self%amp*(0.65d0*COS(x) + 0.25d0*SIN(z))
  CASE('n1')
    val(1) = self%amp*(1.1d0 - 0.20d0*COS(x) + 0.18d0*SIN(y) + 0.12d0*COS(z))
  CASE('t1')
    val(1) = self%amp*(1.15d0 + 0.15d0*SIN(y) - 0.16d0*COS(z) + 0.10d0*SIN(x))
  CASE('te1')
    val(1) = self%amp*(1.05d0 - 0.17d0*COS(x) + 0.15d0*SIN(z) - 0.09d0*COS(y))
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
    CALL oft_abort('Unknown smooth field kind','coupling_smooth_interp',__FILE__)
END SELECT
END SUBROUTINE coupling_smooth_interp
END MODULE schur_coupling_fields

PROGRAM test_MUG_schur_coupling
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_mesh_type, ONLY: oft_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix, OFT_ACCESS_READ, OFT_ACCESS_WRITE
USE oft_native_la, ONLY: oft_native_vector
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_vproject, oft_lag_vgetmop, &
  oft_lag_getmop, oft_lag_project
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: h1_setup_interp
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: hcurl_setup_interp
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_setup_interp, hcurl_grad_getmop, &
  oft_hcurl_grad_project
USE xmhd, ONLY: xmhd_run, xmhd_minlev, xmhd_sub_fields, &
  xmhd_ML_hcurl, xmhd_ML_H1, xmhd_ML_hcurl_grad, xmhd_ML_H1grad, &
  xmhd_ML_lagrange, xmhd_ML_vlagrange, oft_xmhd_push, &
  oft_xmhd_create, oft_xmhd_ops, xmhd_set_ops, jac_dt, &
  ML_xmhd_rep, ML_schur_B, ML_schur_V, ML_schur_S, &
  vel_scale, den_scale, temp_scale
USE schur_coupling_fields, ONLY: coupling_smooth_field
IMPLICIT NONE

TYPE(multigrid_mesh) :: mg_mesh
CLASS(oft_mesh), POINTER :: mesh => NULL()
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_matrix), POINTER :: mop_fe => NULL()
CLASS(oft_vector), POINTER :: b_vec,v_vec,n_vec,t_vec,te_vec
CLASS(oft_vector), POINTER :: u_eval1,u_eval2,w_full,y_full,w_trial
CLASS(oft_vector), POINTER :: z_B,z_V,z_S
CLASS(oft_vector), POINTER :: y_V_ref,y_V_rect,y_B_ref,y_B_rect,y_S_ref,y_S_rect
CLASS(oft_vector), POINTER :: y_vb_prev,y_vs_prev,y_bv_prev,y_sv_prev
TYPE(xmhd_sub_fields) :: init_fields
INTEGER(i4) :: io_unit,ierr,istate,ns
INTEGER(i4) :: order = 2
INTEGER(i4) :: minlev = 2
LOGICAL :: two_temp = .FALSE.
REAL(r8) :: dt_test = 2.d-5
REAL(r8) :: b0_amp = 0.25d0
REAL(r8) :: n0_amp = 1.d20
REAL(r8) :: t0_amp = 5.d2
REAL(r8) :: v0_amp = 2.d4
REAL(r8) :: ref_norm,rel_err,chg_err
INTEGER(i4), PARAMETER :: b_full_idx(2) = (/1, 2/)
INTEGER(i4), PARAMETER :: b_sub_idx(2) = (/1, 2/)
INTEGER(i4), PARAMETER :: v_full_idx(3) = (/3, 4, 5/)
INTEGER(i4), PARAMETER :: v_sub_idx(3) = (/1, 2, 3/)
INTEGER(i4) :: s_full_idx(3),s_sub_idx(3)
LOGICAL :: ok_all
NAMELIST/test_schur_coupling_options/order,minlev,dt_test,two_temp

CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_schur_coupling_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "test_schur_coupling_options"','test_MUG_schur_coupling',__FILE__)

CALL multigrid_construct(mg_mesh)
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

! Project initial smooth fields and run 0-step MFNK Block-Schur LDU setup
CALL project_hcurl_field('b0',b0_amp,b_vec)
CALL project_vlag_field('v0',v0_amp,v_vec)
CALL project_lag_field('n0',n0_amp,n_vec)
CALL project_lag_field('t0',t0_amp,t_vec)
init_fields%B => b_vec
init_fields%V => v_vec
init_fields%Ne => n_vec
init_fields%Ti => t_vec
IF(two_temp)THEN
  CALL project_lag_field('te0',t0_amp,te_vec)
  init_fields%Te => te_vec
  ns = 3
  s_full_idx = (/6, 7, 8/)
  s_sub_idx = (/1, 2, 3/)
ELSE
  NULLIFY(te_vec)
  ns = 2
  s_full_idx(1:2) = (/6, 7/)
  s_sub_idx(1:2) = (/1, 2/)
END IF

CALL xmhd_run(init_fields)

! Verify MFNK Block-Schur skipped fine monolithic J and allocated all 4 rectangular blocks
IF(ASSOCIATED(oft_xmhd_ops%J)) &
  CALL oft_abort('Expected fine monolithic J to be skipped under MFNK Block-Schur','test_MUG_schur_coupling',__FILE__)
IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_VB)) &
  CALL oft_abort('Expected J_VB to be allocated for LDU Block-Schur','test_MUG_schur_coupling',__FILE__)
IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_VS)) &
  CALL oft_abort('Expected J_VS to be allocated for LDU Block-Schur','test_MUG_schur_coupling',__FILE__)
IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_BV)) &
  CALL oft_abort('Expected J_BV to be allocated for LDU Block-Schur','test_MUG_schur_coupling',__FILE__)
IF(.NOT.ASSOCIATED(oft_xmhd_ops%J_SV)) &
  CALL oft_abort('Expected J_SV to be allocated for LDU Block-Schur','test_MUG_schur_coupling',__FILE__)

! Allocate fine monolithic J alongside J_VB, J_VS, J_BV, J_SV so xmhd_set_ops builds all five together
CALL ML_xmhd_rep%current_level%mat_create(oft_xmhd_ops%J)

! Build two distinct scaled evaluation states u_eval1 and u_eval2
CALL oft_xmhd_create(u_eval1)
CALL pack_scaled_state(b_vec,v_vec,n_vec,t_vec,te_vec,u_eval1)
CALL b_vec%delete; CALL v_vec%delete; CALL n_vec%delete; CALL t_vec%delete
DEALLOCATE(b_vec,v_vec,n_vec,t_vec)
IF(two_temp)THEN
  CALL te_vec%delete; DEALLOCATE(te_vec)
END IF

CALL project_hcurl_field('b1',b0_amp,b_vec)
CALL project_vlag_field('v1',v0_amp,v_vec)
CALL project_lag_field('n1',n0_amp,n_vec)
CALL project_lag_field('t1',t0_amp,t_vec)
IF(two_temp)CALL project_lag_field('te1',t0_amp,te_vec)
CALL oft_xmhd_create(u_eval2)
CALL pack_scaled_state(b_vec,v_vec,n_vec,t_vec,te_vec,u_eval2)
CALL b_vec%delete; CALL v_vec%delete; CALL n_vec%delete; CALL t_vec%delete
DEALLOCATE(b_vec,v_vec,n_vec,t_vec)
IF(two_temp)THEN
  CALL te_vec%delete; DEALLOCATE(te_vec)
END IF

! Build smooth nonzero trial vectors (B, V, S) with nonzero boundary DOFs too
CALL project_hcurl_field('zb',1.d0,b_vec)
CALL project_vlag_field('zv',1.d0,v_vec)
CALL project_lag_field('zn',1.d0,n_vec)
CALL project_lag_field('zt',1.d0,t_vec)
IF(two_temp)CALL project_lag_field('zte',1.d0,te_vec)
CALL oft_xmhd_create(w_trial)
init_fields%B => b_vec
init_fields%V => v_vec
init_fields%Ne => n_vec
init_fields%Ti => t_vec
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

CALL oft_xmhd_create(w_full)
CALL oft_xmhd_create(y_full)
CALL ML_schur_V%vec_create(y_V_ref)
CALL ML_schur_V%vec_create(y_V_rect)
CALL ML_schur_B%vec_create(y_B_ref)
CALL ML_schur_B%vec_create(y_B_rect)
CALL ML_schur_S%vec_create(y_S_ref)
CALL ML_schur_S%vec_create(y_S_rect)
CALL ML_schur_V%vec_create(y_vb_prev)
CALL ML_schur_V%vec_create(y_vs_prev)
CALL ML_schur_B%vec_create(y_bv_prev)
CALL ML_schur_S%vec_create(y_sv_prev)

ok_all = .TRUE.
DO istate=1,2
  IF(istate==1)THEN
    jac_dt = dt_test
    CALL xmhd_set_ops(u_eval1)
  ELSE
    jac_dt = 2.d0*dt_test
    CALL xmhd_set_ops(u_eval2)
  END IF

  ! 1) J_VB * z_B vs V-block of J * (z_B, 0, 0)
  CALL w_full%set(0.d0)
  CALL copy_vec_blocks(z_B,b_sub_idx,w_full,b_full_idx,.TRUE.)
  CALL oft_xmhd_ops%J%apply(w_full,y_full)
  CALL copy_vec_blocks(y_full,v_full_idx,y_V_ref,v_sub_idx,.TRUE.)
  CALL oft_xmhd_ops%J_VB%apply(z_B,y_V_rect)
  CALL compare_vecs(y_V_rect,y_V_ref,ref_norm,rel_err)
  IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
    'COUPLING_JVB state=',istate,' ref=',ref_norm,' rel_err=',rel_err
  IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
  IF(istate==1)THEN
    CALL y_vb_prev%add(0.d0,1.d0,y_V_rect)
  ELSE
    CALL compare_vecs(y_V_rect,y_vb_prev,ref_norm,chg_err)
    IF(chg_err<1.d-4)ok_all=.FALSE.
  END IF

  ! 2) J_VS * z_S vs V-block of J * (0, 0, z_S)
  CALL w_full%set(0.d0)
  CALL copy_vec_blocks(z_S,s_sub_idx(1:ns),w_full,s_full_idx(1:ns),.TRUE.)
  CALL oft_xmhd_ops%J%apply(w_full,y_full)
  CALL copy_vec_blocks(y_full,v_full_idx,y_V_ref,v_sub_idx,.TRUE.)
  CALL oft_xmhd_ops%J_VS%apply(z_S,y_V_rect)
  CALL compare_vecs(y_V_rect,y_V_ref,ref_norm,rel_err)
  IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
    'COUPLING_JVS state=',istate,' ref=',ref_norm,' rel_err=',rel_err
  IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
  IF(istate==1)THEN
    CALL y_vs_prev%add(0.d0,1.d0,y_V_rect)
  ELSE
    CALL compare_vecs(y_V_rect,y_vs_prev,ref_norm,chg_err)
    IF(chg_err<1.d-4)ok_all=.FALSE.
  END IF

  ! 3) J_BV * z_V and J_SV * z_V vs B-block and S-block of J * (0, z_V, 0)
  CALL w_full%set(0.d0)
  CALL copy_vec_blocks(z_V,v_sub_idx,w_full,v_full_idx,.TRUE.)
  CALL oft_xmhd_ops%J%apply(w_full,y_full)

  CALL copy_vec_blocks(y_full,b_full_idx,y_B_ref,b_sub_idx,.TRUE.)
  CALL oft_xmhd_ops%J_BV%apply(z_V,y_B_rect)
  CALL compare_vecs(y_B_rect,y_B_ref,ref_norm,rel_err)
  IF(oft_env%head_proc)WRITE(*,'(A,I1,A,ES12.4,A,ES12.4)') &
    'COUPLING_JBV state=',istate,' ref=',ref_norm,' rel_err=',rel_err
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
    'COUPLING_JSV state=',istate,' ref=',ref_norm,' rel_err=',rel_err
  IF((ref_norm<1.d-10).OR.(rel_err>1.d-12))ok_all=.FALSE.
  IF(istate==1)THEN
    CALL y_sv_prev%add(0.d0,1.d0,y_S_rect)
  ELSE
    CALL compare_vecs(y_S_rect,y_sv_prev,ref_norm,chg_err)
    IF(chg_err<1.d-4)ok_all=.FALSE.
  END IF
END DO

IF(ok_all)THEN
  IF(oft_env%head_proc)WRITE(*,'(A)')'SCHUR_COUPLING_PASS'
ELSE
  CALL oft_abort('Block-Schur rectangular coupling verification failed','test_MUG_schur_coupling',__FILE__)
END IF
CALL oft_finalize

CONTAINS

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
CALL diff%delete
DEALLOCATE(diff)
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

SUBROUTINE project_hcurl_field(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
CLASS(oft_vector), POINTER :: rhs
TYPE(coupling_smooth_field) :: fld
NULLIFY(mop_fe)
CALL hcurl_grad_getmop(xmhd_ML_hcurl_grad%current_level,mop_fe,'none')
CALL create_cg_solver(minv)
minv%A => mop_fe
minv%its = -3
minv%atol = 1.d-12
CALL create_diag_pre(minv%pre)
CALL xmhd_ML_hcurl_grad%vec_create(out_vec)
CALL xmhd_ML_hcurl_grad%vec_create(rhs)
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL oft_hcurl_grad_project(xmhd_ML_hcurl_grad%current_level,fld,rhs)
CALL out_vec%set(0.d0)
CALL minv%apply(out_vec,rhs)
CALL rhs%delete; DEALLOCATE(rhs)
CALL minv%pre%delete; CALL minv%delete; DEALLOCATE(minv)
CALL mop_fe%delete; DEALLOCATE(mop_fe)
END SUBROUTINE project_hcurl_field

SUBROUTINE project_vlag_field(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
CLASS(oft_vector), POINTER :: rhs
TYPE(coupling_smooth_field) :: fld
NULLIFY(mop_fe)
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level,mop_fe,'none')
CALL create_cg_solver(minv)
minv%A => mop_fe
minv%its = -3
minv%atol = 1.d-12
CALL create_diag_pre(minv%pre)
CALL xmhd_ML_vlagrange%vec_create(out_vec)
CALL xmhd_ML_vlagrange%vec_create(rhs)
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,fld,rhs)
CALL out_vec%set(0.d0)
CALL minv%apply(out_vec,rhs)
CALL rhs%delete; DEALLOCATE(rhs)
CALL minv%pre%delete; CALL minv%delete; DEALLOCATE(minv)
CALL mop_fe%delete; DEALLOCATE(mop_fe)
END SUBROUTINE project_vlag_field

SUBROUTINE project_lag_field(kind,amp,out_vec)
CHARACTER(LEN=*), INTENT(in) :: kind
REAL(r8), INTENT(in) :: amp
CLASS(oft_vector), POINTER, INTENT(out) :: out_vec
CLASS(oft_vector), POINTER :: rhs
TYPE(coupling_smooth_field) :: fld
NULLIFY(mop_fe)
CALL oft_lag_getmop(xmhd_ML_lagrange%current_level,mop_fe,'none')
CALL create_cg_solver(minv)
minv%A => mop_fe
minv%its = -3
minv%atol = 1.d-12
CALL create_diag_pre(minv%pre)
CALL xmhd_ML_lagrange%vec_create(out_vec)
CALL xmhd_ML_lagrange%vec_create(rhs)
fld%mesh => mesh; fld%kind = kind; fld%amp = amp
CALL oft_lag_project(xmhd_ML_lagrange%current_level,fld,rhs)
CALL out_vec%set(0.d0)
CALL minv%apply(out_vec,rhs)
CALL rhs%delete; DEALLOCATE(rhs)
CALL minv%pre%delete; CALL minv%delete; DEALLOCATE(minv)
CALL mop_fe%delete; DEALLOCATE(mop_fe)
END SUBROUTINE project_lag_field

END PROGRAM test_MUG_schur_coupling
