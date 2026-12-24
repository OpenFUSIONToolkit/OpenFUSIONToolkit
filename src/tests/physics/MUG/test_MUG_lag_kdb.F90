!------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!------------------------------------------------------------------------------
! Independent verification of xmhd_lag divergence cleaning diffusivity floor
! k_db_eff = MAX(k_db, eta) when k_db > 0 (0 when k_db <= 0):
!   1. Direct coefficient checks of xmhd_k_db_eval against an explicit expected table.
!   2. Manufactured curl-free, nonzero-divergence field B = (x(1-x), y(1-y), z(1-z))
!      on a two-region unit box (region 1 = plasma, region 2 = solid): isolates the
!      cleaning contribution in both residual (oft_xmhd_ops%A) and Jacobian
!      (oft_xmhd_ops%J) by subtracting the disabled (k_db = 0) operator, and verifies
!      interior plasma and solid DOFs independently against a direct quadrature of
!      dt * int kappa_exp * (div psi) * (div B) dV (without calling xmhd_k_db_eval).
!   3. Confirms a constant-k_db formula disagrees by orders of magnitude where eta > k_db.
!------------------------------------------------------------------------------
MODULE lag_kdb_fields
USE oft_base
USE fem_utils, ONLY: fem_interp
IMPLICIT NONE

TYPE, EXTENDS(fem_interp) :: div_only_bfield
CONTAINS
  PROCEDURE :: interp => div_only_b_interp
END TYPE div_only_bfield

CONTAINS

SUBROUTINE div_only_b_interp(self,cell,f,gop,val)
CLASS(div_only_bfield), INTENT(inout) :: self
INTEGER(i4), INTENT(in) :: cell
REAL(r8), INTENT(in) :: f(:)
REAL(r8), INTENT(in) :: gop(3,4)
REAL(r8), INTENT(out) :: val(:)
REAL(r8) :: pt(3)
pt = self%mesh%log2phys(cell,f)
val(1) = pt(1)*(1.d0 - pt(1))
val(2) = pt(2)*(1.d0 - pt(2))
val(3) = pt(3)*(1.d0 - pt(3))
END SUBROUTINE div_only_b_interp
END MODULE lag_kdb_fields

PROGRAM test_MUG_lag_kdb
USE oft_base
USE oft_quadrature, ONLY: oft_quad_type
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_mesh_type, ONLY: oft_mesh
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_fem, oft_3D_lagrange_cast, oft_lag_geval_all
USE oft_lag_operators, ONLY: lag_setup_interp, oft_lag_vgetmop, oft_lag_vproject
USE xmhd_lag, ONLY: xmhd_run, xmhd_minlev, xmhd_sub_fields, xmhd_ML_lagrange, &
  xmhd_ML_vlagrange, oft_xmhd_push, oft_xmhd_create, oft_xmhd_ops, xmhd_set_ops, &
  jac_dt, k_db, xmhd_k_db_eval
USE lag_kdb_fields, ONLY: div_only_bfield
IMPLICIT NONE

TYPE(multigrid_mesh) :: mg_mesh
CLASS(oft_mesh), POINTER :: mesh => NULL()
CLASS(oft_scalar_fem), POINTER :: lag_rep => NULL()
TYPE(oft_quad_type), POINTER :: quad => NULL()
TYPE(xmhd_sub_fields) :: init_fields
TYPE(div_only_bfield) :: b_interp
CLASS(oft_vector), POINTER :: b_vec => NULL(), v_vec => NULL(), n_vec => NULL(), t_vec => NULL()
CLASS(oft_vector), POINTER :: u_state => NULL(), u_b => NULL(), b_rhs => NULL()
CLASS(oft_vector), POINTER :: r_kdb => NULL(), r_zero => NULL(), j_kdb => NULL(), j_zero => NULL()
CLASS(oft_solver), POINTER :: minv => NULL()
CLASS(oft_matrix), POINTER :: mop => NULL()
REAL(r8), POINTER, DIMENSION(:) :: tmp => NULL()
REAL(r8), ALLOCATABLE :: lag_gop(:,:), ref_floor(:,:), ref_const(:,:)
REAL(r8), ALLOCATABLE :: r_diff(:,:), j_diff(:,:)
INTEGER(i4), ALLOCATABLE :: j_lag(:), node_reg(:)
LOGICAL, ALLOCATABLE :: node_reg1(:), node_reg2(:)
REAL(r8) :: goptmp(3,4), vol, det, pt(3), divb, eta_cell, kappa_exp
REAL(r8) :: err_r_all, err_j_all, err_r_p, err_j_p, err_r_s, err_j_s
REAL(r8) :: const_err_p, const_err_s, ref_norm_p, ref_norm_s, ref_norm_all, ref_norm_const
INTEGER(i4) :: i, m, jr, li, ierr, io_unit
!---Namelist options
INTEGER(i4) :: order = 2
REAL(r8) :: k_test = 1.d0
REAL(r8) :: eta_plasma = 0.1d0
REAL(r8) :: eta_solid = 1.d4
REAL(r8) :: dt_test = 1.d-5
NAMELIST/test_kdb_options/order,k_test,eta_plasma,eta_solid,dt_test

CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_kdb_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(oft_env%nprocs/=1)CALL oft_abort('test_MUG_lag_kdb requires serial execution (nprocs=1)', &
  'test_MUG_lag_kdb',__FILE__)

!------------------------------------------------------------------------------
! Part 1: Direct coefficient table checks (independent expected values)
!------------------------------------------------------------------------------
CALL check_kdb_coeff(-1.d0, 10.d0,  0.d0)
CALL check_kdb_coeff( 0.d0, 10.d0,  0.d0)
CALL check_kdb_coeff( 1.d0, 0.1d0,  1.d0)
CALL check_kdb_coeff( 1.d0, 10.d0, 10.d0)
CALL check_kdb_coeff( 1.d0, 1.d5,  1.d5)

!------------------------------------------------------------------------------
! Part 2: Setup two-region unit box mesh and Lagrange FE spaces
!------------------------------------------------------------------------------
CALL multigrid_construct(mg_mesh)
ALLOCATE(xmhd_ML_lagrange,xmhd_ML_vlagrange)
CALL oft_lag_setup(mg_mesh,order,xmhd_ML_lagrange,ML_vlag_obj=xmhd_ML_vlagrange)
CALL lag_setup_interp(xmhd_ML_lagrange)
xmhd_minlev = xmhd_ML_lagrange%nlevels

! Project curl-free, nonzero-divergence quadratic field B = (x(1-x), y(1-y), z(1-z))
CALL xmhd_ML_vlagrange%vec_create(b_vec)
CALL xmhd_ML_vlagrange%vec_create(b_rhs)
CALL oft_lag_vgetmop(xmhd_ML_vlagrange%current_level,mop,"none")
CALL create_cg_solver(minv)
minv%A => mop
minv%its = -3
minv%atol = 0.d0
minv%rtol = 1.d-13
CALL create_diag_pre(minv%pre)
b_interp%mesh => mg_mesh%mesh
CALL oft_lag_vproject(xmhd_ML_lagrange%current_level,b_interp,b_rhs)
CALL b_vec%set(0.d0)
CALL minv%apply(b_vec,b_rhs)
CALL minv%pre%delete; DEALLOCATE(minv%pre)
CALL minv%delete; DEALLOCATE(minv)
CALL mop%delete; DEALLOCATE(mop)
CALL b_rhs%delete; DEALLOCATE(b_rhs)

! Initialize uniform V=0, Ne=1e19, Ti=10 and run 0-step xmhd_run to populate oft_xmhd_ops
CALL xmhd_ML_vlagrange%vec_create(v_vec)
CALL xmhd_ML_lagrange%vec_create(n_vec)
CALL xmhd_ML_lagrange%vec_create(t_vec)
CALL v_vec%set(0.d0)
CALL n_vec%set(1.d19)
CALL t_vec%set(10.d0)
init_fields%B => b_vec
init_fields%V => v_vec
init_fields%Ne => n_vec
init_fields%Ti => t_vec
CALL xmhd_run(init_fields)

IF(.NOT.ASSOCIATED(oft_xmhd_ops%J)) &
  CALL oft_abort('Expected monolithic Jacobian J to be allocated','test_MUG_lag_kdb',__FILE__)

! Build composite state u_state (with B, V=0, N=1, T=1) and B-only trial vector u_b
CALL oft_xmhd_create(u_state)
CALL v_vec%set(0.d0)
CALL n_vec%set(1.d0)
CALL t_vec%set(1.d0)
CALL oft_xmhd_push(init_fields,u_state)

CALL oft_xmhd_create(u_b)
CALL u_b%set(0.d0)
ALLOCATE(tmp(xmhd_ML_lagrange%current_level%ne))
DO li=1,3
  CALL b_vec%get_local(tmp,li)
  CALL u_b%restore_local(tmp,li)
END DO
DEALLOCATE(tmp)

! Isolate cleaning contribution in residual and Jacobian by subtracting k_db = 0
CALL oft_xmhd_create(r_kdb)
CALL oft_xmhd_create(r_zero)
CALL oft_xmhd_create(j_kdb)
CALL oft_xmhd_create(j_zero)

NULLIFY(oft_xmhd_ops%A%up)
oft_xmhd_ops%A%dt = dt_test
jac_dt = dt_test

k_db = k_test
CALL oft_xmhd_ops%A%apply(u_state,r_kdb)
CALL xmhd_set_ops(u_state)
CALL oft_xmhd_ops%J%apply(u_b,j_kdb)

k_db = 0.d0
CALL oft_xmhd_ops%A%apply(u_state,r_zero)
CALL xmhd_set_ops(u_state)
CALL oft_xmhd_ops%J%apply(u_b,j_zero)

!------------------------------------------------------------------------------
! Part 3: Independent quadrature of dt * int kappa_exp * (div psi) * (div B) dV
!------------------------------------------------------------------------------
IF(.NOT.oft_3D_lagrange_cast(lag_rep,xmhd_ML_lagrange%current_level)) &
  CALL oft_abort('Failed to cast Lagrange FE space','test_MUG_lag_kdb',__FILE__)
mesh => lag_rep%mesh
quad => lag_rep%quad

ALLOCATE(j_lag(lag_rep%nce),lag_gop(3,lag_rep%nce))
ALLOCATE(ref_floor(lag_rep%ne,3),ref_const(lag_rep%ne,3))
ALLOCATE(r_diff(lag_rep%ne,3),j_diff(lag_rep%ne,3))
ALLOCATE(node_reg1(lag_rep%ne),node_reg2(lag_rep%ne),node_reg(lag_rep%ne))
ref_floor = 0.d0
ref_const = 0.d0
node_reg1 = .FALSE.
node_reg2 = .FALSE.

DO i=1,mesh%nc
  CALL lag_rep%ncdofs(i,j_lag)
  IF(mesh%reg(i)==2)THEN
    eta_cell = eta_solid
    node_reg2(j_lag) = .TRUE.
  ELSE
    eta_cell = eta_plasma
    node_reg1(j_lag) = .TRUE.
  END IF
  kappa_exp = MAX(k_test,eta_cell)
  DO m=1,quad%np
    CALL mesh%jacobian(i,quad%pts(:,m),goptmp,vol)
    det = vol*quad%wts(m)
    pt = mesh%log2phys(i,quad%pts(:,m))
    divb = 3.d0 - 2.d0*(pt(1) + pt(2) + pt(3))
    CALL oft_lag_geval_all(lag_rep,i,quad%pts(:,m),lag_gop,goptmp)
    DO jr=1,lag_rep%nce
      ref_floor(j_lag(jr),:) = ref_floor(j_lag(jr),:) + lag_gop(:,jr)*divb*kappa_exp*dt_test*det
      ref_const(j_lag(jr),:) = ref_const(j_lag(jr),:) + lag_gop(:,jr)*divb*k_test*dt_test*det
    END DO
  END DO
END DO

! Classify strictly interior plasma nodes (1), strictly interior solid nodes (2),
! interface interior nodes (3), and boundary nodes (0)
node_reg = 0
DO i=1,lag_rep%ne
  IF(oft_xmhd_ops%b_bc_type(i)/=0)CYCLE
  IF(node_reg1(i).AND.(.NOT.node_reg2(i)))THEN
    node_reg(i) = 1
  ELSE IF(node_reg2(i).AND.(.NOT.node_reg1(i)))THEN
    node_reg(i) = 2
  ELSE IF(node_reg1(i).AND.node_reg2(i))THEN
    node_reg(i) = 3
  END IF
END DO
IF(COUNT(node_reg==1)==0)CALL oft_abort('No strictly interior plasma nodes found','test_MUG_lag_kdb',__FILE__)
IF(COUNT(node_reg==2)==0)CALL oft_abort('No strictly interior solid nodes found','test_MUG_lag_kdb',__FILE__)

! Extract B-block differences on local DOFs
CALL r_kdb%add(1.d0,-1.d0,r_zero)
CALL j_kdb%add(1.d0,-1.d0,j_zero)
ALLOCATE(tmp(lag_rep%ne))
DO li=1,3
  CALL r_kdb%get_local(tmp,li)
  r_diff(:,li) = tmp
  CALL j_kdb%get_local(tmp,li)
  j_diff(:,li) = tmp
END DO
DEALLOCATE(tmp)

! Verify residual and Jacobian cleaning terms on all interior nodes, plasma interior, and solid interior
CALL region_rel_err(r_diff,ref_floor,node_reg,-1,err_r_all,ref_norm_all)
CALL region_rel_err(j_diff,ref_floor,node_reg,-1,err_j_all,ref_norm_all)
CALL region_rel_err(r_diff,ref_floor,node_reg, 1,err_r_p,ref_norm_p)
CALL region_rel_err(j_diff,ref_floor,node_reg, 1,err_j_p,ref_norm_p)
CALL region_rel_err(r_diff,ref_floor,node_reg, 2,err_r_s,ref_norm_s)
CALL region_rel_err(j_diff,ref_floor,node_reg, 2,err_j_s,ref_norm_s)
CALL region_rel_err(r_diff,ref_const,node_reg, 1,const_err_p,ref_norm_const)
CALL region_rel_err(r_diff,ref_const,node_reg, 2,const_err_s,ref_norm_const)

WRITE(*,'(A,2ES12.4)')'  All interior rel err (res, jac)    = ',err_r_all,err_j_all
WRITE(*,'(A,2ES12.4)')'  Plasma interior rel err (res, jac) = ',err_r_p,err_j_p
WRITE(*,'(A,2ES12.4)')'  Solid interior rel err (res, jac)  = ',err_r_s,err_j_s
WRITE(*,'(A,2ES12.4)')'  Constant-k_db discrepancy (p, s)   = ',const_err_p,const_err_s

IF(ref_norm_p<=1.d-14.OR.ref_norm_s<=1.d-14) &
  CALL oft_abort('Degenerate reference norm in manufactured grad-div test','test_MUG_lag_kdb',__FILE__)
IF(MAX(err_r_all,err_j_all,err_r_p,err_j_p,err_r_s,err_j_s)>1.d-10) &
  CALL oft_abort('Manufactured grad-div operator mismatch vs independent MAX(k_db, eta) reference', &
    'test_MUG_lag_kdb',__FILE__)
IF(eta_solid>10.d0*k_test.AND.const_err_s<0.9d0) &
  CALL oft_abort('Constant-k_db regression check failed on high-eta solid region','test_MUG_lag_kdb',__FILE__)
IF(eta_plasma>2.d0*k_test.AND.const_err_p<0.5d0) &
  CALL oft_abort('Constant-k_db regression check failed on high-eta plasma region','test_MUG_lag_kdb',__FILE__)
IF(eta_plasma<=k_test.AND.const_err_p>1.d-10) &
  CALL oft_abort('Expected plasma region with eta <= k_db to match constant k_db','test_MUG_lag_kdb',__FILE__)

WRITE(*,'(A)')'LAG_KDB_VERIFY_PASS'

! Cleanup
CALL r_kdb%delete; CALL r_zero%delete; CALL j_kdb%delete; CALL j_zero%delete
CALL u_state%delete; CALL u_b%delete
CALL b_vec%delete; CALL v_vec%delete; CALL n_vec%delete; CALL t_vec%delete
DEALLOCATE(r_kdb,r_zero,j_kdb,j_zero,u_state,u_b,b_vec,v_vec,n_vec,t_vec)
DEALLOCATE(j_lag,lag_gop,ref_floor,ref_const,r_diff,j_diff,node_reg1,node_reg2,node_reg)
CALL oft_finalize

CONTAINS

SUBROUTINE check_kdb_coeff(k_in,eta_in,expected)
REAL(r8), INTENT(in) :: k_in,eta_in,expected
REAL(r8) :: got
k_db = k_in
got = xmhd_k_db_eval(eta_in)
IF(ABS(got - expected)>1.d-14*MAX(1.d0,ABS(expected)))THEN
  WRITE(*,'(A,3ES14.6)')'check_kdb_coeff mismatch (k_in, eta_in, expected): ',k_in,eta_in,expected
  WRITE(*,'(A,ES14.6)') '  got = ',got
  CALL oft_abort('Direct xmhd_k_db_eval coefficient check failed','check_kdb_coeff',__FILE__)
END IF
END SUBROUTINE check_kdb_coeff

SUBROUTINE region_rel_err(a_vec,ref_vec,reg_mask,target_reg,rel_err,ref_norm)
REAL(r8), INTENT(in) :: a_vec(:,:),ref_vec(:,:)
INTEGER(i4), INTENT(in) :: reg_mask(:),target_reg
REAL(r8), INTENT(out) :: rel_err,ref_norm
REAL(r8) :: diff_sq,ref_sq
INTEGER(i4) :: k
diff_sq = 0.d0
ref_sq = 0.d0
DO k=1,SIZE(reg_mask)
  IF(target_reg<0)THEN
    IF(reg_mask(k)<=0)CYCLE
  ELSE
    IF(reg_mask(k)/=target_reg)CYCLE
  END IF
  diff_sq = diff_sq + SUM((a_vec(k,:) - ref_vec(k,:))**2)
  ref_sq = ref_sq + SUM(ref_vec(k,:)**2)
END DO
ref_norm = SQRT(ref_sq)
IF(ref_norm>0.d0)THEN
  rel_err = SQRT(diff_sq)/ref_norm
ELSE
  rel_err = SQRT(diff_sq)
END IF
END SUBROUTINE region_rel_err

END PROGRAM test_MUG_lag_kdb
