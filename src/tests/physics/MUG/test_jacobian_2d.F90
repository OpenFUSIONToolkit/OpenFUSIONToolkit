!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_jacobian_2d.F90
!
!> Regression test for the 2D xMHD module. The approximate Jacobian assembled by
!! build_approx_jacobian_comp (or _incomp) is compared with a central finite-difference derivative of the
!! nonlinear residual about a pseudo-random state, one field (column block) at a time.
!! The relative error of every row block is printed and the largest is reported. The Jacobian is then rebuilt
!! without collapsing rows of fixed DOFs, which must give the same products, and then several times with
!! different pressure BCs, which must not create new graphs. Finally, the simulation is deleted and set up
!! again, which must release all matrices.
!!
!! If `check_abort=T` a nonlinear run is started instead, so that the input checks made by
!! run_simulation can be tested. If `check_plot=T` the plotting routine is called instead, which
!! is used to test plotting when no restart files (and so no saved background fields) exist.
!!
!! @ingroup testing
!------------------------------------------------------------------------------
PROGRAM test_jacobian_2d
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite, ieee_value, ieee_quiet_nan
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct_surf
USE oft_la_base, ONLY: oft_vector, oft_graph_ptr
USE oft_native_la, ONLY: native_pattern_live
USE fem_composite, ONLY: fem_graph_create, fem_graph_destroy
USE mhd_utils, ONLY: proton_mass
USE xmhd_2d
IMPLICIT NONE
INTEGER(i4) :: io_unit,ierr,i,ir,ic
REAL(r8) :: rel_err,max_err,diff_norm,fd_norm,jw_norm,f0_norm
REAL(r8), POINTER, DIMENSION(:) :: vals,vals2
REAL(r8) :: scale(7),offset(7)
LOGICAL, CONTIGUOUS, POINTER, DIMENSION(:) :: T_bc_orig,T_bc_new
TYPE(oft_xmhd_2d_sim) :: mhd_sim
TYPE(multigrid_mesh) :: mg_mesh
CLASS(oft_vector), POINTER :: u,w,up,um,fp,fm,jw,f0
!---Runtime options
INTEGER(i4) :: order = 2
LOGICAL :: cyl = .FALSE.
LOGICAL :: incomp = .FALSE.
LOGICAL :: check_abort = .FALSE.
LOGICAL :: check_plot = .FALSE.
REAL(r8) :: b0(3) = 0.d0
REAL(r8) :: dt = 1.d-5
REAL(r8) :: fd_eps = 1.d-6
NAMELIST/xmhd_jac_options/order,cyl,incomp,check_abort,check_plot,b0,dt,fd_eps
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,xmhd_jac_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "xmhd_jac_options" from input file','test_jacobian_2d',__FILE__)
!---------------------------------------------------------------------------
! Setup grid and simulation
!---------------------------------------------------------------------------
CALL multigrid_construct_surf(mg_mesh)
mhd_sim%cyl_flag=cyl
mhd_sim%incomp=incomp
CALL mhd_sim%setup(mg_mesh,order)
mhd_sim%chi=1.d3
mhd_sim%nu=1.d3
mhd_sim%D_diff=1.d2
mhd_sim%gamma=5.d0/3.d0
mhd_sim%eta(:,1)=50.d0
mhd_sim%eta(:,2)=80.d0
mhd_sim%den_scale=1.d19
mhd_sim%B_0=b0
mhd_sim%g_accel=1.d8 ! Constant source: must not change the Jacobian
mhd_sim%dt=dt
!---------------------------------------------------------------------------
! Pseudo-random state (n, V, T or p, psi, B_y) and vacuum flux
!---------------------------------------------------------------------------
offset=[1.d0, 0.d0, 0.d0, 0.d0, 10.d0, 0.d0, 1.d-2]
scale=[0.3d0, 1.d4, 1.d4, 1.d4, 3.d0, 1.d-3, 3.d-3]
IF(incomp)THEN
  offset(5)=0.d0
  scale(5)=1.d2
END IF
CALL mhd_sim%fe_rep%vec_create(u)
CALL mhd_sim%fe_rep%vec_create(w)
CALL mhd_sim%fe_rep%vec_create(up)
CALL mhd_sim%fe_rep%vec_create(um)
CALL mhd_sim%fe_rep%vec_create(fp)
CALL mhd_sim%fe_rep%vec_create(fm)
CALL mhd_sim%fe_rep%vec_create(jw)
CALL mhd_sim%fe_rep%vec_create(f0)
DO ic=1,7
  NULLIFY(vals)
  CALL u%get_local(vals,ic)
  DO i=1,SIZE(vals)
    vals(i)=offset(ic)+scale(ic)*(pseudo_rand(i,ic)-0.5d0)
  END DO
  CALL u%restore_local(vals,ic)
  DEALLOCATE(vals)
END DO
NULLIFY(vals)
CALL mhd_sim%psi_vac%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=1.d-3*(pseudo_rand(i,8)-0.5d0)
END DO
CALL mhd_sim%psi_vac%restore_local(vals)
DEALLOCATE(vals)
!---------------------------------------------------------------------------
! Optionally test input checks
!---------------------------------------------------------------------------
IF(check_abort)THEN
  CALL mhd_sim%u%add(0.d0,1.d0,u)
  mhd_sim%nsteps=1
  CALL mhd_sim%run_simulation()
  CALL oft_finalize
END IF
IF(check_plot)THEN
  CALL xmhd_2d_plot(mhd_sim)
  WRITE(*,'(A)')'PLOT_DONE'
  CALL oft_finalize
END IF
!---------------------------------------------------------------------------
! Compare Jacobian with finite-difference derivative of the residual
!---------------------------------------------------------------------------
mhd_sim%jac_dt=dt
mhd_sim%nlfun%dt=dt
IF(incomp)THEN
  CALL build_approx_jacobian_incomp(mhd_sim,u)
ELSE
  CALL build_approx_jacobian_comp(mhd_sim,u)
END IF
CALL mhd_sim%nlfun%apply(u,f0)
max_err=0.d0
DO ic=1,7
  !---Perturbation in field ic only
  CALL w%set(0.d0)
  NULLIFY(vals)
  CALL w%get_local(vals,ic)
  DO i=1,SIZE(vals)
    vals(i)=scale(ic)*(pseudo_rand(i,10+ic)-0.5d0)
  END DO
  CALL w%restore_local(vals,ic)
  DEALLOCATE(vals)
  !---Central difference of the residual
  CALL up%add(0.d0,1.d0,u)
  CALL up%add(1.d0,fd_eps,w)
  CALL um%add(0.d0,1.d0,u)
  CALL um%add(1.d0,-fd_eps,w)
  CALL mhd_sim%nlfun%apply(up,fp)
  CALL mhd_sim%nlfun%apply(um,fm)
  CALL fp%add(1.d0,-1.d0,fm)
  CALL fp%scale(1.d0/(2.d0*fd_eps))
  !---Jacobian product
  CALL mhd_sim%jacobian%apply(w,jw)
  !---Compare each row block
  DO ir=1,7
    NULLIFY(vals,vals2)
    CALL fp%get_local(vals,ir)
    CALL jw%get_local(vals2,ir)
    fd_norm=SQRT(SUM(vals**2))
    jw_norm=SQRT(SUM(vals2**2))
    diff_norm=SQRT(SUM((vals-vals2)**2))
    DEALLOCATE(vals,vals2)
    NULLIFY(vals)
    CALL f0%get_local(vals,ir)
    f0_norm=SQRT(SUM(vals**2))
    DEALLOCATE(vals)
    ! The floor on the denominator excludes finite-difference round-off in blocks that are (nearly) zero
    rel_err=diff_norm/(fd_norm+jw_norm+1.d-3*f0_norm+TINY(1.d0))
    WRITE(*,'(A,I2,A,I2,A,ES12.4)')'  Block (',ir,',',ic,') relative difference = ',rel_err
    IF(.NOT.ieee_is_finite(rel_err))CALL oft_abort('Invalid relative difference','test_jacobian_2d',__FILE__)
    max_err=MAX(max_err,rel_err)
  END DO
END DO
WRITE(*,'(A,ES12.4)')'MAX_REL_DIFF = ',max_err
!---------------------------------------------------------------------------
! Compare with Jacobian that stores all entries in rows of fixed DOFs
!---------------------------------------------------------------------------
NULLIFY(vals)
CALL w%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=pseudo_rand(i,20)-0.5d0
END DO
CALL w%restore_local(vals)
DEALLOCATE(vals)
CALL mhd_sim%jacobian%apply(w,jw)
CALL jac_product(.FALSE.,f0)
WRITE(*,'(A,ES12.4)')'COLLAPSE_REL_DIFF = ',rel_diff(f0,jw)
!---------------------------------------------------------------------------
! Rebuild with one pressure BC changed and then restored
!---------------------------------------------------------------------------
CALL jac_product(.TRUE.,fp)
max_err=rel_diff(f0,fp)
T_bc_orig=>mhd_sim%T_bc ! Default flags can be shared with other fields, so change a copy
ALLOCATE(T_bc_new(SIZE(T_bc_orig)))
T_bc_new=T_bc_orig
i=SIZE(T_bc_new)
T_bc_new(i)=.NOT.T_bc_new(i)
mhd_sim%T_bc=>T_bc_new
CALL jac_product(.TRUE.,fp)
CALL jac_product(.FALSE.,fm)
max_err=MAX(max_err,rel_diff(fm,fp))
CALL check_changed_row(f0,fm,5,i)
mhd_sim%T_bc=>T_bc_orig
DEALLOCATE(T_bc_new)
CALL jac_product(.TRUE.,fp)
max_err=MAX(max_err,rel_diff(f0,fp))
WRITE(*,'(A,ES12.4)')'REBUILD_REL_DIFF = ',max_err
CALL check_graphs()
CALL check_finite()
CALL check_delete()
CALL oft_finalize
CONTAINS
! Recreate and assemble the Jacobian, with or without collapsed rows, and apply it to `w`
SUBROUTINE jac_product(collapse,res)
LOGICAL, INTENT(in) :: collapse
CLASS(oft_vector), INTENT(inout) :: res
mhd_sim%collapse_bc=collapse
CALL mhd_sim%setup_jacobian()
IF(incomp)THEN
  CALL build_approx_jacobian_incomp(mhd_sim,u)
ELSE
  CALL build_approx_jacobian_comp(mhd_sim,u)
END IF
! NVHPC workaround: not the generic `apply`, which nvfortran (26.9) fails to compile here ("Empty generic procedure")
CALL mhd_sim%jacobian%apply_real(w,res)
END SUBROUTINE jac_product
! Largest difference between two vectors, relative to the largest value in the first
FUNCTION rel_diff(ref,vec) RESULT(diff)
CLASS(oft_vector), INTENT(inout) :: ref,vec
REAL(r8) :: diff,ref_norm
IF(.NOT.(all_finite(ref).AND.all_finite(vec)))CALL oft_abort('Vector is not finite','test_jacobian_2d',__FILE__)
ref_norm=ref%norm(3)
IF(.NOT.(ieee_is_finite(ref_norm).AND.(ref_norm>0.d0)))CALL oft_abort('Invalid reference norm', &
  'test_jacobian_2d',__FILE__)
CALL up%add(0.d0,1.d0,ref)
CALL up%add(1.d0,-1.d0,vec)
diff=up%norm(3)/ref_norm
IF(.NOT.ieee_is_finite(diff))CALL oft_abort('Invalid relative difference','test_jacobian_2d',__FILE__)
END FUNCTION rel_diff
! Are all values finite? (norms can skip single NaN values)
FUNCTION all_finite(vec) RESULT(valid)
CLASS(oft_vector), INTENT(inout) :: vec
LOGICAL :: valid
REAL(r8), POINTER, DIMENSION(:) :: tmp
NULLIFY(tmp)
CALL vec%get_local(tmp)
valid=ALL(ieee_is_finite(tmp))
DEALLOCATE(tmp)
END FUNCTION all_finite
! Check that a single NaN is detected
SUBROUTINE check_finite()
REAL(r8), POINTER, DIMENSION(:) :: tmp
IF(.NOT.all_finite(fp))CALL oft_abort('Finite vector rejected','test_jacobian_2d',__FILE__)
NULLIFY(tmp)
CALL fp%get_local(tmp)
tmp(SIZE(tmp)/2)=ieee_value(1.d0,ieee_quiet_nan)
CALL fp%restore_local(tmp)
DEALLOCATE(tmp)
IF(all_finite(fp))CALL oft_abort('NaN not detected','test_jacobian_2d',__FILE__)
END SUBROUTINE check_finite
! Check that deleting the simulation releases all matrices, and that it can then be set up again
SUBROUTINE check_delete()
INTEGER(i4) :: k
CALL u%delete()
CALL w%delete()
CALL up%delete()
CALL um%delete()
CALL fp%delete()
CALL fm%delete()
CALL jw%delete()
CALL f0%delete()
DEALLOCATE(u,w,up,um,fp,fm,jw,f0)
DO k=1,2
  CALL mhd_sim%delete()
  IF(native_pattern_live/=0)CALL oft_abort('Matrices not released','test_jacobian_2d',__FILE__)
  IF(ASSOCIATED(mhd_sim%fe_rep).OR.ASSOCIATED(oft_blagrange).OR.ASSOCIATED(mhd_sim%psi_bc)) &
    CALL oft_abort('Simulation not reset','test_jacobian_2d',__FILE__)
  IF(k==2)EXIT
  CALL mhd_sim%setup(mg_mesh,order)
  CALL mhd_sim%setup_jacobian()
END DO
END SUBROUTINE check_delete
! Check that only one row (`irow` of field `ifield`) differs between two vectors
SUBROUTINE check_changed_row(ref,vec,ifield,irow)
CLASS(oft_vector), INTENT(inout) :: ref,vec
INTEGER(i4), INTENT(in) :: ifield,irow
INTEGER(i4) :: k
REAL(r8), POINTER, DIMENSION(:) :: v1,v2
LOGICAL, ALLOCATABLE, DIMENSION(:) :: changed
DO k=1,7
  NULLIFY(v1,v2)
  CALL ref%get_local(v1,k)
  CALL vec%get_local(v2,k)
  ALLOCATE(changed(SIZE(v1)))
  changed=.NOT.(ABS(v1-v2)<=1.d-12*MAXVAL(ABS(v1)))
  IF(k==ifield)THEN
    IF(.NOT.changed(irow))CALL oft_abort('Changed BC has no effect','test_jacobian_2d',__FILE__)
    changed(irow)=.FALSE.
  END IF
  IF(ANY(changed))CALL oft_abort('Changed BC affects other rows','test_jacobian_2d',__FILE__)
  DEALLOCATE(v1,v2,changed)
END DO
END SUBROUTINE check_changed_row
! Check that new matrices reuse the graphs of the FE representation, with and without collapsed rows
SUBROUTINE check_graphs()
INTEGER(i4) :: k,pass,nref,nnew,nmixed
TYPE(oft_1d_logical) :: bc_flags(7)
TYPE(oft_graph_ptr), ALLOCATABLE :: graphs(:,:),ref(:),new(:)
CALL mhd_sim%get_bc_flags(bc_flags)
CALL fem_graph_create(mhd_sim%fe_rep,graphs,ref,nref)
nmixed=COUNT([(ref(k)%g%nr/=ref(k)%g%nc,k=1,nref)])
IF(incomp.NEQV.(nmixed>0))CALL oft_abort('Unexpected mixed graphs','test_jacobian_2d',__FILE__)
DO pass=1,2
  IF(pass==1)THEN
    CALL fem_graph_create(mhd_sim%fe_rep,graphs,new,nnew)
  ELSE
    CALL fem_graph_create(mhd_sim%fe_rep,graphs,new,nnew,row_flags=bc_flags)
  END IF
  DO k=1,nref ! Collapsed graphs, if any, follow the full graphs
    IF(.NOT.(ASSOCIATED(new(k)%g%kr,ref(k)%g%kr).AND.ASSOCIATED(new(k)%g%lc,ref(k)%g%lc))) &
      CALL oft_abort('Graph not reused','test_jacobian_2d',__FILE__)
  END DO
  CALL fem_graph_destroy(new,nnew)
END DO
CALL fem_graph_destroy(ref,nref)
END SUBROUTINE check_graphs
!> Deterministic pseudo-random number in [0,1) for index i and stream k
FUNCTION pseudo_rand(i,k) RESULT(val)
INTEGER(i4), INTENT(in) :: i !< Index
INTEGER(i4), INTENT(in) :: k !< Stream
REAL(r8) :: val
val=MODULO(SIN(REAL(i,8)*12.9898d0+REAL(k,8)*78.233d0)*43758.5453d0,1.d0)
END FUNCTION pseudo_rand
END PROGRAM test_jacobian_2d
