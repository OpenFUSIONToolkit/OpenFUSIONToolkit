!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Test program for xmhd_si_ops: verifies negative gp0 clamping, curved-B0
! Q(alpha*B0)=0 gauge invariance (requiring -(v.grad)B0), symmetry and positive
! semidefiniteness of full=.FALSE., and matrix-flux equivalence for full=.FALSE./.TRUE.
PROGRAM test_MUG_si_ops
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE oft_la_base, ONLY: oft_local_mat
USE oft_lag_basis, ONLY: oft_lag_setup, oft_scalar_fem, oft_3D_lagrange_cast, &
  oft_lag_eval_all, oft_lag_geval_all, oft_lag_npos
USE fem_base, ONLY: oft_ml_fem_type
USE mhd_utils, ONLY: proton_mass, elec_charge
USE xmhd_si_ops, ONLY: xmhd_si_coeffs, xmhd_si_local, xmhd_si_flux
IMPLICIT NONE
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_lagrange
CLASS(oft_scalar_fem), POINTER :: lag_rep
TYPE(oft_local_mat) :: mtmp_prin(3,3),mtmp_full(3,3)
INTEGER(i4) :: i,m,jr,jc,vi,vj,nce,io_unit
INTEGER(i4), ALLOCATABLE :: j_lag(:)
REAL(r8) :: det,vol,goptmp(3,4),pt(3),floc(4),ca,cs,gp0,dp0(3)
REAL(r8) :: B0(3),dB0(3,3),J0(3),V_loc(3),dV_loc(3,3),fvec(3),fmat(3,3)
REAL(r8) :: err_par_mat,err_par_flux,err_sym,err_flux_prin,err_flux_full
REAL(r8) :: norm_k,norm_vpar,norm_kv,quad_form,min_quad
REAL(r8), ALLOCATABLE :: rop(:),gop(:,:),gopt(:,:)
REAL(r8), ALLOCATABLE :: vpar_cell(:,:),vgen_cell(:,:)
REAL(r8), ALLOCATABLE :: kv_par(:,:),rf_par(:,:),kv_gen(:,:),rf_gen(:,:)
REAL(r8), PARAMETER :: alpha_par = 2.5d0
!------------------------------------------------------------------------------
! Initialize OFT environment and build quadratic Lagrange mesh on cube
!------------------------------------------------------------------------------
CALL oft_init
CALL multigrid_construct(mg_mesh)
CALL oft_lag_setup(mg_mesh,2,ML_lagrange,minlev=1)
IF(.NOT.oft_3D_lagrange_cast(lag_rep,ML_lagrange%current_level)) &
  CALL oft_abort("Invalid Lagrange FE object","test_MUG_si_ops",__FILE__)
!------------------------------------------------------------------------------
! Check 1: Negative temperature must clamp gp0 >= 0
!------------------------------------------------------------------------------
CALL xmhd_si_coeffs(1.d19,-5.d0,-2.d0,(/0.d0,0.d0,0.d0/),(/0.d0,0.d0,0.d0/),(/0.d0,0.d0,0.d0/), &
  .TRUE.,.TRUE.,.TRUE.,.TRUE.,2.d0*proton_mass,5.d0/3.d0,elec_charge,1.d-5,1.d0,1.d0,1.d0, &
  ca,cs,gp0,dp0)
IF(gp0/=0.d0)CALL oft_abort("Negative temperature did not clamp gp0 to zero","test_MUG_si_ops",__FILE__)
IF((ca<=0.d0).OR.(cs<=0.d0))CALL oft_abort("Expected positive ca and cs","test_MUG_si_ops",__FILE__)
!------------------------------------------------------------------------------
! Check 2: Curved divergence-free quadratic B0 on every cell
! B0(x,y,z) = (y^2 + 0.3, -x^2 + 0.5, x*y + 0.2), div(B0) = 0 identically
!------------------------------------------------------------------------------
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
DO i=1,lag_rep%mesh%nc
  CALL lag_rep%ncdofs(i,j_lag)
  DO jc=1,nce
    CALL oft_lag_npos(lag_rep,i,jc,floc)
    pt=lag_rep%mesh%log2phys(i,floc)
    ! Exact nodal values of v_par = alpha * B0(pt)
    vpar_cell(jc,1)=alpha_par*(pt(2)**2 + 0.3d0)
    vpar_cell(jc,2)=alpha_par*(-pt(1)**2 + 0.5d0)
    vpar_cell(jc,3)=alpha_par*(pt(1)*pt(2) + 0.2d0)
    ! General non-parallel quadratic velocity field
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
    CALL lag_rep%mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
    det=vol*lag_rep%quad%wts(m)
    pt=lag_rep%mesh%log2phys(i,lag_rep%quad%pts(:,m))
    CALL oft_lag_eval_all(lag_rep,i,lag_rep%quad%pts(:,m),rop)
    CALL oft_lag_geval_all(lag_rep,i,lag_rep%quad%pts(:,m),gop,goptmp)
    gopt=TRANSPOSE(gop)
    ! Exact curved divergence-free B0, dB0(dir, comp) = dB0_comp / dx_dir, and J0 = curl(B0)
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
    ! Assemble principal (full=.FALSE.) and full (full=.TRUE.) local matrices
    CALL xmhd_si_local(nce,rop,gop,gopt,B0,dB0,J0,ca,cs,gp0,dp0,.FALSE.,mtmp_prin)
    CALL xmhd_si_local(nce,rop,gop,gopt,B0,dB0,J0,ca,cs,gp0,dp0,.TRUE.,mtmp_full)
    ! Flux residual for v_par (principal)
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
    ! Flux residual for v_gen (principal first, then full stored separately below)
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
  ! Compute norms and matrix-vector products on cell i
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
  ! Also verify full=.TRUE. matrix-flux equivalence on cell i
  rf_gen=0.d0
  DO m=1,lag_rep%quad%np
    CALL lag_rep%mesh%jacobian(i,lag_rep%quad%pts(:,m),goptmp,vol)
    det=vol*lag_rep%quad%wts(m)
    pt=lag_rep%mesh%log2phys(i,lag_rep%quad%pts(:,m))
    CALL oft_lag_eval_all(lag_rep,i,lag_rep%quad%pts(:,m),rop)
    CALL oft_lag_geval_all(lag_rep,i,lag_rep%quad%pts(:,m),gop,goptmp)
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
  OPEN(NEWUNIT=io_unit,FILE='si_ops.results')
  WRITE(io_unit,*)err_par_mat
  WRITE(io_unit,*)err_par_flux
  WRITE(io_unit,*)err_sym
  WRITE(io_unit,*)err_flux_prin
  WRITE(io_unit,*)err_flux_full
  CLOSE(io_unit)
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
CALL oft_finalize
END PROGRAM test_MUG_si_ops
