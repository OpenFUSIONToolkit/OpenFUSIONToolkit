!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Regression tests for threaded assembly plans (\ref oft_mesh_type::oft_asm_plan "oft_asm_plan")
! - Check that the plans of the volume and boundary meshes of a unit cube are valid
! - Hash the bits of boundary (2D) and volume (3D) Lagrange operators and projections,
!   and of 3D H1, H(Curl) and H(Curl) + Grad(H^1) operators, projections and boundary
!   integrals, assembled with the plan, which must not change with the number of threads
! - Compare the boundary mass matrix with an independent serial assembly (no plan)
! - Record whether OpenMP is enabled and the team size, so that a serial build cannot pass as a
!   threaded run
!------------------------------------------------------------------------------
PROGRAM test_asm_plan
USE oft_base
USE oft_mesh_type, ONLY: oft_asm_plan, mesh_asm_plan, mesh_asm_plan_check
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup, oft_blag_eval, oft_scalar_bfem, oft_2D_lagrange_cast
USE oft_blag_operators, ONLY: oft_blag_getmop, oft_blag_project, oft_blag_vproject, &
  oft_lag_brinterp, oft_lag_bginterp
USE oft_lag_operators, ONLY: oft_lag_getmop, oft_lag_getlop, oft_lag_getpdop, oft_lag_vgetmop, &
  oft_lag_project, oft_lag_project_div, oft_lag_vproject, oft_lag_rinterp, oft_lag_ginterp
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE oft_h1_basis, ONLY: oft_h1_setup
USE oft_h1_operators, ONLY: oft_h1_getmop, oft_h1_getlop, oft_h1_project
USE oft_hcurl_basis, ONLY: oft_hcurl_setup, oft_hcurl_grad_setup
USE oft_hcurl_operators, ONLY: oft_hcurl_getmop, oft_hcurl_getkop, oft_hcurl_getwop, oft_hcurl_getjmlb, &
  oft_hcurl_project, oft_hcurl_bcurl, hcurl_div
USE oft_hcurl_grad_operators, ONLY: hcurl_grad_getmop, oft_hcurl_grad_project, oft_hcurl_grad_cross_sint, &
  hcurl_grad_div, hcurl_grad_curltp
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_native_la, ONLY: oft_native_matrix
IMPLICIT NONE
INTEGER(i4) :: ierr,io_unit,i,order,nteam
LOGICAL :: have_omp
REAL(r8) :: mop_err
INTEGER(i4), PARAMETER :: nhashes=31
INTEGER(i8) :: hashes(nhashes)
LOGICAL :: valid(2)
REAL(r8), POINTER, DIMENSION(:) :: vals => NULL()
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_lagrange,ML_oft_blagrange
TYPE(oft_ml_fem_comp_type), TARGET :: ML_oft_vlagrange,ML_hcurl_grad
TYPE(oft_ml_fem_type), TARGET :: ML_oft_h1,ML_h1grad,ML_oft_hcurl,ML_oft_bhcurl
CLASS(oft_vector), POINTER :: h1a,h1b,hca,hcb,hga,hgb,h1g
TYPE(oft_lag_rinterp) :: field3d
TYPE(oft_lag_ginterp) :: gfield3d
CLASS(oft_vector), POINTER :: u3,x3,v3,w3
TYPE(oft_asm_plan), POINTER :: plan
TYPE(oft_lag_brinterp) :: field
TYPE(oft_lag_bginterp) :: gfield
CLASS(oft_vector), POINTER :: u,x,y,z
CLASS(oft_matrix), POINTER :: mop => NULL()
CLASS(oft_matrix), POINTER :: lop3 => NULL()
CLASS(oft_matrix), POINTER :: mop_ref => NULL()
CLASS(oft_scalar_bfem), POINTER :: blag_rep
NAMELIST/test_asm_plan_options/order
!---Initialize enviroment
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_asm_plan_options,IOSTAT=ierr)
CLOSE(io_unit)
!---Setup grid and FE spaces
CALL multigrid_construct(mg_mesh)
CALL oft_lag_setup(mg_mesh,order,ML_oft_lagrange,ML_blag_obj=ML_oft_blagrange,ML_vlag_obj=ML_oft_vlagrange,minlev=-1)
CALL ML_oft_lagrange%set_level(ML_oft_lagrange%nlevels)
CALL ML_oft_blagrange%set_level(ML_oft_blagrange%nlevels)
CALL oft_h1_setup(mg_mesh,MIN(order,2)+1,ML_oft_h1,minlev=-1) ! H1 and H(Curl) orders capped for run time
CALL oft_hcurl_setup(mg_mesh,MIN(order,2),ML_oft_hcurl,ML_bhcurl_obj=ML_oft_bhcurl,minlev=-1)
CALL oft_hcurl_grad_setup(ML_oft_hcurl,ML_oft_h1,ML_hcurl_grad,ML_h1grad,minlev=-1)
CALL ML_oft_h1%set_level(ML_oft_h1%nlevels)
CALL ML_oft_hcurl%set_level(ML_oft_hcurl%nlevels)
CALL ML_oft_bhcurl%set_level(ML_oft_bhcurl%nlevels)
CALL ML_hcurl_grad%set_level(ML_hcurl_grad%nlevels,propogate=.TRUE.)
CALL ML_h1grad%set_level(ML_h1grad%nlevels)
!---OpenMP support and actual team size
#ifdef _OPENMP
have_omp=.TRUE.
nteam=1
!$omp parallel
!$omp single
nteam=omp_get_num_threads()
!$omp end single
!$omp end parallel
#else
have_omp=.FALSE.
nteam=1
#endif
!---Check plans
valid(1)=mesh_asm_plan_check(mg_mesh%mesh)
valid(2)=mesh_asm_plan_check(mg_mesh%smesh)
plan=>mesh_asm_plan(mg_mesh%smesh)
!---Mass matrix
hashes=0
CALL oft_blag_getmop(ML_oft_blagrange%current_level,mop)
IF(.NOT.oft_2D_lagrange_cast(blag_rep,ML_oft_blagrange%current_level))CALL oft_abort('Incorrect FE type','test_asm_plan',__FILE__)
CALL serial_mop(blag_rep,mop_ref)
SELECT TYPE(mop)
  CLASS IS(oft_native_matrix)
    hashes(1)=hash_vals(mop%M)
    SELECT TYPE(mop_ref)
      CLASS IS(oft_native_matrix)
        mop_err=MAXVAL(ABS(mop%M-mop_ref%M))/MAXVAL(ABS(mop_ref%M))
      CLASS DEFAULT
        CALL oft_abort('Native matrix expected','test_asm_plan',__FILE__)
    END SELECT
  CLASS DEFAULT
    CALL oft_abort('Native matrix expected','test_asm_plan',__FILE__)
END SELECT
!---Projections of a non-trivial field
CALL ML_oft_blagrange%vec_create(u)
CALL ML_oft_blagrange%vec_create(x)
CALL ML_oft_blagrange%vec_create(y)
CALL ML_oft_blagrange%vec_create(z)
CALL u%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=SIN(1.3d0*i)+1.d0/REAL(i,8)
END DO
CALL u%restore_local(vals)
field%u=>u
CALL field%setup(ML_oft_blagrange%current_level)
CALL oft_blag_project(ML_oft_blagrange%current_level,field,x)
CALL x%get_local(vals)
hashes(2)=hash_vals(vals)
gfield%u=>u
CALL gfield%setup(ML_oft_blagrange%current_level)
CALL oft_blag_vproject(ML_oft_blagrange%current_level,gfield,x,y,z)
CALL x%get_local(vals)
hashes(3)=hash_vals(vals)
CALL y%get_local(vals)
hashes(4)=hash_vals(vals)
CALL z%get_local(vals)
hashes(5)=hash_vals(vals)
!---Volume (3D) operators, hashed through their action on a non-trivial field
CALL ML_oft_lagrange%vec_create(u3)
CALL ML_oft_lagrange%vec_create(x3)
DEALLOCATE(vals) ! Different length than the boundary vectors
CALL u3%get_local(vals)
DO i=1,SIZE(vals)
  vals(i)=SIN(0.7d0*i)+1.d0/REAL(i,8)
END DO
CALL u3%restore_local(vals)
CALL oft_lag_getmop(ML_oft_lagrange%current_level,lop3,'none')
hashes(6)=hash_apply(lop3,u3,x3)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_lag_getlop(ML_oft_lagrange%current_level,lop3,'zerob')
hashes(7)=hash_apply(lop3,u3,x3)
CALL lop3%delete
DEALLOCATE(lop3)
gfield3d%u=>u3
CALL gfield3d%setup(ML_oft_lagrange%current_level)
CALL oft_lag_getpdop(ML_oft_lagrange%current_level,lop3,gfield3d,'zerob',perp=0.1d0)
hashes(8)=hash_apply(lop3,u3,x3)
CALL lop3%delete
DEALLOCATE(lop3)
field3d%u=>u3
CALL field3d%setup(ML_oft_lagrange%current_level)
CALL oft_lag_project(ML_oft_lagrange%current_level,field3d,x3)
hashes(9)=hash_vec(x3)
CALL oft_lag_project_div(ML_oft_lagrange%current_level,gfield3d,x3)
hashes(10)=hash_vec(x3)
CALL ML_oft_vlagrange%vec_create(v3)
CALL ML_oft_vlagrange%vec_create(w3)
CALL oft_lag_vproject(ML_oft_lagrange%current_level,gfield3d,v3)
hashes(11)=hash_vec(v3)
CALL oft_lag_vgetmop(ML_oft_vlagrange%current_level,lop3,'none')
hashes(12)=hash_apply(lop3,v3,w3)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_lag_vgetmop(ML_oft_vlagrange%current_level,lop3,'norm')
hashes(13)=hash_apply(lop3,v3,w3)
CALL lop3%delete
DEALLOCATE(lop3)
!---H1 operators
CALL ML_oft_h1%vec_create(h1a)
CALL ML_oft_h1%vec_create(h1b)
CALL fill_vec(h1a,0.9d0)
CALL oft_h1_getmop(ML_oft_h1%current_level,lop3,'none')
hashes(14)=hash_apply(lop3,h1a,h1b)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_h1_getlop(ML_oft_h1%current_level,lop3,'zerob')
hashes(15)=hash_apply(lop3,h1a,h1b)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_h1_project(ML_oft_h1%current_level,field3d,h1b)
hashes(16)=hash_vec(h1b)
!---H(Curl) operators
CALL ML_oft_hcurl%vec_create(hca)
CALL ML_oft_hcurl%vec_create(hcb)
CALL fill_vec(hca,1.1d0)
CALL oft_hcurl_getmop(ML_oft_hcurl%current_level,lop3,'none')
hashes(17)=hash_apply(lop3,hca,hcb)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_hcurl_getkop(ML_oft_hcurl%current_level,lop3,'zerob')
hashes(18)=hash_apply(lop3,hca,hcb)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_hcurl_getwop(ML_oft_hcurl%current_level,lop3,'zerob')
hashes(19)=hash_apply(lop3,hca,hcb)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_hcurl_getjmlb(ML_oft_hcurl%current_level,lop3,0.5d0,'zerob')
hashes(20)=hash_apply(lop3,hca,hcb)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_hcurl_project(ML_oft_hcurl%current_level,gfield3d,hcb)
hashes(21)=hash_vec(hcb)
CALL oft_hcurl_bcurl(ML_oft_hcurl%current_level,ML_oft_bhcurl%current_level,gfield3d,hcb)
hashes(22)=hash_vec(hcb)
CALL hcurl_div(ML_oft_hcurl%current_level,ML_oft_lagrange%current_level,hca,x3)
hashes(23)=hash_vec(x3)
!---H(Curl) + Grad(H^1) operators
CALL ML_hcurl_grad%vec_create(hga)
CALL ML_hcurl_grad%vec_create(hgb)
CALL ML_h1grad%vec_create(h1g)
CALL oft_hcurl_grad_project(ML_hcurl_grad%current_level,gfield3d,hga)
hashes(24)=hash_vec(hga)
CALL hcurl_grad_getmop(ML_hcurl_grad%current_level,lop3,'none')
hashes(25)=hash_apply(lop3,hga,hgb)
CALL lop3%delete
DEALLOCATE(lop3)
CALL hcurl_grad_getmop(ML_hcurl_grad%current_level,lop3,'zerob')
hashes(26)=hash_apply(lop3,hga,hgb)
CALL lop3%delete
DEALLOCATE(lop3)
CALL oft_hcurl_grad_cross_sint(ML_hcurl_grad%current_level,gfield3d,hgb)
hashes(27)=hash_vec(hgb)
CALL hcurl_grad_div(ML_hcurl_grad%current_level,hga,h1g)
hashes(28)=hash_vec(h1g)
CALL hcurl_grad_curltp(ML_hcurl_grad%current_level,hga,hgb)
hashes(29)=hash_vec(hgb)
!---Plan sizes of the volume mesh
plan=>mesh_asm_plan(mg_mesh%mesh)
hashes(30)=INT(plan%ncolors,8)
hashes(31)=INT(plan%nblocks,8)
plan=>mesh_asm_plan(mg_mesh%smesh)
!---Output results
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='asm_plan.results')
  WRITE(io_unit,*)valid
  WRITE(io_unit,*)plan%ncolors,plan%nblocks
  WRITE(io_unit,*)have_omp,nteam
  WRITE(io_unit,'(ES24.15)')mop_err
  DO i=1,nhashes
    WRITE(io_unit,'(Z16.16)')hashes(i)
  END DO
  CLOSE(io_unit)
END IF
DEALLOCATE(vals)
CALL oft_finalize
CONTAINS
! Serial boundary mass matrix in cell order, without the assembly plan or threads
SUBROUTINE serial_mop(lag_rep,mat)
CLASS(oft_scalar_bfem), INTENT(inout) :: lag_rep
CLASS(oft_matrix), POINTER, INTENT(inout) :: mat
INTEGER(i4) :: ic,m,jr,jc
INTEGER(i4), ALLOCATABLE :: j(:)
REAL(r8) :: vol,det,goptmp(3,4)
REAL(r8), ALLOCATABLE :: rop(:),lmop(:,:)
CLASS(oft_vector), POINTER :: tmp
CALL lag_rep%mat_create(mat)
ALLOCATE(j(lag_rep%nce),rop(lag_rep%nce),lmop(lag_rep%nce,lag_rep%nce))
DO ic=1,lag_rep%mesh%nc
  lmop=0.d0
  DO m=1,lag_rep%quad%np
    CALL lag_rep%mesh%jacobian(ic,lag_rep%quad%pts(:,m),goptmp,vol)
    det=vol*lag_rep%quad%wts(m)
    DO jc=1,lag_rep%nce
      CALL oft_blag_eval(lag_rep,ic,jc,lag_rep%quad%pts(:,m),rop(jc))
    END DO
    DO jr=1,lag_rep%nce
      DO jc=1,lag_rep%nce
        lmop(jr,jc)=lmop(jr,jc)+rop(jr)*rop(jc)*det
      END DO
    END DO
  END DO
  CALL lag_rep%ncdofs(ic,j)
  CALL mat%add_values(j,j,lmop,lag_rep%nce,lag_rep%nce)
END DO
DEALLOCATE(j,rop,lmop)
CALL lag_rep%vec_create(tmp)
CALL mat%assemble(tmp)
CALL tmp%delete
DEALLOCATE(tmp)
END SUBROUTINE serial_mop
! Hash the bits of a real array (order dependent)
FUNCTION hash_vals(a) RESULT(h)
REAL(r8), INTENT(in) :: a(:)
INTEGER(i8) :: h
INTEGER(i4) :: k
h=0_i8
DO k=1,SIZE(a)
  h=IEOR(ISHFTC(h,7),TRANSFER(a(k),h))
END DO
END FUNCTION hash_vals
! Hash the local values of a vector
FUNCTION hash_vec(x) RESULT(h)
CLASS(oft_vector), INTENT(inout) :: x
INTEGER(i8) :: h
REAL(r8), POINTER, DIMENSION(:) :: xvals
NULLIFY(xvals)
CALL x%get_local(xvals)
h=hash_vals(xvals)
DEALLOCATE(xvals)
END FUNCTION hash_vec
! Fill the local values of a vector with a non-trivial pattern
SUBROUTINE fill_vec(x,freq)
CLASS(oft_vector), INTENT(inout) :: x
REAL(r8), INTENT(in) :: freq
REAL(r8), POINTER, DIMENSION(:) :: xvals
INTEGER(i4) :: k
NULLIFY(xvals)
CALL x%get_local(xvals)
DO k=1,SIZE(xvals)
  xvals(k)=SIN(freq*k)+1.d0/REAL(k,8)
END DO
CALL x%restore_local(xvals)
DEALLOCATE(xvals)
END SUBROUTINE fill_vec
! Hash the product of a matrix with a vector
FUNCTION hash_apply(mat,x,y) RESULT(h)
CLASS(oft_matrix), INTENT(inout) :: mat
CLASS(oft_vector), INTENT(inout) :: x,y
INTEGER(i8) :: h
CALL mat%apply(x,y)
h=hash_vec(y)
END FUNCTION hash_apply
END PROGRAM test_asm_plan
