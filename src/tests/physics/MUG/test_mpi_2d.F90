!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file test_mpi_2d.F90
!
!> Regression test for the 2D xMHD module on different numbers of MPI ranks. All fields are set
!! from smooth functions of position, so the same problem is defined for any decomposition.
!!
!! The residual and a Jacobian product are saved to `mpi_2d_ops.rst`, and the time advance saves
!! its usual restart files. Restart files use global ordering, so fields can be compared directly
!! between runs with different numbers of ranks.
!!
!! @ingroup testing
!------------------------------------------------------------------------------
PROGRAM test_mpi_2d
USE, INTRINSIC :: iso_fortran_env, ONLY: error_unit
USE oft_base
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct_surf
USE oft_la_base, ONLY: oft_vector
USE oft_stitching, ONLY: oft_global_stitch
USE fem_base, ONLY: oft_afem_type
USE oft_lag_basis, ONLY: oft_scalar_bfem, oft_blag_npos
USE mhd_utils, ONLY: proton_mass
USE xmhd_2d
IMPLICIT NONE
INTEGER(i4) :: io_unit,ierr,i
LOGICAL :: stderr_open
TYPE(oft_xmhd_2d_sim), TARGET :: mhd_sim
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_1d_logical) :: bc_flags(7)
CLASS(oft_vector), POINTER :: w,f,tmp
REAL(r8), POINTER, DIMENSION(:) :: vals
CLASS(oft_scalar_bfem), POINTER :: fe
!---Runtime options
INTEGER(i4) :: order = 2
INTEGER(i4) :: nsteps = 4
INTEGER(i4) :: ittarget = 100000 ! Keep dt fixed
LOGICAL :: cyl = .FALSE.
LOGICAL :: incomp = .FALSE.
LOGICAL :: linear = .FALSE.
LOGICAL :: use_mfnk = .FALSE.
LOGICAL :: timestep_cn = .TRUE.
LOGICAL :: collapse = .TRUE.
LOGICAL :: plot = .FALSE.
LOGICAL :: pm = .FALSE.
CHARACTER(LEN=10) :: bc_type = 'default' ! 'default', 'mixed' (differs by field), or 'region' (region 2 ignored)
CHARACTER(LEN=40) :: rst_in = 'none' ! Restart file with the initial solution
REAL(r8) :: b0(3) = 0.d0
REAL(r8) :: dt = 2.d-7
REAL(r8) :: lin_tol = 1.d-9
REAL(r8) :: nl_tol = 1.d-6
NAMELIST/mpi_2d_options/order,nsteps,ittarget,cyl,incomp,linear,use_mfnk,timestep_cn,collapse,plot,pm, &
  bc_type,rst_in,b0,dt,lin_tol,nl_tol
CALL oft_init
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,mpi_2d_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr/=0)CALL oft_abort('Error reading "mpi_2d_options" from input file','test_mpi_2d',__FILE__)
!---------------------------------------------------------------------------
! Setup grid and simulation
!---------------------------------------------------------------------------
CALL multigrid_construct_surf(mg_mesh)
mhd_sim%cyl_flag=cyl
mhd_sim%incomp=incomp
IF(TRIM(bc_type)=='region')THEN
  ALLOCATE(mhd_sim%ignore_rmask(mg_mesh%smesh%nreg))
  mhd_sim%ignore_rmask=.FALSE.
  mhd_sim%ignore_rmask(2)=.TRUE.
END IF
CALL mhd_sim%setup(mg_mesh,order)
mhd_sim%chi=1.d3
mhd_sim%nu=1.d3
mhd_sim%D_diff=1.d2
mhd_sim%gamma=5.d0/3.d0
mhd_sim%eta(:,1)=50.d0
mhd_sim%eta(:,2)=80.d0
mhd_sim%den_scale=1.d19
mhd_sim%B_0=b0
mhd_sim%g_accel=1.d5
mhd_sim%collapse_bc=collapse
!---------------------------------------------------------------------------
! Boundary conditions and check that all copies of each DOF have the same flag
!---------------------------------------------------------------------------
IF(TRIM(bc_type)/='default')THEN
  ALLOCATE(mhd_sim%n_bc(oft_blagrange%ne),mhd_sim%velx_bc(oft_blagrange%ne),mhd_sim%vely_bc(oft_blagrange%ne), &
    mhd_sim%velz_bc(oft_blagrange%ne),mhd_sim%psi_bc(oft_blagrange%ne),mhd_sim%by_bc(oft_blagrange%ne))
  mhd_sim%n_bc=.FALSE.; mhd_sim%velx_bc=.FALSE.; mhd_sim%vely_bc=.FALSE.; mhd_sim%velz_bc=.FALSE.
  mhd_sim%psi_bc=.FALSE.; mhd_sim%by_bc=.FALSE.
  IF(.NOT.incomp)THEN
    ALLOCATE(mhd_sim%T_bc(oft_blagrange%ne))
    mhd_sim%T_bc=.FALSE.
  END IF
  CALL set_flag(oft_blagrange,mhd_sim%n_bc,1)
  CALL set_flag(oft_blagrange,mhd_sim%velx_bc,2)
  CALL set_flag(oft_blagrange,mhd_sim%vely_bc,3)
  CALL set_flag(oft_blagrange,mhd_sim%velz_bc,4)
  IF(incomp)THEN ! The default pressure condition is kept, so add DOFs outside of the active region to it
    IF(TRIM(bc_type)=='region')CALL set_flag(oft_blagrange_p,mhd_sim%T_bc,5)
  ELSE
    CALL set_flag(oft_blagrange,mhd_sim%T_bc,5)
  END IF
  CALL set_flag(oft_blagrange,mhd_sim%psi_bc,6)
  CALL set_flag(oft_blagrange,mhd_sim%by_bc,7)
  IF(incomp)mhd_sim%n_bc=.TRUE.
END IF
CALL mhd_sim%get_bc_flags(bc_flags)
DO i=1,7
  fe=>oft_blagrange
  IF(incomp.AND.(i==5))fe=>oft_blagrange_p
  ierr=flag_mismatch(fe,bc_flags(i)%v)
  IF(oft_env%head_proc)WRITE(*,'(A,I2,A,I8)')'BC_MISMATCH ',i,' = ',ierr
END DO
!---------------------------------------------------------------------------
! Initial (u) and equilibrium (u0) fields, vacuum flux, and direction for Jacobian products (w)
!---------------------------------------------------------------------------
CALL mhd_sim%fe_rep%vec_create(w)
CALL mhd_sim%fe_rep%vec_create(f)
DO i=1,7
  fe=>oft_blagrange
  IF(incomp.AND.(i==5))fe=>oft_blagrange_p
  ALLOCATE(vals(fe%ne))
  CALL set_field(fe,i,1.d0,1,vals)
  CALL mhd_sim%u%restore_local(vals,i)
  CALL set_field(fe,i,0.d0,1,vals)
  IF((i>=2.AND.i<=4).OR.(incomp.AND.i==5))vals=0.d0
  CALL mhd_sim%u0%restore_local(vals,i)
  CALL set_field(fe,i,1.d0,2,vals)
  CALL w%restore_local(vals,i)
  DEALLOCATE(vals)
END DO
ALLOCATE(vals(oft_blagrange%ne))
CALL set_field(oft_blagrange,6,0.5d0,2,vals)
CALL mhd_sim%psi_vac%restore_local(vals)
DEALLOCATE(vals)
!---------------------------------------------------------------------------
! Residual and Jacobian products
!---------------------------------------------------------------------------
IF(TRIM(rst_in)=='none')THEN
  mhd_sim%jac_dt=dt
  mhd_sim%nlfun%dt=dt
  CALL mhd_sim%nlfun%apply(mhd_sim%u,f)
  CALL mhd_sim%rst_save(f,0.d0,dt,'mpi_2d_ops.rst','F')
  IF(oft_env%head_proc)WRITE(*,'(A,5ES24.15)')'DIAG = ',mhd_sim%nlfun%diag_vals
  IF(incomp)THEN
    CALL build_approx_jacobian_incomp(mhd_sim,mhd_sim%u)
  ELSE
    CALL build_approx_jacobian_comp(mhd_sim,mhd_sim%u)
  END IF
  CALL mhd_sim%jacobian%apply(w,f)
  CALL mhd_sim%fe_rep%vec_save(f,'mpi_2d_ops.rst','JW',append=.TRUE.)
ELSE
  CALL mhd_sim%rst_load(mhd_sim%u,TRIM(rst_in),'U')
END IF
!---------------------------------------------------------------------------
! Time advance
!---------------------------------------------------------------------------
IF(nsteps>0)THEN
  mhd_sim%dt=dt
  mhd_sim%nsteps=nsteps
  mhd_sim%rst_freq=nsteps
  mhd_sim%mfnk=use_mfnk
  mhd_sim%lin_tol=lin_tol
  mhd_sim%nl_tol=nl_tol
  mhd_sim%ittarget=ittarget
  mhd_sim%timestep_cn=timestep_cn
  oft_env%pm=pm
  IF(linear)THEN
    CALL mhd_sim%u%add(1.d0,-1.d0,mhd_sim%u0)
    CALL mhd_sim%run_lin_simulation()
  ELSE
    CALL mhd_sim%run_simulation()
  END IF
  !---Error messages must still be available on all ranks after a run
  INQUIRE(UNIT=error_unit,OPENED=stderr_open)
  stderr_open=oft_mpi_and(stderr_open)
  IF(oft_env%head_proc)WRITE(*,'(A,L1)')'STDERR_OPEN = ',stderr_open
END IF
IF(plot)CALL xmhd_2d_plot(mhd_sim)
CALL oft_finalize
CONTAINS
!---------------------------------------------------------------------------
! Set nodal values of field `ifield` from a function of position. Both velocity components
! vanish on the walls they are normal to, and all functions have a period of 1 in x and z.
!---------------------------------------------------------------------------
SUBROUTINE set_field(fe,ifield,amp,istate,vals)
CLASS(oft_scalar_bfem), INTENT(inout) :: fe
INTEGER(i4), INTENT(in) :: ifield
REAL(r8), INTENT(in) :: amp ! Amplitude of variation (relative)
INTEGER(i4), INTENT(in) :: istate ! Which function to use
REAL(r8), INTENT(out) :: vals(:)
INTEGER(i4) :: ic,j
INTEGER(i4), ALLOCATABLE :: dofs(:)
REAL(r8) :: pt(3),flog(3),kx,kz,sx,cx,sz,cz
ALLOCATE(dofs(fe%nce))
DO ic=1,fe%mesh%nc
  CALL fe%ncdofs(ic,dofs)
  DO j=1,fe%nce
    flog=0.d0
    CALL oft_blag_npos(fe,ic,j,flog)
    pt=fe%mesh%log2phys(ic,flog)
    kx=2.d0*pi*istate*(pt(1)-1.d0); kz=2.d0*pi*pt(2)
    sx=SIN(kx); cx=COS(kx); sz=SIN(kz); cz=COS(kz)
    SELECT CASE(ifield)
      CASE(1)
        vals(dofs(j))=1.d0+amp*0.2d0*(sx*cz+0.3d0*cx)
      CASE(2)
        vals(dofs(j))=amp*1.d4*sx*cz
      CASE(3)
        vals(dofs(j))=amp*5.d3*sx*(sz+0.4d0)
      CASE(4)
        vals(dofs(j))=-amp*1.d4*cx*sz
      CASE(5)
        IF(incomp)THEN
          vals(dofs(j))=amp*1.d2*(cx+0.5d0*sz)
        ELSE
          vals(dofs(j))=100.d0+amp*20.d0*(cx*sz+0.2d0*sz)
        END IF
      CASE(6)
        vals(dofs(j))=1.d-3*(cx+amp*0.5d0*sx*sz)
      CASE(7)
        vals(dofs(j))=1.d-2*(1.d0+amp*0.3d0*cx*cz)
    END SELECT
  END DO
END DO
DEALLOCATE(dofs)
END SUBROUTINE set_field
!---------------------------------------------------------------------------
! Add BC flags for field `ifield` from position
!---------------------------------------------------------------------------
SUBROUTINE set_flag(fe,flag,ifield)
CLASS(oft_scalar_bfem), INTENT(inout) :: fe
LOGICAL, INTENT(inout) :: flag(:)
INTEGER(i4), INTENT(in) :: ifield
INTEGER(i4) :: ic,j
INTEGER(i4), ALLOCATABLE :: dofs(:)
REAL(r8) :: pt(3),flog(3)
LOGICAL :: fix
ALLOCATE(dofs(fe%nce))
DO ic=1,fe%mesh%nc
  CALL fe%ncdofs(ic,dofs)
  DO j=1,fe%nce
    flog=0.d0
    CALL oft_blag_npos(fe,ic,j,flog)
    pt=fe%mesh%log2phys(ic,flog)
    fix=.FALSE.
    IF(TRIM(bc_type)=='region')THEN
      IF(incomp.AND.(ifield==5))THEN
        fix=(pt(1)>1.5d0+1.d-8)
      ELSE
        fix=fe%global%gbe(dofs(j)).OR.(pt(1)>1.5d0-1.d-8)
      END IF
    ELSE
      SELECT CASE(ifield)
        CASE(2)
          fix=(ABS(pt(1)-1.d0)<1.d-8).OR.(ABS(pt(1)-2.d0)<1.d-8)
        CASE(4)
          fix=(ABS(pt(2)+0.5d0)<1.d-8).OR.(ABS(pt(2)-0.5d0)<1.d-8)
        CASE(6)
          fix=fe%global%gbe(dofs(j)).OR.((ABS(pt(1)-1.5d0)<0.13d0).AND.(ABS(pt(2))<0.13d0))
        CASE(7)
          fix=(ABS(pt(1)-1.d0)<1.d-8)
      END SELECT
    END IF
    IF(fix)flag(dofs(j))=.TRUE.
  END DO
END DO
DEALLOCATE(dofs)
END SUBROUTINE set_flag
!---------------------------------------------------------------------------
! Number of local DOFs whose flag differs from any other copy (on any rank or periodic image)
!---------------------------------------------------------------------------
FUNCTION flag_mismatch(fe,flag) RESULT(nbad)
CLASS(oft_scalar_bfem), INTENT(inout) :: fe
LOGICAL, INTENT(in) :: flag(:)
INTEGER(i4) :: nbad
REAL(r8), ALLOCATABLE :: nset(:),ncopy(:)
ALLOCATE(nset(fe%ne),ncopy(fe%ne))
nset=MERGE(1.d0,0.d0,flag)
ncopy=1.d0
CALL oft_global_stitch(fe%linkage,nset,1)
CALL oft_global_stitch(fe%linkage,ncopy,1)
nbad=COUNT((nset>0.5d0).AND.(nset<ncopy-0.5d0))
nbad=oft_mpi_sum(nbad)
DEALLOCATE(nset,ncopy)
END FUNCTION flag_mismatch
END PROGRAM test_mpi_2d
