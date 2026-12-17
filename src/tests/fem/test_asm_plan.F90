!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
! Regression tests for threaded assembly plans (\ref oft_mesh_type::oft_asm_plan "oft_asm_plan")
! - Check that the plans of the volume and boundary meshes of a unit cube are valid
! - Hash the bits of boundary Lagrange operators assembled with the plan, which must
!   not change with the number of threads
!------------------------------------------------------------------------------
PROGRAM test_asm_plan
USE oft_base
USE oft_mesh_type, ONLY: oft_asm_plan, mesh_asm_plan, mesh_asm_plan_check
USE multigrid, ONLY: multigrid_mesh
USE multigrid_build, ONLY: multigrid_construct
USE fem_base, ONLY: oft_ml_fem_type
USE oft_lag_basis, ONLY: oft_lag_setup
USE oft_blag_operators, ONLY: oft_blag_getmop, oft_blag_project, oft_blag_vproject, &
  oft_lag_brinterp, oft_lag_bginterp
USE oft_la_base, ONLY: oft_vector, oft_matrix
USE oft_native_la, ONLY: oft_native_matrix
IMPLICIT NONE
INTEGER(i4) :: ierr,io_unit,i,order
INTEGER(i8) :: hashes(5)
LOGICAL :: valid(2)
REAL(r8), POINTER, DIMENSION(:) :: vals => NULL()
TYPE(multigrid_mesh) :: mg_mesh
TYPE(oft_ml_fem_type), TARGET :: ML_oft_lagrange,ML_oft_blagrange
TYPE(oft_asm_plan), POINTER :: plan
TYPE(oft_lag_brinterp) :: field
TYPE(oft_lag_bginterp) :: gfield
CLASS(oft_vector), POINTER :: u,x,y,z
CLASS(oft_matrix), POINTER :: mop => NULL()
NAMELIST/test_asm_plan_options/order
!---Initialize enviroment
CALL oft_init
!---Read in options
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,test_asm_plan_options,IOSTAT=ierr)
CLOSE(io_unit)
!---Setup grid and FE spaces
CALL multigrid_construct(mg_mesh)
CALL oft_lag_setup(mg_mesh,order,ML_oft_lagrange,ML_blag_obj=ML_oft_blagrange,minlev=-1)
CALL ML_oft_lagrange%set_level(ML_oft_lagrange%nlevels)
CALL ML_oft_blagrange%set_level(ML_oft_blagrange%nlevels)
!---Check plans
valid(1)=mesh_asm_plan_check(mg_mesh%mesh)
valid(2)=mesh_asm_plan_check(mg_mesh%smesh)
plan=>mesh_asm_plan(mg_mesh%smesh)
!---Mass matrix
hashes=0
CALL oft_blag_getmop(ML_oft_blagrange%current_level,mop)
SELECT TYPE(mop)
  CLASS IS(oft_native_matrix)
    hashes(1)=hash_vals(mop%M)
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
!---Output results
IF(oft_env%head_proc)THEN
  OPEN(NEWUNIT=io_unit,FILE='asm_plan.results')
  WRITE(io_unit,*)valid
  WRITE(io_unit,*)plan%ncolors,plan%nblocks
  DO i=1,5
    WRITE(io_unit,'(Z16.16)')hashes(i)
  END DO
  CLOSE(io_unit)
END IF
DEALLOCATE(vals)
CALL oft_finalize
CONTAINS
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
END PROGRAM test_asm_plan
