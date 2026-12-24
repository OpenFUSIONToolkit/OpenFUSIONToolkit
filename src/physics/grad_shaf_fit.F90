!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_gs_fit.F90
!
!> GS Fitting implementation
!!
!! @authors Chris Hansen
!! @date March 2014
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE oft_gs_fit
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_nan, ieee_value, ieee_quiet_nan
USE oft_base
USE oft_io, ONLY: hdf5_read, oft_file_exist
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell
!---
use oft_la_base, only: oft_vector
use oft_lu, only: lapack_matinv
!---
use oft_lag_basis, only: oft_blag_d2eval, oft_blag_geval
use oft_blag_operators, only: oft_lag_brinterp, oft_lag_bginterp
use oft_gs, only: gs_equil, gs_dflux, gs_itor_nl, gs_psi2r, &
  gs_err_reason, gs_test_bounds, gs_get_qprof, gs_epsilon
! use oft_gs_profiles, only: twolam_flux_func
use tracing_2d, only: active_tracer, tracer, set_tracer
use mhd_utils, only: mu0
IMPLICIT NONE
#include "local.h"
PRIVATE
!---------------------------------------------------------------------------------
!> Abstract fit constraint
!---------------------------------------------------------------------------------
TYPE :: fit_constraint
  INTEGER(4) :: ncomp = 0 !< Number of non-axisymmetric compensations
  INTEGER(4) :: nproj = 0 !< Number of evaluation points moved onto the mesh boundary (off-mesh points)
  REAL(8) :: proj_dist = 0.d0 !< Largest distance an evaluation point was moved [m]
  REAL(8) :: wt = 1.d0 !< Constraint weight
  REAL(8) :: val = 0.d0 !< Constraint value
  REAL(8), POINTER, DIMENSION(:) :: nax_corr => NULL() !< Non-axisymmetric compensations
  REAL(8), POINTER, DIMENSION(:,:) :: comp_r => NULL() !< Compensation location
  REAL(8), POINTER, DIMENSION(:,:) :: comp_n => NULL() !< Compensation unit normal
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_dummy_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_dummy_eval
  !> Setup 3D error field compensation information
  PROCEDURE :: setup_comp => fit_dummy_setup_comp
  !> Get non-axisymmetric correction
  PROCEDURE :: get_nax => fit_dummy_nax_corr
  !> Does constraint use parallelism in calculation?
  PROCEDURE :: is_parallel => fit_dummy_parallel
  !> Locate evaluation point(s) in the mesh
  PROCEDURE :: locate => fit_dummy_locate
  !> Destructor
  PROCEDURE :: destroy => fit_destroy
END TYPE fit_constraint
!---------------------------------------------------------------------------------
!> Coil current constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: coil_constraint
  INTEGER(4) :: coil = 0 !< Coil to constrain
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_coil_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_coil_eval
END TYPE coil_constraint
!---------------------------------------------------------------------------------
!> Coil total current constraint: the coil's current plus its share of the virtual vertical stability coil
!---------------------------------------------------------------------------------
TYPE, EXTENDS(coil_constraint) :: coil_total_constraint
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_coil_total_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_coil_total_eval
END TYPE coil_total_constraint
!---------------------------------------------------------------------------------
!> Virtual VSC current constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: vcont_constraint
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_vcont_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_vcont_eval
END TYPE vcont_constraint
!---------------------------------------------------------------------------------
!> Local magnetic field constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: field_constraint
  INTEGER(4) :: cell = 0 !< Cell containing point
  REAL(8) :: phi = 0.d0 !< Toroidal location of constraint
  REAL(8) :: f(3) = 0.d0 !< Logical coordinate of point in cell
  REAL(8) :: r(3) = [0.d0,0.d0,0.d0] !< Constraint location
  REAL(8) :: v(3) = [0.d0,0.d0,0.d0] !< Constraint normal direction
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_field_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_field_eval
  !> Setup 3D error field compensation information
  PROCEDURE :: setup_comp => fit_field_setup_comp
  !> Locate evaluation point in the mesh
  PROCEDURE :: locate => fit_field_locate
END TYPE field_constraint
!---------------------------------------------------------------------------------
!> Motional Stark effect (MSE) pitch angle constraint
!!
!! \f$ \tan \gamma = (c_0 B_Z + c_1 B_R + c_2 B_\phi + c_3 E_R) /
!! (c_4 B_Z + c_5 B_R + c_6 B_\phi + c_7 E_R + c_8 E_Z) \f$ (IMAS coefficient order; `coefs(k+1)` holds
!! \f$ c_k \f$), with the field evaluated as for \ref field_constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(field_constraint) :: mse_constraint
  INTEGER(4) :: quantity = 1 !< Measured quantity (1 -> \f$ \tan \gamma \f$, 2 -> \f$ \gamma \f$ [rad])
  REAL(8) :: coefs(9) = 0.d0 !< Geometry coefficients \f$ c_0 \ldots c_8 \f$ (IMAS order)
  REAL(8) :: efield(2) = 0.d0 !< Radial and vertical electric field \f$ (E_R, E_Z) \f$ [V/m]
CONTAINS
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_mse_eval
  !> Setup 3D error field compensation information (none for MSE)
  PROCEDURE :: setup_comp => fit_mse_setup_comp
END TYPE mse_constraint
!---------------------------------------------------------------------------------
!> Finite-length magnetic field probe constraint
!!
!! The field component along the normal `v` is averaged over `npts` points, the midpoints of `npts` equal
!! parts of a straight segment of length |`length`| centered on the probe location. The segment lies along
!! the poloidal (R, Z) projection of `v` for `length` > 0 and perpendicular to it (that projection rotated
!! by +90 degrees in the R-Z plane) for `length` < 0.
!---------------------------------------------------------------------------------
TYPE, EXTENDS(field_constraint) :: flfield_constraint
  INTEGER(4) :: npts = 1 !< Number of averaging points
  REAL(8) :: length = 0.d0 !< Signed probe length [m]
  INTEGER(4), POINTER, DIMENSION(:) :: cells => NULL() !< Cells containing the averaging points
  REAL(8), POINTER, DIMENSION(:,:) :: fs => NULL() !< Logical coordinates of the averaging points
  REAL(8), POINTER, DIMENSION(:,:) :: pts => NULL() !< Averaging points (R, Z, 0)
CONTAINS
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_flfield_eval
  !> Place and locate the averaging points in the mesh
  PROCEDURE :: locate => fit_flfield_locate
  !> Destructor
  PROCEDURE :: destroy => fit_flfield_destroy
END TYPE flfield_constraint
!---------------------------------------------------------------------------------
!> Flux loop constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: flux_constraint
  INTEGER(4) :: cell = 0 !< Cell containing point
  REAL(8) :: f(3) = 0.d0 !< Logical coordinate of point in cell
  REAL(8) :: r(3) = [0.d0,0.d0,0.d0] !< Constraint location
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_flux_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_flux_eval
  !> Locate evaluation point in the mesh
  PROCEDURE :: locate => fit_flux_locate
END TYPE flux_constraint
!---------------------------------------------------------------------------------
!> Saddle loop constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: saddle_constraint
  INTEGER(4) :: cells(2) = 0 !< Needs docs
  INTEGER(4) :: nr = 10 !< Needs docs
  INTEGER(4) :: nt = 10 !< Needs docs
  REAL(8) :: f(3,2) = 0.d0 !< Needs docs
  REAL(8) :: r(3,2) = 0.d0 !< Needs docs
  REAL(8) :: width = 0.d0 !< Needs docs
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_saddle_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_saddle_eval
  !> Setup 3D error field compensation information
  PROCEDURE :: setup_comp => fit_saddle_setup_comp
  !> Locate the legs in the mesh
  PROCEDURE :: locate => fit_saddle_locate
END TYPE saddle_constraint
!---------------------------------------------------------------------------------
!> Toroidal current constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: itor_constraint
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_itor_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_itor_eval
  !> Does constraint use parallelism in calculation?
  PROCEDURE :: is_parallel => fit_itor_parallel
END TYPE itor_constraint
!---------------------------------------------------------------------------------
!> Diamagnetic flux constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: dflux_constraint
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_dflux_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_dflux_eval
END TYPE dflux_constraint
!---------------------------------------------------------------------------------
!> Plasma pressure constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: press_constraint
  INTEGER(4) :: cell = 0 !< Cell containing point
  REAL(8) :: f(3) = 0.d0 !< Logical coordinate of point in cell
  REAL(8) :: r(3) = [0.d0,0.d0,0.d0] !< Constraint location
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_press_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_press_eval
  !> Locate evaluation point in the mesh
  PROCEDURE :: locate => fit_press_locate
END TYPE press_constraint
!---------------------------------------------------------------------------------
!> Safety factor constraint
!---------------------------------------------------------------------------------
TYPE, EXTENDS(fit_constraint) :: q_constraint
  INTEGER(4) :: type = 1 !< Type of constraint (1 -> min, 2 -> max, 3 -> rel_flux)
  REAL(8) :: loc = 0.d0 !< Location of constraint in normalized flux
CONTAINS
  !> Compute error
  PROCEDURE :: error => fit_q_error
  !> Evaluate constraint value
  PROCEDURE :: eval => fit_q_eval
  !> Does constraint use parallelism in calculation?
  PROCEDURE :: is_parallel => fit_q_parallel
END TYPE q_constraint
!---------------------------------------------------------------------------------
!> Reconstruction constraint pointer
!---------------------------------------------------------------------------------
TYPE :: fit_constraint_ptr
  CLASS(fit_constraint), POINTER :: con => NULL() !< Constraint object
END TYPE fit_constraint_ptr
!---
TYPE(gs_equil), POINTER, PUBLIC :: gs_active => NULL() !< Needs docs
REAL(8), ALLOCATABLE :: cofs_best(:) !< Needs docs
REAL(8) :: chi_best = 1.d99 !< Needs docs
REAL(8) :: ffp_scale_best = 1.d99 !< Needs docs
REAL(8) :: p_scale_best = 1.d99 !< Needs docs
REAL(8) :: vcont_best = 1.d99 !< Needs docs
CLASS(oft_vector), POINTER :: psi_best => NULL() !< Needs docs
REAL(8), ALLOCATABLE :: cofs_scale(:) !< Needs docs
REAL(8), ALLOCATABLE :: curr_in(:) !< Needs docs
INTEGER(4), PRIVATE :: ncons = 0 !< Needs docs
INTEGER(4), PRIVATE :: ncofs = 0 !< Needs docs
INTEGER(4), PRIVATE :: ncond_active = 0 !< Needs docs
INTEGER(4), PRIVATE :: feval_count = 0 !< Needs docs
INTEGER(4), PRIVATE :: geval_count = 0 !< Needs docs
LOGICAL :: fit_pm = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: fit_I = .TRUE. !< Needs docs
LOGICAL, PRIVATE :: fit_P = .TRUE. !< Needs docs
LOGICAL, PRIVATE :: fit_Pscale = .TRUE. !< Needs docs
LOGICAL, PRIVATE :: fit_FFPscale = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: fit_Ip_target = .FALSE. !< Fit the plasma current target (set once per fit, as trial values can disable it)?
LOGICAL, PRIVATE :: fit_estore_target = .FALSE. !< Fit the stored energy target (set once per fit, as trial values can disable it)?
LOGICAL, PRIVATE :: fit_R0 = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: fit_Z0 = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: fit_coils = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: fit_F0 = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: fixed_centering = .FALSE. !< Needs docs
LOGICAL, PRIVATE :: linearized_fit = .FALSE. !< Needs docs
TYPE(fit_constraint_ptr), POINTER, DIMENSION(:) :: conlist => NULL() !< Needs docs
TYPE(oft_lag_brinterp) :: fit_psi_interp !< Flux interpolator shared by all constraint evaluations of one pass
TYPE(oft_lag_bginterp) :: fit_gpsi_interp !< Flux gradient interpolator sharing the values of \ref fit_psi_interp
!---
PUBLIC fit_constraint, field_constraint, itor_constraint, fit_pm
PUBLIC fit_constraint_ptr, fit_gs, fit_gs_error, fit_load, fit_gs_setup, fit_gs_destroy, fit_gs_locate
CONTAINS
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_gs_setup(gs,constraints,inpath)
TYPE(gs_equil), TARGET, INTENT(inout) :: gs !< Needs docs
TYPE(fit_constraint_ptr), POINTER, DIMENSION(:), INTENT(out) :: constraints !< Needs docs
CHARACTER(LEN=*), INTENT(in) :: inpath !< Needs docs
integer(4) :: i,io_unit
!---Load constraints
gs_active=>gs
CALL fit_load(inpath,constraints)
END SUBROUTINE fit_gs_setup
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_gs_destroy(gs,constraints)
TYPE(gs_equil), TARGET, INTENT(inout) :: gs !< Needs docs
TYPE(fit_constraint_ptr), POINTER, DIMENSION(:), INTENT(inout) :: constraints !< Needs docs
integer(4) :: i
IF(.NOT.ASSOCIATED(constraints))RETURN
DO i=1,SIZE(constraints)
  IF(ASSOCIATED(constraints(i)%con))THEN
    CALL constraints(i)%con%destroy()
    DEALLOCATE(constraints(i)%con)
  END IF
END DO
DEALLOCATE(constraints)
END SUBROUTINE fit_gs_destroy
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_gs_error(gs,constraints,outpath,error_mat)
TYPE(gs_equil), TARGET, INTENT(inout) :: gs !< Needs docs
TYPE(fit_constraint_ptr), POINTER, DIMENSION(:), INTENT(in) :: constraints !< Needs docs
CHARACTER(LEN=*), INTENT(in) :: outpath !< Needs docs
REAL(r8), OPTIONAL, INTENT(inout) :: error_mat(:,:) !< Error matrix
integer(4) :: i,io_unit
real(8) :: err,model
!---Evaluate errors (the error and the modeled signal of a constraint come from one evaluation)
gs_active=>gs
CALL fit_interp_setup(gs)
IF(PRESENT(error_mat))THEN
  DO i=1,SIZE(constraints)
    error_mat(1,i)=fit_con_error(constraints(i)%con,gs,model)
    error_mat(2,i)=model
    error_mat(3,i)=constraints(i)%con%val
    error_mat(4,i)=constraints(i)%con%get_nax(gs)
  END DO
ELSE
  OPEN(NEWUNIT=io_unit,FILE=TRIM(outpath))
  DO i=1,SIZE(constraints)
    err=fit_con_error(constraints(i)%con,gs,model)
    WRITE(io_unit,'(I8,4ES20.12)')i,err,model,constraints(i)%con%val,constraints(i)%con%get_nax(gs)
  END DO
  CLOSE(io_unit)
END IF
CALL fit_interp_delete
END SUBROUTINE fit_gs_error
!---------------------------------------------------------------------------------
!> Locate the evaluation points of all constraints in the mesh and report those moved onto the boundary
!!
!! Off-mesh points are moved to the nearest boundary node, as on first evaluation; locating first does not
!! change any later evaluation.
!---------------------------------------------------------------------------------
SUBROUTINE fit_gs_locate(gs,constraints,loc_mat)
TYPE(gs_equil), TARGET, INTENT(inout) :: gs !< Equilibrium
TYPE(fit_constraint_ptr), POINTER, DIMENSION(:), INTENT(in) :: constraints !< Constraints
REAL(8), INTENT(inout) :: loc_mat(:,:) !< Per constraint: number of moved points, largest distance moved [m] [2,ncons]
INTEGER(4) :: i
gs_active=>gs
DO i=1,SIZE(constraints)
  CALL constraints(i)%con%locate(gs)
  loc_mat(1,i)=REAL(constraints(i)%con%nproj,8)
  loc_mat(2,i)=constraints(i)%con%proj_dist
END DO
END SUBROUTINE fit_gs_locate
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_gs(gs,inpath,outpath,fitI,fitP,fit_p_scale,fit_ffp_scale,fitR0,fitZ0,fitCoils,fitF0,fixedCentering)
TYPE(gs_equil), TARGET, INTENT(inout) :: gs !< Needs docs
CHARACTER(LEN=*), INTENT(in) :: inpath !< Needs docs
CHARACTER(LEN=*), INTENT(in) :: outpath !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fitI !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fitP !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fit_p_scale !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fit_ffp_scale !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fitR0 !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fitZ0 !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fitCoils !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fitF0 !< Needs docs
LOGICAL, OPTIONAL, INTENT(in) :: fixedCentering !< Needs docs
!---
real(8), allocatable :: fjac(:,:),qtf(:),error(:),cofs(:)
real(8), allocatable :: wa1(:),wa2(:),wa3(:),wa4(:)
real(8) :: ftol,xtol,gtol,epsfcn,factor
integer(4) :: maxfev,mode,nprint,info,nfev,njev,ldfjac,i,j,js,je,offset,ierr,io_unit
integer(4), allocatable :: ipvt(:)
logical :: file_exists,comp_var
NAMELIST/gs_fit_options/ftol,xtol,gtol,maxfev,epsfcn,factor,comp_var,linearized_fit
!---
fit_I = .TRUE.
IF(PRESENT(fitI))fit_I=fitI
fit_P = .TRUE.
IF(PRESENT(fitP))fit_P=fitP
fit_Pscale = .TRUE.
IF(PRESENT(fit_p_scale))fit_Pscale=fit_p_scale
fit_FFPscale = .FALSE.
IF(PRESENT(fit_ffp_scale))fit_FFPscale=fit_ffp_scale
fit_R0 = .FALSE.
IF(PRESENT(fitR0))fit_R0=fitR0
fit_Z0 = .FALSE.
IF(PRESENT(fitZ0))fit_Z0=fitZ0
fit_coils = .FALSE.
IF(PRESENT(fitCoils))fit_coils=fitCoils
fit_F0 = .FALSE.
IF(PRESENT(fitF0))fit_F0=fitF0
fixed_centering = .FALSE.
IF(PRESENT(fixedCentering))fixed_centering=fixedCentering
IF(fit_Pscale.AND.fit_R0)CALL oft_abort('R0 or p_scale fitting cannot be used together', &
'fit_gs',__FILE__)
!---Resolve conflicting P' scale targets in the solver's priority (see gs_solve) before fitted quantities
!---disable the targets that would override them; a target the solve ignores would freeze its coefficient
!---The solve ignores an R0 target in favor of the other P' scale targets, which would freeze the fitted R0
IF(fit_R0.AND.((gs%estore_target>0.d0).OR.(gs%dflux_target>-1.d98).OR.(gs%pax_target>0.d0) &
  .OR.(gs%Ip_ratio_target>-1.d98)))THEN
  gs%estore_target=-1.d0
  gs%dflux_target=-1.d99
  gs%pax_target=-1.d0
  gs%Ip_ratio_target=-1.d99
  CALL oft_warn('R0 fitting requested, disabling stored energy, Dflux, P_ax and Ip_ratio targets')
END IF
!---A stored energy target is ignored by the solve for a Dflux, P_ax or Ip_ratio target
IF(gs%estore_target>0.d0.AND.((gs%dflux_target>-1.d98).OR.(gs%pax_target>0.d0).OR.(gs%Ip_ratio_target>-1.d98)))THEN
  gs%estore_target=-1.d0
  CALL oft_warn('Conflicting pressure targets specified, ignoring stored energy target')
END IF
!---A stored energy target is fitted as a coefficient in place of p_scale
IF(fit_Pscale.AND.gs%estore_target>0.d0)THEN
  fit_Pscale=.FALSE.
  CALL oft_warn('P_norm adjustment requested with a stored energy target, fitting the target instead')
END IF
!---Other P' scale targets set p_scale in the solve, overriding the fitted value
IF(fit_Pscale.AND.gs%R0_target>0.d0)THEN
  gs%R0_target=-1.d0
  CALL oft_warn('P_norm adjustment requested, disabling R0 target')
END IF
IF(fit_Pscale.AND.gs%pax_target>0.d0)THEN
  gs%pax_target=-1.d0
  CALL oft_warn('P_norm adjustment requested, disabling P_ax target')
END IF
IF(fit_Pscale.AND.gs%Ip_ratio_target>-1.d98)THEN
  gs%Ip_ratio_target=-1.d99
  CALL oft_warn('P_norm adjustment requested, disabling Ip_ratio target')
END IF
IF(fit_Pscale.AND.gs%dflux_target>-1.d98)THEN
  gs%dflux_target=-1.d99
  CALL oft_warn('P_norm adjustment requested, disabling Dflux target')
END IF
!---Coefficient slots for targets, fixed for the whole fit
fit_Ip_target=(gs%Ip_target>0.d0)
fit_estore_target=(gs%estore_target>0.d0).AND.(.NOT.(fit_R0.OR.fit_Pscale))
!---Load constraints
gs_active=>gs
WRITE(*,*)
WRITE(*,'(A)')'*** Loading fit constraints ***'
CALL fit_load(inpath,conlist)
!---Count coefficients
ncofs=0
IF(gs%device%free)THEN
  IF(fit_FFPscale.OR.fit_Ip_target)ncofs = ncofs+1
ELSE
  ncofs=ncofs+1
  IF(fit_FFPscale)CALL oft_abort('Lambda cannot be fit in fixed boundary mode.', &
  'fit_gs',__FILE__)
END IF
IF(gs_active%I%ndofs>0.AND.fit_I)THEN
  ncofs = ncofs+gs_active%I%ndofs
END IF
IF(fit_Pscale.OR.fit_R0.OR.fit_estore_target)ncofs = ncofs+1
IF(fit_Z0)ncofs = ncofs + 1
IF(gs_active%P%ndofs>0.AND.fit_P)THEN
  ncofs = ncofs+gs_active%P%ndofs
END IF
ncond_active = 0
IF(fit_coils)ncofs = ncofs + gs_active%device%ncoils
IF(fit_F0)ncofs = ncofs + 1
!---
ALLOCATE(cofs(ncofs),cofs_scale(ncofs))
cofs_scale=1.0
offset=0
IF(gs%device%free)THEN
  IF(fit_FFPscale)THEN
    offset=1
    cofs(1)=gs_active%ffp_scale
  ELSE IF(fit_Ip_target)THEN
    offset=1
    cofs(1)=gs_active%Ip_target
    cofs_scale(1)=1.d0/gs_active%Ip_target ! Relative steps (fit_Ip_target: Ip_target > 0)
  END IF
ELSE
  offset=1
  IF(fit_Ip_target)THEN
    cofs(1)=gs_active%Ip_target
    cofs_scale(1)=1.d0/gs_active%Ip_target ! Relative steps (fit_Ip_target: Ip_target > 0)
  ELSE
    cofs(1)=gs_active%psiscale
    cofs_scale(1)=1.d0/ABS(gs_active%psiscale)
  END IF
  IF(fit_FFPscale)CALL oft_abort('Lambda cannot be fit in fixed boundary mode.', &
  'fit_gs',__FILE__)
END IF
IF(gs_active%I%ndofs>0.AND.fit_I)THEN
  js = offset; je = offset+gs_active%I%ndofs
  CALL gs_active%I%get_cofs(cofs(js+1:je))
  offset = je
END IF
IF(fit_R0)THEN
  cofs(offset+1)=gs_active%R0_target-gs_active%device%rmin
  cofs_scale(offset+1)=5.d0/(gs_active%device%spatial_bounds(2,1)-gs_active%device%spatial_bounds(1,1))
  offset=offset+1
ELSE IF(fit_Pscale)THEN
  cofs(offset+1)=gs_active%p_scale
  cofs_scale(offset+1)=1.d0/MAX(gs_active%p_scale,1.d-2)
  offset=offset+1
ELSE IF(fit_estore_target)THEN
  cofs(offset+1)=gs_active%estore_target
  cofs_scale(offset+1)=1.d0/MAX(gs_active%estore_target,1.d-2)
  offset=offset+1
END IF
IF(fit_Z0)THEN
  cofs(offset+1)=gs_active%Z0_target
  cofs_scale(offset+1)=40.d0/(gs_active%device%spatial_bounds(2,2)-gs_active%device%spatial_bounds(1,2))
  offset=offset+1
END IF
IF(gs_active%P%ndofs>0.AND.fit_P)THEN
  js = offset; je = offset+gs_active%P%ndofs
  CALL gs_active%P%get_cofs(cofs(js+1:je))
  offset = je
END IF
IF(fit_coils)THEN
  js = offset; je = offset+gs_active%device%ncoils
  ALLOCATE(curr_in(gs_active%device%ncoils))
  DO i=1,gs_active%device%ncoils
    curr_in(i)=gs_active%coil_currs(i)
    cofs(js+i)=0.d0
    cofs_scale(js+i) = 1.0/ABS(gs_active%coil_currs(i))
  END DO
  offset = je
END IF
IF(fit_F0)THEN
  cofs(offset+1) = gs_active%I%f_offset
  cofs_scale(offset+1) = 1.d0/MAX(ABS(gs_active%I%f_offset),1.d-2) ! Floor: F0 may start at zero
  offset = offset+1
END IF
!---Count constraints
ncons=SIZE(conlist)
ALLOCATE(error(ncons))
error=1.d99
WRITE(*,*)
WRITE(*,'(A)')'========================================'
WRITE(*,'(2A)')oft_indent,'Starting Fit:'
CALL oft_increase_indent
WRITE(*,'(2A,I4)')oft_indent,'# of free parameters   = ',ncofs
WRITE(*,'(2A,I4)')oft_indent,'# of constraints       = ',ncons
WRITE(*,*)
CALL oft_decrease_indent
!---
allocate(fjac(ncons,ncofs))
allocate(qtf(ncofs),wa1(ncofs),wa2(ncofs))
allocate(wa3(ncofs),wa4(ncons))
allocate(ipvt(ncofs))
!---
mode = 2
factor = 1.d0
maxfev = 100
ftol = 1.d-3
xtol = 1.d-3
gtol = 1.d-3
epsfcn = 1.d-3
nprint = 0
ldfjac = ncons
comp_var = .FALSE.
linearized_fit = .FALSE.
!------------------------------------------------------------------------------
! Load settings
!------------------------------------------------------------------------------
OPEN(NEWUNIT=io_unit,FILE=oft_env%ifile)
READ(io_unit,gs_fit_options,IOSTAT=ierr)
CLOSE(io_unit)
IF(ierr>0)CALL oft_abort('Error parsing "gs_fit_options" in input file.','fit_gs',__FILE__)
!---
chi_best=1.d99
ffp_scale_best = 1.d99
p_scale_best = 1.d99
vcont_best = 1.d99
ALLOCATE(cofs_best(ncofs))
cofs_best=cofs
CALL gs_active%psi%new(psi_best)
!---Load coefficient values
INQUIRE(EXIST=file_exists,FILE=TRIM(inpath)//'_cofs')
IF(file_exists)THEN
  OPEN(NEWUNIT=io_unit,FILE=TRIM(inpath)//'_cofs')
  READ(io_unit,*)i
  IF(i==ncofs)THEN
    READ(io_unit,*)cofs
    READ(io_unit,*)gs_active%p_scale,gs_active%vcontrol_val
  END IF
  CLOSE(io_unit)
ENDIF
IF(maxfev>0)THEN
  feval_count=0
  geval_count=0
  !---Initialize
  CALL fit_error(ncons,ncofs,cofs,error,info)
  ! gs_active%Ip_target=-1.d0
  ! IF(fit_FFPscale)cofs(1)=gs_active%ffp_scale
  IF(gs_active%device%ierr<0)CALL oft_abort('Initial equilibrium solve failed to converge','fit_gs',__FILE__)
  !---
  call lmder(fit_error_grad,ncons,ncofs,cofs,error,fjac,ldfjac, &
             ftol,xtol,gtol,maxfev,cofs_scale,mode,factor,nprint,info,nfev,njev, &
             ipvt,qtf,wa1,wa2,wa3,wa4)
  WRITE(*,'(A)')'========================================'
  WRITE(*,'(2A)')oft_indent,'Fit Complete '
  CALL oft_increase_indent
  WRITE(*,'(2A,ES11.3)')oft_indent,'Final error          =',SQRT(SUM(error**2))
  WRITE(*,'(3A)')oft_indent,'Termination reason:  ',minpack_exit_reason(info)
  CALL oft_decrease_indent
  WRITE(*,*)
  IF(SQRT(SUM(error**2))>chi_best)THEN
    cofs=cofs_best
    gs_active%p_scale=p_scale_best
    gs_active%vcontrol_val=vcont_best
    CALL gs_active%psi%add(0.d0,1.d0,psi_best)
  END IF
END IF
!---
feval_count=-1
IF(comp_var)THEN
  CALL fit_confidence(ncons,ncofs,cofs)
  CALL fit_error(ncons,ncofs,cofs,error,info)
ELSE
  CALL fit_error(ncons,ncofs,cofs,error,i)
END IF
!---
OPEN(NEWUNIT=io_unit,FILE=TRIM(outpath))
CALL fit_interp_setup(gs_active)
DO i=1,ncons
  WRITE(io_unit,'(I8,4ES20.12)')i,error(i),conlist(i)%con%eval(gs_active),conlist(i)%con%val, &
  conlist(i)%con%get_nax(gs_active)
END DO
CALL fit_interp_delete
CLOSE(io_unit)
OPEN(NEWUNIT=io_unit,FILE=TRIM(outpath)//'_cofs')
WRITE(io_unit,*)ncofs
WRITE(io_unit,*)cofs
WRITE(io_unit,*)gs_active%p_scale,gs_active%vcontrol_val
CLOSE(io_unit)
!---Cleanup
DO i=1,ncons
  IF(ASSOCIATED(conlist(i)%con))THEN
    CALL conlist(i)%con%destroy()
    DEALLOCATE(conlist(i)%con)
  END IF
END DO
DEALLOCATE(conlist)
CALL psi_best%delete
DEALLOCATE(cofs,cofs_scale,cofs_best,error,psi_best)
DEALLOCATE(fjac,qtf,wa1,wa2,wa3,wa4,ipvt)
IF(fit_coils)DEALLOCATE(curr_in)
CONTAINS
!------------------------------------------------------------------------------
!> Decode MINPACK exit flag info
!!
!! @param[out] info Error flag
!------------------------------------------------------------------------------
function minpack_exit_reason(info) result(exit_reason)
integer(4), intent(in) :: info
CHARACTER(LEN=OFT_ERROR_SLEN) :: exit_reason
! info = 0  improper input parameters.
!
! info = 1  both actual and predicted relative reductions
!           in the sum of squares are at most ftol.
!
! info = 2  relative error between two consecutive iterates
!           is at most xtol.
!
! info = 3  conditions for info = 1 and info = 2 both hold.
!
! info = 4  the cosine of the angle between fvec and any
!           column of the jacobian is at most gtol in
!           absolute value.
!
! info = 5  number of calls to fcn with iflag = 1 has
!           reached maxfev.
!
! info = 6  ftol is too small. no further reduction in
!           the sum of squares is possible.
!
! info = 7  xtol is too small. no further improvement in
!           the approximate solution x is possible.
!
! info = 8  gtol is too small. fvec is orthogonal to the
!           columns of the jacobian to machine precision.
SELECT CASE(info)
  CASE(0)
    exit_reason='Improper input parameters'
  CASE(1)
    exit_reason='Actual and predicted delta_rel(err) < ftol'
  CASE(2)
    exit_reason='delta_rel(err) < xtol'
  CASE(3)
    exit_reason='Actual and predicted delta_rel(err) < ftol and delta_rel(err) < xtol'
  CASE(4)
    exit_reason='Cosine of angle between fvec and any jacobian column < gtol'
  CASE(5)
    exit_reason='nfev > maxfev'
  CASE(6)
    exit_reason='ftol is too small. No further reduction possible'
  CASE(7)
    exit_reason='xtol is too small. No further reduction possible'
  CASE(8)
    exit_reason='gtol is too small. No further reduction possible'
  CASE DEFAULT
    exit_reason='Unknown reason'
END SELECT
end function minpack_exit_reason
END SUBROUTINE fit_gs
!---------------------------------------------------------------------------------
!> Estimate confidence in the fit from linearization
!---------------------------------------------------------------------------------
SUBROUTINE fit_confidence(m,n,cofs)
INTEGER(4), INTENT(in) :: m !< Needs docs
INTEGER(4), INTENT(in) :: n !< Needs docs
REAL(8), INTENT(in) :: cofs(n) !< Needs docs
INTEGER(4) :: i,info
REAL(8) :: sigma
REAL(8), ALLOCATABLE :: inv_mat(:,:),cof_tmp(:),error(:),err0(:),jac_mat(:,:)
ALLOCATE(inv_mat(n,n),cof_tmp(n),error(m),jac_mat(m,n),err0(m))
cof_tmp=cofs
CALL fit_error_grad(m,n,cof_tmp,err0,jac_mat,m,1)
CALL fit_error_grad(m,n,cof_tmp,err0,jac_mat,m,2)
sigma=SUM(err0**2)/REAL(m-n,8)
inv_mat=MATMUL(TRANSPOSE(jac_mat),jac_mat)
CALL lapack_matinv(n,inv_mat,info)
inv_mat = sigma*inv_mat
WRITE(*,*)'Confidence intervals'
DO i=1,n
  WRITE(*,'(4X,I3,2ES11.3)')i,cofs(i),inv_mat(i,i)
END DO
END SUBROUTINE fit_confidence
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_error(m,n,cofs,err,iflag)
INTEGER(4), INTENT(in) :: m !< Needs docs
INTEGER(4), INTENT(in) :: n !< Needs docs
REAL(8), INTENT(in) :: cofs(n) !< Needs docs
real(8), intent(out) :: err(m) !< Needs docs
integer(4), intent(inout) :: iflag !< Needs docs
REAL(8) :: jac_mat(m,n)
CALL fit_error_grad(m,n,cofs,err,jac_mat,m,1)
END SUBROUTINE fit_error
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_error_grad(m,n,cofs,err,jac_mat,ldjac_mat,iflag)
integer(4), intent(in) :: m !< Needs docs
integer(4), intent(in) :: n !< Needs docs
integer(4), intent(in) :: ldjac_mat !< Needs docs
real(8), intent(in) :: cofs(n) !< Needs docs
real(8), intent(inout) :: err(m) !< Errors (output for iflag=1, center errors input for iflag=2)
real(8), intent(inout) :: jac_mat(ldjac_mat,n) !< Jacobian (output for iflag=2, unchanged for iflag=1)
integer(4), intent(in) :: iflag !< Needs docs
logical :: plot_save
integer(4) :: i,j,js,je,offset,ierr
real(8) :: rel_err(m),abs_err(m),dx,dxi
real(8), allocatable :: cof_tmp(:),err_lin(:)
logical :: use_lin
real(8), save :: ffp_scale_in,p_scale_in,bounds_in(2,2),vcont_in,ip_target_in,estore_target_in
real(8), allocatable, save :: cofs_in(:)
class(oft_vector), pointer, save :: psi_center => NULL()
CHARACTER(LEN=80) :: err_reason
IF(.NOT.ASSOCIATED(psi_center))THEN
  ALLOCATE(cofs_in(n))
  cofs_in=cofs
  ffp_scale_in=gs_active%ffp_scale
  ip_target_in=gs_active%Ip_target
  p_scale_in=gs_active%p_scale
  estore_target_in=gs_active%estore_target
  ! bounds_in=gs_active%spatial_bounds
  bounds_in(:,1)=gs_active%plasma_bounds
  vcont_in=gs_active%vcontrol_val
  CALL gs_active%psi%new(psi_center)
  CALL psi_center%add(0.d0,1.d0,gs_active%psi)
END IF
!---
ALLOCATE(cof_tmp(n),err_lin(m))
!---lmder keeps its QR factor in jac_mat across function evaluations, so only set it for iflag=2
IF(iflag==1)THEN
  feval_count=feval_count+1
  IF(oft_env%pm)THEN
    IF(feval_count>0)THEN
      WRITE(*,'(2A,I5)')oft_indent,'Function evaluation',feval_count
    END IF
  END IF
  CALL oft_increase_indent
  IF(ANY(ieee_is_nan(cofs)))THEN
    WRITE(*,'(2A)')oft_indent,'Step failed: Bad parameters!'
    WRITE(*,*)
    CALL oft_decrease_indent
    err=1.d99
    RETURN
  END IF
  !---
  offset=0
  IF(gs_active%device%free)THEN
    IF(fit_FFPscale)THEN
      offset=1
      gs_active%ffp_scale=cofs(1)
    ELSE IF(fit_Ip_target)THEN
      offset=1
      gs_active%Ip_target=cofs(1)
    END IF
  ELSE
    offset=1
    IF(fit_Ip_target)THEN
      gs_active%Ip_target=cofs(1)
    ELSE
      gs_active%psiscale=cofs(1)
    END IF
  END IF
  IF(gs_active%I%ndofs>0.AND.fit_I)THEN
    js = offset; je = offset+gs_active%I%ndofs
    ierr=gs_active%I%set_cofs(cofs(js+1:je))
    IF(ierr<0)THEN
      WRITE(*,'(2A)')oft_indent,'Invalid I coefficients'
      CALL oft_increase_indent
      DO i=js+1,je
        WRITE(*,'(A,ES11.3)')oft_indent,cofs(i)
      END DO
      WRITE(*,*)
      CALL oft_decrease_indent
      DO i=1,m
        err(i)=conlist(i)%con%val*conlist(i)%con%wt
      END DO
      RETURN
    END IF
    offset = je
  END IF
  IF(fit_R0)THEN
    gs_active%R0_target=cofs(offset+1)+gs_active%device%rmin
    offset=offset+1
  ELSE IF(fit_Pscale)THEN
    gs_active%p_scale=cofs(offset+1)
    offset=offset+1
  ELSE IF(fit_estore_target)THEN
    gs_active%estore_target=cofs(offset+1)
    offset=offset+1
  END IF
  IF(fit_Z0)THEN
    gs_active%Z0_target=cofs(offset+1)
    offset=offset+1
  END IF
  IF(gs_active%P%ndofs>0.AND.fit_P)THEN
    js = offset; je = offset+gs_active%P%ndofs
    ierr=gs_active%P%set_cofs(cofs(js+1:je))
    IF(ierr<0)THEN
      WRITE(*,'(2A)')oft_indent,'Invalid P coefficients'
      CALL oft_increase_indent
      DO i=js+1,je
        WRITE(*,'(A,ES11.3)')oft_indent,cofs(i)
      END DO
      WRITE(*,*)
      CALL oft_decrease_indent
      DO i=1,m
        err(i)=conlist(i)%con%val*conlist(i)%con%wt
      END DO
      RETURN
    END IF
    offset = je
  END IF
  IF(fit_coils)THEN
    js = offset; je = offset+gs_active%device%ncoils
    DO i=1,gs_active%device%ncoils
      gs_active%coil_currs(i)=cofs(js+i)+curr_in(i)
    END DO
    offset = je
  END IF
  IF(fit_F0)gs_active%I%f_offset = cofs(offset+1)
  ! !---Centering
  ! ffp_scale_in=gs_active%ffp_scale
  ! ip_target_in=gs_active%Ip_target
  ! p_scale_in=gs_active%p_scale
  ! estore_target_in=gs_active%estore_target
  ! bounds_in=gs_active%spatial_bounds
  ! vcont_in=gs_active%vcontrol_val
  ! CALL psi_center%add(0.d0,1.d0,gs_active%psi)
  CALL run_err(.FALSE.,err,m,ierr)
  IF(ierr/=0)THEN
    CALL reset_eq
    err_reason=gs_err_reason(ierr)
  END IF
  !---
  abs_err=0.d0
  rel_err=0.d0
  CALL fit_interp_setup(gs_active)
  !$omp parallel do schedule(dynamic,1)
  DO i=1,m
    IF(conlist(i)%con%is_parallel())CYCLE
    abs_err(i)=(conlist(i)%con%val-conlist(i)%con%eval(gs_active))
    IF(ABS(conlist(i)%con%val)>1.d-10)rel_err(i)=abs_err(i)/conlist(i)%con%val
  END DO
  DO i=1,m
    IF(conlist(i)%con%is_parallel())THEN
      abs_err(i)=(conlist(i)%con%val-conlist(i)%con%eval(gs_active))
      IF(ABS(conlist(i)%con%val)>1.d-10)rel_err(i)=abs_err(i)/conlist(i)%con%val
    END IF
  END DO
  !---Unused constraints (weight zero) do not count in the printed maximum errors
  DO i=1,m
    IF(conlist(i)%con%wt<=0.d0)THEN
      abs_err(i)=0.d0
      rel_err(i)=0.d0
    END IF
  END DO
  CALL fit_interp_delete
  IF(ierr==0)THEN
    IF(SQRT(SUM(err**2))<chi_best)THEN
      chi_best=SQRT(SUM(err**2))
      cofs_best=cofs
      ffp_scale_best=gs_active%ffp_scale
      p_scale_best=gs_active%p_scale
      vcont_best=gs_active%vcontrol_val
      CALL psi_best%add(0.d0,1.d0,gs_active%psi)
    END IF
    ffp_scale_in=gs_active%ffp_scale
    ip_target_in=gs_active%Ip_target
    p_scale_in=gs_active%p_scale
    estore_target_in=gs_active%estore_target
    ! bounds_in=gs_active%spatial_bounds
    bounds_in(:,1)=gs_active%plasma_bounds
    vcont_in=gs_active%vcontrol_val
    CALL psi_center%add(0.d0,1.d0,gs_active%psi)
  END IF
  IF(oft_env%pm)THEN
    offset=0
    IF(ierr<0)THEN
      WRITE(*,'(3A)')oft_indent,'Step Failed: ',TRIM(err_reason)
    END IF
    WRITE(*,'(2A,ES11.3)')oft_indent,'FFp_scale         =',gs_active%ffp_scale
    WRITE(*,'(2A,ES11.3)')oft_indent,'P_scale           =',gs_active%p_scale
    IF(gs_active%R0_target>0.d0)THEN
      WRITE(*,'(2A,ES11.3)')oft_indent,'R0_target         =',gs_active%R0_target
    END IF
    IF(gs_active%Z0_target>-1.d98)THEN
      WRITE(*,'(2A,ES11.3)')oft_indent,'Z0_target         =',gs_active%Z0_target
    END IF
    IF(gs_active%device%free)THEN
      IF(fit_FFPscale)THEN
        offset=offset+1
      ELSE IF(fit_Ip_target)THEN
        WRITE(*,'(2A,ES11.3)')oft_indent,'Ip_target       =',gs_active%Ip_target/mu0
        offset=offset+1
      END IF
    ELSE
      IF(fit_Ip_target)THEN
        WRITE(*,'(2A,ES11.3)')oft_indent,'Ip_target       =',gs_active%Ip_target/mu0
      ELSE
        WRITE(*,'(2A,ES11.3)')oft_indent,'Psi_scale         =',gs_active%psiscale
      END IF
      offset=offset+1
    END IF
    IF(gs_active%I%ndofs>0.AND.fit_I)THEN
      js = offset; je = offset+gs_active%I%ndofs
      WRITE(*,'(2A)',ADVANCE="NO")oft_indent,'F_cofs            ='
      DO i=js+1,je
        WRITE(*,'(ES11.3)',ADVANCE="NO")cofs(i)
      END DO
      WRITE(*,*)
      offset = je
    END IF
    IF(fit_Pscale.OR.fit_R0.OR.fit_estore_target)offset=offset+1
    IF(fit_Z0)offset=offset+1
    IF(gs_active%P%ndofs>0.AND.fit_P)THEN
      js = offset; je = offset+gs_active%P%ndofs
      WRITE(*,'(2A)',ADVANCE="NO")oft_indent,'P_cofs            ='
      DO i=js+1,je
        WRITE(*,'(ES11.3)',ADVANCE="NO")cofs(i)
      END DO
      WRITE(*,*)
      offset=je
    END IF
    IF(ncond_active>0)THEN
      js = offset; je = offset+ncond_active
      WRITE(*,'(2A)',ADVANCE="NO")oft_indent,'Cond weights      ='
      DO i=js+1,je
        WRITE(*,'(ES11.3)',ADVANCE="NO")cofs(i)
      END DO
      WRITE(*,*)
      offset=je
    END IF
    IF(fit_coils)THEN
      js = offset; je = offset+gs_active%device%ncoils
      WRITE(*,'(2A)',ADVANCE="NO")oft_indent,'Coil currents [%]  ='
      DO i=js+1,je
        WRITE(*,'(100ES11.3)',ADVANCE="NO")cofs(i)/curr_in(i-js)
      END DO
      WRITE(*,*)
      offset = je
    END IF
    IF(fit_F0)THEN
      js = offset; je = offset+1
      WRITE(*,'(2A,ES11.3)')oft_indent,'f_offset          =',cofs(js+1)
      offset = je
    END IF
    IF(ierr==0)THEN
      WRITE(*,'(2A,ES11.3)')oft_indent,'Maximum Rel Error =',MAXVAL(ABS(rel_err))
      WRITE(*,'(2A,ES11.3)')oft_indent,'Maximum Abs Error =',MAXVAL(ABS(abs_err))
      WRITE(*,'(2A,ES11.3)')oft_indent,'Total Weighted Error   =',SQRT(SUM(err**2))
      WRITE(*,'(2A,ES11.3)')oft_indent,'RMS Weighted Error     =',SQRT(SUM(err**2)/REAL(m,4))
    END IF
    WRITE(*,*)
  END IF
  CALL oft_decrease_indent
  IF(ANY(ieee_is_nan(err)))THEN
    WRITE(*,'(2A)')oft_indent,'Evaluation failed: NaN detected'
    err=1.d99
  END IF
ELSE
  IF(oft_env%pm)THEN
    geval_count=geval_count+1
    IF(geval_count>0)THEN
      WRITE(*,'(2A,I5)')oft_indent,'Gradient evaluation ',geval_count
    END IF
  END IF
  CALL oft_increase_indent
  plot_save=gs_active%device%plot_final; gs_active%device%plot_final=.FALSE.
  jac_mat=0.d0
  !---Frozen-source step at the unperturbed coefficients, the reference for linearized columns, since a
  !---converged equilibrium is a fixed point of the step only to within the solver tolerance
  use_lin=linearized_fit
  IF(use_lin)THEN
    CALL reset_eq
    CALL run_err(.TRUE.,err_lin,m,ierr,use_lin)
    IF(.NOT.use_lin)CALL oft_warn('Linearized step failed at the Jacobian center, using full solves for this Jacobian')
  END IF
  !---
  offset=0
  dxi = 1.d-2
  IF(gs_active%device%free)THEN
    IF(fit_FFPscale)THEN
      CALL reset_eq
      dx = dxi/cofs_scale(offset+1)
      gs_active%ffp_scale=cofs(offset+1) + dx
      CALL jac_column(.FALSE.,offset+1,dx)
      gs_active%ffp_scale=cofs(offset+1)
      offset=1
    ELSE IF(fit_Ip_target)THEN
      CALL reset_eq
      dx = dxi/cofs_scale(offset+1)
      gs_active%Ip_target=cofs(offset+1) + dx
      CALL jac_column(.FALSE.,offset+1,dx)
      gs_active%Ip_target=cofs(offset+1)
      offset=1
    END IF
  ELSE
    IF(fit_Ip_target)THEN
      CALL reset_eq
      dx = dxi/cofs_scale(offset+1)
      gs_active%Ip_target=cofs(offset+1) + dx
      CALL jac_column(.FALSE.,offset+1,dx)
      gs_active%Ip_target=cofs(offset+1)
    ELSE
      CALL reset_eq
      dx = dxi/cofs_scale(offset+1)
      gs_active%psiscale=cofs(offset+1) + dx
      CALL jac_column(linearized_fit,offset+1,dx)
      gs_active%psiscale=cofs(offset+1)
    END IF
    offset=1
  END IF
  IF(gs_active%I%ndofs>0.AND.fit_I)THEN
    js = offset; je = offset+gs_active%I%ndofs
    cof_tmp(1:je-js)=cofs(js+1:je)
    DO j=1,je-js
      CALL reset_eq
      dx = dxi/cofs_scale(js+j)
      cof_tmp(j)=cofs(js+j) + dx
      ierr=gs_active%I%set_cofs(cof_tmp(1:je-js))
      cof_tmp(j)=cofs(js+j)
      IF(ierr<0)THEN
        WRITE(*,'(2A)')oft_indent,'Invalid I coefficients'
        CALL oft_increase_indent
        DO i=js+1,je
          WRITE(*,'(A,ES11.3)')oft_indent,cofs(i)
        END DO
        WRITE(*,*)
        CALL oft_decrease_indent
        DO i=1,m
          jac_mat(i,js+j)=conlist(i)%con%val*conlist(i)%con%wt
        END DO
        jac_mat(:,js+j)=(jac_mat(:,js+j)-err)/dx
      ELSE
        CALL jac_column(linearized_fit,js+j,dx)
      END IF
    END DO
    cof_tmp(1:je-js)=cofs(js+1:je)
    ierr=gs_active%I%set_cofs(cof_tmp(1:je-js))
    offset = je
  END IF
  IF(fit_R0)THEN
    CALL reset_eq
    dx = 2.0*dxi/cofs_scale(offset+1)
    gs_active%R0_target=cofs(offset+1)+gs_active%device%rmin + dx
    CALL jac_column(.FALSE.,offset+1,dx)
    gs_active%R0_target=cofs(offset+1)+gs_active%device%rmin
    offset=offset+1
  ELSE IF(fit_Pscale)THEN
    CALL reset_eq
    dx = dxi/cofs_scale(offset+1)
    gs_active%p_scale=cofs(offset+1) + dx
    CALL jac_column(linearized_fit,offset+1,dx)
    gs_active%p_scale=cofs(offset+1)
    offset=offset+1
  ELSE IF(fit_estore_target)THEN
    CALL reset_eq
    dx = dxi/cofs_scale(offset+1)
    gs_active%estore_target=cofs(offset+1) + dx
    CALL jac_column(linearized_fit,offset+1,dx)
    gs_active%estore_target=cofs(offset+1)
    offset=offset+1
  END IF
  IF(fit_Z0)THEN
    CALL reset_eq
    dx = 50.0*dxi/cofs_scale(offset+1)
    gs_active%Z0_target=cofs(offset+1) + dx
    CALL jac_column(.FALSE.,offset+1,dx)
    gs_active%Z0_target=cofs(offset+1)
    offset=offset+1
  END IF
  IF(gs_active%P%ndofs>0.AND.fit_P)THEN
    js = offset; je = offset+gs_active%P%ndofs
    cof_tmp(1:je-js)=cofs(js+1:je)
    DO j=1,je-js
      CALL reset_eq
      dx = dxi/cofs_scale(js+j)
      cof_tmp(j)=cofs(js+j) + dx
      ierr=gs_active%P%set_cofs(cof_tmp(1:je-js))
      cof_tmp(j)=cofs(js+j)
      IF(ierr<0)THEN
        WRITE(*,'(2A)')oft_indent,'Invalid P coefficients'
        CALL oft_increase_indent
        DO i=js+1,je
          WRITE(*,'(A,ES11.3)')oft_indent,cofs(i)
        END DO
        WRITE(*,*)
        CALL oft_decrease_indent
        DO i=1,m
          jac_mat(i,js+j)=conlist(i)%con%val*conlist(i)%con%wt
        END DO
        jac_mat(:,js+j)=(jac_mat(:,js+j)-err)/dx
      ELSE
        CALL jac_column(linearized_fit,js+j,dx)
      END IF
    END DO
    cof_tmp(1:je-js)=cofs(js+1:je)
    ierr=gs_active%P%set_cofs(cof_tmp(1:je-js))
    offset = je
  END IF
  IF(fit_coils)THEN
    js = offset; je = offset+gs_active%device%ncoils
    DO j=1,gs_active%device%ncoils
      CALL reset_eq
      dx = dxi/cofs_scale(js+j)
      gs_active%coil_currs(j)=cofs(js+j)+curr_in(j)+dx
      CALL jac_column(linearized_fit,js+j,dx)
      gs_active%coil_currs(j)=cofs(js+j)+curr_in(j)
    END DO
    offset = je
  END IF
  IF(fit_F0)THEN
    CALL reset_eq
    dx = dxi/cofs_scale(offset+1)
    gs_active%I%f_offset = cofs(offset+1) + dx
    CALL jac_column(linearized_fit,offset+1,dx)
    gs_active%I%f_offset = cofs(offset+1)
    offset = offset+1
  END IF
  gs_active%device%plot_final=plot_save
  CALL oft_decrease_indent
  IF(ANY(ieee_is_nan(jac_mat)))THEN
    CALL oft_abort("Gradient failed: NaN detected", "fit_error_grad", __FILE__)
  END IF
  WRITE(*,*)
END IF
!---Centering
CALL reset_eq
DEALLOCATE(cof_tmp,err_lin)
CONTAINS
!
!> Evaluate Jacobian column k by a finite difference of size dx, from a frozen-source step if linear is
!! set (and the step at the center succeeded) or a full solve otherwise
SUBROUTINE jac_column(linear,k,dx)
LOGICAL, INTENT(in) :: linear
INTEGER(4), INTENT(in) :: k
REAL(8), INTENT(in) :: dx
LOGICAL :: lin_used
CALL run_err(linear.AND.use_lin,jac_mat(:,k),m,ierr,lin_used)
!---Difference a frozen-source step against the step at the center, and a full solve against the solution
IF(lin_used)THEN
  jac_mat(:,k)=(jac_mat(:,k)-err_lin)/dx
ELSE
  jac_mat(:,k)=(jac_mat(:,k)-err)/dx
END IF
END SUBROUTINE jac_column
!
SUBROUTINE reset_eq
gs_active%ffp_scale=ffp_scale_in
gs_active%Ip_target=ip_target_in
gs_active%p_scale=p_scale_in
gs_active%estore_target=estore_target_in
! gs_active%spatial_bounds=bounds_in
gs_active%plasma_bounds=bounds_in(:,1)
gs_active%vcontrol_val=vcont_in
CALL gs_active%psi%add(0.d0,1.d0,psi_center)
END SUBROUTINE reset_eq
END SUBROUTINE fit_error_grad
!
SUBROUTINE run_err(linear,err,m,ierr,lin_used)
LOGICAL, INTENT(in) :: linear
INTEGER(4), INTENT(in) :: m
REAL(8), INTENT(inout) :: err(m)
INTEGER(4), INTENT(out) :: ierr
LOGICAL, OPTIONAL, INTENT(out) :: lin_used !< Result is from a frozen-source step (not a full solve)
INTEGER(4) :: i
REAL(8) :: ffp_scalein,state_save(3),bounds_save(2)
REAL(8), ALLOCATABLE :: currs_save(:)
LOGICAL :: pm_save
CLASS(oft_vector), POINTER :: psi_save
!---
ffp_scalein=gs_active%ffp_scale
pm_save=oft_env%pm; oft_env%pm=fit_pm
IF(PRESENT(lin_used))lin_used=.FALSE.
IF(linear)THEN
  !---Save the starting state, so a failed frozen-source step can be retried with a full solve
  NULLIFY(psi_save)
  CALL gs_active%psi%new(psi_save)
  CALL psi_save%add(0.d0,1.d0,gs_active%psi)
  state_save=[gs_active%ffp_scale,gs_active%p_scale,gs_active%vcontrol_val]
  bounds_save=gs_active%plasma_bounds
  ALLOCATE(currs_save(gs_active%device%ncoils))
  currs_save=gs_active%coil_currs(1:gs_active%device%ncoils)
  call gs_active%device%lin_solve(gs_active,ierr)
  IF(ierr>=0.AND.PRESENT(lin_used))lin_used=.TRUE.
  IF(ierr<0)THEN
    CALL oft_warn('Linearized step failed ('//TRIM(gs_err_reason(ierr))//'), using a full solve')
    CALL gs_active%psi%add(0.d0,1.d0,psi_save)
    gs_active%ffp_scale=state_save(1)
    gs_active%p_scale=state_save(2)
    gs_active%vcontrol_val=state_save(3)
    gs_active%plasma_bounds=bounds_save
    gs_active%coil_currs(1:gs_active%device%ncoils)=currs_save
    call gs_active%device%solve(gs_active,ierr)
  END IF
  CALL psi_save%delete
  DEALLOCATE(psi_save,currs_save)
ELSE
  call gs_active%device%solve(gs_active,ierr)
END IF
oft_env%pm=pm_save
IF(ierr<0)THEN
  CALL gs_active%psi%set(0.d0)
  DO i=1,m
    err(i)=conlist(i)%con%val*conlist(i)%con%wt*2.d0
  END DO
  IF(.NOT.gs_active%device%free)gs_active%ffp_scale=ffp_scalein
ELSE
  CALL fit_interp_setup(gs_active) ! Outside the parallel loop: evaluations only read the interpolators
  !$omp parallel do schedule(dynamic,1)
  DO i=1,m
    IF(conlist(i)%con%is_parallel())CYCLE
    err(i)=fit_con_error(conlist(i)%con,gs_active)
  END DO
  DO i=1,m
    IF(conlist(i)%con%is_parallel())THEN
      err(i)=fit_con_error(conlist(i)%con,gs_active)
    END IF
  END DO
  CALL fit_interp_delete
END IF
END SUBROUTINE run_err
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_load(filename,cons)
CHARACTER(LEN=*), INTENT(in) :: filename !< Needs docs
TYPE(fit_constraint_ptr), POINTER, INTENT(out) :: cons(:) !< Needs docs
!---
TYPE(coil_constraint), POINTER :: coil_con
TYPE(coil_total_constraint), POINTER :: coil_total_con
TYPE(field_constraint), POINTER :: field_con
TYPE(flux_constraint), POINTER :: flux_con
TYPE(saddle_constraint), POINTER :: saddle_con
TYPE(itor_constraint), POINTER :: itor_con
TYPE(dflux_constraint), POINTER :: dflux_con
TYPE(press_constraint), POINTER :: press_con
! TYPE(injlam_constraint), POINTER :: injlam_con
TYPE(q_constraint), POINTER :: q_con
TYPE(mse_constraint), POINTER :: mse_con
TYPE(flfield_constraint), POINTER :: flfield_con
!---
INTEGER(4) :: i,j,k,n,m,npsi,io_unit,ncons,neddy
REAL(8) :: rtmp(2)
REAL(8), ALLOCATABLE :: nax_corr(:,:),nax_tmp(:,:)
CHARACTER(LEN=2) :: num_str
LOGICAL :: file_exists
CALL oft_increase_indent()
!---
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
READ(io_unit,*)n
!---
ncons=n
! IF(fit_coils)ncons=n+gs_active%device%ncoils
! IF(gs_active%Z0_target>-1.d98)ncons=ncons+1
ALLOCATE(cons(ncons))
j=1
!---
! IF(fit_coils)THEN
!   DO i=1,gs_active%device%ncoils
!     ALLOCATE(coil_con)
!     coil_con%coil=i
!     coil_con%val=gs_active%coil_currs(i)/mu0
!     coil_con%wt=ABS(1.d0/(.05d0*coil_con%val))
!     cons(j)%con=>coil_con
!     j=j+1
!   END DO
! END IF
! IF(gs_active%Z0_target>-1.d98)THEN
!   ALLOCATE(vcont_constraint::cons(j)%con)
!   cons(j)%con%val=0.d0
!   cons(j)%con%wt=2.d-8
!   j=j+1
! END IF
!---Load
neddy=0
DO i=1,n
  READ(io_unit,*,END=300)
  READ(io_unit,*,END=300)m
  SELECT CASE(m)
    CASE(1)
      ALLOCATE(field_con)
      READ(io_unit,*,END=300)rtmp,field_con%phi
      READ(io_unit,*,END=300)field_con%v
      READ(io_unit,*,END=300)field_con%val,field_con%wt
      field_con%r(1:2)=rtmp
      neddy=neddy+1
      cons(j)%con=>field_con
    CASE(2)
      ALLOCATE(itor_con)
      READ(io_unit,*,END=300)itor_con%val,itor_con%wt
      cons(j)%con=>itor_con
    ! CASE(4)
    !   ALLOCATE(injlam_con)
    !   READ(io_unit,*,END=300)injlam_con%val,injlam_con%wt
    !   cons(j)%con=>injlam_con
    ! CASE(5)
    CASE(7)
      ALLOCATE(flux_con)
      READ(io_unit,*,END=300)rtmp
      READ(io_unit,*,END=300)flux_con%val,flux_con%wt
      flux_con%r(1:2)=rtmp
      cons(j)%con=>flux_con
    CASE(8)
      ALLOCATE(dflux_con)
      READ(io_unit,*,END=300)dflux_con%val,dflux_con%wt
      cons(j)%con=>dflux_con
    CASE(9)
      ALLOCATE(press_con)
      READ(io_unit,*,END=300)rtmp
      READ(io_unit,*,END=300)press_con%val,press_con%wt
      press_con%r(1:2)=rtmp
      cons(j)%con=>press_con
    CASE(10)
      ALLOCATE(q_con)
      READ(io_unit,*,END=300)q_con%type,q_con%loc
      READ(io_unit,*,END=300)q_con%val,q_con%wt
      cons(j)%con=>q_con
    CASE(11)
      ALLOCATE(saddle_con)
      READ(io_unit,*,END=300)rtmp
      saddle_con%r(1:2,1)=rtmp
      READ(io_unit,*,END=300)rtmp
      saddle_con%r(1:2,2)=rtmp
      READ(io_unit,*,END=300)saddle_con%width
      READ(io_unit,*,END=300)saddle_con%val,saddle_con%wt
      neddy=neddy+1
      cons(j)%con=>saddle_con
    CASE(12)
      ALLOCATE(coil_con)
      READ(io_unit,*,END=300)coil_con%coil
      READ(io_unit,*,END=300)coil_con%val,coil_con%wt
      cons(j)%con=>coil_con
    CASE(15)
      ALLOCATE(coil_total_con)
      READ(io_unit,*,END=300)coil_total_con%coil
      READ(io_unit,*,END=300)coil_total_con%val,coil_total_con%wt
      cons(j)%con=>coil_total_con
    CASE(13)
      ALLOCATE(mse_con)
      READ(io_unit,*,END=300)rtmp,mse_con%phi
      READ(io_unit,*,END=300)mse_con%coefs
      READ(io_unit,*,END=300)mse_con%efield
      READ(io_unit,*,END=300)mse_con%quantity
      READ(io_unit,*,END=300)mse_con%val,mse_con%wt
      IF((mse_con%quantity<1).OR.(mse_con%quantity>2))CALL oft_abort('Invalid MSE quantity.','fit_load',__FILE__)
      mse_con%r(1:2)=rtmp
      cons(j)%con=>mse_con
    CASE(14)
      ALLOCATE(flfield_con)
      READ(io_unit,*,END=300)rtmp,flfield_con%phi
      READ(io_unit,*,END=300)flfield_con%v
      READ(io_unit,*,END=300)flfield_con%length,flfield_con%npts
      READ(io_unit,*,END=300)flfield_con%val,flfield_con%wt
      IF(flfield_con%npts<1)CALL oft_abort('Invalid number of probe averaging points.','fit_load',__FILE__)
      IF((flfield_con%length/=0.d0).AND.(ABS(flfield_con%v(1))+ABS(flfield_con%v(3))<=0.d0)) &
        CALL oft_abort('Finite-length probe requires a poloidal normal component.','fit_load',__FILE__)
      flfield_con%r(1:2)=rtmp
      neddy=neddy+1
      cons(j)%con=>flfield_con
    CASE DEFAULT
      CALL oft_abort('Invalid constraint type.','fit_load',__FILE__)
  END SELECT
  j=j+1
  IF(j>ncons)EXIT
END DO
CLOSE(io_unit)
!---Load non-axisymmetric corrections
j=0
DO i=1,gs_active%device%ncond_regs
  j=MAX(j,gs_active%device%cond_regions(i)%neigs)
END DO
ALLOCATE(nax_corr(gs_active%device%ncond_eigs,neddy),nax_tmp(j,neddy))
nax_corr=0.d0
IF(ANY(ABS(nax_corr)>0.d0))THEN
  k=0
  DO i=1,ncons
    CALL cons(i)%con%setup_comp()
    IF(cons(i)%con%ncomp==0)CYCLE
    k=k+1
    IF(ANY(ABS(nax_corr(:,k))>0.d0))THEN
      IF(oft_debug_print(1))WRITE(*,'(2A,2I4)')oft_indent,'Non-ax correction: ',i,k
      ALLOCATE(cons(i)%con%nax_corr(gs_active%device%ncond_eigs))
      cons(i)%con%nax_corr=nax_corr(:,k)
    END IF
  END DO
END IF
DEALLOCATE(nax_corr)
DO j=1,ncons
  cons(j)%con%wt=MAX(0.d0, cons(j)%con%wt)
END DO
CALL oft_decrease_indent()
RETURN
300 CALL oft_abort('EOF reached while reading constraints', &
                   'fit_load',__FILE__)
END SUBROUTINE fit_load
!---------------------------------------------------------------------------------
!> Weighted error of a constraint, zero for an unused constraint (weight zero) even where its modeled signal is
!! not finite, so an unused row never enters the fit
!---------------------------------------------------------------------------------
FUNCTION fit_con_error(con,gs,model) RESULT(err)
CLASS(fit_constraint), INTENT(inout) :: con !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Weighted error
err=con%error(gs,model)
IF(con%wt<=0.d0)err=0.d0
END FUNCTION fit_con_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_dummy_error(self,gs,model) RESULT(err)
CLASS(fit_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
CALL oft_abort('No constraint type specified.','fit_dummy_error',__FILE__)
err=0.d0
IF(PRESENT(model))model=0.d0
END FUNCTION fit_dummy_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_dummy_eval(self,gs) RESULT(val)
CLASS(fit_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
CALL oft_abort('No constraint type specified.','fit_dummy_eval',__FILE__)
val=0.d0
END FUNCTION fit_dummy_eval
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_dummy_nax_corr(self,gs) RESULT(val)
CLASS(fit_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
val = 0.d0
IF(ASSOCIATED(self%nax_corr))val = DOT_PRODUCT(self%nax_corr,gs%device%cond_weights)
END FUNCTION fit_dummy_nax_corr
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_dummy_setup_comp(self)
CLASS(fit_constraint), INTENT(inout) :: self !< Needs docs
END SUBROUTINE fit_dummy_setup_comp
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_dummy_parallel(self) RESULT(is_parallel)
CLASS(fit_constraint), INTENT(inout) :: self !< Needs docs
LOGICAL :: is_parallel !< Needs docs
is_parallel=.FALSE.
END FUNCTION fit_dummy_parallel
!---------------------------------------------------------------------------------
!> Locate evaluation points (nothing to locate for constraints without a location)
!---------------------------------------------------------------------------------
SUBROUTINE fit_dummy_locate(self,gs)
CLASS(fit_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
END SUBROUTINE fit_dummy_locate
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_destroy(self)
CLASS(fit_constraint), INTENT(inout) :: self !< Needs docs
IF(ASSOCIATED(self%nax_corr))DEALLOCATE(self%nax_corr)
IF(ASSOCIATED(self%comp_r))DEALLOCATE(self%comp_r)
IF(ASSOCIATED(self%comp_n))DEALLOCATE(self%comp_n)
END SUBROUTINE fit_destroy
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_coil_error(self,gs,model) RESULT(err)
CLASS(coil_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
err = (gs%coil_currs(self%coil)/mu0 - self%val)*self%wt
IF(PRESENT(model))model=self%eval(gs)
END FUNCTION fit_coil_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_coil_eval(self,gs) RESULT(val)
CLASS(coil_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
val = gs%coil_currs(self%coil)/mu0
END FUNCTION fit_coil_eval
!---------------------------------------------------------------------------------
!> Compute coil total current constraint error, with the sign of \ref fit_coil_error
!---------------------------------------------------------------------------------
FUNCTION fit_coil_total_error(self,gs,model) RESULT(err)
CLASS(coil_total_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Weighted error (model - value)*weight
REAL(8) :: total
total = self%eval(gs)
err = (total - self%val)*self%wt
IF(PRESENT(model))model=total
END FUNCTION fit_coil_total_error
!---------------------------------------------------------------------------------
!> Evaluate coil total current constraint: the coil's current plus its share of the virtual vertical stability
!! coil [A] (the quantity returned by `tokamaker_get_coil_currents`)
!---------------------------------------------------------------------------------
FUNCTION fit_coil_total_eval(self,gs) RESULT(val)
CLASS(coil_total_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
REAL(8) :: val !< Total coil current [A]
val = (gs%coil_currs(self%coil) + gs%device%coil_vcont(self%coil)*gs%vcontrol_val)/mu0
END FUNCTION fit_coil_total_eval
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_vcont_error(self,gs,model) RESULT(err)
CLASS(vcont_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
err = (gs%vcontrol_val - self%val)*self%wt
IF(PRESENT(model))model=self%eval(gs)
END FUNCTION fit_vcont_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_vcont_eval(self,gs) RESULT(val)
CLASS(vcont_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
val = gs%vcontrol_val
END FUNCTION fit_vcont_eval
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_q_error(self,gs,model) RESULT(err)
CLASS(q_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
REAL(8) :: qval
qval = self%eval(gs)
IF(PRESENT(model))model=qval
IF(qval<-1.d98)THEN ! Trace failed (-1.d99), skip the constraint
  CALL oft_warn('fit_q_error: q trace failed, constraint skipped')
  err = 0.d0
  RETURN
END IF
err = (qval - self%val)*self%wt
IF(self%type==-1.AND.qval>self%val)err=0.d0
END FUNCTION fit_q_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_q_eval(self,gs) RESULT(val)
CLASS(q_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
INTEGER(4) :: j
INTEGER(4), PARAMETER :: npsi=30
REAL(8) :: qmin,qmax,qprof(npsi),psi_q(npsi),dl,rbounds(2,2),zbounds(2,2),psi0,psi1
psi0=0.d0; psi1=1.d0
! IF(gs%plasma_bounds(1)>-1.d98)THEN
  ! psi0=gs%plasma_bounds(1); psi1=gs%plasma_bounds(2)
  psi0 = psi0 + (psi1-psi0)*2.d-2
  psi1 = psi1 + (psi0-psi1)*2.d-2
! ELSE
!   IF(.NOT.gs%free)psi0 = psi0 + (psi1-psi0)*2.d-2
! END IF
!
val = -1.d99 ! Returned if no surface traced
IF(ABS(self%type)==1)THEN
  do j=2,31
    psi_q(j-1)=(psi1-psi0)*((j-1)/REAL(npsi,8)) + psi0
  end do
  CALL gs_get_qprof(gs,npsi,psi_q,qprof)
  IF(ALL(qprof<-1.d98))RETURN
  qmin = MINVAL(qprof,MASK=qprof>-1.d98)
  qmax = MAXVAL(qprof,MASK=qprof>-1.d98)
  IF(qmax<0.d0)THEN
    val = ABS(qmax)
  ELSE
    val = qmin
  END IF
ELSEIF(self%type==2)THEN
  do j=2,31
    psi_q(j-1)=(psi1-psi0)*((j-1)/REAL(npsi,8)) + psi0
  end do
  CALL gs_get_qprof(gs,npsi,psi_q,qprof)
  IF(ALL(qprof<-1.d98))RETURN
  qmin = MINVAL(qprof,MASK=qprof>-1.d98)
  qmax = MAXVAL(qprof,MASK=qprof>-1.d98)
  IF(qmax<0.d0)THEN
    val = ABS(qmin)
  ELSE
    val = qmax
  END IF
ELSEIF(self%type==3)THEN
  psi_q(1)=self%loc
  CALL gs_get_qprof(gs,1,psi_q,qprof)
  val = qprof(1)
  ! val = ABS(linterp(qprof(2,:), qprof(1,:), 30, self%loc))
END IF
END FUNCTION fit_q_eval
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_q_parallel(self) RESULT(is_parallel)
CLASS(q_constraint), INTENT(inout) :: self !< Needs docs
LOGICAL :: is_parallel !< Needs docs
is_parallel=.TRUE.
END FUNCTION fit_q_parallel
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_field_error(self,gs,model) RESULT(err)
CLASS(field_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
err = self%eval(gs)
IF(PRESENT(model))model=err
IF(ASSOCIATED(self%nax_corr))err=err+DOT_PRODUCT(self%nax_corr,gs%device%cond_weights)
err = (self%val - err)*self%wt
END FUNCTION fit_field_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_field_eval(self,gs) RESULT(val)
CLASS(field_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
REAL(8) :: btmp(3)
IF(self%cell==0)CALL fit_locate_point(gs%device%mesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
CALL fit_bvec_eval(gs,self%cell,self%f,self%r,btmp)
!---
val = DOT_PRODUCT(btmp,self%v)
END FUNCTION fit_field_eval
!---------------------------------------------------------------------------------
!> Locate field constraint point in the mesh
!---------------------------------------------------------------------------------
SUBROUTINE fit_field_locate(self,gs)
CLASS(field_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
IF(self%cell==0)CALL fit_locate_point(gs%device%mesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
END SUBROUTINE fit_field_locate
!---------------------------------------------------------------------------------
!> Find the mesh cell containing a constraint point
!!
!! A point outside the mesh is moved to the nearest boundary node; the move is counted in `nproj` and its
!! distance kept in `proj_dist` if it is the largest so far
!---------------------------------------------------------------------------------
SUBROUTINE fit_locate_point(smesh,r,cell,f,nproj,proj_dist)
CLASS(oft_bmesh), INTENT(in) :: smesh !< Mesh
REAL(8), INTENT(inout) :: r(3) !< Location of the point (R, Z, 0); replaced by the boundary node if projected
INTEGER(4), INTENT(inout) :: cell !< Cell containing the point (0 on input)
REAL(8), INTENT(out) :: f(3) !< Logical coordinates of the point in `cell`
INTEGER(4), INTENT(inout) :: nproj !< Number of points moved onto the boundary
REAL(8), INTENT(inout) :: proj_dist !< Largest distance a point was moved [m]
REAL(8) :: rmin,rdiff
INTEGER(4) :: i,ip
CALL bmesh_findcell(smesh,cell,r,f)
IF((MINVAL(f)<-1.d-6).OR.(MAXVAL(f)>1.d0+1.d-6))THEN
  ip=0
  rmin=1.d99
  DO i=1,smesh%nbp
    rdiff=SUM((r-smesh%r(:,smesh%lbp(i)))**2)
    IF(rdiff<rmin)THEN
      rmin=rdiff
      ip=i
    END IF
  END DO
  IF(oft_debug_print(1))WRITE(*,*)'Point projected',r,smesh%r(:,smesh%lbp(ip))
  nproj=nproj+1
  proj_dist=MAX(proj_dist,SQRT(rmin))
  r=smesh%r(:,smesh%lbp(ip))
  cell=0
  CALL bmesh_findcell(smesh,cell,r,f)
END IF
END SUBROUTINE fit_locate_point
!---------------------------------------------------------------------------------
!> Set up the flux and flux gradient interpolators shared by all constraint evaluations of one pass
!!
!! Called outside any parallel region before a pass over the constraints, and paired with
!! \ref fit_interp_delete after it; \f$ \psi \f$ must not change in between. Evaluations, also from several
!! threads, only read the interpolators.
!---------------------------------------------------------------------------------
SUBROUTINE fit_interp_setup(gs)
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
IF(ASSOCIATED(fit_psi_interp%vals))CALL oft_abort('Interpolators already set up','fit_interp_setup',__FILE__)
fit_psi_interp%u=>gs%psi
CALL fit_psi_interp%setup(gs%device%fe_rep)
CALL fit_gpsi_interp%shared_setup(fit_psi_interp)
END SUBROUTINE fit_interp_setup
!---------------------------------------------------------------------------------
!> Delete the interpolators set up by \ref fit_interp_setup
!---------------------------------------------------------------------------------
SUBROUTINE fit_interp_delete
CALL fit_gpsi_interp%delete()
CALL fit_psi_interp%delete()
END SUBROUTINE fit_interp_delete
!---------------------------------------------------------------------------------
!> Check that the shared interpolators are set up on the flux of `gs`
!---------------------------------------------------------------------------------
SUBROUTINE fit_interp_check(gs,caller)
TYPE(gs_equil), INTENT(in) :: gs !< Equilibrium
CHARACTER(LEN=*), INTENT(in) :: caller !< Calling routine (for the error message)
IF(.NOT.ASSOCIATED(fit_psi_interp%u,gs%psi))CALL oft_abort('Interpolators not set up for this equilibrium', &
  caller,__FILE__)
END SUBROUTINE fit_interp_check
!---------------------------------------------------------------------------------
!> Evaluate the magnetic field \f$ (B_R, B_\phi, B_Z) \f$ at a point already located in the mesh
!!
!! The toroidal field uses \f$ F(\psi) \f$ at the point (no in-plasma test), as all field constraints do
!---------------------------------------------------------------------------------
SUBROUTINE fit_bvec_eval(gs,cell,f,r,btmp)
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
INTEGER(4), INTENT(in) :: cell !< Cell containing the point
REAL(8), INTENT(in) :: f(3) !< Logical coordinates of the point in `cell`
REAL(8), INTENT(in) :: r(3) !< Location of the point (R, Z, 0)
REAL(8), INTENT(out) :: btmp(3) !< Field \f$ (B_R, B_\phi, B_Z) \f$ [T]
REAL(8) :: goptmp(3,3),v,psi(1),gpsi(3)
CALL fit_interp_check(gs,'fit_bvec_eval')
CALL gs%device%mesh%jacobian(cell,f,goptmp,v)
CALL fit_psi_interp%interp(cell,f,goptmp,psi)
CALL fit_gpsi_interp%interp(cell,f,goptmp,gpsi)
btmp(1)= -gs%psiscale*gpsi(2)/r(1)
IF(gs%mode==0)THEN
  btmp(2)= gs%psiscale*(gs%ffp_scale*gs%I%f(psi(1))+gs%I%f_offset)/r(1)
ELSE
  btmp(2)=gs%psiscale*SIGN(1.d0,gs%I%f_offset)*SQRT(gs%ffp_scale*gs%I%f(psi(1)) + gs%I%f_offset**2)/r(1)
END IF
btmp(3)= gs%psiscale*gpsi(1)/r(1)
END SUBROUTINE fit_bvec_eval
!---------------------------------------------------------------------------------
!> Evaluate MSE constraint: \f$ \tan \gamma \f$ or \f$ \gamma = \arctan(\tan \gamma) \f$ [rad]
!---------------------------------------------------------------------------------
FUNCTION fit_mse_eval(self,gs) RESULT(val)
CLASS(mse_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
REAL(8) :: val !< Modeled \f$ \tan \gamma \f$ or \f$ \gamma \f$ (NaN if the denominator is zero)
REAL(8) :: btmp(3),num,den
IF(self%cell==0)CALL fit_locate_point(gs%device%mesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
CALL fit_bvec_eval(gs,self%cell,self%f,self%r,btmp)
num = self%coefs(1)*btmp(3) + self%coefs(2)*btmp(1) + self%coefs(3)*btmp(2) + self%coefs(4)*self%efield(1)
den = self%coefs(5)*btmp(3) + self%coefs(6)*btmp(1) + self%coefs(7)*btmp(2) + self%coefs(8)*self%efield(1) &
  + self%coefs(9)*self%efield(2)
IF(den==0.d0)THEN ! Undefined: NaN marks the evaluation as failed in the fit (as any NaN constraint value)
  val = ieee_value(val,ieee_quiet_nan)
  RETURN
END IF
val = num/den
IF(self%quantity==2)val = ATAN(val)
END FUNCTION fit_mse_eval
!---------------------------------------------------------------------------------
!> No 3D error field compensation for MSE constraints
!---------------------------------------------------------------------------------
SUBROUTINE fit_mse_setup_comp(self)
CLASS(mse_constraint), INTENT(inout) :: self !< Constraint
self%ncomp=0
END SUBROUTINE fit_mse_setup_comp
!---------------------------------------------------------------------------------
!> Evaluate finite-length probe constraint: mean of \f$ \mathbf{B} \cdot \mathbf{v} \f$ over the averaging points
!---------------------------------------------------------------------------------
FUNCTION fit_flfield_eval(self,gs) RESULT(val)
CLASS(flfield_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
REAL(8) :: val !< Modeled signal
INTEGER(4) :: k
REAL(8) :: btmp(3)
IF(.NOT.ASSOCIATED(self%cells))CALL fit_flfield_locate(self,gs)
val=0.d0
DO k=1,self%npts
  CALL fit_bvec_eval(gs,self%cells(k),self%fs(:,k),self%pts(:,k),btmp)
  val=val+DOT_PRODUCT(btmp,self%v)
END DO
val=val/REAL(self%npts,8)
END FUNCTION fit_flfield_eval
!---------------------------------------------------------------------------------
!> Place and locate the averaging points of a finite-length probe (off-mesh points are projected)
!---------------------------------------------------------------------------------
SUBROUTINE fit_flfield_locate(self,gs)
CLASS(flfield_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
INTEGER(4) :: k
REAL(8) :: t(2),tnorm,s
IF(ASSOCIATED(self%cells))RETURN
ALLOCATE(self%cells(self%npts),self%fs(3,self%npts),self%pts(3,self%npts))
t=0.d0
tnorm=SQRT(self%v(1)**2+self%v(3)**2)
IF(tnorm>0.d0)THEN
  IF(self%length>=0.d0)THEN
    t=[self%v(1),self%v(3)]/tnorm
  ELSE
    t=[-self%v(3),self%v(1)]/tnorm
  END IF
END IF
DO k=1,self%npts
  s=(REAL(k-1,8)-0.5d0*REAL(self%npts-1,8))*ABS(self%length)/REAL(self%npts,8)
  self%pts(:,k)=[self%r(1)+s*t(1),self%r(2)+s*t(2),0.d0]
  self%cells(k)=0
  CALL fit_locate_point(gs%device%mesh,self%pts(:,k),self%cells(k),self%fs(:,k),self%nproj,self%proj_dist)
END DO
END SUBROUTINE fit_flfield_locate
!---------------------------------------------------------------------------------
!> Destroy finite-length probe constraint
!---------------------------------------------------------------------------------
SUBROUTINE fit_flfield_destroy(self)
CLASS(flfield_constraint), INTENT(inout) :: self !< Constraint
IF(ASSOCIATED(self%cells))DEALLOCATE(self%cells,self%fs,self%pts)
CALL fit_destroy(self)
END SUBROUTINE fit_flfield_destroy
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_field_setup_comp(self)
CLASS(field_constraint), INTENT(inout) :: self !< Needs docs
self%ncomp=1
ALLOCATE(self%comp_r(3,1),self%comp_n(3,1))
self%comp_r(:,1)=(/self%r(1),self%phi,self%r(2)/)
self%comp_n(:,1)=self%v/magnitude(self%v)
END SUBROUTINE fit_field_setup_comp
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_flux_error(self,gs,model) RESULT(err)
CLASS(flux_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
REAL(8) :: psitmp
psitmp = self%eval(gs)
IF(PRESENT(model))model=psitmp
err = (self%val - psitmp)*self%wt
END FUNCTION fit_flux_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_flux_eval(self,gs) RESULT(val)
CLASS(flux_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
REAL(8) :: goptmp(3,3),v,psi(1)
CLASS(oft_bmesh), POINTER :: smesh
smesh=>gs%device%mesh
IF(self%cell==0)CALL fit_locate_point(smesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
!---
CALL fit_interp_check(gs,'fit_flux_eval')
call smesh%jacobian(self%cell,self%f,goptmp,v)
call fit_psi_interp%interp(self%cell,self%f,goptmp,psi)
!---
val = psi(1)*2.d0*pi
END FUNCTION fit_flux_eval
!---------------------------------------------------------------------------------
!> Locate flux loop point in the mesh
!---------------------------------------------------------------------------------
SUBROUTINE fit_flux_locate(self,gs)
CLASS(flux_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
IF(self%cell==0)CALL fit_locate_point(gs%device%mesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
END SUBROUTINE fit_flux_locate
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_saddle_error(self,gs,model) RESULT(err)
CLASS(saddle_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
err = self%eval(gs)
IF(PRESENT(model))model=err
IF(ASSOCIATED(self%nax_corr))err=err+DOT_PRODUCT(self%nax_corr,gs%device%cond_weights)
err = (self%val - err)*self%wt
END FUNCTION fit_saddle_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_saddle_eval(self,gs) RESULT(val)
CLASS(saddle_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
REAL(8) :: goptmp(3,3),psi(1,2)
INTEGER(4) :: i
IF(ANY(self%cells==0))CALL self%locate(gs)
!---
CALL fit_interp_check(gs,'fit_saddle_eval')
DO i=1,2
  call fit_psi_interp%interp(self%cells(i),self%f(:,i),goptmp,psi(:,i))
END DO
!---
val = -(psi(1,1)-psi(1,2))*self%width
END FUNCTION fit_saddle_eval
!---------------------------------------------------------------------------------
!> Locate both legs of a saddle loop in the mesh; a leg off the mesh is moved to the nearest boundary node, as
!! for other constraints (\ref fit_locate_point)
!---------------------------------------------------------------------------------
SUBROUTINE fit_saddle_locate(self,gs)
CLASS(saddle_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
INTEGER(4) :: i
REAL(8) :: r(3),f(3)
DO i=1,2
  IF(self%cells(i)/=0)CYCLE
  r=self%r(:,i)
  CALL fit_locate_point(gs%device%mesh,r,self%cells(i),f,self%nproj,self%proj_dist)
  self%r(:,i)=r
  self%f(:,i)=f
END DO
END SUBROUTINE fit_saddle_locate
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
SUBROUTINE fit_saddle_setup_comp(self)
CLASS(saddle_constraint), INTENT(inout) :: self !< Needs docs
INTEGER(4) :: i,j
REAL(8) :: r,z,nr,nz,rmag,theta,da,dr,dtheta
self%ncomp=self%nr*self%nt
ALLOCATE(self%comp_r(3,self%ncomp),self%comp_n(3,self%ncomp))
nr = -(self%r(2,2)-self%r(2,1))
nz = (self%r(1,2)-self%r(1,1))
rmag = SQRT(nr*nr + nz*nz)
nr = nr/rmag
nz = nz/rmag
dr = rmag/REAL(self%nr-1,8)
dtheta = self%width/REAL(self%nt-1,8)
DO i=1,self%nr
  r = (self%r(1,2) - self%r(1,1))*(i-1)/REAL(self%nr-1,8) + self%r(1,1)
  z = (self%r(2,2) - self%r(2,1))*(i-1)/REAL(self%nr-1,8) + self%r(2,1)
  DO j=1,self%nt
    theta = self%width*(j-1)/REAL(self%nt-1,8) - self%width/2.d0
    da = dr*(r*dtheta)
    self%comp_r(:,(i-1)*self%nt+j) = (/r,theta,z/)
    self%comp_n(:,(i-1)*self%nt+j) = da*(/nr,0.d0,nz/)
  END DO
END DO
END SUBROUTINE fit_saddle_setup_comp
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_itor_error(self,gs,model) RESULT(err)
CLASS(itor_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
REAL(8) :: itor
itor = self%eval(gs)
IF(PRESENT(model))model=itor
err = (self%val - itor)*self%wt
END FUNCTION fit_itor_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_itor_eval(self,gs) RESULT(val)
CLASS(itor_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
REAL(8) :: itor
CALL gs_itor_nl(gs,itor)
val=itor/mu0
END FUNCTION fit_itor_eval
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_itor_parallel(self) RESULT(is_parallel)
CLASS(itor_constraint), INTENT(inout) :: self !< Needs docs
LOGICAL :: is_parallel !< Needs docs
is_parallel=.TRUE.
END FUNCTION fit_itor_parallel
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_dflux_error(self,gs,model) RESULT(err)
CLASS(dflux_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present)
REAL(8) :: err !< Needs docs
REAL(8) :: dflux
dflux=self%eval(gs)
IF(PRESENT(model))model=dflux
err = (self%val - dflux)*self%wt
END FUNCTION fit_dflux_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_dflux_eval(self,gs) RESULT(val)
CLASS(dflux_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
val=gs_dflux(gs)
END FUNCTION fit_dflux_eval
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_press_error(self,gs,model) RESULT(err)
CLASS(press_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8), OPTIONAL, INTENT(out) :: model !< Modeled signal, the value of `eval` (if present; without the guidance
!! value used for the error outside the plasma)
REAL(8) :: err !< Needs docs
REAL(8) :: press,psi(1),goptmp(3,4)
LOGICAL :: in_plasma
press = self%eval(gs)
IF(PRESENT(model))model=press
!---Handle outside plasma guidance
IF(self%r(1)>0.d0)THEN
  CALL fit_interp_check(gs,'fit_press_error')
  call fit_psi_interp%interp(self%cell,self%f,goptmp,psi)
  in_plasma=.TRUE.
  IF(gs_test_bounds(gs,self%r))THEN
    IF(psi(1)<=gs%plasma_bounds(1))in_plasma=.FALSE.
  ELSE
    in_plasma=.FALSE.
  END IF
  IF(.NOT.in_plasma)THEN
    err=gs%psiscale*gs%psiscale*gs%p_scale*gs%P%f(gs%plasma_bounds(2))/mu0/(gs%plasma_bounds(2)-gs%plasma_bounds(1))
    press=err*(psi(1)-gs%plasma_bounds(1))
  END IF
END IF
err = (self%val - press)*self%wt
END FUNCTION fit_press_error
!---------------------------------------------------------------------------------
!> Needs Docs
!---------------------------------------------------------------------------------
FUNCTION fit_press_eval(self,gs) RESULT(val)
CLASS(press_constraint), INTENT(inout) :: self !< Needs docs
TYPE(gs_equil), INTENT(inout) :: gs !< Needs docs
REAL(8) :: val !< Needs docs
REAL(8) :: goptmp(3,3),v,psi(1)
CLASS(oft_bmesh), POINTER :: smesh
smesh=>gs%device%mesh
IF(self%r(1)<0.d0)THEN ! Magnetic axis pressure constraint
  val = gs%psiscale*gs%psiscale*gs%p_scale*gs%P%f(gs%plasma_bounds(2))/mu0
  RETURN
END IF
IF(self%cell==0)CALL fit_locate_point(smesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
!---
CALL fit_interp_check(gs,'fit_press_eval')
call smesh%jacobian(self%cell,self%f,goptmp,v)
call fit_psi_interp%interp(self%cell,self%f,goptmp,psi)
!---
val = gs%psiscale*gs%psiscale*gs%p_scale*gs%P%f(psi(1))/mu0
END FUNCTION fit_press_eval
!---------------------------------------------------------------------------------
!> Locate pressure constraint point in the mesh (none for the magnetic axis form, R < 0)
!---------------------------------------------------------------------------------
SUBROUTINE fit_press_locate(self,gs)
CLASS(press_constraint), INTENT(inout) :: self !< Constraint
TYPE(gs_equil), INTENT(inout) :: gs !< Equilibrium
IF(self%r(1)<0.d0)RETURN
IF(self%cell==0)CALL fit_locate_point(gs%device%mesh,self%r,self%cell,self%f,self%nproj,self%proj_dist)
END SUBROUTINE fit_press_locate
END MODULE oft_gs_fit
