!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file tokamaker_f.F90
!
!> Fortran part of Python wrapper for Grad-Shafranov functionality
!!
!! @authors Chris Hansen
!! @date May 2023
!! @ingroup doxy_oft_python
!---------------------------------------------------------------------------------
MODULE tokamaker_f
USE iso_c_binding, ONLY: c_int, c_double, c_char, c_loc, c_null_char, c_ptr, &
  c_f_pointer, c_bool, c_null_ptr, c_associated
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
USE oft_base
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell
USE multigrid, ONLY: multigrid_mesh, multigrid_reset
!
USE oft_la_base, ONLY: oft_vector, oft_matrix, oft_vector_ptr
USE oft_solver_base, ONLY: oft_solver
USE oft_solver_utils, ONLY: create_cg_solver, create_diag_pre
!
USE fem_base, ONLY: oft_afem_type, oft_ml_fem_type
USE fem_composite, ONLY: oft_ml_fem_comp_type
USE oft_lag_basis, ONLY: oft_lag_setup_bmesh, oft_scalar_bfem, &
  oft_lag_setup
USE oft_blag_operators, ONLY: oft_lag_brinterp, oft_lag_bginterp, oft_blag_project, oft_lag_bvcinterp, &
  oft_blag_vproject
USE mhd_utils, ONLY: mu0
USE axi_green, ONLY: green
USE oft_gs, ONLY: gs_factory, gs_equil, gs_save_fields, gs_setup_walls, build_dels, flux_func, &
  gs_fixed_vflux, gs_get_qprof, gs_trace_surf, gs_trace_fl, gs_b_interp, gs_j_interp, gs_prof_interp, &
  gs_plasma_mutual, gs_source, gs_err_reason, gs_coil_source, gs_coil_source_distributed, gs_vacuum_solve, &
  gs_coil_mutual_pair, gs_project_b, gs_save_mug, gs_update_bounds, gs_update_mu, gs_iron_rebuild, gs_iron_mu
USE oft_gs_util, ONLY: gs_comp_globals, gs_save_eqdsk, gs_save_ifile, gs_profile_load, gs_profile_save, &
  gs_calc_vloop, gs_save_tokamaker, gs_load_tokamaker, gs_plasma_cell_fraction
USE oft_gs_profiles, ONLY: torflux_map, torflux_setup, torflux_attach, torflux_unwrap
USE oft_gs_fit, ONLY: fit_gs, fit_gs_error, fit_gs_setup, fit_gs_destroy, fit_constraint_ptr, fit_pm
USE oft_gs_td, ONLY: oft_tmaker_td, eig_gs_td, static_eval_singular, static_eval_fit, static_eval_nonfinite
USE grad_shaf_prof_phys, ONLY: create_dipole_b0_prof, dipole_ani_press, mirror_ani_slosh, gs_flux_int, &
  jphi_flux_func, mercier_flux_func
USE grad_shaf_bootstrap, ONLY: jphi_bs_flux_func, sauter_fc, saw_reset_1d, boot_prof_access, jphi_bs_carry_ffp, &
  jphi_bs_missing_inputs
USE diagnostic, ONLY: bscal_surf_int
USE oft_base_f, ONLY: copy_string, copy_string_rev, oftpy_init
IMPLICIT NONE
#include "local.h"
!---------------------------------------------------------------------------------
!> TokaMaker settings structure for passing settings between Python to Fortran
!---------------------------------------------------------------------------------
TYPE, BIND(C) :: tokamaker_settings_type
  LOGICAL(KIND=c_bool) :: pm = .FALSE. !< Print 'performance' information (eg. iteration count) during run?
  LOGICAL(KIND=c_bool) :: free_boundary = .FALSE. !< Perform free-boundary calculation? (see \ref doc_tokamaker_model_options_bc)
  LOGICAL(KIND=c_bool) :: limited_only = .FALSE. !< Do not search for X-points when determining LCFS?
  LOGICAL(KIND=c_bool) :: dipole_mode = .FALSE. !< Use dipole mode (see \ref doc_tokamaker_model_options_dipole)
  LOGICAL(KIND=c_bool) :: mirror_mode = .FALSE. !< Use mirror mode (see \ref doc_tokamaker_model_options_mirror)
  INTEGER(KIND=c_int) :: maxits = 40 !< Maximum NL iteration count for G-S solver
  INTEGER(KIND=c_int) :: mode = 1 !< Parallel current source formulation used (0 -> define \f$F'\f$, 1 -> define \f$F*F'\f$; see \ref doc_tokamaker_model_options_source)
  INTEGER(KIND=c_int) :: trace_type = 3 !< Field-line tracer for flux surfaces not handled by the contour method (1 -> LSODE, 3 -> Runge-Kutta)
  INTEGER(KIND=c_int) :: lcfs_rule = 1 !< Rule for the plasma integrals at the LCFS (0 -> point test, 1 -> cut-cell quadrature)
  REAL(KIND=c_double) :: urf = 0.3d0 !< Under-relaxation factor for NL fixed-point iteration
  REAL(KIND=c_double) :: nl_tol = 1.d-6 !< Convergence tolerance for NL solver
  REAL(KIND=c_double) :: rmin = 0.d0 !< Minimum magnetic axis major radius, used to catch 'lost' equilibria (see \ref doc_tokamaker_model_options_lim)
  REAL(KIND=c_double) :: lim_zmax = 1.d99 !< Maximum vertical range for limiter points, can be used to exclude complex diverter regions (see \ref doc_tokamaker_model_options_lim)
  REAL(KIND=c_double) :: ffp_target_weight = -1.d0 !< Weight for global F*F' targets when treated as soft constraints (negative for hard constraints)
  REAL(KIND=c_double) :: pp_target_weight = -1.d0 !< Weight for global P' targets when treated as soft constraints (negative for hard constraints)
  REAL(KIND=c_double) :: opoint_target_weight = -1.d0 !< Weight for global O-point targets when treated as soft constraints (negative for hard constraints)
  TYPE(c_ptr) :: limiter_file !< File containing additional limiter points not included in mesh (default: 'none'; see \ref doc_tokamaker_model_options_lim)
END TYPE tokamaker_settings_type
!---------------------------------------------------------------------------------
!> TokaMaker reconstruction settings structure for passing settings between Python to Fortran
!---------------------------------------------------------------------------------
TYPE, BIND(C) :: tokamaker_recon_settings_type
  LOGICAL(KIND=c_bool) :: fitI = .TRUE. !< Adjust \f$ F*F' \f$ parameterization coefficients?
  LOGICAL(KIND=c_bool) :: fitP = .TRUE. !< Adjust \f$ P' \f$ parameterization coefficients?
  LOGICAL(KIND=c_bool) :: fit_Pscale = .FALSE. !< Adjust \f$ P' \f$ scale factor?
  LOGICAL(KIND=c_bool) :: fit_FFPscale = .FALSE. !< Adjust \f$ F*F' \f$ scale factor?
  LOGICAL(KIND=c_bool) :: fitR0 = .TRUE. !< Utilize and adjust \f$ R_0 \f$ constraint?
  LOGICAL(KIND=c_bool) :: fitZ0 = .FALSE. !< Utilize and adjust \f$ Z_0 \f$ constraint?
  LOGICAL(KIND=c_bool) :: fitCoils = .FALSE. !< Allow adjustment of PF coil currents?
  LOGICAL(KIND=c_bool) :: fitF0 = .FALSE. !< Allow adjustment of TF coil current?
  LOGICAL(KIND=c_bool) :: fixedCentering = .FALSE. !< Do not update centering (initial guess for NL solve) as solve progresses
  LOGICAL(KIND=c_bool) :: pm = .FALSE. !< Show detailed progress output?
  TYPE(c_ptr) :: infile !< File containing constraint definitions
  TYPE(c_ptr) :: outfile !< File to write output information to
END TYPE tokamaker_recon_settings_type
!---------------------------------------------------------------------------------
!> BIND(C) mirror of the `boot_ops` type for passing bootstrap options from Python
!---------------------------------------------------------------------------------
TYPE, BIND(C) :: tokamaker_boot_ops_type
  LOGICAL(c_bool) :: isolate_edge_jbs = .FALSE.  !< Isolate the edge bootstrap spike
  REAL(c_double)  :: scale_jbs = 1.0d0           !< Scaling factor for the field-aligned bootstrap current (not jphi_pd)
  REAL(c_double)  :: djbs_tol = 1.0d-4            !< Threshold on rel. change in the bootstrap current to freeze it
  LOGICAL(c_bool) :: diagnose_bs = .FALSE.        !< Print diagnostic output
  LOGICAL(c_bool) :: taper_edge_jphi = .FALSE.     !< Taper the current at the edge (guards against separatrix issues)
  REAL(c_double)  :: taper_edge_psi0 = 0.999d0   !< Taper onset psi_N (default 0.999)
  INTEGER(c_int)  :: taper_edge_shape = 2         !< Taper shape: 2 = quintic smoothstep (default)
  REAL(c_double)  :: saw_q_s = 0.d0               !< Sawtooth reset q on axis (0 = off)
  REAL(c_double)  :: saw_dq = 0.03d0              !< Mixing radius at q_s + saw_dq
  REAL(c_double)  :: saw_tol = 1.d-4              !< Freeze threshold on rel. change in jphi_saw
  REAL(c_double)  :: saw_relax = 1.d0             !< Under-relaxation of jphi_saw
  REAL(c_double)  :: saw_ramp = 1.d-2             !< Reset weight ramp in q deficit (0 = hard trigger)
  INTEGER(c_int)  :: saw_rule = 2                 !< Reset rule: 1 fuse (axis to rho_m), 2 local (each dip, two-sided)
END TYPE tokamaker_boot_ops_type
!---------------------------------------------------------------------------------
!> TokaMaker wrapper object for Python API
!---------------------------------------------------------------------------------
TYPE :: tokamaker_instance
  INTEGER(i4) :: mode = 1 !< Parallel current source formulation used (0 -> define \f$F'\f$, 1 -> define \f$F*F'\f$)
  INTEGER(i4), POINTER, DIMENSION(:) :: reg_plot => NULL() !< Region index on tesselated plotting mesh
  INTEGER(i4), POINTER, DIMENSION(:,:) :: lc_plot => NULL() !< Cell list for tesselated plotting mesh
  REAL(r8), POINTER, DIMENSION(:,:) :: r_plot => NULL() !< Point list for tesselated plotting mesh
  TYPE(multigrid_mesh), POINTER :: ml_mesh => NULL() !< ML mesh container
  TYPE(oft_ml_fem_type), POINTER :: ML_oft_blagrange => NULL() !< Finite element container
  TYPE(gs_factory), POINTER :: device => NULL() !< G-S device object
  TYPE(gs_equil), POINTER :: gs_equil => NULL() !< Active G-S equilibrium object
  TYPE(fit_constraint_ptr), POINTER, DIMENSION(:) :: recon_constraints => NULL() !< Constraints for equilibrium reconstruction
  TYPE(oft_tmaker_td), POINTER :: gs_td => NULL() !< Time-dependent G-S object
END TYPE tokamaker_instance
CONTAINS
!---------------------------------------------------------------------------------
!> Allocate TokaMaker wrapper object and initialize with mesh information
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_alloc(tMaker_ptr,mesh_ptr,error_str) BIND(C,NAME="tokamaker_alloc")
TYPE(c_ptr), INTENT(out) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: mesh_ptr !< Pointer to mesh object
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
CALL copy_string('',error_str)
IF(.NOT.c_associated(mesh_ptr))THEN
  CALL copy_string('Mesh object not associated',error_str)
  RETURN
END IF
ALLOCATE(tMaker_obj)
ALLOCATE(tMaker_obj%device)
tMaker_ptr=C_LOC(tMaker_obj)
CALL c_f_pointer(mesh_ptr,tMaker_obj%ml_mesh)
END SUBROUTINE tokamaker_alloc
!---------------------------------------------------------------------------------
!> Copy TokaMaker equilibrium object
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_equil_copy(tMaker_ptr,old_equil_ptr,new_equil_ptr,error_str) BIND(C,NAME="tokamaker_equil_copy")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: old_equil_ptr !< Pointer to old equilibrium object
TYPE(c_ptr), INTENT(out) :: new_equil_ptr !< Pointer to new equilibrium object
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
TYPE(gs_equil), POINTER :: old_equil,new_equil
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
ALLOCATE(new_equil)
IF(.NOT.c_associated(old_equil_ptr))THEN
  new_equil%mode=tMaker_obj%mode
  CALL new_equil%new(tMaker_obj%device)
ELSE
  IF(.NOT.tokamaker_equil_ccast(old_equil_ptr,old_equil,error_str))THEN
    DEALLOCATE(new_equil)
    RETURN
  END IF
  CALL new_equil%copy(old_equil)
END IF
new_equil_ptr=C_LOC(new_equil)
END SUBROUTINE tokamaker_equil_copy
!---------------------------------------------------------------------------------
!> Set TokaMaker equilibrium object for use in TokaMaker wrapper object
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_equil_set(tMaker_ptr,new_equil_ptr,error_str) BIND(C,NAME="tokamaker_equil_set")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: new_equil_ptr !< Pointer to old equilibrium object
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
TYPE(gs_equil), POINTER :: new_equil
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_equil_ccast(new_equil_ptr,new_equil,error_str))RETURN
tMaker_obj%gs_equil=>new_equil
END SUBROUTINE tokamaker_equil_set
!---------------------------------------------------------------------------------
!> Cast C pointer to TokaMaker wrapper object
!---------------------------------------------------------------------------------
FUNCTION tokamaker_ccast(tMaker_cptr,tMaker_obj,error_str) RESULT(success)
TYPE(c_ptr), INTENT(in) :: tMaker_cptr !< C pointer to TokaMaker object
TYPE(tokamaker_instance), POINTER, INTENT(out) :: tMaker_obj !< Fortran TokaMaker object
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: success
!---Clear error flag
IF(PRESENT(error_str))CALL copy_string('',error_str)
IF(.NOT.c_associated(tMaker_cptr))THEN
  IF(PRESENT(error_str))CALL copy_string('TokaMaker object not associated',error_str)
  success=.FALSE.
  RETURN
END IF
CALL c_f_pointer(tMaker_cptr,tMaker_obj)
success=.TRUE.
END FUNCTION tokamaker_ccast
!---------------------------------------------------------------------------------
!> Cast C pointer to TokaMaker equilibrium object
!---------------------------------------------------------------------------------
FUNCTION tokamaker_equil_ccast(tMaker_equil_cptr,tMaker_equil_obj,error_str) RESULT(success)
TYPE(c_ptr), INTENT(in) :: tMaker_equil_cptr !< C pointer to TokaMaker equilibrium object
TYPE(gs_equil), POINTER, INTENT(out) :: tMaker_equil_obj
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: success
!---Clear error flag
IF(PRESENT(error_str))CALL copy_string('',error_str)
IF(.NOT.c_associated(tMaker_equil_cptr))THEN
  IF(PRESENT(error_str))CALL copy_string('TokaMaker equilibrium object not associated',error_str)
  success=.FALSE.
  RETURN
END IF
CALL c_f_pointer(tMaker_equil_cptr,tMaker_equil_obj)
success=.TRUE.
END FUNCTION tokamaker_equil_ccast
!---------------------------------------------------------------------------------
!> Require TokaMaker wrapper object to have TokaMaker equilibrium object allocated
!---------------------------------------------------------------------------------
FUNCTION tokamaker_require_equil(tMaker_obj,error_str) RESULT(success)
TYPE(tokamaker_instance), INTENT(in) :: tMaker_obj
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: success
!---Clear error flag
IF(PRESENT(error_str))CALL copy_string('',error_str)
IF(.NOT.ASSOCIATED(tMaker_obj%gs_equil))THEN
  IF(PRESENT(error_str))CALL copy_string('Equilibrium object not allocated',error_str)
  success=.FALSE.
  RETURN
END IF
success=.TRUE.
END FUNCTION tokamaker_require_equil
!---------------------------------------------------------------------------------
!> Require TokaMaker wrapper object to have TokaMaker time-dependent solver object allocated
!---------------------------------------------------------------------------------
FUNCTION tokamaker_require_td(tMaker_obj,error_str) RESULT(success)
TYPE(tokamaker_instance), INTENT(in) :: tMaker_obj
CHARACTER(KIND=c_char), OPTIONAL, INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: success
!---Clear error flag
IF(PRESENT(error_str))CALL copy_string('',error_str)
IF(.NOT.ASSOCIATED(tMaker_obj%gs_td))THEN
  IF(PRESENT(error_str))CALL copy_string('Time-dependent solver object not allocated',error_str)
  success=.FALSE.
  RETURN
END IF
success=.TRUE.
END FUNCTION tokamaker_require_td
!---------------------------------------------------------------------------------
!> Require at least one non-node limiter point when mirror mode is used
!!
!! Mesh-based limiters are disabled in mirror mode, so the limiting flux surface is set
!! only by points from @ref tokamaker_set_limiter_pts or the `limiter_file` setting.
!---------------------------------------------------------------------------------
FUNCTION tokamaker_require_mirror_lim(device,error_str) RESULT(success)
TYPE(gs_factory), INTENT(in) :: device !< G-S device object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: success
CALL copy_string('',error_str)
success=.TRUE.
IF(device%mirror_mode.AND.(device%nlimiter_pts==0))THEN
  CALL copy_string('Mirror mode requires at least one limiter point, set with "set_limiter_points()" or the ' &
    //'"limiter_file" setting',error_str)
  success=.FALSE.
END IF
END FUNCTION tokamaker_require_mirror_lim
!---------------------------------------------------------------------------------
!> Require a free-boundary model
!!
!! Time-dependent operators need the free-boundary condition, which is only built when the model is
!! set up with `free_boundary=True`.
!---------------------------------------------------------------------------------
FUNCTION tokamaker_require_free(device,error_str) RESULT(success)
TYPE(gs_factory), INTENT(in) :: device !< G-S device object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: success
CALL copy_string('',error_str)
success=.TRUE.
IF(.NOT.device%free)THEN
  CALL copy_string('Time-dependent, stability and wall-mode calculations require a free-boundary model ' &
    //'("free_boundary=True")',error_str)
  success=.FALSE.
END IF
END FUNCTION tokamaker_require_free
!---------------------------------------------------------------------------------
!> Evaluate Green's function for axisymmetric toroidal current loop
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_eval_green(n,r,z,rc,zc,vals) BIND(C,NAME="tokamaker_eval_green")
INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of evaluation points
REAL(c_double), VALUE, INTENT(in) :: rc !< R coordinate of coil
REAL(c_double), VALUE, INTENT(in) :: zc !< Z coordinate of coil
TYPE(c_ptr), VALUE, INTENT(in) :: r !< R coordinates for evaluation
TYPE(c_ptr), VALUE, INTENT(in) :: z !< Z coordinates for evaluation
TYPE(c_ptr), VALUE, INTENT(in) :: vals !< Psi values
INTEGER(4) :: i
REAL(r8), POINTER, DIMENSION(:) :: rtmp,ztmp,vals_tmp
CALL c_f_pointer(r, rtmp, [n])
CALL c_f_pointer(z, ztmp, [n])
CALL c_f_pointer(vals, vals_tmp, [n])
!$omp parallel do if(n>10)
DO i=1,n
  vals_tmp(i)=green(rtmp(i),ztmp(i),rc,zc)
END DO
END SUBROUTINE tokamaker_eval_green
!---------------------------------------------------------------------------------
!> Setup TokaMaker region representations based on coil, conductor, and other information
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_setup_regions(tMaker_ptr,coil_file,reg_eta,mag_suscep,contig_flag,xpoint_mask,coil_nturns,ncoils,error_str) BIND(C,NAME="tokamaker_setup_regions")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
CHARACTER(KIND=c_char), INTENT(in) :: coil_file(OFT_PATH_SLEN) !< Path to file containing coil information (for legacy region loading)
TYPE(c_ptr), VALUE, INTENT(in) :: reg_eta !< Resistivity values for each region
TYPE(c_ptr), VALUE, INTENT(in) :: mag_suscep !< Magnetic susceptibility values for each region (> -1.d98 marks iron regions)
TYPE(c_ptr), VALUE, INTENT(in) :: contig_flag !< Toroidal contiguity/inner limiter flag for each region (1 if toroidally contiguous, 0 if not, -1 if inner limiter region)
TYPE(c_ptr), VALUE, INTENT(in) :: xpoint_mask !< Region mask for X-point search (1 if region can contain X-points, 0 otherwise)
TYPE(c_ptr), VALUE, INTENT(in) :: coil_nturns !< Number of turns for each coil
INTEGER(c_int), VALUE, INTENT(in) :: ncoils !< Number of coils
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
real(r8), POINTER :: eta_tmp(:),mag_suscep_tmp(:),nturns_tmp(:,:)
INTEGER(i4), POINTER :: contig_tmp(:)
INTEGER(4) :: i
INTEGER(4), POINTER :: xpoint_tmp(:)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
CLASS(oft_bmesh), POINTER :: smesh
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
smesh=>tMaker_obj%ml_mesh%smesh
CALL copy_string_rev(coil_file,tMaker_obj%device%coil_file)
IF(TRIM(tMaker_obj%device%coil_file)=='none')THEN
  !
  CALL c_f_pointer(xpoint_mask, xpoint_tmp, [smesh%nreg])
  ALLOCATE(tMaker_obj%device%saddle_rmask(smesh%nreg))
  tMaker_obj%device%saddle_rmask=LOGICAL(xpoint_tmp==0)
  !
  CALL c_f_pointer(reg_eta, eta_tmp, [smesh%nreg])
  CALL c_f_pointer(mag_suscep, mag_suscep_tmp, [smesh%nreg])
  ALLOCATE(tMaker_obj%device%mag_suscep(smesh%nreg),tMaker_obj%device%mu_cell(smesh%nc))
  tMaker_obj%device%mu_cell=1.d0
  tMaker_obj%device%mag_suscep=-1.d99
  tMaker_obj%device%ncoil_regs=0
  tMaker_obj%device%ncond_regs=0
  tMaker_obj%device%niron_regs=0
  DO i=2,smesh%nreg
    IF(mag_suscep_tmp(i)>-1.d98)THEN
      tMaker_obj%device%niron_regs=tMaker_obj%device%niron_regs+1
      tMaker_obj%device%mag_suscep(i)=mag_suscep_tmp(i)
    ELSE
      IF(eta_tmp(i)>0.d0)THEN
        tMaker_obj%device%ncond_regs=tMaker_obj%device%ncond_regs+1
      ELSE
        tMaker_obj%device%ncoil_regs=tMaker_obj%device%ncoil_regs+1
      END IF
    END IF
  END DO
  !
  tMaker_obj%device%ncoils=ncoils
  ALLOCATE(tMaker_obj%device%coil_vcont(ncoils))
  tMaker_obj%device%coil_vcont = 0.d0
  CALL c_f_pointer(coil_nturns, nturns_tmp, [smesh%nreg,ncoils])
  ALLOCATE(tMaker_obj%device%coil_nturns(smesh%nreg,ncoils))
  tMaker_obj%device%coil_nturns=0.d0
  tMaker_obj%device%coil_nturns=nturns_tmp
  !
  CALL c_f_pointer(contig_flag, contig_tmp, [smesh%nreg])
  ALLOCATE(tMaker_obj%device%cond_regions(tMaker_obj%device%ncond_regs))
  ALLOCATE(tMaker_obj%device%coil_regions(tMaker_obj%device%ncoil_regs))
  tMaker_obj%device%ncond_regs=0
  tMaker_obj%device%ncoil_regs=0
  DO i=2,smesh%nreg
    IF(mag_suscep_tmp(i)>-1.d98)CYCLE
    IF(eta_tmp(i)>0.d0)THEN
      tMaker_obj%device%ncond_regs=tMaker_obj%device%ncond_regs+1
      IF(eta_tmp(i)<1.d9)THEN
        tMaker_obj%device%cond_regions(tMaker_obj%device%ncond_regs)%eta=eta_tmp(i)
      END IF
      tMaker_obj%device%cond_regions(tMaker_obj%device%ncond_regs)%id=i
      tMaker_obj%device%cond_regions(tMaker_obj%device%ncond_regs)%continuous=(contig_tmp(i)==1)
      IF(tMaker_obj%device%dipole_mode)tMaker_obj%device%cond_regions(tMaker_obj%device%ncond_regs)%inner_limiter=(contig_tmp(i)==-1)
    ELSE
      tMaker_obj%device%ncoil_regs=tMaker_obj%device%ncoil_regs+1
      tMaker_obj%device%coil_regions(tMaker_obj%device%ncoil_regs)%id=i
    END IF
  END DO
ELSE
  CALL oft_abort("Legacy TokaMaker region loading no longer supported","tokamaker_setup_regions",__FILE__)
END IF
END SUBROUTINE tokamaker_setup_regions
!---------------------------------------------------------------------------------
!> Destroy TokaMaker wrapper object and associated device object
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_destroy(tMaker_ptr,error_str) BIND(C,NAME="tokamaker_destroy")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i,ierr,io_unit,npts,iostat
REAL(8) :: theta
LOGICAL :: file_exists
real(r8), POINTER :: vals_tmp(:)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
!---Destroy objects
IF(ASSOCIATED(tMaker_obj%r_plot))DEALLOCATE(tMaker_obj%r_plot)
IF(ASSOCIATED(tMaker_obj%lc_plot))DEALLOCATE(tMaker_obj%lc_plot)
IF(ASSOCIATED(tMaker_obj%reg_plot))DEALLOCATE(tMaker_obj%reg_plot)
IF(ASSOCIATED(tMaker_obj%device))THEN
  CALL tMaker_obj%device%delete()
  DEALLOCATE(tMaker_obj%device)
END IF
IF(ASSOCIATED(tMaker_obj%gs_td))THEN
  CALL tMaker_obj%gs_td%delete()
  DEALLOCATE(tMaker_obj%gs_td)
END IF
IF(ASSOCIATED(tMaker_obj%ML_oft_blagrange))THEN
  CALL tMaker_obj%ML_oft_blagrange%current_level%delete()
END IF
IF(ASSOCIATED(tMaker_obj%ml_mesh))THEN
  CALL multigrid_reset(tMaker_obj%ml_mesh)
  DEALLOCATE(tMaker_obj%ml_mesh)
END IF
DEALLOCATE(tMaker_obj)
END SUBROUTINE tokamaker_destroy
!---------------------------------------------------------------------------------
!> Destroy TokaMaker equilibrium object
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_equil_destroy(tMaker_equil_ptr,error_str) BIND(C,NAME="tokamaker_equil_destroy")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL tMaker_equil_obj%delete()
DEALLOCATE(tMaker_equil_obj)
END SUBROUTINE tokamaker_equil_destroy
!---------------------------------------------------------------------------------
!> Complete setup of TokaMaker device/wrapper object and build FE representation
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_setup(tMaker_ptr,fe_ptr,order,full_domain,ncoils,coil_Lmat,error_str) BIND(C,NAME="tokamaker_setup")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), INTENT(out) :: fe_ptr !< Pointer to FE representation object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: order !< FE order for Lagrange elements
LOGICAL(KIND=c_bool), VALUE, INTENT(in) :: full_domain !< Plasma covers full domain (eg. fixed-boundary solves)?
INTEGER(KIND=c_int), INTENT(out) :: ncoils !< Number of coils in model
TYPE(c_ptr), INTENT(out) :: coil_Lmat !< Pointer to coil inductance matrix
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i,ierr,io_unit,npts,iostat
REAL(8) :: theta
LOGICAL :: file_exists
real(r8), POINTER :: vals_tmp(:)
CHARACTER(LEN=OFT_ERROR_SLEN) :: err_tmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
fe_ptr=C_NULL_PTR
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
!------------------------------------------------------------------------------
! Check input files
!------------------------------------------------------------------------------
IF(TRIM(tMaker_obj%device%coil_file)/='none')THEN
    INQUIRE(EXIST=file_exists,FILE=TRIM(tMaker_obj%device%coil_file))
    IF(.NOT.file_exists)THEN
        CALL copy_string('Specified "coil_file" cannot be found',error_str)
        RETURN
    END IF
END IF
IF(TRIM(tMaker_obj%device%limiter_file)/='none')THEN
    INQUIRE(EXIST=file_exists,FILE=TRIM(tMaker_obj%device%limiter_file))
    IF(.NOT.file_exists)THEN
        CALL copy_string('Specified "limiter_file" cannot be found',error_str)
        RETURN
    END IF
END IF
! IF(TRIM(tMaker_obj%gs%eqdsk_limiter_file)/='none')THEN
!     INQUIRE(EXIST=file_exists,FILE=TRIM(tMaker_obj%gs%eqdsk_limiter_file))
!     IF(.NOT.file_exists)THEN
!         CALL copy_string('Specified "eqdsk_limiter_file" cannot be found',error_str)
!         RETURN
!     END IF
! END IF
!------------------------------------------------------------------------------
! Setup Lagrange Elements
!------------------------------------------------------------------------------
tMaker_obj%ml_mesh%smesh%tess_order=order
ALLOCATE(tMaker_obj%ML_oft_blagrange)
CALL oft_lag_setup(tMaker_obj%ml_mesh,order,ML_blag_obj=tMaker_obj%ML_oft_blagrange,minlev=-1)
CALL tMaker_obj%device%setup(tMaker_obj%ML_oft_blagrange)
!------------------------------------------------------------------------------
! Setup experimental geometry
!------------------------------------------------------------------------------
tMaker_obj%device%save_visit=.FALSE.
tMaker_obj%device%full_domain=full_domain
CALL gs_setup_walls(tMaker_obj%device)
CALL tMaker_obj%device%load_limiters
!---Points from "limiter_file" must be in the plasma region, as for tokamaker_set_limiter_pts
DO i=1,tMaker_obj%device%nlimiter_pts
  SELECT CASE(tMaker_obj%device%check_limiter_pt(tMaker_obj%device%limiter_pts(:,i)))
  CASE(1)
    WRITE(err_tmp,'(A,ES11.3,A,ES11.3,A)')'Limiter point (R,Z) = (',tMaker_obj%device%limiter_pts(1,i),',', &
      tMaker_obj%device%limiter_pts(2,i),') from "limiter_file" is outside the mesh'
  CASE(2)
    WRITE(err_tmp,'(A,ES11.3,A,ES11.3,A)')'Limiter point (R,Z) = (',tMaker_obj%device%limiter_pts(1,i),',', &
      tMaker_obj%device%limiter_pts(2,i),') from "limiter_file" is not in the plasma region'
  CASE DEFAULT
    CYCLE
  END SELECT
  CALL copy_string(TRIM(err_tmp),error_str)
  RETURN
END DO
CALL tMaker_obj%device%init()
! ALLOCATE(tMaker_obj%gs_equil)
! tMaker_obj%gs_equil%mode=tMaker_obj%mode
! CALL tMaker_obj%gs_equil%new(tMaker_obj%device)
! IF(tMaker_obj%gs%dipole_mode)THEN
!   tMaker_obj%gs%dipole_a=0.d0
!   CALL create_dipole_b0_prof(tMaker_obj%gs%dipole_B0,64)
! END IF
ncoils=tMaker_obj%device%ncoils
coil_Lmat=C_LOC(tMaker_obj%device%Lcoils)
fe_ptr=C_LOC(tMaker_obj%device%fe_rep)
END SUBROUTINE tokamaker_setup
!---------------------------------------------------------------------------------
!> Load profile specification files
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_load_profiles(tMaker_equil_ptr,f_file,f_offset,p_file,eta_file,f_NI_file,error_str) BIND(C,NAME="tokamaker_load_profiles")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
CHARACTER(KIND=c_char), INTENT(in) :: f_file(OFT_PATH_SLEN) !< F*F' prof.in file
CHARACTER(KIND=c_char), INTENT(in) :: p_file(OFT_PATH_SLEN) !< P' prof.in file
REAL(c_double), VALUE, INTENT(in) :: f_offset !< Vacuum F_0 value (must be > -1E98 to update)
CHARACTER(KIND=c_char), INTENT(in) :: eta_file(OFT_PATH_SLEN) !< Resistivity (eta) profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: f_NI_file(OFT_PATH_SLEN) !< Non-inductive F*F' profile specification file
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=OFT_PATH_SLEN) :: tmp_str
CLASS(flux_func), POINTER :: prof_tmp,I_new,I_old
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL copy_string_rev(f_file,tmp_str)
IF(TRIM(tmp_str)/='none')THEN
  CALL gs_profile_load(tmp_str,prof_tmp)
  IF(ASSOCIATED(tMaker_equil_obj%I))THEN
    prof_tmp%f_offset=tMaker_equil_obj%I%f_offset ! Persist F0 with profile changes
    CALL torflux_attach(prof_tmp,tMaker_equil_obj) ! Current toroidal flux map (if on toroidal flux)
    I_new=>torflux_unwrap(prof_tmp)
    I_old=>torflux_unwrap(tMaker_equil_obj%I)
    SELECT TYPE(new_I => I_new) ! Bootstrap options persist when a bootstrap profile replaces another
    TYPE IS (jphi_bs_flux_func)
      SELECT TYPE(old_I => I_old)
      TYPE IS (jphi_bs_flux_func)
        new_I%boot_ops=old_I%boot_ops
      END SELECT
      IF(.NOT.new_I%ffp_restored)CALL jphi_bs_carry_ffp(new_I,tMaker_equil_obj) ! Keep the current F*F' until the next solve
    END SELECT
    IF(prof_tmp%update_on_load)CALL prof_tmp%update(tMaker_equil_obj) ! Initialize new profile with current EQ
    CALL tMaker_equil_obj%I%delete()
    DEALLOCATE(tMaker_equil_obj%I)
  END IF
  tMaker_equil_obj%I=>prof_tmp
END IF
IF(f_offset>-1.d98)tMaker_equil_obj%I%f_offset=f_offset
CALL copy_string_rev(p_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%P)
CALL copy_string_rev(eta_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%eta)
CALL copy_string_rev(f_NI_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%I_NI)
CALL torflux_setup(tMaker_equil_obj,resettle=.TRUE.)
END SUBROUTINE tokamaker_load_profiles
!---------------------------------------------------------------------------------
!> Retrieve degrees of freedom for desired flux profile
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_profile_ndofs(tMaker_equil_ptr,prof_type,ndofs,error_str) BIND(C,NAME="tokamaker_get_profile_ndofs")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: prof_type !< Type of profile (1: F*F', 2: P')
INTEGER(c_int), INTENT(out) :: ndofs !< Number of degrees of freedom
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(r8), POINTER :: dofs_tmp(:)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
ndofs=-1
SELECT CASE(prof_type)
CASE(1)
  IF(.NOT.ASSOCIATED(tMaker_equil_obj%I))THEN
    CALL copy_string("Profile not allocated",error_str)
    RETURN
  END IF
  ndofs=tMaker_equil_obj%I%ndofs
CASE(2)
  IF(.NOT.ASSOCIATED(tMaker_equil_obj%P))THEN
    CALL copy_string("Profile not allocated",error_str)
    RETURN
  END IF
  ndofs=tMaker_equil_obj%P%ndofs
CASE DEFAULT
  CALL copy_string("Invalid profile type specified",error_str)
END SELECT
END SUBROUTINE tokamaker_get_profile_ndofs
!---------------------------------------------------------------------------------
!> Retrieve degrees of freedom for desired flux profile
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_profile_dofs(tMaker_equil_ptr,prof_type,dofs,error_str) BIND(C,NAME="tokamaker_get_profile_dofs")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: prof_type !< Type of profile (1: F*F', 2: P')
TYPE(c_ptr), VALUE, INTENT(in) :: dofs !< Array of degrees of freedom
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(r8), POINTER :: dofs_tmp(:)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
SELECT CASE(prof_type)
CASE(1)
  IF(.NOT.ASSOCIATED(tMaker_equil_obj%I))THEN
    CALL copy_string("Profile not allocated",error_str)
    RETURN
  END IF
  CALL c_f_pointer(dofs, dofs_tmp, [tMaker_equil_obj%I%ndofs])
  CALL tMaker_equil_obj%I%get_cofs(dofs_tmp)
CASE(2)
  IF(.NOT.ASSOCIATED(tMaker_equil_obj%P))THEN
    CALL copy_string("Profile not allocated",error_str)
    RETURN
  END IF
  CALL c_f_pointer(dofs, dofs_tmp, [tMaker_equil_obj%P%ndofs])
  CALL tMaker_equil_obj%P%get_cofs(dofs_tmp)
CASE DEFAULT
  CALL copy_string("Invalid profile type specified",error_str)
END SELECT
END SUBROUTINE tokamaker_get_profile_dofs
!---------------------------------------------------------------------------------
!> Set degrees of freedom for desired flux profile
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_profile_dofs(tMaker_equil_ptr,prof_type,dofs,error_str) BIND(C,NAME="tokamaker_set_profile_dofs")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: prof_type !< Type of profile (1: F*F', 2: P')
TYPE(c_ptr), VALUE, INTENT(in) :: dofs !< Array of degrees of freedom
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: ierr
REAL(r8), POINTER :: dofs_tmp(:)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
SELECT CASE(prof_type)
CASE(1)
  IF(.NOT.ASSOCIATED(tMaker_equil_obj%I))THEN
    CALL copy_string("Profile not allocated",error_str)
    RETURN
  END IF
  IF(tMaker_equil_obj%I%ndofs==0)RETURN
  CALL c_f_pointer(dofs, dofs_tmp, [tMaker_equil_obj%I%ndofs])
  ierr=tMaker_equil_obj%I%set_cofs(dofs_tmp)
  IF(ierr/=0)CALL copy_string("Error setting profile degrees of freedom",error_str)
CASE(2)
  IF(.NOT.ASSOCIATED(tMaker_equil_obj%P))THEN
    CALL copy_string("Profile not allocated",error_str)
    RETURN
  END IF
  IF(tMaker_equil_obj%P%ndofs==0)RETURN
  CALL c_f_pointer(dofs, dofs_tmp, [tMaker_equil_obj%P%ndofs])
  ierr=tMaker_equil_obj%P%set_cofs(dofs_tmp)
  IF(ierr/=0)CALL copy_string("Error setting profile degrees of freedom",error_str)
CASE DEFAULT
  CALL copy_string("Invalid profile type specified",error_str)
END SELECT
END SUBROUTINE tokamaker_set_profile_dofs
!---------------------------------------------------------------------------------
!> Load kinetic profile specification files (Te, Ti, ne, ni, Zeff, jphi_fixed, jphi_saw)
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_load_kinetic_profiles(tMaker_equil_ptr,te_file,ne_file,ti_file,ni_file,zeff_file, &
    jphi_fixed_file,jphi_saw_file,error_str) BIND(C,NAME="tokamaker_load_kinetic_profiles")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
CHARACTER(KIND=c_char), INTENT(in) :: te_file(OFT_PATH_SLEN) !< Electron temperature [keV] profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: ne_file(OFT_PATH_SLEN) !< Electron density [m^-3] profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: ti_file(OFT_PATH_SLEN) !< Ion temperature [keV] profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: ni_file(OFT_PATH_SLEN) !< Ion density [m^-3] profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: zeff_file(OFT_PATH_SLEN) !< Effective charge [-] profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: jphi_fixed_file(OFT_PATH_SLEN) !< Fixed jphi [A/m^2] profile specification file
CHARACTER(KIND=c_char), INTENT(in) :: jphi_saw_file(OFT_PATH_SLEN) !< Input sawtooth jphi [A/m^2] profile specification file
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=OFT_PATH_SLEN) :: tmp_str
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL copy_string_rev(te_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%Te)
CALL copy_string_rev(ne_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%ne)
CALL copy_string_rev(ti_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%Ti)
CALL copy_string_rev(ni_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%ni)
CALL copy_string_rev(zeff_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%Zeff)
CALL copy_string_rev(jphi_fixed_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%jphi_fixed)
CALL copy_string_rev(jphi_saw_file,tmp_str)
IF(TRIM(tmp_str)/='none')CALL reload_profile(tmp_str,tMaker_equil_obj%jphi_saw)
CALL torflux_setup(tMaker_equil_obj,resettle=.TRUE.)
END SUBROUTINE tokamaker_load_kinetic_profiles
!---------------------------------------------------------------------------------
!> Load a profile specification file into `prof`, deleting the profile it replaces
!---------------------------------------------------------------------------------
SUBROUTINE reload_profile(filename,prof)
CHARACTER(LEN=*), INTENT(in) :: filename !< Profile specification file
CLASS(flux_func), POINTER, INTENT(inout) :: prof !< Profile to replace
IF(ASSOCIATED(prof))THEN
  CALL prof%delete()
  DEALLOCATE(prof)
END IF
CALL gs_profile_load(filename,prof)
END SUBROUTINE reload_profile
!---------------------------------------------------------------------------------
!> Set bootstrap current options on the jphi_bs_flux_func object inside gs_equil.
!!
!! Fields of @p bops are those of @ref grad_shaf_bootstrap::boot_ops "boot_ops".
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_boot_ops(tMaker_equil_ptr,bops,error_str) BIND(C,NAME="tokamaker_set_boot_ops")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(tokamaker_boot_ops_type), INTENT(in) :: bops !< Bootstrap options to apply
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CLASS(flux_func), POINTER :: I_base
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
I_base=>torflux_unwrap(tMaker_equil_obj%I)
SELECT TYPE(I => I_base)
TYPE IS (jphi_bs_flux_func)
  I%boot_ops%initialized = .TRUE.
  I%boot_ops%isolate_edge_jbs = bops%isolate_edge_jbs
  I%boot_ops%scale_jbs = bops%scale_jbs
  I%boot_ops%djbs_tol = bops%djbs_tol
  I%boot_ops%diagnose_bs = bops%diagnose_bs
  I%boot_ops%taper_edge_jphi = bops%taper_edge_jphi
  I%boot_ops%taper_edge_psi0 = bops%taper_edge_psi0
  I%boot_ops%taper_edge_shape = bops%taper_edge_shape
  I%boot_ops%saw_q_s = bops%saw_q_s
  I%boot_ops%saw_dq = bops%saw_dq
  I%boot_ops%saw_tol = bops%saw_tol
  I%boot_ops%saw_relax = bops%saw_relax
  I%boot_ops%saw_ramp = bops%saw_ramp
  I%boot_ops%saw_rule = bops%saw_rule
CLASS DEFAULT
  CALL copy_string('Run set_profiles with a jphi-split-bootstrap profile before calling set_boot_ops.',error_str)
END SELECT
END SUBROUTINE tokamaker_set_boot_ops
!---------------------------------------------------------------------------------
!> Get bootstrap current options from the jphi_bs_flux_func object.
!!
!! Returns the current Fortran-side state of the bootstrap options and whether
!! they have been initialized (e.g. loaded from file or set via tokamaker_set_boot_ops).
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_boot_ops(tMaker_equil_ptr,bops,initialized,error_str) BIND(C,NAME="tokamaker_get_boot_ops")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(tokamaker_boot_ops_type), INTENT(out) :: bops !< Bootstrap options read from object
LOGICAL(c_bool), INTENT(out) :: initialized !< .TRUE. if boot_ops have been initialized
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CLASS(flux_func), POINTER :: I_base
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
I_base=>torflux_unwrap(tMaker_equil_obj%I)
SELECT TYPE(I => I_base)
TYPE IS (jphi_bs_flux_func)
  initialized = I%boot_ops%initialized
  bops%isolate_edge_jbs = I%boot_ops%isolate_edge_jbs
  bops%scale_jbs = I%boot_ops%scale_jbs
  bops%djbs_tol = I%boot_ops%djbs_tol
  bops%diagnose_bs = I%boot_ops%diagnose_bs
  bops%taper_edge_jphi = I%boot_ops%taper_edge_jphi
  bops%taper_edge_psi0 = I%boot_ops%taper_edge_psi0
  bops%taper_edge_shape = I%boot_ops%taper_edge_shape
  bops%saw_q_s = I%boot_ops%saw_q_s
  bops%saw_dq = I%boot_ops%saw_dq
  bops%saw_tol = I%boot_ops%saw_tol
  bops%saw_relax = I%boot_ops%saw_relax
  bops%saw_ramp = I%boot_ops%saw_ramp
  bops%saw_rule = I%boot_ops%saw_rule
CLASS DEFAULT
  initialized = .FALSE. ! Not a bootstrap profile: no options
END SELECT
END SUBROUTINE tokamaker_get_boot_ops
!---------------------------------------------------------------------------------
!> Get one current profile of the last jphi_bs_update (`boot_profs`, see `boot_prof_names`) by name.
!!
!! Returns a C pointer into the Fortran-owned array, or n = 0 if it is not available (also when
!! ffp_prof is not of type jphi-split-bootstrap).
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_boot_prof(tMaker_equil_ptr,name,n,prof_ptr,error_str) BIND(C,NAME="tokamaker_get_boot_prof")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
CHARACTER(KIND=c_char), INTENT(in) :: name(*) !< Profile name (null-terminated)
INTEGER(c_int), INTENT(out) :: n !< Size of the profile (0 if not available)
TYPE(c_ptr), INTENT(out) :: prof_ptr !< Pointer to the profile (c_null_ptr if not available)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=32) :: name_f
REAL(r8), POINTER :: vals(:)
CLASS(flux_func), POINTER :: I_base
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
n = 0
prof_ptr = c_null_ptr
CALL copy_string_rev(name,name_f)
I_base=>torflux_unwrap(tMaker_equil_obj%I)
SELECT TYPE(I => I_base)
TYPE IS (jphi_bs_flux_func)
  CALL boot_prof_access(I%boot_profs,name_f,get=vals)
  IF(ASSOCIATED(vals))THEN
    n = SIZE(vals, KIND=c_int)
    prof_ptr = c_loc(vals)
  END IF
END SELECT
END SUBROUTINE tokamaker_get_boot_prof
!---------------------------------------------------------------------------------
!> Get the sawtooth scalars of the last jphi_bs_update (zero if none or not a bootstrap profile)
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_boot_saw(tMaker_equil_ptr,saw_rho_m,saw_rho_out,saw_n_dips,error_str) &
  BIND(C,NAME="tokamaker_get_boot_saw")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
REAL(c_double), INTENT(out) :: saw_rho_m !< Sawtooth radius at the last reset (0 = none)
REAL(c_double), INTENT(out) :: saw_rho_out !< Outer end of the last reset (0 = none)
INTEGER(c_int), INTENT(out) :: saw_n_dips !< Regions reset at the last reset
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CLASS(flux_func), POINTER :: I_base
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
saw_rho_m = 0.d0
saw_rho_out = 0.d0
saw_n_dips = 0
I_base=>torflux_unwrap(tMaker_equil_obj%I)
SELECT TYPE(I => I_base)
TYPE IS (jphi_bs_flux_func)
  saw_rho_m = I%boot_profs%saw_rho_m
  saw_rho_out = I%boot_profs%saw_rho_out
  saw_n_dips = I%boot_profs%saw_n_dips
END SELECT
END SUBROUTINE tokamaker_get_boot_saw
!---------------------------------------------------------------------------------
!> 1-D sawtooth q reset (@ref grad_shaf_bootstrap::saw_reset_1d) on given profiles, axis first.
!! scal = [rho_s, rho_m, n_dips, w, rho_out]
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_saw_reset_1d(n,rho,q,itor,area,c1,q_s,dq,ramp,rule,q_new,dj,wr,scal,ierr) &
    BIND(C,NAME="tokamaker_saw_reset_1d")
INTEGER(c_int), VALUE, INTENT(in) :: n !< Number of points
REAL(c_double), INTENT(in) :: rho(n) !< Radius, ascending from the axis
REAL(c_double), INTENT(in) :: q(n) !< Base q
REAL(c_double), INTENT(in) :: itor(n) !< Enclosed current
REAL(c_double), INTENT(in) :: area(n) !< Enclosed area
REAL(c_double), INTENT(in) :: c1(n) !< d(jtor)/d(jphi)
REAL(c_double), VALUE, INTENT(in) :: q_s !< Reset q on axis
REAL(c_double), VALUE, INTENT(in) :: dq !< Mixing radius offset
REAL(c_double), VALUE, INTENT(in) :: ramp !< Trigger ramp
INTEGER(c_int), VALUE, INTENT(in) :: rule !< Reset rule (1 fuse, 2 local)
REAL(c_double), INTENT(out) :: q_new(n) !< Reset q
REAL(c_double), INTENT(out) :: dj(n) !< Reset current (jphi units of itor/area)
REAL(c_double), INTENT(out) :: wr(n) !< Per-node reset weight
REAL(c_double), INTENT(out) :: scal(5) !< rho_s, rho_m, n_dips, w, rho_out
INTEGER(c_int), INTENT(out) :: ierr !< 0 on success, nonzero if the reset failed (no reset)
INTEGER(i4) :: n_dips
CALL saw_reset_1d(n,rho,q,itor,area,c1,q_s,dq,ramp,rule,q_new,dj,wr,scal(1),scal(2),scal(5),n_dips,scal(4),ierr)
scal(3) = REAL(n_dips,8)
END SUBROUTINE tokamaker_saw_reset_1d
!---------------------------------------------------------------------------------
!> Initialize \f$ \psi \f$ using a uniform or specified current source
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_init_psi(tMaker_ptr,r0,z0,a,kappa,delta,rhs_source,error_str) BIND(C,NAME="tokamaker_init_psi")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
REAL(c_double), VALUE, INTENT(in) :: r0 !< Major radius
REAL(c_double), VALUE, INTENT(in) :: z0 !< Vertical position
REAL(c_double), VALUE, INTENT(in) :: a !< Minor radius
REAL(c_double), VALUE, INTENT(in) :: kappa !< Elongation
REAL(c_double), VALUE, INTENT(in) :: delta !< Triangularity
TYPE(c_ptr), VALUE, INTENT(in) :: rhs_source !< Current source term (optional)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: ierr
REAL(8), POINTER, DIMENSION(:) :: rhs_tmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_obj%device,error_str))RETURN
IF(c_associated(rhs_source))THEN
  CALL c_f_pointer(rhs_source, rhs_tmp, [tMaker_obj%gs_equil%psi%n])
  CALL tMaker_obj%device%init_psi(tMaker_obj%gs_equil,ierr,curr_source=rhs_tmp)
ELSE
  CALL tMaker_obj%device%init_psi(tMaker_obj%gs_equil,ierr,r0=[r0,z0],a=a,kappa=kappa,delta=delta)
END IF
IF(ierr/=0)CALL copy_string(gs_err_reason(ierr),error_str)
END SUBROUTINE tokamaker_init_psi
!---------------------------------------------------------------------------------
!> Update the magnetic permeability in iron regions
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_update_mu(tMaker_ptr,damping,hybrid,error_str) BIND(C,NAME="tokamaker_update_mu")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
REAL(c_double), VALUE, INTENT(in) :: damping !< Fraction of the previous permeability kept
LOGICAL(c_bool), VALUE, INTENT(in) :: hybrid !< Use the hybrid H/B update (see @ref oft_gs::gs_iron_mu "gs_iron_mu")
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: valid
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
valid=ieee_is_finite(damping)
IF(valid)valid=(damping>=0.d0).AND.(damping<=1.d0)
IF(.NOT.valid)THEN
  CALL copy_string('Permeability damping must be between 0 and 1',error_str)
  RETURN
END IF
CALL gs_update_mu(tMaker_obj%gs_equil,damping=damping,hybrid=LOGICAL(hybrid))
END SUBROUTINE tokamaker_update_mu
!---------------------------------------------------------------------------------
!> Get or set the relative permeability of each region
!!
!! - `mode = 0`: Return the present permeability of each region
!! - `mode = 1`: Return the permeability from the B-H curve for the present \f$ \psi \f$ (see @ref gs_iron_mu), without applying it
!! - `mode = 2`: Return the permeability from the hybrid H/B update for the present \f$ \psi \f$ and permeability (see @ref gs_iron_mu), without applying it
!! - `mode = 3`: Return the area-averaged poloidal field [T] in each iron region (0 elsewhere)
!! - `mode = 4`: Set the permeability of iron regions from `mu_reg` and rebuild the operators (see @ref gs_iron_rebuild)
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_iron_mu(tMaker_ptr,mu_reg,mode,error_str) BIND(C,NAME="tokamaker_iron_mu")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: mu_reg !< Relative permeability of each region [nreg]
INTEGER(c_int), VALUE, INTENT(in) :: mode !< Operation (see above)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i
LOGICAL :: valid
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
REAL(8), ALLOCATABLE, DIMENSION(:) :: mu_tmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
TYPE(gs_factory), POINTER :: device
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
device=>tMaker_obj%device
CALL c_f_pointer(mu_reg, vals_tmp, [device%fe_rep%mesh%nreg])
SELECT CASE(mode)
CASE(0)
  vals_tmp=1.d0
  IF(.NOT.ASSOCIATED(device%mu_cell))RETURN
  DO i=1,device%fe_rep%mesh%nc
    vals_tmp(device%fe_rep%mesh%reg(i))=device%mu_cell(i)
  END DO
CASE(1)
  CALL gs_iron_mu(device,tMaker_obj%gs_equil%psi,tMaker_obj%gs_equil%psiscale,vals_tmp)
CASE(2)
  CALL gs_iron_mu(device,tMaker_obj%gs_equil%psi,tMaker_obj%gs_equil%psiscale,vals_tmp,hybrid=.TRUE.)
CASE(3)
  ALLOCATE(mu_tmp(device%fe_rep%mesh%nreg))
  CALL gs_iron_mu(device,tMaker_obj%gs_equil%psi,tMaker_obj%gs_equil%psiscale,mu_tmp,bpol_reg=vals_tmp)
  DEALLOCATE(mu_tmp)
CASE(4)
  IF(.NOT.(ASSOCIATED(device%mag_suscep).AND.ASSOCIATED(device%mu_cell)))THEN
    CALL copy_string('No iron regions defined',error_str)
    RETURN
  END IF
  !---Check all iron regions before changing any
  DO i=1,device%fe_rep%mesh%nreg
    IF(device%mag_suscep(i)<-1.d98)CYCLE
    valid=ieee_is_finite(vals_tmp(i))
    IF(valid)valid=(vals_tmp(i)>0.d0)
    IF(.NOT.valid)THEN
      CALL copy_string('Relative permeability of iron regions must be finite and positive',error_str)
      RETURN
    END IF
  END DO
  DO i=1,device%fe_rep%mesh%nc
    IF(device%mag_suscep(device%fe_rep%mesh%reg(i))<-1.d98)CYCLE
    device%mu_cell(i)=vals_tmp(device%fe_rep%mesh%reg(i))
  END DO
  CALL gs_iron_rebuild(device)
CASE DEFAULT
  CALL copy_string('Invalid mode',error_str)
END SELECT
END SUBROUTINE tokamaker_iron_mu
!---------------------------------------------------------------------------------
!> Check that an equilibrium solve (@ref tokamaker_solve or @ref tokamaker_lin_solve) can start
!!
!! @returns `.TRUE.` if the solve can proceed, otherwise `.FALSE.` with the reason in `error_str`
!---------------------------------------------------------------------------------
FUNCTION tokamaker_solve_ready(tMaker_obj,error_str) RESULT(ready)
TYPE(tokamaker_instance), INTENT(inout) :: tMaker_obj !< TokaMaker object
CHARACTER(KIND=c_char), INTENT(inout) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if ready)
LOGICAL :: ready
INTEGER(i4) :: ntargets
CHARACTER(LEN=256) :: missing
ready=.FALSE.
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_obj%device,error_str))RETURN
!---Inputs the bootstrap profile needs (missing ones would abort inside the solve; a vacuum solve updates it too)
IF(ASSOCIATED(tMaker_obj%gs_equil%I))THEN
  SELECT TYPE(I=>torflux_unwrap(tMaker_obj%gs_equil%I))
  TYPE IS(jphi_bs_flux_func)
    missing=jphi_bs_missing_inputs(tMaker_obj%gs_equil)
    IF(LEN_TRIM(missing)>0)THEN
      CALL copy_string('jphi-split-bootstrap profile requires '//TRIM(missing),error_str)
      RETURN
    END IF
  END SELECT
END IF
IF(ANY(tMaker_obj%device%rcoils>0.d0).AND.(tMaker_obj%device%dt>0.d0))THEN
  ntargets=tMaker_obj%gs_equil%isoflux_ntargets+tMaker_obj%gs_equil%flux_ntargets+tMaker_obj%gs_equil%saddle_ntargets
  IF(ntargets>0)THEN
    CALL copy_string('Use of shape targets with time-dependence and Vcoils is not supported at this time',error_str)
    RETURN
  END IF
END IF
ready=.TRUE.
END FUNCTION tokamaker_solve_ready
!---------------------------------------------------------------------------------
!> Perform nonlinear solve to find equilibrium solution for given profiles, targets, etc.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_solve(tMaker_ptr,vacuum,nl_its,error_str) BIND(C,NAME="tokamaker_solve")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
LOGICAL(c_bool), VALUE, INTENT(in) :: vacuum !< Perform vacuum solve?
INTEGER(c_int), INTENT(out) :: nl_its !< Number of nonlinear iterations
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: ierr
LOGICAL :: vac_save
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_solve_ready(tMaker_obj,error_str))RETURN
IF(vacuum)THEN
  vac_save=tMaker_obj%gs_equil%has_plasma
  tMaker_obj%gs_equil%has_plasma=.FALSE.
END IF
tMaker_obj%device%timing=0.d0
CALL tMaker_obj%device%solve(tMaker_obj%gs_equil,ierr)
IF(vacuum)tMaker_obj%gs_equil%has_plasma=vac_save
IF(ierr/=0)CALL copy_string(gs_err_reason(ierr),error_str)
nl_its=tMaker_obj%device%nl_its
END SUBROUTINE tokamaker_solve
!---------------------------------------------------------------------------------
!> Take one frozen-source step of the nonlinear solve from the current equilibrium
!!
!! See @ref grad_shaf::gs_lin_solve. From a converged equilibrium the step returns that equilibrium, and its
!! change under perturbed profiles, scales, targets or coil currents is the frozen-source linearization.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_lin_solve(tMaker_ptr,error_str) BIND(C,NAME="tokamaker_lin_solve")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: ierr
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_solve_ready(tMaker_obj,error_str))RETURN
tMaker_obj%device%timing=0.d0
CALL tMaker_obj%device%lin_solve(tMaker_obj%gs_equil,ierr)
IF(ierr/=0)CALL copy_string(gs_err_reason(ierr),error_str)
END SUBROUTINE tokamaker_lin_solve
!---------------------------------------------------------------------------------
!> Perform linear solve to find vacuum solution for given BCs and current sources
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_vac_solve(tMaker_ptr,psi_in,rhs_source,error_str) BIND(C,NAME="tokamaker_vac_solve")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: psi_in !< Input: BCs for \f$ \psi \f$, Output: solution \f$ \psi \f$
TYPE(c_ptr), VALUE, INTENT(in) :: rhs_source !< Current source term [A/m^2] (optional)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: j,k,ierr
REAL(8), POINTER, DIMENSION(:) :: vals_tmp,rhs_tmp
CLASS(oft_vector), POINTER :: psi_tmp,rhs_vec
TYPE(oft_lag_brinterp) :: source_field
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
NULLIFY(psi_tmp)
CALL tMaker_obj%gs_equil%psi%new(psi_tmp)
CALL c_f_pointer(psi_in, vals_tmp, [tMaker_obj%gs_equil%psi%n])
CALL psi_tmp%restore_local(vals_tmp)
!
IF(c_associated(rhs_source))THEN
  NULLIFY(rhs_tmp)
  CALL tMaker_obj%gs_equil%psi%new(rhs_vec)
  CALL c_f_pointer(rhs_source, rhs_tmp, [tMaker_obj%gs_equil%psi%n])
  CALL rhs_vec%restore_local(rhs_tmp)
  CALL rhs_vec%scale(mu0)
  source_field%u=>rhs_vec
  CALL source_field%setup(tMaker_obj%device%fe_rep)
  CALL tMaker_obj%device%vac_solve(tMaker_obj%gs_equil,psi_tmp,rhs_source=source_field,ierr=ierr)
  CALL source_field%delete()
  CALL rhs_vec%delete()
  DEALLOCATE(rhs_vec)
ELSE
  CALL tMaker_obj%device%vac_solve(tMaker_obj%gs_equil,psi_tmp,ierr=ierr)
END IF
CALL psi_tmp%get_local(vals_tmp)
CALL psi_tmp%delete()
DEALLOCATE(psi_tmp)
END SUBROUTINE tokamaker_vac_solve
!---------------------------------------------------------------------------------
!> Perform an equilibrium reconstruction using TokaMaker
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_recon_run(tMaker_ptr,vacuum,settings,error_flag) BIND(C,NAME="tokamaker_recon_run")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
LOGICAL(c_bool), VALUE, INTENT(in) :: vacuum !< Reconstruct vacuum equilibrium (no plasma)?
TYPE(tokamaker_recon_settings_type), INTENT(in) :: settings !< Reconstruction settings struct
INTEGER(c_int), INTENT(out) :: error_flag !< Error flag (0 if no error)
LOGICAL :: fitI,fitP,fit_Pscale,fit_FFPscale,fitR0,fitZ0,fitCoils,fitF0,fixedCentering,vac_save
CHARACTER(KIND=c_char), POINTER, DIMENSION(:) :: infile_c,outfile_c
CHARACTER(LEN=OFT_PATH_SLEN) :: infile,outfile
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj))THEN
  error_flag=-100
  RETURN
END IF
IF(.NOT.tokamaker_require_equil(tMaker_obj))THEN
  error_flag=-101
  RETURN
END IF
IF(tMaker_obj%device%mirror_mode.AND.(tMaker_obj%device%nlimiter_pts==0))THEN
  error_flag=-103 ! Mirror mode requires at least one limiter point (see tokamaker_require_mirror_lim)
  RETURN
END IF
error_flag=0
vac_save=tMaker_obj%gs_equil%has_plasma
IF(vacuum)tMaker_obj%gs_equil%has_plasma=.FALSE.
fitI=settings%fitI
fitP=settings%fitP
fit_Pscale=settings%fit_Pscale
fit_FFPscale=settings%fit_FFPscale
fitR0=settings%fitR0
fitZ0=settings%fitZ0
fitCoils=settings%fitCoils
fitF0=settings%fitF0
fixedCentering=settings%fixedCentering
fit_pm=settings%pm
CALL c_f_pointer(settings%infile,infile_c,[OFT_PATH_SLEN])
CALL c_f_pointer(settings%outfile,outfile_c,[OFT_PATH_SLEN])
CALL copy_string_rev(infile_c,infile)
CALL copy_string_rev(outfile_c,outfile)
tMaker_obj%device%timing=0.d0
CALL fit_gs(tMaker_obj%gs_equil,infile,outfile,fitI,fitP,fit_Pscale,&
            fit_FFPscale,fitR0,fitZ0,fitCoils,fitF0, &
            fixedCentering)
CALL gs_profile_save(TRIM(outfile)//'_fprof',tMaker_obj%gs_equil%I)
CALL gs_profile_save(TRIM(outfile)//'_pprof',tMaker_obj%gs_equil%P)
tMaker_obj%gs_equil%has_plasma=vac_save
END SUBROUTINE tokamaker_recon_run
!---------------------------------------------------------------------------------
!> Perform an equilibrium reconstruction using TokaMaker
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_recon_setup(tMaker_ptr,settings,ncons,error_flag) BIND(C,NAME="tokamaker_recon_setup")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(tokamaker_recon_settings_type), INTENT(in) :: settings !< Reconstruction settings struct
INTEGER(c_int), INTENT(out) :: ncons !< Number of constraints
INTEGER(c_int), INTENT(out) :: error_flag !< Error flag (0 if no error)
CHARACTER(KIND=c_char), POINTER, DIMENSION(:) :: infile_c
CHARACTER(LEN=OFT_PATH_SLEN) :: infile
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj))THEN
  error_flag=-100
  RETURN
END IF
IF(.NOT.tokamaker_require_equil(tMaker_obj))THEN
  error_flag=-101
  RETURN
END IF
error_flag=0
IF(ASSOCIATED(tMaker_obj%recon_constraints))CALL tokamaker_recon_destroy(tMaker_ptr,error_flag)
CALL c_f_pointer(settings%infile,infile_c,[OFT_PATH_SLEN])
CALL copy_string_rev(infile_c,infile)
CALL fit_gs_setup(tMaker_obj%gs_equil,tMaker_obj%recon_constraints,infile)
ncons=SIZE(tMaker_obj%recon_constraints)
END SUBROUTINE tokamaker_recon_setup
!---------------------------------------------------------------------------------
!> Perform an equilibrium reconstruction using TokaMaker
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_recon_destroy(tMaker_ptr,error_flag) BIND(C,NAME="tokamaker_recon_destroy")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
INTEGER(c_int), INTENT(out) :: error_flag !< Error flag (0 if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj))THEN
  error_flag=-100
  RETURN
END IF
IF(.NOT.tokamaker_require_equil(tMaker_obj))THEN
  error_flag=-101
  RETURN
END IF
error_flag=0
IF(.NOT.ASSOCIATED(tMaker_obj%recon_constraints))RETURN
CALL fit_gs_destroy(tMaker_obj%gs_equil,tMaker_obj%recon_constraints)
END SUBROUTINE tokamaker_recon_destroy
!---------------------------------------------------------------------------------
!> Perform an equilibrium reconstruction using TokaMaker
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_recon_err(tMaker_ptr,vacuum,settings,error_mat,error_flag) BIND(C,NAME="tokamaker_recon_err")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
LOGICAL(c_bool), VALUE, INTENT(in) :: vacuum !< Reconstruct vacuum equilibrium (no plasma)?
TYPE(tokamaker_recon_settings_type), INTENT(in) :: settings !< Reconstruction settings struct
TYPE(c_ptr), VALUE, INTENT(in) :: error_mat !< Pointer to error matrix or void to write to file
INTEGER(c_int), INTENT(out) :: error_flag !< Error flag (0 if no error)
REAL(r8), POINTER :: error_mat_tmp(:,:)
CHARACTER(KIND=c_char), POINTER, DIMENSION(:) :: outfile_c
CHARACTER(LEN=OFT_PATH_SLEN) :: outfile
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj))THEN
  error_flag=-100
  RETURN
END IF
IF(.NOT.tokamaker_require_equil(tMaker_obj))THEN
  error_flag=-101
  RETURN
END IF
IF(.NOT.ASSOCIATED(tMaker_obj%recon_constraints))THEN
  error_flag=-102
  RETURN
END IF
error_flag=0
IF(vacuum)tMaker_obj%gs_equil%has_plasma=.FALSE.
CALL c_f_pointer(settings%outfile,outfile_c,[OFT_PATH_SLEN])
CALL copy_string_rev(outfile_c,outfile)
tMaker_obj%device%timing=0.d0
IF(c_associated(error_mat))THEN
  CALL c_f_pointer(error_mat, error_mat_tmp, [4,SIZE(tMaker_obj%recon_constraints)])
  CALL fit_gs_error(tMaker_obj%gs_equil,tMaker_obj%recon_constraints,outfile,error_mat=error_mat_tmp)
ELSE
  CALL fit_gs_error(tMaker_obj%gs_equil,tMaker_obj%recon_constraints,outfile)
END IF
tMaker_obj%gs_equil%has_plasma=.TRUE.
END SUBROUTINE tokamaker_recon_err
!---------------------------------------------------------------------------------
!> Compute eigenvalues/eigenvectors of linearized plasma-conductor system
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_eig_td(tMaker_equil_ptr,omega,neigs,eigs,eig_vecs,include_bounds,eta_plasma,nrho,rho_prof, &
  grad_floor,flux_constraint,pm,error_str) BIND(C,NAME="tokamaker_eig_td")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
REAL(c_double), VALUE, INTENT(in) :: omega !< Shift parameter for eigenvalue solve
INTEGER(c_int), VALUE, INTENT(in) :: neigs !< Number of eigenvalues to compute
TYPE(c_ptr), VALUE, INTENT(in) :: eigs !< Eigenvalues array
TYPE(c_ptr), VALUE, INTENT(in) :: eig_vecs !< Eigenvectors array
LOGICAL(c_bool), VALUE, INTENT(in) :: include_bounds !< Include boundary conditions
REAL(c_double), VALUE, INTENT(in) :: eta_plasma !< Plasma resistivity
INTEGER(c_int), VALUE, INTENT(in) :: nrho !< Number of points in mass density profile (0 for no plasma inertia)
TYPE(c_ptr), VALUE, INTENT(in) :: rho_prof !< Mass density profile [2,nrho] (normalized flux, density [kg/m^3])
REAL(c_double), VALUE, INTENT(in) :: grad_floor !< Floor for \f$ |\nabla \psi| \f$ in the inertia term, relative to its plasma maximum
LOGICAL(c_bool), VALUE, INTENT(in) :: flux_constraint !< Constrain \f$ \int_P \delta\psi / R dA = 0 \f$ over the plasma?
LOGICAL(c_bool), VALUE, INTENT(in) :: pm !< Report solver progress?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER :: eigs_tmp(:,:),eig_vecs_tmp(:,:),rho_tmp(:,:)
INTEGER(4) :: ierr
LOGICAL :: pm_save
TYPE(gs_equil), POINTER :: tMaker_equil_obj
#ifdef HAVE_ARPACK
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(.NOT.tokamaker_require_free(tMaker_equil_obj%device,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_equil_obj%device,error_str))RETURN
IF(ANY(tMaker_equil_obj%device%Rcoils>0.d0))THEN
  CALL copy_string('Eigenvalue solve not supported with Vcoils',error_str)
  RETURN
END IF
CALL c_f_pointer(eigs, eigs_tmp, [2,neigs])
CALL c_f_pointer(eig_vecs, eig_vecs_tmp, [tMaker_equil_obj%psi%n,neigs])
pm_save=oft_env%pm; oft_env%pm=pm
CALL c_f_pointer(rho_prof, rho_tmp, [2,nrho]) ! Empty (no plasma inertia) if nrho=0
CALL eig_gs_td(tMaker_equil_obj,neigs,eigs_tmp,eig_vecs_tmp,-omega,LOGICAL(include_bounds),eta_plasma, &
  rho_prof=rho_tmp,grad_floor=grad_floor,flux_constraint=LOGICAL(flux_constraint),ierr=ierr)
oft_env%pm=pm_save
SELECT CASE(ierr)
  CASE(1)
    CALL copy_string('Error in eigenvalue solve',error_str)
  CASE(2)
    CALL copy_string('Flux constraint requires a plasma (no plasma region inside the LCFS)',error_str)
  CASE(3)
    CALL copy_string('Flux constraint is singular at this shift (omega is at an eigenvalue of the constrained system): change omega slightly',error_str)
END SELECT
!---Convert eigenvalues from decay rates to growth rates
eigs_tmp=-eigs_tmp ! Applied to real and imaginary parts (imaginary parts are zero without inertia)
#else
CALL copy_string('Eigenvalue solve requires ARPACK',error_str)
#endif
END SUBROUTINE tokamaker_eig_td
!---------------------------------------------------------------------------------
!> Compute eigenvalues/eigenvectors of conductor (wall) system
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_eig_wall(tMaker_ptr,neigs,eigs,eig_vecs,pm,error_str) BIND(C,NAME="tokamaker_eig_wall")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
INTEGER(c_int), VALUE, INTENT(in) :: neigs !< Number of eigenvalues to compute
TYPE(c_ptr), VALUE, INTENT(in) :: eigs !< Eigenvalues array
TYPE(c_ptr), VALUE, INTENT(in) :: eig_vecs !< Eigenvectors array
LOGICAL(c_bool), VALUE, INTENT(in) :: pm !< Report solver progress?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8) :: ffp_scale_save,p_scale_save
REAL(8), POINTER :: eigs_tmp(:,:),eig_vecs_tmp(:,:)
LOGICAL :: pm_save
TYPE(tokamaker_instance), POINTER :: tMaker_obj
#ifdef HAVE_ARPACK
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_free(tMaker_obj%device,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_obj%device,error_str))RETURN
IF(ANY(tMaker_obj%device%Rcoils>0.d0))THEN
  CALL copy_string('Eigenvalue solve not supported with Vcoils',error_str)
  RETURN
END IF
CALL c_f_pointer(eigs, eigs_tmp, [2,neigs])
CALL c_f_pointer(eig_vecs, eig_vecs_tmp, [tMaker_obj%gs_equil%psi%n,neigs])
ffp_scale_save=tMaker_obj%gs_equil%ffp_scale; tMaker_obj%gs_equil%ffp_scale=0.d0
p_scale_save=tMaker_obj%gs_equil%p_scale; tMaker_obj%gs_equil%p_scale=0.d0
pm_save=oft_env%pm; oft_env%pm=pm
CALL eig_gs_td(tMaker_obj%gs_equil,neigs,eigs_tmp,eig_vecs_tmp,0.d0,.FALSE.,-1.d0)
oft_env%pm=pm_save
IF((eigs_tmp(1,1)<-1.d98).AND.(eigs_tmp(2,1)<-1.d98))CALL copy_string('Error in eigenvalue solve',error_str)
tMaker_obj%gs_equil%ffp_scale=ffp_scale_save
tMaker_obj%gs_equil%p_scale=p_scale_save
#else
CALL copy_string('Eigenvalue solve requires ARPACK',error_str)
#endif
END SUBROUTINE tokamaker_eig_wall
!---------------------------------------------------------------------------------
!> Setup nonlinear time-dependent solver
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_setup_td(tMaker_ptr,dt,lin_tol,nl_tol,pre_plasma,error_str) BIND(C,NAME="tokamaker_setup_td")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
REAL(c_double), VALUE, INTENT(in) :: dt !< Time step size
REAL(c_double), VALUE, INTENT(in) :: lin_tol !< Linear solver tolerance
REAL(c_double), VALUE, INTENT(in) :: nl_tol !< Nonlinear solver tolerance
LOGICAL(c_bool), VALUE, INTENT(in) :: pre_plasma !< Include plasma contributions in preconditioner?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
LOGICAL :: has_dynamics
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_free(tMaker_obj%device,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_obj%device,error_str))RETURN
!---Masked regions are only used by coupled workflows and would bypass the conductor check below
IF(ANY(tMaker_obj%device%ignore_rmask))CALL oft_abort("Time-dependent solve not supported with masked regions", &
  "tokamaker_setup_td",__FILE__)
!---Require at least one resistive conductor or Vcoil, otherwise the time evolution is undefined
has_dynamics=ANY(tMaker_obj%device%cond_regions%eta>0.d0).OR.ANY(tMaker_obj%device%Rcoils>0.d0)
IF(.NOT.has_dynamics)THEN
  CALL copy_string('Time-dependent solve requires at least one conducting region (finite "eta") or Vcoil (see "set_vcoils")',error_str)
  RETURN
END IF
IF(ASSOCIATED(tMaker_obj%gs_td))THEN
  CALL tMaker_obj%gs_td%delete()
  DEALLOCATE(tMaker_obj%gs_td)
END IF
ALLOCATE(tMaker_obj%gs_td)
CALL tMaker_obj%gs_td%setup(tMaker_obj%gs_equil,dt,lin_tol,nl_tol,LOGICAL(pre_plasma))
END SUBROUTINE tokamaker_setup_td
!---------------------------------------------------------------------------------
!> Advance the time-dependent solver by one time step
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_step_td(tMaker_ptr,curr_ptr,volt_ptr,time,dt,nl_its,lin_its,nretry,error_str) BIND(C,NAME="tokamaker_step_td")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: curr_ptr !< Coil currents at end of step
TYPE(c_ptr), VALUE, INTENT(in) :: volt_ptr !< Coil voltages at end of step
REAL(c_double), INTENT(inout) :: time !< Current simulation time
REAL(c_double), INTENT(inout) :: dt !< Time step size
INTEGER(c_int), INTENT(out) :: nl_its !< Number of nonlinear iterations performed
INTEGER(c_int), INTENT(out) :: lin_its !< Number of linear iterations performed
INTEGER(c_int), INTENT(out) :: nretry !< Number of retries performed
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
REAL(8), ALLOCATABLE, DIMENSION(:) :: coil_currents,coil_voltages
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_td(tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_obj%device,error_str))RETURN
ALLOCATE(coil_currents(tMaker_obj%device%ncoils),coil_voltages(tMaker_obj%device%ncoils))
CALL c_f_pointer(curr_ptr, vals_tmp, [tMaker_obj%device%ncoils])
coil_currents=vals_tmp*mu0
CALL c_f_pointer(volt_ptr, vals_tmp, [tMaker_obj%device%ncoils])
coil_voltages=vals_tmp*mu0
CALL tMaker_obj%gs_td%step(coil_currents,coil_voltages,time,dt,nl_its,lin_its,nretry)
DEALLOCATE(coil_currents,coil_voltages)
END SUBROUTINE tokamaker_step_td
!---------------------------------------------------------------------------------
!> Check that a JFNK solve (@ref tokamaker_solve_jfnk) supports the present model, profiles and targets
!!
!! @returns `.TRUE.` if the solve can proceed, otherwise `.FALSE.` with the reason in `error_str`
!---------------------------------------------------------------------------------
FUNCTION tokamaker_jfnk_ready(tMaker_obj,error_str) RESULT(ready)
TYPE(tokamaker_instance), INTENT(inout) :: tMaker_obj !< TokaMaker object
CHARACTER(KIND=c_char), INTENT(inout) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if ready)
LOGICAL :: ready
INTEGER(i4) :: nshape
LOGICAL :: soft,dflux_active,has_vsc
ready=.FALSE.
IF(ANY(tMaker_obj%device%ignore_rmask))THEN
  CALL copy_string('JFNK solve not supported with masked regions',error_str)
  RETURN
END IF
!---Profile and model options that are not part of the JFNK residual
IF(tMaker_obj%gs_equil%mode==0)THEN
  CALL copy_string('JFNK solve requires F*F'' profiles (mode=1)',error_str)
  RETURN
END IF
IF((tMaker_obj%gs_equil%I%coord()/=0).OR.(tMaker_obj%gs_equil%P%coord()/=0))THEN
  CALL copy_string('JFNK solve does not support toroidal flux profiles',error_str)
  RETURN
END IF
IF(tMaker_obj%device%dipole_mode.OR.tMaker_obj%device%mirror_mode.OR.ASSOCIATED(tMaker_obj%gs_equil%P_ani))THEN
  CALL copy_string('JFNK solve does not support dipole or mirror mode or anisotropic pressure',error_str)
  RETURN
END IF
!---Profiles that depend on the equilibrium beyond the flux bounds, which the JFNK residual does not update
SELECT TYPE(I_prof=>torflux_unwrap(tMaker_obj%gs_equil%I))
  CLASS IS(jphi_flux_func)
    CALL copy_string('JFNK solve does not support Jphi profiles (jphi-linterp or jphi-split-bootstrap)',error_str)
    RETURN
  CLASS IS(mercier_flux_func)
    CALL copy_string('JFNK solve does not support Mercier profiles',error_str)
    RETURN
END SELECT
SELECT TYPE(P_prof=>torflux_unwrap(tMaker_obj%gs_equil%P))
  CLASS IS(mercier_flux_func)
    CALL copy_string('JFNK solve does not support Mercier profiles',error_str)
    RETURN
END SELECT
!---Target combinations
soft=ALL(tMaker_obj%device%target_weights(1:2)>0.d0)
IF(soft.AND.(tMaker_obj%device%target_weights(3)<=0.d0).AND. &
  ((tMaker_obj%gs_equil%R0_target>0.d0).OR.(tMaker_obj%gs_equil%Z0_target>-1.d98)))THEN
  CALL copy_string('JFNK solve with soft targets requires a positive O-point weight with R0 or Z0 targets',error_str)
  RETURN
END IF
dflux_active=(tMaker_obj%gs_equil%dflux_target>-1.d98).AND.(tMaker_obj%gs_equil%pax_target<=0.d0) &
  .AND.(tMaker_obj%gs_equil%Ip_ratio_target<-1.d98)
IF(dflux_active.AND.(soft.OR.(tMaker_obj%gs_equil%Ip_target<=0.d0)))THEN
  CALL copy_string('JFNK solve requires an Ip target and hard targets with a Dflux target',error_str)
  RETURN
END IF
IF(dflux_active.AND.tMaker_obj%device%full_domain)THEN
  CALL copy_string('JFNK solve does not support a Dflux target with "full_domain"',error_str)
  RETURN
END IF
nshape=tMaker_obj%gs_equil%isoflux_ntargets+tMaker_obj%gs_equil%flux_ntargets+tMaker_obj%gs_equil%saddle_ntargets
IF(soft.AND.(nshape==0).AND.(tMaker_obj%gs_equil%R0_target<=0.d0).AND.(tMaker_obj%gs_equil%Z0_target<-1.d98))THEN
  CALL copy_string('JFNK solve with soft targets requires isoflux, flux, saddle, R0 or Z0 targets',error_str)
  RETURN
END IF
IF((nshape>0.OR.(soft.AND.((tMaker_obj%gs_equil%R0_target>0.d0).OR.(tMaker_obj%gs_equil%Z0_target>-1.d98)))) &
  .AND.(tMaker_obj%device%ncoils==0))THEN
  CALL copy_string('JFNK solve with isoflux, flux or saddle targets (or soft R0/Z0 targets) requires coils',error_str)
  RETURN
END IF
!---A hard Z0 target (ignored with isoflux or flux targets) sets the VSC current
IF((.NOT.soft).AND.(tMaker_obj%gs_equil%Z0_target>-1.d98).AND. &
  (tMaker_obj%gs_equil%isoflux_ntargets+tMaker_obj%gs_equil%flux_ntargets==0))THEN
  has_vsc=(tMaker_obj%device%ncoils>0)
  IF(has_vsc)has_vsc=ANY(ABS(tMaker_obj%device%coil_vcont)>0.d0)
  IF(.NOT.has_vsc)THEN
    CALL copy_string('JFNK solve with a Z0 target requires a VSC with non-zero coil gains (see set_coil_vsc)',error_str)
    RETURN
  END IF
END IF
ready=.TRUE.
END FUNCTION tokamaker_jfnk_ready
!---------------------------------------------------------------------------------
!> Check that a JFNK solve supports the present model, profiles and targets, without changing anything
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_check_jfnk(tMaker_ptr,error_str) BIND(C,NAME="tokamaker_check_jfnk")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if the solve is supported)
LOGICAL :: ready
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
ready=tokamaker_jfnk_ready(tMaker_obj,error_str)
END SUBROUTINE tokamaker_check_jfnk
!---------------------------------------------------------------------------------
!> Solve the static G-S equation with the Jacobian-free Newton-Krylov solver of the time-dependent solver
!!
!! Takes a single time-dependent step without time-dependent components, so the result is the static
!! equilibrium for the present profiles and targets, with the boundary flux held fixed in fixed-boundary mode.
!! As in the static solve (@ref oft_gs::gs_solve "gs_solve"), conducting regions carry no current and Vcoils are
!! treated as coils with set currents: their resistivities and resistances are disabled for the duration of the solve.
!!
!! All targets of the static solve are supported (see @ref oft_gs_td::static_setup_mfop "static_setup_mfop"):
!! global targets (Ip, Ip ratio, axis pressure, stored energy, diamagnetic flux, R0 and Z0), hard or soft, and
!! isoflux, flux, saddle and Mirnov targets with coil regularization and bounds, where the coil currents are set
!! by the least-squares target fit at each residual evaluation. Without isoflux, flux or saddle targets the
!! coil currents are held fixed, apart from the VSC current of a Z0 target.
!!
!! If the solve fails the permeability of iron regions is restored. The equilibrium object may be changed.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_solve_jfnk(tMaker_ptr,lin_tol,nl_tol,pre_plasma,nl_its,lin_its,error_str) BIND(C,NAME="tokamaker_solve_jfnk")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
REAL(c_double), VALUE, INTENT(in) :: lin_tol !< Linear solver tolerance
REAL(c_double), VALUE, INTENT(in) :: nl_tol !< Nonlinear solver tolerance
LOGICAL(c_bool), VALUE, INTENT(in) :: pre_plasma !< Include plasma contributions in preconditioner?
INTEGER(c_int), INTENT(out) :: nl_its !< Number of nonlinear iterations performed
INTEGER(c_int), INTENT(out) :: lin_its !< Number of linear iterations performed
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: i,nretry,niron_refresh,eval_status
REAL(r8) :: time,dt,ip_err,vcont_init
LOGICAL :: soft,dflux_met,iron,failed
REAL(r8), ALLOCATABLE, DIMENSION(:) :: coil_currents,coil_voltages,eta_save,rcoil_save,mu_save
TYPE(oft_tmaker_td) :: gs_static
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
nl_its=0
lin_its=0
IF(.NOT.tokamaker_jfnk_ready(tMaker_obj,error_str))RETURN
soft=ALL(tMaker_obj%device%target_weights(1:2)>0.d0)
!---Static solve: no current in conducting regions and Vcoils act as coils with set currents
ALLOCATE(eta_save(tMaker_obj%device%ncond_regs),rcoil_save(tMaker_obj%device%ncoils+1))
DO i=1,tMaker_obj%device%ncond_regs
  eta_save(i)=tMaker_obj%device%cond_regions(i)%eta
  tMaker_obj%device%cond_regions(i)%eta=-1.d0
END DO
rcoil_save=tMaker_obj%device%Rcoils
tMaker_obj%device%Rcoils=-1.d0
!---Iron regions: the permeability follows the flux during the solve (see static_iron_refresh)
IF(ASSOCIATED(tMaker_obj%device%mu_cell))THEN
  ALLOCATE(mu_save(SIZE(tMaker_obj%device%mu_cell)))
  mu_save=tMaker_obj%device%mu_cell
END IF
CALL gs_static%setup(tMaker_obj%gs_equil,1.d0,lin_tol,nl_tol,LOGICAL(pre_plasma),static_targets=.TRUE.)
!---Backtracking line search (full Newton steps from a poor initial guess can lose the plasma)
gs_static%nksolver%backtrack=.TRUE.
!---Initial coil currents (setup moves the VSC current to the coils); held fixed without shape targets
vcont_init=tMaker_obj%gs_equil%vcontrol_val
ALLOCATE(coil_currents(tMaker_obj%device%ncoils),coil_voltages(tMaker_obj%device%ncoils))
coil_currents=tMaker_obj%gs_equil%coil_currs
coil_voltages=0.d0
time=0.d0
dt=1.d0
CALL gs_static%step(coil_currents,coil_voltages,time,dt,nl_its,lin_its,nretry)
!---The residual drops the Ip target without plasma, so a solution that has lost the plasma can converge
ip_err=0.d0
IF((tMaker_obj%gs_equil%Ip_target>0.d0).AND.(.NOT.soft))ip_err=ABS(gs_static%mfop%ip*mu0/tMaker_obj%gs_equil%Ip_target-1.d0)
!---Status of the targets at the final state, which is the last one evaluated
eval_status=gs_static%mfop%eval_status
dflux_met=gs_static%mfop%dflux_met
failed=(nretry<0).OR.(ip_err>1.d-4).OR.(.NOT.dflux_met)
!---Separate the VSC current from the coil currents again (as in gs_solve)
IF(tMaker_obj%device%ncoils>0)THEN
  IF(nretry<0)THEN
    tMaker_obj%gs_equil%vcontrol_val=vcont_init
  ELSE IF(gs_static%mfop%fit_coils)THEN
    tMaker_obj%gs_equil%vcontrol_val=gs_static%mfop%vcont_set
  ELSE
    tMaker_obj%gs_equil%vcontrol_val=vcont_init+gs_static%mfop%vcont_set
  END IF
  tMaker_obj%gs_equil%coil_currs=tMaker_obj%gs_equil%coil_currs &
    - tMaker_obj%device%coil_vcont*tMaker_obj%gs_equil%vcontrol_val
END IF
iron=gs_static%mfop%iron
niron_refresh=gs_static%mfop%niron_refresh
CALL gs_static%delete()
DEALLOCATE(coil_currents,coil_voltages)
DO i=1,tMaker_obj%device%ncond_regs
  tMaker_obj%device%cond_regions(i)%eta=eta_save(i)
END DO
tMaker_obj%device%Rcoils=rcoil_save
DEALLOCATE(eta_save,rcoil_save)
!---Iron regions: G-S operator, coil fluxes and inductances for the permeability set by the final flux
!   (or the initial permeability if the solve failed)
IF(iron)THEN
  IF(oft_env%pm)WRITE(*,'(2X,A,I6)')'Iron permeability updates =',niron_refresh
  IF(failed)THEN
    tMaker_obj%device%mu_cell=mu_save
    CALL gs_iron_rebuild(tMaker_obj%device)
  ELSE
    CALL gs_update_mu(tMaker_obj%gs_equil,damping=0.d0)
  END IF
END IF
IF(ALLOCATED(mu_save))DEALLOCATE(mu_save)
CALL gs_update_bounds(tMaker_obj%gs_equil)
IF(nretry<0)THEN
  SELECT CASE(eval_status)
  CASE(static_eval_singular)
    CALL copy_string('JFNK solve did not converge: singular equations for the targets (plasma lost?)',error_str)
  CASE(static_eval_fit)
    CALL copy_string('JFNK solve did not converge: coil current fit failed',error_str)
  CASE(static_eval_nonfinite)
    CALL copy_string('JFNK solve did not converge: non-finite scale factor or coil current',error_str)
  CASE DEFAULT
    IF(dflux_met)THEN
      CALL copy_string('JFNK solve did not converge',error_str)
    ELSE
      CALL copy_string('JFNK solve did not converge, and the Dflux target was not reached for the last flux',error_str)
    END IF
  END SELECT
  RETURN
END IF
IF(.NOT.dflux_met)THEN
  CALL copy_string('JFNK solve converged without reaching the Dflux target (it may require F^2 < 0 in the plasma or '// &
    'depend on a zero F*F'' profile)',error_str)
  RETURN
END IF
IF(ip_err>1.d-4)THEN
  CALL copy_string('JFNK solve converged without reaching the Ip target (plasma lost?)',error_str)
  RETURN
END IF
END SUBROUTINE tokamaker_solve_jfnk
!---------------------------------------------------------------------------------
!> Build tessellated plotting mesh and return pointers to mesh information
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_mesh(tMaker_ptr,np,r_loc,nc,lc_loc,reg_loc,error_str) BIND(C,NAME="tokamaker_get_mesh")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), INTENT(out) :: lc_loc !< Cell list pointer
TYPE(c_ptr), INTENT(out) :: r_loc !< Vertex list pointer
TYPE(c_ptr), INTENT(out) :: reg_loc !< Region ID pointer
INTEGER(c_int), INTENT(out) :: np !< Number of vertices
INTEGER(c_int), INTENT(out) :: nc !< Number of cells
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i,j,k,id
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
CALL tMaker_obj%device%mesh%tessellate(tMaker_obj%r_plot, tMaker_obj%lc_plot, tMaker_obj%device%mesh%tess_order)
np=SIZE(tMaker_obj%r_plot,DIM=2,KIND=c_int)
nc=SIZE(tMaker_obj%lc_plot,DIM=2,KIND=c_int)
r_loc=c_loc(tMaker_obj%r_plot)
lc_loc=c_loc(tMaker_obj%lc_plot)
!
ALLOCATE(tMaker_obj%reg_plot(nc))
k=nc/tMaker_obj%device%mesh%nc
IF(ASSOCIATED(tMaker_obj%device%mesh%reg))THEN
  !$omp parallel do private(j,id)
  DO i=1,tMaker_obj%device%mesh%nc
    id=tMaker_obj%device%mesh%reg(i)
    DO j=1,k
      tMaker_obj%reg_plot((i-1)*k+j)=id
    END DO
  END DO
ELSE
  tMaker_obj%reg_plot=0
END IF
reg_loc=c_loc(tMaker_obj%reg_plot)
END SUBROUTINE tokamaker_get_mesh
!---------------------------------------------------------------------------------
!> Get limiter geometry information
!!
!! Called twice: first with `np<=0` to get the sizes only, without using `r_loc` and `loop_ptr`, and
!! then with arrays of those sizes allocated by the caller.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_limiter(tMaker_ptr,np,r_loc,nloops,loop_ptr,error_str) BIND(C,NAME="tokamaker_get_limiter")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
INTEGER(c_int), INTENT(inout) :: np !< Number of points `r_loc` can hold (<=0 to get sizes only), number of limiter vertices on return
REAL(c_double), INTENT(inout) :: r_loc(2,np) !< Limiter vertex list [2,np]
INTEGER(c_int), INTENT(inout) :: nloops !< Number of loops `loop_ptr` can hold, number of limiter loops on return
INTEGER(c_int), INTENT(inout) :: loop_ptr(nloops+1) !< Start of each loop in `r_loc` [nloops+1]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: i,np_max,nloops_max
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.ASSOCIATED(tMaker_obj%device%lim_ptr))THEN
  CALL copy_string('Limiter geometry is only available after model setup ("setup_model")',error_str)
  RETURN
END IF
np_max=np
nloops_max=nloops
np=tMaker_obj%device%nlim_con
nloops=tMaker_obj%device%lim_nloops
IF(np_max<=0)RETURN ! Size query only
IF((np_max<np).OR.(nloops_max<nloops))THEN
  CALL copy_string('Arrays are too small for the limiter geometry',error_str)
  RETURN
END IF
DO i=1,np
  r_loc(:,i)=tMaker_obj%device%mesh%r(1:2,tMaker_obj%device%lim_con(i))
END DO
loop_ptr(1:nloops+1)=tMaker_obj%device%lim_ptr
END SUBROUTINE tokamaker_get_limiter
!---------------------------------------------------------------------------------
!> Set non-node limiter points, replacing any existing points (eg. from `limiter_file`)
!!
!! Requires a completed model setup (see @ref tokamaker_setup). All points must lie
!! within the plasma region (region 1); if any point does not, an error is returned
!! and the existing points are left unchanged. Passing `npts=0` removes all
!! non-node limiter points.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_limiter_pts(tMaker_ptr,npts,pts,error_str) BIND(C,NAME="tokamaker_set_limiter_pts")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
INTEGER(c_int), VALUE, INTENT(in) :: npts !< Number of limiter points (0 to remove all points)
REAL(c_double), INTENT(in) :: pts(2,MAX(npts,1)) !< Limiter point locations (R,Z) [2,npts]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: i
CHARACTER(LEN=OFT_ERROR_SLEN) :: err_tmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.ASSOCIATED(tMaker_obj%device%fe_rep))THEN
  CALL copy_string('Limiter points can only be set after model setup ("setup_model")',error_str)
  RETURN
END IF
IF(npts<0)THEN
  CALL copy_string('Number of limiter points must be >= 0',error_str)
  RETURN
END IF
!---Check all points before modifying existing limiter points
DO i=1,npts
  SELECT CASE(tMaker_obj%device%check_limiter_pt(pts(:,i)))
  CASE(1)
    WRITE(err_tmp,'(A,ES11.3,A,ES11.3,A)')'Limiter point (R,Z) = (',pts(1,i),',',pts(2,i),') is outside the mesh'
  CASE(2)
    WRITE(err_tmp,'(A,ES11.3,A,ES11.3,A)')'Limiter point (R,Z) = (',pts(1,i),',',pts(2,i),') is not in the plasma region'
  CASE DEFAULT
    CYCLE
  END SELECT
  CALL copy_string(TRIM(err_tmp),error_str)
  RETURN
END DO
IF(ASSOCIATED(tMaker_obj%device%limiter_pts))DEALLOCATE(tMaker_obj%device%limiter_pts)
tMaker_obj%device%nlimiter_pts=npts
IF(npts>0)THEN
  ALLOCATE(tMaker_obj%device%limiter_pts(2,npts))
  tMaker_obj%device%limiter_pts=pts(:,1:npts)
END IF
END SUBROUTINE tokamaker_set_limiter_pts
!---------------------------------------------------------------------------------
!> Get \f$ \psi \f$ values for equilibrium
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_psi(tMaker_equil_ptr,psi_vals,psi_lim,psi_max,error_str) BIND(C,NAME="tokamaker_get_psi")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: psi_vals !< \f$ \psi \f$ values at node points
REAL(c_double), INTENT(out) :: psi_lim !< Psi value at plasma boundary
REAL(c_double), INTENT(out) :: psi_max !< Psi value at magnetic axis
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL c_f_pointer(psi_vals, vals_tmp, [tMaker_equil_obj%psi%n])
CALL tMaker_equil_obj%psi%get_local(vals_tmp)
psi_lim = tMaker_equil_obj%plasma_bounds(1)
psi_max = tMaker_equil_obj%plasma_bounds(2)
END SUBROUTINE tokamaker_get_psi
!---------------------------------------------------------------------------------
!> Compute B-field over full mesh from \f$ \psi \f$ using \f$ \nabla \psi \f$ operator
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_field(tMaker_equil_ptr,vals,prof_type,error_str) BIND(C,NAME="tokamaker_get_field")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: vals !< Needs docs
INTEGER(c_int), VALUE, INTENT(in) :: prof_type !< Type of profile to compute
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
REAL(8), POINTER, DIMENSION(:,:) :: bmat_tmp
CLASS(oft_vector), POINTER :: tmp1,tmp2,tmp3
CLASS(oft_solver), POINTER :: solver
TYPE(gs_prof_interp) :: field
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
!
CALL create_cg_solver(solver)
solver%A=>tMaker_equil_obj%device%mop
solver%its=-2
CALL create_diag_pre(solver%pre)
!
IF(prof_type==1)THEN ! Compute B-field at all node points
  CALL tMaker_equil_obj%psi%new(tmp1)
  CALL tMaker_equil_obj%psi%new(tmp2)
  CALL tMaker_equil_obj%psi%new(tmp3)
  CALL gs_project_b(tMaker_equil_obj,tmp1,tmp2,tmp3,solver_in=solver)
  CALL c_f_pointer(vals, bmat_tmp, [tMaker_equil_obj%psi%n,3])
  vals_tmp=>bmat_tmp(:,1)
  CALL tmp1%get_local(vals_tmp)
  CALL tmp1%delete()
  vals_tmp=>bmat_tmp(:,2)
  CALL tmp2%get_local(vals_tmp)
  CALL tmp2%delete()
  vals_tmp=>bmat_tmp(:,3)
  CALL tmp3%get_local(vals_tmp)
  CALL tmp3%delete()
  DEALLOCATE(tmp1,tmp2,tmp3)
ELSE IF((prof_type>=2).AND.(prof_type<=4))THEN ! Compute F or P at all node points
  CALL tMaker_equil_obj%psi%new(tmp1)
  CALL tMaker_equil_obj%psi%new(tmp2)
  CALL field%setup(tMaker_equil_obj)
  IF(prof_type==4)THEN
    field%mode=5 ! Parallel pressure
  ELSE
    field%mode=prof_type ! F or Isotropic/perpendicular pressure
  END IF
  CALL oft_blag_project(tMaker_equil_obj%device%fe_rep,field,tmp2)
  CALL tmp1%set(0.d0)
  CALL solver%apply(tmp1,tmp2)
  CALL c_f_pointer(vals, bmat_tmp, [tMaker_equil_obj%psi%n,1])
  vals_tmp=>bmat_tmp(:,1)
  CALL tmp1%get_local(vals_tmp)
  CALL field%delete()
  CALL tmp1%delete()
  CALL tmp2%delete()
  DEALLOCATE(tmp1,tmp2)
ELSE
  CALL copy_string('Invalid profile type for tokamaker_get_field',error_str)
END IF
CALL solver%delete(.TRUE.)
DEALLOCATE(solver)
END SUBROUTINE tokamaker_get_field
!---------------------------------------------------------------------------------
!> Compute current density from \f$ \psi \f$ using \f$ \Delta^* \psi \f$ operator
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_dels_curr(tMaker_equil_ptr,psi_vals,error_str) BIND(C,NAME="tokamaker_get_dels_curr")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: psi_vals !< \f$ \psi \f$ at node points
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
CLASS(oft_vector), POINTER :: u,v
CLASS(oft_solver), POINTER :: minv
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(.NOT.ASSOCIATED(tMaker_equil_obj%device%dels_full))CALL build_dels(tMaker_equil_obj%device%dels_full,tMaker_equil_obj%device,"none")
!
CALL tMaker_equil_obj%psi%new(u)
CALL tMaker_equil_obj%psi%new(v)
CALL c_f_pointer(psi_vals, vals_tmp, [tMaker_equil_obj%psi%n])
CALL u%restore_local(vals_tmp)
!
NULLIFY(minv)
CALL create_cg_solver(minv)
minv%A=>tMaker_equil_obj%device%mop
minv%its=-2
CALL create_diag_pre(minv%pre) ! Setup Preconditioner
CALL tMaker_equil_obj%device%dels_full%apply(u,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL u%get_local(vals_tmp)
vals_tmp=vals_tmp/mu0
!
CALL u%delete()
CALL v%delete()
CALL minv%pre%delete()
CALL minv%delete()
DEALLOCATE(u,v,minv)
END SUBROUTINE tokamaker_get_dels_curr
!---------------------------------------------------------------------------------
!> Compute plasma toroidal current density using G-S RHS source
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_jtor(tMaker_equil_ptr,jtor,error_str) BIND(C,NAME="tokamaker_get_jtor")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: jtor !< \f$ J_{\phi} \f$ at node points
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
CLASS(oft_vector), POINTER :: u,v
CLASS(oft_solver), POINTER :: minv
TYPE(gs_j_interp) :: j_interp
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(.NOT.ASSOCIATED(tMaker_equil_obj%device%dels_full))CALL build_dels(tMaker_equil_obj%device%dels_full,tMaker_equil_obj%device,"none")
!
CALL tMaker_equil_obj%psi%new(u)
CALL tMaker_equil_obj%psi%new(v)
!
NULLIFY(minv)
CALL create_cg_solver(minv)
minv%A=>tMaker_equil_obj%device%mop
minv%its=-2
CALL create_diag_pre(minv%pre) ! Setup Preconditioner
CALL j_interp%setup(tMaker_equil_obj)
CALL oft_blag_project(tMaker_equil_obj%device%fe_rep,j_interp,v)
CALL u%set(0.d0)
CALL minv%apply(u,v)
CALL c_f_pointer(jtor, vals_tmp, [tMaker_equil_obj%psi%n])
CALL u%get_local(vals_tmp)
vals_tmp=vals_tmp/mu0
!
CALL j_interp%delete()
CALL u%delete()
CALL v%delete()
CALL minv%pre%delete()
CALL minv%delete()
DEALLOCATE(u,v,minv)
END SUBROUTINE tokamaker_get_jtor
!---------------------------------------------------------------------------------
!> Compute local magnetic shear for current equilibrium
!!
!! \f$ S = -s \cdot \nabla \times s \f$
!! \f$ s = \frac{\nabla \psi}{|\nabla \psi|} \times \frac{B}{|\nabla \psi|} \f$
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_local_shear(tMaker_equil_ptr,shear,error_str) BIND(C,NAME="tokamaker_get_local_shear")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: shear !< Local shear \f$ S \f$
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
REAL(8), POINTER, DIMENSION(:,:) :: vec1_vals,vec2_vals
LOGICAL :: pm_save
CLASS(oft_vector), POINTER :: u,v,br,bt,bz
TYPE(oft_vector_ptr) :: vec1(3),vec2(3)
CLASS(oft_solver), POINTER :: minv
type(gs_b_interp) :: Bfield
TYPE(oft_lag_bginterp) :: psi_grad
TYPE(oft_lag_bvcinterp) :: cyl_curl
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
!
CALL tMaker_equil_obj%psi%new(u)
CALL tMaker_equil_obj%psi%new(v)
DO i=1,3
  CALL tMaker_equil_obj%psi%new(vec1(i)%f)
  CALL tMaker_equil_obj%psi%new(vec2(i)%f)
END DO
ALLOCATE(vec1_vals(u%n,3),vec2_vals(u%n,3))
!
NULLIFY(minv)
CALL create_cg_solver(minv)
minv%A=>tMaker_equil_obj%device%mop
minv%its=-2
CALL create_diag_pre(minv%pre) ! Setup Preconditioner
pm_save=oft_env%pm; oft_env%pm=.FALSE.
!---Get magnetic field
CALL Bfield%setup(tMaker_equil_obj)
CALL oft_blag_vproject(tMaker_equil_obj%device%fe_rep,Bfield,vec1(1)%f,vec1(2)%f,vec1(3)%f)
CALL Bfield%delete
DO i=1,3
  CALL v%add(0.d0,1.d0,vec1(i)%f)
  CALL vec1(i)%f%set(0.d0)
  CALL minv%apply(vec1(i)%f,v)
  vals_tmp=>vec1_vals(:,i)
  CALL vec1(i)%f%get_local(vals_tmp)
END DO
!---Get poloidal flux gradient
psi_grad%u=>tMaker_equil_obj%psi
CALL psi_grad%setup(tMaker_equil_obj%device%fe_rep)
CALL oft_blag_vproject(tMaker_equil_obj%device%fe_rep,psi_grad,vec2(1)%f,vec2(2)%f,vec2(3)%f)
CALL psi_grad%delete
DO i=1,3
  CALL v%add(0.d0,1.d0,vec2(i)%f)
  CALL vec2(i)%f%set(0.d0)
  CALL minv%apply(vec2(i)%f,v)
  vals_tmp=>vec2_vals(:,i)
  CALL vec2(i)%f%get_local(vals_tmp)
END DO
!---Shuffle 2D gradient to 3D cylindrical
vec2_vals(:,3)=vec2_vals(:,2)
vec2_vals(:,2)=0.d0
DO i=1,u%n
  vec1_vals(i,:)=vec1_vals(i,:)/magnitude(vec2_vals(i,:))     ! B / |grad(psi)|
  vec2_vals(i,:)=vec2_vals(i,:)/magnitude(vec2_vals(i,:))     ! grad(psi) / |grad(psi)|
  vec1_vals(i,:)=cross_product(vec2_vals(i,:),vec1_vals(i,:)) ! s = grad(psi) X B / |grad(psi)|^2
END DO
DO i=1,3
  vals_tmp=>vec1_vals(:,i)
  CALL vec1(i)%f%restore_local(vals_tmp)
END DO
!---Get curl of "s"
cyl_curl%ux=>vec1(1)%f
cyl_curl%uy=>vec1(2)%f
cyl_curl%uz=>vec1(3)%f
cyl_curl%cylindrical=.TRUE.
CALL cyl_curl%setup(tMaker_equil_obj%device%fe_rep)
CALL oft_blag_vproject(tMaker_equil_obj%device%fe_rep,cyl_curl,vec2(1)%f,vec2(2)%f,vec2(3)%f)
CALL cyl_curl%delete
DO i=1,3
  CALL v%add(0.d0,1.d0,vec2(i)%f)
  CALL vec2(i)%f%set(0.d0)
  CALL minv%apply(vec2(i)%f,v)
  vals_tmp=>vec2_vals(:,i)
  CALL vec2(i)%f%get_local(vals_tmp)
END DO
!---Compute local curvature
CALL c_f_pointer(shear, vals_tmp, [tMaker_equil_obj%psi%n])
DO i=1,u%n
  vals_tmp(i)=-DOT_PRODUCT(vec1_vals(i,:),vec2_vals(i,:)) ! -dot(s,curl(s))
END DO
!
oft_env%pm=pm_save
CALL u%delete()
CALL v%delete()
DO i=1,3
  CALL vec1(i)%f%delete
  CALL vec2(i)%f%delete
  DEALLOCATE(vec1(i)%f,vec2(i)%f)
END DO
DEALLOCATE(vec1_vals,vec2_vals)
CALL minv%pre%delete()
CALL minv%delete()
DEALLOCATE(u,v,minv)
END SUBROUTINE tokamaker_get_local_shear
!---------------------------------------------------------------------------------
!> Compute area integral of a scalar field over a specified region
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_area_int(tMaker_ptr,vec_vals,reg_ind,result,error_str) BIND(C,NAME="tokamaker_area_int")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< Pointer to TokaMaker object
TYPE(c_ptr), VALUE, INTENT(in) :: vec_vals !< Value of integrand at node points
INTEGER(c_int), VALUE, INTENT(in) :: reg_ind !< Index of region to integrate over (`reg_ind < 0` -> full domain)
REAL(c_double), INTENT(out) :: result !< \f$ \int f dA \f$
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i,m
real(8) :: goptmp(3,3),v,pt(3),valtmp(1)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
CLASS(oft_vector), POINTER :: u
TYPE(oft_lag_brinterp) :: field
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
NULLIFY(field%u)
CALL tMaker_obj%device%fe_rep%vec_create(field%u)
CALL c_f_pointer(vec_vals, vals_tmp, [field%u%n])
CALL field%u%restore_local(vals_tmp)
CALL field%setup(tMaker_obj%device%fe_rep)
IF(reg_ind>0)THEN
  result = bscal_surf_int(tMaker_obj%device%mesh,field,tMaker_obj%device%fe_rep%quad%order,reg_ind)
ELSE
  result = bscal_surf_int(tMaker_obj%device%mesh,field,tMaker_obj%device%fe_rep%quad%order)
END IF
CALL field%u%delete
DEALLOCATE(field%u)
CALL field%delete
END SUBROUTINE tokamaker_area_int
!---------------------------------------------------------------------------------
!> Compute the area integral of a flux function over the plasma region
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_flux_int(tMaker_equil_ptr,psi_vals,field_vals,nvals,result,error_str) BIND(C,NAME="tokamaker_flux_int")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: psi_vals !< \f$ \psi \f$ values for flux function definition
TYPE(c_ptr), VALUE, INTENT(in) :: field_vals !< Value of the flux function at matching `psi_vals`
INTEGER(c_int), VALUE, INTENT(in) :: nvals !< Number of values in `psi_vals` and `field_vals`
REAL(c_double), INTENT(out) :: result !< Integral result
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: psi_tmp,field_tmp
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
DEBUG_STACK_PUSH
CALL c_f_pointer(psi_vals, psi_tmp, [nvals])
CALL c_f_pointer(field_vals, field_tmp, [nvals])
CALL gs_flux_int(tMaker_equil_obj,psi_tmp,field_tmp,nvals,result)
DEBUG_STACK_POP
END SUBROUTINE tokamaker_flux_int
!---------------------------------------------------------------------------------
!> Get coil currents
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_coil_currents(tMaker_equil_ptr,currents,reg_currents,error_str) BIND(C,NAME="tokamaker_get_coil_currents")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: currents !< Coil currents by coil index
TYPE(c_ptr), VALUE, INTENT(in) :: reg_currents !< Currents in each region due to coils
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i,j
REAL(8) :: curr
REAL(8), POINTER, DIMENSION(:) :: vals_tmp,coil_regs
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL c_f_pointer(reg_currents, coil_regs, [tMaker_equil_obj%device%mesh%nreg])
CALL c_f_pointer(currents, vals_tmp, [tMaker_equil_obj%device%ncoils])
vals_tmp=(tMaker_equil_obj%coil_currs + tMaker_equil_obj%device%coil_vcont*tMaker_equil_obj%vcontrol_val)/mu0
coil_regs = 0.d0
DO j=1,tMaker_equil_obj%device%ncoil_regs
  DO i=1,tMaker_equil_obj%device%ncoils
    coil_regs(tMaker_equil_obj%device%coil_regions(j)%id) = coil_regs(tMaker_equil_obj%device%coil_regions(j)%id) &
      + vals_tmp(i)*tMaker_equil_obj%device%coil_nturns(tMaker_equil_obj%device%coil_regions(j)%id,i)
  END DO
  coil_regs(tMaker_equil_obj%device%coil_regions(j)%id) = coil_regs(tMaker_equil_obj%device%coil_regions(j)%id)*tMaker_equil_obj%device%coil_regions(j)%area
END DO
END SUBROUTINE tokamaker_get_coil_currents
!---------------------------------------------------------------------------------
!> Get mutual inductance matrix for coils and plasma
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_plasma_Lmat(tMaker_equil_ptr,Lmat,error_str) BIND(C,NAME="tokamaker_get_plasma_Lmat")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), VALUE, INTENT(in) :: Lmat !< Inductance matrix
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
INTEGER(4) :: i
REAL(8) :: tmp1,tmp2,tmp3,tmp4,itor
CLASS(oft_vector), POINTER :: rhs,vec1,vec2
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
!---Compute plasma row/column
CALL c_f_pointer(Lmat, vals_tmp, [tMaker_equil_obj%device%ncoils+1])
IF(tMaker_equil_obj%has_plasma)THEN
  DO i=1,tMaker_equil_obj%device%ncoils
    CALL gs_plasma_mutual(tMaker_equil_obj,tMaker_equil_obj%device%psi_coil(i)%f,vals_tmp(i),itor)
  END DO
  !
  CALL tMaker_equil_obj%psi%new(rhs)
  CALL tMaker_equil_obj%psi%new(vec1)
  CALL tMaker_equil_obj%psi%new(vec2)
  CALL gs_source(tMaker_equil_obj,tMaker_equil_obj%psi,rhs,vec1,vec2,tmp1,tmp2,tmp3,tmp4)
  CALL vec1%set(0.d0)
  CALL tMaker_equil_obj%device%lu_solver%apply(vec1,rhs)
  CALL gs_plasma_mutual(tMaker_equil_obj,vec1,vals_tmp(tMaker_equil_obj%device%ncoils+1),itor)
  vals_tmp(tMaker_equil_obj%device%ncoils+1)=vals_tmp(tMaker_equil_obj%device%ncoils+1)/itor
  CALL rhs%delete()
  CALL vec1%delete()
  CALL vec2%delete()
  DEALLOCATE(rhs,vec1,vec2)
ELSE
  CALL copy_string('No plasma present',error_str)
END IF
END SUBROUTINE tokamaker_get_plasma_Lmat
!---------------------------------------------------------------------------------
!> Get references to internal variables for direct access from Python
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_refs(tMaker_equil_ptr,o_point,lim_point,x_points,diverted,plasma_bounds,ffp_scale,p_scale,has_plasma,error_str) BIND(C,NAME="tokamaker_get_refs")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
TYPE(c_ptr), INTENT(out) :: o_point !< Pointer to magnetic axis array
TYPE(c_ptr), INTENT(out) :: lim_point !< Pointer to limiting point array
TYPE(c_ptr), INTENT(out) :: x_points !< Pointer to X-point array
TYPE(c_ptr), INTENT(out) :: diverted !< Pointer to diverted flag
TYPE(c_ptr), INTENT(out) :: plasma_bounds !< Pointer to plasma axis/LCFS values
TYPE(c_ptr), INTENT(out) :: ffp_scale !< Pointer to F*F' scale factor
TYPE(c_ptr), INTENT(out) :: p_scale !< Pointer to P' scale factor
TYPE(c_ptr), INTENT(out) :: has_plasma !< Pointer to plasma/vacuum flag
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
o_point=c_loc(tMaker_equil_obj%o_point)
lim_point=c_loc(tMaker_equil_obj%lim_point)
x_points=c_loc(tMaker_equil_obj%x_points)
diverted=c_loc(tMaker_equil_obj%diverted)
plasma_bounds=c_loc(tMaker_equil_obj%plasma_bounds)
ffp_scale=c_loc(tMaker_equil_obj%ffp_scale)
p_scale=c_loc(tMaker_equil_obj%p_scale)
has_plasma=c_loc(tMaker_equil_obj%has_plasma)
END SUBROUTINE tokamaker_get_refs
!---------------------------------------------------------------------------------
!> Trace a flux surface at specified \f$ \psi \f$ value and return points defining the surface
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_trace_surf(tMaker_equil_ptr,psi_surf,maxpoints,points,npoints,error_str) BIND(C,NAME="tokamaker_trace_surf")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
REAL(c_double), VALUE, INTENT(in) :: psi_surf !< Location in normalized flux coordinates to trace surface (eg. 0 for LCFS)
INTEGER(c_int), VALUE, INTENT(in) :: maxpoints !< Maximum number of points that fit in `points`
REAL(c_double), INTENT(inout) :: points(2,maxpoints) !< Points defining surface, only the first `npoints` are set [2,maxpoints]
INTEGER(c_int), INTENT(out) :: npoints !< Number of points in contour (<=0 if the trace failed)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(r8), POINTER, DIMENSION(:,:) :: pts_tmp
TYPE(gs_equil), POINTER :: tMaker_equil_obj
npoints=0
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL gs_trace_surf(tMaker_equil_obj,psi_surf,pts_tmp,npoints)
IF(npoints<=0)RETURN ! Trace failed, "pts_tmp" is not allocated
IF(npoints<=maxpoints)THEN
  points(:,1:npoints)=pts_tmp(:,1:npoints)
ELSE
  npoints=0
  CALL copy_string('Traced surface has more than "maxpoints" points',error_str)
END IF
DEALLOCATE(pts_tmp)
END SUBROUTINE tokamaker_trace_surf
!---------------------------------------------------------------------------------
!> Trace a field line in physical coordinates from a point, or a flux surface on the outboard
!! midplane, until it leaves the plasma region
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_trace_fl(tMaker_equil_ptr,psi_start,pt,direction,maxsteps,points,npoints,status,error_str) BIND(C,NAME="tokamaker_trace_fl")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
REAL(c_double), INTENT(inout) :: psi_start !< Normalized flux of the starting point (eg. 0 for LCFS, <0 outside the LCFS; `1.E99` on output if the plasma bounds are not available)
REAL(c_double), INTENT(inout) :: pt(2) !< Starting point (`pt(1)<0` to start from `psi_start` on the outboard midplane) [2]
INTEGER(c_int), VALUE, INTENT(in) :: direction !< Direction of tracing (`1`: along B, `-1`: against B)
INTEGER(c_int), VALUE, INTENT(in) :: maxsteps !< Maximum number of steps
REAL(c_double), INTENT(inout) :: points(4,maxsteps+2) !< Pseudo-time, R, Z and length along the field line at each point [4,maxsteps+2]
INTEGER(c_int), INTENT(out) :: npoints !< Number of points in trace
INTEGER(c_int), INTENT(out) :: status !< Status of trace (see @ref oft_gs::gs_trace_fl "gs_trace_fl")
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
npoints=0
status=0
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(ABS(direction)/=1)THEN
  CALL copy_string('Invalid "direction", must be 1 or -1',error_str)
  RETURN
END IF
IF(maxsteps<=0)THEN
  CALL copy_string('Invalid "maxsteps", must be positive',error_str)
  RETURN
END IF
CALL gs_trace_fl(tMaker_equil_obj,psi_start,pt,direction,maxsteps,points,npoints,status)
SELECT CASE(status)
  CASE(-8)
    CALL copy_string('"psi" can only be used when the plasma bounds (LCFS) are available (specify "pt" instead)',error_str)
  CASE(-9)
    CALL copy_string('Open field-line tracing requires the Runge-Kutta tracer ("trace_type=3")',error_str)
END SELECT
END SUBROUTINE tokamaker_trace_fl
!---------------------------------------------------------------------------------
!> Compute q profile and related quantities
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_q(tMaker_equil_ptr,npsi,psi_q,qvals,ravgs,dl,rbounds,zbounds,error_str) BIND(C,NAME="tokamaker_get_q")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: npsi !< Number of evaluation points
REAL(c_double), INTENT(in) :: psi_q(npsi) !< \f$ \psi \f$ values to compute q and other fields
REAL(c_double), INTENT(out) :: qvals(npsi) !< q values
REAL(c_double), INTENT(out) :: ravgs(npsi,4) !< <R>, <1/R>, <1/R^2>, and dV/dPsi
REAL(c_double), INTENT(inout) :: dl !< Length of LCFS flux surface (psi_q(1))
REAL(c_double), INTENT(out) :: rbounds(2,2) !< Radial bounds of LCFS
REAL(c_double), INTENT(out) :: zbounds(2,2) !< Vertical bounds of LCFS
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(dl>0.d0)THEN
  CALL gs_get_qprof(tMaker_equil_obj,npsi,psi_q,qvals,dl,rbounds,zbounds,ravgs=ravgs)
ELSE
  CALL gs_get_qprof(tMaker_equil_obj,npsi,psi_q,qvals,ravgs=ravgs)
  dl = -1.d0
  rbounds = 0.d0
  zbounds = 0.d0
END IF
END SUBROUTINE tokamaker_get_q
!---------------------------------------------------------------------------------
!> Evaluate toroidal flux map \f$ 1-\hat{\psi} \leftrightarrow 1-\hat{\Phi} \f$ (internal convention: 0=LCFS, 1=axis)
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_torflux_map(tMaker_equil_ptr,npts,xin,xout,jac,inverse,error_str) BIND(C,NAME="tokamaker_torflux_map")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: npts !< Number of evaluation points
REAL(c_double), INTENT(in) :: xin(npts) !< \f$ 1-\hat{\psi} \f$ (\f$ 1-\hat{\Phi} \f$ if `inverse`)
REAL(c_double), INTENT(out) :: xout(npts) !< \f$ 1-\hat{\Phi} \f$ (\f$ 1-\hat{\psi} \f$ if `inverse`)
REAL(c_double), INTENT(out) :: jac(npts) !< \f$ d\hat{\Phi}/d\hat{\psi} \f$ at each point
LOGICAL(c_bool), VALUE, INTENT(in) :: inverse !< Map \f$ 1-\hat{\Phi} \rightarrow 1-\hat{\psi} \f$?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: i
REAL(r8) :: psihat,phihat
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(ASSOCIATED(tMaker_equil_obj%torflux))THEN
  SELECT TYPE(map=>tMaker_equil_obj%torflux)
    CLASS IS(torflux_map)
      IF(map%active.AND.(map%ns>=2))THEN
        DO i=1,npts
          IF(inverse)THEN
            psihat=map%inv(xin(i))
            CALL map%eval(psihat,phihat,jac(i))
            xout(i)=psihat
          ELSE
            CALL map%eval(xin(i),phihat,jac(i))
            xout(i)=phihat
          END IF
        END DO
        RETURN
      END IF
  END SELECT
END IF
CALL copy_string('No toroidal flux map (requires an equilibrium with toroidal-flux profiles)',error_str)
END SUBROUTINE tokamaker_torflux_map
!---------------------------------------------------------------------------------
!> Evaluate flux surface averages, per-surface shape parameters, and q
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_fsa(tMaker_equil_ptr,npsi,psi_q,qvals,ravgs,fsa_avgs,shape_geo,error_str) BIND(C,NAME="tokamaker_get_fsa")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: npsi !< Number of evaluation points
REAL(c_double), INTENT(in) :: psi_q(npsi) !< \f$ \psi \f$ values to compute averages at
REAL(c_double), INTENT(out) :: qvals(npsi) !< q values
REAL(c_double), INTENT(out) :: ravgs(npsi,4) !< <R>, <1/R>, <1/R^2>, and dV/dPsi
REAL(c_double), INTENT(out) :: fsa_avgs(npsi,4) !< <|grad(psi)|>, <|grad(psi)|^2>, <B_p^2>, <1/B^2>
REAL(c_double), INTENT(out) :: shape_geo(npsi,6) !< R_min, R_max, Z_min, Z_max, R(Z_min), R(Z_max)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL gs_get_qprof(tMaker_equil_obj,npsi,psi_q,qvals,ravgs=ravgs,fsa_avgs=fsa_avgs, &
                  shape_geo=shape_geo)
END SUBROUTINE tokamaker_get_fsa
!---------------------------------------------------------------------------------
!> Evaluate the Sauter circulating fraction f_c and flux-surface geometry
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_sauter_fc(tMaker_equil_ptr,npsi,psi_saut,fc,r_avgs,modb_avgs,eps,error_str) BIND(C,NAME="tokamaker_sauter_fc")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: npsi !< Number of evaluation points
REAL(c_double), INTENT(in) :: psi_saut(npsi) !< Normalised \f$ \psi \f$ sample points
REAL(c_double), INTENT(out) :: fc(npsi) !< Circulating particle fraction \f$ f_c \f$
REAL(c_double), INTENT(out) :: r_avgs(npsi,3) !< Flux surface averaged radial coordinates \f$<R>\f$, \f$<1/R>\f$, \f$<a>\f$
REAL(c_double), INTENT(out) :: modb_avgs(npsi,2) !< Flux surface averaged field strength \f$<|B|>\f$, \f$<|B|^2>\f$
REAL(c_double), INTENT(out) :: eps(npsi) !< Inverse aspect ratio (R_max-R_min)/(R_max+R_min)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL sauter_fc(tMaker_equil_obj,npsi,psi_saut,fc,r_avgs,modb_avgs,eps=eps)
END SUBROUTINE tokamaker_sauter_fc
!---------------------------------------------------------------------------------
!> Compute various global quantities for Grad-Shafranov equilibrium
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_globals(tMaker_equil_ptr,Itor,centroid,vol,pvol,dflux,tflux,bp_vol,error_str) BIND(C,NAME="tokamaker_get_globals")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
REAL(c_double), INTENT(out) :: Itor !< Toroidal current
REAL(c_double), INTENT(out) :: centroid(2) !< Plasma current centroid (R,Z)
REAL(c_double), INTENT(out) :: vol !< Plasma volume
REAL(c_double), INTENT(out) :: pvol !< \f$ \int P dV \f$
REAL(c_double), INTENT(out) :: dflux !< Diamagnetic flux
REAL(c_double), INTENT(out) :: tflux !< Toroidal flux contained within plasma
REAL(c_double), INTENT(out) :: bp_vol !< \f$ \int B_p^2 dV \f$
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL gs_comp_globals(tMaker_equil_obj,Itor,centroid,vol,pvol,dflux,tflux,bp_vol)
Itor=Itor/mu0
vol=vol*2.d0*pi
pvol=pvol*2.d0*pi/mu0
END SUBROUTINE tokamaker_get_globals
!---------------------------------------------------------------------------------
!> Fraction of each cell's area counted by the plasma integrals (for testing and diagnostics, see
!! @ref oft_gs_util::gs_plasma_cell_fraction "gs_plasma_cell_fraction")
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_plasma_cell_fraction(tMaker_equil_ptr,nc,frac,error_str) BIND(C,NAME="tokamaker_plasma_cell_fraction")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: nc !< Number of cells of the input mesh (size of `frac`)
REAL(c_double), INTENT(out) :: frac(nc) !< Plasma fraction of each cell of the input mesh [nc]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(nc/=tMaker_equil_obj%device%mesh%nc)THEN
  CALL copy_string('Size of "frac" does not match the number of mesh cells',error_str)
  RETURN
END IF
IF(tMaker_equil_obj%plasma_bounds(1)<=-1.d98)THEN
  CALL copy_string('No plasma present',error_str)
  RETURN
END IF
CALL gs_plasma_cell_fraction(tMaker_equil_obj,frac)
END SUBROUTINE tokamaker_plasma_cell_fraction
!---------------------------------------------------------------------------------
!> Compute loop voltage required to maintain Grad-Shafranov equilibrium
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_gs_calc_vloop(tMaker_equil_ptr,vloop,error_str) BIND(C,NAME="tokamaker_gs_calc_vloop")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
REAL(c_double), INTENT(out) :: vloop !< Loop voltage
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(.NOT.ASSOCIATED(tMaker_equil_obj%eta))THEN
  vloop=-1.d0
  RETURN
END IF
CALL gs_calc_vloop(tMaker_equil_obj,vloop)
END SUBROUTINE tokamaker_gs_calc_vloop
!---------------------------------------------------------------------------------
!> Retrieve F and P profiles and their derivatives
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_profs(tMaker_equil_ptr,npsi,psi_in,f,fp,p,pp,error_str) BIND(C,NAME="tokamaker_get_profs")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), VALUE, INTENT(in) :: npsi !< Evaluation points
REAL(c_double), INTENT(in) :: psi_in(npsi) !< \f$ \psi \f$ values to evaluate profiles
REAL(c_double), INTENT(out) :: f(npsi) !< \f$ F( \psi ) \f$
REAL(c_double), INTENT(out) :: fp(npsi) !< \f$ F'( \psi ) \f$
REAL(c_double), INTENT(out) :: p(npsi) !< \f$ P( \psi ) \f$
REAL(c_double), INTENT(out) :: pp(npsi) !< \f$ P'( \psi ) \f$
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i
REAL(8) :: x1,x2,r
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
x1=0.d0; x2=1.d0
IF(tMaker_equil_obj%plasma_bounds(1)>-1.d98)THEN
  x1=tMaker_equil_obj%plasma_bounds(1); x2=tMaker_equil_obj%plasma_bounds(2)
END IF
DO i=1,npsi
  r=psi_in(i)*(x2-x1) + x1
  IF(tMaker_equil_obj%mode==0)THEN
    fp(i)=tMaker_equil_obj%ffp_scale*tMaker_equil_obj%I%fp(r)
    f(i)=tMaker_equil_obj%psiscale*tMaker_equil_obj%ffp_scale*tMaker_equil_obj%I%f(r) + tMaker_equil_obj%I%f_offset
  ELSE
    f(i)=SIGN(1.d0,tMaker_equil_obj%I%f_offset)*SQRT(tMaker_equil_obj%psiscale*tMaker_equil_obj%ffp_scale*tMaker_equil_obj%I%f(r) + tMaker_equil_obj%I%f_offset**2)
    fp(i)=tMaker_equil_obj%ffp_scale*tMaker_equil_obj%I%fp(r)/(2.d0*f(i))
  END IF
  pp(i)=tMaker_equil_obj%psiscale*tMaker_equil_obj%p_scale*tMaker_equil_obj%P%fp(r)
  p(i)=tMaker_equil_obj%psiscale*tMaker_equil_obj%psiscale*tMaker_equil_obj%p_scale*tMaker_equil_obj%P%f(r)
END DO
END SUBROUTINE tokamaker_get_profs
!---------------------------------------------------------------------------------
!> Compute external flux needed to reproduce fixed boundary equilibrium at domain boundary
!!
!! Called twice: first with `npts<=0` to get the size only, without computing the flux or using `pts`
!! and `fluxes`, and then with arrays of that size allocated by the caller.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_vfixed(tMaker_equil_ptr,npts,pts,fluxes,error_str) BIND(C,NAME="tokamaker_get_vfixed")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker equilibrium object
INTEGER(c_int), INTENT(inout) :: npts !< Number of points the arrays can hold (<=0 to get size only), number of node points on domain boundary on return
REAL(c_double), INTENT(inout) :: pts(2,npts) !< Location of node points on domain boundary [2,npts]
REAL(c_double), INTENT(inout) :: fluxes(npts) !< Required flux at node points [npts]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: npts_max
REAL(r8), POINTER :: pts_tmp(:,:),fluxes_tmp(:)
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(tMaker_equil_obj%device%free)THEN ! `gs_fixed_vflux` aborts in this case
  CALL copy_string('Fixed boundary flux requires a fixed-boundary model ("free_boundary=False")',error_str)
  RETURN
END IF
npts_max=npts
npts=tMaker_equil_obj%device%fe_rep%mesh%nbp
IF(npts_max<=0)RETURN ! Size query only
IF(npts_max<npts)THEN
  CALL copy_string('Arrays are too small for the domain boundary',error_str)
  RETURN
END IF
NULLIFY(pts_tmp,fluxes_tmp)
CALL gs_fixed_vflux(tMaker_equil_obj,pts_tmp,fluxes_tmp)
pts(:,1:npts)=pts_tmp
fluxes(1:npts)=fluxes_tmp
DEALLOCATE(pts_tmp,fluxes_tmp)
END SUBROUTINE tokamaker_get_vfixed
!---------------------------------------------------------------------------------
!> Create an interpolation object for tokamaker fields
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_field_eval(tMaker_equil_ptr,imode,int_obj,error_str) BIND(C,NAME="tokamaker_get_field_eval")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< Pointer to TokaMaker object
INTEGER(KIND=c_int), VALUE, INTENT(in) :: imode !< Field type
TYPE(c_ptr), INTENT(out) :: int_obj !< Pointer to interpolation object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(oft_lag_bginterp), POINTER :: psi_grad_obj
TYPE(gs_prof_interp), POINTER :: prof_interp_obj
TYPE(gs_b_interp), POINTER :: b_interp_obj
TYPE(tokamaker_instance), POINTER :: tMaker_obj
CLASS(oft_vector), POINTER :: tmp1,tmp2,tmp3
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(imode==1)THEN
  ALLOCATE(b_interp_obj)
  b_interp_obj%equil=>tMaker_equil_obj
  CALL b_interp_obj%setup(tMaker_equil_obj)
  int_obj=C_LOC(b_interp_obj)
ELSEIF(imode>=2.AND.imode<=4)THEN
  ALLOCATE(prof_interp_obj)
  prof_interp_obj%equil=>tMaker_equil_obj
  prof_interp_obj%mode=imode-1
  CALL prof_interp_obj%setup(tMaker_equil_obj)
  int_obj=C_LOC(prof_interp_obj)
ELSEIF(imode==5)THEN
  ALLOCATE(psi_grad_obj)
  psi_grad_obj%u=>tMaker_equil_obj%psi
  CALL psi_grad_obj%setup(tMaker_equil_obj%device%fe_rep)
  int_obj=C_LOC(psi_grad_obj)
ELSEIF(imode>=6.AND.imode<=8)THEN
  ALLOCATE(psi_grad_obj)
  CALL tMaker_equil_obj%psi%new(tmp1)
  CALL tMaker_equil_obj%psi%new(tmp2)
  CALL tMaker_equil_obj%psi%new(tmp3)
  CALL gs_project_b(tMaker_equil_obj,tmp1,tmp2,tmp3)
  IF(imode==6)THEN
    psi_grad_obj%u=>tmp1
    NULLIFY(tmp1)
  ELSE IF(imode==7)THEN
    psi_grad_obj%u=>tmp2
    NULLIFY(tmp2)
  ELSE IF(imode==8)THEN
    psi_grad_obj%u=>tmp3
    NULLIFY(tmp3)
  END IF
  IF(ASSOCIATED(tmp1))THEN
    CALL tmp1%delete()
    DEALLOCATE(tmp1)
  END IF
  IF(ASSOCIATED(tmp2))THEN
    CALL tmp2%delete()
    DEALLOCATE(tmp2)
  END IF
  IF(ASSOCIATED(tmp3))THEN
    CALL tmp3%delete()
    DEALLOCATE(tmp3)
  END IF
  CALL psi_grad_obj%setup(tMaker_equil_obj%device%fe_rep)
  int_obj=C_LOC(psi_grad_obj)
END IF
END SUBROUTINE tokamaker_get_field_eval
!---------------------------------------------------------------------------------
!> Evaluate a TokaMaker field with an interpolation object created by
!! \ref tokamaker_f::tokamaker_get_field_eval
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_apply_field_eval(tMaker_equil_ptr,int_obj,int_type,pt_ptr,npts,fbary_tol,dim,field_ptr) BIND(C,NAME="tokamaker_apply_field_eval")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
TYPE(c_ptr), VALUE, INTENT(in) :: int_obj !< Pointer to interpolation object
INTEGER(c_int), VALUE, INTENT(in) :: int_type !< Field type (negative to destroy)
TYPE(c_ptr), VALUE, INTENT(in)  :: pt_ptr !< Location for evaluation [X,Y,Z] (3D) or [X,Y,0] (2D)
INTEGER(c_int), VALUE, INTENT(in) :: npts !< Number of points to evaluate
REAL(c_double), VALUE, INTENT(in) :: fbary_tol !< Tolerance for physical to logical mapping
INTEGER(c_int), VALUE, INTENT(in) :: dim !< Dimension of field
TYPE(c_ptr), VALUE, INTENT(in) :: field_ptr !< Field at locations specified by `pt_ptr`
TYPE(oft_lag_bginterp), POINTER :: psi_grad_obj
TYPE(gs_prof_interp), POINTER :: prof_interp_obj
TYPE(gs_b_interp), POINTER :: b_interp_obj
INTEGER(i4) :: i,cell
REAL(8) :: f(3),goptmp(3,4),vol,fmin,fmax
REAL(r8), POINTER, DIMENSION(:,:) :: pts,field
TYPE(tokamaker_instance), POINTER :: tMaker_obj
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj))CALL oft_abort("TokaMaker equilibrium object not associated","tokamaker_apply_field_eval",__FILE__)
IF(int_type<0)THEN
  IF(ABS(int_type)==1)THEN
    CALL c_f_pointer(int_obj, b_interp_obj)
    CALL b_interp_obj%delete
  ELSE IF(ABS(int_type)>=2.AND.ABS(int_type)<=4)THEN
    CALL c_f_pointer(int_obj, b_interp_obj)
    CALL b_interp_obj%delete
  ELSE IF(ABS(int_type)>=5)THEN
    CALL c_f_pointer(int_obj, psi_grad_obj)
    IF(ABS(int_type)>=6)THEN
      CALL psi_grad_obj%u%delete
      DEALLOCATE(psi_grad_obj%u)
    END IF
    CALL psi_grad_obj%delete
  END IF
  RETURN
END IF
IF(int_type==1)THEN
  CALL c_f_pointer(int_obj, b_interp_obj)
ELSE IF(int_type>=2.AND.int_type<=4)THEN
  CALL c_f_pointer(int_obj, prof_interp_obj)
ELSE IF(int_type>=5)THEN
  CALL c_f_pointer(int_obj, psi_grad_obj)
END IF
CALL c_f_pointer(pt_ptr, pts, [3,npts])
CALL c_f_pointer(field_ptr, field, [dim,npts])
!$omp parallel do private(cell,f,goptmp,vol,fmin,fmax) if(npts>1000)
DO i=1,npts
  cell=0
  call bmesh_findcell(tMaker_equil_obj%device%mesh,cell,pts(:,i),f)
  IF(cell==0)THEN
    field(:,i)=ieee_value(1.d0, ieee_quiet_nan)
    CYCLE
  END IF
  fmin=MINVAL(f); fmax=MAXVAL(f)
  IF(( fmax>1.d0+fbary_tol ).OR.( fmin<-fbary_tol ))THEN
    ! cell=-ABS(cell)
    field(:,i)=ieee_value(1.d0, ieee_quiet_nan)
    CYCLE
  END IF
  CALL tMaker_equil_obj%device%mesh%jacobian(cell,f,goptmp,vol)
  IF(int_type==1)THEN
    CALL b_interp_obj%interp(cell,f,goptmp,field(:,i))
  ELSE IF(int_type>=2.AND.int_type<=4)THEN
    CALL prof_interp_obj%interp(cell,f,goptmp,field(:,i))
  ELSE IF(int_type>=5)THEN
    CALL psi_grad_obj%interp(cell,f,goptmp,field(:,i))
  END IF
END DO
END SUBROUTINE tokamaker_apply_field_eval
!---------------------------------------------------------------------------------
!> Set \f$ \psi \f$ values in TokaMaker equilibrium object
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_psi(tMaker_equil_ptr,psi_vals,update_bounds,error_str) BIND(C,NAME="tokamaker_set_psi")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
TYPE(c_ptr), VALUE, INTENT(in) :: psi_vals !< New \f$ \psi \f$ values to set in TokaMaker equilibrium object
LOGICAL(c_bool), VALUE, INTENT(in) :: update_bounds !< Update bounds by determining new limiting points
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(update_bounds)THEN
  IF(.NOT.tokamaker_require_mirror_lim(tMaker_equil_obj%device,error_str))RETURN
END IF
CALL c_f_pointer(psi_vals, vals_tmp, [tMaker_equil_obj%psi%n])
CALL tMaker_equil_obj%psi%restore_local(vals_tmp)
IF(update_bounds)CALL gs_update_bounds(tMaker_equil_obj)
END SUBROUTINE tokamaker_set_psi
!---------------------------------------------------------------------------------
!> Set flux/coil current at previous time and coil voltage for quasi-static solve
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_psi_dt(tMaker_ptr,psi_vals,icoils,vcoils,dt,error_str) BIND(C,NAME="tokamaker_set_psi_dt")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
TYPE(c_ptr), VALUE, INTENT(in) :: psi_vals !< \f$ \psi \f$ values at reference time (t - dt)
TYPE(c_ptr), VALUE, INTENT(in) :: icoils !< Coil currents at reference time (t - dt)
TYPE(c_ptr), VALUE, INTENT(in) :: vcoils !< Coil voltages over time step
REAL(c_double), VALUE, INTENT(in) :: dt !< Time step size
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(i4) :: i
REAL(8), POINTER, DIMENSION(:) :: vals_tmp,ictmp,vtmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(dt>0.d0)THEN
  IF(.NOT.tokamaker_require_free(tMaker_obj%device,error_str))RETURN
END IF
tMaker_obj%device%dt=dt
IF(dt>0.d0)THEN
  IF(.NOT.ASSOCIATED(tMaker_obj%device%psi_dt))CALL tMaker_obj%gs_equil%psi%new(tMaker_obj%device%psi_dt)
  CALL c_f_pointer(psi_vals, vals_tmp, [tMaker_obj%gs_equil%psi%n])
  CALL tMaker_obj%device%psi_dt%restore_local(vals_tmp)
  CALL c_f_pointer(icoils, ictmp, [tMaker_obj%device%ncoils+1])
  CALL c_f_pointer(vcoils, vtmp, [tMaker_obj%device%ncoils+1])
  DO i=1,tMaker_obj%device%ncoils
    IF(ABS(vtmp(i))>1.d-10.AND.tMaker_obj%device%Rcoils(i)<=0.d0)THEN
      CALL copy_string("Non-zero voltage given in fixed-current coil.",error_str)
      RETURN
    END IF
  END DO
  tMaker_obj%device%coils_dt=ictmp*mu0
  tMaker_obj%device%coils_volt=vtmp*mu0
ELSE
  IF(ASSOCIATED(tMaker_obj%device%psi_dt))THEN
    CALL tMaker_obj%device%psi_dt%delete()
    DEALLOCATE(tMaker_obj%device%psi_dt)
    tMaker_obj%device%coils_dt=0.d0
    tMaker_obj%device%coils_volt=0.d0
  END IF
END IF
END SUBROUTINE tokamaker_set_psi_dt
!---------------------------------------------------------------------------------
!> Update TokaMaker settings
!!
!! Settings used only to build the model (`free_boundary`, `lim_zmax`, `limiter_file`,
!! `dipole_mode` and `mirror_mode`) cannot be changed once the model is set up. If any
!! differs from its stored value after setup an error is returned and no settings are updated.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_settings(tMaker_ptr,settings,error_str) BIND(C,NAME="tokamaker_set_settings")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
TYPE(tokamaker_settings_type), INTENT(in) :: settings !< Settings object
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(KIND=c_char), POINTER, DIMENSION(:) :: limfile_c
CHARACTER(LEN=OFT_PATH_SLEN) :: limfile_new
CHARACTER(LEN=:), ALLOCATABLE :: changed,error_msg
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF((settings%trace_type/=1).AND.(settings%trace_type/=3))THEN
  CALL copy_string('Invalid "trace_type", must be 1 (LSODE) or 3 (Runge-Kutta)',error_str)
  RETURN
END IF
IF((settings%lcfs_rule/=0).AND.(settings%lcfs_rule/=1))THEN
  CALL copy_string('Invalid "lcfs_rule", must be 0 (point test) or 1 (cut-cell quadrature)',error_str)
  RETURN
END IF
IF(c_associated(settings%limiter_file))THEN
  CALL c_f_pointer(settings%limiter_file,limfile_c,[OFT_PATH_SLEN])
  CALL copy_string_rev(limfile_c,limfile_new)
ELSE
  limfile_new="none"
END IF
!---Settings used only to build the model cannot change once it is set up
IF(ASSOCIATED(tMaker_obj%device%fe_rep))THEN
  changed=''
  IF(tMaker_obj%device%free.NEQV.LOGICAL(settings%free_boundary))changed=changed//', "free_boundary"'
  IF(tMaker_obj%device%lim_zmax/=settings%lim_zmax)changed=changed//', "lim_zmax"'
  IF(TRIM(tMaker_obj%device%limiter_file)/=TRIM(limfile_new))changed=changed//', "limiter_file"'
  IF(tMaker_obj%device%dipole_mode.NEQV.LOGICAL(settings%dipole_mode))changed=changed//', "dipole_mode"'
  IF(tMaker_obj%device%mirror_mode.NEQV.LOGICAL(settings%mirror_mode))changed=changed//', "mirror_mode"'
  IF(LEN(changed)>0)THEN
    error_msg='Setting(s) '//changed(3:)//' cannot be changed after setup_model(); set before setup ' &
      //'(call reset() to rebuild the model)'
    CALL copy_string(error_msg(1:MIN(LEN(error_msg),OFT_ERROR_SLEN-1)),error_str)
    RETURN
  END IF
END IF
oft_env%pm=settings%pm
tMaker_obj%device%free=settings%free_boundary
tMaker_obj%device%target_weights(1)=settings%ffp_target_weight
tMaker_obj%device%target_weights(2)=settings%pp_target_weight
tMaker_obj%device%target_weights(3)=settings%opoint_target_weight
tMaker_obj%device%lim_zmax=settings%lim_zmax
tMaker_obj%device%rmin=settings%rmin
tMaker_obj%device%urf=settings%urf
tMaker_obj%device%maxits=settings%maxits
tMaker_obj%device%nl_tol=settings%nl_tol
tMaker_obj%device%trace_type=settings%trace_type
tMaker_obj%device%lcfs_rule=settings%lcfs_rule
tMaker_obj%mode=settings%mode
IF(ASSOCIATED(tMaker_obj%gs_equil))tMaker_obj%gs_equil%mode=tMaker_obj%mode
IF((.NOT.tMaker_obj%device%dipole_mode).AND.settings%dipole_mode)CALL oft_warn("TokaMaker's dipole functionality is experimental, use with caution and report bugs")
tMaker_obj%device%dipole_mode=settings%dipole_mode
IF((.NOT.tMaker_obj%device%mirror_mode).AND.settings%mirror_mode)CALL oft_warn("TokaMaker's mirror functionality is experimental, use with caution and report bugs")
tMaker_obj%device%mirror_mode=settings%mirror_mode
tMaker_obj%device%limiter_file=limfile_new
END SUBROUTINE tokamaker_set_settings
!---------------------------------------------------------------------------------
!> Set parameters for dipole anisotropic pressure profile
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_dipole_a(tMaker_ptr,dipole_a,error_str) BIND(C,NAME="tokamaker_set_dipole_a")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
REAL(c_double), VALUE, INTENT(in) :: dipole_a !< New value for dipole_a
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(.NOT.tMaker_obj%device%dipole_mode)THEN
  CALL copy_string('Dipole pressure profile requires dipole_mode',error_str)
  RETURN
END IF
IF(dipole_a<=0.d0)THEN
  IF(ASSOCIATED(tMaker_obj%gs_equil%P_ani))THEN
    CALL tMaker_obj%gs_equil%P_ani%delete()
    DEALLOCATE(tMaker_obj%gs_equil%P_ani)
  END IF
ELSE
  IF(.NOT.ASSOCIATED(tMaker_obj%gs_equil%P_ani))ALLOCATE(dipole_ani_press::tMaker_obj%gs_equil%P_ani)
  SELECT TYPE(this=>tMaker_obj%gs_equil%P_ani)
    CLASS IS(dipole_ani_press)
      IF(.NOT.ASSOCIATED(this%psi_eval))CALL this%setup(tMaker_obj%gs_equil)
      this%a_exp=dipole_a
    CLASS DEFAULT
      CALL copy_string('Invalid anisotropic pressure type',error_str)
      RETURN
  END SELECT
  ! tMaker_obj%gs%dipole_a=dipole_a
END IF
END SUBROUTINE tokamaker_set_dipole_a
!---------------------------------------------------------------------------------
!> Set parameters for mirror anisotropic pressure profile
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_mirror_slosh(tMaker_ptr,mirror_n,mirror_bturn,mirror_zthroat,error_str) BIND(C,NAME="tokamaker_set_mirror_slosh")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
REAL(c_double), VALUE, INTENT(in) :: mirror_n !< New value for dipole_a
REAL(c_double), VALUE, INTENT(in) :: mirror_bturn !< New value for dipole_a
REAL(c_double), VALUE, INTENT(in) :: mirror_zthroat !< New value for dipole_a
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(.NOT.tMaker_obj%device%mirror_mode)THEN
  CALL copy_string('Sloshing ions pressure profile requires mirror_mode',error_str)
  RETURN
END IF
IF(mirror_n<=0.d0)THEN
  IF(ASSOCIATED(tMaker_obj%gs_equil%P_ani))THEN
    CALL tMaker_obj%gs_equil%P_ani%delete()
    DEALLOCATE(tMaker_obj%gs_equil%P_ani)
  END IF
ELSE
  IF(.NOT.ASSOCIATED(tMaker_obj%gs_equil%P_ani))ALLOCATE(mirror_ani_slosh::tMaker_obj%gs_equil%P_ani)
  SELECT TYPE(this=>tMaker_obj%gs_equil%P_ani)
    CLASS IS(mirror_ani_slosh)
      IF(.NOT.ASSOCIATED(this%psi_geval))CALL this%setup(tMaker_obj%gs_equil)
      this%n_exp=mirror_n
      this%bturn=mirror_bturn
      this%zthroat=mirror_zthroat
    CLASS DEFAULT
      CALL copy_string('Invalid anisotropic pressure type',error_str)
      RETURN
  END SELECT
  ! tMaker_obj%gs%mirror_n=mirror_n
  ! tMaker_obj%gs%mirror_bturn=mirror_bturn
  ! tMaker_obj%gs%mirror_zthroat=mirror_zthroat
END IF
END SUBROUTINE tokamaker_set_mirror_slosh
!---------------------------------------------------------------------------------
!> Set global target values for equilibrium solve
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_targets(tMaker_ptr,ip_target,ip_ratio_target,pax_target,estore_target,dflux_target,R0_target,Z0_target,error_str) BIND(C,NAME="tokamaker_set_targets")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
REAL(c_double), VALUE, INTENT(in) :: ip_target !< Target plasma current [A]
REAL(c_double), VALUE, INTENT(in) :: ip_ratio_target !< Ratio of net plasma current contribution from \f$F F'\f$ compared to \f$ P' \f$
REAL(c_double), VALUE, INTENT(in) :: pax_target !< Target axis pressure [Pa]
REAL(c_double), VALUE, INTENT(in) :: estore_target !< Target stored energy [J]
REAL(c_double), VALUE, INTENT(in) :: dflux_target !< Target dflux [Wb]
REAL(c_double), VALUE, INTENT(in) :: R0_target !< Target major radius for magnetic axis
REAL(c_double), VALUE, INTENT(in) :: Z0_target !< Target vertical position for magnetic axis
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
tMaker_obj%gs_equil%R0_target=R0_target
tMaker_obj%gs_equil%Z0_target=Z0_target
tMaker_obj%gs_equil%pax_target=pax_target*mu0
tMaker_obj%gs_equil%estore_target=estore_target*mu0
tMaker_obj%gs_equil%dflux_target=dflux_target
tMaker_obj%gs_equil%ip_target=ip_target*mu0
tMaker_obj%gs_equil%ip_ratio_target=ip_ratio_target
END SUBROUTINE tokamaker_set_targets
!---------------------------------------------------------------------------------
!> Gets the global targets of a TokaMaker instance (`-1.E99` for each disabled target)
!!
!! Targets are in the units of @ref tokamaker_set_targets. Reconstructions change some of them (fitted and
!! conflicting targets), so they are read back afterwards.
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_get_targets(tMaker_ptr,targets,error_str) BIND(C,NAME="tokamaker_get_targets")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
REAL(c_double), INTENT(out) :: targets(7) !< Ip, Ip_ratio, pax, estore, dflux, R0, Z0 targets
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
targets=-1.d99
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
ASSOCIATE(eq=>tMaker_obj%gs_equil)
IF(eq%Ip_target>0.d0)targets(1)=eq%Ip_target/mu0
IF(eq%Ip_ratio_target>-1.d98)targets(2)=eq%Ip_ratio_target
IF(eq%pax_target>0.d0)targets(3)=eq%pax_target/mu0
IF(eq%estore_target>0.d0)targets(4)=eq%estore_target/mu0
IF(eq%dflux_target>-1.d98)targets(5)=eq%dflux_target
IF(eq%R0_target>0.d0)targets(6)=eq%R0_target
IF(eq%Z0_target>-1.d98)targets(7)=eq%Z0_target
END ASSOCIATE
END SUBROUTINE tokamaker_get_targets
!---------------------------------------------------------------------------------
!> Sets isoflux targets for a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_isoflux(tMaker_ptr,targets,ref_points,weights,ntargets,grad_wt_lim,error_str) BIND(C,NAME="tokamaker_set_isoflux")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
INTEGER(c_int), VALUE, INTENT(in) :: ntargets !< Number of isoflux target points
REAL(c_double), INTENT(in) :: targets(2,ntargets) !< Isoflux target locations
REAL(c_double), INTENT(in) :: ref_points(2,ntargets) !< Reference points for isoflux targets
REAL(c_double), INTENT(in) :: weights(ntargets) !< Weights for isoflux targets
REAL(c_double), VALUE, INTENT(in) :: grad_wt_lim !< Limit on gradient-based weighting (negative to disable)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(ASSOCIATED(tMaker_obj%gs_equil%isoflux_targets))DEALLOCATE(tMaker_obj%gs_equil%isoflux_targets)
tMaker_obj%gs_equil%isoflux_ntargets=ntargets
IF(ntargets>0)THEN
  ALLOCATE(tMaker_obj%gs_equil%isoflux_targets(5,tMaker_obj%gs_equil%isoflux_ntargets))
  tMaker_obj%gs_equil%isoflux_targets(1:2,:)=targets
  tMaker_obj%gs_equil%isoflux_targets(3,:)=weights
  tMaker_obj%gs_equil%isoflux_targets(4:5,:)=ref_points
  tMaker_obj%device%isoflux_grad_wt_lim=1.d0/grad_wt_lim
ELSE
  tMaker_obj%device%isoflux_grad_wt_lim=-1.d0
END IF
END SUBROUTINE tokamaker_set_isoflux
!---------------------------------------------------------------------------------
!> Sets the flux targets for a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_flux(tMaker_ptr,locations,targets,weights,ntargets,grad_wt_lim,error_str) BIND(C,NAME="tokamaker_set_flux")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
INTEGER(c_int), VALUE, INTENT(in) :: ntargets !< Number of flux target points
REAL(c_double), INTENT(in) :: locations(2,ntargets) !< Flux target locations
REAL(c_double), INTENT(in) :: targets(ntargets) !< Flux target values
REAL(c_double), INTENT(in) :: weights(ntargets) !< Weights for flux targets
REAL(c_double), VALUE, INTENT(in) :: grad_wt_lim !< Limit on gradient-based weighting (negative to disable)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(ASSOCIATED(tMaker_obj%gs_equil%flux_targets))DEALLOCATE(tMaker_obj%gs_equil%flux_targets)
tMaker_obj%gs_equil%flux_ntargets=ntargets
IF(ntargets>0)THEN
  ALLOCATE(tMaker_obj%gs_equil%flux_targets(4,tMaker_obj%gs_equil%flux_ntargets))
  tMaker_obj%gs_equil%flux_targets(1:2,:)=locations
  tMaker_obj%gs_equil%flux_targets(3,:)=targets
  tMaker_obj%gs_equil%flux_targets(4,:)=weights
  ! tMaker_obj%gs%isoflux_grad_wt_lim=1.d0/grad_wt_lim
! ELSE
  ! tMaker_obj%gs%isoflux_grad_wt_lim=-1.d0
END IF
END SUBROUTINE tokamaker_set_flux
!---------------------------------------------------------------------------------
!> Sets the mirnov targets for a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_mirnov(tMaker_ptr,locations,norms,targets,weights,ntargets,error_str) BIND(C,NAME="tokamaker_set_mirnov")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
INTEGER(c_int), VALUE, INTENT(in) :: ntargets !< Number of Mirnov target points
REAL(c_double), INTENT(in) :: locations(2,ntargets) !< Mirnov target locations
REAL(c_double), INTENT(in) :: norms(2,ntargets) !< Mirnov target normals
REAL(c_double), INTENT(in) :: targets(ntargets) !< Mirnov target values
REAL(c_double), INTENT(in) :: weights(ntargets) !< Weights for Mirnov targets
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER :: i
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(ASSOCIATED(tMaker_obj%gs_equil%mirnov_targets))DEALLOCATE(tMaker_obj%gs_equil%mirnov_targets)
tMaker_obj%gs_equil%mirnov_ntargets=ntargets
IF(ntargets>0)THEN
  ALLOCATE(tMaker_obj%gs_equil%mirnov_targets(6,tMaker_obj%gs_equil%mirnov_ntargets))
  tMaker_obj%gs_equil%mirnov_targets(1:2,:)=locations
  tMaker_obj%gs_equil%mirnov_targets(3:4,:)=norms
  tMaker_obj%gs_equil%mirnov_targets(5,:)=targets
  tMaker_obj%gs_equil%mirnov_targets(6,:)=weights
END IF
END SUBROUTINE tokamaker_set_mirnov
!---------------------------------------------------------------------------------
!> Sets the saddle point targets for a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_saddles(tMaker_ptr,targets,weights,ntargets,error_str) BIND(C,NAME="tokamaker_set_saddles")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
INTEGER(c_int), VALUE, INTENT(in) :: ntargets !< Number of saddle point target points
REAL(c_double), INTENT(in) :: targets(2,ntargets) !< Saddle point target locations
REAL(c_double), INTENT(in) :: weights(ntargets) !< Weights for saddle point targets
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error information
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(ASSOCIATED(tMaker_obj%gs_equil%saddle_targets))DEALLOCATE(tMaker_obj%gs_equil%saddle_targets)
tMaker_obj%gs_equil%saddle_ntargets=ntargets
IF(ntargets>0)THEN
  ALLOCATE(tMaker_obj%gs_equil%saddle_targets(3,tMaker_obj%gs_equil%saddle_ntargets))
  tMaker_obj%gs_equil%saddle_targets(1:2,:)=targets
  tMaker_obj%gs_equil%saddle_targets(3,:)=weights
END IF
END SUBROUTINE tokamaker_set_saddles
!---------------------------------------------------------------------------------
!> Set coil currents for a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_coil_currents(tMaker_ptr,currents,error_str) BIND(C,NAME="tokamaker_set_coil_currents")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
TYPE(c_ptr), VALUE, INTENT(in) :: currents !< Coil currents [A]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error information
INTEGER(4) :: i
REAL(8) :: curr
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
CALL c_f_pointer(currents, vals_tmp, [tMaker_obj%device%ncoils])
tMaker_obj%gs_equil%coil_currs = vals_tmp*mu0
tMaker_obj%gs_equil%vcontrol_val = 0.d0
END SUBROUTINE tokamaker_set_coil_currents
!---------------------------------------------------------------------------------
!> Sets the regularization matrix for coil currents in a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_coil_regmat(tMaker_ptr,nregularize,coil_reg_mat,coil_reg_targets,coil_reg_weights,error_str) BIND(C,NAME="tokamaker_set_coil_regmat")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
INTEGER(c_int), VALUE, INTENT(in) :: nregularize !< Number of regularization terms
TYPE(c_ptr), VALUE, INTENT(in) :: coil_reg_mat !< Regularization matrix for coil currents
TYPE(c_ptr), VALUE, INTENT(in) :: coil_reg_targets !< Target values for regularization
TYPE(c_ptr), VALUE, INTENT(in) :: coil_reg_weights !< Weights for regularization terms
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error information
REAL(8), POINTER, DIMENSION(:,:) :: vals_tmp
INTEGER(4) :: i
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
IF(ASSOCIATED(tMaker_obj%gs_equil%coil_reg_mat))DEALLOCATE(tMaker_obj%gs_equil%coil_reg_mat,tMaker_obj%gs_equil%coil_reg_targets)
tMaker_obj%gs_equil%nregularize=nregularize
ALLOCATE(tMaker_obj%gs_equil%coil_reg_mat(tMaker_obj%gs_equil%nregularize,tMaker_obj%device%ncoils+1))
ALLOCATE(tMaker_obj%gs_equil%coil_reg_targets(tMaker_obj%gs_equil%nregularize))
CALL c_f_pointer(coil_reg_mat, vals_tmp, [tMaker_obj%gs_equil%nregularize,tMaker_obj%device%ncoils+1])
tMaker_obj%gs_equil%coil_reg_mat=vals_tmp
CALL c_f_pointer(coil_reg_targets, vals_tmp, [tMaker_obj%gs_equil%nregularize,1])
tMaker_obj%gs_equil%coil_reg_targets=vals_tmp(:,1)*mu0
CALL c_f_pointer(coil_reg_weights, vals_tmp, [tMaker_obj%gs_equil%nregularize,1])
DO i=1,tMaker_obj%gs_equil%nregularize
  tMaker_obj%gs_equil%coil_reg_targets(i)=tMaker_obj%gs_equil%coil_reg_targets(i)*vals_tmp(i,1)
  tMaker_obj%gs_equil%coil_reg_mat(i,:)=tMaker_obj%gs_equil%coil_reg_mat(i,:)*vals_tmp(i,1)
END DO
END SUBROUTINE tokamaker_set_coil_regmat
!---------------------------------------------------------------------------------
!> Set hard bounds on coil currents for a TokaMaker instance
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_coil_bounds(tMaker_ptr,coil_bounds,error_str) BIND(C,NAME="tokamaker_set_coil_bounds")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
TYPE(c_ptr), VALUE, INTENT(in) :: coil_bounds !< Hard bounds for each coil's current
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error information
REAL(8), POINTER, DIMENSION(:,:) :: vals_tmp
INTEGER(4) :: i
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
CALL c_f_pointer(coil_bounds, vals_tmp, [2,tMaker_obj%device%ncoils+1])
IF(.NOT.ASSOCIATED(tMaker_obj%device%coil_bounds))THEN
  ALLOCATE(tMaker_obj%device%coil_bounds(2,tMaker_obj%device%ncoils+1))
  tMaker_obj%device%coil_bounds(1,:)=-1.d98; tMaker_obj%device%coil_bounds(2,:)=1.d98
END IF
DO i=1,tMaker_obj%device%ncoils
  tMaker_obj%device%coil_bounds([2,1],i)=-vals_tmp(:,i)*mu0
END DO
tMaker_obj%device%coil_bounds([2,1],tMaker_obj%device%ncoils+1)=-vals_tmp(:,tMaker_obj%device%ncoils+1)*mu0
END SUBROUTINE tokamaker_set_coil_bounds
!---------------------------------------------------------------------------------
!> Define virtual VSC coil for a TokaMaker instance as a weighted sum of physical coils
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_coil_vsc(tMaker_ptr,coil_gains,error_str) BIND(C,NAME="tokamaker_set_coil_vsc")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
TYPE(c_ptr), VALUE, INTENT(in) :: coil_gains !< Coil weights for virtual VSC coil
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
INTEGER(4) :: i
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
CALL c_f_pointer(coil_gains, vals_tmp, [tMaker_obj%device%ncoils])
tMaker_obj%device%coil_vcont=vals_tmp
END SUBROUTINE tokamaker_set_coil_vsc
!---------------------------------------------------------------------------------
!> Set Vcoils by defining non-zero resistance of coils
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_vcoil(tMaker_ptr,rcoils,error_str) BIND(C,NAME="tokamaker_set_vcoil")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
TYPE(c_ptr), VALUE, INTENT(in) :: rcoils !< Resistance of coils (Ohm)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
REAL(8), POINTER, DIMENSION(:) :: rtmp
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(ALL(tMaker_obj%device%Rcoils<0.d0))CALL oft_warn("TokaMaker's Vcoil functionality is experimental, use with caution and report bugs")
CALL c_f_pointer(rcoils, rtmp, [tMaker_obj%device%ncoils])
tMaker_obj%device%Rcoils(1:tMaker_obj%device%ncoils)=rtmp
END SUBROUTINE tokamaker_set_vcoil
!---------------------------------------------------------------------------------
!> Save current equilibrium in gEQDSK format
!---------------------------------------------------------------------------------
SUBROUTINE tokamaker_save_eqdsk(tMaker_equil_ptr,filename,nr,nz,rbounds,zbounds,run_info,psi_pad,rcentr,trunc_eq,lim_filename,lcfs_press,cocos,error_str) BIND(C,NAME="tokamaker_save_eqdsk")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Filename to save equilibrium to
CHARACTER(KIND=c_char), INTENT(in) :: run_info(40) !< Run information
INTEGER(c_int), VALUE, INTENT(in) :: nr !< Number of radial grid points
INTEGER(c_int), VALUE, INTENT(in) :: nz !< Number of vertical grid points
REAL(c_double), INTENT(in) :: rbounds(2) !< Radial grid bounds
REAL(c_double), INTENT(in) :: zbounds(2) !< Vertical grid bounds
REAL(c_double), VALUE, INTENT(in) :: psi_pad !< Padding in normalized flux at LCFS
REAL(c_double), VALUE, INTENT(in) :: rcentr !< Value to use for Rcentr in gEQDSK file (negative to use equilibrium magnetic axis)
LOGICAL(c_bool), VALUE, INTENT(in) :: trunc_eq !< Truncate equilibrium at `lcfs_pad`, if `False` \f$ q(\hat{\psi} > 1-pad) = q(1-pad) \f$
CHARACTER(KIND=c_char), INTENT(in) :: lim_filename(OFT_PATH_SLEN) !< File containing limiter contour to use instead of TokaMaker limiter
REAL(c_double), VALUE, INTENT(in) :: lcfs_press !< Plasma pressure on the LCFS (zero by default)
INTEGER(c_int), VALUE, INTENT(in) :: cocos !< COCOS version. (Only 2 or 7 supported. COCOS=7 is the default.)
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=40) :: run_info_f
CHARACTER(LEN=OFT_PATH_SLEN) :: filename_tmp,lim_file
CHARACTER(LEN=OFT_ERROR_SLEN) :: error_flag
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL copy_string_rev(run_info,run_info_f)
CALL copy_string_rev(filename,filename_tmp)
CALL copy_string_rev(lim_filename,lim_file)
IF(rcentr>0.d0)THEN
  CALL gs_save_eqdsk(tMaker_equil_obj,filename_tmp,nr,nz,rbounds,zbounds,run_info_f,lim_file,psi_pad, &
    rcentr_in=rcentr,trunc_eq=LOGICAL(trunc_eq),lcfs_press=lcfs_press,cocos=cocos,error_str=error_flag)
ELSE
  CALL gs_save_eqdsk(tMaker_equil_obj,filename_tmp,nr,nz,rbounds,zbounds,run_info_f,lim_file,psi_pad, &
    trunc_eq=LOGICAL(trunc_eq),lcfs_press=lcfs_press,cocos=cocos,error_str=error_flag)
END IF
CALL copy_string(TRIM(error_flag),error_str)
END SUBROUTINE tokamaker_save_eqdsk
!------------------------------------------------------------------------------
!> Save current equilibrium to iFile format
!------------------------------------------------------------------------------
SUBROUTINE tokamaker_save_ifile(tMaker_equil_ptr,filename,npsi,ntheta,psi_pad,lcfs_press,pack_lcfs,single_prec,profile_derivs, &
  psi_bounds,axis_pack,theta_mode,adapt_wt,npsi_nodes,psi_nodes,error_str) BIND(C,NAME="tokamaker_save_ifile")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Filename to save equilibrium to
INTEGER(c_int), VALUE, INTENT(in) :: npsi !< Number of radial sampling points
INTEGER(c_int), VALUE, INTENT(in) :: ntheta !< Number of poloidal sampling points
REAL(c_double), VALUE, INTENT(in) :: psi_pad !< Padding in normalized flux at LCFS
REAL(c_double), VALUE, INTENT(in) :: lcfs_press !< Plasma pressure on the LCFS (zero by default)
LOGICAL(c_bool), VALUE, INTENT(in) :: pack_lcfs !< Pack toward LCFS with quadraturic sampling?
LOGICAL(c_bool), VALUE, INTENT(in) :: single_prec !< Save single precision file? (default: double precision)
LOGICAL(c_bool), VALUE, INTENT(in) :: profile_derivs !< Append F*F' and P' records?
LOGICAL(c_bool), VALUE, INTENT(in) :: psi_bounds !< Append the unpadded [psi_axis, psi_LCFS] record?
REAL(c_double), VALUE, INTENT(in) :: axis_pack !< Normalized flux of the innermost surface of a geometric axis zone (0: none)
INTEGER(c_int), VALUE, INTENT(in) :: theta_mode !< Poloidal sampling: 0 uniform polar angle, 1 adaptive
REAL(c_double), VALUE, INTENT(in) :: adapt_wt !< Adaptive sampling weight
INTEGER(c_int), VALUE, INTENT(in) :: npsi_nodes !< Number of explicit flux points (0: use npsi, psi_pad, pack_lcfs, axis_pack)
REAL(c_double), INTENT(in) :: psi_nodes(*) !< Explicit flux points in normalized flux [npsi_nodes]
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=OFT_PATH_SLEN) :: filename_tmp
CHARACTER(LEN=OFT_ERROR_SLEN) :: error_flag
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL copy_string_rev(filename,filename_tmp)
IF(npsi_nodes>0)THEN
  CALL gs_save_ifile(tMaker_equil_obj,filename_tmp,npsi_nodes,ntheta,psi_pad,lcfs_press=lcfs_press, &
    pack_lcfs=LOGICAL(pack_lcfs),single_prec=LOGICAL(single_prec),profile_derivs=LOGICAL(profile_derivs), &
    psi_bounds=LOGICAL(psi_bounds),error_str=error_flag,axis_pack=axis_pack,theta_mode=theta_mode, &
    psi_nodes=psi_nodes(1:npsi_nodes),adapt_wt=adapt_wt)
ELSE
  CALL gs_save_ifile(tMaker_equil_obj,filename_tmp,npsi,ntheta,psi_pad,lcfs_press=lcfs_press, &
    pack_lcfs=LOGICAL(pack_lcfs),single_prec=LOGICAL(single_prec),profile_derivs=LOGICAL(profile_derivs), &
    psi_bounds=LOGICAL(psi_bounds),error_str=error_flag,axis_pack=axis_pack,theta_mode=theta_mode, &
    adapt_wt=adapt_wt)
END IF
CALL copy_string(TRIM(error_flag),error_str)
END SUBROUTINE tokamaker_save_ifile
!------------------------------------------------------------------------------
!> Save current equilibrium in MUG transfer format
!------------------------------------------------------------------------------
SUBROUTINE tokamaker_save_mug(tMaker_equil_ptr,filename,error_str) BIND(C,NAME="tokamaker_save_mug")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Filename to save equilibrium to
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=OFT_PATH_SLEN) :: filename_tmp
! CHARACTER(LEN=OFT_ERROR_SLEN) :: error_flag
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL copy_string_rev(filename,filename_tmp)
CALL gs_save_mug(tMaker_equil_obj,filename_tmp)
! CALL copy_string(TRIM(error_flag),error_str)
END SUBROUTINE tokamaker_save_mug
!------------------------------------------------------------------------------
!> Save current equilibrium in native TokaMaker format (eg. for restarting)
!------------------------------------------------------------------------------
SUBROUTINE tokamaker_save_tokamaker(tMaker_equil_ptr,filename,error_str) BIND(C,NAME="tokamaker_save_tokamaker")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Filename to save equilibrium to
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=OFT_PATH_SLEN) :: filename_tmp
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
CALL copy_string_rev(filename,filename_tmp)
CALL gs_save_tokamaker(tMaker_equil_obj,filename_tmp)
END SUBROUTINE tokamaker_save_tokamaker
!------------------------------------------------------------------------------
!> Load equilibrium from native TokaMaker format
!------------------------------------------------------------------------------
SUBROUTINE tokamaker_load_tokamaker(tMaker_equil_ptr,filename,error_str) BIND(C,NAME="tokamaker_load_tokamaker")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_equil_ptr !< TokaMaker equilibrium instance
CHARACTER(KIND=c_char), INTENT(in) :: filename(OFT_PATH_SLEN) !< Filename to load equilibrium from
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
CHARACTER(LEN=OFT_PATH_SLEN) :: filename_tmp
CHARACTER(LEN=OFT_ERROR_SLEN) :: error_flag
TYPE(gs_equil), POINTER :: tMaker_equil_obj
IF(.NOT.tokamaker_equil_ccast(tMaker_equil_ptr,tMaker_equil_obj,error_str))RETURN
IF(.NOT.tokamaker_require_mirror_lim(tMaker_equil_obj%device,error_str))RETURN
CALL copy_string_rev(filename,filename_tmp)
CALL gs_load_tokamaker(tMaker_equil_obj,filename_tmp,error_flag)
CALL copy_string(TRIM(error_flag),error_str)
END SUBROUTINE tokamaker_load_tokamaker
!---------------------------------------------------------------------------
!> Overwrites default coil flux contribution to non-uniform current distribution
!------------------------------------------------------------------------------
SUBROUTINE tokamaker_set_coil_current_dist(tMaker_ptr,iCoil,curr_dist,dist_pointer,normalize,error_str) BIND(C,NAME="tokamaker_set_coil_current_dist")
TYPE(c_ptr), VALUE, INTENT(in) :: tMaker_ptr !< TokaMaker instance
INTEGER(c_int), VALUE, INTENT(in) :: iCoil !< Coil index
TYPE(c_ptr), VALUE, INTENT(in) :: curr_dist !< Current distribution for coil
TYPE(c_ptr), INTENT(out) :: dist_pointer !< Pointer to current distribution (for use in plotting)
LOGICAL(c_bool), VALUE, INTENT(in) :: normalize !< Normalize distribution to have unit current?
CHARACTER(KIND=c_char), INTENT(out) :: error_str(OFT_ERROR_SLEN) !< Error string (empty if no error)
INTEGER(4) :: i,ic
REAL(r8) :: norm
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
class(oft_vector), pointer :: tmp_vec
TYPE(tokamaker_instance), POINTER :: tMaker_obj
IF(.NOT.tokamaker_ccast(tMaker_ptr,tMaker_obj,error_str))RETURN
IF(.NOT.tokamaker_require_equil(tMaker_obj,error_str))RETURN
ic = ABS(iCoil) ! Reset coil index, use allocation of dist_coil(ic) to track whether distribution is set
IF(iCoil<0)THEN
  IF(ASSOCIATED(tMaker_obj%device%dist_coil(ic)%v))THEN
    DEALLOCATE(tMaker_obj%device%dist_coil(ic)%v)
    dist_pointer=c_null_ptr
  ELSE
    RETURN
  END IF
ELSE
  IF(.NOT.ASSOCIATED(tMaker_obj%device%dist_coil(ic)%v))ALLOCATE(tMaker_obj%device%dist_coil(ic)%v(tMaker_obj%gs_equil%psi%n))
  CALL c_f_pointer(curr_dist, vals_tmp, [tMaker_obj%gs_equil%psi%n])
  tMaker_obj%device%dist_coil(ic)%v = vals_tmp
  dist_pointer=C_LOC(tMaker_obj%device%dist_coil(ic)%v)
END IF
! Update coil flux to overwrite old uniform distribution
NULLIFY(tmp_vec)
call tMaker_obj%gs_equil%psi%new(tmp_vec)

IF(ASSOCIATED(tMaker_obj%device%dist_coil(ic)%v))THEN
  CALL gs_coil_source_distributed(tMaker_obj%device,ic,tmp_vec,vals_tmp)
  IF(normalize)THEN
    norm = tmp_vec%sum()
    IF(ABS(norm)<1.d-12)THEN
      CALL copy_string('Normalization value close to zero',error_str)
      CALL tmp_vec%delete()
      DEALLOCATE(tmp_vec,tMaker_obj%device%dist_coil(ic)%v)
      dist_pointer=c_null_ptr
      RETURN
    END IF
    CALL tmp_vec%scale(1.d0/norm)
    tMaker_obj%device%dist_coil(ic)%v = tMaker_obj%device%dist_coil(ic)%v / norm
  END IF
ELSE
  CALL gs_coil_source(tMaker_obj%device,ic,tmp_vec)
END IF

CALL tMaker_obj%device%zerob_bc%apply(tmp_vec)
CALL gs_vacuum_solve(tMaker_obj%device,tMaker_obj%device%psi_coil(ic)%f,tmp_vec)
! Update coil mutual inductances
DO i=1,tMaker_obj%device%ncoils
  CALL gs_coil_mutual_pair(tMaker_obj%device,i,ic)
END DO
CALL tmp_vec%delete()
DEALLOCATE(tmp_vec)
END SUBROUTINE tokamaker_set_coil_current_dist
END MODULE tokamaker_f

