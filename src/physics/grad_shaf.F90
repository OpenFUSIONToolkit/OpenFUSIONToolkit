!---------------------------------------------------------------------------------
! Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
!
! SPDX-License-Identifier: LGPL-3.0-only
!---------------------------------------------------------------------------------
!> @file oft_grad_shaf.F90
!
!> Grad-Shafranov implementation for TokaMaker
!!
!! @authors Chris Hansen
!! @date August 2011
!! @ingroup doxy_oft_physics
!------------------------------------------------------------------------------
MODULE oft_gs
USE oft_base
USE spline_mod
USE oft_sort, ONLY: sort_matrix, sort_array
USE oft_io, ONLY: hdf5_field_exist, hdf5_read, hdf5_write, &
  xdmf_plot_file, hdf5_create_group, hdf5_file, hdf5_open_file, &
  hdf5_close_file, oft_file_exist
USE oft_quadrature, ONLY: oft_quad_type
USE oft_gauss_quadrature, ONLY: set_quad_1d
USE oft_tet_quadrature, ONLY: set_quad_2d
USE oft_mesh_type, ONLY: oft_bmesh, bmesh_findcell, cell_is_curved
USE oft_mesh_local_util, ONLY: mesh_local_findedge
USE oft_stitching, ONLY: oft_seam, seam_list, destory_seam
!---
USE oft_la_base, ONLY: oft_vector, oft_vector_ptr, oft_matrix, oft_graph, oft_graph_ptr, oft_map, map_list, &
  OFT_ACCESS_READWRITE
USE oft_la_utils, ONLY: create_matrix, graph_add_dense_blocks, create_dense_graph, create_vector, &
create_local_stitch
USE oft_solver_base, ONLY: oft_solver, oft_eigsolver, oft_solver_bc
USE oft_solver_utils, ONLY: create_diag_pre, create_cg_solver
USE oft_native_solvers, ONLY: oft_native_cg_eigsolver
USE oft_lu, ONLY: oft_lusolver, lapack_matinv
USE oft_anderson_mod, ONLY: oft_anderson
USE oft_native_la, ONLY: native_vector_create_local, native_vector_destroy_local
!
USE fem_base, ONLY: oft_ml_fem_type, oft_afem_type
USE fem_utils, ONLY: bfem_interp, bfem_map_flag
USE oft_lag_basis, ONLY: oft_blag_eval, oft_blag_eval_all, oft_blag_geval, &
  oft_blag_npos, oft_blag_d2eval, oft_scalar_bfem
USE oft_blag_operators, ONLY: oft_blag_project, oft_lag_brinterp, oft_lag_bginterp, &
  oft_lag_bg2interp, oft_blag_zerob, oft_blag_zerogrnd, oft_blag_getmop, &
  oft_blag_vproject
!---
USE fem_utils, ONLY: fem_interp
USE mhd_utils, ONLY: mu0
USE axi_green, ONLY: axi_coil_set, green
USE tracing_2d, ONLY: active_tracer, tracinginv_fs, tracing_fs, tracing_region_bisect, set_tracer, &
  cylinv_interp
IMPLICIT NONE
#include "local.h"
INTEGER(4), PARAMETER :: max_xpoints = 20
REAL(r8), PARAMETER :: qprof_trace_tol = -1.d0 !< Tracer tolerance override for @ref gs_get_qprof and the Sauter factors,
!! applied as is to the selected tracer type (`trace_type`), <0 for default (testing only)
!> Flux-surface backend of @ref gs_get_qprof, @ref gs_trace_surf, `gs_save_ifile`, `gs_save_eqdsk`, the averages,
!! the toroidal flux map and the Sauter factors: 0 contour where supported, 1 field-line tracer (testing only;
!! the sawtooth reset needs the contour and is skipped)
INTEGER(i4), PARAMETER :: qprof_backend = 0
!> Rules for the plasma integrals at the LCFS (setting `lcfs_rule`, see @ref gs_plasma_rule_setup)
INTEGER(i4), PARAMETER :: gs_lcfs_point_test = 0 !< Test each point of the cell's standard rule
INTEGER(i4), PARAMETER :: gs_lcfs_cut_cells = 1 !< Cut-cell quadrature (see @ref gs_plasma_cell_rule)
!> Largest Anderson acceleration depth (`aa_depth`, see @ref doc_gs_main_anderson): larger values are rejected by the
!! Python interface and limited to this value in @ref gs_solve; change and recompile to allow deeper histories
INTEGER(i4), PARAMETER :: gs_aa_max_depth = 10
!> First iteration with an Anderson-accelerated update; the history is discarded before the update of each earlier
!! iteration (the change from the initial guess is not used)
INTEGER(i4), PARAMETER :: gs_aa_start = 3
REAL(r8), PARAMETER :: gs_aa_rcond = 1.d-10 !< Relative eigenvalue cutoff for the Anderson least-squares problem
!------------------------------------------------------------------------------
!> Interpolation class for uniform source with simple tokamak representation
!------------------------------------------------------------------------------
type, extends(bfem_interp) :: circular_curr
  real(r8) :: x0(2) = [1.d0,0.d0] !< Center point
  real(r8) :: a = 0.d0 !< Minor radius
  real(r8) :: delta = 0.d0 !< Triangularity
  real(r8) :: kappa = 1.d0 !< Elongation
contains
  !> Evaluate source
  procedure :: interp => circle_interp
end type circular_curr
!------------------------------------------------------------------------------
!> Abstract flux function prototype
!------------------------------------------------------------------------------
TYPE, ABSTRACT :: flux_func
  INTEGER(i4) :: ndofs = 0 !< Number of free coefficients
  REAL(r8) :: f_offset = 0.d0 !< Offset value
  REAL(r8) :: plasma_bounds(2) = [-1.d99,1.d99] !< Current plasma bounds (for normalization)
  LOGICAL :: update_on_load = .TRUE.
  LOGICAL :: lagged_state = .FALSE. !< Last update used internal state carried over from earlier updates, not only
  !! the current equilibrium (Anderson acceleration of the nonlinear iteration is held while set)
CONTAINS
  !> Delete profile
  PROCEDURE(flux_func_delete), DEFERRED :: delete
  !> Copy profile
  PROCEDURE(flux_func_copy), DEFERRED :: copy
  !> Evaluate function
  PROCEDURE(flux_func_eval), DEFERRED :: f
  !> Evaluate first derivative of function
  PROCEDURE(flux_func_eval), DEFERRED :: fp
  !> Evaluate second derivative of function
  PROCEDURE :: fpp => dummy_fpp
  !> Coordinate of the profile (0 "psi_n", 1 "phi_n_deriv", 2 "phi_n_val")
  PROCEDURE :: coord => flux_func_coord
  !> Flux values where the profile's derivative may change slope (eg. interpolation knots)
  PROCEDURE :: knots => flux_func_knots
  !> Update function to match new equilibrium solution
  PROCEDURE(flux_func_update), DEFERRED :: update
  !> Update function with new parameterization
  PROCEDURE(flux_cofs_set), DEFERRED :: set_cofs
  !> Get current function parameterization
  PROCEDURE(flux_cofs_get), DEFERRED :: get_cofs
  !> Save flux function definition to file
  GENERIC :: save => save_hdf5, save_txt
  !> Save flux function definition to HDF5 file
  PROCEDURE(flux_save_hdf5), DEFERRED :: save_hdf5
  !> Save flux function definition to text file
  PROCEDURE(flux_save_txt), DEFERRED :: save_txt
  !> Load flux function definition from file
  GENERIC :: load => load_hdf5, load_txt
  !> Load flux function definition from HDF5 file
  PROCEDURE(flux_load_hdf5), DEFERRED :: load_hdf5
  !> Load flux function definition from text file
  PROCEDURE(flux_load_txt), DEFERRED :: load_txt
END TYPE flux_func
!------------------------------------------------------------------------------
!> Internal coil region structure
!------------------------------------------------------------------------------
TYPE :: coil_region
  INTEGER(i4) :: nc = 0 !< Number of cells in region
  INTEGER(i4) :: id = 0 !< Coil id number
  INTEGER(i4), POINTER, DIMENSION(:) :: lc => NULL() !< Cell list for region
  REAL(r8) :: area = 0.d0 !< Region area
END TYPE coil_region
!------------------------------------------------------------------------------
!> Internal wall region structure
!------------------------------------------------------------------------------
TYPE :: cond_region
  LOGICAL :: continuous = .TRUE. !< Is region toroidally continuous?
  LOGICAL :: inner_limiter = .FALSE. !< Needs docs
  INTEGER(i4) :: nc = 0 !< Number of cells in region
  INTEGER(i4) :: id = 0 !< Region ID number
  INTEGER(i4) :: neigs = 0 !< Number of fixed-shape current modes defined in region
  REAL(r8) :: eta = -1.d0 !< Resistivity of region
  CLASS(oft_vector_ptr), POINTER, DIMENSION(:) :: psi_eig => NULL() !< Flux for each current mode
END TYPE cond_region
!------------------------------------------------------------------------------
!> Information for non-continuous regions
!------------------------------------------------------------------------------
TYPE :: gs_region_info
  INTEGER(i4) :: nnonaxi = 0 !< Number of non-continuous regions
  INTEGER(i4) :: block_max = 0 !< Needs docs
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: reg_map => NULL() !< Needs docs
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:) :: dense_flag => NULL() !< Needs docs
  INTEGER(i4), POINTER, CONTIGUOUS, DIMENSION(:,:) :: node_mark => NULL() !< Needs docs
  REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:,:) :: nonaxi_vals => NULL() !< Needs docs
  TYPE(oft_1d_int), POINTER, DIMENSION(:) :: noaxi_nodes => NULL() !< Needs docs
  TYPE(oft_1d_int), POINTER, DIMENSION(:) :: bc_nodes => NULL() !< Needs docs
END TYPE gs_region_info
!------------------------------------------------------------------------------
!> Zero scalar Lagrange FE field on all boundary nodes and all nodes outside the plasma
!------------------------------------------------------------------------------
type, extends(oft_solver_bc) :: oft_gs_zerob
  logical, pointer, dimension(:) :: node_flag => NULL() !< Flag for nodes to zero
  CLASS(oft_scalar_bfem), POINTER :: fe_rep => NULL() !< FE representation
contains
  !> Zero field on marked nodes
  procedure :: apply => zerob_apply
  !> Destroy BC object
  procedure :: delete => zerob_delete
end type oft_gs_zerob
!------------------------------------------------------------------------------
!> Specify anisotpric pressure scaling from a flux function
!------------------------------------------------------------------------------
type, abstract, extends(bfem_interp) :: gs_ani_press
  TYPE(gs_equil), POINTER :: gs => NULL() !< Equilibrium object
contains
  !> Copy object
  PROCEDURE(ani_press_copy), DEFERRED :: copy
  !> Needs docs
  procedure(ani_press_update), deferred :: update
end type gs_ani_press
!------------------------------------------------------------------------------
!> Solver state for the Picard iteration of a single Grad-Shafranov equilibrium
!!
!! Use `setup`, then `step` until converged, then `delete` (see @ref gs_solve). Several solvers can be
!! advanced together, one per equilibrium, to couple a set of equilibria between iterations
!------------------------------------------------------------------------------
TYPE :: oft_gs_solver
  LOGICAL :: initialized = .FALSE. !< Solver has been set up (work vectors are allocated)?
  LOGICAL :: converged = .FALSE. !< Did the most recent step converge?
  LOGICAL :: lin_step = .FALSE. !< Take a single frozen-source step (see @ref gs_lin_solve)?
  LOGICAL :: dflux_limited = .FALSE. !< Diamagnetic flux step was limited or its target cannot be reached?
  LOGICAL :: pm_save = .FALSE. !< Saved status printing flag
  INTEGER(i4) :: ierr = 0 !< Error flag from most recent solve
  INTEGER(i4) :: nl_its = 0 !< Number of nonlinear iterations in most recent solve (negative if it failed)
  INTEGER(i4) :: eq_count = 0 !< Number of plot timesteps saved
  INTEGER(i4) :: tmap_fails = 0 !< Consecutive toroidal flux map failures
  INTEGER(i4) :: cell = 0 !< Cell containing `pt`
  REAL(r8) :: nl_res = 1.d99 !< Squared norm of the nonlinear residual
  REAL(r8) :: pt(2) = 0.d0 !< Desired O-point location for linear fit
  REAL(r8) :: f(3) = 0.d0 !< Logical coordinates of `pt` in `cell`
  REAL(r8) :: goptmp(3,3) = 0.d0 !< Logical gradients in `cell`
  REAL(r8) :: v = 0.d0 !< Volume of `cell`
  REAL(r8) :: R0_in = 0.d0 !< Initial radial O-point location (start of target ramp)
  REAL(r8) :: Z0_in = 0.d0 !< Initial vertical O-point location (start of target ramp)
  REAL(r8) :: R0_tmp = 0.d0 !< Current ramped R0 target
  REAL(r8) :: Z0_tmp = 0.d0 !< Current ramped Z0 target
  REAL(r8) :: estored = 0.d0 !< Stored energy of current source
  REAL(r8) :: itor_ffp = 0.d0 !< Toroidal current from \f$ F F' \f$ source
  REAL(r8) :: itor_press = 0.d0 !< Toroidal current from \f$ P' \f$ source
  REAL(r8) :: dflux_ffp = 0.d0 !< Diamagnetic flux of current source
  REAL(r8) :: dflux_dffp = 0.d0 !< Derivative of diamagnetic flux with `ffp_scale`
  REAL(r8) :: f_quad(2) = 0.d0 !< Smallest and largest profile value \f$ f \f$ at the source quadrature points
  REAL(r8) :: psimax = 0.d0 !< Maximum absolute flux
  REAL(r8) :: ffp_scale_in = 0.d0 !< Initial \f$ F F' \f$ scale factor
  REAL(r8) :: ffp_scale_prev = 0.d0 !< Previous \f$ F F' \f$ scale factor
  REAL(r8) :: pnorm0 = 0.d0 !< Initial pressure scale factor
  REAL(r8) :: pnormp = 0.d0 !< Previous pressure scale factor
  REAL(r8) :: gpsi0(3) = 0.d0 !< Flux gradient at `pt` (vacuum and vertical control)
  REAL(r8) :: gpsi1(3) = 0.d0 !< Flux gradient at `pt` (\f$ F F' \f$ source)
  REAL(r8) :: gpsi2(3) = 0.d0 !< Flux gradient at `pt` (\f$ P' \f$ source)
  REAL(r8) :: t0 = 0.d0 !< Start time of solve
  REAL(r8) :: t1 = 0.d0 !< Start time of linear solve
  REAL(r8) :: param_mat(3,3) = 0.d0 !< Matrix for global targets
  REAL(r8) :: mat_save(2,2) = 0.d0 !< Copy of plasma block of `param_mat`
  REAL(r8) :: param_vec(3) = 0.d0 !< Solution for global targets
  REAL(r8) :: param_rhs(3) = 0.d0 !< RHS for global targets
  REAL(r8), POINTER, DIMENSION(:) :: vals_tmp => NULL() !< Local vector values
  REAL(r8), POINTER, DIMENSION(:,:) :: saddle_save => NULL() !< Input saddle targets, when a target is added
  CLASS(oft_vector), POINTER :: rhs => NULL() !< Plasma source/RHS vector
  CLASS(oft_vector), POINTER :: rhs_bc => NULL() !< RHS for fixed boundary flux
  CLASS(oft_vector), POINTER :: psip => NULL() !< Previous flux/residual
  CLASS(oft_vector), POINTER :: psiin => NULL() !< Initial flux
  CLASS(oft_vector), POINTER :: psi_bc => NULL() !< Flux from fixed boundary condition
  CLASS(oft_vector), POINTER :: psi_eddy => NULL() !< Flux from eddy currents
  CLASS(oft_vector), POINTER :: psi_dt => NULL() !< Flux from inductive terms (time-dependent only)
  CLASS(oft_vector), POINTER :: tmp_vec => NULL() !< Temporary vector
  CLASS(oft_vector), POINTER :: psi_ffp => NULL() !< Source/flux from \f$ F F' \f$
  CLASS(oft_vector), POINTER :: psi_press => NULL() !< Source/flux from \f$ P' \f$
  CLASS(oft_vector), POINTER :: psi_vac => NULL() !< Vacuum flux
  CLASS(oft_vector), POINTER :: psi_vcont => NULL() !< Flux from vertical control coils
  CLASS(oft_vector), POINTER :: psi_aug => NULL() !< Augmented (flux + coils) solution (time-dependent only)
  CLASS(oft_vector), POINTER :: tmp_aug => NULL() !< Augmented (flux + coils) RHS (time-dependent only)
  TYPE(oft_vector_ptr) :: param_psi(2) !< Plasma fluxes passed to coil fit
  TYPE(oft_lag_bginterp) :: psi_geval !< Flux gradient interpolator
  LOGICAL :: aa_on = .FALSE. !< Use Anderson acceleration (see @ref doc_gs_main_anderson)?
  LOGICAL :: aa_hold_prev = .FALSE. !< Was acceleration held on the previous iteration?
  INTEGER(i4) :: aa_nvec = 0 !< Number of parts in the accelerated iterate
  INTEGER(i4) :: aa_iscale = 0 !< Part of the iterate holding `ffp_scale` (0 if not included)
  INTEGER(i4) :: aa_its = 0 !< Iterations since the solver was set up (first iterations are not accelerated)
  INTEGER(i4) :: aa_inputs(2) = 0 !< Input counts of the device and equilibrium for the current history
  REAL(r8) :: aa_wscale = 1.d0 !< Weight of `ffp_scale` in the iterate
  TYPE(oft_anderson) :: aa !< Anderson acceleration history
  TYPE(oft_vector_ptr) :: aa_x(4) !< Current iterate
  TYPE(oft_vector_ptr) :: aa_g(4) !< Updated iterate
  TYPE(oft_vector_ptr) :: aa_lagged(3) !< Solver fields copied into the iterate
  CLASS(oft_vector), POINTER :: eddy_fit => NULL() !< Eddy flux used in the target fit
  CLASS(oft_vector), POINTER :: vac_fit => NULL() !< Vacuum flux used in the hard O-point target rows
CONTAINS
  !> Setup solver for a new solve
  PROCEDURE :: setup => create_gs_solver
  !> Take a single iteration
  PROCEDURE :: step => gs_step
  !> Release solver
  PROCEDURE :: delete => destroy_gs_solver
  !> Setup Anderson acceleration (rebuilt if the settings or targets that define the iterate changed)
  PROCEDURE :: setup_aa => gs_solver_setup_aa
  !> Release Anderson acceleration
  PROCEDURE :: delete_aa => gs_solver_delete_aa
  !> Track consecutive toroidal flux map failures
  PROCEDURE :: count_tmap_fails => gs_solver_count_tmap_fails
END TYPE oft_gs_solver
!------------------------------------------------------------------------------
!> Map between normalized poloidal and toroidal flux (see @ref oft_gs_profiles::torflux_map)
!------------------------------------------------------------------------------
TYPE, ABSTRACT :: gs_torflux_map
CONTAINS
  !> Copy map into a new equilibrium, attaching its profiles
  PROCEDURE(torflux_map_copy), DEFERRED :: copy
  !> Update map to match new equilibrium solution
  PROCEDURE(torflux_map_update), DEFERRED :: update
  !> Destroy map
  PROCEDURE(torflux_map_delete), DEFERRED :: delete
END TYPE gs_torflux_map
!------------------------------------------------------------------------------
!> Grad-Shafranov equilibrium object
!------------------------------------------------------------------------------
TYPE :: gs_factory
  INTEGER(i4) :: maxits = 30 !< Maximum number of iterations for nonlinear solve
  INTEGER(i4) :: nR0_ramp = 6 !< Number of iterations for R0 ramp if R0 target is used
  INTEGER(i4) :: trace_type = 3 !< Field-line tracer for flux surface tracing, when the contour method is not used
  !! (1: LSODE, 3: Runge-Kutta with steps limited at cell boundaries; see @ref tracing_2d::set_tracer "set_tracer")
  INTEGER(i4) :: lcfs_rule = gs_lcfs_cut_cells !< Rule for the plasma integrals at the LCFS
  !! (0: point test, 1: cut-cell quadrature; see @ref gs_plasma_rule_setup)
  INTEGER(i4) :: ncoils = 0 !< Number of coils in device
  INTEGER(i4) :: ncoils_ext = 0 !< Number of external (non-meshed) coils in device
  INTEGER(i4) :: ncoil_regs = 0 !< Number of meshed coil regions in device
  INTEGER(i4) :: nlimiter_pts = 0 !< Number of non-node limiter points
  INTEGER(i4) :: nlimiter_nds = 0 !< Number of grid nodes used as limiter points
  INTEGER(i4) :: ninner_limiter_nds = 0 !< Needs docs
  INTEGER(i4) :: ncond_regs = 0 !< Number of conducting regions
  INTEGER(i4) :: ncond_eigs = 0 !< Number of total fixed-shape current modes for conducting regions
  INTEGER(i4) :: bc_nrhs = 0 !< Number of terms in free-boundary BC
  INTEGER(i4) :: nlim_con = 0 !< Number of node points in limiter contour list
  INTEGER(i4) :: lim_nloops = 0 !< Number of limiter loops
  INTEGER(i4) :: n_eq = 1 !< Number of equilibria that can be advanced together (size of `gs_solvers`)
  INTEGER(i4) :: input_count = 0 !< Number of changes to inputs shared by all equilibria (settings, coils, limiters
  !! and time step), must be incremented on each change to discard the history of the nonlinear iterations
  REAL(r8) :: rmin = 0.d0 !< Minimum radial coordinate in model (see \ref doc_tokamaker_model_options_lim)
  REAL(r8) :: rmax = 0.d0 !< Maximum radial coordinate in model
  REAL(r8) :: urf = .2d0 !< Under-relaxation factor for Picard iteration
  INTEGER(i4) :: aa_depth = 5 !< Depth of Anderson acceleration for Picard iteration (0 to disable, at most
  !! @ref gs_aa_max_depth, see \ref doc_gs_main_anderson)
  REAL(r8) :: dt = -1.d0 !< Timestep size for time-dependent and quasi-static solves
  REAL(r8) :: dt_last = -1.d0 !< Timestep size for current LHS matrix
  REAL(r8) :: nl_tol = 1.d-8 !< Tolerance for nonlinear solve
  REAL(r8) :: spatial_bounds(2,2) = RESHAPE([-1.d99,1.d99,-1.d99,1.d99],[2,2]) !< Maximum R,Z extents of plasma
  REAL(r8) :: lim_zmax = 1.d99 !< Vertical position cutoff for limiter points (see \ref doc_tokamaker_model_options_lim)
  REAL(r8) :: lim_area = -1.d0 !< Area inside the limiter
  REAL(r8) :: plasma_hrms = -1.d0 !< Characteristic cell size in the plasma region (square root of the RMS cell area)
  REAL(r8) :: timing(4) = 0.d0 !< Timing for each phase of solve
  REAL(r8) :: target_weights(3) = -1.d0 !< Weight for global targets when treated as soft constraints (negative for hard constraints)
  REAL(r8) :: isoflux_grad_wt_lim = -1.d0 !< Limit for isoflux inverse gradient weighting (negative to disable)
  LOGICAL, POINTER, DIMENSION(:) :: axis_flag => NULL() !< FE boundary flag for on-axis nodes
  LOGICAL, POINTER, DIMENSION(:) :: saddle_pmask => NULL() !< Point mask for saddle search
  LOGICAL, POINTER, DIMENSION(:) :: saddle_cmask => NULL() !< Cell mask for saddle search
  LOGICAL, POINTER, DIMENSION(:) :: saddle_rmask => NULL() !< Region mask for saddle search
  LOGICAL, POINTER, DIMENSION(:) :: ignore_rmask => NULL() !< Mask for regions to ignore when populating physics (defaults to false)
  INTEGER(i4), POINTER, DIMENSION(:) :: limiter_nds => NULL() !< List of limiter nodes
  INTEGER(i4), POINTER, DIMENSION(:) :: bc_rhs_list => NULL() !< List of terms interacting with free-boundary BC
  INTEGER(i4), POINTER, DIMENSION(:) :: olbp => NULL() !< Oriented list of boundary points
  INTEGER(i4), POINTER, DIMENSION(:) :: lim_con => NULL() !< Limiter contour list (contains all limiters)
  INTEGER(i4), POINTER, DIMENSION(:) :: lim_ptr => NULL() !< Pointer to start of each
  REAL(r8), POINTER, DIMENSION(:) :: cond_weights => NULL() !< Needs docs
  REAL(r8), POINTER, DIMENSION(:) :: coil_vcont => NULL() !< Virtual VSC definition as weighted sum of other coils
  REAL(r8), POINTER, DIMENSION(:) :: Rcoils => NULL() !< Lumped resistance [Ohms] of each coil (negative for Icoils)
  REAL(r8), POINTER, DIMENSION(:) :: coils_dt => NULL() !< Coil currents at start of step for quasi-static calculations
  REAL(r8), POINTER, DIMENSION(:) :: coils_volt => NULL() !< Coil voltages for (valid for Vcoils only)
  REAL(r8), POINTER, DIMENSION(:,:) :: rlimiter_nds => NULL() !< Location of limiter nodes
  REAL(r8), POINTER, DIMENSION(:,:) :: limiter_pts => NULL() !< Location of non-node limiter points (see \ref doc_tokamaker_model_options_lim)
  REAL(r8), POINTER, DIMENSION(:,:) :: bc_lmat => NULL() !< First part of free-boundary BC matrix
  REAL(r8), POINTER, DIMENSION(:,:) :: bc_bmat => NULL() !< Second part of free-boundary BC matrix
  REAL(r8), POINTER, DIMENSION(:,:) :: coil_bounds => NULL() !< Coil current bounds
  REAL(r8), POINTER, DIMENSION(:,:) :: coil_nturns => NULL() !< Number of turns for each coil in each region
  REAL(r8), POINTER, DIMENSION(:,:) :: Lcoils => NULL() !< Coil mutual inductance matrix
  REAL(r8), POINTER, DIMENSION(:,:) :: Lcoils_asym => NULL() !< Lcoils minus the one-directional coil mutuals
  LOGICAL :: free = .FALSE. !< Computing free-boundary equilibrium? (see \ref doc_tokamaker_model_options_bc)
  LOGICAL :: compute_chi = .FALSE. !< Compute toroidal field potential?
  LOGICAL :: plot_step = .TRUE. !< Save solver steps for plotting
  LOGICAL :: plot_final = .TRUE. !< Save solver result for plotting
  LOGICAL :: full_domain = .FALSE. !< Solve across full domain (for Solov'ev test cases)
  LOGICAL :: dipole_mode = .FALSE. !< Include modifications for Dipole geometry (see \ref doc_tokamaker_model_options_dipole)
  LOGICAL :: mirror_mode = .FALSE. !< Include modifications for Mirror/FRC geometry (see \ref doc_tokamaker_model_options_mirror)
  LOGICAL :: save_visit = .TRUE. !< Save information for plotting?
  CHARACTER(LEN=OFT_PATH_SLEN) :: coil_file = 'none' !< File containing coil definitions
  CHARACTER(LEN=OFT_PATH_SLEN) :: limiter_file = 'none' !< File non-node limiter points (see \ref doc_tokamaker_model_options_lim)
  TYPE(xdmf_plot_file) :: xdmf !< XDMF plotting object
  TYPE(oft_lusolver) :: lu_solver !< \f$ \frac{1}{R} \Delta^* \f$ inverse solver
  TYPE(oft_lusolver) :: lu_solver_dt !< LHS inverse solver with time dependence
  TYPE(oft_gs_solver), POINTER, DIMENSION(:) :: gs_solvers => NULL() !< Solver state for each equilibrium [n_eq]
  TYPE(axi_coil_set), POINTER, DIMENSION(:) :: coils_ext => NULL() !< External coil definitions
  TYPE(coil_region), POINTER, DIMENSION(:) :: coil_regions => NULL() !< Meshed coil regions
  TYPE(oft_1d_real), POINTER, DIMENSION(:) :: dist_coil => NULL() !< Current distribution for each coil (if defined)
  TYPE(cond_region), POINTER, DIMENSION(:) :: cond_regions => NULL() !< Meshed conducting regions
  TYPE(gs_region_info) :: region_info !< Region information for non-continuous conductors
  TYPE(oft_seam), POINTER :: coil_stitch => NULL() !< Coil vector stitching information
  TYPE(oft_map), POINTER :: coil_map => NULL() !< Coil vector map information
  CLASS(oft_vector), POINTER :: coil_vec => NULL() !< Coil vector template
  CLASS(oft_vector), POINTER :: aug_vec => NULL() !< Augmented space (psi + coils) vector template
  CLASS(oft_vector_ptr), POINTER, DIMENSION(:) :: psi_coil => NULL() !< \f$ \psi \f$ for each coil
  CLASS(oft_vector), POINTER :: psi_dt => NULL() !< \f$ \psi \f$ at start of step for quasi-static calculations
  CLASS(oft_matrix), POINTER :: dels => NULL() !< \f$ \frac{1}{R} \Delta^* \f$ matrix
  CLASS(oft_matrix), POINTER :: dels_dt => NULL() !< LHS matrix with time dependence
  CLASS(oft_matrix), POINTER :: dels_full => NULL() !< \f$ \frac{1}{R} \Delta^* \f$ matrix with no BC
  CLASS(oft_matrix), POINTER :: mrop => NULL() !< 1/R-scaled Lagrange FE mass matrix
  CLASS(oft_matrix), POINTER :: mop => NULL() !< Lagrange FE mass matrix
  CLASS(oft_matrix), POINTER :: mop_axis => NULL() !< Lagrange FE mass matrix with Dirichlet BCs on axis
  CLASS(oft_bmesh), POINTER :: mesh => NULL() !< Mesh
  TYPE(oft_scalar_bfem), POINTER :: fe_rep => NULL() !< Lagrange FE representation
  TYPE(oft_ml_fem_type), POINTER :: ML_fe_rep => NULL() !< Multi-level Lagrange FE representation (only top level used)
  TYPE(oft_blag_zerob), POINTER :: zerob_bc => NULL() !< BC object for zeroing boundary nodes
  TYPE(oft_blag_zerogrnd), POINTER :: zerogrnd_bc => NULL() !< BC object for zeroing grounding node(s)
  TYPE(oft_gs_zerob), POINTER :: gs_zerob_bc => NULL() !< BC object for zeroing nodes outside plasma region
CONTAINS
  !> Setup G-S object from FE representation
  PROCEDURE :: setup => gs_setup
  !> Build operators and allocate storage
  PROCEDURE :: init => gs_init
  !> Initialize \f$ \psi \f$ using simple definition
  PROCEDURE :: init_psi => gs_init_psi
  !> Load non-node limiter points
  PROCEDURE :: load_limiters => gs_load_limiters
  !> Check that a non-node limiter point lies within the plasma region
  PROCEDURE :: check_limiter_pt => gs_check_limiter_pt
  !> Solve nonlinear G-S system
  PROCEDURE :: solve => gs_solve
  !> Take one frozen-source step of the nonlinear G-S solve (fixed RHS, all targets applied)
  PROCEDURE :: lin_solve => gs_lin_solve
  !> Solve vacuum field for given \f$ J_{\phi} \f$
  PROCEDURE :: vac_solve => gs_vac_solve
  !> Destory G-S object
  PROCEDURE :: delete => factory_destroy
END TYPE gs_factory
!------------------------------------------------------------------------------
!> Grad-Shafranov equilibrium object
!------------------------------------------------------------------------------
TYPE :: gs_equil
  LOGICAL :: diverted = .FALSE. !< Equilibrium is diverted?
  LOGICAL :: has_plasma = .TRUE. !< Solve with plasma? (otherwise vacuum)
  LOGICAL :: skip_targets = .FALSE. !< Skip toroidal current target in non-linear solve?
  LOGICAL :: prof_failed = .FALSE. !< A flux function update failed (set by the profile, ends @ref gs_solve)
  INTEGER(i4) :: mode = 0 !< F definition mode, sets the meaning of `self%I%fp` (0 -> F', 1 -> F*F')
  INTEGER(i4) :: nx_points = 0 !< Number of X-points in current solution
  INTEGER(i4) :: nregularize = 0 !< Number of regularization terms
  INTEGER(i4) :: isoflux_ntargets = 0 !< Number of isoflux target locations
  INTEGER(i4) :: saddle_ntargets = 0 !< Number of saddle target locations
  INTEGER(i4) :: flux_ntargets = 0 !< Number of \f$ \psi \f$ target locations
  INTEGER(i4) :: mirnov_ntargets = 0 !< Number of Mirnov (B-field) target locations
  INTEGER(i4) :: input_count = 0 !< Number of changes to inputs (targets, constraints, profiles and coil
  !! regularization), must be incremented on each change to discard the history of the nonlinear iteration
  REAL(r8) :: psiscale = 1.d0 !< Solution scale factor for homogeneous equilibria
  REAL(r8) :: psimax = 1.d0 !< Maximum \f$ \psi \f$ value for homogeneous equilibria
  REAL(r8) :: ffp_scale = 1.d0 !< Scale factor for F*F' or F' profile (see mode)
  REAL(r8) :: p_scale = 1.d0 !< Scale factor for P' profile
  REAL(r8) :: dipole_a = 0.d0 !< Anisotropy exponent for dipole pressure profiles
  REAL(r8) :: mirror_n = -1.d0 !< Anisotropy exponent for mirror pressure profiles
  REAL(r8) :: mirror_bturn = 0.d0 !< Turning point for mirror pressure profiles
  REAL(r8) :: mirror_zthroat = 0.d0 !< Mirror peak field point
  REAL(r8) :: Ip_target = -1.d0 !< Toroidal current target
  REAL(r8) :: estore_target = -1.d0 !< Stored energy target
  REAL(r8) :: dflux_target = -1.d99 !< Diamagnetic flux target
  REAL(r8) :: pax_target = -1.d0 !< On-axis pressure target
  REAL(r8) :: Ip_ratio_target = -1.d99 !< Ip ratio target
  REAL(r8) :: R0_target = -1.d0 !< Magnetic axis radial target
  REAL(r8) :: Z0_target = -1.d99 !< Magnetic axis vertical target
  REAL(r8) :: plasma_bounds(2) = [-1.d99,1.d99] !< Boundaing \f$ \psi \f$ values on [LCFS, axis]
  REAL(r8) :: o_point(2) = [-1.d0,1.d99] !< Location of magnetic axis
  REAL(r8) :: lim_point(2) = [-1.d0,1.d99] !< Location of limiting point or active X-point
  REAL(r8) :: x_points(2,max_xpoints) = 0.d0 !< Location of tracked X-points
  REAL(r8) :: x_vecs(2,max_xpoints) = 0.d0 !< Vectors point from X-points to O-point
  REAL(r8) :: x_cut(2) = 0.d0 !< Normal of the second cut at the active X-point, toward the core (zero if none)
  LOGICAL :: x_cut_skipped = .FALSE. !< Second cut skipped (core axis more than 60 degrees from O - X)
  REAL(r8) :: vcontrol_val = 0.d0 !< Amplitude of virtual VSC "current"
  REAL(r8), POINTER, DIMENSION(:) :: coil_reg_targets => NULL() !< Targets for coil regularization terms
  REAL(r8), POINTER, DIMENSION(:) :: coil_currs => NULL() !< Coil currents
  REAL(r8), POINTER, DIMENSION(:,:) :: isoflux_targets => NULL() !< Isoflux target locations
  REAL(r8), POINTER, DIMENSION(:,:) :: saddle_targets => NULL() !< Saddle target locations
  REAL(r8), POINTER, DIMENSION(:,:) :: flux_targets => NULL() !< Flux target locations and values
  REAL(r8), POINTER, DIMENSION(:,:) :: mirnov_targets => NULL() !< Mirnov target locations and values
  REAL(r8), POINTER, DIMENSION(:,:) :: coil_reg_mat => NULL() !< Coil regularization terms
  CLASS(oft_vector), POINTER :: psi => NULL() !< Current \f$ \psi \f$ solution
  CLASS(oft_vector), POINTER :: chi => NULL() !< Toroidal field potential (if computed)
  CLASS(flux_func), POINTER :: I => NULL() !< F*F' flux function
  CLASS(flux_func), POINTER :: P => NULL() !< Pressure flux function
  CLASS(gs_ani_press), POINTER :: P_ani => NULL() !< Anisotropic flux interpolator
  CLASS(flux_func), POINTER :: eta => NULL() !< Resistivity flux function
  CLASS(flux_func), POINTER :: I_NI => NULL() !< Non-inductive F*F' flux function
  CLASS(flux_func), POINTER :: Te => NULL() !< Electron temperature flux function [keV]
  CLASS(flux_func), POINTER :: Ti => NULL() !< Ion temperature flux function [keV]
  CLASS(flux_func), POINTER :: ne => NULL() !< Electron density flux function [m^-3]
  CLASS(flux_func), POINTER :: ni => NULL() !< Ion density flux function [m^-3]
  CLASS(flux_func), POINTER :: Zeff => NULL() !< Effective charge flux function (dimensionless)
  CLASS(flux_func), POINTER :: jphi_fixed => NULL() !< Fixed (non-rescaled) toroidal current density flux function [A/m^2]
  CLASS(gs_torflux_map), POINTER :: torflux => NULL() !< Normalized toroidal flux map (if any profile is on \f$ \hat{\Phi} \f$)
  INTEGER(i4) :: torflux_ierr = 0 !< Last `torflux` update: 0 ok, 1 failed (previous map kept), 2 no closed surfaces
  CLASS(flux_func), POINTER :: jphi_saw => NULL() !< Input sawtooth jphi flux function [A/m^2] (bootstrap profile only)
  TYPE(gs_factory), POINTER :: device => NULL() !< Device/factory object for equilibrium
CONTAINS
  !>
  PROCEDURE :: new => create_eq_from_factory
  !>
  PROCEDURE :: copy => copy_eq
  !>
  PROCEDURE :: fit_isoflux => gs_fit_isoflux
  !> Compute toroidal field potential
  PROCEDURE :: get_chi => gs_get_chi
  !> Compute approximate toroidal current as \f$ \int \Delta^* \psi dA \f$
  PROCEDURE :: itor => gs_itor
  !> Destory G-S object
  PROCEDURE :: delete => equil_destroy
END TYPE gs_equil
!------------------------------------------------------------------------------
!> Pointer to a Grad-Shafranov equilibrium object, for lists of equilibria
!------------------------------------------------------------------------------
TYPE :: gs_eq_ptr
  TYPE(gs_equil), POINTER :: eq => NULL() !< Equilibrium object
END TYPE gs_eq_ptr
!------------------------------------------------------------------------------
!> Interpolate G-S profiles at a specific point in space
!------------------------------------------------------------------------------
type, extends(bfem_interp) :: gs_prof_interp
  INTEGER(i4) :: mode = 0 !< Needs docs
  class(gs_equil), pointer :: equil => NULL() !< Field for interpolation
  type(oft_lag_brinterp), pointer :: psi_eval => NULL() !< Needs docs
  type(oft_lag_bginterp), pointer :: psi_geval => NULL() !< Needs docs
contains
  !> Needs docs
  procedure :: setup => gs_prof_interp_setup
  !> Needs docs
  procedure :: delete => gs_prof_interp_delete
  !> Evaluate field
  procedure :: interp => gs_prof_interp_apply
end type gs_prof_interp
!------------------------------------------------------------------------------
!> Interpolate magnetic field for a G-S solution
!------------------------------------------------------------------------------
type, extends(gs_prof_interp) :: gs_b_interp
  LOGICAL :: normalized = .FALSE.
  LOGICAL :: trace_layout = .FALSE. !< Return \f$ [B_R, B_Z, |B|] \f$ instead of \f$ [B_R, B_{\phi}, B_Z] \f$, for
  !! field-line tracing in pseudo-time with \f$ B \f$ as the velocity (the third component then gives the
  !! length along the field line)
contains
  !> Evaluate magnetic field
  procedure :: interp => gs_b_interp_apply
end type gs_b_interp
!------------------------------------------------------------------------------
!> Interpolate magnetic field for a G-S solution
!------------------------------------------------------------------------------
type, extends(gs_prof_interp) :: gs_j_interp
  type(oft_lag_brinterp) :: bcross_kappa_fun
contains
  !> Needs docs
  procedure :: setup => gs_j_interp_setup
  !> Needs docs
  procedure :: delete => gs_j_interp_delete
  !> Evaluate magnetic field
  procedure :: interp => gs_j_interp_apply
end type gs_j_interp
!------------------------------------------------------------------------------
!> Interpolate magnetic field for a G-S solution
!------------------------------------------------------------------------------
type, extends(bfem_interp) :: gs_curvature_interp
  type(oft_lag_brinterp), pointer :: Br_eval => NULL() !< Needs docs
  type(oft_lag_bginterp), pointer :: Br_geval => NULL() !< Needs docs
  type(oft_lag_brinterp), pointer :: Bt_eval => NULL() !< Needs docs
  type(oft_lag_bginterp), pointer :: Bt_geval => NULL() !< Needs docs
  type(oft_lag_brinterp), pointer :: Bz_eval => NULL() !< Needs docs
  type(oft_lag_bginterp), pointer :: Bz_geval => NULL() !< Needs docs
contains
  !> Evaluate magnetic field
  procedure :: interp => gs_curvature_apply
end type gs_curvature_interp
!------------------------------------------------------------------------------
!> Need docs
!------------------------------------------------------------------------------
type, extends(cylinv_interp) :: gsinv_interp
  LOGICAL :: compute_geom = .FALSE. !< Needs docs
  LOGICAL :: compute_fsa = .FALSE. !< Compute additional flux surface averages (see @ref gsinv_apply)
  real(8) :: f_surf = 0.d0 !< \f$ F = R B_{\phi} \f$ on the surface being traced (required if `compute_fsa`)
  real(8), pointer, dimension(:) :: uvals => NULL() !< Needs docs
  class(oft_vector), pointer :: u => NULL() !< Field for interpolation
  class(oft_scalar_bfem), pointer :: lag_rep => NULL() !< Lagrange FE representation
contains
  !> Needs docs
  procedure :: setup => gsinv_setup
  !> Evaluate field
  procedure :: interp => gsinv_apply
  !> Needs docs
  procedure :: delete => gsinv_destroy
end type gsinv_interp
!---
abstract interface
  !------------------------------------------------------------------------------
  !> Destroy flux function object and free associated memory
  !------------------------------------------------------------------------------
  subroutine flux_func_delete(self)
    import flux_func
    class(flux_func), intent(inout) :: self
  end subroutine flux_func_delete
  !------------------------------------------------------------------------------
  !> Create a copy of a flux function object
  !------------------------------------------------------------------------------
  subroutine flux_func_copy(self,new)
    import flux_func
    class(flux_func), intent(inout) :: self
    class(flux_func), pointer, intent(inout) :: new
  end subroutine flux_func_copy
  !------------------------------------------------------------------------------
  !> Evaluate flux function at given value of \f$ \psi \f$
  !------------------------------------------------------------------------------
  function flux_func_eval(self,psi) result(b)
    import flux_func, r8
    class(flux_func), intent(inout) :: self
    real(r8), intent(in) :: psi
    real(r8) :: b
  end function flux_func_eval
  !------------------------------------------------------------------------------
  !> Update flux function with new equilibrium state
  !------------------------------------------------------------------------------
  subroutine flux_func_update(self,gseq)
    import flux_func, gs_equil
    class(flux_func), intent(inout) :: self
    class(gs_equil), intent(inout) :: gseq
  end subroutine flux_func_update
  !------------------------------------------------------------------------------
  !> Set the value of free flux function parametrizing coefficients
  !------------------------------------------------------------------------------
  function flux_cofs_set(self,c) result(ierr)
    import flux_func, r8, i4
    class(flux_func), intent(inout) :: self
    real(r8), intent(in) :: c(:)
    integer(i4) :: ierr
  end function flux_cofs_set
  !------------------------------------------------------------------------------
  !> Get the value of free flux function parametrizing coefficients
  !------------------------------------------------------------------------------
  subroutine flux_cofs_get(self,c)
    import flux_func, r8
    class(flux_func), intent(inout) :: self
    real(r8), intent(out) :: c(:)
  end subroutine flux_cofs_get
  !------------------------------------------------------------------------------
  !> Save flux function to HDF5 file
  !------------------------------------------------------------------------------
  subroutine flux_save_hdf5(self,filename,path,handle)
    import flux_func, hdf5_file
    class(flux_func), intent(inout) :: self
    character(LEN=*), intent(in) :: filename
    character(LEN=*), intent(in) :: path
    TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open handle for `filename` (optional)
  end subroutine flux_save_hdf5
  !------------------------------------------------------------------------------
  !> Save flux function to text file
  !!
  !! @note This may not capture all state information, but is intended for
  !! initial creation of flux functions.
  !------------------------------------------------------------------------------
  subroutine flux_save_txt(self,io_unit)
    import flux_func
    class(flux_func), intent(inout) :: self
    integer, intent(in) :: io_unit
  end subroutine flux_save_txt
  !------------------------------------------------------------------------------
  !> Load flux function from HDF5 file
  !------------------------------------------------------------------------------
  subroutine flux_load_hdf5(self,filename,path,success,handle)
    import flux_func, hdf5_file
    class(flux_func), intent(inout) :: self
    character(LEN=*), intent(in) :: filename
    character(LEN=*), intent(in) :: path
    logical, intent(out) :: success
    TYPE(hdf5_file), OPTIONAL, INTENT(in) :: handle !< Open handle for `filename` (optional)
  end subroutine flux_load_hdf5
  !------------------------------------------------------------------------------
  !> Load flux function from text file
  !------------------------------------------------------------------------------
  subroutine flux_load_txt(self,io_unit)
    import flux_func
    class(flux_func), intent(inout) :: self
    integer, intent(in) :: io_unit
  end subroutine flux_load_txt
  !------------------------------------------------------------------------------
  !> Create a copy of an anisotropic pressure object
  !------------------------------------------------------------------------------
  subroutine ani_press_copy(self,new,new_gs)
    import gs_ani_press, gs_equil
    class(gs_ani_press), intent(inout) :: self
    class(gs_ani_press), pointer, intent(inout) :: new
    class(gs_equil), target, intent(inout) :: new_gs
  end subroutine ani_press_copy
  !------------------------------------------------------------------------------
  !> Update anisotropic pressure object with new equilibrium state
  !------------------------------------------------------------------------------
  subroutine ani_press_update(self,gseq)
    import gs_ani_press, gs_equil
    class(gs_ani_press), intent(inout) :: self
    class(gs_equil), intent(inout) :: gseq
  end subroutine ani_press_update
  !------------------------------------------------------------------------------
  !> Copy toroidal flux map into equilibrium `new_gs` and attach its profiles to the copy
  !------------------------------------------------------------------------------
  SUBROUTINE torflux_map_copy(self,new_gs)
    IMPORT gs_torflux_map, gs_equil
    CLASS(gs_torflux_map), INTENT(inout) :: self
    CLASS(gs_equil), INTENT(inout) :: new_gs
  END SUBROUTINE torflux_map_copy
  !------------------------------------------------------------------------------
  !> Update toroidal flux map with new equilibrium state
  !------------------------------------------------------------------------------
  SUBROUTINE torflux_map_update(self,gseq)
    IMPORT gs_torflux_map, gs_equil
    CLASS(gs_torflux_map), INTENT(inout) :: self
    CLASS(gs_equil), INTENT(inout) :: gseq
  END SUBROUTINE torflux_map_update
  !------------------------------------------------------------------------------
  !> Destroy toroidal flux map and free associated memory
  !------------------------------------------------------------------------------
  SUBROUTINE torflux_map_delete(self)
    IMPORT gs_torflux_map
    CLASS(gs_torflux_map), INTENT(inout) :: self
  END SUBROUTINE torflux_map_delete
end interface
INTERFACE
  !> q, `ravgs`, `fsa_avgs`, `shape_geo` and the LCFS outputs of @ref gs_get_qprof from the contour quadrature
  !! (see grad_shaf_contour.F90)
  MODULE SUBROUTINE gs_qprof_contour(gseq,nr,psi_q,prof,ravgs,fsa_avgs,shape_geo,done,dl,rbounds,zbounds)
    CLASS(gs_equil), INTENT(inout) :: gseq !< G-S object
    INTEGER(i4), INTENT(in) :: nr !< Number of flux surfaces
    REAL(r8), INTENT(in) :: psi_q(nr) !< Locations in normalized flux
    REAL(r8), INTENT(out) :: prof(nr) !< q at each location
    REAL(r8), OPTIONAL, INTENT(out) :: ravgs(nr,4) !< <R>, <1/R>, <1/R^2>, dV/dPsi
    REAL(r8), OPTIONAL, INTENT(out) :: fsa_avgs(nr,4) !< <|grad(psi)|>, <|grad(psi)|^2>, <B_p^2>, <1/B^2>
    REAL(r8), OPTIONAL, INTENT(out) :: shape_geo(nr,6) !< R_min, R_max, Z_min, Z_max, R(Z_min), R(Z_max)
    LOGICAL, INTENT(out) :: done(nr) !< Surfaces evaluated (the others are left for the tracer)
    REAL(r8), OPTIONAL, INTENT(out) :: dl !< Length of surface 1 (if `done(1)`)
    REAL(r8), OPTIONAL, INTENT(out) :: rbounds(2,2) !< (R,Z) at minimum and maximum R of surface 1
    REAL(r8), OPTIONAL, INTENT(out) :: zbounds(2,2) !< (R,Z) at minimum and maximum Z of surface 1
  END SUBROUTINE gs_qprof_contour
  !> @ref gs_trace_surf from the contour quadrature (see grad_shaf_contour.F90); `npoints=-1` if not available
  MODULE SUBROUTINE gs_trace_surf_contour(gseq,psi_in,points,npoints)
    CLASS(gs_equil), INTENT(inout) :: gseq !< G-S object
    REAL(r8), INTENT(in) :: psi_in !< Surface location in normalized flux
    REAL(r8), POINTER, DIMENSION(:,:), INTENT(out) :: points !< Surface points [2,npoints]
    INTEGER(i4), INTENT(out) :: npoints !< Number of points
  END SUBROUTINE gs_trace_surf_contour
END INTERFACE
!---Encapsulation for external function call parameters
TYPE, PRIVATE :: opt_targets
  integer(i4) :: cell = 0
  integer(i4) :: ind = 0
  integer(i4) :: ed = 0
  real(r8) :: pt(2) = [0.d0,0.d0]
  real(r8) :: vec(2) = [0.d0,0.d0]
  real(r8) :: psi = 0.d0
  real(r8) :: delta = 0.d0
  real(r8) :: kappa = 0.d0
  type(oft_lag_brinterp), pointer :: psi_eval => NULL()
  type(oft_lag_bginterp), pointer :: psi_geval => NULL()
  type(oft_lag_bg2interp), pointer :: psi_g2eval => NULL()
  TYPE(gs_factory), POINTER :: device => NULL()
  ! TYPE(gs_equil), POINTER :: equil => NULL()
END TYPE
TYPE(opt_targets) :: active_targets !< Active target values/ptrs for external function calls
!$omp threadprivate(active_targets)
real(r8), PARAMETER :: gs_epsilon = 1.d-12 !< Epsilon used for radial coordinate
real(r8) :: qp_int_tol = 1.d-12
contains
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
function dummy_fpp(self,psi) result(b)
class(flux_func), intent(inout) :: self
real(r8), intent(in) :: psi
real(r8) :: b
b=0.d0
end function dummy_fpp
!------------------------------------------------------------------------------
!> Profile coordinate: normalized poloidal flux (overridden by profiles on toroidal flux)
!------------------------------------------------------------------------------
FUNCTION flux_func_coord(self) RESULT(coord)
CLASS(flux_func), INTENT(in) :: self
INTEGER(i4) :: coord
coord=0
END FUNCTION flux_func_coord
!------------------------------------------------------------------------------
!> Flux values where the profile's derivative may change slope, used as extra samples when locating the
!! extrema of the profile (none by default: the profile is treated as smooth)
!------------------------------------------------------------------------------
SUBROUTINE flux_func_knots(self,psi)
CLASS(flux_func), INTENT(inout) :: self
REAL(r8), ALLOCATABLE, INTENT(out) :: psi(:) !< Knot locations in \f$ \psi \f$
ALLOCATE(psi(0))
END SUBROUTINE flux_func_knots
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_setup(self,ML_lag_2d)
class(gs_factory), intent(inout) :: self !< G-S object
class(oft_ml_fem_type), target, intent(inout) :: ML_lag_2d
SELECT TYPE(this=>ML_lag_2d%current_level)
  CLASS IS(oft_scalar_bfem)
    self%ML_fe_rep=>ML_lag_2d
    self%fe_rep=>this
  CLASS DEFAULT
    CALL oft_abort("Invalid FE space","gs_setup",__FILE__)
END SELECT
self%mesh=>self%fe_rep%mesh
ALLOCATE(self%zerob_bc)
self%zerob_bc%ML_lag_rep=>self%ML_fe_rep
ALLOCATE(self%zerogrnd_bc)
self%zerogrnd_bc%ML_lag_rep=>self%ML_fe_rep
ALLOCATE(self%gs_solvers(self%n_eq))
end subroutine gs_setup
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_load_limiters(self)
class(gs_factory), intent(inout) :: self !< G-S object
!---
INTEGER(4) :: i,io_unit,iostat
IF(TRIM(self%limiter_file)=='none')RETURN
IF(oft_debug_print(1))WRITE(*,'(2A)')oft_indent,'Loading limiters'
OPEN(NEWUNIT=io_unit,FILE=TRIM(self%limiter_file))
READ(io_unit,*)self%nlimiter_pts
ALLOCATE(self%limiter_pts(2,self%nlimiter_pts))
DO i=1,self%nlimiter_pts
  READ(io_unit,*,IOSTAT=iostat)self%limiter_pts(:,i)
  IF(iostat<0)CALL oft_abort('EOF reached while reading limiter points', &
    'gs_load_limiters',__FILE__)
END DO
CLOSE(io_unit)
!---
IF(oft_debug_print(1))WRITE(*,'(2A,2X,I4,A)')oft_indent,'Found ', &
  self%nlimiter_pts,' limiter points'
end subroutine gs_load_limiters
!------------------------------------------------------------------------------
!> Check that a non-node limiter point lies within the plasma region (region 1)
!!
!! A point on the edge of a plasma cell is accepted (to round-off), even when the
!! cell search returns the neighboring cell of another region.
!!
!! @result 0 if the point is in the plasma region, 1 if it is outside the mesh,
!! or 2 if it is in the mesh but outside the plasma region
!------------------------------------------------------------------------------
FUNCTION gs_check_limiter_pt(self,pt) RESULT(status)
CLASS(gs_factory), INTENT(in) :: self !< G-S object
REAL(r8), INTENT(in) :: pt(2) !< Point location (R,Z)
INTEGER(i4) :: status
INTEGER(i4) :: j,k,cell
REAL(r8) :: f(3),pt3(3)
REAL(r8), PARAMETER :: tol=1.d-8 ! Same barycentric tolerance as limiter search in gs_update_bounds
CLASS(oft_bmesh), POINTER :: smesh
smesh=>self%fe_rep%mesh
cell=0
CALL bmesh_findcell(smesh,cell,pt,f)
IF((cell==0).OR.(MAXVAL(f)>1.d0+tol).OR.(MINVAL(f)<-tol))THEN
  status=1
  RETURN
END IF
status=0
IF(smesh%reg(cell)==1)RETURN
!---A point on the edge of a plasma cell may be found in the neighboring cell
pt3=[pt(1),pt(2),0.d0]
DO j=1,3
  DO k=smesh%kpc(smesh%lc(j,cell)),smesh%kpc(smesh%lc(j,cell)+1)-1
    IF(smesh%reg(smesh%lpc(k))/=1)CYCLE
    CALL smesh%phys2log(smesh%lpc(k),pt3,f)
    IF(MINVAL(f)>-tol)RETURN
  END DO
END DO
status=2
END FUNCTION gs_check_limiter_pt
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_setup_walls(self,skip_load,make_plot)
class(gs_factory), intent(inout) :: self !< G-S object
logical, optional, intent(in) :: skip_load,make_plot
INTEGER(4) :: i,j,k,l,m,nphi_3d,cell,nlim_tmp
INTEGER(4), ALLOCATABLE :: eflag(:),j_lag(:),emark(:,:),pmark(:),regmark(:)
REAL(8) :: f(3),rcenter(2),vol,gop(3,3),pt(3)
REAL(8), ALLOCATABLE :: eigs(:)
LOGICAL :: file_exists,do_load,do_plot,rst_open
TYPE(hdf5_file) :: rst_fh
CHARACTER(LEN=2) :: num_str,num_str2
CLASS(oft_bmesh), POINTER :: smesh
do_load=.TRUE.
do_plot=.TRUE.
IF(PRESENT(skip_load))do_load=skip_load
IF(PRESENT(make_plot))do_plot=make_plot
!---
IF(oft_debug_print(2))THEN
  WRITE(*,'(2A)')oft_indent,'Setup internal regions:'
  CALL oft_increase_indent
END IF
!---
smesh=>self%fe_rep%mesh
ALLOCATE(pmark(smesh%np))
pmark=0
DO i=1,smesh%np
  IF(smesh%bp(i))CYCLE
  pmark(i)=smesh%reg(smesh%lpc(smesh%kpc(i)))
  DO j=smesh%kpc(i),smesh%kpc(i+1)-1
    IF(pmark(i)/=smesh%reg(smesh%lpc(j)))THEN
      pmark(i)=-1
      EXIT
    END IF
  END DO
END DO
!---
DO i=1,self%ncoil_regs
  self%coil_regions(i)%nc=0
  DO j=1,smesh%nc
    IF(smesh%reg(j)==self%coil_regions(i)%id)self%coil_regions(i)%nc=self%coil_regions(i)%nc+1
  END DO
  IF(self%coil_regions(i)%nc==0)CYCLE
  ALLOCATE(self%coil_regions(i)%lc(self%coil_regions(i)%nc))
  self%coil_regions(i)%nc=0
  self%coil_regions(i)%lc=0
  self%coil_regions(i)%area=0.d0
  f=1.d0/3.d0
  DO j=1,smesh%nc
    IF(smesh%reg(j)==self%coil_regions(i)%id)THEN
      self%coil_regions(i)%nc=self%coil_regions(i)%nc+1
      self%coil_regions(i)%lc(self%coil_regions(i)%nc)=j
      CALL smesh%jacobian(j,f,gop,vol)
      self%coil_regions(i)%area=self%coil_regions(i)%area+vol
    END IF
  END DO
END DO
!---
nphi_3d=0
IF(do_load)THEN
  IF(oft_file_exist('wall_eig.rst'))THEN
    CALL hdf5_open_file(rst_fh,'wall_eig.rst',readonly=.TRUE.,success=rst_open)
    IF(rst_open)THEN
      IF(hdf5_field_exist('wall_eig.rst','ngrid_3d',handle=rst_fh))THEN
        CALL hdf5_read(vol,'wall_eig.rst','ngrid_3d',handle=rst_fh)
        nphi_3d=INT(vol,4)
      END IF
      CALL hdf5_close_file(rst_fh)
    END IF
  END IF
END IF
self%ncond_eigs=0
DO i=1,self%ncond_regs
  !---
  self%cond_regions(i)%nc=0
  DO j=1,smesh%nc
    IF(smesh%reg(j)==self%cond_regions(i)%id)self%cond_regions(i)%nc=self%cond_regions(i)%nc+1
  END DO
  IF(self%cond_regions(i)%nc==0)CYCLE
  !---
  IF(oft_debug_print(2))THEN
    WRITE(*,'(2A,I8,A)')oft_indent,'Found ',self%cond_regions(i)%nc,' conductor cells'
    WRITE(*,'(2A,2ES11.3)')oft_indent,'Rcenter = ',rcenter
    WRITE(*,*)
  END IF
END DO
ALLOCATE(self%cond_weights(self%ncond_eigs))
self%cond_weights=0.d0
!---Setup limiters
ALLOCATE(regmark(smesh%nreg))
regmark=1
IF(self%dipole_mode)THEN
  DO i=1,self%ncond_regs
    IF(self%cond_regions(i)%inner_limiter)regmark(self%cond_regions(i)%id)=-1
  END DO
END IF
ALLOCATE(eflag(self%fe_rep%ne),j_lag(self%fe_rep%nce))
eflag=0
! DO j=1,self%ncond_regs
!   IF(self%cond_regions(j)%limiter)THEN
!     DO k=1,self%cond_regions(j)%nc_quad
!       DO m=1,4
!         i=self%cond_regions(j)%lc(m,k)
!         CALL self%fe_rep%ncdofs(i,j_lag)
!         DO l=1,self%fe_rep%nce
!           eflag(j_lag(l))=1
!         END DO
!       END DO
!     END DO
!   END IF
! END DO
!---Add nodes on boundary of region 1
ALLOCATE(emark(2,self%fe_rep%ne))
emark=0
DO i=1,smesh%nc
  IF(MAXVAL(ABS(smesh%r(2,smesh%lc(:,i))))>self%lim_zmax)CYCLE
  CALL self%fe_rep%ncdofs(i,j_lag)
  IF(smesh%reg(i)==1)THEN
    emark(1,j_lag)=1
  ELSE
    emark(2,j_lag)=regmark(smesh%reg(i))
  END IF
END DO
DO i=1,self%fe_rep%ne
  IF(emark(1,i)==1.AND.ABS(emark(2,i))==1)eflag(i)=emark(2,i)
  IF(emark(1,i)==1.AND.self%fe_rep%be(i))eflag(i)=1
END DO
DEALLOCATE(emark)
!---No mesh-based limiters in mirror mode, limiting is set only by non-node limiter points
!---("limiter_file" or "tokamaker_set_limiter_pts"), at least one is required (see gs_update_bounds)
IF(self%mirror_mode)eflag=0
!---
self%nlimiter_nds=SUM(ABS(eflag))
nlim_tmp=self%nlimiter_nds
ALLOCATE(self%limiter_nds(self%nlimiter_nds),self%rlimiter_nds(2,self%nlimiter_nds))
self%nlimiter_nds=0
self%ninner_limiter_nds=0
DO i=1,self%fe_rep%ne
  IF(eflag(i)==1)THEN
    self%nlimiter_nds=self%nlimiter_nds+1
    self%limiter_nds(self%nlimiter_nds)=i
  ELSE IF(eflag(i)==-1)THEN
    self%ninner_limiter_nds=self%ninner_limiter_nds+1
    self%limiter_nds(nlim_tmp+1-self%ninner_limiter_nds)=i
  END IF
END DO
!
DO i=1,self%nlimiter_nds+self%ninner_limiter_nds
  ! Get position
  cell=self%fe_rep%lec(self%fe_rep%kec(self%limiter_nds(i)))
  CALL self%fe_rep%ncdofs(cell,j_lag)
  DO l=1,self%fe_rep%nce
    IF(j_lag(l)==self%limiter_nds(i))EXIT
  END DO
  IF(l>self%fe_rep%nce)CALL oft_abort("BAD", "gs_setup_walls", __FILE__)
  CALL oft_blag_npos(self%fe_rep,cell,l,f)
  pt=smesh%log2phys(cell,f)
  self%rlimiter_nds(:,i)=pt(1:2)
END DO
DEALLOCATE(eflag,j_lag)
IF(oft_debug_print(2))THEN!.AND.((self%ncoil_regs>0).OR.(self%ncond_regs>0)))THEN
  WRITE(*,'(2A,I8,A)')oft_indent,'Found ',self%nlimiter_nds,' material limiter nodes'
  IF(self%dipole_mode)WRITE(*,'(2A,I8,A)')oft_indent,'Found ',self%ninner_limiter_nds,' inner limiter nodes'
  WRITE(*,*)
END IF
!---Mark non-continuous regions
CALL set_noncontinuous
!---
IF(oft_debug_print(2))CALL oft_decrease_indent
contains
!
subroutine set_noncontinuous
integer(4) :: i,m,jr,jc
integer(4), allocatable, dimension(:) :: j
self%region_info%nnonaxi=0
DO jr=1,self%ncond_regs
    IF(self%cond_regions(jr)%continuous)CYCLE
    self%region_info%nnonaxi=self%region_info%nnonaxi+1
END DO
ALLOCATE(self%region_info%reg_map(smesh%nreg))
self%region_info%reg_map=0
IF(self%region_info%nnonaxi>0)THEN
  ALLOCATE(self%region_info%node_mark(smesh%nreg,self%fe_rep%ne+1))
  self%region_info%node_mark=0
  allocate(j(self%fe_rep%nce))
  DO i=1,self%fe_rep%mesh%nc
      call self%fe_rep%ncdofs(i,j)
      DO jc=1,self%fe_rep%nce
          IF(self%region_info%node_mark(smesh%reg(i),j(jc))/=0)CYCLE
          self%region_info%node_mark(smesh%reg(i),self%fe_rep%ne+1)=self%region_info%node_mark(smesh%reg(i),self%fe_rep%ne+1)+1
          self%region_info%node_mark(smesh%reg(i),j(jc))=self%region_info%node_mark(smesh%reg(i),self%fe_rep%ne+1)
      END DO
  END DO
  deallocate(j)
  ALLOCATE(self%region_info%noaxi_nodes(self%region_info%nnonaxi))
  self%region_info%block_max=0
  m=0
  DO jr=1,self%ncond_regs
      IF(self%cond_regions(jr)%continuous)CYCLE
      i=self%cond_regions(jr)%id
      m=m+1
      self%region_info%reg_map(i)=m
      self%region_info%noaxi_nodes(m)%n=self%region_info%node_mark(i,self%fe_rep%ne+1)
      ALLOCATE(self%region_info%noaxi_nodes(m)%v(self%region_info%noaxi_nodes(m)%n))
      self%region_info%noaxi_nodes(m)%v=0
      DO jc=1,self%fe_rep%ne
          IF(self%region_info%node_mark(i,jc)>0)self%region_info%noaxi_nodes(m)%v(self%region_info%node_mark(i,jc)) = jc
      END DO
      self%region_info%block_max=MAX(self%region_info%block_max,self%region_info%noaxi_nodes(m)%n)
  END DO
END IF
end subroutine set_noncontinuous
end subroutine gs_setup_walls
!------------------------------------------------------------------------------
!> Initialize Grad-Shafranov object by computing operators and allocating storage
!------------------------------------------------------------------------------
subroutine gs_init(self)
class(gs_factory), intent(inout) :: self !< G-S object
type(oft_native_cg_eigsolver) :: eigsolver
class(oft_vector), pointer :: tmp_vec,tmp_vec2
integer(4), pointer, dimension(:) :: cdofs
real(r8), pointer, dimension(:) :: psi_vals
type(oft_lag_brinterp) :: psi_eval
integer(4) :: i,j,k,mind,nCon,ierr
integer(4), allocatable :: cells(:)
real(r8) :: itor,curr,f(3),goptmp(3,4),pol_val(1),v,pt(2),theta
real(r8), allocatable :: err_mat(:,:),rhs(:),err_inv(:,:),currs(:)
character(LEN=3) :: coil_tag
character(LEN=2) :: cond_tag,eig_tag
type(seam_list), pointer, dimension(:) :: stitch_tmp
type(map_list), pointer, dimension(:) :: map_tmp
CLASS(oft_bmesh), POINTER :: smesh
smesh=>self%fe_rep%mesh
!---Get Vector
self%rmax=-1.d0 !MAXVAL(smesh%r(1,:))
DO i=1,smesh%nc
  IF(smesh%reg(i)/=1)CYCLE
  DO j=1,3
    self%rmax=MAX(self%rmax,smesh%r(1,smesh%lc(j,i)))
  END DO
END DO
!---Build operators
IF(.NOT.ASSOCIATED(self%ignore_rmask))THEN
  ALLOCATE(self%ignore_rmask(smesh%nreg))
  self%ignore_rmask=.FALSE.
END IF
IF(.NOT.ASSOCIATED(self%dels))THEN
  IF(self%free)THEN
    CALL compute_bcmat(self)
    CALL build_dels(self%dels,self,"free")
  ELSE
    CALL build_dels(self%dels,self,"zerob")
  END IF
END IF
IF(.NOT.ASSOCIATED(self%mrop))CALL build_mrop(self%fe_rep,self%mrop,"none")
IF(.NOT.ASSOCIATED(self%mop))CALL oft_blag_getmop(self%fe_rep,self%mop)
!---Setup boundary conditions
ALLOCATE(self%gs_zerob_bc)
self%gs_zerob_bc%fe_rep=>self%fe_rep
ALLOCATE(self%gs_zerob_bc%node_flag(self%fe_rep%ne),cdofs(self%fe_rep%nce))
IF(.NOT.ASSOCIATED(self%saddle_rmask))THEN
  ALLOCATE(self%saddle_rmask(smesh%nreg))
  self%saddle_rmask=.TRUE.
  self%saddle_rmask(1)=.FALSE.
END IF
ALLOCATE(self%saddle_cmask(smesh%nc),self%saddle_pmask(smesh%np))
self%spatial_bounds(:,1)=[1.d99,-1.d99]
self%spatial_bounds(:,2)=[1.d99,-1.d99]
self%gs_zerob_bc%node_flag=self%fe_rep%be
self%saddle_pmask=.TRUE.
self%saddle_cmask=.TRUE.
DO i=1,smesh%nc
  IF(smesh%reg(i)>1)THEN
    CALL self%fe_rep%ncdofs(i,cdofs)
    DO j=1,self%fe_rep%nce
      self%gs_zerob_bc%node_flag(cdofs(j))=.TRUE.
    END DO
    IF(.NOT.self%saddle_rmask(smesh%reg(i)))THEN
      self%saddle_cmask(i)=.FALSE.
      DO j=1,3
        self%saddle_pmask(smesh%lc(j,i))=.FALSE.
      END DO
    END IF
  ELSE
    self%saddle_cmask(i)=.FALSE.
    DO j=1,3
      self%saddle_pmask(smesh%lc(j,i))=.FALSE.
      self%spatial_bounds(1,1)=MIN(self%spatial_bounds(1,1),smesh%r(1,smesh%lc(j,i)))
      self%spatial_bounds(2,1)=MAX(self%spatial_bounds(2,1),smesh%r(1,smesh%lc(j,i)))
      self%spatial_bounds(1,2)=MIN(self%spatial_bounds(1,2),smesh%r(2,smesh%lc(j,i)))
      self%spatial_bounds(2,2)=MAX(self%spatial_bounds(2,2),smesh%r(2,smesh%lc(j,i)))
    END DO
  END IF
END DO
DEALLOCATE(cdofs)
!
DO i=1,smesh%np
  IF(self%saddle_pmask(i))CYCLE
  DO j=smesh%kpc(i),smesh%kpc(i+1)-1
    self%saddle_cmask(smesh%lpc(j))=.FALSE.
  END DO
END DO
self%saddle_pmask=.FALSE.
DO i=1,smesh%nc
  IF(self%saddle_cmask(i))self%saddle_pmask(smesh%lc(:,i))=.TRUE.
END DO
self%saddle_pmask=self%saddle_pmask.OR.smesh%bp
CALL get_limiter
self%lim_area=0.d0
DO i=1,smesh%nc
  IF(smesh%reg(i)==1)self%lim_area=self%lim_area+smesh%ca(i)
END DO
self%plasma_hrms=SQRT(SQRT(SUM(smesh%ca**2,MASK=(smesh%reg==1))/REAL(MAX(1,COUNT(smesh%reg==1)),8)))
!
NULLIFY(tmp_vec,psi_vals)
CALL self%fe_rep%vec_create(tmp_vec)
!---Compute coil fields
IF(self%ncoils==0)THEN
  self%ncoils=self%ncoil_regs+self%ncoils_ext
  ALLOCATE(self%coil_nturns(smesh%nreg+self%ncoils_ext,self%ncoils))
  ALLOCATE(self%coil_vcont(self%ncoils))
  self%coil_nturns=0.d0
  self%coil_vcont=0.d0
  DO i=1,self%ncoil_regs
    self%coil_nturns(self%coil_regions(i)%id,i)=1.d0
  END DO
  DO i=1,self%ncoils_ext
    self%coil_nturns(smesh%nreg+i,self%ncoil_regs+i)=1.d0
    ! self%coil_currs(self%ncoil_regs+i)=self%coils_ext(i)%curr
  END DO
ELSE
  DO i=1,self%ncoil_regs
    self%coil_nturns(self%coil_regions(i)%id,:) = &
      self%coil_nturns(self%coil_regions(i)%id,:)/self%coil_regions(i)%area ! Normalize turns by coil area
  END DO
END IF
ALLOCATE(self%psi_coil(self%ncoils),self%Lcoils(self%ncoils,self%ncoils),self%dist_coil(self%ncoils))
ALLOCATE(self%Lcoils_asym(self%ncoils,self%ncoils))
ALLOCATE(self%Rcoils(self%ncoils+1),self%coils_dt(self%ncoils+1),self%coils_volt(self%ncoils+1))
self%Rcoils=-1.d0
self%coils_dt=0.d0
self%coils_volt=0.d0
self%Lcoils=0.d0
self%Lcoils_asym=0.d0
DO i=1,self%ncoils
  NULLIFY(self%dist_coil(i)%v)
  CALL self%fe_rep%vec_create(self%psi_coil(i)%f)
  CALL gs_coil_source(self,i,tmp_vec)
  CALL self%zerob_bc%apply(tmp_vec)
  CALL gs_vacuum_solve(self,self%psi_coil(i)%f,tmp_vec)
  CALL self%psi_coil(i)%f%get_local(psi_vals)
  WRITE(coil_tag,'(I3.3)')i
  IF(self%save_visit)CALL smesh%save_vertex_scalar(psi_vals,self%xdmf,'Psi_coil'//coil_tag)
END DO
DO i=1,self%ncoils
  DO j=i,self%ncoils
    CALL gs_coil_mutual_pair(self,i,j)
  END DO
END DO
CALL tmp_vec%delete()
DEALLOCATE(tmp_vec)
!---Create coil vector
IF(self%ncoils>0)THEN
  ALLOCATE(self%coil_stitch,self%coil_map)
  CALL create_local_stitch(self%coil_stitch,self%coil_map,self%ncoils+1)
  ALLOCATE(stitch_tmp(1),map_tmp(1))
  stitch_tmp(1)%s=>self%coil_stitch
  map_tmp(1)%m=>self%coil_map
  CALL create_vector(self%coil_vec,stitch_tmp,map_tmp)
  DEALLOCATE(stitch_tmp,map_tmp)
  !---Create augmented vector
  ALLOCATE(stitch_tmp(2),map_tmp(2))
  stitch_tmp(1)%s=>self%fe_rep%linkage
  map_tmp(1)%m=>self%fe_rep%map
  stitch_tmp(2)%s=>self%coil_stitch
  map_tmp(2)%m=>self%coil_map
  CALL create_vector(self%aug_vec,stitch_tmp,map_tmp)
  DEALLOCATE(stitch_tmp,map_tmp)
END IF
contains
!
subroutine get_limiter()
integer(4) :: i,ii,istart,iloop,j,k,l,orient(2),nmax
integer(4), allocatable :: tmp_ptr(:)
real(8) :: val
logical, allocatable :: eflag(:)
allocate(eflag(smesh%ne))
eflag=.FALSE.
DO i=1,smesh%nc
  IF(smesh%reg(i)/=1)CYCLE
  DO j=1,3
    IF(smesh%lcc(j,i)==0)THEN
      eflag(ABS(smesh%lce(j,i)))=.TRUE.
    ELSE
      IF(smesh%reg(smesh%lcc(j,i))/=1)eflag(ABS(smesh%lce(j,i)))=.TRUE.
    END IF
  END DO
END DO
self%nlim_con=COUNT(eflag)
ALLOCATE(self%lim_con(self%nlim_con),tmp_ptr(self%nlim_con))
tmp_ptr=0
self%lim_con=0
istart=1
self%lim_nloops=0
nmax=0
DO WHILE(.TRUE.)
  DO i=1,smesh%ne
    IF(eflag(i))EXIT
  END DO
  IF(i>smesh%ne)EXIT
  self%lim_nloops=self%lim_nloops+1
  tmp_ptr(self%lim_nloops)=istart
  self%lim_con(istart)=smesh%le(1,i)
  eflag(i)=.FALSE. ! Unmark edge after use
  !
  DO ii=istart+1,self%nlim_con
    DO j=smesh%kpe(self%lim_con(ii-1)),smesh%kpe(self%lim_con(ii-1)+1)-1
      i=smesh%lpe(j)
      IF(.NOT.eflag(i))CYCLE
      k=SUM(smesh%le(:,i))-self%lim_con(ii-1)
      IF(ii>2)THEN
        IF(k==self%lim_con(ii-2))CYCLE
      END IF
      self%lim_con(ii)=k
      eflag(i)=.FALSE. ! Unmark edge after use
      EXIT
    END DO
    IF(j>=smesh%kpe(self%lim_con(ii-1)+1))EXIT
  END DO
  istart=ii
END DO
IF(MINVAL(self%lim_con)==0)CALL oft_abort('Zero value detected in lim_con','gs_init::get_limiter',__FILE__)
ALLOCATE(self%lim_ptr(self%lim_nloops+1))
self%lim_ptr(self%lim_nloops+1)=self%nlim_con+1
self%lim_ptr(1:self%lim_nloops)=tmp_ptr(1:self%lim_nloops)
deallocate(eflag,tmp_ptr)
end subroutine get_limiter
end subroutine gs_init
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine create_eq_from_factory(self,device)
class(gs_equil), intent(inout) :: self !< G-S equilibrium object
type(gs_factory), target, intent(in) :: device !< G-S factory/device object
self%device=>device
ALLOCATE(self%coil_currs(device%ncoils))
self%coil_currs=0.d0
CALL device%fe_rep%vec_create(self%psi)
! CALL device%fe_rep%vec_create(self%chi)
end subroutine create_eq_from_factory
!------------------------------------------------------------------------------
!> Needs docs
!------------------------------------------------------------------------------
subroutine copy_eq(self,source)
class(gs_equil), intent(inout) :: self !< G-S equilibrium object
class(gs_equil), intent(in) :: source !< Source G-S equilibrium object
self%device=>source%device
ALLOCATE(self%coil_currs,SOURCE=source%coil_currs)
!
self%isoflux_ntargets=source%isoflux_ntargets
IF(self%isoflux_ntargets>0)ALLOCATE(self%isoflux_targets,SOURCE=source%isoflux_targets)
self%saddle_ntargets=source%saddle_ntargets
IF(self%saddle_ntargets>0)ALLOCATE(self%saddle_targets,SOURCE=source%saddle_targets)
self%flux_ntargets=source%flux_ntargets
IF(self%flux_ntargets>0)ALLOCATE(self%flux_targets,SOURCE=source%flux_targets)
self%mirnov_ntargets=source%mirnov_ntargets
IF(self%mirnov_ntargets>0)ALLOCATE(self%mirnov_targets,SOURCE=source%mirnov_targets)
!
self%nregularize=source%nregularize
IF(self%nregularize>0)THEN
  ALLOCATE(self%coil_reg_targets,SOURCE=source%coil_reg_targets)
  ALLOCATE(self%coil_reg_mat,SOURCE=source%coil_reg_mat)
END IF
!
CALL source%psi%new(self%psi)
CALL self%psi%add(0.d0,1.d0,source%psi)
IF(ASSOCIATED(source%chi))THEN
  CALL source%chi%new(self%chi)
  CALL self%chi%add(0.d0,1.d0,source%chi)
END IF
CALL source%I%copy(self%I)
CALL source%P%copy(self%P)
IF(ASSOCIATED(source%I_NI))CALL source%I_NI%copy(self%I_NI)
IF(ASSOCIATED(source%eta))CALL source%eta%copy(self%eta)
IF(ASSOCIATED(source%Te))CALL source%Te%copy(self%Te)
IF(ASSOCIATED(source%Ti))CALL source%Ti%copy(self%Ti)
IF(ASSOCIATED(source%ne))CALL source%ne%copy(self%ne)
IF(ASSOCIATED(source%ni))CALL source%ni%copy(self%ni)
IF(ASSOCIATED(source%Zeff))CALL source%Zeff%copy(self%Zeff)
IF(ASSOCIATED(source%jphi_fixed))CALL source%jphi_fixed%copy(self%jphi_fixed)
IF(ASSOCIATED(source%jphi_saw))CALL source%jphi_saw%copy(self%jphi_saw)
IF(ASSOCIATED(source%torflux))CALL source%torflux%copy(self)
self%diverted=source%diverted
self%has_plasma=source%has_plasma
self%mode=source%mode
self%nx_points=source%nx_points
self%psiscale=source%psiscale
self%psimax=source%psimax
self%ffp_scale=source%ffp_scale
self%p_scale=source%p_scale
self%dipole_a=source%dipole_a
self%mirror_n=source%mirror_n
self%mirror_bturn=source%mirror_bturn
self%mirror_zthroat=source%mirror_zthroat
self%skip_targets=source%skip_targets
self%Ip_target=source%Ip_target
self%estore_target=source%estore_target
self%dflux_target=source%dflux_target
self%pax_target=source%pax_target
self%Ip_ratio_target=source%Ip_ratio_target
self%R0_target=source%R0_target
self%Z0_target=source%Z0_target
self%plasma_bounds=source%plasma_bounds
self%o_point=source%o_point
self%lim_point=source%lim_point
self%x_points=source%x_points
self%x_vecs=source%x_vecs
self%x_cut=source%x_cut
self%x_cut_skipped=source%x_cut_skipped
self%vcontrol_val=source%vcontrol_val
!---Things that need equilibrium fully setup to copy
IF(ASSOCIATED(source%P_ani))CALL source%P_ani%copy(self%P_ani,self)
end subroutine copy_eq
!------------------------------------------------------------------------------
!> Initialize \f$ \psi \f$
!!
!! \f$ \psi \f$ can be initialized in one of four ways:
!! 1. If no optional arguments are passed a Taylor state is computed and used
!! 2. If `r0 < 0.0` is passed a uniform current across the entire plasma region is used
!! 3. If `r0` and `a`, and optionally `kappa` and `delta`, are passed then a uniform current across a cross-section defined by those parameters is used
!! 4. If `curr_source` is passed then the source defined by those values is used
!!
!! In all cases the solution is scaled to match the target Ip value
!------------------------------------------------------------------------------
subroutine gs_init_psi(self,equil,ierr,r0,a,kappa,delta,curr_source)
class(gs_factory), intent(inout) :: self !< G-S device/factory object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
integer(4), intent(out) :: ierr !< Error flag
real(8), optional, intent(in) :: r0(2) !< Center for cross-section initialization
real(8), optional, intent(in) :: a !< Minor radius for cross-section initialization
real(8), optional, intent(in) :: kappa !< Elongation for cross-section initialization
real(8), optional, intent(in) :: delta !< Triangularity for cross-section initialization
real(8), optional, intent(in) :: curr_source(:) !< Explicit current source
type(oft_native_cg_eigsolver) :: eigsolver
class(oft_vector), pointer :: tmp_vec
integer(4), pointer, dimension(:) :: cdofs
real(r8), pointer, dimension(:) :: psi_vals
type(circular_curr) :: circle_init
type(oft_lag_brinterp) :: psi_eval
integer(4) :: i,j,k,mind,nCon
integer(4), allocatable :: cells(:)
real(r8) :: itor,curr,f(3),goptmp(3,4),pol_val(1),v,pt(2),theta
real(r8), allocatable :: err_mat(:,:),rhs(:),err_inv(:,:),currs(:)
character(LEN=3) :: coil_tag
character(LEN=2) :: cond_tag,eig_tag
!
ierr=0
NULLIFY(tmp_vec,psi_vals)
call equil%psi%new(tmp_vec)
IF(PRESENT(r0))THEN
  IF(r0(1)>0.d0)THEN
    IF(.NOT.PRESENT(a))CALL oft_abort('"a" required if "r0" is passed',"gs_init_psi",__FILE__)
    circle_init%x0=r0
    circle_init%a=a
    IF(PRESENT(kappa))circle_init%kappa=kappa
    IF(PRESENT(delta))circle_init%delta=delta
    circle_init%mesh=>self%fe_rep%mesh
    CALL gs_gen_source(self,circle_init,tmp_vec)
  ELSE
    CALL equil%psi%set(1.d0)
    CALL self%gs_zerob_bc%apply(equil%psi)
    CALL self%mop%apply(equil%psi,tmp_vec)
  END IF
  CALL equil%psi%set(0.d0)
  CALL gs_vacuum_solve(self,equil%psi,tmp_vec)
  itor=equil%itor()
  IF(equil%Ip_target>0.d0)CALL equil%psi%scale(equil%Ip_target/itor)
ELSE IF(PRESENT(curr_source))THEN
  CALL equil%psi%set(0.d0)
  CALL tmp_vec%restore_local(curr_source)
  CALL gs_vacuum_solve(self,equil%psi,tmp_vec)
  itor=equil%itor()
  IF(equil%Ip_target>0.d0)CALL equil%psi%scale(equil%Ip_target/itor)
ELSE
  !---Setup Solver
  eigsolver%A=>self%dels
  eigsolver%M=>self%mrop
  eigsolver%bc=>self%gs_zerob_bc
  eigsolver%its=-2
  !---Setup Preconditioner
  CALL create_diag_pre(eigsolver%pre)
  !---Compute eigenstate
  CALL equil%psi%get_local(psi_vals)
  CALL oft_random_number(psi_vals,equil%psi%n)
  CALL equil%psi%restore_local(psi_vals)
  WRITE(*,'(2A)')oft_indent,'Computing force-free eigenmode'
  CALL oft_increase_indent
  call eigsolver%apply(equil%psi,equil%ffp_scale)
  equil%ffp_scale=sqrt(equil%ffp_scale)
  WRITE(*,'(2A,ES11.3)')oft_indent,'Lambda = ',equil%ffp_scale
  CALL oft_decrease_indent
  !---
  IF(.NOT.self%free)THEN
    CALL equil%psi%get_local(psi_vals)
    mind=maxloc(abs(psi_vals),DIM=1)
    call equil%psi%scale(1.d0/psi_vals(mind))
    equil%psimax=1.d0
  END IF
  IF(equil%Ip_target>0.d0)THEN
    itor=equil%itor()
    CALL equil%psi%scale(equil%Ip_target/itor)
  END IF
  !---Cleanup
  CALL eigsolver%pre%delete
  CALL eigsolver%delete
  DEALLOCATE(psi_vals)
END IF
CALL tmp_vec%delete()
DEALLOCATE(tmp_vec)
!
CALL equil%psi%get_local(psi_vals)
equil%plasma_bounds=[0.d0,MAXVAL(ABS(psi_vals))]
DEALLOCATE(psi_vals)
IF(equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0)THEN
  CALL equil%fit_isoflux(equil%psi,ierr)
  IF(ierr/=0)THEN
    ierr=-7
    RETURN
  END IF
END IF
!---Add coil/conductor fields to IC
DO i=1,self%ncoils
  CALL equil%psi%add(1.d0,equil%coil_currs(i),self%psi_coil(i)%f)
END DO
!
equil%plasma_bounds=[-1.d99,1.d99]
CALL gs_update_bounds(equil)
IF(ASSOCIATED(equil%torflux))CALL equil%torflux%update(equil)
equil%skip_targets=.FALSE. ! Flux functions set up as on the first iteration of a solve
CALL equil%I%update(equil)
CALL equil%p%update(equil)
IF(ASSOCIATED(equil%P_ani))CALL equil%P_ani%update(equil)
!
IF(self%save_visit)THEN
  CALL equil%psi%get_local(psi_vals)
  CALL self%fe_rep%mesh%save_vertex_scalar(psi_vals,self%xdmf,'Psi_init')
  DEALLOCATE(psi_vals)
END IF
end subroutine gs_init_psi
!------------------------------------------------------------------------------
!> Zero a 2D Lagrange scalar field at all nodes outside the plasma or on the global boundary
!------------------------------------------------------------------------------
subroutine zerob_apply(self,a)
class(oft_gs_zerob), intent(inout) :: self !< BC object
class(oft_vector), intent(inout) :: a !< Field to be zeroed
integer(i4) :: i,j
REAL(r8), POINTER, CONTIGUOUS, DIMENSION(:) :: vloc
DEBUG_STACK_PUSH
NULLIFY(vloc)
!---Cast to vector type
NULLIFY(vloc)
CALL a%borrow_local(vloc,OFT_ACCESS_READWRITE)
!---Zero boundary values
!$omp parallel do
do i=1,self%fe_rep%ne
  IF(self%node_flag(i))vloc(i)=0.d0
end do
!---
CALL a%release_local(vloc,OFT_ACCESS_READWRITE,sync=.TRUE.)
DEBUG_STACK_POP
end subroutine zerob_apply
!------------------------------------------------------------------------------
!> Destroy temporary internal storage and nullify references
!------------------------------------------------------------------------------
subroutine zerob_delete(self)
class(oft_gs_zerob), intent(inout) :: self !< BC object
NULLIFY(self%fe_rep)
IF(ASSOCIATED(self%node_flag))DEALLOCATE(self%node_flag)
end subroutine zerob_delete
!------------------------------------------------------------------------------
!> Evaluate uniform source over simple plasma cross-section
!------------------------------------------------------------------------------
subroutine circle_interp(self,cell,f,gop,val)
class(circular_curr), intent(inout) :: self !< Interpolation object
integer(4), intent(in) :: cell !< Cell for interpolation
real(8), intent(in) :: f(:) !< Position in cell in logical coord [3]
real(8), intent(in) :: gop(3,3) !< Logical gradient vectors at f [3,3]
real(8), intent(out) :: val(:) !< Reconstructed field at f [1]
integer(i4), allocatable :: j(:)
integer(i4) :: jc
real(r8) :: r(2),lam,coord_tmp(2),pt(3)
!---MINPACK variables
real(8) :: ftol,xtol,gtol,epsfcn,factor,cofs(1),error(1),gpsitmp(2)
real(8), allocatable, dimension(:) :: diag,wa1,wa2,wa3,wa4,qtf
real(8), allocatable, dimension(:,:) :: fjac
integer(4) :: maxfev,mode,nprint,info,nfev,ldfjac,ncons,ncofs
integer(4), allocatable, dimension(:) :: ipvt
!---Get coordinates
pt=self%mesh%log2phys(cell,f)
r = pt(1:2) - self%x0

ncons=2
ncofs=2
allocate(diag(ncofs),fjac(ncons,ncofs))
allocate(qtf(ncofs),wa1(ncofs),wa2(ncofs))
allocate(wa3(ncofs),wa4(ncons))
allocate(ipvt(ncofs))
mode = 1
factor = 1.d0
maxfev = 100
ftol = 1.d-9
xtol = 1.d-8
gtol = 1.d-8
epsfcn = 1.d-4
nprint = 0
ldfjac = ncons
active_targets%pt=r
active_targets%delta=self%delta
active_targets%kappa=self%kappa
coord_tmp=[SQRT(SUM(r**2)),ATAN2(r(2),r(1))]
call lmdif(circ_error,ncons,ncofs,coord_tmp,gpsitmp, &
            ftol,xtol,gtol,maxfev,epsfcn,diag,mode,factor,nprint,info, &
            nfev,fjac,ldfjac,ipvt,qtf,wa1,wa2,wa3,wa4)
deallocate(diag,fjac,qtf,wa1,wa2)
deallocate(wa3,wa4,ipvt)
!
lam=self%a/5.d0
val=(1.d0-TANH((coord_tmp(1)-self%a)/lam))/2.d0
end subroutine circle_interp
!
SUBROUTINE circ_error(m,n,cofs,err,iflag)
integer(4), intent(in) :: m
integer(4), intent(in) :: n
real(8), intent(in) :: cofs(n)
real(8), intent(out) :: err(m)
integer(4), intent(inout) :: iflag
real(8) :: pt_eval(2)
pt_eval = cofs(1)*[COS(cofs(2)+ASIN(active_targets%delta)*SIN(cofs(2))), &
  active_targets%kappa*SIN(cofs(2))]
err = pt_eval-active_targets%pt
end subroutine circ_error
!------------------------------------------------------------------------------
!> Solve for \f$ \psi \f$ in vacuum for a given source \f$ \int \phi^T J_{\phi} dA \f$
!!
!! Source field must already be projected onto the appropriate Lagrange FE basis
!------------------------------------------------------------------------------
subroutine gs_vacuum_solve(self,pol_flux,source,ierr)
class(gs_factory), intent(inout) :: self !< G-S object
class(oft_vector), intent(inout) :: pol_flux !< \f$ \psi \f$ (output)
class(oft_vector), intent(inout) :: source !< Current source
integer(4), optional, intent(out) :: ierr !< Error flag
class(oft_vector), pointer :: rhs,u_hom,psi_bc
logical :: pm_save
IF(TRIM(self%lu_solver%package)=='none')THEN
  CALL oft_abort("LU solver required for GS solve","gs_vacuum_solve",__FILE__)
ELSE
  IF(.NOT.ASSOCIATED(self%lu_solver%A))THEN
    self%lu_solver%A=>self%dels
    ALLOCATE(self%lu_solver%sec_rhs(self%fe_rep%ne,2))
  END IF
END IF
!---Create worker vectors
CALL pol_flux%new(rhs)
!---Solve
CALL rhs%add(0.d0,1.d0,source)
CALL pol_flux%set(0.d0)
CALL self%zerob_bc%apply(rhs)
!---Solve linear system
pm_save=oft_env%pm; oft_env%pm=.FALSE.
CALL self%lu_solver%apply(pol_flux,rhs)
oft_env%pm=pm_save
!---Cleanup
CALL rhs%delete()
DEALLOCATE(rhs)
END SUBROUTINE gs_vacuum_solve
!------------------------------------------------------------------------------
!> Compute RHS source from an arbitrary current distribution \f$ J_{\phi} \f$
!------------------------------------------------------------------------------
subroutine gs_gen_source(self,source_fun,b)
class(gs_factory), intent(inout) :: self !< G-S object
CLASS(bfem_interp), intent(inout) :: source_fun !< Interpolation object for \f$ J_{\phi} \f$
CLASS(oft_vector), intent(inout) :: b !< Resulting source field
real(r8), pointer, dimension(:) :: btmp
real(8) :: psitmp,goptmp(3,3),det,pt(3),v,ffp(3),t1,source_tmp(1)
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:),vcache(:)
integer(4) :: j,m,l,k
integer(4), allocatable :: j_lag(:)
logical :: curved
t1=omp_get_wtime()
!---
NULLIFY(btmp)
! IF(.NOT.ASSOCIATED(self%cflag))CALL gs_setup_cflag(self)
call b%set(0.d0)
CALL b%get_local(btmp)
!---
!!$omp parallel private(j,rhs_loc,j_lag,ffp,curved,goptmp,v,m,det,pt,psitmp,l,rop,source_tmp)
allocate(rhs_loc(self%fe_rep%nce))
allocate(rop(self%fe_rep%nce))
allocate(j_lag(self%fe_rep%nce))
!!$omp do schedule(static)
DO j=1,self%fe_rep%mesh%nc
  IF(self%fe_rep%mesh%reg(j)/=1)CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  rhs_loc=0.d0
  curved=cell_is_curved(self%fe_rep%mesh,j)
  do m=1,self%fe_rep%quad%np
    if(curved.OR.(m==1))call self%fe_rep%mesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
    END DO
    CALL source_fun%interp(j,self%fe_rep%quad%pts(:,m),goptmp,source_tmp)
    !$omp simd
    do l=1,self%fe_rep%nce
      rhs_loc(l)=rhs_loc(l)+rop(l)*source_tmp(1)*det
    end do
  end do
  !---Get local to global DOF mapping
  do l=1,self%fe_rep%nce
    m = j_lag(l)
    !!$omp atomic
    btmp(m)=btmp(m)+rhs_loc(l)
  end do
end do
deallocate(rhs_loc,j_lag,rop)
!!$omp end parallel
! DEALLOCATE(cond_fac)
CALL b%restore_local(btmp,add=.TRUE.)
DEALLOCATE(btmp)
! self%timing(2)=self%timing(2)+(omp_get_wtime()-t1)
end subroutine gs_gen_source
!------------------------------------------------------------------------------
!> Calculates coil current source for given coil
!------------------------------------------------------------------------------
subroutine gs_coil_source(self,iCoil,b)
class(gs_factory), intent(inout) :: self !< G-S Object
integer(4), intent(in) :: iCoil !< Coil index
CLASS(oft_vector), intent(inout) :: b !< Resulting source field
real(r8), pointer, dimension(:) :: btmp
real(8) :: psitmp,goptmp(3,3),det,pt(3),v,ffp(3),t1,nturns
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:),vcache(:)
integer(4) :: j,m,l,k
integer(4), allocatable :: j_lag(:)
logical :: curved
t1=omp_get_wtime()
!---
NULLIFY(btmp)
! IF(.NOT.ASSOCIATED(self%cflag))CALL gs_setup_cflag(self)
call b%set(0.d0)
CALL b%get_local(btmp)
!---
!$omp parallel private(rhs_loc,j_lag,ffp,curved,goptmp,v,m,det,pt,psitmp,l,rop,nturns)
allocate(rhs_loc(self%fe_rep%nce))
allocate(rop(self%fe_rep%nce))
allocate(j_lag(self%fe_rep%nce))
!$omp do schedule(static)
DO j=1,self%fe_rep%mesh%nc
  nturns=self%coil_nturns(self%fe_rep%mesh%reg(j),iCoil)
  IF(ABS(nturns)<1.d-10)CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  rhs_loc=0.d0
  curved=cell_is_curved(self%fe_rep%mesh,j)
  do m=1,self%fe_rep%quad%np
    if(curved.OR.(m==1))call self%fe_rep%mesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
    END DO
    !$omp simd
    do l=1,self%fe_rep%nce
      rhs_loc(l)=rhs_loc(l)+rop(l)*det
    end do
  end do
  !---Get local to global DOF mapping
  do l=1,self%fe_rep%nce
    m = j_lag(l)
    !$omp atomic
    btmp(m)=btmp(m)+rhs_loc(l)*nturns
  end do
end do
deallocate(rhs_loc,j_lag,rop)
!$omp end parallel
CALL b%restore_local(btmp,add=.TRUE.)
DEALLOCATE(btmp)
! self%timing(2)=self%timing(2)+(omp_get_wtime()-t1)
end subroutine gs_coil_source
!------------------------------------------------------------------------------
!> Calculates coil current source for given coil with non-uniform current distribution
!------------------------------------------------------------------------------
subroutine gs_coil_source_distributed(self,iCoil,b,curr_dist)
class(gs_factory), intent(inout) :: self !< G-S object
integer(4), intent(in) :: iCoil !< Coil index
CLASS(oft_vector), intent(inout) :: b !< Resulting source field
REAL(8), POINTER, DIMENSION(:), intent(in) :: curr_dist !< Relative current density
real(r8), pointer, dimension(:) :: btmp
real(8) :: psitmp,goptmp(3,3),det,pt(3),v,t1,nturns,jphi
real(8), allocatable :: rhs_loc(:),rop(:)
integer(4) :: j,m,l,k
integer(4), allocatable :: j_lag(:)
class(oft_bmesh), pointer :: smesh
! t1=omp_get_wtime()
smesh=>self%fe_rep%mesh
!---
NULLIFY(btmp)
CALL b%set(0.d0)
CALL b%get_local(btmp)
!$omp parallel private(j,rhs_loc,j_lag,goptmp,v,m,det,pt,psitmp,l,rop,nturns,jphi)
allocate(rhs_loc(self%fe_rep%nce))
allocate(rop(self%fe_rep%nce))
allocate(j_lag(self%fe_rep%nce))
!$omp do schedule(static)
DO j=1,smesh%nc
  nturns=self%coil_nturns(smesh%reg(j),iCoil)
  IF(ABS(nturns)<1.d-10)CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  rhs_loc=0.d0
  do m=1,self%fe_rep%quad%np
    call smesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    jphi=0.d0
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
      jphi=jphi+rop(l)*curr_dist(j_lag(l))
    END DO
    !$omp simd
    do l=1,self%fe_rep%nce
      rhs_loc(l)=rhs_loc(l)+rop(l)*det*jphi
    end do
  end do
  !---Get local to global DOF mapping
  do l=1,self%fe_rep%nce
    m = j_lag(l)
    !$omp atomic
    btmp(m)=btmp(m)+rhs_loc(l)*nturns
  end do
END DO
deallocate(rhs_loc,j_lag,rop)
!$omp end parallel
CALL b%restore_local(btmp,add=.TRUE.)
DEALLOCATE(btmp)
end subroutine gs_coil_source_distributed
!------------------------------------------------------------------------------
!> Calculate RHS source for quasi-static solve from previous \f$ \psi \f$
!------------------------------------------------------------------------------
subroutine gs_wall_source(self,dpsi_dt,b)
class(gs_factory), intent(inout) :: self !< G-S object
CLASS(oft_vector), intent(inout) :: dpsi_dt !< \f$ \psi \f$ at start of step
CLASS(oft_vector), intent(inout) :: b !< Resulting source field
real(r8), pointer, dimension(:) :: btmp,btmp_coils
real(8) :: psitmp,goptmp(3,3),det,pt(3),v,ffp(3),t1,nturns,cond_norm
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:),vcache(:),eta_reg(:),reg_source(:)
real(8), pointer :: psi_vals(:),coil_vals(:)
integer(4) :: j,m,l,k,kk,iCond,jc
integer(4), allocatable :: j_lag(:)
logical :: curved
CLASS(oft_scalar_bfem), POINTER :: lag_rep
lag_rep=>self%fe_rep
! t1=omp_get_wtime()
!---
NULLIFY(btmp,btmp_coils,psi_vals,coil_vals)
call b%set(0.d0)
CALL b%get_local(btmp,1)
CALL dpsi_dt%get_local(psi_vals,1)
IF(self%ncoils>0)THEN
  CALL b%get_local(btmp_coils,2)
  ! CALL dpsi_dt%get_local(coil_vals,2)
ENDIF
!---Correct coil rows to the symmetric mutuals used in the operator (block 2 holds coil currents/dt,
!   entry ncoils+1 the virtual VSC, which acts through the coils weighted by coil_vcont)
IF(self%ncoils>0)THEN
  CALL dpsi_dt%get_local(coil_vals,2)
  DO l=1,self%ncoils
    IF(self%Rcoils(l)<=0.d0)CYCLE
    btmp_coils(l)=btmp_coils(l) &
      +DOT_PRODUCT(self%Lcoils_asym(l,1:self%ncoils),coil_vals(1:self%ncoils)) &
      +DOT_PRODUCT(self%Lcoils_asym(l,1:self%ncoils),self%coil_vcont)*coil_vals(self%ncoils+1)
  END DO
  DEALLOCATE(coil_vals)
END IF
!
ALLOCATE(eta_reg(self%fe_rep%mesh%nreg),reg_source(self%fe_rep%mesh%nreg))
reg_source=0.d0
eta_reg=-1.d0
DO l=1,self%ncond_regs
  j=self%cond_regions(l)%id
  eta_reg(j)=self%cond_regions(l)%eta
END DO
IF(ASSOCIATED(self%region_info%nonaxi_vals))THEN
  DO l=1,self%fe_rep%mesh%nreg
    reg_source(l)=DOT_PRODUCT(psi_vals,self%region_info%nonaxi_vals(:,l))
  END DO
END IF
!---
!$omp parallel private(rhs_loc,j_lag,curved,goptmp,v,m,det,pt,psitmp,l,rop,nturns,cond_norm,jc)
allocate(rhs_loc(self%fe_rep%nce+self%ncoils))
allocate(rop(self%fe_rep%nce))
allocate(j_lag(self%fe_rep%nce))
!$omp do schedule(static)
DO j=1,self%fe_rep%mesh%nc
  nturns = MAXVAL(ABS(self%coil_nturns(self%fe_rep%mesh%reg(j),:)))
  IF(eta_reg(self%fe_rep%mesh%reg(j))<0.d0.AND.nturns<1.d-8)CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  rhs_loc=0.d0
  curved=cell_is_curved(self%fe_rep%mesh,j)
  do m=1,self%fe_rep%quad%np
    if(curved.OR.(m==1))call self%fe_rep%mesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    pt=self%fe_rep%mesh%log2phys(j,self%fe_rep%quad%pts(:,m))
    psitmp=0.d0
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
      psitmp=psitmp+psi_vals(j_lag(l))*rop(l)
    END DO
    DO l=1,self%ncoils
      IF(self%Rcoils(l)<=0.d0)CYCLE
      nturns = self%coil_nturns(self%fe_rep%mesh%reg(j),l)
      IF(ABS(nturns)>1.d-8)THEN
        IF(ASSOCIATED(self%dist_coil(l)%v))THEN
          cond_norm=0.d0
          do jc=1,lag_rep%nce ! Loop over degrees of freedom
            cond_norm = cond_norm + self%dist_coil(l)%v(j_lag(jc))*rop(jc)
          end do
        ELSE
          cond_norm=1.d0
        END IF
        rhs_loc(self%fe_rep%nce+l)=rhs_loc(self%fe_rep%nce+l)+mu0*2.d0*pi*psitmp*nturns*cond_norm*det
      END IF
    END DO
    IF(eta_reg(self%fe_rep%mesh%reg(j))<0.d0)CYCLE
    psitmp=psitmp/eta_reg(self%fe_rep%mesh%reg(j))/(pt(1)+gs_epsilon)
    !$omp simd
    do l=1,self%fe_rep%nce
      rhs_loc(l)=rhs_loc(l)+rop(l)*(psitmp+reg_source(self%fe_rep%mesh%reg(j)))*det
    end do
  end do
  !---Get local to global DOF mapping
  do l=1,self%fe_rep%nce
    m = j_lag(l)
    !$omp atomic
    btmp(m)=btmp(m)+rhs_loc(l)
  end do
  do l=1,self%ncoils
    IF(self%Rcoils(l)<=0.d0)CYCLE
    !$omp atomic
    btmp_coils(l) = btmp_coils(l) + rhs_loc(self%fe_rep%nce+l)
  end do
END DO
deallocate(rhs_loc,j_lag,rop)
!$omp end parallel
IF(self%ncoils>0)THEN
  CALL b%restore_local(btmp,1,add=.TRUE.,wait=.TRUE.)
  CALL b%restore_local(btmp_coils,2,add=.TRUE.)
  DEALLOCATE(btmp_coils)
ELSE
  CALL b%restore_local(btmp,add=.TRUE.)
END IF
DEALLOCATE(btmp,psi_vals,eta_reg,reg_source)
! self%timing(2)=self%timing(2)+(omp_get_wtime()-t1)
end subroutine gs_wall_source
!------------------------------------------------------------------------------
!> Compute inductance between coil and given poloidal flux
!------------------------------------------------------------------------------
subroutine gs_coil_mutual(self,iCoil,b,mutual)
class(gs_factory), intent(inout) :: self !< G-S object
integer(4), intent(in) :: iCoil !< Coil index
CLASS(oft_vector), intent(inout) :: b !< \f$ \psi \f$ for mutual calculation
real(8), intent(out) :: mutual !< Mutual inductance \f$ \int I_C \psi dV / I_C \f$
real(r8), pointer, dimension(:) :: btmp
real(8) :: goptmp(3,3),det,v,t1,psi_tmp,nturns
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:)
integer(4) :: j,m,l,k
integer(4), allocatable :: j_lag(:)
logical :: curved
!---
NULLIFY(btmp)
CALL b%get_local(btmp)
!---
mutual=0.d0
!$omp parallel private(j,j_lag,curved,goptmp,v,m,det,psi_tmp,l,rop,nturns) reduction(+:mutual)
allocate(rop(self%fe_rep%nce))
allocate(j_lag(self%fe_rep%nce))
!$omp do schedule(static)
DO j=1,self%fe_rep%mesh%nc
  nturns=self%coil_nturns(self%fe_rep%mesh%reg(j),iCoil)
  IF(ABS(nturns)<1.d-10)CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  curved=cell_is_curved(self%fe_rep%mesh,j)
  do m=1,self%fe_rep%quad%np
    if(curved.OR.(m==1))call self%fe_rep%mesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    psi_tmp=0.d0
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
      psi_tmp=psi_tmp+btmp(j_lag(l))*rop(l)
    END DO
    mutual = mutual + psi_tmp*det*nturns
  end do
end do
deallocate(j_lag,rop)
!$omp end parallel
mutual=mu0*2.d0*pi*mutual
DEALLOCATE(btmp)
end subroutine gs_coil_mutual
!------------------------------------------------------------------------------
!> Compute the mutual inductance between two coils, averaged over both directions, and the
!! difference from each one-directional integral (`Lcoils_asym`)
!------------------------------------------------------------------------------
subroutine gs_coil_mutual_pair(self,iCoil,jCoil)
class(gs_factory), intent(inout) :: self !< G-S object
integer(4), intent(in) :: iCoil !< First coil index
integer(4), intent(in) :: jCoil !< Second coil index
real(8) :: Lraw_ij,Lraw_ji
IF(ASSOCIATED(self%dist_coil(iCoil)%v))THEN
  CALL gs_coil_mutual_distributed(self,iCoil,self%psi_coil(jCoil)%f,self%dist_coil(iCoil)%v,Lraw_ij)
ELSE
  CALL gs_coil_mutual(self,iCoil,self%psi_coil(jCoil)%f,Lraw_ij)
END IF
IF(iCoil==jCoil)THEN
  self%Lcoils(iCoil,iCoil)=Lraw_ij
  self%Lcoils_asym(iCoil,iCoil)=0.d0
  RETURN
END IF
! Integral can be slightly different in each direction so compute both ways and average
IF(ASSOCIATED(self%dist_coil(jCoil)%v))THEN
  CALL gs_coil_mutual_distributed(self,jCoil,self%psi_coil(iCoil)%f,self%dist_coil(jCoil)%v,Lraw_ji)
ELSE
  CALL gs_coil_mutual(self,jCoil,self%psi_coil(iCoil)%f,Lraw_ji)
END IF
self%Lcoils(iCoil,jCoil)=(Lraw_ij+Lraw_ji)/2.d0
self%Lcoils(jCoil,iCoil)=self%Lcoils(iCoil,jCoil)
! Difference from the one-directional integral, used to correct the RHS in gs_wall_source
self%Lcoils_asym(iCoil,jCoil)=self%Lcoils(iCoil,jCoil)-Lraw_ij
self%Lcoils_asym(jCoil,iCoil)=self%Lcoils(jCoil,iCoil)-Lraw_ji
end subroutine gs_coil_mutual_pair
!------------------------------------------------------------------------------
!> Compute inductance between a coil with non-uniform current distribution and given poloidal flux
!------------------------------------------------------------------------------
subroutine gs_coil_mutual_distributed(self, iCoil, b, curr_dist, mutual)
class(gs_factory), intent(inout) :: self !< G-S object
integer(4), intent(in) :: iCoil !< Coil index
CLASS(oft_vector), intent(inout) :: b !< \f$ \psi \f$ for mutual calculation
REAL(8), POINTER, DIMENSION(:), intent(in) :: curr_dist !< Relative current density
real(8), intent(out) :: mutual !< Mutual inductance \f$ \int I_C \psi dV / I_C \f$
real(r8), pointer, dimension(:) :: btmp
real(8) :: goptmp(3,3),det,v,t1,psi_tmp,nturns,j_phi
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:)
integer(4) :: j,m,l,k
integer(4), allocatable :: j_lag(:)
logical :: curved
class(oft_bmesh), pointer :: smesh
smesh=>self%fe_rep%mesh
!---
NULLIFY(btmp)
CALL b%get_local(btmp)
!---
mutual=0.d0
!$omp parallel private(j,j_lag,curved,goptmp,v,m,det,l,rop,nturns,j_phi,psi_tmp) reduction(+:mutual)
allocate(rop(self%fe_rep%nce))
allocate(j_lag(self%fe_rep%nce))
!$omp do schedule(static)
DO j=1,smesh%nc
  nturns=self%coil_nturns(smesh%reg(j),iCoil)
  IF(ABS(nturns)<1.d-10)CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  do m=1,self%fe_rep%quad%np
    call smesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    psi_tmp=0.d0
    j_phi=0.d0
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
      psi_tmp=psi_tmp+btmp(j_lag(l))*rop(l)
      j_phi=j_phi+curr_dist(j_lag(l))*rop(l)
    END DO
    mutual = mutual + psi_tmp*det*nturns*j_phi
  end do
end do
deallocate(j_lag,rop)
!$omp end parallel
mutual=mu0*2.d0*pi*mutual
DEALLOCATE(btmp)
end subroutine gs_coil_mutual_distributed
!------------------------------------------------------------------------------
!> Compute inductance between plasma current and given poloidal flux
!------------------------------------------------------------------------------
subroutine gs_plasma_mutual(self,b,mutual,itor)
class(gs_equil), intent(inout) :: self !< G-S solver object
CLASS(oft_vector), intent(inout) :: b !< \f$ \psi \f$ for mutual calculation
real(8), intent(out) :: mutual !< Mutual inductance \f$ \int J_p \psi dV / I_p \f$
real(8), intent(out) :: itor !< Plasma toroidal current
real(r8), pointer, dimension(:) :: btmp
real(8) :: psitmp(1),goptmp(3,3),det,pt(3),v,t1,b_tmp,itor_loc,pani(2),bcross_kappa(1),gpsitmp(3)
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:)
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
integer(4) :: j,m,l,k
INTEGER(i4) :: nq,ncut_max,rule
integer(4), allocatable :: j_lag(:)
logical :: curved
LOGICAL :: clipped
type(oft_lag_brinterp), target :: psi_eval,bcross_kappa_fun
type(oft_lag_bginterp), target :: psi_geval
type(gs_factory), pointer :: device
! t1=omp_get_wtime()
!---
device=>self%device
NULLIFY(btmp)
CALL b%get_local(btmp)
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
IF(ASSOCIATED(self%P_ani))THEN
  CALL psi_geval%shared_setup(psi_eval)
  CALL self%psi%new(bcross_kappa_fun%u)
  CALL gs_bcrosskappa(self,bcross_kappa_fun%u)
  CALL bcross_kappa_fun%setup(device%fe_rep)
ELSE
  NULLIFY(bcross_kappa_fun%u)
END IF
!---
mutual=0.d0
itor=0.d0
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
!$omp parallel private(j,j_lag,curved,goptmp,v,m,det,pt,psitmp,b_tmp,l,rop,itor_loc,pani,bcross_kappa,gpsitmp) reduction(+:mutual) &
!$omp private(cut_pts,cut_wts,qpts,qwts,nq) reduction(+:itor)
allocate(rop(device%fe_rep%nce))
allocate(j_lag(device%fe_rep%nce))
allocate(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!$omp do schedule(static)
DO j=1,device%fe_rep%mesh%nc
  IF(device%fe_rep%mesh%reg(j)/=1)CYCLE
  call device%fe_rep%ncdofs(j,j_lag)
  curved=cell_is_curved(device%fe_rep%mesh,j)
  CALL gs_plasma_cell_quad(self,j,rule,psi_eval%vals,cut_pts,cut_wts,nq,qpts,qwts)
  do m=1,nq
    if(curved.OR.(m==1))call device%fe_rep%mesh%jacobian(j,qpts(:,m),goptmp,v)
    call psi_eval%interp(j,qpts(:,m),goptmp,psitmp)
    pt=device%fe_rep%mesh%log2phys(j,qpts(:,m))
    IF(clipped)psitmp(1)=MAX(psitmp(1),self%plasma_bounds(1))
    !---Compute Magnetic Field
    IF(clipped.OR.(gs_test_bounds(self,pt).AND.psitmp(1)>self%plasma_bounds(1)))THEN
      IF(self%mode==0)THEN
        itor_loc = self%I%Fp(psitmp(1))*((self%ffp_scale**2)*self%I%f(psitmp(1))+self%ffp_scale*self%I%f_offset)/(pt(1)+gs_epsilon)
      ELSE
        itor_loc = 0.5d0*self%ffp_scale*self%I%Fp(psitmp(1))/(pt(1)+gs_epsilon)
      END IF
      ! Handle anisotropic pressure
      IF(ASSOCIATED(self%P_ani))THEN
        CALL self%P_ani%interp(j,qpts(:,m),goptmp,pani)
        CALL bcross_kappa_fun%interp(j,qpts(:,m),goptmp,bcross_kappa)
        itor_loc = itor_loc + self%p_scale*pt(1)*(self%P%fp(psitmp(1))*pani(2)+self%P%f(psitmp(1))*(pani(1)-pani(2))*bcross_kappa(1))
      ELSE
        itor_loc = itor_loc + self%p_scale*pt(1)*self%P%Fp(psitmp(1))
      END IF
      b_tmp=0.d0
      DO l=1,device%fe_rep%nce
        CALL oft_blag_eval(device%fe_rep,j,l,qpts(:,m),rop(l))
        b_tmp=b_tmp+btmp(j_lag(l))*rop(l)
      END DO
      det = v*qwts(m)
      itor = itor + itor_loc*det
      mutual = mutual + b_tmp*itor_loc*det
    END IF
  end do
end do
deallocate(j_lag,rop,cut_pts,cut_wts)
!$omp end parallel
mutual=mu0*2.d0*pi*mutual/itor
IF(ASSOCIATED(bcross_kappa_fun%u))THEN
  CALL bcross_kappa_fun%u%delete
  DEALLOCATE(bcross_kappa_fun%u)
  CALL bcross_kappa_fun%delete
  CALL psi_geval%delete()
END IF
CALL psi_eval%delete()
DEALLOCATE(btmp)
! self%timing(2)=self%timing(2)+(omp_get_wtime()-t1)
end subroutine gs_plasma_mutual
!------------------------------------------------------------------------------
!> Compute coil currents to best fit isoflux, flux, and saddle targets at current solution
!------------------------------------------------------------------------------
subroutine gs_fit_isoflux(self,psi_full,ierr,plasma_terms,plasma_targets,plasma_psi)
class(gs_equil), intent(inout) :: self !< G-S object
class(oft_vector), target, intent(inout) :: psi_full !< Current \f$ \psi \f$
integer(4), intent(out) :: ierr !< Error flag
real(r8), optional, intent(in) :: plasma_terms(:,:) !< Plasma target terms for least squares fit
real(r8), optional, intent(inout) :: plasma_targets(:) !< Plasma target values for least squares fit
type(oft_vector_ptr), optional, intent(inout) :: plasma_psi(:) !< Flux solutions for plasma free parameters
type(oft_lag_brinterp) :: psi_eval
type(oft_lag_bginterp) :: psi_geval,psi_geval2
integer(4) :: i,j,k,mind,nCon,nDof,io_unit,coffset,roffset,ncon_plasma,ndof_plasma
integer(4), allocatable :: cells(:)
real(r8) :: itor,curr,f(3),goptmp(3,4),pol_val(1),v,pt(2),theta,gpsi(3),wt_max,wt_min
real(r8), allocatable :: err_mat(:,:),rhs(:),err_inv(:,:),currs(:),wt_tmp(:)
real(r8), allocatable :: err_mat_old(:,:),coil_rhs(:),coil_op_inv(:,:)
type(gs_factory), pointer :: device
!
device=>self%device
ncon_plasma=0
ndof_plasma=0
IF(PRESENT(plasma_terms))THEN
  IF(.NOT.(PRESENT(plasma_targets).AND.PRESENT(plasma_psi)))CALL oft_abort("Must provide all terms, targets, and fluxes for plasma", &
    "gs_fit_isoflux",__FILE__)
  ncon_plasma=SIZE(plasma_terms,1)
  ndof_plasma=SIZE(plasma_terms,2)
END IF
nCon = self%isoflux_ntargets+self%flux_ntargets+2*self%saddle_ntargets+self%mirnov_ntargets+self%nregularize+ncon_plasma
nDof = device%ncoils+1+ndof_plasma
ALLOCATE(err_mat(nCon,nDof),err_inv(nDof,nDof))
ALLOCATE(rhs(nCon),currs(nDof))
ALLOCATE(cells(2*self%isoflux_ntargets+self%flux_ntargets+self%saddle_ntargets+self%mirnov_ntargets))
err_mat=0.d0
rhs=0.d0
cells=-1
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
CALL psi_geval%shared_setup(psi_eval)
ALLOCATE(wt_tmp(self%isoflux_ntargets))
wt_tmp=1.d0
IF(device%isoflux_grad_wt_lim>0.d0)THEN
  psi_geval2%u=>psi_full
  CALL psi_geval2%setup(device%fe_rep)
END IF
!---Get RHS
DO j=1,self%isoflux_ntargets
  CALL bmesh_findcell(device%fe_rep%mesh,cells((j-1)*2+1),self%isoflux_targets(1:2,j),f)
  CALL psi_eval%interp(cells((j-1)*2+1),f,goptmp,pol_val)
  rhs(j)=pol_val(1)
  CALL bmesh_findcell(device%fe_rep%mesh,cells((j-1)*2+2),self%isoflux_targets(4:5,j),f)
  CALL psi_eval%interp(cells((j-1)*2+2),f,goptmp,pol_val)
  rhs(j)=rhs(j)-pol_val(1)
  IF(device%isoflux_grad_wt_lim>0.d0)THEN
    CALL device%fe_rep%mesh%jacobian(cells((j-1)*2+1),f,goptmp,v)
    CALL psi_geval2%interp(cells((j-1)*2+1),f,goptmp,gpsi)
    wt_tmp(j)=SQRT(SUM(gpsi(1:2)**2))
  END IF
END DO
roffset=self%isoflux_ntargets
coffset=2*self%isoflux_ntargets
DO j=1,self%flux_ntargets
  CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%flux_targets(1:2,j),f)
  CALL psi_eval%interp(cells(coffset+j),f,goptmp,pol_val)
  rhs(roffset+j)=pol_val(1)-self%flux_targets(3,j)
END DO
roffset=roffset+self%flux_ntargets
coffset=coffset+self%flux_ntargets
DO j=1,self%saddle_ntargets
  CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%saddle_targets(1:2,j),f)
  CALL device%fe_rep%mesh%jacobian(cells(coffset+j),f,goptmp,v)
  CALL psi_geval%interp(cells(coffset+j),f,goptmp,gpsi)
  rhs(roffset+2*(j-1)+1)=gpsi(1)!*self%saddle_targets(3,j)
  rhs(roffset+2*(j-1)+2)=gpsi(2)!*self%saddle_targets(3,j)
END DO
roffset=roffset+2*self%saddle_ntargets
coffset=coffset+self%saddle_ntargets
DO j=1,self%mirnov_ntargets
  CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%mirnov_targets(1:2,j),f)
  CALL device%fe_rep%mesh%jacobian(cells(coffset+j),f,goptmp,v)
  CALL psi_geval%interp(cells(coffset+j),f,goptmp,gpsi)
  rhs(roffset+j)=(-gpsi(2)*self%mirnov_targets(3,j) + gpsi(1)*self%mirnov_targets(4,j))/self%mirnov_targets(1,j)-self%mirnov_targets(5,j)
END DO
!---Build L-S Matrix (coils)
DO i=1,device%ncoils
  psi_eval%u=>device%psi_coil(i)%f
  CALL psi_eval%setup(device%fe_rep)
  CALL psi_geval%shared_setup(psi_eval)
  DO j=1,self%isoflux_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells((j-1)*2+1),self%isoflux_targets(1:2,j),f)
    CALL psi_eval%interp(cells((j-1)*2+1),f,goptmp,pol_val)
    err_mat(j,i)=pol_val(1)
  END DO
  DO j=1,self%isoflux_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells((j-1)*2+2),self%isoflux_targets(4:5,j),f)
    CALL psi_eval%interp(cells((j-1)*2+2),f,goptmp,pol_val)
    err_mat(j,i)=err_mat(j,i)-pol_val(1)
  END DO
  roffset=self%isoflux_ntargets
  coffset=2*self%isoflux_ntargets
  DO j=1,self%flux_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%flux_targets(1:2,j),f)
    CALL psi_eval%interp(cells(coffset+j),f,goptmp,pol_val)
    err_mat(roffset+j,i)=pol_val(1)
  END DO
  roffset=roffset+self%flux_ntargets
  coffset=coffset+self%flux_ntargets
  DO j=1,self%saddle_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%saddle_targets(1:2,j),f)
    CALL device%fe_rep%mesh%jacobian(cells(coffset+j),f,goptmp,v)
    CALL psi_geval%interp(cells(coffset+j),f,goptmp,gpsi)
    err_mat(roffset+2*(j-1)+1,i)=gpsi(1)!*self%saddle_targets(3,j)
    err_mat(roffset+2*(j-1)+2,i)=gpsi(2)!*self%saddle_targets(3,j)
  END DO
  roffset=roffset+2*self%saddle_ntargets
  coffset=coffset+self%saddle_ntargets
  DO j=1,self%mirnov_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%mirnov_targets(1:2,j),f)
    CALL device%fe_rep%mesh%jacobian(cells(coffset+j),f,goptmp,v)
    CALL psi_geval%interp(cells(coffset+j),f,goptmp,gpsi)
    err_mat(roffset+j,i)=(-gpsi(2)*self%mirnov_targets(3,j) + gpsi(1)*self%mirnov_targets(4,j))/self%mirnov_targets(1,j)
  END DO
END DO
DO i=1,device%ncoils
  err_mat(:,device%ncoils+1)=err_mat(:,device%ncoils+1) &
    + device%coil_vcont(i)*err_mat(:,i)
END DO
!---Build L-S Matrix (plasma)
DO i=1,ndof_plasma
  psi_eval%u=>plasma_psi(i)%f
  CALL psi_eval%setup(device%fe_rep)
  CALL psi_geval%shared_setup(psi_eval)
  DO j=1,self%isoflux_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells((j-1)*2+1),self%isoflux_targets(1:2,j),f)
    CALL psi_eval%interp(cells((j-1)*2+1),f,goptmp,pol_val)
    err_mat(j,device%ncoils+1+i)=pol_val(1)
  END DO
  DO j=1,self%isoflux_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells((j-1)*2+2),self%isoflux_targets(4:5,j),f)
    CALL psi_eval%interp(cells((j-1)*2+2),f,goptmp,pol_val)
    err_mat(j,device%ncoils+1+i)=err_mat(j,device%ncoils+1+i)-pol_val(1)
  END DO
  roffset=self%isoflux_ntargets
  coffset=2*self%isoflux_ntargets
  DO j=1,self%flux_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%flux_targets(1:2,j),f)
    CALL psi_eval%interp(cells(coffset+j),f,goptmp,pol_val)
    err_mat(roffset+j,device%ncoils+1+i)=pol_val(1)
  END DO
  roffset=roffset+self%flux_ntargets
  coffset=coffset+self%flux_ntargets
  DO j=1,self%saddle_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%saddle_targets(1:2,j),f)
    CALL device%fe_rep%mesh%jacobian(cells(coffset+j),f,goptmp,v)
    CALL psi_geval%interp(cells(coffset+j),f,goptmp,gpsi)
    err_mat(roffset+2*(j-1)+1,device%ncoils+1+i)=gpsi(1)!*self%saddle_targets(3,j)
    err_mat(roffset+2*(j-1)+2,device%ncoils+1+i)=gpsi(2)!*self%saddle_targets(3,j)
  END DO
  roffset=roffset+2*self%saddle_ntargets
  coffset=coffset+self%saddle_ntargets
  DO j=1,self%mirnov_ntargets
    CALL bmesh_findcell(device%fe_rep%mesh,cells(coffset+j),self%mirnov_targets(1:2,j),f)
    CALL device%fe_rep%mesh%jacobian(cells(coffset+j),f,goptmp,v)
    CALL psi_geval%interp(cells(coffset+j),f,goptmp,gpsi)
    err_mat(roffset+j,device%ncoils+1+i)=(-gpsi(2)*self%mirnov_targets(3,j) + gpsi(1)*self%mirnov_targets(4,j))/self%mirnov_targets(1,j)
  END DO
END DO
!---Enforce difference of fluxes
wt_max=MAXVAL(wt_tmp)
wt_min=device%isoflux_grad_wt_lim*wt_max
DO j=1,self%isoflux_ntargets
  err_mat(j,:)=err_mat(j,:)*self%isoflux_targets(3,j)*wt_max/MAX(wt_min,wt_tmp(j))
  rhs(j)=rhs(j)*self%isoflux_targets(3,j)*wt_max/MAX(wt_min,wt_tmp(j))
END DO
DEALLOCATE(wt_tmp)
!---Apply weights to flux constraints
roffset=self%isoflux_ntargets
DO j=1,self%flux_ntargets
  err_mat(roffset+j,:)=err_mat(roffset+j,:)*self%flux_targets(4,j)
  rhs(roffset+j)=rhs(roffset+j)*self%flux_targets(4,j)
END DO
! Saddle weights applied above
roffset=roffset+self%flux_ntargets
DO j=1,self%saddle_ntargets
  err_mat(roffset+2*(j-1)+1,:)=err_mat(roffset+2*(j-1)+1,:)*self%saddle_targets(3,j)
  err_mat(roffset+2*(j-1)+2,:)=err_mat(roffset+2*(j-1)+2,:)*self%saddle_targets(3,j)
  rhs(roffset+2*(j-1)+1)=rhs(roffset+2*(j-1)+1)*self%saddle_targets(3,j)
  rhs(roffset+2*(j-1)+2)=rhs(roffset+2*(j-1)+2)*self%saddle_targets(3,j)
END DO
!---Apply weights to Mirnov constraints
roffset=roffset+2*self%saddle_ntargets
DO j=1,self%mirnov_ntargets
  err_mat(roffset+j,:)=err_mat(roffset+j,:)*self%mirnov_targets(6,j)
  rhs(roffset+j)=rhs(roffset+j)*self%mirnov_targets(6,j)
END DO
!---Coil regularization
roffset=roffset+self%mirnov_ntargets
DO i=1,self%nregularize
  DO j=1,device%ncoils
    err_mat(roffset+i,j)=self%coil_reg_mat(i,j)
  END DO
  err_mat(roffset+i,device%ncoils+1)=self%coil_reg_mat(i,device%ncoils+1)
  rhs(roffset+i)=-self%coil_reg_targets(i)
END DO
!---Add plasma terms
IF(PRESENT(plasma_terms))THEN
  DO j=1,nCon_plasma
    err_mat(nCon-nCon_plasma+j,nDof-nDof_plasma+1:nDof)=-plasma_terms(j,:)*self%device%target_weights(j)
    rhs(nCon-ncon_plasma+j)=plasma_targets(j)*self%device%target_weights(j)
  END DO
END IF
! !---Convert appropriate terms to voltages
! ! L*(I^1-I^0)/dt + R*I^1 = V
! ! (L+dt*R)*I^1 = dt*V + L*I^0 - L*I_i^1
! ! I^1 = (L+dt*R)^-1 * (dt*V + L*I^0 - L*I_i^1)
! !
! ! Vcoil RHS (for coil i)
! ! ((L+dt*R)^-1 * (L*I^0))_i
! ! Vcoil LHS (for coil i; sum over voltage coils j)
! ! ((L+dt*R)^-1 * (dt*V_i))_j
! ! Icoil LHS (for coil i; sum over voltage coils j)
! ! ((L+dt*R)^-1 * (-L*I_i))_j
! ! coil_rhs = MATMUL(coil_op_inv,MATMUL(Lcoil,I_last))
! ! FOR i in vcoils: rhs(1:roffset) = rhs(1:roffset) + err_mat(1:roffset,i)*coil_rhs(i)
! ! FOR i in vcoils: err_mat(1:roffset,i) = err_mat(1:roffset,i) + FOR j in vcoils: err_mat(1:roffset,j)*dt*coil_op_inv(j,i)
! ! FOR i in icoils: err_mat(1:roffset,i) = err_mat(1:roffset,i) + FOR j in vcoils: err_mat(1:roffset,j)*DOT_PRODUCT(coil_op_inv(j,:),-Lcoil(:,i))
! IF(ANY(self%Rcoils>0.d0))THEN
!   ALLOCATE(coil_op_inv(self%ncoils,self%ncoils))
!   coil_op_inv=0.d0
!   DO i=1,self%ncoils
!     IF(self%Rcoils(i)>0.d0)THEN
!       DO j=i,self%ncoils
!         IF(self%Rcoils(j)>0.d0)THEN
!           coil_op_inv(i,j) = self%Lcoils(i,j)
!           coil_op_inv(j,i) = self%Lcoils(i,j)
!           IF(i==j)coil_op_inv(i,j) = coil_op_inv(i,j) + self%dt*self%Rcoils(i)
!         END IF
!       END DO
!     ELSE
!       coil_op_inv(i,i)=1.d0
!     END IF
!   END DO
!   pm_save=oft_env%pm; oft_env%pm=.FALSE.
!   CALL lapack_matinv(self%ncoils,coil_op_inv,ierr)
!   oft_env%pm=pm_save
!   !
!   ALLOCATE(coil_rhs(self%ncoils+1),wt_tmp(self%ncoils))
!   coil_rhs = 0.d0
!   wt_tmp = self%coils_dt(1:self%ncoils)
!   ! DO i=1,self%ncoils
!   !   IF(self%Rcoils(i)<=0.d0)wt_tmp(i)=0.d0
!   ! END DO
!   coil_rhs(1:self%ncoils) = MATMUL(coil_op_inv,MATMUL(self%Lcoils(1:self%ncoils,1:self%ncoils),wt_tmp))
!   !
!   ALLOCATE(err_mat_old(nCon,self%ncoils+1))
!   err_mat_old = err_mat
!   DO i=1,self%ncoils
!     IF(self%Rcoils(i)>0.d0)THEN
!       err_mat(1:roffset,i)=0.d0
!       rhs(1:roffset) = rhs(1:roffset) - err_mat_old(1:roffset,i)*coil_rhs(i)
!       DO j=1,self%ncoils
!         IF(self%Rcoils(j)>0.d0)err_mat(1:roffset,i) = err_mat(1:roffset,i) + err_mat_old(1:roffset,j)*self%dt*coil_op_inv(j,i)*mu0
!       END DO
!     ELSE
!       ! DO j=1,self%ncoils
!       !   IF(self%Rcoils(j)>0.d0)err_mat(1:roffset,i) = err_mat(1:roffset,i) - err_mat_old(1:roffset,j)*DOT_PRODUCT(coil_op_inv(j,:),self%Lcoils(1:self%ncoils,i))
!       ! END DO
!     END IF
!   END DO
!   DEALLOCATE(err_mat_old,coil_rhs,coil_op_inv,wt_tmp)
! END IF
!---Solve L-S system
IF(ASSOCIATED(device%coil_bounds))THEN
  BLOCK
  INTEGER(4) :: nsetp
  INTEGER(4), ALLOCATABLE, DIMENSION(:) :: index
  REAL(8) :: rnorm
  REAL(8), ALLOCATABLE, DIMENSION(:) :: w
  REAL(8), ALLOCATABLE, DIMENSION(:,:) :: bounds
  ALLOCATE(w(nDof),index(nDof),bounds(2,nDof))
  bounds(1,:)=-1.d99
  bounds(2,:)=1.d99
  bounds(:,1:device%ncoils+1)=device%coil_bounds
  CALL bvls(nCon,nDof,err_mat,rhs, &
    bounds,currs,rnorm,nsetp,w,index,ierr)
  ! WRITE(*,*)ierr,currs
  DEALLOCATE(w,index,bounds)
  END BLOCK
ELSE
  err_inv=MATMUL(TRANSPOSE(err_mat),err_mat)
  CALL lapack_matinv(nDof,err_inv,ierr,pm=.FALSE.)
  currs=MATMUL(err_inv,MATMUL(TRANSPOSE(err_mat),rhs))
END IF
!---Add coil/conductor fields to IC
self%vcontrol_val=-currs(device%ncoils+1)
IF(device%dt>0.d0)THEN
  ALLOCATE(coil_rhs(device%ncoils),wt_tmp(device%ncoils))
  wt_tmp=(-currs(1:device%ncoils)-device%coils_dt(1:device%ncoils))/device%dt
  coil_rhs = MATMUL(device%Lcoils,wt_tmp)
  DO i=1,device%ncoils
    IF(device%Rcoils(i)>0.d0)THEN
      device%coils_volt(i)=coil_rhs(i)+device%Rcoils(i)*(-currs(i))
      ! device%coils_volt(i)=-currs(i)
    ELSE
      self%coil_currs(i)=-currs(i)
    END IF
  END DO
  DEALLOCATE(coil_rhs,wt_tmp)
ELSE
  DO i=1,device%ncoils
    self%coil_currs(i)=-currs(i)
  END DO
END IF
IF(PRESENT(plasma_terms))THEN
  plasma_targets(1:nDof_plasma)=-currs(nDof-ndof_plasma+1:nDof)
END IF
DEALLOCATE(err_mat,err_inv,rhs,currs,cells)
CALL psi_eval%delete
CALL psi_geval%delete
CALL psi_geval2%delete
end subroutine gs_fit_isoflux
!------------------------------------------------------------------------------
!> Setup G-S solver object for a new solve
!!
!! Allocates the work vectors, evaluates the plasma source for the current state (\f$ \psi \f$, profiles
!! and scale factors) and resolves conflicting targets. Changes to the state or the profiles after this
!! call only enter through the source evaluation at the end of the next @ref gs_step. If the solver is
!! already set up its previous state is released first, so `equil` must then be the same equilibrium
!------------------------------------------------------------------------------
subroutine create_gs_solver(self,factory,equil,lin_step,ierr)
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
class(oft_gs_solver), intent(inout) :: self !< G-S solver object
class(gs_factory), intent(inout) :: factory !< G-S factory/device object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
logical, optional, intent(in) :: lin_step !< Solver takes a single frozen-source step (see @ref gs_lin_solve)?
integer(i4), optional, intent(out) :: ierr !< Error flag (-10 if the initial flux is non-finite, solver not set up)
integer(i4) :: j
CHARACTER(LEN=80) :: err_reason
IF(self%initialized)CALL self%delete(equil)
IF(PRESENT(ierr))ierr=0
self%lin_step=.FALSE.
IF(PRESENT(lin_step))self%lin_step=lin_step
self%converged=.FALSE.
self%ierr=0
self%nl_its=0
self%tmap_fails=0
self%aa_its=0
equil%skip_targets=.FALSE.
equil%prof_failed=.FALSE.
IF(TRIM(factory%lu_solver%package)=='none')THEN
  CALL oft_abort("LU solver required for GS solve","gs_solve",__FILE__)
ELSE
  IF(.NOT.ASSOCIATED(factory%lu_solver%A))THEN
    factory%lu_solver%A=>factory%dels
    ALLOCATE(factory%lu_solver%sec_rhs(equil%psi%n,2))
  END IF
END IF
!---Start from a nonzero FFP scale with a Dflux target (the FF' load, and so its response, scale with it)
IF(equil%dflux_target>-1.d98.AND.ABS(equil%ffp_scale)<1.d-8)equil%ffp_scale=1.d0
!---
ALLOCATE(self%vals_tmp(equil%psi%n))
!---Refuse to start from a non-finite flux state (every flux-surface trace would fail, every
!---iteration, until "maxits"); nothing has been modified yet, so return directly
CALL equil%psi%get_local(self%vals_tmp)
IF(.NOT.ALL(ieee_is_finite(self%vals_tmp)))THEN
  DEALLOCATE(self%vals_tmp)
  self%ierr=-10
  CALL oft_warn('gs_solve: initial flux is non-finite (NaN/Inf), solve not started')
  IF(PRESENT(ierr))THEN
    ierr=self%ierr
  ELSE
    err_reason=gs_err_reason(self%ierr)
    WRITE(*,'(3A)')oft_indent,'Equilibrium solve Failed: ',TRIM(err_reason)
  END IF
  RETURN
END IF
self%initialized=.TRUE.
CALL equil%psi%new(self%tmp_vec)
CALL equil%psi%new(self%psip)
CALL equil%psi%new(self%psiin)
CALL self%psiin%add(0.d0,1.d0,equil%psi)
CALL self%psip%add(0.d0,1.d0,equil%psi)
self%ffp_scale_in=equil%ffp_scale
self%ffp_scale_prev=equil%ffp_scale
!---
CALL equil%psi%new(self%rhs)
CALL equil%psi%new(self%rhs_bc)
CALL equil%psi%new(self%psi_bc)
CALL equil%psi%new(self%psi_vac)
CALL equil%psi%new(self%psi_vcont)
CALL equil%psi%new(self%psi_eddy)
CALL equil%psi%new(self%psi_ffp)
CALL equil%psi%new(self%psi_press)
self%t0=omp_get_wtime()
IF(.NOT.factory%free)THEN
  CALL self%rhs_bc%add(0.d0,1.d0,equil%psi)
  CALL self%psi_bc%add(0.d0,1.d0,self%rhs_bc)
  CALL factory%zerob_bc%apply(self%psi_bc)
  CALL self%rhs_bc%add(1.d0,-1.d0,self%psi_bc)
  CALL self%psi_bc%set(0.d0)
  self%pm_save=oft_env%pm; oft_env%pm=.FALSE.
  CALL factory%lu_solver%apply(self%psi_bc,self%rhs_bc)
  oft_env%pm=self%pm_save
  CALL self%rhs_bc%set(0.d0)
END IF
!---Update flux functions
equil%o_point(1)=-1.d0
CALL gs_update_bounds(equil)
IF(ASSOCIATED(equil%torflux))CALL equil%torflux%update(equil)
CALL equil%I%update(equil)
CALL equil%p%update(equil)
IF(ASSOCIATED(equil%P_ani))CALL equil%P_ani%update(equil)
CALL self%count_tmap_fails(equil)
!---Get J_phi source term
CALL gs_source(equil,equil%psi,self%rhs,self%psi_ffp,self%psi_press,self%itor_ffp,self%itor_press,self%estored,self%dflux_ffp,self%dflux_dffp,self%f_quad)
IF(factory%dt>0.d0)THEN
  CALL equil%psi%new(self%psi_dt)
  IF(factory%ncoils>0)THEN
    CALL factory%aug_vec%new(self%psi_aug)
    CALL factory%aug_vec%new(self%tmp_aug)
  END IF
  IF(factory%dt/=factory%dt_last)THEN
    CALL build_dels(factory%dels_dt,factory,"free",factory%dt)
    factory%dt_last=factory%dt
    factory%lu_solver_dt%refactor=.TRUE.
  END IF
  factory%lu_solver_dt%A=>factory%dels_dt
END IF
!---Update vacuum field part
CALL self%psi_vac%set(0.d0)
CALL self%psi_vac%add(1.d0,1.d0,self%psi_bc)
DO j=1,factory%ncoils
  CALL self%psi_vac%add(1.d0,equil%coil_currs(j),factory%psi_coil(j)%f)
END DO
!
CALL self%psi_eddy%set(0.d0)
CALL self%psi_vac%add(1.d0,1.d0,self%psi_eddy)
!
CALL self%psi_vcont%set(0.d0)
DO j=1,factory%ncoils
  CALL self%psi_vcont%add(1.d0,factory%coil_vcont(j),factory%psi_coil(j)%f)
END DO
!---Save input solution
IF(factory%save_visit.AND.(.NOT.self%lin_step).AND.factory%plot_final.AND.(self%eq_count==0))THEN
  CALL factory%xdmf%add_timestep(REAL(self%eq_count,8))
  CALL equil%psi%get_local(self%vals_tmp)
  IF(equil%plasma_bounds(1)<-1.d98)THEN
    CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi')
  ELSE
    CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp-equil%plasma_bounds(1),factory%xdmf,'Psi')
  END IF
  CALL self%psi_vac%get_local(self%vals_tmp)
  CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi_vac')
  CALL self%psi_eddy%get_local(self%vals_tmp)
  CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi_eddy')
  CALL self%psi_vcont%get_local(self%vals_tmp)
  self%vals_tmp=self%vals_tmp*equil%vcontrol_val
  CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi_vcont')
END IF
!---
self%nl_res=1.d99
self%dflux_limited=.FALSE.
self%pnorm0 = equil%p_scale
self%pnormp = equil%p_scale
self%R0_in = equil%o_point(1)
self%Z0_in = equil%o_point(2)
self%cell=0
IF(equil%R0_target>0.d0)THEN
  IF((equil%estore_target>0.d0).OR.(equil%dflux_target>-1.d98).OR.(equil%pax_target>0.d0).OR.(equil%Ip_ratio_target>-1.d98))THEN
    CALL oft_warn("Conflicting pressure targets specified, ignoring R0_target")
    equil%R0_target=-1.d0
  END IF
END IF
IF((equil%estore_target>0.d0).AND.((equil%dflux_target>-1.d98).OR.(equil%pax_target>0.d0).OR.(equil%Ip_ratio_target>-1.d98)))THEN
  CALL oft_warn("Conflicting pressure targets specified, ignoring estore_target")
  equil%estore_target=-1.d0
END IF
IF((equil%dflux_target>-1.d98).AND.((equil%pax_target>0.d0).OR.(equil%Ip_ratio_target>-1.d98)))THEN
  CALL oft_warn("Conflicting pressure targets specified, ignoring dflux_target")
  equil%dflux_target=-1.d99
END IF
IF((equil%pax_target>0.d0).AND.(equil%Ip_ratio_target>-1.d98))THEN
  CALL oft_warn("Conflicting pressure targets specified, ignoring pax_target")
  equil%pax_target=-1.d0
END IF
IF((equil%Z0_target>-1.d98).AND.ALL(factory%target_weights<0.d0))THEN
  IF(equil%isoflux_ntargets>0.OR.equil%flux_ntargets>0)THEN
    CALL oft_warn("Z0_target and isoflux_targets specified, ignoring Z0_target")
    equil%Z0_target=-1.d99
    equil%vcontrol_val=0.d0
  END IF
END IF
NULLIFY(self%saddle_save)
IF(((equil%R0_target>0.d0).OR.(equil%Z0_target>-1.d98)).AND.ALL(factory%target_weights>0.d0))THEN
  IF(equil%saddle_ntargets>0)THEN
    self%saddle_save=>equil%saddle_targets
  ELSE
    ALLOCATE(self%saddle_save(1,1))
  END IF
  equil%saddle_ntargets=equil%saddle_ntargets+1
  ALLOCATE(equil%saddle_targets(3,equil%saddle_ntargets))
  IF(equil%saddle_ntargets>1)equil%saddle_targets(:,1:equil%saddle_ntargets-1)=self%saddle_save
  equil%saddle_targets(3,equil%saddle_ntargets)=factory%target_weights(3)
END IF
end subroutine create_gs_solver
!------------------------------------------------------------------------------
!> Release work vectors and restore equilibrium state modified by @ref create_gs_solver
!!
!! Results of the last solve (`nl_its`, `ierr`) and the plot counter are kept. No effect if the solver is not set up
!------------------------------------------------------------------------------
subroutine destroy_gs_solver(self,equil)
class(oft_gs_solver), intent(inout) :: self !< G-S solver object
class(gs_equil), optional, intent(inout) :: equil !< G-S equilibrium object used in setup (omit if it may no longer exist)
IF(.NOT.self%initialized)RETURN
CALL self%delete_aa
CALL self%rhs%delete
CALL self%psip%delete
CALL self%psiin%delete
CALL self%rhs_bc%delete
CALL self%psi_bc%delete
CALL self%psi_vac%delete
CALL self%psi_vcont%delete
CALL self%psi_eddy%delete
CALL self%psi_ffp%delete
CALL self%psi_press%delete
CALL self%tmp_vec%delete
DEALLOCATE(self%rhs,self%psip,self%psiin)
DEALLOCATE(self%rhs_bc,self%psi_bc,self%psi_ffp,self%psi_press,self%psi_vac,self%psi_vcont)
DEALLOCATE(self%vals_tmp,self%psi_eddy,self%tmp_vec)
CALL self%psi_geval%delete
!---Time-dependent vectors (the time step may have changed since setup, so check the vectors themselves)
IF(ASSOCIATED(self%psi_dt))THEN
  CALL self%psi_dt%delete
  DEALLOCATE(self%psi_dt)
END IF
IF(ASSOCIATED(self%psi_aug))THEN
  CALL self%psi_aug%delete
  CALL self%tmp_aug%delete
  DEALLOCATE(self%psi_aug,self%tmp_aug)
END IF
!---Remove temporary saddle target
IF(ASSOCIATED(self%saddle_save))THEN
  IF(PRESENT(equil))THEN
    DEALLOCATE(equil%saddle_targets)
    equil%saddle_ntargets=equil%saddle_ntargets-1
    IF(equil%saddle_ntargets>0)THEN
      equil%saddle_targets=>self%saddle_save
    ELSE
      DEALLOCATE(self%saddle_save)
    END IF
  ELSE
    DEALLOCATE(self%saddle_save)
  END IF
  NULLIFY(self%saddle_save)
END IF
IF(PRESENT(equil))equil%skip_targets=.FALSE.
self%converged=.FALSE.
self%initialized=.FALSE.
end subroutine destroy_gs_solver
!------------------------------------------------------------------------------
!> Setup Anderson acceleration for the next iteration
!!
!! Called every iteration, as inputs can change between calls to @ref gs_step. The history describes the
!! iteration with the inputs it was built from, so it is discarded if any input changed since the last
!! iteration (see `input_count` in @ref gs_factory and @ref gs_equil), and rebuilt if the parts of the iterate,
!! the depth or the under-relaxation changed
!------------------------------------------------------------------------------
subroutine gs_solver_setup_aa(self,factory,equil)
class(oft_gs_solver), target, intent(inout) :: self !< G-S solver object
class(gs_factory), intent(in) :: factory !< G-S factory/device object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
integer(i4) :: ia,mdepth,nvec
real(r8) :: beta(4)
logical :: aa_on,use_eddy,use_vac,use_scale
mdepth=MIN(factory%aa_depth,gs_aa_max_depth)
!---Not used for fixed-boundary solves without an F offset: these are eigenvalue (power) iterations, where the flux
!---is normalized every iteration and the eigenvalue is carried by the F*F' scale (not part of the iterate), nor for
!---a frozen-source step (a single unrelaxed update, with no history to combine)
aa_on=(mdepth>0).AND.(factory%free.OR.(equil%I%f_offset/=0.d0)).AND.(.NOT.self%lin_step)
use_eddy=aa_on.AND.(factory%dt>0.d0).AND.(equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0)
use_vac=aa_on.AND.((equil%R0_target>0.d0).OR.(equil%Z0_target>-1.d98)).AND.(.NOT.ALL(factory%target_weights>0.d0))
use_scale=aa_on.AND.(equil%mode==0)
IF(self%aa_on.AND.ANY(self%aa_inputs/=[factory%input_count,equil%input_count]))CALL self%aa%reset
self%aa_inputs=[factory%input_count,equil%input_count]
IF(aa_on.AND.self%aa_on)THEN
  nvec=1+COUNT([use_eddy,use_vac,use_scale])
  IF((nvec==self%aa_nvec).AND.(use_scale.EQV.(self%aa_iscale>0)) &
    .AND.(use_eddy.EQV.(.NOT.ASSOCIATED(self%eddy_fit,self%psi_eddy))) &
    .AND.(use_vac.EQV.(.NOT.ASSOCIATED(self%vac_fit,self%psi_vac))) &
    .AND.(mdepth==self%aa%depth).AND.(self%aa%beta(1)==1.d0-factory%urf))RETURN
END IF
CALL self%delete_aa
self%eddy_fit=>self%psi_eddy
self%vac_fit=>self%psi_vac
IF(.NOT.aa_on)RETURN
self%aa_on=.TRUE.
self%aa_nvec=1
self%aa_x(1)%f=>self%psip
self%aa_g(1)%f=>equil%psi
!---Fields from the previous iteration that the next Picard update uses are also part of the iterate (`aa_lagged`):
!---wall eddy flux (coil fit with time dependence) and vacuum flux (hard O-point target rows). The iterate holds
!---copies (`aa_x`, accelerated values in `aa_g`) used only in the target fit, so that `psi_eddy` and `psi_vac`
!---(convergence check and output) always correspond to the current coil and eddy currents.
IF(use_eddy)THEN
  self%aa_nvec=self%aa_nvec+1
  self%aa_lagged(self%aa_nvec)%f=>self%psi_eddy
END IF
IF(use_vac)THEN
  self%aa_nvec=self%aa_nvec+1
  self%aa_lagged(self%aa_nvec)%f=>self%psi_vac
END IF
DO ia=2,self%aa_nvec
  CALL equil%psi%new(self%aa_x(ia)%f)
  CALL equil%psi%new(self%aa_g(ia)%f)
  CALL self%aa_g(ia)%f%add(0.d0,1.d0,self%aa_lagged(ia)%f)
END DO
IF(use_eddy)self%eddy_fit=>self%aa_x(2)%f
IF(use_vac)self%vac_fit=>self%aa_x(self%aa_nvec)%f
!---With F' profiles (mode 0) the F*F' source is quadratic in the F' scale factor, which is then also carried from
!---the previous iteration and is part of the iterate (a single weighted value)
IF(use_scale)THEN
  self%aa_nvec=self%aa_nvec+1
  self%aa_iscale=self%aa_nvec
  CALL native_vector_create_local(self%aa_x(self%aa_iscale)%f,1)
  CALL native_vector_create_local(self%aa_g(self%aa_iscale)%f,1)
END IF
!---Only the flux is under-relaxed (as in the Picard update)
beta=1.d0
beta(1)=1.d0-factory%urf
CALL self%aa%setup(self%aa_g(1:self%aa_nvec),mdepth,beta(1:self%aa_nvec),gs_aa_rcond)
end subroutine gs_solver_setup_aa
!------------------------------------------------------------------------------
!> Release Anderson acceleration
!------------------------------------------------------------------------------
subroutine gs_solver_delete_aa(self)
class(oft_gs_solver), intent(inout) :: self !< G-S solver object
integer(i4) :: ia
IF(self%aa_on)THEN
  CALL self%aa%delete ! Before the F' scale vectors, whose seams its vectors share
  DO ia=2,self%aa_nvec
    IF(ia==self%aa_iscale)THEN
      CALL native_vector_destroy_local(self%aa_x(ia)%f)
      CALL native_vector_destroy_local(self%aa_g(ia)%f)
      CYCLE
    END IF
    CALL self%aa_x(ia)%f%delete
    CALL self%aa_g(ia)%f%delete
    DEALLOCATE(self%aa_x(ia)%f,self%aa_g(ia)%f)
  END DO
END IF
self%aa_on=.FALSE.
self%aa_nvec=0
self%aa_iscale=0
self%aa_wscale=1.d0
self%aa_hold_prev=.FALSE.
NULLIFY(self%eddy_fit,self%vac_fit)
end subroutine gs_solver_delete_aa
!------------------------------------------------------------------------------
!> Track consecutive toroidal flux map failures
!------------------------------------------------------------------------------
subroutine gs_solver_count_tmap_fails(self,equil)
class(oft_gs_solver), intent(inout) :: self !< G-S solver object
class(gs_equil), intent(in) :: equil !< G-S equilibrium object
IF(equil%torflux_ierr==0)THEN
  self%tmap_fails=0
ELSE
  self%tmap_fails=self%tmap_fails+1
END IF
end subroutine gs_solver_count_tmap_fails
!------------------------------------------------------------------------------
!> Take a single Picard iteration of the nonlinear Grad-Shafranov solve (or the full frozen-source step
!! if set up with `lin_step`)
!------------------------------------------------------------------------------
subroutine gs_step(self,factory,equil,i,converged,ierr)
USE, INTRINSIC :: ieee_arithmetic, ONLY: ieee_is_finite
class(oft_gs_solver), intent(inout) :: self !< G-S solver object
class(gs_factory), intent(inout) :: factory !< G-S factory/device object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
integer(i4), intent(in) :: i !< Iteration number (starting from 1)
logical, intent(out) :: converged !< Is the new state converged?
integer(i4), optional, intent(out) :: ierr !< Error flag
REAL(r8) :: ffp_step,ffp_step0,fsamp,f2samp,f2drop,fpsamp,fp_prev,f_range(2),psi_lo,psi_hi,psi_mid
REAL(r8), ALLOCATABLE :: psi_samp(:),psi_knots(:)
INTEGER(i4), ALLOCATABLE :: samp_ind(:)
integer(i4) :: j,ibis,nsamp,ierr_loc,error_flag,ia
INTEGER(i4), PARAMETER :: tmap_fail_max = 3 !< Consecutive toroidal flux map failures before the solve fails
CHARACTER(LEN=80) :: err_reason
logical :: fail_test,aa_hold
REAL(r8) :: ffp_scale_x
IF(PRESENT(ierr))ierr=0
converged=.FALSE.
self%converged=.FALSE.
error_flag=0
self%ierr=0
self%nl_its=i
!---A frozen-source step has a single source evaluation, so it must not use a stale toroidal flux map
IF((self%tmap_fails>=tmap_fail_max).OR.(self%lin_step.AND.(self%tmap_fails>0)))THEN
  CALL step_fail(-9)
  RETURN
END IF
IF(equil%prof_failed)THEN
  CALL step_fail(-10)
  RETURN
END IF
CALL self%setup_aa(factory,equil)
self%aa_its=self%aa_its+1 ! Not `i`, which continues when only this solver is set up again
!---Ramp R0 target
self%R0_tmp=(i-1)*(equil%R0_target-self%R0_in)/REAL(factory%nR0_ramp,8) + self%R0_in
self%Z0_tmp=(i-1)*(equil%Z0_target-self%Z0_in)/REAL(factory%nR0_ramp,8) + self%Z0_in
IF((i>factory%nR0_ramp).OR.self%lin_step)self%R0_tmp=equil%R0_target
IF((i>factory%nR0_ramp).OR.self%lin_step)self%Z0_tmp=equil%Z0_target
!---
CALL self%psip%add(0.d0,1.d0,equil%psi)
ffp_scale_x=equil%ffp_scale
DO ia=2,self%aa_nvec
  IF(ia==self%aa_iscale)CYCLE
  CALL self%aa_x(ia)%f%add(0.d0,1.d0,self%aa_g(ia)%f)
END DO

!---Compute toroidal flux contribution
CALL self%rhs%add(0.d0,1.d0,self%psi_ffp)
CALL factory%zerob_bc%apply(self%rhs)
!---Solve linear system
CALL self%rhs%get_local(self%vals_tmp)
factory%lu_solver%sec_rhs(:,1) = self%vals_tmp
!---Compute pressure contribution
CALL self%rhs%add(0.d0,1.d0,self%psi_press)
CALL factory%zerob_bc%apply(self%rhs)
self%pm_save=oft_env%pm; oft_env%pm=.FALSE.
self%t1=omp_get_wtime()
factory%lu_solver%nrhs=2
CALL self%psi_press%set(0.d0)
CALL factory%lu_solver%apply(self%psi_press,self%rhs)
CALL self%psi_ffp%restore_local(factory%lu_solver%sec_rhs(:,1))
IF(ABS(equil%ffp_scale)>TINY(equil%ffp_scale)*1.d2)CALL self%psi_ffp%scale(1.d0/equil%ffp_scale)
factory%lu_solver%nrhs=1
factory%timing(3)=factory%timing(3)+(omp_get_wtime()-self%t1)
oft_env%pm=self%pm_save

self%param_mat=0.d0
self%param_rhs=0.d0
self%dflux_limited=.FALSE.
IF(factory%dipole_mode.OR.factory%mirror_mode)THEN
  self%param_mat(1,1)=1.d0
  self%param_rhs(1)=0.d0
ELSE
  IF(equil%skip_targets.OR.(.NOT.equil%has_plasma))THEN ! Plasma targets do not apply to a vacuum solve
    self%param_mat(1,1)=1.d0
    self%param_rhs(1)=equil%ffp_scale
  ELSE
    IF(equil%Ip_target>0.d0)THEN
      self%param_mat(1,:)=[self%itor_ffp,self%itor_press,0.d0]
      self%param_rhs(1)=equil%Ip_target
    ELSE
      self%param_mat(1,1)=1.d0
      self%param_rhs(1)=equil%ffp_scale
    END IF
  END IF
END IF

!---Get desired O-point location for linear fit
self%cell=0
self%pt=equil%o_point
IF(equil%R0_target>0.d0)self%pt(1)=self%R0_tmp
IF(equil%Z0_target>-1.d98)self%pt(2)=self%Z0_tmp
CALL bmesh_findcell(factory%fe_rep%mesh,self%cell,self%pt,self%f)
CALL factory%fe_rep%mesh%jacobian(self%cell,self%f,self%goptmp,self%v)

!---Add row for radial control (beta)
IF(factory%dipole_mode)THEN
  IF(equil%pax_target>0.d0.AND.equil%has_plasma)THEN ! Plasma targets do not apply to a vacuum solve
    self%param_mat(2,2)=-1.d99
    self%param_rhs(2)=equil%plasma_bounds(2)
    DO j=1,101
      IF(self%param_mat(2,2)<ABS(equil%P%f((equil%plasma_bounds(1)-equil%plasma_bounds(2))*REAL(j-1,8)/1.d2+equil%plasma_bounds(2))))THEN
        self%param_mat(2,2)=ABS(equil%P%f((equil%plasma_bounds(1)-equil%plasma_bounds(2))*REAL(j-1,8)/1.d2+equil%plasma_bounds(2)))
        self%param_rhs(2)=(equil%plasma_bounds(1)-equil%plasma_bounds(2))*REAL(j-1,8)/1.d2+equil%plasma_bounds(2)
      END IF
    END DO
    self%param_mat(2,2)=equil%P%f(self%param_rhs(2))
    self%param_rhs(2)=equil%pax_target
  ELSE
    self%param_mat(2,2)=1.d0
    self%param_rhs(2)=equil%p_scale
  END IF
ELSE
  IF(equil%skip_targets)THEN
    IF(ALL(factory%target_weights>0.d0))CALL oft_abort("Soft targets are not compatible with externally-handled targets", &
      "gs_step",__FILE__)
    self%param_mat(2,2)=1.d0
    self%param_rhs(2)=equil%p_scale
  ELSE
    IF(equil%R0_target>0.d0)THEN
      IF(ALL(factory%target_weights>0.d0))THEN
        equil%saddle_targets(1:2,equil%saddle_ntargets)=self%pt
      ELSE
        !
        self%psi_geval%u=>self%vac_fit
        CALL self%psi_geval%setup(factory%fe_rep)
        CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi0)
        self%param_rhs(2)=-self%gpsi0(1)
        !
        self%psi_geval%u=>self%psi_vcont
        CALL self%psi_geval%setup(factory%fe_rep)
        CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi0)
        self%psi_geval%u=>self%psi_ffp
        CALL self%psi_geval%setup(factory%fe_rep)
        CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi1)
        self%psi_geval%u=>self%psi_press
        CALL self%psi_geval%setup(factory%fe_rep)
        CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi2)
        self%param_mat(2,:)=[self%gpsi1(1),self%gpsi2(1),self%gpsi0(1)]
      END IF
    ELSE IF(.NOT.equil%has_plasma)THEN ! Plasma targets do not apply to a vacuum solve
      self%param_mat(2,2)=1.d0
      self%param_rhs(2)=equil%p_scale
    ELSE IF(equil%dflux_target>-1.d98)THEN
      IF(self%dflux_dffp/=0.d0)THEN
        ! Diamagnetic flux linearized in ffp_scale at fixed psi: dflux + d(dflux)/d(ffp_scale)*(ffp_scale_new-ffp_scale) = target
        ffp_step=(equil%dflux_target-self%dflux_ffp)/self%dflux_dffp
        ! dflux varies with |F| = SQRT(F0^2 + ffp_scale*f), so the linear step can overshoot and drive F^2
        ! negative: limit it so F^2 falls by at most 75% at any flux on [psi_LCFS,psi_axis], and not below
        ! (F0/10)^2. A target that needs a smaller F^2 keeps the step limited, which blocks convergence (the
        ! solve fails on "maxits"); a limit that costs less than 1E-6 of dflux (round-off steps of a met
        ! target, from a state already below the floor) does not
        IF(equil%mode==1)THEN
          ffp_step0=ffp_step
          ! The limit depends on psi only through f and is concave in f, so it holds at every flux if it holds
          ! at the smallest and largest f. Find them from 101 flux samples and the profile's knots (where f'
          ! may change slope), the stationary points of f between them (by bisection on f'), and the
          ! quadrature points where the source evaluates F^2. This is exact for piecewise-linear F*F'
          !---full_domain (Solov'ev test cases) sets the plasma bounds to sentinels, which are not flux values
          IF(factory%full_domain)CALL oft_abort('Diamagnetic flux target not supported with "full_domain"', &
            'gs_step',__FILE__)
          CALL equil%I%knots(psi_knots)
          ALLOCATE(psi_samp(101+SIZE(psi_knots)),samp_ind(101+SIZE(psi_knots)))
          DO j=0,100
            psi_samp(j+1)=equil%plasma_bounds(1)+(equil%plasma_bounds(2)-equil%plasma_bounds(1))*REAL(j,8)/1.d2
          END DO
          nsamp=101
          DO j=1,SIZE(psi_knots)
            IF((psi_knots(j)-equil%plasma_bounds(1))*(psi_knots(j)-equil%plasma_bounds(2))<0.d0)THEN
              nsamp=nsamp+1
              psi_samp(nsamp)=psi_knots(j)
            END IF
          END DO
          samp_ind=0
          CALL sort_array(psi_samp,samp_ind,nsamp)
          f_range=self%f_quad
          fp_prev=equil%I%fp(psi_samp(1))
          DO j=1,nsamp
            fsamp=equil%I%f(psi_samp(j))
            f_range=[MIN(f_range(1),fsamp),MAX(f_range(2),fsamp)]
            fpsamp=equil%I%fp(psi_samp(j))
            IF(fpsamp*fp_prev<0.d0)THEN
              psi_lo=psi_samp(j-1); psi_hi=psi_samp(j)
              DO ibis=1,50
                psi_mid=(psi_lo+psi_hi)/2.d0
                IF(equil%I%fp(psi_mid)*fp_prev<0.d0)THEN
                  psi_hi=psi_mid
                ELSE
                  psi_lo=psi_mid
                END IF
              END DO
              fsamp=equil%I%f((psi_lo+psi_hi)/2.d0)
              f_range=[MIN(f_range(1),fsamp),MAX(f_range(2),fsamp)]
            END IF
            fp_prev=fpsamp
          END DO
          DEALLOCATE(psi_samp,samp_ind,psi_knots)
          DO j=1,2
            fsamp=f_range(j)
            f2samp=equil%ffp_scale*fsamp+equil%I%f_offset**2
            IF(ffp_step*fsamp<0.d0)THEN
              f2drop=MAX(0.d0,f2samp-MAX(0.25d0*f2samp,1.d-2*equil%I%f_offset**2)) ! Largest allowed decrease
              IF(ABS(ffp_step*fsamp)>f2drop)ffp_step=SIGN(f2drop/ABS(fsamp),ffp_step)
            END IF
          END DO
          IF(ABS(self%dflux_dffp*(ffp_step0-ffp_step))>1.d-6*MAX(ABS(equil%dflux_target),ABS(self%dflux_ffp),TINY(1.d0))) &
            self%dflux_limited=.TRUE.
        END IF
        self%param_rhs(2)=self%dflux_dffp*(equil%ffp_scale+ffp_step)
        self%param_mat(2,:)=[self%dflux_dffp,0.d0,0.d0]
      ELSE
        ! Diamagnetic flux does not depend on ffp_scale (no F*F' source), so an unmet target cannot be reached
        ! and blocks convergence. Hold the scale factor row 1 leaves free: ffp_scale when row 1 sets Ip
        ! (through p_scale if F*F' is zero), otherwise p_scale (row 1 already holds ffp_scale)
        IF(ABS(equil%dflux_target-self%dflux_ffp)>1.d-6*MAX(ABS(equil%dflux_target),ABS(self%dflux_ffp),TINY(1.d0))) &
          self%dflux_limited=.TRUE.
        IF(equil%Ip_target>0.d0)THEN
          self%param_mat(2,1)=1.d0
          self%param_rhs(2)=equil%ffp_scale
        ELSE
          self%param_mat(2,2)=1.d0
          self%param_rhs(2)=equil%p_scale
        END IF
      END IF
    ELSE IF(equil%estore_target>0.d0)THEN
      self%param_rhs(2)=equil%estore_target
      self%param_mat(2,2)=self%estored*3.d0/2.d0
    ELSE IF(equil%pax_target>0.d0)THEN
      self%param_mat(2,2)=equil%P%f(equil%plasma_bounds(2))
      self%param_rhs(2)=equil%pax_target
    ELSE IF(equil%Ip_ratio_target>-1.d98)THEN
      self%param_rhs(2)=0.d0
      self%param_mat(2,:)=[self%itor_ffp,-self%itor_press*equil%Ip_ratio_target,0.d0]
    ELSE
      self%param_mat(2,2)=1.d0
      self%param_rhs(2)=equil%p_scale
    END IF
  END IF
END IF

!---Add row for vertical control
IF(equil%Z0_target>-1.d98)THEN
  IF(ALL(factory%target_weights>0.d0))THEN
    equil%saddle_targets(1:2,equil%saddle_ntargets)=self%pt
  ELSE
    !
    CALL bmesh_findcell(factory%fe_rep%mesh,self%cell,self%pt,self%f)
    CALL factory%fe_rep%mesh%jacobian(self%cell,self%f,self%goptmp,self%v)
    self%psi_geval%u=>self%vac_fit
    CALL self%psi_geval%setup(factory%fe_rep)
    CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi0)
    self%param_rhs(3)=-self%gpsi0(2)
    !
    self%psi_geval%u=>self%psi_vcont
    CALL self%psi_geval%setup(factory%fe_rep)
    CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi0)
    self%psi_geval%u=>self%psi_ffp
    CALL self%psi_geval%setup(factory%fe_rep)
    CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi1)
    self%psi_geval%u=>self%psi_press
    CALL self%psi_geval%setup(factory%fe_rep)
    CALL self%psi_geval%interp(self%cell,self%f,self%goptmp,self%gpsi2)
    self%param_mat(3,:)=[self%gpsi1(2),self%gpsi2(2),self%gpsi0(2)]
  END IF
ELSE
  self%param_mat(3,3)=1.d0
  self%param_rhs(3)=0.d0
END IF
self%mat_save=self%param_mat(1:2,1:2)

! Create plasma poloidal flux
CALL equil%psi%set(0.d0)
IF(ALL(factory%target_weights<=0.d0))THEN
  ! Solve for parameters
  CALL lapack_matinv(3,self%param_mat,ierr_loc,pm=.FALSE.)
  IF(ierr_loc/=0)THEN
    CALL step_fail(-6)
    RETURN
  END IF
  self%param_vec=MATMUL(self%param_mat,self%param_rhs)
  equil%ffp_scale=self%param_vec(1)
  equil%p_scale=self%param_vec(2)
  equil%vcontrol_val=self%param_vec(3)
  ! Add to solution
  CALL equil%psi%add(1.d0,equil%ffp_scale,self%psi_ffp,equil%p_scale,self%psi_press)
END IF

! Fit coils if operating in isoflux mode
IF(equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0)THEN
  CALL equil%psi%add(1.d0,1.d0,self%eddy_fit)
  CALL equil%psi%add(1.d0,1.d0,self%psi_bc)
  IF(ALL(factory%target_weights(1:2)>0.d0))THEN
    self%param_psi(1)%f=>self%psi_ffp
    self%param_psi(2)%f=>self%psi_press
    CALL equil%fit_isoflux(self%psip,ierr_loc,self%mat_save,self%param_rhs,self%param_psi)
    IF(ierr_loc/=0)THEN
      CALL step_fail(-7)
      RETURN
    END IF
    equil%ffp_scale=self%param_rhs(1)
    equil%p_scale=self%param_rhs(2)
    CALL equil%psi%add(1.d0,equil%ffp_scale,self%psi_ffp,equil%p_scale,self%psi_press)
  ELSE
    CALL equil%fit_isoflux(self%psip,ierr_loc)
    IF(ierr_loc/=0)THEN
      CALL step_fail(-7)
      RETURN
    END IF
  END IF
  CALL equil%psi%add(1.d0,-1.d0,self%eddy_fit)
  CALL equil%psi%add(1.d0,-1.d0,self%psi_bc)
END IF
!---Update vacuum field part
CALL self%psi_vac%set(0.d0)
CALL self%psi_vac%add(1.d0,1.d0,self%psi_bc)
DO j=1,factory%ncoils
  IF((factory%Rcoils(j)<=0.d0).OR.(factory%dt<0.d0))CALL self%psi_vac%add(1.d0,equil%coil_currs(j),factory%psi_coil(j)%f)
END DO

! Add fixed wall eddy contributions
IF(equil%isoflux_ntargets+equil%flux_ntargets+equil%saddle_ntargets>0)THEN
  !---Update vacuum field part
  CALL self%psi_eddy%set(0.d0)
  CALL self%psi_vac%add(1.d0,1.d0,self%psi_eddy)
END IF

! Add vacuum fields to solution
CALL equil%psi%add(1.d0,1.d0,self%psi_vac)
CALL equil%psi%add(1.d0,equil%vcontrol_val,self%psi_vcont)

! Compute passive eddy currents
IF(factory%dt>0.d0)THEN
  CALL self%psi_dt%set(0.d0)
  CALL self%psi_dt%add(0.d0,-1.d0/factory%dt,equil%psi,1.d0/factory%dt,factory%psi_dt)
  IF(factory%ncoils>0)THEN
    !---Set Vcoil currents at previous step and remove associated flux
    CALL self%psi_dt%get_local(self%vals_tmp)
    IF(ANY(factory%Rcoils>0.d0))THEN
      DO j=1,factory%ncoils
        self%vals_tmp(j)=factory%coils_dt(j)/factory%dt
        IF(factory%Rcoils(j)<=0.d0)CALL self%psi_dt%add(1.d0,equil%coil_currs(j)/factory%dt,factory%psi_coil(j)%f)
      END DO
      self%vals_tmp(factory%ncoils+1)=(factory%coils_dt(factory%ncoils+1)-equil%vcontrol_val)/factory%dt
    ELSE
      self%vals_tmp=0.d0
    END IF
    CALL self%psi_aug%restore_local(self%vals_tmp(1:factory%ncoils+1),2)
    CALL self%psi_dt%get_local(self%vals_tmp)
    CALL self%psi_aug%restore_local(self%vals_tmp,1)
    CALL gs_wall_source(factory,self%psi_aug,self%tmp_aug)
    !---Add voltages for Vcoils
    CALL self%tmp_aug%get_local(self%vals_tmp,2)
    IF(ANY(factory%Rcoils>0.d0))THEN
      DO j=1,factory%ncoils
        IF(factory%Rcoils(j)>0.d0)THEN
          self%vals_tmp(j)=self%vals_tmp(j)+factory%coils_volt(j)
        ELSE
          self%vals_tmp(j)=equil%coil_currs(j)
        END IF
      END DO
      self%vals_tmp(factory%ncoils+1)=0.d0
    ELSE
      self%vals_tmp=0.d0
    END IF
    CALL self%tmp_aug%restore_local(self%vals_tmp(1:factory%ncoils+1),2)
    CALL factory%zerob_bc%apply(self%tmp_aug)
    !---Solve in augmented space (flux + coils)
    CALL self%psi_aug%set(0.d0)
    self%pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL factory%lu_solver_dt%apply(self%psi_aug,self%tmp_aug)
    oft_env%pm=self%pm_save
    CALL self%psi_aug%get_local(self%vals_tmp,1)
    CALL self%psi_dt%restore_local(self%vals_tmp)
    CALL self%psi_eddy%add(1.d0,1.d0,self%psi_dt) ! Set eddy field before coils are added
    CALL self%psi_aug%get_local(self%vals_tmp,2)
    !---Update coil currents in solution for Vcoils
    DO j=1,factory%ncoils
      IF(factory%Rcoils(j)>0.d0)THEN
        equil%coil_currs(j)=self%vals_tmp(j)
        CALL self%psi_dt%add(1.d0,equil%coil_currs(j),factory%psi_coil(j)%f)
      END IF
    END DO
    IF(factory%Rcoils(factory%ncoils+1)>0.d0)THEN
      equil%vcontrol_val=self%vals_tmp(factory%ncoils+1)
      CALL self%psi_dt%add(1.d0,equil%vcontrol_val,self%psi_vcont)
    END IF
  ELSE
    CALL gs_wall_source(factory,self%psi_dt,self%tmp_vec)
    CALL factory%zerob_bc%apply(self%tmp_vec)
    !---Solve in augmented space (flux + coils)
    CALL self%psi_dt%set(0.d0)
    self%pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL factory%lu_solver_dt%apply(self%psi_dt,self%tmp_vec)
    oft_env%pm=self%pm_save
    CALL self%psi_eddy%add(1.d0,1.d0,self%psi_dt)
  END IF
  !---Add flux to solution
  CALL self%psi_vac%add(1.d0,1.d0,self%psi_dt)
  CALL equil%psi%add(1.d0,1.d0,self%psi_dt)
END IF

!---Abort on a non-finite iterate before it reaches the flux-function update (surface tracing)
CALL equil%psi%get_local(self%vals_tmp)
IF(.NOT.(ALL(ieee_is_finite(self%vals_tmp)).AND.ieee_is_finite(equil%ffp_scale) &
  .AND.ieee_is_finite(equil%p_scale).AND.ieee_is_finite(equil%vcontrol_val)))THEN
  WRITE(err_reason,'(I6)')i
  CALL oft_warn('gs_solve: non-finite flux or scale factor at iteration '//TRIM(ADJUSTL(err_reason)))
  CALL step_fail(-10)
  RETURN
END IF
!---Check for scale issues
self%psimax=maxval(ABS(self%vals_tmp))
fail_test=self%psimax<gs_epsilon
fail_test=fail_test.OR.((equil%plasma_bounds(2) < equil%plasma_bounds(1)).AND.equil%has_plasma)
fail_test=fail_test.OR.((equil%o_point(1) < factory%rmin).AND.equil%has_plasma)
IF(fail_test)THEN
  ! WRITE(*,*)psimax,equil%plasma_bounds,equil%o_point
  IF(self%psimax<gs_epsilon)error_flag=-2
  IF((equil%plasma_bounds(2) < equil%plasma_bounds(1)).AND.equil%has_plasma)error_flag=-3
  IF((equil%o_point(1) < factory%rmin).AND.equil%has_plasma)error_flag=-4
  ! WRITE(*,*)error_flag
  CALL step_fail(error_flag)
  RETURN
END IF
!---Under-relax solution (Picard; none for a frozen-source step), or Anderson-accelerated update
IF(self%aa_on)THEN
  !---Discard history from early iterations and while (or just after) the map changes
  !---(O-point targets being ramped, or the diamagnetic flux step limited), the toroidal flux map is stale or a
  !---profile carries lagged state
  aa_hold=(self%tmap_fails>0).OR.equil%I%lagged_state.OR.equil%P%lagged_state.OR.self%dflux_limited
  IF((equil%R0_target>0.d0).AND.(ABS(self%R0_tmp-equil%R0_target)>1.d-8))aa_hold=.TRUE.
  IF((equil%Z0_target>-1.d98).AND.(ABS(self%Z0_tmp-equil%Z0_target)>1.d-8))aa_hold=.TRUE.
  IF((self%aa_its<gs_aa_start).OR.aa_hold.OR.self%aa_hold_prev)CALL self%aa%reset
  self%aa_hold_prev=aa_hold
  DO ia=2,self%aa_nvec
    IF(ia==self%aa_iscale)CYCLE
    CALL self%aa_g(ia)%f%add(0.d0,1.d0,self%aa_lagged(ia)%f)
  END DO
  !---F' scale factor (mode 0): weighted to the size of the flux, with the weight fixed while history is kept
  IF(self%aa_iscale>0)THEN
    IF(.NOT.self%aa%have_prev)THEN
      self%aa_wscale=self%psip%norm(2)
      IF(ABS(ffp_scale_x)>1.d-8)self%aa_wscale=self%aa_wscale/ABS(ffp_scale_x)
    END IF
    CALL self%aa_x(self%aa_iscale)%f%set(self%aa_wscale*ffp_scale_x)
    CALL self%aa_g(self%aa_iscale)%f%set(self%aa_wscale*equil%ffp_scale)
  END IF
  !---Falls back to the relaxed update if the accelerated one is not finite (non-finite inputs are caught
  !---before the update, or in the next iteration for the lagged fields)
  CALL self%aa%mix(self%aa_x(1:self%aa_nvec),self%aa_g(1:self%aa_nvec))
  IF(self%aa_iscale>0)THEN
    CALL self%aa_g(self%aa_iscale)%f%get_local(self%vals_tmp)
    equil%ffp_scale=self%vals_tmp(1)/self%aa_wscale
  END IF
ELSE IF(.NOT.self%lin_step)THEN
  CALL equil%psi%add(1.d0-factory%urf,factory%urf,self%psip)
END IF
!---Update flux scale for free and fixed boundary
IF(.NOT.factory%free)THEN
  CALL equil%psi%add(1.d0,-1.d0,self%psi_vac)
  CALL equil%psi%add(1.d0,-equil%vcontrol_val,self%psi_vcont)
  CALL factory%zerob_bc%apply(equil%psi)
  IF(equil%I%f_offset==0.d0)THEN
    CALL equil%psi%get_local(self%vals_tmp)
    equil%psimax=MAXVAL(self%vals_tmp)
    CALL equil%psi%scale(1.d0/equil%psimax)
    equil%ffp_scale=SQRT((equil%ffp_scale**2)/equil%psimax)
    equil%psimax=1.d0
  ! ELSE IF(self%Ip_target>0.d0)THEN
  !   itor=self%itor()
  !   IF(itor<=0.d0)THEN
  !     error_flag=-5
  !     EXIT
  !   END IF
  !   ffp_scale_prev=itor/self%Ip_target
  !   CALL self%psi%scale(1.d0/ffp_scale_prev)
  !   self%ffp_scale=SQRT((self%ffp_scale**2)/ffp_scale_prev)
  END IF
  CALL equil%psi%add(1.d0,1.d0,self%psi_vac)
  CALL equil%psi%add(1.d0,equil%vcontrol_val,self%psi_vcont)
  self%ffp_scale_prev=equil%ffp_scale
END IF
!---Update flux functions
CALL gs_update_bounds(equil)
IF(.NOT.(ALL(ieee_is_finite(equil%plasma_bounds)).AND.ALL(ieee_is_finite(equil%o_point))))THEN
  WRITE(err_reason,'(I6)')i
  CALL oft_warn('gs_solve: non-finite plasma bounds or O-point at iteration '//TRIM(ADJUSTL(err_reason)))
  CALL step_fail(-10)
  RETURN
END IF
!---Reject a new state without closed flux surfaces before it is used (gs_update_bounds collapses the bounds
!---when no O-point is found), as a frozen-source step returns it without another source evaluation
IF(equil%has_plasma.AND.(.NOT.(factory%full_domain.OR.factory%dipole_mode.OR.factory%mirror_mode)))THEN
  IF(equil%plasma_bounds(2)<=equil%plasma_bounds(1))THEN
    CALL step_fail(-3)
    RETURN
  END IF
  IF(equil%o_point(1)<factory%rmin)THEN
    CALL step_fail(-4)
    RETURN
  END IF
END IF
IF(ASSOCIATED(equil%torflux))CALL equil%torflux%update(equil)
CALL equil%I%update(equil)
CALL equil%p%update(equil)
IF(ASSOCIATED(equil%P_ani))CALL equil%P_ani%update(equil)
CALL self%count_tmap_fails(equil)
!---Output
IF(factory%save_visit.AND.(.NOT.self%lin_step).AND.factory%plot_step)THEN
  self%eq_count=self%eq_count+1
  CALL factory%xdmf%add_timestep(REAL(self%eq_count,8))
  CALL equil%psi%get_local(self%vals_tmp)
  IF(equil%plasma_bounds(1)<-1.d98)THEN
    CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi')
  ELSE
    CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp-equil%plasma_bounds(1),factory%xdmf,'Psi')
  END IF
  CALL self%psi_vac%get_local(self%vals_tmp)
  CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi_vac')
  CALL self%psi_eddy%get_local(self%vals_tmp)
  CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi_eddy')
  CALL self%psi_vcont%get_local(self%vals_tmp)
  self%vals_tmp=self%vals_tmp*equil%vcontrol_val
  CALL factory%fe_rep%mesh%save_vertex_scalar(self%vals_tmp,factory%xdmf,'Psi_vcont')
END IF
!---A frozen-source step ends here: no new source or residual
IF(self%lin_step)THEN
  IF(equil%prof_failed)THEN ! Flux function update of the new state failed
    CALL step_fail(-10)
  ELSE IF(self%tmap_fails>0)THEN ! Toroidal flux map of the new state failed
    CALL step_fail(-9)
  ELSE
    converged=.TRUE.
  END IF
  self%converged=converged
  RETURN
END IF
!---Update vacuum field part
CALL gs_source(equil,equil%psi,self%rhs,self%psi_ffp,self%psi_press,self%itor_ffp,self%itor_press,self%estored,self%dflux_ffp,self%dflux_dffp,self%f_quad)
!---Compute error in NL function
CALL self%tmp_vec%set(0.d0)
CALL self%tmp_vec%add(0.d0,1.d0,equil%psi,-1.d0,self%psi_vac)
CALL self%tmp_vec%add(1.d0,-equil%vcontrol_val,self%psi_vcont)
CALL factory%dels%apply(self%tmp_vec,self%psip)
CALL self%psip%add(1.d0,-1.d0,self%rhs)
CALL factory%zerob_bc%apply(self%psip)
self%nl_res=self%psip%dot(self%psip)
!---Abort on a non-finite source/residual (e.g. NaN in the updated flux functions)
IF(.NOT.ieee_is_finite(self%nl_res))THEN
  WRITE(err_reason,'(I6)')i
  CALL oft_warn('gs_solve: non-finite source or residual at iteration '//TRIM(ADJUSTL(err_reason)))
  CALL step_fail(-10)
  RETURN
END IF
!---Check if converged
IF((equil%R0_target>0.d0).AND.(ABS(self%R0_tmp-equil%R0_target)>1.d-8))RETURN
IF((equil%Z0_target>-1.d98).AND.(ABS(self%Z0_tmp-equil%Z0_target)>1.d-8))RETURN
IF(self%tmap_fails>0)RETURN ! Do not converge on a stale toroidal flux map
IF(equil%prof_failed)RETURN ! Nor on a failed flux function update (ends the solve on the next step)
IF(self%dflux_limited)RETURN ! Nor while the diamagnetic flux step is limited (target not reached)
converged=(SQRT(self%nl_res)<factory%nl_tol)
self%converged=converged
CONTAINS
!---Flag a failed step
SUBROUTINE step_fail(flag)
INTEGER(i4), INTENT(in) :: flag
self%nl_its=-i
self%ierr=flag
IF(PRESENT(ierr))ierr=flag
END SUBROUTINE step_fail
end subroutine gs_step
!------------------------------------------------------------------------------
!> Compute Grad-Shafranov solution for current flux function definitions and targets
!!
!! Accelerated Picard iteration (see \ref doc_gs_main_anderson and @ref gs_picard_solve)
!------------------------------------------------------------------------------
subroutine gs_solve(self,equil,ierr)
class(gs_factory), intent(inout) :: self !< G-S factory/device object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
integer(4), optional, intent(out) :: ierr !< Error flag
CALL gs_picard_solve(self,equil,.FALSE.,ierr)
end subroutine gs_solve
!------------------------------------------------------------------------------
!> Compute one frozen-source step of the nonlinear Grad-Shafranov solve
!!
!! The source terms are evaluated once from the current \f$ \psi \f$ (and the current profiles, scale
!! factors, targets and coil currents), and the step then imposes every global and coil target exactly as
!! one iteration of @ref gs_solve, without under-relaxation or the \f$ R_0 \f$/\f$ Z_0 \f$ target ramp.
!! Plasma bounds and flux functions are updated from the new \f$ \psi \f$. Starting from a converged
!! equilibrium with unchanged inputs the step returns the same equilibrium (to the nonlinear tolerance),
!! and its change under perturbed inputs is the frozen-source linearization used by the reconstruction
!! Jacobian (see `linearized_fit`).
!------------------------------------------------------------------------------
subroutine gs_lin_solve(self,equil,ierr)
class(gs_factory), intent(inout) :: self !< G-S factory/device object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
integer(4), optional, intent(out) :: ierr !< Error flag
CALL gs_picard_solve(self,equil,.TRUE.,ierr)
end subroutine gs_lin_solve
!------------------------------------------------------------------------------
!> Picard iteration for the nonlinear Grad-Shafranov solve (@ref gs_solve), or a single frozen-source
!! step of it (@ref gs_lin_solve), using the first solver object (`gs_solvers(1)`)
!------------------------------------------------------------------------------
subroutine gs_picard_solve(self,equil,lin_step,ierr)
class(gs_factory), intent(inout) :: self !< G-S factory/device object
class(gs_equil), intent(inout) :: equil !< G-S equilibrium object
logical, intent(in) :: lin_step !< Take a single frozen-source step (no under-relaxation, ramp or convergence check)?
integer(i4), optional, intent(out) :: ierr !< Error flag
integer(i4) :: i,nits,error_flag
logical :: converged
CHARACTER(LEN=80) :: err_reason
IF(.NOT.ASSOCIATED(self%gs_solvers))CALL oft_abort("G-S factory not setup","gs_solve",__FILE__)
ASSOCIATE(solver=>self%gs_solvers(1))
!---A frozen-source step is one iteration from the current state, without relaxation or output
nits=self%maxits
IF(lin_step)nits=1
CALL solver%setup(self,equil,lin_step,error_flag)
IF(error_flag==0)THEN
  IF(oft_env%pm)THEN
    IF(lin_step)THEN
      WRITE(*,'(2A)')oft_indent,'Starting frozen-source GS step'
    ELSE
      WRITE(*,'(2A)')oft_indent,'Starting non-linear GS solver'
    END IF
    CALL oft_increase_indent
  END IF
  converged=.FALSE.
  DO i=1,nits
    CALL solver%step(self,equil,i,converged,error_flag)
    IF(error_flag/=0)EXIT
    IF(oft_env%pm)THEN
      IF(lin_step)THEN
        WRITE(*,'(A,I4,2ES12.4,12X,3ES12.4)')oft_indent,i,equil%ffp_scale,equil%p_scale, &
          equil%o_point(1),equil%o_point(2),equil%vcontrol_val/mu0
      ELSE
        WRITE(*,'(A,I4,6ES12.4)')oft_indent,i,equil%ffp_scale,equil%p_scale, &
          SQRT(solver%nl_res),equil%o_point(1),equil%o_point(2),equil%vcontrol_val/mu0
      END IF
    END IF
    IF(converged)EXIT
  END DO
  IF(oft_env%pm)CALL oft_decrease_indent
  IF(oft_env%pm.AND.solver%aa_on.AND.(solver%aa%nfallback>0))WRITE(*,'(2A,I0,A)')oft_indent, &
    'Anderson acceleration: relaxed update used ',solver%aa%nfallback,' time(s) (failed or non-finite extrapolation)'
  IF((error_flag==0).AND.(.NOT.converged))THEN
    error_flag=-1
    IF(solver%dflux_limited)CALL oft_warn("gs_solve: diamagnetic flux target not reached, it may require F^2 < 0 in the "// &
      "plasma or depend on a zero F*F' profile")
    IF(solver%tmap_fails>0)error_flag=-9 ! Ran out of iterations on a stale toroidal flux map
    IF(equil%prof_failed)error_flag=-10
    solver%nl_its=-nits
    solver%ierr=error_flag
  END IF
  IF(equil%x_cut_skipped)CALL oft_warn('X-point core axis more than 60 degrees from O - X, second cut skipped')
  !---Output
  IF(self%save_visit.AND.(.NOT.lin_step).AND.self%plot_final)THEN
    solver%eq_count=solver%eq_count+1
    CALL self%xdmf%add_timestep(REAL(solver%eq_count,8))
    CALL equil%psi%get_local(solver%vals_tmp)
    IF(equil%plasma_bounds(1)<-1.d98)THEN
      CALL self%fe_rep%mesh%save_vertex_scalar(solver%vals_tmp,self%xdmf,'Psi')
    ELSE
      CALL self%fe_rep%mesh%save_vertex_scalar(solver%vals_tmp-equil%plasma_bounds(1),self%xdmf,'Psi')
    END IF
    CALL solver%psi_vac%get_local(solver%vals_tmp)
    CALL self%fe_rep%mesh%save_vertex_scalar(solver%vals_tmp,self%xdmf,'Psi_vac')
    CALL solver%psi_eddy%get_local(solver%vals_tmp)
    CALL self%fe_rep%mesh%save_vertex_scalar(solver%vals_tmp,self%xdmf,'Psi_eddy')
    CALL solver%psi_vcont%get_local(solver%vals_tmp)
    solver%vals_tmp=solver%vals_tmp*equil%vcontrol_val
    CALL self%fe_rep%mesh%save_vertex_scalar(solver%vals_tmp,self%xdmf,'Psi_vcont')
  END IF
  self%timing(1)=self%timing(1)+(omp_get_wtime()-solver%t0)
  IF(oft_env%pm)THEN
    WRITE(*,*)'Timing:',self%timing(1)
    WRITE(*,*)'  Source:  ',self%timing(2)
    WRITE(*,*)'  Solve:   ',self%timing(3)
    WRITE(*,*)'  Boundary:',self%timing(4)
    WRITE(*,*)'  Other:   ',self%timing(1)-SUM(self%timing(2:4))
  END IF
  CALL solver%delete(equil)
  !---
  IF(self%compute_chi)CALL equil%get_chi
END IF
END ASSOCIATE
IF(PRESENT(ierr))THEN
  ierr=error_flag
ELSE
  IF(error_flag<0)THEN
    err_reason=gs_err_reason(error_flag)
    WRITE(*,'(3A)')oft_indent,'Equilibrium solve Failed: ',TRIM(err_reason)
  END IF
END IF
end subroutine gs_picard_solve
!------------------------------------------------------------------------------
!> Compute Grad-Shafranov solution for vacuum (no plasma)
!------------------------------------------------------------------------------
subroutine gs_vac_solve(self,equil,psi_sol,rhs_source,ierr)
class(gs_factory), intent(inout) :: self !< G-S object
class(gs_equil), intent(inout) :: equil !< Vacuum field
class(oft_vector), intent(inout) :: psi_sol !< Input: BCs for \f$ \psi \f$, Output: solution
CLASS(bfem_interp), optional, intent(inout) :: rhs_source !< Specified current source (optional)
integer(4), optional, intent(out) :: ierr !< Error flag
class(oft_vector), pointer :: rhs_bc,psi_bc,psi_vac,psi_dt,tmp_vec,psi_vcont,psi_aug,tmp_aug
integer(4) :: j,k,error_flag
REAL(8) :: psimax
real(r8), pointer, DIMENSION(:) :: vals_tmp
logical :: pm_save
!---
IF(PRESENT(ierr))ierr=0
IF(TRIM(self%lu_solver%package)=='none')THEN
  CALL oft_abort("LU solver required for GS solve","gs_vac_solve",__FILE__)
ELSE
  IF(.NOT.ASSOCIATED(self%lu_solver%A))THEN
    self%lu_solver%A=>self%dels
    ALLOCATE(self%lu_solver%sec_rhs(self%fe_rep%ne,2))
  END IF
END IF
!
! self%o_point(1)=-1.d0
IF(self%dt>0.d0)THEN
  IF(self%dt/=self%dt_last)THEN
    CALL build_dels(self%dels_dt,self,"free",self%dt)
    self%dt_last=self%dt
    self%lu_solver_dt%refactor=.TRUE.
  END IF
  self%lu_solver_dt%A=>self%dels_dt
  CALL self%fe_rep%vec_create(psi_dt)
  CALL self%fe_rep%vec_create(tmp_vec)
  IF(self%ncoils>0)THEN
    CALL self%aug_vec%new(psi_aug)
    CALL self%aug_vec%new(tmp_aug)
  END IF
  ALLOCATE(vals_tmp(self%fe_rep%ne))
ELSE
  IF(PRESENT(rhs_source))THEN
    CALL self%fe_rep%vec_create(psi_dt)
    CALL self%fe_rep%vec_create(tmp_vec)
  END IF
END IF
!---Update vacuum field part
CALL self%fe_rep%vec_create(psi_vac)
CALL psi_vac%set(0.d0)
DO j=1,self%ncoils
  IF((self%Rcoils(j)<=0.d0).OR.(self%dt<0.d0))CALL psi_vac%add(1.d0,equil%coil_currs(j),self%psi_coil(j)%f)
END DO
CALL self%fe_rep%vec_create(psi_vcont)
CALL psi_vcont%set(0.d0)
DO j=1,self%ncoils
  CALL psi_vcont%add(1.d0,self%coil_vcont(j),self%psi_coil(j)%f)
END DO
! CALL psi_eddy%set(0.d0)
! CALL psi_vac%add(1.d0,1.d0,psi_eddy)
!
IF((self%dt>0.d0).AND.oft_env%pm)THEN
  WRITE(*,'(2A)')oft_indent,'Starting vacuum GS solver'
  CALL oft_increase_indent
END IF
! Compute inhomogeneous part
psimax=psi_sol%dot(psi_sol)
IF(psimax>1.d-14)THEN
  CALL self%fe_rep%vec_create(rhs_bc)
  CALL self%fe_rep%vec_create(psi_bc)
  CALL rhs_bc%add(0.d0,1.d0,psi_sol)
  CALL psi_bc%add(0.d0,1.d0,rhs_bc)
  CALL self%zerob_bc%apply(psi_bc)
  CALL rhs_bc%add(1.d0,-1.d0,psi_bc)
  CALL psi_bc%set(0.d0)
  pm_save=oft_env%pm; oft_env%pm=.FALSE.
  CALL self%lu_solver%apply(psi_bc,rhs_bc)
  oft_env%pm=pm_save
  CALL psi_vac%add(1.d0,1.d0,psi_bc)
  CALL rhs_bc%delete()
  CALL psi_bc%delete()
  DEALLOCATE(rhs_bc,psi_bc)
END IF
!
CALL psi_sol%set(0.d0)
CALL psi_sol%add(0.d0,1.d0,psi_vac)
! CALL psi_sol%add(1.d0,self%vcontrol_val,psi_vcont)
IF(self%dt>0.d0)THEN
  CALL tmp_vec%set(0.d0)
  CALL tmp_vec%add(0.d0,-1.d0/self%dt,psi_sol,1.d0/self%dt,self%psi_dt)
  IF(self%ncoils>0)THEN
    CALL tmp_vec%get_local(vals_tmp)
    IF(ANY(self%Rcoils>0.d0))THEN
      DO j=1,self%ncoils
        vals_tmp(j)=self%coils_dt(j)/self%dt
        IF(self%Rcoils(j)<=0.d0)CALL tmp_vec%add(1.d0,equil%coil_currs(j)/self%dt,self%psi_coil(j)%f)
      END DO
      vals_tmp(self%ncoils+1)=(self%coils_dt(self%ncoils+1)-equil%vcontrol_val)/self%dt
    ELSE
      vals_tmp=0.d0
    END IF
    CALL psi_aug%restore_local(vals_tmp(1:self%ncoils+1),2)
    CALL tmp_vec%get_local(vals_tmp)
    CALL psi_aug%restore_local(vals_tmp,1)
    CALL gs_wall_source(self,psi_aug,tmp_aug)
    CALL tmp_aug%get_local(vals_tmp,2)
    IF(ANY(self%Rcoils>0.d0))THEN
      DO j=1,self%ncoils
        IF(self%Rcoils(j)>0.d0)THEN
          vals_tmp(j)=vals_tmp(j)+self%coils_volt(j)
        ELSE
          vals_tmp(j)=equil%coil_currs(j)
        END IF
      END DO
      vals_tmp(self%ncoils+1)=0.d0
    ELSE
      vals_tmp=0.d0
    END IF
    CALL tmp_aug%restore_local(vals_tmp(1:self%ncoils+1),2)
    IF(PRESENT(rhs_source))THEN
      CALL gs_gen_source(self,rhs_source,tmp_vec)
      CALL psi_aug%set(0.d0)
      CALL tmp_vec%get_local(vals_tmp)
      CALL psi_aug%restore_local(vals_tmp,1)
      CALL tmp_aug%add(1.d0,1.d0,psi_aug)
    END IF
    CALL self%zerob_bc%apply(tmp_aug)
    CALL psi_aug%set(0.d0)
    pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL self%lu_solver_dt%apply(psi_aug,tmp_aug)
    oft_env%pm=pm_save
    CALL psi_aug%get_local(vals_tmp,1)
    CALL tmp_vec%restore_local(vals_tmp)
    CALL psi_aug%get_local(vals_tmp,2)
    DO j=1,self%ncoils
      IF(self%Rcoils(j)>0.d0)THEN
        equil%coil_currs(j)=vals_tmp(j)
        CALL tmp_vec%add(1.d0,equil%coil_currs(j),self%psi_coil(j)%f)
      END IF
    END DO
    IF(self%Rcoils(self%ncoils+1)>0.d0)THEN
      equil%vcontrol_val=vals_tmp(self%ncoils+1)
      CALL tmp_vec%add(1.d0,equil%vcontrol_val,psi_vcont)
    END IF
  ELSE
    CALL psi_dt%add(0.d0,1.d0,tmp_vec)
    CALL gs_wall_source(self,psi_dt,tmp_vec)
    IF(PRESENT(rhs_source))THEN
      CALL gs_gen_source(self,rhs_source,psi_dt)
      CALL tmp_vec%add(1.d0,1.d0,psi_dt)
    END IF
    CALL self%zerob_bc%apply(tmp_vec)
    CALL psi_dt%set(0.d0)
    pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL self%lu_solver_dt%apply(psi_dt,tmp_vec)
    oft_env%pm=pm_save
    CALL tmp_vec%add(0.d0,1.d0,psi_dt)
  END IF
  CALL psi_sol%add(1.d0,1.d0,tmp_vec)
ELSE
  IF(PRESENT(rhs_source))THEN
    CALL tmp_vec%set(0.d0)
    CALL gs_gen_source(self,rhs_source,psi_dt)
    CALL self%zerob_bc%apply(psi_dt)
    pm_save=oft_env%pm; oft_env%pm=.FALSE.
    CALL self%lu_solver%apply(tmp_vec,psi_dt)
    oft_env%pm=pm_save
    CALL psi_sol%add(1.d0,1.d0,tmp_vec)
  END IF
END IF
psimax=psi_sol%dot(psi_sol)
IF(oft_env%pm)WRITE(*,'(A,I4,1ES12.4)')oft_indent,1,psimax
IF((self%dt>0.d0).AND.oft_env%pm)THEN
  CALL oft_decrease_indent
END IF
CALL psi_vac%delete
CALL psi_vcont%delete
! CALL psi_eddy%delete
DEALLOCATE(psi_vac,psi_vcont)
IF(self%dt>0.d0)THEN
  CALL psi_dt%delete
  CALL tmp_vec%delete
  IF(self%ncoils>0)THEN
    CALL psi_aug%delete
    CALL tmp_aug%delete
    DEALLOCATE(psi_aug,tmp_aug)
  END IF
  DEALLOCATE(psi_dt,tmp_vec,vals_tmp)
ELSE
  IF(PRESENT(rhs_source))THEN
    CALL psi_dt%delete
    CALL tmp_vec%delete
    DEALLOCATE(psi_dt,tmp_vec)
  END IF
END IF
end subroutine gs_vac_solve
!------------------------------------------------------------------------------
!> Compute Grad-Shafranov solution for current flux definitions
!------------------------------------------------------------------------------
function gs_err_reason(ierr) result(err_reason)
integer(4), intent(in) :: ierr !< Error flag
CHARACTER(LEN=80) :: err_reason !< String representation of error
SELECT CASE(ierr)
  CASE(-1)
    err_reason='Exceeded "maxits"'
  CASE(-2)
    err_reason='Total poloidal flux is zero'
  CASE(-3)
    err_reason='Closed flux volume lost'
  CASE(-4)
    err_reason='Axis dropped below "rmin"'
  CASE(-5)
    err_reason='Toroidal current droppped too low'
  CASE(-6)
    err_reason='Matrix solve failed for targets'
  CASE(-7)
    err_reason='Isoflux fitting failed'
  CASE(-8)
    err_reason='Wall eigenmode flux loop fitting failed'
  CASE(-9)
    err_reason='Toroidal flux map update failed'
  CASE(-10)
    err_reason='Non-finite state or failed flux function update'
  CASE DEFAULT
    err_reason='Unknown reason'
END SELECT
end function gs_err_reason
!------------------------------------------------------------------------------
!> Compute required vacuum flux for fixed boundary equilibrium
!------------------------------------------------------------------------------
subroutine gs_fixed_vflux(self,pts,fluxes)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), pointer, intent(inout) :: pts(:,:) !< Locations of boundary points
real(8), pointer, intent(inout) :: fluxes(:) !< Required flux at each point
class(oft_vector), pointer :: rhs,psi_fixed,psi_dummy
real(r8), pointer, DIMENSION(:) :: vals_tmp
real(8) :: itor_ffp,itor_press,estored,dflux_ffp
integer(4) :: i,io_unit
logical :: pm_save
CLASS(oft_matrix), POINTER :: dels_free
TYPE(oft_lusolver) :: lu_solver
TYPE(gs_factory), pointer :: device
!---
device=>self%device
IF(device%free)CALL oft_abort("Equilibrium is free-boundary","gs_fixed_vflux",__FILE__)
WRITE(*,'(2A)')oft_indent,"Computing fixed boundary vacuum flux"
!---
NULLIFY(dels_free)
CALL compute_bcmat(device)
CALL build_dels(dels_free,device,"free")
lu_solver%A=>dels_free
!---Compute boundary term
CALL self%psi%new(rhs)
CALL self%psi%new(psi_fixed)
CALL self%psi%new(psi_dummy)
CALL gs_source(self,self%psi,rhs,psi_fixed,psi_dummy,itor_ffp,itor_press,estored,dflux_ffp)
CALL psi_fixed%set(0.d0)
CALL device%zerob_bc%apply(rhs)
CALL lu_solver%apply(psi_fixed,rhs)
!---Write out error at boundary points
NULLIFY(vals_tmp)
CALL psi_fixed%get_local(vals_tmp)
! OPEN(NEWUNIT=io_unit,FILE='fixed_vflux.dat')
ALLOCATE(pts(2,device%fe_rep%mesh%nbp),fluxes(device%fe_rep%mesh%nbp))
IF(.NOT.ASSOCIATED(device%olbp))CALL get_olbp(device%mesh,device%olbp)
DO i=1,device%fe_rep%mesh%nbp
  pts(:,i)=device%fe_rep%mesh%r(1:2,device%olbp(i))
  fluxes(i)=-vals_tmp(device%olbp(i))*self%psiscale
  ! WRITE(io_unit,*)device%fe_rep%mesh%r(1:2,device%fe_rep%mesh%lbp(i)),-vals_tmp(device%fe_rep%mesh%lbp(i))*device%psiscale
END DO
! CLOSE(io_unit)
!---
CALL lu_solver%delete()
CALL dels_free%delete()
DEALLOCATE(dels_free)
!---Destroy temporary vectors
CALL rhs%delete
CALL psi_fixed%delete
CALL psi_dummy%delete
DEALLOCATE(rhs,psi_fixed,psi_dummy)
DEALLOCATE(vals_tmp)
end subroutine gs_fixed_vflux
!------------------------------------------------------------------------------
!> Compute plasma component of RHS source for Grad-Shafranov equation
!------------------------------------------------------------------------------
subroutine gs_source(self,a,b,b2,b3,itor_ffp,itor_press,estore,dflux_ffp,dflux_dffp,f_range)
class(gs_equil), intent(inout) :: self !< G-S object
class(oft_vector), TARGET, intent(inout) :: a !< \f$ \psi \f$
CLASS(oft_vector), intent(inout) :: b !< Full RHS source
CLASS(oft_vector), intent(inout) :: b2 !< F*F' component of source (including `ffp_scale`)
CLASS(oft_vector), intent(inout) :: b3 !< P' component of source (without `p_scale`)
REAL(8), INTENT(out) :: itor_ffp,itor_press,estore,dflux_ffp
REAL(8), OPTIONAL, INTENT(out) :: dflux_dffp !< Derivative of `dflux_ffp` with respect to `ffp_scale` at fixed \f$ \psi \f$
REAL(8), OPTIONAL, INTENT(out) :: f_range(2) !< Smallest and largest `I%f` at the plasma quadrature points ([HUGE,-HUGE] if none)
real(r8), pointer, dimension(:) :: atmp,btmp,b2tmp,b3tmp
real(8) :: psitmp,gpsitmp(3),goptmp(3,3),det,pt(3),v,ffp(3),t1,gop(3),bcross_kappa(1),pani(2),fpsi(2),ppsi(2)
real(8) :: dflux_d,ftmp,fq_min,fq_max
real(8), allocatable :: rhs_loc(:,:),cond_fac(:),rop(:),vcache(:)
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
integer(4) :: j,m,l
INTEGER(i4) :: nq,ncut_max,rule
integer(4), allocatable :: j_lag(:)
logical :: curved
LOGICAL :: clipped,in_plasma
type(oft_lag_brinterp) :: bcross_kappa_fun
type(gs_factory), pointer :: device
t1=omp_get_wtime()
!---
NULLIFY(atmp,btmp,b2tmp,b3tmp,qpts,qwts)
itor_ffp=0.d0
itor_press=0.d0
estore=0.d0
dflux_ffp=0.d0
IF(PRESENT(dflux_dffp))dflux_dffp=0.d0
fq_min=HUGE(1.d0); fq_max=-HUGE(1.d0)
IF(PRESENT(f_range))f_range=[fq_min,fq_max]
call b%set(0.d0)
call b2%set(0.d0)
call b3%set(0.d0)
IF(.NOT.self%has_plasma)RETURN
device=>self%device
CALL b%get_local(btmp)
CALL b2%get_local(b2tmp)
CALL b3%get_local(b3tmp)
CALL a%get_local(atmp)
IF(ASSOCIATED(self%P_ani))THEN
  CALL self%psi%new(bcross_kappa_fun%u)
  CALL gs_bcrosskappa(self,bcross_kappa_fun%u)
  CALL bcross_kappa_fun%setup(device%fe_rep)
ELSE
  NULLIFY(bcross_kappa_fun%u)
END IF
!---
dflux_d=0.d0
!---Rule for the plasma integrals at the LCFS (see gs_plasma_rule_setup)
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
!$omp parallel private(rhs_loc,j_lag,ffp,curved,goptmp,v,m,det,pt,psitmp,l,rop,gop,vcache,bcross_kappa,pani,gpsitmp,fpsi,ppsi) &
!$omp private(cut_pts,cut_wts,qpts,qwts,nq,in_plasma,ftmp) &
!$omp reduction(+:itor_ffp) reduction(+:itor_press) reduction(+:estore) reduction(+:dflux_ffp) reduction(+:dflux_d) &
!$omp reduction(min:fq_min) reduction(max:fq_max)
allocate(rhs_loc(device%fe_rep%nce,3))
allocate(rop(device%fe_rep%nce),vcache(device%fe_rep%nce))
allocate(j_lag(device%fe_rep%nce))
allocate(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!$omp do schedule(static)
do j=1,device%fe_rep%mesh%nc
  ! IF(self%cflag(j)==3)CYCLE ! Vacuum region (no source)
  IF(device%fe_rep%mesh%reg(j)/=1)CYCLE ! Only compute in plasma region
  call device%fe_rep%ncdofs(j,j_lag)
  rhs_loc=0.d0
  DO l=1,device%fe_rep%nce
    vcache(l) = atmp(j_lag(l))
  END DO
  curved=cell_is_curved(device%fe_rep%mesh,j)
  CALL gs_plasma_cell_quad(self,j,rule,atmp,cut_pts,cut_wts,nq,qpts,qwts)
  IF(nq==0)CYCLE ! No plasma in this cell
  do m=1,nq
    if(curved.OR.(m==1))call device%fe_rep%mesh%jacobian(j,qpts(:,m),goptmp,v)
    det=v*qwts(m)
    CALL oft_blag_eval_all(device%fe_rep,j,qpts(:,m),rop)
    ffp=0.d0
    pt=device%fe_rep%mesh%log2phys(j,qpts(:,m))
    IF(clipped)THEN
      in_plasma=.TRUE. ! Points of the plasma part of the cell
    ELSE
      in_plasma=gs_test_bounds(self,pt)
    END IF
    IF(in_plasma)THEN
      psitmp=0.d0
      !$omp simd reduction(+:psitmp)
      DO l=1,device%fe_rep%nce
        psitmp=psitmp+vcache(l)*rop(l)
      END DO
      IF(clipped)THEN
        psitmp=MAX(psitmp,self%plasma_bounds(1)) ! Linearized boundary: flux functions held at their LCFS values
        in_plasma=.TRUE.
      ELSE
        in_plasma=(psitmp>self%plasma_bounds(1))
      END IF
      IF(in_plasma)THEN
        fpsi=[self%I%f(psitmp),self%I%fp(psitmp)]
        ppsi=[self%P%f(psitmp),self%P%fp(psitmp)]
        fq_min=MIN(fq_min,fpsi(1)); fq_max=MAX(fq_max,fpsi(1))
        IF(self%mode==0)THEN
          ffp(1:2)=((self%ffp_scale**2)*fpsi(1)+self%ffp_scale*self%I%f_offset)*fpsi(2)
          itor_ffp = itor_ffp + fpsi(2)*(fpsi(1)+self%I%f_offset)/(pt(1)+gs_epsilon)*v*qwts(m)
          dflux_ffp = dflux_ffp + (self%ffp_scale*fpsi(1))/(pt(1)+gs_epsilon)*v*qwts(m)
          dflux_d = dflux_d + fpsi(1)/(pt(1)+gs_epsilon)*v*qwts(m)
        ELSE
          ffp(1:2)=0.5d0*self%ffp_scale*fpsi(2)
          itor_ffp = itor_ffp + 0.5d0*fpsi(2)/(pt(1)+gs_epsilon)*v*qwts(m)
          ftmp = SQRT(self%ffp_scale*fpsi(1) + self%I%f_offset**2) ! |F|, with F^2 = F0^2 + ffp_scale*f
          dflux_ffp = dflux_ffp + (SIGN(1.d0,self%I%f_offset)*ftmp - self%I%f_offset)/(pt(1)+gs_epsilon)*v*qwts(m)
          IF(ftmp>0.d0)dflux_d = dflux_d + SIGN(1.d0,self%I%f_offset)*fpsi(1)/(2.d0*ftmp*(pt(1)+gs_epsilon))*v*qwts(m)
        END IF
        ! Handle anisotropic pressure
        IF(ASSOCIATED(self%P_ani))THEN
          CALL self%P_ani%interp(j,qpts(:,m),goptmp,pani)
          CALL bcross_kappa_fun%interp(j,qpts(:,m),goptmp,bcross_kappa)
          ffp([1,3]) = ffp([1,3]) + [self%p_scale,1.d0]*(ppsi(2)*pani(2)+ppsi(1)*(pani(1)-pani(2))*bcross_kappa(1))*(pt(1)**2)
        ELSE
          ffp([1,3]) = ffp([1,3]) + [self%p_scale,1.d0]*ppsi(2)*(pt(1)**2)
        END IF
        !
        estore = estore + ppsi(1)*v*qwts(m)*pt(1)
        itor_press = itor_press + pt(1)*ppsi(2)*v*qwts(m)
      END IF
    END IF
    pt(1) = MAX(pt(1),gs_epsilon)
    ffp = ffp*det/pt(1)
    !$omp simd
    do l=1,device%fe_rep%nce
      rhs_loc(l,:)=rhs_loc(l,:)+rop(l)*ffp
    end do
  end do
  !---Get local to global DOF mapping
  do l=1,device%fe_rep%nce
    m = j_lag(l)
    !$omp atomic
    btmp(m)=btmp(m)+rhs_loc(l,1)
    !$omp atomic
    b2tmp(m)=b2tmp(m)+rhs_loc(l,2)
    !$omp atomic
    b3tmp(m)=b3tmp(m)+rhs_loc(l,3)
  end do
end do
deallocate(rhs_loc,j_lag,rop,vcache,cut_pts,cut_wts)
!$omp end parallel
CALL b%restore_local(btmp,add=.TRUE.)
CALL b2%restore_local(b2tmp,add=.TRUE.)
CALL b3%restore_local(b3tmp,add=.TRUE.)
DEALLOCATE(atmp,btmp,b2tmp,b3tmp)
IF(ASSOCIATED(bcross_kappa_fun%u))THEN
  CALL bcross_kappa_fun%u%delete
  DEALLOCATE(bcross_kappa_fun%u)
  CALL bcross_kappa_fun%delete
END IF
estore = estore*2.d0*pi*self%psiscale
itor_ffp = itor_ffp*self%psiscale
itor_press = itor_press*self%psiscale
dflux_ffp = dflux_ffp*self%psiscale
IF(PRESENT(dflux_dffp))dflux_dffp = dflux_d*self%psiscale
IF(PRESENT(f_range))f_range=[fq_min,fq_max]
device%timing(2)=device%timing(2)+(omp_get_wtime()-t1)
end subroutine gs_source
!------------------------------------------------------------------------------
!> Quadrature rule for the plasma part of a cell (cut-cell quadrature, `lcfs_rule` = 1)
!!
!! The plasma part of a plasma-region cell is the part where the linear interpolant of
!! \f$ \psi - \psi_{LCFS} \f$ on the cell's vertices is positive, restricted to the plasma side of the
!! X-point half-planes of @ref gs_test_bounds, including the second cut at the active X-point when it is set
!! (all functions are interpolated linearly from the vertices; the spatial bounds of that test enclose every
!! plasma-region vertex and never cut a cell). Point arrays are sized for `nx_points+1` half-planes.
!! Points and weights are those of @ref gs_cut_cell_rule, so integrals over the plasma part are continuous
!! functions of the nodal \f$ \psi \f$, of \f$ \psi_{LCFS} \f$ and of the X-point locations. Integrands
!! are evaluated at \f$ \max(\psi,\psi_{LCFS}) \f$ (the linear boundary differs from the contour by
!! \f$ O(h^2) \f$). Cells wholly inside use the cell's standard rule (`whole = .TRUE.`, no points returned).
!------------------------------------------------------------------------------
SUBROUTINE gs_plasma_cell_rule(self,cell,psi_verts,npts,pts,wts,whole,nonneg)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
INTEGER(i4), INTENT(in) :: cell !< Cell index (plasma region)
REAL(r8), INTENT(in) :: psi_verts(3) !< \f$ \psi \f$ at the cell's vertices
INTEGER(i4), INTENT(out) :: npts !< Number of points (0 if the cell has no plasma)
REAL(r8), INTENT(inout) :: pts(:,:) !< Points in logical coordinates [3,:] (size from @ref gs_cut_cell_maxpts)
REAL(r8), INTENT(inout) :: wts(:) !< Weights, as fractions of the cell (may be negative in cells cut by a half-plane)
LOGICAL, INTENT(out) :: whole !< Whole cell is plasma: use the cell's standard rule
LOGICAL, OPTIONAL, INTENT(in) :: nonneg !< Use only non-negative weights? (see @ref gs_cut_cell_rule, default: false)
INTEGER(i4) :: nplanes,status
REAL(r8) :: dv(3),hv(3,max_xpoints+1)
npts=0
CALL gs_plasma_cell_planes(self,cell,psi_verts,dv,nplanes,hv,status)
whole=(status==1)
IF(status/=0)RETURN
CALL gs_cut_cell_rule(self%device%fe_rep%quad%np,self%device%fe_rep%quad%pts,self%device%fe_rep%quad%wts, &
  dv,nplanes,hv,npts,pts,wts,nonneg)
END SUBROUTINE gs_plasma_cell_rule
!------------------------------------------------------------------------------
!> Functions bounding the plasma part of a plasma-region cell (see @ref gs_plasma_cell_rule)
!!
!! Returns the vertex values of \f$ \psi - \psi_{LCFS} \f$ and of the X-point half-plane functions that cross the
!! cell, and whether the cell has no plasma (`status` = -1), is cut (0) or is wholly plasma (1).
!------------------------------------------------------------------------------
SUBROUTINE gs_plasma_cell_planes(self,cell,psi_verts,dv,nplanes,hv,status)
CLASS(gs_equil), INTENT(in) :: self !< G-S object
INTEGER(i4), INTENT(in) :: cell !< Cell index (plasma region)
REAL(r8), INTENT(in) :: psi_verts(3) !< \f$ \psi \f$ at the cell's vertices
REAL(r8), INTENT(out) :: dv(3) !< \f$ \psi - \psi_{LCFS} \f$ at the cell's vertices
INTEGER(i4), INTENT(out) :: nplanes !< Number of half-planes crossing the cell
REAL(r8), INTENT(out) :: hv(3,max_xpoints+1) !< Half-plane function values at the cell's vertices [3,nplanes]
INTEGER(i4), INTENT(out) :: status !< -1: no plasma, 0: cut cell, 1: whole cell is plasma
INTEGER(i4) :: i,k
REAL(r8) :: htmp(3)
CLASS(oft_bmesh), POINTER :: smesh
smesh=>self%device%fe_rep%mesh
status=-1
nplanes=0
dv=psi_verts-self%plasma_bounds(1)
IF(ALL(dv<=0.d0))RETURN
!---X-point half-planes crossing the cell
DO i=1,self%nx_points
  DO k=1,3
    htmp(k)=DOT_PRODUCT(smesh%r(1:2,smesh%lc(k,cell))-self%x_points(:,i),self%x_vecs(:,i))
  END DO
  IF(ALL(htmp<=0.d0))RETURN ! Cell on the excluded side
  IF(ALL(htmp>0.d0))CYCLE
  nplanes=nplanes+1
  hv(:,nplanes)=htmp
END DO
!---Second cut at the active X-point (same condition as in gs_test_bounds)
IF((self%nx_points>0).AND.ANY(self%x_cut/=0.d0))THEN
  DO k=1,3
    htmp(k)=DOT_PRODUCT(smesh%r(1:2,smesh%lc(k,cell))-self%x_points(:,self%nx_points),self%x_cut)
  END DO
  IF(ALL(htmp<=0.d0))RETURN ! Cell on the excluded side
  IF(.NOT.ALL(htmp>0.d0))THEN
    nplanes=nplanes+1
    hv(:,nplanes)=htmp
  END IF
END IF
status=0
IF(ALL(dv>0.d0).AND.(nplanes==0))status=1
END SUBROUTINE gs_plasma_cell_planes
!------------------------------------------------------------------------------
!> Quadrature rule on the LCFS inside a plasma-region cell, for the variation of the cut-cell integrals
!!
!! The LCFS of the cut-cell quadrature (@ref gs_plasma_cell_rule) is, in each cell it crosses, the segment where
!! the linear interpolant \f$ L \f$ of \f$ \psi - \psi_{LCFS} \f$ on the cell's vertices vanishes, restricted to
!! the plasma side of the X-point half-planes. The points and weights returned give
!! \f$ \int_{L=0} f \, dl / |\nabla L| \approx \sum_m f(x_m) \, 2 v(x_m) \, w_m \f$, with \f$ v \f$ the Jacobian
!! from `mesh%jacobian` at each point (co-area formula, the segment length and \f$ \nabla L \f$ both taken in
!! the logical coordinates \f$ (\lambda_2,\lambda_3) \f$). The variation of the integral of \f$ f \f$ over the
!! plasma part of the cell when the vertex values of \f$ \psi \f$ and \f$ \psi_{LCFS} \f$ change is then this
!! contour integral with the change of \f$ L \f$ at each point (\f$ \sum_k \lambda_k \delta\psi_k -
!! \delta\psi_{LCFS} \f$) as a factor. The motion of the X-point half-planes is not included.
!------------------------------------------------------------------------------
SUBROUTINE gs_plasma_cell_lcfs_quad(self,cell,psi_verts,quad_1d,npts,pts,wts)
CLASS(gs_equil), INTENT(in) :: self !< G-S object
INTEGER(i4), INTENT(in) :: cell !< Cell index (plasma region)
REAL(r8), INTENT(in) :: psi_verts(3) !< \f$ \psi \f$ at the cell's vertices
TYPE(oft_quad_type), INTENT(in) :: quad_1d !< Line rule on [0,1] (weights summing to one)
INTEGER(i4), INTENT(out) :: npts !< Number of points (0 if the LCFS does not cross the cell)
REAL(r8), INTENT(inout) :: pts(:,:) !< Points in logical coordinates [3,quad_1d%np]
REAL(r8), INTENT(inout) :: wts(:) !< Weights [quad_1d%np]
INTEGER(i4) :: i,i2,k,nc,nplanes,status
REAL(r8) :: dv(3),hv(3,max_xpoints+1),ends(3,2),a(3),b(3),t0,t1,ts,h1,h2,glen,slen
npts=0
CALL gs_plasma_cell_planes(self,cell,psi_verts,dv,nplanes,hv,status)
IF(status/=0)RETURN
!---Ends of the segment L = 0 (on the edges where L changes sign, as in the cut-cell rule)
nc=0
DO i=1,3
  i2=MOD(i,3)+1
  IF((dv(i)>0.d0).NEQV.(dv(i2)>0.d0))THEN
    nc=nc+1
    IF(nc>2)RETURN
    ts=dv(i)/(dv(i)-dv(i2))
    ends(:,nc)=0.d0
    ends(i,nc)=1.d0-ts
    ends(i2,nc)=ts
  END IF
END DO
IF(nc/=2)RETURN ! Cell cut only by a half-plane
!---Part of the segment on the plasma side of the half-planes
t0=0.d0
t1=1.d0
DO k=1,nplanes
  h1=DOT_PRODUCT(ends(:,1),hv(:,k))
  h2=DOT_PRODUCT(ends(:,2),hv(:,k))
  IF((h1<=0.d0).AND.(h2<=0.d0))RETURN
  IF((h1>0.d0).AND.(h2>0.d0))CYCLE
  ts=h1/(h1-h2)
  IF(h1>0.d0)THEN
    t1=MIN(t1,ts)
  ELSE
    t0=MAX(t0,ts)
  END IF
END DO
IF(t1<=t0)RETURN
a=ends(:,1)+t0*(ends(:,2)-ends(:,1))
b=ends(:,1)+t1*(ends(:,2)-ends(:,1))
!---Segment length over |grad L|, both in (lambda_2,lambda_3)
glen=SQRT((dv(2)-dv(1))**2+(dv(3)-dv(1))**2)
slen=SQRT((b(2)-a(2))**2+(b(3)-a(3))**2)
IF((glen<=0.d0).OR.(slen<=0.d0))RETURN
IF(SIZE(wts)<quad_1d%np)CALL oft_abort('Point arrays too small','gs_plasma_cell_lcfs_quad',__FILE__)
DO i=1,quad_1d%np
  npts=npts+1
  pts(:,npts)=a+quad_1d%pts(1,i)*(b-a)
  wts(npts)=quad_1d%wts(i)*slen/glen
END DO
END SUBROUTINE gs_plasma_cell_lcfs_quad
!------------------------------------------------------------------------------
!> Rule for the plasma integrals at the LCFS in effect (setting `lcfs_rule`) and what it needs
!!
!! - @ref gs_lcfs_point_test (0): the cell's standard rule, and the caller tests each point
!!   (@ref gs_test_bounds and \f$ \psi > \psi_{LCFS} \f$).
!! - @ref gs_lcfs_cut_cells (1, default): the points of @ref gs_plasma_cell_rule, all in the plasma part of the
!!   cell; integrands are evaluated at \f$ \max(\psi,\psi_{LCFS}) \f$ without a point test.
!!
!! The point test is used while the LCFS is not set. Every plasma integral takes its rule from here and its points
!! from @ref gs_plasma_cell_quad, so a further rule is one more case in these two routines.
!------------------------------------------------------------------------------
SUBROUTINE gs_plasma_rule_setup(self,rule,maxpts,clipped)
CLASS(gs_equil), INTENT(in) :: self !< G-S object
INTEGER(i4), INTENT(out) :: rule !< Rule in effect
INTEGER(i4), INTENT(out) :: maxpts !< Size of the point storage for @ref gs_plasma_cell_quad
LOGICAL, INTENT(out) :: clipped !< Points lie in the plasma part (no point test)?
rule=self%device%lcfs_rule
IF(self%plasma_bounds(1)<=-1.d98)rule=gs_lcfs_point_test
maxpts=0
clipped=.FALSE.
SELECT CASE(rule)
CASE(gs_lcfs_point_test)
CASE(gs_lcfs_cut_cells)
  maxpts=gs_cut_cell_maxpts(self%device%fe_rep%quad%np,self%nx_points+1)
  clipped=.TRUE.
CASE DEFAULT
  CALL oft_abort('Invalid value of "lcfs_rule"','gs_plasma_rule_setup',__FILE__)
END SELECT
END SUBROUTINE gs_plasma_rule_setup
!------------------------------------------------------------------------------
!> Points and weights for an integral over the plasma part of a plasma-region cell (rule from
!! @ref gs_plasma_rule_setup)
!!
!! With the point test these are the cell's standard rule; with cut cells they are those of
!! @ref gs_plasma_cell_rule (the standard rule for cells wholly inside).
!!
!! @note Weights may be negative in cells cut by an X-point half-plane. Each new call should decide whether its
!! integrand needs `nonneg` (see \ref doc_gs_main_lcfs_weights)
!------------------------------------------------------------------------------
SUBROUTINE gs_plasma_cell_quad(self,cell,rule,psi_vals,cut_pts,cut_wts,nq,qpts,qwts,nonneg)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
INTEGER(i4), INTENT(in) :: cell !< Cell index (plasma region)
INTEGER(i4), INTENT(in) :: rule !< Rule in effect (from @ref gs_plasma_rule_setup)
REAL(r8), INTENT(in) :: psi_vals(:) !< \f$ \psi \f$ at all nodes (vertices first)
REAL(r8), TARGET, INTENT(inout) :: cut_pts(:,:) !< Point storage [3,maxpts]
REAL(r8), TARGET, INTENT(inout) :: cut_wts(:) !< Weight storage [maxpts]
INTEGER(i4), INTENT(out) :: nq !< Number of points (0 if the cell has no plasma)
REAL(r8), POINTER, INTENT(out) :: qpts(:,:) !< Points in logical coordinates [3,nq]
REAL(r8), POINTER, INTENT(out) :: qwts(:) !< Weights (fractions of the cell) [nq]
LOGICAL, OPTIONAL, INTENT(in) :: nonneg !< Use only non-negative weights? (see @ref gs_cut_cell_rule, default: false)
LOGICAL :: whole
nq=self%device%fe_rep%quad%np
qpts=>self%device%fe_rep%quad%pts
qwts=>self%device%fe_rep%quad%wts
SELECT CASE(rule)
CASE(gs_lcfs_cut_cells)
  CALL gs_plasma_cell_rule(self,cell,psi_vals(self%device%fe_rep%mesh%lc(:,cell)),nq,cut_pts,cut_wts,whole,nonneg)
  IF(whole)THEN
    nq=self%device%fe_rep%quad%np
  ELSE
    qpts=>cut_pts
    qwts=>cut_wts
  END IF
END SELECT
END SUBROUTINE gs_plasma_cell_quad
!------------------------------------------------------------------------------
!> Size of the point arrays needed by @ref gs_cut_cell_rule
!------------------------------------------------------------------------------
PURE FUNCTION gs_cut_cell_maxpts(nq,nplanes) RESULT(maxpts)
INTEGER(i4), INTENT(in) :: nq !< Number of points in the cell rule
INTEGER(i4), INTENT(in) :: nplanes !< Maximum number of half-planes
INTEGER(i4) :: maxpts
! Two triangles after the first cut; the j-th half-plane adds two polygons of at most 4+j edges
maxpts=nq*(2+8*nplanes+nplanes*(nplanes+1))
END FUNCTION gs_cut_cell_maxpts
!------------------------------------------------------------------------------
!> Quadrature rule for the part of a triangle where a linear function is positive (cut-cell rule)
!!
!! The region is the part of the cell where the linear function with vertex values `dv` is positive,
!! restricted to where each of the `nplanes` linear functions with vertex values `hv` is positive.
!! The cell's rule (`qpts`, `qwts`; fully symmetric, as all OFT triangle rules) is mapped onto triangles
!! covering the region, and the construction makes every point and weight a continuous function of `dv`
!! and `hv`, also when the region changes shape:
!! - Clip by `dv` (vertices visited in cell order) and triangulate from the first vertex of the kept
!!   polygon. When the region is the whole cell this is the cell itself, so the result is the cell's rule
!!   exactly; when a vertex value crosses zero the triangles change only by members of zero area or by a
!!   cyclic relabeling of one triangle, which leaves a fully symmetric rule unchanged. A cell entering or
!!   leaving the region therefore changes the integral continuously, from zero to the standard rule.
!! - A half-plane splits the current region \f$ K \f$ into a kept part \f$ K' \f$ and a removed part
!!   \f$ R \f$. The integral over \f$ K' \f$ is taken as \f$ w (I_K - C_R) + (1-w) C_{K'} \f$, with
!!   \f$ w = |K'|/|K| \f$ and \f$ C \f$ the rule on the triangles joining a polygon's area centroid to
!!   its edges (unchanged by relabeling or repeated vertices). It is continuous as \f$ R \f$ vanishes
!!   (\f$ w \to 1 \f$) and as \f$ K' \f$ vanishes (\f$ w \to 0 \f$); weights may then be negative
!!   (see \ref doc_gs_main_lcfs_weights for when this matters).
!!
!! With `nonneg` the integral over \f$ K' \f$ is \f$ C_{K'} \f$ alone. All weights are then non-negative (as in all
!! OFT triangle rules up to order 11) and the rule is exact to the same order, but it is not continuous as a
!! half-plane enters a cell. Use it where the sign of the integrand must be kept, eg. for a matrix that must be
!! positive semi-definite, or where the integrand varies strongly within a cell (see \ref doc_gs_main_lcfs_weights).
!!
!! Weights are fractions of the cell (the cell's rule sums to one).
!------------------------------------------------------------------------------
SUBROUTINE gs_cut_cell_rule(nq,qpts,qwts,dv,nplanes,hv,npts,pts,wts,nonneg)
INTEGER(i4), INTENT(in) :: nq !< Number of points in the cell rule
REAL(r8), INTENT(in) :: qpts(:,:) !< Cell rule points in logical (barycentric) coordinates [3,nq]
REAL(r8), INTENT(in) :: qwts(:) !< Cell rule weights [nq]
REAL(r8), INTENT(in) :: dv(3) !< Values at the cell's vertices of the function whose positive part is integrated
INTEGER(i4), INTENT(in) :: nplanes !< Number of half-plane functions
REAL(r8), INTENT(in) :: hv(:,:) !< Half-plane function values at the cell's vertices [3,nplanes]
INTEGER(i4), INTENT(out) :: npts !< Number of points (0 if the region is empty)
REAL(r8), INTENT(inout) :: pts(:,:) !< Points in logical coordinates [3,:]
REAL(r8), INTENT(inout) :: wts(:) !< Weights, fractions of the cell [:]
LOGICAL, OPTIONAL, INTENT(in) :: nonneg !< Use only non-negative weights, giving up continuity? (default: false)
LOGICAL :: positive
INTEGER(i4), PARAMETER :: maxv=32
REAL(r8), PARAMETER :: area_tol=1.d-14
INTEGER(i4) :: i,j,k,np,nk,nr
REAL(r8) :: poly(3,maxv),kept(3,maxv),rem(3,maxv),pv(maxv),area_old,area_new,w
positive=.FALSE.
IF(PRESENT(nonneg))positive=nonneg
npts=0
!---Clip the cell by dv and triangulate from the first kept vertex
np=3
poly=0.d0
DO i=1,3
  poly(i,i)=1.d0
END DO
pv(1:3)=dv
CALL clip_poly(np,poly,pv,nk,kept)
IF(nk<3)RETURN
np=nk
poly(:,1:np)=kept(:,1:np)
DO k=2,np-1
  CALL add_tri(poly(:,1),poly(:,k),poly(:,k+1),1.d0)
END DO
!---Half-planes
DO j=1,nplanes
  DO i=1,np
    pv(i)=DOT_PRODUCT(poly(:,i),hv(:,j))
  END DO
  IF(ALL(pv(1:np)>0.d0))CYCLE
  area_old=poly_area(np,poly)
  CALL clip_poly(np,poly,pv,nk,kept)
  area_new=0.d0
  IF(nk>=3)area_new=poly_area(nk,kept)
  IF((area_old<=area_tol).OR.(area_new<=0.d0))THEN
    npts=0 ! Nothing left (continuous: w and C_K' vanish together)
    RETURN
  END IF
  IF(positive)THEN ! Rule on the kept part only
    npts=0
    CALL add_centroid_fan(nk,kept,1.d0)
  ELSE
    pv(1:np)=-pv(1:np)
    CALL clip_poly(np,poly,pv,nr,rem)
    w=area_new/area_old
    wts(1:npts)=w*wts(1:npts)
    IF(nr>=3)CALL add_centroid_fan(nr,rem,-w)
    CALL add_centroid_fan(nk,kept,1.d0-w)
  END IF
  np=nk
  poly(:,1:np)=kept(:,1:np)
END DO
CONTAINS
!> Keep the part of a convex polygon where a linear function (vertex values `fv`) is positive
SUBROUTINE clip_poly(n,p,fv,nout,pout)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: p(:,:),fv(:)
INTEGER(i4), INTENT(out) :: nout
REAL(r8), INTENT(out) :: pout(:,:)
INTEGER(i4) :: ii,i2
REAL(r8) :: s
nout=0
DO ii=1,n
  i2=MOD(ii,n)+1
  IF(fv(ii)>0.d0)THEN
    IF(nout>=SIZE(pout,2))CALL oft_abort('Polygon size exceeded','gs_cut_cell_rule',__FILE__)
    nout=nout+1
    pout(:,nout)=p(:,ii)
  END IF
  IF((fv(ii)>0.d0).NEQV.(fv(i2)>0.d0))THEN
    s=fv(ii)/(fv(ii)-fv(i2))
    IF(nout>=SIZE(pout,2))CALL oft_abort('Polygon size exceeded','gs_cut_cell_rule',__FILE__)
    nout=nout+1
    pout(:,nout)=p(:,ii)+s*(p(:,i2)-p(:,ii))
  END IF
END DO
END SUBROUTINE clip_poly
!> Twice the signed area of a polygon in the first two logical coordinates (1 for the whole cell)
FUNCTION poly_area(n,p) RESULT(a)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: p(:,:)
REAL(r8) :: a
INTEGER(i4) :: ii,i2
a=0.d0
DO ii=2,n-1
  i2=ii+1
  a=a+(p(1,ii)-p(1,1))*(p(2,i2)-p(2,1))-(p(2,ii)-p(2,1))*(p(1,i2)-p(1,1))
END DO
END FUNCTION poly_area
!> Map the cell rule onto triangle (a,b,c), weights scaled by `scale`
SUBROUTINE add_tri(a,b,c,scale)
REAL(r8), INTENT(in) :: a(3),b(3),c(3),scale
REAL(r8) :: frac
INTEGER(i4) :: m
frac=(b(1)-a(1))*(c(2)-a(2))-(b(2)-a(2))*(c(1)-a(1))
IF(frac==0.d0)RETURN
IF(npts+nq>SIZE(wts))CALL oft_abort('Point arrays too small','gs_cut_cell_rule',__FILE__)
DO m=1,nq
  npts=npts+1
  pts(:,npts)=a*qpts(1,m)+b*qpts(2,m)+c*qpts(3,m)
  wts(npts)=scale*frac*qwts(m)
END DO
END SUBROUTINE add_tri
!> Map the cell rule onto the triangles joining the area centroid of a convex polygon to its edges
SUBROUTINE add_centroid_fan(n,p,scale)
INTEGER(i4), INTENT(in) :: n
REAL(r8), INTENT(in) :: p(:,:),scale
REAL(r8) :: cen(3),a,cr
INTEGER(i4) :: ii,i2
a=0.d0
cen=0.d0
DO ii=2,n-1 ! Centroid relative to the first vertex
  i2=ii+1
  cr=(p(1,ii)-p(1,1))*(p(2,i2)-p(2,1))-(p(2,ii)-p(2,1))*(p(1,i2)-p(1,1))
  a=a+cr
  cen=cen+cr*(p(:,ii)+p(:,i2)-2.d0*p(:,1))
END DO
IF(ABS(a)<=area_tol)RETURN
cen=p(:,1)+cen/(3.d0*a)
DO ii=1,n
  i2=MOD(ii,n)+1
  CALL add_tri(cen,p(:,ii),p(:,i2),scale)
END DO
END SUBROUTINE add_centroid_fan
END SUBROUTINE gs_cut_cell_rule
!------------------------------------------------------------------------------
!> Compute toroidal flux potential from Grad-Shafranov solution
!------------------------------------------------------------------------------
subroutine gs_get_chi(self)
class(gs_equil), intent(inout) :: self !< G-S object
class(oft_solver), POINTER :: solver
type(oft_lag_brinterp) :: psi_interp
class(oft_vector), pointer :: psihat,rhs
real(r8), pointer :: vals_tmp(:)
class(oft_matrix), POINTER :: dels_grnd
real(8) :: psitmp(1),goptmp(3,3),det,pt(3),rop,v,f
real(8), allocatable :: rhs_loc(:)
integer(4) :: j,m,l
integer(4), allocatable :: j_lag(:)
logical :: curved
type(gs_factory), pointer :: device
!---
device=>self%device
NULLIFY(dels_grnd,vals_tmp)
CALL build_dels(dels_grnd,device,"grnd")
!---Setup Solver
CALL create_cg_solver(solver)
solver%A=>dels_grnd
solver%bc=>device%zerogrnd_bc
solver%its=-2
CALL create_diag_pre(solver%pre)
!---
call self%psi%new(psihat)
call psihat%add(0.d0,1.d0/self%psimax,self%psi)
!---
call self%psi%new(rhs)
call rhs%set(0.d0)
CALL rhs%get_local(vals_tmp)
!---
psi_interp%u=>psihat
CALL psi_interp%setup(device%fe_rep)
!---
!$omp parallel private(rhs_loc,j_lag,f,curved,goptmp,v,m,det,pt,psitmp,l,rop)
allocate(rhs_loc(device%fe_rep%nce))
allocate(j_lag(device%fe_rep%nce))
!$omp do
do j=1,device%fe_rep%mesh%nc
  rhs_loc=0.d0
  curved=cell_is_curved(device%fe_rep%mesh,j)
  do m=1,device%fe_rep%quad%np
    if(curved.OR.(m==1))call device%fe_rep%mesh%jacobian(j,device%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*device%fe_rep%quad%wts(m)
    pt=device%fe_rep%mesh%log2phys(j,device%fe_rep%quad%pts(:,m))
    call psi_interp%interp(j,device%fe_rep%quad%pts(:,m),goptmp,psitmp)
    IF(self%mode==0)THEN
      f=self%ffp_scale*self%I%f(psitmp(1))+self%I%f_offset
    ELSE
      f=SIGN(1.d0,self%I%f_offset)*SQRT(self%ffp_scale*self%I%F(psitmp(1)) + self%I%f_offset**2)
    END IF
    do l=1,device%fe_rep%nce
      call oft_blag_eval(device%fe_rep,j,l,device%fe_rep%quad%pts(:,m),rop)
      rhs_loc(l)=rhs_loc(l)+rop*f*det/(pt(1)+gs_epsilon)
    end do
  end do
  !---Get local to global DOF mapping
  call device%fe_rep%ncdofs(j,j_lag)
  do l=1,device%fe_rep%nce
    m=j_lag(l)
    !$omp atomic
    vals_tmp(m)=vals_tmp(m)+rhs_loc(l)
  end do
end do
!$omp end do
deallocate(rhs_loc,j_lag)
!$omp end parallel
CALL rhs%restore_local(vals_tmp,add=.TRUE.)
call device%zerob_bc%apply(rhs)
IF(.NOT.ASSOCIATED(self%chi))CALL self%psi%new(self%chi)
call solver%apply(self%chi,rhs)
!---
call rhs%delete
call psihat%delete
call dels_grnd%delete
DEALLOCATE(rhs,psihat,dels_grnd)
CALL solver%delete(.TRUE.)
DEALLOCATE(solver)
CALL psi_interp%delete
DEALLOCATE(vals_tmp)
end subroutine gs_get_chi
!------------------------------------------------------------------------------
!> Compute toroidal current for Grad-Shafranov equilibrium
!------------------------------------------------------------------------------
function gs_itor(self,psi_vec) result(itor)
class(gs_equil), intent(inout) :: self !< G-S object
class(oft_vector), optional, intent(inout) :: psi_vec !< Needs docs
real(8):: itor !< Toroidal current
class(oft_vector), pointer :: x
real(r8), pointer, dimension(:) :: vals_tmp
call self%psi%new(x)
!---Compute total current
IF(PRESENT(psi_vec))THEN
  call self%device%dels%apply(psi_vec,x)
ELSE
  call self%device%dels%apply(self%psi,x)
END IF
call self%device%gs_zerob_bc%apply(x)
NULLIFY(vals_tmp)
call x%get_local(vals_tmp)
itor=sum(vals_tmp)*self%psiscale
call x%delete()
DEALLOCATE(x,vals_tmp)
end function gs_itor
!------------------------------------------------------------------------------
!> Compute toroidal current for Grad-Shafranov equilibrium
!------------------------------------------------------------------------------
subroutine gs_itor_nl(self,itor,centroid)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(out) :: itor !< Toroidal current
real(8), optional, intent(out) :: centroid(2) !< Current centroid (optional) [2]
type(oft_lag_brinterp), target :: psi_eval,bcross_kappa_fun
type(oft_lag_bginterp), target :: psi_geval
real(8) :: itor_loc,goptmp(3,3),v,psitmp(1),bcross_kappa(1),H,ani_fac,pani(2)
real(8) :: pt(3),curr_cent(2)
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
integer(4) :: i,m
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
type(gs_factory), pointer :: device
IF(.NOT.self%has_plasma)THEN
  IF(PRESENT(centroid))centroid = 0.d0
  itor=0.d0
  RETURN
END IF
!---
device=>self%device
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
IF(ASSOCIATED(self%P_ani))THEN
  CALL psi_geval%shared_setup(psi_eval)
  CALL self%psi%new(bcross_kappa_fun%u)
  CALL gs_bcrosskappa(self,bcross_kappa_fun%u)
  CALL bcross_kappa_fun%setup(device%fe_rep)
ELSE
  NULLIFY(bcross_kappa_fun%u)
END IF
!---
itor=0.d0
curr_cent=0.d0
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
ALLOCATE(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
do i=1,device%fe_rep%mesh%nc
  IF(device%fe_rep%mesh%reg(i)/=1)CYCLE
  CALL gs_plasma_cell_quad(self,i,rule,psi_eval%vals,cut_pts,cut_wts,nq,qpts,qwts)
  do m=1,nq
    call device%fe_rep%mesh%jacobian(i,qpts(:,m),goptmp,v)
    call psi_eval%interp(i,qpts(:,m),goptmp,psitmp)
    ! IF(psitmp(1)<self%plasma_bounds(1).OR.psitmp(1)>self%plasma_bounds(2))CYCLE
    pt=device%fe_rep%mesh%log2phys(i,qpts(:,m))
    IF(clipped)psitmp(1)=MAX(psitmp(1),self%plasma_bounds(1))
    !---Compute Magnetic Field
    IF(clipped.OR.(gs_test_bounds(self,pt).AND.psitmp(1)>self%plasma_bounds(1)))THEN
      IF(self%mode==0)THEN
        itor_loc = self%I%Fp(psitmp(1))*((self%ffp_scale**2)*self%I%f(psitmp(1))+self%ffp_scale*self%I%f_offset)/(pt(1)+gs_epsilon)
      ELSE
        itor_loc = 0.5d0*self%ffp_scale*self%I%Fp(psitmp(1))/(pt(1)+gs_epsilon)
      END IF
      ! Handle anisotropic pressure
      IF(ASSOCIATED(self%P_ani))THEN
        CALL self%P_ani%interp(i,qpts(:,m),goptmp,pani)
        CALL bcross_kappa_fun%interp(i,qpts(:,m),goptmp,bcross_kappa)
        itor_loc = itor_loc + self%p_scale*pt(1)*(self%P%fp(psitmp(1))*pani(2)+self%P%f(psitmp(1))*(pani(1)-pani(2))*bcross_kappa(1))
      ELSE
        itor_loc = itor_loc + self%p_scale*pt(1)*self%P%Fp(psitmp(1))
      END IF
      itor = itor + itor_loc*v*qwts(m)
      curr_cent = curr_cent + itor_loc*pt(1:2)*v*qwts(m)
    END IF
  end do
end do
DEALLOCATE(cut_pts,cut_wts)
IF(PRESENT(centroid))centroid = curr_cent/itor
itor=itor*self%psiscale
IF(ASSOCIATED(bcross_kappa_fun%u))THEN
  CALL bcross_kappa_fun%u%delete
  DEALLOCATE(bcross_kappa_fun%u)
  CALL bcross_kappa_fun%delete
  CALL psi_geval%delete()
END IF
CALL psi_eval%delete()
end subroutine gs_itor_nl
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_update_bounds(self,track_opoint)
class(gs_equil), intent(inout) :: self
logical, optional, intent(in) :: track_opoint
type(oft_lag_brinterp) :: psi_interp
integer(4) :: i,j,cell,ierr,ind_sort(max_xpoints),trace_err,itmp
REAL(8) :: old_bounds(2),f(3),goptmp(3,3),v,psitmp(1),alt_max
REAL(8) :: alt_r,alt_z,zmin,zmax,pttmp(2),vtmp,ilim_tmp,ilim_psi
REAL(8) :: x_point(2,max_xpoints),t1,t2,x_psi(max_xpoints),x_psi_sort(max_xpoints),x_tmp
REAL(8) :: x_point_old(2,max_xpoints),x_vec_old(2,max_xpoints)
REAL(8), POINTER :: psi_vals(:)
REAL(8), PARAMETER :: tol=1.d-8, bounds_exp=2.5d-2
logical :: x_cut_on
logical, allocatable :: x_masked(:)
type(gs_factory), pointer :: device
device=>self%device
t1=omp_get_wtime()
trace_err=0
old_bounds=self%plasma_bounds
! IF(.NOT.ASSOCIATED(self%rlcfs))ALLOCATE(self%rlcfs(self%nlcfs,3))
!---Check boundary as limiter
NULLIFY(psi_vals)
CALL self%psi%get_local(psi_vals)
! CALL vector_cast(psiv,self%psi)

! t1=omp_get_wtime()
IF(device%mirror_mode)THEN
  IF(device%nlimiter_pts==0)CALL oft_abort("Mirror mode requires at least one non-node limiter point", &
    "gs_update_bounds",__FILE__)
  self%o_point=[0.05d0,0.d0] ! TODO: Handle this better!
  self%plasma_bounds(2)=0.d0
  x_point(1,:)=-1.d0
ELSE
  IF(PRESENT(track_opoint))THEN
    IF(.NOT.track_opoint)self%o_point(1)=-1.d0
  ELSE
    self%o_point(1)=-1.d0
  END IF
  IF(device%dipole_mode)THEN
    !---Check limiters
    ilim_psi=1.d99
    DO i=device%nlimiter_nds+1,device%nlimiter_nds+device%ninner_limiter_nds
      j=device%limiter_nds(i)
      IF(psi_vals(j)<ilim_psi)THEN
        ilim_psi=psi_vals(j)
        self%o_point=device%rlimiter_nds(:,i)
      END IF
    END DO
    self%plasma_bounds(2)=ilim_psi
    pttmp=self%o_point
  END IF
  CALL gs_analyze_saddles(self, self%o_point, self%plasma_bounds(2), x_point, x_psi)
  IF(device%dipole_mode)self%o_point=pttmp ! TODO: Handle this better!
END IF
! t2=omp_get_wtime()
! WRITE(*,*)'Analyze',t2-t1
! alt_r=-1.d0
! CALL gs_psimax(self,alt_max,alt_r,alt_z)
! WRITE(*,*)'CHK:'
! WRITE(*,*)'  ',self%plasma_bounds(2),alt_max
! WRITE(*,*)'  ',self%o_point(1),alt_r
! WRITE(*,*)'  ',self%o_point(2),alt_z
IF(self%o_point(1)<0.d0)THEN
  self%plasma_bounds(1)=MAXVAL(psi_vals) !MINVAL(psiv%v)
  self%plasma_bounds(2)=MAXVAL(psi_vals)
  self%nx_points=0
  self%o_point=[(device%rmin+device%rmax)/2.d0, 0.d0]
  DEALLOCATE(psi_vals)
  RETURN
END IF

self%plasma_bounds(1)=-1.d99
! CALL reset_lcfs

!---Look for X-points
self%nx_points=0
self%x_cut=0.d0
self%x_cut_skipped=.FALSE.
self%diverted=.FALSE.
x_psi_sort=1.d99
zmin=device%spatial_bounds(1,2)
zmax=device%spatial_bounds(2,2)
DO i=1,max_xpoints
  ! IF(ABS(x_point(2,i))<0.2d0)CYCLE
  IF(x_point(1,i)>0.d0.AND.SQRT(SUM((x_point(:,i)-self%o_point)**2))>5.d-2)THEN
    IF(x_psi(i)>self%plasma_bounds(1))THEN
      self%plasma_bounds(1)=x_psi(i)
      self%diverted=.TRUE.
    END IF
    IF(self%o_point(2)>x_point(2,i))zmin=MAX(zmin,x_point(2,i))
    IF(self%o_point(2)<x_point(2,i))zmax=MIN(zmax,x_point(2,i))
    ! IF(oft_debug_print(1))THEN
    !   WRITE(*,'(2A,5ES11.3)')oft_indent,'  X-point:',x_psi(i),x_point(:,i),self%o_point
    ! END IF
    self%nx_points=self%nx_points+1
    ! self%x_points(:,self%nx_points)=x_point(:,i)
    ind_sort(self%nx_points)=i
    x_psi_sort(self%nx_points)=x_psi(i)
  END IF
END DO

self%x_points(1,:)=-1.d0
IF(self%nx_points>0)THEN
  CALL sort_array(x_psi_sort,ind_sort,self%nx_points)
  DO i=1,self%nx_points
    self%x_points(:,i)=x_point(:,ind_sort(i))
    IF(device%dipole_mode)THEN
      self%x_vecs(:,i) = (self%o_point+[device%rmax,0.d0])/2.d0 - self%x_points(:,i)
    ELSE
      self%x_vecs(:,i)=self%o_point-self%x_points(:,i)
    END IF
    IF(oft_debug_print(1))THEN
      WRITE(*,'(2A,5ES11.3)')oft_indent,'  X-point:',x_psi_sort(i),self%x_points(:,i),self%x_vecs(:,i)
    END IF
  END DO
  ALLOCATE(x_masked(self%nx_points))
  x_masked=.TRUE.
  DO i=1,self%nx_points
    x_vec_old(:,i)=self%x_vecs(:,i)
    x_point_old(:,i)=self%x_points(:,i)
    DO j=1,self%nx_points
      IF(i==j)CYCLE
      x_masked(i)=x_masked(i).AND.(DOT_PRODUCT(self%x_points(:,i)-self%x_points(:,j),self%x_vecs(:,j))>0.d0)
    END DO
    IF(oft_debug_print(1))THEN
      WRITE(*,'(2A,5ES11.3,L1)')oft_indent,'  X-point:',x_psi_sort(i),self%x_points(:,i),self%x_vecs(:,i),.NOT.x_masked(i)
    END IF
  END DO
  j=0
  DO i=1,self%nx_points
    IF(x_masked(i))CYCLE
    j=j+1
    self%x_points(:,j)=x_point_old(:,i)
    self%x_vecs(:,j)=x_vec_old(:,i)
  END DO
  DO i=1,self%nx_points
    IF(.NOT.x_masked(i))CYCLE
    j=j+1
    self%x_points(:,j)=x_point_old(:,i)
    self%x_vecs(:,j)=x_vec_old(:,i)
    self%plasma_bounds(1)=x_psi_sort(i)
  END DO
  self%nx_points=j
  x_cut_on=ANY(x_masked).AND.(.NOT.device%dipole_mode)
  DEALLOCATE(x_masked)
END IF

psi_interp%u=>self%psi
CALL psi_interp%setup(device%fe_rep)

! !---Get plasma boundary contour
! IF(self%plasma_bounds(1)>-1.d98)THEN
!   ! CALL get_lcfs
!   self%rlcfs(1,1)=zmin
!   self%rlcfs(self%nlcfs,1)=zmax
! END IF
! t1=omp_get_wtime()
! WRITE(*,*)'LCFS',t1-t2

! self%plasma_bounds(1)=-1.d99
v=self%plasma_bounds(1)
! WRITE(*,*)'CHK',v
!$omp parallel private(i,j,cell,f,psitmp,vtmp,pttmp)
! reduction(max:v)
vtmp=self%plasma_bounds(1)
!$omp do
DO i=1,device%nlimiter_nds
  j=device%limiter_nds(i)
  IF(psi_vals(j)>vtmp.AND.gs_test_bounds(self,device%rlimiter_nds(:,i)))THEN
    vtmp=psi_vals(j)
    pttmp=device%rlimiter_nds(:,i)
    ! WRITE(*,*)i,device%rlimiter_nds(:,i),vtmp
  END IF
END DO
!$omp enddo nowait

!---Check limiters
cell=0
! psi_interp%u=>self%psi
!$omp do
DO i=1,device%nlimiter_pts
  IF(.NOT.gs_test_bounds(self,device%limiter_pts(:,i)))CYCLE
  CALL bmesh_findcell(device%fe_rep%mesh,cell,device%limiter_pts(:,i),f)
  IF((MAXVAL(f)>1.d0+tol).OR.(MINVAL(f)<-tol))CYCLE
  CALL psi_interp%interp(cell,f,goptmp,psitmp)
  IF(psitmp(1)>vtmp)THEN
    vtmp=psitmp(1)
    pttmp=device%limiter_pts(:,i)
  END IF
  ! v=MAX(v,psitmp(1))
END DO

!$omp critical
IF(vtmp>v)THEN
  v=vtmp
  self%lim_point=pttmp
END IF
!$omp end critical
!$omp end parallel
DEALLOCATE(psi_vals)
! t2=omp_get_wtime()
! WRITE(*,*)'Limiter',t2-t1
!---In mirror mode the plasma boundary is set only by limiter points, so at least one must be used
IF(device%mirror_mode.AND.(v<-1.d98))CALL oft_abort("Mirror mode requires at least one limiter point "// &
  "in the plasma region","gs_update_bounds",__FILE__)

IF(v>self%plasma_bounds(1).OR.self%nx_points==0)THEN
  self%plasma_bounds(1)=v
  self%diverted=.FALSE.
  ! self%nx_points=0
  ! CALL get_lcfs
  IF(self%plasma_bounds(1)<-1.d98)self%plasma_bounds(1)=v
ELSE
  self%lim_point=self%x_points(:,self%nx_points)
  !---Also cut at the active X-point across its own core axis: at a skewed X-point (e.g. with a second
  !---X-point nearby) the O - X cut alone lets part of its private-flux region past it
  IF(x_cut_on)CALL core_axis(self%x_points(:,self%nx_points),self%x_vecs(:,self%nx_points),self%x_cut)
  IF(oft_debug_print(1))THEN
    WRITE(*,'(2A,5ES11.3)')oft_indent,'  Active X-point:',self%plasma_bounds(1), &
      self%x_points(:,self%nx_points),self%o_point
  END IF
END IF
CALL psi_interp%delete()
IF(trace_err/=0)CALL oft_warn("gs_update_bounds: Trace did not complete")
! t1=omp_get_wtime()
! WRITE(*,*)'Finalize',t1-t2
IF(device%full_domain)THEN
  self%plasma_bounds=[-1.d99,1.d99]
  self%diverted=.FALSE.
  self%nx_points=0
END IF
!
IF(.NOT.self%has_plasma)RETURN
IF(oft_debug_print(1).AND.oft_env%pm)THEN
  WRITE(*,'(2A,4ES11.3)')oft_indent,'New plasma bounds',self%plasma_bounds,self%o_point
END IF
device%timing(4)=device%timing(4)+(omp_get_wtime()-t1)
CONTAINS
!> Unit vector along the Hessian eigenvector of \f$ \psi \f$ at the X-point `pt` along which \f$ \psi \f$
!! rises toward the axis value (into the core and the private-flux region), on the side of `vec`
SUBROUTINE core_axis(pt,vec,cut)
REAL(8), INTENT(in) :: pt(2) !< X-point
REAL(8), INTENT(in) :: vec(2) !< A vector toward the O-point
REAL(8), INTENT(inout) :: cut(2) !< The core axis (unchanged off the mesh)
TYPE(oft_lag_bg2interp) :: psi_g2interp
INTEGER(4) :: icell
REAL(8) :: fl(3),gop(3,3),vol,d2(6),lam,ax(2)
icell=0
CALL bmesh_findcell(device%fe_rep%mesh,icell,pt,fl)
IF((icell==0).OR.(MAXVAL(fl)>1.d0+tol).OR.(MINVAL(fl)<-tol))RETURN
CALL psi_g2interp%shared_setup(psi_interp)
CALL device%fe_rep%mesh%jacobian(icell,fl,gop,vol)
CALL psi_g2interp%interp(icell,fl,gop,d2)
CALL psi_g2interp%delete()
!---Hessian eigenvalue with the sign of psi_axis - psi_X, and its eigenvector
lam=(d2(1)+d2(4))/2.d0+SIGN(SQRT(((d2(1)-d2(4))/2.d0)**2+d2(2)**2),self%plasma_bounds(2)-self%plasma_bounds(1))
IF(ABS(lam-d2(1))>ABS(lam-d2(4)))THEN
  ax=[d2(2),lam-d2(1)]
ELSE
  ax=[lam-d2(4),d2(2)]
END IF
IF(SUM(ax**2)==0.d0)RETURN
!---Core side ambiguous (axis within 30 degrees of normal to O - X): keep the O - X cut only
IF(ABS(DOT_PRODUCT(ax,vec))<0.5d0*SQRT(SUM(ax**2)*SUM(vec**2)))THEN
  self%x_cut_skipped=.TRUE.
  RETURN
END IF
cut=SIGN(1.d0,DOT_PRODUCT(ax,vec))*ax/SQRT(SUM(ax**2))
END SUBROUTINE core_axis
end subroutine gs_update_bounds
!------------------------------------------------------------------------------
!> Analyze psi and location stationary points where \f$ | \nabla \psi | = 0 \f$
!!
!! The location of the plasma axis is found as the O-point with the maximum
!! value of \f$ \psi \f$. A list of unique X-points is also returned for use
!! in determining the limiting surface (LCFS).
!------------------------------------------------------------------------------
subroutine gs_analyze_saddles(self,o_point,o_psi,x_point,x_psi)
class(gs_equil), intent(inout) :: self
real(8), intent(inout) :: o_point(2)
real(8), intent(inout) :: o_psi
real(8), intent(out) :: x_point(2,max_xpoints),x_psi(max_xpoints)
integer(4), PARAMETER :: npts = 10, max_unique = 20
integer(4) :: i,j,m,n_unique,stype,stypes(max_unique),cell,nx_points
integer(4), allocatable :: ncuts(:)
real(8) :: saddle_loc(2),saddle_psi,unique_saddles(3,max_unique),ptmp(2),f(3),loc_vals(3)
real(8) :: psi_scale_len,psi_min,psi_max
real(8) :: region(2,2) = RESHAPE([-1.d99,1.d99,-1.d99,1.d99], [2,2])
character(len=20) :: loc_str,loc_str2
type(oft_lag_brinterp), target :: psi_eval
type(oft_lag_bginterp), target :: psi_geval
type(oft_lag_bg2interp), target :: psi_g2eval
CLASS(oft_bmesh), POINTER :: smesh
type(gs_factory), pointer :: device
device=>self%device
!
psi_eval%u=>self%psi
active_targets%psi_eval=>psi_eval
CALL psi_eval%setup(device%fe_rep)
CALL psi_geval%shared_setup(psi_eval)
CALL psi_g2eval%shared_setup(psi_eval)
active_targets%psi_geval=>psi_geval
active_targets%psi_g2eval=>psi_g2eval
!---Find initial guess from linear grid
smesh=>device%fe_rep%mesh
ALLOCATE(ncuts(smesh%np))
ncuts=0
psi_min=1.d99; psi_max=-1.d99
!$omp parallel do private(loc_vals) reduction(min:psi_min) reduction(max:psi_max)
DO i=1,smesh%nc
  ! IF(smesh%reg(i)/=1)CYCLE
  IF(device%saddle_cmask(i))CYCLE
  loc_vals=psi_eval%vals(smesh%lc(:,i))
  psi_min=MIN(psi_min,MINVAL(loc_vals))
  psi_max=MAX(psi_max,MAXVAL(loc_vals))
  IF((loc_vals(1)-loc_vals(2))*(loc_vals(3)-loc_vals(1))>0)THEN
    !$omp atomic
    ncuts(smesh%lc(1,i))=ncuts(smesh%lc(1,i))+1
  END IF
  IF((loc_vals(2)-loc_vals(3))*(loc_vals(1)-loc_vals(2))>0)THEN
    !$omp atomic
    ncuts(smesh%lc(2,i))=ncuts(smesh%lc(2,i))+1
  END IF
  IF((loc_vals(3)-loc_vals(1))*(loc_vals(2)-loc_vals(3))>0)THEN
    !$omp atomic
    ncuts(smesh%lc(3,i))=ncuts(smesh%lc(3,i))+1
  END IF
END DO
!$omp do simd
DO i=1,smesh%np
  IF(device%saddle_pmask(i))ncuts(i)=-1
END DO
!
psi_scale_len = ABS(psi_max-psi_min)*5.d0/SQRT(device%lim_area)
unique_saddles=-1.d99
IF(.NOT.device%dipole_mode)o_psi=-1.d99
n_unique=0
!
DO i=1,smesh%np
  IF((ncuts(i)==0).OR.(ncuts(i)>3))THEN
    IF((ncuts(i)==0).AND.(o_point(1)>0.d0).AND.(.NOT.device%dipole_mode))THEN
      saddle_loc=o_point
    ELSE
      saddle_loc=smesh%r(1:2,i)
    END IF
    WRITE(loc_str,'(2ES10.2)')saddle_loc
    ! IF(ALL(smesh%reg(smesh%lpc(smesh%kpc(i):smesh%kpc(i+1)-1))/=1))CYCLE
    IF(ncuts(i)==0)stype=1
    IF(ncuts(i)>3)stype=3
    IF(device%fe_rep%order>1)THEN
      CALL gs_find_saddle(self,psi_scale_len,saddle_psi,saddle_loc,stype)
    ELSE
      saddle_psi=psi_eval%vals(i)
    END IF
    IF(stype<0)THEN
      IF(oft_debug_print(1))THEN
        WRITE(loc_str,'(2ES10.2)')smesh%r(1:2,i)
        CALL oft_warn("Failed to refine candidate stationary point at "//loc_str)
      END IF
      CYCLE
    ELSE IF(stype==11)THEN
      IF(oft_debug_print(1))THEN
        WRITE(loc_str,'(2ES10.2)')smesh%r(1:2,i)
        CALL oft_warn("Ignoring candidate O-point outside plasma "//loc_str)
      END IF
      CYCLE
    END IF
    IF(saddle_psi>-1.d98)THEN
      DO m=1,n_unique
        IF(SQRT(SUM((saddle_loc-unique_saddles(1:2,m))**2))<2.d-2)THEN
          IF(stype/=stypes(m))THEN
            IF(stype==1)THEN
              o_psi = MAX(o_psi,saddle_psi)
              stypes(m)=1
            END IF
            IF(oft_debug_print(1))THEN
              WRITE(loc_str2,'(2ES10.2)')unique_saddles(1:2,m)
              IF(stype==1)THEN
                CALL oft_warn("Candidate O-point converged to an existing X-point location "//loc_str//" "//loc_str2)
              ELSE
                CALL oft_warn("Candidate X-point converged to the existing O-point location "//loc_str//" "//loc_str2)
              ENDIF
            END IF
          END IF
          EXIT
        END IF
      END DO
      IF(m>n_unique.AND.n_unique<max_unique)THEN
        n_unique = n_unique + 1
        unique_saddles(1:2,n_unique) = saddle_loc
        unique_saddles(3,n_unique) = saddle_psi
        stypes(n_unique) = stype
        !
        cell=0
        CALL bmesh_findcell(smesh,cell,saddle_loc,f)
        IF(smesh%reg(cell)/=1)CYCLE
        IF(stype==1)o_psi = MAX(o_psi,saddle_psi)
      END IF
    END IF
  END IF
END DO
DEALLOCATE(ncuts)
CALL psi_eval%delete
CALL psi_geval%delete
CALL psi_g2eval%delete
IF(oft_debug_print(2))THEN
  WRITE(*,*)
  WRITE(*,*)'Saddle points',n_unique
END IF
o_point(1)=-1.d0
x_point(1,:)=-1.d0
nx_points=0
DO m=1,n_unique
  ptmp=unique_saddles(1:2,m)
  cell=0
  CALL bmesh_findcell(smesh,cell,unique_saddles(1:2,m),f)
  IF(oft_debug_print(2))WRITE(*,*)stypes(m),unique_saddles(:,m),smesh%reg(cell)
  IF(device%saddle_rmask(smesh%reg(cell)))CYCLE
  IF((stypes(m)==1).AND.(ABS(o_psi-unique_saddles(3,m))<1.d-8))THEN
    IF(smesh%reg(cell)/=1)CYCLE
    o_point=unique_saddles(1:2,m)
    CYCLE
  END IF
  !
  nx_points=nx_points+1
  IF(nx_points>max_xpoints)CALL oft_abort("Found too many X-points","gs_analyze_saddles",__FILE__)
  x_point(:,nx_points)=unique_saddles(1:2,m)
  x_psi(nx_points)=unique_saddles(3,m)
END DO
IF(oft_debug_print(2))WRITE(*,*)
end subroutine gs_analyze_saddles
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_find_saddle(self,psi_scale_len,psi_x,pt,stype)
class(gs_equil), intent(inout) :: self
real(8), intent(in) :: psi_scale_len
real(8), intent(inout) :: psi_x
real(8), intent(inout) :: pt(2)
integer(4), intent(inout) :: stype
integer(4) :: i
real(8) :: ptmp(2),gpsitmp(2),f(3),goptmp(3,3),v,mag_min,psi_circ(36),pt_circ(2)
!---MINPACK variables
real(8) :: ftol,xtol,gtol,epsfcn,factor,dx
real(8), allocatable, dimension(:) :: diag,wa1,wa2,wa3,wa4,qtf
real(8), allocatable, dimension(:,:) :: fjac
integer(4) :: maxfev,mode,nprint,info,nfev,ldfjac,ncons,ncofs,njev
integer(4), allocatable, dimension(:) :: ipvt
type(gs_factory), pointer :: device
device=>self%device
!---Determine initial guess from cell search
! psi_eval%u=>self%psi
! psi_geval%u=>self%psi
stype=-ABS(stype)
f=1.d0/3.d0
mag_min=1.d99
psi_x=-1.d99
goptmp=1.d0
active_targets%cell=0
CALL bmesh_findcell(device%fe_rep%mesh,active_targets%cell,pt,f)
IF((active_targets%cell==0).OR.(minval(f)<-1.d-3).OR.(maxval(f)>1.d0+1.d-3))RETURN
IF((stype==-1).AND.(device%fe_rep%mesh%reg(active_targets%cell)/=1))THEN
  stype=11
  RETURN
END IF
!---Use MINPACK to find maximum (zero gradient)
ncons=2
ncofs=2
allocate(diag(ncofs),fjac(ncons,ncofs))
allocate(qtf(ncofs),wa1(ncofs),wa2(ncofs))
allocate(wa3(ncofs),wa4(ncons))
allocate(ipvt(ncofs))
mode = 1
factor = 1.d0
maxfev = 100
ftol = 1.d-9
xtol = 1.d-8
gtol = 1.d-8
epsfcn = SQRT(device%fe_rep%mesh%ca(active_targets%cell)*2.d0)/REAL(device%fe_rep%order,8)*0.04d0 !5.d-4
nprint = 0
ldfjac = ncons
ptmp=pt
call lmdif(psimax_error,ncons,ncofs,ptmp,gpsitmp, &
            ftol,xtol,gtol,maxfev,epsfcn,diag,mode,factor,nprint,info, &
            nfev,fjac,ldfjac,ipvt,qtf,wa1,wa2,wa3,wa4)
! call lmder(psimax_error_grad,ncons,ncofs,ptmp,gpsitmp,fjac,ldfjac, &
!             ftol,xtol,gtol,maxfev,diag,mode,factor,nprint,info,nfev,njev, &
!             ipvt,qtf,wa1,wa2,wa3,wa4)
deallocate(diag,fjac,qtf,wa1,wa2)
deallocate(wa3,wa4,ipvt)
!---Get axis values
CALL bmesh_findcell(device%fe_rep%mesh,active_targets%cell,ptmp,f)
IF((active_targets%cell==0).OR.(minval(f)<-1.d-3).OR.(maxval(f)>1.d0+1.d-3))THEN
  ! CALL psi_eval%delete()
  RETURN
END IF
IF(device%saddle_rmask(device%fe_rep%mesh%reg(active_targets%cell)))RETURN ! Dont allow saddles outside of allowable regions
IF(SQRT(SUM(gpsitmp**2))>psi_scale_len)RETURN
call active_targets%psi_eval%interp(active_targets%cell,f,goptmp,gpsitmp(1:1))
psi_x=gpsitmp(1)
pt=ptmp
stype=ABS(stype)
end subroutine gs_find_saddle
!------------------------------------------------------------------------------
!> Test whether a point is inside the LCFS
!------------------------------------------------------------------------------
function gs_test_bounds(self,pt) result(in_bounds)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(in) :: pt(2) !< Location to test in/out of plasma
integer(4) :: i
real(8) :: rmin,rmax
logical :: in_bounds
in_bounds=.TRUE.
in_bounds=in_bounds.AND.(pt(1)>=self%device%spatial_bounds(1,1).AND.pt(1)<=self%device%spatial_bounds(2,1))
in_bounds=in_bounds.AND.(pt(2)>=self%device%spatial_bounds(1,2).AND.pt(2)<=self%device%spatial_bounds(2,2))
DO i=1,self%nx_points
  in_bounds=in_bounds.AND.(DOT_PRODUCT(pt-self%x_points(:,i),self%x_vecs(:,i))>0.d0)
END DO
IF((self%nx_points>0).AND.ANY(self%x_cut/=0.d0))in_bounds=in_bounds.AND. &
  (DOT_PRODUCT(pt-self%x_points(:,self%nx_points),self%x_cut)>0.d0)
end function gs_test_bounds
!------------------------------------------------------------------------------
!> Compute magnetic fields from Grad-Shafranov equilibrium
!------------------------------------------------------------------------------
subroutine gs_save_fields(self,pts,npts,filename)
class(gs_equil), intent(inout) :: self !< G-S object
integer(4), intent(in) :: npts !< Number of points to sample
real(8), intent(in) :: pts(2,npts) !< Sampling locations [2,npts]
character(LEN=*), intent(in) :: filename !< Output file for field data
type(oft_lag_brinterp), target :: psi_eval
type(oft_lag_bginterp), target :: psi_geval
real(8) :: v,psitmp(1),gpsitmp(3),f(3),goptmp(3,3),B(5),pttmp(3),pani(2)
integer(4) :: i,cell,io_unit
type(gs_factory), pointer :: device
device=>self%device
!---
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
CALL psi_geval%shared_setup(psi_eval)
!---
cell=0
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
WRITE(io_unit,'(A)')"# R, Z, Br, Bt, Bz, Psi-Psi_a, P"
!---
DO i=1,npts
  cell=0
  pttmp(1:2)=pts(:,i)
  CALL bmesh_findcell(device%fe_rep%mesh,cell,pttmp,f)
  CALL device%fe_rep%mesh%jacobian(cell,f,goptmp,v)
  CALL psi_eval%interp(cell,f,goptmp,psitmp)
  CALL psi_geval%interp(cell,f,goptmp,gpsitmp)
  !---
  B([1,3])=[-gpsitmp(2),gpsitmp(1)]/pts(1,i)
  IF(self%mode==0)THEN
    B(2)=(self%ffp_scale*self%I%f(psitmp(1))+self%I%f_offset)/pts(1,i)
  ELSE
    B(2)=SIGN(1.d0,self%I%f_offset)*SQRT(self%ffp_scale*self%I%f(psitmp(1)) + self%I%f_offset**2)/pts(1,i)
  END IF
  B=B*self%psiscale
  ! Handle anisotropic pressure
  IF(ASSOCIATED(self%P_ani))THEN
    CALL self%P_ani%interp(cell,f,goptmp,pani)
    B(5) = self%p_scale*self%P%fp(psitmp(1))*pani(2)*self%psiscale/mu0
  ELSE
    B(5) = self%p_scale*self%P%f(psitmp(1))*self%psiscale/mu0
  END IF
  IF(self%plasma_bounds(1)<-1.d98)THEN
    B(4)=psitmp(1)
  ELSE
    B(4)=psitmp(1)-self%plasma_bounds(1)
  END IF
  !---
  WRITE(io_unit,'(7E18.10)')pts(:,i),B
END DO
CLOSE(io_unit)
CALL psi_eval%delete
CALL psi_geval%delete
end subroutine gs_save_fields
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE psi2pt_error(m,n,cofs,err,iflag)
integer(4), intent(in) :: m,n
real(8), intent(in) :: cofs(n)
real(8), intent(out) :: err(m)
integer(4), intent(inout) :: iflag
real(8) :: f(3),goptmp(3,3),psitmp(1),pt(2)
!---
pt=cofs(1)*active_targets%vec + active_targets%pt
call bmesh_findcell(active_targets%psi_eval%mesh,active_targets%cell,pt,f)
IF(active_targets%cell==0)THEN
  err(1)=active_targets%psi
  RETURN
END IF
call active_targets%psi_eval%interp(active_targets%cell,f,goptmp,psitmp)
err(1)=psitmp(1)-active_targets%psi
end subroutine psi2pt_error
!------------------------------------------------------------------------------
!> Find position of psi along a vector search direction
!------------------------------------------------------------------------------
subroutine gs_psi2pt(self,psi_target,pt,pt_con,vec,psi_int)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(in) :: psi_target !< Target \f$ \psi \f$ value to find
real(8), intent(inout) :: pt(2) !< Guess location (input); Closest point found (output) [2]
real(8), intent(in) :: pt_con(2) !< Location defining origin of search path
real(8), intent(in) :: vec(2) !< Vector defining direction of search path
type(oft_lag_brinterp), target, optional, intent(inout) :: psi_int !< Interpolation object (created internally if not passed)
type(oft_lag_brinterp), target :: psi_eval
!---MINPACK variables
real(8) :: ftol,xtol,gtol,epsfcn,factor,cofs(1),error(1)
real(8), allocatable, dimension(:) :: diag,wa1,wa2,wa3,wa4,qtf
real(8), allocatable, dimension(:,:) :: fjac
integer(4) :: maxfev,mode,nprint,info,nfev,ldfjac,ncons,ncofs
integer(4), allocatable, dimension(:) :: ipvt
!---
IF(PRESENT(psi_int))THEN
  active_targets%psi_eval=>psi_int
ELSE
  psi_eval%u=>self%psi
  CALL psi_eval%setup(self%device%fe_rep)
  active_targets%psi_eval=>psi_eval
END IF
active_targets%psi=psi_target
active_targets%cell=0
! z_con_active=z
! rax_con_active=self%o_point(1)
active_targets%pt=pt_con
active_targets%vec=vec
!---Use MINPACK to find maximum (zero gradient)
ncons=1
ncofs=1
allocate(diag(ncofs),fjac(ncons,ncofs))
allocate(qtf(ncofs),wa1(ncofs),wa2(ncofs))
allocate(wa3(ncofs),wa4(ncons))
allocate(ipvt(ncofs))
mode = 1
factor = 1.d0
maxfev = 100
ftol = 1.d-9
xtol = 1.d-8
gtol = 1.d-8
epsfcn = 1.d-4
nprint = 0
ldfjac = ncons
cofs(1)=DOT_PRODUCT(pt-active_targets%pt,active_targets%vec)
call lmdif(psi2pt_error,ncons,ncofs,cofs,error, &
              ftol,xtol,gtol,maxfev,epsfcn,diag,mode,factor,nprint,info, &
              nfev,fjac,ldfjac,ipvt,qtf,wa1,wa2,wa3,wa4)
deallocate(diag,fjac,qtf,wa1,wa2)
deallocate(wa3,wa4,ipvt)
IF(.NOT.PRESENT(psi_int))CALL psi_eval%delete()
!---Save back result
pt=active_targets%pt+cofs(1)*active_targets%vec
end subroutine gs_psi2pt
!------------------------------------------------------------------------------
!> Find position of psi along a radial chord
!------------------------------------------------------------------------------
subroutine gs_psi2r(self,psi_target,pt,psi_int)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(in) :: psi_target !< Target \f$ \psi \f$ value to find
real(8), intent(inout) :: pt(2) !< Guess location (input); Closest point found, by changing R only (output) [2]
type(oft_lag_brinterp), target, optional, intent(inout) :: psi_int
real(8) :: vec(2)
vec=[1.d0,0.d0]
CALL gs_psi2pt(self,psi_target,pt,[self%o_point(1),pt(2)],vec,psi_int)
end subroutine gs_psi2r
!------------------------------------------------------------------------------
!> Compute diamagentic flux
!------------------------------------------------------------------------------
function gs_dflux(self) result(dflux)
class(gs_equil), intent(inout) :: self !< G-S object
real(8) :: dflux !< Toroidal flux increment due to plasma
type(oft_lag_brinterp), target :: psi_eval
real(8) :: goptmp(3,3),v,psitmp(1),pt(3)
real(8) :: Btor
REAL(r8), ALLOCATABLE, TARGET :: cut_pts(:,:),cut_wts(:)
REAL(r8), POINTER, DIMENSION(:,:) :: qpts
REAL(r8), POINTER, DIMENSION(:) :: qwts
integer(4) :: i,m
INTEGER(i4) :: nq,ncut_max,rule
LOGICAL :: clipped
type(gs_factory), pointer :: device
device=>self%device
!---
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
dflux=0.d0
CALL gs_plasma_rule_setup(self,rule,ncut_max,clipped)
!$omp parallel private(m,pt,goptmp,v,psitmp,Btor,cut_pts,cut_wts,qpts,qwts,nq) reduction(+:dflux)
allocate(cut_pts(3,ncut_max),cut_wts(ncut_max)) ! Empty without cut cells
!$omp do
do i=1,device%fe_rep%mesh%nc
  IF(device%fe_rep%mesh%reg(i)/=1)CYCLE
  CALL gs_plasma_cell_quad(self,i,rule,psi_eval%vals,cut_pts,cut_wts,nq,qpts,qwts)
  do m=1,nq
    call device%fe_rep%mesh%jacobian(i,qpts(:,m),goptmp,v)
    call psi_eval%interp(i,qpts(:,m),goptmp,psitmp)
    ! IF(psitmp(1)<self%plasma_bounds(1).OR.psitmp(1)>self%plasma_bounds(2))CYCLE
    pt=device%fe_rep%mesh%log2phys(i,qpts(:,m))
    IF(clipped)psitmp(1)=MAX(psitmp(1),self%plasma_bounds(1))
    IF(clipped.OR.(gs_test_bounds(self,pt).AND.(psitmp(1)>self%plasma_bounds(1))))THEN
      pt(1)=MAX(pt(1),gs_epsilon)
      !---Compute differential toroidal Field
      IF(self%mode==0)THEN
        Btor = self%ffp_scale*(self%I%F(psitmp(1)))/pt(1)
      ELSE
        Btor = (SIGN(1.d0,self%I%f_offset)*SQRT(self%ffp_scale*self%I%F(psitmp(1)) + self%I%f_offset**2) &
        - self%I%f_offset)/pt(1)
      END IF
      !---Update integrand
      dflux = dflux + Btor*v*qwts(m)
    END IF
  end do
end do
deallocate(cut_pts,cut_wts)
!$omp end parallel
dflux=dflux*self%psiscale
CALL psi_eval%delete
end function gs_dflux
!------------------------------------------------------------------------------
!> Poloidal current function \f$ F = R B_\phi \f$ at (unnormalized) \f$ \psi \f$
!!
!! @warning Only valid inside the plasma; \f$ \psi \f$ is not checked against the plasma bounds
!------------------------------------------------------------------------------
FUNCTION gs_fpol(self,psi) RESULT(F)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
REAL(r8), INTENT(in) :: psi !< Poloidal flux
REAL(r8) :: F
IF(self%mode==0)THEN
  F=self%ffp_scale*self%I%f(psi)+self%I%f_offset
ELSE
  F=SIGN(1.d0,self%I%f_offset)*SQRT(MAX(self%ffp_scale*self%I%f(psi)+self%I%f_offset**2,0.d0))
END IF
END FUNCTION gs_fpol
!------------------------------------------------------------------------------
!> \f$ F\,dF/d\psi \f$ and \f$ dP/d\psi \f$ (P in Pa) at (unnormalized) \f$ \psi \f$
!!
!! @warning Only valid inside the plasma; \f$ \psi \f$ is not checked against the plasma bounds
!------------------------------------------------------------------------------
FUNCTION gs_ffprim_pprime(self,psi) RESULT(d)
CLASS(gs_equil), INTENT(inout) :: self !< G-S object
REAL(r8), INTENT(in) :: psi !< Poloidal flux
REAL(r8) :: d(2) !< [F*dF/dpsi, dP/dpsi]
IF(self%mode==0)THEN
  d(1)=gs_fpol(self,psi)*self%ffp_scale*self%I%fp(psi)
ELSE
  d(1)=0.5d0*self%ffp_scale*self%I%fp(psi)
END IF
d(2)=self%p_scale*self%P%fp(psi)/mu0
END FUNCTION gs_ffprim_pprime
!------------------------------------------------------------------------------
!> Compute the magnetic energy and helicity of a fixed boundary equilibrium
!!
!! @note Helicity computed by this subroutine is only valid for equilibria
!! with no normal field on the boundary
!------------------------------------------------------------------------------
subroutine gs_helicity(self,ener,helic)
class(gs_equil), intent(inout) :: self !< G-S object
real(8), intent(out) :: ener !< Total magnetic energy
real(8), intent(out) :: helic !< Total magnetic helicity
type(oft_lag_brinterp), target :: psi_eval
type(oft_lag_bginterp), target :: gpsi_eval,gchi_eval
real(8) :: goptmp(3,3),v,psitmp(1),gchitmp(3),gpsitmp(3),B(3),A(3),pt(3)
integer(4) :: i,m
logical :: pm_save
type(gs_factory), pointer :: device
device=>self%device
!---
pm_save=oft_env%pm; oft_env%pm=.FALSE.
CALL self%get_chi
oft_env%pm=pm_save
!---
psi_eval%u=>self%psi
CALL psi_eval%setup(device%fe_rep)
gpsi_eval%u=>self%psi
CALL gpsi_eval%setup(device%fe_rep)
gchi_eval%u=>self%chi
CALL gchi_eval%setup(device%fe_rep)
!---
ener=0.d0
helic=0.d0
!$omp parallel do private(m,goptmp,v,psitmp,gpsitmp,gchitmp,pt,A,B) reduction(+:ener) reduction(+:helic)
do i=1,device%fe_rep%mesh%nc
  do m=1,device%fe_rep%quad%np
    call device%fe_rep%mesh%jacobian(i,device%fe_rep%quad%pts(:,m),goptmp,v)
    call psi_eval%interp(i,device%fe_rep%quad%pts(:,m),goptmp,psitmp)
    call gpsi_eval%interp(i,device%fe_rep%quad%pts(:,m),goptmp,gpsitmp)
    call gchi_eval%interp(i,device%fe_rep%quad%pts(:,m),goptmp,gchitmp)
    pt=device%fe_rep%mesh%log2phys(i,device%fe_rep%quad%pts(:,m))
    !---Compute vector potential
    A(1) = -gchitmp(2)/(pt(1)+gs_epsilon)
    A(2) = gchitmp(1)/(pt(1)+gs_epsilon)
    A(3) = psitmp(1)/(pt(1)+gs_epsilon)
    !---Compute Magnetic Field
    B(1) = -gpsitmp(2)/(pt(1)+gs_epsilon)
    B(2) = gpsitmp(1)/(pt(1)+gs_epsilon)
    B(3) = self%ffp_scale*self%I%F(psitmp(1))/(pt(1)+gs_epsilon)
    !---Update integrand
    helic = helic + DOT_PRODUCT(A,B)*v*device%fe_rep%quad%wts(m)*pt(1)
    ener = ener + DOT_PRODUCT(B,B)*v*device%fe_rep%quad%wts(m)*pt(1)
  end do
end do
CALL psi_eval%delete
CALL gpsi_eval%delete
CALL gchi_eval%delete
end subroutine gs_helicity
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE psimax_error(m,n,cofs,err,iflag)
integer(4), intent(in) :: m,n
real(8), intent(in) :: cofs(n)
real(8), intent(out) :: err(m)
integer(4), intent(inout) :: iflag
real(8) :: f(3),goptmp(3,3),v,err_tmp(3)
!---
call bmesh_findcell(active_targets%psi_geval%mesh,active_targets%cell,cofs,f)
IF(active_targets%cell==0)THEN
  err(1:2)=0.d0
  RETURN
END IF
call active_targets%psi_geval%mesh%jacobian(active_targets%cell,f,goptmp,v)
call active_targets%psi_geval%interp(active_targets%cell,f,goptmp,err_tmp)
err(1:2)=err_tmp(1:2)
end subroutine psimax_error
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE psimax_error_grad(m,n,cofs,err,jac_mat,ldjac_mat,iflag)
integer(4), intent(in) :: m,n,ldjac_mat
real(8), intent(in) :: cofs(n)
real(8), intent(out) :: err(m),jac_mat(ldjac_mat,n)
integer(4), intent(in) :: iflag
real(8) :: f(3),goptmp(3,3),v,d2_tmp(6),err_tmp(3)
!---
IF(iflag==1)THEN
  call bmesh_findcell(active_targets%psi_geval%mesh,active_targets%cell,cofs,f)
  call active_targets%psi_geval%mesh%jacobian(active_targets%cell,f,goptmp,v)
  call active_targets%psi_geval%interp(active_targets%cell,f,goptmp,err_tmp)
  err(1:2)=err_tmp(1:2)
ELSE
  call active_targets%psi_g2eval%interp(active_targets%cell,f,goptmp,d2_tmp)
  jac_mat(1,1)=d2_tmp(1)
  jac_mat(2,1)=d2_tmp(2)
  jac_mat(1,2)=d2_tmp(2)
  jac_mat(2,2)=d2_tmp(4)
END IF
end subroutine psimax_error_grad
!------------------------------------------------------------------------------
!> Get q profile for equilibrium
!------------------------------------------------------------------------------
subroutine gs_get_qprof(gseq,nr,psi_q,prof,dl,rbounds,zbounds,ravgs,fsa_avgs,shape_geo,geom_only,trace_only)
class(gs_equil), intent(inout) :: gseq !< G-S object
integer(4), intent(in) :: nr !< Number of flux surfaces to sample
real(8), intent(in) :: psi_q(nr) !< Locations to sample in normalized flux
real(8), intent(out) :: prof(nr) !< q value at each sampling location (-1.d99 where the trace failed)
real(8), optional, intent(out) :: dl !< Arc length of surface `psi_q(1)` (should be LCFS)
real(8), optional, intent(out) :: rbounds(2,2) !< Radial bounds of surface `psi_q(1)` (should be LCFS)
real(8), optional, intent(out) :: zbounds(2,2) !< Vertical bounds of surface `psi_q(1)` (should be LCFS)
real(8), optional, intent(out) :: ravgs(nr,4) !< Flux surface averages <R>, <1/R>, <1/R^2>, and dV/dPsi
real(8), optional, intent(out) :: fsa_avgs(nr,4) !< Flux surface averages <|grad(psi)|>, <|grad(psi)|^2>, <B_p^2>, <1/B^2>
real(8), optional, intent(out) :: shape_geo(nr,6) !< Per-surface R_min, R_max, Z_min, Z_max, R(Z_min), R(Z_max)
logical, optional, intent(in) :: geom_only !< Return \f$ q/F \f$ (independent of F profile)
logical, optional, intent(in) :: trace_only !< Trace every surface (skip the contour pass, e.g. for surfaces it rejected)
real(8) :: psi_surf,rmax,x1,x2,raxis,zaxis,fpol,qpsi
real(8) :: pt(3),pt_last(3),pt_proj(3),f(3),psi_tmp(1),gop(3,3)
type(oft_lag_brinterp), target :: psi_int
real(8), pointer :: ptout(:,:)
real(8), parameter :: tol=1.d-10
integer(4) :: i,j,cell,imin_r,imax_r,imin_z,imax_z
integer(4), parameter :: nlcfs=1000
logical :: lcfs_all,lcfs_any,geo,trace,cc_done(nr)
type(gsinv_interp), pointer :: field
TYPE(spline_type) :: lcfs_rz
CHARACTER(LEN=OFT_ERROR_SLEN) :: error_str
geo=.FALSE.
IF(PRESENT(geom_only))geo=geom_only
trace=.FALSE.
IF(PRESENT(trace_only))trace=trace_only
lcfs_any = PRESENT(dl).OR.PRESENT(rbounds).OR.PRESENT(zbounds)
lcfs_all = PRESENT(dl).AND.PRESENT(rbounds).AND.PRESENT(zbounds)
IF(lcfs_any.AND.(.NOT.lcfs_all))CALL oft_abort('All LCFS arguments must be passed if any are','gs_get_qprof',__FILE__)
IF(lcfs_all.AND.(psi_q(1)>=0.05d0))CALL oft_warn('LCFS parameters requested but "psi_q(1)" far from LCFS, not projecting')
IF(PRESENT(shape_geo).AND.lcfs_any)CALL oft_abort('"shape_geo" cannot be combined with LCFS arguments', &
  'gs_get_qprof',__FILE__)
!---Contour quadrature (exact on the FE surface); the field-line tracer below is the deprecated
!---method (`qprof_backend=1`) and the fallback for the surfaces the contour path does not accept
cc_done=.FALSE.
IF((qprof_backend==0).AND.(.NOT.(geo.OR.trace)))THEN
  CALL gs_qprof_contour(gseq,nr,psi_q,prof,ravgs,fsa_avgs,shape_geo,cc_done,dl,rbounds,zbounds)
  IF(ALL(cc_done))RETURN
END IF
!---
raxis=gseq%o_point(1)
zaxis=gseq%o_point(2)
x1=0.d0; x2=1.d0
IF(gseq%plasma_bounds(1)>-1.d98)THEN
  x1=gseq%plasma_bounds(1); x2=gseq%plasma_bounds(2)
!   x1 = x1 + (x2-x1)*2.d-2
!   x2 = x2 + (x1-x2)*2.d-2
END IF
! IF(.NOT.gseq%free)x1 = x1 + (x2-x1)*2.d-2
psi_int%u=>gseq%psi
CALL psi_int%setup(gseq%device%fe_rep)
!---Find Rmax along Zaxis
rmax=raxis
cell=0
DO j=1,100
  IF(gseq%device%dipole_mode.OR.gseq%device%mirror_mode)THEN
    pt=[raxis*j/REAL(100,8),0.d0,0.d0]
  ELSE
    pt=[(gseq%device%rmax-raxis)*j/REAL(100,8)+raxis,zaxis,0.d0]
  END IF
  CALL bmesh_findcell(gseq%device%fe_rep%mesh,cell,pt,f)
  IF( (MAXVAL(f)>1.d0+tol) .OR. (MINVAL(f)<-tol) )EXIT
  CALL psi_int%interp(cell,f,gop,psi_tmp)
  IF(gseq%device%dipole_mode.OR.gseq%device%mirror_mode)THEN
    IF(psi_tmp(1)>x1)EXIT
  ELSE
    IF(psi_tmp(1)<x1)EXIT
  END IF
  rmax=pt(1)
END DO
pt_last=[(.1d0*rmax+.9d0*raxis),zaxis,0.d0]
!---
IF(oft_debug_print(1))THEN
  WRITE(*,'(2A)')oft_indent,'Axis Position:'
  CALL oft_increase_indent
  WRITE(*,'(2A,ES11.3)')oft_indent,'R    = ',raxis
  WRITE(*,'(2A,ES11.3)')oft_indent,'Z    = ',zaxis
  WRITE(*,'(2A,ES11.3)')oft_indent,'Rmax = ',rmax
  CALL oft_decrease_indent
END IF
!---Trace
call set_tracer(gseq%device%trace_type)
!$omp parallel private(psi_surf,pt,pt_proj,ptout,fpol,qpsi,field,i,imin_r,imax_r, &
!$omp                  imin_z,imax_z,error_str,lcfs_rz) firstprivate(pt_last)
NULLIFY(ptout)
ALLOCATE(field)
field%u=>gseq%psi
CALL field%setup(gseq%device%fe_rep)
IF(PRESENT(fsa_avgs))THEN
  field%compute_geom=.TRUE.
  field%compute_fsa=.TRUE.
  active_tracer%neq=10
ELSE IF(PRESENT(ravgs))THEN
  field%compute_geom=.TRUE.
  active_tracer%neq=6
ELSE
  field%compute_geom=.FALSE.
  active_tracer%neq=3
END IF
active_tracer%B=>field
active_tracer%maxsteps=8e4
IF(qprof_trace_tol>0.d0)active_tracer%maxsteps=2e6
active_tracer%raxis=raxis
active_tracer%zaxis=zaxis
active_tracer%inv=.TRUE.
IF(PRESENT(shape_geo))ALLOCATE(ptout(3,active_tracer%maxsteps+1))
!$omp do schedule(dynamic,1)
do j=1,nr
  IF(cc_done(j))CYCLE
  !------------------------------------------------------------------------------
  ! Trace contour
  !------------------------------------------------------------------------------
  ! psi_surf=(x2-x1)*((j-1)/REAL(nr,8))
  ! psi_surf=x2 - psi_surf
  psi_surf=psi_q(j)*(x2-x1) + x1
  IF(psi_q(j)<=0.02d0)THEN ! Use higher tracing tolerance near the LCFS
    active_tracer%tol=gs_trace_tol(gseq%device,1.d-8,1.d-10)
  ELSE
    active_tracer%tol=gs_trace_tol(gseq%device,1.d-6,1.d-8)
  END IF
  IF(qprof_trace_tol>0.d0)active_tracer%tol=qprof_trace_tol*MERGE(1.d-2,1.d0,psi_q(j)<=0.02d0)
  !
  pt=pt_last
  !!$omp critical
  CALL gs_psi2r(gseq,psi_surf,pt,psi_int)
  !!$omp end critical
  pt_last=pt
  !---Get flux variables. F is constant on the surface, so it must be known
  !---before tracing when <1/B^2> is accumulated in the tracing ODE.
  IF(geo)THEN
    fpol=1.d0
  ELSE IF(gseq%mode==0)THEN
    fpol=gseq%ffp_scale*gseq%I%f(psi_surf)+gseq%I%f_offset
  ELSE
    fpol=SIGN(1.d0,gseq%I%f_offset)*SQRT(gseq%ffp_scale*gseq%I%f(psi_surf) + gseq%I%f_offset**2)
  END IF
  field%f_surf=fpol
  !---Record the traced path only where it is consumed: every surface for `shape_geo`,
  !---but just the first for the LCFS parameters.
  IF(PRESENT(shape_geo).OR.(PRESENT(dl).AND.(j==1)))THEN
    IF(.NOT.PRESENT(shape_geo))ALLOCATE(ptout(3,active_tracer%maxsteps+1))
    CALL tracinginv_fs(gseq%device%fe_rep%mesh,pt(1:2),ptout)
  ELSE
    CALL tracinginv_fs(gseq%device%fe_rep%mesh,pt(1:2))
  END IF
  !---Skip point if trace fails
  if(active_tracer%status/=1)THEN
    WRITE(error_str,"(A,F10.4)")"gs_get_qprof: Trace did not complete at psi = ",1.d0-psi_q(j)
    CALL oft_warn(error_str)
    prof(j)=-1.d99
    IF(PRESENT(dl).AND.(j==1))dl=-1.d0 ! LCFS outputs failed
    CYCLE
  end if
  !------------------------------------------------------------------------------
  ! If shape information is requested, reinterpolate LCFS to get uniform spacing for geometric parameters.
  !------------------------------------------------------------------------------
  IF(PRESENT(shape_geo).OR.(PRESENT(dl).AND.(j==1)))THEN
    !---Allocate and fit spline
    CALL spline_alloc(lcfs_rz,active_tracer%nsteps,2)
    lcfs_rz%xs(0:active_tracer%nsteps) = ptout(1,1:active_tracer%nsteps+1)/ptout(1,active_tracer%nsteps+1)
    lcfs_rz%fs(0:active_tracer%nsteps,1) = ptout(2,1:active_tracer%nsteps+1)
    lcfs_rz%fs(0:active_tracer%nsteps,2) = ptout(3,1:active_tracer%nsteps+1)
    CALL spline_fit(lcfs_rz,"periodic")
    !---Resample trace
    DO i=0,nlcfs-1
      CALL spline_eval(lcfs_rz,i/REAL(nlcfs-1,8),0)
      ptout(1,i+1)=i*ptout(1,active_tracer%nsteps+1)/REAL(nlcfs-1,8)
      ptout(2,i+1)=lcfs_rz%f(1)
      ptout(3,i+1)=lcfs_rz%f(2)
    END DO
    !---Destroy Spline
    CALL spline_dealloc(lcfs_rz)
    active_tracer%nsteps=nlcfs
    !---Per-surface extrema, used for elongation and triangularity
    IF(PRESENT(shape_geo))THEN
      imin_r=1; imax_r=1; imin_z=1; imax_z=1
      DO i=2,active_tracer%nsteps
        IF(ptout(2,i)<ptout(2,imin_r))imin_r=i
        IF(ptout(2,i)>ptout(2,imax_r))imax_r=i
        IF(ptout(3,i)<ptout(3,imin_z))imin_z=i
        IF(ptout(3,i)>ptout(3,imax_z))imax_z=i
      END DO
      shape_geo(j,1)=ptout(2,imin_r); shape_geo(j,2)=ptout(2,imax_r)
      shape_geo(j,3)=ptout(3,imin_z); shape_geo(j,4)=ptout(3,imax_z)
      shape_geo(j,5)=ptout(2,imin_z); shape_geo(j,6)=ptout(2,imax_z)
    END IF
    !---LCFS length and spatial bounds
    IF(PRESENT(dl).AND.(j==1))THEN
      !---Extrapolate to real LCFS if traced inside it (diverted or fixed-boundary `lcfs_pad`)
      IF(gs_lcfs_proj(gseq,psi_q(1)))THEN
        DO i=1,active_tracer%nsteps
          pt(1:2)=ptout(2:3,i)
          pt_proj(1:2)=pt(1:2)-gseq%o_point
          pt_proj=pt_proj/SQRT(SUM(pt_proj(1:2)**2))
          CALL gs_psi2pt(gseq,x1,pt,gseq%o_point,pt_proj,psi_int)
          ptout(2:3,i)=pt(1:2)
        END DO
      END IF
      !---Compute geometric parameters
      dl = 0.d0
      rbounds(:,1)=ptout(2:3,1); rbounds(:,2)=ptout(2:3,1)
      zbounds(:,1)=ptout(2:3,1); zbounds(:,2)=ptout(2:3,1)
      DO i=2,active_tracer%nsteps
        dl = dl + SQRT(SUM((ptout(2:3,i)-ptout(2:3,i-1))**2))
        IF(ptout(2,i)<rbounds(1,1))THEN
          rbounds(:,1)=ptout(2:3,i)
        ELSE IF(ptout(2,i)>rbounds(1,2))THEN
          rbounds(:,2)=ptout(2:3,i)
        END IF
        IF(ptout(3,i)<zbounds(2,1))THEN
          zbounds(:,1)=ptout(2:3,i)
        ELSE IF(ptout(3,i)>zbounds(2,2))THEN
          zbounds(:,2)=ptout(2:3,i)
        END IF
      END DO
      IF(.NOT.PRESENT(shape_geo))DEALLOCATE(ptout)
    END IF
  END IF
  !---Safety Factor (q)
  qpsi=fpol*active_tracer%v(3)/(2*pi)
  prof(j)=qpsi
  IF(PRESENT(ravgs))THEN
    ravgs(j,1)=active_tracer%v(4)/active_tracer%v(2)     ! <R>
    ravgs(j,2)=active_tracer%v(5)/active_tracer%v(2)     ! <1/R>
    ravgs(j,3)=active_tracer%v(6)/active_tracer%v(2)     ! <1/R^2>
    ravgs(j,4)=-2.d0*pi*active_tracer%v(2)               ! First derivative of FS volume (V')
  END IF
  IF(PRESENT(fsa_avgs))THEN
    fsa_avgs(j,1)=active_tracer%v(7)/active_tracer%v(2)  ! <|grad(psi)|>
    fsa_avgs(j,2)=active_tracer%v(8)/active_tracer%v(2)  ! <|grad(psi)|^2>
    fsa_avgs(j,3)=active_tracer%v(9)/active_tracer%v(2)  ! <B_p^2>
    fsa_avgs(j,4)=active_tracer%v(10)/active_tracer%v(2) ! <1/B^2>
  END IF
end do
CALL active_tracer%delete
IF(ASSOCIATED(ptout))DEALLOCATE(ptout)
CALL field%delete()
DEALLOCATE(field)
!$omp end parallel
CALL psi_int%delete()
end subroutine gs_get_qprof
!------------------------------------------------------------------------------
!> Project the LCFS outputs of @ref gs_get_qprof (`dl`, `rbounds`, `zbounds`) from surface `psi_q(1)` onto the LCFS?
!!
!! Only when the surface was traced just inside the LCFS (\f$ 0 < \f$ `psi_q(1)` \f$ < 0.05 \f$) of a diverted plasma
!! or of a standard fixed-boundary plasma (eg. the `lcfs_pad` of `get_stats`), whose LCFS the projection along rays
!! from the O-point reaches. Limited free-boundary plasmas are traced at the requested surface, and full-domain,
!! mirror and dipole equilibria are never projected (their plasma bounds or O-point do not define these rays).
!------------------------------------------------------------------------------
PURE FUNCTION gs_lcfs_proj(gseq,psi_lcfs) RESULT(proj)
CLASS(gs_equil), INTENT(in) :: gseq !< G-S object
REAL(r8), INTENT(in) :: psi_lcfs !< Normalized flux of the traced surface, `psi_q(1)` (0 at the LCFS)
LOGICAL :: proj !< Project the traced points onto the LCFS?
LOGICAL :: fixed_std
fixed_std=.NOT.(gseq%device%free.OR.gseq%device%full_domain.OR.gseq%device%mirror_mode.OR.gseq%device%dipole_mode)
proj=(gseq%diverted.OR.fixed_std).AND.(psi_lcfs>0.d0).AND.(psi_lcfs<0.05d0)
END FUNCTION gs_lcfs_proj
!------------------------------------------------------------------------------
!> Get the tolerance for flux surface tracing with the selected field-line tracer
!!
!! The error of the Runge-Kutta tracer (`trace_type=3`) tracks the requested tolerance on
!! finite element fields, while the error of LSODE (`trace_type=1`) is typically 100-600
!! times larger, so each use of the tracer sets a tolerance for each type.
!------------------------------------------------------------------------------
PURE FUNCTION gs_trace_tol(device,tol_rk,tol_lsode) RESULT(tol)
CLASS(gs_factory), INTENT(in) :: device !< TokaMaker device (`trace_type`)
REAL(r8), INTENT(in) :: tol_rk !< Tolerance for the Runge-Kutta tracer
REAL(r8), INTENT(in) :: tol_lsode !< Tolerance for LSODE
REAL(r8) :: tol !< Tolerance for the selected tracer
IF(device%trace_type==1)THEN
  tol=tol_lsode
ELSE
  tol=tol_rk
END IF
END FUNCTION gs_trace_tol
!------------------------------------------------------------------------------
!> Points on one flux surface: 1000 contour points at uniform polar angle about the O-point
!! (field-line tracer if the contour backend is off or fails)
!------------------------------------------------------------------------------
subroutine gs_trace_surf(gseq,psi_in,points,npoints)
class(gs_equil), intent(inout) :: gseq !< G-S object
real(8), intent(in) :: psi_in !< Locations of surface to trace in normalized flux
real(8), pointer, dimension(:,:), intent(out) :: points !< Traced surface
integer(4), intent(out) :: npoints !< Number of points in traced surface
real(8) :: rmax,x1,x2,raxis,zaxis,fpol,qpsi,pmin,psi_surf
real(8) :: pt(3),pt_last(3),f(3),psi_tmp(1),gop(3,3)
type(oft_lag_brinterp) :: psi_int
real(8), pointer :: ptout(:,:)
real(8), parameter :: tol=1.d-10
integer(4) :: i,j,cell
type(gsinv_interp), target :: field
!---Points at uniform polar angle from the contour quadrature (exact on the FE surface);
!---the field-line tracer below is the deprecated method and the fallback
IF(qprof_backend==0)THEN
  CALL gs_trace_surf_contour(gseq,psi_in,points,npoints)
  IF(npoints>0)RETURN
END IF
!---
raxis=gseq%o_point(1)
zaxis=gseq%o_point(2)
x1=0.d0; x2=1.d0
IF(gseq%plasma_bounds(1)>-1.d98)THEN
  x1=gseq%plasma_bounds(1); x2=gseq%plasma_bounds(2)
END IF
psi_surf = x1 + (x2-x1)*psi_in
psi_int%u=>gseq%psi
CALL psi_int%setup(gseq%device%fe_rep)
!---Find Rmax along Zaxis
rmax=raxis
cell=0
pmin=1.d99
DO j=1,100
  IF(gseq%device%dipole_mode.OR.gseq%device%mirror_mode)THEN
    pt=[raxis*j/REAL(100,8),0.d0,0.d0]
  ELSE
    pt=[(gseq%device%rmax-raxis)*j/REAL(100,8)+raxis,zaxis,0.d0]
  END IF
  CALL bmesh_findcell(gseq%device%fe_rep%mesh,cell,pt,f)
  IF( (MAXVAL(f)>1.d0+tol) .OR. (MINVAL(f)<-tol) )EXIT
  CALL psi_int%interp(cell,f,gop,psi_tmp)
  IF(ABS(psi_tmp(1)-psi_surf)<pmin)THEN
    pmin = ABS(psi_tmp(1)-psi_surf)
    rmax = pt(1)
  END IF
END DO
pt_last=[rmax,zaxis,0.d0]
! !---
! IF(oft_debug_print(1))THEN
!   WRITE(*,'(2A)')oft_indent,'Axis Position:'
!   CALL oft_increase_indent
!   WRITE(*,'(2A,ES11.3)')oft_indent,'R    = ',raxis
!   WRITE(*,'(2A,ES11.3)')oft_indent,'Z    = ',zaxis
!   WRITE(*,'(2A,ES11.3)')oft_indent,'Rmax = ',rmax
!   CALL oft_decrease_indent
! END IF
!---Trace
call set_tracer(gseq%device%trace_type)
!!$omp parallel private(j,psi_surf,pt,ptout,fpol,qpsi,field) firstprivate(pt_last)
field%u=>gseq%psi
CALL field%setup(gseq%device%fe_rep)
active_tracer%neq=3
active_tracer%B=>field
active_tracer%maxsteps=8e4
IF(psi_in<=0.02d0)THEN ! Use higher tracing tolerance near the LCFS (as in @ref gs_get_qprof)
  active_tracer%tol=gs_trace_tol(gseq%device,1.d-8,1.d-10)
ELSE
  active_tracer%tol=gs_trace_tol(gseq%device,1.d-6,1.d-8)
END IF
active_tracer%raxis=raxis
active_tracer%zaxis=zaxis
active_tracer%inv=.TRUE.
ALLOCATE(ptout(3,active_tracer%maxsteps+1))
pt=pt_last
!!$omp critical
CALL gs_psi2r(gseq,psi_surf,pt)
!!$omp end critical
CALL tracinginv_fs(gseq%device%fe_rep%mesh,pt(1:2),ptout)
!---Skip point if trace fails
if(active_tracer%status/=1)THEN
  ! CALL oft_warn("gs_trace_surf: Trace did not complete")
  npoints=-1
else
  ALLOCATE(points(2,active_tracer%nsteps))
  points=ptout(2:3,1:active_tracer%nsteps)
  npoints=active_tracer%nsteps
end if
CALL active_tracer%delete
DEALLOCATE(ptout)
CALL field%delete()
!!$omp end parallel
CALL psi_int%delete
end subroutine gs_trace_surf
!------------------------------------------------------------------------------
!> Trace a field line in physical coordinates until it leaves the plasma region (region 1)
!!
!! The field line is traced in pseudo-time, with \f$ d\mathbf{x}/d\tau = \mathbf{B} \f$ (see
!! `trace_layout` in @ref gs_b_interp), along with the length along the field line
!! \f$ L = \int |B| d\tau \f$ (connection length), using the Runge-Kutta tracer (`trace_type=3`). It is
!! intended for open field lines outside the LCFS, which end on the boundary of the plasma region. If the
!! maximum number of steps is reached the trace up to that point is still returned. The trace starts from
!! `pt`, or, if `pt(1)<0`, from the first point on the outboard midplane (\f$ Z = Z_{axis} \f$, moving
!! outward from the O-point) where the normalized flux equals `psi_start`. On output `psi_start` and `pt`
!! both describe the starting point used.
!!
!! Status on exit:
!! - `1`: Trace left the plasma region (success)
!! - `-1`: Maximum number of steps reached
!! - `-2`: A step failed away from the boundary of the plasma region
!! - `-3`: Trace stalled away from the boundary of the plasma region
!! - `-4`: Solution is no longer finite
!! - `-5`: Starting point is not in the plasma region
!! - `-6`: Starting point is inside the LCFS
!! - `-7`: `psi_start` not found on the outboard midplane within the plasma region
!! - `-8`: Plasma bounds are not available, eg. no O-point (`psi_start` cannot be used)
!! - `-9`: Tracer type is not the Runge-Kutta tracer (`trace_type=3`)
!------------------------------------------------------------------------------
SUBROUTINE gs_trace_fl(gseq,psi_start,pt,direction,maxsteps,points,npoints,status)
CLASS(gs_equil), TARGET, INTENT(inout) :: gseq !< G-S object
REAL(r8), INTENT(inout) :: psi_start !< Normalized flux of the starting point (1 at the O-point, 0 at
!! the LCFS, <0 outside the LCFS; `1.E99` on output if the plasma bounds are not available)
REAL(r8), INTENT(inout) :: pt(2) !< Starting point (`pt(1)<0` to start from `psi_start`) [2]
INTEGER(i4), INTENT(in) :: direction !< Direction of tracing (`1`: along \f$ B \f$, `-1`: against \f$ B \f$)
INTEGER(i4), INTENT(in) :: maxsteps !< Maximum number of steps
REAL(r8), INTENT(inout) :: points(:,:) !< Pseudo-time, R, Z and length along the field line (negative
!! when `direction=-1`) at each point [4,maxsteps+2]
INTEGER(i4), INTENT(out) :: npoints !< Number of points in trace
INTEGER(i4), INTENT(out) :: status !< Status of trace (see above)
TYPE(gs_b_interp), TARGET :: field
TYPE(oft_lag_brinterp) :: psi_int
CLASS(oft_bmesh), POINTER :: smesh
INTEGER(i4) :: i,cell,nscan
REAL(r8) :: f(3),gop(3,3),psi_tmp(1),x1,x2,psi_surf,pt_tmp(2),pt_last(2),psi_last
REAL(r8), PARAMETER :: tol=1.d-8
LOGICAL :: at_bound,have_bounds
npoints=0
IF(gseq%device%trace_type/=3)THEN
  status=-9
  RETURN
END IF
gop=0.d0
smesh=>gseq%device%fe_rep%mesh
!---Bounds are equal (finite) if no O-point was found
have_bounds=ALL(ABS(gseq%plasma_bounds)<=1.d98).AND.(gseq%plasma_bounds(2)>gseq%plasma_bounds(1))
x1=gseq%plasma_bounds(1); x2=gseq%plasma_bounds(2)
psi_int%u=>gseq%psi
CALL psi_int%setup(gseq%device%fe_rep)
!---Map the starting flux to a point on the outboard midplane
IF(pt(1)<0.d0)THEN
  IF(.NOT.have_bounds)THEN
    status=-8
    CALL psi_int%delete
    RETURN
  END IF
  psi_surf=x1+(x2-x1)*psi_start
  !---Bracket the first crossing moving outward within the plasma region (sampling at most once
  !---per characteristic cell size in the plasma region, with the last sample on the region
  !---boundary), then refine
  nscan=MAX(1,FLOOR((gseq%device%rmax-gseq%o_point(1))/gseq%device%plasma_hrms))
  status=-7
  cell=0
  pt_last=gseq%o_point
  psi_last=x2
  DO i=1,nscan
    pt_tmp=[gseq%o_point(1)+(gseq%device%rmax-gseq%o_point(1))*i/REAL(nscan,8),gseq%o_point(2)]
    CALL bmesh_findcell(smesh,cell,pt_tmp,f)
    at_bound=(cell==0).OR.(MAXVAL(f)>1.d0+tol).OR.(MINVAL(f)<-tol)
    IF(.NOT.at_bound)at_bound=(smesh%reg(cell)/=1)
    IF(at_bound)THEN
      pt_tmp=pt_last+tracing_region_bisect(smesh,pt_last,pt_tmp,1)*(pt_tmp-pt_last)
      cell=0
      CALL bmesh_findcell(smesh,cell,pt_tmp,f)
      IF(cell==0)EXIT
    END IF
    CALL psi_int%interp(cell,f,gop,psi_tmp)
    IF((psi_tmp(1)-psi_surf)*(psi_last-psi_surf)<=0.d0)THEN
      pt=pt_last+(pt_tmp-pt_last)*(psi_last-psi_surf)/(psi_last-psi_tmp(1))
      CALL gs_psi2r(gseq,psi_surf,pt,psi_int)
      status=0
      EXIT
    END IF
    IF(at_bound)EXIT
    pt_last=pt_tmp
    psi_last=psi_tmp(1)
  END DO
  IF(status/=0)THEN
    CALL psi_int%delete
    RETURN
  END IF
END IF
!---Check the starting point
cell=0
CALL bmesh_findcell(smesh,cell,pt,f)
IF((cell==0).OR.(MAXVAL(f)>1.d0+tol).OR.(MINVAL(f)<-tol))THEN
  status=-5
  CALL psi_int%delete
  RETURN
END IF
CALL psi_int%interp(cell,f,gop,psi_tmp)
CALL psi_int%delete
IF(have_bounds)THEN
  psi_start=(psi_tmp(1)-x1)/(x2-x1)
ELSE
  psi_start=1.d99
END IF
IF(smesh%reg(cell)/=1)THEN
  status=-5
  RETURN
END IF
!---Field lines inside the LCFS are closed
IF(have_bounds.AND.gs_test_bounds(gseq,pt).AND.(psi_tmp(1)>x1))THEN
  status=-6
  RETURN
END IF
!---Trace
CALL set_tracer(gseq%device%trace_type)
field%trace_layout=.TRUE.
CALL field%setup(gseq)
active_tracer%neq=3
active_tracer%B=>field
active_tracer%maxsteps=maxsteps
active_tracer%tol=gs_trace_tol(gseq%device,1.d-8,1.d-10)
CALL tracing_fs(smesh,pt,1,direction,points,npoints)
status=active_tracer%status
CALL active_tracer%delete
CALL field%delete()
END SUBROUTINE gs_trace_fl
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_prof_interp_setup(self,gs)
class(gs_prof_interp), intent(inout) :: self
class(gs_equil), target, intent(inout) :: gs
self%equil=>gs
self%mesh=>gs%device%mesh
ALLOCATE(self%psi_eval,self%psi_geval)
self%psi_eval%u=>self%equil%psi
CALL self%psi_eval%setup(self%equil%device%fe_rep)
CALL self%psi_geval%shared_setup(self%psi_eval)
end subroutine gs_prof_interp_setup
!------------------------------------------------------------------------------
!> Destroy temporary internal storage and nullify references
!------------------------------------------------------------------------------
subroutine gs_prof_interp_delete(self)
class(gs_prof_interp), intent(inout) :: self
CALL self%psi_eval%delete()
CALL self%psi_geval%delete()
DEALLOCATE(self%psi_eval,self%psi_geval)
NULLIFY(self%equil,self%mesh)
end subroutine gs_prof_interp_delete
!------------------------------------------------------------------------------
!> Reconstruct a component of a Grad-Shafranov solution
!------------------------------------------------------------------------------
subroutine gs_prof_interp_apply(self,cell,f,gop,val)
class(gs_prof_interp), intent(inout) :: self !< Interpolation object
integer(4), intent(in) :: cell !< Cell for interpolation
real(8), intent(in) :: f(:) !< Position in cell in logical coord [3]
real(8), intent(in) :: gop(3,3) !< Logical gradient vectors at f [3,3]
real(8), intent(out) :: val(:) !< Reconstructed field at f [1]
real(8) :: psitmp(1),gpsitmp(3),pt(3),pani(2)
logical :: in_plasma
!---
pt=self%equil%device%fe_rep%mesh%log2phys(cell,f)
in_plasma=.TRUE.
IF(gs_test_bounds(self%equil,pt).AND.(self%equil%device%fe_rep%mesh%reg(cell)==1))THEN
  in_plasma=.TRUE.
ELSE
  in_plasma=.FALSE.
END IF
!---
SELECT CASE(self%mode)
  CASE(1)
    CALL self%psi_eval%interp(cell,f,gop,psitmp)
    val(1)=self%equil%psiscale*psitmp(1)
  CASE(2)
    ! pt=self%gs%fe_rep%mesh%log2phys(cell,f)
    CALL self%psi_eval%interp(cell,f,gop,psitmp)
    IF(in_plasma.AND.(psitmp(1)>self%equil%plasma_bounds(1)))THEN
      IF(self%equil%mode==0)THEN
        val(1)=self%equil%psiscale*(self%equil%ffp_scale*self%equil%I%f(psitmp(1))+self%equil%I%f_offset)
      ELSE
        val(1)=self%equil%psiscale*SIGN(1.d0,self%equil%I%f_offset)*SQRT(self%equil%ffp_scale*self%equil%I%f(psitmp(1)) + self%equil%I%f_offset**2)
      END IF
    ELSE
      val(1)=self%equil%psiscale*self%equil%I%f_offset
    END IF
  CASE(3) ! Isotropic pressure or perpendicular component for anisotropic pressure
    CALL self%psi_eval%interp(cell,f,gop,psitmp)
    IF(in_plasma.AND.(psitmp(1)>self%equil%plasma_bounds(1)))THEN
      ! Handle anisotropic pressure
      IF(ASSOCIATED(self%equil%P_ani))THEN
        CALL self%equil%P_ani%interp(cell,f,gop,pani)
        val(1) = (self%equil%psiscale**2)*self%equil%p_scale*self%equil%P%F(psitmp(1))*pani(2)/mu0
      ELSE
        val(1) = (self%equil%psiscale**2)*self%equil%p_scale*self%equil%P%F(psitmp(1))/mu0
      END IF
    ELSE
      val(1)=0.d0
    END IF
  CASE(4)
    ! pt=self%gs%fe_rep%mesh%log2phys(cell,f)
    CALL self%psi_eval%interp(cell,f,gop,psitmp)
    IF(in_plasma.AND.(psitmp(1)>self%equil%plasma_bounds(1)))THEN
      val(1)=(psitmp(1)-self%equil%plasma_bounds(1))/(self%equil%plasma_bounds(2)-self%equil%plasma_bounds(1))
    ELSE
      val(1)=0.d0
    END IF
  CASE(5) ! Isotropic pressure or parallel component for anisotropic pressure
    CALL self%psi_eval%interp(cell,f,gop,psitmp)
    IF(in_plasma.AND.(psitmp(1)>self%equil%plasma_bounds(1)))THEN
      ! Handle anisotropic pressure
      IF(ASSOCIATED(self%equil%P_ani))THEN
        CALL self%equil%P_ani%interp(cell,f,gop,pani)
        val(1) = (self%equil%psiscale**2)*self%equil%p_scale*self%equil%P%F(psitmp(1))*pani(1)/mu0
      ELSE
        val(1) = (self%equil%psiscale**2)*self%equil%p_scale*self%equil%P%F(psitmp(1))/mu0
      END IF
    ELSE
      val(1)=0.d0
    END IF
  CASE DEFAULT
    CALL oft_abort('Unknown field mode','gs_prof_interp_apply',__FILE__)
END SELECT
end subroutine gs_prof_interp_apply
!------------------------------------------------------------------------------
!> Reconstruct magnetic field from a Grad-Shafranov solution
!------------------------------------------------------------------------------
subroutine gs_b_interp_apply(self,cell,f,gop,val)
class(gs_b_interp), intent(inout) :: self !< Interpolation object
integer(4), intent(in) :: cell !< Cell for interpolation
real(8), intent(in) :: f(:) !< Position in cell in logical coord [3]
real(8), intent(in) :: gop(3,3) !< Logical gradient vectors at f [3,3]
real(8), intent(out) :: val(:) !< Reconstructed field at f [3]
REAL(r8) :: psitmp(1),gpsitmp(3),pt(3),btmp(3)
logical :: in_plasma
pt=self%equil%device%fe_rep%mesh%log2phys(cell,f)
in_plasma=.TRUE.
IF(gs_test_bounds(self%equil,pt).AND.(self%equil%device%fe_rep%mesh%reg(cell)==1))THEN
  in_plasma=.TRUE.
ELSE
  in_plasma=.FALSE.
END IF
! Sample fields
CALL self%psi_eval%interp(cell,f,gop,psitmp)
CALL self%psi_geval%interp(cell,f,gop,gpsitmp)
! Evaluate B-field
btmp(1)=-self%equil%psiscale*gpsitmp(2)/(pt(1)+gs_epsilon)
btmp(3)=self%equil%psiscale*gpsitmp(1)/(pt(1)+gs_epsilon)
IF(in_plasma.AND.(psitmp(1)>self%equil%plasma_bounds(1)))THEN
  IF(self%equil%mode==0)THEN
    btmp(2)=self%equil%psiscale*(self%equil%ffp_scale*self%equil%I%f(psitmp(1))+self%equil%I%f_offset)/(pt(1)+gs_epsilon)
  ELSE
    btmp(2)=self%equil%psiscale*SIGN(1.d0,self%equil%I%f_offset)*SQRT(self%equil%ffp_scale*self%equil%I%f(psitmp(1)) + self%equil%I%f_offset**2)/(pt(1)+gs_epsilon)
  END IF
ELSE
  btmp(2)=self%equil%psiscale*self%equil%I%f_offset/(pt(1)+gs_epsilon)
END IF
IF(self%normalized)btmp(1:3)=btmp(1:3)/(magnitude(btmp(1:3))+1.d-10)
IF(self%trace_layout)THEN
  val(1:3)=[btmp(1),btmp(3),magnitude(btmp)]
ELSE
  val(1:3)=btmp
END IF
end subroutine gs_b_interp_apply
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_j_interp_setup(self,gs)
class(gs_j_interp), intent(inout) :: self
class(gs_equil), target, intent(inout) :: gs
CALL gs_prof_interp_setup(self,gs)
IF(ASSOCIATED(self%equil%P_ani))THEN
  CALL self%equil%psi%new(self%bcross_kappa_fun%u)
  CALL gs_bcrosskappa(self%equil,self%bcross_kappa_fun%u)
  CALL self%bcross_kappa_fun%setup(self%equil%device%fe_rep)
END IF
end subroutine gs_j_interp_setup
!------------------------------------------------------------------------------
!> Destroy temporary internal storage and nullify references
!------------------------------------------------------------------------------
subroutine gs_j_interp_delete(self)
class(gs_j_interp), intent(inout) :: self
IF(ASSOCIATED(self%bcross_kappa_fun%u))THEN
  CALL self%bcross_kappa_fun%u%delete()
  DEALLOCATE(self%bcross_kappa_fun%u)
  CALL self%bcross_kappa_fun%delete
END IF
CALL gs_prof_interp_delete(self)
end subroutine gs_j_interp_delete
!------------------------------------------------------------------------------
!> Reconstruct magnetic field from a Grad-Shafranov solution
!------------------------------------------------------------------------------
subroutine gs_j_interp_apply(self,cell,f,gop,val)
class(gs_j_interp), intent(inout) :: self !< Interpolation object
integer(4), intent(in) :: cell !< Cell for interpolation
real(8), intent(in) :: f(:) !< Position in cell in logical coord [3]
real(8), intent(in) :: gop(3,3) !< Logical gradient vectors at f [3,3]
real(8), intent(out) :: val(:) !< Reconstructed field at f [3]
real(8) :: psitmp(1),gpsitmp(3),pt(3),pani(2),bcross_kappa(1)
logical :: in_plasma
pt=self%equil%device%fe_rep%mesh%log2phys(cell,f)
in_plasma=.TRUE.
IF(gs_test_bounds(self%equil,pt).AND.(self%equil%device%fe_rep%mesh%reg(cell)==1))THEN
  in_plasma=.TRUE.
ELSE
  in_plasma=.FALSE.
END IF
! Sample fields
CALL self%psi_eval%interp(cell,f,gop,psitmp)
CALL self%psi_geval%interp(cell,f,gop,gpsitmp)
! Evaluate J_tor
IF(in_plasma.AND.(psitmp(1)>self%equil%plasma_bounds(1)))THEN
  IF(self%equil%mode==0)THEN
    val(1)=self%equil%I%Fp(psitmp(1))*((self%equil%ffp_scale**2)*self%equil%I%f(psitmp(1))+self%equil%ffp_scale*self%equil%I%f_offset)/(pt(1)+gs_epsilon)
  ELSE
    val(1)=0.5d0*self%equil%ffp_scale*self%equil%I%Fp(psitmp(1))/(pt(1)+gs_epsilon)
  END IF
  ! Handle anisotropic pressure
  IF(ASSOCIATED(self%equil%P_ani))THEN
    CALL self%equil%P_ani%interp(cell,f,gop,pani)
    CALL self%bcross_kappa_fun%interp(cell,f,gop,bcross_kappa)
    val(1) = val(1) + self%equil%p_scale*pt(1)*(self%equil%P%fp(psitmp(1))*pani(2)+self%equil%P%f(psitmp(1))*(pani(1)-pani(2))*bcross_kappa(1))
  ELSE
    val(1) = val(1) + self%equil%p_scale*pt(1)*self%equil%P%Fp(psitmp(1))
  END IF
ELSE
  val(1)=0.d0
END IF
end subroutine gs_j_interp_apply
!------------------------------------------------------------------------------
!> Reconstruct magnetic field from a Grad-Shafranov solution
!------------------------------------------------------------------------------
subroutine gs_curvature_apply(self,cell,f,gop,val)
class(gs_curvature_interp), intent(inout) :: self !< Interpolation object
integer(4), intent(in) :: cell !< Cell for interpolation
real(8), intent(in) :: f(:) !< Position in cell in logical coord [3]
real(8), intent(in) :: gop(3,3) !< Logical gradient vectors at f [3,3]
real(8), intent(out) :: val(:) !< Reconstructed field at f [3]
real(r8) :: btmp(3),gtmp(3),pt(3)
pt=self%Br_eval%mesh%log2phys(cell,f)
CALL self%Br_eval%interp(cell,f,gop,btmp(1:1))
CALL self%Bt_eval%interp(cell,f,gop,btmp(2:2))
CALL self%Bz_eval%interp(cell,f,gop,btmp(3:3))
!
CALL self%Br_geval%interp(cell,f,gop,gtmp)
val(1)=(btmp(1)*gtmp(1)+btmp(3)*gtmp(2)-btmp(2)*btmp(2)/pt(1))
CALL self%Bt_geval%interp(cell,f,gop,gtmp)
val(2)=(btmp(1)*gtmp(1)+btmp(3)*gtmp(2)+btmp(2)*btmp(1)/pt(1))
CALL self%Bz_geval%interp(cell,f,gop,gtmp)
val(3)=(btmp(1)*gtmp(1)+btmp(3)*gtmp(2))
end subroutine gs_curvature_apply
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gsinv_setup(self,lag_rep)
class(gsinv_interp), intent(inout) :: self
class(oft_afem_type), target, intent(inout) :: lag_rep
SELECT TYPE(lag_rep)
CLASS IS(oft_scalar_bfem)
  self%lag_rep=>lag_rep
CLASS DEFAULT
  CALL oft_abort("Incorrect FE type","gsinv_setup",__FILE__)
END SELECT
self%mesh=>self%lag_rep%mesh
NULLIFY(self%uvals)
CALL self%u%get_local(self%uvals)
end subroutine gsinv_setup
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gsinv_destroy(self)
class(gsinv_interp), intent(inout) :: self
IF(ASSOCIATED(self%uvals))DEALLOCATE(self%uvals)
end subroutine gsinv_destroy
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gsinv_apply(self,cell,f,gop,val)
class(gsinv_interp), intent(inout) :: self
integer(4), intent(in) :: cell
real(8), intent(in) :: f(:)
real(8), intent(in) :: gop(3,3)
real(8), intent(out) :: val(:)
integer(4), allocatable :: j(:)
integer(4) :: jc
real(8) :: rop(3),d2op(6),pt(3),grad(3),tmp
real(8) :: s,c,grad_psi2,Bp2,Bt2
!---Get dofs
allocate(j(self%lag_rep%nce))
call self%lag_rep%ncdofs(cell,j)
!---Reconstruct gradient
grad=0.d0
do jc=1,self%lag_rep%nce
  call oft_blag_geval(self%lag_rep,cell,jc,f,rop,gop)
  grad=grad+self%uvals(j(jc))*rop
end do
!---Get radial position
pt=self%mesh%log2phys(cell,f)
!---
s=SIN(self%t)
c=COS(self%t)
!---Position
val(1)=(self%rho*(grad(1)*s-grad(2)*c))/(grad(1)*c+grad(2)*s)
val(2)=pt(1)*SQRT((self%rho**2+val(1)**2)/SUM(grad**2))
!---Safety Factor
val(3)=val(2)/pt(1)**2
IF(self%compute_geom)THEN
  val(4)=pt(1)*val(2)
  val(5)=val(2)/pt(1)
  val(6)=val(2)/(pt(1)**2)
END IF
IF(self%compute_fsa)THEN
  ! B_p = |grad(psi)|/R and B_t = F/R, with F constant on the surface. Note that
  ! <B^2> is not accumulated here as it follows exactly from <B_p^2> + F^2<1/R^2>.
  grad_psi2 = grad(1)**2 + grad(2)**2
  Bp2 = grad_psi2/pt(1)**2
  Bt2 = (self%f_surf/pt(1))**2
  val(7)=val(2)*SQRT(grad_psi2) ! <|grad(psi)|>
  val(8)=val(2)*grad_psi2       ! <|grad(psi)|^2>
  val(9)=val(2)*Bp2             ! <B_p^2>
  val(10)=val(2)/(Bp2+Bt2)      ! <1/B^2>
END IF
! val(3:8)=val(3:8)
deallocate(j)
end subroutine gsinv_apply
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_project_b(self,br,bt,bz,solver_in,normalized)
class(gs_equil), target, intent(inout) :: self
class(oft_vector), intent(inout) :: br,bt,bz
class(oft_solver), optional, target, intent(inout) :: solver_in
logical, optional, intent(in) :: normalized
class(oft_vector), pointer :: a
class(oft_solver), pointer :: solver,solver_axis
type(gs_b_interp) :: Bfield
integer(4) :: i,io_unit
real(8), pointer :: vals(:)
logical :: pm_save
logical, allocatable :: bc_flag(:),pflag(:),eflag(:)
!---
CALL self%psi%new(a)
IF(PRESENT(normalized))Bfield%normalized=normalized
CALL Bfield%setup(self)
!---Setup Solver
IF(PRESENT(solver_in))THEN
  solver=>solver_in
ELSE
  CALL create_cg_solver(solver)
  solver%A=>self%device%mop
  solver%its=-2
  CALL create_diag_pre(solver%pre)
END IF
!
NULLIFY(vals)
IF(.NOT.ASSOCIATED(self%device%mop_axis))CALL oft_blag_getmop(self%device%fe_rep,self%device%mop_axis,bc_flag=self%device%axis_flag)
CALL create_cg_solver(solver_axis)
solver_axis%A=>self%device%mop_axis
solver_axis%its=-2
CALL create_diag_pre(solver_axis%pre)
pm_save=oft_env%pm; oft_env%pm=.FALSE.
!---Project B-field
CALL oft_blag_vproject(self%device%fe_rep,Bfield,br,bt,bz)
CALL a%add(0.d0,1.d0,br)
CALL br%set(0.d0)
CALL a%get_local(vals)
DO i=1,self%device%fe_rep%ne
  IF(self%device%axis_flag(i))vals(i)=0.d0
END DO
CALL a%restore_local(vals)
DEALLOCATE(vals)
CALL solver_axis%apply(br,a)
!
CALL a%add(0.d0,1.d0,bt)
CALL bt%set(0.d0)
CALL solver%apply(bt,a)
!
CALL a%add(0.d0,1.d0,bz)
CALL bz%set(0.d0)
CALL solver%apply(bz,a)
!---Clean up
oft_env%pm=pm_save
CALL a%delete
DEALLOCATE(a)
CALL Bfield%delete()
IF(.NOT.PRESENT(solver_in))THEN
  CALL solver%pre%delete
  DEALLOCATE(solver%pre)
  CALL solver%delete
  DEALLOCATE(solver)
END IF
CALL solver_axis%pre%delete
DEALLOCATE(solver_axis%pre)
CALL solver_axis%delete
DEALLOCATE(solver_axis)
end subroutine gs_project_b
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE gs_curvature(self,br,bt,bz,solver_in)
class(gs_equil), target, intent(inout) :: self
class(oft_vector), target, intent(inout) :: br,bt,bz
class(oft_solver), optional, target, intent(inout) :: solver_in
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
CLASS(oft_vector), POINTER :: vr,vt,vz
class(oft_solver), pointer :: solver
TYPE(gs_curvature_interp) :: curve_interp
logical :: pm_save
!
CALL self%psi%new(vr)
CALL self%psi%new(vt)
CALL self%psi%new(vz)
!---Setup Solver
IF(PRESENT(solver_in))THEN
  solver=>solver_in
ELSE
  CALL create_cg_solver(solver)
  solver%A=>self%device%mop
  solver%its=-2
  CALL create_diag_pre(solver%pre)
END IF
CALL gs_project_b(self,br,bt,bz,solver_in=solver,normalized=.TRUE.)
!
curve_interp%mesh=>self%device%fe_rep%mesh
ALLOCATE(curve_interp%Br_eval,curve_interp%Br_geval)
curve_interp%Br_eval%u=>br
CALL curve_interp%Br_eval%setup(self%device%fe_rep)
CALL curve_interp%Br_geval%shared_setup(curve_interp%Br_eval)
ALLOCATE(curve_interp%Bt_eval,curve_interp%Bt_geval)
curve_interp%Bt_eval%u=>bt
CALL curve_interp%Bt_eval%setup(self%device%fe_rep)
CALL curve_interp%Bt_geval%shared_setup(curve_interp%Bt_eval)
ALLOCATE(curve_interp%Bz_eval,curve_interp%Bz_geval)
curve_interp%Bz_eval%u=>bz
CALL curve_interp%Bz_eval%setup(self%device%fe_rep)
CALL curve_interp%Bz_geval%shared_setup(curve_interp%Bz_eval)
!
CALL oft_blag_vproject(self%device%fe_rep,curve_interp,vr,vt,vz)
pm_save=oft_env%pm; oft_env%pm=.FALSE.
CALL br%set(0.d0)
CALL solver%apply(br,vr)
CALL bt%set(0.d0)
CALL solver%apply(bt,vt)
CALL bz%set(0.d0)
CALL solver%apply(bz,vz)
oft_env%pm=pm_save
!
CALL vr%delete()
CALL vt%delete()
CALL vz%delete()
DEALLOCATE(vr,vt,vz)
CALL curve_interp%Br_eval%delete()
CALL curve_interp%Bt_eval%delete()
CALL curve_interp%Bz_eval%delete()
DEALLOCATE(curve_interp%Br_eval,curve_interp%Br_geval)
DEALLOCATE(curve_interp%Bt_eval,curve_interp%Bt_geval)
DEALLOCATE(curve_interp%Bz_eval,curve_interp%Bz_geval)
IF(.NOT.PRESENT(solver_in))THEN
  CALL solver%pre%delete
  DEALLOCATE(solver%pre)
  CALL solver%delete
  DEALLOCATE(solver)
END IF
END SUBROUTINE gs_curvature
!---------------------------------------------------------------------------------
!> Needs docs
!---------------------------------------------------------------------------------
SUBROUTINE gs_bcrosskappa(self,bcross_kappa)
class(gs_equil), target, intent(inout) :: self
class(oft_vector), target, intent(inout) :: bcross_kappa
INTEGER(4) :: i
REAL(8), POINTER, DIMENSION(:) :: vals_tmp
REAL(8), POINTER, DIMENSION(:,:) :: kappa,Bfull
CLASS(oft_vector), POINTER :: vr,vt,vz,ur,ut,uz
!
CALL self%psi%new(vr)
CALL self%psi%new(vt)
CALL self%psi%new(vz)
CALL self%psi%new(ur)
CALL self%psi%new(ut)
CALL self%psi%new(uz)
CALL gs_curvature(self,vr,vt,vz)
CALL gs_project_b(self,ur,ut,uz)
ALLOCATE(kappa(vr%n,2),Bfull(vr%n,2))
vals_tmp=>kappa(:,1)
CALL vr%get_local(vals_tmp)
vals_tmp=>kappa(:,2)
CALL vz%get_local(vals_tmp)
vals_tmp=>Bfull(:,1)
CALL ur%get_local(vals_tmp)
vals_tmp=>Bfull(:,2)
CALL uz%get_local(vals_tmp)
NULLIFY(vals_tmp)
!
CALL bcross_kappa%set(0.d0)
CALL bcross_kappa%get_local(vals_tmp)
DO i=1,self%psi%n
  vals_tmp(i) = (Bfull(i,1)*kappa(i,2)-Bfull(i,2)*kappa(i,1))/(Bfull(i,1)**2+Bfull(i,2)**2)
END DO
CALL bcross_kappa%restore_local(vals_tmp)
CALL vr%delete()
CALL vt%delete()
CALL vz%delete()
CALL ur%delete()
CALL ut%delete()
CALL uz%delete()
DEALLOCATE(vr,vt,vz,ur,ut,uz,kappa,Bfull)
END SUBROUTINE gs_bcrosskappa
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_save_mug(self,filename,legacy)
class(gs_equil), target, intent(inout) :: self
character(LEN=*), optional, intent(in) :: filename
logical, optional, intent(in) :: legacy
class(oft_vector), pointer :: v,br,bt,bz,press
real(r8), pointer :: vals_tmp(:)
class(oft_solver), pointer :: solver
type(gs_prof_interp) :: field
integer(4) :: i,io_unit
real(8), allocatable :: Fout(:,:)
logical :: pm_save,write_legacy
TYPE(hdf5_file) :: fh
!---
NULLIFY(vals_tmp)
write_legacy=.FALSE.
IF(PRESENT(legacy).AND.PRESENT(filename))write_legacy=legacy
IF(write_legacy)ALLOCATE(Fout(5,self%device%fe_rep%ne))
CALL self%psi%new(v)
CALL self%psi%new(press)
CALL self%psi%new(br)
CALL self%psi%new(bt)
CALL self%psi%new(bz)
!---Setup Solver
CALL create_cg_solver(solver)
solver%A=>self%device%mop
solver%its=-2
CALL create_diag_pre(solver%pre)
pm_save=oft_env%pm; oft_env%pm=.FALSE.
!---Project B-field
CALL gs_project_b(self,br,bt,bz,solver)
!---Project pressure
CALL field%setup(self)
field%mode=3
CALL oft_blag_project(self%device%fe_rep,field,v)
CALL press%set(0.d0)
CALL solver%apply(press,v)
!---Output
IF(PRESENT(filename))THEN
  IF(write_legacy)THEN
    ALLOCATE(Fout(5,self%device%fe_rep%ne))
    CALL br%get_local(vals_tmp)
    Fout(1,:)=vals_tmp
    CALL bt%get_local(vals_tmp)
    Fout(2,:)=vals_tmp
    CALL bz%get_local(vals_tmp)
    Fout(3,:)=vals_tmp
    CALL press%get_local(vals_tmp)
    Fout(4,:)=vals_tmp
    CALL self%psi%get_local(vals_tmp)
    Fout(5,:)=vals_tmp
    OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
    WRITE(io_unit,*)self%device%fe_rep%order
    DO i=1,self%device%fe_rep%ne
      WRITE(io_unit,'(5E18.10)')Fout(:,i)
    END DO
    CLOSE(io_unit)
    DEALLOCATE(Fout)
  ELSE
    CALL hdf5_open_file(fh,filename,create=.TRUE.)
    CALL hdf5_create_group(filename,'mesh',handle=fh)
    CALL hdf5_write(self%device%fe_rep%mesh%r,filename,'mesh/R',handle=fh)
    CALL hdf5_write(self%device%fe_rep%mesh%lc,filename,'mesh/LC',handle=fh)
    CALL hdf5_create_group(filename,'tokamaker',handle=fh)
    CALL hdf5_write(self%device%fe_rep%order,filename,'tokamaker/FE_ORDER',handle=fh)
    CALL br%get_local(vals_tmp)
    CALL hdf5_write(vals_tmp,filename,'tokamaker/BR',handle=fh)
    CALL bt%get_local(vals_tmp)
    CALL hdf5_write(vals_tmp,filename,'tokamaker/BT',handle=fh)
    CALL bz%get_local(vals_tmp)
    CALL hdf5_write(vals_tmp,filename,'tokamaker/BZ',handle=fh)
    CALL press%get_local(vals_tmp)
    CALL hdf5_write(vals_tmp,filename,'tokamaker/P',handle=fh)
    CALL self%psi%get_local(vals_tmp)
    CALL hdf5_write(vals_tmp,filename,'tokamaker/PSI',handle=fh)
    CALL hdf5_close_file(fh)
  END IF
END IF
!---Clean up
oft_env%pm=pm_save
CALL v%delete
CALL press%delete
CALL br%delete
CALL bt%delete
CALL bz%delete
DEALLOCATE(v,press,br,bt,bz,vals_tmp)
CALL field%delete()
CALL solver%pre%delete
DEALLOCATE(solver%pre)
CALL solver%delete
DEALLOCATE(solver)
end subroutine gs_save_mug
!------------------------------------------------------------------------------
!> Needs Docs
!------------------------------------------------------------------------------
subroutine gs_save_prof(self,filename,mpsi_sample)
class(gs_equil), target, intent(inout) :: self
character(LEN=*), intent(in) :: filename
INTEGER(4), OPTIONAL, intent(in) :: mpsi_sample
integer(4) :: i,m,io_unit
real(8) :: x1,x2,outtmp(5),r
m=100
IF(PRESENT(mpsi_sample))m=mpsi_sample
!---
x1=0.d0; x2=1.d0
IF(self%plasma_bounds(1)>-1.d98)THEN
  x1=self%plasma_bounds(1); x2=self%plasma_bounds(2)
END IF
100 FORMAT (5E18.10)
OPEN(NEWUNIT=io_unit,FILE=TRIM(filename))
DO i=0,m
  r=i*(x2-x1)/m + x1
  IF(i==0)r = r + (x2-x1)*1.d-10
  outtmp(1)=self%psiscale*r
  IF(self%mode==0)THEN
    outtmp(2)=self%ffp_scale*self%I%fp(r)
    outtmp(3)=self%psiscale*self%ffp_scale*self%I%f(r) + self%I%f_offset
  ELSE
    outtmp(3)=SIGN(1.d0,self%I%f_offset)*SQRT(self%psiscale*self%ffp_scale*self%I%f(r) + self%I%f_offset**2)
    outtmp(2)=self%ffp_scale*self%I%fp(r)/(2.d0*outtmp(3))
  END IF
  outtmp(4)=self%psiscale*self%p_scale*self%P%fp(r)
  outtmp(5)=self%psiscale*self%psiscale*self%p_scale*self%P%f(r)
  WRITE(io_unit,100)outtmp
END DO
CLOSE(io_unit)
end subroutine gs_save_prof
!------------------------------------------------------------------------------
!> Construct mass matrix for a boundary Lagrange scalar representation
!!
!! Supported boundary conditions
!! - `'none'` Full matrix
!! - `'zerob'` Dirichlet for all boundary DOF
!------------------------------------------------------------------------------
subroutine build_mrop(fe_rep,mat,bc)
type(oft_scalar_bfem), intent(inout) :: fe_rep !< 2D Lagrange FE representation
class(oft_matrix), pointer, intent(inout) :: mat !< Matrix object
character(LEN=*), intent(in) :: bc !< Boundary condition
integer(i4) :: i,m,jr,jc
integer(i4), allocatable :: j(:)
real(r8) :: vol,det,goptmp(3,4),elapsed_time,pt(3)
real(r8), allocatable :: rop(:),mop(:,:)
logical :: curved
CLASS(oft_vector), POINTER :: oft_lag_vec
type(oft_timer) :: mytimer
DEBUG_STACK_PUSH
IF(oft_debug_print(1))THEN
  WRITE(*,'(2X,A)')'Constructing Boundary LAG::MOP'
  CALL mytimer%tick()
END IF
!------------------------------------------------------------------------------
! Allocate matrix
!------------------------------------------------------------------------------
IF(.NOT.ASSOCIATED(mat))THEN
  CALL fe_rep%mat_create(mat)
ELSE
  CALL mat%zero
END IF
!------------------------------------------------------------------------------
!
!------------------------------------------------------------------------------
!---Operator integration loop
!$omp parallel private(j,rop,det,mop,curved,goptmp,m,vol,jc,jr,pt)
allocate(j(fe_rep%nce)) ! Local DOF and matrix indices
allocate(rop(fe_rep%nce)) ! Reconstructed gradient operator
allocate(mop(fe_rep%nce,fe_rep%nce)) ! Local laplacian matrix
!$omp do
! schedule(dynamic,1) ordered
do i=1,fe_rep%mesh%nc
  !---Get local reconstructed operators
  mop=0.d0
  do m=1,fe_rep%quad%np ! Loop over quadrature points
    call fe_rep%mesh%jacobian(i,fe_rep%quad%pts(:,m),goptmp,vol)
    det=vol*fe_rep%quad%wts(m)
    pt=fe_rep%mesh%log2phys(i,fe_rep%quad%pts(:,m))
    do jc=1,fe_rep%nce ! Loop over degrees of freedom
      call oft_blag_eval(fe_rep,i,jc,fe_rep%quad%pts(:,m),rop(jc))
    end do
    !---Compute local matrix contributions
    do jr=1,fe_rep%nce
      do jc=1,fe_rep%nce
        mop(jr,jc) = mop(jr,jc) + rop(jr)*rop(jc)*det/(pt(1)+gs_epsilon)
      end do
    end do
  end do
  !---Get local to global DOF mapping
  call fe_rep%ncdofs(i,j)
  !---Add local values to global matrix
  !!$omp ordered
  call mat%atomic_add_values(j,j,mop,fe_rep%nce,fe_rep%nce)
  !!$omp end ordered
end do
deallocate(j,rop,mop)
!$omp end parallel
CALL fe_rep%vec_create(oft_lag_vec)
CALL mat%assemble(oft_lag_vec)
CALL oft_lag_vec%delete
DEALLOCATE(oft_lag_vec)
IF(oft_debug_print(1))THEN
  elapsed_time=mytimer%tock()
  WRITE(*,'(4X,A,ES11.4)')'Assembly time = ',elapsed_time
END IF
DEBUG_STACK_POP
end subroutine build_mrop
!------------------------------------------------------------------------------
!> Construct \f$ \frac{1}{R} \Delta^* \f$ operator, with or without time-dependence
!!
!! Supported boundary conditions
!! - `'none'` Full matrix
!! - `'zerob'` Dirichlet for all boundary DOF
!! - `'grnd'`  Dirichlet for only groundin point
!------------------------------------------------------------------------------
subroutine build_dels(mat,self,bc,dt,scale)
class(oft_matrix), pointer, intent(inout) :: mat !< Matrix object
class(gs_factory), intent(inout) :: self !< G-S object
character(LEN=*), intent(in) :: bc !< Boundary condition
real(8), optional, intent(in) :: dt !< Timestep size for time-dependent version
real(8), optional, intent(in) :: scale !< Global scale factor
integer(i4) :: i,m,jr,jc,bc_flag
integer(i4), allocatable :: j(:),j2(:)
real(r8) :: vol,det,goptmp(3,4),elapsed_time,pt(3),dt_in,main_scale
real(r8), allocatable :: rop(:),gop(:,:),lop(:,:),eta_reg(:)
logical :: curved
integer(i4) :: nnonaxi
integer(i4), allocatable :: dense_flag(:)
real(r8), pointer, dimension(:) :: nonaxi_tmp
real(r8), pointer, dimension(:,:) :: nonaxi_vals
type(oft_1d_int), pointer, dimension(:) :: bc_nodes
CLASS(oft_vector), POINTER :: oft_lag_vec
TYPE(oft_graph_ptr), pointer, dimension(:,:) :: graphs
TYPE(oft_graph), TARGET :: graph1,graph2
type(oft_timer) :: mytimer
CLASS(oft_bmesh), POINTER :: smesh
DEBUG_STACK_PUSH
IF(oft_debug_print(1))THEN
  WRITE(*,'(2X,A)')'Constructing Boundary LAG::LOP'
  CALL mytimer%tick()
END IF
dt_in=-1.d0
IF(PRESENT(dt))dt_in=dt
main_scale=1.d0
IF(PRESENT(scale))main_scale=scale
smesh=>self%fe_rep%mesh
!
nnonaxi=0
IF(dt_in>0.d0)nnonaxi=self%region_info%nnonaxi
!------------------------------------------------------------------------------
! Allocate matrix
!------------------------------------------------------------------------------
bc_flag=0
SELECT CASE(TRIM(bc))
  CASE("zerob")
    bc_flag=1
  CASE("free")
    bc_flag=2
END SELECT
IF(.NOT.ASSOCIATED(mat))THEN
  !---
  CALL self%fe_rep%vec_create(oft_lag_vec)
  graph1%nr=self%fe_rep%ne
  graph1%nrg=self%fe_rep%global%ne
  graph1%nc=self%fe_rep%ne
  graph1%ncg=self%fe_rep%global%ne
  graph1%nnz=self%fe_rep%nee
  graph1%kr=>self%fe_rep%kee
  graph1%lc=>self%fe_rep%lee
  !---Add dense blocks for non-continuous regions
  IF(nnonaxi>0)THEN
    !---Add dense blocks
    ALLOCATE(dense_flag(self%fe_rep%ne))
    dense_flag=0
    DO m=1,self%region_info%nnonaxi
      dense_flag(self%region_info%noaxi_nodes(m)%v)=m
    END DO
    CALL graph_add_dense_blocks(graph1,graph2,dense_flag,self%region_info%noaxi_nodes)
    NULLIFY(graph1%kr,graph1%lc)
    graph1%nnz=graph2%nnz
    graph1%kr=>graph2%kr
    graph1%lc=>graph2%lc
    DEALLOCATE(dense_flag)
  END IF
  !---Add dense block for boundary
  IF(bc_flag==2)THEN
    ! CALL gs_mat_create(mat)
    ALLOCATE(bc_nodes(1))
    bc_nodes(1)%n=self%fe_rep%nbe
    bc_nodes(1)%v=>self%fe_rep%lbe
    ALLOCATE(dense_flag(self%fe_rep%ne))
    dense_flag=0
    dense_flag(bc_nodes(1)%v)=1
    !---Add dense blocks
    CALL graph_add_dense_blocks(graph1,graph2,dense_flag,bc_nodes)
    IF(nnonaxi>0)DEALLOCATE(graph1%kr,graph1%lc) ! Graph with non-continuous regions only (replaced in `graph2`)
    NULLIFY(graph1%kr,graph1%lc)
    graph1%nnz=graph2%nnz
    graph1%kr=>graph2%kr
    graph1%lc=>graph2%lc
    DEALLOCATE(dense_flag,bc_nodes)
  END IF
  !---Add coil blocks
  IF((dt_in>0.d0).AND.(self%ncoils>0))THEN
    ALLOCATE(graphs(2,2))
    ALLOCATE(graphs(2,1)%g,graphs(1,2)%g,graphs(2,2)%g)
    CALL create_dense_graph(graphs(2,1)%g,self%coil_vec,oft_lag_vec)
    CALL create_dense_graph(graphs(1,2)%g,oft_lag_vec,self%coil_vec)
    CALL create_dense_graph(graphs(2,2)%g,self%coil_vec,self%coil_vec)
  ELSE
    ALLOCATE(graphs(1,1))
  END IF
  graphs(1,1)%g=>graph1
  !---Create matrix
  IF((dt_in>0.d0).AND.(self%ncoils>0))THEN
    CALL create_matrix(mat,graphs,self%aug_vec,self%aug_vec)
  ELSE
    CALL create_matrix(mat,graphs,oft_lag_vec,oft_lag_vec)
  END IF
  CALL oft_lag_vec%delete
  DEALLOCATE(oft_lag_vec)
  NULLIFY(graphs(1,1)%g)
  !---Free graph with dense blocks, if used (otherwise `graph1` points to the graph of the FE representation)
  NULLIFY(graph1%kr,graph1%lc)
  IF(ASSOCIATED(graph2%kr))DEALLOCATE(graph2%kr,graph2%lc)
  IF((dt_in>0.d0).AND.(self%ncoils>0))THEN
    DEALLOCATE(graphs(2,1)%g%kr,graphs(2,1)%g%lc)
    DEALLOCATE(graphs(1,2)%g%kr,graphs(1,2)%g%lc)
    DEALLOCATE(graphs(2,2)%g%kr,graphs(2,2)%g%lc)
    DEALLOCATE(graphs(2,1)%g,graphs(1,2)%g,graphs(2,2)%g)
  END IF
  DEALLOCATE(graphs)
ELSE
  CALL mat%zero
END IF
ALLOCATE(eta_reg(smesh%nreg))
eta_reg=-1.d0
IF(dt_in>0.d0)THEN
  DO i=1,self%ncond_regs
    jr=self%cond_regions(i)%id
    eta_reg(jr)=self%cond_regions(i)%eta
  END DO
END IF
!------------------------------------------------------------------------------
! Operator integration
!------------------------------------------------------------------------------
IF(nnonaxi>0)THEN
  ALLOCATE(nonaxi_vals(self%region_info%block_max+1,self%region_info%nnonaxi))
  nonaxi_vals=0.d0
END IF
!$omp parallel private(j,rop,gop,det,lop,curved,goptmp,m,vol,jc,jr,pt,nonaxi_tmp)
allocate(j(self%fe_rep%nce)) ! Local DOF and matrix indices
allocate(rop(self%fe_rep%nce),gop(3,self%fe_rep%nce)) ! Reconstructed gradient operator
allocate(lop(self%fe_rep%nce,self%fe_rep%nce)) ! Local laplacian matrix
IF(nnonaxi>0)allocate(nonaxi_tmp(self%fe_rep%nce))
!$omp do schedule(dynamic,1) ordered
do i=1,self%fe_rep%mesh%nc
  !---Skip cell if in 'ignore' region
  IF(self%ignore_rmask(self%fe_rep%mesh%reg(i)))THEN
    ! NVHPC workaround: empty region, as nvfortran (26.5 and 26.9) hangs if an iteration skips `ordered`
    !$omp ordered
    !$omp end ordered
    CYCLE
  END IF
  !---Get local reconstructed operators
  lop=0.d0
  IF(nnonaxi>0)nonaxi_tmp=0.d0
  do m=1,self%fe_rep%quad%np ! Loop over quadrature points
    call self%fe_rep%mesh%jacobian(i,self%fe_rep%quad%pts(:,m),goptmp,vol)
    det=vol*self%fe_rep%quad%wts(m)
    pt=smesh%log2phys(i,self%fe_rep%quad%pts(:,m))
    do jc=1,self%fe_rep%nce ! Loop over degrees of freedom
      call oft_blag_eval(self%fe_rep,i,jc,self%fe_rep%quad%pts(:,m),rop(jc))
      call oft_blag_geval(self%fe_rep,i,jc,self%fe_rep%quad%pts(:,m),gop(:,jc),goptmp)
    end do
    !---Compute local matrix contributions
    do jr=1,self%fe_rep%nce
      do jc=1,self%fe_rep%nce
        lop(jr,jc) = lop(jr,jc) + DOT_PRODUCT(gop(1:2,jr),gop(1:2,jc))*det/(pt(1)+gs_epsilon)
      end do
    end do
    IF(dt_in>0.d0.AND.eta_reg(smesh%reg(i))>0.d0)THEN
      do jr=1,self%fe_rep%nce
        do jc=1,self%fe_rep%nce
          lop(jr,jc) = lop(jr,jc) + rop(jr)*rop(jc)*det/(pt(1)+gs_epsilon)/(dt_in*eta_reg(smesh%reg(i)))
        end do
        IF(nnonaxi>0.AND.self%region_info%reg_map(smesh%reg(i))>0)THEN
          nonaxi_tmp(jr)=nonaxi_tmp(jr) + rop(jr)*det/(pt(1)+gs_epsilon)/(dt_in*eta_reg(smesh%reg(i)))
        END IF
      end do
    END IF
    IF(nnonaxi>0.AND.self%region_info%reg_map(smesh%reg(i))>0)THEN
      !$omp atomic
      nonaxi_vals(self%region_info%block_max+1,self%region_info%reg_map(smesh%reg(i))) = &
        nonaxi_vals(self%region_info%block_max+1,self%region_info%reg_map(smesh%reg(i))) + det
    END IF
  end do
  !---Get local to global DOF mapping
  call self%fe_rep%ncdofs(i,j)
  !---Apply bc to local matrix
  SELECT CASE(bc_flag)
    CASE(1)
      DO jr=1,self%fe_rep%nce
        IF(self%fe_rep%be(j(jr)))lop(jr,:)=0.d0
      END DO
    CASE(2)
      DO jr=1,self%fe_rep%nce
        IF(self%fe_rep%be(j(jr)))lop(jr,:)=0.d0
      END DO
  END SELECT
  !---Add local values to global matrix
  lop=lop*main_scale
  !$omp ordered
  call mat%atomic_add_values(j,j,lop,self%fe_rep%nce,self%fe_rep%nce)
  IF(nnonaxi>0.AND.self%region_info%reg_map(smesh%reg(i))>0)THEN
    DO jr=1,self%fe_rep%nce
      !$omp atomic
      nonaxi_vals(self%region_info%node_mark(smesh%reg(i),j(jr)),self%region_info%reg_map(smesh%reg(i))) = &
        nonaxi_vals(self%region_info%node_mark(smesh%reg(i),j(jr)),self%region_info%reg_map(smesh%reg(i))) &
        + nonaxi_tmp(jr)
    END DO
  END IF
  !$omp end ordered
end do
IF(nnonaxi>0)THEN
  !$omp do schedule(dynamic,1) ordered
  do i=1,self%fe_rep%mesh%nc
    IF(self%region_info%reg_map(smesh%reg(i))==0)THEN
      ! NVHPC workaround: empty region (see above)
      !$omp ordered
      !$omp end ordered
      CYCLE
    END IF
    !---Get local to global DOF mapping
    call self%fe_rep%ncdofs(i,j)
    !---Get local reconstructed operators
    lop(:,1)=0.d0
    do m=1,self%fe_rep%quad%np ! Loop over quadrature points
      call self%fe_rep%mesh%jacobian(i,self%fe_rep%quad%pts(:,m),goptmp,vol)
      det=vol*self%fe_rep%quad%wts(m)
      do jc=1,self%fe_rep%nce ! Loop over degrees of freedom
        call oft_blag_eval(self%fe_rep,i,jc,self%fe_rep%quad%pts(:,m),rop(jc))
        lop(jc,1) = lop(jc,1) + rop(jc)*det
      end do
    end do
    !---Add local values to global matrix
    m=self%region_info%reg_map(smesh%reg(i))
    lop(:,1)=-lop(:,1)/nonaxi_vals(self%region_info%block_max+1,m)
    lop(:,1)=lop(:,1)*main_scale
    !$omp ordered
    do jc=1,self%fe_rep%nce
      call mat%atomic_add_values(j(jc:jc),self%region_info%noaxi_nodes(m)%v, &
        lop(jc,1)*nonaxi_vals(:,m),1,self%region_info%noaxi_nodes(m)%n)
    end do
    !$omp end ordered
  end do
END IF
deallocate(j,rop,gop,lop)
IF(nnonaxi>0)deallocate(nonaxi_tmp)
!$omp end parallel
ALLOCATE(lop(1,1),j(1))
IF(nnonaxi>0)THEN
  IF(.NOT.ASSOCIATED(self%region_info%nonaxi_vals))ALLOCATE(self%region_info%nonaxi_vals(self%fe_rep%ne,smesh%nreg))
  self%region_info%nonaxi_vals=0.d0
  DO i=1,smesh%nreg
    IF(self%region_info%reg_map(i)==0)CYCLE
    DO jc=1,self%region_info%noaxi_nodes(self%region_info%reg_map(i))%n
      self%region_info%nonaxi_vals(self%region_info%noaxi_nodes(self%region_info%reg_map(i))%v(jc),i) = &
        -nonaxi_vals(jc,self%region_info%reg_map(i))*dt_in/nonaxi_vals(self%region_info%block_max+1,self%region_info%reg_map(i))
    END DO
  END DO
END IF
!---Add inductance and resistance terms for Vcoils
IF((dt_in>0.d0).AND.(self%ncoils>0))THEN
#if !defined(__INTEL_COMPILER)
  !$omp parallel do
#endif
  DO i=1,self%ncoils
    IF(nnonaxi>0)THEN
      CALL dels_coil_part(self,mat,i,dt_in,bc,main_scale,nonaxi_vals)
    ELSE
      CALL dels_coil_part(self,mat,i,dt_in,bc,main_scale)
    END IF
  END DO
  !
  ALLOCATE(j2(1))
  DO i=1,self%ncoils+1
    j=self%fe_rep%ne+i
    IF(self%Rcoils(i)<=0.d0)THEN
      CALL mat%zero_rows(1,j)
      lop(1,1)=1.d0
      CALL mat%add_values(j,j,lop,1,1)
    ELSE
      DO jc=1,self%ncoils
        lop(1,1)=main_scale*self%Lcoils(i,jc)/dt_in
        j2=self%fe_rep%ne+self%ncoils+1
        CALL mat%add_values(j,j2,self%coil_vcont(jc)*lop,1,1) ! VSC contribution
        IF(i==jc)lop(1,1)=lop(1,1)+main_scale*self%Rcoils(i)
        j2=self%fe_rep%ne+jc
        CALL mat%add_values(j,j2,lop,1,1)
      END DO
    END IF
  END DO
  DEALLOCATE(j2)
END IF
IF(nnonaxi>0)DEALLOCATE(nonaxi_vals)
!---Set diagonal entries for dirichlet rows
SELECT CASE(bc_flag)
CASE(1)
  lop(1,1)=1.d0
  DO i=1,self%fe_rep%nbe
    IF(.NOT.self%fe_rep%linkage%leo(i))CYCLE
    j=self%fe_rep%lbe(i)
    call mat%add_values(j,j,lop,1,1)
  END DO
CASE(2)
  CALL set_bcmat(self,mat)
END SELECT
DEALLOCATE(j,lop)
!---Assemble final matrix
IF((dt_in>0.d0).AND.(self%ncoils>0))THEN
  CALL self%aug_vec%new(oft_lag_vec)
ELSE
  CALL self%fe_rep%vec_create(oft_lag_vec)
END IF
CALL mat%assemble(oft_lag_vec)
CALL oft_lag_vec%delete
DEALLOCATE(oft_lag_vec,eta_reg)
IF(oft_debug_print(1))THEN
  elapsed_time=mytimer%tock()
  WRITE(*,'(4X,A,ES11.4)')'Assembly time = ',elapsed_time
END IF
DEBUG_STACK_POP
end subroutine build_dels
!---------------------------------------------------------------------------
!> Compute inductance between coil and given poloidal flux
!---------------------------------------------------------------------------
subroutine dels_coil_part(self,mat,iCoil,dt_in,bc,main_scale,nonaxi_vals)
class(gs_factory), intent(inout) :: self !< G-S object
class(oft_matrix), pointer, intent(inout) :: mat
integer(4), intent(in) :: iCoil !< Coil index for mutual calculation
real(8), intent(in) :: dt_in
character(LEN=*), intent(in) :: bc
real(8), intent(in) :: main_scale
real(r8), optional, intent(in) :: nonaxi_vals(:,:)
real(r8), pointer, dimension(:) :: btmp
real(8) :: psitmp,goptmp(3,3),det,v,t1,psi_tmp,nturns,eta_wt,pt(3),coil_dist,vcont_val
real(8), allocatable :: rhs_loc(:),cond_fac(:),rop(:),row_tmp(:,:),col_tmp(:,:),eta_reg(:)
integer(4) :: i,j,m,l,k,j2(1),jvsc(1),bc_flag
integer(4), allocatable :: j_lag(:)
logical :: curved
CLASS(oft_bmesh), POINTER :: smesh
! t1=omp_get_wtime()
!---
smesh=>self%fe_rep%mesh
NULLIFY(btmp)
CALL self%psi_coil(iCoil)%f%get_local(btmp)
j2=self%fe_rep%ne+iCoil
jvsc=self%fe_rep%ne+self%ncoils+1
vcont_val=self%coil_vcont(iCoil)
!
ALLOCATE(eta_reg(smesh%nreg))
eta_reg=-1.d0
IF(dt_in>0.d0)THEN
  DO l=1,self%ncond_regs
    j=self%cond_regions(l)%id
    eta_reg(j)=self%cond_regions(l)%eta
  END DO
END IF
!---
bc_flag=0
SELECT CASE(TRIM(bc))
  CASE("zerob")
    bc_flag=1
  CASE("free")
    bc_flag=2
END SELECT
!---
!!$omp parallel private(j,j_lag,curved,goptmp,v,m,det,psitmp,l,rop,nturns) reduction(+:mutual)
allocate(rop(self%fe_rep%nce),row_tmp(self%fe_rep%nce,1))
allocate(j_lag(self%fe_rep%nce),col_tmp(1,self%fe_rep%nce))
!!$omp do schedule(static)
DO j=1,smesh%nc
  !---Skip cell if in 'ignore' region
  IF(self%ignore_rmask(self%fe_rep%mesh%reg(j))) CYCLE
  nturns=self%coil_nturns(smesh%reg(j),iCoil)
  eta_wt=0.d0
  IF(eta_reg(smesh%reg(j))>0.d0)eta_wt=1.d0/(dt_in*eta_reg(smesh%reg(j)))
  IF(ABS(nturns)<1.d-10.AND.(eta_reg(smesh%reg(j))<=0.d0))CYCLE
  call self%fe_rep%ncdofs(j,j_lag)
  curved=cell_is_curved(smesh,j)
  row_tmp=0.d0
  col_tmp=0.d0
  do m=1,self%fe_rep%quad%np
    if(curved.OR.(m==1))call smesh%jacobian(j,self%fe_rep%quad%pts(:,m),goptmp,v)
    det=v*self%fe_rep%quad%wts(m)
    pt=smesh%log2phys(j,self%fe_rep%quad%pts(:,m))
    psi_tmp=0.d0
    DO l=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,j,l,self%fe_rep%quad%pts(:,m),rop(l))
      psi_tmp=psi_tmp+btmp(j_lag(l))*rop(l)
    END DO
    IF(ASSOCIATED(self%dist_coil(iCoil)%v))THEN
      coil_dist=0.d0
      DO l=1,self%fe_rep%nce
        coil_dist=coil_dist+self%dist_coil(iCoil)%v(j_lag(l))*rop(l)
      END DO
    ELSE
      coil_dist=1.d0
    END IF
    !
    DO l=1,self%fe_rep%nce
      col_tmp(1,l)=col_tmp(1,l)+mu0*2.d0*pi*rop(l)*nturns*coil_dist*det
      row_tmp(l,1)=row_tmp(l,1)+eta_wt*rop(l)*psi_tmp*det/(pt(1)+gs_epsilon)
    END DO
  end do
  !---Apply bc to local matrix
  SELECT CASE(bc_flag)
  CASE(1)
    DO l=1,self%fe_rep%nce
      IF(self%fe_rep%be(j_lag(l)))row_tmp(l,1)=0.d0
    END DO
  CASE(2)
    DO l=1,self%fe_rep%nce
      IF(self%fe_rep%be(j_lag(l)))row_tmp(l,1)=0.d0
    END DO
  END SELECT
  col_tmp=col_tmp*main_scale/dt_in
  row_tmp=row_tmp*main_scale
  !!$omp critical
  call mat%add_values(j2,j_lag,col_tmp,1,self%fe_rep%nce)
  call mat%add_values(j_lag,j2,row_tmp,self%fe_rep%nce,1)
  !---VSC contributions
  IF(ABS(vcont_val)>1.d-10)THEN
    call mat%atomic_add_values(jvsc,j_lag,vcont_val*col_tmp,1,self%fe_rep%nce)
    call mat%atomic_add_values(j_lag,jvsc,vcont_val*row_tmp,self%fe_rep%nce,1)
  END IF
  !!$omp end critical
end do
IF(PRESENT(nonaxi_vals))THEN
  do i=1,self%fe_rep%mesh%nc
    IF(self%region_info%reg_map(smesh%reg(i))==0)CYCLE
    !---Get local to global DOF mapping
    call self%fe_rep%ncdofs(i,j_lag)
    !---Get local reconstructed operators
    row_tmp(:,1)=0.d0
    do m=1,self%fe_rep%quad%np ! Loop over quadrature points
      call self%fe_rep%mesh%jacobian(i,self%fe_rep%quad%pts(:,m),goptmp,v)
      det=v*self%fe_rep%quad%wts(m)
      do l=1,self%fe_rep%nce ! Loop over degrees of freedom
        call oft_blag_eval(self%fe_rep,i,l,self%fe_rep%quad%pts(:,m),rop(l))
        row_tmp(l,1)=row_tmp(l,1)+rop(l)*det
      end do
    end do
    !---Add local values to global matrix
    m=self%region_info%reg_map(smesh%reg(i))
    row_tmp(:,1)=-row_tmp(:,1)/nonaxi_vals(self%region_info%block_max+1,m)
    row_tmp(:,1)=row_tmp(:,1)*main_scale
    col_tmp(1,1)=0.d0
    do l=1,self%region_info%noaxi_nodes(m)%n
      col_tmp(1,1)=col_tmp(1,1)+nonaxi_vals(l,m)*btmp(self%region_info%noaxi_nodes(m)%v(l))
    end do
    row_tmp(:,1)=row_tmp(:,1)*col_tmp(1,1)
    call mat%add_values(j_lag,j2,row_tmp(:,1),self%fe_rep%nce,1)
  end do
END IF
deallocate(j_lag,rop,row_tmp,col_tmp)
!!$omp end parallel
DEALLOCATE(btmp,eta_reg)
end subroutine dels_coil_part
!------------------------------------------------------------------------------
!> Destroy internal storage and nullify references for Grad-Shafranov object
!------------------------------------------------------------------------------
subroutine factory_destroy(self)
class(gs_factory), intent(inout) :: self !< G-S object
integer(i4) :: i,j
IF(oft_debug_print(2))WRITE(*,*)"Destroying Grad-Shafranov factory object"
!---Equilibria are not owned by the factory and may no longer exist, so they are not passed
IF(ASSOCIATED(self%gs_solvers))THEN
  DO i=1,SIZE(self%gs_solvers)
    CALL self%gs_solvers(i)%delete()
  END DO
  DEALLOCATE(self%gs_solvers)
END IF
IF(ASSOCIATED(self%gs_zerob_bc))THEN
  CALL self%gs_zerob_bc%delete()
  DEALLOCATE(self%gs_zerob_bc)
END IF
IF(ASSOCIATED(self%axis_flag))DEALLOCATE(self%axis_flag)
!
IF(ASSOCIATED(self%lim_con))DEALLOCATE(self%lim_con)
IF(ASSOCIATED(self%lim_ptr))DEALLOCATE(self%lim_ptr)
IF(ASSOCIATED(self%limiter_nds))DEALLOCATE(self%limiter_nds)
IF(ASSOCIATED(self%bc_rhs_list))DEALLOCATE(self%bc_rhs_list)
IF(ASSOCIATED(self%olbp))DEALLOCATE(self%olbp)
!
IF(ASSOCIATED(self%rlimiter_nds))DEALLOCATE(self%rlimiter_nds)
IF(ASSOCIATED(self%limiter_pts))DEALLOCATE(self%limiter_pts)
IF(ASSOCIATED(self%cond_weights))DEALLOCATE(self%cond_weights)
IF(ASSOCIATED(self%coil_bounds))DEALLOCATE(self%coil_bounds)
IF(ASSOCIATED(self%saddle_cmask))DEALLOCATE(self%saddle_cmask)
IF(ASSOCIATED(self%saddle_pmask))DEALLOCATE(self%saddle_pmask)
IF(ASSOCIATED(self%Lcoils))DEALLOCATE(self%Lcoils)
IF(ASSOCIATED(self%Lcoils_asym))DEALLOCATE(self%Lcoils_asym)
!
IF(ASSOCIATED(self%Rcoils))DEALLOCATE(self%Rcoils)
IF(ASSOCIATED(self%coils_dt))DEALLOCATE(self%coils_dt)
IF(ASSOCIATED(self%coils_volt))DEALLOCATE(self%coils_volt)
IF(ASSOCIATED(self%dist_coil))THEN
  DO i=1,self%ncoils
    IF(ASSOCIATED(self%dist_coil(i)%v))DEALLOCATE(self%dist_coil(i)%v)
  END DO
  DEALLOCATE(self%dist_coil)
END IF
!---
IF(ASSOCIATED(self%lu_solver%A))CALL self%lu_solver%delete()
IF(ASSOCIATED(self%lu_solver_dt%A))CALL self%lu_solver_dt%delete()
!---
IF(self%ncoils_ext>0)THEN
  DO i=1,self%ncoils_ext
    IF(ASSOCIATED(self%coils_ext(i)%scale))DEALLOCATE(self%coils_ext(i)%scale)
    IF(ASSOCIATED(self%coils_ext(i)%pt))DEALLOCATE(self%coils_ext(i)%pt)
  END DO
  DEALLOCATE(self%coils_ext)
  self%ncoils_ext=0
END IF
!---
IF(self%ncoil_regs>0)THEN
  DO i=1,self%ncoil_regs
    IF(ASSOCIATED(self%coil_regions(i)%lc))DEALLOCATE(self%coil_regions(i)%lc)
  END DO
  DEALLOCATE(self%coil_regions)
  self%ncoil_regs=0
END IF
!---
IF(self%ncoils>0)THEN
  IF(ASSOCIATED(self%psi_coil))THEN
    DO i=1,self%ncoils
      IF(ASSOCIATED(self%psi_coil(i)%f))CALL self%psi_coil(i)%f%delete()
    END DO
    DEALLOCATE(self%psi_coil)
  END IF
  IF(ASSOCIATED(self%coil_vcont))DEALLOCATE(self%coil_vcont)
  IF(ASSOCIATED(self%coil_nturns))DEALLOCATE(self%coil_nturns)
  self%ncoils=0
END IF
!---
IF(self%ncond_regs>0)THEN
  DO i=1,self%ncond_regs
    IF(self%cond_regions(i)%neigs>0)THEN
      DO j=1,self%cond_regions(i)%neigs
        IF(ASSOCIATED(self%cond_regions(i)%psi_eig(j)%f))CALL self%cond_regions(i)%psi_eig(j)%f%delete()
      END DO
      DEALLOCATE(self%cond_regions(i)%psi_eig)
      self%cond_regions(i)%neigs=0
    END IF
  END DO
  DEALLOCATE(self%cond_regions)
  self%ncond_regs=0
END IF
!---
IF(ASSOCIATED(self%coil_vec))THEN
  CALL self%coil_vec%delete()
  DEALLOCATE(self%coil_vec)
END IF
IF(ASSOCIATED(self%aug_vec))THEN
  CALL self%aug_vec%delete()
  DEALLOCATE(self%aug_vec)
END IF
IF(ASSOCIATED(self%coil_stitch))THEN
  CALL destory_seam(self%coil_stitch)
  DEALLOCATE(self%coil_stitch)
END IF
IF(ASSOCIATED(self%coil_map))DEALLOCATE(self%coil_map)
!---
IF(ASSOCIATED(self%dels))THEN
  CALL self%dels%delete()
  DEALLOCATE(self%dels)
END IF
IF(ASSOCIATED(self%mrop))THEN
  CALL self%mrop%delete()
  DEALLOCATE(self%mrop)
END IF
IF(ASSOCIATED(self%mop))THEN
  CALL self%mop%delete()
  DEALLOCATE(self%mop)
END IF
IF(ASSOCIATED(self%bc_rhs_list))DEALLOCATE(self%bc_rhs_list)
IF(ASSOCIATED(self%bc_lmat))DEALLOCATE(self%bc_lmat)
IF(ASSOCIATED(self%bc_bmat))DEALLOCATE(self%bc_bmat)
IF(ASSOCIATED(self%dels_dt))THEN
  CALL self%dels_dt%delete()
  DEALLOCATE(self%dels_dt)
END IF
IF(ASSOCIATED(self%mop_axis))THEN
  CALL self%mop_axis%delete()
  DEALLOCATE(self%mop_axis)
END IF
end subroutine factory_destroy
!------------------------------------------------------------------------------
!> Destroy internal storage and nullify references for Grad-Shafranov object
!------------------------------------------------------------------------------
subroutine equil_destroy(self)
class(gs_equil), intent(inout) :: self !< G-S object
IF(oft_debug_print(2))WRITE(*,*)"Destroying Grad-Shafranov equilibrium object"
! IF(ASSOCIATED(self%cond_weights))DEALLOCATE(self%cond_weights)
IF(ASSOCIATED(self%isoflux_targets))DEALLOCATE(self%isoflux_targets)
IF(ASSOCIATED(self%saddle_targets))DEALLOCATE(self%saddle_targets)
IF(ASSOCIATED(self%flux_targets))DEALLOCATE(self%flux_targets)
IF(ASSOCIATED(self%mirnov_targets))DEALLOCATE(self%mirnov_targets)
IF(ASSOCIATED(self%coil_reg_mat))DEALLOCATE(self%coil_reg_mat)
IF(ASSOCIATED(self%coil_reg_targets))DEALLOCATE(self%coil_reg_targets)
IF(ASSOCIATED(self%coil_currs))DEALLOCATE(self%coil_currs)
!---Destroy solution fields
IF(ASSOCIATED(self%psi))THEN
  CALL self%psi%delete()
  DEALLOCATE(self%psi)
END IF
IF(ASSOCIATED(self%chi))THEN
  CALL self%chi%delete()
  DEALLOCATE(self%chi)
END IF
!---Destroy flux functions
IF(ASSOCIATED(self%I))THEN
  CALL self%I%delete()
  DEALLOCATE(self%I)
END IF
IF(ASSOCIATED(self%P))THEN
  CALL self%P%delete()
  DEALLOCATE(self%P)
END IF
IF(ASSOCIATED(self%I_NI))THEN
  CALL self%I_NI%delete()
  DEALLOCATE(self%I_NI)
END IF
IF(ASSOCIATED(self%eta))THEN
  CALL self%eta%delete()
  DEALLOCATE(self%eta)
END IF
IF(ASSOCIATED(self%Te))THEN
  CALL self%Te%delete()
  DEALLOCATE(self%Te)
END IF
IF(ASSOCIATED(self%Ti))THEN
  CALL self%Ti%delete()
  DEALLOCATE(self%Ti)
END IF
IF(ASSOCIATED(self%ne))THEN
  CALL self%ne%delete()
  DEALLOCATE(self%ne)
END IF
IF(ASSOCIATED(self%ni))THEN
  CALL self%ni%delete()
  DEALLOCATE(self%ni)
END IF
IF(ASSOCIATED(self%Zeff))THEN
  CALL self%Zeff%delete()
  DEALLOCATE(self%Zeff)
END IF
IF(ASSOCIATED(self%jphi_fixed))THEN
  CALL self%jphi_fixed%delete()
  DEALLOCATE(self%jphi_fixed)
END IF
IF(ASSOCIATED(self%jphi_saw))THEN
  CALL self%jphi_saw%delete()
  DEALLOCATE(self%jphi_saw)
END IF
IF(ASSOCIATED(self%P_ani))THEN
  CALL self%P_ani%delete()
  DEALLOCATE(self%P_ani)
END IF
IF(ASSOCIATED(self%torflux))THEN
  CALL self%torflux%delete()
  DEALLOCATE(self%torflux)
END IF
end subroutine equil_destroy
!------------------------------------------------------------------------------
!> Compute boundary condition matrix for free-boundary case
!------------------------------------------------------------------------------
subroutine compute_bcmat(self)
class(gs_factory), target, intent(inout) :: self
!---
integer(4) :: i,j,m,l,jr,jc,k,io_unit,nrhs,ierr,i_inds(1),j_inds(1),cell2,jc_int,ed2
integer(4), allocatable :: elist(:,:),marker(:),bemap(:),el1(:),el2(:),eflag(:)
integer(4), allocatable :: loc_map1(:),loc_map2(:)
real(8) :: f(3),pt(3),goptmp(3,3),gop(3),v,dl(2),dn(2),pt_int(3),pt2(3)
real(8), allocatable :: ltmp(:),vflux_mat(:,:)
real(8), allocatable :: rop1(:),rop2(:),gop1(:,:),gop2(:,:), massmat(:,:)
logical :: file_exists
integer(4) :: cell1,ed1,kk
real(8) :: pts1(2,2),pts2(2,2),dl1(2),dl2(2),dl1_mag,dl2_mag,val,f1(3),f2(3),pt1(3)
real(8) :: goptmp1(3,3),goptmp2(3,3),one_val(1,1),dn1(2),dn2(2),offset,grad_tmp(2)
logical, allocatable, dimension(:) :: vert_flag,edge_flag
type(oft_quad_type) :: quad,quad_hp,sing_quad
CLASS(oft_bmesh), POINTER :: smesh
!
integer(4), parameter :: qp_div_lim = 15
integer(4) :: neval,last,iwork(qp_div_lim),nfail
real(8) :: abserr,work(5*qp_div_lim)
character(len=6) :: nfail_str
IF(ASSOCIATED(self%bc_lmat))RETURN
WRITE(*,*)'Computing flux BC matrix '
CALL set_quad_1d(quad,self%fe_rep%order+2)
CALL set_quad_1d(quad_hp,4*self%fe_rep%order+2)
smesh=>self%fe_rep%mesh
!
sing_quad%dim=1
sing_quad%np=7
sing_quad%order=6
allocate(sing_quad%pts(1,sing_quad%np),sing_quad%wts(sing_quad%np))
sing_quad%pts(1,:)=[0.175965211846577428056264284949d-2,0.244696507125133674276453373497d-1, &
  0.106748056858788954180259781083d0,0.275807641295917383077859512057d0, &
  0.517855142151833716158668961982d0,0.771815485362384900274646869494d0, &
  0.952841340581090558994306588503d0]
sing_quad%wts=[0.663266631902570511783904989051d-2,0.457997079784753341255767348120d-1, &
  0.123840208071318194550489564922d0,0.212101926023811930107914875456d0, &
  0.261390645672007725646580606859d0,0.231636180290909384318815526104d0, &
  0.118598665644451726132783641957d0]
!
allocate(self%olbp(smesh%nbp+1))
CALL get_olbp(self%mesh,self%olbp)
!---Compute oriented edge list
ALLOCATE(elist(2,smesh%nbe))
DO i=1,smesh%nbe
  j=ABS(mesh_local_findedge(smesh,[self%olbp(i),self%olbp(i+1)]))
  elist(2,i)=smesh%lec(smesh%kec(j))
  DO m=1,3
    IF(j==ABS(smesh%lce(m,elist(2,i))))THEN
      elist(1,i)=m
      EXIT
    END IF
  END DO
  IF(m>3)CALL oft_abort("bad","",__FILE__)
END DO
!---Count rhs elements
allocate(marker(self%fe_rep%ne))
marker=0
ALLOCATE(el1(self%fe_rep%nce))
self%bc_nrhs=0
DO i=1,smesh%nbc
  j=smesh%lbc(i)
  call self%fe_rep%ncdofs(j,el1)
  DO m=1,self%fe_rep%nce
    IF(marker(el1(m))==0)THEN
      self%bc_nrhs=self%bc_nrhs+1
      marker(el1(m))=self%bc_nrhs
    END IF
  END DO
END DO
DEALLOCATE(el1)
!---
allocate(self%bc_rhs_list(self%bc_nrhs))
allocate(self%bc_lmat(self%fe_rep%nbe,self%fe_rep%nbe))
allocate(self%bc_bmat(self%fe_rep%nbe,self%bc_nrhs))
allocate(vflux_mat(self%bc_nrhs,self%fe_rep%nbe))
allocate(massmat(self%fe_rep%nbe,self%fe_rep%nbe))
self%bc_lmat=0.d0
self%bc_bmat=0.d0
vflux_mat=0.d0
massmat=0.d0
!
DO i=1,self%fe_rep%ne
  IF(marker(i)/=0)self%bc_rhs_list(marker(i))=i
END DO
allocate(bemap(self%fe_rep%ne))
bemap=0
DO i=1,self%fe_rep%nbe
  bemap(self%fe_rep%lbe(i))=i
END DO
!---Compute boundary current to volume flux projection matrix
nfail=0
!$omp parallel private(j,jr,jc,k,kk,rop1,gop1,loc_map1,cell1,el1,f1,ed1,dl1,dn1,dl1_mag,pts1,val, &
!$omp rop2,gop2,loc_map2,el2,f2,dl2,dn2,dl2_mag,pt2,pts2,work,neval,ierr,iwork,last,ltmp,goptmp1, &
!$omp pt1,cell2,jc_int,ed2) &
!$omp reduction(+:nfail) if(.FALSE.)
ALLOCATE(el1(self%fe_rep%nce),loc_map1(self%fe_rep%nce))
ALLOCATE(rop1(self%fe_rep%nce),gop1(3,self%fe_rep%nce))
ALLOCATE(el2(self%fe_rep%nce),loc_map2(self%fe_rep%nce))
ALLOCATE(rop2(self%fe_rep%nce),gop2(3,self%fe_rep%nce))
active_targets%device=>self
!$omp do schedule(static)
DO i=1,self%bc_nrhs
  IF(self%fe_rep%be(self%bc_rhs_list(i)))CYCLE
  cell1 = self%fe_rep%lec(self%fe_rep%kec(self%bc_rhs_list(i)))
  CALL self%fe_rep%ncdofs(cell1,el1)
  DO k=1,self%fe_rep%nce
    IF(el1(k)==self%bc_rhs_list(i))EXIT
  END DO
  CALL oft_blag_npos(self%fe_rep,cell1,k,f1)
  CALL oft_blag_eval(self%fe_rep,cell1,k,f1,rop1(1))
  pt1=smesh%log2phys(cell1,f1)
  DO j=1,smesh%nbe
    cell2=elist(2,j)
    ed2=elist(1,j)
    pts2(:,1)=smesh%r(1:2,smesh%lc(smesh%cell_ed(1,ed2),cell2))
    pts2(:,2)=smesh%r(1:2,smesh%lc(smesh%cell_ed(2,ed2),cell2))
    IF((pts2(1,1)<1.d-8).AND.(pts2(1,2)<1.d-8))CYCLE
    CALL self%fe_rep%ncdofs(cell2,el2)
    loc_map2=bemap(el2)
    !
    dl2=pts2(:,1)-pts2(:,2)
    dl2_mag=SQRT(SUM(dl2**2))
    DO jc=1,self%fe_rep%nce
      IF(loc_map2(jc)==0)CYCLE
      jc_int=jc
      active_targets%ind=jc
      active_targets%cell=cell2
      active_targets%pt=pt1(1:2)
      active_targets%ed=ed2
      CALL dqagse(bcmat_integrand1,0.d0,1.d0,qp_int_tol,1.d2*qp_int_tol,qp_div_lim,val,abserr,neval,ierr, &
        work(1),work(qp_div_lim+1),work(2*qp_div_lim+1),work(3*qp_div_lim+1),iwork,last)
      !ierr=-1
      IF(ierr/=0)THEN
        nfail=nfail+1
        val = 0.d0
        DO kk=1,quad_hp%np
          val=val + bcmat_integrand1(quad_hp%pts(1,kk))*quad_hp%wts(kk)
        END DO
      END IF
      vflux_mat(i,loc_map2(jc))=vflux_mat(i,loc_map2(jc)) &
        + val*dl2_mag
    END DO
  END DO
END DO
!$omp end do nowait
!---Compute inductance and mass matrices for boundary
ALLOCATE(ltmp(self%fe_rep%nbe))
!$omp do schedule(static)
DO i=1,smesh%nbe
  cell1=elist(2,i)
  ed1=elist(1,i)
  pts1(:,1)=smesh%r(1:2,smesh%lc(smesh%cell_ed(1,ed1),cell1))
  pts1(:,2)=smesh%r(1:2,smesh%lc(smesh%cell_ed(2,ed1),cell1))
  IF((pts1(1,1)<1.d-8).AND.(pts1(1,2)<1.d-8))CYCLE
  dl1=pts1(:,1)-pts1(:,2)
  IF(self%olbp(i)==smesh%lc(smesh%cell_ed(2,ed1),cell1))dl1=-dl1
  dl1_mag=SQRT(SUM(dl1**2))
  dn1=[-dl1(2),dl1(1)]
  CALL self%fe_rep%ncdofs(cell1,el1)
  loc_map1=bemap(el1)
  DO k=1,quad%np
    f1 = 0.d0
    f1(smesh%cell_ed(1,ed1))=quad%pts(1,k)
    f1(smesh%cell_ed(2,ed1))=1.d0 - quad%pts(1,k)
    pt1=smesh%log2phys(cell1,f1)
    CALL smesh%jacobian(cell1,f1,goptmp1,v)
    DO jc=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,cell1,jc,f1,rop1(jc))
      CALL oft_blag_geval(self%fe_rep,cell1,jc,f1,gop1(:,jc),goptmp1)
    END DO
    !---
    DO jc=1,self%fe_rep%nce
      DO jr=1,self%fe_rep%nce
        IF(loc_map1(jr)==0)CYCLE
        !$omp atomic
        self%bc_bmat(loc_map1(jr),marker(el1(jc)))=self%bc_bmat(loc_map1(jr),marker(el1(jc))) &
          + rop1(jr)*DOT_PRODUCT(gop1(1:2,jc),dn1)*quad%wts(k)/pt1(1)
      END DO
    END DO
    !---Mass matrix
    DO jc=1,self%fe_rep%nce
      IF(loc_map1(jc)==0)CYCLE
      DO jr=1,self%fe_rep%nce
        IF(loc_map1(jr)==0)CYCLE
        !$omp atomic
        massmat(loc_map1(jr),loc_map1(jc))=massmat(loc_map1(jr),loc_map1(jc)) &
          + rop1(jr)*rop1(jc)*quad%wts(k)*dl1_mag
      END DO
    END DO
  END DO
  DO k=1,quad_hp%np
    f1 = 0.d0
    f1(smesh%cell_ed(1,ed1))=quad_hp%pts(1,k)
    f1(smesh%cell_ed(2,ed1))=1.d0 - quad_hp%pts(1,k)
    pt1=smesh%log2phys(cell1,f1)
    DO jc=1,self%fe_rep%nce
      CALL oft_blag_eval(self%fe_rep,cell1,jc,f1,rop1(jc))
    END DO
    !
    ltmp=0.d0
    DO j=1,smesh%nbe
      cell2=elist(2,j)
      ed2=elist(1,j)
      pts2(:,1)=smesh%r(1:2,smesh%lc(smesh%cell_ed(1,ed2),cell2))
      pts2(:,2)=smesh%r(1:2,smesh%lc(smesh%cell_ed(2,ed2),cell2))
      IF((pts2(1,1)<1.d-8).AND.(pts2(1,2)<1.d-8))CYCLE
      CALL self%fe_rep%ncdofs(cell2,el2)
      loc_map2=bemap(el2)
      IF(j==i)THEN
        ! Segment 1
        dl2=pt1(1:2)-pts2(:,2)
        dl2_mag=SQRT(SUM(dl2**2))
        dn2=[-dl2(2),dl2(1)]
        IF(self%olbp(j)==smesh%lc(smesh%cell_ed(2,ed2),cell2))dn2=-dn2
        DO jc=1,self%fe_rep%nce
          IF(loc_map2(jc)==0)CYCLE
          DO kk=1,sing_quad%np
            f2 = f1*(1.d0 - sing_quad%pts(1,kk))
            f2(smesh%cell_ed(2,ed2))=f2(smesh%cell_ed(2,ed2))+sing_quad%pts(1,kk)
            CALL oft_blag_eval(self%fe_rep,cell2,jc,f2,rop2(jc))
            pt2=smesh%log2phys(cell2,f2)
            ! Lmat \int phi^T \int phi * green * dl2 * dl1
            val=green(pt2(1),pt2(2),pt1(1),pt1(2))
            ltmp(loc_map2(jc))=ltmp(loc_map2(jc)) + rop2(jc)*val*sing_quad%wts(kk)*dl2_mag
          END DO
        END DO
        ! Segment 2
        dl2=pts2(:,1)-pt1(1:2)
        dl2_mag=SQRT(SUM(dl2**2))
        dn2=[-dl2(2),dl2(1)]
        IF(self%olbp(j)==smesh%lc(smesh%cell_ed(2,ed2),cell2))dn2=-dn2
        DO jc=1,self%fe_rep%nce
          IF(loc_map2(jc)==0)CYCLE
          DO kk=1,sing_quad%np
            f2 = f1*(1.d0 - sing_quad%pts(1,kk))
            f2(smesh%cell_ed(1,ed2))=f2(smesh%cell_ed(1,ed2))+sing_quad%pts(1,kk)
            CALL oft_blag_eval(self%fe_rep,cell2,jc,f2,rop2(jc))
            pt2=smesh%log2phys(cell2,f2)
            ! Lmat \int phi^T \int phi * green * dl2 * dl1
            val=green(pt2(1),pt2(2),pt1(1),pt1(2))
            ltmp(loc_map2(jc))=ltmp(loc_map2(jc)) + rop2(jc)*val*sing_quad%wts(kk)*dl2_mag
          END DO
        END DO
      ELSE
        dl2=pts2(:,1)-pts2(:,2)
        dl2_mag=SQRT(SUM(dl2**2))
        dn2=[-dl2(2),dl2(1)]
        IF(self%olbp(j)==smesh%lc(smesh%cell_ed(2,ed2),cell2))dn2=-dn2
        DO jc=1,self%fe_rep%nce
          IF(loc_map2(jc)==0)CYCLE
          jc_int=jc
          active_targets%ind=jc
          active_targets%cell=cell2
          active_targets%pt=pt1(1:2)
          active_targets%ed=ed2
          CALL dqagse(bcmat_integrand2,0.d0,1.d0,qp_int_tol,1.d2*qp_int_tol,qp_div_lim,val,abserr,neval,ierr, &
            work(1),work(qp_div_lim+1),work(2*qp_div_lim+1),work(3*qp_div_lim+1),iwork,last)
          ! ierr=-1
          IF(ierr/=0)THEN
            nfail=nfail+1
            val=0.d0
            DO kk=1,quad_hp%np
              val=val + bcmat_integrand2(quad_hp%pts(1,kk))*quad_hp%wts(kk)
            END DO
          END IF
          ltmp(loc_map2(jc))=ltmp(loc_map2(jc)) + val*dl2_mag
        END DO
      END IF
    END DO
    !---Accumulate to matrices
    DO jc=1,self%fe_rep%nce
      IF(loc_map1(jc)==0)CYCLE
      DO jr=1,self%fe_rep%nbe
        !$omp atomic
        self%bc_lmat(jr,loc_map1(jc))=self%bc_lmat(jr,loc_map1(jc)) &
          + ltmp(jr)*rop1(jc)*quad_hp%wts(k)*dl1_mag
      END DO
    END DO
  END DO
END DO
DEALLOCATE(el1,el2,rop1,rop2,gop1,gop2,loc_map1,loc_map2,ltmp)
!$omp end parallel
IF(nfail>0)THEN
  WRITE(nfail_str,'(I6)')nfail
  CALL oft_warn("QUADPACK integration failed "//TRIM(nfail_str)//" times in vacuum BC calculation.")
END IF
!
ALLOCATE(vert_flag(smesh%np),edge_flag(smesh%ne),self%axis_flag(self%fe_rep%ne))
vert_flag=smesh%r(1,:)<1.d-8
edge_flag=.FALSE.
DO i=1,smesh%ne
  IF(vert_flag(smesh%le(1,i)).AND.vert_flag(smesh%le(2,i)))edge_flag(i)=.TRUE.
END DO
CALL bfem_map_flag(self%fe_rep,vert_flag,edge_flag,self%axis_flag)
DEALLOCATE(vert_flag,edge_flag)
!
DO i=1,self%fe_rep%nbe
  IF(self%axis_flag(self%fe_rep%lbe(i)))THEN
    self%bc_lmat(i,:)=0.d0; self%bc_lmat(:,i)=0.d0; self%bc_lmat(i,i)=1.d0
    massmat(i,:)=0.d0; massmat(:,i)=0.d0; massmat(i,i)=1.d0
  END IF
END DO
!
CALL lapack_matinv(self%fe_rep%nbe,self%bc_lmat,ierr)
IF(ierr>0)WRITE(*,*)'ERR1',ierr,smesh%nbp
!
vflux_mat = MATMUL(vflux_mat,MATMUL(self%bc_lmat,massmat))
self%bc_lmat = MATMUL(massmat,MATMUL(self%bc_lmat,massmat))
DO i=1,self%bc_nrhs
  IF(self%fe_rep%be(self%bc_rhs_list(i)))THEN
    vflux_mat(i,:)=0.d0; vflux_mat(i,bemap(self%bc_rhs_list(i)))=1.d0
  END IF
END DO
!--- Final BC is I(psi_b) = B_t(psi) - B_t(psi_b) [B_t with B_n = 0]
self%bc_lmat=self%bc_lmat - MATMUL(self%bc_bmat,vflux_mat)
DO i=1,self%fe_rep%nbe
  IF(self%axis_flag(self%fe_rep%lbe(i)))THEN
    self%bc_lmat(i,:)=0.d0
    self%bc_bmat(i,:)=0.d0
  END IF
END DO
CALL quad%delete()
CALL quad_hp%delete()
CALL sing_quad%delete()
DEALLOCATE(massmat,marker,bemap,vflux_mat)
IF(oft_debug_print(1))WRITE(*,'(2A)')oft_indent,'Complete'
end subroutine compute_bcmat
!
function bcmat_integrand1(x) result(itegrand)
real(8), intent(in) :: x
real(8) :: itegrand
real(8) :: pt2(3),rop2(1),val,f2(3)
f2 = 0.d0
f2(active_targets%device%mesh%cell_ed(1,active_targets%ed))=x
f2(active_targets%device%mesh%cell_ed(2,active_targets%ed))=1.d0 - x
CALL oft_blag_eval(active_targets%device%fe_rep,active_targets%cell,active_targets%ind,f2,rop2(1))
pt2=active_targets%device%mesh%log2phys(active_targets%cell,f2)
! Lmat \int phi^T \int phi * green * dl2 * dl1
val=green(pt2(1),pt2(2),active_targets%pt(1),active_targets%pt(2))
itegrand=rop2(1)*val
end function bcmat_integrand1
!
function bcmat_integrand2(x) result(itegrand)
real(8), intent(in) :: x
real(8) :: itegrand,pt2(3),rop2(1),val,f2(3)
f2 = 0.d0
f2(active_targets%device%mesh%cell_ed(1,active_targets%ed))=x
f2(active_targets%device%mesh%cell_ed(2,active_targets%ed))=1.d0 - x
CALL oft_blag_eval(active_targets%device%fe_rep,active_targets%cell,active_targets%ind,f2,rop2(1))
pt2=active_targets%device%mesh%log2phys(active_targets%cell,f2)
! Lmat \int phi^T \int phi * green * dl2 * dl1
val=green(active_targets%pt(1),active_targets%pt(2),pt2(1),pt2(2))
itegrand=rop2(1)*val
end function bcmat_integrand2
!------------------------------------------------------------------------------
!> Generate oriented loop from boundary points
!------------------------------------------------------------------------------
subroutine get_olbp(smesh,olbp)
class(oft_bmesh), intent(inout) :: smesh
integer(4), intent(out) :: olbp(:)
integer(4) :: i,ii,j,k,l
real(8) :: val,orient(2)
olbp=0
j=0
val=1.d99
DO i=1,smesh%nbp
  IF(ABS(smesh%r(1,smesh%lbp(i)))+ABS(smesh%r(2,smesh%lbp(i)))<val)THEN
    val=ABS(smesh%r(1,smesh%lbp(i)))+ABS(smesh%r(2,smesh%lbp(i)))
    j=smesh%lbp(i)
  END IF
END DO
olbp(1)=j
olbp(smesh%nbp+1)=j
DO j=smesh%kpc(olbp(1)),smesh%kpc(olbp(1)+1)-1
  i=smesh%lpc(j)
  IF(.NOT.smesh%bc(i))CYCLE
  DO l=1,3
    k=ABS(smesh%lce(l,i))
    IF(.NOT.smesh%be(k))CYCLE
    IF(smesh%le(1,k)==olbp(1))THEN
      olbp(2)=smesh%le(2,k)
      EXIT
    END IF
    IF(smesh%le(2,k)==olbp(1))THEN
      olbp(2)=smesh%le(1,k)
      EXIT
    END IF
  END DO
END DO
!---
DO ii=3,smesh%nbp
  DO j=smesh%kpc(olbp(ii-1)),smesh%kpc(olbp(ii-1)+1)-1
    i=smesh%lpc(j)
    IF(.NOT.smesh%bc(i))CYCLE
    DO l=1,3
      k=ABS(smesh%lce(l,i))
      IF(.NOT.smesh%be(k))CYCLE
      IF(ANY(smesh%le(:,k)==olbp(ii-1)).AND.ALL(smesh%le(:,k)/=olbp(ii-2)))THEN
        IF(smesh%le(1,k)==olbp(ii-1))THEN
          olbp(ii)=smesh%le(2,k)
        ELSE
          olbp(ii)=smesh%le(1,k)
        END IF
      END IF
    END DO
  END DO
END DO
IF(MINVAL(olbp)==0)CALL oft_abort('Zero value detected in OLBP','get_olbp',__FILE__)
!---Check orientation
orient=0.d0
DO i=1,smesh%nbp
    IF(i<smesh%nbp/2)THEN
      orient(1)=orient(1)+smesh%r(2,olbp(i))
    ELSE
      orient(2)=orient(2)+smesh%r(2,olbp(i))
    END IF
END DO
!---Reverse list if necessary
IF(orient(2)>orient(1))THEN
  DO i=2,smesh%nbp/2+1
    k=olbp(i)
    olbp(i)=olbp(smesh%nbp+2-i)
    olbp(smesh%nbp+2-i)=k
  END DO
END IF
end subroutine get_olbp
!------------------------------------------------------------------------------
!> Add boundary condition terms for free-boundary case to matrix
!------------------------------------------------------------------------------
subroutine set_bcmat(self,mat)
class(gs_factory), intent(inout) :: self !< G-S object
class(oft_matrix), intent(inout) :: mat !< Matrix object
integer(4) :: i,j,i_inds(1),j_inds(1)
real(8) :: one_val(1,1)
!---Add to matrix
! | A_ii A_ib |
! | M_bi M_bb + M*L^-1*M |
one_val=1.d0
DO i=1,self%fe_rep%nbe
  i_inds=self%fe_rep%lbe(i)
  IF(self%axis_flag(self%fe_rep%lbe(i)))THEN
    CALL mat%add_values(i_inds,i_inds,one_val,1,1)
  ELSE
    DO j=1,self%bc_nrhs
      j_inds=self%bc_rhs_list(j)
      IF(ABS(self%bc_bmat(i,j))<1.d-20)CYCLE
      CALL mat%add_values(i_inds,j_inds,self%bc_bmat(i:i,j:j),1,1)
    END DO
    DO j=1,self%fe_rep%nbe
      j_inds=self%fe_rep%lbe(j)
      CALL mat%add_values(i_inds,j_inds,self%bc_lmat(i:i,j:j),1,1)
    END DO
  END IF
END DO
end subroutine set_bcmat
!------------------------------------------------------------------------------
!> Create G-S matrix with necessary augmentations for free-boundary BC
!------------------------------------------------------------------------------
subroutine gs_mat_create(fe_rep,new)
class(oft_scalar_bfem), intent(inout) :: fe_rep
CLASS(oft_matrix), POINTER, INTENT(out) :: new
CLASS(oft_vector), POINTER :: tmp_vec
INTEGER(4) :: i,j,nr
INTEGER(4), ALLOCATABLE, DIMENSION(:) :: ltmp
TYPE(oft_graph_ptr) :: graphs(1,1)
DEBUG_STACK_PUSH
CALL fe_rep%vec_create(tmp_vec)
ALLOCATE(graphs(1,1)%g)
graphs(1,1)%g%nr=fe_rep%ne
graphs(1,1)%g%nrg=fe_rep%global%ne
graphs(1,1)%g%nc=fe_rep%ne
graphs(1,1)%g%ncg=fe_rep%global%ne
graphs(1,1)%g%nnz=0
ALLOCATE(graphs(1,1)%g%kr(fe_rep%ne+1))
graphs(1,1)%g%kr=0
ALLOCATE(ltmp(fe_rep%ne))
DO i=1,fe_rep%ne
  IF(fe_rep%be(i))THEN
    ltmp=2*fe_rep%ne
    ltmp(1:fe_rep%nbe)=fe_rep%lbe
    DO j=fe_rep%kee(i),fe_rep%kee(i+1)-1
      ltmp(j-fe_rep%kee(i)+fe_rep%nbe+1)=fe_rep%lee(j)
    END DO
    CALL sort_array(ltmp,fe_rep%nbe+fe_rep%kee(i+1)-fe_rep%kee(i))
    graphs(1,1)%g%kr(i)=1
    DO j=2,fe_rep%nbe+fe_rep%kee(i+1)-fe_rep%kee(i)
      IF(ltmp(j)>ltmp(j-1))graphs(1,1)%g%kr(i)=graphs(1,1)%g%kr(i)+1
    END DO
    ! graphs(1,1)%g%kr(i)=fe_rep%ne
  ELSE
    graphs(1,1)%g%kr(i)=fe_rep%kee(i+1)-fe_rep%kee(i)
  END IF
END DO
graphs(1,1)%g%nnz=SUM(graphs(1,1)%g%kr)
graphs(1,1)%g%kr(fe_rep%ne+1)=graphs(1,1)%g%nnz+1
DO i=fe_rep%ne,1,-1
  graphs(1,1)%g%kr(i)=graphs(1,1)%g%kr(i+1)-graphs(1,1)%g%kr(i)
END DO
IF(graphs(1,1)%g%kr(1)/=1)CALL oft_abort('Bad new graph setup','gs_mat_create', &
__FILE__)
ALLOCATE(graphs(1,1)%g%lc(graphs(1,1)%g%nnz))
DO i=1,fe_rep%ne
  IF(fe_rep%be(i))THEN
    ltmp=2*fe_rep%ne
    ltmp(1:fe_rep%nbe)=fe_rep%lbe
    DO j=fe_rep%kee(i),fe_rep%kee(i+1)-1
      ltmp(j-fe_rep%kee(i)+fe_rep%nbe+1)=fe_rep%lee(j)
    END DO
    CALL sort_array(ltmp,fe_rep%nbe+fe_rep%kee(i+1)-fe_rep%kee(i))
    nr=0
    graphs(1,1)%g%lc(graphs(1,1)%g%kr(i))=ltmp(1)
    DO j=2,fe_rep%nbe+fe_rep%kee(i+1)-fe_rep%kee(i)
      IF(ltmp(j)>ltmp(j-1))THEN
        nr=nr+1
        graphs(1,1)%g%lc(graphs(1,1)%g%kr(i)+nr)=ltmp(j)
      END IF
    END DO
    ! DO j=1,fe_rep%ne
    !   graphs(1,1)%g%lc(graphs(1,1)%g%kr(i)+j-1)=j
    ! END DO
  ELSE
    DO j=fe_rep%kee(i),fe_rep%kee(i+1)-1
      graphs(1,1)%g%lc(graphs(1,1)%g%kr(i)+j-fe_rep%kee(i))=fe_rep%lee(j)
    END DO
  END IF
END DO
!---
CALL create_matrix(new,graphs,tmp_vec,tmp_vec)
CALL tmp_vec%delete
DEALLOCATE(ltmp)
DEALLOCATE(graphs(1,1)%g,tmp_vec)
DEBUG_STACK_POP
end subroutine gs_mat_create
end module oft_gs
