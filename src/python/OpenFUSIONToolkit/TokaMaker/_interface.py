#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Fortran interface definitions for TokaMaker

@authors Chris Hansen
@date May 2023
@ingroup doxy_oft_python
'''
from .._interface import *

## @cond
class tokamaker_settings_cstruct(c_struct):
    _fields_ = [("pm", c_bool),
                ("free_boundary", c_bool),
                ("limited_only", c_bool),
                ("dipole_mode", c_bool),
                ("mirror_mode", c_bool),
                ("maxits", c_int),
                ("mode", c_int),
                ("trace_type", c_int),
                ("lcfs_rule", c_int),
                ("urf", c_double),
                ("nl_tol", c_double),
                ("rmin", c_double),
                ("lim_zmax", c_double),
                ("ffp_target_weight", c_double),
                ("pp_target_weight", c_double),
                ("opoint_target_weight", c_double),
                ("limiter_file", ctypes.c_char_p)]

class tokamaker_boot_ops_struct(c_struct):
    r'''! Bootstrap current options for the jphi-split-bootstrap current profile update.

     - `isolate_edge_jbs` Isolate the edge bootstrap spike from the bulk bootstrap current?
     - `scale_jbs` Scaling factor applied to the field-aligned bootstrap current (the isolated spike if `isolate_edge_jbs`), not to jphi_pd; default 1.0
     - `djbs_tol` Threshold on relative change in the bootstrap current to freeze it (default 1e-4)
     - `diagnose_bs` Print alpha/Ip scalars, bootstrap current stats, and full profile tables each NL iteration?
     - `taper_edge_jphi` Taper all current components to zero at the LCFS (default False)
     - `taper_edge_psi0` psi_N where the taper begins (standard: 0=axis, 1=LCFS; default 0.999)
     - `taper_edge_shape` Taper shape: 1=cos^2/Hann, 2=quintic smoothstep (default), 3=cubic power
     - `saw_q_s` Sawtooth reset q on axis; 0 = off (default 0)
     - `saw_dq` Reset regions end where the base q crosses saw_q_s + saw_dq (default 0.03)
     - `saw_tol` Threshold on relative change in jphi_saw to freeze it (default 1e-4)
     - `saw_relax` Under-relaxation of the jphi_saw update (default 1)
     - `saw_ramp` Reset weight ramps over this q deficit below saw_q_s; 0 = hard trigger (default 0.01)
     - `saw_rule` Reset rule: 1 fuse (axis to the sawtooth radius, FUSE's saw_crash!), 2 local (each dip, two-sided; default)
     - `ln_lambda_model` Coulomb logarithms: 1 NRL (default), 2 Sauter 1999
     - `imp_pressure` Count the impurity in the ion pressure of the bootstrap current (default False)
     - `bs_model` Bootstrap coefficients: 1 Redl 2021 (default), 2 Sauter 1999 with its 2002 erratum
     - `ion_charge_model` Ion charge in nu_i* and ln Lambda_ii: 1 (n_e/n_i) Z_eff and max(n_e/n_i,1) (default),
       2 main-ion charge (1), as the 2002 erratum of Sauter 1999
    '''
    _fields_ = [('isolate_edge_jbs', c_bool),
                ('scale_jbs', c_double),
                ('djbs_tol', c_double),
                ('diagnose_bs', c_bool),
                ('taper_edge_jphi', c_bool),
                ('taper_edge_psi0', c_double),
                ('taper_edge_shape', c_int),
                ('saw_q_s', c_double),
                ('saw_dq', c_double),
                ('saw_tol', c_double),
                ('saw_relax', c_double),
                ('saw_ramp', c_double),
                ('saw_rule', c_int),
                ('ln_lambda_model', c_int),
                ('imp_pressure', c_bool),
                ('bs_model', c_int),
                ('ion_charge_model', c_int)]

# tokamaker_alloc(tMaker_ptr,mesh_ptr,error_str)
tokamaker_alloc = ctypes_subroutine(oftpy_lib.tokamaker_alloc,
    [c_void_ptr_ptr, c_void_p, c_char_p])

# tokamaker_equil_copy(tMaker_ptr,old_equil_ptr,new_equil_ptr,error_str)
tokamaker_equil_copy = ctypes_subroutine(oftpy_lib.tokamaker_equil_copy,
    [c_void_p, c_void_p, c_void_ptr_ptr, c_char_p])

# tokamaker_equil_set(tMaker_ptr,new_equil_ptr,error_str)
tokamaker_equil_set = ctypes_subroutine(oftpy_lib.tokamaker_equil_set,
    [c_void_p, c_void_p, c_char_p])

# tokamaker_setup_regions(tMaker_ptr,coil_file,reg_eta,contig_flag,xpoint_mask,coil_nturns,ncoils,error_str)
tokamaker_setup_regions = ctypes_subroutine(oftpy_lib.tokamaker_setup_regions,
    [c_void_p, c_char_p, ctypes_numpy_array(float64,1), ctypes_numpy_array(int32,1), ctypes_numpy_array(int32,1), ctypes_numpy_array(float64,2), c_int, c_char_p])

# tokamaker_setup(tMaker_ptr,fe_ptr,order,full_domain,ncoils,coil_Lmat,error_str)
tokamaker_setup = ctypes_subroutine(oftpy_lib.tokamaker_setup,
    [c_void_p, c_void_ptr_ptr, c_int, c_bool, c_int_ptr, c_double_ptr_ptr, c_char_p])

# tokamaker_destroy(tMaker_ptr,error_str)
tokamaker_destroy = ctypes_subroutine(oftpy_lib.tokamaker_destroy,
    [c_void_p, c_char_p])

# tokamaker_equil_destroy(tMaker_equil_ptr,error_str)
tokamaker_equil_destroy = ctypes_subroutine(oftpy_lib.tokamaker_equil_destroy,
    [c_void_p, c_char_p])

# tokamaker_load_profiles(tMaker_equil_ptr,f_file,f_offset,p_file,eta_file,f_NI_file,error_str)
tokamaker_load_profiles = ctypes_subroutine(oftpy_lib.tokamaker_load_profiles,
    [c_void_p, c_char_p, c_double, c_char_p, c_char_p, c_char_p, c_char_p])

# tokamaker_get_profile_ndofs(tMaker_equil_ptr,prof_type,ndofs,error_str)
tokamaker_get_profile_ndofs = ctypes_subroutine(oftpy_lib.tokamaker_get_profile_ndofs,
    [c_void_p, c_int, c_int_ptr, c_char_p])

# tokamaker_get_profile_dofs(tMaker_equil_ptr,prof_type,dofs,error_str)
tokamaker_get_profile_dofs = ctypes_subroutine(oftpy_lib.tokamaker_get_profile_dofs,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_set_profile_dofs(tMaker_equil_ptr,prof_type,dofs,error_str)
tokamaker_set_profile_dofs = ctypes_subroutine(oftpy_lib.tokamaker_set_profile_dofs,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_load_kinetic_profiles(tMaker_equil_ptr,te_file,ne_file,ti_file,ni_file,zeff_file,jphi_fixed_file,jphi_saw_file,error_str)
tokamaker_load_kinetic_profiles = ctypes_subroutine(oftpy_lib.tokamaker_load_kinetic_profiles,
    [c_void_p, c_char_p, c_char_p, c_char_p, c_char_p, c_char_p, c_char_p, c_char_p, c_char_p])

# tokamaker_set_boot_ops(tMaker_equil_ptr,bops,error_str)
tokamaker_set_boot_ops = ctypes_subroutine(oftpy_lib.tokamaker_set_boot_ops,
    [c_void_p, ctypes.POINTER(tokamaker_boot_ops_struct), c_char_p])

# tokamaker_get_boot_ops(tMaker_equil_ptr,bops,initialized,error_str)
tokamaker_get_boot_ops = ctypes_subroutine(oftpy_lib.tokamaker_get_boot_ops,
    [c_void_p, ctypes.POINTER(tokamaker_boot_ops_struct), ctypes.POINTER(c_bool), c_char_p])

# tokamaker_get_boot_prof(tMaker_equil_ptr,name,n,prof_ptr,error_str)
tokamaker_get_boot_prof = ctypes_subroutine(oftpy_lib.tokamaker_get_boot_prof,
    [c_void_p, c_char_p, c_int_ptr, c_double_ptr_ptr, c_char_p])

# tokamaker_get_boot_saw(tMaker_equil_ptr,saw_rho_m,saw_rho_out,saw_n_dips,error_str)
tokamaker_get_boot_saw = ctypes_subroutine(oftpy_lib.tokamaker_get_boot_saw,
    [c_void_p, c_double_ptr, c_double_ptr, c_int_ptr, c_char_p])

# tokamaker_saw_reset_1d(n,rho,q,itor,area,c1,q_s,dq,ramp,rule,q_new,dj,wr,scal,ierr)
tokamaker_saw_reset_1d = ctypes_subroutine(oftpy_lib.tokamaker_saw_reset_1d,
    [c_int, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1),
     ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_double, c_double, c_double, c_int,
     ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1),
     ctypes_numpy_array(numpy.float64,1), c_int_ptr])

# tokamaker_eval_bootstrap(tMaker_equil_ptr,npsi,psi_in,te,ti,ne,ni,zeff,nimp,ln_lambda_model,imp_mode,bs_model,ion_charge_model,profs,geom,error_str)
tokamaker_eval_bootstrap = ctypes_subroutine(oftpy_lib.tokamaker_eval_bootstrap,
    [c_void_p, c_int] + [ctypes_numpy_array(numpy.float64,1)]*7 + [c_int, c_int, c_int, c_int] + [ctypes_numpy_array(numpy.float64,2)]*2 + [c_char_p])

# tokamaker_init_psi(tMaker_ptr,r0,z0,a,kappa,delta,rhs_source,error_str)
tokamaker_init_psi = ctypes_subroutine(oftpy_lib.tokamaker_init_psi,
    [c_void_p, c_double, c_double, c_double, c_double, c_double, c_double_ptr, c_char_p])

# tokamaker_solve(tMaker_ptr,vacuum,nl_its,error_str)
tokamaker_solve = ctypes_subroutine(oftpy_lib.tokamaker_solve,
    [c_void_p, c_bool, c_int_ptr, c_char_p])

# tokamaker_lin_solve(tMaker_ptr,error_str)
tokamaker_lin_solve = ctypes_subroutine(oftpy_lib.tokamaker_lin_solve,
    [c_void_p, c_char_p])

# tokamaker_vac_solve(tMaker_ptr,psi_in,rhs_source,error_str)
tokamaker_vac_solve = ctypes_subroutine(oftpy_lib.tokamaker_vac_solve,
    [c_void_p, ctypes_numpy_array(float64,1), c_double_ptr,  c_char_p])

# tokamaker_setup_td(tMaker_ptr,dt,lin_tol,nl_tol,pre_plasma,error_str)
tokamaker_setup_td = ctypes_subroutine(oftpy_lib.tokamaker_setup_td,
    [c_void_p, c_double, c_double, c_double, c_bool, c_char_p])

# tokamaker_eig_td(tMaker_equil_ptr,omega,neigs,eigs,eig_vecs,include_bounds,eta_plasma,nrho,rho_prof,grad_floor,flux_constraint,pm,error_str)
tokamaker_eig_td = ctypes_subroutine(oftpy_lib.tokamaker_eig_td,
    [c_void_p, c_double, c_int, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,2), c_bool, c_double,
     c_int, ctypes_numpy_array(numpy.float64,2), c_double, c_bool, c_bool, c_char_p])

# tokamaker_eig_wall(tMaker_ptr,neigs,eigs,eig_vecs,pm,error_str)
tokamaker_eig_wall = ctypes_subroutine(oftpy_lib.tokamaker_eig_wall,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,2), c_bool, c_char_p])

# tokamaker_step_td(tMaker_ptr,curr_ptr,volt_ptr,time,dt,nl_its,lin_its,nretry,error_str)
tokamaker_step_td = ctypes_subroutine(oftpy_lib.tokamaker_step_td,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_double_ptr, c_double_ptr,
     c_int_ptr, c_int_ptr, c_int_ptr, c_char_p])

# tokamaker_get_mesh(tMaker_ptr,np,r_loc,nc,lc_loc,reg_loc,error_str)
tokamaker_get_mesh = ctypes_subroutine(oftpy_lib.tokamaker_get_mesh,
    [c_void_p, c_int_ptr, c_double_ptr_ptr, c_int_ptr, c_int_ptr_ptr, c_int_ptr_ptr, c_char_p])

# tokamaker_get_limiter(tMaker_ptr,np,r_loc,nloops,loop_ptr,error_str)
tokamaker_get_limiter = ctypes_subroutine(oftpy_lib.tokamaker_get_limiter,
    [c_void_p, c_int_ptr, ctypes_numpy_array(numpy.float64,2), c_int_ptr, ctypes_numpy_array(numpy.int32,1), c_char_p])

# tokamaker_set_limiter_pts(tMaker_ptr,npts,pts,error_str)
tokamaker_set_limiter_pts = ctypes_subroutine(oftpy_lib.tokamaker_set_limiter_pts,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,2), c_char_p])

# tokamaker_get_psi(tMaker_equil_ptr,psi_vals,psi_lim,psi_max,error_str)
tokamaker_get_psi = ctypes_subroutine(oftpy_lib.tokamaker_get_psi,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_double_ptr, c_double_ptr, c_char_p])

# tokamaker_get_field(tMaker_equil_ptr,vals,prof_type,error_str)
tokamaker_get_field = ctypes_subroutine(oftpy_lib.tokamaker_get_field,
    [c_void_p, ctypes_numpy_array(numpy.float64,2), c_int, c_char_p])

# tokamaker_get_dels_curr(tMaker_equil_ptr,psi_vals,error_str)
tokamaker_get_dels_curr = ctypes_subroutine(oftpy_lib.tokamaker_get_dels_curr,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_jtor(tMaker_equil_ptr,jtor,error_str)
tokamaker_get_jtor = ctypes_subroutine(oftpy_lib.tokamaker_get_jtor,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_local_shear(tMaker_equil_ptr,shear,error_str)
tokamaker_get_local_shear = ctypes_subroutine(oftpy_lib.tokamaker_get_local_shear,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_area_int(tMaker_ptr,vec_vals,reg_ind,result,error_str)
tokamaker_area_int = ctypes_subroutine(oftpy_lib.tokamaker_area_int,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_int, c_double_ptr, c_char_p])

# tokamaker_flux_int(tMaker_equil_ptr,psi_vals,field_vals,nvals,result,error_str)
tokamaker_flux_int = ctypes_subroutine(oftpy_lib.tokamaker_flux_int,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_int, c_double_ptr, c_char_p])

# tokamaker_get_coil_currents(tMaker_equil_ptr,currents,reg_currents,error_str)
tokamaker_get_coil_currents = ctypes_subroutine(oftpy_lib.tokamaker_get_coil_currents,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_plasma_Lmat(tMaker_equil_ptr,Lmat,error_str)
tokamaker_get_plasma_Lmat = ctypes_subroutine(oftpy_lib.tokamaker_get_plasma_Lmat,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_plasma_cell_fraction(tMaker_equil_ptr,nc,frac,error_str) (testing and diagnostics)
tokamaker_plasma_cell_fraction = ctypes_subroutine(oftpy_lib.tokamaker_plasma_cell_fraction,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_refs(tMaker_equil_ptr,o_point,lim_point,x_points,diverted,plasma_bounds,ffp_scale,p_scale,has_plasma,error_str)
tokamaker_get_refs = ctypes_subroutine(oftpy_lib.tokamaker_get_refs,
    [c_void_p, c_double_ptr_ptr, c_double_ptr_ptr, c_double_ptr_ptr, c_bool_ptr_ptr, c_double_ptr_ptr, c_double_ptr_ptr,  c_double_ptr_ptr, c_bool_ptr_ptr, c_char_p])

# tokamaker_trace_surf(tMaker_equil_ptr,psi_surf,maxpoints,points,npoints,error_str)
tokamaker_trace_surf = ctypes_subroutine(oftpy_lib.tokamaker_trace_surf,
    [c_void_p, c_double, c_int, ctypes_numpy_array(numpy.float64,2), c_int_ptr, c_char_p])

# tokamaker_trace_fl(tMaker_equil_ptr,psi_start,pt,direction,maxsteps,points,npoints,status,error_str)
tokamaker_trace_fl = ctypes_subroutine(oftpy_lib.tokamaker_trace_fl,
    [c_void_p, c_double_ptr, ctypes_numpy_array(numpy.float64,1), c_int, c_int, ctypes_numpy_array(numpy.float64,2), c_int_ptr, c_int_ptr, c_char_p])

# tokamaker_get_q(tMaker_equil_ptr,npsi,psi_q,qvals,ravgs,dl,rbounds,zbounds,error_str)
tokamaker_get_q = ctypes_subroutine(oftpy_lib.tokamaker_get_q,
    [c_void_p, c_int,ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,2),
     c_double_ptr, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,2), c_char_p])

# tokamaker_torflux_map(tMaker_equil_ptr,npts,xin,xout,jac,inverse,error_str)
tokamaker_torflux_map = ctypes_subroutine(oftpy_lib.tokamaker_torflux_map,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1),
     ctypes_numpy_array(numpy.float64,1), c_bool, c_char_p])

# tokamaker_get_fsa(tMaker_equil_ptr,npsi,psi_q,qvals,ravgs,fsa_avgs,shape_geo,error_str)
tokamaker_get_fsa = ctypes_subroutine(oftpy_lib.tokamaker_get_fsa,
    [c_void_p, c_int,ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,2),
     ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,2), c_char_p])

# tokamaker_sauter_fc(tMaker_equil_ptr,npsi,psi_saut,fc,r_avgs,modb_avgs,eps,error_str)
tokamaker_sauter_fc = ctypes_subroutine(oftpy_lib.tokamaker_sauter_fc,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,2),
     ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_globals(tMaker_equil_ptr,Itor,centroid,vol,pvol,dflux,tflux,bp_vol,error_str)
tokamaker_get_globals = ctypes_subroutine(oftpy_lib.tokamaker_get_globals,
    [c_void_p, c_double_ptr, ctypes_numpy_array(numpy.float64,1), c_double_ptr, c_double_ptr, c_double_ptr, c_double_ptr, c_double_ptr, c_char_p])

# tokamaker_gs_calc_vloop(tMaker_equil_ptr,vloop,error_str)
tokamaker_gs_calc_vloop = ctypes_subroutine(oftpy_lib.tokamaker_gs_calc_vloop,
    [c_void_p, c_double_ptr, c_char_p])

# tokamaker_get_profs(tMaker_equil_ptr,npsi,psi_in,f,fp,p,pp,error_str)
tokamaker_get_profs = ctypes_subroutine(oftpy_lib.tokamaker_get_profs,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1),
     ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_vfixed(tMaker_equil_ptr,npts,pts,fluxes,error_str)
tokamaker_get_vfixed = ctypes_subroutine(oftpy_lib.tokamaker_get_vfixed,
    [c_void_p, c_int_ptr, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_get_field_eval(tMaker_equil_ptr,imode,int_obj,error_str)
tokamaker_get_field_eval = ctypes_subroutine(oftpy_lib.tokamaker_get_field_eval,
    [c_void_p, c_int, c_void_ptr_ptr, c_char_p])

# tokamaker_apply_field_eval(tMaker_ptr,int_obj,int_type,pt_ptr,npts,fbary_tol,dim,field)
tokamaker_apply_field_eval = ctypes_subroutine(oftpy_lib.tokamaker_apply_field_eval,
    [c_void_p, c_void_p, c_int, ctypes_numpy_array(numpy.float64,2), c_int, c_double, c_int, ctypes_numpy_array(numpy.float64,2)])

# tokamaker_set_psi(tMaker_equil_ptr,psi_vals,update_bounds,error_str)
tokamaker_set_psi = ctypes_subroutine(oftpy_lib.tokamaker_set_psi,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_bool, c_char_p])

# tokamaker_set_psi_dt(tMaker_ptr,psi_vals,icoils,vcoils,dt,error_str)
tokamaker_set_psi_dt = ctypes_subroutine(oftpy_lib.tokamaker_set_psi_dt,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1),
     ctypes_numpy_array(numpy.float64,1), c_double, c_char_p])

# tokamaker_set_settings(tMaker_ptr,settings,error_str)
tokamaker_set_settings = ctypes_subroutine(oftpy_lib.tokamaker_set_settings,
    [c_void_p, ctypes.POINTER(tokamaker_settings_cstruct), c_char_p])

# tokamaker_set_dipole_a(tMaker_ptr,dipole_a,error_str)
tokamaker_set_dipole_a = ctypes_subroutine(oftpy_lib.tokamaker_set_dipole_a,
    [c_void_p, c_double, c_char_p])

# tokamaker_set_mirror_slosh(tMaker_ptr,mirror_n,mirror_bturn,mirror_zthroat,error_str)
tokamaker_set_mirror_slosh = ctypes_subroutine(oftpy_lib.tokamaker_set_mirror_slosh,
    [c_void_p, c_double, c_double, c_double, c_char_p])

# tokamaker_set_targets(tMaker_ptr,ip_target,ip_ratio_target,pax_target,estore_target,dflux_target,R0_target,Z0_target,error_str)
tokamaker_set_targets = ctypes_subroutine(oftpy_lib.tokamaker_set_targets,
    [c_void_p, c_double, c_double, c_double, c_double, c_double, c_double, c_double, c_char_p])

# tokamaker_get_targets(tMaker_ptr,targets,error_str)
tokamaker_get_targets = ctypes_subroutine(oftpy_lib.tokamaker_get_targets,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_set_isoflux(tMaker_ptr,targets,ref_points,weights,ntargets,grad_wt_lim,error_str)
tokamaker_set_isoflux = ctypes_subroutine(oftpy_lib.tokamaker_set_isoflux,
    [c_void_p, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,1), c_int, c_double, c_char_p])

# tokamaker_set_flux(tMaker_ptr,locations,targets,weights,ntargets,grad_wt_lim,error_str)
tokamaker_set_flux = ctypes_subroutine(oftpy_lib.tokamaker_set_flux,
    [c_void_p, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_int, c_double, c_char_p])

# tokamaker_set_mirnov(tMaker_ptr,locations,norms,targets,weights,ntargets,error_str)
tokamaker_set_mirnov = ctypes_subroutine(oftpy_lib.tokamaker_set_mirnov,
    [c_void_p, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_int, c_char_p])

# tokamaker_set_saddles(tMaker_ptr,targets,weights,ntargets,error_str)
tokamaker_set_saddles = ctypes_subroutine(oftpy_lib.tokamaker_set_saddles,
    [c_void_p, ctypes_numpy_array(numpy.float64,2), ctypes_numpy_array(numpy.float64,1), c_int, c_char_p])

# tokamaker_set_coil_currents(tMaker_ptr,currents,error_str)
tokamaker_set_coil_currents = ctypes_subroutine(oftpy_lib.tokamaker_set_coil_currents,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_set_coil_regmat(tMaker_ptr,nregularize,coil_reg_mat,coil_reg_targets,coil_reg_weights,error_str)
tokamaker_set_coil_regmat = ctypes_subroutine(oftpy_lib.tokamaker_set_coil_regmat,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,2),ctypes_numpy_array(numpy.float64,1),ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_set_coil_bounds(tMaker_ptr,coil_bounds,error_str)
tokamaker_set_coil_bounds = ctypes_subroutine(oftpy_lib.tokamaker_set_coil_bounds,
    [c_void_p, ctypes_numpy_array(numpy.float64,2), c_char_p])

# tokamaker_set_coil_vsc(tMaker_ptr,coil_gains,error_str)
tokamaker_set_coil_vsc = ctypes_subroutine(oftpy_lib.tokamaker_set_coil_vsc,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_set_vcoil(tMaker_ptr,rcoils,error_str)
tokamaker_set_vcoil = ctypes_subroutine(oftpy_lib.tokamaker_set_vcoil,
    [c_void_p, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_save_eqdsk(tMaker_equil_ptr,filename,nr,nz,rbounds,zbounds,run_info,psi_pad,rcentr,trunc_eq,lim_filename,lcfs_press,error_str)
tokamaker_save_eqdsk = ctypes_subroutine(oftpy_lib.tokamaker_save_eqdsk,
    [c_void_p, c_char_p, c_int, c_int, ctypes_numpy_array(numpy.float64,1), ctypes_numpy_array(numpy.float64,1), c_char_p,
     c_double, c_double, c_bool, c_char_p, c_double, c_int, c_char_p])

# tokamaker_save_ifile(tMaker_equil_ptr,filename,npsi,ntheta,psi_pad,lcfs_press,pack_lcfs,single_prec,profile_derivs,psi_bounds,axis_pack,
#                      theta_mode,adapt_wt,npsi_nodes,psi_nodes,error_str)
tokamaker_save_ifile = ctypes_subroutine(oftpy_lib.tokamaker_save_ifile,
    [c_void_p, c_char_p, c_int, c_int, c_double, c_double, c_bool, c_bool, c_bool, c_bool, c_double,
     c_int, c_double, c_int, ctypes_numpy_array(numpy.float64,1), c_char_p])

# tokamaker_save_mug(tMaker_equil_ptr,filename,error_str)
tokamaker_save_mug = ctypes_subroutine(oftpy_lib.tokamaker_save_mug,
    [c_void_p, c_char_p, c_char_p])

# tokamaker_save_tokamaker(tMaker_equil_ptr,filename,error_str)
tokamaker_save_tokamaker = ctypes_subroutine(oftpy_lib.tokamaker_save_tokamaker,
    [c_void_p, c_char_p, c_char_p])

# tokamaker_load_tokamaker(tMaker_equil_ptr,filename,error_str)
tokamaker_load_tokamaker = ctypes_subroutine(oftpy_lib.tokamaker_load_tokamaker,
    [c_void_p, c_char_p, c_char_p])

# tokamaker_set_coil_current_dist(tMaker_ptr,iCoil,curr_dist,dist_pointer,normalize,error_str)
tokamaker_set_coil_current_dist = ctypes_subroutine(oftpy_lib.tokamaker_set_coil_current_dist,
    [c_void_p, c_int, ctypes_numpy_array(numpy.float64,1), c_double_ptr_ptr, c_bool, c_char_p])

## @endcond

class TokaMaker_field_interpolator():
    '''! Interpolation class for Grad-Shafranov fields'''
    def __init__(self,equil,int_obj,int_type,dim,fbary_tol=1.E-8):
        '''! Initialize interpolation object

        @param equil TokaMaker equilibrium object (See @ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker_equilibrium "TokaMaker_equilibrium"),
        kept while this object exists as the Fortran interpolation object uses its fields
        @param int_obj Address of Fortran interpolation object
        @param int_type Interpolation type (see @ref TokaMaker.TokaMaker.get_field_eval "get_field_eval")
        @param dim Dimension of vector field
        @param fbary_tol Tolerance for physical to logical mapping
        '''
        self.int_type = int_type
        self.dim = dim
        if dim == 2:
            self._dim_eval = 3
        else:
            self._dim_eval = dim
        self.val = numpy.zeros((self._dim_eval,), dtype=numpy.float64)
        self._equil = equil
        self._int_obj = int_obj
        self.fbary_tol = fbary_tol

    def __del__(self):
        '''Destroy underlying interpolation object'''
        pts_eval = numpy.zeros((1,1), dtype=numpy.float64)
        vals_out = numpy.zeros((1,1), dtype=numpy.float64)
        # The equilibrium is not needed here and may already be invalid (eg. after `TokaMaker.reset()`)
        tokamaker_apply_field_eval(c_void_p(),self._int_obj,-self.int_type,pts_eval,1,self.fbary_tol,self._dim_eval,vals_out)

    def eval(self,pts):
        '''! Evaluate field at a given location

        @param pt Location for evaluation [2]
        @result Field at evaluation point [self.dim_return]
        '''
        pts = numpy.ascontiguousarray(pts, dtype=numpy.float64)
        if pts.ndim == 1:
            in_1d = True
            npts = 1
            pts = pts.reshape((1,pts.shape[0]))
        else:
            in_1d = False
            npts = pts.shape[0]
        pts_eval = numpy.zeros((npts,3), dtype=numpy.float64)
        pts_eval[:,:2] = pts
        vals_out = numpy.zeros((npts,self._dim_eval), dtype=numpy.float64)
        tokamaker_apply_field_eval(self._equil.c_ptr,self._int_obj,self.int_type,pts_eval,npts,self.fbary_tol,self._dim_eval,vals_out)
        if in_1d:
            return vals_out[0,:self.dim].copy()
        else:
            return vals_out[:,:self.dim].copy()

