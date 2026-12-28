#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: ITER free-boundary equilibrium, wall modes, linear stability, and equilibrium I/O
import os
import warnings
import pytest
import numpy as np
from tokamaker_testing import (mp_run, validate_dict, validate_eqdsk, validate_ifile, ifile_errors, ITER_eq_dict, test_dir,
                               create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq, ifile_q_geom)
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.util import mu0
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun

# Relative error of q recomputed from adaptive i-file geometry (theta_sampling='adaptive', default weight, ntheta=129)
# against the file q, for surfaces with normalized flux <= 0.9 (5.5E-5 order 2, 1.4E-6 order 3) and the outermost surface
# (lcfs_pad=0.001; 5.6E-5 order 2, 1.5E-5 order 3, bound about 2.7x the larger), where uniform angles give 8E-3; the
# max/min polar-angle spacing of the shared angles was 14.4 (both orders), bound 10
QGEOM_CORE_TOL = 2.E-4
ADAPT_QGEOM_EDGE_TOL = 1.5E-4
ADAPT_DTHETA_RATIO_MIN = 10.0


def _flux_net_fraction(mygs,eig_vecs):
    '''Net plasma-averaged flux change of each mode, |int dpsi/R dA| / int |dpsi|/R dA over the plasma'''
    lc = mygs.lc
    area, centroids = mygs.get_cell_geometry()
    psi_n = mygs.get_psi(True)[lc].mean(axis=1)
    x_points, _ = mygs.get_xpoints()
    plasma = (mygs.reg == 1) & (psi_n >= 0.0) & (psi_n <= 1.0) & (centroids[:,1] > x_points[:,1].min())
    weight = area/centroids[:,0]*plasma
    net = np.zeros((eig_vecs.shape[0],))
    for i in range(eig_vecs.shape[0]):
        net[i] = abs(np.sum(weight*eig_vecs[i,lc].mean(axis=1)))/np.sum(weight*abs(eig_vecs[i,lc]).mean(axis=1))
    return net


def run_ITER_case(mesh_resolution,fe_orders,test_type,helicity,mp_q):
    try:
        create_ITER_mesh(mesh_resolution)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    mygs = None
    myOFT = OFT_env(nthreads=-1)
    # Several orders build several TokaMaker objects in one OFT environment (see test_ITER_concurrent)
    for fe_order in fe_orders:
        mygs_last = mygs
        # Negative helicity reverses the toroidal field
        mygs = setup_ITER_gs(myOFT,fe_order,F0=helicity*5.3*6.2)
        if test_type == 'wall_circuit':
            from OpenFUSIONToolkit.TokaMaker.util import WallModeCircuit, eval_poloidal_field
            wall = WallModeCircuit(mygs,10)
            # The modes diagonalize the conductors' inductance: largest off-diagonal linkage relative to the diagonal
            Lmat = np.array([wall.linkage(psi) for psi in wall.psi])
            offdiag = abs(Lmat-np.diag(np.diag(Lmat))).max()/np.diag(Lmat).max()
            # Mode currents held in a vacuum solve with the coils off reproduce the modes' own flux (MA-scale
            # currents: the vacuum solve leaves an absolute flux error of about 1E-5 Wb/rad)
            x = 1.E6*np.linspace(1.0,-1.0,10)
            mygs.set_coil_currents({})
            wall.set_currents(x)
            mygs.solve(vacuum=True)
            psi_err = np.linalg.norm(mygs.get_psi(False)-np.dot(x,wall.psi))/np.linalg.norm(np.dot(x,wall.psi))
            # Cell areas against TokaMaker's area integral; poloidal field of the solved flux against its B evaluator
            area_err = abs(mygs.get_cell_geometry()[0].sum()/mygs.compute_area_integral(np.ones(mygs.np))-1.0)
            pts = np.array([[4.0,0.0],[6.2,0.5],[8.0,-1.0],[5.5,3.0]])
            _, Br, Bz = eval_poloidal_field(mygs,mygs.get_psi(False),pts)
            field = mygs.get_field_eval('B')
            B_ref = np.array([field.eval(pt) for pt in pts])
            B_err = np.hypot(Br-B_ref[:,0],Bz-B_ref[:,2]).max()/np.hypot(B_ref[:,0],B_ref[:,2]).max()
            mp_q.put([{'Tau_w': wall.tau[:5], 'LR_err': abs(wall.L/wall.R/wall.tau-1.0).max(),
                       'offdiag': offdiag, 'psi_err': psi_err, 'area_err': area_err, 'B_err': B_err}])
            oftpy_dump_cov()
            return
        if test_type.startswith('eig'):
            if test_type == 'eig_dep':
                # Deprecated interface returns 1/tau as (real, imaginary) pairs
                eig_vals, _ = mygs.eig_wall(10)
                mp_q.put([{'Tau_w': 1.0/eig_vals[:5,0]}])
            else:
                eig_vals, _ = mygs.compute_wall_modes(10)
                mp_q.put([{'Tau_w': eig_vals[:5]}])
            oftpy_dump_cov()
            return
        no_bounds = None
        if test_type == 'ifile_theta':
            # Before the solve there are no plasma bounds, so adaptive sampling (contour method only) must refuse
            no_bounds = ifile_adaptive_unsolved(mygs)
        set_ITER_constraints(mygs)
        try:
            EQ_obj, nl_its = solve_ITER_eq(mygs)
        except ValueError:
            mp_q.put(None)
            return
        if test_type == 'trace_open':
            mp_q.put([trace_open_checks(mygs)])
            oftpy_dump_cov()
            return
        if test_type == 'stab_inertia':
            # Normal-displacement plasma inertia, with the flux constraint (default with inertia) and without it:
            # at a realistic ITER density (DT at 1E20 m^-3) the wall-limited spectrum matches the massless one
            # with the same constraint, while an unphysically large density slows the vertical mode
            with warnings.catch_warnings(record=True) as warn_list:
                warnings.simplefilter('always')
                gamma_real, vec_real = mygs.compute_linear_stability(1.E2,5,False,mass_density=4.2E-7)
                gamma_uncon, _ = mygs.compute_linear_stability(1.E2,5,False,mass_density=4.2E-7,flux_constraint=False)
                gamma_massless, vec_massless = mygs.compute_linear_stability(1.E2,5,False,flux_constraint=True)
                gamma_ib, vec_ib = mygs.compute_linear_stability(1.E2,5,True,flux_constraint=True)
                gamma_heavy, _ = mygs.compute_linear_stability(1.E2,5,False,mass_density=1.E2)
                # Default bounding-flux terms with inertia
                gamma_ib_rho, _ = mygs.compute_linear_stability(1.E2,5,True,mass_density=4.2E-7)
                n_warn_uniform = len(warn_list)
                # Density peaked on axis: profiles are allowed, but with a warning
                gamma_prof, _ = mygs.compute_linear_stability(1.E2,3,False,
                                                              mass_density=np.array([[0.0,2.E3],[0.5,1.E3],[1.0,1.E2]]))
                prof_warnings = [str(entry.message) for entry in warn_list[n_warn_uniform:]]
                # `damping_scale` is deprecated: the warning comes before the (invalid) inputs are checked, and must
                # point to this file, since Python hides deprecation warnings that point to a library
                damp_warnings = []
                for obj in (mygs, mygs.copy_eq()):
                    del warn_list[:]
                    try:
                        obj.compute_linear_stability(np.inf,damping_scale=1.0)
                    except ValueError:
                        damp_warnings.append([(entry.category is DeprecationWarning) and ('damping_scale' in str(entry.message))
                                              and (os.path.basename(entry.filename) == os.path.basename(__file__))
                                              for entry in warn_list])
            # Net change in the plasma-averaged flux relative to its absolute value, for the constrained modes
            # of the inertia (eig_wrapper_inertia) and massless (eig_wrapper) paths
            flux_net = max(_flux_net_fraction(mygs,vecs).max() for vecs in (vec_real,vec_massless,vec_ib))
            # Invalid inputs (non-finite values, bad profile shape, order, range or density) are rejected before the solve
            bad_inputs = 0
            for kwargs in ({'mass_density': np.nan}, {'mass_density': np.array([[0.0,1.0],[1.0,np.inf]])},
                           {'mass_density': np.array([[0.0,1.0],[np.nan,1.0]])},
                           {'mass_density': np.array([[0.0,1.0],[1.2,1.0]])}, {'mass_density': 1.0, 'grad_floor': np.inf},
                           {'mass_density': np.array([0.0,1.0])}, {'mass_density': np.array([[1.0,1.0],[0.0,1.0]])},
                           {'mass_density': -1.0}, {'omega': np.inf}):
                kwargs = {'omega': 1.E2, **kwargs}
                try:
                    mygs.compute_linear_stability(nmodes=2,include_bounds=False,**kwargs)
                except ValueError:
                    bad_inputs += 1
            # The constraint cannot be applied without a plasma
            vac_eq = mygs.vac_solve()
            vac_errors = 0
            for kwargs in ({'flux_constraint': True}, {'mass_density': 4.2E-7}):
                try:
                    vac_eq.compute_linear_stability(1.E2,2,False,**kwargs)
                except Exception as err:
                    vac_errors += ('requires a plasma' in str(err))
            mp_q.put([{'gamma': gamma_real.real, 'gamma_unconstrained': gamma_uncon.real, 'gamma_ib': gamma_ib,
                       'gamma_heavy': gamma_heavy.real[:1], 'heavy_freq': abs(gamma_heavy.imag[1:3]),
                       'gamma_prof': gamma_prof.real[:1],
                       'ib_diff': abs(gamma_ib_rho-gamma_ib).max()/abs(gamma_ib).max(),
                       'massless_diff': abs(gamma_massless-gamma_real.real).max()/abs(gamma_massless).max(),
                       'complex': np.iscomplexobj(gamma_real) and np.iscomplexobj(gamma_heavy),
                       'n_warn_uniform': n_warn_uniform, 'prof_warnings': prof_warnings,
                       'damp_warnings': damp_warnings, 'flux_net': flux_net,
                       'bad_inputs': bad_inputs, 'vac_errors': vac_errors}])
            oftpy_dump_cov()
            return
        if test_type.startswith('stab'):
            if test_type == 'stab_dep':
                eig_vals, eig_modes = mygs.eig_td(-1.E2,10,False)
                growth_rates = -eig_vals[:,0]
            else:
                growth_rates, eig_modes = mygs.compute_linear_stability(1.E2,10,False)
            # Seed a brief nonlinear evolution with 1% of the unstable (vertical) mode, with its sign fixed by the
            # largest mode amplitude above the magnetic axis
            _, Z0 = mygs.o_point
            psi0 = mygs.get_psi(False)
            upper = mygs.r[:,1] > Z0
            eig_sign = eig_modes[0,upper][abs(eig_modes[0,upper]).argmax()]
            psi_ic = psi0-0.01*eig_modes[0,:]*(mygs.psi_bounds[1]-mygs.psi_bounds[0])/eig_sign
            mygs.set_psi(psi_ic)
            mygs.set_saddles(None)
            mygs.set_isoflux(None)
            # Ten steps per e-folding time of the instability, run for one e-folding time
            dt = 0.1/abs(growth_rates[0])
            mygs.setup_td(dt,1.E-13,1.E-11)
            sim_time = 0.0
            for i in range(10):
                sim_time, _, _, _, _ = mygs.step_td(sim_time,dt)
            psi1 = mygs.get_psi(False)
            mp_q.put([{'gamma': growth_rates[:5], 'nl_change': np.linalg.norm(psi1-psi0)}])
            oftpy_dump_cov()
            return
        if test_type == 'ifile_theta':
            info = ITER_ifile_theta(mygs)
            info['adapt_no_bounds'] = no_bounds
            mp_q.put([info])
            oftpy_dump_cov()
            return
        mygs.save_eqdsk('test.eqdsk',lcfs_pressure=6.E4)
        if test_type == 'io':
            # A reloaded equilibrium must already be converged (one nonlinear iteration)
            EQ_obj.save_TokaMaker('test_eq.h5')
            mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
            mygs.replace_eq(source_file='test_eq.h5')
            EQ_obj = mygs.copy_eq()
            _, nl_its = mygs.solve(return_its=True)
        eq_info = EQ_obj.get_stats(li_normalization='ITER')
        Lmat = mygs.get_coil_Lmat()
        eq_info['LCS1'] = Lmat[mygs.coil_sets['CS1U']['id'],mygs.coil_sets['CS1U']['id']]
        eq_info['MCS1_plasma'] = Lmat[mygs.coil_sets['CS1U']['id'],-1]
        eq_info['Lplasma'] = Lmat[-1,-1]
        eq_info['nl_its'] = nl_its
        fsa = EQ_obj.get_fsa(psi=np.r_[0.25, 0.5, 0.9])
        for key in ('q', 'F', 'dV/dPsi', '<|grad psi|>', '<|grad psi|^2>', '<Bp^2>',
                    '<1/B^2>', 'R_min', 'R_max', 'Z_min', 'Z_max', 'R_at_Zmin', 'R_at_Zmax'):
            eq_info['fsa_' + key] = fsa[key].tolist()
    # Deleting the previous object exercises TokaMaker cleanup while another instance is live
    if mygs_last is not None:
        del mygs_last
    mygs.save_eqdsk('tokamaker.eqdsk',nr=64,nz=64,lcfs_pad=0.001)
    mygs.save_ifile('tokamaker.ifile',npsi=64,ntheta=64,lcfs_pad=0.001)
    mygs.save_ifile('tokamaker_ext.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,profile_derivs=True,psi_bounds=True)
    eq_info.update(ifile_errors(mygs,'tokamaker_ext.ifile'))
    mygs.save_ifile('tokamaker_axis.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,axis_pack=1.E-4)
    eq_info['ifile_psi_err_axis'] = ifile_errors(mygs,'tokamaker_axis.ifile')['ifile_psi_err']
    mp_q.put([eq_info])
    oftpy_dump_cov()


def region_boundary_distance(mygs,pt):
    # Distance from a point to the nearest edge of the plasma region (region 1) boundary
    edges = {}
    for cell in range(mygs.lc.shape[0]):
        for i in range(3):
            edge = tuple(sorted((mygs.lc[cell,i],mygs.lc[cell,(i+1)%3])))
            edges.setdefault(edge,[]).append(mygs.reg[cell] == 1)
    dmin = 1.E99
    for edge, in_plasma in edges.items():
        if sum(in_plasma) != 1:
            continue
        a = mygs.r[edge[0],:2]
        b = mygs.r[edge[1],:2]
        frac = np.clip(np.dot(pt-a,b-a)/np.dot(b-a,b-a),0.0,1.0)
        dmin = min(dmin,np.linalg.norm(pt-(a+frac*(b-a))))
    return dmin


def trace_open_checks(mygs):
    # Open field lines outside the LCFS traced to the boundary of the plasma region (see test_ITER_trace_open)
    results = {}
    psi_eval = mygs.get_field_eval('PSI')
    B_eval = mygs.get_field_eval('B')
    psi_lcfs, psi_axis = mygs.psi_bounds
    psi_target = psi_axis + 1.03*(psi_lcfs-psi_axis)
    pts_f, l_f, err_f, info_f = mygs.trace_open_surf(psi=1.03,direction='forward',full_output=True)
    pts_b, l_b, err_b = mygs.trace_open_surf(psi=1.03,direction='backward')
    pts, l_par, err = mygs.trace_open_surf(psi=1.03,direction='both')
    results['success'] = bool(err_f == 0 and err_b == 0 and err == 0)
    # Start on the outboard midplane on the requested surface, with the flux constant along the field line
    results['start_err'] = [abs(pts_f[0,1]-mygs.o_point[1]), abs(psi_eval.eval(pts_f[0])[0]-psi_target)/abs(psi_axis-psi_lcfs),
                            np.linalg.norm(info_f['pt']-pts_f[0]), abs(info_f['psi']-1.03)]
    results['outboard'] = bool(pts_f[0,0] > mygs.o_point[0])
    results['psi_spread'] = max(abs(psi_eval.eval(pt)[0]-psi_target) for pt in pts)/abs(psi_axis-psi_lcfs)
    # Both ends lie on the boundary of the plasma region
    results['end_dist'] = [region_boundary_distance(mygs,pts[0]), region_boundary_distance(mygs,pts[-1])]
    # "both" joins the backward and forward traces at the starting point, with the length along the field line
    # increasing from the backward end to the forward end and zero at the starting point
    results['both_consistent'] = bool(np.array_equal(pts,np.vstack((pts_b[:0:-1],pts_f)))
                                      and np.array_equal(l_par,np.r_[l_b[:0:-1],l_f]))
    results['l_par_monotonic'] = bool(np.all(np.diff(l_par) > 0.0) and l_f[0] == 0.0 and l_b[0] == 0.0)
    # Length along the field line agrees with dL = |B|/|B_p| dl_pol integrated along the traced points
    B_mid = np.array([B_eval.eval((pts[i]+pts[i+1])/2.0) for i in range(pts.shape[0]-1)])
    dl_pol = np.linalg.norm(np.diff(pts,axis=0),axis=1)
    l_par_pts = np.sum(np.linalg.norm(B_mid,axis=1)/np.sqrt(B_mid[:,0]**2+B_mid[:,2]**2)*dl_pol)
    results['l_par_err'] = abs(l_par_pts-(l_par[-1]-l_par[0]))/(l_par[-1]-l_par[0])
    # Starting from the same point given as [R,Z] traces the same field line and returns its flux
    pts_pt, l_pt, _, info_pt = mygs.trace_open_surf(pt=pts_f[0],direction='forward',full_output=True)
    results['pt_consistent'] = bool(np.array_equal(pts_pt,pts_f) and np.array_equal(l_pt,l_f)
                                    and np.array_equal(info_pt['pt'],pts_f[0]) and abs(info_pt['psi']-1.03) < 1.E-8)
    results['ends'] = [pts[0,0], pts[0,1], pts[-1,0], pts[-1,1]]
    results['L_par'] = [l_par[0], l_par[-1]]
    # Poloidal arc length of the backward and forward traces
    results['l_pol'] = [-np.sum(np.linalg.norm(np.diff(pts_b,axis=0),axis=1)),
                        np.sum(np.linalg.norm(np.diff(pts_f,axis=0),axis=1))]
    # Traces reaching the maximum number of steps return the partial trace, flagged by its number of steps
    pts_m, l_m, err_m = mygs.trace_open_surf(psi=1.03,direction='backward',maxsteps=100)
    pts_mb, _, err_mb = mygs.trace_open_surf(psi=1.03,direction='both',maxsteps=100)
    results['maxsteps'] = bool(pts_b.shape[0] > 101 and err_m == 100 and pts_m.shape == (101,2) and l_m.shape == (101,)
                               and np.array_equal(pts_m,pts_b[:101]) and np.array_equal(l_m,l_b[:101])
                               and err_mb >= 100 and err_mb == pts_mb.shape[0]-1)
    # Invalid starting locations return negative error flags
    errors = []
    for kwargs, err_exp in (({'pt': mygs.o_point+[0.5,0.0]}, -6), # Inside the LCFS
                            ({'pt': [1.0,0.0]}, -5), # Outside the plasma region
                            ({'psi': 1.2}, -7)): # Beyond the wall on the outboard midplane
        pts_e, l_e, err_e = mygs.trace_open_surf(**kwargs)
        errors.append(pts_e is None and l_e is None and err_e == err_exp)
    # Invalid arguments and tracer type raise an exception
    def raises_value_error(**kwargs):
        try:
            mygs.trace_open_surf(**kwargs)
        except ValueError:
            return True
        return False
    errors.append(raises_value_error(psi=0.9)) # Inside the LCFS
    errors.append(raises_value_error(pt=[-1.0,0.0])) # Negative R
    errors.append(raises_value_error(psi=1.03,maxsteps=99)) # Too few steps
    mygs.settings.trace_type = 1
    mygs.update_settings()
    errors.append(raises_value_error(psi=1.03)) # LSODE tracer
    mygs.settings.trace_type = 3
    mygs.update_settings()
    # With zero flux the plasma bounds are equal (finite) and not usable: "psi" raises an exception, the flux of a
    # "pt" start is undefined, and the trace stalls as there is no poloidal field
    mygs.set_psi(np.zeros_like(mygs.get_psi(False)),update_bounds=True)
    errors.append(mygs.psi_bounds[0] == mygs.psi_bounds[1])
    errors.append(raises_value_error(psi=1.03))
    pts_e, _, err_e, info_e = mygs.trace_open_surf(pt=pts_f[0],full_output=True)
    errors.append(pts_e is None and err_e == -3 and info_e['psi'] is None)
    results['errors'] = errors
    return results


def ifile_adaptive_unsolved(mygs):
    """save_ifile(theta_sampling='adaptive') on an equilibrium without plasma bounds (not solved): 'ok' if it raises the
    contour-method error and writes no file, else what happened"""
    if os.path.exists('ifile_nobounds.ifile'):
        os.remove('ifile_nobounds.ifile')
    try:
        mygs.save_ifile('ifile_nobounds.ifile',npsi=16,ntheta=33,theta_sampling='adaptive')
        result = 'no error'
    except Exception as e:
        result = '{0}: {1}'.format(type(e).__name__,e)
        if ("theta_sampling='adaptive' requires the contour method" in str(e)) and (not os.path.exists('ifile_nobounds.ifile')):
            result = 'ok'
    return result


def ITER_ifile_theta(mygs):
    """i-files with uniform and adaptive poloidal angles and explicit radial nodes, and their checks"""
    from OpenFUSIONToolkit.TokaMaker.util import read_ifile
    info = {}
    def same_bytes(file1,file2):
        with open(file1,'rb') as fid1, open(file2,'rb') as fid2:
            return fid1.read() == fid2.read()
    # The default is uniform angles: same bytes as explicit 'uniform', which ignores the adaptive weight
    mygs.save_ifile('ifile_default.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True)
    mygs.save_ifile('ifile_uniform.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,theta_sampling='uniform')
    mygs.save_ifile('ifile_uniform2.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,
                    theta_sampling='uniform',adaptive_weight=2.0)
    info['default_is_uniform'] = same_bytes('ifile_default.ifile','ifile_uniform.ifile')
    info['uniform_same_bytes'] = same_bytes('ifile_uniform.ifile','ifile_uniform2.ifile')
    _, diverted = mygs.get_xpoints()
    info['diverted'] = bool(diverted)
    # q recomputed from the file geometry, uniform in the file label, against the file q
    ifile_u = read_ifile('ifile_uniform.ifile')
    R0, Z0 = ifile_u['R'][0,0], ifile_u['Z'][0,0]
    qrel_u = np.abs(ifile_q_geom(mygs,ifile_u)/ifile_u['q'][1:]-1.0)
    xn = (ifile_u['psi'][1:]-ifile_u['psi_bounds'][0])/(ifile_u['psi_bounds'][1]-ifile_u['psi_bounds'][0])
    info['qgeom_err_uniform_edge'] = qrel_u[-1]
    # Adaptive sampling: polar angles set on the outermost surface (no X-point information), the same on every surface
    mygs.save_ifile('ifile_adapt.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,theta_sampling='adaptive')
    ifile_a = read_ifile('ifile_adapt.ifile')
    info['adapt_psi_err'] = ifile_errors(mygs,'ifile_adapt.ifile')['ifile_psi_err']
    theta_a = np.mod(np.arctan2(ifile_a['Z'][1:,:-1]-Z0,ifile_a['R'][1:,:-1]-R0),2.0*np.pi)
    info['adapt_theta0'] = np.max(np.abs(np.arctan2(ifile_a['Z'][1:,0]-Z0,ifile_a['R'][1:,0]-R0)))
    theta_a[:,0] = 0.0
    info['adapt_theta_shared'] = np.max(np.abs(theta_a-theta_a[-1:,:]))
    info['adapt_theta_monotone'] = bool(np.all(np.diff(theta_a,axis=1) > 0.0))
    info['adapt_periodic'] = bool(np.array_equal(ifile_a['R'][:,0],ifile_a['R'][:,-1]) and np.array_equal(ifile_a['Z'][:,0],ifile_a['Z'][:,-1]))
    info['adapt_same_profiles'] = bool(all(np.array_equal(ifile_u[key],ifile_a[key]) for key in ('psi','f','p','ffp','pp','psi_bounds')))
    info['adapt_q_diff'] = np.max(np.abs(ifile_a['q']-ifile_u['q'])/np.abs(ifile_u['q']))
    dtheta = np.diff(np.r_[theta_a[-1],2.0*np.pi])
    info['adapt_dtheta_ratio'] = np.max(dtheta)/np.min(dtheta)
    qrel_a = np.abs(ifile_q_geom(mygs,ifile_a)/ifile_a['q'][1:]-1.0)
    info['qgeom_err_adapt_core'] = np.max(qrel_a[xn <= 0.9])
    info['qgeom_err_adapt_edge'] = qrel_a[-1]
    # Spacing floor of adaptive sampling at extreme settings (last surface 1E-6 from the separatrix, c = 10, ntheta 4097;
    # the rule alone gives about 0.003 of the uniform spacing here): no spacing below 0.005 of uniform, finite points on their surfaces
    mygs.save_ifile('ifile_adapt_floor.ifile',ntheta=4097,psi_nodes=[0.0,0.5,0.9,0.99,0.999,0.9999,0.99999,0.999999],psi_bounds=True,
                    profile_derivs=True,theta_sampling='adaptive',adaptive_weight=10.0)
    ifile_f = read_ifile('ifile_adapt_floor.ifile')
    theta_f = np.mod(np.arctan2(ifile_f['Z'][-1,:-1]-Z0,ifile_f['R'][-1,:-1]-R0),2.0*np.pi)
    theta_f[0] = 0.0
    info['adapt_floor_dtheta_min'] = np.min(np.diff(np.r_[theta_f,2.0*np.pi]))/(2.0*np.pi/4096)
    info['adapt_floor_finite'] = bool(np.all(np.isfinite(ifile_f['R'])) and np.all(np.isfinite(ifile_f['Z'])))
    info['adapt_floor_psi_err'] = ifile_errors(mygs,'ifile_adapt_floor.ifile')['ifile_psi_err']
    # Explicit radial nodes are honored (and override npsi, lcfs_pad, pack_lcfs, axis_pack)
    nodes = np.r_[0.0, np.logspace(-4,-1,7), np.linspace(0.2,0.9,8), 1.0-np.logspace(-1.5,-3,6)]
    mygs.save_ifile('ifile_nodes.ifile',npsi=17,lcfs_pad=0.05,pack_lcfs=False,axis_pack=1.E-3,ntheta=65,psi_bounds=True,profile_derivs=True,
                    psi_nodes=nodes)
    ifile_n = read_ifile('ifile_nodes.ifile')
    xn = (ifile_n['psi']-ifile_n['psi_bounds'][0])/(ifile_n['psi_bounds'][1]-ifile_n['psi_bounds'][0])
    info['nodes_npsi'] = int(ifile_n['npsi'])
    info['nodes_err'] = np.max(np.abs(xn-nodes))
    info['nodes_psi_err'] = ifile_errors(mygs,'ifile_nodes.ifile')['ifile_psi_err']
    # Invalid input is rejected with the error of the check it fails, and no file is written. Arguments checked in Python
    # raise ValueError (the removed options 'auto' and 'xpoint' included); the adaptive weight is checked by the Fortran
    # writer, whose message comes back as Exception.
    # Each case is a separate check (own message), so a crash, a tracing failure or a ctypes error does not pass.
    info['bad_input'] = []
    for kwargs, err_type, err_text in (
            ({'theta_sampling': 'polar'}, ValueError, "theta_sampling must be 'uniform' or 'adaptive'"),
            ({'theta_sampling': 'auto'}, ValueError, "theta_sampling must be 'uniform' or 'adaptive'"),
            ({'theta_sampling': 'xpoint'}, ValueError, "theta_sampling must be 'uniform' or 'adaptive'"),
            ({'psi_nodes': [0.0, 0.5]}, ValueError, 'at least 3 values'),
            ({'psi_nodes': [0.1, 0.5, 0.9]}, ValueError, 'psi_nodes[0] must be 0'),
            ({'psi_nodes': [0.0, 0.5, 0.5, 0.9]}, ValueError, 'strictly increasing'),
            ({'psi_nodes': [0.0, 0.5, 1.0]}, ValueError, 'inside the LCFS'),
            ({'theta_sampling': 'adaptive', 'adaptive_weight': -1.0}, Exception, 'adapt_wt')):
        if os.path.exists('ifile_bad.ifile'):
            os.remove('ifile_bad.ifile')
        try:
            mygs.save_ifile('ifile_bad.ifile',npsi=16,ntheta=33,**kwargs)
            result = 'no error'
        except Exception as e:
            result = '{0}: {1}'.format(type(e).__name__,e)
            if (type(e) is err_type) and (err_text in str(e)) and (not os.path.exists('ifile_bad.ifile')):
                result = 'ok'
        info['bad_input'].append('{0} -> {1}'.format(kwargs,result))
    return info


def ITER_eq_dict_helicity(helicity):
    eq_dict = ITER_eq_dict.copy()
    eq_dict['tflux'] *= helicity
    eq_dict['dflux'] *= helicity
    eq_dict['q_0'] *= helicity
    eq_dict['q_95'] *= helicity
    # `q` and `F` follow the sign of F0; the other `fsa_*` entries do not. The copy is shallow, so
    # rebind these lists rather than scaling them in place.
    eq_dict['fsa_q'] = [val*helicity for val in eq_dict['fsa_q']]
    eq_dict['fsa_F'] = [val*helicity for val in eq_dict['fsa_F']]
    return eq_dict


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_eig(order):
    '''L/R decay times of the slowest ITER vacuum vessel eddy-current modes from the current and deprecated
    wall-mode interfaces, against reference values'''
    exp_dict = {
        'Tau_w': [6.619977E-01, 3.479492E-01, 2.554444E-01, 1.910381E-01, 1.782464E-01]
    }
    results = mp_run(run_ITER_case,(1.0,(order,),'eig',1.0))
    assert validate_dict(results,exp_dict)
    results = mp_run(run_ITER_case,(1.0,(order,),'eig_dep',1.0))
    assert validate_dict(results,exp_dict)


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_wall_circuit(order):
    '''Lumped circuit of the ITER vacuum vessel from its wall modes (WallModeCircuit): mode time constants against
    the wall-mode reference values, diagonal mode inductance, L = tau R, and mode currents held in a vacuum solve;
    also the cell geometry and poloidal-field evaluation helpers'''
    exp_dict = {
        'Tau_w': [6.619977E-01, 3.479492E-01, 2.554444E-01, 1.910381E-01, 1.782464E-01]
    }
    results = mp_run(run_ITER_case,(1.0,(order,),'wall_circuit',1.0))
    assert validate_dict(results,exp_dict)
    assert results[0]['LR_err'] < 1.E-10
    assert results[0]['offdiag'] < 1.E-3
    assert results[0]['psi_err'] < 1.E-4
    assert results[0]['area_err'] < 1.E-10
    assert results[0]['B_err'] < 1.E-6


def run_ITER_vacuum_targets(mp_q):
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs)
    try:
        solve_ITER_eq(mygs)
    except ValueError:
        mp_q.put(None)
        return
    # Hold the coil currents of the reference equilibrium (with no plasma, shape targets are met by zero currents)
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    scales = (mygs.ffp_scale, mygs.p_scale)
    psi_vac = {}
    for name, targets in (('none', {}), ('Ip', {'Ip': 15.6E6}), ('Ip_pax', {'Ip': 15.6E6, 'pax': 6.2E5}),
                          ('Ip_Dflux', {'Ip': 15.6E6, 'Dflux': -1.0}), ('Ip_estore', {'Ip': 15.6E6, 'estore': 3.E8})):
        mygs.set_targets(**targets)
        try:
            mygs.solve(vacuum=True)
        except ValueError:
            mp_q.put(None)
            return
        psi_vac[name] = mygs.get_psi(False)
        # Scale factors are only set by plasma targets
        if (mygs.ffp_scale, mygs.p_scale) != scales:
            mp_q.put(None)
            return
    psi_ref = psi_vac.pop('none')
    mp_q.put([{name: np.linalg.norm(psi-psi_ref)/np.linalg.norm(psi_ref) for name, psi in psi_vac.items()}])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_vacuum_targets():
    '''Vacuum solves (`solve(vacuum=True)`) with the coil currents of the ITER reference equilibrium and plasma
    current, axis pressure, diamagnetic flux, or stored energy targets set; plasma targets do not apply without
    plasma, so each must solve, leave the scale factors unchanged, and give the flux of the solve with no global
    targets (to the nonlinear tolerance: each solve starts from the previous one)'''
    results = mp_run(run_ITER_vacuum_targets,())
    assert results is not None, "FAILED: error in solve!"
    for name, psi_err in results[0].items():
        assert psi_err < 1.E-5, name


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_stability(order):
    '''Linearized axisymmetric stability of the ITER equilibrium with the vessel (current and deprecated
    interfaces), then a short time-dependent run seeded with the unstable vertical mode; growth rates and the
    nonlinear flux change are compared to reference values'''
    exp_dict = {
        'gamma': [12.3620, -1.83981, -3.41613, -5.12470, -6.53393],
        'nl_change': [18.421737542246518, 27.49498837155886][order-2]
    }
    results = mp_run(run_ITER_case,(1.0,(order,),'stab',1.0),timeout=90)
    assert validate_dict(results,exp_dict)
    results = mp_run(run_ITER_case,(1.0,(order,),'stab_dep',1.0),timeout=90)
    assert validate_dict(results,exp_dict)


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_stability_inertia(order):
    '''Linearized axisymmetric stability of the ITER equilibrium with plasma inertia from motion normal to the
    flux surfaces and the plasma-averaged flux constraint: a realistic density with and without the constraint,
    the massless system with the constraint (with and without the bounding-flux terms), a large uniform density
    (with an oscillating pair), and a density profile peaked on axis, which must give a warning. Also checks the flux
    constraint on the eigenvectors, that the deprecated `damping_scale` gives a warning, and that invalid inputs and a
    constraint without a plasma are rejected. The heavy cases are regression values (the oscillation frequency differs
    by 2% between orders 2 and 3)'''
    exp_dict = {
        'gamma': [12.352, -1.3082, -3.2102, -5.1198, -5.6185],
        'gamma_unconstrained': [12.3620, -1.83981, -3.41613, -5.12470, -6.53393],
        'gamma_ib': [11.815, -1.3330, -3.5173, -5.1190, -5.6323],
        'gamma_heavy': [9.465],
        'gamma_prof': [6.339]
    }
    if order == 2:
        exp_dict['heavy_freq'] = [29.326, 29.326]
    else:
        exp_dict['heavy_freq'] = [28.677, 28.677]
    results = mp_run(run_ITER_case,(1.0,(order,),'stab_inertia',1.0),timeout=90)
    assert validate_dict(results,exp_dict)
    assert results[0]['complex']
    assert results[0]['massless_diff'] < 1.E-4
    assert results[0]['n_warn_uniform'] == 0
    assert len(results[0]['prof_warnings']) == 1
    assert 'density profile is experimental' in results[0]['prof_warnings'][0]
    assert results[0]['damp_warnings'] == [[True], [True]]
    assert results[0]['flux_net'] < 1.E-2
    assert results[0]['ib_diff'] < 1.E-4
    assert results[0]['bad_inputs'] == 9
    assert results[0]['vac_errors'] == 2


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
@pytest.mark.parametrize("helicity", (1.0,-1.0))
def test_ITER_eq(order,helicity):
    '''Free-boundary ITER H-mode equilibrium with shape, X-point, and coil regularization targets, for both
    toroidal field directions: global and flux-surface quantities, coil inductances, and the written gEQDSK and
    i-file are compared to reference values. The optional i-file records (FF', P', psi bounds) and axis packing
    are checked against the equilibrium itself'''
    from OpenFUSIONToolkit.TokaMaker.util import read_ifile
    eq_dict = ITER_eq_dict_helicity(helicity)
    eq_dict['l_i_std'] = 1.1532768229095525 # Both l_i forms are always returned
    eq_dict['l_i_iter'] = eq_dict['l_i']
    results = mp_run(run_ITER_case,(1.0,(order,),'',helicity))
    assert validate_dict(results,eq_dict)
    assert validate_eqdsk('tokamaker.eqdsk','ITER_test.eqdsk',helicity)
    # The native file is COCOS 7. Read in that convention, and after conversion to indices that differ from it
    # in each sign of Table I of Sauter and Medvedev (2013) and in the 2 pi factor, the q column has the sign
    # sigma_rhotp*sign(Ip*B0), the traced q has the sign of the q column and the enclosed current has the sign
    # of Ip; converting back to COCOS 7 restores the native data exactly where only signs change
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq7 = read_geqdsk(os.path.join(test_dir,'tokamaker.eqdsk'),cocos=7)
    sigma_rhotp = {7: 1, 1: 1, 2: 1, 3: -1, 8: 1, 17: 1} # Table I
    for cocos in (7,1,2,3,8,17):
        eq = eq7 if cocos == 7 else eq7.cocosify(cocos,copy=True)
        assert np.all(np.sign(eq._raw['QPSI']) == sigma_rhotp[cocos]
                      *np.sign(eq._raw['CURRENT']*eq._raw['BCENTR'])), cocos
        assert np.all(np.sign(eq.q_profile[1:-1]) == np.sign(eq._raw['QPSI'][0])), cocos
        assert np.sign(eq.averages['ip'][-1]) == np.sign(eq._raw['CURRENT']), cocos
        if cocos < 10:
            eq_rt = eq.cocosify(7,copy=True)
            for key in ('SIMAG','SIBRY','PSIRZ','PPRIME','FFPRIM','FPOL','BCENTR','CURRENT','QPSI'):
                assert np.array_equal(eq_rt._raw[key],eq7._raw[key]), (cocos,key)
    assert validate_ifile('tokamaker.ifile','ITER_test.ifile',helicity)
    # Optional records are written only on request and leave the others unchanged
    ifile = read_ifile(os.path.join(test_dir,'tokamaker.ifile'))
    ifile_ext = read_ifile(os.path.join(test_dir,'tokamaker_ext.ifile'))
    assert ('ffp' not in ifile) and ('psi_bounds' not in ifile)
    assert all(np.array_equal(ifile[key],ifile_ext[key]) for key in ifile)
    # Records after the known ones are ignored (here a repeat of the last, 2-value record)
    with open(os.path.join(test_dir,'tokamaker_ext.ifile'),'rb') as fid:
        content = fid.read()
    with open(os.path.join(test_dir,'tokamaker_trail.ifile'),'wb') as fid:
        fid.write(content + content[-24:])
    ifile_trail = read_ifile(os.path.join(test_dir,'tokamaker_trail.ifile'))
    assert all(np.array_equal(ifile_ext[key],ifile_trail[key]) for key in ifile_ext)
    # i-file points lie on their flux surfaces; FF', P' and psi bounds match the equilibrium
    assert results[0]['ifile_psi_err'] < 1.E-10
    assert results[0]['ifile_ffp_err'] < 1.E-10
    assert results[0]['ifile_pp_err'] < 1.E-10
    assert results[0]['ifile_bounds_err'] < 1.E-12
    # Axis zone: first surface at axis_pack, spacing growing smoothly into the LCFS-packed points
    ifile_axis = read_ifile(os.path.join(test_dir,'tokamaker_axis.ifile'))
    x = (ifile_axis['psi']-ifile_axis['psi_bounds'][0])/(ifile_axis['psi_bounds'][1]-ifile_axis['psi_bounds'][0])
    dx = np.diff(x)
    assert abs(x[1]-1.E-4) < 1.E-10
    assert np.all(dx > 0) and np.max(dx[1:]/dx[:-1]) < 1.7
    assert results[0]['ifile_psi_err_axis'] < 1.E-10


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_ifile_theta(order):
    '''i-file poloidal sampling and explicit radial nodes on the ITER equilibrium: the default writes the same bytes as
    'uniform', which ignores the adaptive weight; adaptive points lie on their flux surfaces at angles shared by all
    surfaces (monotone, periodic end point repeated), with the same flux grid, profiles and q as uniform sampling; q
    recomputed from the file geometry (uniform in the file label) agrees with the file q, better than uniform angles at
    the outermost surface; adaptive sampling keeps its spacing floor at extreme settings; explicit radial nodes are
    honored; invalid input (including the removed options 'auto' and 'xpoint') is rejected; adaptive sampling without
    plasma bounds (before the solve) fails with the contour-method error and writes no file'''
    results = mp_run(run_ITER_case,(1.0,(order,),'ifile_theta',1.0))
    assert results is not None
    info = results[0]
    assert info['default_is_uniform']
    assert info['uniform_same_bytes']
    assert info['diverted']
    assert info['adapt_psi_err'] < 1.E-10
    assert info['adapt_theta0'] < 1.E-12
    assert info['adapt_theta_shared'] < 1.E-9
    assert info['adapt_theta_monotone'] and info['adapt_periodic']
    assert info['adapt_same_profiles']
    assert info['adapt_q_diff'] < 1.E-12
    assert info['adapt_dtheta_ratio'] > ADAPT_DTHETA_RATIO_MIN
    assert info['qgeom_err_adapt_core'] < QGEOM_CORE_TOL
    assert info['qgeom_err_adapt_edge'] < ADAPT_QGEOM_EDGE_TOL
    assert info['qgeom_err_adapt_edge'] < 0.1*info['qgeom_err_uniform_edge']
    assert info['nodes_npsi'] == 22
    assert info['nodes_err'] < 1.E-12
    assert info['nodes_psi_err'] < 1.E-10
    assert all(case.endswith('-> ok') for case in info['bad_input']), info['bad_input']
    assert info['adapt_no_bounds'] == 'ok', info['adapt_no_bounds']
    assert info['adapt_floor_finite']
    assert info['adapt_floor_dtheta_min'] > 0.005*(1.0-1.E-6)
    assert info['adapt_floor_psi_err'] < 1.E-10


def test_ifile_psi_nodes_geometric():
    '''Radial node helper for save_ifile(psi_nodes=...): node count, endpoints, strictly increasing, linear core ending
    at psi_break, constant ratio of 1-psi in the geometric part, continuous spacing at the break by default, explicit
    ncore honored, invalid input rejected'''
    from OpenFUSIONToolkit.TokaMaker.util import ifile_psi_nodes_geometric
    for npsi, psi_break, pad in ((513,0.9,1.E-4), (129,0.9,1.E-4), (65,0.8,1.E-3)):
        x = ifile_psi_nodes_geometric(npsi,psi_break=psi_break,pad=pad)
        assert len(x) == npsi
        assert x[0] == 0.0
        assert abs((1.0-x[-1])/pad-1.0) < 1.E-10
        assert np.all(np.diff(x) > 0.0)
        ncore = np.flatnonzero(np.abs(x-psi_break) < 1.E-14)
        assert len(ncore) == 1
        ncore = ncore[0]+1
        assert np.max(np.abs(np.diff(np.diff(x[:ncore])))) < 1.E-12
        lgeo = np.diff(np.log(1.0-x[ncore-1:]))
        assert np.max(np.abs(lgeo/lgeo[0]-1.0)) < 1.E-8
        dx = np.diff(x)
        assert abs(dx[ncore-1]/dx[ncore-2]-1.0) < 0.05
    x = ifile_psi_nodes_geometric(33,ncore=10)
    assert len(x) == 33 and x[9] == 0.9
    assert len(ifile_psi_nodes_geometric(4)) == 4
    for kwargs in ({'npsi': 3}, {'npsi': 33, 'psi_break': 1.0}, {'npsi': 33, 'pad': 0.2}, {'npsi': 33, 'ncore': 32}):
        with pytest.raises(ValueError):
            ifile_psi_nodes_geometric(**kwargs)


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
@pytest.mark.parametrize("helicity", (1.0,-1.0))
def test_ITER_eq_io(order,helicity):
    '''ITER equilibrium saved to a TokaMaker file and loaded back with replace_eq: the reloaded state matches the
    reference and is already converged (one nonlinear iteration)'''
    eq_dict = ITER_eq_dict_helicity(helicity)
    eq_dict['nl_its'] = 1
    results = mp_run(run_ITER_case,(1.0,(order,),'io',helicity))
    assert validate_dict(results,eq_dict)


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_trace_open(order):
    '''Open field lines outside the LCFS of the ITER equilibrium (psi_N = 1.03 on the outboard midplane), traced
    in each direction to the boundary of the plasma region: the flux is constant along the trace, the ends lie on
    the region boundary, the end points, poloidal lengths, and lengths along the field line match reference values,
    traces reaching the maximum number of steps are returned, invalid starts return the expected error flags, and
    invalid arguments (or a tracer other than Runge-Kutta) raise ValueError'''
    exp_dict = [
        {
            'ends': [4.401986412, -3.422618892, 5.748305317, -3.456074686],
            'l_pol': [-13.4936622, 4.8878700],
            'L_par': [-133.1731739, 28.0512893]
        },
        {
            'ends': [4.401898492, -3.422820010, 5.748516979, -3.455888409],
            'l_pol': [-13.4938755, 4.8875447],
            'L_par': [-133.1951991, 28.0440953]
        }
    ][order-2]
    results = mp_run(run_ITER_case,(1.0,(order,),'trace_open',1.0))
    # The connection length is much more sensitive to small differences in the equilibrium (eg. between
    # compilers) than the end points, as the backward trace passes close to the X-point where B_p is small
    # (dL/dpsi_N ~ 2.6E3 m here)
    assert validate_dict(results,exp_dict,{'ends': 1.E-4, 'l_pol': 1.E-4, 'L_par': 1.E-3})
    result = results[0]
    assert result['success'] and result['outboard'] and result['both_consistent'] and result['pt_consistent']
    assert result['l_par_monotonic'] and result['maxsteps']
    assert all(result['errors'])
    assert result['l_par_err'] < 1.E-4
    assert max(result['start_err']) < 1.E-8
    assert result['psi_spread'] < 1.E-6
    assert max(result['end_dist']) < 1.E-8


def run_ITER_eqdsk_lcfs(fe_order,mp_q):
    '''Untruncated g-files of ITER equilibria with FF' and P' linear in psi_N and finite at the LCFS. The CS coils'
    regularization target shifts the flux so that psi_a < 0 < psi_0: psi_0 - psi_a is then rounded, and the last point
    of the flux grid, psi_0 - (psi_0 - psi_a) as the writer forms it, can land just outside the plasma (with psi_a and
    psi_0 of one sign within a factor of two, as in the reference ITER case, it is exactly psi_a). The plasma current
    is lowered in small steps until such a case is found (at most 100 solves); the first case and that case are
    written. Per written case: whether the point rounds outside, and the errors of the last FF' and P' points against
    the linear extrapolation of the two before them (relative to the largest value)'''
    from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,fe_order)
    set_ITER_constraints(mygs)
    regularization_terms = []
    for name in mygs.coil_sets:
        if name.startswith('CS'):
            regularization_terms.append(mygs.coil_reg_term({name: 1.0},target=-15.E6,weight=1.E-2))
        else:
            regularization_terms.append(mygs.coil_reg_term({name: 1.0},target=0.0,weight=1.E-2))
    regularization_terms.append(mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E2))
    mygs.set_coil_reg(reg_terms=regularization_terms)
    psi_N = np.linspace(0.0,1.0,5)
    mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': psi_N, 'y': 1.0-0.5*psi_N},
                      pp_prof={'type': 'linterp', 'x': psi_N, 'y': 1.0-0.5*psi_N})
    mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
    cases = []
    for i in range(100):
        mygs.set_targets(Ip=(15.6-0.01*i)*1.E6, pax=6.2E5)
        try:
            mygs.solve()
        except ValueError:
            mp_q.put(None)
            return
        psi_a, psi_0 = mygs.psi_bounds
        outside = bool(psi_0-(psi_0-psi_a) < psi_a)
        if (i > 0) and (not outside):
            continue
        mygs.save_eqdsk('tokamaker_lcfs.eqdsk',nr=65,nz=65,truncate_eq=False)
        gfile = read_eqdsk('tokamaker_lcfs.eqdsk')
        case = {'outside': outside, 'opposite_signs': bool(psi_a*psi_0 < 0.0), 'n_solves': i+1}
        for key in ('ffprim','pprime'):
            vals = gfile[key]
            case[key] = abs(vals[-1]-(2.0*vals[-2]-vals[-3]))/np.max(np.abs(vals))
        cases.append(case)
        if outside:
            break
    mp_q.put([cases])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_eqdsk_lcfs_point():
    '''Untruncated g-file (truncate_eq=False): the last FF' and P' points lie on the LCFS and equal the profiles there,
    including when the last point of the flux grid, formed from the axis, rounds outside the plasma (where the
    profiles are zero); the sweep must reach such a case'''
    results = mp_run(run_ITER_eqdsk_lcfs,(2,),timeout=180)
    assert results is not None
    cases = results[0]
    print(cases)
    assert all(case['opposite_signs'] for case in cases)
    assert cases[-1]['outside'], 'No plasma current in the sweep rounds the last flux-grid point outside the plasma'
    for case in cases:
        assert case['ffprim'] < 1.E-6, case
        assert case['pprime'] < 1.E-6, case


def test_ITER_concurrent():
    '''Two TokaMaker objects of different element order created in sequence in one OFT environment, with the
    first deleted while the second is live; the final equilibrium must match the reference'''
    results = mp_run(run_ITER_case,(1.0,(2,3),'',1.0))
    assert validate_dict(results,ITER_eq_dict)


def run_ITER_jfnk_case(pax_scale,mp_q):
    '''Solve the ITER equilibrium (axis pressure scaled by `pax_scale`) with the shape targets, from the same initial
    guess, with the Picard iteration (solve) and the JFNK solver (solve_jfnk), and report their differences. Then,
    from that solution, solve with the coils held fixed and a lower Ip target, which the Picard iteration does not
    converge for (vertical instability), and check the result is a converged Picard state (one iteration)'''
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs,P0_target=6.2E5*pax_scale)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        stats = mygs.get_stats()
        coils, _ = mygs.get_coil_currents()
        return stats, np.array([coils[key] for key in sorted(coils)]), mygs.get_psi(False)

    results = {}
    try:
        # Shape targets (coil currents set by the target fit), both from the same initial guess
        solve_ITER_eq(mygs)
        picard_state = get_state()
        # Plasma terms in the preconditioner must change only the convergence of the linear solves
        mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        mygs.solve_jfnk(1.E-10,1.E-9,pre_plasma=True)
        pre_psi = mygs.get_psi(False)
        mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        _, results['nl_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True)
        jfnk_state = get_state()
        results['pre_psi_err'] = abs(pre_psi-jfnk_state[2]).max()/abs(jfnk_state[2]).max()
        results['Ip'] = jfnk_state[0]['Ip']
        results['psi_err'] = abs(jfnk_state[2]-picard_state[2]).max()/abs(picard_state[2]).max()
        results['coil_err'] = abs(jfnk_state[1]-picard_state[1]).max()/abs(picard_state[1]).max()
        results['stat_err'] = max(abs(jfnk_state[0][key]/picard_state[0][key]-1.0)
                                  for key in ('Ip','beta_pol','l_i','kappa','q_95'))
        # Fixed coils (no shape targets) with a lower Ip target
        mygs.set_isoflux(None)
        mygs.set_saddles(None)
        mygs.set_targets(Ip=14.E6,pax=6.2E5*pax_scale)
        mygs.solve_jfnk(1.E-10,1.E-9)
        fixed_state = get_state()
        results['fixed_Ip'] = fixed_state[0]['Ip']
        results['fixed_coil_err'] = abs(fixed_state[1]-jfnk_state[1]).max()/abs(jfnk_state[1]).max()
        _, results['fixed_picard_its'] = mygs.solve(return_its=True)
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("pax_scale", (1.0,2.0))
def test_ITER_jfnk(pax_scale):
    '''Free-boundary ITER equilibrium with the static JFNK solver (solve_jfnk): with the shape targets it must match
    the Picard solution from the same initial guess, and with the coils held fixed it must give a converged Picard
    state. At twice the axis pressure the FF' scale is negative, where the Ip target must still be applied'''
    results = mp_run(run_ITER_jfnk_case,(pax_scale,),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['nl_its'] <= 6
    assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    assert results['psi_err'] < 1.E-7
    assert results['stat_err'] < 1.E-6
    assert results['coil_err'] < 1.E-6
    assert results['pre_psi_err'] < 1.E-8
    # Coil currents are held fixed without shape targets
    assert abs(results['fixed_Ip']/14.E6-1.0) < 1.E-8
    assert results['fixed_coil_err'] < 1.E-12
    assert results['fixed_picard_its'] == 1


def run_ITER_jfnk_iron_case(mp_q):
    '''Solve the ITER equilibrium with an iron core inside the central solenoid with the static JFNK solver
    (solve_jfnk), which sets the iron permeability from the flux in each residual evaluation, and report how far the
    result is from a converged state of the Picard iteration (solve), with the permeability left by solve_jfnk and
    after a relaxed permeability update (update_mu)'''
    try:
        create_ITER_mesh(1.0,filename='ITER_iron_mesh.h5',iron_core=True)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2,mesh_file='ITER_iron_mesh.h5')
    set_ITER_constraints(mygs)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        coils, _ = mygs.get_coil_currents()
        return mygs.get_psi(False), np.array([coils[key] for key in sorted(coils)])

    results = {}
    try:
        # Initial guess: Picard solution without iron (unit permeability) and one relaxed permeability update
        solve_ITER_eq(mygs)
        mygs.update_mu()
        _, results['nl_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True)
        results['Ip'] = mygs.get_stats()['Ip']
        jfnk_psi, jfnk_coils = get_state()
        # Picard iteration with the permeability for the JFNK solution
        _, results['picard_its'] = mygs.solve(return_its=True)
        psi, coils = get_state()
        results['picard_psi_err'] = abs(psi-jfnk_psi).max()/abs(jfnk_psi).max()
        results['picard_coil_err'] = abs(coils-jfnk_coils).max()/abs(jfnk_coils).max()
        # Relaxed permeability update (unchanged at a self-consistent solution) and Picard iteration
        mygs.update_mu()
        _, results['mu_its'] = mygs.solve(return_its=True)
        psi, coils = get_state()
        results['mu_psi_err'] = abs(psi-jfnk_psi).max()/abs(jfnk_psi).max()
        results['mu_coil_err'] = abs(coils-jfnk_coils).max()/abs(jfnk_coils).max()
        # Fixed coils (no shape targets) with a lower Ip target, then the same Picard checks
        mygs.set_psi(jfnk_psi)
        mygs.set_isoflux(None)
        mygs.set_saddles(None)
        mygs.set_targets(Ip=14.E6,pax=6.2E5)
        _, start_coils = get_state()
        mygs.solve_jfnk(1.E-10,1.E-9)
        results['fixed_Ip'] = mygs.get_stats()['Ip']
        fixed_psi, fixed_coils = get_state()
        results['fixed_coil_err'] = abs(fixed_coils-start_coils).max()/abs(start_coils).max()
        _, results['fixed_picard_its'] = mygs.solve(return_its=True)
        results['fixed_picard_psi_err'] = abs(mygs.get_psi(False)-fixed_psi).max()/abs(fixed_psi).max()
        mygs.update_mu()
        _, results['fixed_mu_its'] = mygs.solve(return_its=True)
        results['fixed_mu_psi_err'] = abs(mygs.get_psi(False)-fixed_psi).max()/abs(fixed_psi).max()
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_jfnk_iron():
    '''Free-boundary ITER equilibrium with a (saturated) iron core with the static JFNK solver (solve_jfnk): the result
    must be a converged state of the Picard iteration (solve) with its permeability, and remain one after a permeability
    update (update_mu), so it is a self-consistent solution of the nonlinear permeability. The same holds with the
    coils held fixed and a lower Ip target'''
    results = mp_run(run_ITER_jfnk_iron_case,(),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['nl_its'] <= 6
    assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    assert results['picard_its'] == 1
    assert results['picard_psi_err'] < 1.E-8
    assert results['picard_coil_err'] < 1.E-8
    assert results['mu_its'] == 1
    assert results['mu_psi_err'] < 1.E-8
    assert results['mu_coil_err'] < 1.E-8
    assert abs(results['fixed_Ip']/14.E6-1.0) < 1.E-8
    assert results['fixed_coil_err'] < 1.E-12
    assert results['fixed_picard_its'] == 1
    assert results['fixed_picard_psi_err'] < 1.E-8
    assert results['fixed_mu_its'] == 1
    assert results['fixed_mu_psi_err'] < 1.E-8


def run_ITER_iron_anderson_case(mp_q):
    '''Solve the ITER equilibrium with an iron core inside the central solenoid with the accelerated outer
    permeability iteration (solve_iron) and with the static JFNK solver (solve_jfnk) from the same initial guess, and
    report their differences and how far the solve_iron result is from a converged state of the Picard iteration
    after an undamped permeability update. Also checks that the hybrid update without damping is a fixed point there'''
    try:
        create_ITER_mesh(1.0,filename='ITER_iron_mesh.h5',iron_core=True)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2,mesh_file='ITER_iron_mesh.h5')
    set_ITER_constraints(mygs)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        coils, _ = mygs.get_coil_currents()
        return mygs.get_psi(False), np.array([coils[key] for key in sorted(coils)])

    results = {}
    try:
        # Initial guess: Picard solution without iron (unit permeability)
        solve_ITER_eq(mygs)
        psi0 = mygs.get_psi(False)
        mu0 = mygs.get_mu()
        _, results['outer_its'], _ = mygs.solve_iron(tol=1.E-9,return_its=True)
        results['Ip'] = mygs.get_stats()['Ip']
        iron_psi, iron_coils = get_state()
        iron_mu = mygs.get_mu()
        # Undamped permeability updates (plain and hybrid) and Picard iteration
        mygs.update_mu(damping=0.0)
        _, results['mu_its'] = mygs.solve(return_its=True)
        psi, _ = get_state()
        results['mu_psi_err'] = abs(psi-iron_psi).max()/abs(iron_psi).max()
        mygs.update_mu(damping=0.0,hybrid=True)
        results['hybrid_mu_err'] = abs(mygs.get_mu()/iron_mu-1.0).max()
        # JFNK from the same initial guess (Picard solution with unit permeability), with the default solve_iron
        # warm-up and without it
        for tag, warmup in (('jfnk', 1.E-1), ('jfnk_nowarm', 0)):
            mygs.set_mu(mu0)
            mygs.set_psi(psi0)
            _, results[tag+'_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True,iron_warmup=warmup)
            psi, coils = get_state()
            results[tag+'_psi_err'] = abs(psi-iron_psi).max()/abs(iron_psi).max()
            results[tag+'_coil_err'] = abs(coils-iron_coils).max()/abs(iron_coils).max()
            results[tag+'_mu_err'] = abs(mygs.get_mu()/iron_mu-1.0).max()
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_iron_anderson():
    '''Free-boundary ITER equilibrium with a (saturated) iron core with the accelerated outer permeability iteration
    (solve_iron): the result must be a converged state of the Picard iteration (solve) after a permeability update
    (update_mu), with or without the hybrid H/B form, and match the static JFNK solution (solve_jfnk) started from the
    Picard solution with unit permeability, with and without the solve_iron warm-up of solve_jfnk'''
    results = mp_run(run_ITER_iron_anderson_case,(),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['outer_its'] <= 20
    assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    assert results['mu_its'] <= 3
    assert results['mu_psi_err'] < 1.E-8
    assert results['hybrid_mu_err'] < 1.E-8
    for tag in ('jfnk', 'jfnk_nowarm'):
        assert results[tag+'_psi_err'] < 1.E-8
        assert results[tag+'_coil_err'] < 1.E-8
        assert results[tag+'_mu_err'] < 1.E-8
    assert results['jfnk_its'] <= results['jfnk_nowarm_its']


def run_ITER_jfnk_targets_case(case,mp_q):
    '''Solve the ITER equilibrium with one type of global target with the Picard iteration (solve) and the JFNK
    solver (solve_jfnk) from the same initial guess and report their differences. The Picard iteration does not
    converge from the initial guess with a Dflux target, so there the JFNK result is checked as a converged Picard
    state instead'''
    try:
        create_ITER_mesh(1.0)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    set_ITER_constraints(mygs)
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    if case == 'soft':
        mygs.settings.ffp_target_weight = 1.0/(0.01*15.6E6*mu0)
        mygs.settings.pp_target_weight = 1.0/(0.05*6.2E5*mu0)
    mygs.update_settings()

    def get_state():
        stats = mygs.get_stats()
        coils, _ = mygs.get_coil_currents()
        return stats, np.array([coils[key] for key in sorted(coils)]), mygs.get_psi(False)

    results = {}
    try:
        if case == 'Ip_ratio':
            mygs.set_targets(Ip=15.6E6,Ip_ratio=1.0)
        elif case == 'estore':
            mygs.set_targets(Ip=15.6E6,estore=2.67E8)
        elif case == 'R0':
            mygs.set_targets(Ip=15.6E6,R0=6.4)
        elif case == 'Dflux':
            mygs.set_targets(Ip=15.6E6,Dflux=1.69)
        if case == 'R0Z0_fixed':
            # Coils held fixed at the reference solution, with the axis position set by the VSC current and P' scale
            solve_ITER_eq(mygs)
            mygs.set_isoflux(None)
            mygs.set_saddles(None)
            mygs.set_targets(Ip=15.6E6,R0=6.25,Z0=0.45)
            psi_init = mygs.get_psi(False)
            mygs.solve()
            picard_state = get_state()
            mygs.set_psi(psi_init)
        elif case != 'Dflux':
            solve_ITER_eq(mygs)
            picard_state = get_state()
            mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        else:
            ffp_prof = create_power_flux_fun(40,1.5,2.0)
            pp_prof = create_power_flux_fun(40,4.0,1.0)
            mygs.set_profiles(ffp_prof=ffp_prof,pp_prof=pp_prof)
            mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
        _, results['nl_its'], _ = mygs.solve_jfnk(1.E-10,1.E-9,return_its=True)
        jfnk_state = get_state()
        results['Ip'] = jfnk_state[0]['Ip']
        results['o_point'] = np.array(mygs.o_point)
        results['W_MHD'] = jfnk_state[0]['W_MHD']
        results['dflux'] = jfnk_state[0]['dflux']
        if case == 'Dflux':
            _, results['picard_its'] = mygs.solve(return_its=True)
            results['psi_err'] = abs(mygs.get_psi(False)-jfnk_state[2]).max()/abs(jfnk_state[2]).max()
        else:
            results['psi_err'] = abs(jfnk_state[2]-picard_state[2]).max()/abs(picard_state[2]).max()
            results['coil_err'] = abs(jfnk_state[1]-picard_state[1]).max()/abs(picard_state[1]).max()
            results['stat_err'] = max(abs(jfnk_state[0][key]/picard_state[0][key]-1.0)
                                      for key in ('Ip','beta_pol','l_i','kappa','q_95'))
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("case", ('Ip_ratio','estore','R0','R0Z0_fixed','soft','Dflux'))
def test_ITER_jfnk_targets(case):
    '''Free-boundary ITER equilibrium with each type of global target with the static JFNK solver (solve_jfnk), which
    must match the Picard solution (or, with a Dflux target, give a converged Picard state)'''
    results = mp_run(run_ITER_jfnk_targets_case,(case,),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['nl_its'] <= 8
    if case != 'soft':
        assert abs(results['Ip']/15.6E6-1.0) < 1.E-8
    if case == 'estore':
        assert abs(results['W_MHD']/2.67E8-1.0) < 1.E-8
    elif case == 'R0':
        assert abs(results['o_point'][0]-6.4) < 1.E-8
    elif case == 'R0Z0_fixed':
        assert abs(results['o_point'][0]-6.25) < 1.E-8
        assert abs(results['o_point'][1]-0.45) < 1.E-8
    if case == 'Dflux':
        assert abs(results['dflux']/1.69-1.0) < 1.E-8
        assert results['picard_its'] <= 2
        assert results['psi_err'] < 1.E-8
    else:
        assert results['psi_err'] < 1.E-7
        assert results['stat_err'] < 1.E-6
        assert results['coil_err'] < 1.E-6


def run_ITER_jfnk_failure_case(case,mp_q):
    '''Run static JFNK solves (solve_jfnk) that must fail and report the error message of each one with the change of
    the flux, coil currents, scale factors and iron permeability, and whether solves work again afterwards'''
    iron = case.startswith('iron')
    mesh_file = 'ITER_iron_mesh.h5' if iron else 'ITER_mesh.h5'
    try:
        create_ITER_mesh(1.0,filename=mesh_file,iron_core=iron)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2,mesh_file=mesh_file)
    set_ITER_constraints(mygs,use_bounds=(case != 'coil_fit'))
    mygs.settings.nl_tol = 1.E-10
    mygs.settings.maxits = 200
    mygs.update_settings()

    def get_state():
        coils, _ = mygs.get_coil_currents()
        return (mygs.get_psi(False), np.array([coils[key] for key in sorted(coils)]),
                np.array([mygs.ffp_scale, mygs.p_scale]), mygs.get_mu())

    def failed_solve(nl_tol=1.E-9,**kwargs):
        state0 = get_state()
        try:
            mygs.solve_jfnk(1.E-10,nl_tol,**kwargs)
            message = ''
        except ValueError as e:
            message = str(e)
        change = [abs(val-val0).max()/abs(val0).max() for val, val0 in zip(get_state(),state0)]
        return message, max(change)

    results = {}
    try:
        solve_ITER_eq(mygs)
        if case == 'dflux_zero_ffp':
            # Without F*F' only a zero diamagnetic flux can be reached (Ip is then given by the pressure)
            mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': [0.0,1.0], 'y': [0.0,0.0]},
                              pp_prof=create_power_flux_fun(40,1.5,1.5))
            mygs.set_targets(Ip=15.6E6,Dflux=1.0)
            results['message'], results['change'] = failed_solve()
            mygs.set_targets(Ip=15.6E6,Dflux=0.0)
            mygs.solve_jfnk(1.E-10,1.E-9)
            stats = mygs.get_stats()
            results['recover_err'] = max(abs(stats['Ip']/15.6E6-1.0),abs(stats['dflux']))
        elif case == 'dflux_low':
            # Diamagnetic flux that requires F^2 < 0 in the plasma
            mygs.set_targets(Ip=15.6E6,Dflux=-200.0)
            results['message'], results['change'] = failed_solve()
            mygs.set_targets(Ip=15.6E6,Dflux=1.69)
            mygs.solve_jfnk(1.E-10,1.E-9)
            results['recover_err'] = abs(mygs.get_stats()['dflux']/1.69-1.0)
        elif case == 'z0_no_vsc':
            # Z0 target with fixed coils, which is only possible with a VSC
            z0 = mygs.o_point[1]-0.05
            mygs.set_isoflux(None)
            mygs.set_saddles(None)
            mygs.set_targets(Z0=z0)
            mygs.set_coil_vsc({'VS': 0.0})
            results['message'], results['change'] = failed_solve()
            mygs.set_coil_vsc({'VS': 1.0})
            mygs.set_targets(Ip=15.6E6,Z0=z0)
            mygs.solve_jfnk(1.E-10,1.E-9)
            results['recover_err'] = abs(mygs.o_point[1]-z0)
        elif case == 'coil_fit':
            # Singular fit: no equation has the VSC current (no gain or regularization)
            mygs.set_coil_vsc({'VS': 0.0})
            mygs.set_coil_reg(reg_terms=[mygs.coil_reg_term({name: 1.0},target=0.0,weight=1.E-2) for name in mygs.coil_sets])
            results['message'], results['change'] = failed_solve()
            mygs.set_coil_vsc({'VS': 1.0})
            mygs.solve_jfnk(1.E-10,1.E-9)
            results['recover_err'] = abs(mygs.get_stats()['Ip']/15.6E6-1.0)
        elif case.startswith('jphi'):
            # Profiles that are recomputed from the equilibrium in each iteration of `solve`
            ffp_prof = {'type': case, 'x': np.linspace(0.0,1.0,65), 'y': create_power_flux_fun(65,2.25,2.5)['y']}
            mygs.set_profiles(ffp_prof=ffp_prof)
            results['message'], results['change'] = failed_solve()
            mygs.set_profiles(ffp_prof=create_power_flux_fun(40,1.5,2.0))
            mygs.solve_jfnk(1.E-10,1.E-9)
            results['recover_err'] = abs(mygs.get_stats()['Ip']/15.6E6-1.0)
        else:
            # Permeability away from the one for the present flux, so that a solve would change it
            mygs.update_mu()
            mygs.solve()
            if case == 'iron_tol':
                # Successful warm-up (solve_iron), then a tolerance that cannot be reached
                results['message'], results['change'] = failed_solve(nl_tol=1.E-30)
            elif case == 'iron_dflux':
                # Converged state that is rejected as it does not reach a target (no F*F')
                mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': [0.0,1.0], 'y': [0.0,0.0]},
                                  pp_prof=create_power_flux_fun(40,1.5,1.5))
                mygs.set_targets(Ip=15.6E6,Dflux=1.0)
                results['message'], results['change'] = failed_solve(iron_warmup=0)
            # Vacuum flux of the restored model
            vac_psi = mygs.vac_solve().get_psi(False)
            mygs.set_mu(mygs.get_mu())
            results['recover_err'] = abs(mygs.vac_solve().get_psi(False)-vac_psi).max()/abs(vac_psi).max()
    except ValueError as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("case,message", (
    ('dflux_zero_ffp', 'converged without reaching the Dflux target'),
    ('dflux_low', 'Dflux target'),
    ('z0_no_vsc', 'Z0 target requires a VSC'),
    ('coil_fit', 'coil current fit failed'),
    ('jphi-linterp', 'does not support Jphi profiles'),
    ('jphi-split-bootstrap', 'does not support Jphi profiles'),
    ('iron_tol', 'did not converge'),
    ('iron_dflux', 'converged without reaching the Dflux target')))
def test_ITER_jfnk_failure(case,message):
    '''Static JFNK solves (solve_jfnk) with targets that cannot be reached, equations that cannot be solved or
    unsupported profiles must raise an error that gives the reason, and leave the equilibrium and the iron permeability
    unchanged. Solves must work again once the cause is removed'''
    results = mp_run(run_ITER_jfnk_failure_case,(case,),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert message in results['message']
    assert results['change'] < 1.E-12
    assert results['recover_err'] < 1.E-8


def run_ITER_iron_inputs_case(mp_q):
    '''Pass invalid values to set_mu and update_mu and report which ones are accepted and the permeability change'''
    try:
        create_ITER_mesh(1.0,filename='ITER_iron_mesh.h5',iron_core=True)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2,mesh_file='ITER_iron_mesh.h5')
    set_ITER_constraints(mygs)
    solve_ITER_eq(mygs)
    mygs.update_mu()
    mu0_reg = mygs.get_mu()
    iron = mygs.get_iron_bpol() > 0.0
    results = {'n_iron': int(iron.sum()), 'accepted': []}

    def check(label,func,*args,**kwargs):
        try:
            func(*args,**kwargs)
            results['accepted'].append(label)
        except ValueError:
            pass

    for value in (0.0, -1.0, np.nan, np.inf, -np.inf):
        # Invalid value in the last iron region only, so none may be changed
        mu_reg = 2.0*mu0_reg
        mu_reg[np.flatnonzero(iron)[-1]] = value
        check('mu {0}'.format(value),mygs.set_mu,mu_reg)
    check('mu shape',mygs.set_mu,np.ones((mu0_reg.shape[0],2)))
    for value in (-0.1, 1.1, np.nan, np.inf):
        check('damping {0}'.format(value),mygs.update_mu,damping=value)
    results['mu_change'] = abs(mygs.get_mu()-mu0_reg).max()
    # Valid cases: values of other regions are ignored, and the limits of the damping
    mu_reg = 2.0*mu0_reg
    mu_reg[~iron] = np.nan
    mygs.set_mu(mu_reg)
    results['set_err'] = abs(mygs.get_mu()[iron]/mu_reg[iron]-1.0).max()
    mygs.update_mu(damping=1.0)
    results['keep_err'] = abs(mygs.get_mu()[iron]/mu_reg[iron]-1.0).max()
    mygs.update_mu(damping=0.0)
    results['update_change'] = abs(mygs.get_mu()[iron]/mu_reg[iron]-1.0).max()
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_ITER_iron_inputs():
    '''Invalid relative permeabilities (set_mu) and damping factors (update_mu) must be rejected without changing the
    permeability of any region'''
    results = mp_run(run_ITER_iron_inputs_case,(),timeout=120)
    assert results is not None
    results = results[0]
    print(results)
    assert results['n_iron'] == 2
    assert results['accepted'] == []
    assert results['mu_change'] == 0.0
    assert results['set_err'] < 1.E-12
    assert results['keep_err'] < 1.E-12
    assert results['update_change'] > 1.E-3
