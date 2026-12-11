#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: ITER free-boundary equilibrium, wall modes, linear stability, and equilibrium I/O
import os
import pytest
import numpy as np
from tokamaker_testing import (mp_run, validate_dict, validate_eqdsk, validate_ifile, ifile_errors, ITER_eq_dict, test_dir,
                               create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq, ifile_q_geom, xpoint_theta)
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov

# Relative error of q recomputed from X-point-packed i-file geometry (ntheta=129) against the file q, for
# surfaces with normalized flux <= 0.9 and the outermost surface (lcfs_pad=0.001); about 3x the values found
# with orders 2 and 3 (6E-5 and 1.6E-4 at order 2), where uniform angles give 8E-3 at the outermost surface
QGEOM_CORE_TOL = 2.E-4
QGEOM_EDGE_TOL = 5.E-4
# Adaptive sampling (theta_sampling='adaptive', default weight), same file size and checks: the outermost-surface error
# was 5.6E-5 (order 2) and 1.5E-5 (order 3), bound about 2.7x the larger; the max/min polar-angle spacing of the shared
# angles was 14.4 (both orders), bound 10 (the core bound QGEOM_CORE_TOL also applies: 5.5E-5 and 1.4E-6 found)
ADAPT_QGEOM_EDGE_TOL = 1.5E-4
ADAPT_DTHETA_RATIO_MIN = 10.0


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
    # Uniform angles, as in the stored reference i-file (the default packs this diverted equilibrium toward the X-point)
    mygs.save_ifile('tokamaker.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,theta_sampling='uniform')
    mygs.save_ifile('tokamaker_ext.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,profile_derivs=True,psi_bounds=True,theta_sampling='uniform')
    eq_info.update(ifile_errors(mygs,'tokamaker_ext.ifile'))
    mygs.save_ifile('tokamaker_axis.ifile',npsi=64,ntheta=64,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,axis_pack=1.E-4)
    eq_info['ifile_psi_err_axis'] = ifile_errors(mygs,'tokamaker_axis.ifile')['ifile_psi_err']
    mp_q.put([eq_info])
    oftpy_dump_cov()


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
    """i-files with uniform and X-point-packed poloidal angles and explicit radial nodes, and their checks"""
    from OpenFUSIONToolkit.TokaMaker.util import read_ifile
    info = {}
    def same_bytes(file1,file2):
        with open(file1,'rb') as fid1, open(file2,'rb') as fid2:
            return fid1.read() == fid2.read()
    # The default ('auto') packs this diverted equilibrium: same bytes as explicit X-point packing
    mygs.save_ifile('ifile_default.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True)
    mygs.save_ifile('ifile_xpt.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,theta_sampling='xpoint')
    info['default_is_xpt'] = same_bytes('ifile_default.ifile','ifile_xpt.ifile')
    # Uniform sampling ignores the packing arguments
    mygs.save_ifile('ifile_uniform.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,theta_sampling='uniform')
    mygs.save_ifile('ifile_uniform2.ifile',npsi=64,ntheta=129,lcfs_pad=0.001,psi_bounds=True,profile_derivs=True,
                    theta_sampling='uniform',xpoint_amp=5.0,xpoint_width=0.3)
    info['uniform_same_bytes'] = same_bytes('ifile_uniform.ifile','ifile_uniform2.ifile')
    # X-point packed angles: points on their flux surfaces at the reference packed angles
    info['xpt_psi_err'] = ifile_errors(mygs,'ifile_xpt.ifile')['ifile_psi_err']
    ifile_u = read_ifile('ifile_uniform.ifile')
    ifile_x = read_ifile('ifile_xpt.ifile')
    R0, Z0 = ifile_x['R'][0,0], ifile_x['Z'][0,0]
    theta = np.mod(np.arctan2(ifile_x['Z'][1:,:-1]-Z0,ifile_x['R'][1:,:-1]-R0),2.0*np.pi)
    theta[:,0] = np.arctan2(ifile_x['Z'][1:,0]-Z0,ifile_x['R'][1:,0]-R0) # first point at 0 (may round below)
    x_points, diverted = mygs.get_xpoints()
    thx = [np.mod(np.arctan2(x_points[-1,1]-Z0,x_points[-1,0]-R0),2.0*np.pi)]
    theta_ref = xpoint_theta(128,thx,7.0,0.10)
    info['diverted'] = bool(diverted)
    info['xpt_theta_err'] = np.max(np.abs(theta-theta_ref[None,:]))
    info['xpt_theta_monotone'] = bool(np.all(np.diff(theta,axis=1) > 0.0))
    info['xpt_periodic'] = bool(np.array_equal(ifile_x['R'][:,0],ifile_x['R'][:,-1]) and np.array_equal(ifile_x['Z'][:,0],ifile_x['Z'][:,-1]))
    # Largest to smallest angular spacing of the points written to the file (periodic interval included), smallest over surfaces
    dtheta = np.diff(np.concatenate((theta,np.full((theta.shape[0],1),2.0*np.pi)),axis=1),axis=1)
    info['xpt_dtheta_ratio'] = np.min(np.max(dtheta,axis=1)/np.min(dtheta,axis=1))
    # Flux grid, profiles and q do not depend on the poloidal sampling
    info['xpt_same_profiles'] = bool(all(np.array_equal(ifile_u[key],ifile_x[key]) for key in ('psi','f','p','ffp','pp','psi_bounds')))
    info['xpt_q_diff'] = np.max(np.abs(ifile_x['q']-ifile_u['q'])/np.abs(ifile_u['q']))
    # q recomputed from the file geometry, uniform in the file label, against the file q
    qrel_u = np.abs(ifile_q_geom(mygs,ifile_u)/ifile_u['q'][1:]-1.0)
    qrel_x = np.abs(ifile_q_geom(mygs,ifile_x)/ifile_x['q'][1:]-1.0)
    xn = (ifile_u['psi'][1:]-ifile_u['psi_bounds'][0])/(ifile_u['psi_bounds'][1]-ifile_u['psi_bounds'][0])
    info['qgeom_err_uniform_core'] = np.max(qrel_u[xn <= 0.9])
    info['qgeom_err_xpt_core'] = np.max(qrel_x[xn <= 0.9])
    info['qgeom_err_uniform_edge'] = qrel_u[-1]
    info['qgeom_err_xpt_edge'] = qrel_x[-1]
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
                    psi_nodes=nodes,theta_sampling='xpoint')
    ifile_n = read_ifile('ifile_nodes.ifile')
    xn = (ifile_n['psi']-ifile_n['psi_bounds'][0])/(ifile_n['psi_bounds'][1]-ifile_n['psi_bounds'][0])
    info['nodes_npsi'] = int(ifile_n['npsi'])
    info['nodes_err'] = np.max(np.abs(xn-nodes))
    info['nodes_psi_err'] = ifile_errors(mygs,'ifile_nodes.ifile')['ifile_psi_err']
    # Invalid input is rejected with the error of the check it fails, and no file is written. Arguments checked in Python
    # raise ValueError; the packing parameters are checked by the Fortran writer, whose message comes back as Exception.
    # Each case is a separate check (own message), so a crash, a tracing failure or a ctypes error does not pass.
    info['bad_input'] = []
    for kwargs, err_type, err_text in (
            ({'theta_sampling': 'polar'}, ValueError, 'theta_sampling must be'),
            ({'psi_nodes': [0.0, 0.5]}, ValueError, 'at least 3 values'),
            ({'psi_nodes': [0.1, 0.5, 0.9]}, ValueError, 'psi_nodes[0] must be 0'),
            ({'psi_nodes': [0.0, 0.5, 0.5, 0.9]}, ValueError, 'strictly increasing'),
            ({'psi_nodes': [0.0, 0.5, 1.0]}, ValueError, 'inside the LCFS'),
            ({'theta_sampling': 'xpoint', 'xpoint_width': 0.0}, Exception, 'xpt_width'),
            ({'theta_sampling': 'xpoint', 'xpoint_amp': -1.0}, Exception, 'xpt_amp'),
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
    '''i-file poloidal sampling and explicit radial nodes on the ITER equilibrium: the default ('auto') packs this
    diverted equilibrium (same bytes as 'xpoint'); 'uniform' ignores the packing arguments; X-point-packed points lie on their flux surfaces at the reference packed angles (monotone,
    periodic end point repeated), with the same flux grid, profiles and q as uniform sampling; q recomputed from the
    file geometry (uniform in the file label) agrees with the file q, better than uniform angles at the outermost
    surface; adaptive sampling keeps its spacing floor at extreme settings; explicit radial nodes are honored; invalid
    input is rejected; adaptive sampling without plasma bounds (before the solve) fails with the contour-method error and
    writes no file'''
    results = mp_run(run_ITER_case,(1.0,(order,),'ifile_theta',1.0))
    assert results is not None
    info = results[0]
    assert info['default_is_xpt']
    assert info['uniform_same_bytes']
    assert info['diverted']
    assert info['xpt_psi_err'] < 1.E-10
    assert info['xpt_theta_err'] < 1.E-9
    assert info['xpt_theta_monotone'] and info['xpt_periodic']
    assert info['xpt_dtheta_ratio'] > 7.0
    assert info['xpt_same_profiles']
    assert info['xpt_q_diff'] < 1.E-12
    assert info['qgeom_err_xpt_core'] < QGEOM_CORE_TOL
    assert info['qgeom_err_xpt_edge'] < QGEOM_EDGE_TOL
    assert info['qgeom_err_xpt_edge'] < 0.1*info['qgeom_err_uniform_edge']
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


def test_ITER_concurrent():
    '''Two TokaMaker objects of different element order created in sequence in one OFT environment, with the
    first deleted while the second is live; the final equilibrium must match the reference'''
    results = mp_run(run_ITER_case,(1.0,(2,3),'',1.0))
    assert validate_dict(results,ITER_eq_dict)
