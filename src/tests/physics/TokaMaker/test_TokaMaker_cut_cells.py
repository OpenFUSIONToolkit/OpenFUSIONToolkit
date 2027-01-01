#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: cut-cell quadrature of the plasma integrals at the LCFS (setting `lcfs_rule`)
import ctypes
import pytest
import numpy as np
from tokamaker_testing import (mp_run, validate_dict, ITER_eq_dict, ITER_isoflux_pts, ITER_x_point,
                               create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq)
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker._core import tokamaker_settings
from OpenFUSIONToolkit.TokaMaker._interface import tokamaker_set_settings, tokamaker_plasma_cell_fraction
from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun
from OpenFUSIONToolkit.TokaMaker.reconstruction import reconstruction


# Reference values for the edge case of `run_ITER_edge_case`, with cut cells, on the ITER mesh refined by two
# (mesh_resolution=2.0, order 2); checked against a live solve by `test_ITER_edge_cut_cells_reference`
ITER_edge_ref_dict = {
    'Ip': 15599994.426932985,
    'W_MHD': 261817359.70739892,
    'vol': 817.1927484319564,
    'q_0': 0.8527581619021124,
    'q_95': 2.7848873842917548,
    'l_i': 0.8554081360691612,
    'beta_pol': 45.80556660545955,
}


def lcfs_area_volume(mygs):
    '''Area and volume inside the traced LCFS contour (independent of the plasma-region quadrature)'''
    lcfs = mygs.trace_surf(1.0)
    R, Z = lcfs[:,0], lcfs[:,1]
    R2, Z2 = np.roll(R,-1), np.roll(Z,-1)
    cross = R*Z2-R2*Z
    return abs(np.sum(cross))/2.0, abs(np.pi*np.sum((R+R2)*cross)/3.0)


def plasma_integral_checks(mygs,Ip_target,lcfs=True):
    '''Relative differences between plasma integrals that must agree when they all use the cut-cell quadrature

    - `Ip_fit`, `dflux_fit`: the plasma current and diamagnetic flux fit constraints (`gs_itor_nl`, `gs_dflux`)
      against `get_globals` (`gs_comp_globals`); the same integrands over the same points, so equal to round-off
    - `Ip_target`: `get_globals` current against the target that the solve imposes on its source (`gs_source`)
    - `vol_lcfs`, `area_lcfs` (if `lcfs`): `get_globals` volume and the area from `compute_flux_integral`
      (`gs_flux_int`) against the region inside the traced LCFS contour, which differs only by the boundary
      discretization
    '''
    Ip, _, vol, _, dflux, _, _ = mygs.get_globals()
    myrecon = reconstruction(mygs)
    myrecon.set_Ip(Ip,1.0)
    myrecon.set_DFlux(dflux,1.0)
    myrecon.setup_constraints()
    con_vals = myrecon.eval_error()[:,1]
    myrecon.destroy_constraints()
    checks = {
        'Ip_fit': con_vals[0]/Ip-1.0,
        'dflux_fit': con_vals[1]/dflux-1.0,
        'Ip_target': Ip/Ip_target-1.0
    }
    if lcfs:
        area = mygs.compute_flux_integral(np.array([0.0,1.0]),np.array([1.0,1.0]))
        area_lcfs, vol_lcfs = lcfs_area_volume(mygs)
        checks['vol_lcfs'] = vol/vol_lcfs-1.0
        checks['area_lcfs'] = area/area_lcfs-1.0
    return checks


# Bounds for `plasma_integral_checks`, measured on the edge case at mesh resolutions 1 and 2: `Ip_fit` and
# `dflux_fit` 0 (bit for bit), `Ip_target` -1.2e-7 and -3.6e-7, `vol_lcfs` -1.9e-5 and -1.9e-6, `area_lcfs`
# 2.0e-5 and 1.0e-5. The point test in any one of these integrals moves its value by 6e-9 to 1.3e-4.
plasma_integral_bounds = {'Ip_fit': 1.E-10, 'dflux_fit': 1.E-10, 'Ip_target': 3.E-6, 'vol_lcfs': 5.E-5,
                          'area_lcfs': 5.E-5}


def check_plasma_integrals(results,keys=None):
    '''Check the entries `keys` (default: all) of `plasma_integral_checks` against `plasma_integral_bounds`'''
    test_result = True
    for key in (plasma_integral_bounds if keys is None else keys):
        bound = plasma_integral_bounds[key]
        if abs(results[key]) >= bound:
            print('FAILED: {0} = {1:.3E}, bound {2:.1E}'.format(key,results[key],bound))
            test_result = False
    return test_result


def run_ITER_eq_point_test(fe_order,mp_q):
    try:
        create_ITER_mesh()
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,fe_order)
    set_ITER_constraints(mygs)
    mygs.settings.lcfs_rule = 0
    mygs.update_settings()
    try:
        EQ_obj, nl_its = solve_ITER_eq(mygs)
    except ValueError:
        mp_q.put(None)
        return
    eq_info = EQ_obj.get_stats(li_normalization='ITER')
    Lmat = mygs.get_coil_Lmat()
    eq_info['LCS1'] = Lmat[mygs.coil_sets['CS1U']['id'],mygs.coil_sets['CS1U']['id']]
    eq_info['MCS1_plasma'] = Lmat[mygs.coil_sets['CS1U']['id'],-1]
    eq_info['Lplasma'] = Lmat[-1,-1]
    eq_info['nl_its'] = nl_its
    mp_q.put([eq_info])
    oftpy_dump_cov()


def solve_ITER_edge_case(myOFT,mesh_file='ITER_mesh.h5'):
    '''Set up and solve, with cut cells, the ITER case with a finite pressure gradient at the LCFS (P' = 1 - psi_N^4
    + 0.3, as in pedestal profiles; shape and X-point targets moved up by 6 cm). Returns the TokaMaker object and
    the number of nonlinear iterations (raises ValueError if the solve fails).'''
    mygs = setup_ITER_gs(myOFT,2,mesh_file=mesh_file)
    set_ITER_constraints(mygs)
    shift = np.array([0.0, 0.06])
    mygs.set_isoflux(np.vstack((ITER_isoflux_pts,ITER_x_point))+shift)
    mygs.set_saddles(ITER_x_point+shift)
    ffp_prof = create_power_flux_fun(40,1.5,2.0)
    pp_prof = create_power_flux_fun(40,4.0,1.0)
    pp_prof['y'] += 0.3
    mygs.set_profiles(ffp_prof=ffp_prof,pp_prof=pp_prof)
    mygs.settings.lcfs_rule = 1
    mygs.update_settings()
    mygs.init_psi(6.3, 0.56, 2.0, 1.4, 0.0)
    _, nl_its = mygs.solve(return_its=True)
    return mygs, nl_its


def run_ITER_edge_case(mesh_resolution,mp_q):
    # Mesh refined by `mesh_resolution` in its own file, so the shared ITER_mesh.h5 keeps the default resolution
    mesh_file = 'ITER_mesh.h5' if mesh_resolution == 1.0 else 'ITER_mesh_r{0:g}.h5'.format(mesh_resolution)
    try:
        create_ITER_mesh(mesh_resolution,mesh_file)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    try:
        mygs, nl_its = solve_ITER_edge_case(myOFT,mesh_file)
    except ValueError:
        mp_q.put(None)
        return
    eq_info = mygs.get_stats(li_normalization='ITER')
    eq_info['nl_its'] = nl_its
    eq_info.update(plasma_integral_checks(mygs,15.6E6))
    # Tilt psi vertically in 400 small steps (the LCFS moves by about 1 mm in total, bounds recomputed at each
    # step) and record the plasma volume, an integral over the plasma part of the cells. The volume is used
    # because `set_psi` keeps the flux functions' normalization from the solve, so current and stored energy
    # integrands would themselves change where psi falls below the old LCFS value.
    psi0 = mygs.get_psi(False)
    tilt = (mygs.r[:,1]-mygs.o_point[1])*abs(mygs.psi_bounds[1]-mygs.psi_bounds[0])
    vol_vals = []
    for eps in np.linspace(-2.E-4,2.E-4,401):
        mygs.set_psi(psi0+eps*tilt,update_bounds=True)
        vol_vals.append(mygs.get_globals()[2])
    steps = np.abs(np.diff(vol_vals))
    eq_info['vol_step_ratio'] = np.max(steps)/np.median(steps)
    mp_q.put([eq_info])
    oftpy_dump_cov()


def run_ITER_edge_td(op_rule,test_type,mp_q):
    '''The edge case of `run_ITER_edge_case` (solved with cut cells), followed with `lcfs_rule = op_rule` by an
    undriven time-dependent step (`test_type = 'td'`), a linear stability analysis (`'stab'`) or the loop voltage
    (`'vloop'`)'''
    try:
        create_ITER_mesh()
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    try:
        mygs, _ = solve_ITER_edge_case(myOFT)
    except ValueError:
        mp_q.put(None)
        return
    mygs.settings.lcfs_rule = op_rule
    mygs.update_settings()
    if test_type == 'vloop':
        # Loop voltage for a resistivity profile, then with the point test on the same psi
        mygs.set_resistivity({'type': 'linterp', 'x': np.array([0.0,0.5,1.0]), 'y': np.array([1.E-8,2.E-8,1.E-7])})
        vloop = mygs.calc_loopvoltage()
        mygs.settings.lcfs_rule = 0
        mygs.update_settings()
        mp_q.put([{'vloop': vloop, 'vloop_point': vloop/mygs.calc_loopvoltage()-1.0}])
        oftpy_dump_cov()
        return
    if test_type == 'stab':
        growth_rates, _ = mygs.compute_linear_stability(1.E2,5,False)
        mp_q.put([{'gamma': growth_rates}])
        oftpy_dump_cov()
        return
    # One step with fixed coil currents and no shape targets (the plasma current target is kept)
    psi0 = mygs.get_psi(False)
    mygs.set_saddles(None)
    mygs.set_isoflux(None)
    mygs.setup_td(1.E-3,1.E-13,1.E-11)
    _, _, nl_its, _, nretry = mygs.step_td(0.0,1.E-3)
    dpsi = np.linalg.norm(mygs.get_psi(False)-psi0)/np.linalg.norm(psi0)
    mp_q.put([{'dpsi': dpsi, 'nl_its': nl_its, 'nretry': nretry}])
    oftpy_dump_cov()


def run_ITER_growth(case,mp_q):
    '''Growth rate of the vertical mode from the linearized operator with the bounding-flux terms, and from a
    time-dependent run seeded with that mode (no plasma current target, so the profile scales are held fixed as in
    the linearization), for the edge case of `run_ITER_edge_case` (`case = 'edge'`) or the ITER equilibrium of
    test_ITER_eq (`'ref'`), both with cut cells'''
    try:
        create_ITER_mesh()
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    try:
        if case == 'edge':
            mygs, _ = solve_ITER_edge_case(myOFT)
        else:
            mygs = setup_ITER_gs(myOFT,2)
            set_ITER_constraints(mygs)
            solve_ITER_eq(mygs)
    except ValueError:
        mp_q.put(None)
        return
    growth_rates, eig_modes = mygs.compute_linear_stability(1.E2,5,True)
    # Seed with 0.1% of the mode, its sign fixed by the largest amplitude above the magnetic axis
    _, Z0 = mygs.o_point
    psi0 = mygs.get_psi(False)
    upper = mygs.r[:,1] > Z0
    eig_sign = eig_modes[0,upper][abs(eig_modes[0,upper]).argmax()]
    mygs.set_psi(psi0-1.E-3*eig_modes[0,:]*(mygs.psi_bounds[1]-mygs.psi_bounds[0])/eig_sign)
    mygs.set_saddles(None)
    mygs.set_isoflux(None)
    mygs.set_targets()
    dt = 4.E-3
    mygs.setup_td(dt,1.E-13,1.E-11)
    sim_time = 0.0
    amp = [np.linalg.norm(mygs.get_psi(False)-psi0)]
    for _ in range(60):
        sim_time, _, _, _, _ = mygs.step_td(sim_time,dt)
        amp.append(np.linalg.norm(mygs.get_psi(False)-psi0))
    # Rate over the last 20 steps (still linear: the perturbation stays below 1% of psi); backward Euler
    # amplifies a mode of rate gamma by 1/(1-gamma*dt) per step
    gamma_be = np.log(amp[-1]/amp[-21])/(20*dt)
    mp_q.put([{'gamma': growth_rates, 'gamma_td': (1.0-np.exp(-gamma_be*dt))/dt}])
    oftpy_dump_cov()


def run_lcfs_rule_wrapper(mp_q):
    '''Pass settings straight to the Fortran wrapper (`tokamaker_set_settings`), bypassing the Python check, with a
    valid and an invalid `lcfs_rule`; returns the error strings'''
    try:
        create_ITER_mesh()
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    myOFT = OFT_env(nthreads=-1)
    mygs = setup_ITER_gs(myOFT,2)
    errors = {}
    for rule in (1, 2):
        c_settings = mygs.settings.get_c_struct(myOFT)
        c_settings.lcfs_rule = rule
        error_string = myOFT.get_c_errorbuff()
        tokamaker_set_settings(mygs._tMaker_ptr,ctypes.byref(c_settings),error_string)
        errors[rule] = error_string.value.decode()
    mp_q.put([errors])


def run_DIIID_xpoint_pair_cut_cells(mp_q):
    # The case of test_TokaMaker_xpoint_cut.py (DIII-D example mesh, a second lower X-point 9 cm from the active one,
    # which skews the active X-point's core axis), solved with cut cells
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mesh_pts,mesh_lc,mesh_reg,coil_dict,cond_dict = load_gs_mesh('DIIID_mesh.h5')
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict, order=2, F0=2.96)
    mygs.set_coil_vsc({'F9A': 1.0, 'F9B': -1.0})
    mygs.set_targets(Ip=1.19E6,pax=6.0E4)
    x_points = np.array([[1.183,-1.227],[1.11,-1.17]])
    lcfs = np.array([[2.287,0.067],[2.275,0.205],[2.241,0.343],[2.187,0.487],[2.101,0.636],[1.972,0.78],
                     [1.793,0.908],[1.568,0.968],[1.346,0.904],[1.195,0.725],[1.128,0.512],[1.094,0.323],
                     [1.077,0.151],[1.076,-0.017],[1.083,-0.193],[1.09,-0.405],[1.117,-0.686],[1.542,-0.97],
                     [1.792,-0.768],[1.959,-0.607],[2.077,-0.465],[2.164,-0.331],[2.227,-0.201],[2.271,-0.069]])
    mygs.set_isoflux_constraints(np.vstack((lcfs,x_points)))
    mygs.set_saddle_constraints(x_points)
    reg_terms = [mygs.coil_reg_term({name: 1.0},target=0.0,weight=1.E-2) for name in mygs.coil_sets]
    reg_terms.append(mygs.coil_reg_term({'#VSC': 1.0},target=0.0,weight=1.E-2))
    mygs.set_coil_reg(reg_terms=reg_terms)
    psi_prof = np.array([0.0,0.1,0.3,0.5,0.7,0.85,0.925,0.95,0.975,1.0])
    ffp_prof = np.array([1.0,0.571,0.355,0.233,0.155,0.112,0.071,-0.002,-0.205,0.0])
    pp_prof = np.array([1.0,1.868,1.758,1.235,0.881,0.75,0.91,1.642,3.084,0.0])
    mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': psi_prof, 'y': ffp_prof},
                      pp_prof={'type': 'linterp', 'x': psi_prof, 'y': pp_prof})
    mygs.settings.lcfs_rule = 1
    mygs.update_settings()
    mygs.init_psi(1.7,0.0,0.6,1.7,0.4)
    try:
        _, nl_its = mygs.solve(return_its=True)
    except ValueError:
        mp_q.put(None)
        return
    eq_info = {'nl_its': nl_its, 'diverted': mygs.diverted, 'nx_points': len(mygs.get_xpoints()[0])}
    eq_info.update(plasma_integral_checks(mygs,1.19E6,lcfs=False))
    eq_info.update(xpoint_cell_checks(mygs,mesh_pts,mesh_lc,mesh_reg))
    mp_q.put([eq_info])
    oftpy_dump_cov()


def xpoint_cell_checks(mygs,mesh_pts,mesh_lc,mesh_reg,radius=0.15,nsub=40):
    '''Cut-cell plasma fractions of the cells near the X-points, bounded by a densely sampled point test

    For each plasma-region cell of the input mesh (`mesh_pts`, `mesh_lc`, `mesh_reg`) within `radius` of an
    X-point and with a vertex inside the LCFS, the cut-cell fraction (`tokamaker_plasma_cell_fraction`) is the
    area fraction of the part where the linear interpolant L of psi - psi_LCFS is positive, on the plasma side of
    the X-point cuts. At the centroids of `nsub`**2 equal sub-triangles of the cell, the point test
    (`gs_test_bounds` and psi > psi_LCFS, through the pressure interpolator, which is zero outside the plasma) gives
    the cuts wherever the high-order psi is above psi_LCFS. So the cut-cell fraction lies between the fraction of
    samples with L > 0 that pass the point test (`lower`) and that plus the fraction with L > 0 but the high-order
    psi at or below psi_LCFS, where the cuts are not sampled (`sliver`), to within the sampling error. The bounds
    are per cell and hold on any mesh. Returns the number of cells checked and the largest excursions above the
    upper and below the lower bound.
    '''
    frac_cut = plasma_cell_fraction(mygs,mesh_lc.shape[0])
    # The solver's first nodes are the input mesh's vertices, in the same order
    npts = mesh_pts.shape[0]
    if not np.allclose(mygs.r[:npts,:2],mesh_pts[:,:2]):
        raise ValueError('Solver nodes do not start with the input mesh vertices')
    psi_n_all = mygs.get_psi(True)
    # Distance into the plasma in normalized flux (positive inside the LCFS), for either psi convention
    sign = -1.0 if mygs._tMaker_equil[0].psi_convention == 0 else 1.0
    depth_all = sign*(psi_n_all-(1.0 if sign < 0 else 0.0))
    depth_v = depth_all[:npts]
    verts = mesh_pts[mesh_lc,:2]
    x_points = mygs.get_xpoints()[0]
    dist_x = np.min(np.linalg.norm(verts.mean(axis=1)[:,None,:]-x_points[None,:,:],axis=2),axis=1)
    sel = np.where((mesh_reg == 1) & np.any(depth_v[mesh_lc] > 0.0,axis=1) & (dist_x < radius))[0]
    # Barycentric centroids of the nsub**2 sub-triangles of a uniform subdivision
    bary = []
    for i in range(nsub):
        for j in range(nsub-i):
            bary.append([i+1.0/3.0,j+1.0/3.0,nsub-i-j-2.0/3.0])
            if i+j < nsub-1:
                bary.append([i+2.0/3.0,j+2.0/3.0,nsub-i-j-4.0/3.0])
    bary = np.array(bary)/nsub
    pts = np.einsum('sk,ckd->csd',bary,verts[sel]).reshape(-1,2)
    nsamp = bary.shape[0]
    # Point test (X-point cuts and psi > psi_LCFS) and the high-order flux at the samples; the linear
    # interpolant L of the vertex values, which bounds the cut-cell plasma part, at the samples
    passed = (mygs.get_field_eval('P').eval(pts).reshape(len(sel),nsamp) > 0.0)
    depth_ho = mygs.get_field_eval('eval',values=depth_all).eval(pts).reshape(len(sel),nsamp)
    depth_lin = np.einsum('sk,ck->cs',bary,depth_v[mesh_lc[sel]])
    in_lin = depth_lin > 0.0
    lower = (in_lin & passed).mean(axis=1)               # inside L, inside psi_LCFS and past the cuts
    sliver = (in_lin & (depth_ho <= 0.0)).mean(axis=1)   # inside L but outside psi_LCFS: cuts unknown there
    over = frac_cut[sel]-(lower+sliver)
    under = lower-frac_cut[sel]
    return {'n_xcells': int(len(sel)), 'xcell_max_over': float(over.max()), 'xcell_max_under': float(under.max())}


def plasma_cell_fraction(mygs,nc):
    '''Fraction of the area of each of the `nc` cells of the input mesh that the plasma integrals count, with the
    rule in effect (`lcfs_rule`)'''
    frac = np.zeros((nc,))
    error_string = mygs._oft_env.get_c_errorbuff()
    tokamaker_plasma_cell_fraction(mygs._tMaker_equil[0].c_ptr,nc,frac,error_string)
    if error_string.value != b'':
        raise Exception(error_string.value)
    return frac


def test_lcfs_rule_setting():
    '''`lcfs_rule` defaults to the cut-cell quadrature (1); the point test (0) is the only other value, and it
    must be an integer (NumPy integers included; floats and booleans raise ValueError)'''
    settings = tokamaker_settings()
    assert settings.lcfs_rule == 1
    for rule in (0, 1, np.int64(0), np.int32(1)):
        settings.lcfs_rule = rule
        assert settings.get_c_struct(None).lcfs_rule == rule
    for rule in (-1, 2, True, np.True_, 1.0, 0.0, '1', None):
        settings.lcfs_rule = rule
        with pytest.raises(ValueError):
            settings.get_c_struct(None)


def test_lcfs_rule_wrapper():
    '''The Fortran wrapper rejects an invalid `lcfs_rule` with an error string (as for `trace_type`) instead of
    reaching `oft_abort` at the first solve'''
    results = mp_run(run_lcfs_rule_wrapper,(),timeout=60)
    assert results is not None
    assert results[0][1] == ''
    assert 'lcfs_rule' in results[0][2]


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_ITER_eq_point_test(order):
    '''The ITER equilibrium of test_ITER_eq solved with the point test at the LCFS (`lcfs_rule = 0`): the
    quadrature changes the discrete answer only by the boundary discretization error, so global quantities and the
    plasma-coil inductances (which use the same quadrature) match the reference values of the default cut-cell
    quadrature'''
    eq_dict = {key: val for key, val in ITER_eq_dict.items() if not key.startswith('fsa_')}
    results = mp_run(run_ITER_eq_point_test,(order,))
    assert validate_dict(results,eq_dict)


@pytest.mark.coverage
def test_ITER_edge_cut_cells():
    '''Free-boundary ITER case with a finite pressure gradient at the LCFS (P' = 1 - psi_N^4 + 0.3, shape
    targets moved up by 6 cm). With the point test at the LCFS (`lcfs_rule = 0`) the source changes by a finite
    amount whenever a quadrature point crosses the boundary, and this case can end in a period-2 cycle of the Picard
    iteration instead of converging (which inputs do so depends on the platform). With cut cells it must
    converge, agree with the solution on a mesh refined by two, and give plasma integrals that change smoothly
    with psi: in a small vertical tilt of psi no step of the plasma volume stands out from the trend. The fit
    constraint integrals, the reported globals, the flux-function integral and the solved source must also agree
    with each other and with the traced LCFS (`plasma_integral_checks`), as they do when all use the same quadrature'''
    results = mp_run(run_ITER_edge_case,(1.0,))
    assert results is not None
    assert results[0]['nl_its'] > 0
    assert validate_dict(results,ITER_edge_ref_dict)
    # A jump from quadrature points crossing the LCFS would make one step many times the median
    assert results[0]['vol_step_ratio'] < 3.0
    assert check_plasma_integrals(results[0])


@pytest.mark.slow
def test_ITER_edge_cut_cells_reference():
    '''The refined-mesh reference values of test_ITER_edge_cut_cells, from a live solve'''
    results = mp_run(run_ITER_edge_case,(2.0,),timeout=180)
    assert results is not None
    assert results[0]['nl_its'] > 0
    assert validate_dict(results,ITER_edge_ref_dict)
    assert results[0]['vol_step_ratio'] < 3.0
    assert check_plasma_integrals(results[0])


@pytest.mark.coverage
def test_ITER_edge_td_balance():
    '''The time-dependent operator must hold the equilibrium of the static solve in balance: an undriven step
    (dt = 1 ms, fixed coil currents) from the cut-cell edge equilibrium of test_ITER_edge_cut_cells, with the
    time-dependent operator on the same quadrature (`lcfs_rule = 1`), changes psi by 2.9e-7 relative in one Newton
    iteration, the level of the point-test equilibrium of test_ITER_eq with point-test operators (5.9e-7). With
    the point test in the operator (`lcfs_rule = 0`), as before the time-dependent operator used cut cells, the
    same step changes psi by 9.0e-5 and takes 13 Newton iterations: a spurious transient from the mismatch, which
    the second run checks this test can see.'''
    results = mp_run(run_ITER_edge_td,(1,'td'),timeout=60)
    assert results is not None
    assert results[0]['nretry'] == 0
    assert results[0]['nl_its'] <= 2
    assert results[0]['dpsi'] < 3.E-6
    results_pt = mp_run(run_ITER_edge_td,(0,'td'),timeout=60)
    assert results_pt is not None
    assert results_pt[0]['dpsi'] > 30.0*results[0]['dpsi']


@pytest.mark.coverage
def test_ITER_edge_loopvoltage():
    '''Loop voltage (`calc_loopvoltage`, an integral over the plasma part of the cut cells) of the cut-cell edge
    equilibrium of test_ITER_edge_cut_cells for a resistivity profile, against a reference value, and against the
    point test on the same psi, which differs only by the boundary discretization (4.5e-6 relative)'''
    results = mp_run(run_ITER_edge_td,(1,'vloop'),timeout=60)
    assert validate_dict(results,{'vloop': 0.815275})
    assert abs(results[0]['vloop_point']) < 1.E-4


@pytest.mark.coverage
def test_ITER_edge_stability():
    '''Linearized axisymmetric stability (no vessel bounding-flux terms) of the cut-cell edge equilibrium of
    test_ITER_edge_cut_cells, with the plasma terms of the linearized operator on the same quadrature
    (`lcfs_rule = 1`). Without the bounding-flux terms psi_LCFS is held fixed, and so is the plasma part of each
    cut cell (no LCFS term, see test_ITER_edge_lcfs_growth).'''
    exp_dict = {'gamma': [5.23907, -2.12539, -3.48744, -5.20012, -6.70508]}
    results = mp_run(run_ITER_edge_td,(1,'stab'),timeout=60)
    assert validate_dict(results,exp_dict)


@pytest.mark.coverage
def test_ITER_edge_lcfs_growth():
    '''With a finite source at the LCFS the linearized operator needs the motion of the LCFS with psi: a contour
    integral of the source at the LCFS, which the bounding-flux terms (`include_bounds`) include for cut cells. The
    vertical growth rate of the edge case of test_ITER_edge_cut_cells must then match that of a time-dependent run
    seeded with the mode, as it does for the ITER equilibrium of test_ITER_eq, where the source vanishes at the LCFS:
    linear over time-dependent rate 0.993 and 0.986. Without the LCFS term the edge case gives 0.54 (gamma 3.56
    instead of 6.66, while the time-dependent rate stays near 6.6-6.7). The linear rate with the LCFS term changes by
    0.4% on the mesh refined by two (6.69).'''
    exp_dict = {'gamma': [6.66392, 0.812097, -3.33880, -3.33880, -5.11700]}
    results_edge = mp_run(run_ITER_growth,('edge',),timeout=120)
    assert validate_dict(results_edge,exp_dict)
    assert abs(results_edge[0]['gamma'][0]/results_edge[0]['gamma_td']-1.0) < 0.1
    results_ref = mp_run(run_ITER_growth,('ref',),timeout=120)
    assert results_ref is not None
    assert abs(results_ref[0]['gamma'][0]/results_ref[0]['gamma_td']-1.0) < 0.1


@pytest.mark.coverage
def test_DIIID_xpoint_pair_cut_cells():
    '''The X-point pair case of test_TokaMaker_xpoint_cut.py with cut cells. The second cut at the active
    X-point (across its core axis) removes a patch of private flux that the cut from the O-point alone lets into
    the plasma region; the cut-cell quadrature must apply both cuts as the point test does. This is checked cell by
    cell near the X-points (`xpoint_cell_checks`): each cut-cell fraction must lie within the bounds that a densely
    sampled point test sets, to within the sampling error (tolerance 0.02 per cell at 1600 samples). The check does
    not depend on the mesh: on the DIII-D example meshes before and after #454 the largest excursions are 2e-3 and
    4e-3; with the second cut not applied they are 0.42, and with the cut from the O-point dropped 0.12.'''
    results = mp_run(run_DIIID_xpoint_pair_cut_cells,(),timeout=60)
    assert results is not None
    results = results[0]
    assert results['nl_its'] > 0
    assert results['diverted'] and (results['nx_points'] > 1)
    assert check_plasma_integrals(results,('Ip_fit','dflux_fit','Ip_target'))
    assert results['n_xcells'] > 0
    assert results['xcell_max_over'] < 0.02
    assert results['xcell_max_under'] < 0.02
