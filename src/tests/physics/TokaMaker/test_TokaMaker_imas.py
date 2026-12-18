#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: IMAS (Data Dictionary 4.x) input and output through imas-python
import pytest
import numpy as np
from scipy.interpolate import CubicSpline
from tokamaker_testing import (mp_run, validate_dict, ITER_eq_dict, solve_ITER_reference,
                               set_ITER_constraints)
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk

imas = pytest.importorskip("imas", reason="imas-python not installed")
from OpenFUSIONToolkit.TokaMaker import imas_io  # noqa: E402


def _read_ifile(filename):
    '''Records of a double precision i-file written with `profile_derivs` and `psi_bounds`'''
    with open(filename, 'rb') as fid:
        raw = fid.read()
    recs = []
    i = 0
    while i < len(raw):
        nbytes = int(np.frombuffer(raw[i:i+4], '<i4')[0])
        recs.append(raw[i+4:i+4+nbytes])
        i += nbytes+8
    npsi, ntheta = np.frombuffer(recs[0], '<i4')
    vals = [np.frombuffer(rec, '<f8') for rec in recs[1:]]
    return {'psi': vals[0], 'F': vals[1], 'P': vals[2], 'q': vals[3], 'R': vals[4].reshape(npsi, ntheta),
            'Z': vals[5].reshape(npsi, ntheta), 'FFprime': vals[6], 'Pprime': vals[7], 'psi_bounds': vals[8]}


def _trace_averages(mygs, psi_n):
    '''Area, volume, surface area, flux-surface averages, B_min and B_max of a surface from a dense resampling of `trace_surf`'''
    pts = mygs.trace_surf(psi_n)
    pts = np.vstack((pts, pts[:1]))
    s = np.r_[0.0, np.cumsum(np.linalg.norm(np.diff(pts, axis=0), axis=1))]
    ss = np.linspace(0.0, s[-1], 20001)
    r = np.interp(ss, s, pts[:, 0])
    z = np.interp(ss, s, pts[:, 1])
    dl = np.diff(ss)
    rm = (r[1:]+r[:-1])/2.0
    zm = (z[1:]+z[:-1])/2.0
    B = np.asarray(mygs.get_field_eval('B').eval(np.column_stack((rm, zm)))).reshape(-1, 3)
    Bm = np.linalg.norm(B, axis=1)
    Bp = np.hypot(B[:, 0], B[:, 2])
    w = dl/Bp
    def fsa(vals):
        return np.sum(w*vals)/np.sum(w)

    return {
        'area': 0.5*abs(np.sum(r[:-1]*z[1:]-r[1:]*z[:-1])),
        'volume': np.pi*abs(np.sum((r[:-1]**2+r[:-1]*r[1:]+r[1:]**2)/3.0*(z[1:]-z[:-1]))),  # 2 pi int R dA (Green)
        '<1/R^2>': fsa(1.0/rm**2),
        '<R>': fsa(rm),
        '<1/R>': fsa(1.0/rm),
        'surface': 2.0*np.pi*np.sum(rm*dl),
        '<|grad psi|^2/B^2>': fsa((rm*Bp/Bm)**2),
        'B_min': Bm.min(),
        'B_max': Bm.max(),
    }


def run_output_case(fe_order, mp_q):
    mygs, EQ_obj = solve_ITER_reference(1.0, fe_order)
    if mygs is None:
        mp_q.put(None)
        return
    results = {}
    # New flux-surface averages against direct evaluation on traced surfaces
    fsa = mygs.get_fsa(psi=np.r_[0.25, 0.5, 0.9])
    for i, psi_n in enumerate((0.25, 0.5, 0.9)):
        ref = _trace_averages(mygs, psi_n)
        for key in ('area', 'surface', '<|grad psi|^2/B^2>', 'B_min', 'B_max'):
            results['fsa_err_{0}_{1}'.format(key, i)] = abs(fsa[key][i]-ref[key])/abs(ref[key])
    # Write, validate, and read back
    eq_ids = imas_io.equilibrium_to_imas(mygs, 1.5)
    pf_ids = imas_io.pf_active_to_imas(mygs, 1.5)
    eq_ids.validate()
    pf_ids.validate()
    imas_io.save_imas('imas_test.nc', [eq_ids, pf_ids])
    # Written as DD 3.41 (for codes that read DD 3, eg. GPEC): converted on writing to COCOS 11, the IDSs themselves unchanged
    imas_io.save_imas('imas_test_dd341.nc', [eq_ids, pf_ids], dd_version='3.41.0')
    mygs.save_equilibrium('imas_test_method_dd341.nc', 1.5, dd_version='3.41.0')
    eq341 = {}
    for name in ('imas_test_dd341.nc', 'imas_test_method_dd341.nc'):
        with imas.DBEntry(name, 'r', dd_version='3.41.0') as entry:
            eq341[name] = entry.get('equilibrium', autoconvert=False)
    ts4, ts3 = eq_ids.time_slice[0], eq341['imas_test_dd341.nc'].time_slice[0]
    results['dd341_versions'] = [imas.util.get_data_dictionary_version(ids) for ids in (eq_ids, *eq341.values())]
    flipped = [(ts3.global_quantities.psi_axis, ts4.global_quantities.psi_axis),
               (ts3.global_quantities.psi_boundary, ts4.global_quantities.psi_boundary),
               (ts3.profiles_1d.psi, ts4.profiles_1d.psi),
               (ts3.profiles_1d.dpressure_dpsi, ts4.profiles_1d.dpressure_dpsi),
               (ts3.profiles_2d[0].psi, ts4.profiles_2d[0].psi),
               (ts3.profiles_2d[1].psi, ts4.profiles_2d[1].psi)]
    results['dd341_psi_err'] = max(np.max(np.abs(np.asarray(a)+np.asarray(b))) for a, b in flipped)
    results['dd341_renamed_err'] = max(np.max(np.abs(np.asarray(ts3.profiles_1d.j_tor)-np.asarray(ts4.profiles_1d.j_phi))),
                                       np.max(np.abs(np.asarray(ts3.profiles_2d[0].b_field_tor)-np.asarray(ts4.profiles_2d[0].b_field_phi))))
    results['dd341_method_ip_err'] = abs(float(eq341['imas_test_method_dd341.nc'].time_slice[0].global_quantities.ip)
                                         - float(ts3.global_quantities.ip))
    eq_ids = imas_io.load_imas('imas_test.nc', 'equilibrium')
    pf_ids = imas_io.load_imas('imas_test.nc', 'pf_active')
    # Older DD 4 version: fields new in 4.1 are skipped, and the file is written with that version
    eq40 = imas_io.equilibrium_to_imas(mygs, 1.5, dd_version='4.0.0')
    pf40 = imas_io.pf_active_to_imas(mygs, 1.5, dd_version='4.0.0')
    eq40.validate()
    imas_io.save_imas('imas_test_dd40.nc', [eq40, pf40])
    results['dd40_version'] = imas.util.get_data_dictionary_version(imas_io.load_imas('imas_test_dd40.nc', 'equilibrium'))
    # The vacuum field is read from the solved field, not the cached F0 property (stale after a fitF0 reconstruction)
    F0_save = EQ_obj._F0
    EQ_obj._F0 = 0.5*F0_save
    eq_stale = imas_io.equilibrium_to_imas(EQ_obj, 1.5, npsi=16, nr=16, nz=16)
    EQ_obj._F0 = F0_save
    results['b0_err'] = abs(float(eq_stale.vacuum_toroidal_field.b0[0])*float(eq_stale.vacuum_toroidal_field.r0)-F0_save)
    # Convenience method writes the same equilibrium
    mygs.save_equilibrium('imas_test_method.nc', 1.5)
    results['method_ip_err'] = abs(float(imas_io.load_imas('imas_test_method.nc', 'equilibrium').time_slice[0].global_quantities.ip)
                                   - float(eq_ids.time_slice[0].global_quantities.ip))
    ts = eq_ids.time_slice[0]
    gq = ts.global_quantities
    p1 = ts.profiles_1d
    p2 = ts.profiles_2d[0]
    results['time'] = float(eq_ids.time[0])
    results['Ip'] = float(gq.ip)
    results['q_95'] = float(gq.q_95)
    results['vol'] = float(gq.volume)
    results['beta_tor'] = 100.0*float(gq.beta_tor)
    results['W_MHD'] = float(gq.energy_mhd)
    # Profiles against get_profiles/get_fsa on the same grid (COCOS 7 -> 17: psi x 2pi, d/dpsi / 2pi)
    psi_n = np.asarray(p1.psi_norm)
    _, f, fp, p, pp = EQ_obj.get_profiles(psi=psi_n)
    results['prof_err_psi'] = np.max(np.abs(np.asarray(p1.psi)-2.0*np.pi*EQ_obj.psinorm_to_absolute(psi_n)))/abs(gq.psi_axis)
    results['prof_err_ffp'] = np.max(np.abs(np.asarray(p1.f_df_dpsi)*2.0*np.pi-f*fp))/np.max(np.abs(f*fp))
    results['prof_err_pp'] = np.max(np.abs(np.asarray(p1.dpressure_dpsi)*2.0*np.pi-pp))/np.max(np.abs(pp))
    # Geometry and averages against direct evaluation on traced profile surfaces
    for k in (32, 64, 120):
        ref = _trace_averages(mygs, psi_n[k])
        for key, ids_val in (('volume', p1.volume), ('area', p1.area), ('surface', p1.surface), ('<1/R^2>', p1.gm1),
                             ('<R>', p1.gm8), ('<1/R>', p1.gm9), ('B_min', p1.b_field_min), ('B_max', p1.b_field_max)):
            results['trace_err_{0}_{1}'.format(key, k)] = abs(float(ids_val[k])-ref[key])/abs(ref[key])
    # Toroidal flux against the integral of q dpsi (COCOS 17: q = dPhi/dpsi, with psi in Wb)
    psi_w = np.asarray(p1.psi)
    q_ids = np.asarray(p1.q)
    phi_q = np.sum(0.5*(q_ids[1:]+q_ids[:-1])*np.diff(psi_w))
    results['phi_err'] = abs(abs(float(p1.phi[-1]))-abs(phi_q))/abs(phi_q)
    # Exact plasma current from the IMAS j_phi (dI/dA) to the boundary surface, within the LCFS padding
    results['Ip_jphi'] = float(np.trapezoid(p1.j_phi, p1.area)) if hasattr(np, 'trapezoid') else float(np.trapz(p1.j_phi, p1.area))
    results['all_finite'] = all(np.all(np.isfinite(np.asarray(getattr(p1, key)))) for key in (
        'psi', 'phi', 'q', 'f', 'pressure', 'f_df_dpsi', 'dpressure_dpsi', 'j_phi', 'j_parallel', 'volume', 'area',
        'surface', 'gm1', 'gm2', 'gm3', 'gm4', 'gm5', 'gm6', 'gm7', 'gm8', 'gm9', 'rho_tor', 'r_inboard', 'r_outboard',
        'elongation', 'triangularity_upper', 'triangularity_lower', 'trapped_fraction', 'b_field_min', 'b_field_max'))
    # COCOS 17: B_R = -dpsi/dZ/(2 pi R) and B_Z = dpsi/dR/(2 pi R), with B from TokaMaker
    r_grid = np.asarray(p2.grid.dim1)
    z_grid = np.asarray(p2.grid.dim2)
    dpsi_dr, dpsi_dz = np.gradient(np.asarray(p2.psi), r_grid, z_grid)
    r2d = np.meshgrid(r_grid, z_grid, indexing='ij')[0]
    # (RMS relative error: finite differences are inaccurate where the current density jumps; a sign or 2 pi error is O(1))
    inner = (slice(2, -2), slice(2, -2))
    bscale = np.sqrt(np.mean((np.asarray(p2.b_field_r)**2+np.asarray(p2.b_field_z)**2)[inner]))
    results['cocos_err_br'] = np.sqrt(np.mean((-dpsi_dz/(2.0*np.pi*r2d)-np.asarray(p2.b_field_r))[inner]**2))/bscale
    results['cocos_err_bz'] = np.sqrt(np.mean((dpsi_dr/(2.0*np.pi*r2d)-np.asarray(p2.b_field_z))[inner]**2))/bscale
    # The rectangular grid is the gEQDSK content: same grid and flux (x 2 pi) as save_eqdsk
    mygs.save_eqdsk('imas_test.geqdsk', nr=r_grid.shape[0], nz=z_grid.shape[0])
    gfile = read_eqdsk('imas_test.geqdsk')
    results['geqdsk_grid_err'] = max(abs(r_grid[0]-gfile['rleft']), abs(r_grid[-1]-r_grid[0]-gfile['rdim']),
                                     abs(z_grid[-1]-z_grid[0]-gfile['zdim']), abs(0.5*(z_grid[0]+z_grid[-1])-gfile['zmid']))
    results['geqdsk_psi_err'] = np.max(np.abs(np.asarray(p2.psi)/(2.0*np.pi)-np.asarray(gfile['psirz']).T))/abs(gfile['psimag'])
    # Safety factor against the gEQDSK file's (traced separately, on uniform psi_N to the same padded boundary),
    # interpolated with a spline in psi_N on the IDS surfaces from the second one out (they are packed towards the
    # LCFS, as in the i-file, so the first interval from the extrapolated axis value is coarse)
    psi_n_g = np.linspace(0.0, psi_n[-1], gfile['qpsi'].shape[0])
    q_g = np.asarray(gfile['qpsi'])
    outer = psi_n_g >= psi_n[2]
    q_interp = CubicSpline(psi_n, q_ids)(psi_n_g[outer])
    results['geqdsk_q_err'] = np.max(np.abs(q_interp-q_g[outer])/np.abs(q_g[outer]))
    results['geqdsk_q_edge_err'] = abs(q_ids[-1]-q_g[-1])/abs(q_g[-1])
    # Positive Ip: COCOS 17 flux decreases from the axis, so the O-point is a maximum
    results['psi_decreasing'] = bool(gq.psi_axis > gq.psi_boundary)
    # Inverse grid: on the profile surfaces, points lie on their flux surface, DD angle orientation
    inv = ts.profiles_2d[1]
    r_inv, z_inv = np.asarray(inv.r), np.asarray(inv.z)
    theta = np.asarray(inv.grid.dim2)
    psi_inv = np.asarray(EQ_obj.get_field_eval('PSI').eval(np.column_stack((r_inv[1:].reshape(-1), z_inv[1:].reshape(-1))))).reshape(r_inv[1:].shape)
    psi_n_inv = (psi_inv-EQ_obj.psi_bounds[1])/(EQ_obj.psi_bounds[0]-EQ_obj.psi_bounds[1])
    results['inv_grid_type'] = int(inv.grid_type.index.value)
    results['inv_dim1_err'] = float(np.max(np.abs(np.asarray(inv.grid.dim1)**2-psi_n)))
    results['inv_psi_err'] = float(np.max(np.abs(psi_n_inv-psi_n[1:, None])))
    results['inv_psi_field_err'] = float(np.max(np.abs(np.asarray(inv.psi)[:, 0]-np.asarray(p1.psi))))
    r_ax, z_ax = EQ_obj.o_point
    quarter = theta.shape[0]//4
    results['inv_orientation'] = bool((r_inv[-1, 0] > r_ax) and (abs(z_inv[-1, 0]-z_ax) < 1.E-6)
                                      and (z_inv[-1, quarter] < z_ax))
    results['inv_axis'] = bool(np.allclose(r_inv[0], r_ax) and np.allclose(z_inv[0], z_ax))
    # Parity with save_ifile (same default options): identical surfaces and profiles, with the angle reversed to the
    # Data Dictionary orientation and the repeated periodic point dropped
    mygs.save_ifile('imas_test.ifile', profile_derivs=True, psi_bounds=True)
    ifile = _read_ifile('imas_test.ifile')
    nth = ifile['R'].shape[1]-1
    order = np.mod(-np.arange(nth), nth)
    psi_lcfs_ifile = ifile['psi_bounds'][1]
    results['ifile_parity'] = {
        'psi': np.array_equal(np.asarray(p1.psi), 2.0*np.pi*ifile['psi']),
        'f': np.array_equal(np.asarray(p1.f), ifile['F']),
        'pressure': np.array_equal(np.asarray(p1.pressure), ifile['P']),
        'q': np.array_equal(np.asarray(p1.q), ifile['q']),
        'f_df_dpsi': np.array_equal(np.asarray(p1.f_df_dpsi), ifile['FFprime']/(2.0*np.pi)),
        'dpressure_dpsi': np.array_equal(np.asarray(p1.dpressure_dpsi), ifile['Pprime']/(2.0*np.pi)),
        'r': np.array_equal(r_inv, ifile['R'][:, order]),
        'z': np.array_equal(z_inv, ifile['Z'][:, order]),
        'lcfs': abs(2.0*np.pi*psi_lcfs_ifile-(float(gq.psi_axis)+(float(p1.psi[-1])-float(gq.psi_axis))
                                             / float(p1.psi_norm[-1]))) < 1.E-10*abs(float(gq.psi_axis)),
    }
    # Packed towards the LCFS: the outermost surfaces are much closer together than the innermost ones
    results['edge_packed'] = bool((psi_n[-1]-psi_n[-2]) < 0.01*(psi_n[2]-psi_n[1]))
    results['psi_boundary_err'] = abs(float(gq.psi_boundary)-float(ts.boundary.psi))
    results['psi_mag_axis_err'] = abs(float(gq.psi_magnetic_axis)-float(gq.psi_axis))
    results['o_point_type'] = int(ts.contour_tree.node[0].critical_type.value)
    results['n_xpoints'] = len(ts.contour_tree.node)-1
    # Primary X-point first (node 1): the one on the LCFS (profiles_1d.psi_norm is normalized to it), at the lowest
    # normalized flux; boundary.psi_norm is normalized to its flux (the separatrix), the LCFS when diverted
    psi_lcfs_ids = float(gq.psi_axis)+(float(p1.psi[-1])-float(gq.psi_axis))/float(p1.psi_norm[-1])
    xpt_psin = [(float(node.psi)-float(gq.psi_axis))/(psi_lcfs_ids-float(gq.psi_axis)) for node in list(ts.contour_tree.node)[1:]]
    results['xpt_primary_err'] = abs(xpt_psin[0]-1.0)
    results['xpt_sorted'] = bool(np.all(np.diff(xpt_psin) >= 0.0))
    psi_sep = float(ts.contour_tree.node[1].psi)
    results['bnd_psi_norm_err'] = abs(float(ts.boundary.psi_norm)
                                      - (float(gq.psi_boundary)-float(gq.psi_axis))/(psi_sep-float(gq.psi_axis)))
    results['bnd_psi_norm_diverted_err'] = abs(float(ts.boundary.psi_norm)-0.99)
    # Coil currents
    currents, _ = EQ_obj.get_coil_currents()
    results['coil_err'] = max(abs(float(coil.current.data[0])-currents[str(coil.name)]) for coil in pf_ids.coil)/max(
        abs(val) for val in currents.values())
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("fe_order", (2, 3))
def test_imas_output(fe_order):
    '''Equilibrium and pf_active IDSs of the ITER reference equilibrium: written, validated, and read back from netCDF;
    globals and profiles match TokaMaker, the field satisfies COCOS 17, and the new flux-surface averages match
    direct evaluation on traced surfaces'''
    results = mp_run(run_output_case, (fe_order,), timeout=120)
    assert results is not None
    res = results[0]
    exp = {key: ITER_eq_dict[key] for key in ('Ip', 'q_95', 'vol', 'W_MHD', 'beta_tor')}
    exp['time'] = 1.5
    exp['Ip_jphi'] = ITER_eq_dict['Ip']
    assert validate_dict(results, exp, {'Ip_jphi': 2.E-3, 'q_95': 2.E-2})
    for key, val in res.items():
        if key.startswith('fsa_err_'):
            assert val < 1.E-4, key
    for key in ('prof_err_psi', 'prof_err_ffp', 'prof_err_pp', 'coil_err'):
        assert res[key] < 1.E-10, key
    for key, val in res.items():
        if key.startswith('trace_err_'):
            assert val < 1.E-4, key
    assert res['phi_err'] < 1.E-3
    assert res['geqdsk_q_err'] < 5.E-4
    assert res['geqdsk_q_edge_err'] < 1.E-6
    assert res['cocos_err_br'] < 1.E-2
    assert res['cocos_err_bz'] < 1.E-2
    assert res['all_finite']
    assert res['method_ip_err'] == 0.0
    assert res['dd40_version'] == '4.0.0'
    assert res['dd341_versions'][0][0] == '4' and res['dd341_versions'][1:] == ['3.41.0', '3.41.0']
    assert res['dd341_psi_err'] == 0.0
    assert res['dd341_renamed_err'] == 0.0
    assert res['dd341_method_ip_err'] == 0.0
    assert res['b0_err'] < 1.E-10
    assert res['psi_boundary_err'] == 0.0
    assert res['psi_mag_axis_err'] == 0.0
    assert res['psi_decreasing']
    assert res['geqdsk_grid_err'] < 1.E-6
    assert res['geqdsk_psi_err'] < 1.E-6
    assert res['inv_grid_type'] == 23
    assert res['inv_dim1_err'] < 1.E-12
    assert res['inv_psi_err'] < 1.E-4
    assert res['inv_psi_field_err'] < 1.E-12
    assert res['inv_orientation']
    assert res['inv_axis']
    assert all(res['ifile_parity'].values()), res['ifile_parity']
    assert res['edge_packed']
    assert res['o_point_type'] == 2
    assert res['n_xpoints'] >= 1
    assert res['xpt_primary_err'] < 1.E-6
    assert res['xpt_sorted']
    assert res['bnd_psi_norm_err'] < 1.E-12
    assert res['bnd_psi_norm_diverted_err'] < 1.E-6


def run_profiles_case(mp_q):
    mygs, EQ_obj = solve_ITER_reference(1.0, 2)
    if mygs is None:
        mp_q.put(None)
        return
    eq_ids = imas_io.equilibrium_to_imas(mygs, 0.0)
    pf_ids = imas_io.pf_active_to_imas(mygs, 0.0)
    ref = mygs.get_stats(li_normalization='ITER')
    # Re-solve from the IDS profiles, targets and boundary (the padded boundary surface is inside the LCFS: the
    # X-point is held by the saddle constraint, not in the same isoflux group)
    inputs = imas_io.profiles_from_imas(eq_ids)
    currents = imas_io.coil_currents_from_imas(pf_ids, mygs)
    ref_currents, _ = EQ_obj.get_coil_currents()
    set_ITER_constraints(mygs)
    mygs.set_profiles(**inputs['profiles'])
    mygs.set_targets(**inputs['targets'])
    mygs.set_isoflux(inputs['isoflux'][::4])
    mygs.set_coil_currents(currents)
    mygs.init_psi(6.3, 0.5, 2.0, 1.4, 0.0)
    mygs.solve()
    results = mygs.get_stats(li_normalization='ITER')
    results['F0_err'] = abs(inputs['F0']-5.3*6.2)
    results['coil_keys'] = sorted(currents.keys()) == sorted(mygs.coil_sets.keys())
    results['coil_err'] = max(abs(currents[name]-ref_currents[name]) for name in ref_currents)/max(
        abs(val) for val in ref_currents.values())
    # Profiles reach the LCFS, extended from the padded boundary
    pp = inputs['profiles']['pp_prof']
    _, _, _, _, pp_edge = EQ_obj.get_profiles(psi=np.r_[0.0, 1.0])
    results['pp_edge_x'] = float(pp['x'][-1])
    results['pp_edge_err'] = abs(float(pp['y'][-1])-pp_edge[1]/pp_edge[0])
    results['ref'] = {key: ref[key] for key in ('Ip', 'q_95', 'vol', 'l_i', 'P_ax')}
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_imas_profiles():
    '''The pf_active coil currents read back exactly, and re-solving the ITER case from the profiles, targets and
    boundary of its own equilibrium IDS (starting from those currents) reproduces it'''
    results = mp_run(run_profiles_case, (), timeout=180)
    assert results is not None
    res = results[0]
    assert validate_dict(results, res['ref'], {'q_95': 2.E-2, 'l_i': 2.E-2})
    assert res['F0_err'] < 1.E-10
    assert res['coil_keys']
    assert res['coil_err'] < 1.E-12
    assert res['pp_edge_x'] == 1.0
    assert res['pp_edge_err'] < 1.E-2


def run_torax_case(mp_q):
    from torax._src.geometry import imas as torax_imas
    mygs, EQ_obj = solve_ITER_reference(1.0, 2)
    if mygs is None:
        mp_q.put(None)
        return
    eq_ids = imas_io.equilibrium_to_imas(mygs, 0.0)
    geo = torax_imas.IMASConfig(equilibrium_object=eq_ids)._build_geometry()
    p1 = eq_ids.time_slice[0].profiles_1d
    mp_q.put([{
        'vol_err': abs(float(np.asarray(geo.volume_face)[-1])-p1.volume[-1])/p1.volume[-1],
        'phi_err': abs(float(np.asarray(geo.Phi_face)[-1])-abs(p1.phi[-1]))/abs(p1.phi[-1]),
    }])
    oftpy_dump_cov()


def test_imas_torax():
    '''TORAX's IMAS geometry loader accepts the TokaMaker equilibrium IDS'''
    pytest.importorskip("torax", reason="TORAX not installed")
    results = mp_run(run_torax_case, (), timeout=300)
    assert results is not None
    assert results[0]['vol_err'] < 1.E-3
    assert results[0]['phi_err'] < 1.E-3


def test_imas_dd3_rejected():
    '''IDSs from Data Dictionary 3.x are rejected'''
    eq3 = imas.IDSFactory("3.42.0").equilibrium()
    with pytest.raises(ValueError, match="Data Dictionary 4"):
        imas_io.check_dd4(eq3)
    with pytest.raises(ValueError, match="Data Dictionary 4"):
        imas_io.profiles_from_imas(eq3)


def _simple_equilibrium_ids(ip=1.E6, ffp=None):
    eq = imas.IDSFactory().equilibrium()
    eq.ids_properties.homogeneous_time = 1
    eq.time = [0.0]
    eq.vacuum_toroidal_field.r0 = 2.0
    eq.vacuum_toroidal_field.b0 = [3.0]
    eq.time_slice.resize(1)
    ts = eq.time_slice[0]
    ts.global_quantities.ip = ip
    ts.profiles_1d.psi_norm = [0.0, 0.5, 1.0]
    ts.profiles_1d.f_df_dpsi = [0.0, 0.0, 0.0] if ffp is None else ffp
    ts.profiles_1d.dpressure_dpsi = [-2.0, -1.0, 0.0]
    ts.profiles_1d.pressure = [1.E5, 5.E4, 0.0]
    return eq


def test_imas_profile_inputs():
    '''Zero FF' profiles stay zero, F0 comes from vacuum_toroidal_field, and negative Ip is rejected'''
    inputs = imas_io.profiles_from_imas(_simple_equilibrium_ids())
    assert np.all(inputs['profiles']['ffp_prof']['y'] == 0.0)
    assert np.allclose(inputs['profiles']['pp_prof']['y'], [1.0, 0.5, 0.0])
    assert inputs['F0'] == 6.0
    with pytest.raises(ValueError, match="Ip > 0"):
        imas_io.profiles_from_imas(_simple_equilibrium_ids(ip=-1.E6))


def test_imas_heterogeneous_time():
    '''Equilibrium slices and pf_active currents with their own times (heterogeneous mode): the data nearest the
    requested time is used, and coils are matched by name or upper-case name'''
    eq = _simple_equilibrium_ids()
    eq.ids_properties.homogeneous_time = 0
    eq.time = [0.0, 1.0]
    eq.vacuum_toroidal_field.b0 = [3.0, 4.0]
    eq.time_slice.resize(2, keep=True)
    eq.time_slice[0].time = 0.0
    ts = eq.time_slice[1]
    ts.time = 1.0
    ts.global_quantities.ip = 2.E6
    ts.profiles_1d.psi_norm = [0.0, 0.5, 1.0]
    ts.profiles_1d.f_df_dpsi = [0.0, 0.0, 0.0]
    ts.profiles_1d.dpressure_dpsi = [-2.0, -1.0, 0.0]
    ts.profiles_1d.pressure = [2.E5, 1.E5, 0.0]
    late = imas_io.profiles_from_imas(eq, time=0.9)
    assert late['targets']['Ip'] == 2.E6
    assert late['F0'] == 8.0
    assert imas_io.profiles_from_imas(eq, time=0.1)['targets']['Ip'] == 1.E6
    pf = imas.IDSFactory().pf_active()
    pf.ids_properties.homogeneous_time = 0
    pf.coil.resize(3)
    for coil, name, times, data in zip(pf.coil, ('PF1', 'cs1', 'other'), ([0.0, 1.0], [0.0, 0.5, 1.0], [0.0]),
                                       ([1.0, 2.0], [3.0, 4.0, 5.0], [6.0])):
        coil.name = name
        coil.current.time = times
        coil.current.data = data

    class _Coils:
        coil_sets = {'PF1': {}, 'CS1': {}}

    assert imas_io.coil_currents_from_imas(pf, _Coils(), time=0.6) == {'PF1': 2.0, 'CS1': 4.0}


def test_imas_save_mixed_versions():
    '''IDSs of different Data Dictionary versions cannot be written to one entry'''
    eq = imas.IDSFactory('4.0.0').equilibrium()
    pf = imas.IDSFactory('4.1.1').pf_active()
    with pytest.raises(ValueError, match="same Data Dictionary version"):
        imas_io.save_imas('mixed.nc', [eq, pf])


def test_imas_profile_coordinates():
    '''Without psi_norm, the profile coordinate is recovered relative to the LCFS: with boundary.psi_norm (normalized to
    the separatrix) when diverted, else taking the selected boundary as the LCFS; profiles are extended to it; npsi is
    bounded'''
    eq = _simple_equilibrium_ids(ffp=[1.0, 0.5, 0.0])
    ts = eq.time_slice[0]
    ts.profiles_1d.psi_norm = []
    ts.profiles_1d.psi = [10.0, 5.0, 0.0]
    ts.global_quantities.psi_axis = 10.0
    ts.global_quantities.psi_boundary = 0.0
    ts.boundary.psi_norm = 0.99
    ts.boundary.type = 0  # Limited: the separatrix is not the LCFS
    assert np.allclose(imas_io.profiles_from_imas(eq)['profiles']['ffp_prof']['x'], [0.0, 0.5, 1.0])
    ts.boundary.type = 1  # Diverted
    ffp = imas_io.profiles_from_imas(eq)['profiles']['ffp_prof']
    assert np.allclose(ffp['x'], [0.0, 0.495, 0.99, 1.0])  # Extended from the padded boundary to the LCFS
    assert np.allclose(ffp['y'], [1.0, 0.5, 0.0, -1.0/99.0])
    # DD 4.1 fields only: psi_magnetic_axis and boundary.psi (global psi_boundary is obsolescent)
    ts.global_quantities.psi_axis = imas.ids_defs.EMPTY_FLOAT
    ts.global_quantities.psi_boundary = imas.ids_defs.EMPTY_FLOAT
    ts.global_quantities.psi_magnetic_axis = 10.0
    ts.boundary.psi = 0.0
    assert np.allclose(imas_io.profiles_from_imas(eq)['profiles']['ffp_prof']['x'], [0.0, 0.495, 0.99, 1.0])
    ts.boundary.psi = imas.ids_defs.EMPTY_FLOAT
    with pytest.raises(ValueError, match="psi_boundary, psi"):
        imas_io.profiles_from_imas(eq)
    with pytest.raises(ValueError, match="npsi"):
        imas_io.equilibrium_to_imas(None, 0.0, npsi=3)


def run_psiscale_case(mp_q):
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
    from OpenFUSIONToolkit.TokaMaker.reconstruction import reconstruction
    from OpenFUSIONToolkit.TokaMaker.util import create_isoflux, create_power_flux_fun
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma', 0.05, 'plasma')
    gs_mesh.add_polygon(create_isoflux(40, 1.0, 0.0, 0.4, 1.4, 0.2), 'plasma')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, order=2, F0=1.0)
    mygs.set_profiles(ffp_prof=create_power_flux_fun(40, 1.5, 2.0), pp_prof=create_power_flux_fun(40, 2.0, 1.5))
    mygs.set_targets(Ip=1.E5, pax=1.E3)
    mygs.init_psi(1.0, 0.0, 0.4, 1.4, 0.2)
    mygs.solve()
    results = {}
    # Exports before the fit; the rectangular grid extends past the fixed boundary (outside the mesh) as in save_eqdsk
    eq_ids = imas_io.equilibrium_to_imas(mygs, 0.0, npsi=16, nr=16, nz=16)
    p2 = eq_ids.time_slice[0].profiles_2d[0]
    results['rect_finite'] = all(np.all(np.isfinite(np.asarray(getattr(p2, key)))) for key in (
        'psi', 'b_field_r', 'b_field_phi', 'b_field_z'))
    mygs.save_eqdsk('imas_fixed.geqdsk', nr=16, nz=16)
    gfile = read_eqdsk('imas_fixed.geqdsk')
    results['no_separatrix'] = not eq_ids.time_slice[0].boundary.psi_norm.has_value  # No X-point: no separatrix
    results['rect_extent_err'] = max(abs(p2.grid.dim1[0]-gfile['rleft']), abs(p2.grid.dim1[-1]-p2.grid.dim1[0]-gfile['rdim']),
                                     abs(p2.grid.dim2[-1]-p2.grid.dim2[0]-gfile['zdim']))
    # Fixed-boundary fit of a 20% higher plasma current with no current target fits the flux scale
    Ip0 = mygs.get_stats()['Ip']
    myrecon = reconstruction(mygs)
    myrecon.set_Ip(1.2*Ip0, 0.01*Ip0)
    mygs.set_targets(Ip=myOFT.float_disable_flag, pax=myOFT.float_disable_flag)
    myrecon.settings.fitP = False
    myrecon.settings.fitF = False
    myrecon.settings.pm = False
    myrecon.reconstruct()
    results['Ip_ratio'] = mygs.get_stats()['Ip']/Ip0
    # Rejected for both the solver's flux offset and one with the axis flux near zero
    rejected = []
    for offset in (0.0, mygs.psi_bounds[1]):
        mygs.set_psi(mygs.get_psi(False)-offset, update_bounds=True)
        try:
            imas_io.equilibrium_to_imas(mygs, 0.0, npsi=16, nr=16, nz=16)
            rejected.append(False)
        except ValueError as err:
            rejected.append('psiscale' in str(err))
    results['rejected'] = rejected
    results['axis_flux'] = float(mygs.psi_bounds[1])
    mp_q.put([results])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_imas_fitted_flux_scale():
    '''A fixed-boundary equilibrium has a finite rectangular grid spanning the gEQDSK extent; once its flux scale is
    fitted in a reconstruction it is rejected, whatever its flux offset'''
    results = mp_run(run_psiscale_case, (), timeout=120)
    assert results is not None
    res = results[0]
    assert abs(res['Ip_ratio']-1.2) < 1.E-3
    assert res['rejected'] == [True, True]
    assert res['rect_finite']
    assert res['no_separatrix']
    assert res['rect_extent_err'] < 1.E-6
    assert abs(res['axis_flux']) < 1.E-10


def test_imas_input_validation():
    '''Incomplete equilibrium inputs fail at import, naming the field'''
    eq = _simple_equilibrium_ids()
    eq.vacuum_toroidal_field.r0 = imas.ids_defs.EMPTY_FLOAT
    with pytest.raises(ValueError, match="r0"):
        imas_io.profiles_from_imas(eq)
    eq = _simple_equilibrium_ids()
    eq.time_slice[0].profiles_1d.dpressure_dpsi = [-2.0, -1.0]
    with pytest.raises(ValueError, match="dpressure_dpsi"):
        imas_io.profiles_from_imas(eq)
