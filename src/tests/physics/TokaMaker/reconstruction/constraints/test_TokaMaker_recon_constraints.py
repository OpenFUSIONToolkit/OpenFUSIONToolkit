#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: reconstruction constraint types (MSE, finite-length Mirnov, coil currents, saddle loops, pressure
# inside and outside the plasma, used flag, off-mesh report, error file, constraint file precision), checked against
# the closed-form field of a current filament, on the solved ITER reference equilibrium and in pure Python
import contextlib
import ctypes
import io
from unittest.mock import Mock

import numpy as np
import pytest

from tokamaker_testing import mp_run, solve_ITER_reference
from OpenFUSIONToolkit.util import mu0
from OpenFUSIONToolkit.TokaMaker.reconstruction import MSE_con, MSE_con_id, reconstruction

# Measurement points inside the plasma of the ITER reference equilibrium (exact in the constraint file format)
mse_points = np.array([[5.0, 0.5], [6.0, 0.5], [7.0, 0.5], [7.75, 0.25], [6.5, 1.5]])
# Two coefficient sets: a two-term set (c_0 B_Z / c_6 B_phi) and one with all nine terms nonzero
mse_coef_sets = [
    [0.75, 0.0, 0.0, 0.0, 0.0, 0.0, -0.625, 0.0, 0.0],
    [0.8, -0.1, 0.05, 2.5E-7, 0.15, 0.2, -0.9, -1.5E-7, 3.0E-7]
]


#============================================================================
# Closed form: vacuum field of one small coil
#============================================================================
# Coil (center R, Z, width, height) [m] and current [A]; vacuum F = R B_phi [T m]
fil_coil = (0.5, 0.0, 0.02, 0.02)
fil_current = 2.0E4
fil_F0 = 0.5
fil_flux_pts = [[0.75, 0.0], [0.5, 0.2], [0.3, -0.15], [0.8, 0.3]]
fil_mirnovs = [([0.75, 0.1], [1.0, 0.0, 0.0]), ([0.75, 0.1], [0.0, 0.0, 1.0]), ([0.65, -0.2], [0.6, 0.0, 0.8]),
               ([0.65, -0.2], [0.0, 1.0, 0.0])]
# Finite-length probes (center, normal, signed length, n_avg)
fil_finite = [([0.75, 0.1], [0.6, 0.0, 0.8], 0.1, 8), ([0.75, 0.1], [0.6, 0.0, 0.8], -0.1, 8),
              ([0.3, 0.2], [0.0, 0.0, 1.0], 0.15, 5)]
fil_saddle = ([0.75, 0.15], [0.6, -0.25], 0.5)  # legs and toroidal width [rad]
fil_mse_pt = [0.7, 0.05]
# MSE rows (coefficients c_0..c_8 in IMAS order, E_R, E_Z, quantity): B_Z/B_phi by hand, the same with an
# electric field term, all nine coefficients, and the angle
fil_mse = [([1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0, 0.0], 0.0, 0.0, 'tan'),
           ([1.0, 0.0, 0.0, 1.0, 0.0, 0.0, 1.0, 0.0, 0.0], 3.0E-3, 0.0, 'tan'),
           ([0.8, -0.1, 0.05, 0.5, 0.15, 0.2, -0.9, -0.3, 0.6], 1.0E-2, -2.0E-2, 'tan'),
           ([0.8, -0.1, 0.05, 0.5, 0.15, 0.2, -0.9, -0.3, 0.6], 1.0E-2, -2.0E-2, 'angle')]
fil_coil_err = 1.0E2


def filament_psi_B(R, Z, Rc, Zc, current):
    '''Poloidal flux per radian psi = R A_phi [Wb/rad] and field (B_R, B_Z) [T] of a circular filament of
    radius Rc at height Zc carrying `current` [A] in the +phi direction (closed form with complete elliptic integrals;
    J. D. Jackson, Classical Electrodynamics, 3rd ed., Sec. 5.5)'''
    from scipy.special import ellipe, ellipk
    dz = Z - Zc
    m = 4.0*Rc*R/((Rc + R)**2 + dz**2)
    K, E = ellipk(m), ellipe(m)
    c = mu0*current/(2.0*np.pi)
    root = np.sqrt((Rc + R)**2 + dz**2)
    psi = 2.0*c*np.sqrt(Rc*R)/np.sqrt(m)*((1.0 - 0.5*m)*K - E)
    B_R = c*dz/(R*root)*(-K + (Rc**2 + R**2 + dz**2)/((Rc - R)**2 + dz**2)*E)
    B_Z = c/root*(K + (Rc**2 - R**2 - dz**2)/((Rc - R)**2 + dz**2)*E)
    return psi, B_R, B_Z


def coil_psi_B(pts):
    '''Flux per radian and (B_R, B_Z) of the rectangular coil with uniform current density, summed over filaments
    at 8 x 8 Gauss-Legendre points of its cross-section'''
    x, w = np.polynomial.legendre.leggauss(8)
    Rc, Zc, dR, dZ = fil_coil
    out = np.zeros((len(pts), 3))
    for xi, wi in zip(x, w):
        for xj, wj in zip(x, w):
            for k, (R, Z) in enumerate(pts):
                out[k, :] += 0.25*wi*wj*np.array(filament_psi_B(R, Z, Rc + 0.5*dR*xi, Zc + 0.5*dZ*xj, fil_current))
    return out


def run_filament_case(mp_q):
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
    from OpenFUSIONToolkit.TokaMaker.util import create_power_flux_fun
    gs_mesh = gs_Domain(rextent=1.0, zextents=[-0.5, 0.5])
    gs_mesh.define_region('air', 0.02, 'boundary')
    gs_mesh.define_region('plasma', 0.02, 'plasma')
    gs_mesh.define_region('coil1', 0.004, 'coil')
    gs_mesh.add_rectangle(0.2, -0.4, 0.1, 0.1, 'plasma')
    gs_mesh.add_rectangle(*fil_coil, 'coil1')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, cond_dict=gs_mesh.get_conductors(), coil_dict=gs_mesh.get_coils(),
                     order=3, F0=fil_F0)
    mygs.set_profiles(ffp_prof=create_power_flux_fun(40, 1.5, 2.0), pp_prof=create_power_flux_fun(40, 4.0, 1.0))
    mygs.set_coil_currents({'COIL1': fil_current})
    try:
        vac_eq = mygs.vac_solve()
    except ValueError:
        mp_q.put(None)
        return
    mygs.set_psi(vac_eq.get_psi(False))
    myrecon = reconstruction(mygs)
    for pt in fil_flux_pts:
        myrecon.add_flux_loop(pt, 0.0, 1.0)
    for loc, norm in fil_mirnovs:
        myrecon.add_Mirnov(loc, norm, 0.0, 1.0)
    for loc, norm, length, n_avg in fil_finite:
        myrecon.add_Mirnov(loc, norm, 0.0, 1.0, length=length, n_avg=n_avg)
    myrecon.add_saddle(fil_saddle[0], fil_saddle[1], fil_saddle[2], 0.0, 1.0)
    myrecon.set_coil_currents({'COIL1': 0.0}, {'COIL1': fil_coil_err})
    for coefs, E_R, E_Z, quantity in fil_mse:
        myrecon.add_MSE(fil_mse_pt, coefs, 0.0, 1.0, quantity=quantity, E_R=E_R, E_Z=E_Z)
    # Denominator exactly zero (electric field terms that cancel), used and unused, written without the Python check
    for use in (True, False):
        zero_den = MSE_con(use=use)
        zero_den.loc, zero_den.coefs = fil_mse_pt, (1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0)
        zero_den.E_R, zero_den.E_Z, zero_den.val, zero_den.err = 1.0E4, -1.0E4, 0.1, 0.01
        myrecon._mse_cons.append(zero_den)
    myrecon.setup_constraints()
    output = io.StringIO()
    with contextlib.redirect_stdout(output):
        err_mat = myrecon.eval_error(vacuum=True)
    myrecon.set_coil_currents({'COIL1': 0.0}, {'COIL1': fil_coil_err}, total=True)
    myrecon.setup_constraints()
    err_mat_total = myrecon.eval_error(vacuum=True)
    mp_q.put([{'err_mat': err_mat, 'err_mat_total': err_mat_total, 'output': output.getvalue()}])


def test_recon_filament_closed_form():
    '''Modeled signals of the vacuum field of one small coil against the closed-form field of circular current
    filaments (summed over the coil cross-section), which shares nothing with the solver: flux loops (2 pi psi), point
    and finite-length Mirnov sensors (both length signs; the mean of the closed-form field over the documented
    averaging points), a saddle loop (the flux between its legs, (psi_2 - psi_1) times its width), MSE rows (tan gamma
    = B_Z/B_phi with B_phi = F0/R by hand, an electric field term, all nine coefficients by the IMAS definition, and the
    angle), and coil currents (the set current, with and without total=True). A zero MSE denominator gives NaN and a
    warning; unused, its weighted error is zero.

    A positive TokaMaker coil current flows in the +phi direction (B = grad psi x grad phi, psi = R A_phi).
    Measured (release build, GCC, FE order 3, coil mesh 4 mm, elsewhere 2 cm): flux 1.7E-7 of the largest flux,
    poloidal field 1.0E-5 of the largest field (B_phi = F0/R to 3E-8), MSE rows 1E-6 of B_pol/B_phi, coil current
    exact. Bounds: about 6 to 10 times the measured FE error of this mesh (flux 1E-6, field 1E-4), and for the MSE
    rows the field bound relative to B_pol/B_phi (1E-4), as their coefficients sum the error of several components.
    '''
    results = mp_run(run_filament_case, ())
    assert results is not None
    err_mat = results[0]['err_mat']
    model = err_mat[:, 1]
    row = 0
    # Flux loops
    ref = coil_psi_B(fil_flux_pts)
    psi_scale = np.max(np.abs(ref[:, 0]))
    flux_model = model[row:row+len(fil_flux_pts)]
    assert np.all(np.abs(flux_model - 2.0*np.pi*ref[:, 0]) <= 1.E-6*2.0*np.pi*psi_scale)
    row += len(fil_flux_pts)
    # Field: (B_R, B_phi, B_Z) from the closed form, B_phi = F0/R
    def field(pts):
        out = coil_psi_B(pts)
        pts = np.asarray(pts, dtype=float)
        return np.column_stack((out[:, 1], fil_F0/pts[:, 0], out[:, 2]))
    B_ref = field([loc for loc, _ in fil_mirnovs])
    finite_ref = [np.mean(field(probe_points(loc, norm, length, n_avg)) @ np.asarray(norm))
                  for loc, norm, length, n_avg in fil_finite]
    B_scale = max(np.max(np.abs(B_ref[:, [0, 2]])), np.max(np.abs(finite_ref)))
    for i, (loc, norm) in enumerate(fil_mirnovs):
        assert abs(model[row+i] - np.dot(B_ref[i], norm)) <= 1.E-4*B_scale
    row += len(fil_mirnovs)
    for (loc, norm, length, n_avg), mean in zip(fil_finite, finite_ref):
        assert abs(model[row] - mean) <= 1.E-4*B_scale
        # The averaging matters at the level checked
        assert abs(mean - np.dot(field([loc])[0], norm)) > 5.E-4*B_scale
        row += 1
    ref = coil_psi_B([fil_saddle[0], fil_saddle[1]])
    saddle_ref = (ref[1, 0] - ref[0, 0])*fil_saddle[2]
    assert abs(saddle_ref) > 0.1*psi_scale*fil_saddle[2]
    assert abs(model[row] - saddle_ref) <= 1.E-6*psi_scale*fil_saddle[2]
    row += 1
    for coil_model in (model[row], results[0]['err_mat_total'][row, 1]):
        assert abs(coil_model - fil_current) <= 1.E-15*fil_current
    assert err_mat[row, 0] == (model[row] - 0.0)*(1.0/fil_coil_err)
    row += 1
    B = field([fil_mse_pt])[0]
    B_R, B_phi, B_Z = B
    tan_hand = [B_Z/B_phi, (B_Z + 3.0E-3)/B_phi]
    for i, (coefs, E_R, E_Z, quantity) in enumerate(fil_mse):
        c = coefs
        if i < 2:
            ref = tan_hand[i]
        else:
            ref = (c[0]*B_Z + c[1]*B_R + c[2]*B_phi + c[3]*E_R)/(c[4]*B_Z + c[5]*B_R + c[6]*B_phi + c[7]*E_R + c[8]*E_Z)
        if quantity == 'angle':
            ref = np.arctan(ref)
        assert abs(model[row+i] - ref) <= 1.E-4*abs(B_scale/B_phi)
    row += len(fil_mse)
    assert np.isnan(model[row]) and np.isnan(err_mat[row, 0])
    assert np.isnan(model[row+1]) and err_mat[row+1, 0] == 0.0
    assert row + 2 == err_mat.shape[0]
    assert 'Modeled signal is not finite for constraint row(s) [{0:d}, {1:d}]'.format(row, row+1) in results[0]['output']


#============================================================================
# Solver checks on the ITER reference equilibrium
#============================================================================
mse_flux_pts = [[8.5, 0.5], [6.25, 4.25], [4.0, 0.5], [6.25, -3.5]]
mse_shift = 2  # MSE chord whose datum is displaced


def run_mse_reconstruct_case(mp_q):
    mygs, _ = solve_ITER_reference(1.0, 2)
    if mygs is None:
        mp_q.put(None)
        return
    myrecon = reconstruction(mygs)
    Ip = mygs.get_stats()['Ip']
    psi_eval = mygs.get_field_eval('PSI')
    flux_vals = [2.0*np.pi*psi_eval.eval(np.array(pt))[0] for pt in mse_flux_pts]

    def set_data(mse_vals, rows, unused=()):
        '''Plasma current, flux loops and the MSE chords in `rows`, those in `unused` not used (row order: flux loops,
        Ip, MSE)'''
        myrecon.reset_constraints()
        myrecon.set_Ip(Ip, 1.E5)
        for pt, val in zip(mse_flux_pts, flux_vals):
            myrecon.add_flux_loop(pt, val, 1.E-2)
        for i in rows:
            myrecon.add_MSE(mse_points[i], mse_coef_sets[1], mse_vals[i], 1.E-3, use=(i not in unused))
        if len(unused) > 0:
            # An unused row whose modeled signal is NaN (zero denominator, written without the Python check)
            zero_den = MSE_con(use=False)
            zero_den.loc, zero_den.coefs = mse_points[0], (1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0)
            zero_den.E_R, zero_den.E_Z, zero_den.val, zero_den.err = 1.0E4, -1.0E4, 0.1, 0.01
            myrecon._mse_cons.append(zero_den)

    # MSE data: the reference equilibrium's signals, one chord displaced by 20 errors
    all_rows = list(range(mse_points.shape[0]))
    set_data(np.full(len(all_rows), 0.1), all_rows)
    myrecon.setup_constraints()
    mse_data = myrecon.eval_error()[len(mse_flux_pts)+1:, 1].copy()
    mse_data[mse_shift] += 2.E-2
    # Fortran driver fitting the magnetic axis radius; every fit starts from the same equilibrium
    mygs.set_isoflux(None)
    mygs.set_saddles(None)
    mygs.set_targets(R0=mygs.o_point[0], V0=mygs.o_point[1])
    myrecon.settings.fit_Pscale = False
    myrecon.settings.fitR0 = True
    eq_start = mygs.copy_eq()
    fits = {}
    for case, rows, unused in (('without', [i for i in all_rows if i != mse_shift], ()),
                               ('unused', all_rows, (mse_shift,)), ('with', all_rows, ())):
        mygs.replace_eq(eq_start)
        set_data(mse_data, rows, unused)
        flag = myrecon.reconstruct(maxits=20)
        fit_out = np.loadtxt(myrecon.out_file)
        # All chords evaluated on the fitted equilibrium
        set_data(mse_data, all_rows)
        myrecon.setup_constraints()
        fits[case] = {'flag': flag, 'fit_out': fit_out, 'err_mat': myrecon.eval_error()}
    mp_q.put([{'fits': fits, 'mse_data': mse_data}])


def test_recon_mse_in_reconstruct():
    '''MSE constraints drive the Fortran reconstruction: with one chord's datum displaced by 20 errors from the
    reference equilibrium's signal, the fit that uses the chord moves its modeled signal toward the datum, relative to
    the fit without the chord, and the fit with the chord unused (and with an unused row whose modeled signal is NaN)
    equals the fit without it; the output table holds the MSE rows as `eval_error` evaluates them.
    Measured (release build, 2 threads, constraint file of 7 or 17 significant digits): distance of the modeled
    tan(gamma) from the displaced datum 2.00000E-2 without the chord and 1.99950E-2 with it (a move of 5.0E-6, far
    above round-off); unused against without 0 (bitwise equal); output table against `eval_error` up to 2.7E-13
    relative (the table holds 13 significant digits).
    Bounds: unused against without 1E-15 relative (a few ulp, as the measured difference is zero); table 3E-12
    relative.
    '''
    results = mp_run(run_mse_reconstruct_case, ())
    assert results is not None
    fits, mse_data = results[0]['fits'], results[0]['mse_data']
    row = len(mse_flux_pts) + 1 + mse_shift
    dist = {case: abs(fit['err_mat'][row, 1] - mse_data[mse_shift]) for case, fit in fits.items()}
    assert dist['with'] < dist['without']
    model_without, model_unused = fits['without']['err_mat'][:, 1], fits['unused']['err_mat'][:, 1]
    assert np.all(np.abs(model_unused - model_without) <= 1.E-15*np.abs(model_without))
    fit_out, err_mat = fits['with']['fit_out'], fits['with']['err_mat']
    assert fit_out.shape == (err_mat.shape[0], 5)
    assert np.all(fit_out[:, 0] == np.arange(1, err_mat.shape[0]+1))
    assert abs(fit_out[row, 2] - err_mat[row, 1]) <= 3.E-12*abs(err_mat[row, 1])


def probe_points(loc, norm, length, n_avg):
    '''Averaging points of a finite-length probe as documented in `Mirnov_con`'''
    tnorm = np.sqrt(norm[0]**2 + norm[2]**2)
    if length >= 0.0:
        t = (norm[0]/tnorm, norm[2]/tnorm)
    else:
        t = (-norm[2]/tnorm, norm[0]/tnorm)
    pts = []
    for k in range(n_avg):
        s = (float(k) - 0.5*float(n_avg-1))*abs(length)/float(n_avg)
        pts.append([loc[0] + s*t[0], loc[1] + s*t[1]])
    return np.array(pts)


far_point = [40.0, 0.0]  # Outside the ITER mesh


def run_offmesh_case(mp_q):
    mygs, _ = solve_ITER_reference(1.0, 2)
    if mygs is None:
        mp_q.put(None)
        return
    myrecon = reconstruction(mygs)
    myrecon.add_flux_loop([6.0, 0.5], 1.5, 0.01)
    myrecon.add_flux_loop([6.0, 0.5], 1.5, 0.01, use=False)
    myrecon.add_flux_loop(far_point, 1.5, 0.01)
    myrecon.add_Mirnov([6.0, 0.5], [1.0, 0.0, 0.0], 0.25, 0.01)
    myrecon.add_Mirnov([6.0, 0.5], [1.0, 0.0, 0.0], 0.25, 0.01, use=False)
    myrecon.add_Mirnov(far_point, [1.0, 0.0, 0.0], 0.25, 0.01)
    myrecon.add_Mirnov(far_point, [1.0, 0.0, 0.0], 0.25, 0.01, length=0.5, n_avg=4)
    myrecon.add_saddle([6.0, 0.5], far_point, 0.5, 0.1, 0.01)
    myrecon.add_pressure(far_point, 1.0E3, 10.0)
    myrecon.set_Ip(1.5E7, 1.5E5, use=False)
    myrecon.add_MSE(far_point, mse_coef_sets[0], 0.1, 0.01)
    # Locating before the constraints are set up is an error
    from OpenFUSIONToolkit.TokaMaker.reconstruction import c_double_ptr, tokamaker_recon_locate
    loc_mat = np.zeros((1, 2))
    locate_flag = ctypes.c_int()
    tokamaker_recon_locate(mygs._tMaker_ptr, loc_mat.ctypes.data_as(c_double_ptr), ctypes.byref(locate_flag))
    myrecon.setup_constraints()
    err_mat = myrecon.eval_error()
    projected = [(entry['index'], entry['points'], entry['distance']) for entry in myrecon.projected]
    myrecon.read_fit_in()
    use_read = [con.use for con in myrecon.get_constraints()]
    # Nearest mesh boundary vertex to the far point (boundary edges belong to one cell only)
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    mesh_pts, mesh_lc, _, _, _ = load_gs_mesh('ITER_mesh.h5')
    edges = {}
    for cell in mesh_lc:
        for i in range(3):
            edge = tuple(sorted((cell[i], cell[(i+1) % 3])))
            edges[edge] = edges.get(edge, 0) + 1
    bnodes = np.unique([node for edge, count in edges.items() if count == 1 for node in edge])
    dist = np.sqrt(np.sum((mesh_pts[bnodes, :2] - np.array(far_point))**2, axis=1))
    node = mesh_pts[bnodes[np.argmin(dist)], :2]
    psi_node = mygs.get_field_eval('PSI').eval(node)[0]
    psi_leg = mygs.get_field_eval('PSI').eval(np.array([6.0, 0.5]))[0]
    dist_finite = 0.0
    for pt in probe_points(far_point, [1.0, 0.0, 0.0], 0.5, 4):
        dist_finite = max(dist_finite, np.sqrt(np.sum((mesh_pts[bnodes, :2] - pt)**2, axis=1)).min())
    mp_q.put([{'err_mat': err_mat, 'projected': projected, 'use_read': use_read, 'dist': dist.min(),
               'dist_finite': dist_finite, 'psi_node': psi_node, 'psi_leg': psi_leg, 'locate_flag': locate_flag.value}])


def test_recon_offmesh_and_use():
    '''Off-mesh constraints are reported after setup (row, number of moved points, distance to the nearest boundary
    node; a saddle loop leg as other points), still evaluated at that node; unused constraints have zero weighted error and the same modeled signal as
    their used twins, and the flag survives the constraint file; locating before setup returns an error'''
    results = mp_run(run_offmesh_case, ())
    assert results is not None
    assert results[0]['locate_flag'] == -102
    err_mat = results[0]['err_mat']
    dist = results[0]['dist']
    projected = results[0]['projected']
    assert [(entry[0], entry[1]) for entry in projected] == [(2, 1), (5, 1), (6, 4), (7, 1), (8, 1), (10, 1)]
    for entry in projected:
        dist_exp = results[0]['dist_finite'] if entry[0] == 6 else dist
        assert abs(entry[2] - dist_exp) <= 1.E-14*dist_exp
    assert results[0]['dist_finite'] > dist
    # The moved flux loop and the moved saddle loop leg are evaluated at the boundary node
    assert abs(err_mat[2, 1] - 2.0*np.pi*results[0]['psi_node']) <= 1.E-12*abs(err_mat[2, 1])
    saddle_ref = -(results[0]['psi_leg'] - results[0]['psi_node'])*0.5
    assert abs(err_mat[7, 1] - saddle_ref) <= 1.E-12*abs(saddle_ref)
    # Unused rows: zero weighted error, same model as the used twin, stored value kept
    for used, unused in ((0, 1), (3, 4)):
        assert err_mat[unused, 0] == 0.0
        assert err_mat[unused, 1] == err_mat[used, 1]
        assert err_mat[unused, 2] == err_mat[used, 2]
        assert err_mat[used, 0] != 0.0
    assert err_mat[9, 0] == 0.0
    assert results[0]['use_read'] == [True, False, True, True, False, True, True, True, True, False, True]


def run_coil_case(mp_q):
    mygs, _ = solve_ITER_reference(1.0, 2)
    if mygs is None:
        mp_q.put(None)
        return
    myrecon = reconstruction(mygs)
    currents, _ = mygs.get_coil_currents()
    names = list(mygs.coil_sets)
    subset = [name for i, name in enumerate(names) if (i % 3 == 0) or (name == 'VS')]
    myrecon.set_coil_currents({name: currents[name] + 1.0E3 for name in subset}, {name: 1.0E3 for name in subset},
                              total=True)
    myrecon.setup_constraints()
    err_mat = myrecon.eval_error()
    # Without the virtual vertical stability coil the totals change only for the coils it acts through
    mygs.set_coil_vsc({'VS': 0.0})
    currents_novsc, _ = mygs.get_coil_currents()
    err_mat_novsc = myrecon.eval_error()
    mp_q.put([{'subset': subset, 'currents': currents, 'currents_novsc': currents_novsc, 'err_mat': err_mat,
               'err_mat_novsc': err_mat_novsc, 'ind': [con.ind for con in myrecon._coil_current_cons],
               'ids': {name: mygs.coil_sets[name]['id'] for name in subset}}])


def test_recon_coil_total_current():
    '''A total current constraint models the coil's total current exactly as `get_coil_currents()` returns it,
    including the share of the virtual vertical stability coil (nonzero for the VS coil of the ITER reference
    equilibrium: measured 1.5E-3 A of 1.5E5 A, so the comparison is bitwise), and constraints can be set for a subset
    of the coil sets'''
    results = mp_run(run_coil_case, ())
    assert results is not None
    res = results[0]
    subset = res['subset']
    assert res['ind'] == [res['ids'][name] for name in subset]
    assert res['err_mat'].shape[0] == len(subset) < len(res['currents'])
    for err_mat, currents in ((res['err_mat'], res['currents']), (res['err_mat_novsc'], res['currents_novsc'])):
        for i, name in enumerate(subset):
            assert err_mat[i, 1] == currents[name]
            assert err_mat[i, 0] == (err_mat[i, 1] - err_mat[i, 2])*1.E-3
            # The solver reads the target exactly as given (full-precision constraint file)
            assert err_mat[i, 2] == res['currents'][name] + 1.0E3
    assert res['currents']['VS'] != res['currents_novsc']['VS']
    assert all(res['currents'][name] == res['currents_novsc'][name] for name in subset if name != 'VS')


# Saddle loop legs and pressure points: the first inside the plasma, the second outside it (inside the mesh)
saddle_pts = np.array([[6.0, 0.5], [8.5, 0.5]])
saddle_width = 0.5  # Toroidal extent [rad]
saddle_val, saddle_err = 0.25, 0.5
press_val, press_err = 1.0E3, 2.56E2  # Errors with exact reciprocals, so the weights are exact
# Row order of `eval_error` (see `reconstruction.get_constraints`)
row_flux = [0, 1]
row_saddle = 3
row_press = [4, 5]
row_press_axis = 6


def run_saddle_pressure_case(mp_q):
    '''Flux loops at the saddle legs, a finite-length Mirnov sensor, the saddle loop, pressure rows inside and outside
    the plasma and at the magnetic axis, the plasma current and one MSE chord, evaluated as a matrix and to the file'''
    mygs, _ = solve_ITER_reference(1.0, 2)
    if mygs is None:
        mp_q.put(None)
        return
    myrecon = reconstruction(mygs, in_filename='fit_saddle_press.in', out_filename='fit_saddle_press.out')
    for pt in saddle_pts:
        myrecon.add_flux_loop(pt, 0.0, 1.0)
    myrecon.add_Mirnov([6.0, 2.0], [0.6, 0.0, 0.8], 0.1, 0.01, length=0.25, n_avg=5)
    myrecon.add_saddle(saddle_pts[0], saddle_pts[1], saddle_width, saddle_val, saddle_err)
    for pt in saddle_pts:
        myrecon.add_pressure(pt, press_val, press_err)
    myrecon.add_pressure([-1.0, 0.0], press_val, press_err)  # Magnetic axis form (R < 0)
    myrecon.set_Ip(1.5E7, 1.5E5)
    myrecon.add_MSE(mse_points[0], mse_coef_sets[1], 0.1, 0.01)
    myrecon.setup_constraints()
    err_mat = myrecon.eval_error()
    myrecon.eval_error(save_to_file=True)
    file_mat = np.loadtxt(myrecon.out_file)
    mp_q.put([{'err_mat': err_mat, 'file_mat': file_mat, 'psi_bounds': np.array(mygs.psi_bounds),
               'psi_eval': mygs.get_field_eval('PSI').eval(saddle_pts)[:, 0],
               'P_eval': mygs.get_field_eval('P').eval(saddle_pts)[:, 0]}])


@pytest.fixture(scope='module')
def saddle_pressure_results():
    '''Results of `run_saddle_pressure_case` (one solve for the three tests below)'''
    return mp_run(run_saddle_pressure_case, ())


def test_recon_saddle(saddle_pressure_results):
    r'''Saddle loop against \f$ -(\psi(p_1)-\psi(p_2)) w \f$ with the flux of each leg from (a) a flux loop at the
    same point (same evaluation path) and (b) `get_field_eval('PSI')`; the weighted error is (value - model)/err.
    Measured (release build, 2 threads): (a) 0 and (b) 0 (bitwise equal); the fluxes of the legs differ by a factor
    2.7, a saddle that evaluates one leg twice gives 0.
    Bounds: (a) 1E-14 relative (the flux of each leg recovered from the flux loop's 2 pi psi is within an ulp, and the
    difference of the legs amplifies that by its condition number, 2.2 here); (b) 1E-12 relative (the point is
    located by another routine, see `test_recon_mse_closed_form`).
    '''
    results = saddle_pressure_results
    assert results is not None
    err_mat, psi_eval = results[0]['err_mat'], results[0]['psi_eval']
    psi_flux = err_mat[row_flux, 1]/(2.0*np.pi)
    model = err_mat[row_saddle, 1]
    ref_flux = -(psi_flux[0] - psi_flux[1])*saddle_width
    ref_eval = -(psi_eval[0] - psi_eval[1])*saddle_width
    # The legs see different fluxes, so a saddle that evaluates one leg twice (model 0) is far outside the bounds
    assert abs(psi_flux[0] - psi_flux[1]) > 1.E-1*max(abs(psi_flux[0]), abs(psi_flux[1]))
    assert abs(model - ref_flux) <= 1.E-14*abs(ref_flux)
    assert abs(model - ref_eval) <= 1.E-12*abs(ref_eval)
    assert err_mat[row_saddle, 0] == (saddle_val - model)/saddle_err
    assert err_mat[row_saddle, 2] == saddle_val


def test_recon_pressure_outside_plasma(saddle_pressure_results):
    r'''Pressure rows inside and outside the plasma. The modeled signal (column 2) is the equilibrium's pressure at the
    point, \f$ P(\psi) \f$, which is zero outside the plasma, as `get_field_eval('P')` returns it. The weighted error
    (column 1) uses \f$ P(\psi) \f$ inside the plasma and, outside it, the guidance value
    \f$ P_0 (\psi - \psi_a)/(\psi_0 - \psi_a) \f$ (negative), with \f$ P_0 \f$ the magnetic axis row's model and
    \f$ \psi \f$ from a flux loop at the same point.
    Measured (release build, 2 threads): model inside against `get_field_eval('P')` 0 (bitwise equal); outside the
    model is 0 and the guidance value -1.5E5 Pa (-0.24 of the axis pressure), weighted error against the guidance
    reference 0 (bitwise equal).
    Bounds: inside 1E-12 relative (the point is located by another routine); weighted error outside 1E-14 relative
    (psi from the flux loop within an ulp, amplified by the condition number of psi - psi_a, 6.8 here).
    '''
    results = saddle_pressure_results
    assert results is not None
    err_mat, P_eval = results[0]['err_mat'], results[0]['P_eval']
    psi_a, psi_0 = results[0]['psi_bounds']
    psi_flux = err_mat[row_flux, 1]/(2.0*np.pi)
    # One point inside the plasma, one outside it
    assert psi_0 > psi_a
    assert psi_flux[0] > psi_a > psi_flux[1]
    row_in, row_out = row_press
    # Inside: model = P(psi) > 0, weighted error from the model
    assert err_mat[row_in, 1] > 0.0
    assert abs(err_mat[row_in, 1] - P_eval[0]) <= 1.E-12*P_eval[0]
    assert err_mat[row_in, 0] == (press_val - err_mat[row_in, 1])/press_err
    # Outside: model = P(psi) = 0, weighted error from the guidance value
    assert P_eval[1] == 0.0
    assert err_mat[row_out, 1] == 0.0
    guidance = err_mat[row_press_axis, 1]/(psi_0 - psi_a)*(psi_flux[1] - psi_a)
    assert guidance < 0.0
    ref_err = (press_val - guidance)/press_err
    assert abs(err_mat[row_out, 0] - ref_err) <= 1.E-14*abs(ref_err)
    assert np.all(err_mat[row_press + [row_press_axis], 2] == press_val)


def test_recon_eval_error_file(saddle_pressure_results):
    '''`eval_error(save_to_file=True)` writes the rows of the error matrix (row number, weighted error, model, value,
    3D correction) to `settings.outfile`, equal to the matrix to the 13 significant digits of the file format.
    Measured (release build, 2 threads): up to 3.0E-13 relative.
    Bound: 5.01E-13 relative (half a unit in the 13th digit is at most 5E-13 of the value, plus the reading).
    '''
    results = saddle_pressure_results
    assert results is not None
    err_mat, file_mat = results[0]['err_mat'], results[0]['file_mat']
    assert file_mat.shape == (err_mat.shape[0], 5)
    assert np.all(file_mat[:, 0] == np.arange(1, err_mat.shape[0]+1))
    assert np.all(np.isfinite(err_mat))
    # Weighted error and model differ in every row, so a column written in the place of the other is detected
    scale = np.maximum(np.abs(err_mat[:, 0]), np.abs(err_mat[:, 1]))
    assert np.all(np.abs(err_mat[:, 0] - err_mat[:, 1]) > 1.E-9*scale)
    for j in range(4):
        assert np.all(np.abs(file_mat[:, j+1] - err_mat[:, j]) <= 5.01E-13*np.abs(err_mat[:, j]))


#============================================================================
# Pure Python checks (mocked solver)
#============================================================================
@pytest.fixture
def recon(tmp_path):
    '''Reconstruction object with a mocked TokaMaker object, writing its files to `tmp_path`'''
    maker = Mock()
    maker._oft_env.oft_in_groups = {}
    maker.coil_sets = {'PF1': {'id': 0}, 'PF2': {'id': 1}, 'VS': {'id': 2}}
    return reconstruction(maker, in_filename=str(tmp_path / 'fit.in'),
                          out_filename=str(tmp_path / 'fit.out'))


@pytest.mark.parametrize('quantity', ['tan', 'angle'])
def test_recon_mse_round_trip(recon, quantity):
    '''Every MSE field survives writing and reading the constraint file, after the other constraint types'''
    recon.add_flux_loop([6.0, 0.5], 1.5, 0.01)
    recon.set_Ip(1.0E7, 1.0E5)
    recon.add_MSE([6.25, 0.5], mse_coef_sets[1], 0.125, 0.0025, quantity=quantity, E_R=4.0E4, E_Z=-1.5E4, phi=0.5)
    recon.write_fit_in()
    recon.read_fit_in()
    assert len(recon._mse_cons) == 1
    assert len(recon._flux_loops) == 1
    restored = recon._mse_cons[0]
    assert restored.loc == (6.25, 0.5)
    assert restored.phi == 0.5
    assert restored.coefs == tuple(mse_coef_sets[1])
    assert (restored.E_R, restored.E_Z) == (4.0E4, -1.5E4)
    assert restored.quantity == quantity
    assert restored.val == 0.125
    assert restored.err == pytest.approx(0.0025, rel=1.E-15)
    # MSE rows come last in the file and in the error matrix
    assert recon.get_constraints()[-1] is restored


def test_recon_mse_file_record(recon):
    '''The MSE record layout read by the Fortran loader: type, location and phi, nine coefficients, (E_R, E_Z),
    quantity code, value and weight'''
    recon.add_MSE([6.0, 0.5], mse_coef_sets[0], -0.25, 0.5, quantity='angle')
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        lines = stream.read().split('\n')
    assert int(lines[0]) == 1
    assert int(lines[2]) == MSE_con_id
    assert [float(x) for x in lines[3].split()] == [6.0, 0.5, 0.0]
    assert [float(x) for x in lines[4].split()] == mse_coef_sets[0]
    assert [float(x) for x in lines[5].split()] == [0.0, 0.0]
    assert int(lines[6]) == 2
    assert [float(x) for x in lines[7].split()] == [-0.25, 2.0]


@pytest.mark.parametrize('kwargs,match', [
    ({'loc': [6.0]}, 'Location must have shape'),
    ({'loc': [np.nan, 0.5]}, 'Location must be finite'),
    ({'loc': [-6.0, 0.5]}, 'R > 0'),
    ({'loc': None}, 'Location is required'),
    ({'coefs': [1.0]*8}, 'coefficients must have shape'),
    ({'coefs': [1.0]*8 + [np.inf]}, 'coefficients must be finite'),
    ({'coefs': [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 0.0, 0.0]}, 'denominator is identically zero'),
    ({'coefs': [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0]}, 'denominator is identically zero'),
    ({'coefs': [1.0, 1.0, 1.0, 1.0, 0.0, 0.0, 0.0, 1.0, 1.0], 'E_R': 2.0E4, 'E_Z': -2.0E4},
     'denominator is identically zero'),
    ({'coefs': ['a']*9}, 'coefficients must be numeric'),
    ({'coefs': [True]*9}, 'coefficients must be numeric'),
    ({'val': True}, 'MSE value must be numeric'),
    ({'err': True}, 'Error must be numeric'),
    ({'val': np.nan}, 'MSE value must be finite'),
    ({'val': [0.1, 0.2]}, r'MSE value must have shape \(\)'),
    ({'val': 2.0, 'quantity': 'angle'}, r'angle must lie in'),
    ({'err': 0.0}, 'Error must be positive'),
    ({'err': -0.01}, 'Error must be positive'),
    ({'err': np.inf}, 'Error must be finite'),
    ({'quantity': 'gamma'}, 'quantity must be one of'),
    ({'E_R': np.nan}, 'E_R must be finite'),
    ({'E_Z': [1.0, 2.0]}, r'E_Z must have shape \(\)'),
    ({'phi': np.inf}, 'phi must be finite'),
])
def test_recon_mse_rejects_invalid_input(recon, kwargs, match):
    '''Invalid MSE input raises ValueError before a constraint is added'''
    args = {'loc': [6.0, 0.5], 'coefs': mse_coef_sets[1], 'val': 0.1, 'err': 0.01}
    args.update(kwargs)
    with pytest.raises(ValueError, match=match):
        recon.add_MSE(**args)
    assert recon._mse_cons == []


def test_recon_mse_electric_field_denominator(recon):
    '''A denominator made of electric field terms only is accepted when those terms do not cancel'''
    recon.add_MSE([6.0, 0.5], [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 0.0], 0.1, 0.01, E_R=2.0E4)
    recon.add_MSE([6.0, 0.5], [1.0, 0.0, 0.0, 0.0, 0.0, 0.0, 0.0, 1.0, 1.0], 0.1, 0.01, E_R=2.0E4, E_Z=-1.0E4)
    assert len(recon._mse_cons) == 2


def test_recon_mse_rejects_invalid_quantity_in_file(recon):
    '''A constraint file with an unknown MSE quantity code is rejected'''
    with open(recon.con_file, 'w') as stream:
        stream.write('1\n\n13\n 6.0 0.5 0.0\n' + ' 1.0'*9 + '\n 0.0 0.0\n 3\n 0.1 100.0\n\n')
    with pytest.raises(ValueError, match='Invalid MSE quantity'):
        recon.read_fit_in()


def test_recon_finite_probe_round_trip(recon):
    '''A finite-length Mirnov sensor is written as a type 14 record and read back; a point probe keeps the type 1
    record of three lines'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import Mirnov_con_id, finite_Mirnov_con_id
    recon.add_Mirnov([6.0, 2.0], [0.6, 0.0, 0.8], 0.25, 0.01)
    recon.add_Mirnov([6.0, 2.0], [0.6, 0.0, 0.8], 0.25, 0.01, length=-0.125, n_avg=25)
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        lines = stream.read().split('\n')
    assert int(lines[2]) == Mirnov_con_id
    assert lines[6] == ''
    assert int(lines[7]) == finite_Mirnov_con_id
    assert [float(x) for x in lines[10].split()] == [-0.125, 25]
    recon.read_fit_in()
    point, finite = recon._mirnovs
    assert (point.length, point.n_avg) == (None, None)
    assert (finite.length, finite.n_avg) == (-0.125, 25)
    assert finite.loc == (6.0, 2.0)
    assert finite.norm == (0.6, 0.0, 0.8)
    assert (finite.val, finite.err) == (0.25, 0.01)


@pytest.mark.parametrize('kwargs,match', [
    ({'length': 0.1}, 'both `length` and `n_avg`'),
    ({'n_avg': 5}, 'both `length` and `n_avg`'),
    ({'length': np.nan, 'n_avg': 5}, 'Mirnov length must be finite'),
    ({'length': [0.1, 0.2], 'n_avg': 5}, r'Mirnov length must have shape \(\)'),
    ({'length': 0.1, 'n_avg': 0}, 'integer >= 1'),
    ({'length': 0.1, 'n_avg': 2.5}, 'integer >= 1'),
    ({'length': 0.1, 'n_avg': True}, 'integer >= 1'),
    ({'length': True, 'n_avg': 5}, 'Mirnov length must be numeric'),
    ({'length': 0.1, 'n_avg': 5, 'norm': None}, 'need a normal'),
    ({'length': 0.1, 'n_avg': 5, 'norm': [0.0, 1.0, 0.0]}, 'nonzero poloidal'),
    ({'length': 0.1, 'n_avg': 5, 'norm': [np.nan, 0.0, 1.0]}, 'Mirnov normal must be finite'),
])
def test_recon_finite_probe_rejects_invalid_input(recon, kwargs, match):
    '''Invalid finite-length probe input raises ValueError before a constraint is added'''
    args = {'loc': [6.0, 2.0], 'norm': [1.0, 0.0, 0.0], 'val': 0.25, 'err': 0.01}
    args.update(kwargs)
    with pytest.raises(ValueError, match=match):
        recon.add_Mirnov(**args)
    assert recon._mirnovs == []


def test_recon_finite_probe_rejects_invalid_file(recon):
    '''A finite-length probe record with fewer than one averaging point is rejected'''
    with open(recon.con_file, 'w') as stream:
        stream.write('1\n\n14\n 6.0 2.0 0.0\n 1.0 0.0 0.0\n 0.1 0\n 0.25 100.0\n\n')
    with pytest.raises(ValueError, match='n_avg'):
        recon.read_fit_in()


def add_every_type(recon, use):
    '''Add one constraint of every type that can be added from Python'''
    recon.add_flux_loop([6.0, 0.5], 1.5, 0.01, use=use)
    recon.add_Mirnov([6.0, 0.5], [1.0, 0.0, 0.0], 0.25, 0.02, use=use)
    recon.add_Mirnov([6.0, 0.5], [1.0, 0.0, 0.0], 0.25, 0.02, length=0.5, n_avg=4, use=use)
    recon.add_pressure([6.0, 0.5], 1.0E3, 10.0, use=use)
    recon.set_coil_currents({'PF1': 1.0E3, 'PF2': -2.0E3, 'VS': 0.0}, {'PF1': 10.0, 'PF2': 20.0, 'VS': 5.0},
                            use={'PF1': use, 'PF2': use, 'VS': use})
    recon.set_Ip(1.0E7, 1.0E5, use=use)
    recon.set_DFlux(0.05, 0.005, use=use)
    recon.add_MSE([6.0, 0.5], mse_coef_sets[0], 0.1, 0.01, use=use)


def test_recon_use_round_trip(recon):
    '''The used flag and the error survive the constraint file for every constraint type; an unused constraint is
    written with weight -1/err, which the solver reads as weight 0'''
    add_every_type(recon, False)
    written = recon.get_constraints()
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        lines = stream.read().split('\n')
    assert float(lines[4].split()[1]) == -100.0
    recon.read_fit_in()
    restored = recon.get_constraints()
    assert len(restored) == len(written) == 10
    for con_in, con_out in zip(written, restored):
        assert type(con_out) is type(con_in)
        assert con_out.use is False
        assert con_out.err == pytest.approx(con_in.err, rel=1.E-15)
    recon.reset_constraints()
    add_every_type(recon, True)
    recon.write_fit_in()
    recon.read_fit_in()
    assert all(con.use is True for con in recon.get_constraints())


def test_recon_zero_weight_read(recon):
    '''A constraint written with weight 0 (the only unused form before the used flag) reads back as unused with no
    error and is written again with weight 0'''
    with open(recon.con_file, 'w') as stream:
        stream.write('1\n\n7\n 6.0 0.5\n 1.5 0.0\n\n')
    recon.read_fit_in()
    restored = recon._flux_loops[0]
    assert (restored.use, restored.err) == (False, None)
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        assert float(stream.read().split('\n')[4].split()[1]) == 0.0


@pytest.mark.parametrize('use', ['yes', 1, None])
def test_recon_rejects_invalid_use(recon, use):
    '''The used flag must be a bool'''
    with pytest.raises(ValueError, match='`use` must be True or False'):
        recon.add_flux_loop([6.0, 0.5], 1.5, 0.01, use=use)
    with pytest.raises(ValueError, match='`use` must be True or False'):
        recon.add_MSE([6.0, 0.5], mse_coef_sets[0], 0.1, 0.01, use=use)
    with pytest.raises(ValueError, match='`use` must be True or False'):
        recon.set_coil_currents({'PF1': 1.0, 'PF2': 1.0, 'VS': 1.0}, {'PF1': 1.0, 'PF2': 1.0, 'VS': 1.0},
                                use={'PF1': use})
    assert recon.get_constraints() == []


@pytest.mark.parametrize('err,match', [
    (0.0, 'Error must be positive'),
    (-0.01, 'Error must be positive'),
    (np.nan, 'Error must be finite'),
    (np.inf, 'Error must be finite'),
    (True, 'Error must be numeric'),
    ([0.01, 0.01], r'Error must have shape \(\)'),
])
def test_recon_rejects_invalid_error(recon, err, match):
    '''Every constraint type rejects an error that is given and is not positive and finite (an unused constraint is
    expressed only by the used flag)'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import saddle_con
    adders = [
        lambda: recon.add_flux_loop([6.0, 0.5], 1.5, err),
        lambda: recon.add_Mirnov([6.0, 0.5], [1.0, 0.0, 0.0], 0.25, err),
        lambda: recon.add_Mirnov([6.0, 0.5], [1.0, 0.0, 0.0], 0.25, err, length=0.5, n_avg=4),
        lambda: recon.add_pressure([6.0, 0.5], 1.0E3, err),
        lambda: recon.set_Ip(1.0E7, err),
        lambda: recon.set_DFlux(0.05, err),
        lambda: recon.add_MSE([6.0, 0.5], mse_coef_sets[0], 0.1, err),
        lambda: recon.set_coil_currents({'PF1': 1.0E3, 'PF2': 1.0E3, 'VS': 1.0E3}, {'PF1': err, 'PF2': 10.0, 'VS': 10.0}),
        lambda: saddle_con(pt1=[6.0, 0.5], pt2=[6.5, 1.0], width=0.25, val=0.125, err=err),
    ]
    for add in adders:
        with pytest.raises(ValueError, match=match):
            add()
    assert recon.get_constraints() == []


def test_recon_coil_invalid_use_keeps_constraints(recon):
    '''An invalid coil used flag is rejected before the existing coil current constraints are replaced'''
    targets, errs = {'PF1': 1.0E3, 'PF2': 1.0E3, 'VS': 1.0E3}, {'PF1': 10.0, 'PF2': 10.0, 'VS': 10.0}
    recon.set_coil_currents(targets, errs)
    with pytest.raises(ValueError, match='`use` must be True or False'):
        recon.set_coil_currents(targets, errs, use={'PF2': 'no'})
    assert [con.ind for con in recon._coil_current_cons] == [0, 1, 2]


def test_recon_used_constraint_needs_error(recon):
    '''Writing a used constraint without an error is rejected'''
    recon.add_flux_loop([6.0, 0.5], 1.5, None)
    with pytest.raises(ValueError, match='needs an error'):
        recon.write_fit_in()


def test_recon_coil_use_unknown_name(recon):
    '''A used flag for a coil set without a target is rejected'''
    with pytest.raises(KeyError, match='without a coil current target'):
        recon.set_coil_currents({'PF1': 1.0, 'PF2': 1.0, 'VS': 1.0}, {'PF1': 1.0, 'PF2': 1.0, 'VS': 1.0},
                                use={'CS1': False})


@pytest.mark.parametrize('use', [True, False])
def test_recon_add_saddle(recon, use):
    '''A saddle loop constraint added from Python is written in the record the Fortran loader reads (type 11: two
    leg locations, toroidal width, value and weight) and read back'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import saddle_con_id
    recon.add_saddle([6.0, 0.5], [6.5, 1.0], 0.25, 0.125, 0.0125, use=use)
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        lines = stream.read().split('\n')
    assert int(lines[2]) == saddle_con_id
    assert [float(x) for x in lines[3].split()] == [6.0, 0.5]
    assert [float(x) for x in lines[4].split()] == [6.5, 1.0]
    assert float(lines[5]) == 0.25
    assert [float(x) for x in lines[6].split()] == [0.125, 80.0 if use else -80.0]
    recon.read_fit_in()
    restored = recon._saddles[0]
    assert (restored.pt1, restored.pt2, restored.width) == ((6.0, 0.5), (6.5, 1.0), 0.25)
    assert (restored.val, restored.err, restored.use) == (0.125, 0.0125, use)


def test_recon_coil_subset_round_trip(recon):
    '''Coil current constraints for a subset of the coil sets keep the coil set order and survive the file'''
    recon.set_coil_currents({'VS': 5.0E3, 'PF1': 1.0E3}, {'VS': 50.0, 'PF1': 10.0})
    recon.write_fit_in()
    recon.read_fit_in()
    restored = recon._coil_current_cons
    assert [(con.ind, con.val, con.err) for con in restored] == [(0, 1.0E3, 10.0), (2, 5.0E3, 50.0)]
    recon.set_coil_currents({}, {})
    assert recon._coil_current_cons == []


@pytest.mark.parametrize('total', [False, True])
def test_recon_coil_total_round_trip(recon, total):
    '''Coil current constraints are written as type 12 records by default and as type 15 (total current) records with
    `total=True`, and read back in the same form'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import coil_current_con_id, coil_total_current_con_id
    recon.set_coil_currents({'VS': 5.0E3, 'PF2': -1.0E3}, {'VS': 50.0, 'PF2': 10.0}, use={'VS': False}, total=total)
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        lines = stream.read().split('\n')
    record_id = coil_total_current_con_id if total else coil_current_con_id
    assert [int(lines[2]), int(lines[3])] == [record_id, 2]
    assert [int(lines[6]), int(lines[7])] == [record_id, 3]
    recon.read_fit_in()
    restored = recon._coil_current_cons
    assert [(con.ind, con.val, con.err, con.use, con.total) for con in restored] == [
        (1, -1.0E3, 10.0, True, total), (2, 5.0E3, 50.0, False, total)]


@pytest.mark.parametrize('targets,errs,kwargs,exc,match', [
    ({'CS1': 1.0}, {'CS1': 1.0}, {}, KeyError, 'Unknown coil set'),
    ({'PF1': 1.0, 'PF2': 1.0}, {'PF1': 1.0}, {}, KeyError, 'Missing coil current error'),
    ({'PF1': np.nan}, {'PF1': 1.0}, {}, ValueError, 'must be finite'),
    ({'PF1': True}, {'PF1': 1.0}, {}, ValueError, 'must be numeric'),
    ({'PF1': 1.0}, {'PF1': 0.0}, {}, ValueError, 'Error must be positive'),
    ({'PF1': 1.0}, {'PF1': np.inf}, {}, ValueError, 'Error must be finite'),
    ({'PF1': 1.0}, {'PF1': 1.0}, {'use': {'PF1': 1}}, ValueError, '`use` must be True or False'),
    ({'PF1': 1.0}, {'PF1': 1.0}, {'total': 1}, ValueError, '`total` must be True or False'),
])
def test_recon_coil_rejects_invalid_input(recon, targets, errs, kwargs, exc, match):
    '''Invalid coil current targets, errors or flags are rejected and leave the existing constraints unchanged'''
    recon.set_coil_currents({'VS': 1.0E3}, {'VS': 10.0})
    with pytest.raises(exc, match=match):
        recon.set_coil_currents(targets, errs, **kwargs)
    assert [(con.ind, con.val) for con in recon._coil_current_cons] == [(2, 1.0E3)]


def test_recon_coil_extra_errors_ignored(recon):
    '''Errors given for coil sets without a target are ignored, as before coil subsets were allowed'''
    recon.set_coil_currents({'PF1': 1.0E3}, {'PF1': 10.0, 'PF2': 20.0, 'CS1': 5.0})
    assert [(con.ind, con.val, con.err) for con in recon._coil_current_cons] == [(0, 1.0E3, 10.0)]


def test_recon_full_precision_round_trip(recon):
    '''Every real number in the constraint file is written with 17 significant digits, so values read back bitwise
    (errors, stored as weights 1/err, to within one rounding of the reciprocal)'''
    third = 1.0/3.0
    loc = [6.0 + third, 0.1 + 0.2]
    norm = [np.sqrt(0.5), 0.0, -np.sqrt(0.5)]
    recon.add_flux_loop(loc, np.pi, third*1.E-2)
    recon.add_Mirnov(loc, norm, -np.e, 0.07, length=-third, n_avg=7)
    recon.add_saddle(loc, [loc[0] + third, loc[1]], np.pi/7.0, third, 0.11)
    recon.add_pressure(loc, 1.0E5/7.0, third*1.E2)
    recon.set_coil_currents({'PF2': -1.0E6/7.0}, {'PF2': 1.0E3/3.0})
    recon.set_Ip(1.5E7/7.0, 1.0E5/3.0)
    recon.set_DFlux(-0.1/7.0, 0.003)
    recon.add_MSE(loc, [c + third for c in mse_coef_sets[1]], 0.1/3.0, 0.07, E_R=4.0E4/7.0, E_Z=-third)
    written = [dict(vars(con)) for con in recon.get_constraints()]
    recon.write_fit_in()
    with open(recon.con_file) as stream:
        assert '6.3333333333333330E+00' in stream.read()
    recon.read_fit_in()
    restored = [dict(vars(con)) for con in recon.get_constraints()]
    assert len(restored) == len(written) == 8
    for con_in, con_out in zip(written, restored):
        for key, value in con_in.items():
            if key == 'err':
                assert con_out[key] == pytest.approx(value, rel=4.5E-16, abs=0.0)
            elif key in ('loc', 'norm', 'pt1', 'pt2', 'coefs'):
                assert tuple(con_out[key]) == tuple(value)
            else:
                assert con_out[key] == value


def test_recon_reads_old_precision_file(recon):
    '''Constraint files written with the earlier 7-digit format are read as before'''
    with open(recon.con_file, 'w') as stream:
        stream.write('2\n\n7\n 6.333333E+00 3.000000E-01\n 3.141593E+00 3.000000E+02\n\n'
                     '1\n 6.333333E+00 3.000000E-01 0.000000E+00\n 1.000000E+00 0.000000E+00 0.000000E+00\n'
                     ' 2.500000E-01 1.000000E+02\n\n')
    recon.read_fit_in()
    assert recon._flux_loops[0].loc == (6.333333, 0.3)
    assert recon._flux_loops[0].val == 3.141593
    assert recon._mirnovs[0].err == 0.01
