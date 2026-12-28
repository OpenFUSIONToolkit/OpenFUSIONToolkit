#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: shaped fixed-boundary equilibrium (LCFS shape and length, profiles at the LCFS, reconstruction
# and diamagnetic flux targets) and calculations that require a free boundary
import ctypes
import pytest
import numpy as np
from tokamaker_testing import mp_run
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.TokaMaker import TokaMaker
from OpenFUSIONToolkit.TokaMaker._interface import tokamaker_get_limiter, tokamaker_get_vfixed
from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
from OpenFUSIONToolkit.TokaMaker.mug_tok import MUGToksim
from OpenFUSIONToolkit.TokaMaker.util import create_isoflux, create_power_flux_fun, read_eqdsk
from OpenFUSIONToolkit.TokaMaker.reconstruction import reconstruction


def boundary_loop(mesh_pts,mesh_lc):
    '''Ordered vertices of the mesh boundary (the LCFS of a fixed-boundary equilibrium)'''
    edge_count = {}
    for cell in mesh_lc:
        for i in range(3):
            edge = tuple(sorted((cell[i],cell[(i+1)%3])))
            edge_count[edge] = edge_count.get(edge,0) + 1
    neighbors = {}
    for edge, count in edge_count.items():
        if count == 1:
            neighbors.setdefault(edge[0],[]).append(edge[1])
            neighbors.setdefault(edge[1],[]).append(edge[0])
    start = next(iter(neighbors))
    loop = [start, neighbors[start][0]]
    while True:
        a, b = neighbors[loop[-1]]
        nxt = b if a == loop[-2] else a
        if nxt == start:
            break
        loop.append(nxt)
    return mesh_pts[loop,:]


def shape_params(pts):
    '''Elongation, triangularity and perimeter of a closed polygon, as defined in get_stats'''
    rmin, rmax = pts[:,0].min(), pts[:,0].max()
    iz_min, iz_max = pts[:,1].argmin(), pts[:,1].argmax()
    a = (rmax-rmin)/2.0
    R0 = (rmax+rmin)/2.0
    kappa = (pts[iz_max,1]-pts[iz_min,1])/(2.0*a)
    delta = (R0-(pts[iz_max,0]+pts[iz_min,0])/2.0)/a
    length = np.sum(np.linalg.norm(pts-np.roll(pts,1,axis=0),axis=1))
    return kappa, delta, length


def run_fixed_shape_case(fe_order,mp_q):
    LCFS_contour = create_isoflux(80,0.42,0.0,0.15,1.4,0.4)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(LCFS_contour,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=fe_order, F0=0.10752)
    mygs.set_targets(Ip=120.E3,Ip_ratio=1.0)
    mygs.init_psi()
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    eq_stats = mygs.get_stats()
    # Default fixed-boundary padding traces psi_hat=0.99 and projects it onto the LCFS
    _, _, _, dl, _, _ = mygs.get_q(np.r_[0.99,0.95,0.02],compute_geo=True)
    mp_q.put([eq_stats['kappa'], eq_stats['delta'], dl, shape_params(boundary_loop(mesh_pts,mesh_lc))])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("order", (2,3))
def test_fixed_boundary_lcfs_shape(order):
    '''Shaped fixed-boundary equilibrium: get_stats elongation and triangularity and the LCFS length from
    get_q(compute_geo=True) must describe the mesh boundary (the LCFS), not the padded surface inside it.'''
    results = mp_run(run_fixed_shape_case,(order,))
    assert results is not None, "FAILED: error in solve!"
    kappa, delta, dl, (kappa_b, delta_b, length_b) = results
    print("kappa = {0:.6F} (boundary {1:.6F}), delta = {2:.6F} (boundary {3:.6F}), dl = {4:.6F} (boundary {5:.6F})".format(
        kappa,kappa_b,delta,delta_b,dl,length_b))
    assert abs(kappa/kappa_b-1.0) < 1.E-3
    assert abs(delta-delta_b) < 5.E-3
    assert abs(dl/length_b-1.0) < 1.E-3


def run_fixed_recon_case(case,linearized,mp_q):
    LCFS_contour = create_isoflux(80,0.42,0.0,0.15,1.4,0.4)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(LCFS_contour,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.settings.nl_tol = 1.E-9
    F0 = 0.10752
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=F0)
    ffp_prof = create_power_flux_fun(40,1.5,2.0)
    pp_prof = create_power_flux_fun(40,2.0,1.5)
    # Synthetic measurements from the reference equilibrium: Ip, diamagnetic flux and four pressure probes
    mygs.set_profiles(ffp_prof=ffp_prof,foffset=F0,pp_prof=pp_prof)
    mygs.set_targets(Ip=120.E3,Ip_ratio=1.0)
    mygs.init_psi()
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    probes = [[0.40,0.0],[0.44,0.0],[0.47,0.05],[0.38,-0.05]]
    Ip_ref, _, _, _, dflux_ref, _, _ = mygs.get_globals()
    W_ref = mygs.get_stats()['W_MHD']
    myrecon = reconstruction(mygs)
    for pt in probes:
        myrecon.add_pressure(pt,1.0,1.0)
    myrecon.setup_constraints()
    p_ref = myrecon.eval_error()[:,1].copy()  # Model values of the constraints
    myrecon.reset_constraints()
    # Start 5% off in Ip (10% off in stored energy for the estore case), with F0 3% off for the F0 case
    mygs.set_profiles(ffp_prof=ffp_prof,foffset=F0*(1.03 if case == 'F0' else 1.0),pp_prof=pp_prof)
    if case == 'estore':
        mygs.set_targets(Ip=0.95*Ip_ref,estore=0.9*W_ref)
    elif case == 'conflict':
        # Conflicting stored energy and Ip_ratio targets, left for the fit driver to resolve (a solve would drop
        # the stored energy target itself)
        mygs.set_targets(Ip=0.95*Ip_ref,Ip_ratio=1.0,estore=0.9*W_ref)
    else:
        mygs.set_targets(Ip=0.95*Ip_ref,Ip_ratio=1.0)
    if case != 'conflict':
        mygs.solve()
    myrecon.set_Ip(Ip_ref,0.01*Ip_ref)
    myrecon.set_DFlux(dflux_ref,0.01*abs(dflux_ref))
    for pt, p in zip(probes,p_ref):
        myrecon.add_pressure(pt,p,0.01*p)
    myrecon.settings.fitF = False
    myrecon.settings.fitP = False
    myrecon.settings.fit_Pscale = True  # With an estore target the driver fits the target instead
    myrecon.settings.fitF0 = (case == 'F0')
    myrecon.reconstruct(linearized_fit=linearized,maxits=40)
    Ip, _, _, _, _, _, _ = mygs.get_globals()
    _, F, _, _, _ = mygs.get_profiles(psi=np.r_[1.0])
    # Targets after the fit: the fitted Ip target, and no Ip_ratio target (it would override the fitted p_scale)
    targets = mygs.get_targets()
    mp_q.put([Ip/Ip_ref, abs(F[0])/F0, mygs.get_stats()['W_MHD']/W_ref, targets['Ip']/Ip, 'Ip_ratio' in targets,
              'estore' in targets])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("linearized", (False,True))
@pytest.mark.parametrize("case", ('Ip','F0','estore','conflict'))
def test_fixed_boundary_recon(case,linearized):
    '''Fixed-boundary reconstruction with the Fortran fit driver (`reconstruct`) from synthetic Ip, diamagnetic
    flux and pressure measurements. The fit adjusts the Ip target and either the pressure scale, F0 as well, or a
    stored energy target in place of the pressure scale, starting 3-10% away from the reference equilibrium, with
    Jacobian columns from full solves or from single frozen-source steps (`linearized_fit`). The fitted Ip,
    F0 and stored energy must return to the reference values within 1E-4, and the Python targets must match the fit
    (fitted Ip target, Ip_ratio target disabled for the fitted pressure scale). With conflicting Ip_ratio and
    stored energy targets ('conflict') the driver follows the solver, which ignores the stored energy target, so
    it fits the pressure scale and disables both targets.'''
    results = mp_run(run_fixed_recon_case,(case,linearized))
    assert results is not None, "FAILED: error in solve!"
    Ip_ratio, F0_ratio, W_ratio, Ip_target_ratio, has_Ip_ratio, has_estore = results
    assert abs(Ip_target_ratio-1.0) < 1.E-6
    assert not has_Ip_ratio
    assert has_estore == (case == 'estore')
    print("Ip/Ip_ref = {0:.6F}, F0/F0_ref = {1:.6F}, W/W_ref = {2:.6F}".format(Ip_ratio,F0_ratio,W_ratio))
    # Synthetic data from the reference equilibrium, so a converged fit recovers it closely
    assert abs(Ip_ratio-1.0) < 1.E-4
    assert abs(F0_ratio-1.0) < 1.E-4
    assert abs(W_ratio-1.0) < 1.E-4


def setup_fixed_reference():
    '''Fixed-boundary model of `run_fixed_recon_case`, solved with Ip and Ip_ratio targets'''
    LCFS_contour = create_isoflux(80,0.42,0.0,0.15,1.4,0.4)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(LCFS_contour,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.settings.nl_tol = 1.E-9
    F0 = 0.10752
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=F0)
    mygs.set_profiles(ffp_prof=create_power_flux_fun(40,1.5,2.0),foffset=F0,pp_prof=create_power_flux_fun(40,2.0,1.5))
    mygs.set_targets(Ip=120.E3,Ip_ratio=1.0)
    mygs.init_psi()
    mygs.solve()
    return myOFT, mygs


def run_fixed_dflux_case(dflux_factor,mp_q):
    _, mygs = setup_fixed_reference()
    Ip, _, _, _, dflux_ref, _, _ = mygs.get_globals()
    dflux_target = dflux_factor*dflux_ref
    mygs.set_targets(Ip=Ip,Dflux=dflux_target)
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    _, _, _, _, dflux, _, _ = mygs.get_globals()
    mp_q.put([dflux/dflux_target])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("dflux_factor", (-2.0,-2.25))
def test_fixed_boundary_dflux_diamagnetic(dflux_factor):
    '''Nonlinear solve with Ip and diamagnetic flux targets, where the target reverses the paramagnetic flux of
    the reference equilibrium. The diamagnetic flux varies as |F| = (F0^2 + ffp_scale*f)^(1/2), so an unlimited
    linear update of ffp_scale overshoots the target and drives F^2 negative (non-finite source); the limited
    update must converge to the target, including one close to the largest reachable (about -2.3 times the
    reference).'''
    results = mp_run(run_fixed_dflux_case,(dflux_factor,))
    assert results is not None, "FAILED: error in solve!"
    assert abs(results[0]-1.0) < 1.E-6


def run_fixed_dflux_met_case(mp_q):
    _, mygs = setup_fixed_reference()
    Ip, _, _, _, _, _, _ = mygs.get_globals()
    # Strongly diamagnetic equilibrium: F^2 falls below (F0/10)^2, the floor of the limited diamagnetic flux update
    mygs.set_targets(Ip=Ip,Ip_ratio=-0.505)
    mygs.solve()
    _, F, _, _, _ = mygs.get_profiles(npsi=200)
    F2_min = (F**2).min()/0.10752**2
    _, _, _, _, dflux, _, _ = mygs.get_globals()
    mygs.set_targets(Ip=Ip,Dflux=dflux)
    try:
        mygs.solve()
    except ValueError:
        mp_q.put([F2_min, None])
        return
    _, _, _, _, dflux_new, _, _ = mygs.get_globals()
    mp_q.put([F2_min, dflux_new/dflux])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_fixed_boundary_dflux_met_below_floor():
    '''Nonlinear solve with a diamagnetic flux target equal to the flux of the starting equilibrium, where F^2 is
    already below the floor of the limited update somewhere in the plasma: round-off updates must not count as
    limited, so the solve must converge (to the same flux) rather than fail on "maxits".'''
    results = mp_run(run_fixed_dflux_met_case,())
    assert results is not None, "FAILED: error in solve!"
    F2_min, dflux_ratio = results
    assert F2_min < 1.E-2  # Starting state below the floor
    assert dflux_ratio is not None, "FAILED: solve with met Dflux target"
    assert abs(dflux_ratio-1.0) < 1.E-6


def run_fixed_dflux_zero_ffp_case(case,mp_q):
    _, mygs = setup_fixed_reference()
    Ip, _, _, _, dflux_ref, _, _ = mygs.get_globals()
    # No F*F' source (F = F0 everywhere), so the diamagnetic flux is zero for any ffp_scale
    mygs.set_profiles(ffp_prof={'type': 'linterp', 'x': np.array([0.0,1.0]), 'y': np.zeros(2)},foffset=0.10752,
                      pp_prof=create_power_flux_fun(40,2.0,1.5))
    dflux_target = dflux_ref if case.endswith('unmet') else 0.0
    if case.startswith('Ip'):
        mygs.set_targets(Ip=Ip,Dflux=dflux_target)
    else:
        mygs.set_targets(Dflux=dflux_target)
    try:
        mygs.solve()
    except ValueError:
        mp_q.put([None])
        return
    Ip_new, _, _, _, dflux, _, _ = mygs.get_globals()
    mp_q.put([dflux, Ip_new/Ip])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("case", ('Ip_met','Ip_unmet','noIp_met','noIp_unmet'))
def test_fixed_boundary_dflux_zero_ffp(case):
    '''Nonlinear solve with a zero F*F' profile, where the diamagnetic flux does not depend on the scale factors,
    and a diamagnetic flux target that is met (zero) or not (the reference flux), with or without a plasma current
    target. A met target must solve (holding the scale factor the current target leaves free) and an unmet one
    must fail rather than converge to zero flux.'''
    results = mp_run(run_fixed_dflux_zero_ffp_case,(case,))
    assert results is not None, "FAILED: error in setup!"
    if case.endswith('unmet'):
        assert results[0] is None
    else:
        assert results[0] is not None, "FAILED: solve with met Dflux target"
        dflux, Ip_ratio = results
        assert dflux == 0.0
        if case.startswith('Ip'):
            assert abs(Ip_ratio-1.0) < 1.E-6


@pytest.mark.coverage
def test_fixed_boundary_dflux_unreachable():
    '''Nonlinear solve with a diamagnetic flux target that would need F^2 < 0 in the plasma (four times the
    reference flux, reversed): the limited update must not converge to a different flux, so the solve fails.'''
    results = mp_run(run_fixed_dflux_case,(-4.0,))
    assert results is None


def run_fixed_jacobian_fallback_case(fail_at,mp_q):
    import io
    import contextlib
    _, mygs = setup_fixed_reference()
    mygs.set_targets(Ip=120.E3)  # Leave p_scale free (an Ip_ratio target would set it in the solve)
    mygs.solve()
    myrecon = reconstruction(mygs)
    myrecon.set_Ip(120.E3,1.2E3)
    for pt in [[0.40,0.0],[0.44,0.0]]:
        myrecon.add_pressure(pt,1.0,0.01)
    myrecon.settings.fitF = False
    myrecon.settings.fitP = False
    myrecon.settings.fit_Pscale = True
    myrecon.setup_constraints()
    x0, _ = myrecon.setup_get_opt()
    jac_full = reconstruction.opt_error_jacobian(x0,myrecon,False)
    # Force frozen-source steps to fail: every one ('center'), or all but the one at the Jacobian center ('columns')
    lin_solve = mygs.lin_solve
    ncalls = [0]
    def failed_lin_solve():
        ncalls[0] += 1
        if (fail_at == 'columns') and (ncalls[0] == 1):
            return lin_solve()
        raise ValueError('Forced frozen-source step failure')
    mygs.lin_solve = failed_lin_solve
    myrecon.settings.linearized_jacobian = True
    out = io.StringIO()  # oft_warning prints the warning
    with contextlib.redirect_stdout(out):
        jac_lin = reconstruction.opt_error_jacobian(x0,myrecon,False)
    warned = ('Frozen-source step failed at the Jacobian center' if fail_at == 'center'
              else 'Frozen-source step failed for Jacobian column') in out.getvalue()
    mp_q.put([warned, abs(jac_lin-jac_full).max()/abs(jac_full).max()])
    oftpy_dump_cov()


@pytest.mark.coverage
@pytest.mark.parametrize("fail_at", ('center','columns'))
def test_fixed_boundary_jacobian_fallback(fail_at):
    '''Python reconstruction Jacobian (`opt_error_jacobian`) with `settings.linearized_jacobian` when the
    frozen-source step at the Jacobian center fails, or the steps of its columns fail: differences against the
    failure error would be meaningless, so the Jacobian must fall back to full solves (with a warning) and match
    the full-solve Jacobian.'''
    results = mp_run(run_fixed_jacobian_fallback_case,(fail_at,))
    assert results is not None, "FAILED: error in solve!"
    warned, jac_diff = results
    assert warned
    assert jac_diff < 1.E-8


def run_fixed_flat_eqdsk_case(mp_q):
    LCFS_contour = create_isoflux(80,0.42,0.0,0.15,1.4,0.4)
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(LCFS_contour,'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=0.10752)
    mygs.set_profiles(ffp_prof={'type': 'flat'},pp_prof={'type': 'flat'})
    mygs.set_targets(Ip=120.E3,Ip_ratio=1.0)
    mygs.init_psi()
    try:
        mygs.solve()
    except ValueError:
        mp_q.put(None)
        return
    mygs.save_eqdsk('fixed_flat.eqdsk',nr=33,nz=33,truncate_eq=False)
    eqdsk = read_eqdsk('fixed_flat.eqdsk')
    # psi_hat = 1 is the LCFS in the default tokamak convention
    _, _, fp, _, pp = mygs.get_profiles(psi=np.r_[0.98,0.99,1.0])
    mp_q.put([eqdsk['ffprim'], eqdsk['pprime'], eqdsk['psimag'], eqdsk['psibry'], fp, pp])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_fixed_boundary_flat_eqdsk_lcfs():
    '''Flat FF' and P' profiles are finite up to the LCFS, so the last points of an untruncated g-file and
    get_profiles() at psi_hat=1 must hold the limit from inside the plasma, not 0. The fixed boundary has
    psi_a = 0, so the last g-file point x2-(x2-x1) is psi_a exactly, where flat profiles evaluate to 0.'''
    results = mp_run(run_fixed_flat_eqdsk_case,())
    assert results is not None, "FAILED: error in solve!"
    ffprim, pprime, psimag, psibry, fp, pp = results
    print("psimag = {0:.6E}, psibry = {1:.6E}".format(psimag,psibry))
    print("FF' = {0}".format(ffprim[-3:]))
    print("P'  = {0}".format(pprime[-3:]))
    print("get_profiles: F' = {0}, P' = {1}".format(fp,pp))
    # P' is uniform; FF' = F*F' varies only through F, so compare with the linear extrapolation
    assert pprime[-1] != 0.0
    assert abs(pprime[-1]/pprime[-2]-1.0) < 1.E-8
    ffprim_lin = 2.0*ffprim[-2]-ffprim[-3]
    assert ffprim[-1] != 0.0
    assert abs(ffprim[-1]/ffprim_lin-1.0) < 1.E-4
    # F' = FF'/F varies with F near the edge, so compare with the linear extrapolation as for FF'
    for prof in (fp, pp):
        assert prof[-1] != 0.0
        assert abs(prof[-1]/(2.0*prof[-2]-prof[-3])-1.0) < 1.E-4


def run_fixed_results_kept_case(mp_q):
    _, mygs = setup_fixed_reference()
    results = {}
    # Second call after changing the plasma current, so the flux differs on the same boundary points
    pts, flux = mygs.get_vfixed()
    pts_copy, flux_copy = pts.copy(), flux.copy()
    mygs.set_targets(Ip=60.E3,Ip_ratio=1.0)
    mygs.solve()
    pts_new, flux_new = mygs.get_vfixed()
    results['vfixed_kept'] = [np.array_equal(pts,pts_copy), np.array_equal(flux,flux_copy)]
    results['vfixed_owned'] = [arr.flags['OWNDATA'] for arr in (pts,flux,pts_new,flux_new)]
    results['vfixed_pts_diff'] = abs(pts_new-pts_copy).max()
    results['vfixed_flux_diff'] = abs(flux_new-flux_copy).max()/abs(flux_copy).max()
    # The limiter contour is read in `setup_model`, so set up a second model shifted by 0.1 m in R
    lim_contour, lim_contours = mygs.lim_contour, mygs.lim_contours
    lim_copy, lims_copy = lim_contour.copy(), [contour.copy() for contour in lim_contours]
    gs_mesh = gs_Domain()
    gs_mesh.define_region('plasma',0.015,'plasma')
    gs_mesh.add_polygon(create_isoflux(80,0.52,0.0,0.15,1.4,0.4),'plasma')
    mesh_pts, mesh_lc, _ = gs_mesh.build_mesh()
    mygs.reset()
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, order=2, F0=0.10752)
    results['lim_kept'] = [np.array_equal(lim_contour,lim_copy)]
    results['lim_kept'] += [np.array_equal(contour,contour_copy) for contour, contour_copy in zip(lim_contours,lims_copy)]
    results['lim_owned'] = [contour.flags['OWNDATA'] for contour in lim_contours+mygs.lim_contours]
    results['lim_shift'] = [mygs.lim_contour[:,0].min()-lim_copy[:,0].min(), mygs.lim_contour[:,0].max()-lim_copy[:,0].max()]
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_fixed_boundary_results_kept():
    '''Boundary points and fluxes from `get_vfixed` and the limiter contours from `setup_model` must not change when
    they are computed again (for a different equilibrium or model): each call must return new arrays that own their
    memory, not views of Fortran memory or of a shared buffer.'''
    results = mp_run(run_fixed_results_kept_case,())
    assert results is not None, "FAILED: error in solve!"
    assert all(results['vfixed_kept'])
    assert all(results['vfixed_owned'])
    # The second call must return new values for the comparison above to be meaningful
    assert results['vfixed_pts_diff'] == 0.0
    assert results['vfixed_flux_diff'] > 0.1
    assert all(results['lim_kept'])
    assert all(results['lim_owned'])
    assert np.allclose(results['lim_shift'],0.1,atol=1.E-3)


def run_fixed_buffer_case(mp_q):
    _, mygs = setup_fixed_reference()
    pts_ref, flux_ref = mygs.get_vfixed()
    nbp = pts_ref.shape[0]
    nlim = mygs.lim_contour.shape[0]-1  # Python repeats the first point to close the contour

    def call_vfixed(size):
        npts = ctypes.c_int(size)
        pts, flux = np.full((nbp,2),np.nan), np.full((nbp,),np.nan)
        error_string = mygs._oft_env.get_c_errorbuff()
        tokamaker_get_vfixed(mygs._tMaker_equil[0].c_ptr,ctypes.byref(npts),pts,flux,error_string)
        untouched = np.isnan(pts).all() and np.isnan(flux).all()
        return npts.value, error_string.value.decode(), untouched, pts, flux

    def call_limiter(size,size_loops):
        npts, nloops = ctypes.c_int(size), ctypes.c_int(size_loops)
        pts, loop_ptr = np.full((nlim,2),np.nan), np.full((2,),-1,dtype=np.int32)
        error_string = mygs._oft_env.get_c_errorbuff()
        tokamaker_get_limiter(mygs.c_ptr,ctypes.byref(npts),pts,ctypes.byref(nloops),loop_ptr,error_string)
        untouched = np.isnan(pts).all() and (loop_ptr == -1).all()
        return (npts.value, nloops.value), error_string.value.decode(), untouched, pts, loop_ptr

    # The plotting mesh of an order=2 model has an extra point on each edge of the boundary
    results = {'nbound': boundary_loop(mygs.r[:,:2],mygs.lc).shape[0]//2, 'nbound_api': [nbp, nlim]}
    results['vfixed_query'] = [call_vfixed(size)[:3] for size in (0,-1)]
    results['vfixed_small'] = [call_vfixed(size)[:3] for size in (1,nbp-1)]
    results['limiter_query'] = [call_limiter(*sizes)[:3] for sizes in ((0,0),(-1,-1))]
    results['limiter_small'] = [call_limiter(*sizes)[:3] for sizes in ((1,1),(nlim-1,1),(nlim,0))]
    npts, error, _, pts, flux = call_vfixed(nbp)
    results['vfixed_fill'] = [npts, error, np.array_equal(pts,pts_ref), np.allclose(flux,flux_ref,rtol=1.E-10,atol=0.0)]
    sizes, error, _, pts, loop_ptr = call_limiter(nlim,1)
    results['limiter_fill'] = [sizes, error, np.array_equal(pts,mygs.lim_contour[:-1,:]), loop_ptr.tolist()]
    mp_q.put(results)
    oftpy_dump_cov()


@pytest.mark.coverage
def test_fixed_boundary_buffer_sizes():
    '''Wrapper routines behind `get_vfixed` and the limiter contours, which fill arrays allocated in Python: a call
    with a size of zero or less must return the number of boundary points (and limiter loops) without using the
    arrays, a size that is too small must return an error and leave the arrays unchanged, and arrays of the
    returned size must be filled with the same values as the public API. Sizes are checked against the
    boundary of the mesh.'''
    results = mp_run(run_fixed_buffer_case,())
    assert results is not None, "FAILED: error in solve!"
    n = results['nbound']
    assert results['nbound_api'] == [n,n]  # The mesh is the plasma region, so its boundary is also the limiter
    assert results['vfixed_query'] == [(n,'',True)]*2
    assert results['limiter_query'] == [((n,1),'',True)]*2
    for size, error, untouched in results['vfixed_small']:
        assert size == n
        assert 'too small' in error
        assert untouched
    for sizes, error, untouched in results['limiter_small']:
        assert sizes == (n,1)
        assert 'too small' in error
        assert untouched
    assert results['vfixed_fill'] == [n,'',True,True]
    assert results['limiter_fill'] == [(n,1),'',True,[1,n+1]]


def run_free_vfixed_case(mp_q):
    gs_mesh = gs_Domain(rextent=1.0,zextents=[0.0,1.0])
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('coil',0.1,'coil')
    gs_mesh.add_rectangle(0.4,0.4,0.2,0.2,'plasma')
    gs_mesh.add_rectangle(0.8,0.8,0.1,0.1,'coil')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, coil_dict=gs_mesh.get_coils(), order=2)
    try:
        mygs.get_vfixed()
    except Exception as e:
        mp_q.put(str(e))
    else:
        mp_q.put('')
    oftpy_dump_cov()


@pytest.mark.coverage
def test_free_boundary_vfixed_unsupported():
    '''`get_vfixed` raises a clear error for a free-boundary model instead of ending the Python process'''
    error = mp_run(run_free_vfixed_case,())
    assert error is not None, "FAILED: process died!"
    assert 'requires a fixed-boundary model' in error


def run_fixed_td_case(mp_q):
    # Fixed-boundary model with a conducting region and a coil
    gs_mesh = gs_Domain(rextent=1.0,zextents=[0.0,1.0])
    gs_mesh.define_region('air',0.1,'boundary')
    gs_mesh.define_region('plasma',0.1,'plasma')
    gs_mesh.define_region('vv',0.1,'conductor',eta=1.E-6)
    gs_mesh.define_region('coil',0.1,'coil')
    gs_mesh.add_rectangle(0.4,0.4,0.2,0.2,'plasma')
    gs_mesh.add_rectangle(0.8,0.4,0.1,0.1,'vv')
    gs_mesh.add_rectangle(0.8,0.8,0.1,0.1,'coil')
    mesh_pts, mesh_lc, mesh_reg = gs_mesh.build_mesh()
    myOFT = OFT_env(nthreads=-1)
    mygs = TokaMaker(myOFT)
    mygs.settings.free_boundary = False
    mygs.setup_model(mesh_pts, mesh_lc, reg=mesh_reg, cond_dict=gs_mesh.get_conductors(),
        coil_dict=gs_mesh.get_coils(), order=2)
    mygs.set_coil_currents({'COIL': 1.E3})
    psi0 = mygs.vac_solve().get_psi(False)
    mug_sim = MUGToksim(mygs)
    calls = {
        'compute_linear_stability': lambda: mygs.compute_linear_stability(1.E3,2),
        'compute_wall_modes': lambda: mygs.compute_wall_modes(2),
        'setup_td': lambda: mygs.setup_td(1.E-3,1.E-13,1.E-11),
        'set_psi_dt': lambda: mygs.set_psi_dt(psi0,1.E-3),
        'mugtok_setup': lambda: mug_sim.setup(1.E-3,1.E-13,1.E-11,{})
    }
    errors = {}
    for name, call in calls.items():
        try:
            call()
        except Exception as e:
            errors[name] = str(e)
        else:
            errors[name] = ''
    # Clearing the time step is allowed, and the rejected calls must not affect later solves
    mygs.set_psi_dt(psi0,-1.0)
    psi1 = mygs.vac_solve().get_psi(False)
    mp_q.put([errors, abs(psi1-psi0).max()/abs(psi0).max()])
    oftpy_dump_cov()


@pytest.mark.coverage
def test_fixed_boundary_td_unsupported():
    '''Time-dependent, linear stability and wall-mode calculations raise a clear error for a fixed-boundary model'''
    results = mp_run(run_fixed_td_case,())
    assert results is not None, "FAILED: process died!"
    errors, psi_diff = results
    assert len(errors) == 5
    for name, error in errors.items():
        assert 'require a free-boundary model' in error, name
    assert psi_diff < 1.E-10
