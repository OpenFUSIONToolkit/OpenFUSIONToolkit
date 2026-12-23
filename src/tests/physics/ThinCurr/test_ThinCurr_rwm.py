#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# ThinCurr tests: resistive wall mode (RWM) model of plasma modes inside a toroidal wall, driven by saddle coils
import numpy as np
import pytest
import scipy.linalg
from thincurr_testing import mp_run, mu0, get_oft_env
from OpenFUSIONToolkit._interface import oftpy_dump_cov
from OpenFUSIONToolkit.io import write_oft_xml
from OpenFUSIONToolkit.ThinCurr.coils import ThinCurr_Icoil, ThinCurr_Vcoil, ThinCurr_XML
from OpenFUSIONToolkit.ThinCurr.sensor import flux_loop, Mirnov

ETA_WALL = 1.E-5
TAU_ALFVEN = 1.E-6
COIL_CURRS = np.r_[1.0, -0.7j]
# Boozer (s, alpha): stable, unstable on wall and Alfven time scales, and stable with torque only
BOOZER_POINTS = ((-0.3, 0.5), (0.1, 0.01), (1.0, 0.01), (0.0, 0.3))
FREQS = (20.0, 1.E3)


def write_coils(filename, vcoils):
    '''Two saddle coils outside the wall, a quarter turn apart, as V-coils or I-coils'''
    xml_block = ThinCurr_XML()
    xml_block.set_eta([ETA_WALL])
    for i, phi0 in enumerate((0.0, 0.5*np.pi)):
        phi = phi0 + np.linspace(-0.6, 0.6, 13)
        phi = np.r_[phi, phi[::-1], phi[0]]
        z = np.r_[np.full(13, -0.3), np.full(13, 0.3), -0.3]
        pts = np.c_[1.7*np.cos(phi), 1.7*np.sin(phi), z]
        if vcoils:
            coil = ThinCurr_Vcoil('SADDLE_{0}'.format(i+1), resistivity_per_length=1.E-4, radius=0.01)
            coil.add_subcoil(pts=pts)
            xml_block.add_Vcoil(coil)
        else:
            coil = ThinCurr_Icoil('SADDLE_{0}'.format(i+1))
            coil.add_subcoil(pts=pts)
            xml_block.add_Icoil(coil)
    write_oft_xml([xml_block], filename)


def build_plasma(mesh_file, nd):
    '''Plasma surface (R=1.0, a=0.35) with currents for `nd` modes: cosine and sine phases of n=1 with m=2, then m=3'''
    from OpenFUSIONToolkit.ThinCurr import ThinCurr
    from OpenFUSIONToolkit.ThinCurr.meshing import build_torus_bnorm_grid, ThinCurr_periodic_toroid
    ntheta, nphi = 18, 24
    theta = np.linspace(0.0, 2.0*np.pi, 200, endpoint=False)
    currents = []
    for m in (2, 3):
        bnorm_file = 'rwm_mode_{0}_{1}.dat'.format(nd, m)
        np.savetxt(bnorm_file, np.c_[1.0+0.35*np.cos(theta), 0.35*np.sin(theta), np.cos(m*theta), np.sin(m*theta)],
                   header='{0} 1'.format(theta.shape[0]), comments='')
        r_grid, bnorm, nfp = build_torus_bnorm_grid(bnorm_file, ntheta, nphi)
        plasma = ThinCurr_periodic_toroid(r_grid, nfp, ntheta, nphi)
        if m == 2:
            plasma.write_to_file(mesh_file)
            tw_plasma = ThinCurr(get_oft_env())
            tw_plasma.setup_model(mesh_file=mesh_file)
            tw_plasma.compute_Lmat()
        for bn in bnorm.reshape((2, -1)):
            currents.append(np.linalg.solve(tw_plasma.Lmat, plasma.nodes_to_unique(tw_plasma.scale_va(bn))))
    return np.array(currents[:nd])


class DenseReference:
    '''RWM model solved with full dense matrices, directly from the matrices of the wall and plasma models

    The plasma mode columns of the vacuum inductance matrix are scaled by the permeability `p = -1/(s+i*a)`, and the
    wall and coil fluxes gain the field of the plasma currents induced to shield (or amplify) the applied flux. This
    must stay independent of `RWMmodel`, as it is the reference for changes to its algorithms.
    '''
    def __init__(self, tw_wall, tw_mode, drive, sensor_file):
        self.nd = drive.shape[0]
        self.nw = tw_wall.nelems - tw_wall.n_vcoils
        n_mode = tw_mode.nelems - tw_mode.n_vcoils
        # Vacuum inductance with unknowns ordered as wall, plasma modes, and coils
        expand = np.zeros((tw_mode.nelems, self.nd))
        expand[:n_mode,:] = drive.T
        cross = (expand.T @ tw_mode.cross_coupling(tw_wall))[:,:self.nw]
        Lwall = np.array(tw_wall.Lmat)
        Lmode = np.array(tw_mode.Lmat)
        self.L = np.block([
            [Lwall[:self.nw,:self.nw], cross.T, Lwall[:self.nw,self.nw:]],
            [cross, expand.T @ Lmode @ expand, expand.T @ Lmode[:,n_mode:]]
        ])
        Rd = expand.T @ tw_mode.Rmat.toarray() @ expand
        Ld = self.L[self.nw:,self.nw:self.nw+self.nd]
        Rd /= TAU_ALFVEN*np.linalg.eigvals(np.linalg.solve(Ld, Rd)).real.min()
        self.R = scipy.linalg.block_diag(tw_wall.Rmat.toarray()[:self.nw,:self.nw], Rd)
        Ms_wall = np.array(tw_wall.compute_Msensor(sensor_file)[0])
        Ms_mode = np.array(tw_mode.compute_Msensor(sensor_file)[0])
        self.M = np.hstack((Ms_wall[:self.nw,:].T, Ms_mode.T @ expand, Ms_wall[self.nw:,:].T))

    def effective(self, s, a):
        '''Effective inductance `(nw+nd,nw+nd+n_vcoils)` and sensor `(nsensors,nw+nd+n_vcoils)` matrices'''
        plasma = slice(self.nw, self.nw+self.nd)
        p = -1.0/(s + 1j*a)
        induced = (p-1.0)*np.linalg.solve(self.L[plasma,plasma], self.L[plasma,:])
        return self.L + self.L[:,plasma] @ induced, self.M + self.M[:,plasma] @ induced

    def eigenvalues(self, s, a):
        '''Every eigenvalue, ordered by decreasing growth rate'''
        L_eff = self.effective(s, a)[0][:,:self.nw+self.nd]
        vals = np.linalg.eigvals(np.linalg.solve(L_eff, -self.R))
        return vals[np.argsort(-vals.real)]

    def response(self, s, a, omega, currs):
        '''Wall and plasma currents and sensor signals'''
        L_eff, M_eff = self.effective(s, a)
        n = self.nw + self.nd
        currents = np.linalg.solve(1j*omega*L_eff[:,:n] + self.R, -1j*omega*L_eff[:,n:] @ currs)
        return currents, M_eff @ np.r_[currents, currs]


def rel_diff(val, ref):
    '''Relative difference in the 2-norm'''
    return np.linalg.norm(val-ref)/np.linalg.norm(ref)


def raises_value_error(func, *args, **kwargs):
    '''Does the call raise a `ValueError`?'''
    try:
        func(*args, **kwargs)
    except ValueError:
        return True
    return False


def run_rwm(nd, mp_q):
    '''Largest differences between `RWMmodel` and the references, with the growth rates found at each point'''
    result = None
    try:
        from OpenFUSIONToolkit.ThinCurr import ThinCurr
        from OpenFUSIONToolkit.ThinCurr.rwm import RWMmodel
        from OpenFUSIONToolkit.ThinCurr.sensor import save_sensors
        names = {key: 'rwm_{0}_{1}'.format(key, nd) for key in ('vcoils', 'icoils', 'plasma', 'sensors')}
        write_coils(names['vcoils'], True)
        write_coils(names['icoils'], False)
        drive = build_plasma(names['plasma'], nd)
        loop = np.array([[1.42, -0.1, -0.1], [1.42, 0.1, -0.1], [1.42, 0.1, 0.1], [1.42, -0.1, 0.1], [1.42, -0.1, -0.1]])
        sensors = [flux_loop(loop, 'LOOP'), Mirnov([0.0, 1.43, 0.05], [0.0, 0.0, 1.0], 'PROBE', dx=None)]
        save_sensors(sensors, names['sensors'])
        tw_wall = ThinCurr(get_oft_env())
        tw_wall.setup_model(mesh_file='tw_test-torus.h5', xml_filename=names['vcoils'])
        tw_mode = ThinCurr(get_oft_env())
        tw_mode.setup_model(mesh_file=names['plasma'], xml_filename=names['vcoils'])
        model = RWMmodel(tw_wall, tw_mode, drive, TAU_ALFVEN, sensors)
        ref = DenseReference(tw_wall, tw_mode, drive, names['sensors'])
        out = {'fr': [], 'direct': [], 'scan': [], 'sensors': [], 'eig': [], 'residual': [], 'growth': [], 'zero_freq': []}

        out['input_checks'] = [
            raises_value_error(model.eigenvalues),  # Boozer parameters not set yet
            raises_value_error(model.compute_fr, 1.0, COIL_CURRS),
            raises_value_error(model.compute_L_ef, 0.0, 0.0),
            raises_value_error(model.scan_fr, 1.0, COIL_CURRS),
            raises_value_error(model.scan_fr, 1.0, COIL_CURRS, np.r_[0.1, 0.0], 0.0),
            raises_value_error(model.scan_fr, 1.0, COIL_CURRS[:1], 0.1, 0.1),
            raises_value_error(RWMmodel, tw_wall, tw_mode, drive[:,:-1], TAU_ALFVEN),
            raises_value_error(RWMmodel, tw_wall, tw_mode, drive, 0.0)
        ]

        # Without the plasma, compare with the ThinCurr frequency response of the wall driven by I-coils
        tw_icoil = ThinCurr(get_oft_env())
        tw_icoil.setup_model(mesh_file='tw_test-torus.h5', xml_filename=names['icoils'])
        flux = np.array(tw_icoil.compute_Mcoil()).T @ COIL_CURRS
        # I-coil mutuals are per Amp, while V-coil currents are in internal units
        flux = flux/mu0
        tw_icoil.compute_Lmat()
        tw_icoil.compute_Rmat()
        out['vacuum'] = []
        for freq in FREQS:
            wall = tw_icoil.compute_freq_response(fdriver=np.array([flux.real, flux.imag]), freq=freq, direct=True)
            vac = model.compute_fr(2.0*np.pi*freq, COIL_CURRS, wall_only=True)
            out['vacuum'].append(rel_diff(vac[:-nd], wall[0,:]+1j*wall[1,:]))
            out['vacuum'].append(np.linalg.norm(vac[-nd:]))

        # Scan over frequency (plus zero, with no induced currents) and Boozer parameters in one call
        omegas = 2.0*np.pi*np.r_[0.0, FREQS]
        s_vals, a_vals = np.array(BOOZER_POINTS).T
        scan_signals, scan_modes = model.scan_fr(omegas[None,:], COIL_CURRS, s_vals[:,None], a_vals[:,None])
        out['scan_shapes'] = (scan_signals.shape, scan_modes.shape)
        vac_signals, vac_modes = model.scan_fr(omegas, COIL_CURRS, wall_only=True)
        out['vacuum'].append(np.linalg.norm(vac_modes))
        for i, omega in enumerate(omegas):
            vac = model.compute_fr(omega, COIL_CURRS, wall_only=True, direct=True)
            out['vacuum'].append(rel_diff(vac_signals[i], ref.M[:,:-2-nd] @ vac[:-nd] + ref.M[:,-2:] @ COIL_CURRS))

        for i, (s, a) in enumerate(BOOZER_POINTS):
            model.compute_L_ef(s, a)
            for j, freq in enumerate((0.0,) + FREQS):
                omega = 2.0*np.pi*freq
                currents = model.compute_fr(omega, COIL_CURRS)
                signals = model.Msw_ef @ currents[:-nd] + model.Msd_ef @ currents[-nd:] + model.Msc_ef @ COIL_CURRS
                currents_ref, signals_ref = ref.response(s, a, omega, COIL_CURRS)
                out['scan'].append(rel_diff(scan_signals[i,j], signals_ref))
                if freq == 0.0:
                    out['zero_freq'].append(np.linalg.norm(currents) + np.linalg.norm(scan_modes[i,j]))
                    continue
                out['fr'].append(rel_diff(currents, currents_ref))
                out['scan'].append(rel_diff(scan_modes[i,j], currents_ref[-nd:]))
                out['direct'].append(rel_diff(model.compute_fr(omega, COIL_CURRS, direct=True), currents_ref))
                out['sensors'].append(rel_diff(signals, signals_ref))
            vals, vecs = model.eigenvalues(12)
            vals_ref = ref.eigenvalues(s, a)
            # Leave out the last few modes, as nearly equal growth rates make the cutoff ambiguous
            leading = vals_ref[:8]
            out['eig'].append(max(np.abs(vals-val).min()/abs(val) for val in leading))
            # Residual of the standard eigenproblem, as the flux form is dominated by the very resistive plasma modes
            L_eff = ref.effective(s, a)[0][:,:-COIL_CURRS.shape[0]]
            out['residual'].append(rel_diff(np.linalg.solve(L_eff, -ref.R @ vecs)/vals, vecs))
            out['growth'].append(vals.real.max())
        result = out
    except BaseException as e:
        print(repr(e))
    oftpy_dump_cov()
    mp_q.put(result)


@pytest.mark.coverage
def test_wall_krylov():
    '''Krylov solver for the wall: convergence at several frequencies, dependent and zero sources, and exhausted bases'''
    from OpenFUSIONToolkit.ThinCurr.rwm import WallKrylov
    n = 120
    rng = np.random.default_rng(0)
    rot = np.linalg.qr(rng.standard_normal((n, n)))[0]
    L = (rot*np.logspace(-4, 0, n)) @ rot.T
    R = np.diag(np.linspace(1.0, 3.0, n))
    sources = rng.standard_normal((n, 4))
    sources[:,2] = sources[:,0] - 2.0*sources[:,1]
    sources[:,3] = 0.0

    def build(**kwargs):
        return WallKrylov(lambda vecs: L @ vecs, R, lambda vecs: np.linalg.solve(R, vecs), sources, **kwargs)

    solver = build()
    sizes = []
    # Later frequencies extend the basis, until it spans the full space
    for omegas, tol in ((np.r_[0.0, 0.1], 1.E-6), (np.r_[-3.0, 10.0], 1.E-10), (np.r_[1.E4], 0.0)):
        solutions = solver.solve(omegas, tol)
        sizes.append(solver.size)
        for omega, solution in zip(omegas, solutions):
            ref = np.linalg.solve(R + 1j*omega*L, sources)
            assert rel_diff(solution, ref) < max(10.0*tol, 1.E-9)
            assert np.all(solution[:,3] == 0.0)
    assert sizes[0] < sizes[1] < n
    assert sizes[2] == n
    with pytest.raises(RuntimeError):
        build(max_size=10).solve(10.0, 1.E-10)


@pytest.mark.coverage
@pytest.mark.parametrize("nd", (1, 2, 4))
def test_rwm_model(nd):
    '''Frequency response, sensor signals, and leading eigenvalues of the RWM model match a dense reference for stable
    and unstable Boozer parameters, and the response without plasma matches the ThinCurr wall model'''
    out = mp_run(run_rwm, (nd,))
    assert out  # None (timeout, crash, or exception)
    print(out)
    assert all(out['input_checks'])
    assert max(out['vacuum']) < 1.E-6
    assert max(out['fr']) < 1.E-8
    assert max(out['direct']) < 1.E-8
    assert max(out['scan']) < 1.E-8
    assert max(out['zero_freq']) == 0.0
    assert out['scan_shapes'] == ((4, 3, 2), (4, 3, nd))
    assert max(out['sensors']) < 1.E-8
    assert max(out['eig']) < 1.E-4
    assert max(out['residual']) < 1.E-4
    # The plasma is unstable for the second and third points only
    assert [growth > 0.0 for growth in out['growth']] == [False, True, True, False]
