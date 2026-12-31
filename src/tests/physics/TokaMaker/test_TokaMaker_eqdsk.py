#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: g-file and p-file readers/writers and COCOS conversion in TokaMaker.eqdsk
import os
import pytest
import numpy as np
from scipy import constants, integrate
from tokamaker_testing import validate_dict, load_fixture, ITER_eq_dict
test_dir = os.path.abspath(os.path.dirname(__file__))

# Expected values come from the OMFIT readers, from which TokaMaker.eqdsk was adapted, run once offline on the
# same files (see generate_eqdsk_expected.py). Raw file contents match to round-off; derived flux-surface
# quantities use slightly different algorithms (eg. triangularity definition, volume integrals), so
# eqdsk_gfile_tol.json relaxes their tolerances. test_eqdsk_volume_integrals_ITER checks the volume integrals more
# closely, against TokaMaker's own values.
eqdsk_gfile_expected_dict = load_fixture('eqdsk_gfile_expected.json')
eqdsk_gfile_tol_dict      = load_fixture('eqdsk_gfile_tol.json')


def run_eqdsk_gfile_case():
    '''Raw and derived quantities from ITER_test.eqdsk, keyed as in eqdsk_gfile_expected.json'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    raw = eq._raw
    results = {}

    for key in ['NW','NH','RDIM','ZDIM','RCENTR','RLEFT','ZMID',
                'RMAXIS','ZMAXIS','SIMAG','SIBRY','BCENTR','CURRENT']:
        results[key] = float(raw[key])

    for key in ['FPOL','PRES','FFPRIM','PPRIME','QPSI']:
        arr = np.asarray(raw[key])
        results[f'{key}_0']   = float(arr[0])
        results[f'{key}_mid'] = float(arr[len(arr)//2])
        results[f'{key}_end'] = float(arr[-1])
        results[f'{key}_sum'] = float(np.sum(arr))
        results[f'{key}_len'] = len(arr)

    psi = np.asarray(raw['PSIRZ'])
    results['PSIRZ_min'] = float(np.min(psi))
    results['PSIRZ_max'] = float(np.max(psi))
    results['PSIRZ_sum'] = float(np.sum(psi))

    for key in ['RBBBS','ZBBBS','RLIM','ZLIM']:
        arr = np.asarray(raw[key])
        results[f'{key}_min'] = float(np.min(arr))
        results[f'{key}_max'] = float(np.max(arr))
        results[f'{key}_len'] = len(arr)

    geo = eq.geometry
    avg = eq.averages
    mid = eq.midplane
    li  = eq.li
    betas = eq.betas
    results['Ip_enclosed_edge'] = float(avg['ip'][-1])
    results['q_axis']           = float(eq.q_profile[0])
    results['kappa_edge']       = float(geo['kappa'][-1])
    results['delta_edge']       = float(geo['delta'][-1])
    results['a_edge']           = float(geo['a'][-1])
    results['R_geo_edge']       = float(geo['R'][-1])
    results['vol_edge']         = float(geo['vol'][-1])
    results['cxArea_edge']      = float(geo['cxArea'][-1])
    results['li_1']             = float(li['li(1)'])
    results['li_3']             = float(li['li(3)'])
    results['R_mid_edge']       = float(mid['R'][-1])
    results['Btot_mid_edge']    = float(mid['Btot'][-1])
    results['beta_t']           = float(betas.get('beta_t', 0.0))
    results['beta_p']           = float(betas.get('beta_p', 0.0))
    results['beta_n']           = float(betas.get('beta_n', 0.0))
    results['cocos']            = int(eq.cocos)

    # Flux-surface averages are on psi_N_levels, which differs from the g-file grid if nlevels is set
    psi_N_lvl  = eq.psi_N_levels
    j_tor      = eq.j_tor_averaged         # <Jt/R>/<1/R>  standard convention
    j_tor_dir  = eq.j_tor_averaged_direct  # -(p'<R> + FF'<1/R>/mu0)*(2pi)^exp_Bp
    q          = eq.q_profile
    for pct in (10, 25, 50, 75, 90):
        psin_target = pct / 100.0
        results[f'j_tor_psiN_{pct:02d}']        = float(np.interp(psin_target, psi_N_lvl, j_tor))
        results[f'j_tor_direct_psiN_{pct:02d}'] = float(np.interp(psin_target, psi_N_lvl, j_tor_dir))
        results[f'q_psiN_{pct:02d}']            = float(np.interp(psin_target, psi_N_lvl, q))
    return results


def test_eqdsk_gfile():
    '''gEQDSK reader: raw file contents and derived flux-surface quantities (q, shape, internal inductance, beta,
    averaged toroidal current) match the OMFIT reader'''
    results = run_eqdsk_gfile_case()
    assert validate_dict([results], eqdsk_gfile_expected_dict,
                         tol_dict=eqdsk_gfile_tol_dict)


def test_eqdsk_volume_integrals_ITER():
    '''Volume integrals of P and Bp^2 from ITER_test.eqdsk match the finite element integrals of TokaMaker for the same
    equilibrium (ITER_eq_dict), and the volume of each surface matches the volume inside its traced contour'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'), cocos=7)
    # The total volume is not compared with TokaMaker, as the file is truncated at psi_N = 0.999 (lcfs_pad), which
    # leaves out 0.4% of the volume but hardly any P or Bp^2
    results = {
        'W_MHD': 1.5 * eq.volume_integral(eq.pres)[-1],
        'l_i': eq.li['li(2)'] # Normalized with R of the magnetic axis, as the ITER form in TokaMaker
    }
    assert validate_dict([results], {key: ITER_eq_dict[key] for key in results},
                         tol_dict={key: 5.E-3 for key in results})
    # Volume of revolution of the contours: small ones have few points, and the LCFS has only the 64 in the file
    levels = np.flatnonzero((eq.psi_N_levels > 0.2) & (eq.psi_N_levels < 1.0))
    vol = [np.pi * abs(integrate.trapezoid(eq.contours[k][:, 0]**2, eq.contours[k][:, 1])) for k in levels]
    assert np.allclose(eq.geometry['vol'][levels], vol, rtol=5.E-3, atol=0.0)


def _circular_gfile(npts=129):
    '''g-file dict (COCOS 1) with concentric circular flux surfaces, psi = k*r^2, and P linear in psi, with the exact
    volume integrals up to minor radius r

    Not a Grad-Shafranov solution, which the volume integrals do not need. The grid is not a multiple of the minor
    radius, so that no traced surface passes exactly through a grid point.'''
    R0, a, k, P0, F0 = 1.7, 0.5, 0.4, 1.E5, 3.4
    R = np.linspace(R0 - 1.23*a, R0 + 1.23*a, npts)
    Z = np.linspace(-1.27*a, 1.27*a, npts)
    RR, ZZ = np.meshgrid(R, Z)
    theta = np.linspace(0.0, 2.0*np.pi, 257)
    psi_N = np.linspace(0.0, 1.0, npts)
    g = {
        'NW': npts, 'NH': npts, 'RDIM': 2.46*a, 'ZDIM': 2.54*a, 'RCENTR': R0, 'RLEFT': R[0], 'ZMID': 0.0,
        'RMAXIS': R0, 'ZMAXIS': 0.0, 'SIMAG': 0.0, 'SIBRY': k*a**2, 'BCENTR': F0/R0,
        'CURRENT': 4.0*np.pi*k*a**2/np.sqrt(R0**2 - a**2)/constants.mu_0,
        'FPOL': np.full(npts, F0), 'PRES': P0*(1.0 - psi_N), 'FFPRIM': np.zeros(npts),
        'PPRIME': np.full(npts, -P0/(k*a**2)), 'PSIRZ': k*((RR - R0)**2 + ZZ**2), 'QPSI': np.ones(npts),
        'NBBBS': 257, 'RBBBS': R0 + a*np.cos(theta), 'ZBBBS': a*np.sin(theta),
        'LIMITR': 0, 'RLIM': np.array([]), 'ZLIM': np.array([]),
    }
    def exact(r):
        root = np.sqrt(R0**2 - r**2)
        return {
            'vol': 2.0*np.pi**2*R0*r**2,
            'cxArea': np.pi*r**2,
            'P': 2.0*np.pi**2*R0*P0*r**2*(1.0 - 0.5*(r/a)**2),
            'Bp2': 16.0*np.pi**2*k**2*(root**3/3.0 - R0**2*root + 2.0*R0**3/3.0)
        }
    return g, a, exact


@pytest.mark.parametrize('nlevels', (17, 65))
@pytest.mark.parametrize('cocos', (1, 11))
def test_eqdsk_volume_integrals_analytic(cocos, nlevels):
    '''Enclosed volume, area and pressure integral of every surface, and the internal inductance, match the exact values
    for concentric circular flux surfaces, with few or many levels and psi in Wb/rad or Wb'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    raw, a, exact = _circular_gfile()
    eq = GEQDSKEquilibrium.from_raw(raw, cocos=1, nlevels=nlevels).cocosify(cocos)
    ref = exact(a*np.sqrt(eq.psi_N_levels[1:]))
    pres = np.interp(eq.psi_N_levels, eq.psi_N, eq.pres)
    assert np.allclose(eq.geometry['vol'][1:], ref['vol'], rtol=1.E-3, atol=0.0)
    assert np.allclose(eq.geometry['cxArea'][1:], ref['cxArea'], rtol=1.E-3, atol=0.0)
    assert np.allclose(eq.volume_integral(pres)[1:], ref['P'], rtol=1.E-3, atol=0.0)
    li_3 = 2.0*ref['Bp2'][-1]/(eq.R_center*(constants.mu_0*eq.Ip)**2)
    assert np.isclose(eq.li['li(3)'], li_3, rtol=1.E-3, atol=0.0)


@pytest.mark.parametrize('nlevels', (3, 65, 1025))
@pytest.mark.parametrize('cocos', (1, 11))
def test_eqdsk_dvdpsi_axis(cocos, nlevels):
    '''dV/dpsi on the magnetic axis matches the exact value for concentric circular flux surfaces, 2*pi^2*R0/k for psi in
    Wb/rad, for any number of levels, including so many that the grid does not resolve the first surfaces'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    raw = _circular_gfile(npts=65)[0]
    eq = GEQDSKEquilibrium.from_raw(raw, cocos=1, nlevels=nlevels).cocosify(cocos)
    exact = 2.0*np.pi**2*1.7/0.4/(2.0*np.pi if cocos > 10 else 1.0)
    assert np.isclose(eq.averages['vp'][0], exact, rtol=1.E-5, atol=0.0)


def test_eqdsk_current_hole_warning():
    '''Very low on-axis current density (large dV/dpsi on axis relative to the first flux surface) emits a warning,
    while ordinary profiles do not'''
    import warnings
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    raw, a, _ = _circular_gfile(npts=65)
    R0, k = raw['RMAXIS'], raw['SIBRY'] / a**2
    R = np.linspace(raw['RLEFT'], raw['RLEFT'] + raw['RDIM'], raw['NW'])
    Z = np.linspace(raw['ZMID'] - 0.5*raw['ZDIM'], raw['ZMID'] + 0.5*raw['ZDIM'], raw['NH'])
    RR, ZZ = np.meshgrid(R, Z)
    r2 = (RR - R0)**2 + ZZ**2
    raw_hole = dict(raw)
    eps = 0.01
    raw_hole['PSIRZ'] = k * (eps * r2 + (1.0 - eps) * r2**2 / a**2)
    with pytest.warns(UserWarning, match='very low current density on axis'):
        _ = GEQDSKEquilibrium.from_raw(raw_hole, cocos=1, nlevels=65).geometry['vol']
    with warnings.catch_warnings(record=True) as caught:
        warnings.simplefilter('always')
        _ = GEQDSKEquilibrium.from_raw(raw, cocos=1, nlevels=65).geometry['vol']
    assert not any('very low current density on axis' in str(w.message) for w in caught)


@pytest.mark.parametrize('cocos_out', [1, 2, 3, 8, 11, 17])
def test_eqdsk_scalars_cocos_invariant(cocos_out):
    '''Internal inductance, beta, volume and area do not depend on the COCOS convention of the g-file'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq_ref = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'), cocos=7)
    eq = eq_ref.cocosify(cocos_out, copy=True)
    for name in ('li', 'betas'):
        val, ref = getattr(eq, name), getattr(eq_ref, name)
        for key in ref:
            assert np.isclose(val[key], ref[key], rtol=1.E-5, atol=0.0), f'{key} at COCOS {cocos_out}'
    for key in ('vol', 'cxArea'):
        assert np.allclose(eq.geometry[key], eq_ref.geometry[key], rtol=1.E-5, atol=0.0), f'{key} at COCOS {cocos_out}'


eqdsk_pfile_expected_dict = load_fixture('eqdsk_pfile_expected.json')


def run_eqdsk_pfile_case():
    '''Profile samples from D3Dlike_Hmode_test.peqdsk, keyed as in eqdsk_pfile_expected.json'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_pfile
    pf = read_pfile(os.path.join(test_dir, 'D3Dlike_Hmode_test.peqdsk'))
    results = {}

    for key in pf.keys:
        if key == 'N Z A':
            nza = pf[key]
            results['N Z A_N_0'] = float(nza['N'][0])
            results['N Z A_Z_0'] = float(nza['Z'][0])
            results['N Z A_A_0'] = float(nza['A'][0])
            results['N Z A_len'] = len(nza['N'])
            continue
        d = np.asarray(pf._get_data(key))
        psin = np.asarray(pf.psinorm_for(key))
        results[f'{key}_len'] = len(d)
        results[f'{key}_0']   = float(d[0])
        results[f'{key}_mid'] = float(d[len(d)//2])
        results[f'{key}_end'] = float(d[-1])
        results[f'{key}_min'] = float(np.min(d))
        results[f'{key}_max'] = float(np.max(d))
        results[f'{key}_sum'] = float(np.sum(d))
        results[f'{key}_psinorm_end'] = float(psin[-1])
    return results


def test_eqdsk_pfile():
    '''Osborne p-file reader: every profile and its psi_N grid match the OMFIT reader'''
    results = run_eqdsk_pfile_case()
    assert validate_dict([results], eqdsk_pfile_expected_dict)


# COCOS indices 1-8 and 11-18 (O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. 184, 293 (2013))
_COCOS_VALID = tuple(list(range(1, 9)) + list(range(11, 19)))

# Published values, written out row by row and not derived from eqdsk.py: O. Sauter and S. Yu. Medvedev,
# Comput. Phys. Commun. 184, 293 (2013), Table I (cross-checked against OMAS `define_cocos`).
# index: (sigma_Bp, sigma_RphiZ, sigma_rhothetaphi, exp_Bp)
_COCOS_TABLE_I = {
    1:  (+1, +1, +1, 0),  # (R,phi,Z), (rho,theta,phi), psi increasing
    2:  (+1, -1, +1, 0),  # (R,Z,phi), (rho,theta,phi), psi increasing
    3:  (-1, +1, -1, 0),  # (R,phi,Z), (rho,phi,theta), psi decreasing
    4:  (-1, -1, -1, 0),  # (R,Z,phi), (rho,phi,theta), psi decreasing
    5:  (+1, +1, -1, 0),  # (R,phi,Z), (rho,phi,theta), psi increasing
    6:  (+1, -1, -1, 0),  # (R,Z,phi), (rho,phi,theta), psi increasing
    7:  (-1, +1, +1, 0),  # (R,phi,Z), (rho,theta,phi), psi decreasing
    8:  (-1, -1, +1, 0),  # (R,Z,phi), (rho,theta,phi), psi decreasing
    11: (+1, +1, +1, 1),  # as 1, psi in Wb (full turn)
    12: (+1, -1, +1, 1),  # as 2, psi in Wb
    13: (-1, +1, -1, 1),  # as 3, psi in Wb
    14: (-1, -1, -1, 1),  # as 4, psi in Wb
    15: (+1, +1, -1, 1),  # as 5, psi in Wb
    16: (+1, -1, -1, 1),  # as 6, psi in Wb
    17: (-1, +1, +1, 1),  # as 7, psi in Wb
    18: (-1, -1, +1, 1),  # as 8, psi in Wb
}


def _cocos_params_reference(cocos_index):
    '''Sign conventions for a COCOS index, looked up in the published table above'''
    sigma_Bp, sigma_RpZ, sigma_rhotp, exp_Bp = _COCOS_TABLE_I[cocos_index]
    return dict(sigma_Bp=sigma_Bp, sigma_RpZ=sigma_RpZ, sigma_rhotp=sigma_rhotp, exp_Bp=exp_Bp)


@pytest.mark.parametrize('cocos', _COCOS_VALID)
def test_eqdsk_cocos_table(cocos):
    '''The COCOS sign and exponent table in TokaMaker.eqdsk matches Table I of Sauter and Medvedev (2013)'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _cocos_params
    assert _cocos_params(cocos) == _cocos_params_reference(cocos)


@pytest.mark.parametrize('cocos_out, f_psi, f_tor, f_q', [
    (7, -1, +1, +1),  # sigma_Bp flips only
    (2, -1, -1, +1),  # sigma_RphiZ flips only
    (5, +1, +1, -1),  # sigma_rhothetaphi flips only
])
def test_eqdsk_cocos_per_sigma(cocos_out, f_psi, f_tor, f_q):
    '''Converting COCOS 1 to an index that differs in one sign only scales psi (and P', FF'), the toroidal field
    and current (F, B0, Ip) and q by the factors that follow from Table I, and converting back is exact'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq_ref = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'), cocos=1)
    factors = {'SIMAG': f_psi, 'SIBRY': f_psi, 'PSIRZ': f_psi, 'PPRIME': f_psi, 'FFPRIM': f_psi,
               'FPOL': f_tor, 'BCENTR': f_tor, 'CURRENT': f_tor, 'QPSI': f_q}
    eq_n  = eq_ref.cocosify(cocos_out, copy=True)
    eq_rt = eq_n.cocosify(1, copy=True)
    for key, factor in factors.items():
        assert np.array_equal(eq_n._raw[key], factor * np.asarray(eq_ref._raw[key])), (
            f'{key} expected scale {factor:+d} at COCOS {cocos_out}')
        assert np.array_equal(eq_rt._raw[key], eq_ref._raw[key]), f'{key} not restored from COCOS {cocos_out}'


def _expected_cocos_factors(cocos_in, cocos_out):
    '''Factor applied to each raw g-file field when converting from `cocos_in` to `cocos_out` (Sauter and
    Medvedev, Eqs. 14 and 23)'''
    cc_in  = _cocos_params_reference(cocos_in)
    cc_out = _cocos_params_reference(cocos_out)
    sBp    = cc_out['sigma_Bp']    * cc_in['sigma_Bp']
    sRpZ   = cc_out['sigma_RpZ']   * cc_in['sigma_RpZ']
    srhotp = cc_out['sigma_rhotp'] * cc_in['sigma_rhotp']
    exp_eff = cc_out['exp_Bp'] - cc_in['exp_Bp']
    twopi_exp = (2.0 * np.pi) ** exp_eff
    psi_fac  = sRpZ * sBp * twopi_exp
    dpsi_fac = sRpZ * sBp / twopi_exp
    bt_fac   = sRpZ
    ip_fac   = sRpZ
    q_fac    = srhotp
    return {
        'SIMAG':   psi_fac,
        'SIBRY':   psi_fac,
        'PSIRZ':   psi_fac,
        'PPRIME':  dpsi_fac,
        'FFPRIM':  dpsi_fac,
        'FPOL':    bt_fac,
        'BCENTR':  bt_fac,
        'CURRENT': ip_fac,
        'QPSI':    q_fac,
    }


@pytest.mark.parametrize('cocos_out', _COCOS_VALID)
def test_eqdsk_cocos_roundtrip(cocos_out):
    '''Converting the COCOS 1 test file to each COCOS convention and back reproduces the original data'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq_ref = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    eq_rt  = (eq_ref.cocosify(cocos_out, copy=True)
                    .cocosify(eq_ref.cocos, copy=True))
    assert eq_rt.cocos == eq_ref.cocos
    for key in ('SIMAG', 'SIBRY', 'BCENTR', 'CURRENT',
                'FPOL', 'PRES', 'PPRIME', 'FFPRIM', 'QPSI', 'PSIRZ'):
        assert np.allclose(eq_rt._raw[key], eq_ref._raw[key],
                           rtol=1e-12, atol=1e-12), f'{key} mismatch at COCOS {cocos_out}'


@pytest.mark.parametrize('cocos_out', _COCOS_VALID)
def test_eqdsk_cocos_signs(cocos_out):
    '''Converting to each COCOS convention scales every flux, field, current, and q entry by the sign and 2 pi
    factors predicted from the COCOS definitions'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq_ref = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    eq_n   = eq_ref.cocosify(cocos_out, copy=True)
    assert eq_n.cocos == cocos_out
    factors = _expected_cocos_factors(eq_ref.cocos, cocos_out)
    for key, factor in factors.items():
        expected = np.asarray(eq_ref._raw[key]) * factor
        assert np.allclose(eq_n._raw[key], expected,
                           rtol=1e-12, atol=1e-12), (
            f'{key} expected scale {factor:+g} at COCOS {cocos_out}')


@pytest.mark.parametrize('bad', [0, 9, 10, 19, -1])
def test_eqdsk_cocos_invalid(bad):
    '''Invalid COCOS indices raise ValueError both when reading and when converting'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    with pytest.raises(ValueError):
        read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'), cocos=bad)
    eq = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    with pytest.raises(ValueError):
        eq.cocosify(bad, copy=True)


def test_eqdsk_flip_Bt_Ip_roundtrip():
    '''Reversing the toroidal field and plasma current twice restores the original data'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq_ref = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    eq_rt  = eq_ref.flip_Bt_Ip(copy=True).flip_Bt_Ip(copy=True)
    for key in ('BCENTR', 'FPOL', 'CURRENT', 'SIMAG', 'SIBRY',
                'PSIRZ', 'PPRIME', 'FFPRIM'):
        assert np.allclose(eq_rt._raw[key], eq_ref._raw[key],
                           rtol=1e-12, atol=1e-12), f'{key} not invariant under flip^2'


def test_eqdsk_save_load_roundtrip(tmp_path):
    '''Writing a gEQDSK file and reading it back reproduces the data to the precision of the fixed-format
    text'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk
    eq = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    out_path = tmp_path / 'ITER_roundtrip.eqdsk'
    eq.save(str(out_path))
    eq_rt = read_geqdsk(str(out_path))
    for key in ('NW', 'NH', 'RDIM', 'ZDIM', 'RCENTR', 'RLEFT', 'ZMID',
                'RMAXIS', 'ZMAXIS', 'SIMAG', 'SIBRY', 'BCENTR', 'CURRENT'):
        assert np.isclose(eq._raw[key], eq_rt._raw[key], rtol=1e-6, atol=0), key
    for key in ('FPOL', 'PRES', 'PPRIME', 'FFPRIM', 'QPSI', 'PSIRZ',
                'RBBBS', 'ZBBBS', 'RLIM', 'ZLIM'):
        assert np.allclose(eq._raw[key], eq_rt._raw[key],
                           rtol=1e-6, atol=1e-10), key


def test_eqdsk_cocos_bytes_roundtrip():
    '''Serializing a gEQDSK equilibrium to bytes and back reproduces the data'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_geqdsk, GEQDSKEquilibrium
    eq = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    raw_bytes = eq.to_bytes()
    eq_rt = GEQDSKEquilibrium.from_bytes(raw_bytes, cocos=eq.cocos)
    for key in ('FPOL', 'PRES', 'PSIRZ', 'QPSI'):
        assert np.allclose(eq._raw[key], eq_rt._raw[key],
                           rtol=1e-6, atol=1e-10), key


def test_pfile_bytes_roundtrip():
    '''Serializing a p-file to bytes and back reproduces the profiles'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import read_pfile, PFile
    pf = read_pfile(os.path.join(test_dir, 'D3Dlike_Hmode_test.peqdsk'))
    pf_rt = PFile.from_bytes(pf.to_bytes())
    for key in ('ne', 'te', 'ni', 'ti'):
        d_ref = np.asarray(pf._get_data(key))
        d_rt  = np.asarray(pf_rt._get_data(key))
        assert np.allclose(d_ref, d_rt, rtol=1e-6, atol=1e-10), key
