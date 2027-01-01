#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: COCOS layer for g-files (TokaMaker.cocos) and the COCOS options of the g-file reader and writer
import os
import shutil
import warnings
import itertools
import pytest
import numpy as np
from scipy import constants
from tokamaker_testing import mp_run  # Also adds the OFT python package to the path
test_dir = os.path.abspath(os.path.dirname(__file__))

_COCOS_VALID = tuple(list(range(1, 9)) + list(range(11, 19)))
_COCOS_BASE = tuple(range(1, 9))
# (sign of Ip, sign of B0) in the lab, with phi counter-clockwise seen from above
_SIGN_CLASSES = ((+1, +1), (+1, -1), (-1, +1), (-1, -1))

# O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. 184, 293 (2013), Table I, written out row by row (not
# derived from TokaMaker.cocos). Columns: sigma_Bp, sigma_RphiZ, sigma_rhothetaphi, then the descriptive columns of
# sub-table (b), which hold for Ip > 0 and B0 > 0 along the COCOS's own phi: phi seen from above, theta seen from
# the front, psi, sign(q). Indices 11-18 are 1-8 with psi per full turn (exp_Bp = 1).
_TABLE_I = {
    1: (+1, +1, +1, 'ccw', 'cw',  'increasing', +1),
    2: (+1, -1, +1, 'cw',  'ccw', 'increasing', +1),
    3: (-1, +1, -1, 'ccw', 'ccw', 'decreasing', -1),
    4: (-1, -1, -1, 'cw',  'cw',  'decreasing', -1),
    5: (+1, +1, -1, 'ccw', 'ccw', 'increasing', -1),
    6: (+1, -1, -1, 'cw',  'cw',  'increasing', -1),
    7: (-1, +1, +1, 'ccw', 'cw',  'decreasing', +1),
    8: (-1, -1, +1, 'cw',  'ccw', 'decreasing', +1),
}


def _row(cocos):
    return _TABLE_I[cocos if cocos < 10 else cocos - 10] + ((0 if cocos < 10 else 1),)


# OMAS 0.95.2 `cocos_transform(cocos_in, cocos_out)`, signs frozen as literals (OMAS is not a test dependency).
# Row: cocos_in; character k: cocos_out = _COCOS_VALID[k]. |PSI| = (2 pi)^(exp_out - exp_in); F, IP and B0 have
# the same signs; P' and FF' have the signs of PSI; BP is the poloidal field component along theta.
_OMAS_PSI = {
    1: "+--++--++--++--+", 2: "-++--++--++--++-", 3: "-++--++--++--++-", 4: "+--++--++--++--+",
    5: "+--++--++--++--+", 6: "-++--++--++--++-", 7: "-++--++--++--++-", 8: "+--++--++--++--+",
}
_OMAS_F = {
    1: "+-+-+-+-+-+-+-+-", 2: "-+-+-+-+-+-+-+-+", 3: "+-+-+-+-+-+-+-+-", 4: "-+-+-+-+-+-+-+-+",
    5: "+-+-+-+-+-+-+-+-", 6: "-+-+-+-+-+-+-+-+", 7: "+-+-+-+-+-+-+-+-", 8: "-+-+-+-+-+-+-+-+",
}
_OMAS_Q = {
    1: "++----++++----++", 2: "++----++++----++", 3: "--++++----++++--", 4: "--++++----++++--",
    5: "--++++----++++--", 6: "--++++----++++--", 7: "++----++++----++", 8: "++----++++----++",
}
_OMAS_BP = {
    1: "+--+-++-+--+-++-", 2: "-++-+--+-++-+--+", 3: "-++-+--+-++-+--+", 4: "+--+-++-+--+-++-",
    5: "-++-+--+-++-+--+", 6: "+--+-++-+--+-++-", 7: "+--+-++-+--+-++-", 8: "-++-+--+-++-+--+",
}


def _omas_sign(table, cocos_in, cocos_out):
    # OMAS gives identical rows for an index and that index + 10
    return +1 if table[cocos_in if cocos_in < 10 else cocos_in - 10][_COCOS_VALID.index(cocos_out)] == '+' else -1


# ---------------------------------------------------------------------------
# Independent physical rule: the signs a lab state takes in a COCOS, from the descriptive columns of Table I only
# ---------------------------------------------------------------------------

def _file_signs(cocos, s_ip_lab, s_b0_lab, keep_numeric=None):
    '''Signs (and 2 pi exponent) of psi, Ip, B0, q and B_theta when the lab state (Ip, B0 signs with phi
    counter-clockwise from above) is written in `cocos`'''
    _, _, _, phi_top, theta_front, psi_dir, q_col, exp_Bp = _row(cocos)
    phi_sign = +1 if phi_top == 'ccw' else -1
    if keep_numeric is None:
        ip, b0 = s_ip_lab * phi_sign, s_b0_lab * phi_sign
    else:
        ip, b0 = keep_numeric  # numerical signs held: the lab state is whatever these mean in this phi
    lab_ip = ip * phi_sign
    return {
        'IP': ip, 'F': b0,
        # psi rises outward for Ip > 0 along this phi iff the table says "increasing"
        'PSI': (+1 if psi_dir == 'increasing' else -1) * ip,
        'Q': q_col * ip * b0,
        # A current counter-clockwise from above (into the page seen from the front, R to the right, Z up) makes a
        # clockwise poloidal field seen from the front
        'BP': lab_ip * (+1 if theta_front == 'cw' else -1),
        'exp_Bp': exp_Bp,
    }


def _rule_factors(cocos_in, cocos_out, keep):
    out = None
    for s_ip, s_b0 in _SIGN_CLASSES:
        a = _file_signs(cocos_in, s_ip, s_b0)
        if keep == 'lab':
            b = _file_signs(cocos_out, s_ip, s_b0)
        else:
            b = _file_signs(cocos_out, None, None, keep_numeric=(a['IP'], a['F']))
        f = {k: a[k] * b[k] for k in ('PSI', 'F', 'IP', 'Q', 'BP')}
        f['exp_Bp'] = b['exp_Bp'] - a['exp_Bp']
        assert out is None or f == out, 'factors depend on the sign class'
        out = f
    return out


# ---------------------------------------------------------------------------
# Analytic (Solov'ev) g-file, written as COCOS 1 for a lab sign class
# ---------------------------------------------------------------------------

_SOL = dict(R0=1.7, a=0.05, b=0.3, c=0.1, psi0=0.3, psib=0.38, F0=3.4, NW=65, NH=65,
            RLEFT=1.0, RDIM=1.4, ZMID=0.0, ZDIM=1.2)


def _solovev_psi(R, Z):
    p = _SOL
    return p['psi0'] + p['a'] * (R**2 - p['R0']**2)**2 + (p['b'] * R**2 + p['c']) * Z**2


def _solovev_cocos1(s_ip, s_b0):
    '''Solov'ev equilibrium psi = psi0 + a (R^2 - R0^2)^2 + (b R^2 + c) Z^2, for which Delta* psi = (8a + 2b) R^2 + 2c,
    so mu0 P' = -(8a + 2b) and FF' = -2c are constant. Written in COCOS 1 (phi counter-clockwise from above, psi per
    radian, psi rising outward for Ip > 0) for the lab signs (s_ip, s_b0).'''
    p = _SOL
    NW, NH = p['NW'], p['NH']
    R = np.linspace(p['RLEFT'], p['RLEFT'] + p['RDIM'], NW)
    Z = np.linspace(p['ZMID'] - p['ZDIM'] / 2, p['ZMID'] + p['ZDIM'] / 2, NH)
    RR, ZZ = np.meshgrid(R, Z)
    psi_rz = _solovev_psi(RR, ZZ)
    psi_1d = np.linspace(p['psi0'], p['psib'], NW)
    pprime = -(8 * p['a'] + 2 * p['b']) / constants.mu_0
    ffprim = -2 * p['c']
    # Boundary: psi = psib along rays from the axis (psi increases monotonically along each ray)
    theta = np.linspace(0.0, 2 * np.pi, 101)
    lo, hi = np.zeros_like(theta), np.full_like(theta, 0.6)
    for _ in range(80):
        mid = 0.5 * (lo + hi)
        inside = _solovev_psi(p['R0'] + mid * np.cos(theta), mid * np.sin(theta)) < p['psib']
        lo, hi = np.where(inside, mid, lo), np.where(inside, hi, mid)
    rb = 0.5 * (lo + hi)
    g = {
        'CASE': np.array(['solovev ', '        ', '        ', '        ', '        ', '        ']),
        'NW': NW, 'NH': NH, 'RDIM': p['RDIM'], 'ZDIM': p['ZDIM'], 'RCENTR': p['R0'], 'RLEFT': p['RLEFT'],
        'ZMID': p['ZMID'], 'RMAXIS': p['R0'], 'ZMAXIS': 0.0,
        'SIMAG': s_ip * p['psi0'], 'SIBRY': s_ip * p['psib'],
        'BCENTR': s_b0 * p['F0'] / p['R0'], 'CURRENT': s_ip * 1.0e6,
        'FPOL': s_b0 * np.sqrt(p['F0']**2 + 2 * ffprim * (psi_1d - p['psib'])),
        'PRES': pprime * (psi_1d - p['psib']),
        'FFPRIM': s_ip * np.full(NW, ffprim),
        'PPRIME': s_ip * np.full(NW, pprime),
        'PSIRZ': s_ip * psi_rz,
        'QPSI': s_ip * s_b0 * np.linspace(1.2, 3.0, NW),
        'NBBBS': len(theta), 'LIMITR': 5,
        'RBBBS': p['R0'] + rb * np.cos(theta), 'ZBBBS': rb * np.sin(theta),
        'RLIM': np.array([1.05, 2.35, 2.35, 1.05, 1.05]), 'ZLIM': np.array([-0.55, -0.55, 0.55, 0.55, -0.55]),
        'RHOVN': np.sqrt(np.linspace(0, 1, NW)),
        # Rotation pressure (KVTOR > 0): PWPRIM is a psi derivative like PPRIME
        'KVTOR': 1, 'RVTOR': p['R0'], 'NMASS': 0,
        'PRESSW': 0.1 * pprime * (psi_1d - p['psib']),
        'PWPRIM': s_ip * np.full(NW, 0.1 * pprime),
    }
    return g


_CONVERTED = ('SIMAG', 'SIBRY', 'PSIRZ', 'PPRIME', 'FFPRIM', 'PWPRIM', 'FPOL', 'BCENTR', 'CURRENT', 'QPSI')


def _assert_dicts_equal(a, b, label=''):
    assert set(a) == set(b), label
    for key in a:
        assert np.array_equal(np.asarray(a[key]), np.asarray(b[key])), f'{label} {key}'


# ---------------------------------------------------------------------------
# 1. Table
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('cocos', _COCOS_VALID)
def test_cocos_table(cocos):
    '''cocos_params matches Table I of Sauter and Medvedev (2013), and the eqdsk module uses the same table'''
    from OpenFUSIONToolkit.TokaMaker.cocos import cocos_params
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _cocos_params
    s_Bp, s_RpZ, s_rhotp, phi_top, _, psi_dir, q_col, exp_Bp = _row(cocos)
    # The transcribed columns agree with each other
    assert (s_RpZ > 0) == (phi_top == 'ccw')
    assert (s_Bp > 0) == (psi_dir == 'increasing')
    assert s_rhotp == q_col
    expected = dict(sigma_Bp=s_Bp, sigma_RpZ=s_RpZ, sigma_rhotp=s_rhotp, exp_Bp=exp_Bp)
    assert cocos_params(cocos) == expected
    assert _cocos_params is cocos_params


@pytest.mark.parametrize('bad', [0, 9, 10, 19, -1, 1.5, 'x'])
def test_cocos_invalid(bad):
    '''Invalid COCOS indices and options raise ValueError'''
    from OpenFUSIONToolkit.TokaMaker import cocos as cc
    with pytest.raises((ValueError, TypeError)):
        cc.cocos_params(bad)
    with pytest.raises((ValueError, TypeError)):
        cc.transform_factors(1, bad)
    with pytest.raises(ValueError):
        cc.transform_factors(1, 7, keep='other')


# ---------------------------------------------------------------------------
# 2. Factors against the physical rule and OMAS, all 16 x 16 pairs
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('cocos_in', _COCOS_VALID)
def test_cocos_factors_vs_rule(cocos_in):
    '''transform_factors for every output index equals the factors of the independent physical rule (Ip and B0
    flip with phi; psi rises outward iff sigma_Bp sign(Ip) > 0; sign(q) = sigma_rhothetaphi sign(Ip B0); B_theta
    from the lab current and the direction of theta), for keep="lab" and keep="numeric_signs", and the frozen OMAS
    cocos_transform signs for keep="lab"'''
    from OpenFUSIONToolkit.TokaMaker.cocos import transform_factors
    for cocos_out in _COCOS_VALID:
        for keep in ('lab', 'numeric_signs'):
            f = transform_factors(cocos_in, cocos_out, keep=keep)
            rule = _rule_factors(cocos_in, cocos_out, keep)
            label = f'{cocos_in}->{cocos_out} {keep}'
            assert f['exp_Bp'] == rule['exp_Bp'], label
            twopi = (2.0 * np.pi) ** rule['exp_Bp']
            assert f['PSI'] == rule['PSI'] * twopi, label
            assert f['dPSI'] == rule['PSI'] / twopi, label
            for key in ('F', 'IP', 'Q', 'BP'):
                assert f[key] == rule[key], f'{label} {key}'
        f = transform_factors(cocos_in, cocos_out)
        label = f'{cocos_in}->{cocos_out} OMAS'
        assert np.sign(f['PSI']) == _omas_sign(_OMAS_PSI, cocos_in, cocos_out), label
        assert np.sign(f['dPSI']) == _omas_sign(_OMAS_PSI, cocos_in, cocos_out), label
        assert abs(f['PSI']) == (2.0 * np.pi) ** ((cocos_out > 10) - (cocos_in > 10)), label
        assert f['F'] == f['IP'] == _omas_sign(_OMAS_F, cocos_in, cocos_out), label
        assert f['Q'] == _omas_sign(_OMAS_Q, cocos_in, cocos_out), label
        assert f['BP'] == _omas_sign(_OMAS_BP, cocos_in, cocos_out), label


def test_cocos_convert_applies_factors():
    '''convert_geqdsk multiplies each g-file field by the factor of its class (both key styles), including the
    rotation-pressure derivative PWPRIM, and copies everything else'''
    from OpenFUSIONToolkit.TokaMaker.cocos import convert_geqdsk, transform_factors
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk
    g = _read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    g['PWPRIM'] = np.linspace(1.0, 2.0, int(g['NW']))
    u = read_eqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))
    cls = {'SIMAG': 'PSI', 'SIBRY': 'PSI', 'PSIRZ': 'PSI', 'PPRIME': 'dPSI', 'FFPRIM': 'dPSI', 'PWPRIM': 'dPSI',
           'FPOL': 'F', 'BCENTR': 'F', 'CURRENT': 'IP', 'QPSI': 'Q'}
    lower = {'SIMAG': 'psimag', 'SIBRY': 'psibry', 'PSIRZ': 'psirz', 'PPRIME': 'pprime', 'FFPRIM': 'ffprim',
             'FPOL': 'fpol', 'BCENTR': 'bcentr', 'CURRENT': 'ip', 'QPSI': 'qpsi'}
    for cocos_out in _COCOS_VALID:
        f = transform_factors(7, cocos_out)
        out = convert_geqdsk(g, 7, cocos_out)
        out_u = convert_geqdsk(u, 7, cocos_out)
        for key in g:
            if key in cls:
                factor = f[cls[key]]
                if f['exp_Bp'] == 0:
                    assert np.array_equal(out[key], factor * np.asarray(g[key])), key
                else:
                    assert np.allclose(out[key], factor * np.asarray(g[key]), rtol=1e-15, atol=0), key
            else:
                assert np.array_equal(np.asarray(out[key]), np.asarray(g[key])), key
        for key, low in lower.items():
            assert np.array_equal(np.ravel(out_u[low]), np.ravel(out[key])), low
        assert np.array_equal(out_u['raxis'], u['raxis'])
    # The input is not modified
    assert np.array_equal(g['PSIRZ'], _read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'))['PSIRZ'])


# ---------------------------------------------------------------------------
# 3. Round trips and composition
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('sign_class', _SIGN_CLASSES)
def test_cocos_roundtrip_and_composition(sign_class):
    '''For each Ip/B0 sign class: a -> b -> a is bit-identical for every pair of 1-8 (and of 11-18), and
    a -> b -> c equals a -> c; pairs with a 2 pi factor restore each value to within one unit in the last place
    (one rounding each way, a property of floating-point arithmetic), for both keep options'''
    from OpenFUSIONToolkit.TokaMaker.cocos import convert_geqdsk
    base = _solovev_cocos1(*sign_class)
    for keep in ('lab', 'numeric_signs'):
        files = {c: convert_geqdsk(base, 1, c, keep=keep) for c in _COCOS_VALID}
        for a, b in itertools.product(_COCOS_VALID, repeat=2):
            rt = convert_geqdsk(convert_geqdsk(files[a], a, b, keep=keep), b, a, keep=keep)
            if (a > 10) == (b > 10):
                _assert_dicts_equal(rt, files[a], f'{a}->{b}->{a} {keep}')
            else:
                for key in files[a]:
                    x, y = np.asarray(files[a][key]), np.asarray(rt[key])
                    if key in _CONVERTED:
                        assert np.all(np.abs(y - x) <= np.spacing(np.abs(x))), f'{a}->{b}->{a} {keep} {key}'
                    else:
                        assert np.array_equal(x, y), key
        for a, b, c in itertools.product(_COCOS_BASE, repeat=3):
            two = convert_geqdsk(convert_geqdsk(files[a], a, b, keep=keep), b, c, keep=keep)
            _assert_dicts_equal(two, convert_geqdsk(files[a], a, c, keep=keep), f'{a}->{b}->{c} {keep}')
            a2, b2, c2 = a + 10, b + 10, c + 10
            two = convert_geqdsk(convert_geqdsk(files[a2], a2, b2, keep=keep), b2, c2, keep=keep)
            _assert_dicts_equal(two, convert_geqdsk(files[a2], a2, c2, keep=keep), f'{a2}->{b2}->{c2} {keep}')


def test_cocos_reverse_ip_bt():
    '''reverse_ip and reverse_bt of the (+Ip, +B0) analytic file equal the files written directly for the other
    sign classes, bit for bit, in every COCOS; each is its own inverse; GEQDSKEquilibrium.flip_Bt_Ip equals
    reverse_ip followed by reverse_bt, the rotation-pressure derivative PWPRIM included'''
    from OpenFUSIONToolkit.TokaMaker.cocos import convert_geqdsk, reverse_ip, reverse_bt
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    for c in _COCOS_VALID:
        pp, mp, pm, mm = (convert_geqdsk(_solovev_cocos1(*s), 1, c) for s in ((1, 1), (-1, 1), (1, -1), (-1, -1)))
        _assert_dicts_equal(reverse_ip(pp), mp, f'reverse_ip {c}')
        _assert_dicts_equal(reverse_bt(pp), pm, f'reverse_bt {c}')
        _assert_dicts_equal(reverse_bt(reverse_ip(pp)), mm, f'both {c}')
        _assert_dicts_equal(reverse_ip(reverse_ip(pp)), pp, f'reverse_ip twice {c}')
        _assert_dicts_equal(reverse_bt(reverse_bt(pp)), pp, f'reverse_bt twice {c}')
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            eq = GEQDSKEquilibrium.from_raw(pp, cocos=c).flip_Bt_Ip()
        _assert_dicts_equal(eq._raw, mm, f'flip_Bt_Ip {c}')
        assert np.array_equal(eq._raw['PWPRIM'], -pp['PWPRIM']) and np.any(pp['PWPRIM'] != 0.0)
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            orig = GEQDSKEquilibrium.from_raw(pp, cocos=c)
        _assert_dicts_equal(orig.flip_Bt_Ip(copy=True)._raw, mm, f'flip_Bt_Ip copy {c}')
        _assert_dicts_equal(orig._raw, pp, f'flip_Bt_Ip copy leaves the original {c}')


# ---------------------------------------------------------------------------
# 4. Physical invariants of the analytic file after each conversion
# ---------------------------------------------------------------------------

@pytest.mark.parametrize('sign_class', _SIGN_CLASSES)
def test_cocos_physical_invariants(sign_class):
    '''After converting the analytic file to each COCOS (keep="lab") and reading it with that label: B_Z at the
    outboard midplane has the lab sign -sign(Ip), the toroidal field has the lab sign of B0 and the file sign of
    BCENTR, the traced q has the sign of QPSI and the enclosed current that of CURRENT, identify_cocos returns
    the index, check_cocos finds nothing and the reader gives no warning'''
    from OpenFUSIONToolkit.TokaMaker.cocos import convert_geqdsk, identify_cocos, check_cocos, cocos_params
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    s_ip, s_b0 = sign_class
    base = _solovev_cocos1(s_ip, s_b0)
    for c in _COCOS_VALID:
        g = convert_geqdsk(base, 1, c)
        cc = cocos_params(c)
        assert identify_cocos(g, odd_phi=cc['sigma_RpZ'] > 0, psi_per_radian=cc['exp_Bp'] == 0) == c
        assert check_cocos(g, c) == [], c
        with warnings.catch_warnings():
            warnings.simplefilter('error')
            eq = GEQDSKEquilibrium.from_raw(g, cocos=c, nlevels=17)
        mid = eq.midplane
        k = len(mid['Bz']) // 2
        assert np.sign(mid['Bz'][k]) == -s_ip, f'B_Z at COCOS {c}'
        assert np.sign(mid['Bt'][k]) == np.sign(g['BCENTR']), f'B_phi at COCOS {c}'
        assert np.sign(mid['Bt'][k]) * cc['sigma_RpZ'] == s_b0, f'lab B_phi at COCOS {c}'
        q = eq.q_profile
        assert np.all(np.sign(q[1:]) == np.sign(g['QPSI'][0])), f'q at COCOS {c}'
        assert np.sign(eq.averages['ip'][-1]) == np.sign(g['CURRENT']), f'Ip at COCOS {c}'


# ---------------------------------------------------------------------------
# Identification, checks and the reader options
# ---------------------------------------------------------------------------

def test_cocos_identify_and_check():
    '''identify_cocos needs the phi handedness and the 2 pi factor, and finds the index of each sign pattern;
    check_cocos reports a wrong label; the reader warns on a contradicting label and identifies on request'''
    from OpenFUSIONToolkit.TokaMaker.cocos import convert_geqdsk, identify_cocos, check_cocos
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium, read_geqdsk
    g7 = convert_geqdsk(_solovev_cocos1(1, -1), 1, 7)
    with pytest.raises(TypeError):
        identify_cocos(g7)
    assert identify_cocos(g7, odd_phi=True, psi_per_radian=True) == 7
    assert identify_cocos(g7, odd_phi=False, psi_per_radian=True) == 8
    assert identify_cocos(g7, odd_phi=True, psi_per_radian=False) == 17
    problems = check_cocos(g7, 1)
    assert len(problems) == 1 and 'sigma_Bp' in problems[0]
    problems = check_cocos(g7, 5)
    assert len(problems) == 2
    bad = dict(g7, PPRIME=-g7['PPRIME'])
    assert any('PPRIME' in p for p in check_cocos(bad, 7))
    bad = dict(g7, QPSI=np.linspace(-1.0, 1.0, len(g7['QPSI'])))
    with pytest.raises(ValueError):
        identify_cocos(bad, odd_phi=True, psi_per_radian=True)
    assert any('q sign not checked' in p for p in check_cocos(bad, 7))
    with pytest.warns(UserWarning, match='contradict COCOS 1'):
        eq = GEQDSKEquilibrium.from_raw(g7, cocos=1)
    assert eq.cocos == 1
    with warnings.catch_warnings():
        warnings.simplefilter('error')
        assert GEQDSKEquilibrium.from_raw(g7, cocos='identify', odd_phi=True, psi_per_radian=True).cocos == 7
        # The shipped ITER file is TokaMaker's native COCOS 7, Ip > 0 and B0 > 0
        eq = read_geqdsk(os.path.join(test_dir, 'ITER_test.eqdsk'), cocos='identify', odd_phi=True,
                         psi_per_radian=True)
        assert eq.cocos == 7
        eq.cocosify(1)
    with pytest.raises(ValueError):
        GEQDSKEquilibrium.from_raw(g7, cocos='identify')
    with pytest.raises(ValueError):
        GEQDSKEquilibrium.from_raw(g7, cocos='seven')


def _bad_for_check(case):
    '''A COCOS 7 analytic dict on which check_cocos cannot run'''
    from OpenFUSIONToolkit.TokaMaker.cocos import convert_geqdsk
    g = convert_geqdsk(_solovev_cocos1(1, 1), 1, 7)
    if case == 'nan_scalar':
        g['SIMAG'] = np.nan
    elif case == 'unequal_lengths':
        g['PPRIME'] = g['PPRIME'][:-1]  # as from a truncated file
    elif case == 'one_point':
        for key in ('FPOL', 'PRES', 'FFPRIM', 'PPRIME', 'QPSI'):
            g[key] = g[key][:1]
    return g


@pytest.mark.parametrize('case', ('nan_scalar', 'unequal_lengths', 'one_point'))
def test_cocos_reader_check_only_warns(tmp_path, case):
    '''The reader's COCOS check never stops a read: when check_cocos cannot run (a NaN scalar, profiles of unequal
    length, fewer than 2 points) the reader warns that the check could not run and returns the object, from a
    dict and (NaN scalar) from a file'''
    from OpenFUSIONToolkit.TokaMaker.cocos import check_cocos
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium, read_geqdsk, write_geqdsk
    g = _bad_for_check(case)
    with pytest.raises((ValueError, IndexError)):  # np.gradient with one point raises IndexError (numpy 2)
        check_cocos(g, 7)
    with pytest.warns(UserWarning, match='could not be checked against COCOS 7'):
        eq = GEQDSKEquilibrium.from_raw(g, cocos=7)
    assert eq.cocos == 7
    if case == 'nan_scalar':
        path = str(tmp_path / 'nan.geqdsk')
        write_geqdsk(g, path)
        with pytest.warns(UserWarning, match='could not be checked against COCOS 7'):
            eq = read_geqdsk(path, cocos=7)
        assert eq.cocos == 7 and np.isnan(eq._raw['SIMAG'])


def test_cocos_reader_warning_names_caller():
    '''The reader's COCOS warnings name the caller's line, for every public entry point'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium, read_geqdsk, _read_geqdsk
    src = os.path.join(test_dir, 'ITER_test.eqdsk')  # native COCOS 7: contradicts COCOS 1
    with open(src, 'rb') as fid:
        raw_bytes = fid.read()
    raw = _read_geqdsk(src)
    calls = {
        'read_geqdsk': (lambda: read_geqdsk(src, cocos=1), 'contradict COCOS 1'),
        'constructor': (lambda: GEQDSKEquilibrium(src, cocos=1), 'contradict COCOS 1'),
        'from_bytes': (lambda: GEQDSKEquilibrium.from_bytes(raw_bytes, cocos=1), 'contradict COCOS 1'),
        'from_raw': (lambda: GEQDSKEquilibrium.from_raw(raw, cocos=1), 'contradict COCOS 1'),
        'from_raw, check not run': (lambda: GEQDSKEquilibrium.from_raw(_bad_for_check('nan_scalar'), cocos=7),
                                    'could not be checked'),
    }
    for name, (call, match) in calls.items():
        with warnings.catch_warnings(record=True) as rec:
            warnings.simplefilter('always')
            call()
        hits = [w for w in rec if match in str(w.message)]
        assert len(hits) == 1, name
        assert os.path.abspath(hits[0].filename) == os.path.abspath(__file__), (name, hits[0].filename)


# ---------------------------------------------------------------------------
# Writer: text conversion of a native (COCOS 7) file
# ---------------------------------------------------------------------------

def test_cocos_writer_plan():
    '''save_eqdsk's routing: the native writer's file is final for COCOS 7 with Ip > 0, and for COCOS 2 with
    Ip > 0 and the default keep or keep="numeric_signs" (the native writer's own cocos=2 option, its earlier
    output); every other request is converted from the native COCOS 7 file, with keep=None meaning "lab", so
    cocos=2 with ip_sign=-1 keeps the lab directions as documented'''
    from OpenFUSIONToolkit.TokaMaker.cocos import _writer_plan
    assert _writer_plan() == (7, None)
    assert _writer_plan(7, 1, 'lab') == (7, None)
    assert _writer_plan(7, 1, 'numeric_signs') == (7, None)
    assert _writer_plan(7, -1) == (7, 'lab')
    assert _writer_plan(2) == (2, None)
    assert _writer_plan(2, -1) == (7, 'lab')
    assert _writer_plan(2, 1, 'lab') == (7, 'lab')
    assert _writer_plan(2, -1, 'lab') == (7, 'lab')
    assert _writer_plan(2, 1, 'numeric_signs') == (2, None)
    assert _writer_plan(2, -1, 'numeric_signs') == (7, 'numeric_signs')
    for c in _COCOS_VALID:
        if c != 7:
            assert _writer_plan(c) == ((2, None) if c == 2 else (7, 'lab'))
            assert _writer_plan(c, -1) == (7, 'lab')
    for args in ((9,), (2.5,), (7, 0), (7, 2), (7, 1, 'other')):
        with pytest.raises(ValueError):
            _writer_plan(*args)


@pytest.mark.parametrize('cocos', (2.0, 7.0, np.int64(2), np.float64(2.0), np.float64(7.0)))
def test_cocos_writer_plan_integral_float(cocos):
    '''An integral float index is accepted, and the index handed to the native writer is an int (its ctypes
    argument is a C int, which does not accept a float)'''
    import ctypes
    from OpenFUSIONToolkit.TokaMaker.cocos import _writer_plan
    for keep in (None, 'lab', 'numeric_signs'):
        fortran_cocos, _ = _writer_plan(cocos, 1, keep)
        assert type(fortran_cocos) is int
        ctypes.c_int(fortran_cocos)
    assert _writer_plan(cocos, 1, 'numeric_signs')[0] == int(cocos)


def _lab_signs_cocos2(g):
    '''Signs of a COCOS 2 g-file, and the lab directions they describe, from Table I alone: in COCOS 2 phi is
    clockwise seen from above, so a quantity along phi has the opposite lab sign (counter-clockwise positive)'''
    phi_lab = +1 if _row(2)[3] == 'ccw' else -1
    assert phi_lab == -1
    return {
        'CURRENT': int(np.sign(g['CURRENT'])), 'BCENTR': int(np.sign(g['BCENTR'])),
        'FPOL': set(np.sign(g['FPOL']).astype(int)), 'QPSI': set(np.sign(g['QPSI']).astype(int)),
        'psi_out': int(np.sign(g['SIBRY'] - g['SIMAG'])),
        'lab_Ip': int(np.sign(g['CURRENT'])) * phi_lab, 'lab_B0': int(np.sign(g['BCENTR'])) * phi_lab,
    }


@pytest.mark.parametrize('ip_sign', (1, -1))
def test_cocos_writer_cocos2_signs(tmp_path, ip_sign):
    '''save_eqdsk(cocos=2, ip_sign=...) on a native file (the shipped ITER file, TokaMaker's COCOS 7 with Ip > 0
    and B0 > 0, converted as save_eqdsk converts it): with keep="lab" the file describes the solved state
    (lab Ip counter-clockwise from above for ip_sign=+1, clockwise for -1; lab B0 unchanged), so CURRENT has the sign
    -ip_sign, BCENTR and FPOL are negative, psi rises outward iff CURRENT > 0 (sigma_Bp = +1) and
    sign(q) = sign(CURRENT * BCENTR) (sigma_rhothetaphi = +1). keep="numeric_signs" gives the state mirrored in
    phi: CURRENT has the sign +ip_sign and BCENTR > 0. The default keep is "lab" for ip_sign=-1 (lab directions,
    CURRENT > 0) and the earlier cocos=2 file, the same as keep="numeric_signs", for ip_sign=+1.'''
    from OpenFUSIONToolkit.TokaMaker.cocos import _writer_plan, _rewrite_native_geqdsk
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    src = os.path.join(test_dir, 'ITER_test.eqdsk')
    native = _read_geqdsk(src)
    # The native file: COCOS 7, Ip > 0, B0 > 0, psi decreasing outward (sigma_Bp = -1), q > 0
    assert native['CURRENT'] > 0 and native['BCENTR'] > 0 and np.all(native['FPOL'] > 0)
    assert native['SIBRY'] < native['SIMAG'] and np.all(native['QPSI'] > 0)
    expected = {
        'lab': dict(CURRENT=-ip_sign, BCENTR=-1, FPOL={-1}, psi_out=-ip_sign, QPSI={ip_sign},
                    lab_Ip=ip_sign, lab_B0=+1),
        'numeric_signs': dict(CURRENT=ip_sign, BCENTR=+1, FPOL={+1}, psi_out=ip_sign, QPSI={ip_sign},
                              lab_Ip=-ip_sign, lab_B0=-1),
    }
    # The default keep: the native writer's own cocos=2 option for ip_sign=+1, which the Python conversion with
    # keep="numeric_signs" reproduces byte for byte (test_cocos_writer_solve), and "lab" for ip_sign=-1
    default_keep = 'numeric_signs' if ip_sign == 1 else 'lab'
    assert _writer_plan(2, ip_sign) == ((2, None) if ip_sign == 1 else (7, 'lab'))
    expected[None] = expected[default_keep]
    for keep, want in expected.items():
        path = str(tmp_path / f'cocos2_{keep}.eqdsk')
        shutil.copyfile(src, path)
        _rewrite_native_geqdsk(path, 2, ip_sign, default_keep if keep is None else keep)
        g = _read_geqdsk(path)
        got = _lab_signs_cocos2(g)
        assert got == want, (keep, got)
        # psi itself: unchanged for keep="lab" with ip_sign=+1 (lab 7 -> 2 keeps psi)
        if keep == 'lab' and ip_sign == 1:
            assert np.array_equal(g['PSIRZ'], native['PSIRZ'])
    # The documented case: cocos=2, ip_sign=-1 with the default keep has CURRENT > 0 and F, B0 negated
    if ip_sign == -1:
        assert expected[None]['CURRENT'] == 1 and expected[None]['BCENTR'] == -1


@pytest.mark.parametrize('ip_sign', (1, -1))
@pytest.mark.parametrize('keep', ('lab', 'numeric_signs'))
def test_cocos_native_text_conversion(tmp_path, ip_sign, keep):
    '''Converting a native COCOS 7 g-file (the shipped ITER file, written by TokaMaker) as save_eqdsk does: the
    result read back equals reverse_ip (for ip_sign=-1) and convert_geqdsk 7 -> k of the native file, exactly for
    sign changes; a sign-only conversion changes only sign characters, and converting back restores the bytes'''
    from OpenFUSIONToolkit.TokaMaker.cocos import (_rewrite_native_geqdsk, _convert_text, _native_text_signs,
                                                   _transform_signs, convert_geqdsk, reverse_ip)
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    src = os.path.join(test_dir, 'ITER_test.eqdsk')
    with open(src) as fid:
        native_text = fid.read()
    native = _read_geqdsk(src)
    for c in _COCOS_VALID:
        path = str(tmp_path / f'cocos{c}.eqdsk')
        shutil.copyfile(src, path)
        _rewrite_native_geqdsk(path, c, ip_sign, keep)  # includes the read-back check
        g = _read_geqdsk(path)
        expected = convert_geqdsk(reverse_ip(native) if ip_sign == -1 else native, 7, c, keep=keep)
        with open(path) as fid:
            text = fid.read()
        if c < 10:
            _assert_dicts_equal(g, expected, f'COCOS {c}')
            assert len(text) == len(native_text)
            diff = [i for i, (x, y) in enumerate(zip(text, native_text)) if x != y]
            assert all({text[i], native_text[i]} == {' ', '-'} for i in diff), c
            back = _transform_signs(c, 7, keep)
            if ip_sign == -1:
                for cls in ('PSI', 'dPSI', 'IP', 'Q'):
                    back[cls] = -back[cls]
            assert _convert_text(text, back) == native_text, c
        else:
            for key in g:
                x, y = np.asarray(g[key]), np.asarray(expected[key])
                if key in ('SIMAG', 'SIBRY', 'PSIRZ', 'PPRIME', 'FFPRIM'):
                    # 9 significant digits are written: half a unit of the last is at most 5e-9 of the value
                    assert np.all(np.abs(x - y) <= 5.0e-9 * np.abs(y)), f'COCOS {c} {key}'
                else:
                    assert np.array_equal(x, y), f'COCOS {c} {key}'
    assert _native_text_signs(7, 1, keep) == _transform_signs(7, 7, keep)


def test_cocos_native_text_large_nz(tmp_path):
    '''The text conversion reads the grid size from the fixed header columns, so a file with nz >= 1000 (header
    numbers run together, here nr=65, nz=1000) is converted completely'''
    from OpenFUSIONToolkit.TokaMaker.cocos import _rewrite_native_geqdsk, _gfile_layout, convert_geqdsk
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk, write_geqdsk
    g = convert_geqdsk(_solovev_cocos1(1, 1), 1, 7)
    for key in ('KVTOR', 'RVTOR', 'NMASS', 'PRESSW', 'PWPRIM'):
        del g[key]  # the native writer writes no rotation block
    nh = 1000
    R = np.linspace(_SOL['RLEFT'], _SOL['RLEFT'] + _SOL['RDIM'], _SOL['NW'])
    Z = np.linspace(_SOL['ZMID'] - _SOL['ZDIM'] / 2, _SOL['ZMID'] + _SOL['ZDIM'] / 2, nh)
    RR, ZZ = np.meshgrid(R, Z)
    g['NH'] = nh
    g['PSIRZ'] = -_solovev_psi(RR, ZZ)  # COCOS 7, Ip > 0: psi = -psi(COCOS 1)
    src = str(tmp_path / 'native_nz1000.geqdsk')
    write_geqdsk(g, src)
    with open(src) as fid:
        header = fid.readline()
    assert header[48:].split() == ['0', f'65{nh}']  # nr and nz run together
    assert _gfile_layout([header.rstrip('\n')])['PSIRZ'][1] == 65 * nh
    native = _read_geqdsk(src)
    assert native['PSIRZ'].shape == (nh, 65)
    for c in (1, 2, 11):
        path = str(tmp_path / f'cocos{c}.geqdsk')
        shutil.copyfile(src, path)
        _rewrite_native_geqdsk(path, c, 1, 'lab')
        out = _read_geqdsk(path)
        expected = convert_geqdsk(native, 7, c)
        for key in expected:
            x, y = np.asarray(out[key]), np.asarray(expected[key])
            if c > 10 and key in ('SIMAG', 'SIBRY', 'PSIRZ', 'PPRIME', 'FFPRIM'):
                assert np.all(np.abs(x - y) <= 5.0e-9 * np.abs(y)), f'COCOS {c} {key}'
            else:
                assert np.array_equal(x, y), f'COCOS {c} {key}'


def test_cocos_native_text_failed_check_keeps_file(tmp_path, monkeypatch):
    '''If the read-back check of a converted file fails, the target file is left byte for byte as it was and no
    temporary file is left behind; a passing conversion leaves no temporary file either'''
    from OpenFUSIONToolkit.TokaMaker import cocos as cc
    src = os.path.join(test_dir, 'ITER_test.eqdsk')
    path = str(tmp_path / 'target.eqdsk')
    shutil.copyfile(src, path)
    with open(path, 'rb') as fid:
        before = fid.read()
    # A broken text conversion (no edit at all), which the check must catch for COCOS 1 (psi changes sign)
    monkeypatch.setattr(cc, '_convert_text', lambda text, signs: text)
    with pytest.raises(RuntimeError, match='read-back check failed'):
        cc._rewrite_native_geqdsk(path, 1, 1, 'lab')
    with open(path, 'rb') as fid:
        assert fid.read() == before
    assert sorted(os.listdir(tmp_path)) == ['target.eqdsk']
    monkeypatch.undo()
    cc._rewrite_native_geqdsk(path, 1, 1, 'lab')
    assert sorted(os.listdir(tmp_path)) == ['target.eqdsk']
    with open(path, 'rb') as fid:
        assert fid.read() != before


# ---------------------------------------------------------------------------
# 5. Writer on a TokaMaker solve (ITER test mesh and case)
# ---------------------------------------------------------------------------

def _run_writer_case(mp_q):
    import ctypes
    from tokamaker_testing import create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker._interface import tokamaker_save_eqdsk
    try:
        create_ITER_mesh(1.0)
        myOFT = OFT_env(nthreads=-1)
        mygs = setup_ITER_gs(myOFT, 2)
        set_ITER_constraints(mygs)
        solve_ITER_eq(mygs)
        rbounds = np.r_[3.0, 9.5]
        zbounds = np.r_[-5.5, 5.5]
        kw = dict(nr=64, nz=64, rbounds=rbounds, zbounds=zbounds, lcfs_pad=0.001)
        equil = mygs._tMaker_equil[0]
        # The native writer called directly, as save_eqdsk called it before the COCOS layer
        for fc in (7, 2):
            err = myOFT.get_c_errorbuff()
            tokamaker_save_eqdsk(equil._equil_ptr, myOFT.path2c(f'writer_fortran{fc}.eqdsk'), ctypes.c_int(64),
                                 ctypes.c_int(64), rbounds.copy(), zbounds.copy(), myOFT.path2c(''),
                                 ctypes.c_double(0.001), ctypes.c_double(-1.0), ctypes.c_bool(True),
                                 myOFT.path2c(''), 0.0, fc, err)
            assert err.value == b''
        mygs.save_eqdsk('writer_default.eqdsk', **kw)
        mygs.save_eqdsk('writer_default2.eqdsk', cocos=2, **kw)
        mygs.save_eqdsk('writer_numeric2.eqdsk', cocos=2, keep='numeric_signs', **kw)
        mygs.save_eqdsk('writer_numeric2_float.eqdsk', cocos=2.0, keep='numeric_signs', **kw)
        for ip_sign in (1, -1):
            mygs.save_eqdsk(f'writer_lab2_ip{ip_sign}.eqdsk', cocos=2, ip_sign=ip_sign, keep='lab', **kw)
        for c in _COCOS_VALID:
            for ip_sign in (1, -1):
                mygs.save_eqdsk(f'writer_c{c}_ip{ip_sign}.eqdsk', cocos=c, ip_sign=ip_sign, **kw)
    except Exception as e:
        print(e)
        mp_q.put(None)
        return
    mp_q.put([{}])


@pytest.mark.slow
def test_cocos_writer_solve():
    '''save_eqdsk on the ITER test solve: the default file is byte-identical to the native writer's COCOS 7
    output; cocos=2 with the default keep or keep="numeric_signs" (also given as 2.0) is byte-identical to the
    native writer's COCOS 2 output, which the Python conversion of the native file reproduces byte for byte; for
    every index and both signs of Ip the file equals the conversion of the native file (keep="lab", or
    "numeric_signs" for cocos=2 with Ip > 0 and the default keep) and is identified as the requested index; the
    default cocos=2 file with ip_sign=-1 carries the lab directions (CURRENT > 0, F and B0 negated)'''
    from OpenFUSIONToolkit.TokaMaker.cocos import (convert_geqdsk, reverse_ip, identify_cocos, check_cocos,
                                                   cocos_params, _rewrite_native_geqdsk)
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    results = mp_run(_run_writer_case, (), timeout=180)
    assert results is not None

    def read_bytes(name):
        with open(os.path.join(test_dir, name), 'rb') as fid:
            return fid.read()
    assert read_bytes('writer_default.eqdsk') == read_bytes('writer_fortran7.eqdsk')
    assert read_bytes('writer_default2.eqdsk') == read_bytes('writer_fortran2.eqdsk')
    assert read_bytes('writer_numeric2.eqdsk') == read_bytes('writer_fortran2.eqdsk')
    assert read_bytes('writer_numeric2_float.eqdsk') == read_bytes('writer_fortran2.eqdsk')
    shutil.copyfile(os.path.join(test_dir, 'writer_fortran7.eqdsk'), os.path.join(test_dir, 'writer_py2.eqdsk'))
    _rewrite_native_geqdsk(os.path.join(test_dir, 'writer_py2.eqdsk'), 2, 1, 'numeric_signs')
    assert read_bytes('writer_py2.eqdsk') == read_bytes('writer_fortran2.eqdsk')
    assert read_bytes('writer_default2.eqdsk') == read_bytes('writer_c2_ip1.eqdsk')
    native = _read_geqdsk(os.path.join(test_dir, 'writer_fortran7.eqdsk'))
    cases = [(c, ip_sign, f'writer_c{c}_ip{ip_sign}.eqdsk', 'numeric_signs' if (c == 2 and ip_sign == 1) else 'lab')
             for c in _COCOS_VALID for ip_sign in (1, -1)]
    cases += [(2, ip_sign, f'writer_lab2_ip{ip_sign}.eqdsk', 'lab') for ip_sign in (1, -1)]
    for c, ip_sign, name, keep in cases:
        cc = cocos_params(c)
        g = _read_geqdsk(os.path.join(test_dir, name))
        expected = convert_geqdsk(reverse_ip(native) if ip_sign == -1 else native, 7, c, keep=keep)
        for key in g:
            x, y = np.asarray(g[key]), np.asarray(expected[key])
            if c > 10 and key in ('SIMAG', 'SIBRY', 'PSIRZ', 'PPRIME', 'FFPRIM'):
                assert np.all(np.abs(x - y) <= 5.0e-9 * np.abs(y)), f'COCOS {c} {key}'
            else:
                assert np.array_equal(x, y), f'COCOS {c} Ip sign {ip_sign} {key}'
        assert identify_cocos(g, odd_phi=cc['sigma_RpZ'] > 0, psi_per_radian=cc['exp_Bp'] == 0) == c
        assert check_cocos(g, c) == []
        assert np.sign(g['CURRENT']) == ip_sign * (cc['sigma_RpZ'] if keep == 'lab' else 1)
    # The cocos=2 files with keep="lab", and the default cocos=2 file with ip_sign=-1: lab Ip counter-clockwise from
    # above for ip_sign=+1 and clockwise for -1, lab B0 that of the solve
    s_b0 = int(np.sign(native['BCENTR']))
    for ip_sign, name in ((1, 'writer_lab2_ip1.eqdsk'), (-1, 'writer_lab2_ip-1.eqdsk'), (-1, 'writer_c2_ip-1.eqdsk')):
        got = _lab_signs_cocos2(_read_geqdsk(os.path.join(test_dir, name)))
        assert got == dict(CURRENT=-ip_sign, BCENTR=-s_b0, FPOL={-s_b0}, psi_out=-ip_sign, QPSI={ip_sign * s_b0},
                           lab_Ip=ip_sign, lab_B0=s_b0), (name, got)
    assert read_bytes('writer_c2_ip-1.eqdsk') == read_bytes('writer_lab2_ip-1.eqdsk')
