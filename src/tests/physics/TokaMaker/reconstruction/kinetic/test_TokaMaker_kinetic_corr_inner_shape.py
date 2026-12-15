#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the inner side of the innermost current correction
(``CurrentModelSettings.corr_inner_shape``; default ``"shelf_positive"``, the plain Gaussian as ``"gaussian"``).

Synthetic geometry and sources of ``test_TokaMaker_kinetic_q_floor.py`` (no solver).

Checked: the default is ``"shelf_positive"`` with blend 0.02; with a zero or negative innermost amplitude the shapes
and the assembly of the default equal those of ``"gaussian"`` to the bit (both returns), so every such result of the
earlier default is unchanged; with an innermost amplitude at or above the blend amplitude the innermost shape is the
flat one (the plain shape outside the center to the bit, constant inside it) and between them the blend
``plain + w (flat - plain)``; the shape is chosen on every call from the amplitude of that call (alternating signs
give the fresh results, nothing is kept); the correction ``a g(a)`` is continuous in the amplitude at zero with
equal one-sided slopes (the default blend) and with different ones inside the center for the sharp switch (blend 0);
value and slope are continuous at the blend amplitude too; the weight rises from 0 to 1 with zero end slopes; the
record names the applied shape, weight and current ratio; the settings are validated.
"""
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM

from test_TokaMaker_kinetic_q_floor import GEO, IP_LOW_Q, LR


def _cfg(shape="shelf_positive", ret="conductivity", blend=CM.CORRECTION_SHELF_BLEND_AMPLITUDE):
    return CM.CurrentModelSettings(r0=GEO.R0, corr_return=ret, corr_inner_shape=shape, corr_inner_shape_blend=blend)


BLEND = CM.CORRECTION_SHELF_BLEND_AMPLITUDE
OTHER = (-0.01, 0.005)


def _flat(lag, ret):
    """Shapes with the flat inner side fully applied (an innermost amplitude above the blend amplitude)."""
    return CM.correction_shapes(lag, _cfg(ret=ret), IP_LOW_Q, (2.0 * BLEND,) + OTHER)


def test_default_settings():
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    assert cfg.corr_inner_shape == "shelf_positive" and cfg.corr_inner_shape_blend == BLEND == 0.02
    d = cfg.as_dict()
    assert d["corr_inner_shape"] == "shelf_positive" and d["corr_inner_shape_blend"] == 0.02


@pytest.mark.parametrize("ret", ["conductivity", "local"])
@pytest.mark.parametrize("a_in", [0.0, -1e-12, -0.005, -0.03])
@pytest.mark.parametrize("blend", [BLEND, 0.0])
def test_zero_or_negative_amplitude_is_the_plain_gaussian_to_the_bit(ret, a_in, blend):
    lag, _, _ = LR._fixture_inputs()
    a = (a_in,) + OTHER
    got = CM.correction_shapes(lag, _cfg(ret=ret, blend=blend), IP_LOW_Q, a)
    want = CM.correction_shapes(lag, _cfg("gaussian", ret), IP_LOW_Q, a)
    assert len(got) == len(want) == 3
    for g, w in zip(got, want):
        np.testing.assert_array_equal(g, w)
    # no amplitudes given: the shapes of zero amplitudes, the plain ones
    for g, w in zip(CM.correction_shapes(lag, _cfg(ret=ret, blend=blend), IP_LOW_Q), want):
        np.testing.assert_array_equal(g, w)
    assert CM.correction_current_ratio(lag, _cfg(ret=ret, blend=blend), a) == [1.0, 1.0, 1.0]


@pytest.mark.parametrize("a_in", [0.0, -0.005, -0.03])
def test_zero_or_negative_amplitude_assembly_is_the_old_default_to_the_bit(a_in):
    lag, kin, src = LR._fixture_inputs()
    pars = dict(a_corr=(a_in,) + OTHER)
    got = CM.assemble(lag, kin, src, pars, _cfg(), IP_LOW_Q)
    want = CM.assemble(lag, kin, src, pars, _cfg("gaussian"), IP_LOW_Q)
    for key in ("x", "jphi", "p", "jphi_cmp"):
        np.testing.assert_array_equal(got[key], want[key])
    assert got["q_model"].keys() == want["q_model"].keys()
    for key in got["q_model"]:
        np.testing.assert_array_equal(got["q_model"][key], want["q_model"][key])
    np.testing.assert_array_equal(got["state"].psi, want["state"].psi)
    inner = got["corrections"][0]
    assert inner["inner_shape"] == "shelf_positive" and inner["inner_shape_applied"] == "gaussian"
    assert inner["inner_shape_weight"] == 0.0 and inner["inner_shape_current_ratio"] == 1.0
    assert want["corrections"][0]["inner_shape"] == "gaussian"
    assert want["corrections"][0]["inner_shape_applied"] == "gaussian"


@pytest.mark.parametrize("ret", ["conductivity", "local"])
@pytest.mark.parametrize("a_in", [BLEND, 0.03, 1e-9])
def test_flat_inner_side_at_or_above_the_blend(ret, a_in):
    lag, _, _ = LR._fixture_inputs()
    blend = 0.0 if a_in < 1e-6 else BLEND        # the sharp switch applies the flat side for any a > 0
    got = CM.correction_shapes(lag, _cfg(ret=ret, blend=blend), IP_LOW_Q, (a_in,) + OTHER)
    flat = _flat(lag, ret)
    plain = CM.correction_shapes(lag, _cfg("gaussian", ret), IP_LOW_Q)
    for g, f in zip(got, flat):
        np.testing.assert_array_equal(g, f)
    for g, p in zip(got[1:], plain[1:]):
        np.testing.assert_array_equal(g, p)
    rho = lag["phys"]["rho"]
    c = min(_cfg().corr_centers_rho)
    inside = rho < c
    assert np.any(inside) and np.any(~inside)
    if ret == "conductivity":
        # outside the center the plain shape to the bit, inside it held at the peak value
        np.testing.assert_array_equal(got[0][~inside], plain[0][~inside])
        assert np.all(got[0][inside] == got[0][inside][0]) and got[0][inside][0] >= plain[0].max()
    else:
        # local return: both terms held at their peak inside the center, so the shape is constant there
        assert np.all(got[0][inside] == got[0][inside][0])
    ratio = CM.correction_current_ratio(lag, _cfg(ret=ret, blend=blend), (a_in,) + OTHER)
    assert ratio[0] > 1.0 and ratio[1:] == [1.0, 1.0]


@pytest.mark.parametrize("ret", ["conductivity", "local"])
@pytest.mark.parametrize("frac", [0.1, 0.5, 0.9])
def test_shapes_inside_the_blend_are_the_weighted_mix(ret, frac):
    lag, _, _ = LR._fixture_inputs()
    a = (frac * BLEND,) + OTHER
    got = CM.correction_shapes(lag, _cfg(ret=ret), IP_LOW_Q, a)
    plain = CM.correction_shapes(lag, _cfg("gaussian", ret), IP_LOW_Q)
    flat = _flat(lag, ret)
    w = CM.shelf_blend_weight(a[0], BLEND)
    assert 0.0 < w < 1.0
    np.testing.assert_allclose(got[0], plain[0] + w * (flat[0] - plain[0]), rtol=0,
                               atol=1e-12 * np.abs(flat[0]).max())
    for g, p in zip(got[1:], plain[1:]):
        np.testing.assert_array_equal(g, p)
    r_flat = CM.correction_current_ratio(lag, _cfg(ret=ret), (2.0 * BLEND,) + OTHER)[0]
    r = CM.correction_current_ratio(lag, _cfg(ret=ret), a)[0]
    assert r == pytest.approx(1.0 + w * (r_flat - 1.0), rel=1e-14)


def test_blend_weight_rises_from_zero_to_one_with_zero_end_slopes():
    assert CM.shelf_blend_weight(0.0, BLEND) == 0.0 and CM.shelf_blend_weight(-0.01, BLEND) == 0.0
    assert CM.shelf_blend_weight(BLEND, BLEND) == 1.0 and CM.shelf_blend_weight(0.05, BLEND) == 1.0
    assert CM.shelf_blend_weight(1e-12, 0.0) == 1.0
    a = np.linspace(0.0, BLEND, 401)
    w = np.array([CM.shelf_blend_weight(x, BLEND) for x in a])
    assert np.all(np.diff(w) >= 0.0)
    assert CM.shelf_blend_weight(0.5 * BLEND, BLEND) == pytest.approx(0.5, abs=1e-15)
    h = 1e-4 * BLEND
    # first and second one-sided derivatives vanish at both ends (to O(h); the largest |w''| inside is 5.8 / blend^2)
    for x0, s in ((0.0, 1.0), (BLEND, -1.0)):
        w0 = CM.shelf_blend_weight(x0, BLEND)
        w1 = CM.shelf_blend_weight(x0 + s * h, BLEND)
        w2 = CM.shelf_blend_weight(x0 + 2 * s * h, BLEND)
        assert abs(w1 - w0) / h < 1e-6 / BLEND
        assert abs(w2 - 2 * w1 + w0) / h ** 2 < 5e-2 / BLEND ** 2


@pytest.mark.parametrize("a_in", [0.02, 0.01])
def test_assembly_records_the_applied_shape_and_current_ratio(a_in):
    lag, kin, src = LR._fixture_inputs()
    got = CM.assemble(lag, kin, src, dict(a_corr=(a_in, -0.01, 0.0)), _cfg(), IP_LOW_Q)
    inner = got["corrections"][0]
    w = CM.shelf_blend_weight(a_in, BLEND)
    assert inner["inner_shape"] == "shelf_positive" and inner["inner_shape_blend"] == BLEND
    assert inner["inner_shape_applied"] == ("shelf" if w == 1.0 else "blend")
    assert inner["inner_shape_weight"] == w
    ratio = CM.correction_current_ratio(lag, _cfg(), (a_in, -0.01, 0.0))[0]
    assert inner["inner_shape_current_ratio"] == ratio and ratio > 1.0
    assert all("inner_shape" not in c for c in got["corrections"][1:])
    # the plain option at the same amplitudes differs (the flat side changes the model)
    plain = CM.assemble(lag, kin, src, dict(a_corr=(a_in, -0.01, 0.0)), _cfg("gaussian"), IP_LOW_Q)
    assert not np.array_equal(got["jphi"], plain["jphi"])
    # local return: no current ratio is recorded (the shapes carry zero net current)
    loc = CM.assemble(lag, kin, src, dict(a_corr=(a_in, -0.01, 0.0)), _cfg(ret="local"), IP_LOW_Q)
    assert loc["corrections"][0]["inner_shape_current_ratio"] is None


def test_shape_is_chosen_anew_on_every_call():
    """Finite-difference columns and trial steps call the model with amplitudes of either sign in any order: each
    call must give what a fresh call with that amplitude gives (no shape kept from an earlier call)."""
    lag, kin, src = LR._fixture_inputs()
    cfg = _cfg()
    seq = [0.02, -0.015, 0.02, 0.005, -0.015]
    fresh = {}
    for a in sorted(set(seq)):
        lag_f, kin_f, src_f = LR._fixture_inputs()
        fresh[a] = CM.assemble(lag_f, kin_f, src_f, dict(a_corr=(a, 0.0, 0.0)), cfg, IP_LOW_Q)["jphi"]
    for a in seq:
        np.testing.assert_array_equal(CM.assemble(lag, kin, src, dict(a_corr=(a, 0.0, 0.0)), cfg, IP_LOW_Q)["jphi"],
                                      fresh[a])


def _corr(lag, cfg, a):
    """The innermost correction a g(a) on the physics grid (shape level, no solve)."""
    return a * CM.correction_shapes(lag, cfg, IP_LOW_Q, (a,) + OTHER)[0]


@pytest.mark.parametrize("ret", ["conductivity", "local"])
def test_correction_value_and_slope_are_continuous_at_zero_and_at_the_blend(ret):
    lag, _, _ = LR._fixture_inputs()
    cfg = _cfg(ret=ret)
    g_plain = CM.correction_shapes(lag, _cfg("gaussian", ret), IP_LOW_Q)[0]
    g_flat = _flat(lag, ret)[0]
    gap = float(np.max(np.abs(g_flat - g_plain)))
    assert gap > 0.0
    for e in (1e-4, 1e-5):
        # value: a g(a) -> 0 from both sides
        assert float(np.max(np.abs(_corr(lag, cfg, e)))) < 2 * e * float(np.max(np.abs(g_flat)))
        # slope at zero: the right-hand difference quotient differs from the plain (left-hand) slope by w(e) (flat -
        # plain), w(e) <= 10 (e / blend)^3: it goes to zero with e
        right = _corr(lag, cfg, e) / e
        left = _corr(lag, cfg, -e) / -e
        np.testing.assert_allclose(left, g_plain, rtol=1e-15, atol=0)
        assert float(np.max(np.abs(right - left))) <= 10.0 * (e / BLEND) ** 3 * gap * (1 + 1e-9)
    # slope at the blend amplitude: one-sided differences from both sides agree to O(h^2)
    for h in (1e-5, 1e-6):
        a0 = BLEND
        below = (_corr(lag, cfg, a0) - _corr(lag, cfg, a0 - h)) / h
        above = (_corr(lag, cfg, a0 + h) - _corr(lag, cfg, a0)) / h
        np.testing.assert_allclose(above, g_flat, rtol=0, atol=1e-9 * gap)
        assert float(np.max(np.abs(below - above))) < 100.0 * (h / BLEND) ** 2 * gap + 1e-8 * gap
    # the sharp switch (blend 0) has the jump in slope the blend removes
    sharp = _cfg(ret=ret, blend=0.0)
    e = 1e-5
    jump = _corr(lag, sharp, e) / e - _corr(lag, sharp, -e) / -e
    np.testing.assert_allclose(jump, g_flat - g_plain, rtol=0, atol=1e-12 * gap)


def test_assembly_is_continuous_at_zero_and_its_one_sided_slopes_agree_with_the_blend():
    lag, kin, src = LR._fixture_inputs()

    def jphi(cfg, a):
        return CM.assemble(lag, kin, src, dict(a_corr=(a,) + OTHER), cfg, IP_LOW_Q)

    slopes = {}
    for name, cfg in (("blend", _cfg()), ("sharp", _cfg(blend=0.0))):
        a0 = jphi(cfg, 0.0)
        j0, rho = a0["jphi_cmp"], a0["rho_cmp"]
        for side in (1.0, -1.0):
            d = [float(np.max(np.abs(jphi(cfg, side * e)["jphi_cmp"] - j0))) for e in (1e-3, 5e-4, 2.5e-4)]
            assert d[0] > 0.0 and d[2] < d[1] < d[0]
            e = 2.5e-4
            slopes[name, side] = (jphi(cfg, side * e)["jphi_cmp"] - j0) / (side * e)
    c = min(_cfg().corr_centers_rho)
    inside = rho < 0.5 * c
    assert np.any(inside)
    ref = float(np.max(np.abs(slopes["sharp", -1.0])))
    gap_sharp = float(np.max(np.abs(slopes["sharp", 1.0][inside] - slopes["sharp", -1.0][inside])))
    gap_blend = float(np.max(np.abs(slopes["blend", 1.0][inside] - slopes["blend", -1.0][inside])))
    assert gap_sharp > 1e-2 * ref
    assert gap_blend < 1e-2 * gap_sharp
    # the negative side is the plain Gaussian in both
    np.testing.assert_array_equal(slopes["blend", -1.0], slopes["sharp", -1.0])


def test_settings_are_validated():
    with pytest.raises(ValueError, match="corr_inner_shape"):
        CM.CurrentModelSettings(r0=GEO.R0, corr_inner_shape="shelf_negative")
    with pytest.raises(ValueError, match="corr_inner_shape"):
        CM.CurrentModelSettings(r0=GEO.R0, corr_inner_shape=None)
    for bad in (-0.01, float("nan"), float("inf"), True, "0.02"):
        with pytest.raises(ValueError, match="corr_inner_shape_blend"):
            _cfg(blend=bad)
    assert _cfg(blend=0.01).as_dict()["corr_inner_shape_blend"] == 0.01
    assert _cfg("gaussian").as_dict()["corr_inner_shape"] == "gaussian"
