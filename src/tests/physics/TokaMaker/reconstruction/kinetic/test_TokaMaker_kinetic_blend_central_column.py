#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic fit, the central-difference Jacobian column of the innermost correction's amplitude
inside the blend of its flat inner side (``fit.blend_central_column_applies``, ``fit.blend_central_column``).

No solver: the trigger and the column rule are pure functions, and the record is checked on a fit whose forward
model is mocked (as in ``test_TokaMaker_kinetic_fit_unit.py``).

Checked: the rule applies only with ``corr_inner_shape="shelf_positive"``, a positive blend, the innermost
correction's amplitude (found from the centers, not by position) and ``0 < a < blend`` (not at zero, not negative,
not at or above the blend, not for other parameters, not with ``"gaussian"`` or a zero blend); where it applies the
column is the mean of the forward and the backward column at the same step, and on an analytic function curved like
the blend weight it is second order in the step and closer to the derivative than the forward column; where it does
not apply the column is returned unchanged and no solve is made; a backward point outside the bounds or a failed
backward solve keeps the forward column and says so; in a fit, every Jacobian record states whether the central
column was used.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT

BLEND = CM.CORRECTION_SHELF_BLEND_AMPLITUDE
STEP0 = FIT.PARAMETERS["a_corr"]["step0"]


def _cfg(shape="shelf_positive", blend=BLEND, **kw):
    return CM.CurrentModelSettings(r0=1.0, corr_inner_shape=shape, corr_inner_shape_blend=blend, **kw)


def _k_in(cfg):
    return int(np.argmin(cfg.corr_centers_rho))


# ------------------------------------------------------------------ trigger
def test_rule_applies_only_to_the_innermost_amplitude_inside_the_blend():
    cfg = _cfg()
    assert cfg.corr_inner_shape == "shelf_positive" and BLEND > 0.0
    n_in = f"a_corr_{_k_in(cfg)}"
    for a in (1e-6, 0.25 * BLEND, 0.5 * BLEND, 0.88 * BLEND, BLEND * (1.0 - 1e-9)):
        assert FIT.blend_central_column_applies(cfg, n_in, a) is True
    for a in (0.0, -1e-6, -0.5 * BLEND, -0.1, BLEND, 1.5 * BLEND, 0.1):
        assert FIT.blend_central_column_applies(cfg, n_in, a) is False
    others = [f"a_corr_{k}" for k in range(len(cfg.corr_centers_rho)) if k != _k_in(cfg)] + ["s_bs", "s_press"]
    for n in others:
        assert FIT.blend_central_column_applies(cfg, n, 0.5 * BLEND) is False


def test_rule_never_applies_with_the_plain_shape_or_a_zero_blend():
    for cfg in (_cfg(shape="gaussian"), _cfg(blend=0.0)):
        for k in range(len(cfg.corr_centers_rho)):
            for a in (-0.5 * BLEND, 0.5 * BLEND, 2.0 * BLEND):
                assert FIT.blend_central_column_applies(cfg, f"a_corr_{k}", a) is False


def test_rule_finds_the_innermost_center_by_value_not_position():
    base = CM.CurrentModelSettings(r0=1.0)
    centers = tuple(sorted(base.corr_centers_rho, reverse=True))
    cfg = _cfg(corr_centers_rho=centers)
    k_in = len(centers) - 1
    assert _k_in(cfg) == k_in
    assert FIT.blend_central_column_applies(cfg, f"a_corr_{k_in}", 0.5 * BLEND) is True
    assert FIT.blend_central_column_applies(cfg, "a_corr_0", 0.5 * BLEND) is False


# ------------------------------------------------------------------ the column
def _curved(a):
    """A residual vector curved in ``a`` like the correction inside the blend: the blend weight itself."""
    w = CM.shelf_blend_weight(a, BLEND)
    return np.array([2.0, -1.0, 0.5]) * w + np.array([0.1, 0.0, -0.3]) * a


def _dcurved(a):
    t = a / BLEND
    dw = 30.0 * t * t * (1.0 - t) ** 2 / BLEND           # d/da of t^3 (10 - 15 t + 6 t^2)
    return np.array([2.0, -1.0, 0.5]) * dw + np.array([0.1, 0.0, -0.3])


def _central(a, h):
    """``blend_central_column`` at the center ``a`` with the forward column of ``_curved`` at the signed step ``h``;
    ``(forward column, returned column, record, backward points solved)``."""
    cfg = _cfg()
    j = _k_in(cfg)
    theta = np.zeros(len(cfg.corr_centers_rho))
    theta[j] = a
    r_ref = _curved(a)
    fwd = (_curved(a + h) - r_ref) / h
    calls = []

    def back(tb):
        calls.append(float(tb[j]))
        return _curved(tb[j]), "ok"

    col, rec = FIT.blend_central_column(cfg, f"a_corr_{j}", theta, j, h, (-0.2, 0.2), fwd.copy(), r_ref, back)
    return fwd, col, rec, calls


@pytest.mark.parametrize("a, h", [(0.0176, STEP0), (0.5 * BLEND, STEP0), (0.004, STEP0), (0.012, -STEP0)])
def test_central_column_is_the_mean_of_forward_and_backward_at_the_same_step(a, h):
    """One backward solve at ``a - h`` (also for a forward step taken backward, ``h < 0``); the column is the central
    difference to round-off; the record names both points."""
    fwd, col, rec, calls = _central(a, h)
    assert calls == [pytest.approx(a - h, abs=1e-15)]
    np.testing.assert_allclose(col, (_curved(a + h) - _curved(a - h)) / (2.0 * h), rtol=1e-12, atol=1e-12)
    assert rec == dict(back=pytest.approx(a - h), forward=pytest.approx(a + h), used=True)


def test_central_column_on_a_curved_function_is_second_order_and_closer_than_forward():
    """On a function curved like the blend weight: at a curved point the forward column's error halves with the step
    and the central column's falls by four, and the central column is the closer one; at a center whose default
    forward step reaches across the end of the blend the central column is closer to the derivative too."""
    a = 0.25 * BLEND
    exact = _dcurved(a)
    e_f, e_c = [], []
    for h in (2.0e-4, 1.0e-4):
        fwd, col, _, _ = _central(a, h)
        e_f.append(np.linalg.norm(fwd - exact))
        e_c.append(np.linalg.norm(col - exact))
    assert e_f[0] / e_f[1] == pytest.approx(2.0, rel=0.05)
    assert e_c[0] / e_c[1] == pytest.approx(4.0, rel=0.05)
    assert e_c[1] < 0.05 * e_f[1]
    a = 0.88 * BLEND
    assert a + STEP0 > BLEND
    fwd, col, _, _ = _central(a, STEP0)
    assert np.linalg.norm(col - _dcurved(a)) < np.linalg.norm(fwd - _dcurved(a))


@pytest.mark.parametrize("cfg, a", [(_cfg(), 0.0), (_cfg(), -0.01), (_cfg(), BLEND), (_cfg(), 0.05),
                                    (_cfg(shape="gaussian"), 0.01), (_cfg(blend=0.0), 0.01)])
def test_outside_the_rule_the_forward_column_is_returned_unchanged_without_a_solve(cfg, a):
    j = _k_in(cfg)
    theta = np.zeros(len(cfg.corr_centers_rho))
    theta[j] = a
    fwd = np.array([1.0, 2.0, 3.0])

    def back(tb):
        raise AssertionError("no backward solve outside the rule")

    col, rec = FIT.blend_central_column(cfg, f"a_corr_{j}", theta, j, STEP0, (-0.2, 0.2), fwd, _curved(a), back)
    assert col is fwd and rec is None


def test_backward_point_outside_the_bounds_or_failed_keeps_the_forward_column():
    cfg = _cfg()
    j = _k_in(cfg)
    theta = np.zeros(len(cfg.corr_centers_rho))
    theta[j] = 0.004
    fwd = np.array([1.0, 2.0, 3.0])

    def never(tb):
        raise AssertionError("no solve outside the bounds")

    col, rec = FIT.blend_central_column(cfg, f"a_corr_{j}", theta, j, STEP0, (0.0, 0.2), fwd, _curved(0.004), never)
    assert col is fwd and rec["used"] is False and "outside the parameter bounds" in rec["reason"]
    col, rec = FIT.blend_central_column(cfg, f"a_corr_{j}", theta, j, STEP0, (-0.2, 0.2), fwd, _curved(0.004),
                                        lambda tb: (None, "solve_failed"))
    assert col is fwd and rec["used"] is False and "solve_failed" in rec["reason"]
    assert rec["back"] == pytest.approx(0.004 - STEP0) and rec["forward"] == pytest.approx(0.004 + STEP0)


# ------------------------------------------------------------------ the record in a (mocked) fit
class _FM:
    """The mocked forward model's state is the correction amplitudes of the last solve."""

    def __init__(self):
        self.theta_state = None
        self.n_solves = 0
        self.probe_correction = np.zeros(0)
        self.gs = None
        from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet
        self.ms = MeasurementSet("toy", 0.0, 0.0, {"flux_loop": ConstraintGroup(
            "flux_loop", ["a", "b", "c", "d"], np.zeros(4), np.ones(4), np.ones(4, bool))})
        self.rows_record = {"coils": {"per_coil": {}}}

    def snapshot(self):
        return dict(theta=self.theta_state)

    def restore(self, snap):
        self.theta_state = snap["theta"]

    def settings_record(self):
        return {"settings": {"mock": True}, "n_solves": self.n_solves}

    def boundary_distance(self):
        return {"rms_m": 0.0}


def _mocked_fit(monkeypatch, cfg, a0):
    labels = []
    k_in = _k_in(cfg)
    rows = np.array([[2.0, 0.3, -0.2], [-1.0, 0.1, 0.4], [0.5, -0.6, 0.2], [3.0, 0.2, 0.1]])

    def consistent(fm_, kin, src, params, cfg_, start, label, initial_profiles=None, **kw):
        labels.append(label)
        fm_.n_solves += 1
        fm_.theta_state = tuple(params["a_corr"])
        solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged",
                                record={"policy": {"verification": {"verdict": "PASS"}}})
        return CM.ConsistentResult(True, "consistent", 1, {"fractions": {}}, {"lag": True}, solve,
                                   {"passes": [], "reason": None}, 0.01)

    def residual_vector(fm_, ms, groups, settings, roles):
        a = np.array(fm_.theta_state, dtype=float)
        x = np.array([a[k_in] + 0.02 * CM.shelf_blend_weight(a[k_in], BLEND)]
                     + [a[k] for k in range(a.size) if k != k_in])
        r = rows @ x - np.array([0.03, -0.01, 0.02, 0.05])
        return r, [("flux_loop", s) for s in "abcd"], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    monkeypatch.setattr(FIT, "score", lambda *a, **k: SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(FIT, "chi2_under_sigma_convention", lambda tab: {"total": (0.0, 0, 0.0)})
    monkeypatch.setattr(FIT, "constraints_table", lambda *a, **k: {})
    a_start = [0.0] * len(cfg.corr_centers_rho)
    a_start[k_in] = a0
    out = FIT.reconstruct(_FM(), SimpleNamespace(source="toy"), SimpleNamespace(source="toy", convention={}), cfg,
                          FIT.FitSettings(anchor_follow=False, free=("a_corr",), max_iter=1),
                          params0=dict(a_corr=tuple(a_start)))
    return out, labels


def test_fit_record_states_the_central_column_inside_the_blend(monkeypatch):
    cfg = _cfg()
    out, labels = _mocked_fit(monkeypatch, cfg, 0.5 * BLEND)
    jac = out.record["iterations"][0]["jacobian"]
    assert jac["blend_central_column_used"] is True
    k_in = _k_in(cfg)
    for col in jac["columns"]:
        if col["name"] == f"a_corr_{k_in}":
            assert col["blend_central_column"]["used"] is True
            assert col["blend_central_column"]["back"] == pytest.approx(0.5 * BLEND - col["final_h"])
        else:
            assert "blend_central_column" not in col
    assert any(":it0:" in lab and lab.endswith(f":col{k_in}:blend_back") for lab in labels)


@pytest.mark.parametrize("shape, a0", [("shelf_positive", -0.5 * BLEND), ("shelf_positive", 2.0 * BLEND),
                                       ("gaussian", 0.5 * BLEND)])
def test_fit_record_states_no_central_column_outside_the_rule(monkeypatch, shape, a0):
    out, labels = _mocked_fit(monkeypatch, _cfg(shape=shape), a0)
    jac = out.record["iterations"][0]["jacobian"]
    assert jac["blend_central_column_used"] is False
    assert all("blend_central_column" not in col for col in jac["columns"])
    assert not any(":it0:" in lab and "blend_back" in lab for lab in labels)
