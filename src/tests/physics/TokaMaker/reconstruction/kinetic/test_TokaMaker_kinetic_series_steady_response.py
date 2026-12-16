#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, a filter fit's trial state in a time series: the prediction's evolved
state on the prediction's equilibrium plus the single-slice state of the trial's parameters on the trial's geometry
minus the single-slice state of the prediction's parameters on the prediction's geometry (:func:`series._refit_state`).

Synthetic geometry and the mocked series of ``test_TokaMaker_kinetic_series_driver.py`` (no solver).  Checked:

* on identical slices from a fitted first slice, every trial state -- other amplitudes, another Ip target, another
  geometry, and their combination -- is the single-slice closure state of those parameters on that geometry (q floor
  and no core treatment), so the filter's objective is the single-slice objective on identical data; the test is not
  vacuous (the other geometry's closure state differs measurably), and without core treatment the earlier rule (the
  interval advanced on the trial's geometry) gives a measurably different state;
* the state carried from an absorbed filter fit whose center's geometry differs from the prediction's is the
  prediction's evolved state plus the single-slice state of the center's parameters on the center's geometry minus
  the prediction's on its own, and it is the state the slice scored;
* a filter fit that frees ``s_press`` starts it at the value carried from the most recent fitted slice (default
  rule; also after prediction slices); the prior it is fitted under is the single-slice one.

Bounds: ``FIXED_POINT_REL = 1e-9`` and ``MOVES_REL = 1e-6`` of the span of the gauge-free flux, as in
``test_TokaMaker_kinetic_series_standing_corrections.py`` (the evolved prediction of identical slices is the first
slice's state to the fixed-point bound); ``1e-12`` of the span where the same operations are repeated on the same
inputs, as in the driver tests.
"""
from types import SimpleNamespace

import numpy as np
import pytest

import test_TokaMaker_kinetic_series_driver as SD
import test_TokaMaker_kinetic_series_pressure_factor as PF
import test_TokaMaker_kinetic_series_standing_corrections as ST
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState

NEW_A = (0.006, 0.004, -0.009)


def _other_lag():
    """A geometry of another shape (q0, hence V' and the rho map) and conductivity than ``SD._lag()``."""
    return SD._lag(q0=1.25, sigma_scale=0.8)


def _trial_series(monkeypatch, sawtooth, lag, trials):
    """Two identical slices on ``lag`` (same geometry and Ip) from a mocked first-slice fit with corrections
    ``ST.AMPS`` whose center is the single-slice closure state; the filter fit at slice 1 evaluates the state, as the
    fit evaluates it (``fit._scaled_state_fn``), at every ``(params, lag)`` of ``trials`` and then returns the first
    fit's parameters on the prediction's geometry.  Returns ``(out, states, cfg, ip, st0)``."""
    q_floor = sawtooth == "q_floor"
    ip = ST.IP_LOW_Q if q_floor else SD.IP0
    cfg = SD._cfg(q_floor=1.0) if q_floor else SD._cfg()
    st0, _, _ = ST._closure(lag, cfg, ip, q_floor=q_floor)
    st0 = CurrentState(st0.rho_faces, st0.psi, st0.psi_boundary, 0.0)
    fm = SD.FakeFM(dict(pred=lag))
    states = []

    def consistent(fm_, kin, src, params, cfg_, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        fm_.n_solves += 1
        return SD._result(lag, state_fn(lag))

    def reconstruct(fm_, kin, src, cfg_, settings, params0=None, initial_profiles=None, label="", state_fn=None,
                    **kw):
        names = [f"a_corr_{k}" for k in range(3)]
        p = dict(a_corr=ST.AMPS)
        if state_fn is None:                                   # the first-slice fit
            st_c = st0
        else:                                                  # the filter fit: its trials, then the first optimum
            for tp, tl in trials:
                states.append(SE._fit._scaled_state_fn(state_fn, tp, fm_.ip_measured)(tl))
            st_c = SE._fit._scaled_state_fn(state_fn, p, fm_.ip_measured)(lag)
        center = dict(res=SD._result(lag, st_c), snap=dict(key="pred"), probe_correction=np.zeros(0))
        return SimpleNamespace(status="converged", theta=np.array(p["a_corr"]), sigma=np.full(3, 0.01), free=names,
                               params=dict(p), chi2={},
                               record=dict(center=center, specs={nm: dict(prior=(0.0, 0.02)) for nm in names},
                                           n_solves=5, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status="converged")))

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    SD._no_core_effect_record(monkeypatch)
    s = SE.SeriesSettings(initial="mse_fit", sawtooth=sawtooth, steady_state_check=False, filter=True,
                          filter_fit=SE._fit.FitSettings(anchor_follow=False))
    out = SE.run_series(fm, SD._slices([0.0, 0.015], [ip, ip]), cfg, s)
    assert out["status"] == "completed", out.get("status")
    return out, states, cfg, ip, st0


@pytest.mark.parametrize("sawtooth", ["q_floor", "off"])
def test_filter_trial_is_the_single_slice_state_on_identical_slices(monkeypatch, sawtooth):
    q_floor = sawtooth == "q_floor"
    lag, other = SD._lag(), _other_lag()
    trials = [(dict(a_corr=ST.AMPS), other), (dict(a_corr=NEW_A), lag), (dict(a_corr=NEW_A, ip_rel=0.003), other)]
    out, states, cfg, ip, st0 = _trial_series(monkeypatch, sawtooth, lag, trials)
    assert len(states) == len(trials)
    span = np.ptp(ST._gf(st0))
    for (p, g), got in zip(trials, states):
        ref, _, _ = ST._closure(g, cfg, ip * (1.0 + p.get("ip_rel", 0.0)), q_floor=q_floor, amps=p["a_corr"])
        np.testing.assert_allclose(ST._gf(got), ST._gf(ref), rtol=0, atol=ST.FIXED_POINT_REL * span)
        assert tuple(got.meta["standing_correction_source"]) == tuple(p["a_corr"])
        if q_floor:      # the standing part is the trial's plain correction response
            part = got.meta["standing_correction_part"]
            want = SE._standing_part0(g, g["jbs"], cfg, p["a_corr"], ip * (1.0 + p.get("ip_rel", 0.0)), ref)
            np.testing.assert_allclose(part[0] - part[1], want[0] - want[1], rtol=0, atol=ST.FIXED_POINT_REL * span)
    # not vacuous: on the other geometry the single-slice state differs measurably from the first slice's
    ref_o, _, _ = ST._closure(other, cfg, ip, q_floor=q_floor)
    assert np.max(np.abs(ST._gf(ref_o) - ST._gf(st0))) > ST.MOVES_REL * span
    # the slice carries the first fit's optimum, which stands still
    np.testing.assert_allclose(ST._gf(SD._state(out["slices"][1]["carried_state"])), ST._gf(st0), rtol=0,
                               atol=ST.FIXED_POINT_REL * span)
    if not q_floor:
        # discrimination: the earlier rule (the interval advanced on the trial's own geometry) is another state
        old = SD._advance(lag, other, st0, 0.0, 0.015, ip, ip, amps=ST.AMPS, cfg=cfg)
        assert np.max(np.abs(ST._gf(old) - ST._gf(states[0]))) > ST.MOVES_REL * span


def test_filter_carries_the_prediction_plus_the_single_slice_change(monkeypatch):
    """The center's geometry differs in shape from the prediction's: the carried state is the prediction's evolved
    state (the interval advanced on the prediction's geometry) plus the single-slice state of the center's amplitudes
    on the center's geometry minus the single-slice state of the prediction's parameters on the prediction's geometry
    (no core treatment: plain steady states), and it is the state the slice scored."""
    out, lags, cfg, seen = SD._filter_setup(monkeypatch, "converged", center_q0=1.4)
    s1 = out["slices"][1]
    assert s1["filter"]["absorbed"] is True
    c0 = SD._state(out["slices"][0]["carried_state"])
    rf = c0.rho_faces
    ip1 = 1.01 * SD.IP0
    ev = SD._advance(lags["pred"], lags["pred"], c0, 0.0, 0.02, SD.IP0, ip1)
    src_c = lags["center"]["jbs"] + SE._standing_source(lags["center"], cfg, ip1, SD.CENTER_A)
    s_c = SE._cm.build_solver(lags["center"], src_c, ip1).steady_state(rf)
    s_p = SE._cm.build_solver(lags["pred"], lags["pred"]["jbs"], ip1).steady_state(rf)
    want = CurrentState(rf, np.asarray(ev.psi) + (np.asarray(s_c.psi) - np.asarray(s_p.psi)),
                        float(ev.psi_boundary) + float(s_c.psi_boundary - s_p.psi_boundary), ev.time)
    got = SD._state(s1["carried_state"])
    span = np.ptp(want.psi)
    assert np.max(np.abs(got.psi - want.psi)) <= 1e-12 * span
    assert abs(got.psi_boundary - want.psi_boundary) <= 1e-12 * span
    assert s1["scored_vs_carried_state"]["max_dpsi_rel"] <= 1e-12 and s1["scored_vs_carried_state"]["same_state"]
    assert s1["filter"]["refit"]["amplitudes_to"] == list(SD.CENTER_A)
    # discrimination: the earlier rule (the interval advanced on the center's geometry plus the plain response of
    # the amplitudes there) is a measurably different state
    old = SD._refit(lags["center"], SD._advance(lags["pred"], lags["center"], c0, 0.0, 0.02, SD.IP0, ip1), cfg, None,
                    ip1, SD.CENTER_A, ip1)
    assert np.max(np.abs((old.psi - old.psi[0]) - (want.psi - want.psi[0]))) > 1e-6 * span


def test_filter_fit_starts_the_pressure_factor_at_the_carried_value(monkeypatch):
    """Default series: each filter fit frees ``s_press`` and is handed the most recent fitted slice's value as its
    start (the first-slice fit's at slice 1, the absorbed filter fit's at slice 2); the prediction uses the same
    value; the filter's prior is the single-slice prior (a start point only)."""
    out, seen = PF._setup(monkeypatch, first_free=True, filter_free=True, hold=None)
    assert out["status"] == "completed"
    f0 = PF._filter_params0(seen)
    assert [p["s_press"] for p in f0] == [PF.S_FIRST, PF.S_FILTER[0]]
    assert [p["s_press"] for p in PF._evolve_params(seen)] == [PF.S_FIRST, PF.S_FILTER[0]]
    assert all("s_press" in free for lab, _, free in seen["fit"] if lab.endswith(":filter"))
    assert SE.SeriesSettings().filter_fit.priors == FIT.FitSettings().priors == {}    # no override: single-slice
    # after prediction slices the carried value is the last fitted one
    out, seen = PF._setup(monkeypatch, first_free=True, filter_free=True, hold=None, times=(0.0, 0.02, 0.04, 0.06),
                          filter_times=(0.06,))
    assert [p["s_press"] for p in PF._filter_params0(seen)] == [PF.S_FIRST]
