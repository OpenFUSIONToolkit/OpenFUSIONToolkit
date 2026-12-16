#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the pressure factor ``s_press`` in a time series, with the equilibrium
solve and the fits replaced (no solver; the mocks of ``test_TokaMaker_kinetic_series_driver.py``).

* Default (:data:`series.PRESSURE_FACTOR_SERIES_RULE`): the first-slice fit and each filter fit use the single-slice
  default free set, so ``s_press`` is fitted on every fitted slice on its own; a filter fit starts ``s_press`` at the
  value carried from the most recent fitted slice (a start point only: its prior's center and width are the
  single-slice ones); a slice with no fit (and the prediction a filter fit starts from) uses the value of the most
  recent fitted slice, the model default before the first; every slice records its value, 1-sigma and which value it
  used; the series result carries the trace over time.
* EXPLICIT OPTION ``pressure_factor_hold=True`` (:data:`series.PRESSURE_FACTOR_HOLD_RULE`), the expected values of
  the tests this file was ported from, with the free sets named:

  - nothing freed: no prediction, filter fit or check is handed an ``s_press`` and the records state the default;
  - a first-slice fit that frees ``s_press`` sets the held value for every later prediction and the starting value
    of every filter fit; a filter fit that frees it sets the value of its own slice only, and the next prediction
    uses the held value again.
"""
from types import SimpleNamespace

import numpy as np
import pytest

import test_TokaMaker_kinetic_coordinates as GEO
import test_TokaMaker_kinetic_series_driver as SD
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE

IP0 = GEO.IP
S_FIRST = 1.07          # the first-slice fit's pressure factor (mock)
S_FILTER = (1.12, 0.96)  # the filter fits' values at slices 1 and 2 (mock)


def _result(lag, state, params):
    res = SD._result(lag, state)
    res.assembly["params"] = CM.full_params(params)
    res.assembly["pressure_factor"] = CM.pressure_factor_record(CM.full_params(params)["s_press"])
    return res


def _setup(monkeypatch, first_free, filter_free, filt=True, hold=True, times=(0.0, 0.02, 0.04), filter_times=None,
           initial="mse_fit"):
    lags = dict(pred=SD._lag(), center=SD._lag(sigma_scale=1.3))
    fm = SD.FakeFM(lags)
    st0 = SD._steady(lags["pred"], IP0)
    seen = dict(solve=[], fit=[], fit_settings=[])

    def consistent(fm_, kin, src, params, cfg, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        fm_.n_solves += 1
        seen["solve"].append((label, dict(params or {})))
        lag = fm_.lags[fm_.key]
        if state_fn is None:
            return _result(lag, st0, params or {})
        state_fn(lag)
        return _result(lag, state_fn(lag), params or {})

    calls = {"filter": 0}

    def reconstruct(fm_, kin, src, cfg, settings, params0=None, start=None, label="", state_fn=None, **kw):
        seen["fit"].append((label, dict(params0 or {}), tuple(settings.free)))
        seen["fit_settings"].append((label, settings))
        names = [f"a_corr_{k}" for k in range(3)]
        free_press = "s_press" in settings.free
        if label.endswith(":filter"):
            k = calls["filter"]
            calls["filter"] += 1
            s_val = S_FILTER[k] if free_press else float((params0 or {}).get("s_press", 1.0))
            p = dict(params0 or {}, a_corr=(0.0, 0.0, 0.0))
            if free_press:
                p["s_press"] = s_val
            lag_c = lags["center"]
            st_c = SE._fit._scaled_state_fn(state_fn, p, fm_.ip_measured)(lag_c)
            res = _result(lag_c, st_c, p)
            snap = dict(key="center")
        else:
            p = dict(params0 or {}, a_corr=(0.0, 0.0, 0.0))
            if free_press:
                p["s_press"] = S_FIRST
            res = _result(lags["pred"], st0, p)
            snap = dict(key="pred")
        if free_press:
            names = names + ["s_press"]
        theta = np.array([0.0, 0.0, 0.0] + ([p["s_press"]] if free_press else []))
        sigma = np.full(theta.size, 0.02)
        center = dict(res=res, snap=snap, probe_correction=np.zeros(0))
        return SimpleNamespace(status="converged", theta=theta, sigma=sigma, free=names, params=dict(p), chi2={},
                               record=dict(center=center, specs={n: dict(prior=(0.0, 0.02)) for n in names},
                                           n_solves=3, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status="converged")))

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    SD._no_core_effect_record(monkeypatch)
    free0 = ("a_corr", "s_press") if first_free else ("a_corr",)
    freef = ("a_corr", "s_press") if filter_free else ("a_corr",)
    if hold is None:       # the series defaults: both fits with the single-slice default free set, no hold
        st = SE.SeriesSettings(initial=initial, sawtooth="off", filter=filt, filter_times=filter_times,
                               initial_fit=FIT.FitSettings(anchor_follow=False),
                               filter_fit=FIT.FitSettings(anchor_follow=False), anchor_follow_total=None)
        assert "s_press" in st.initial_fit.free and "s_press" in st.filter_fit.free
        assert st.pressure_factor_hold is False
    else:
        st = SE.SeriesSettings(initial="mse_fit", sawtooth="off", filter=filt, pressure_factor_hold=hold,
                               initial_fit=FIT.FitSettings(free=free0, anchor_follow=False),
                               filter_fit=FIT.FitSettings(free=freef, anchor_follow=False), anchor_follow_total=None)
    out = SE.run_series(fm, SD._slices(list(times), [IP0 * (1.0 + 0.01 * k) for k in range(len(times))]),
                        SD._cfg(), st)
    return out, seen


def _evolve_params(seen):
    return [p for lab, p in seen["solve"] if lab.endswith(":evolve")]


def _filter_params0(seen):
    return [p for lab, p, _ in seen["fit"] if lab.endswith(":filter")]


def test_held_series_that_frees_no_pressure_factor_states_none_to_the_solver(monkeypatch):
    out, seen = _setup(monkeypatch, first_free=False, filter_free=False)
    assert out["status"] == "completed"
    ev, f0 = _evolve_params(seen), _filter_params0(seen)
    assert len(ev) == 2 and len(f0) == 2
    assert all("s_press" not in p for p in ev + f0)            # exactly the parameters handed over before
    ps = out["pressure_factor_series"]
    assert ps["rule"] == SE.PRESSURE_FACTOR_HOLD_RULE and ps["hold"] is True
    assert ps["free_in_first_slice_fit"] is False and ps["free_in_filter_fit"] is False
    assert ps["held_value"] == 1.0 and ps["held_fit_sigma"] is None
    for r in out["slices"]:
        assert r["pressure_factor"]["value"] == 1.0 and r["pressure_factor"]["applied"] is False
        c = r["pressure_factor_carry"]
        assert c["held_value"] == 1.0 and c["set_by_this_slice_fit"] is False and c["value_used"] == 1.0
        assert "filter_value" not in c


def test_first_slice_value_is_held_for_predictions_filter_starts_and_records(monkeypatch):
    out, seen = _setup(monkeypatch, first_free=True, filter_free=False)
    assert out["status"] == "completed"
    ps = out["pressure_factor_series"]
    assert ps["free_in_first_slice_fit"] is True and ps["held_value"] == S_FIRST and ps["held_fit_sigma"] == 0.02
    assert out["slices"][0]["pressure_factor"]["value"] == S_FIRST
    assert out["slices"][0]["pressure_factor_carry"]["set_by_this_slice_fit"] is True
    ev, f0 = _evolve_params(seen), _filter_params0(seen)
    assert [p["s_press"] for p in ev] == [S_FIRST, S_FIRST]
    assert [p["s_press"] for p in f0] == [S_FIRST, S_FIRST]     # fixed at the held value in a filter not freeing it
    for r in out["slices"][1:]:
        assert r["pressure_factor"]["value"] == S_FIRST
        c = r["pressure_factor_carry"]
        assert c["held_value"] == S_FIRST and c["set_by_this_slice_fit"] is False and c["value_used"] == S_FIRST


def test_held_value_reaches_prediction_slices_without_a_filter(monkeypatch):
    out, seen = _setup(monkeypatch, first_free=True, filter_free=False, filt=False)
    assert out["status"] == "completed"
    assert out["pressure_factor_series"]["free_in_filter_fit"] is False
    assert [p["s_press"] for p in _evolve_params(seen)] == [S_FIRST, S_FIRST]
    assert not _filter_params0(seen)
    assert [r["pressure_factor"]["value"] for r in out["slices"]] == [S_FIRST] * 3


@pytest.mark.parametrize("first_free", [False, True])
def test_filter_value_applies_to_its_slice_only(monkeypatch, first_free):
    out, seen = _setup(monkeypatch, first_free=first_free, filter_free=True)
    assert out["status"] == "completed"
    held = S_FIRST if first_free else 1.0
    assert out["pressure_factor_series"]["free_in_filter_fit"] is True
    assert out["pressure_factor_series"]["held_value"] == held
    ev, f0 = _evolve_params(seen), _filter_params0(seen)
    # every prediction uses the held value, also the one after an absorbed filter fit with another value
    assert [p.get("s_press") for p in ev] == ([S_FIRST, S_FIRST] if first_free else [None, None])
    assert [p.get("s_press") for p in f0] == ([S_FIRST, S_FIRST] if first_free else [None, None])
    for k, r in enumerate(out["slices"][1:]):
        c = r["pressure_factor_carry"]
        assert r["filter"]["absorbed"] is True
        assert r["pressure_factor"]["value"] == S_FILTER[k] == c["value_used"]
        assert c["set_by_this_slice_fit"] is True and c["filter_value"] == S_FILTER[k]
        assert c["filter_fit_sigma"] == 0.02 and c["filter_absorbed"] is True and c["held_value"] == held


def test_default_series_fits_the_pressure_factor_on_every_fitted_slice(monkeypatch):
    """The series defaults: every fit frees ``s_press``; each filter fit starts ``s_press`` at the value carried from
    the most recent fitted slice (the filter fits' starting parameters carry that value), under the single-slice
    prior; the evolved prediction each filter fit starts from uses the same value (the rule for slices with no
    fit); each slice's scored equilibrium uses its own fitted value, recorded with its 1-sigma and as ``fitted``, and
    the trace reads them over time."""
    out, seen = _setup(monkeypatch, first_free=True, filter_free=True, hold=None)
    assert out["status"] == "completed"
    ps = out["pressure_factor_series"]
    assert ps["rule"] == SE.PRESSURE_FACTOR_SERIES_RULE and ps["hold"] is False and ps["held_value"] is None
    assert ps["free_in_first_slice_fit"] is True and ps["free_in_filter_fit"] is True
    assert all("s_press" in free for _, _, free in seen["fit"])
    ev, f0 = _evolve_params(seen), _filter_params0(seen)
    assert len(ev) == 2 and len(f0) == 2
    assert [p["s_press"] for p in f0] == [S_FIRST, S_FILTER[0]]   # filter fits start at the carried value
    # a start point only: the filter fits' priors are the single-slice ones (center and width not overridden)
    assert all(st.priors == FIT.FitSettings().priors for lab, st in seen["fit_settings"] if lab.endswith(":filter"))
    assert [p["s_press"] for p in ev] == [S_FIRST, S_FILTER[0]]    # predictions: the most recent fitted value
    vals = [S_FIRST] + list(S_FILTER)
    assert [r["pressure_factor_source"] for r in out["slices"]] == [dict(kind="fitted", value=v) for v in vals]
    for r, v in zip(out["slices"], vals):
        assert r["pressure_factor"]["value"] == v
        p = r["pressure_factor_fit"]
        assert p["fitted"] is True and p["value"] == v and p["fit_value"] == v and p["sigma"] == 0.02
    assert out["pressure_factor_trace"] == [dict(time=t, value=v, sigma=0.02, fitted=True)
                                            for t, v in zip((0.0, 0.02, 0.04), vals)]


def test_default_series_without_a_filter_predicts_with_the_first_fit_value(monkeypatch):
    """No filter: only the first slice is fitted; the predictions use its value (carried from slice 0), and their
    records say the value was not fitted there and where it came from."""
    out, seen = _setup(monkeypatch, first_free=True, filter_free=True, filt=False, hold=None)
    assert out["status"] == "completed"
    assert [p["s_press"] for p in _evolve_params(seen)] == [S_FIRST, S_FIRST]
    assert [r["pressure_factor"]["value"] for r in out["slices"]] == [S_FIRST] * 3
    assert [t["fitted"] for t in out["pressure_factor_trace"]] == [True, False, False]
    assert [t["sigma"] for t in out["pressure_factor_trace"]] == [0.02, None, None]
    carried = dict(kind="carried", value=S_FIRST, from_slice=0, from_time=0.0, carried_value=S_FIRST)
    assert [r["pressure_factor_source"] for r in out["slices"]] == [dict(kind="fitted", value=S_FIRST), carried,
                                                                    carried]


def test_fit_predict_predict_fit(monkeypatch):
    """fit, predict, predict, fit (filter at the last slice only): the two prediction slices carry the first fit's
    value exactly; the second fit frees s_press and starts it at the carried value (its starting parameters carry the
    first fit's value) under the single-slice prior (not centered on the carried value), and the evolved prediction it
    starts from uses the same carried value; the records say fitted / carried from slice 0 / carried from slice 0 /
    fitted."""
    times = (0.0, 0.02, 0.04, 0.06)
    out, seen = _setup(monkeypatch, first_free=True, filter_free=True, hold=None, times=times, filter_times=(0.06,))
    assert out["status"] == "completed"
    ev, f0 = _evolve_params(seen), _filter_params0(seen)
    assert [p["s_press"] for p in ev] == [S_FIRST, S_FIRST, S_FIRST]
    assert len(f0) == 1 and f0[0]["s_press"] == S_FIRST
    assert all(st.priors == FIT.FitSettings().priors for lab, st in seen["fit_settings"] if lab.endswith(":filter"))
    filt = out["slices"][3]["filter"]
    assert "s_press" in filt["free"] and filt["prior"]["s_press"] == (0.0, 0.02)      # the mock's prior table
    assert [r["pressure_factor"]["value"] for r in out["slices"]] == [S_FIRST, S_FIRST, S_FIRST, S_FILTER[0]]
    carried = dict(kind="carried", value=S_FIRST, from_slice=0, from_time=0.0, carried_value=S_FIRST)
    assert [r["pressure_factor_source"] for r in out["slices"]] == [
        dict(kind="fitted", value=S_FIRST), carried, carried, dict(kind="fitted", value=S_FILTER[0])]
    assert [r["filter"] is None for r in out["slices"][1:]] == [True, True, False]


def test_nothing_carried_before_the_first_fitted_slice(monkeypatch):
    """A relaxed start (no first-slice fit) with the filter at the last slice only: the slices before the first
    fitted slice use the model default (no s_press stated) and say so (``default``); the filter fit then fits it."""
    times = (0.0, 0.02, 0.04)
    out, seen = _setup(monkeypatch, first_free=True, filter_free=True, hold=None, times=times, filter_times=(0.04,),
                       initial="relaxed")
    assert out["status"] == "completed"
    assert all("s_press" not in p for p in _evolve_params(seen) + _filter_params0(seen))
    src = [r["pressure_factor_source"] for r in out["slices"]]
    assert src == [dict(kind="default", value=1.0), dict(kind="default", value=1.0),
                   dict(kind="fitted", value=S_FILTER[0])]


def test_held_option_overrides_the_carry(monkeypatch):
    """With pressure_factor_hold the held value wins: predictions use it, an absorbed filter value is not carried,
    and the records say ``held`` for every slice not fitted there."""
    out, seen = _setup(monkeypatch, first_free=True, filter_free=False, hold=True)
    assert out["status"] == "completed"
    assert [p["s_press"] for p in _evolve_params(seen)] == [S_FIRST] * 2
    assert [r["pressure_factor_source"]["kind"] for r in out["slices"]] == ["fitted", "held", "held"]
    out, seen = _setup(monkeypatch, first_free=True, filter_free=True, hold=True)
    assert [p["s_press"] for p in _evolve_params(seen)] == [S_FIRST] * 2       # S_FILTER[0] not carried
    assert [r["pressure_factor_source"]["kind"] for r in out["slices"]] == ["fitted"] * 3
