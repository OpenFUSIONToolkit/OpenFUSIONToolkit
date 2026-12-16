#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the first slice's corrections as a standing source of a series
(``SeriesSettings.first_slice_corrections="standing_source"``, the default) against the old rule
(``"start_state_only"``).

Synthetic geometry and the mocked series of ``test_TokaMaker_kinetic_series_driver.py`` (no solver).  Checked:

* under the q floor (the floor acting), the single-slice closure state (floored model state plus the corrections'
  plain steady response) is a fixed point of :func:`series.advance_q_floor` with the standing source and the carried
  standing part, over 4 intervals of 15 ms at 1 ms and 15 ms steps; the old rule and a standing source WITHOUT the
  split (its response added after the floor) both move it;
* with no core treatment, the steady state with the corrections among the sources is a fixed point of the plain
  advance with the standing source;
* a mocked series of identical slices from a fitted first slice stands still under the default (q floor and off) and
  drifts under ``"start_state_only"``; its records state the standing amplitudes; the assembly books the standing
  source as correction, not as ohmic;
* the four sign combinations of the plasma current and the vacuum toroidal field give the same carried states;
* the filter fit's refit of the standing corrections is the first fit's model: on identical slices, a refit that
  returns the first slice's amplitudes leaves the state where it stands, and a refit to other amplitudes and another
  Ip target gives exactly the single-slice closure state of those amplitudes at that Ip, from which the series stands
  still again (q floor and off); ``start_state_only`` is refused with the filter.

Bound: ``FIXED_POINT_REL = 1e-9`` of the span of the gauge-free flux, the bound this suite already uses for the floored
steady state as a fixed point of a step (``test_TokaMaker_kinetic_series_q_floor.py``); what is compared is
round-off.  ``MOVES_REL = 1e-6`` of the span: the discrimination level of the driver tests (a state that differs by
more than this is a different state).
"""
from types import SimpleNamespace

import numpy as np
import pytest

import test_TokaMaker_kinetic_q_floor_continuous as QC
import test_TokaMaker_kinetic_series_driver as SD
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import orientation as OR
from OpenFUSIONToolkit.TokaMaker.kinetic import sawtooth as SAW
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState

FIXED_POINT_REL = 1e-9
MOVES_REL = 1e-6
AMPS = (0.0124, -0.0045, -0.0063)        # the size of a first-slice fit's corrections (fractions of Ip)
IP_LOW_Q = QC.IP_LOW_Q


def _gf(st):
    return np.asarray(st.psi, float) - float(st.psi_boundary)


def _closure(lag, cfg, ip, q_floor=True, amps=AMPS):
    """The single-slice closure state of ``current_model.assemble`` with corrections ``AMPS``: with the floor, the
    floored model steady state plus the corrections' plain steady response (and the standing part it carries);
    without, the steady state with the corrections among the sources."""
    rf = CurrentState.uniform_faces(cfg.n_cells)
    jni = lag["jbs"]
    stand = SE._standing_source(lag, cfg, ip, amps)
    st_c = CM.build_solver(lag, jni + stand, ip).steady_state(rf)
    if not q_floor:
        return CurrentState(rf, st_c.psi, st_c.psi_boundary, 0.0), stand, None
    sol_m = CM.build_solver(lag, jni, ip)
    st_m = sol_m.steady_state(rf)
    st_f, rec, _ = SAW.resistive_floor_steady(sol_m, rf, cfg.q_floor)
    assert rec["acted"]
    st = CurrentState(rf, st_c.psi + (st_f.psi - st_m.psi), st_c.psi_boundary + (st_f.psi_boundary - st_m.psi_boundary),
                      0.0)
    part = SE._standing_part0(lag, jni, cfg, amps, ip, st)
    return CurrentState(rf, st.psi, st.psi_boundary, 0.0, dict(standing_correction_part=part)), stand, st_f


def _intervals(lag, st, stand, ip, dt, rule, q_floor=True, n=4, dt_int=0.015):
    s = SE.SeriesSettings()
    jni = lag["jbs"]
    acted = []
    for k in range(n):
        ta, tb = k * dt_int, (k + 1) * dt_int
        st = CurrentState(st.rho_faces, st.psi, st.psi_boundary, ta, dict(st.meta or {}))
        if not q_floor:
            js = jni + stand if rule == "standing" else jni
            st = SE.advance_plain(SE.interval_solver(lag, lag, js, js, ta, tb, ip, ip)[0], st, tb, s, dt)[0]
            continue
        sol = SE.interval_solver(lag, lag, jni, jni, ta, tb, ip, ip)[0]
        sol_x = SE.interval_solver(lag, lag, jni + stand, jni + stand, ta, tb, ip, ip)[0]
        if rule == "standing":
            st, core = SE.advance_q_floor(sol, st, tb, s, dt, 1.0, sol_standing=sol_x)
        elif rule == "added_after_floor":          # a standing source with no split: its response after the floor
            fl, core = SE.advance_q_floor(sol, st, tb, s, dt, 1.0)
            e_x, e_m = sol_x.advance(st, tb, dt=dt), sol.advance(st, tb, dt=dt)
            st = CurrentState(fl.rho_faces, fl.psi + (e_x.psi - e_m.psi),
                              fl.psi_boundary + (e_x.psi_boundary - e_m.psi_boundary), fl.time, dict(fl.meta))
        else:                                      # the old rule: no source after the first slice
            st, core = SE.advance_q_floor(sol, st, tb, s, dt, 1.0)
        acted.append(core["n_steps_floor_acted"])
    return st, acted


@pytest.mark.parametrize("dt", [1e-3, 1.5e-2])
def test_closure_state_is_a_fixed_point_under_the_q_floor_with_the_standing_source(dt):
    lag = SD._lag()
    cfg = SD._cfg(q_floor=1.0)
    st0, stand, st_f = _closure(lag, cfg, IP_LOW_Q)
    span = np.ptp(_gf(st0))
    # the corrections' part is not negligible, and the floor acts on every interval
    assert np.max(np.abs(_gf(st0) - _gf(st_f))) > 1e-3 * span
    end, acted = _intervals(lag, st0, stand, IP_LOW_Q, dt, "standing")
    assert all(a > 0 for a in acted), acted
    np.testing.assert_allclose(_gf(end), _gf(st0), rtol=0, atol=FIXED_POINT_REL * span)
    part0, part1 = st0.meta["standing_correction_part"], end.meta["standing_correction_part"]
    np.testing.assert_allclose(part1[0] - part1[1], part0[0] - part0[1], rtol=0, atol=FIXED_POINT_REL * span)
    for rule in ("old", "added_after_floor"):
        other, _ = _intervals(lag, CurrentState(st0.rho_faces, st0.psi, st0.psi_boundary, 0.0), stand, IP_LOW_Q, dt,
                              rule)
        assert np.max(np.abs(_gf(other) - _gf(st0))) > MOVES_REL * span, rule


@pytest.mark.parametrize("dt", [1e-3, 1.5e-2])
def test_closure_state_is_a_fixed_point_without_core_treatment(dt):
    lag = SD._lag()
    cfg = SD._cfg()
    st0, stand, _ = _closure(lag, cfg, SD.IP0, q_floor=False)
    span = np.ptp(_gf(st0))
    end, _ = _intervals(lag, st0, stand, SD.IP0, dt, "standing", q_floor=False)
    np.testing.assert_allclose(_gf(end), _gf(st0), rtol=0, atol=FIXED_POINT_REL * span)
    old, _ = _intervals(lag, st0, stand, SD.IP0, dt, "old", q_floor=False)
    assert np.max(np.abs(_gf(old) - _gf(st0))) > MOVES_REL * span


def _repeat_series(monkeypatch, sawtooth, rule=None, ip_sign=1.0, f0_sign=1.0, n=4, refit=None):
    """A series of ``n`` identical slices (same geometry and Ip) from a mocked first-slice fit with corrections
    ``AMPS`` whose center is the single-slice closure state; no filter fit, or (``refit = (amps, ip_rel)``) a filter
    fit at every later slice that returns those parameters, its center evaluated as the fit evaluates it
    (``fit._scaled_state_fn`` with the parameters)."""
    lag = SD._lag()
    q_floor = sawtooth == "q_floor"
    ip = IP_LOW_Q if q_floor else SD.IP0
    cfg = SD._cfg(q_floor=1.0) if q_floor else SD._cfg()
    st0, _, _ = _closure(lag, cfg, ip, q_floor=q_floor)
    st0 = CurrentState(st0.rho_faces, st0.psi, st0.psi_boundary, 0.0)      # the assembly's state carries no part
    F0 = f0_sign * abs(SD.GEO.F0)
    fm = SD.FakeFM(dict(pred=lag), F0=F0)
    fm.orientation = OR.Orientation.from_values(ip_sign, F0, source="test stand-in")
    asm_states = []

    def consistent(fm_, kin, src, params, cfg_, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        fm_.n_solves += 1
        st = state_fn(lag)
        asm_states.append(st)
        return SD._result(lag, st)

    def reconstruct(fm_, kin, src, cfg_, settings, params0=None, initial_profiles=None, label="", state_fn=None,
                    **kw):
        names = [f"a_corr_{k}" for k in range(3)]
        if state_fn is None:                                   # the first-slice fit
            p, st_c = dict(a_corr=AMPS), st0
        else:                                                  # a filter fit (refit)
            p = dict(a_corr=refit[0], ip_rel=refit[1])
            names = names + ["ip_rel"]
            st_c = SE._fit._scaled_state_fn(state_fn, p, fm_.ip_measured)(lag)
        center = dict(res=SD._result(lag, st_c), snap=dict(key="pred"), probe_correction=np.zeros(0))
        theta = np.array(list(p["a_corr"]) + ([p["ip_rel"]] if "ip_rel" in p else []))
        return SimpleNamespace(status="converged", theta=theta, sigma=np.full(len(names), 0.01),
                               free=names, params=dict(p), chi2={},
                               record=dict(center=center, specs={nm: dict(prior=(0.0, 0.02)) for nm in names},
                                           n_solves=5, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status="converged")))

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    SD._no_core_effect_record(monkeypatch)
    kw = {} if rule is None else dict(first_slice_corrections=rule)
    s = SE.SeriesSettings(initial="mse_fit", sawtooth=sawtooth, steady_state_check=False, filter=refit is not None,
                          filter_fit=SE._fit.FitSettings(anchor_follow=False), **kw)
    slices = SD._slices(np.arange(n) * 0.015, np.full(n, ip_sign * ip), F0s=[F0] * n)
    out = SE.run_series(fm, slices, cfg, s)
    assert out["status"] == "completed", out.get("status")
    return out, st0, asm_states


@pytest.mark.parametrize("sawtooth", ["q_floor", "off"])
def test_identical_slices_stand_still_with_the_standing_source(monkeypatch, sawtooth):
    out, st0, asm_states = _repeat_series(monkeypatch, sawtooth)
    span = np.ptp(_gf(st0))
    assert out["first_slice_corrections"]["rule"] == "standing_source"
    assert out["first_slice_corrections"]["standing_source"] == list(AMPS)
    assert out["slices"][0]["standing_correction_source"] == list(AMPS)
    for rec in out["slices"][1:]:
        got = SD._state(rec["carried_state"])
        np.testing.assert_allclose(_gf(got), _gf(st0), rtol=0, atol=FIXED_POINT_REL * span)
        assert rec["interval"]["standing_correction_source"] == list(AMPS)
        assert rec["standing_correction_source"] == list(AMPS) and "correction_source" not in rec["interval"]
    # the states handed to the assembly carry the standing amplitudes (booked as correction by assemble)
    assert all(tuple(s_.meta["standing_correction_source"]) == AMPS for s_ in asm_states)
    old, _, _ = _repeat_series(monkeypatch, sawtooth, rule="start_state_only")
    assert old["first_slice_corrections"]["standing_source"] is None
    assert old["slices"][1]["interval"]["standing_correction_source"] is None
    last = SD._state(old["slices"][-1]["carried_state"])
    assert np.max(np.abs(_gf(last) - _gf(st0))) > MOVES_REL * span


@pytest.mark.parametrize("ip_sign,f0_sign", [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)])
def test_standing_source_is_the_same_for_all_four_sign_combinations(monkeypatch, ip_sign, f0_sign):
    ref, _, _ = _repeat_series(monkeypatch, "q_floor", n=3)
    out, _, _ = _repeat_series(monkeypatch, "q_floor", ip_sign=ip_sign, f0_sign=f0_sign, n=3)
    for a, b in zip(ref["slices"][1:], out["slices"][1:]):
        assert a["interval"]["standing_correction_source"] == b["interval"]["standing_correction_source"] == list(AMPS)
        np.testing.assert_array_equal(np.asarray(a["carried_state"]["psi"]), np.asarray(b["carried_state"]["psi"]))


def test_assemble_books_the_standing_source_as_correction_not_ohmic():
    """A supplied series state that carries the standing amplitudes: the correction part of the current split is the
    standing source (the dipoles carry no net current, so the booked profile is checked, not only its net current)."""
    lag = SD._lag()
    lag["phys"]["r_avg"] = np.full_like(lag["phys"]["psi_n"], SD.GEO.R0)        # as the driver test of assemble
    lag["phys"]["inv_r"] = np.full_like(lag["phys"]["psi_n"], 1.0 / SD.GEO.R0)
    lag["dpsi"] = SD.GEO.DPSI
    cfg = SD._cfg()
    ip = SD.IP0
    stand = SE._standing_source(lag, cfg, ip, AMPS)
    rf = CurrentState.uniform_faces(cfg.n_cells)
    st = CM.build_solver(lag, lag["jbs"] + stand, ip).steady_state(rf)
    kin = SimpleNamespace(thermal_pressure_at=lambda psi_n, rho=None: 1.0e4 * (1.0 - np.asarray(psi_n, float)))
    src = SimpleNamespace(jdotb_at=lambda ge, **kw: np.zeros_like(np.asarray(ge, float)),
                          p_fast_at=lambda x, rho=None: np.zeros_like(np.asarray(x, float)))
    sup = CurrentState(rf, st.psi, st.psi_boundary, 0.0, dict(standing_correction_source=AMPS))
    asm = CM.assemble(lag, kin, src, dict(a_corr=AMPS), cfg, ip, state=sup)
    plain = CM.assemble(lag, kin, src, dict(a_corr=(0.0, 0.0, 0.0)), cfg, ip,
                        state=CurrentState(rf, st.psi, st.psi_boundary, 0.0, {}))
    jc = np.asarray(asm["profiles_rho"]["jdotb_correction"])
    jo, jo0 = np.asarray(asm["profiles_rho"]["jdotb_ohmic"]), np.asarray(plain["profiles_rho"]["jdotb_ohmic"])
    jt, jt0 = np.asarray(asm["profiles_rho"]["jdotb"]), np.asarray(plain["profiles_rho"]["jdotb"])
    # the booked correction profile is the standing source, taken out of the ohmic part (the state's own <J.B> is the
    # same except on the outermost cell, whose value the solver takes with the outer layer's sources)
    np.testing.assert_array_equal(jt[:-1], jt0[:-1])
    np.testing.assert_allclose(jo + jc - (jt - jt0), jo0, rtol=0, atol=1e-9 * np.max(np.abs(jo0)))
    assert np.max(np.abs(jc)) > 1e-3 * np.max(np.abs(np.asarray(asm["profiles_rho"]["jdotb"])))
    # without the standing record nothing is booked as correction (the old rule's later slices: all ohmic)
    assert plain["currents_A"]["correction"] == 0.0 and not np.any(plain["profiles_rho"]["jdotb_correction"])
    assert [d.get("kind") for d in asm["corrections"]] == ["standing"] * 3


@pytest.mark.parametrize("sawtooth", ["q_floor", "off"])
def test_refit_on_identical_slices_is_the_first_fits_model(monkeypatch, sawtooth):
    """Identical slices with a filter fit at every later slice.  A refit that returns the first slice's amplitudes (the
    first fit's optimum) leaves the state where it stands.  A refit to other amplitudes and another Ip target gives
    the single-slice closure state of those amplitudes at that Ip (the standing part included) to round-off, and the
    series then stands still there; the amplitudes stand from the refit on."""
    q_floor = sawtooth == "q_floor"
    ip = IP_LOW_Q if q_floor else SD.IP0
    cfg = SD._cfg(q_floor=1.0) if q_floor else SD._cfg()
    lag = SD._lag()
    same, st0, _ = _repeat_series(monkeypatch, sawtooth, refit=(AMPS, 0.0))
    span = np.ptp(_gf(st0))
    for rec in same["slices"][1:]:
        assert rec["filter"]["absorbed"] is True and rec["filter"]["refit"] is None
        np.testing.assert_allclose(_gf(SD._state(rec["carried_state"])), _gf(st0), rtol=0, atol=FIXED_POINT_REL * span)
        assert rec["standing_correction_source"] == list(AMPS)
    new_a, ip_rel = (0.006, 0.004, -0.009), 0.003
    out, _, _ = _repeat_series(monkeypatch, sawtooth, refit=(new_a, ip_rel))
    ip_new = ip * (1.0 + ip_rel)
    ref, _, _ = _closure(lag, cfg, ip_new, q_floor=q_floor, amps=new_a)
    span_n = np.ptp(_gf(ref))
    for k, rec in enumerate(out["slices"][1:], start=1):
        got = SD._state(rec["carried_state"])
        np.testing.assert_allclose(_gf(got), _gf(ref), rtol=0, atol=FIXED_POINT_REL * span_n)
        assert rec["standing_correction_source"] == list(new_a)
        assert rec["interval"]["standing_correction_source"] == list(AMPS if k == 1 else new_a)
        assert rec["ip_carried_A"] == pytest.approx(ip_new, rel=1e-14)
    assert out["slices"][1]["filter"]["refit"]["amplitudes_to"] == list(new_a)
    chg = out["slices"][-1]["standing_correction_change"]["per_function_prior_sigma"]
    np.testing.assert_allclose(chg, [(a - b) / 0.02 for a, b in zip(new_a, AMPS)], rtol=1e-12)
    # discrimination: the closure state of the first amplitudes is measurably different
    assert np.max(np.abs(_gf(ref) - _gf(st0))) > MOVES_REL * span


def test_start_state_only_is_refused_with_the_filter():
    with pytest.raises(ValueError, match="start_state_only"):
        SE.SeriesSettings(filter=True, first_slice_corrections="start_state_only")
