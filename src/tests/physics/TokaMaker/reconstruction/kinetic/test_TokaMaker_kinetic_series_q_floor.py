#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the resistive q floor in a time series (``series.advance_q_floor``) and
the time-dependent region of :class:`sawtooth.ResistiveFloor` (``rho_inv=None``: the region decided per step).

Synthetic geometry of ``test_TokaMaker_kinetic_q_floor_continuous.py`` and the mocked series of
``test_TokaMaker_kinetic_series_driver.py`` (no solver).  Ported with the original bounds and expected values; the
original's comparison forms (``q_floor_form="sharp"``) are not in this build.  Checked:

* the series default: the first slice solved with ``core_relaxation="q_floor"`` and the series' floor, every
  interval floored on every step (20 steps of 1 ms), q raised against the same interval without the floor, and one
  series step equal (bitwise) to one step of the floored solver with the region of the starting state;
* where the floor does not act, the floored series equals the advance with the corrections among the sources (to
  1e-12 of the span), the corrections' response added after the floor;
* the time-dependent region is the single-slice region of the step's sources, whatever the state (branches a and
  b), and the floored steady state is a fixed point of a step (1e-9 of the span);
* the interval solver's geometry cache changes no number (bitwise).
"""
import numpy as np

import test_TokaMaker_kinetic_q_floor_continuous as QC
import test_TokaMaker_kinetic_series_driver as SD
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import sawtooth as SAW
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState

IP_LOW_Q = QC.IP_LOW_Q
GEO = SD.GEO


def test_series_default_floors_every_step_with_the_single_slice_treatment(monkeypatch):
    """The first slice is solved with core_relaxation 'q_floor' and the series' q_floor, and every interval applies
    the resistive floor on every step, the region decided at the start of the step."""
    lag = SD._lag()
    ip = IP_LOW_Q
    fm = SD.FakeFM(dict(pred=lag))
    st0 = SD._steady(lag, ip)
    seen = []

    def consistent(fm_, kin, src, params, cfg, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        seen.append((cfg.core_relaxation, cfg.q_floor, state_fn is None))
        fm_.n_solves += 1
        if state_fn is None:
            return SD._result(lag, st0)
        st = state_fn(lag)
        res = SD._result(lag, st)
        res.assembly["core"] = dict(st.meta["core"])      # what current_model.assemble records for a supplied state
        return res

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    cfg = SD._cfg(q_floor=1.0)
    out = SE.run_series(fm, SD._slices(np.arange(3) * 0.02, np.full(3, ip)), cfg, SE.SeriesSettings(initial="relaxed", filter=False))
    assert out["status"] == "completed" and out["first_slice_core_relaxation"] == "q_floor"
    assert seen[0] == ("q_floor", 1.0, True) and all(s[1] == 1.0 for s in seen)
    # the starting state has q < 1; the floor acts on the steps of the first interval and raises q against the same
    # interval advanced without any core treatment; the slices record it
    sol = CM.build_solver(lag, lag["jbs"], ip)
    assert sol.profiles(st0)["q"][1:-1].min() < 1.0
    isol, _ = SE.interval_solver(lag, lag, lag["jbs"], lag["jbs"], 0.0, 0.02, ip, ip)
    st_in = CurrentState(st0.rho_faces, st0.psi, st0.psi_boundary, 0.0)
    plain = isol.advance(st_in, 0.02, dt=SE.SeriesSettings().dt_max)
    rec1 = out["slices"][1]
    st1 = CurrentState(rec1["carried_state"]["rho_faces"], rec1["carried_state"]["psi"],
                       rec1["carried_state"]["psi_boundary"])
    assert sol.profiles(st1)["q"].min() > sol.profiles(plain)["q"].min()
    for rec in out["slices"][1:]:
        c = rec["core"]
        assert c["core_relaxation"] == "q_floor" and c["q_floor"] == 1.0
        assert c["n_steps"] == 20 and "rho_floor" in c and "rho_floor_crossings" in c and c["dt"] == 1e-3
        assert "core_vs_floor" in rec
    assert rec1["core"]["acted_in_interval"] and rec1["core"]["n_steps_floor_acted"] >= 1
    # one step of the series' advance is one step of the solver with the resistive floor of the starting state
    s = SE.SeriesSettings()
    end, core = SE.advance_q_floor(isol, st_in, 1e-3, s, 1e-3, 1.0)
    ref = SAW.ResistiveFloor(isol, 1.0).with_solver().step(st_in, 1e-3)
    np.testing.assert_array_equal(end.psi, ref.psi)
    k0, r0 = SAW.ResistiveFloor(isol, 1.0).region(st_in)
    assert core["n_steps"] == 1 and core["n_steps_floor_acted"] == 1 and core["rho_floor_last_step"] == r0 and k0 > 0


def test_time_dependent_region_branch_a_is_the_steady_rules_fallback_region():
    """Branch (a) on the plain steady state: the floor is not met on this fixture, so the single-slice region ends at
    the plain state's outermost upward crossing (the steady rule's fallback)."""
    sol = QC._solver(IP_LOW_Q)
    rf = CurrentState.uniform_faces(100)
    st0 = sol.steady_state(rf)
    assert QC._fq(sol, st0)[0] < 1.0
    st, rec, s2 = SAW.resistive_floor_steady(sol, rf, 1.0)
    assert rec["floor_branch"] == "axis" and rec["acted"] and rec["rho_floor_inner"] == 0.0
    mod = SAW.ResistiveFloor(sol, 1.0)
    info = mod.region_info(st0)
    up = [c["rho"] for c in SAW.floor_crossings(rf, QC._fq(sol, st0), 1.0) if c["direction"] == "up"][-1]
    assert info["branch"] == "axis" and info["rho_inner"] == 0.0 and info["rho_inv"] == up
    assert rec["q_floor_met"] is False and info["q_floor_met_steady"] is False    # why rho_inv == up holds here
    assert mod.region(st0) == (info["k"], up) and info["k"] == int(np.count_nonzero(rf[:-1] < up))


def test_time_dependent_region_branch_b_changes_nothing_on_a_step():
    sol = QC._reversed_shear()
    rf = CurrentState.uniform_faces(100)
    st0 = sol.steady_state(rf)
    mod = SAW.ResistiveFloor(sol, 1.0)
    info = mod.region_info(st0)
    assert info["branch"] == "off_axis" and info["k"] == 0 and info["rho_inv"] is None
    ref = sol.step(st0, 1e-3).psi
    np.testing.assert_allclose(mod.with_solver().step(st0, 1e-3).psi, ref, rtol=0, atol=1e-12 * np.ptp(ref))


def test_time_dependent_region_is_the_single_slice_region_of_the_sources():
    """On a diffusion step the region is the single-slice region of the solver's sources at the step's time, whatever
    the state: a floored state whose own q0 is just above the floor and whose minimum is just below it, off axis, and
    the plain state both get the single-slice region; a step with it is a step with that region fixed."""
    sol = QC._solver(QC.IP_MET)
    rf = CurrentState.uniform_faces(100)
    st_ss, rec, _ = SAW.resistive_floor_steady(sol, rf, 1.0)
    assert rec["floor_branch"] == "axis" and rec["acted"]
    r = rec["rho_floor"] - 0.5 * (rf[1] - rf[0])        # half a cell short of the radius that meets the floor
    st = SAW.ResistiveFloor(sol, 1.0, rho_inv=r, rho_faces=rf).with_solver().steady_state(rf)
    q = QC._fq(sol, st)
    assert q[0] >= 1.0 > q.min() and int(np.argmin(q)) > 0
    st0 = sol.steady_state(rf)
    for s_ in (st, st0, st_ss):
        mod = SAW.ResistiveFloor(sol, 1.0)
        info = mod.region_info(s_)
        assert info["branch"] == "axis" and info["rho_inner"] == 0.0 and info["rho_inv"] == rec["rho_floor"]
        assert info["k"] == rec["n_cells_flattened"] and info["q_axis_model_steady"] == rec["q_axis_before"]
        fixed = SAW.ResistiveFloor(sol, 1.0, rho_inv=rec["rho_floor"], rho_faces=rf).with_solver().step(s_, 1e-3)
        np.testing.assert_array_equal(mod.with_solver().step(s_, 1e-3).psi, fixed.psi)
    assert SAW.ResistiveFloor(sol, 1.0).region_info(st)["state_branch"] == "off_axis"
    assert SAW.ResistiveFloor(sol, 1.0).region_info(st0)["state_branch"] == "axis"
    # the floored steady state is a fixed point of the time-dependent rule: a step from it leaves it in place
    st1 = SAW.ResistiveFloor(sol, 1.0).with_solver().step(st_ss, 1e-3)
    np.testing.assert_allclose(st1.psi - st1.psi_boundary, st_ss.psi - st_ss.psi_boundary, rtol=0,
                               atol=1e-9 * np.ptp(st_ss.psi))


def test_time_dependent_geometry_is_evaluated_once_per_time_and_the_reuse_changes_no_number():
    """Every coefficient from an interval solver that reuses its evaluated geometry is bitwise the coefficient of a
    solver that has never seen that time."""
    lag0, lag1 = SD._lag(q0=1.1), SD._lag(q0=1.4)
    args = (lag0, lag1, lag0["jbs"] + 1.0, 2.0 * lag1["jbs"] + 1.0, 0.0, 0.05, IP_LOW_Q, 1.1 * IP_LOW_Q)
    sol = SE.interval_solver(*args)[0]
    rf = CurrentState.uniform_faces(100)
    times = (0.0, 0.0125, 0.05, 0.0125, 0.0, 0.03, 0.0125)
    for t in times:
        c = sol.coefficients(t, rf)
        ref = SE.interval_solver(*args)[0].coefficients(t, rf)
        for name in ("k_f", "F_f", "m_c", "s_c", "w_c", "sigma_c", "jni_c"):
            np.testing.assert_array_equal(getattr(c, name), getattr(ref, name))
        assert (c.w_b, c.bc_value, c.layer_A, c.layer_B, c.F_lcfs) == (ref.w_b, ref.bc_value, ref.layer_A,
                                                                       ref.layer_B, ref.F_lcfs)
    assert len(sol._time_cache) == len(set(times))
    assert not np.array_equal(sol.coefficients(0.0, rf).k_f, sol.coefficients(0.05, rf).k_f)
    _, rec, _ = SAW.resistive_floor_steady(sol, rf, 1.0, t=0.0125)
    _, rec2, _ = SAW.resistive_floor_steady(SE.interval_solver(*args)[0], rf, 1.0, t=0.0125)
    assert rec["rho_floor"] == rec2["rho_floor"] and rec["q_axis_after"] == rec2["q_axis_after"]
