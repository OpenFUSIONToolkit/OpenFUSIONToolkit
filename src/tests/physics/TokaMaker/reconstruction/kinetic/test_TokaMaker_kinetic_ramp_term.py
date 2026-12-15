#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: the OPTIONAL ramp-up current term of the kinetic current model (``current_model.ramp_term``,
parameter ``s_ramp``) and its fit settings (``fit.FitSettings.ramp_rule``), with no solver: the analytic
separatrix-like geometry of ``test_TokaMaker_kinetic_current_model_corrections`` and the package's steady diffusion
solver.

* Absent (the default) or ``s_ramp = 0``: the assembly is bit-identical to the default; ``s_ramp = 0`` only adds the
  record.
* The term carries zero net current on the solver's own quadrature (to round-off): Ip and the loop voltage do not
  change.
* The small-s limit: ``(f_s - 1) / s`` tends to the slow-ramp correction ``g``, ``(k g')' = a``, ``g`` computed here
  by direct quadrature of the geometry and conductivity (independent of the solver's discretization); the difference is
  second order in the cell width (measured 8.0e-5 of max |g| at 100 cells, 2.0e-5 at 200).
* A ramp-up (s > 0) moves current outward and raises the model q on axis; a ramp-down the opposite.
* Fit side: the settings' checks and records, the lagged rate, and the front end's d|Ip|/dt from the EFIT run's
  measured Ip, the same for either sign of Ip.  The "auto" rule: test_TokaMaker_kinetic_ramp_auto.
"""
import numpy as np
import pytest
from scipy.integrate import cumulative_trapezoid

import test_TokaMaker_kinetic_current_model_corrections as T
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState
from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import MU0

RELAX = ("none", "q_floor")


def _cfg(relax, n_cells=100):
    return CM.CurrentModelSettings(r0=T.GEO.R0, core_relaxation=relax, n_cells=n_cells)


def test_absent_or_zero_ramp_is_the_default_to_the_bit():
    lag, kin, src = T._fixture_inputs()
    assert "s_ramp" not in CM.full_params({}) and CM.ramp_rate(CM.full_params({})) is None
    for relax in RELAX:
        cfg = _cfg(relax)
        a0 = CM.assemble(lag, kin, src, {}, cfg, T.IP0)
        az = CM.assemble(lag, kin, src, dict(s_ramp=0.0), cfg, T.IP0)
        for k in ("jphi", "jphi_cmp", "p", "x"):
            assert np.array_equal(a0[k], az[k]), (relax, k)
        assert np.array_equal(a0["q_model"]["q"], az["q_model"]["q"])
        assert np.array_equal(a0["profiles_rho"]["jdotb"], az["profiles_rho"]["jdotb"])
        assert a0["currents_A"] == az["currents_A"] and a0["v_loop"] == az["v_loop"]
        assert "ramp" not in a0 and "ramp" in az and az["ramp"]["s_ramp"] == 0.0
        assert "ramp" not in az["currents_A"]
        assert az["ramp"]["current_moved_over_ip"] == 0.0 and az["ramp"]["tau_1_s"] > 0.0


@pytest.mark.parametrize("relax", RELAX)
@pytest.mark.parametrize("s", (0.3, 1.0, -0.3))
def test_ramp_term_carries_zero_net_current(relax, s):
    lag, kin, src = T._fixture_inputs()
    cfg = _cfg(relax)
    a0 = CM.assemble(lag, kin, src, {}, cfg, T.IP0)
    a = CM.assemble(lag, kin, src, dict(s_ramp=s), cfg, T.IP0)
    r = a["ramp"]
    assert r["current_moved_over_ip"] > 0.01
    assert abs(r["net_current_over_moved"]) <= 1e-12
    # independently, on the solver's own cell quadrature from the record's cell values
    rf = CurrentState.uniform_faces(cfg.n_cells)
    rc = 0.5 * (rf[1:] + rf[:-1])
    gc = lag["geom"].evaluate(rc, ["dvol_drho", "fpol"])
    w = gc["dvol_drho"] / (2.0 * np.pi * gc["fpol"] ** 2) * np.diff(rf)
    jr = np.asarray(a["profiles_rho"]["jdotb_ramp"], float)
    assert abs(float(np.sum(w * jr))) <= 1e-12 * float(np.sum(w * np.abs(jr)))
    assert abs(a["current_sum_A"] / a0["current_sum_A"] - 1.0) <= 1e-12
    assert abs(a["v_loop"] / a0["v_loop"] - 1.0) <= 1e-10
    assert abs(a["fractions"]["ramp"]) <= 1e-12


def test_small_s_limit_is_the_analytic_slow_ramp_correction():
    lag, _, _ = T._fixture_inputs()
    sol = CM.build_solver(lag, lag["jbs"], T.IP0)
    geo = lag["geom"]
    r = np.linspace(0.0, 1.0, 40001)
    gv = geo.evaluate(r[1:], ["dvol_drho", "avg_grad_rho2_r2", "fpol", "avg_inv_r2"])
    sig = np.asarray(sol.sigma_fn(0.0, r[1:]), float)
    a = np.concatenate(([0.0], gv["dvol_drho"] * gv["avg_inv_r2"] * sig / (2.0 * np.pi * gv["fpol"])))
    k = np.concatenate(([1.0], gv["dvol_drho"] * gv["avg_grad_rho2_r2"] / (2.0 * np.pi * MU0 * gv["fpol"])))
    gp = cumulative_trapezoid(a, r, initial=0.0) / k            # k g' = int_0^rho a
    gp[0] = 0.0
    g = cumulative_trapezoid(gp, r, initial=0.0)
    err = {}
    for n in (100, 200):
        rf = CurrentState.uniform_faces(n)
        rc = 0.5 * (rf[1:] + rf[:-1])
        c = sol.coefficients(0.0, rf)
        s = 1e-7
        gd = (CM.ramp_profile(c.k_f, c.m_c, rc, s) - 1.0) / s
        ga = np.interp(rc, r, g) - np.interp(rc[0], r, g)
        err[n] = float(np.max(np.abs(gd - ga)) / np.max(np.abs(ga)))
        assert np.array_equal(CM.ramp_profile(c.k_f, c.m_c, rc, 0.0), np.ones(n))
    assert err[100] <= 2e-4, err
    assert err[100] / err[200] >= 3.5, err          # second order in the cell width


@pytest.mark.parametrize("relax", RELAX)
def test_ramp_up_moves_current_outward_and_raises_axis_q(relax):
    lag, kin, src = T._fixture_inputs()
    cfg = _cfg(relax)
    a0 = CM.assemble(lag, kin, src, {}, cfg, T.IP0)
    up = CM.assemble(lag, kin, src, dict(s_ramp=0.3), cfg, T.IP0)
    dn = CM.assemble(lag, kin, src, dict(s_ramp=-0.3), cfg, T.IP0)
    q0, qu, qd = (float(x["q_model"]["q"][0]) for x in (a0, up, dn))
    assert qd < q0 < qu
    fu = np.asarray(up["ramp"]["profile"]["f_over_mean"], float)
    fd = np.asarray(dn["ramp"]["profile"]["f_over_mean"], float)
    assert np.all(np.diff(fu) > 0.0) and np.all(np.diff(fd) < 0.0)
    assert up["ramp"]["f_over_mean_axis"] < 1.0 < up["ramp"]["f_over_mean_rho_0p9"]
    assert up["ramp"]["a_corr_equivalent"]["a_corr"][0] < 0.0 < dn["ramp"]["a_corr_equivalent"]["a_corr"][0]
    assert up["ramp"]["s_tau_1"] == pytest.approx(0.3 * up["ramp"]["tau_1_s"])
    # too fast a decay reverses the edge loop voltage: refused
    with pytest.raises(CM.ModelFailure, match="not positive"):
        CM.assemble(lag, kin, src, dict(s_ramp=-5.0 / up["ramp"]["tau_1_s"]), cfg, T.IP0)


def test_ramp_term_where_the_floor_acts_uses_the_floored_conductivity():
    """At 2.2 Ip the q floor acts on this geometry: the term is made with the floored conductivity (the model's own
    ohmic current), carries zero net current, is added after the floor (s = 0 identical), and raises q0 above the
    floor."""
    lag, kin, src = T._fixture_inputs()
    cfg = _cfg("q_floor")
    ip = 2.2 * T.IP0
    a0 = CM.assemble(lag, kin, src, {}, cfg, ip)
    assert a0["core"]["acted"]
    az = CM.assemble(lag, kin, src, dict(s_ramp=0.0), cfg, ip)
    assert np.array_equal(a0["jphi"], az["jphi"]) and np.array_equal(a0["q_model"]["q"], az["q_model"]["q"])
    a = CM.assemble(lag, kin, src, dict(s_ramp=0.5), cfg, ip)
    r = a["ramp"]
    assert "floored" in r["frame"] and abs(r["net_current_over_moved"]) <= 1e-12
    rf = CurrentState.uniform_faces(cfg.n_cells)
    rc = 0.5 * (rf[1:] + rf[:-1])
    gc = lag["geom"].evaluate(rc, ["fpol", "avg_inv_r2"])
    sig = np.asarray(a0["profiles_rho"]["conductivity"], float)          # the floored model's own
    fr = np.asarray(r["profile"]["f_over_mean"], float)
    expect = sig * r["v_loop_model"] * gc["fpol"] * gc["avg_inv_r2"] / (2.0 * np.pi) * (fr - 1.0)
    np.testing.assert_allclose(a["profiles_rho"]["jdotb_ramp"], expect, rtol=1e-12, atol=1e-12 * np.max(np.abs(expect)))
    assert float(a["q_model"]["q"][0]) > float(a0["q_model"]["q"][0])


# ---------------------------------------------------------------- fit settings and helpers
_MEAS = dict(dip_dt_A_per_s=6.0e5, t_s=0.46)


def test_fit_settings_ramp_rule_checks_and_records():
    d0 = FIT.FitSettings().as_dict()
    # the rule is stated also under the default "auto"; the measure is not
    assert [k for k in d0 if k.startswith("ramp_")] == ["ramp_rule"] and d0["ramp_rule"] == "auto"
    assert FIT.FitSettings().ramp_rule == "auto" and FIT.RAMP_RULES == ("auto", "off", "held")
    for bad in ("on", "", None, "free"):
        with pytest.raises(ValueError, match="ramp_rule"):
            FIT.FitSettings(ramp_rule=bad)
    with pytest.raises(ValueError, match="dip_dt_A_per_s"):
        FIT.FitSettings(ramp_rule="held", ramp_measure=dict(dip_dt_A_per_s=float("inf")))
    h = FIT.FitSettings(ramp_rule="held", ramp_measure=dict(_MEAS)).as_dict()
    assert h["ramp_rule"] == "held" and h["ramp_measure"]["dip_dt_A_per_s"] == 6.0e5
    # "auto" (the default) and "off": the settings record is that of the tree before the option plus the rule
    for rule in ("auto", "off"):
        assert FIT.FitSettings(ramp_rule=rule, ramp_measure=dict(_MEAS)).as_dict() == dict(d0, ramp_rule=rule)
    assert "s_ramp_log" not in FIT.PARAMETERS


def test_settings_record_states_the_ramp_rule_under_every_rule():
    '''The settings record states the ramp rule explicitly under every rule, the default "auto" included; the
    measure only under "held".'''
    for rule in FIT.RAMP_RULES:
        d = FIT.FitSettings(ramp_rule=rule, ramp_measure=dict(_MEAS)).as_dict()
        assert d["ramp_rule"] == rule
        assert ("ramp_measure" in d) == (rule == "held")
    assert FIT.FitSettings().as_dict()["ramp_rule"] == "auto"


def test_lagged_rate():
    # a ramp at a constant rate for much longer than tau: the lagged rate is the instantaneous one
    ts = np.linspace(0.0, 3.0, 301)
    ip = 1e5 + 4e5 * ts
    s_lag, cov, n = FIT.ramp_lagged_rate(dict(t_s=ts, ip_abs_A=ip), 3.0, 0.2, 8e5)
    assert n == 301 and cov == pytest.approx(1.0, abs=1e-6) and s_lag == pytest.approx(0.5, rel=1e-6)
    # the ramp ended one tau before the slice: e^-1 of it remains
    ip2 = np.minimum(1e5 + 4e5 * ts, 1e5 + 4e5 * 2.8)
    s2, _, _ = FIT.ramp_lagged_rate(dict(t_s=ts, ip_abs_A=ip2), 3.0, 0.2, 8e5)
    assert s2 == pytest.approx(0.5 * np.exp(-1.0), rel=1e-6)
    # samples after the slice are not used
    s3, _, n3 = FIT.ramp_lagged_rate(dict(t_s=ts, ip_abs_A=ip), 1.5, 0.2, 8e5)
    assert n3 == 151 and s3 == pytest.approx(0.5, rel=1e-3)


def _shot(sign):
    t_ms = np.array([400.0, 420.0, 440.0, 460.0, 480.0, 500.0])
    ip = sign * (3e5 + 1.2e6 * (t_ms - 400.0) * 1e-3 + 2e5 * ((t_ms - 400.0) * 1e-3) ** 2)
    mt = dict(kind="node", status="fetched", data=t_ms, units="", tree="EFIT02", item="magnetics", expression="MTIME")
    pl = dict(kind="node", status="fetched", data=ip, units="A", tree="EFIT02", item="magnetics",
              expression="PLASMA", data_sha256="0" * 64)
    return dict(efit=dict(EFIT02=dict(measurements=dict(MTIME=mt, PLASMA=pl)))), t_ms, np.abs(ip)


def test_front_end_ramp_rate_from_the_measured_ip_either_sign():
    from OpenFUSIONToolkit.machines.d3d.fit_inputs import ip_ramp_measure
    out = []
    for sign in (1.0, -1.0):
        data, t_ms, aip = _shot(sign)
        m = ip_ramp_measure(data, 0.46, source="EFIT02")
        assert m["dip_dt_A_per_s"] == pytest.approx((aip[4] - aip[2]) / 0.04, rel=1e-12)
        assert m["dip_dt_A_per_s"] > 0.0 and m["record"]["window_s"] == pytest.approx([0.44, 0.48])
        assert m["history"]["t_s"] == pytest.approx([0.40, 0.42, 0.44, 0.46])
        FIT.FitSettings(ramp_rule="held", ramp_measure=m)
        out.append(m["dip_dt_A_per_s"])
    assert out[0] == out[1]
    data, _, _ = _shot(1.0)
    for t in (0.40, 0.50):
        with pytest.raises(ValueError, match="both sides"):
            ip_ramp_measure(data, t, source="EFIT02")
    with pytest.raises(ValueError, match="not a stored"):
        ip_ramp_measure(data, 0.45, source="EFIT02")
