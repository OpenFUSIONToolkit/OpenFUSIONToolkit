#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""``OpenFUSIONToolkit.TokaMaker.kinetic.fit`` machinery on a mocked forward model (no OFT).

The forward model is replaced by a linear one, ``r(theta) = A (theta - theta_true) + b``, so the
MAP point and the Laplace covariance are known in closed form; failure injection checks that a
failed trial is a rejected step, never an accepted state.  The live-solver closure test is
``test_TokaMaker_kinetic_closure_default.py``.
"""
import dataclasses
import math
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet

#: The mocked model is linear in one scalar parameter, ``s_bs``; the fits free it with the corrections.
SAW_FREE = ("s_bs", "a_corr")
#: The specification the mocked fits give that parameter (:func:`_scalar_spec`): a prior N(ln 7.68, 1), bounds
#: ln(1e-2)..ln(1e4), a first step of 0.1 and a step cap of 0.5 -- the mocked linear model is built around them.
SCALAR_SPEC = dict(prior=(math.log(-math.log1p(-0.999 * 0.37) / 0.060), 1.0), bounds=(math.log(1e-2), math.log(1e4)),
                   step0=0.1, unit="1", note="the mocked model's scalar parameter")
SCALAR_MAX_STEP = 0.5


@pytest.fixture(autouse=True)
def _scalar_spec(monkeypatch):
    """Every fit in this module sees ``s_bs`` with :data:`SCALAR_SPEC` and the step cap :data:`SCALAR_MAX_STEP`."""
    monkeypatch.setitem(FIT.PARAMETERS, "s_bs", dict(SCALAR_SPEC))
    real = FIT.reconstruct

    def reconstruct(fm, kin, src, cfg, settings=None, *a, **k):
        st = settings or FIT.FitSettings()
        st = dataclasses.replace(st, max_step=dict(st.max_step, s_bs=SCALAR_MAX_STEP))
        return real(fm, kin, src, cfg, st, *a, **k)

    monkeypatch.setattr(FIT, "reconstruct", reconstruct)
A = np.array([[2.0], [-1.0], [0.5], [3.0]])
B = np.array([0.3, -0.2, 0.1, 0.05])
TRUE = 2.0


def _fs(**kw):
    """Fit settings for the tests of the fit machinery: the moving anchor target (``FitSettings.anchor_follow``, on by
    default) is named off, since these tests are not about it.  The anchor-target tests below name their own."""
    return FIT.FitSettings(anchor_follow=False, **kw)


class FakeFM:
    def __init__(self):
        self.theta_state = None
        self.n_solves = 0
        self.probe_correction = np.zeros(0)
        self.gs = None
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


def _install(monkeypatch, fm, fail_calls=(), fail_trials=()):
    """``fail_calls``: consistent-solve call numbers that fail; ``fail_trials``: LM trial numbers
    (1-based, counting only solves labeled as trials) that fail."""
    calls = {"consistent": 0, "trial": 0}

    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        calls["consistent"] += 1
        fm_.n_solves += 3
        ok = calls["consistent"] not in fail_calls
        if ":trial" in label:
            calls["trial"] += 1
            ok = ok and calls["trial"] not in fail_trials
        if ok:
            fm_.theta_state = params["s_bs"]
        solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged" if ok else "failed",
                                record={"policy": {"verification": {"verdict": "PASS"}}})
        return CM.ConsistentResult(ok, "consistent" if ok else "solve_failed", 3,
                                   {"fractions": {}} if ok else None, {"lag": True}, solve,
                                   {"passes": [], "reason": None if ok else "injected"}, 0.01)

    def lagged(fm_, lag, kin, src, params, cfg, ip=None, start=None, label=""):
        fm_.n_solves += 1
        fm_.theta_state = params["s_bs"]
        return SimpleNamespace(converged=True, status="converged"), {}, "converged"

    def residual_vector(fm_, ms, groups, settings, roles):
        r = A[:, 0] * (fm_.theta_state - TRUE) + B
        return r, [("flux_loop", s) for s in "abcd"], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT._cm, "lagged_solve", lagged)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    monkeypatch.setattr(FIT, "score", lambda *a, **k: SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(FIT, "chi2_under_sigma_convention", lambda tab: {"total": (0.0, 0, 0.0)})
    monkeypatch.setattr(FIT, "constraints_table", lambda *a, **k: {})
    return calls


def _expected(prior_sigma):
    mu = FIT.PARAMETERS["s_bs"]["prior"][0]
    Ja = np.vstack((A, [[1.0 / prior_sigma]]))
    ra0 = np.concatenate((B - A[:, 0] * TRUE, [-mu / prior_sigma]))       # r = Ja theta + ra0
    th = -np.linalg.lstsq(Ja, ra0, rcond=None)[0]
    cov = np.linalg.inv(Ja.T @ Ja)
    return th, cov


def _kin():
    return SimpleNamespace(source="toy"), SimpleNamespace(source="toy", convention={})


def test_lm_reaches_the_linear_map_point_and_laplace_covariance(monkeypatch):
    fm = FakeFM()
    _install(monkeypatch, fm)
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    out = FIT.reconstruct(fm, kin, src, cfg, _fs(free=SAW_FREE), params0=dict(s_bs=0.5))
    th, cov = _expected(FIT.PARAMETERS["s_bs"]["prior"][1])
    assert out.status == "converged", out.status
    # forward differences of a linear model are exact, and the stopping tests are made on the
    # UNDAMPED Gauss-Newton step at a fresh center: the MAP point is reached to round-off
    assert abs(out.theta[0] - th[0]) < 1e-6
    assert out.covariance[0, 0] == pytest.approx(cov[0, 0], rel=1e-9)
    assert out.sigma[0] == pytest.approx(np.sqrt(cov[0, 0]), rel=1e-9)
    assert out.record["n_solves"] == fm.n_solves


def test_failed_trial_is_a_rejected_step(monkeypatch):
    fm = FakeFM()
    calls = _install(monkeypatch, fm, fail_trials=(1,))      # the first LM trial fails
    kin, src = _kin()
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                          _fs(free=SAW_FREE),
                          params0=dict(s_bs=0.5))
    trials = out.record["iterations"][0]["trials"]
    assert trials[0]["status"] == "solve_failed" and trials[0]["chi2"] is None
    assert trials[1]["status"] == "consistent"
    # damping raised after the failure: x10 for the rejection, then x10 twice more without a solve because
    # the capped step did not change with lambda (deterministic on this problem: exactly x1000)
    assert trials[0]["capped"]
    assert trials[1]["lam"] == pytest.approx(1000.0 * trials[0]["lam"], rel=1e-12)
    th, cov = _expected(FIT.PARAMETERS["s_bs"]["prior"][1])
    assert abs(out.theta[0] - th[0]) < 1e-6
    assert calls["consistent"] >= 3


def test_failed_center_and_too_many_failures(monkeypatch):
    fm = FakeFM()
    _install(monkeypatch, fm, fail_calls=(1,))
    kin, src = _kin()
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                          _fs(free=SAW_FREE),
                          params0=dict(s_bs=0.5))
    assert out.status == "failed_initial_consistency" and np.all(np.isnan(out.sigma))
    fm = FakeFM()
    _install(monkeypatch, fm, fail_trials=(1, 2, 3, 4))
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                          _fs(free=SAW_FREE),
                          params0=dict(s_bs=0.5))
    assert out.status == "failed_trials"
    assert out.theta[0] == 0.5            # never moved: no failed trial was accepted


def test_failed_trials_with_a_failed_covariance_jacobian_say_so(monkeypatch):
    """Lagged step columns, every trial failing, and the consistent columns of the covariance Jacobian failing too:
    the status says the final Jacobian is missing, as on every other path."""
    fm = FakeFM()
    _install(monkeypatch, fm, fail_trials=(1, 2, 3, 4))
    real = FIT._consistent

    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None, **kw):
        if ":cov:col" in label:
            fm_.n_solves += 1
            return CM.ConsistentResult(False, "solve_failed", 1, None, None, SimpleNamespace(stats={}),
                                       {"passes": [], "reason": "injected"}, 0.01)
        return real(fm_, kin, src, params, cfg, start, label, initial_profiles)

    monkeypatch.setattr(FIT, "_consistent", consistent)
    kin, src = _kin()
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0), _fs(free=SAW_FREE, jacobian_steps="lagged"),
                          params0=dict(s_bs=0.5))
    assert out.status == "failed_trials" and np.all(np.isnan(out.sigma))
    assert out.record["covariance_jacobian_failed"] is True


def test_settings_record_is_complete(monkeypatch):
    fm = FakeFM()
    _install(monkeypatch, fm)
    kin, src = _kin()
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                          _fs(free=SAW_FREE),
                          params0=dict(s_bs=0.5))
    rec = out.record
    for key in ("free", "specs", "settings", "model_settings", "fit_groups", "excluded_groups", "iterations",
                "forward", "n_solves", "wall_s", "status", "final_jacobian", "center0", "constraints",
                "chi2_detail", "kinetics_source", "sources_source", "sources_convention"):
        assert key in rec, key
    for key in ("max_iter", "lm_lambda0", "chi2_rel_tol", "grad_tol_chi2", "step_tol_sigma", "step_noise_factor",
                "noise_factor", "lm_lambda_max", "fit_groups", "free", "priors", "bounds"):
        assert key in rec["settings"], key
    spec = rec["specs"]["s_bs"]
    assert spec["prior"] == FIT.PARAMETERS["s_bs"]["prior"] and len(spec["bounds"]) == 2
    for key in ("pass_tol", "max_passes", "core_relaxation", "q_floor", "pass_acceleration",
                "knots"):
        assert key in rec["model_settings"], key
    # MSE that is not declared E_r-corrected never enters the fit
    ms = MeasurementSet("toy", 0, 0, {"mse": ConstraintGroup("mse", ["m"], [0.1], [0.01], [True],
                                                              meta={"er_corrected": False})})
    use, why = FIT.fit_groups(ms, FIT.FitSettings())
    assert use == [] and "E_r" in why["mse"]


def test_stopping_summary_records_which_test_fired(monkeypatch):
    fm = FakeFM()
    _install(monkeypatch, fm)
    kin, src = _kin()
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                          _fs(free=SAW_FREE),
                          params0=dict(s_bs=0.5))
    sm = out.record["stopping_summary"]
    assert out.status == "converged" and sm["test"] == "a"
    assert sm["grad_floor"] == FIT.FitSettings().grad_tol_chi2 and sm["grad_floor_noise_scaled"] is False
    assert sm["final_gn_step"]["taken"] and sm["final_gn_step"]["kept_with_chi2_increase"] is False
    # test (b) through its noise-scaled branch: GN step 0.2 sigma (test (a) fails), decrement 0.04, floor
    # max(0.01, 0.05) = 0.05 set by the noise
    st = FIT.FitSettings()
    r = FIT.stopping_tests(np.array([[1.0]]), np.array([-0.2]), st, 0.05, [])
    assert r["converged"] and r["test"] == "b" and r["grad_floor"] == 0.05 and r["grad_floor_noise_scaled"] is True
    r0 = FIT.stopping_tests(np.array([[1.0]]), np.array([-0.2]), st, 0.0, [])
    assert not r0["converged"] and r0["test"] is None and r0["grad_floor_noise_scaled"] is False
    # a final Gauss-Newton step kept although chi^2 rose (within the noise) is stated with the increase
    log = [dict(final_gn_step=dict(accepted=True, status="consistent", chi2_change=0.003))]
    s2 = FIT.stopping_summary("converged", r, log)
    assert s2["test"] == "b" and s2["final_gn_step"]["kept_with_chi2_increase"] is True
    assert s2["final_gn_step"]["chi2_increase"] == pytest.approx(0.003)
    s3 = FIT.stopping_summary("stalled_no_significant_descent", r0, [dict()])
    assert s3["test"] is None and s3["final_gn_step"] == dict(taken=False)


def test_parameter_expansion_and_unknown():
    assert FIT._expand(("s_bs", "a_corr")) == ["s_bs", "a_corr_0", "a_corr_1", "a_corr_2"]
    with pytest.raises(ValueError):
        FIT._expand(("nope",))
    p = FIT._to_params([1.0, 0.01], ["s_bs", "a_corr_1"], {})
    assert p["s_bs"] == 1.0 and p["a_corr"] == (0.0, 0.01, 0.0)


def test_one_correction_amplitude_held_while_the_others_are_free(monkeypatch):
    """``free`` may name single amplitudes: ``a_corr_0`` not named is held at its starting value (``params0``) in every
    solve and in the result, gets no prior row and no column; the default expansion is unchanged; a twice-named or
    unknown amplitude is refused."""
    assert FIT._expand(("a_corr_1", "a_corr_2", "s_press")) == ["a_corr_1", "a_corr_2", "s_press"]
    assert FIT._expand(FIT.FitSettings().free) == ["a_corr_0", "a_corr_1", "a_corr_2", "s_press"]
    for bad in (("a_corr", "a_corr_0"), ("a_corr_1", "a_corr_1")):
        with pytest.raises(ValueError, match="named twice"):
            FIT._expand(bad)
    with pytest.raises(ValueError, match="unknown parameter"):
        FIT._expand(("a_corr_3",))
    fm = FakeFM()
    _install(monkeypatch, fm)
    seen = []
    inner = FIT._consistent

    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        seen.append(tuple(params["a_corr"]))
        return inner(fm_, kin, src, params, cfg, start, label, initial_profiles)

    monkeypatch.setattr(FIT, "_consistent", consistent)
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    held = 0.03
    out = FIT.reconstruct(fm, kin, src, cfg, _fs(free=("s_bs", "a_corr_1", "a_corr_2")),
                          params0=dict(s_bs=0.5, a_corr=(held, 0.0, 0.0)))
    assert out.status == "converged", out.status
    assert list(out.free) == ["s_bs", "a_corr_1", "a_corr_2"] and len(out.theta) == 3
    assert out.params["a_corr"][0] == held
    assert seen and all(a[0] == held for a in seen)
    assert "a_corr_0" not in out.record["specs"]
    # the model does not depend on the amplitudes, so s_bs reaches the same MAP point as with all three free
    th, _ = _expected(FIT.PARAMETERS["s_bs"]["prior"][1])
    assert abs(out.theta[0] - th[0]) < 1e-6


def test_default_step_cap_of_the_correction_amplitudes():
    """The default trust cap of one LM step in each correction amplitude is 0.04 of Ip; the other caps are as before,
    and a step larger than the cap is shrunk as a whole to it."""
    st = FIT.FitSettings()
    assert st.max_step["a_corr"] == 0.04
    assert st.max_step == dict(s_pfast=0.1, s_cd=0.1, s_bs=0.2, a_corr=0.04, ip_rel=0.02, s_temp=0.05,
                               s_press=0.05)
    assert st.as_dict()["max_step"]["a_corr"] == 0.04
    cap = np.array([0.04, 0.04])
    delta, capped = FIT.lm_step(np.eye(2), np.array([-0.1, 0.02]), 0.0, cap)
    assert capped and np.allclose(delta, [0.04, -0.008], rtol=0, atol=1e-15)
    delta, capped = FIT.lm_step(np.eye(2), np.array([-0.03, 0.02]), 0.0, cap)
    assert not capped and np.allclose(delta, [0.03, -0.02], rtol=0, atol=1e-15)


def test_convergence_label_separates_stops_resting_on_the_noise():
    """``converged_within_noise``: test (b) held only through its noise-scaled floor, or the final
    Gauss-Newton step was kept with a chi^2 increase; the stopping tests themselves are unchanged."""
    st = FIT.FitSettings()
    # (b) through the noise floor: decrement 0.04 > grad_tol_chi2 0.01, floor max(0.01, 0.05)
    rb = FIT.stopping_tests(np.array([[1.0]]), np.array([-0.2]), st, 0.05, [])
    assert rb["converged"] and rb["test"] == "b"
    assert FIT.convergence_label(rb) == "converged_within_noise"
    # a decrement at or below the fixed floor implies every GN step component <= 0.1 posterior sigma
    # (Cauchy-Schwarz: delta_j^2 / (A^-1)_jj <= delta^T A delta), so test (a) holds first and the stop is plain
    rf = FIT.stopping_tests(np.array([[1.0]]), np.array([-0.09]), st, 0.05, [])
    assert rf["converged"] and rf["test"] == "a"
    assert FIT.convergence_label(rf) == "converged"
    # a record with test (b) and the decrement below the fixed floor (not reachable through stopping_tests,
    # see above) is labeled plain as well
    assert FIT.convergence_label(dict(rb, newton_decrement=0.005)) == "converged"
    # (a), with a final GN step kept downhill / uphill
    ra = FIT.stopping_tests(np.array([[1.0]]), np.array([-0.05]), st, 0.05, [])
    assert FIT.convergence_label(ra, dict(accepted=True, chi2_change=-1e-4)) == "converged"
    assert FIT.convergence_label(ra, dict(accepted=True, chi2_change=+1e-4)) == "converged_within_noise"
    assert FIT.convergence_label(ra, dict(accepted=False, chi2_change=+1.0)) == "converged"
    sm = FIT.stopping_summary("converged_within_noise", rb, [dict()])
    assert sm["within_noise_reasons"] == ["test (b) held only through its noise-scaled floor"]


def _install_lagged_bias(monkeypatch, fm, scale):
    """As :func:`_install`, but a LAGGED solve's residuals respond to theta with ``scale`` times the true
    sensitivity (a lagged column is only an approximation of the consistent one)."""
    calls = _install(monkeypatch, fm)
    lagged_mode = {"on": False}

    def lagged(fm_, lag, kin, src, params, cfg, ip=None, start=None, label=""):
        fm_.n_solves += 1
        fm_.theta_state = params["s_bs"]
        lagged_mode["on"] = True
        return SimpleNamespace(converged=True, status="converged"), {}, "converged"

    base_rv = FIT.residual_vector

    def residual_vector(fm_, ms, groups, settings, roles):
        r, idx, tab = base_rv(fm_, ms, groups, settings, roles)
        if lagged_mode["on"]:
            lagged_mode["on"] = False
            r = B + scale * A[:, 0] * (fm_.theta_state - TRUE)
        return r, idx, tab

    monkeypatch.setattr(FIT._cm, "lagged_solve", lagged)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    return calls


@pytest.mark.parametrize("scale", [1.0, 0.6])
def test_lagged_step_columns_keep_the_convergence_definition(monkeypatch, scale):
    """Lagged columns drive the steps; the stopping tests and the covariance use consistent columns, so
    the fit ends at the same MAP point with the same covariance as the consistent route even when the
    lagged columns are off by 40 %."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    fm0 = FakeFM()
    _install(monkeypatch, fm0)
    ref = FIT.reconstruct(fm0, kin, src, cfg, _fs(free=SAW_FREE, jacobian_steps="consistent"), params0=dict(s_bs=0.5))
    fm = FakeFM()
    _install_lagged_bias(monkeypatch, fm, scale)
    out = FIT.reconstruct(fm, kin, src, cfg, _fs(free=SAW_FREE, jacobian_steps="lagged"),
                          params0=dict(s_bs=0.5))
    th, cov = _expected(FIT.PARAMETERS["s_bs"]["prior"][1])
    assert out.status == ref.status == "converged"
    assert abs(out.theta[0] - th[0]) < 1e-6
    assert out.covariance[0, 0] == pytest.approx(cov[0, 0], rel=1e-9)
    last = out.record["iterations"][-1]
    assert last["stopping_tests"]["converged"] and last["jacobian"]["column_kind"].startswith("consistent")
    assert any("jacobian_lagged" in e for e in out.record["iterations"])
    assert all(t["columns"] in ("lagged", "consistent") for e in out.record["iterations"] for t in e.get("trials", []))
    assert out.record["final_jacobian"]["column_kind"].startswith("consistent")
    with pytest.raises(ValueError):
        FIT.FitSettings(jacobian_steps="bogus")


# ============================================================== plasma current fitted, not pinned
SIG_IP = 0.01          # sigma of the Ip row as a fraction of Ip
Z_IP = 1.7             # the "measured" Ip lies Z_IP sigma above the model's Ip at ip_rel = 0
C_IP = np.array([0.4, -0.3, 0.2, 0.6])     # data-row response to ip_rel (per unit ip_rel / SIG_IP)


class FakeFMIp(FakeFM):
    def __init__(self):
        super().__init__()
        self.ms.groups["ip"] = ConstraintGroup("ip", ["ip"], np.array([1.0]), np.array([SIG_IP]), np.array([True]))
        self.ip_state = 0.0


def _install_ip(monkeypatch, fm):
    _install(monkeypatch, fm)

    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        fm_.n_solves += 3
        fm_.theta_state = params["s_bs"]
        fm_.ip_state = CM.full_params(params)["ip_rel"]
        solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged",
                                record={"policy": {"verification": {"verdict": "PASS"}}})
        return CM.ConsistentResult(True, "consistent", 3, {"fractions": {}}, {"lag": True}, solve,
                                   {"passes": [], "reason": None}, 0.01)

    def residual_vector(fm_, ms, groups, settings, roles):
        x = fm_.ip_state / SIG_IP
        r = A[:, 0] * (fm_.theta_state - TRUE) + B + C_IP * x
        rows, idx = [r], [("flux_loop", s) for s in "abcd"]
        if "ip" in groups:
            rows.append(np.array([x - Z_IP]))
            idx.append(("ip", "ip"))
        return np.concatenate(rows), idx, SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)


def test_ip_target_is_a_fit_parameter_with_its_measurement_row(monkeypatch):
    """The Ip row is the datum of ``ip_rel`` (no prior row); the fit reaches the linear MAP point of the joint
    problem, and ``ip_target='measured'`` keeps the earlier pinned target."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    fm = FakeFMIp()
    _install_ip(monkeypatch, fm)
    out = FIT.reconstruct(fm, kin, src, cfg, _fs(free=("s_bs",)), params0=dict(s_bs=0.5))
    assert out.free == ["s_bs", "ip_rel"] and out.record["ip_target"]["mode"] == "fitted"
    assert out.status == "converged" and out.record["specs"]["ip_rel"]["prior"] == (None, None)
    mu, sp = FIT.PARAMETERS["s_bs"]["prior"]
    # linear model in (theta, x = ip_rel/SIG_IP): rows A theta + C x + (B - A TRUE), x - Z_IP, (theta - mu)/sp
    J = np.vstack((np.column_stack((A[:, 0], C_IP)), [[0.0, 1.0]], [[1.0 / sp, 0.0]]))
    r0 = np.concatenate((B - A[:, 0] * TRUE, [-Z_IP], [-mu / sp]))
    th = -np.linalg.lstsq(J, r0, rcond=None)[0]
    assert out.theta[0] == pytest.approx(th[0], abs=1e-6)
    assert out.theta[1] == pytest.approx(th[1] * SIG_IP, abs=1e-8)
    assert out.chi2["n_params"] == 2
    fm2 = FakeFMIp()
    _install_ip(monkeypatch, fm2)
    pinned = FIT.reconstruct(fm2, kin, src, cfg, _fs(free=("s_bs",), ip_target="measured"),
                             params0=dict(s_bs=0.5))
    assert pinned.free == ["s_bs"] and pinned.record["ip_target"]["mode"] == "measured"
    with pytest.raises(ValueError, match="ip_target"):
        FIT.FitSettings(free=("ip_rel",), ip_target="measured")
    with pytest.raises(ValueError, match="ip_target"):
        FIT.FitSettings(ip_target="pinned")


def test_ip_record_and_target():
    ms = MeasurementSet("toy", 0, 0, {"ip": ConstraintGroup("ip", ["ip"], [1.0e6], [3.0e4], [True])})
    tab = SimpleNamespace(model={"ip": np.array([0.97e6])})
    rec = FIT.ip_record(tab, ms, dict(ip_rel=-0.03), True)
    assert rec["pull_measured_minus_fitted_sigma"] == pytest.approx(1.0, rel=1e-12)
    assert rec["fitted_A"] == 0.97e6 and rec["ip_target_fitted"] and rec["ip_rel"] == -0.03
    assert CM.ip_target(-1.0e6, dict(ip_rel=-0.03)) == pytest.approx(0.97e6, rel=1e-15)
    assert FIT.ip_record(None, MeasurementSet("toy", 0, 0, {}), {}, False)["available"] is False


def test_coil_residual_record_is_a_record_of_the_constrained_coils():
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ResidualTable
    names = ["A", "B", "C", "D"]
    g = ConstraintGroup("pf_current", names, [1.0e5, -2.0e5, 5.0e4, 1.0e3], [1.0e3, 2.0e3, 1.0e3, 1.0e2],
                        [True, True, True, True], geometry={"coil_names": names})
    ms = MeasurementSet("toy", 0, 0, {"pf_current": g})
    tab = ResidualTable(ms, model={"pf_current": np.array([1.0e5 - 3.5e3, -2.0e5 + 2.0e3, 5.0e4, 9.0e3])})
    roles = dict(A="fitted", B="fitted", C="held", D="free")
    rec = FIT.coil_residual_record(tab, ms, roles)
    assert rec["available"] and rec["n"] == 3 and "D" not in rec["residual_sigma"]       # the free coil is left out
    assert rec["residual_sigma"]["A"] == pytest.approx(-3.5) and rec["residual_sigma"]["B"] == pytest.approx(1.0)
    assert rec["max_coil"] == "A" and rec["max_abs_sigma"] == pytest.approx(3.5)
    assert rec["rms_sigma"] == pytest.approx(np.sqrt((3.5 ** 2 + 1.0 + 0.0) / 3.0))
    # the held coil (residual 0 by construction) is counted above and named; the fitted coils alone apart
    assert rec["coils_counted"] == "held and fitted"
    assert rec["fitted"]["n"] == 2 and rec["fitted"]["rms_sigma"] == pytest.approx(np.sqrt((3.5 ** 2 + 1.0) / 2.0))
    assert rec["fitted"]["max_coil"] == "A" and rec["fitted"]["max_abs_sigma"] == pytest.approx(3.5)
    assert rec["flagged"] and [f["coil"] for f in rec["flags"]] == ["A"]
    assert rec["report_level_sigma"] == FIT.COIL_RESIDUAL_REPORT_LEVEL == 3.0
    quiet = FIT.coil_residual_record(ResidualTable(ms, model={"pf_current": np.asarray(g.measured, float)}), ms, roles)
    assert not quiet["flagged"] and quiet["max_abs_sigma"] == 0.0
    assert FIT.coil_residual_record(None, ms, roles)["available"] is False
    assert FIT.coil_residual_record(tab, ms, dict.fromkeys(names, "free"))["available"] is False


def test_noise_is_the_same_measurement_with_lagged_columns(monkeypatch):
    """The noise measurement re-solves the center from a CONSISTENT state in both column modes: here a
    re-solve from a lagged column's state would carry an offset (the mocked lagged state is not a
    consistent one), so the lagged mode would otherwise measure a larger noise."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    out = {}
    for mode in ("consistent", "lagged"):
        fm = FakeFM()
        _install(monkeypatch, fm)

        def consistent(fm_, kin_, src_, params, cfg_, start, label, initial_profiles=None):
            fm_.n_solves += 3
            lagged_start = isinstance(start, dict) and start.get("kind") == "lagged"
            fm_.theta_state = params["s_bs"] + (0.05 if lagged_start else 0.0)
            fm_.kind = "consistent"
            solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged",
                                    record={"policy": {"verification": {"verdict": "PASS"}}})
            return CM.ConsistentResult(True, "consistent", 3, {"fractions": {}}, {"lag": True},
                                       solve, {"passes": [], "reason": None}, 0.01)

        def lagged(fm_, lag, kin_, src_, params, cfg_, ip=None, start=None, label=""):
            fm_.n_solves += 1
            fm_.theta_state = params["s_bs"]
            fm_.kind = "lagged"
            return SimpleNamespace(converged=True, status="converged"), {}, "converged"

        fm.kind = "consistent"
        fm.snapshot = (lambda f=fm: dict(theta=f.theta_state, kind=f.kind))
        monkeypatch.setattr(FIT, "_consistent", consistent)
        monkeypatch.setattr(FIT._cm, "lagged_solve", lagged)
        res = FIT.reconstruct(fm, kin, src, cfg, _fs(free=SAW_FREE, jacobian_steps=mode),
                              params0=dict(s_bs=0.5))
        out[mode] = res.record["noise"]
    assert out["consistent"]["status"] == out["lagged"]["status"] == "ok"
    assert out["lagged"]["chi2"] == out["consistent"]["chi2"] == 0.0
    assert out["lagged"]["norm"] == out["consistent"]["norm"]
    assert "consistent solve" in out["lagged"]["method"]


def test_core_vs_floor_is_a_record_that_cannot_change_a_result(monkeypatch):
    """``record["core_vs_floor"]`` (whether the data pull the core below the q floor) is made once, after the result,
    and nothing reads it: a recorder that returns anything leaves the fit's status, parameters, covariance, chi^2 and
    solve count unchanged; an error in it raises (a defect in record code is not hidden)."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    outs, calls = {}, []
    real = CM.core_vs_floor_record

    def counting(core, cce):
        calls.append(1)
        return real(core, cce)

    def raising(core, cce):
        calls.append(1)
        raise RuntimeError("injected")

    def garbage(core, cce):
        calls.append(1)
        return dict(q_axis_model_minus_floor=-99.0, d_current_inside_core_over_ip=99.0, verdict="below")

    for name, fn in (("real", counting), ("garbage", garbage)):
        fm = FakeFM()
        _install(monkeypatch, fm)
        monkeypatch.setattr(CM, "core_vs_floor_record", fn)
        n0 = len(calls)
        outs[name] = FIT.reconstruct(fm, kin, src, cfg, _fs(free=SAW_FREE),
                                     params0=dict(s_bs=0.5))
        assert len(calls) == n0 + 1                       # made once, at the end
    ref = outs["real"]
    assert ref.record["core_vs_floor"]["note"].startswith("record only")
    assert outs["garbage"].record["core_vs_floor"]["verdict"] == "below"
    fm = FakeFM()
    _install(monkeypatch, fm)
    monkeypatch.setattr(CM, "core_vs_floor_record", raising)
    with pytest.raises(RuntimeError, match="injected"):
        FIT.reconstruct(fm, kin, src, cfg, _fs(free=SAW_FREE), params0=dict(s_bs=0.5))
    for name in ("garbage",):
        o = outs[name]
        assert o.status == ref.status and o.record["n_solves"] == ref.record["n_solves"]
        np.testing.assert_array_equal(o.theta, ref.theta)
        np.testing.assert_array_equal(o.covariance, ref.covariance)
        np.testing.assert_equal(o.chi2, ref.chi2)
        assert o.params == ref.params
    # the record carries the floor and correction quantities as they are, with no threshold or verdict
    core = dict(q_floor=1.0, acted=True, q_floor_met=True, q_axis_model_minus_floor=-0.03, q_min_model_minus_floor=-0.04,
                rho_q_min_model=0.1)
    cce = dict(computed=True, core_rho=0.3, d_current_inside_core_over_ip=0.01, d_q_axis_model=-0.05)
    r = real(core, cce)
    assert r["q_axis_model_minus_floor"] == -0.03 and r["d_current_inside_core_over_ip"] == 0.01
    assert r["d_q_axis_model"] == -0.05 and not any(isinstance(v, bool) and k not in ("floor_acted", "q_floor_met",
                                                                                         "correction_effect_computed")
                                                    for k, v in r.items())


class FakeFMAnchor(FakeFM):
    """The mocked forward model with a movable anchor target: the misfit offset is scaled by ``scale[n_moves]``."""

    def __init__(self, scale):
        super().__init__()
        self.scale = list(scale)
        self.target = 0                      # the number of moves the target now stands at
        self.moves = 0                       # every move_anchor_target call

    def snapshot(self):
        return dict(theta=self.theta_state)

    def anchor_target(self):
        return self.target

    def set_anchor_target(self, target):
        self.target = target

    def move_anchor_target(self, fraction):
        self.target += 1
        self.moves += 1
        return dict(fraction=fraction, move_rms_mm=1.0)


def _install_anchor(monkeypatch, fm, fail_at_target=None):
    calls = _install(monkeypatch, fm)
    consistent = FIT._consistent

    def consistent_t(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        out = consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=initial_profiles)
        if fail_at_target is not None and fm_.target == fail_at_target:
            return CM.ConsistentResult(False, "solve_failed", 3, None, {"lag": True}, out.solve,
                                       {"passes": [], "reason": "injected"}, 0.01)
        return out

    def residual_vector(fm_, ms, groups, settings, roles):
        r = A[:, 0] * (fm_.theta_state - TRUE) + B * fm_.scale[fm_.target]
        return r, [("flux_loop", s) for s in "abcd"], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent_t)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    return calls


#: The keep rule "any_decrease": the mechanics tests of the moving target (moves kept while chi2['data'] falls, put
#: back, capped, deferred) run under it; these fakes carry no hat-matrix trace, under which the default
#: "significance" rule keeps no move (test_default_fit_moves_the_anchor_target).
ANY_DECREASE = dict(anchor_keep_rule="any_decrease")


def _anchor_fit(fm, **kw):
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    kw = {**ANY_DECREASE, **kw}
    return FIT.reconstruct(fm, kin, src, cfg, FIT.FitSettings(free=SAW_FREE, **kw),
                           params0=dict(s_bs=0.5))


def test_anchor_follow_is_on_by_default_and_checked():
    s = FIT.FitSettings()
    assert s.anchor_follow is True and s.anchor_follow_fraction == 1.0 and s.anchor_follow_max_steps == 8
    assert s.as_dict()["anchor_follow"] is True
    for bad in (dict(anchor_follow=1), dict(anchor_follow_fraction=0.0), dict(anchor_follow_fraction=1.5),
                dict(anchor_follow_max_steps=0), dict(anchor_follow_max_steps=2.5)):
        with pytest.raises(ValueError):
            FIT.FitSettings(**bad)


def test_fit_with_anchor_follow_off_never_moves_the_anchor_target(monkeypatch):
    fm = FakeFMAnchor([1.0, 0.5])
    _install_anchor(monkeypatch, fm)
    out = _anchor_fit(fm, anchor_follow=False)
    assert out.status == "converged" and fm.moves == 0 and fm.target == 0
    assert "anchor_follow" not in out.record


def test_default_fit_moves_the_anchor_target(monkeypatch):
    """With the default settings the fit follows under the "significance" keep rule (the model of
    test_significance_rule_keeps_only_moves_above_noise_and_their_freedom): move 1 (fall ~13) is kept, move 2 (fall
    < 1) is not, although it lowers chi^2.  Under "any_decrease" (the second model) the first move lowers the fitted
    chi^2 and is kept, the second raises it and is not."""
    assert FIT.FitSettings().anchor_keep_rule == "significance"
    fm = FakeFMSig([1.0, 0.5, 0.45, 0.44, 0.435])
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm)
    rec = out.record["anchor_follow"]
    assert rec["applied"] and rec["max_steps"] == 8 and rec["fraction"] == 1.0
    assert rec["significance"]["rule_name"] == "significance" and rec["significance"]["t_iso"] == 4.0
    assert [s["kept"] for s in rec["steps"]] == [True, True, False] and fm.target == 1
    assert rec["steps"][2]["alternatives"]["any_decrease"] is True
    assert out.record["settings"]["anchor_keep_rule"] == "significance"
    fm = FakeFMAnchor([1.0, 0.5, 0.7])
    _install_anchor(monkeypatch, fm)
    out = _anchor_fit(fm, anchor_keep_rule="any_decrease")
    rec = out.record["anchor_follow"]
    assert rec["n_moves_kept"] == 1 and fm.moves == 2 and fm.target == 1
    assert [s["kept"] for s in rec["steps"]] == [True, True, False] and "did not fall" in rec["stop"]
    # the record states the settings the caller gave (the moving target and the deferral on), not the internal
    # settings of the fits made between the moves
    assert out.record["settings"]["anchor_follow"] is True
    assert out.record["settings"]["anchor_follow_defer_final_jacobian"] is True
    assert out.record["settings"] == FIT.FitSettings(free=SAW_FREE, **ANY_DECREASE).as_dict() | dict(
        max_step=out.record["settings"]["max_step"])


def test_anchor_follow_keeps_moves_while_the_fitted_chi2_falls(monkeypatch):
    fm = FakeFMAnchor([1.0, 0.5, 0.25, 0.6, 0.1])        # falls twice, then rises: the third move is not kept
    _install_anchor(monkeypatch, fm)
    ref = FakeFMAnchor([0.25])
    _install_anchor(monkeypatch, ref)
    want = _anchor_fit(ref, anchor_follow=False)
    _install_anchor(monkeypatch, fm)
    out = _anchor_fit(fm, anchor_follow=True)
    rec = out.record["anchor_follow"]
    assert rec["applied"] and rec["n_moves_kept"] == 2 and fm.moves == 3
    assert fm.target == 2                                   # the target put back to the last kept move
    assert [s["kept"] for s in rec["steps"]] == [True, True, True, False]
    c = [s["chi2_data"] for s in rec["steps"]]
    assert c[1] < c[0] and c[2] < c[1] and c[3] > c[2]
    assert "did not fall" in rec["stop"]
    # the result is the last kept fit: the fit of the twice-moved target, and the state is its state
    assert out.status == "converged" and out.chi2["data"] == pytest.approx(c[2], rel=1e-12)
    assert out.theta[0] == pytest.approx(want.theta[0], abs=1e-6)
    assert fm.theta_state == pytest.approx(out.theta[0], abs=1e-6)
    assert rec["n_solves_total"] == fm.n_solves


def test_anchor_follow_puts_the_target_back_when_a_refit_fails(monkeypatch):
    fm = FakeFMAnchor([1.0, 0.5, 0.25])
    _install_anchor(monkeypatch, fm, fail_at_target=2)     # every solve on the twice-moved target fails
    out = _anchor_fit(fm, anchor_follow=True)
    rec = out.record["anchor_follow"]
    assert rec["n_moves_kept"] == 1 and fm.target == 1 and out.status == "converged"
    assert rec["steps"][-1]["kept"] is False and "refit" in rec["stop"]


def test_anchor_follow_stops_at_the_cap_and_is_not_applied_in_a_series(monkeypatch):
    fm = FakeFMAnchor([1.0, 0.8, 0.6, 0.4, 0.2])
    _install_anchor(monkeypatch, fm)
    out = _anchor_fit(fm, anchor_follow=True, anchor_follow_max_steps=2)
    assert out.record["anchor_follow"]["n_moves_kept"] == 2 and "cap" in out.record["anchor_follow"]["stop"]
    assert fm.target == 2


def test_anchor_offset_is_carried_onto_another_polygon_by_angle():
    """``ForwardModel.anchor_offset`` / ``apply_anchor_offset`` (no solver): the displacement of a moved target is
    carried onto another slice's reference polygon along the rays from the magnetic axis."""
    from OpenFUSIONToolkit.TokaMaker.kinetic.forward import ForwardModel

    def model(ref):
        fm = ForwardModel.__new__(ForwardModel)
        fm.reference_boundary = ref
        fm._anchor_polygon = ref.copy()
        fm._iso = dict(points=ref[::2].copy(), weight=3.0)
        fm.settings = SimpleNamespace(isoflux_stride=2)
        fm.gs = SimpleNamespace(o_point=(1.72, 0.02))
        return fm

    ax = np.array([1.72, 0.02])
    th = np.linspace(0, 2 * np.pi, 80, endpoint=False)
    ref = np.c_[1.7 + 0.6 * np.cos(th), 1.0 * np.sin(th)]
    fm = model(ref)
    assert fm.anchor_offset() is None                      # nothing moved: nothing to carry
    d = ref - ax
    rr = np.hypot(d[:, 0], d[:, 1])
    dr = -0.02 + 0.01 * np.cos(np.arctan2(d[:, 1], d[:, 0]))
    fm.set_anchor_target(ax + (rr + dr)[:, None] * d / rr[:, None])
    off = fm.anchor_offset()
    assert np.allclose(off["dr"], dr, atol=1e-14)
    assert fm._iso["weight"] == 3.0 and len(fm._iso["points"]) == 40 and np.array_equal(fm.reference_boundary, ref)
    th2 = np.linspace(0.1, 2 * np.pi + 0.1, 61, endpoint=False)
    fm2 = model(np.c_[1.71 + 0.61 * np.cos(th2), 1.02 * np.sin(th2)])
    rec = fm2.apply_anchor_offset(off)
    d2 = fm2.reference_boundary - ax
    t2 = fm2.anchor_target() - ax
    want = -0.02 + 0.01 * np.cos(np.arctan2(d2[:, 1], d2[:, 0]))
    assert np.max(np.abs(np.hypot(t2[:, 0], t2[:, 1]) - np.hypot(d2[:, 0], d2[:, 1]) - want)) < 5e-5
    assert np.allclose(t2[:, 0] * d2[:, 1] - t2[:, 1] * d2[:, 0], 0.0, atol=1e-12)     # on the same rays
    assert rec["carried"] and rec["mean_mm"] == pytest.approx(-20.0, abs=0.5)
    with pytest.raises(ValueError):
        fm2.set_anchor_target(ref)                          # another polygon's shape is refused


# ------------------------------------------------------------------ keep rule of a move (significance, the default)
class FakeFMSig(FakeFMAnchor):
    """The anchor-target mock with geometry: the target is the reference polygon shifted by 1 mm per move (the move
    count is read back from the polygon), the solved boundary lies ``tension0 * rho_t**m`` outside the target after
    m moves, and the coil solve's hat matrix gives the isoflux rows the trace ``t_iso``."""

    def __init__(self, scale, tension0=0.004, rho_t=0.6, t_iso=4.0):
        super().__init__(scale)
        th = np.linspace(0.0, 2 * np.pi, 40, endpoint=False)
        self.reference_boundary = np.c_[1.7 + 0.6 * np.cos(th), 1.0 * np.sin(th)]
        self.reference_points = {}
        self.tension0, self.rho_t, self.t_iso = tension0, rho_t, t_iso

    def _poly(self, m):
        return self.reference_boundary + 1e-3 * m

    def anchor_target(self):
        return self._poly(self.target)

    def set_anchor_target(self, target):
        self.target = int(round((np.asarray(target)[0, 0] - self.reference_boundary[0, 0]) / 1e-3))

    def tension(self, m):
        return self.tension0 * self.rho_t ** m

    def boundary_crossings(self, pts):
        m = int(round((np.asarray(pts)[0, 0] - self.reference_boundary[0, 0]) / 1e-3))
        return np.asarray(pts) + np.array([self.tension(m), 0.0])

    def move_anchor_target(self, fraction):
        rms = fraction * self.tension(self.target)
        self.target += 1
        self.moves += 1
        return dict(fraction=fraction, move_rms_mm=1e3 * rms, move_max_mm=1e3 * rms)

    def inner_dof(self):
        return dict(by_kind=dict(flux_loop=0.0, bpol_probe=0.0, fitted_coil=0.0, isoflux=self.t_iso, vsc_gauge=1.0),
                    n_rows={}, n_unknowns=5, rank=5, condition=1.0, method="mock")

    def inner_dof_data(self, groups):
        return 0.0


def _install_sig(monkeypatch, fm):
    """The anchor mock with 40 data rows: unit noise (a fixed draw, so s2 ~ 1) and a misfit in two rows that the
    moves of the target reduce by ``scale[m]``."""
    calls = _install_anchor(monkeypatch, fm)
    rng = np.random.default_rng(7)
    a, e = rng.normal(size=40), rng.normal(size=40)
    d = np.zeros(40)
    d[:2] = 3.0

    def residual_vector(fm_, ms, groups, settings, roles):
        r = a * (fm_.theta_state - TRUE) + e + d * fm_.scale[fm_.target]
        return r, [("flux_loop", f"c{i}") for i in range(40)], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    return calls


def _steps_diff(a, b, path="", exact=False):
    """The entries in which two records differ, each with its place and both values (empty: the same fit).  Statuses,
    flags, counts, strings and structure are compared exactly; a float is equal to 1e-9 relative (two identical calls
    of a linear-algebra library can differ in the last digit, by where the arrays lie in memory), or exactly with
    ``exact``."""
    if hasattr(a, "tolist") and hasattr(b, "tolist"):
        a, b = a.tolist(), b.tolist()
    if isinstance(a, dict) and isinstance(b, dict):
        if a.keys() != b.keys():
            return ["%s: keys %r != %r" % (path, sorted(a, key=str), sorted(b, key=str))]
        return [d for k in a for d in _steps_diff(a[k], b[k], "%s[%r]" % (path, k), exact)]
    if isinstance(a, (list, tuple)) and isinstance(b, (list, tuple)):
        if len(a) != len(b):
            return ["%s: length %d != %d" % (path, len(a), len(b))]
        return [d for i, (x, y) in enumerate(zip(a, b)) for d in _steps_diff(x, y, "%s[%d]" % (path, i), exact)]
    if isinstance(a, float) and isinstance(b, float):
        same = repr(float(a)) == repr(float(b)) or (not exact and math.isclose(a, b, rel_tol=1e-9, abs_tol=0.0))
        return [] if same else ["%s: %r != %r" % (path, a, b)]
    same = type(a) is type(b) and repr(a) == repr(b)
    return [] if same else ["%s: %s %r != %s %r" % (path, type(a).__name__, a, type(b).__name__, b)]


def _same_steps(a, b):
    return not _steps_diff(a, b)


def _sig_fit(fm, **kw):
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    return FIT.reconstruct(fm, kin, src, cfg, FIT.FitSettings(free=("s_bs",), **kw), params0=dict(s_bs=0.5))


def test_anchor_keep_rule_default_is_checked_and_always_recorded():
    assert FIT.FitSettings().anchor_keep_rule == "significance"
    d = FIT.FitSettings().as_dict()
    assert d["anchor_keep_rule"] == "significance" and d["anchor_keep_alpha"] == 0.05
    old = FIT.FitSettings(anchor_keep_rule="any_decrease").as_dict()
    assert old["anchor_keep_rule"] == "any_decrease" and old["anchor_keep_alpha"] == 0.05
    for bad in (dict(anchor_keep_rule="x"), dict(anchor_keep_alpha=0.0), dict(anchor_keep_alpha=1.0)):
        with pytest.raises(ValueError):
            FIT.FitSettings(**bad)


def test_significance_rule_keeps_only_moves_above_noise_and_their_freedom(monkeypatch):
    """Each move lowers chi2['data'] (any decrease keeps all of them); under the significance rule a move is kept
    only while its fall exceeds s2 x Q(0.95; k) with k = t_iso r (1 - rho): the first move (fall ~13) is kept, the
    second (fall < 1) is not; the kept move's k leaves dof.  The fits of the moving target are returned without their
    final Jacobian (on by default): the noise threshold is still the measured noise (a missing noise would make every
    threshold NaN and keep no move); with that option off the same moves are kept."""
    scale = [1.0, 0.5, 0.45, 0.44, 0.435]
    fm0 = FakeFMSig(scale)
    _install_sig(monkeypatch, fm0)
    any_dec = _sig_fit(fm0, anchor_follow_max_steps=4, anchor_keep_rule="any_decrease")
    assert any_dec.record["anchor_follow"]["n_moves_kept"] == 4
    fm = FakeFMSig(scale)
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm, anchor_follow_max_steps=4, anchor_keep_rule="significance")
    rec = out.record["anchor_follow"]
    st = rec["steps"]
    fmd = FakeFMSig(scale)                                   # the default is the significance rule: the same fit
    _install_sig(monkeypatch, fmd)
    dflt = _sig_fit(fmd, anchor_follow_max_steps=4)
    dst = dflt.record["anchor_follow"]["steps"]
    assert _same_steps(dst, st), _steps_diff(dst, st)
    assert repr(dflt.chi2) == repr(out.chi2), _steps_diff(dflt.chi2, out.chi2, "chi2", exact=True)
    assert rec["final_jacobian_deferred"]["on"] is True
    assert all(np.isfinite(x["noise_threshold"]) and np.isfinite(x["threshold"]) for x in st[1:])
    assert rec["significance"]["t_iso"] == 4.0 and "Q(1 - alpha; k)" in rec["rule"]
    # move 1: rho = 0.6 exactly, r 1 -> 0.6, k = 4 x 1 x 0.4 = 1.6
    assert st[1]["rho"] == pytest.approx(0.6, rel=1e-12) and st[1]["k_eff"] == pytest.approx(1.6, rel=1e-12)
    assert st[1]["tension_before_mm"] == pytest.approx(4.0, rel=1e-12)
    # move 2 is charged from r = 0.6: k = 4 x 0.6 x 0.4
    assert st[2]["r_before"] == pytest.approx(0.6, rel=1e-12) and st[2]["k_eff"] == pytest.approx(0.96, rel=1e-12)
    for x in st[1:]:
        assert x["kept"] == (x["dchi2"] > x["threshold"])
        assert x["threshold"] == pytest.approx(max(x["noise_threshold"], x["s2"] * x["chi2_quantile"]), rel=1e-12)
        assert "aic" in x["alternatives"] and x["alternatives"]["any_decrease"] is True
    assert [x["kept"] for x in st] == [True, True, False] and fm.target == 1
    assert st[1]["dchi2"] > 10.0 and st[2]["dchi2"] < 1.0
    kd = st[1]["k_eff"]
    assert out.chi2["dof_anchor_boundary"] == pytest.approx(kd, rel=1e-12)
    assert out.chi2["dof"] == pytest.approx(out.chi2["dof_before_anchor_boundary"] - kd, rel=1e-12)
    assert out.chi2["chi2_per_dof"] == pytest.approx(out.chi2["data"] / out.chi2["dof"], rel=1e-12)
    assert "do not include the target's dependence" in out.record["covariance_note_anchor"]
    assert st[1]["target_from_reference_max_mm"] == pytest.approx(1e3 * np.hypot(1e-3, 1e-3), rel=1e-9)
    fmo = FakeFMSig(scale)
    _install_sig(monkeypatch, fmo)
    off = _sig_fit(fmo, anchor_follow_max_steps=4, anchor_follow_defer_final_jacobian=False)
    assert [x["kept"] for x in off.record["anchor_follow"]["steps"]] == [True, True, False] and fmo.target == 1


def test_move_diagnostics_are_recorded_per_fit_and_steer_nothing(monkeypatch):
    """``anchor_follow["move_diagnostics"]``: one entry per fit (the first fit and each move tried) with its kept
    flag, solves, wall time and summary; for a move the target before and after it (the mock's polygons, rounded to
    0.01 mm) and no solved points (the mock does not give them).  The steps and the move records are as without it,
    and with the summary replaced by a constant the fit and its steps are the same."""
    scale = [1.0, 0.5, 0.45, 0.44, 0.435]
    fm = FakeFMSig(scale)
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm, anchor_follow_max_steps=4)
    rec = out.record["anchor_follow"]
    st, dg = rec["steps"], rec["move_diagnostics"]
    assert [d["step"] for d in dg] == [x["step"] for x in st] == [0, 1, 2]
    assert [d["kept"] for d in dg] == [x["kept"] for x in st] == [True, True, False]
    assert all("diagnostics" not in x for x in st)
    assert all("solved_boundary_points" not in x["move"] for x in st[1:])
    assert dg[0]["fit_n_solves"] > 0 and all(d["refit_n_solves"] > 0 for d in dg[1:])
    assert dg[0]["fit_n_solves"] + sum(d["refit_n_solves"] for d in dg[1:]) <= rec["n_solves_total"]
    assert all(d["fit_wall_s"] >= 0.0 for d in dg[:1]) and all(d["refit_wall_s"] >= 0.0 for d in dg[1:])
    for k in (1, 2):
        np.testing.assert_allclose(np.array(dg[k]["target_before"]), np.round(fm._poly(k - 1), 5), atol=0.0)
        np.testing.assert_allclose(np.array(dg[k]["target_after"]), np.round(fm._poly(k), 5), atol=0.0)
        assert dg[k]["solved_boundary"] is None
    for d, x in zip(dg, st):
        sm = d["fit_summary"]
        assert sm["status"] == x["status"] and sm["chi2_data"] == x["chi2_data"]
        assert sm["parameters"].keys() == {"s_bs"} and sm["q_psin_0p02"] == 1.0
    fm2 = FakeFMSig(scale)
    _install_sig(monkeypatch, fm2)
    monkeypatch.setattr(FIT, "_fit_summary", lambda fm_, fr_: {})
    off = _sig_fit(fm2, anchor_follow_max_steps=4)
    ost = off.record["anchor_follow"]["steps"]
    assert _same_steps(ost, st), _steps_diff(ost, st)
    assert repr(off.theta) == repr(out.theta), _steps_diff(off.theta, out.theta, "theta", exact=True)
    assert repr(off.chi2) == repr(out.chi2), _steps_diff(off.chi2, out.chi2, "chi2", exact=True)
    assert fm2.target == fm.target


def test_significance_rule_keeps_nothing_without_the_hat_matrix_trace(monkeypatch):
    """No trace of the isoflux rows (a forward model without the coil-solve hat matrix): no move can be charged,
    so none is kept (recorded); the reported dof is unchanged."""
    fm = FakeFMSig([1.0, 0.5, 0.25])
    fm.inner_dof = None
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm, anchor_follow_max_steps=2, anchor_keep_rule="significance")
    rec = out.record["anchor_follow"]
    assert rec["significance"]["t_iso"] is None and rec["n_moves_kept"] == 0 and fm.target == 0
    assert out.chi2["dof_anchor_boundary"] == 0.0


# ------------------------------------------------------------------ geometry of a move (ray by default, or normal)
class FakeFMNormal(FakeFMSig):
    """The significance mock with the "normal" move: its rms move is half the ray mock's (points capped), its
    tension is the ray mock's; the X-point zone and the drop are recorded."""

    def __init__(self, scale, **kw):
        super().__init__(scale, **kw)
        self.calls = []
        self.drops = []

    def move_anchor_target_normal(self, fraction, **kw):
        self.calls.append(kw)
        t = self.tension(self.target)
        self.target += 1
        self.moves += 1
        return dict(fraction=fraction, geometry="normal", move_rms_mm=0.5e3 * fraction * t, move_max_mm=1e3 * t,
                    tension_rms_mm=1e3 * t)

    def anchor_tension_normal(self, window_m, xpoint_points="move", radius_m=0.05):
        return self.tension(self.target), self.tension(self.target)

    def anchor_xpoint_zone(self, radius_m, xs=None, pn=None):
        return np.zeros(len(self.reference_boundary), bool), None, dict(radius_mm=1e3 * radius_m)

    def set_anchor_drop(self, mask):
        self.drops.append(mask)
        return dict(dropped=mask is not None)


def test_the_fit_moves_by_the_chosen_geometry_and_the_keep_rule_is_unchanged(monkeypatch):
    """Under "normal" the loop calls the normal move with the settings, and the significance rule reads the tension
    the move states (not its rms over the fraction): the same moves are kept as with the ray mock of the same
    tension, with the same k and dof; the first move not kept still ends the sequence."""
    scale = [1.0, 0.5, 0.45, 0.44, 0.435]
    fr = FakeFMSig(scale)
    _install_sig(monkeypatch, fr)
    ray = _sig_fit(fr, anchor_follow_max_steps=4)
    fm = FakeFMNormal(scale)
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm, anchor_follow_max_steps=4, anchor_move_geometry="normal", anchor_normal_window_mm=40.0,
                   anchor_move_cap_mm=15.0)
    assert fm.calls[0] == dict(window_m=0.04, cap_factor=3.0, cap_m=0.015, xpoint_points="move", radius_m=0.05)
    a, b = ray.record["anchor_follow"], out.record["anchor_follow"]
    assert [x["kept"] for x in b["steps"]] == [x["kept"] for x in a["steps"]] == [True, True, False]
    for x, y in zip(a["steps"][1:], b["steps"][1:]):
        assert y["tension_before_mm"] == pytest.approx(x["tension_before_mm"], rel=1e-12)
        assert y["k_eff"] == pytest.approx(x["k_eff"], rel=1e-12)
    assert out.chi2["dof"] == pytest.approx(ray.chi2["dof"], rel=1e-12)
    assert b["geometry"]["name"] == "normal" and "geometry" not in a
    assert out.record["settings"]["anchor_move_geometry"] == "normal"
    assert ray.record["settings"]["anchor_move_geometry"] == "ray"
    assert "anchor_xpoint_drop" not in out.record and fm.drops == []


def test_drop_removes_the_rows_before_the_first_fit_and_a_later_fit_gets_them_back(monkeypatch):
    fm = FakeFMNormal([1.0, 0.5, 0.45])
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm, anchor_follow_max_steps=2, anchor_move_geometry="normal", anchor_xpoint_points="drop")
    assert len(fm.drops) == 1 and fm.drops[0] is not None and out.record["anchor_xpoint_drop"]["dropped"]
    assert "the whole fit" in out.record["anchor_xpoint_drop"]["rule"]
    assert fm.calls[0]["xpoint_points"] == "drop"
    fm._anchor_drop = np.zeros(3, bool)                              # left by the fit above (the real model's flag)
    _sig_fit(fm, anchor_follow_max_steps=1, anchor_move_geometry="normal")
    assert fm.drops[-1] is None


def test_the_default_fit_never_calls_the_normal_move(monkeypatch):
    fm = FakeFMNormal([1.0, 0.5, 0.7])
    _install_sig(monkeypatch, fm)
    out = _sig_fit(fm, anchor_follow_max_steps=2)
    assert fm.calls == [] and fm.drops == [] and out.record["anchor_follow"]["n_moves_kept"] >= 1


# ------------------------------------------------------------------ final Jacobian of the returned fit only (option)
def _install_final_fail(monkeypatch, fm, final_fail_targets=()):
    """:func:`_install_anchor` with every column solve of a final Jacobian failing at the given targets."""
    calls = _install_anchor(monkeypatch, fm)
    consistent = FIT._consistent

    def consistent_f(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        out = consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=initial_profiles)
        if ":final:col" in label and fm_.target in final_fail_targets:
            return CM.ConsistentResult(False, "solve_failed", 3, None, {"lag": True}, out.solve,
                                       {"passes": [], "reason": "injected"}, 0.01)
        return out

    monkeypatch.setattr(FIT, "_consistent", consistent_f)
    return calls


def _pair(monkeypatch, scale, final_fail_targets=(), **kw):
    """The same moving-target fit with the option off and on: (result, model) for each."""
    out = []
    for on in (False, True):
        fm = FakeFMAnchor(scale)
        _install_final_fail(monkeypatch, fm, final_fail_targets)
        out.append((_anchor_fit(fm, anchor_follow=True, anchor_follow_defer_final_jacobian=on, **kw), fm))
    return out


def _same_returned_fit(a, b):
    (ra, fa), (rb, fb) = a, b
    assert ra.status == rb.status
    assert ra.params == rb.params and ra.free == rb.free
    assert np.array_equal(ra.theta, rb.theta)
    assert np.array_equal(ra.sigma, rb.sigma, equal_nan=True)
    assert np.array_equal(ra.covariance, rb.covariance, equal_nan=True)
    assert repr(ra.chi2) == repr(rb.chi2)                          # repr: NaN entries compare equal
    assert fa.target == fb.target and fa.theta_state == fb.theta_state
    ka, kb = ra.record["anchor_follow"], rb.record["anchor_follow"]
    assert repr(ka["steps"]) == repr(kb["steps"]) and ka["stop"] == kb["stop"] and ka["n_moves_kept"] == kb["n_moves_kept"]
    assert repr(ra.record["final_jacobian"]) == repr(rb.record["final_jacobian"])
    assert ra.record["n_solves"] == rb.record["n_solves"]          # the returned fit's own solves
    for key in ("stopping_summary", "final_stopping_tests", "iterations", "covariance_column_flags"):
        assert repr(ra.record.get(key)) == repr(rb.record.get(key)), key
    # the recorded settings are the caller's: equal except the deferral option itself
    sa, sb = dict(ra.record["settings"]), dict(rb.record["settings"])
    assert sa.pop("anchor_follow_defer_final_jacobian") != sb.pop("anchor_follow_defer_final_jacobian")
    assert repr(sa) == repr(sb)


def test_deferred_final_jacobian_is_on_by_default_checked_and_recorded():
    s = FIT.FitSettings()
    assert s.anchor_follow_defer_final_jacobian is True
    assert s.as_dict()["anchor_follow_defer_final_jacobian"] is True
    assert FIT.FitSettings(anchor_follow_defer_final_jacobian=False).as_dict()["anchor_follow_defer_final_jacobian"] \
        is False
    with pytest.raises(ValueError):
        FIT.FitSettings(anchor_follow_defer_final_jacobian=1)


@pytest.mark.parametrize("scale,kw", [([1.0, 0.5, 0.25, 0.6, 0.1], {}),            # a move not kept
                                      ([1.0, 0.8, 0.6, 0.4, 0.2], dict(anchor_follow_max_steps=2)),   # the cap
                                      ([1.0, 1.5], {})])                             # the first move not kept
def test_deferred_final_jacobian_returns_the_same_fit_with_fewer_solves(monkeypatch, scale, kw):
    off, on = _pair(monkeypatch, scale, **kw)
    _same_returned_fit(off, on)
    d = on[0].record["anchor_follow"]["final_jacobian_deferred"]
    assert d["on"] and not d["backtracked"] and "final_jacobian_deferred" not in off[0].record["anchor_follow"]
    n_kept = off[0].record["anchor_follow"]["n_moves_kept"]
    assert on[1].n_solves < off[1].n_solves if n_kept else on[1].n_solves <= off[1].n_solves


def test_deferred_final_jacobian_failing_for_the_returned_fit_gives_the_default_answer(monkeypatch):
    """The returned fit's final Jacobian fails: by default that move is not kept, and so it is with the option (the
    fit before it is completed and returned in its place)."""
    off, on = _pair(monkeypatch, [1.0, 0.5, 0.25, 0.6], final_fail_targets=(2,))
    assert off[0].record["anchor_follow"]["n_moves_kept"] == 1 and off[1].target == 1
    assert "converged_no_final_jacobian" in off[0].record["anchor_follow"]["stop"]
    _same_returned_fit(off, on)
    assert on[0].record["anchor_follow"]["final_jacobian_deferred"]["backtracked"][0]["step"] == 2


def test_deferred_final_jacobian_failing_for_the_returned_first_fit_gives_the_default_answer(monkeypatch):
    """The first fit is returned (its first move is not kept) and its final Jacobian fails: the default makes no move
    after it; the option made one, and gives the default's answer and steps."""
    off, on = _pair(monkeypatch, [1.0, 1.5], final_fail_targets=(0,))
    assert off[0].status == "converged_no_final_jacobian" and off[1].moves == 0 and on[1].moves == 1
    _same_returned_fit(off, on)
    assert on[1].target == 0


@pytest.mark.parametrize("fail_at", [0, 1])
def test_deferred_final_jacobian_states_where_it_can_differ(monkeypatch, fail_at):
    """The one stated difference: a final Jacobian of an EARLIER kept fit fails while the returned one's succeeds.
    The default stops at that move; the option never computes that Jacobian and goes on."""
    off, on = _pair(monkeypatch, [1.0, 0.5, 0.25, 0.6], final_fail_targets=(fail_at,))
    assert off[1].target == max(fail_at - 1, 0) and on[1].target == 2
    assert "earlier kept fit" in on[0].record["anchor_follow"]["final_jacobian_deferred"]["rule"]


def test_boundary_crossings_all_points_at_once_equal_one_ray_at_a_time(monkeypatch):
    """``ForwardModel.boundary_crossings`` (no solver; an analytic psi_N): bit for bit the per-ray scan and bisection."""
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    ax = np.array([1.70, 0.03])

    def psi_n_at(gs, pts):
        p = np.asarray(pts, float).reshape(-1, 2)
        x, z = (p[:, 0] - ax[0]) / 0.62, (p[:, 1] - ax[1]) / 1.05
        v = x * x + z * z + 0.07 * x ** 3
        v[(p[:, 0] < 1.0) & (p[:, 1] > 0.9)] = np.nan               # a patch off the mesh
        return v, None

    monkeypatch.setattr(FW._diag, "psi_n_at", psi_n_at)
    fm = FW.ForwardModel.__new__(FW.ForwardModel)
    fm.gs = SimpleNamespace(o_point=tuple(ax))
    th = np.linspace(0, 2 * np.pi, 37, endpoint=False)
    pts = np.c_[ax[0] + 0.6 * np.cos(th), ax[1] + 1.0 * np.sin(th)]
    pts = np.vstack((pts, [ax[0] + 0.01, ax[1]], [ax[0] + 5.0, ax[1]], [0.95, 1.2]))   # inside, far outside, near the off-mesh patch

    def one_ray(points, span=(0.6, 1.4), n_scan=161, n_bisect=40):
        p = np.asarray(points, float)
        d = p - ax
        sg = np.linspace(span[0], span[1], int(n_scan))
        out = np.full_like(p, np.nan)
        for i in range(len(p)):
            pn = np.asarray(psi_n_at(None, ax + sg[:, None] * d[i])[0], float)
            k = np.where(pn >= 1.0)[0]
            if not len(k) or k[0] == 0:
                continue
            lo, hi = sg[k[0] - 1], sg[k[0]]
            for _ in range(int(n_bisect)):
                mid = 0.5 * (lo + hi)
                if float(np.asarray(psi_n_at(None, (ax + mid * d[i])[None, :])[0])[0]) >= 1.0:
                    hi = mid
                else:
                    lo = mid
            out[i] = ax + 0.5 * (lo + hi) * d[i]
        return out

    got, want = fm.boundary_crossings(pts), one_ray(pts)
    assert np.isfinite(want[:37, 0]).all() and np.isnan(want[-3:-1, 0]).all()
    assert np.array_equal(got, want, equal_nan=True)
    assert fm.boundary_crossings(np.zeros((0, 2))).shape == (0, 2)


def _fit_with_failed_trials(monkeypatch, fail_trials, **kw):
    fm = FakeFM()
    _install(monkeypatch, fm, fail_trials=fail_trials)
    kin, src = _kin()
    return FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                           FIT.FitSettings(free=SAW_FREE, anchor_follow=False, **kw), params0=dict(s_bs=0.5))


def test_failed_trials_counted_over_the_fit_by_default(monkeypatch):
    # three failed trials in the first iteration, one in the second: the default budget (4 over the fit) ends the fit
    out = _fit_with_failed_trials(monkeypatch, (1, 2, 3, 5))
    assert out.status == "failed_trials"
    ft = out.record["failed_trials"]
    assert ft["counting"] == "over_fit" and ft["max_failed_trials"] == 4
    assert ft["per_iteration"][:2] == [3, 1] and sum(ft["per_iteration"]) == 4


def _weak_parameter_fit(monkeypatch, fail_col_beyond=None):
    """A fit of one parameter the data barely see (bounds 0.5..2, start 1, first step 0.02): its column stays below the
    noise of the re-solves, so the step grows 0.02, 0.08, 0.32 and then 1.28, which fits inside the bounds in neither
    direction.  Every evaluated value is recorded; ``fail_col_beyond``: column solves further than this from the start
    fail."""
    monkeypatch.setitem(FIT.PARAMETERS, "s_bs", dict(prior=(1.0, 0.5), bounds=(0.5, 2.0), step0=0.02, unit="1",
                                                     note="a weakly constrained parameter"))
    fm = FakeFM()
    _install(monkeypatch, fm)
    seen, real = [], FIT._consistent
    rng = np.random.default_rng(7)          # solve noise: every evaluation differs from a re-solve

    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None, **kw):
        seen.append(params["s_bs"])
        if fail_col_beyond is not None and ":col" in label and abs(params["s_bs"] - 1.0) > fail_col_beyond:
            fm_.n_solves += 1
            return CM.ConsistentResult(False, "solve_failed", 1, None, None, SimpleNamespace(stats={}),
                                       {"passes": [], "reason": "injected"}, 0.01)
        return real(fm_, kin, src, params, cfg, start, label, initial_profiles)

    def residual_vector(fm_, ms, groups, settings, roles):
        r = 1.0e-6 * A[:, 0] * (fm_.theta_state - TRUE) + B + 1.0e-3 * rng.standard_normal(4)
        return r, [("flux_loop", s) for s in "abcd"], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    kin, src = _kin()
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0), _fs(free=("s_bs",), max_iter=1),
                          params0=dict(s_bs=1.0))
    return out, seen


def test_jacobian_steps_stay_inside_the_parameter_bounds(monkeypatch):
    """The grown step that fits inside the bounds in neither direction is cut to the larger room (here up to the upper
    bound) and not grown further; the parameter is never evaluated outside its bounds (a negative pressure factor
    would end the fit)."""
    out, seen = _weak_parameter_fit(monkeypatch)
    assert out.status != "jacobian_failed"
    assert min(seen) >= 0.5 and max(seen) <= 2.0 and 2.0 in seen
    col = out.record["iterations"][0]["jacobian"]["columns"][0]
    assert [a["h"] for a in col["attempts"]] == pytest.approx([0.02, 0.08, 0.32, 1.0])
    assert col["attempts"][-1]["cut_to_bound"] is True and col["noise_limited"] is True


def test_a_failed_grown_step_keeps_the_smaller_column(monkeypatch):
    """A grown step whose solve fails (both directions) after a smaller step gave a column: the smaller column is kept,
    flagged as noise-limited, and the fit goes on instead of ending as ``jacobian_failed``."""
    out, seen = _weak_parameter_fit(monkeypatch, fail_col_beyond=0.1)
    assert out.status != "jacobian_failed"
    col = out.record["iterations"][0]["jacobian"]["columns"][0]
    assert col["kept_smaller_step"]["h"] == pytest.approx(0.08) and col["final_h"] == pytest.approx(0.08)
    assert col["noise_limited"] is True and "failed" not in col
    assert min(seen) >= 0.5 and max(seen) <= 2.0


def test_prior_and_bound_overrides_use_the_family_names_and_unknown_names_are_refused():
    """``priors`` and ``bounds`` are keyed like ``max_step``: ``a_corr`` sets every correction amplitude; a name that
    is not a parameter (a typo, or a per-amplitude name) is refused instead of being ignored."""
    st = FIT.FitSettings(priors={"a_corr": (0.0, 0.05), "s_press": (1.0, 0.2)}, bounds={"a_corr": (-0.1, 0.1)})
    for k in range(3):
        sp = FIT._spec(f"a_corr_{k}", st)
        assert sp["prior"] == (0.0, 0.05) and sp["bounds"] == (-0.1, 0.1)
    assert FIT._spec("s_press", st)["prior"] == (1.0, 0.2)
    assert FIT._spec("s_press", FIT.FitSettings())["prior"] == FIT.PARAMETERS["s_press"]["prior"]
    assert FIT.correction_prior_sigmas(st) == [0.05, 0.05, 0.05]
    for kw in (dict(priors={"a_corr_0": (0.0, 0.05)}), dict(bounds={"s_pres": (0.5, 2.0)}),
               dict(max_step={"a_corr_1": 0.01})):
        with pytest.raises(ValueError, match="unknown parameter name"):
            FIT.FitSettings(**kw)
    with pytest.raises(ValueError, match="lo < hi"):
        FIT.FitSettings(bounds={"s_bs": (2.0, 0.5)})


def test_q_record_q0_is_the_closed_form_axis_value():
    """``record["q"]["q_0"]`` is the closed-form axis value of the axis record (``None`` without it); q at psi_N =
    0.02, the solver's ``q_0``, is kept as ``q_psin_0p02``; q_95 and q_90 as before."""
    stats = {"q_0": -1.05, "q_95": -4.2, "q_90": -3.6}
    out = FIT.q_record(stats, None, dict(q0=0.98))
    assert out["q_0"] == 0.98 and out["q_psin_0p02"] == 1.05 and (out["q_95"], out["q_90"]) == (4.2, 3.6)
    assert out["q_0_definition"] == FIT.Q0_DEFINITION and "psi_N = 0.02" in out["q_0_definition"]
    none = FIT.q_record(stats, None)
    assert none["q_0"] is None and none["q_psin_0p02"] == 1.05
    nan = FIT.q_record(stats, None, dict(q0=float("nan"), error="ValueError: x"))
    assert np.isnan(nan["q_0"]) and nan["q_psin_0p02"] == 1.05          # a failed closed form is not replaced
    assert FIT.q_record(None, None, dict(q0=1.0))["q_psin_0p02"] is None


def test_q_axis_cross_check_flag_level_and_missing_values():
    """The flag ``q_axis_cross_check`` (a record only) is set above a 5 % relative difference of the closed-form
    axis q and its straight-line cross-check, either sign; None without the cross-check."""
    assert FIT.FLAG_Q_AXIS_CROSS_CHECK_REL == 0.05

    def flag(rel):
        return FIT.fit_flags(dict(q_axis=dict(q0=1.0, cross_check=dict(q0=1.0 / (1.0 + rel), rel_difference=rel))))

    for rel, want in ((0.049, False), (-0.049, False), (0.051, True), (-0.051, True)):
        f = flag(rel)["q_axis_cross_check"]
        assert f["flag"] is want and f["rel_difference"] == rel and f["threshold_rel"] == 0.05
        assert f["q0_closed_form"] == 1.0 and f["q0_extrapolated"] == pytest.approx(1.0 / (1.0 + rel))
    for rec in ({}, dict(q_axis=dict(q0=1.0)), dict(q_axis=dict(q0=1.0, cross_check=dict(error="ValueError: x"))),
                dict(q_axis=dict(q0=float("nan"), cross_check=dict(q0=1.0, rel_difference=float("nan"))))):
        f = FIT.fit_flags(rec)["q_axis_cross_check"]
        assert f["flag"] is None and f["rel_difference"] is None


def test_stats_record_states_q_magnitude_with_the_signed_values_beside():
    stats = {"q_0": -1.05, "q_95": -4.2, "q_90": -3.6, "l_i": 0.9, "Ip": 1.2e6}
    out = FIT.stats_record(stats)
    assert (out["q_0"], out["q_95"], out["q_90"]) == (1.05, 4.2, 3.6)
    assert out["q_solver_signed"] == {"q_0": -1.05, "q_95": -4.2, "q_90": -3.6}
    assert out["l_i"] == 0.9 and out["Ip"] == 1.2e6 and stats["q_0"] == -1.05      # input not changed
    part = FIT.stats_record({"q_0": 2.0, "q_90": None, "l_i": 1.0})
    assert part["q_0"] == 2.0 and part["q_90"] is None and part["q_solver_signed"] == {"q_0": 2.0}
    assert FIT.stats_record(None) is None


# ============================================================== rank-one updated step Jacobian (jacobian_steps="broyden")
#: Quadratic response of the mocked residuals: ``r = A (t - TRUE) + C_NL (t - TRUE)^2 + B`` (a Jacobian that changes
#: along the path, so a step Jacobian is only an approximation).
C_NL = np.array([0.8, 0.5, -0.3, 1.1])


def _install_nonlinear(monkeypatch, fm):
    calls = _install(monkeypatch, fm)

    def residual_vector(fm_, ms, groups, settings, roles):
        d = fm_.theta_state - TRUE
        return A[:, 0] * d + C_NL * d * d + B, [("flux_loop", s) for s in "abcd"], \
            SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    return calls


def test_broyden_update_meets_the_secant_condition():
    rng = np.random.default_rng(3)
    J = rng.normal(size=(6, 3))
    s = np.array([0.01, -0.002, 0.03])
    dr = rng.normal(size=6)
    scale = np.array([0.005, 0.002, 0.02])
    Jn = FIT.broyden_update(J, s, dr, scale)
    assert np.allclose(Jn @ s, dr, rtol=0, atol=1e-12)
    # the change is rank one and along the scaled step
    assert np.linalg.matrix_rank(Jn - J, tol=1e-12) == 1
    assert np.array_equal(FIT.broyden_update(J, np.zeros(3), dr, scale), J)


def test_broyden_refresh_rules():
    st = FIT.FitSettings(max_iter=12)
    ok = dict(accepted=True, trials=[dict(status="consistent", gain_ratio=0.9)])
    assert FIT.broyden_refresh_reason(False, 3, 0, ok, st) == "no step Jacobian yet"
    assert FIT.broyden_refresh_reason(True, 11, 0, ok, st) == "last iteration allowed"
    assert "used for" in FIT.broyden_refresh_reason(True, 3, FIT.BROYDEN_MAX_AGE, ok, st)
    assert FIT.broyden_refresh_reason(True, 3, 0, ok, st) is None
    assert FIT.broyden_refresh_reason(True, 0, 0, None, st) is None
    bad = dict(accepted=True, trials=[dict(status="solve_failed"), dict(status="consistent", gain_ratio=0.9)])
    assert "failed trial" in FIT.broyden_refresh_reason(True, 3, 0, bad, st)
    rej = dict(accepted=True, trials=[dict(status="consistent", gain_ratio=-1.0),
                                      dict(status="consistent", gain_ratio=0.9)])
    assert "rejected trial" in FIT.broyden_refresh_reason(True, 3, 0, rej, st)
    poor = dict(accepted=True, trials=[dict(status="consistent", gain_ratio=0.1)])
    assert "gain ratio" in FIT.broyden_refresh_reason(True, 3, 0, poor, st)


def test_broyden_steps_keep_the_stopping_tests_and_covariance_on_consistent_columns(monkeypatch):
    """On a nonlinear mocked model the rank-one updated step Jacobian drives some steps; the stopping test that ends
    the fit is made on consistent columns at that center, and the covariance is the one of consistent forward
    differences at the returned center (recomputed here from the model)."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    fm0 = FakeFM()
    _install_nonlinear(monkeypatch, fm0)
    ref = FIT.reconstruct(fm0, kin, src, cfg, _fs(free=("s_bs",), jacobian_steps="consistent"), params0=dict(s_bs=0.5))
    fm = FakeFM()
    _install_nonlinear(monkeypatch, fm)
    out = FIT.reconstruct(fm, kin, src, cfg, _fs(free=("s_bs",), jacobian_steps="broyden"), params0=dict(s_bs=0.5))
    assert ref.status in FIT.CONVERGED_STATUSES and out.status in FIT.CONVERGED_STATUSES
    its = out.record["iterations"]
    assert any("jacobian_broyden" in e for e in its)
    assert all(t["columns"] in ("broyden", "consistent") for e in its for t in e.get("trials", []))
    last = its[-1]
    assert last["stopping_tests"]["converged"] and last["jacobian"]["column_kind"].startswith("consistent")
    assert out.record["final_jacobian"]["column_kind"].startswith("consistent")
    assert out.record["broyden"]["n_iterations_on_step_jacobian"] >= 1
    # the covariance from consistent forward differences at the returned center
    t = out.theta[0]
    col = out.record["final_jacobian"]["columns"][0]
    h = float(col["final_h"])

    def r(x):
        d = x - TRUE
        return A[:, 0] * d + C_NL * d * d + B
    Jfd = ((r(t + h) - r(t)) / h)[:, None]
    Ja = np.vstack((Jfd, [[1.0 / FIT.PARAMETERS["s_bs"]["prior"][1]]]))
    assert out.covariance[0, 0] == pytest.approx(np.linalg.inv(Ja.T @ Ja)[0, 0], rel=1e-9)
    # the same MAP point within the stopping tolerance (0.1 posterior sigma)
    assert abs(out.theta[0] - ref.theta[0]) < 0.1 * ref.sigma[0]
    # the noise is the same single measurement in both modes
    assert out.record["noise"]["chi2"] == ref.record["noise"]["chi2"]


def test_broyden_is_the_default_and_consistent_selects_consistent_columns_at_every_center(monkeypatch):
    """``jacobian_steps="broyden"`` is the default (the step Jacobian is recorded); the stated non-default value
    ``"consistent"`` selects consistent columns at every center: no step-Jacobian record and every trial's step on
    consistent columns."""
    assert FIT.FitSettings().jacobian_steps == "broyden"
    kin, src = _kin()
    fm = FakeFM()
    _install_nonlinear(monkeypatch, fm)
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0), _fs(free=("s_bs",)), params0=dict(s_bs=0.5))
    assert "broyden" in out.record
    fm = FakeFM()
    _install_nonlinear(monkeypatch, fm)
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0),
                          _fs(free=("s_bs",), jacobian_steps="consistent"), params0=dict(s_bs=0.5))
    assert "broyden" not in out.record
    assert not any(k in e for e in out.record["iterations"]
                   for k in ("jacobian_broyden", "jacobian_refresh", "stopping_tests_broyden"))
    assert all(t["columns"] == "consistent" for e in out.record["iterations"] for t in e.get("trials", []))


def test_broyden_refits_of_the_moving_target_start_from_the_step_jacobian(monkeypatch):
    """Each refit of the moving anchor target starts with the step Jacobian of the kept fit before it; the refits
    end on consistent columns and the result is that of the consistent route within the stopping tolerance."""
    fm0 = FakeFMAnchor([1.0, 0.5, 0.25, 0.6])
    _install_anchor(monkeypatch, fm0)
    ref = _anchor_fit(fm0, anchor_follow=True, jacobian_steps="consistent")
    fm = FakeFMAnchor([1.0, 0.5, 0.25, 0.6])
    _install_anchor(monkeypatch, fm)
    out = _anchor_fit(fm, anchor_follow=True, jacobian_steps="broyden")
    assert out.status == ref.status == "converged"
    assert out.record["anchor_follow"]["n_moves_kept"] == ref.record["anchor_follow"]["n_moves_kept"] == 2
    assert out.record["broyden"]["handed_over"] is True
    assert out.record["final_jacobian"]["column_kind"].startswith("consistent")
    assert abs(out.theta[0] - ref.theta[0]) < 0.1 * ref.sigma[0]
    assert out.covariance[0, 0] == pytest.approx(ref.covariance[0, 0], rel=1e-9)


# ---------------------------------------------------------------- a supplied state function (filter fit of a series)
def _install_anchor_state(monkeypatch, fm):
    """:func:`_install_anchor`, its consistent solve also taking the supplied state (ignored by the stand-in model);
    returns the list of whether each solve was handed one."""
    _install_anchor(monkeypatch, fm)
    inner, handed = FIT._consistent, []

    def with_state(fm_, kin, src, params, cfg, start, label, initial_profiles=None, start_geometry=None,
                   state_fn=None):
        handed.append(state_fn is not None)
        return inner(fm_, kin, src, params, cfg, start, label, initial_profiles=initial_profiles)

    monkeypatch.setattr(FIT, "_consistent", with_state)
    return handed


def test_anchor_follow_also_follows_with_a_supplied_state(monkeypatch):
    """A filter fit of a series slice (``state_fn`` given) follows by the same rule as a single-slice fit."""
    fm = FakeFMAnchor([1.0, 0.5, 0.7])
    handed = _install_anchor_state(monkeypatch, fm)
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    out = FIT.reconstruct(fm, kin, src, cfg, FIT.FitSettings(free=SAW_FREE, anchor_follow=True, **ANY_DECREASE),
                          params0=dict(s_bs=0.5), state_fn=lambda lag, params=None: None)
    rec = out.record["anchor_follow"]
    assert rec["applied"] and rec["n_moves_kept"] == 1 and fm.target == 1
    assert "steady_state_check" not in out.record
    assert handed and all(handed)                         # every solve of the fit was handed the state


def _pair_state(monkeypatch, scale, final_fail_targets=(), **kw):
    """The same moving-target fit with a supplied state (a series filter fit), the deferral option off and on:
    (result, model) for each."""
    out = []
    for on in (False, True):
        fm = FakeFMAnchor(scale)
        _install_final_fail(monkeypatch, fm, final_fail_targets)
        inner = FIT._consistent

        def with_state(fm_, kin, src, params, cfg, start, label, initial_profiles=None, start_geometry=None,
                       state_fn=None, inner=inner):
            assert state_fn is not None
            return inner(fm_, kin, src, params, cfg, start, label, initial_profiles=initial_profiles)

        monkeypatch.setattr(FIT, "_consistent", with_state)
        kin, src = _kin()
        cfg = CM.CurrentModelSettings(r0=1.0)
        r = FIT.reconstruct(fm, kin, src, cfg, FIT.FitSettings(free=SAW_FREE, anchor_follow=True,
                                                               anchor_follow_defer_final_jacobian=on,
                                                               **{**ANY_DECREASE, **kw}),
                            params0=dict(s_bs=0.5), state_fn=lambda lag, params=None: None)
        out.append((r, fm))
    return out


@pytest.mark.parametrize("scale,fail,kw", [([1.0, 0.5, 0.25, 0.6, 0.1], (), {}),                 # a move not kept
                                           ([1.0, 0.8, 0.6, 0.4, 0.2], (), dict(anchor_follow_max_steps=2)),  # cap
                                           ([1.0, 1.5], (), {}),                                  # first move not kept
                                           ([1.0, 0.5, 0.25, 0.6], (0,), {}),                     # first fit's fails
                                           ([1.0, 0.5, 0.25, 0.6], (1,), {}),                     # an earlier kept one
                                           ([1.0, 0.5, 0.25, 0.6], (2,), {})])                    # the last kept one
def test_supplied_state_deferral_returns_the_default_fit_and_skips_only_not_kept_refits(monkeypatch, scale, fail, kw):
    """With a supplied state the option takes its supplied-state form: the first fit and every kept refit make their
    final Jacobian at once, so the returned fit, every step and the solver's end state are those of the option off
    -- also where a final Jacobian fails, unlike the single-slice deferral -- and only a refit whose move is not kept
    skips its final Jacobian (fewer solves, listed in the record)."""
    off, on = _pair_state(monkeypatch, scale, fail, **kw)
    _same_returned_fit(off, on)
    d = on[0].record["anchor_follow"]["final_jacobian_deferred"]
    assert d["on"] and d["form"] == "supplied state" and d["rule"] == FIT.SUPPLIED_STATE_DEFERRAL_RULE
    assert "final_jacobian_deferred" not in off[0].record["anchor_follow"]
    steps = off[0].record["anchor_follow"]["steps"]
    not_kept = [x["step"] for x in steps[1:] if not x["kept"] and x["status"] in FIT.CONVERGED_STATUSES]
    assert d["not_computed_at_steps"] == not_kept
    assert (on[1].n_solves < off[1].n_solves) if not_kept else (on[1].n_solves == off[1].n_solves)
    assert on[0].record["settings"]["anchor_follow_defer_final_jacobian"] is True


def test_supplied_state_deferral_states_its_one_record_difference(monkeypatch):
    """A refit whose move is not kept and whose final Jacobian would fail: the option off records the refit as
    converged_no_final_jacobian (a solver drop), the option on never makes that Jacobian and records it converged and
    not kept on the data.  The returned fit is the same."""
    off, on = _pair_state(monkeypatch, [1.0, 0.5, 0.25, 0.6], (3,))
    a, b = off[0].record["anchor_follow"]["steps"], on[0].record["anchor_follow"]["steps"]
    assert a[3]["status"] == "converged_no_final_jacobian" and "solver_drop" in a[3]
    assert b[3]["status"] == "converged" and not b[3]["kept"] and "solver_drop" not in b[3]
    assert repr(a[:3]) == repr(b[:3])
    (ra, fa), (rb, fb) = off, on
    assert ra.status == rb.status and np.array_equal(ra.theta, rb.theta) and repr(ra.chi2) == repr(rb.chi2)
    assert np.array_equal(ra.covariance, rb.covariance, equal_nan=True) and fa.target == fb.target == 2
    assert "would have failed" in FIT.SUPPLIED_STATE_DEFERRAL_RULE


def test_defer_box_completes_to_the_fit_made_without_it(monkeypatch):
    """``reconstruct(..., defer_box=)`` (the series re-test's reference fit: a supplied state, no moves): the fit comes
    back without its final Jacobian, and its completion is the fit the call without the box returns, records
    included; the box is refused elsewhere."""
    kin, src = _kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    st = FIT.FitSettings(free=SAW_FREE, anchor_follow=False)
    got = []
    for box in (None, {}):
        fm = FakeFMAnchor([1.0])
        _install_anchor_state(monkeypatch, fm)
        r = FIT.reconstruct(fm, kin, src, cfg, st, params0=dict(s_bs=0.5), state_fn=lambda lag, params=None: None,
                            **({} if box is None else dict(defer_box=box)))
        if box is not None:
            assert "complete" in box and np.isnan(r.sigma).all() and r.record["final_jacobian"]["deferred"]
            n_before = fm.n_solves
            r = box.pop("complete")()
            assert fm.n_solves > n_before
        got.append((r, fm))
    (a, fa), (b, fb) = got
    assert a.status == b.status and np.array_equal(a.theta, b.theta) and np.array_equal(a.sigma, b.sigma)
    assert np.array_equal(a.covariance, b.covariance) and repr(a.chi2) == repr(b.chi2)
    assert fa.n_solves == fb.n_solves and fa.theta_state == fb.theta_state
    for key in ("n_solves", "iterations", "final_stopping_tests", "stopping_summary", "flags", "ramp", "placement",
                "settings", "final_jacobian"):
        assert repr(a.record.get(key)) == repr(b.record.get(key)), key
    fn = lambda lag, params=None: None                                     # noqa: E731
    for st_bad, fn_bad in ((FIT.FitSettings(free=SAW_FREE, anchor_follow=False), None),
                           (FIT.FitSettings(free=SAW_FREE, anchor_follow=True), fn),
                           (FIT.FitSettings(free=SAW_FREE, anchor_follow=False,
                                            anchor_follow_defer_final_jacobian=False), fn)):
        fm = FakeFMAnchor([1.0])
        _install_anchor_state(monkeypatch, fm)
        with pytest.raises(ValueError, match="defer_box"):
            FIT.reconstruct(fm, kin, src, cfg, st_bad, params0=dict(s_bs=0.5), state_fn=fn_bad, defer_box={})
