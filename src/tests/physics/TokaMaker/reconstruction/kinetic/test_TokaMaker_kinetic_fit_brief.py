#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Unit tests of ``fit_brief``: the compact record of every fit of the moving anchor target (the first fit and every
move's refit, kept or not), a record that steers nothing.

* :func:`fit.fit_brief` on a written iteration log: the stopping tests in brief (test, Newton decrement, its floor,
  largest Gauss-Newton step in posterior sigma), every trial's predicted and realized chi^2 change and step in sigma,
  the stall; no state arrays;
* the real fit loop on a mocked model (no OFT; the mock of ``test_TokaMaker_kinetic_robustness_options.py``): a
  converged fit returned WITHOUT its final Jacobian (a deferred fit of the moving target) carries the same brief as
  the brief made from the full record of the same fit; a stalled fit's brief holds its noise, its stall and the
  trials' realized changes; the trial's step in posterior sigma is the trial step over sqrt(diag(A^-1)); the fit's
  values are those of the default;
* the moving anchor target over scripted fits (no solver; the script of
  ``test_TokaMaker_kinetic_move_solver_drop.py``): every step carries its fit's brief, including a stalled refit that
  was not kept and the first fit when a move is kept; replacing the brief by nothing changes no step, stop, kept move
  or returned fit.
"""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet

STALL = "stalled_no_significant_descent"


def test_fit_brief_of_a_written_log():
    st_b = dict(converged=False, newton_decrement=0.5, grad_floor=0.01, gn_step_sigma=[0.2, 0.7])
    st = dict(converged=True, test="a", newton_decrement=0.004, grad_floor=0.02, gn_step_sigma=[0.05, 0.01])
    log = [dict(it=0, theta=[1.0, 2.0], chi2=10.0, jacobian_refresh="first iteration", stopping_tests=st_b,
                trials=[dict(lam=0.01, delta=[0.1, 0.2], predicted_dchi2=3.0, realized_dchi2=2.5, step_sigma_max=0.6,
                             status="consistent", columns="consistent")], accepted=True, dchi2=2.5),
           dict(it=1, theta=[1.1, 2.2], chi2=7.5, jacobian_broyden=dict(age=0), stopping_tests_broyden=st_b,
                trials=[dict(lam=0.003, predicted_dchi2=1.0, status="solve_failed", step_sigma_max=0.3,
                             columns="broyden")]),
           dict(it=2, theta=[1.1, 2.2], chi2=7.5, jacobian_refresh="stopping tests", stopping_tests=st,
                final_gn_step=dict(accepted=True, chi2_change=-0.001, delta=[0.0, 0.0]))]
    b = FIT.fit_brief("converged", log, dict(status="ok", chi2=0.003, norm=0.1, method="long text"), st)
    assert b["status"] == "converged" and b["n_iterations"] == 3
    assert b["noise"] == dict(status="ok", chi2=0.003, norm=0.1)
    assert b["stopping"] == dict(test="a", newton_decrement=0.004, grad_floor=0.02, gn_step_sigma_max=0.05)
    i0, i1, i2 = b["iterations"]
    assert i0["jacobian"] == "consistent: first iteration" and i0["tests"]["test"] is None
    assert i0["tests"]["gn_step_sigma_max"] == 0.7 and i0["tests"]["newton_decrement"] == 0.5
    assert i0["trials"] == [dict(lam=0.01, predicted=3.0, realized=2.5, step_sigma_max=0.6, columns="consistent")]
    assert i0["accepted"] is True and i0["dchi2"] == 2.5
    assert i1["jacobian"] == "step Jacobian" and "tests" not in i1 and i1["tests_step_jacobian"]["grad_floor"] == 0.01
    assert i1["trials"][0]["status"] == "solve_failed" and i1["trials"][0]["realized"] is None
    assert i1["accepted"] is False and "dchi2" not in i1
    assert i2["final_gn"] == dict(accepted=True, chi2_change=-0.001) and i2["tests"]["test"] == "a"
    # compact: no parameter vectors, steps or residuals
    text = repr(b)
    assert "theta" not in text and "delta" not in text and "long text" not in text


# --- the real fit loop on a mocked model (copy of the robustness-options mock) ---------------------------------------
A = np.array([2.0, -1.0, 0.5, 3.0])
B = np.array([0.3, -0.2, 0.1, 0.05])
Q = np.array([4.0, 3.0, -2.0, 5.0])
B2 = np.array([3.0, -2.0, 1.0, 2.0])
TRUE = 2.0


def _quadratic(th):
    d = th - TRUE
    return A * d + B2 + Q * d * d


class FitFM:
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


def _install_fit(monkeypatch, resid, reject_trials=False):
    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        fm_.n_solves += 3
        fm_.theta_state = (params["s_bs"], ":trial" in label and reject_trials)
        solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged",
                                record={"policy": {"verification": {"verdict": "PASS"}}})
        return CM.ConsistentResult(True, "consistent", 3, {"fractions": {}}, {"lag": True}, solve,
                                   {"passes": [], "reason": None}, 0.01)

    def residual_vector(fm_, ms, groups, settings, roles):
        th, penal = fm_.theta_state
        return resid(th) + (10.0 if penal else 0.0), [("flux_loop", s) for s in "abcd"], \
            SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    monkeypatch.setattr(FIT, "score", lambda *a, **k: SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(FIT, "chi2_under_sigma_convention", lambda tab: {"total": (0.0, 0, 0.0)})
    monkeypatch.setattr(FIT, "constraints_table", lambda *a, **k: {})


def _one_fit(fs, theta0, defer):
    kin, src = SimpleNamespace(source="toy"), SimpleNamespace(source="toy", convention={})
    cfg = CM.CurrentModelSettings(r0=1.0)
    box = {} if defer else None
    out = FIT._reconstruct_checked(FitFM(), kin, src, cfg, settings=fs, params0=dict(s_bs=theta0), defer_box=box)
    return out, box


def test_deferred_fit_carries_the_brief_of_its_full_record(monkeypatch):
    # a linear model: the final Gauss-Newton step moves the center, so the final Jacobian is deferred
    _install_fit(monkeypatch, lambda th: A * (th - TRUE) + B)
    fs = FIT.FitSettings(anchor_follow=False, free=("s_bs",))
    full, _ = _one_fit(fs, 0.5, defer=False)
    dfr, box = _one_fit(fs, 0.5, defer=True)
    assert full.status in FIT.CONVERGED_STATUSES and dfr.status == full.status
    assert "complete" in box and "iterations" not in dfr.record          # returned without its final Jacobian
    assert np.array_equal(full.theta, dfr.theta) and full.chi2["objective"] == dfr.chi2["objective"]
    b_def, b_full = FIT._fit_brief_of(dfr), FIT._fit_brief_of(full)
    assert repr(b_def) == repr(b_full)
    assert b_def["noise"]["status"] == "ok" and b_def["stopping"]["test"] in ("a", "b", "c")
    assert b_def["n_iterations"] == len(full.record["iterations"])
    assert all(t["step_sigma_max"] > 0 for e in full.record["iterations"] for t in e.get("trials", []))


def test_stalled_fit_brief_holds_its_noise_trials_and_stall(monkeypatch):
    _install_fit(monkeypatch, _quadratic, reject_trials=True)
    fs = FIT.FitSettings(anchor_follow=False, free=("s_bs",))
    out, _ = _one_fit(fs, 0.5, defer=True)
    assert out.status == STALL and "iterations" in out.record        # a stall is never deferred
    b = FIT._fit_brief_of(out)
    assert b["status"] == STALL and b["noise"]["chi2"] == out.record["noise"]["chi2"]
    last = b["iterations"][-1]
    assert last["stalled"] is True and last["accepted"] is False
    assert all(t["realized"] < 0 for t in last["trials"])            # every trial rose (the penalty of the mock)
    assert all(t["predicted"] is not None for t in last["trials"])
    assert b["stopping"]["newton_decrement"] == out.record["stopping_summary"]["newton_decrement"]
    assert b["stopping"]["grad_floor"] == out.record["stopping_summary"]["grad_floor"]


def test_step_sigma_equals_step_over_posterior_sigma():
    Am = np.array([[4.0, 1.0], [1.0, 2.0]])
    post = FIT._posterior_sigma(Am)
    assert np.allclose(post, np.sqrt(np.diag(np.linalg.inv(Am))))
    step = np.array([0.1, -0.3])
    assert FIT._step_sigma_max(step, post) == max(abs(step) / post)
    assert FIT._posterior_sigma(np.zeros((2, 2))) is None and FIT._step_sigma_max(step, None) is None


# --- the moving anchor target over scripted fits -----------------------------------------------------------------------
class ScriptFM:
    def __init__(self):
        self.n_solves = 0
        self.target = 0
        self.probe_correction = None

    def anchor_target(self):
        return self.target

    def set_anchor_target(self, t):
        self.target = t

    def move_anchor_target(self, fraction):
        self.target += 1
        return dict(fraction=fraction, move_rms_mm=10.0)

    def snapshot(self):
        return dict(target=self.target)

    def restore(self, snap):
        pass


def _script_log(k):
    return [dict(it=0, chi2=100.0 - k, jacobian_refresh="first iteration",
                 stopping_tests=dict(converged=False, newton_decrement=1.0 + k, grad_floor=0.02, gn_step_sigma=[0.5]),
                 trials=[dict(lam=0.01, predicted_dchi2=2.0, realized_dchi2=-0.1 * k, status="consistent")],
                 accepted=False, note="stall")]


def _run(monkeypatch, script, defer=False, rule="significance"):
    script = list(script)
    calls = []

    def one_fit(fm, kin, src, cfg, settings=None, params0=None, start=None, initial_profiles=None, label="fit",
                speed=None, start_box_out=None, defer_box=None, record_settings=None, jacobian_box=None):
        status, c = script[len(calls)]
        k = len(calls)
        calls.append(label)
        fm.n_solves += 10
        chi2 = dict(data=float(c), dof=100.0, inner_dof_record=dict(by_kind=dict(isoflux=5.0)))
        noise = dict(status="ok", chi2=0.02 + k, norm=0.1)
        if defer_box is not None and status in FIT.CONVERGED_STATUSES:
            rec = dict(label=label, noise=noise, fit_brief=FIT.fit_brief(status, _script_log(k), noise, None))
            res = SimpleNamespace(status=status, chi2=chi2, params={}, record=rec)
            full = SimpleNamespace(status=status, chi2=chi2, params={}, record=dict(
                label=label, noise=noise, iterations=_script_log(k), stopping_summary={}))
            defer_box["complete"] = lambda: full
            return res
        rec = dict(label=label, noise=noise, iterations=_script_log(k),
                   stopping_summary=dict(newton_decrement=0.03, grad_floor=0.02))
        return SimpleNamespace(status=status, chi2=chi2, params={}, record=rec)

    monkeypatch.setattr(FIT, "_reconstruct_checked", one_fit)
    monkeypatch.setattr(FIT, "_fit_summary", lambda fm, fr: {})
    monkeypatch.setattr(FIT, "_move_diagnostics", lambda *a: {})
    monkeypatch.setattr(FIT, "_anchor_tension", lambda fm, fr, st=None: (0.004, 0.008))
    monkeypatch.setattr(FIT, "_target_record", lambda fm: {})
    monkeypatch.setattr(FIT, "_boundary_brief", lambda fr: None)
    st = FIT.FitSettings(anchor_keep_rule=rule, anchor_follow_defer_final_jacobian=defer)
    base = replace(st, anchor_follow=False, anchor_follow_defer_final_jacobian=False)
    fm = ScriptFM()
    out = FIT._follow_anchor(fm, None, None, None, base, st, {}, None, None, "t", None)
    return out, out.record["anchor_follow"], fm


def test_every_fit_of_the_moves_carries_its_brief(monkeypatch):
    for defer in (False, True):
        out, rec, fm = _run(monkeypatch, [("converged", 50.0), ("converged", 30.0), (STALL, 20.0)], defer=defer)
        s = rec["steps"]
        assert [x["kept"] for x in s] == [True, True, False] and rec["n_moves_kept"] == 1
        # the first fit's brief is kept although a move was kept after it; the rejected stalled refit's too
        for k in range(3):
            b = s[k]["fit_brief"]
            assert b["noise"]["chi2"] == 0.02 + k and b["iterations"][0]["tests"]["newton_decrement"] == 1.0 + k
            assert b["iterations"][0]["trials"][0]["realized"] == -0.1 * k
        assert s[2]["fit_brief"]["status"] == STALL and s[2]["fit_brief"]["iterations"][-1]["stalled"] is True
        assert s[2]["solver_drop"]["refit_status"] == STALL


def test_the_brief_steers_nothing(monkeypatch):
    script = [("converged", 50.0), ("converged", 30.0), (STALL, 20.0)]
    for defer in (False, True):
        out, rec, fm = _run(monkeypatch, script, defer=defer)
        monkeypatch.setattr(FIT, "_fit_brief_of", lambda r: {})
        out0, rec0, fm0 = _run(monkeypatch, script, defer=defer)
        monkeypatch.undo()
        strip = [{k: v for k, v in x.items() if k != "fit_brief"} for x in rec["steps"]]
        strip0 = [{k: v for k, v in x.items() if k != "fit_brief"} for x in rec0["steps"]]
        assert repr(strip) == repr(strip0) and rec["stop"] == rec0["stop"]
        assert rec["n_moves_kept"] == rec0["n_moves_kept"] and fm.target == fm0.target
        assert out.chi2 == out0.chi2 and out.status == out0.status
