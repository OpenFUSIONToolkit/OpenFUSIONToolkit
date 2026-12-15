#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Unit tests of the record of a move of the anchor target dropped for a solver reason (``solver_drop`` in
``record["anchor_follow"]["steps"]`` and the flag ``record["flags"]["anchor_move_dropped_solver"]``).

The fits are scripted (no solver), as in ``test_TokaMaker_kinetic_anchor_follow_after.py``: each call of the one-fit
routine returns the next scripted status and fitted chi^2.  Tested: a move whose refit stalls, fails its initial
consistency check (no chi^2) or ends converged; the threshold recorded for a non-converged refit is the one the keep
rule gives a converged refit with the same values; the keep decision, the returned fit and every other record entry
are those without the record (it steers nothing); the flag and its message.
"""
from dataclasses import replace
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT

STALL = "stalled_no_significant_descent"
FIC = "failed_initial_consistency"


class ScriptFM:
    """A forward model stand-in with a movable anchor target and a solve counter."""

    def __init__(self):
        self.n_solves = 0
        self.target = 0
        self.moves = 0
        self.probe_correction = None

    def anchor_target(self):
        return self.target

    def set_anchor_target(self, t):
        self.target = t

    def move_anchor_target(self, fraction):
        self.target += 1
        self.moves += 1
        return dict(fraction=fraction, move_rms_mm=10.0)

    def snapshot(self):
        return dict(target=self.target)

    def restore(self, snap):
        pass


def _run(monkeypatch, script, rule="any_decrease", tension=0.004, **kw):
    """The moving anchor target over ``script`` = [(status, chi2_data or None), ...] (first fit, then one per move).
    Under the "significance" rule every fit carries dof 100, t_iso 5 and a noise of 0.02, and the anchor tension after
    a refit is ``tension`` [m] (the move's rms is 10 mm)."""
    script = list(script)
    calls = []

    def one_fit(fm, kin, src, cfg, settings=None, params0=None, start=None, initial_profiles=None, label="fit",
                speed=None, start_box_out=None, defer_box=None, record_settings=None, jacobian_box=None):
        status, c = script[len(calls)]
        calls.append(label)
        fm.n_solves += 10
        chi2 = {} if c is None else dict(data=float(c), dof=100.0,
                                         inner_dof_record=dict(by_kind=dict(isoflux=5.0)))
        rec = dict(label=label, noise=dict(chi2=0.02),
                   stopping_summary=dict(newton_decrement=0.03, grad_floor=0.02))
        res = SimpleNamespace(status=status, chi2=chi2, params={}, record=rec)
        if defer_box is not None and status in FIT.CONVERGED_STATUSES:
            defer_box["complete"] = lambda: res
        return res

    monkeypatch.setattr(FIT, "_reconstruct_checked", one_fit)
    monkeypatch.setattr(FIT, "_fit_summary", lambda fm, fr: {})
    monkeypatch.setattr(FIT, "_move_diagnostics", lambda *a: {})
    monkeypatch.setattr(FIT, "_anchor_tension", lambda fm, fr, st=None: (tension, 2.0 * tension))
    monkeypatch.setattr(FIT, "_target_record", lambda fm: {})
    monkeypatch.setattr(FIT, "_boundary_brief", lambda fr: None)
    st = FIT.FitSettings(anchor_keep_rule=rule, **kw)
    base = replace(st, anchor_follow=False, anchor_follow_defer_final_jacobian=False)
    fm = ScriptFM()
    out = FIT._follow_anchor(fm, None, None, None, base, st, {}, None, None, "t", None)
    return out, out.record["anchor_follow"], fm


def test_stalled_refit_with_a_fall_is_recorded_and_still_not_kept(monkeypatch):
    out, rec, fm = _run(monkeypatch, [("converged", 50.0), (STALL, 40.0)])
    s1 = rec["steps"][1]
    assert s1["kept"] is False and out.chi2["data"] == 50.0 and fm.target == 0
    assert rec["stop"] == f"move 1 not kept: refit {STALL}"
    d = s1["solver_drop"]
    assert d["reason"] == "solver" and d["refit_status"] == STALL
    assert d["chi2_data"] == 40.0 and d["chi2_data_before"] == 50.0 and d["dchi2"] == 10.0
    assert d["threshold"] == 0.0 and d["exceeded"] is True
    assert d["refit_noise_chi2"] == 0.02 and d["refit_newton_decrement"] == 0.03 and d["refit_grad_floor"] == 0.02
    f = FIT.fit_flags(out.record)["anchor_move_dropped_solver"]
    assert f["flag"] is True and f["message"] == FIT.SOLVER_DROP_MESSAGE
    assert f["steps"] == [dict(step=1, refit_status=STALL, chi2_data=40.0, dchi2=10.0, threshold=0.0, exceeded=True)]


def test_stalled_refit_without_a_fall_is_recorded_as_not_exceeding(monkeypatch):
    out, rec, fm = _run(monkeypatch, [("converged", 50.0), (STALL, 55.0)])
    d = rec["steps"][1]["solver_drop"]
    assert d["dchi2"] == -5.0 and d["exceeded"] is False
    assert FIT.fit_flags(out.record)["anchor_move_dropped_solver"]["flag"] is True


def test_failed_initial_consistency_has_no_chi2_and_is_not_judged(monkeypatch):
    out, rec, fm = _run(monkeypatch, [("converged", 50.0), (FIC, None)], rule="significance")
    d = rec["steps"][1]["solver_drop"]
    assert d["refit_status"] == FIC and d["chi2_data"] is None and d["dchi2"] is None
    assert d["exceeded"] == FIT.SOLVER_DROP_NOT_JUDGED == "not judged: no chi^2"
    f = FIT.fit_flags(out.record)["anchor_move_dropped_solver"]
    assert f["flag"] is True and f["steps"][0]["step"] == 1 and f["steps"][0]["exceeded"] == "not judged: no chi^2"


def test_significance_threshold_of_a_stalled_refit_is_that_of_a_converged_one(monkeypatch):
    """The recorded threshold is the keep rule's threshold with the same values for a converged refit (and the keep
    decision of the stalled refit is unchanged: not kept)."""
    conv, rc, _ = _run(monkeypatch, [("converged", 50.0), ("converged", 40.0), ("converged", 39.9)],
                       rule="significance")
    stall, rs, _ = _run(monkeypatch, [("converged", 50.0), (STALL, 40.0)], rule="significance")
    row = rc["steps"][1]
    assert row["kept"] is True and np.isfinite(row["threshold"]) and "solver_drop" not in row
    d = rs["steps"][1]["solver_drop"]
    assert rs["steps"][1]["kept"] is False and stall.chi2["data"] == 50.0
    assert d["threshold"] == row["threshold"]
    assert d["noise_threshold"] == row["noise_threshold"] and d["stat_threshold"] == row["stat_threshold"]
    assert d["exceeded"] is True and d["dchi2"] == row["dchi2"]
    # the keep rule's own row of the stalled refit is as before the record existed: no threshold for a stall
    assert np.isnan(rs["steps"][1]["threshold"]) and rs["steps"][1]["tension_after_mm"] is None
    # below the threshold: recorded as not exceeding
    _, rb, _ = _run(monkeypatch, [("converged", 50.0), (STALL, 49.0)], rule="significance")
    assert rb["steps"][1]["solver_drop"]["exceeded"] is False


def test_a_move_rejected_on_the_data_carries_no_record_and_no_flag(monkeypatch):
    out, rec, fm = _run(monkeypatch, [("converged", 50.0), ("converged", 49.9)], rule="significance")
    assert rec["steps"][1]["kept"] is False and "solver_drop" not in rec["steps"][1]
    f = FIT.fit_flags(out.record)["anchor_move_dropped_solver"]
    assert f["flag"] is False and f["message"] is None and f["steps"] == []
    # no moving target in the record: the flag cannot be judged
    assert FIT.fit_flags({})["anchor_move_dropped_solver"]["flag"] is None


@pytest.mark.parametrize("rule", ["any_decrease", "significance"])
def test_the_record_steers_nothing(monkeypatch, rule):
    """Same script with the record function replaced by a no-op: the same steps (but the record), stop, kept moves,
    returned fit and anchor target."""
    script = [("converged", 50.0), ("converged", 40.0), (STALL, 30.0)]
    out, rec, fm = _run(monkeypatch, script, rule=rule)
    monkeypatch.setattr(FIT, "_solver_drop_record", lambda *a, **k: None)
    out0, rec0, fm0 = _run(monkeypatch, script, rule=rule)
    strip = [{k: v for k, v in s.items() if k != "solver_drop"} for s in rec["steps"]]
    strip0 = [{k: v for k, v in s.items() if k != "solver_drop"} for s in rec0["steps"]]
    assert repr(strip) == repr(strip0) and rec["stop"] == rec0["stop"]
    assert rec["n_moves_kept"] == rec0["n_moves_kept"] == 1 and fm.target == fm0.target == 1
    assert out.chi2 == out0.chi2 and out.status == out0.status == "converged"
    assert rec["steps"][2]["solver_drop"]["refit_status"] == STALL
