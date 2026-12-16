#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Unit tests of FitSettings.anchor_follow_after: the first-fit statuses after which the moves of the anchor target
may start.  The fits are scripted (no solver): each call of the one-fit routine returns the next scripted status and
fitted chi^2, so only the gate, the keep rule's use of the refit status and the record are tested."""
from dataclasses import replace
from types import SimpleNamespace

import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT

STALL = "stalled_no_significant_descent"
#: the default: the converged statuses and a stalled first fit
DEFAULT = FIT.CONVERGED_STATUSES + (STALL,)
#: the converged statuses only: the moves start only after a converged first fit (the opt-out)
OLD = FIT.CONVERGED_STATUSES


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
        return dict(fraction=fraction, move_rms_mm=1.0)

    def snapshot(self):
        return dict(target=self.target)

    def restore(self, snap):
        pass


def _run(monkeypatch, script, **kw):
    """Run the moving anchor target over ``script`` = [(status, chi2_data), ...] (first fit, then one per move)."""
    script = list(script)
    calls = []

    def one_fit(fm, kin, src, cfg, settings=None, params0=None, start=None, initial_profiles=None, label="fit",
                speed=None, start_box_out=None, defer_box=None, record_settings=None, jacobian_box=None):
        status, c = script[len(calls)]
        calls.append(label)
        fm.n_solves += 10
        res = SimpleNamespace(status=status, chi2=dict(data=float(c)), params={}, record=dict(label=label))
        if defer_box is not None and status in FIT.CONVERGED_STATUSES:
            defer_box["complete"] = lambda: res
        return res

    monkeypatch.setattr(FIT, "_reconstruct_checked", one_fit)
    monkeypatch.setattr(FIT, "_fit_summary", lambda fm, fr: {})
    monkeypatch.setattr(FIT, "_move_diagnostics", lambda *a: {})
    st = FIT.FitSettings(anchor_keep_rule="any_decrease", **kw)
    base = replace(st, anchor_follow=False, anchor_follow_defer_final_jacobian=False)
    fm = ScriptFM()
    out = FIT._follow_anchor(fm, None, None, None, base, st, {}, None, None, "t", None)
    return out, out.record["anchor_follow"], fm, calls


def test_default_is_the_converged_statuses_and_a_stall_and_is_checked():
    s = FIT.FitSettings()
    assert tuple(s.anchor_follow_after) == DEFAULT
    assert tuple(s.as_dict()["anchor_follow_after"]) == DEFAULT
    assert "max_iter" not in s.anchor_follow_after
    FIT.FitSettings(anchor_follow_after=OLD)
    FIT.FitSettings(anchor_follow_after=DEFAULT + ("max_iter",))
    FIT.FitSettings(anchor_follow_after=OLD + ("max_iter",))
    # the option can only widen the converged statuses: both are required, and only the two extras may be added
    for bad in ("converged", ("converged",), ("converged_within_noise", STALL), (STALL,), (STALL, "max_iter"),
                OLD + ("failed_trials",), DEFAULT + ("jacobian_failed",), OLD + (1,)):
        with pytest.raises(ValueError):
            FIT.FitSettings(anchor_follow_after=bad)


def test_moves_may_start_is_a_status_test():
    d = FIT.FitSettings()
    old = FIT.FitSettings(anchor_follow_after=OLD)
    m2 = FIT.FitSettings(anchor_follow_after=DEFAULT + ("max_iter",))
    for s in FIT.CONVERGED_STATUSES:
        assert FIT._moves_may_start(s, d) and FIT._moves_may_start(s, old) and FIT._moves_may_start(s, m2)
    assert FIT._moves_may_start(STALL, d) and not FIT._moves_may_start(STALL, old) and FIT._moves_may_start(STALL, m2)
    assert not FIT._moves_may_start("max_iter", d) and not FIT._moves_may_start("max_iter", old)
    assert FIT._moves_may_start("max_iter", m2)
    for s in ("failed_trials", "failed_initial_consistency", STALL + "_no_final_jacobian"):
        for st in (d, old, m2):
            assert not FIT._moves_may_start(s, st)


def test_stalled_first_fit_with_the_converged_statuses_only_stops_the_moves(monkeypatch):
    out, rec, fm, calls = _run(monkeypatch, [(STALL, 50.0), ("converged", 40.0)], anchor_follow_after=OLD)
    assert out.status == STALL and fm.moves == 0 and len(calls) == 1
    assert len(rec["steps"]) == 1 and "move 1 is not converged" in rec["stop"]
    assert rec["first_fit"] == dict(status=STALL, moves_after=list(OLD), moves_may_start=False,
                                    by_option=False, moves_tried=0)


def test_by_default_moves_start_after_a_stall_and_the_kept_refit_is_returned(monkeypatch):
    out, rec, fm, calls = _run(monkeypatch, [(STALL, 50.0), ("converged", 40.0), ("converged", 45.0)])
    assert [s["kept"] for s in rec["steps"]] == [True, True, False] and fm.moves == 2
    assert out.status == "converged" and out.chi2["data"] == 40.0 and fm.target == 1
    assert rec["n_moves_kept"] == 1 and "did not fall" in rec["stop"]
    assert rec["first_fit"] == dict(status=STALL, moves_after=list(DEFAULT), moves_may_start=True,
                                    by_option=True, moves_tried=2)


def test_no_kept_move_returns_the_first_fit_with_its_own_status(monkeypatch):
    # default: move 1 refit lowers chi^2 but does not converge: not kept (the keep rule is unchanged)
    out, rec, fm, calls = _run(monkeypatch, [(STALL, 50.0), (STALL, 40.0)])
    assert out.status == STALL and out.chi2["data"] == 50.0 and fm.target == 0
    assert [s["kept"] for s in rec["steps"]] == [True, False] and rec["n_moves_kept"] == 0
    assert "move 1 not kept: refit" in rec["stop"] and rec["first_fit"]["moves_tried"] == 1
    # max_iter added explicitly: a converged refit with a higher chi^2 is not kept either
    out, rec, fm, calls = _run(monkeypatch, [("max_iter", 50.0), ("converged", 55.0)],
                               anchor_follow_after=DEFAULT + ("max_iter",))
    assert out.status == "max_iter" and rec["n_moves_kept"] == 0 and "did not fall" in rec["stop"]
    assert rec["first_fit"]["by_option"] is True and rec["first_fit"]["moves_tried"] == 1


def test_max_iter_stops_the_moves_by_default_and_starts_them_only_when_added(monkeypatch):
    script = [("max_iter", 50.0), ("converged", 40.0), ("converged", 45.0)]
    out, rec, fm, calls = _run(monkeypatch, script)
    assert out.status == "max_iter" and fm.moves == 0 and rec["first_fit"]["moves_may_start"] is False
    assert "move 1 is not converged" in rec["stop"]
    out, rec, fm, calls = _run(monkeypatch, script, anchor_follow_after=DEFAULT + ("max_iter",))
    assert out.status == "converged" and out.chi2["data"] == 40.0 and rec["n_moves_kept"] == 1
    assert rec["first_fit"]["by_option"] is True


def test_option_changes_nothing_after_a_converged_first_fit(monkeypatch):
    script = [("converged", 50.0), ("converged_within_noise", 45.0), ("converged", 44.0), ("converged", 47.0)]
    runs = [_run(monkeypatch, script), _run(monkeypatch, script, anchor_follow_after=OLD),
            _run(monkeypatch, script, anchor_follow_after=DEFAULT + ("max_iter",))]
    a = runs[0]
    for b in runs[1:]:
        for key in ("steps", "stop", "n_moves_kept", "n_solves_total"):
            assert a[1][key] == b[1][key]
        assert a[0].status == b[0].status and a[0].chi2 == b[0].chi2 and a[2].target == b[2].target == 2
    for r in runs:
        assert r[1]["first_fit"]["by_option"] is False and r[1]["first_fit"]["moves_may_start"] is True
