#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the steady-state check of a time series (``series.steady_state_check``,
a record that steers nothing): the slice's unfitted model steady state (corrections zero, the series' first-slice
core treatment) scored on the MSE chords by radius next to the slice's own result, the solver restored afterwards.
Mocked consistent solve and scorer (no solver).  Ported with the original expected values; the original's
single-slice parts are not here (single-slice fits of this package make no steady-state check), nor its refusal of
the periodic sawtooth mode (not in this build) and its ``log_strength`` parameter.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE
from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet


class FakeFM:
    """State = a label; a solve sets it to the solve's label and changes the probe correction."""

    def __init__(self, mse=True):
        self.state = "fit-final"
        self.n_solves = 0
        self.probe_correction = np.array([1.0, 2.0])
        groups = {"flux_loop": ConstraintGroup("flux_loop", ["a"], np.zeros(1), np.ones(1), np.ones(1, bool))}
        if mse:
            groups["mse"] = ConstraintGroup("mse", ["m0", "m1"], np.zeros(2), np.ones(2), np.ones(2, bool))
        self.ms = MeasurementSet("toy", 0.0, 0.0, groups)

    def snapshot(self):
        return dict(state=self.state)

    def restore(self, snap):
        self.state = snap["state"]


def _install(monkeypatch, ok=True, raises=False, n=4):
    seen = []

    def consistent(fm, kin, src, params, cfg, label="", **kw):
        seen.append(dict(params=dict(params), core=cfg.core_relaxation, label=label, state_before=fm.state, kw=kw))
        if raises:
            raise RuntimeError("injected")
        fm.n_solves += n
        fm.state = label
        fm.probe_correction = np.array([9.0, 9.0])
        solve = SimpleNamespace(stats={"l_i": 0.8, "q_0": 1.1})
        return CM.ConsistentResult(ok, "consistent" if ok else "max_passes", 3, {} if ok else None, {}, solve, {},
                                   0.0)

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    monkeypatch.setattr(SE, "mse_by_radius", lambda fm, ms: dict(state=fm.state))
    return seen


def test_series_check_is_on_by_default():
    assert SE.SeriesSettings().steady_state_check is True


def test_check_zeroes_corrections_scores_both_states_and_restores(monkeypatch):
    seen = _install(monkeypatch)
    fm = FakeFM()
    cfg = CM.CurrentModelSettings(r0=1.0)
    p = dict(CM.DEFAULT_PARAMS, a_corr=(0.01, -0.02, 0.03), s_bs=1.3)
    rec = SE.steady_state_check(fm, None, None, cfg, p, fm.ms, "x:steady_check")
    assert rec["computed"] is True and rec["status"] == "consistent"
    assert rec["own"] == dict(state="fit-final") and rec["steady_state"] == dict(state="x:steady_check")
    assert rec["l_i"] == 0.8 and rec["q_0"] == 1.1 and rec["n_solves"] == 4 and fm.n_solves == 4
    assert seen[0]["params"]["a_corr"] == (0.0, 0.0, 0.0) and seen[0]["params"]["s_bs"] == 1.3
    assert seen[0]["core"] == "q_floor"
    assert seen[0]["state_before"] == "fit-final" and "start" not in seen[0]["kw"]
    assert fm.state == "fit-final" and np.array_equal(fm.probe_correction, [1.0, 2.0])
    assert "nothing reads it" in rec["note"]


@pytest.mark.parametrize("mode", ["not_converged", "raises"])
def test_check_restores_after_a_failed_or_raising_solve(monkeypatch, mode):
    _install(monkeypatch, ok=False, raises=(mode == "raises"))
    fm = FakeFM()
    rec = SE.steady_state_check(fm, None, None, CM.CurrentModelSettings(r0=1.0), dict(CM.DEFAULT_PARAMS), fm.ms, "x")
    assert fm.state == "fit-final" and np.array_equal(fm.probe_correction, [1.0, 2.0])
    if mode == "raises":
        assert rec["computed"] is False and "RuntimeError: injected" in rec["reason"]
    else:
        assert rec["computed"] is True and rec["status"] == "max_passes" and rec["steady_state"] is None


def test_no_mse_group_makes_no_solve(monkeypatch):
    seen = _install(monkeypatch)
    fm = FakeFM(mse=False)
    rec = SE.steady_state_check(fm, None, None, CM.CurrentModelSettings(r0=1.0), dict(CM.DEFAULT_PARAMS), fm.ms, "x")
    assert rec == dict(computed=False, reason="no MSE group at this slice") and not seen and fm.n_solves == 0


def test_series_wrapper_uses_the_first_slice_core(monkeypatch):
    seen = _install(monkeypatch)
    fm = FakeFM()
    sl = SimpleNamespace(measurements=fm.ms, kinetics=None, sources=None, label="s3")
    cfg = CM.CurrentModelSettings(r0=1.0, core_relaxation="none")
    rec = SE._steady_state_check(fm, sl, cfg, SE.SeriesSettings(), dict(CM.DEFAULT_PARAMS))
    assert rec["computed"] is True and seen[0]["core"] == SE.FIRST_SLICE_CORE["q_floor"]
    assert seen[0]["label"] == "s3:steady_check" and fm.state == "fit-final"
    rec = SE._steady_state_check(fm, sl, CM.CurrentModelSettings(r0=1.0), SE.SeriesSettings(sawtooth="off"),
                                 dict(CM.DEFAULT_PARAMS))
    assert rec["computed"] is True and seen[1]["core"] == SE.FIRST_SLICE_CORE["off"] == "none"
