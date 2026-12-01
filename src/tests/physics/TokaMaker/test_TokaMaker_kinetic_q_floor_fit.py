#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, the q floor inside the single-slice fit (``kinetic.fit``): the tests
of ``test_TokaMaker_kinetic_q_floor*.py`` that need the fit module, on the same synthetic geometry and stand-in
forward model (no solver).

Checked: a fit made inside an open branch log appends its assemblies to it; a branch flip at the branch boundary
is recorded on a fit and the record changes nothing; the floor-effect record and the floor records cannot change a
fit; the fit's default free parameters are the correction amplitudes and the pressure factor.
"""

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import sawtooth as SAW
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState
import test_TokaMaker_kinetic_fit_unit as FU
from test_TokaMaker_kinetic_q_floor_continuous import GEO, IP_MET, LR, Q_LAND, _fq

CENTERS = np.array([0.15, 0.3, 0.45, 0.6])


def _default_fit(monkeypatch, ip=IP_MET, q_floor=1.0, free=("a_corr",), target_shift=0.03):
    """A fit on the DEFAULT core treatment (q floor, resistive, continuous) whose every evaluation is a real
    assembly on the fixture (no forward solve): the residuals are the scored model q at four radii against a target
    (the default model's q plus a shift); Jacobian columns, trials and the noise solve all assemble.  The moving
    anchor target is named off (these tests are about the q floor)."""
    lag, kin, src = LR._fixture_inputs()
    kin = FU.SimpleNamespace(**vars(kin), source="toy")
    src = FU.SimpleNamespace(**vars(src), source="toy", convention={})
    cfg = CM.CurrentModelSettings(r0=GEO.R0, q_floor=q_floor)
    a0 = CM.assemble(lag, kin, src, {}, cfg, ip)
    target = np.interp(CENTERS, a0["q_model"]["rho"], a0["q_model"]["q"]) + target_shift
    fm = FU.FakeFM()
    FU._install(monkeypatch, fm)

    def _eval(fm_, params):
        asm = CM.assemble(lag, kin, src, params, cfg, ip)
        fm_.r = (np.interp(CENTERS, asm["q_model"]["rho"], asm["q_model"]["q"]) - target) / 0.02
        return asm

    def consistent(fm_, kin_, src_, params, cfg_, start, label, initial_profiles=None):
        fm_.n_solves += 1
        asm = _eval(fm_, params)
        solve = FU.SimpleNamespace(stats={"q_0": 1.0}, status="converged", converged=True,
                                   record={"policy": {"verification": {"verdict": "PASS"}}})
        return CM.ConsistentResult(True, "consistent", 1, asm, lag, solve, {"passes": [], "reason": None}, 0.01)

    def lagged(fm_, lag_, kin_, src_, params, cfg_, ip=None, start=None, label=""):
        fm_.n_solves += 1
        asm = _eval(fm_, params)
        return FU.SimpleNamespace(converged=True, status="converged"), asm, "converged"

    def residual_vector(fm_, ms, groups, settings, roles):
        return fm_.r.copy(), [("flux_loop", s_) for s_ in "abcd"], FU.SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT._cm, "lagged_solve", lagged)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    return FIT.reconstruct(fm, kin, src, cfg, FU._fs(free=free))


def _assert_same_fit(o, ref):
    assert o.status == ref.status and o.record["n_solves"] == ref.record["n_solves"]
    np.testing.assert_array_equal(o.theta, ref.theta)
    np.testing.assert_array_equal(o.covariance, ref.covariance)
    np.testing.assert_equal(o.chi2, ref.chi2)
    assert o.params == ref.params


def _boundary_level(ip=IP_MET, ds=0.05):
    """A floor level between the plain model axis q at the default bootstrap scale and at the scale one Jacobian
    step above it, so that the center and its s_bs column sit on different branches."""
    lag, _, _ = LR._fixture_inputs()
    rf = CurrentState.uniform_faces(100)
    q = [float(_fq(s_, s_.steady_state(rf))[0]) for s_ in (CM.build_solver(lag, f * lag["jbs"], ip)
                                                          for f in (1.0, 1.0 + ds))]
    return 0.5 * (q[0] + q[1]), abs(q[1] - q[0])


def test_a_fit_inside_an_open_branch_log_appends_its_assemblies_to_it(monkeypatch):
    """A fit run while a branch log is open (a series slice's filter fit) appends its assemblies to that log, marked
    with the fit's label; its own record and its result are unchanged."""
    ref = _default_fit(monkeypatch)
    parent, tok = CM.open_branch_log()
    try:
        parent.append(dict(branch="none", q_floor=1.0, q_axis_plain=None))
        o = _default_fit(monkeypatch)
    finally:
        CM.close_branch_log(tok)
    _assert_same_fit(o, ref)
    assert o.record["floor_branch_record"] == ref.record["floor_branch_record"]
    # the helper's own assembly before the fit is logged directly; the fit's assemblies carry the fit's label
    nested = [e for e in parent if "nested_fit" in e]
    assert len(nested) == ref.record["floor_branch_record"]["n_assemblies"] > 0
    assert all(e["nested_fit"] == "fit" for e in nested) and len(parent) == len(nested) + 2
    assert "nested_fit" not in parent[0] and parent[0]["branch"] == "none"
    assert CM.current_branch_log() is None


def test_branch_flip_is_recorded_on_a_fit_at_the_branch_boundary_and_the_record_is_record_only(monkeypatch):
    """A default-path fit (as above, the bootstrap scale free) whose floor level lies between the plain axis q at
    the center and at its s_bs column: the record shows the flip (a Jacobian with columns on different branches, the
    smallest distance of the plain axis q from the level); a record returning anything leaves the fit bitwise
    unchanged, and an error in the record code raises (a defect is not hidden)."""
    level, dq = _boundary_level()
    assert dq > 0.0
    ref = _default_fit(monkeypatch, q_floor=level, free=("s_bs", "a_corr"))
    r = ref.record["floor_branch_record"]
    assert r["note"].startswith("record only") and r["n_assemblies"] > 0
    assert r["branch_changed"] is True and r["n_jacobians_mixed_branches"] >= 1
    assert r["min_abs_plain_q_axis_minus_floor"] <= 0.5 * dq * (1.0 + 1e-9)
    assert r["final_branch"] == ref.record["core"]["floor_branch"]

    def raising(*a, **k):
        raise RuntimeError("injected")

    with monkeypatch.context() as mp:
        mp.setattr(CM, "branch_flip_record", lambda *a, **k: dict(x=1))
        o = _default_fit(mp, q_floor=level, free=("s_bs", "a_corr"))
    _assert_same_fit(o, ref)
    for mod, attr in ((CM, "_log_assembly"), (CM, "branch_flip_record"), (FIT, "_note_jacobian"),
                      (CM, "open_branch_log")):
        with monkeypatch.context() as mp:
            mp.setattr(mod, attr, raising)
            with pytest.raises(RuntimeError, match="injected"):
                _default_fit(mp, q_floor=level, free=("s_bs", "a_corr"))
    # away from the boundary nothing flips
    far = _default_fit(monkeypatch)
    assert far.record["floor_branch_record"]["branch_changed"] is False
    assert far.record["floor_branch_record"]["n_jacobians_mixed_branches"] == 0


def test_floor_effect_is_a_record_that_cannot_change_a_fit(monkeypatch):
    kin, src = FU._kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    outs, calls = {}, []
    real = CM.floor_effect_record

    def counting(*a, **k):
        calls.append(1)
        return real(*a, **k)

    def raising(*a, **k):
        calls.append(1)
        raise RuntimeError("injected")

    def garbage(*a, **k):
        calls.append(1)
        return dict(q_axis_achieved=-99.0, verdict="below")

    for name, fn in (("real", counting), ("garbage", garbage)):
        fm = FU.FakeFM()
        FU._install(monkeypatch, fm)
        monkeypatch.setattr(CM, "floor_effect_record", fn)
        n0 = len(calls)
        outs[name] = FIT.reconstruct(fm, kin, src, cfg, FU._fs(free=FU.SAW_FREE),
                                     params0=dict(s_bs=0.5))
        assert len(calls) == n0 + 1                       # made once, at the end
    ref = outs["real"]
    assert ref.record["floor_effect"]["note"].startswith("record only")
    fm = FU.FakeFM()
    FU._install(monkeypatch, fm)
    monkeypatch.setattr(CM, "floor_effect_record", raising)
    with pytest.raises(RuntimeError, match="injected"):       # an error in the record code is not hidden
        FIT.reconstruct(fm, kin, src, cfg, FU._fs(free=FU.SAW_FREE), params0=dict(s_bs=0.5))
    for name in ("garbage",):
        o = outs[name]
        assert o.status == ref.status and o.record["n_solves"] == ref.record["n_solves"]
        np.testing.assert_array_equal(o.theta, ref.theta)
        np.testing.assert_array_equal(o.covariance, ref.covariance)
        np.testing.assert_equal(o.chi2, ref.chi2)
        assert o.params == ref.params


def test_floor_records_cannot_change_a_default_path_fit(monkeypatch):
    """The default q-floor path: a numerical failure of the floor's effect record made inside every assembly
    (``_floor_effect``) and the end-of-fit record (``floor_effect_record``) returning anything leave the fit's status,
    parameters, covariance, chi^2 and solve count bitwise unchanged, and a failed record says so; any other error in
    that record code raises (a defect is not hidden)."""
    ref = _default_fit(monkeypatch)
    assert ref.record["core"]["floor_branch"] == "axis" and ref.record["core"]["acted"]
    assert ref.record["core"]["floor_effect_computed"] is True
    # the fit's own center lands q_min on the floor (the floored model state, before the corrections)
    assert ref.record["core"]["q_floor_met"] is True and 0.0 <= ref.record["core"]["q_min_after"] - 1.0 <= Q_LAND
    assert len(ref.theta) == 3 and np.any(ref.theta != 0.0)

    def raising(*a, **k):
        raise RuntimeError("injected")

    junk = dict.fromkeys(SAW.FLOOR_EFFECT_KEYS, -99.0)
    for name, fe, fer, err in (
            ("effect garbage", lambda *a, **k: dict(acted=False, rho_floor=None, q_floor_met=False), None, KeyError),
            ("effect not a dict", lambda *a, **k: 7, None, TypeError),
            ("end record raising", None, raising, RuntimeError)):
        with monkeypatch.context() as mp:
            if fe is not None:
                mp.setattr(SAW, "_floor_effect", fe)
            if fer is not None:
                mp.setattr(CM, "floor_effect_record", fer)
            with pytest.raises(err):
                _default_fit(mp)
    for name, fe, fer in (("effect raising", raising, None),
                          ("effect junk values", lambda *a, **k: dict(junk, acted=False, rho_floor=0.9), None),
                          ("end record garbage", None, lambda *a, **k: dict(q_axis_achieved=-99.0))):
        with monkeypatch.context() as mp:
            if fe is not None:
                mp.setattr(SAW, "_floor_effect", fe)
            if fer is not None:
                mp.setattr(CM, "floor_effect_record", fer)
            o = _default_fit(mp)
        _assert_same_fit(o, ref)
        c = o.record["core"]
        assert c["acted"] and c["rho_floor"] == ref.record["core"]["rho_floor"], name
        if fe is raising:
            assert c["floor_effect_computed"] is False and np.isnan(c["d_v_loop_rel"]) and c["floor_effect_reason"]
        if fe is not None and name == "effect junk values":
            assert c["d_v_loop_rel"] == -99.0          # junk values stay in the record's own keys only


def test_fit_default_frees_the_correction_amplitude_only():
    assert FIT.FitSettings().free == ("a_corr", "s_press")


