#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: the "auto" rule of the ramp-up term (``fit.FitSettings.ramp_rule = "auto"``, the default;
``fit.RAMP_AUTO_RULE``), on the mocked forward model of ``test_TokaMaker_kinetic_fit_unit`` (no OFT).

* The choice: "held" only for s_meas strictly above ``RAMP_AUTO_MIN_RATE``; "off" at the threshold, below it, for a
  flat or falling current, and with no measured rate (never an error under "auto").
* "auto" choosing "off" is the "off" fit bit for bit, and "auto" choosing "held" the "held" fit bit for bit (every
  fitted number, chi^2, solve count and the record but its ramp block), also with the moves of the anchor target,
  where the choice is made once, by the first fit.
* Deciding costs no solve and does not touch the solver state.
"""
from types import SimpleNamespace

import numpy as np
import pytest

import test_TokaMaker_kinetic_fit_unit as U
from test_TokaMaker_kinetic_fit_unit import _scalar_spec  # noqa: F401  (autouse: the mocked scalar's specification)
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT

#: The mocked model's inductive current at every state [A] and its response to the ramp-up term's rate.
I_IND = 1.0e6
C_RAMP = np.array([0.4, -0.3, 0.2, 0.1])
THR = FIT.RAMP_AUTO_MIN_RATE


def _meas(s):
    return dict(dip_dt_A_per_s=float(s) * I_IND, t_s=0.5)


def _asm(ohmic=0.75 * I_IND, correction=0.25 * I_IND):
    return {"fractions": {}, "currents_A": {"ohmic": ohmic, "correction": correction}}


# ---------------------------------------------------------------- the choice
@pytest.mark.parametrize("s, choice, why", [
    (0.5, "held", "above the threshold"),
    (THR * (1.0 + 1e-12), "held", "above the threshold"),
    (THR, "off", "at or below the threshold"),
    (0.1, "off", "at or below the threshold"),
    (0.0, "off", "flat current"),
    (-0.2, "off", "falling current"),
    (-5.0, "off", "falling current"),
])
def test_auto_choice_by_the_measured_rate(s, choice, why):
    c, reason, dip, i_ind, s_meas = FIT.ramp_auto_choice(_meas(s), _asm())
    assert c == choice and why in reason, (s, c, reason)
    assert dip == float(s) * I_IND and i_ind == I_IND
    assert s_meas == dip / i_ind                     # the "held" arm's own arithmetic


def test_auto_choice_without_a_measured_rate_is_off_and_never_raises():
    for meas, why in ((None, "no ramp_measure"), (dict(unavailable="no PLASMA trace"), "no PLASMA trace")):
        c, reason, dip, i_ind, s_meas = FIT.ramp_auto_choice(meas, _asm())
        assert c == "off" and "no measured rate" in reason and why in reason
        assert dip is None and i_ind is None and s_meas is None
    # no usable inductive current at the first center: "off", not an error
    assert FIT.ramp_auto_choice(_meas(0.5), {"fractions": {}})[0] == "off"
    c, reason, _, _, _ = FIT.ramp_auto_choice(_meas(0.5), _asm(ohmic=-2.0 * I_IND))
    assert c == "off" and "not positive" in reason
    # the "unavailable" form is accepted by the settings and refused by "held" at the fit (its measure is required)
    FIT.FitSettings(ramp_measure=dict(unavailable="x"))
    with pytest.raises(ValueError, match="dip_dt_A_per_s"):
        FIT._ramp_dipdt(dict(unavailable="x"))


# ---------------------------------------------------------------- the fits
def _install(monkeypatch, i_ind=I_IND):
    """The mocked model of ``test_TokaMaker_kinetic_fit_unit._install`` with a ramp-up term: the residual moves by
    ``C_RAMP s_ramp`` and the assembly carries the inductive current.  Every consistent solve is logged."""
    calls = []

    def consistent(fm_, kin, src, params, cfg, start, label, initial_profiles=None):
        calls.append((label, params.get("s_ramp")))
        fm_.n_solves += 3
        fm_.theta_state = params["s_bs"]
        fm_.s_ramp = params.get("s_ramp")
        ii = i_ind(fm_) if callable(i_ind) else i_ind
        asm = _asm(ohmic=0.75 * ii, correction=0.25 * ii)
        if params.get("s_ramp") is not None:
            asm["ramp"] = dict(rule="mock", s_ramp=params["s_ramp"], tau_1_s=0.2)
        solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged",
                                record={"policy": {"verification": {"verdict": "PASS"}}})
        return CM.ConsistentResult(True, "consistent", 3, asm, {"lag": True}, solve, {"passes": [], "reason": None},
                                   0.01)

    def lagged(fm_, lag, kin, src, params, cfg, ip=None, start=None, label=""):
        fm_.n_solves += 1
        fm_.theta_state = params["s_bs"]
        fm_.s_ramp = params.get("s_ramp")
        return SimpleNamespace(converged=True, status="converged"), {}, "converged"

    def residual_vector(fm_, ms, groups, settings, roles):
        scale = fm_.scale[fm_.target] if hasattr(fm_, "scale") else 1.0
        r = U.A[:, 0] * (fm_.theta_state - U.TRUE) + U.B * scale + C_RAMP * float(getattr(fm_, "s_ramp", None) or 0.0)
        return r, [("flux_loop", s) for s in "abcd"], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT._cm, "lagged_solve", lagged)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    monkeypatch.setattr(FIT, "score", lambda *a, **k: SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(FIT, "chi2_under_sigma_convention", lambda tab: {"total": (0.0, 0, 0.0)})
    monkeypatch.setattr(FIT, "constraints_table", lambda *a, **k: {})
    return calls


def _fit(monkeypatch, rule, s, moves=False):
    calls = _install(monkeypatch)
    kin, src = U._kin()
    cfg = CM.CurrentModelSettings(r0=1.0)
    if moves:
        fm = U.FakeFMAnchor([1.0, 0.5, 0.25, 0.6])
        st = FIT.FitSettings(free=U.SAW_FREE, ramp_rule=rule, ramp_measure=_meas(s), **U.ANY_DECREASE)
    else:
        fm = U.FakeFM()
        st = U._fs(free=U.SAW_FREE, ramp_rule=rule, ramp_measure=_meas(s))
    out = FIT.reconstruct(fm, kin, src, cfg, st, params0=dict(s_bs=0.5))
    return out, fm, calls


def _record_without(rec, drop):
    return repr({k: v for k, v in rec.items() if k not in drop and k not in ("wall_s", "center")})


def _same(a, b, drop=("ramp",)):
    (ra, fa, ca), (rb, fb, cb) = a, b
    assert ra.status == rb.status
    assert ra.params == rb.params and ra.free == rb.free
    assert np.array_equal(ra.theta, rb.theta)
    assert np.array_equal(ra.sigma, rb.sigma, equal_nan=True)
    assert np.array_equal(ra.covariance, rb.covariance, equal_nan=True)
    assert repr(ra.chi2) == repr(rb.chi2)
    assert ra.record["n_solves"] == rb.record["n_solves"] and fa.n_solves == fb.n_solves
    assert ca == cb                                   # the same consistent solves, with the same rates
    assert fa.theta_state == fb.theta_state and getattr(fa, "s_ramp", None) == getattr(fb, "s_ramp", None)
    for key in ("iterations", "stopping_summary", "final_stopping_tests", "final_jacobian", "free", "specs",
                "covariance_column_flags"):
        assert repr(ra.record.get(key)) == repr(rb.record.get(key)), key
    af, bf = ra.record.get("anchor_follow"), rb.record.get("anchor_follow")
    if af is not None or bf is not None:
        for key in ("steps", "stop", "n_moves_kept", "n_solves_total"):
            assert repr(af.get(key)) == repr(bf.get(key)), key
    return ra, rb


@pytest.mark.parametrize("moves", (False, True))
@pytest.mark.parametrize("s", (THR, 0.1, 0.0, -0.4))
def test_auto_choosing_off_is_the_off_fit_to_the_bit(monkeypatch, s, moves):
    ra, ro = _same(_fit(monkeypatch, "auto", s, moves), _fit(monkeypatch, "off", s, moves))
    assert "s_ramp" not in ra.params and "ramp_s_meas" not in ra.params
    # the whole record but the ramp block (wall clocks aside); the settings record differs only in the stated rule
    assert _record_without(ra.record, ("ramp", "anchor_follow", "settings")) == \
        _record_without(ro.record, ("ramp", "anchor_follow", "settings"))
    sa, so = dict(ra.record["settings"]), dict(ro.record["settings"])
    assert sa.pop("ramp_rule") == "auto" and so.pop("ramp_rule") == "off" and sa == so
    assert "ramp" not in ro.record
    rp = ra.record["ramp"]
    assert rp["rule"] == "auto" and rp["choice"] == "off" and rp["threshold"] == THR
    assert rp["s_meas"] == s * I_IND / I_IND and "s_ramp" not in rp
    assert ("falling" in rp["reason"]) == (s < 0.0)


@pytest.mark.parametrize("moves", (False, True))
@pytest.mark.parametrize("s", (0.5, 1.2))
def test_auto_choosing_held_is_the_held_fit_to_the_bit(monkeypatch, s, moves):
    ra, rh = _same(_fit(monkeypatch, "auto", s, moves), _fit(monkeypatch, "held", s, moves))
    assert ra.params["s_ramp"] == ra.params["ramp_s_meas"] == s * I_IND / I_IND
    assert _record_without(ra.record, ("ramp", "settings", "anchor_follow")) == \
        _record_without(rh.record, ("ramp", "settings", "anchor_follow"))
    sa, sh = dict(ra.record["settings"]), dict(rh.record["settings"])
    assert sa.pop("ramp_rule") == "auto" and "ramp_measure" not in sa
    assert sh.pop("ramp_rule") == "held" and sh.pop("ramp_measure") == _meas(s) and sa == sh
    rp = ra.record["ramp"]
    assert rp["rule"] == "auto" and rp["choice"] == "held" and rp["threshold"] == THR
    assert "above the threshold" in rp["reason"] and rp["s_meas"] == ra.params["ramp_s_meas"]
    assert rp["final"]["s_ramp"] == ra.params["s_ramp"]
    # the held block itself is the "held" fit's
    for key in ("final", "s_meas", "i_ind_A", "dip_dt_A_per_s", "center0_ramp", "lagged", "source"):
        assert repr(rp.get(key)) == repr(rh.record["ramp"].get(key)), key


def test_auto_decides_without_a_solve(monkeypatch):
    """Off: the consistent solves are those of "off" (none added); held: those of "held" (its re-evaluated first
    center only); with the moves, a first fit that chose "off" keeps every refit "off"."""
    _, _, c_off = _fit(monkeypatch, "off", 0.1, moves=True)
    _, _, c_auto = _fit(monkeypatch, "auto", 0.1, moves=True)
    assert c_auto == c_off and all(r is None for _, r in c_auto)
    _, _, c_held = _fit(monkeypatch, "auto", 0.5, moves=True)
    assert [lab for lab, _ in c_held].count("fit:center0_ramp") == 1


def test_the_moves_keep_the_first_fits_choice(monkeypatch):
    """A first fit that chose "off" keeps every refit "off", although the moved states' inductive current would give
    a rate above the threshold (each refit would otherwise decide again from its own starting state)."""
    calls = _install(monkeypatch, i_ind=lambda fm_: I_IND if fm_.target == 0 else 0.25 * I_IND)
    kin, src = U._kin()
    fm = U.FakeFMAnchor([1.0, 0.5, 0.25, 0.6])
    st = FIT.FitSettings(free=U.SAW_FREE, ramp_measure=_meas(0.2), **U.ANY_DECREASE)
    out = FIT.reconstruct(fm, kin, src, CM.CurrentModelSettings(r0=1.0), st, params0=dict(s_bs=0.5))
    assert out.record["anchor_follow"]["n_moves_kept"] >= 1 and fm.moves >= 2
    assert all(r is None for _, r in calls) and "s_ramp" not in out.params
    assert out.record["ramp"]["choice"] == "off" and out.record["ramp"]["s_meas"] == 0.2


def test_auto_record_states_a_missing_rate(monkeypatch):
    _install(monkeypatch)
    kin, src = U._kin()
    st = U._fs(free=U.SAW_FREE)                       # the defaults: "auto", no measure
    assert st.ramp_rule == "auto" and st.ramp_measure is None
    out = FIT.reconstruct(U.FakeFM(), kin, src, CM.CurrentModelSettings(r0=1.0), st, params0=dict(s_bs=0.5))
    rp = out.record["ramp"]
    assert rp["choice"] == "off" and "no measured rate" in rp["reason"] and rp["s_meas"] is None
    assert out.status == "converged" and "s_ramp" not in out.params
