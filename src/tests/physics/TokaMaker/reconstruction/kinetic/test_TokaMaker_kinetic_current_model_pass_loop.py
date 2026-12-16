#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the pass-consistency loop's Anderson safeguard
(``current_model.consistent_solve``), on a mocked model (no solver).

The equilibrium solve and the model evaluation are replaced by a fixed map ``G`` of the comparison-grid profile
(the "solve" stores its input; the next "assembly" returns ``G`` of it), so the loop is a fixed-point iteration whose
residuals are known.  Checked: the history is restarted -- and that pass takes the plain input -- exactly on the
passes whose residual max-norm grew against the previous pass's after a MIXED input (growth after a plain input does
not restart: on a map whose plain passes diverge the mixing is what converges); the loop still stops by the unchanged
criterion
(``max |j_k - j_{k-1}| / max |j_k| < pass_tol`` with the other consistency tests) at the map's fixed point; plain
passes never restart.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM

N = 24
RHO = np.linspace(0.0, 1.0, N)
XSTAR = 1.0 + np.cos(2.0 * RHO)
# a contraction with rotating, unequal modes and a non-smooth part: plain passes converge, Anderson's affine model is
# wrong near the kink, so residuals grow on some passes
_ROT = np.zeros((N, N))
for _i in range(0, N - 1, 2):
    c, s = np.cos(1.0), np.sin(1.0)
    _ROT[_i:_i + 2, _i:_i + 2] = 0.8 * np.array([[c, -s], [s, c]])
_ROT[N - 1, N - 1] = -0.7


def G(x):
    d = x - XSTAR
    return XSTAR + _ROT @ d + 0.3 * np.abs(d) * np.sign(RHO - 0.5)


class FakeFM:
    def __init__(self):
        self.state = XSTAR + 0.3 * np.sin(7.0 * RHO)
        self.inputs = []
        self.gs = None
        self.n_solves = 0

    def solve(self, j, p, ip, init="keep", label=""):
        self.state = np.asarray(j[1], float).copy()
        self.inputs.append(self.state.copy())
        self.n_solves += 1
        return SimpleNamespace(converged=True, status="converged", record={"attempts": [{"its": 1}]}, wall_s=0.0,
                               stats=dict(R_axis=1.7, Z_axis=0.0, l_i=1.0, q_0=1.0, Ip=1.0))

    def snapshot(self):
        return self.state.copy()

    def restore(self, snap):
        self.state = snap.copy()

    def update_probe_correction(self):
        return 0.0


def _install(monkeypatch, fm):
    monkeypatch.setattr(CM, "evaluate_geometry", lambda gs, kin, cfg, hold=None: dict(wall_s=0.0))

    def assemble(lag, kin, src, params, cfg, ip):
        out = G(fm.state)
        return dict(wall_s=0.0, fractions={}, sawtooth={}, knots={"n": N}, jphi_cmp=out, jphi=out,
                    x=RHO, rho_knots=RHO, rho_cmp=RHO, p=np.zeros(N))

    monkeypatch.setattr(CM, "assemble", assemble)
    monkeypatch.setattr(CM, "q_check", lambda lag, asm, stats, cfg: dict(passed=True, max_rel=0.0))


@pytest.mark.parametrize("accel", ["anderson", "none"])
def test_history_restarts_exactly_when_the_residual_grows(monkeypatch, accel):
    fm = FakeFM()
    _install(monkeypatch, fm)
    cfg = CM.CurrentModelSettings(r0=1.0, max_passes=200, pass_acceleration=accel)
    res = CM.consistent_solve(fm, None, None, {}, cfg, ip=1.0)
    assert res.converged and res.status == "consistent"
    # the unchanged criterion stopped it, at the map's fixed point
    last = res.record["passes"][-1]
    assert last["dj"] < cfg.pass_tol
    np.testing.assert_allclose(fm.state, XSTAR, rtol=0, atol=1e-3)
    # residual of pass k: the assembled profile minus the input of the previous solve
    recs = res.record["passes"]
    xs = fm.inputs
    restarts = [bool(r.get("anderson_restart")) for r in recs]
    if accel == "none":
        assert not any(restarts)
        return
    r = [np.max(np.abs(G(xs[k - 1]) - xs[k - 1])) for k in range(1, len(xs))]       # residual seen at pass k
    for k in range(2, len(xs)):
        grew = bool(r[k - 1] > r[k - 2]) and bool(recs[k - 1].get("anderson_mixed"))
        assert restarts[k] == grew, (k, r[k - 2], r[k - 1])
        if grew:
            assert recs[k]["anderson_mixed"] is False
    assert any(restarts) and any(r_.get("anderson_mixed") for r_ in recs)


def test_growth_after_a_plain_input_does_not_restart(monkeypatch):
    """A map whose plain passes DIVERGE (an eigenvalue -1.5): the plain loop fails, the mixing converges it, and no
    restart is made on the growth of the plain passes before the first mixture."""
    global G
    saved = G

    def expanding(x):
        return XSTAR - 1.5 * (x - XSTAR)

    try:
        G = expanding
        out = {}
        for accel in ("anderson", "none"):
            fm = FakeFM()
            _install(monkeypatch, fm)
            out[accel] = CM.consistent_solve(fm, None, None, {}, CM.CurrentModelSettings(r0=1.0, pass_acceleration=accel),
                                             ip=1.0)
        assert out["none"].status == "max_passes"
        assert out["anderson"].status == "consistent"
        recs = out["anderson"].record["passes"]
        first_mixed = next(i for i, r_ in enumerate(recs) if r_.get("anderson_mixed"))
        assert not any(r_.get("anderson_restart") for r_ in recs[:first_mixed + 1])
    finally:
        G = saved


def test_probe_change_has_its_own_threshold(monkeypatch):
    """The probe-correction change between passes is tested against ``probe_tol_sigma`` (probe sigmas), not against
    the current criterion ``pass_tol``: a constant change of 5e-5 sigma keeps the loop from stopping at the default
    threshold (1e-5, the default of ``pass_tol`` too) and lets it stop at 1e-4 with ``pass_tol`` unchanged."""
    def run(cfg):
        fm = FakeFM()
        fm.update_probe_correction = lambda: 5.0e-5
        _install(monkeypatch, fm)
        return CM.consistent_solve(fm, None, None, {}, cfg, ip=1.0)

    dflt = CM.CurrentModelSettings(r0=1.0, max_passes=200)
    assert dflt.probe_tol_sigma == dflt.pass_tol == 1.0e-5
    assert run(dflt).status == "max_passes"
    loose = CM.CurrentModelSettings(r0=1.0, max_passes=200, probe_tol_sigma=1.0e-4)
    res = run(loose)
    assert res.status == "consistent" and res.record["passes"][-1]["dj"] < loose.pass_tol == 1.0e-5
    assert res.record["criterion"]["probe_tol_sigma"] == 1.0e-4


def test_reference_radius_is_checked():
    """``r0``: None until the device value is filled in (a consistent solve then refuses before any solve), otherwise
    a finite number > 0."""
    for bad in (0.0, -1.7, float("nan"), float("inf"), True, "1.7"):
        with pytest.raises(ValueError, match="r0"):
            CM.CurrentModelSettings(r0=bad)
    assert CM.CurrentModelSettings().r0 is None and CM.CurrentModelSettings(r0=1.7).r0 == 1.7
    fm = FakeFM()
    with pytest.raises(ValueError, match="r0"):
        CM.consistent_solve(fm, None, None, {}, CM.CurrentModelSettings(), ip=1.0)
    assert fm.n_solves == 0


@pytest.mark.parametrize("marked", [False, True])
def test_supplied_state_reaches_every_pass_and_leaves_the_loop_unchanged(monkeypatch, marked):
    """A state function is called once per pass on that pass's geometry (with the parameters when it applies the
    state depends on them, ``takes_parameters``) and its state is what the pass assembles with; with an assembly
    that does not read the state, the loop is the loop without a state function, pass for pass."""
    runs = []
    for with_state in (False, True):
        fm = FakeFM()
        _install(monkeypatch, fm)
        plain = CM.assemble
        seen = []

        def assemble(lag, kin, src, params, cfg, ip, state=None, plain=plain, seen=seen):
            seen.append(state)
            return plain(lag, kin, src, params, cfg, ip)

        monkeypatch.setattr(CM, "assemble", assemble)
        calls = []
        params = dict(s_bs=1.0)
        if marked:
            def state_fn(lag, p=None):
                calls.append((lag["wall_s"], p))
                return ("state", len(calls))
            state_fn.takes_parameters = True
        else:
            def state_fn(lag):
                calls.append((lag["wall_s"], None))
                return ("state", len(calls))
        cfg = CM.CurrentModelSettings(r0=1.0, max_passes=200)
        res = CM.consistent_solve(fm, None, None, params, cfg, ip=1.0, state_fn=state_fn if with_state else None)
        assert res.converged
        if with_state:
            assert len(calls) == len(seen) == len(res.record["passes"])
            assert seen == [("state", k + 1) for k in range(len(seen))]
            assert all(p == params for _, p in calls) if marked else all(p is None for _, p in calls)
        else:
            assert calls == [] and all(s is None for s in seen)
        runs.append([pr.get("dj") for pr in res.record["passes"]])
    assert runs[0] == runs[1]
