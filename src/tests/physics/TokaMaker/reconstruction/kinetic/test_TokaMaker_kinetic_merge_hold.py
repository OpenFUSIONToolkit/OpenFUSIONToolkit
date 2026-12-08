#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the keep/drop decision of the source-point merge held for one consistent
solve (``coordinates.MergeHold``; no solver; stub geometry and a stand-in forward model).

Checked: the first merge of a grid is the rule's, bit for bit; later merges keep the decision while the rule points
move; the guard removes a kept rule point that comes within NEAR_DUPLICATE_GAP of a source point, for the rest of the
solve; a closed hold answers with its decision and records nothing.  In the pass-consistency loop, a constructed near
pair (a rule point whose distance to a source point crosses min_gap with the state the solve produces): the rule
applied afresh on every pass alternates the knot count and never becomes consistent; the held decision converges in
three passes and records the pass that the rule would have decided differently; a new consistent solve decides afresh;
a geometry whose merge kept a held decision is not handed to the next solve.  Without a near pair the held decision
gives the rule's grids, knots, profiles and pass count exactly.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import coordinates as CO
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import speed as SP
import test_TokaMaker_kinetic_source_points as SPT

GAP = CO.KnotSettings().min_gap
C = 0.99
N_RULE = 129                    # the knot rule's and (here) the physics grid's points uniform in rho
R0 = 124 / 128                  # a rule point of both grids (rho)
P0 = R0 ** 2                    # its psi_N at state 0
D = 1.0e-6                      # its psi_N displacement per unit of state
NEAR = P0 + 1.5 * GAP           # a source point 1.5 min_gap from it at state 0, 0.5 min_gap at state 1
N = 12


class RuleEveryPass(CO.MergeHold):
    """The earlier behavior for comparison: the rule decides afresh on every merge."""

    def merge(self, name, *a, **kw):
        self.removed.pop(name, None)
        return super().merge(name, *a, **kw)


# ------------------------------------------------------------------------------------------------ the hold itself
def test_first_merge_is_the_rule_and_later_merges_hold():
    base = np.linspace(0.0, 1.0, 11)
    ri = np.arange(base.size)
    sp = np.array([0.3 + 1.5 * GAP, 0.55, 0.7 + 0.2 * GAP])
    h = CO.MergeHold()
    g0, r0, h0, rm0 = h.merge("knots", base, ri, sp, GAP)
    want, wr = CO.merge_points(base, sp, GAP)
    np.testing.assert_array_equal(g0, want)                      # the first merge is the rule's, bit for bit
    assert r0 == wr and h0 == dict(state="decided", n_rule_points_removed=1, n_differ=0, n_guard_removed=0)
    assert list(rm0) == [7]
    # the rule points move: 0.3 comes within min_gap (the rule would remove it), 0.7 leaves it (the rule would keep it)
    moved = base.copy()
    moved[3] += 1.0 * GAP
    moved[7] -= 2.0 * GAP
    g1, r1, h1, rm1 = h.merge("knots", moved, ri, sp, GAP)
    assert moved[3] in g1 and moved[7] not in g1 and np.all(np.diff(g1) > 0) and np.all(np.isin(sp, g1))
    assert h1 == dict(state="held", n_rule_points_removed=1, n_differ=2, n_guard_removed=0) and list(rm1) == [7]
    # crossing the source point keeps the grid strictly increasing
    moved[3] = sp[0] + 0.5 * GAP
    g2, _, h2, _ = h.merge("knots", moved, ri, sp, GAP)
    assert moved[3] in g2 and np.all(np.diff(g2) > 0) and h2["n_guard_removed"] == 0
    s = h.summary()["knots"]
    assert (s["merges"], s["merges_differing"], s["max_n_differ"], s["n_rule_points_removed"]) == (3, 2, 2, 1)
    assert "rule" in h.summary()


def test_guard_removes_a_kept_point_next_to_a_source_point_for_the_rest_of_the_solve():
    base = np.linspace(0.0, 1.0, 11)
    ri = np.arange(base.size)
    sp = np.array([0.3 + 1.5 * GAP])
    h = CO.MergeHold()
    h.merge("physics_grid", base, ri, sp, GAP)                           # 0.3 kept
    moved = base.copy()
    moved[3] = sp[0] - 0.5 * CO.NEAR_DUPLICATE_GAP                       # one surface with the source point
    g, _, hr, rm = h.merge("physics_grid", moved, ri, sp, GAP)
    assert moved[3] not in g and hr["n_guard_removed"] == 1 and hr["n_differ"] == 0 and list(rm) == [3]
    g2, _, hr2, _ = h.merge("physics_grid", base, ri, sp, GAP)           # back where it was: still removed
    assert base[3] not in g2 and hr2 == dict(state="held", n_rule_points_removed=1, n_differ=1, n_guard_removed=0)
    assert h.summary()["physics_grid"]["n_guard_removed"] == 1
    # exactly on the source point: removed by the guard as well (never two points at one place)
    h3 = CO.MergeHold()
    h3.merge("physics_grid", base, ri, sp, GAP)
    on = base.copy()
    on[3] = sp[0]
    g3, _, hr3, _ = h3.merge("physics_grid", on, ri, sp, GAP)
    assert np.all(np.diff(g3) > 0) and hr3["n_guard_removed"] == 1


def test_a_closed_hold_answers_with_its_decision_and_records_nothing():
    base = np.linspace(0.0, 1.0, 11)
    ri = np.arange(base.size)
    sp = np.array([0.3 + 1.5 * GAP])
    h = CO.MergeHold()
    h.merge("knots", base, ri, sp, GAP)
    h.close()
    before = h.summary()
    moved = base.copy()
    moved[3] += GAP
    g, _, hr, _ = h.merge("knots", moved, ri, sp, GAP)
    assert moved[3] in g and hr["state"] == "held" and h.summary() == before
    g2, _, hr2, _ = h.merge("physics_grid", moved, ri, sp, GAP)          # not decided before closing: the rule
    assert moved[3] not in g2 and hr2["state"] == "decided" and "physics_grid" not in h.summary()


def test_knots_and_physics_grid_without_a_hold_are_unchanged():
    m = SPT._analytic_rho_map()
    sp = np.linspace(0.9013, 0.9893, 37)
    a, ra = CO.solver_knots(m, source_psin=sp)
    b, rb = CO.solver_knots(m, source_psin=sp, hold=CO.MergeHold())
    np.testing.assert_array_equal(a, b)
    assert "hold" not in ra["source_points"] and rb["source_points"].pop("hold")["state"] == "decided" and ra == rb


# ------------------------------------------------------------------------------------------------ in the pass loop
class FakeFM:
    """A forward model whose state is the knot value it was last given, minus 1."""

    def __init__(self, s=0.0):
        self.state = float(s)
        self.n_solves = 0

    def solve(self, j, p, ip, init="keep", label=""):
        self.state = float(np.asarray(j[1], float)[0]) - 1.0
        self.n_solves += 1
        return SimpleNamespace(converged=True, status="converged", record={"attempts": [{"its": 1}]}, wall_s=0.0,
                               stats=dict(R_axis=1.7, Z_axis=0.0, l_i=1.0, q_0=1.0, Ip=1.0))

    def snapshot(self):
        return SimpleNamespace(state=self.state)

    def restore(self, snap):
        self.state = snap.state

    def set_psi(self, psi):
        self.state = float(psi)

    def update_probe_correction(self):
        return 0.0


def _rmap(s):
    w = lambda r: r ** 2 * (1.0 - r ** 2) / (P0 * (1.0 - P0))            # noqa: E731 -- 1 at R0, 0 at 0 and 1
    return SimpleNamespace(psin_of_rho=lambda r: np.asarray(r, float) ** 2 + s * D * w(np.asarray(r, float)),
                           rho_of_psin=lambda p: np.sqrt(np.clip(np.asarray(p, float), 0.0, 1.0)), psi_n_edge=C)


def _install(monkeypatch, fm):
    """Stub geometry whose map follows the stand-in solver's state; an assembly whose profile is 2 when the rule point
    at R0 is a knot and 1 when it is not (the two branches of the pass map)."""
    gs = SPT._patch_geometry(monkeypatch, c=C)
    gs.fm = fm
    monkeypatch.setattr(CM, "rho_map_from_geometry", lambda g, l: _rmap(fm.state))
    seen = []

    def assemble(lag, kin, src, params, cfg, ip):
        xk, krec = CO.solver_knots(lag["rho_map"], cfg.knot_settings, source_psin=lag.get("source_psin"),
                                   hold=lag.get("merge_hold"))
        pt = float(lag["rho_map"].psin_of_rho(np.array([R0]))[0])
        in_knots = bool(np.any(np.abs(xk - pt) < 1e-12))
        in_grid = bool(np.any(np.abs(lag["phys"]["psi_n"] - pt) < 1e-12))
        seen.append((in_knots, in_grid, xk.size))
        out = np.full(N, 2.0 if in_knots else 1.0)
        return dict(wall_s=0.0, fractions={}, sawtooth={}, knots=krec, jphi_cmp=out, jphi=out, x=np.linspace(0, 1, N),
                    rho_knots=np.linspace(0, 1, N), rho_cmp=np.linspace(0, 1, N), p=np.zeros(N), xk=xk)

    monkeypatch.setattr(CM, "assemble", assemble)
    monkeypatch.setattr(CM, "q_check", lambda lag, asm, stats, cfg: dict(passed=True, max_rel=0.0))
    return gs, seen


def _cfg():
    return CM.CurrentModelSettings(r0=1.0, n_model_rho=N_RULE, max_passes=12, pass_acceleration="none",
                                   knot_settings=CO.KnotSettings(n_knots=N_RULE))


def _solve(monkeypatch, sp, s0=0.0, hold_class=None):
    if hold_class is not None:
        monkeypatch.setattr(CM, "MergeHold", hold_class)
    fm = FakeFM(s0)
    gs, seen = _install(monkeypatch, fm)
    fm.gs = gs
    kin = SPT._kin(source_points=np.asarray(sp, float))
    res = CM.consistent_solve(fm, kin, None, {}, _cfg(), ip=1.0)
    return res, seen, fm, kin


def test_near_pair_alternates_under_the_rule_every_pass(monkeypatch):
    res, seen, fm, _ = _solve(monkeypatch, [0.95, NEAR, 0.97], hold_class=RuleEveryPass)
    assert not res.converged and res.status == "max_passes"
    knots = [p["n_knots"] for p in res.record["passes"]]
    assert len(set(knots)) == 2 and all(a != b for a, b in zip(knots, knots[1:]))   # the count flips every pass
    assert [s[0] for s in seen] == [s[1] for s in seen]                  # both grids flip together


def test_near_pair_is_stable_with_the_held_decision(monkeypatch):
    res, seen, fm, kin = _solve(monkeypatch, [0.95, NEAR, 0.97])
    assert res.converged and res.status == "consistent" and res.passes == 2       # pass 2 is the consistency test
    assert all(s[0] and s[1] for s in seen) and len(set(s[2] for s in seen)) == 1   # kept on every pass, both grids
    assert fm.state == 1.0                                               # the rule would remove it in this state
    p = res.record["passes"]
    assert p[0]["merge_hold"]["knots"] == dict(state="decided", n_rule_points_removed=0, n_differ=0,
                                               n_guard_removed=0)
    assert p[2]["merge_hold"]["physics_grid"] == dict(state="held", n_rule_points_removed=0, n_differ=1,
                                                      n_guard_removed=0)
    mh = res.record["merge_hold"]
    for g in ("physics_grid", "knots"):
        assert (mh[g]["merges"], mh[g]["merges_differing"], mh[g]["max_n_differ"]) == (3, 2, 1)
        assert mh[g]["n_rule_points_removed"] == 0 and mh[g]["n_guard_removed"] == 0
    # the final geometry kept a decision the rule would not take on its state: it is not handed to a next solve
    snap = fm.snapshot()
    with SP.speed_scope(SP.SpeedSettings()):
        assert CM._handed_geometry(snap, CM.final_geometry_of(res, snap), kin, res.final_geometry["cfg"]) is None
    assert not res.lag["merge_hold"].is_open                             # closed when the solve returned
    # a new consistent solve decides afresh: from state 1 the rule removes the point, and that decision holds
    res2 = CM.consistent_solve(fm, kin, None, {}, _cfg(), ip=1.0)
    assert res2.converged and fm.state == 0.0
    assert res2.record["merge_hold"]["knots"]["n_rule_points_removed"] == 1


def test_without_a_near_pair_the_held_decision_is_the_rule(monkeypatch):
    sp = [0.95, P0 + 5.0e-4, 0.97]
    res, seen, fm, _ = _solve(monkeypatch, sp)
    mp = monkeypatch.context()
    with mp as m2:
        ref, seen_ref, fm_ref, _ = _solve(m2, sp, hold_class=RuleEveryPass)
    assert res.converged and ref.converged and res.passes == ref.passes and fm.state == fm_ref.state
    assert seen == seen_ref
    np.testing.assert_array_equal(res.assembly["xk"], ref.assembly["xk"])
    np.testing.assert_array_equal(res.lag["phys"]["psi_n"], ref.lag["phys"]["psi_n"])
    np.testing.assert_array_equal(res.assembly["jphi"], ref.assembly["jphi"])
    assert res.record["merge_hold"]["knots"]["merges_differing"] == 0
    strip = lambda ps: [{k: v for k, v in p.items() if k != "merge_hold" and not k.endswith("wall_s")}   # noqa: E731
                        for p in ps]
    assert strip(res.record["passes"]) == strip(ref.record["passes"])
    snap = fm.snapshot()                                                 # a merge the rule takes: handed as before
    fg = CM.final_geometry_of(res, snap)
    with SP.speed_scope(SP.SpeedSettings()):
        assert CM._handed_geometry(snap, fg, fg["kin"], fg["cfg"]) is not None
        # the hand-off: pass 0 takes the handed merge as this solve's decision (seeded), no extra evaluation
        res3 = CM.consistent_solve(fm, fg["kin"], None, {}, fg["cfg"], ip=1.0, start=snap, start_geometry=fg)
    assert res3.converged and res3.record["merge_hold"]["physics_grid"]["seeded"] is True
    assert res3.record["passes"][0]["merge_hold"]["physics_grid"]["state"] == "decided"
    assert res3.record["merge_hold"]["physics_grid"]["merges_differing"] == 0
    assert res3.lag["merge_hold"] is not res.lag["merge_hold"]


def test_no_source_points_no_hold_record(monkeypatch):
    fm = FakeFM(0.0)
    gs, _ = _install(monkeypatch, fm)
    fm.gs = gs
    res = CM.consistent_solve(fm, SPT._kin(), None, {}, _cfg(), ip=1.0)
    assert res.converged and "merge_hold" not in res.record
    assert all("merge_hold" not in p for p in res.record["passes"]) and "merge_hold" not in res.lag
