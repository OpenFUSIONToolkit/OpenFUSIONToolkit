#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the source points of the kinetic inputs (the producer's own points)
merged into the physics grid and the solver knots (no solver; synthetic inputs and stub geometry).

Checked: the merge rule (every source point kept exactly, the uniform neighbor removed, two close source points both
kept, an end of the base grid yields to a point closer than min_gap: a file starting at 3.6e-24 or ending
1e-13 below 1 is the grid's end and the PCHIP slope there is not zeroed, a file starting at exactly 0 gives the same
grid as before); the knots with source points (each one a knot, the rule's points near them removed, the edge
and layer knots unchanged) and without them (the earlier knots, bit for bit); the physics grid with source points on
psi_N and on rho_tor,norm and without them; the assembly's knots; the inputs' own checks.
"""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

from OpenFUSIONToolkit.TokaMaker.kinetic import coordinates as CO
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import kinetics as KI
import test_TokaMaker_kinetic_current_model_corrections as LR

C = 0.995
GAP = CO.KnotSettings().min_gap
TI_COV = dict(points=dict(value=[2.0e3, 1.0e3], psi_N=[0.1, 0.6]), core_psi_n_max=None)


def _analytic_rho_map():
    x = np.linspace(0.0, 1.0, 401)
    s = (x + 0.5 * x ** 2) / 1.5
    return CO.RhoMap(x, np.sqrt(s), C, (C + 0.5 * C ** 2) / 1.5, 1.0)


# ------------------------------------------------------------------------------------------------ the merge rule
def test_merge_keeps_every_point_and_removes_the_uniform_neighbor():
    base = np.linspace(0.0, 1.0, 11)
    pts = np.array([0.3 + 0.3 * GAP, 0.55, 0.7])            # near 0.3 (removed), between, exactly on 0.7
    grid, rec = CO.merge_points(base, pts, GAP)
    assert np.all(np.isin(pts, grid)) and np.all(np.diff(grid) > 0)
    assert 0.3 not in grid and grid[0] == 0.0 and grid[-1] == 1.0
    assert rec["n_points"] == 3 and rec["n_base_removed"] == 2 and rec["n"] == 11 - 2 + 3
    # a uniform point exactly at the gap stays (closer than min_gap is removed)
    g2, r2 = CO.merge_points(base, [0.4 + 2 * GAP], GAP)
    assert 0.4 in g2 and r2["n_base_removed"] == 0


def test_merge_keeps_two_close_points_and_the_ends_yield():
    base = np.linspace(0.0, 1.0, 11)
    pts = np.array([0.5, 0.5 + 0.1 * GAP, 1.0 - 0.5 * GAP, 0.2 * GAP])
    grid, rec = CO.merge_points(base, pts, GAP)
    assert np.all(np.isin(pts, grid)) and np.all(np.diff(grid) > 0)
    assert grid[0] == 0.2 * GAP and grid[-1] == 1.0 - 0.5 * GAP          # the ends yield to the points
    assert rec["ends_yielded"] == [True, True]
    assert rec["min_spacing"] < GAP and rec["n_base_removed"] == 3        # 0.5 (equal to a point) and both ends
    kept, rk = CO.merge_points(base, pts, GAP, protect=np.isin(base, [0.0, 1.0]))   # a caller's own protection
    assert kept[0] == 0.0 and kept[-1] == 1.0 and rk["ends_yielded"] == [False, False]
    with pytest.raises(ValueError, match="min_gap"):
        CO.merge_points(base, pts, 0.0)
    g0, r0 = CO.merge_points(base, [], GAP)
    assert np.array_equal(g0, base) and r0["n_base_removed"] == 0


def _resampled(grid, fx, f):
    """Values on ``grid`` the way the front end resamples a file: the ends clipped to the file's first and last
    point (a uniform 0 then carries the file's first value)."""
    return f(np.clip(grid, fx[0], fx[-1]))


@pytest.mark.parametrize("end", ["first", "last"])
def test_end_yields_to_a_file_point_next_to_it(end):
    """A file whose first point is 3.6e-24 (last point 1 - 1e-13): the grid starts (ends) at that file point, not at
    the uniform 0 (1) beside it, and the PCHIP slope of a smooth profile there is the profile's own, not 0."""
    f = lambda x: 2.0 - x - 0.5 * x ** 2                                   # slope -1 at 0, -2 at 1
    fx = np.linspace(0.0, 1.0, 37)
    if end == "first":
        fx[0] = 3.6e-24
    else:
        fx[-1] = 1.0 - 1e-13
    base = np.linspace(0.0, 1.0, 201)
    grid, rec = CO.merge_points(base, fx, GAP)
    i, want = (0, -1.0) if end == "first" else (-1, -2.0)
    assert grid[i] == fx[i] and np.all(np.isin(fx, grid))
    assert rec["ends_yielded"] == [True, True]                    # one end met by a file point at it, one beside it
    assert rec["n_base_removed"] == 5 and grid.size == 201 - 5 + 37   # 0, 0.25, 0.5, 0.75, 1 (file points there)
    slope = PchipInterpolator(grid, _resampled(grid, fx, f)).derivative()(grid[i])
    assert abs(slope - want) < 0.01 * abs(want)
    old, _ = CO.merge_points(base, fx, GAP, protect=np.isin(base, [0.0, 1.0]))      # the earlier rule: ends kept
    assert PchipInterpolator(old, _resampled(old, fx, f)).derivative()(old[i]) == 0.0   # the defect it had
    # the kinetic inputs on that grid: accepted, and psi_N = 0 / 1 read at the grid's end
    ne = 5e19 * _resampled(grid, fx, f)
    te = 3e3 * (1.05 - grid ** 2) + 50
    k = KI.assemble_kinetic_inputs(grid, ne, te, te, zeff_candidates={"vb": ("zeff", np.full(grid.size, 1.8))},
                                   zeff_source="vb", z_imp=6.0, coordinate="psi_n", n_fast="none",
                                   ti_coverage=TI_COV, source_points=fx)
    at = k.profiles_at(psi_n=np.array([0.0, 1.0]))["ne"]
    assert at[0] == ne[0] and abs(at[1] / ne[-1] - 1.0) < 1e-14     # the last node through PCHIP's last interval


def test_file_starting_at_zero_gives_the_same_grid():
    """A file starting at exactly 0 and ending at exactly 1: the grid is the one of the earlier rule (ends kept),
    bit for bit; only the record says the ends were met by file points."""
    fx = np.concatenate(([0.0], np.sort(np.random.default_rng(3).uniform(0.0, 1.0, 40)), [1.0]))
    base = np.linspace(0.0, 1.0, 201)
    grid, rec = CO.merge_points(base, fx, GAP)
    old, rold = CO.merge_points(base, fx, GAP, protect=np.isin(base, [0.0, 1.0]))
    assert np.array_equal(grid, old) and grid[0] == 0.0 and grid[-1] == 1.0
    assert rec["ends_yielded"] == [True, True] and rec["n_base_removed"] == rold["n_base_removed"] + 2


# ------------------------------------------------------------------------------------------------ solver knots
@pytest.mark.parametrize("rule", CO.KNOT_RULES)
def test_knots_carry_every_source_point(rule):
    m = _analytic_rho_map()
    s = CO.KnotSettings(rule=rule)
    x0, r0 = CO.solver_knots(m, s)
    sp = np.concatenate((np.linspace(0.9013, 0.9893, 37), [x0[(x0 > 0.95) & (x0 < C)][0] + 0.5 * GAP, 0.97 + 0.2 * GAP,
                                                      0.97, C]))
    x, rec = CO.solver_knots(m, s, source_psin=sp)
    assert x[0] == 0.0 and x[-1] == 1.0 and np.all(np.diff(x) > 0)
    assert np.all(np.isin(sp, x))                                         # every source point is a knot
    np.testing.assert_array_equal(x[x > C], x0[x0 > C])                   # layer knots and 1 unchanged
    assert C in x and np.array_equal(x[x < 0.9], x0[x0 < 0.9])            # the core below the window unchanged
    kept = x0[(x0 < C) & ~np.isin(x0, x)]
    assert all(np.min(np.abs(sp - v)) < GAP for v in kept)               # a rule knot is removed only near a point
    sr = rec["source_points"]
    assert sr["n_merged"] == np.unique(sp).size and sr["on_knots"] == np.unique(sp).size
    assert sr["n_rule_points_removed"] == kept.size and rec["n"] == x.size
    assert rec["min_spacing_psin"] < GAP                                  # the two close points are both kept
    with pytest.raises(ValueError, match="inside"):
        CO.solver_knots(m, s, source_psin=[0.998])


def test_knots_refuse_a_source_point_next_to_0():
    """The knots start at exactly 0: a source point closer than min_gap to 0 without being 0 is refused (it would
    zero the axis slope); 0 itself is accepted."""
    rm = _analytic_rho_map()
    with pytest.raises(ValueError, match="knot 0"):
        CO.solver_knots(rm, source_psin=[3.6e-24, 0.95])
    x, _ = CO.solver_knots(rm, source_psin=[0.0, 0.95])
    assert x[0] == 0.0 and x[1] > GAP and 0.95 in x


def test_knots_without_source_points_are_the_earlier_knots():
    m = _analytic_rho_map()
    for rule in CO.KNOT_RULES:
        a, ra = CO.solver_knots(m, CO.KnotSettings(rule=rule))
        b, rb = CO.solver_knots(m, CO.KnotSettings(rule=rule), source_psin=None)
        assert np.array_equal(a, b) and ra == rb and "source_points" not in ra


def test_assembly_knots_carry_the_source_points():
    lag, kin, src = LR._fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=LR.GEO.R0)
    a0 = CM.assemble(lag, kin, src, {}, cfg, LR.IP0)
    assert "source_points" not in a0["knots"] and "physics_grid" not in a0
    sp = np.linspace(0.9, 0.99, 25)
    lag2 = dict(lag, source_psin=sp, physics_grid=dict(n_merged=25))
    a1 = CM.assemble(lag2, kin, src, {}, cfg, LR.IP0)
    assert np.all(np.isin(sp, a1["x"])) and a1["knots"]["source_points"]["n_merged"] == 25
    assert a1["physics_grid"] == dict(n_merged=25) and np.all(np.isfinite(a1["jphi"]))
    assert a1["x"].size > a0["x"].size
    np.testing.assert_array_equal(a1["rho_cmp"], a0["rho_cmp"])           # the comparison grid is not touched


# ------------------------------------------------------------------------------------------------ physics grid
def _kin(coordinate="psi_n", source_points=None, placement="psi_n", add=True):
    x = np.linspace(0.0, 1.0, 51)
    if source_points is not None and add:
        x = np.unique(np.concatenate((x, source_points)))
    ne = 5e19 * (1.1 - 0.6 * x ** 2)
    te = 3e3 * (1.05 - x ** 2) + 50
    ti = 2.5e3 * (1.05 - x ** 2) + 60
    return KI.assemble_kinetic_inputs(x, ne, te, ti, zeff_candidates={"vb": ("zeff", 1.8 + 0.4 * x)},
                                      zeff_source="vb", z_imp=6.0, coordinate=coordinate, n_fast="none",
                                      ti_coverage=TI_COV, placement=placement, source_points=source_points)


def _patch_geometry(monkeypatch, c=0.99):
    layer = SimpleNamespace(psi_n=np.linspace(c, 1.0, 5))
    xs = np.linspace(0.01, c, 50)
    geom = SimpleNamespace(meta=dict(outer_layer_geometry=layer, psi_n_edge=c, psi_n_samples=xs, rho_samples=np.sqrt(xs)))
    rmap = SimpleNamespace(psin_of_rho=lambda r: np.asarray(r, float) ** 2,
                           rho_of_psin=lambda p: np.sqrt(np.asarray(p, float)))
    monkeypatch.setattr(CM, "from_tokamaker", lambda gs, r0, **kw: geom)
    monkeypatch.setattr(CM, "rho_map_from_geometry", lambda g, l: rmap)
    monkeypatch.setattr(CM, "solver_jdotb", lambda gs, ge, te, ti, ne, ni, zeff, F, **kw: (
        np.asarray(te, float) * 0.0 + 1.0, {}, dict(f_t=np.full(len(ge), 0.3), eps=np.full(len(ge), 0.2))))
    monkeypatch.setattr(CM, "neoclassical_conductivity", lambda ne, te, *a, **kw: (np.asarray(te, float) * 1e3, {}))

    def fsa(psi):
        one = np.ones(len(psi))
        return {"F": one, "<1/R^2>": one, "<Bp^2>": one, "q": one, "<1/R>": one, "<R>": one, "R_min": one,
                "R_max": one, "psi_axis": 0.2, "psi_boundary": 0.1}

    return SimpleNamespace(get_fsa=fsa, get_q=lambda psi: (None, np.ones(len(psi))))


def test_physics_grid_carries_the_source_points_in_the_window(monkeypatch):
    gs = _patch_geometry(monkeypatch)
    cfg = CM.CurrentModelSettings(r0=1.0)
    lag0 = CM.evaluate_geometry(gs, _kin(), cfg)
    assert "source_psin" not in lag0 and "physics_grid" not in lag0
    uni = np.linspace(0.0, 1.0, 201) ** 2
    old = np.unique(np.clip(np.unique(np.concatenate((uni, np.linspace(0.99, 1.0, 5)))), 1e-3, 1.0 - 5e-5))
    old = old[np.concatenate(([True], np.diff(old) > 1e-9))]
    np.testing.assert_array_equal(lag0["phys"]["psi_n"], old)          # without source points: the earlier grid
    near = uni[(uni > 0.93) & (uni < 0.94)][0]
    sp = np.array([0.31, 0.51, 0.905, near + 0.4 * GAP, 0.95, 0.95 + 0.3 * GAP, 0.97, 0.99])
    lag = CM.evaluate_geometry(gs, _kin(source_points=sp), cfg)
    ge, win = lag["phys"]["psi_n"], sp[sp >= 0.9]
    assert np.all(np.isin(win, ge)) and not np.isin([0.31, 0.51], ge).any()  # the window only
    assert near not in ge and np.all(np.diff(ge) > 0)
    np.testing.assert_array_equal(lag["source_psin"], win)
    g = lag["physics_grid"]
    assert (g["n_given"], g["n_in_window"], g["n_merged"]) == (8, 6, 6) and g["psi_n_window"] == [0.9, 0.99]
    assert g["n_rule_points_removed"] == 1 and g["n"] == ge.size
    # the kinetic profiles at the source points are the inputs' own values there
    k = _kin(source_points=sp)
    i = np.searchsorted(k.x, win)
    np.testing.assert_array_equal(lag["kin"]["ne"][np.isin(ge, win)], k.ne[i])


def test_physics_grid_places_rho_source_points_through_the_map(monkeypatch):
    gs = _patch_geometry(monkeypatch)
    sp = np.array([0.2, 0.96, 0.97, 0.98])                 # rho; psi_N = rho^2 on the stub map
    lag = CM.evaluate_geometry(gs, _kin("rho_tor_norm", sp), CM.CurrentModelSettings(r0=1.0))
    want = sp[sp ** 2 >= 0.9] ** 2
    assert np.all(np.isin(want, lag["phys"]["psi_n"])) and lag["physics_grid"]["coordinate"] == "rho_tor_norm"
    lag2 = CM.evaluate_geometry(gs, _kin("rho_tor_norm", sp), CM.CurrentModelSettings(r0=1.0,
                                                                                       source_points_psin_min=0.0))
    assert np.isin(0.2 ** 2, lag2["phys"]["psi_n"]) and lag2["physics_grid"]["n_in_window"] == 4


def test_source_point_inputs_are_checked():
    k = _kin(source_points=np.array([0.95, 0.95, 0.97]))
    assert np.array_equal(k.source_points, [0.95, 0.97]) and k.record["source_points"]["n"] == 2
    assert k.record["source_points"]["on_x"] == 2 and _kin().source_points is None
    assert "source_points" not in _kin().record
    with pytest.raises(ValueError, match="inside x's range"):
        _kin(source_points=np.array([0.5, 1.2]), add=False)
    with pytest.raises(ValueError, match="minor_radius"):
        _kin(source_points=np.array([0.95]), placement="minor_radius")
    for bad in (1.0, -0.1, True, "0.9"):
        with pytest.raises(ValueError, match="source_points_psin_min"):
            CM.CurrentModelSettings(source_points_psin_min=bad)
    assert CM.CurrentModelSettings().as_dict()["source_points_psin_min"] == 0.9
