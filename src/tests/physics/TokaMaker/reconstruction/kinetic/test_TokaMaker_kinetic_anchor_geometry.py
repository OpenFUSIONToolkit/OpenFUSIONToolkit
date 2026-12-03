#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Geometry of a move of the kinetic fit's anchor target (``FitSettings.anchor_move_geometry``), without the solver.

A synthetic normalized flux with an O-point and a lower X-point stands in for the solved state:
``psi_N = 3 x^2 + 3 y^2 + 2 y^3 + 30 min(y + 1, 0)^4`` with ``x = R - 1.7``, ``y = Z``: O-point (1.7, 0), X-point
(1.7, -1), and a private-flux region below the X-point (psi_N < 1 there, as in the core) that closes at
Z = -1.351, where psi_N reaches 1 again.  The ray move (``"ray"``, the default) moves a target point at the X-point
vertex half way to that far crossing; the ``"normal"`` move must not.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
from OpenFUSIONToolkit.TokaMaker.kinetic.forward import ForwardModel

R0 = 1.7
XPT = np.array([R0, -1.0])


def psi_n(pts):
    p = np.asarray(pts, float).reshape(-1, 2)
    x, y = p[:, 0] - R0, p[:, 1]
    return 3 * x ** 2 + 3 * y ** 2 + 2 * y ** 3 + 30 * np.minimum(y + 1.0, 0.0) ** 4


@pytest.fixture
def synth(monkeypatch):
    monkeypatch.setattr(FW._diag, "psi_n_at", lambda eq, pts: (psi_n(pts), None))


def separatrix(n=84, scale=1.0):
    """The psi_N = 1 contour of the confined region by angle about the O-point (one point exactly at the X-point,
    theta = -pi/2), scaled about the O-point by ``scale``; counter-clockwise, no repeated end point."""
    th = -np.pi / 2 + np.linspace(0.0, 2 * np.pi, n, endpoint=False)
    out = []
    for t in th:
        d = np.array([np.cos(t), np.sin(t)])
        if abs(d[0]) < 1e-12 and d[1] < 0:
            r = 1.0                               # the X-point (psi_N <= 1 along the ray, = 1 only there)
        else:
            rs = np.linspace(1e-3, 1.2, 4801)
            v = psi_n(np.array([R0, 0.0]) + rs[:, None] * d)
            k = int(np.argmax(v >= 1.0))
            lo, hi = rs[k - 1], rs[k]
            for _ in range(60):
                m = 0.5 * (lo + hi)
                if psi_n(np.array([R0, 0.0]) + m * d)[0] >= 1.0:
                    hi = m
                else:
                    lo = m
            r = 0.5 * (lo + hi)
        out.append(np.array([R0, 0.0]) + scale * r * d)
    return np.array(out)


def model(ref, ref_x=None, stride=4, weight=3.0, xpoints=((R0, -1.0),)):
    fm = ForwardModel.__new__(ForwardModel)
    fm.reference_boundary = np.asarray(ref, float)
    fm._anchor_polygon = fm.reference_boundary.copy()
    fm._iso = dict(points=fm.reference_boundary[::stride].copy(), weight=weight)
    fm.settings = SimpleNamespace(isoflux_stride=stride)
    fm.reference_points = {} if ref_x is None else dict(x_points=[list(x) for x in ref_x])
    xs = np.asarray(xpoints, float).reshape(-1, 2)
    fm.gs = SimpleNamespace(o_point=(R0, 0.0), get_xpoints=lambda: ((xs if len(xs) else None), True))
    fm._inner_dof = "cached"
    return fm


def test_the_default_full_step_puts_the_target_on_the_solved_boundary_and_records_the_points(synth):
    """The default step (``FitSettings().anchor_follow_fraction`` = 1.0): every point of the ray move lands on its
    crossing of the solved boundary (psi_N = 1), recorded as ``solved_boundary_points``; the normal move records its
    crossings (target point + s x normal) and moves the uncapped points onto them."""
    frac = FIT.FitSettings().anchor_follow_fraction
    assert frac == 1.0
    ref = separatrix(scale=0.99)
    fm = model(ref)
    rec = fm.move_anchor_target(frac)
    new, pts = fm.anchor_target(), np.asarray(rec["solved_boundary_points"], float)
    assert rec["fraction"] == 1.0 and rec["n_not_moved"] == 0 and pts.shape == ref.shape
    np.testing.assert_array_equal(new, ref + 1.0 * (pts - ref))
    np.testing.assert_allclose(psi_n(new), 1.0, atol=1e-6)
    fm = model(ref)
    rn = fm.move_anchor_target_normal(frac)
    s, _why, nrm = model(ref).normal_crossings(ref, 0.05)
    pn = np.asarray(rn["solved_boundary_points"], float)
    fin = np.isfinite(s)
    np.testing.assert_allclose(pn[fin], ref[fin] + s[fin, None] * nrm[fin], atol=1e-12)
    assert np.all(np.isnan(pn[~fin]))
    mv = np.array([m != 0 for m in rn["moves_mm"]])
    np.testing.assert_allclose(fm.anchor_target()[mv], pn[mv], atol=1e-12)


def test_the_ray_move_jumps_through_the_private_flux_region_and_the_normal_move_does_not(synth):
    """A far jump in miniature: the reference X-point vertex 10 mm inside the solved X-point; its ray passes the
    X-point into the private-flux region and first reaches psi_N = 1 351 mm on: the ray move moves it ~180 mm.  The
    normal move leaves the vertex (normal undefined) and moves every point by at most a few mm."""
    ref = separatrix(scale=0.99)
    iv = int(np.argmin(np.hypot(*(ref - XPT).T)))
    assert np.allclose(ref[iv], [R0, -0.99])
    fm = model(ref, ref_x=[ref[iv]])
    rec = fm.move_anchor_target(0.5)
    jump = np.hypot(*(fm.anchor_target() - ref).T)
    assert rec["move_max_mm"] == pytest.approx(1e3 * jump.max()) and int(np.argmax(jump)) == iv
    assert 170.0 < rec["move_max_mm"] < 190.0                      # 0.5 x (1.351 - 0.99) m
    fm = model(ref, ref_x=[ref[iv]])
    rn = fm.move_anchor_target_normal(0.5)
    new = fm.anchor_target()
    assert np.array_equal(new[iv], ref[iv])
    assert rn["x_point_vertex"] == [[iv, pytest.approx(rn["attempted_mm"][iv], abs=1e-3)]]
    assert rn["move_max_mm"] < 10.0 and rn["n_no_crossing"] == 0
    assert rn["n_moved"] + rn["n_capped"] + rn["n_x_point_vertex"] == len(ref) and rn["n_x_point_vertex"] == 1
    assert rn["ray_shadow_mm"][iv] == pytest.approx(rec["move_max_mm"], abs=1e-3)    # the comparison record
    # every moved point lands half way to the solved boundary along its normal (psi_N of the full step = 1)
    s, _why, nrm = model(ref, ref_x=[ref[iv]]).normal_crossings(ref, 0.05)
    mv = np.array([r == 0 for r in rn["moves_mm"]])
    np.testing.assert_allclose(psi_n(ref[~mv] + 2 * (new - ref)[~mv]), 1.0, atol=1e-9)
    np.testing.assert_allclose((new - ref)[~mv], 0.5 * s[~mv, None] * nrm[~mv], atol=1e-12)


def test_only_a_crossing_on_the_plasma_side_of_the_x_point_is_admissible(synth):
    """A point 3 mm below the X-point level, 5 mm off it, with its outward normal pointing down: the nearest crossing
    (+2 mm, in the private-flux side) lies beyond the X-point half-plane and is refused; the admissible one is -8 mm.
    Without the X-point the nearest is taken (the half-plane is what refuses it)."""
    poly = np.array([[R0 - 0.1, -1.003], [R0 + 0.005, -1.003], [R0 + 0.1, -1.003], [R0 + 0.1, 0.3], [R0 - 0.1, 0.3]])
    fm = model(poly)
    s, why, nrm = fm.normal_crossings(poly, 0.05)
    assert np.allclose(nrm[1], [0.0, -1.0]) and why[1] == "ok"
    assert s[1] == pytest.approx(-0.008, abs=2e-4)
    fm0 = model(poly, xpoints=())
    s0, why0, _ = fm0.normal_crossings(poly, 0.05)
    assert s0[1] == pytest.approx(0.002, abs=2e-4)
    # only the private-flux crossing in a narrow window: refused, recorded as beyond the X-point
    s1, why1, _ = fm.normal_crossings(poly, 0.004)
    assert np.isnan(s1[1]) and why1[1] == "crossing_beyond_x_point"


def test_the_crossing_is_searched_only_within_the_window(synth):
    ref = separatrix(scale=0.9)
    imid = int(np.argmax(ref[:, 0]))                    # outboard midplane: the solved boundary ~58 mm out
    fm = model(ref)
    s, why, _ = fm.normal_crossings(ref, 0.05)
    assert np.isnan(s[imid]) and why[imid] == "no_crossing_in_window"
    s, why, _ = fm.normal_crossings(ref, 0.07)
    assert why[imid] == "ok" and s[imid] == pytest.approx(0.0577, abs=1e-3)
    rec = model(ref).move_anchor_target_normal(0.5, window_m=0.05)
    assert [imid, 0.0] in rec["no_crossing_in_window"] and rec["moves_mm"][imid] == 0.0


def test_a_move_over_the_cap_is_not_made_and_is_recorded(synth):
    ref = separatrix(scale=0.99)
    k = 30
    ref[k] = np.array([R0, 0.0]) + 0.95 * (ref[k] - [R0, 0.0])     # one point far inside: a large attempted move
    rec = model(ref).move_anchor_target_normal(0.5)
    att = np.abs(np.array(rec["attempted_mm"]))
    assert rec["cap_mm"] == pytest.approx(min(3 * rec["attempted_median_mm"], 20.0))
    assert att[k] > rec["cap_mm"] and [k, pytest.approx(rec["attempted_mm"][k])] in rec["capped"]
    assert rec["moves_mm"][k] == 0.0 and rec["n_capped"] == len(rec["capped"])
    assert all(abs(m) <= rec["cap_mm"] + 1e-9 for m in rec["moves_mm"])
    # the fixed part of the cap: 3 x median above it, the cap is the fixed 20 mm or a smaller one given
    rec = model(ref).move_anchor_target_normal(0.5, cap_factor=1000.0, cap_m=0.02)
    assert rec["cap_mm"] == 20.0 and rec["moves_mm"][k] != 0.0
    rec = model(ref).move_anchor_target_normal(0.5, cap_factor=1000.0, cap_m=att[k] * 1e-3 / 2)
    assert rec["moves_mm"][k] == 0.0


def test_xpoint_modes_move_hold_and_drop(synth):
    ref = separatrix(n=240, scale=0.99)
    iv = int(np.argmin(np.hypot(*(ref - XPT).T)))
    zone = np.hypot(*(ref - [R0, -0.99]).T) <= 0.05
    assert 3 <= zone.sum() <= 9
    # move: zone points move like the others, the vertex does not
    fm = model(ref, ref_x=[ref[iv]])
    rec = fm.move_anchor_target_normal(0.5, xpoint_points="move")
    moved = np.array(rec["moves_mm"]) != 0
    assert not moved[iv] and moved[zone & (np.arange(len(ref)) != iv)].all()
    # hold: the zone stays at (or goes back to) the reference
    fm = model(ref, ref_x=[ref[iv]])
    fm.set_anchor_target(ref + 0.002)
    rec = fm.move_anchor_target_normal(0.5, xpoint_points="hold")
    assert np.array_equal(fm.anchor_target()[zone], ref[zone]) and rec["n_held"] == int(zone.sum())
    assert not np.array_equal(fm.anchor_target()[~zone], (ref + 0.002)[~zone])
    # drop: rows of the zone removed for the whole fit, per-row weight rescaled, total squared weight unchanged
    fm = model(ref, ref_x=[ref[iv]], weight=3.0)
    d = fm.set_anchor_drop(zone)
    n_all, n_kept = len(ref[::4]), int((~zone[::4]).sum())
    assert d["n_rows_all"] == n_all - 1 and d["n_rows_kept"] == n_kept - 1 and n_kept < n_all
    assert d["sum_sq_weight_kept"] == pytest.approx(d["sum_sq_weight_all"], rel=1e-12)
    assert fm._iso["weight"] == pytest.approx(3.0 * np.sqrt((n_all - 1) / (n_kept - 1)))
    assert len(fm._iso["points"]) == n_kept and fm._inner_dof is None
    assert not np.any(np.hypot(*(fm._iso["points"] - [R0, -0.99]).T) <= 0.05)
    rec = fm.move_anchor_target_normal(0.5, xpoint_points="drop")
    assert np.array_equal(fm.anchor_target()[zone], ref[zone]) and rec["n_dropped"] == int(zone.sum())
    assert len(fm._iso["points"]) == n_kept                         # a move keeps the rows dropped
    fm.set_anchor_drop(None)
    assert fm._iso["weight"] == 3.0 and len(fm._iso["points"]) == n_all
    with pytest.raises(ValueError, match="at least 3"):
        fm.set_anchor_drop(np.ones(len(ref), bool))
    with pytest.raises(ValueError):
        fm.move_anchor_target_normal(0.5, xpoint_points="other")


def test_the_zone_follows_an_active_solved_x_point_only(synth):
    """A solved X-point counts when psi_N there is 1 (within ANCHOR_ACTIVE_XPOINT_PSIN); one far off the boundary
    flux does not."""
    ref = separatrix(n=240, scale=0.99)
    fm = model(ref, xpoints=((R0, -1.0), (R0, 1.2)))       # psi_N(1.7, 1.2) = 7.78: not active
    zone, vert, rec = fm.anchor_xpoint_zone(0.05)
    assert rec["solved_active_x_points"] == [[R0, -1.0]] and zone.sum() >= 3
    assert not np.any(zone & (ref[:, 1] > 0)) and vert.sum() == 1


def test_the_tension_is_measured_along_the_same_normals(synth):
    ref = separatrix(scale=0.99)
    iv = int(np.argmin(np.hypot(*(ref - XPT).T)))
    fm = model(ref, ref_x=[ref[iv]])
    rms, mx = fm.anchor_tension_normal(0.05)
    rec = fm.move_anchor_target_normal(0.5)
    assert rec["tension_rms_mm"] == pytest.approx(1e3 * rms) and rec["tension_max_mm"] == pytest.approx(1e3 * mx)
    s = 2e-3 * np.array(rec["attempted_mm"])
    t = np.where(np.arange(len(ref)) == iv, 0.0, np.abs(s))
    assert 1e3 * rms == pytest.approx(1e3 * np.sqrt(np.mean(t ** 2)), rel=1e-4)     # attempted_mm is rounded


def test_geometry_settings_are_checked_and_always_recorded():
    s = FIT.FitSettings()
    assert s.anchor_move_geometry == "ray" and s.anchor_xpoint_points == "move"
    d = s.as_dict()
    assert d["anchor_move_geometry"] == "ray" and d["anchor_normal_window_mm"] == 50.0
    assert d["anchor_move_cap_factor"] == 3.0 and d["anchor_move_cap_mm"] == 20.0
    assert d["anchor_xpoint_points"] == "move" and d["anchor_xpoint_radius_mm"] == 50.0
    assert FIT.FitSettings(anchor_move_geometry="normal").as_dict()["anchor_move_geometry"] == "normal"
    assert FIT.ANCHOR_XPOINT_MODES == FW.ANCHOR_XPOINT_MODES
    for bad in (dict(anchor_move_geometry="arc"), dict(anchor_xpoint_points="hold"),
                dict(anchor_move_geometry="normal", anchor_xpoint_points="x"),
                dict(anchor_move_geometry="normal", anchor_normal_window_mm=0.0),
                dict(anchor_move_geometry="normal", anchor_move_cap_mm=-1.0)):
        with pytest.raises(ValueError):
            FIT.FitSettings(**bad)


def _follow_record(move, kept=True, x_points=None, outboard=None):
    disp = dict(x_points=[dict(distance=d) for d in (x_points or [])], outboard_midplane=outboard)
    return dict(boundary=dict(displacement_mm=disp),
                anchor_follow=dict(steps=[dict(step=0, kept=True), dict(step=1, kept=kept, move=move)]))


def test_the_ray_move_records_the_point_crossing_beyond_the_x_point_and_the_fit_flags_name_it(synth):
    """The jump of the first test, as the record shows it: the X-point vertex is the one point whose crossing lies
    beyond the X-point, and its move (~180 mm against a median of a few mm) is an outlier of the step.  A kept move
    sets both flags, a move that was not kept is listed without setting them; the normal move of the same target
    moves no point beyond the X-point and moves no outlier.  The flags read the record and do not change it."""
    import copy
    ref = separatrix(scale=0.99)
    iv = int(np.argmin(np.hypot(*(ref - XPT).T)))
    rec = model(ref, ref_x=[ref[iv]]).move_anchor_target(0.5)
    assert rec["crossing_beyond_x_point"] == [iv] and rec["n_crossing_beyond_x_point"] == 1
    assert rec["moves_mm"][iv] == pytest.approx(rec["move_max_mm"], abs=1e-3)
    st = FIT.FitSettings()
    r = _follow_record(rec)
    r0 = copy.deepcopy(r)
    f = FIT.fit_flags(r, st)
    assert r == r0
    assert f["anchor_move_outliers"]["flag"] is True and f["anchor_move_outliers"]["steps"][0]["points"] == [iv]
    med = float(np.median(rec["moves_mm"]))
    assert f["anchor_move_outliers"]["steps"][0]["cap_mm"] == pytest.approx(min(3 * med, 20.0))
    assert f["anchor_move_beyond_x_point"]["flag"] is True
    assert f["anchor_move_beyond_x_point"]["steps"][0]["points"] == [iv]
    f = FIT.fit_flags(_follow_record(rec, kept=False), st)
    assert f["anchor_move_outliers"]["flag"] is False and f["anchor_move_outliers"]["steps"][0]["points"] == [iv]
    assert f["anchor_move_beyond_x_point"]["flag"] is False
    # no X-point in the solver: no crossing is beyond one (the outlier remains)
    rec0 = model(ref, xpoints=()).move_anchor_target(0.5)
    assert rec0["n_crossing_beyond_x_point"] == 0
    rn = model(ref, ref_x=[ref[iv]]).move_anchor_target_normal(0.5)
    f = FIT.fit_flags(_follow_record(rn), st)
    assert f["anchor_move_outliers"]["flag"] is False and f["anchor_move_beyond_x_point"]["flag"] is False


def test_anchor_move_outlier_needs_a_jump_above_the_floor():
    """Ordinary moves of a first step -- a median of 0.2 mm and a contiguous zone of 1-10 mm, all above the relative
    cap of 0.6 mm -- are not outliers; a single point moved by more than 15 mm is.  The record keeps the relative cap
    and the floor."""
    zone = [0.2] * 300 + list(np.linspace(1.0, 10.0, 30))
    f = FIT.fit_flags(_follow_record(dict(moves_mm=zone)))
    step = f["anchor_move_outliers"]["steps"][0]
    assert f["anchor_move_outliers"]["flag"] is False and step["points"] == []
    assert step["cap_mm"] == pytest.approx(0.6) and step["floor_mm"] == FIT.FLAG_ANCHOR_MOVE_FLOOR_MM == 15.0
    f = FIT.fit_flags(_follow_record(dict(moves_mm=zone + [15.0, 16.0])))
    assert f["anchor_move_outliers"]["flag"] is True and f["anchor_move_outliers"]["steps"][0]["points"] == [331]


def test_fit_flags_thresholds_and_missing_quantities():
    """X-point distance flagged above 15 mm, the outboard-midplane displacement above 5 mm of either sign; a flag
    is None when the record does not hold its quantity (no reference X-point, no midplane value, no anchor moves)"""
    f = FIT.fit_flags(_follow_record(dict(moves_mm=[1.0, 1.0, 1.0]), x_points=[15.0, None], outboard=5.0))
    assert f["x_point_from_reference"]["flag"] is False and f["outboard_midplane"]["flag"] is False
    assert f["anchor_move_outliers"]["flag"] is False and f["anchor_move_beyond_x_point"]["flag"] is False
    f = FIT.fit_flags(_follow_record(dict(moves_mm=[1.0]), x_points=[3.0, 15.5], outboard=-5.5))
    assert f["x_point_from_reference"]["flag"] is True and f["outboard_midplane"]["flag"] is True
    f = FIT.fit_flags(dict(boundary=dict(displacement_mm=dict(x_points=[]))))
    assert f["x_point_from_reference"]["flag"] is None and f["outboard_midplane"]["flag"] is None
    assert f["anchor_move_outliers"]["flag"] is None and f["anchor_move_beyond_x_point"]["flag"] is None
    assert FIT.fit_flags({})["outboard_midplane"]["flag"] is None
