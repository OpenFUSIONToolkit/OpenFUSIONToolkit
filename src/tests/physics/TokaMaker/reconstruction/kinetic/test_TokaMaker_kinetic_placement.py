#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, minor-radius placement map (kinetic/placement.py); the kinetic-input side
is tested in ``test_TokaMaker_kinetic_placement_inputs.py``, the wiring into the fit in
``test_TokaMaker_kinetic_placement_wiring.py``.

Synthetic, analytic equilibria only.  On the outboard midplane, with s = sqrt(psi_N) and Y = (R - R0)/a:

* "linear":  psi_N(R) = Y^2, i.e. R(s) = R0 + a s (concentric flux surfaces about a shifted axis);
* "curved":  psi_N(R) = (Y (1 + e Y))^2, i.e. R(s) = R0 + a y(s), y(s) = (sqrt(1 + 4 e s) - 1) / (2 e), with the
  separatrix at s = 1.

Tolerances (each derived, none tuned):

* round-off: ``EPS`` = 2.22e-16 (double precision).  A cubic Hermite evaluation of R ~ 2 m takes about 16 rounded
  operations, so its error is at most ``16 EPS R``; turned into x by dividing by the minor radius.
* the fit's separatrix radius comes from 30 bisections of a 1 mm bracket (the LCFS search of the map): its error is
  at most ``1e-3 / 2**30`` m; a perturbed end node moves the PCHIP interpolant by at most the node error plus the
  effect of the slope change on the two adjacent cubics, together less than 3 times the node error.
* PCHIP interpolation error on a segment of width h (in s): exact-slope cubic Hermite error <= h^4/384 max|f''''|,
  plus slope errors delta_k = d_k - f'(s_k) entering through the Hermite basis functions h10, h11, whose maxima are
  4/27, i.e. <= (4/27) h (|delta_k| + |delta_k+1|).  Evaluated per segment from the analytic f, f' and f''''.
* an interpolant through linear data (R linear in s) reproduces it to round-off.
"""
import json

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import placement as PL

EPS = np.finfo(float).eps
LCFS_BRACKET_M = PL.LCFS_SCAN_STEP_M / 2.0 ** PL.LCFS_BISECTIONS
RULES = sorted(PL.NEAR_AXIS_RULES)

# producer: R linear in sqrt(c), shifted axis and different minor radius from the fit
R0P, AP = 1.70, 0.62
# fit: axis and minor-radius parameters, curvature e of the "curved" equilibrium
R0, A, E = 1.75, 0.55, 0.30


def y_of_s(s, e=E):
    return (np.sqrt(1.0 + 4.0 * e * s) - 1.0) / (2.0 * e)


Y1 = float(y_of_s(1.0))


def psi_linear(r):
    return ((np.asarray(r, float) - R0) / A) ** 2


def psi_curved(r, e=E):
    y = (np.asarray(r, float) - R0) / A
    return (y * (1.0 + e * y)) ** 2


def r_curved(s, e=E):
    return R0 + A * y_of_s(s, e)


def producer_table(n=201, c_max=1.05):
    c = np.linspace(0.0, c_max, n)
    return c, R0P + AP * np.sqrt(c)


def fit_of(psi_fn, rule):
    return PL.fit_side_map(psi_fn, R0, 0.0, r_max=R0 + 1.2, near_axis=rule)


def interp_bound_curved(fit, psi):
    """Upper bound on |R_interp(psi) - R_true(psi)| for the curved equilibrium (module docstring)."""
    s_n = np.sqrt(fit.psi_n)
    s = np.sqrt(np.asarray(psi, float))
    k = np.clip(np.searchsorted(s_n, s, side="right") - 1, 0, s_n.size - 2)
    h = s_n[k + 1] - s_n[k]
    fprime = A / np.sqrt(1.0 + 4.0 * E * s_n)
    delta = np.abs(fit.slopes - fprime)
    m4 = A * 120.0 * E ** 3 * (1.0 + 4.0 * E * s_n[k]) ** -3.5     # |f''''| is largest at the segment's left end
    return (h ** 4 / 384.0 * m4 + 4.0 / 27.0 * h * (delta[k] + delta[k + 1]) + 3.0 * LCFS_BRACKET_M
            + 16.0 * EPS * (R0 + A))


def c_bound(x_true, dr_bound, minor):
    """|c_num - c_true| bound for c = x^2 from an R bound (x error = R error / minor radius, plus the separatrix
    bracket entering x through R_sep), plus the round-off of the producer's linear interpolant and of the inverse."""
    dx = dr_bound / minor + x_true * LCFS_BRACKET_M / minor + 32.0 * EPS * (R0P + AP) / AP
    return 2.0 * x_true * dx + dx * dx + 4.0 * EPS


# ------------------------------------------------------------------------------------------------------------- PCHIP
def test_pchip_matches_scipy():
    """The numpy PCHIP equals scipy's PchipInterpolator (same algorithm) to round-off.  Bound: both evaluate a cubic
    from four terms (Hermite basis here, power basis in scipy), about 8 rounded operations per term in each, so the
    difference is at most 16 EPS times the sum of the terms' magnitudes T (which grows with u in extrapolation)."""
    sp = pytest.importorskip("scipy.interpolate")
    rng = np.random.default_rng(3)
    x = np.sort(rng.uniform(0.0, 1.0, 40))
    y = np.cumsum(rng.uniform(0.0, 0.1, 40)) + np.sin(6 * x) * 0.05      # mixed monotone and non-monotone pieces
    t = np.linspace(-0.05, 1.05, 3001)                                    # includes extrapolation at both ends
    ref = sp.PchipInterpolator(x, y)(t)
    d = PL.pchip_slopes(x, y)
    ours = PL.pchip_eval(x, y, d, t)
    k = np.clip(np.searchsorted(x, t, side="right") - 1, 0, x.size - 2)
    h = x[k + 1] - x[k]
    u = np.abs((t - x[k]) / h)
    mag = ((2 * u ** 3 + 3 * u ** 2 + 1) * np.abs(y[k]) + (u ** 3 + 2 * u ** 2 + u) * h * np.abs(d[k])
           + (2 * u ** 3 + 3 * u ** 2) * np.abs(y[k + 1]) + (u ** 3 + u ** 2) * h * np.abs(d[k + 1]))
    assert np.all(np.abs(ours - ref) <= 16 * EPS * mag)
    # slopes: scipy's derivative at the nodes; the harmonic mean is a few operations on slopes of size max|d|
    assert np.max(np.abs(sp.PchipInterpolator(x, y).derivative()(x) - d)) <= 16 * EPS * np.max(np.abs(d))
    assert np.array_equal(PL.pchip_eval(x, y, PL.pchip_slopes(x, y), x), y)          # nodes returned exactly


# ------------------------------------------------------------------------------------------------- test 1: identity
@pytest.mark.parametrize("rule", RULES)
def test_identity_producer_table_is_our_own(rule):
    """Producer table = the fit's own midplane table: c(psi_N) = psi_N to bisection round-off at every psi_N, and a
    profile placed by the map equals the psi_N-kept profile to the same order.  Bound: the bisection returns s within
    the flat set of the floating-point x(s), |ds| <= 16 EPS R/(R_sep - R_axis) / min(dx/ds); then
    |dc| <= 2 s |ds| + 2 EPS psi_N (squaring)."""
    fit = fit_of(psi_curved, rule)
    prod = PL.producer_map(*fit.table(), source="own table")
    assert prod.ok and prod.record["r_axis_how"] == "table at coordinate 0" and prod.x_at_axis_raw == 0.0
    pl = PL.build_placement(prod, fit)
    psi = np.concatenate((np.linspace(0.0, 1.0, 4001), 1.0 - np.logspace(-9, -2, 60), np.logspace(-9, -3, 30)))
    c = pl.c_of_psi(psi)
    minor = fit.r_sep - fit.r_axis
    dxds_min = np.min(np.diff(fit.r_m) / np.diff(np.sqrt(fit.psi_n))) / minor
    ds = 16.0 * EPS * fit.r_sep / minor / dxds_min
    tol = 2.0 * np.sqrt(psi) * ds + 2.0 * EPS * psi
    assert np.all(np.abs(c - psi) <= tol)
    assert pl.c_of_psi(np.array([0.0]))[0] == 0.0 and pl.c_of_psi(np.array([1.0]))[0] == 1.0
    prof = lambda q: 3.0 - 2.0 * q ** 2   # noqa: E731  (|f'| <= 4 on [0, 1])
    assert np.all(np.abs(pl.profile_at(prof, psi) - prof(psi)) <= 4.0 * tol + 4.0 * EPS)
    res = PL.label_residual(pl.c_of_psi, pl)
    assert res["all"]["max_abs_mm"] <= 1e3 * minor * float(np.max(tol)) * 2.0 + 1e3 * 16 * EPS * fit.r_sep


# ------------------------------------------------------------------------------------------ test 2: analytic shift
@pytest.mark.parametrize("rule", RULES)
def test_analytic_composition(rule):
    """Producer R = R0p + a_p sqrt(c) (x_prod = sqrt(c), PCHIP-exact), fit curved: c(psi_N) = (y(s)/y(1))^2.  The
    error is bounded by the derived PCHIP bound of the fit's ray (module docstring), at every psi_N."""
    fit = fit_of(psi_curved, rule)
    assert abs(fit.r_sep - r_curved(1.0)) <= LCFS_BRACKET_M
    prod = PL.producer_map(*producer_table(), source="analytic producer")
    assert prod.ok
    pl = PL.build_placement(prod, fit)
    psi = np.concatenate((np.linspace(0.0, 1.0, 2001), 1.0 - np.logspace(-8, -2, 50)))
    x_true = y_of_s(np.sqrt(psi)) / Y1
    c_true = x_true ** 2
    bound = c_bound(x_true, interp_bound_curved(fit, psi), Y1 * A)
    err = np.abs(pl.c_of_psi(psi) - c_true)
    assert np.all(err <= bound)
    # at the fit's own ray nodes the interpolation term vanishes: only the separatrix bracket and round-off remain
    pn = fit.psi_n
    xn = y_of_s(np.sqrt(pn)) / Y1
    nb = c_bound(xn, 3.0 * LCFS_BRACKET_M + 16 * EPS * (R0 + A), Y1 * A)
    assert np.all(np.abs(pl.c_of_psi(pn) - xn ** 2) <= nb)
    # y is concave with y(0) = 0, so x_fit = y(s)/y(1) > s inside and c > psi_N wherever the analytic offset exceeds
    # the error bound (all of 0 < psi_N < 0.999 here)
    sel = (c_true - psi) > bound
    assert np.all(sel[(psi > 0.0) & (psi < 0.999)])
    assert np.all(pl.c_of_psi(psi[sel]) > psi[sel])


def test_shift_and_scale_invariance():
    """Producer and fit both linear in s, with different axis radius and minor radius: c(psi_N) = psi_N (the
    minor-radius placement ignores a shift and a scaling).  Bound: the separatrix bracket and round-off only."""
    fit = fit_of(psi_linear, "axis_offset_1mm")
    pl = PL.build_placement(PL.producer_map(*producer_table(), source="analytic producer"), fit)
    psi = np.linspace(0.0, 1.0, 1001)
    x = np.sqrt(psi)
    assert np.all(np.abs(pl.c_of_psi(psi) - psi) <= c_bound(x, 3.0 * LCFS_BRACKET_M + 16 * EPS * (R0 + A), A))


# ------------------------------------------------------------------------------------------ test 3: fallbacks
def _table_variant(kind):
    c, r = producer_table(n=101, c_max=1.04)
    c, r = c.copy(), r.copy()
    if kind == "dip_in_range":
        r[50] = r[49] - 1e-4
    elif kind == "flat_past_one":                   # stops increasing between 1 and the first point past 1
        c = np.concatenate((np.linspace(0.0, 1.0, 101), [1.00003, 1.01]))
        r = R0P + AP * np.sqrt(c)
        r[-2] = r[-3]
    elif kind == "dip_beyond_range":                # beyond the first point past 1: never used
        c = np.concatenate((np.linspace(0.0, 1.0, 101), [1.01, 1.02]))
        r = R0P + AP * np.sqrt(c)
        r[-1] = r[-2] - 1e-3
    elif kind == "nan_in_range":
        r[30] = np.nan
    elif kind == "nan_beyond_range":
        c = np.concatenate((np.linspace(0.0, 1.0, 101), [1.01, 1.02]))
        r = R0P + AP * np.sqrt(c)
        r[-1] = np.nan
    elif kind == "ends_before_one":
        c, r = c[c < 0.99], r[c < 0.99]
    elif kind == "duplicate_coordinate":
        c[40] = c[39]
    elif kind == "negative_start":
        c = np.concatenate(([-0.01], c[1:]))
    elif kind == "one_point":
        c, r = c[:1], r[:1]
    elif kind == "constant_r":
        r = np.full_like(r, 2.0)
    return c, r


@pytest.mark.parametrize("kind, ok, reason", [
    ("dip_in_range", False, "not strictly increasing (R)"),
    ("flat_past_one", False, "not strictly increasing (R)"),
    ("dip_beyond_range", True, None),
    ("nan_in_range", False, "not finite"),
    ("nan_beyond_range", True, None),
    ("ends_before_one", False, "ends before coordinate 1"),
    ("duplicate_coordinate", False, "not strictly increasing (coordinate)"),
    ("negative_start", False, "below 0"),
    ("one_point", False, "fewer than two points"),
    ("constant_r", False, "not strictly increasing (R)"),
])
def test_producer_guards(kind, ok, reason):
    c, r = _table_variant(kind)
    pm = PL.producer_map(c, r, source=f"synthetic {kind}")
    assert pm.ok is ok
    assert pm.record["ok"] is ok and pm.record["source"] == f"synthetic {kind}"
    if ok:
        assert pm.reason is None
    else:
        assert reason in pm.reason and pm.record["reason"] == pm.reason
        with pytest.raises(ValueError, match="no minor-radius map"):
            pm.c_of_x(np.array([0.5]))
        rec = PL.placement_record(pm)
        assert rec["used"] == "psi_n" and rec["fallback"] == dict(stage="assembly", reason=pm.reason)
        json.dumps(rec)
    if kind == "flat_past_one":
        assert pm.record["first_nonincreasing_coord"] == [1.0, 1.00003]


@pytest.mark.parametrize("x0, ok", [(1.001e-3, False), (0.999e-3, True), (-1.001e-3, False), (-0.999e-3, True)])
def test_axis_endpoint_check(x0, ok):
    """A table starting above c = 0 with a supplied axis radius chosen so that x_prod(0) = x0 exactly (linear data:
    the PCHIP extrapolation to s = 0 is R0p up to round-off).  The check is |x_prod(0)| <= 1e-3, unchanged.
    Round-off of x0, from the first cubic extrapolated to u = -s_first/h: node slopes carry an error <= 3 x 4 EPS R/dR
    times the slope (two rounded R values over the increment dR; factor 3 from the end rule), entering through
    |h10(u)| + |h11(u)|; the evaluation adds 16 EPS times the terms' magnitudes; all over the minor radius.  This is
    ~1e-13, seven orders below the 1e-6 margin of the cases."""
    c, r = producer_table(n=101, c_max=1.04)
    c, r = c[3:], r[3:]
    rs = R0P + AP
    ra = (R0P - x0 * rs) / (1.0 - x0)
    pm = PL.producer_map(c, r, source="synthetic", r_axis_m=ra)
    s = np.sqrt(c)
    h = s[1] - s[0]
    u = abs(-s[0] / h)
    dd = 3.0 * 4.0 * EPS * r.max() / np.min(np.diff(r[:3])) * AP
    mag = ((2 * u ** 3 + 3 * u ** 2 + 1) * r[0] + (2 * u ** 3 + 3 * u ** 2) * r[1]
           + (2 * u ** 3 + 4 * u ** 2 + u) * h * AP)
    tol = (16.0 * EPS * mag + (2 * u ** 3 + 3 * u ** 2 + u) * h * dd) / (rs - ra) + 16 * EPS
    assert abs(pm.record["x_at_axis_before_pin"] - x0) <= tol
    assert pm.ok is ok and pm.record["r_axis_how"] == "supplied"
    if not ok:
        assert "axis endpoint check failed" in pm.reason
    else:
        # pinned: 0 at the axis, linear in c up to the first check-grid point; the inverse is consistent
        assert pm.x_of_c(np.array([0.0]))[0] == 0.0 and pm.c_of_x(np.array([0.0]))[0] == 0.0
        cc = np.array([1e-5, 1e-3, 0.3, 0.9])
        assert np.max(np.abs(pm.c_of_x(pm.x_of_c(cc)) - cc)) <= 1e-14


def test_axis_estimate_and_its_guard():
    """Table not starting at 0, no axis supplied: the quadratic-in-sqrt(c) estimate (exact for linear data, so
    x_prod(0) is round-off); with fewer than 3 points in (0, 0.06] there is no estimate and no map."""
    c, r = producer_table(n=101, c_max=1.04)
    pm = PL.producer_map(c[1:], r[1:], source="synthetic")
    assert pm.ok and pm.record["r_axis_how"].startswith("estimate")
    assert abs(pm.record["x_at_axis_before_pin"]) <= 1e-12
    sparse = np.concatenate(([0.03, 0.05], np.linspace(0.1, 1.04, 50)))
    pm2 = PL.producer_map(sparse, R0P + AP * np.sqrt(sparse), source="synthetic")
    assert not pm2.ok and "axis estimate" in pm2.reason


def test_supplied_separatrix_is_a_consistency_check():
    c, r = producer_table()
    assert PL.producer_map(c, r, source="s", r_sep_m=R0P + AP).ok
    bad = PL.producer_map(c, r, source="s", r_sep_m=R0P + AP + 1e-6)
    assert not bad.ok and "separatrix endpoint check failed" in bad.reason
    ax = PL.producer_map(c[5:], r[5:], source="s", r_axis_m=R0P + AP + 0.1)
    assert not ax.ok and "R_sep not larger than R_axis" in ax.reason


# ----------------------------------------------------------------------------------- fit side and near-axis rules
def test_ray_failures():
    with pytest.raises(PL.RayFailure, match="no outboard LCFS crossing"):
        PL.fit_side_map(lambda r: 0.5 * psi_linear(r) / psi_linear(R0 + 2.0), R0, 0.0, r_max=R0 + 1.2)
    bump = lambda r: psi_curved(r) - 0.2 * np.exp(-((np.asarray(r) - R0 - 0.3) / 0.01) ** 2)  # noqa: E731
    with pytest.raises(PL.RayFailure, match="not finite and strictly increasing"):
        PL.fit_side_map(bump, R0, 0.0, r_max=R0 + 1.2)
    with pytest.raises(ValueError, match="near_axis"):
        PL.fit_side_map(psi_curved, R0, 0.0, r_max=R0 + 1.2, near_axis="other")


def _offset(depth_m):
    """psi_curved minus a constant chosen so that psi_N <= 0 exactly up to depth_m off the axis."""
    d = float(psi_curved(R0 + depth_m)) * (1.0 + 1e-9)
    return lambda r: psi_curved(r) - d


@pytest.mark.parametrize("depth_m, rule, outcome", [
    (0.15e-3, "fine_0p1mm", 1),          # one leading non-positive sample (0.1 mm) dropped
    (0.45e-3, "fine_0p1mm", 4),          # samples at 0.1-0.4 mm dropped, all within 0.5 mm
    (0.65e-3, "fine_0p1mm", "raise"),    # a non-positive sample at 0.6 mm: beyond 0.5 mm
    (0.65e-3, "axis_offset_1mm", 0),      # the 1 mm start has nothing to act on
    (1.05e-3, "axis_offset_1mm", "raise"),  # non-positive sample at 1 mm
])
def test_near_axis_rules(depth_m, rule, outcome):
    f = _offset(depth_m)
    if outcome == "raise":
        with pytest.raises(PL.RayFailure):
            PL.fit_side_map(f, R0, 0.0, r_max=R0 + 1.2, near_axis=rule)
        return
    fit = PL.fit_side_map(f, R0, 0.0, r_max=R0 + 1.2, near_axis=rule)
    assert fit.n_dropped_nonpositive == outcome and fit.near_axis == rule
    first = R0 + PL.NEAR_AXIS_RULES[rule]["first_m"] + outcome * PL.NEAR_AXIS_RULES[rule]["step_m"]
    assert abs(fit.r_m[1] - first) <= 1e-12 and fit.psi_n[0] == 0.0 and fit.r_m[0] == R0


def test_rules_agree_on_a_smooth_ray():
    """Both rules on the curved equilibrium: their maps differ by less than the sum of their derived bounds."""
    psi = np.linspace(0.0, 1.0, 1001)
    a, b = (fit_of(psi_curved, r) for r in RULES)
    assert np.all(np.abs(a.r_of_psi(psi) - b.r_of_psi(psi)) <= interp_bound_curved(a, psi) +
                  interp_bound_curved(b, psi))


def test_solver_adapter_with_stub():
    """``ray_from_solver`` on a stub with the TokaMaker-like interface gives the same map as the plain callable."""
    class FE:
        def eval(self, pts):
            return 0.2 - 0.1 * psi_curved(pts[:, 0])       # psi_axis 0.2, psi_bry 0.1 (decreasing outward)

    class GS:
        o_point = (R0, 0.0)

        def get_field_eval(self, kind):
            assert kind == "PSI"
            return FE()

        def abspsi_to_normalized(self, v):
            return (np.asarray(v) - 0.2) / (0.1 - 0.2)

    fn, ra, za, release = PL.ray_from_solver(GS())
    a = PL.fit_side_map(fn, ra, za, r_max=R0 + 1.2)
    release()
    b = fit_of(psi_curved, PL.NEAR_AXIS_DEFAULT)
    assert ra == R0 and za == 0.0
    assert np.max(np.abs(a.psi_n - b.psi_n)) <= 16 * EPS and abs(a.r_sep - b.r_sep) <= LCFS_BRACKET_M


# ------------------------------------------------------------------------------------- composition and records
def test_composition_refusals():
    fit = fit_of(psi_curved, "axis_offset_1mm")
    pl = PL.build_placement(PL.producer_map(*producer_table(), source="s"), fit)
    for bad in (np.array([-1e-9]), np.array([1.0 + 1e-9]), np.array([np.nan])):
        with pytest.raises(ValueError):
            pl.c_of_psi(bad)
    with pytest.raises(ValueError, match="no minor-radius map"):
        PL.build_placement(PL.producer_map(*_table_variant("dip_in_range"), source="s"), fit)


def test_record_contents():
    c, r = producer_table()
    fit = fit_of(psi_curved, "fine_0p1mm")
    prod = PL.producer_map(c, r, source="caller provenance string")
    pl = PL.build_placement(prod, fit)
    res = PL.label_residual(pl.c_of_psi, pl)
    rec = PL.placement_record(prod, fit, residual=res)
    json.dumps(rec)
    assert set(rec) >= {"requested", "used", "fallback", "near_axis_rule", "producer", "fit", "ray_failure",
                        "label_residual", "dpsi_at", "displacement", "map_slope_min_max"}
    assert rec["requested"] == "minor_radius" and rec["used"] == "minor_radius" and rec["fallback"] is None
    assert rec["near_axis_rule"]["name"] == "fine_0p1mm" and rec["near_axis_rule"]["default_undecided"] is True
    p = rec["producer"]
    assert p["source"] == "caller provenance string" and p["n_points"] == c.size and p["ok"] is True
    for k in ("sha256", "r_axis_m", "r_axis_how", "r_sep_m", "r_sep_how", "x_at_axis_before_pin",
              "x_at_sep_before_pin", "axis_endpoint_check", "coord_range", "n_used"):
        assert k in p
    assert p["axis_endpoint_check"] == 1e-3
    assert p["sha256"] == PL.producer_map(c.copy(), r.copy(), source="other").record["sha256"]
    r2 = r.copy()
    r2[10] += 1e-12
    assert p["sha256"] != PL.producer_map(c, r2, source="s").record["sha256"]
    assert set(rec["dpsi_at"]) == {f"{v:g}" for v in PL.DPSI_RECORD_AT}
    # the same map against itself: x_prod(x_prod^-1(x)) round trip, round-off of R only (16 EPS R_sep, in mm)
    assert rec["label_residual"]["all"]["max_abs_mm"] <= 1e3 * 16 * EPS * fit.r_sep
    assert rec["label_residual"]["edge"]["max_abs_mm"] <= 1e3 * 16 * EPS * fit.r_sep
    assert len(rec["fit"]["x"]) == 101 and rec["fit"]["x"][0] == 0.0 and rec["fit"]["x"][-1] == 1.0
    assert PL.placement_record(prod, fit, requested="psi_n")["used"] == "psi_n"


def test_label_residual_analytic():
    """Map built on a linear fit (c = psi_N), current equilibrium curved: d(psi_N) = a (s y(1) - y(s)) in mm, negative
    everywhere inside (y concave: the current map puts each label further in).  Bound: the PCHIP bound of the curved
    ray, plus the x error of the map used (separatrix bracket and round-off) times the current minor radius."""
    prod = PL.producer_map(*producer_table(), source="s")
    used = PL.build_placement(prod, fit_of(psi_linear, "axis_offset_1mm"))
    now = PL.build_placement(prod, fit_of(psi_curved, "axis_offset_1mm"))
    psi = np.linspace(0.0, 1.0, 2001)
    res = PL.label_residual(used.c_of_psi, now, psi_n=psi)
    s = np.sqrt(psi)
    d_true = 1e3 * A * (s * Y1 - y_of_s(s))
    dx_used = (4.0 * LCFS_BRACKET_M + 16.0 * EPS * (R0 + A)) / A + 32.0 * EPS * (R0P + AP) / AP
    b = 1e3 * (interp_bound_curved(now.fit, psi) + LCFS_BRACKET_M + Y1 * A * dx_used)
    assert np.all(d_true[1:-1] < 0.0)
    assert abs(res["all"]["max_abs_mm"] - np.max(np.abs(d_true))) <= np.max(b)
    j = np.searchsorted(psi, res["all"]["psi_n"])
    assert abs(res["all"]["signed_mm"] - d_true[j]) <= b[j]
    e = psi >= PL.EDGE_PSI_N
    assert abs(res["edge"]["max_abs_mm"] - np.max(np.abs(d_true[e]))) <= np.max(b[e])


def test_displacement_hook():
    """dR_mm = R(psi_N) - R(c(psi_N)) on the fit's ray; the lambda family is psi_N at 0 and c at 1."""
    fit = fit_of(psi_curved, "axis_offset_1mm")
    pl = PL.build_placement(PL.producer_map(*producer_table(), source="s"), fit)
    psi = np.linspace(0.0, 1.0, 101)
    dsp = PL.placement_displacement(pl, psi)
    c = pl.c_of_psi(psi)
    assert np.allclose(dsp["dc"], c - psi, rtol=0.0, atol=0.0)
    assert np.array_equal(np.asarray(dsp["dR_mm"]), 1e3 * (fit.r_of_psi(psi) - fit.r_of_psi(c)))
    assert np.all(np.asarray(dsp["dR_mm"])[1:-1] < 0.0)      # c > psi_N inside: the label moves inward
    assert np.array_equal(PL.placement_family(pl, 0.0, psi), psi)
    assert np.array_equal(PL.placement_family(pl, 1.0, psi), psi + (c - psi))
