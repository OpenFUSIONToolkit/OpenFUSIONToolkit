#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Radial placement of kinetic profiles by normalized outboard-midplane minor radius: the map only

The map of the opt-in placement ``placement="minor_radius"`` of :func:`.kinetics.assemble_kinetic_inputs`: the
producer side is built once at assembly, the fit side on the equilibrium of every pass
(:func:`.current_model.fit_placement`); the fit's record and first-center fallback are in :mod:`.fit`.  The default
placement (psi_N kept) does not use this module.

Placement rule ("minor radius", L3)
    A profile point carries its producer's flux label ``c`` (the producer's psi_N, or another normalized radial
    coordinate in which the producer tabulated its outboard-midplane radius).  On the producer's own equilibrium that
    label sits at the normalized outboard-midplane minor radius

        x_prod(c) = (R_prod(c) - R_axis,prod) / (R_sep,prod - R_axis,prod).

    On the fit's equilibrium, the point psi_N has x_fit(psi_N) = (R_fit(psi_N) - R_axis) / (R_sep - R_axis) along the
    horizontal ray through the fit's magnetic axis.  The profile is evaluated at the producer label

        c(psi_N) = x_prod^-1( x_fit(psi_N) ),

    i.e. in the producer coordinate, through the producer's own interpolant.  No profile is re-gridded.  When the
    producer's table is the fit's own midplane table, the two interpolants are the same function and c(psi_N) = psi_N
    to bisection round-off (``test_TokaMaker_kinetic_placement.py``).

Interpolation
    Both sides interpolate R in sqrt(coordinate) with the monotone piecewise-cubic Hermite (PCHIP) rule of Fritsch and
    Carlson as implemented by scipy's ``PchipInterpolator`` (re-implemented here in numpy: :func:`pchip_slopes`,
    :func:`pchip_eval`).  The producer side is the rule of the validation route.  The engine's existing midplane
    RECORD (``ForwardModel.midplane_radius_record``) interpolates its ray samples linearly in sqrt(psi_N); here the
    fit side uses the same PCHIP rule as the producer side so that the identity case is exact.  At the ray's 0.1-0.25 mm
    sample spacing the two differ by far less than 1 micrometer (not a decision; stated so the record and the map are
    not assumed to be bit-identical).

Guards (never repaired)
    The producer table is never smoothed, clipped, re-sorted or thinned.  A table that fails a guard yields a
    :class:`ProducerMap` with ``ok=False`` and a reason string ("no map"); the caller then keeps psi_N (fallback) and
    records the reason.  The guards (:func:`producer_map`):

    * coordinate and R finite and strictly increasing from the first table point to the first point past
      coordinate 1 (points beyond it are never used); first coordinate >= 0; the table reaches coordinate 1;
    * R_axis: the table at coordinate 0 when the table starts there; else a caller-supplied axis radius; else the
      quadratic fit in sqrt(c) over 0 < c <= 0.06;
    * x_prod strictly increasing on the check grid over [0, 1];
    * endpoint checks |x_prod(0)| <= 1e-3 (:data:`AXIS_ENDPOINT_CHECK`, the existing value; not relaxed) and
      |x_prod(1) - 1| <= 1e-12 (:data:`SEPARATRIX_ENDPOINT_CHECK`); after the checks x_prod is pinned to 0 at the axis
      and 1 at the separatrix.

    The fit side never falls back per pass: a ray without an outboard LCFS crossing, with non-finite or non-increasing
    psi_N, raises :class:`RayFailure` (the engine maps it to its model-failure path).

Near-axis sampling of the fit's ray (UNDECIDED default)
    :data:`NEAR_AXIS_RULES` names two rules; which one the fit uses by default is the owner's decision and NOT made
    here.  :data:`NEAR_AXIS_DEFAULT` is only the default of this module's functions until that decision:

    * ``"axis_offset_1mm"``: the engine's existing midplane-record convention: samples every 0.25 mm starting 1 mm off the
      axis, the axis itself pinned at psi_N = 0; a non-positive or non-finite sample raises.
    * ``"fine_0p1mm"``: the rule of the validation route: samples every 0.1 mm starting 0.1 mm off the axis; samples
      with psi_N <= 0 are dropped when they form a leading block that ends within 0.5 mm of the axis (counted in the
      record); any other non-positive sample raises.

Outside the separatrix
    Not defined: the composition refuses psi_N outside [0, 1].  x_fit = 1 maps to c = 1; producer values at c > 1 are
    never used.

Records
    :func:`placement_record` gives a JSON-serializable dict per map (placement requested and used, fallback reason,
    guard values, producer-table provenance with a sha256 of the arrays, the fit-side ray, near-axis rule, the label
    offset at fixed psi_N, and optionally the label residual of :func:`label_residual`).  :func:`placement_displacement`
    is the uncertainty hook (interface only).

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''
from __future__ import annotations

import hashlib
from dataclasses import dataclass, field
from typing import Callable, Dict, Optional, Tuple

import numpy as np

__all__ = [
    "AXIS_ENDPOINT_CHECK", "SEPARATRIX_ENDPOINT_CHECK", "AXIS_FIT_MAX_COORD", "NEAR_AXIS_RULES", "NEAR_AXIS_DEFAULT",
    "EDGE_PSI_N", "RayFailure", "ProducerMap", "FitSideMap", "Placement", "pchip_slopes", "pchip_eval",
    "producer_map", "fit_side_map", "ray_from_solver", "build_placement", "label_residual",
    "placement_displacement", "placement_family", "placement_record",
]

#: |x_prod(0)| allowed before the axis is pinned (existing value of the validation route; NOT to be relaxed).
AXIS_ENDPOINT_CHECK = 1e-3
#: |x_prod(1) - 1| allowed before the separatrix is pinned (exactly 1 up to round-off unless R_sep is supplied).
SEPARATRIX_ENDPOINT_CHECK = 1e-12
#: Upper end of the coordinate range of the quadratic-in-sqrt(c) axis estimate (tables that do not start at c = 0).
AXIS_FIT_MAX_COORD = 0.06
#: Near-axis ray sampling rules: first sample off the axis [m], step [m], leading non-positive samples dropped when
#: they end within this distance of the axis [m] (None: never dropped, a non-positive sample raises).
NEAR_AXIS_RULES: Dict[str, Dict[str, Optional[float]]] = {
    "axis_offset_1mm": dict(first_m=1.0e-3, step_m=2.5e-4, drop_nonpositive_within_m=None),
    "fine_0p1mm": dict(first_m=1.0e-4, step_m=1.0e-4, drop_nonpositive_within_m=5.0e-4),
}
#: Default of this module's functions only.  UNDECIDED for the fit (owner's decision, plan question Q6).
NEAR_AXIS_DEFAULT = "axis_offset_1mm"
#: Edge region of the residual records: psi_N >= this value.
EDGE_PSI_N = 0.95
#: Outboard LCFS search on the ray (as the engine): scan from 2 mm off the axis in 1 mm steps, then bisection.
LCFS_SCAN_START_M, LCFS_SCAN_STEP_M, LCFS_BISECTIONS = 2.0e-3, 1.0e-3, 30
#: The producer-side check grid of the validation route: 20001 uniform points in c on [0, 1] plus 400 points
#: logarithmically spaced in 1 - c on [1e-6, 1e-2].
CHECK_GRID = np.unique(np.round(np.concatenate((np.linspace(0.0, 1.0, 20001), 1.0 - np.logspace(-6, -2, 400))), 12))
#: Label-offset record points (psi_N).
DPSI_RECORD_AT = (0.1, 0.3, 0.5, 0.7, 0.9, 0.95, 0.98, 0.995)
_RECORD_GRID = np.linspace(0.0, 1.0, 101)
_BISECTIONS = 64
#: Round-off allowance of x_fit at the ends of [0, 1] (a few ulp of 1; anything larger is an error, not round-off).
_X_ROUNDOFF = 1e-15


class RayFailure(ValueError):
    """The fit-side outboard-midplane ray gives no usable map (no LCFS crossing, non-finite or non-increasing psi_N)."""


# ---------------------------------------------------------------------------------------------------------- PCHIP
def pchip_slopes(x: np.ndarray, y: np.ndarray) -> np.ndarray:
    """Node derivatives of the monotone piecewise-cubic Hermite interpolant (Fritsch-Carlson with the weighted
    harmonic mean of Fritsch and Butland and the three-point end rule; the algorithm of scipy's ``PchipInterpolator``).
    ``x`` strictly increasing, at least two points."""
    x, y = np.asarray(x, float), np.asarray(y, float)
    h = np.diff(x)
    m = np.diff(y) / h
    if x.size == 2:
        return np.array([m[0], m[0]])
    d = np.zeros_like(y)
    w1, w2 = 2.0 * h[1:] + h[:-1], h[1:] + 2.0 * h[:-1]
    same = (np.sign(m[:-1]) * np.sign(m[1:])) > 0
    with np.errstate(divide="ignore", invalid="ignore"):
        hm = (w1 + w2) / (w1 / m[:-1] + w2 / m[1:])
    d[1:-1] = np.where(same, hm, 0.0)
    d[0] = _pchip_end(h[0], h[1], m[0], m[1])
    d[-1] = _pchip_end(h[-1], h[-2], m[-1], m[-2])
    return d


def _pchip_end(h0: float, h1: float, m0: float, m1: float) -> float:
    d = ((2.0 * h0 + h1) * m0 - h0 * m1) / (h0 + h1)
    if np.sign(d) != np.sign(m0):
        return 0.0
    if np.sign(m0) != np.sign(m1) and abs(d) > abs(3.0 * m0):
        return 3.0 * m0
    return d


def pchip_eval(x: np.ndarray, y: np.ndarray, d: np.ndarray, t: np.ndarray) -> np.ndarray:
    """The cubic Hermite interpolant with node values ``y`` and slopes ``d`` at ``t`` (the end cubics extrapolate).
    Evaluated in the Hermite basis, so a node returns its value exactly."""
    t = np.asarray(t, float)
    k = np.clip(np.searchsorted(x, t, side="right") - 1, 0, x.size - 2)
    h = x[k + 1] - x[k]
    u = (t - x[k]) / h
    u2, u3 = u * u, u * u * u
    return ((2.0 * u3 - 3.0 * u2 + 1.0) * y[k] + (u3 - 2.0 * u2 + u) * h * d[k]
            + (-2.0 * u3 + 3.0 * u2) * y[k + 1] + (u3 - u2) * h * d[k + 1])


def _sha256(*arrays: np.ndarray) -> str:
    hsh = hashlib.sha256()
    for a in arrays:
        hsh.update(np.ascontiguousarray(np.asarray(a, dtype="<f8")).tobytes())
    return hsh.hexdigest()


# --------------------------------------------------------------------------------------------------- producer side
@dataclass(frozen=True)
class ProducerMap:
    """x_prod(c) of one producer table, or "no map" (``ok`` False, ``reason`` set).  ``record`` holds the provenance
    and guard values in either case."""
    ok: bool
    reason: Optional[str]
    record: dict
    s_nodes: Optional[np.ndarray] = field(default=None, repr=False)
    r_nodes: Optional[np.ndarray] = field(default=None, repr=False)
    slopes: Optional[np.ndarray] = field(default=None, repr=False)
    r_axis: Optional[float] = None
    r_sep: Optional[float] = None
    x_at_axis_raw: Optional[float] = None

    def _require(self) -> None:
        if not self.ok:
            raise ValueError(f"no minor-radius map for this producer table: {self.reason}")

    def _x_of_s(self, s: np.ndarray) -> np.ndarray:
        return (pchip_eval(self.s_nodes, self.r_nodes, self.slopes, s) - self.r_axis) / (self.r_sep - self.r_axis)

    def x_raw(self, c: np.ndarray) -> np.ndarray:
        """x_prod before the endpoint pins (diagnostic)."""
        self._require()
        return self._x_of_s(np.sqrt(np.asarray(c, float)))

    def x_of_c(self, c: np.ndarray) -> np.ndarray:
        """x_prod(c) on [0, 1], pinned: 0 at c = 0, 1 at c = 1; between 0 and the first check-grid point the pin is
        linear in c (the validation route's rule) when x_prod(0) was not 0 before pinning."""
        self._require()
        c = np.asarray(c, float)
        if np.any((c < 0.0) | (c > 1.0)) or not np.all(np.isfinite(c)):
            raise ValueError("producer coordinate outside [0, 1]")
        x = self.x_raw(c)
        if self.x_at_axis_raw != 0.0:
            ch = float(CHECK_GRID[1])
            near = c < ch
            x = np.where(near, c / ch * float(self.x_raw(np.array([ch]))[0]), x)
        return np.where(c == 1.0, 1.0, np.where(c == 0.0, 0.0, x))

    def c_of_x(self, x: np.ndarray) -> np.ndarray:
        """The inverse c = x_prod^-1(x) on [0, 1] by bisection in sqrt(c) to round-off; c(0) = 0, c(1) = 1 exactly."""
        self._require()
        x = np.asarray(x, float)
        if np.any((x < 0.0) | (x > 1.0)) or not np.all(np.isfinite(x)):
            raise ValueError("normalized minor radius outside [0, 1]")
        lo = np.zeros_like(x)
        hi = np.ones_like(x)
        pinned_axis = self.x_at_axis_raw != 0.0
        if pinned_axis:
            ch = float(CHECK_GRID[1])
            xh = float(self.x_raw(np.array([ch]))[0])
            lo = np.where(x >= xh, np.sqrt(ch), 0.0)
        for _ in range(_BISECTIONS):
            mid = 0.5 * (lo + hi)
            below = self._x_of_s(mid) < x
            lo, hi = np.where(below, mid, lo), np.where(below, hi, mid)
        c = hi * hi
        if pinned_axis:
            c = np.where(x < xh, ch * x / xh, c)
        return np.where(x == 1.0, 1.0, np.where(x == 0.0, 0.0, c))


def producer_map(coord, r_m, *, source: str, coordinate: str = "psi_n", r_axis_m: Optional[float] = None,
                 r_sep_m: Optional[float] = None) -> ProducerMap:
    """x_prod(c) from the producer's outboard-midplane table ``r_m`` [m] on its coordinate ``coord`` (normalized, 0 at
    the axis and 1 at the separatrix).  ``source``: the caller's provenance string (recorded as given).
    ``r_axis_m``: used only when the table does not start at c = 0, in place of the quadratic-in-sqrt(c) estimate; the
    axis endpoint check still applies.  ``r_sep_m``: when given, used as R_sep; the separatrix endpoint check then
    tests its agreement with the table at c = 1 (it does not override the table).
    Never raises on bad data and never repairs it: a failed guard returns ``ok=False`` with the reason."""
    c_all, r_all = np.asarray(coord, float).ravel(), np.asarray(r_m, float).ravel()
    rec = dict(source=source, coordinate=coordinate, n_points=int(c_all.size), sha256=_sha256(c_all, r_all),
               coord_range=([float(c_all[0]), float(c_all[-1])] if c_all.size else None),
               r_axis_m=None, r_axis_how=None, r_axis_supplied_m=r_axis_m, r_sep_m=None, r_sep_how=None,
               r_sep_supplied_m=r_sep_m, n_used=None, x_at_axis_before_pin=None, x_at_sep_before_pin=None,
               axis_endpoint_check=AXIS_ENDPOINT_CHECK, separatrix_endpoint_check=SEPARATRIX_ENDPOINT_CHECK,
               check_grid_points=int(CHECK_GRID.size))

    def no_map(reason: str, **extra) -> ProducerMap:
        rec.update(extra)
        rec["ok"], rec["reason"] = False, reason
        return ProducerMap(ok=False, reason=reason, record=rec)

    if c_all.shape != r_all.shape or c_all.size < 2:
        return no_map("producer table has fewer than two points or mismatched lengths")
    n_in = min(int(np.searchsorted(c_all, 1.0, side="right")) + 1, c_all.size)
    c, r = c_all[:n_in], r_all[:n_in]
    rec["n_used"] = n_in
    if not (np.all(np.isfinite(c)) and np.all(np.isfinite(r))):
        return no_map("producer table not finite up to the first point past coordinate 1")
    if c[-1] < 1.0:
        return no_map("producer table ends before coordinate 1")
    if c[0] < 0.0:
        return no_map("producer coordinate below 0")
    for name, v in (("coordinate", c), ("R", r)):
        bad = np.nonzero(np.diff(v) <= 0.0)[0]
        if bad.size:
            i = int(bad[0])
            return no_map(f"producer table not strictly increasing ({name}) up to the first point past coordinate 1",
                          first_nonincreasing_coord=[float(c[i]), float(c[i + 1])],
                          first_nonincreasing_r_m=[float(r[i]), float(r[i + 1])])
    s = np.sqrt(c)
    d = pchip_slopes(s, r)
    if c[0] == 0.0:
        ra, how = float(r[0]), "table at coordinate 0"
    elif r_axis_m is not None:
        ra, how = float(r_axis_m), "supplied"
    else:
        sel = (c > 0.0) & (c <= AXIS_FIT_MAX_COORD)
        if int(sel.sum()) < 3:
            return no_map(f"fewer than 3 table points in (0, {AXIS_FIT_MAX_COORD}] for the axis estimate")
        ra = float(np.polyfit(s[sel], r[sel], 2)[-1])
        how = f"estimate: quadratic in sqrt(c) over 0 < c <= {AXIS_FIT_MAX_COORD}"
    r_tab_sep = float(pchip_eval(s, r, d, np.array([1.0]))[0])
    rs, show = (float(r_sep_m), "supplied") if r_sep_m is not None else (r_tab_sep, "table at coordinate 1")
    rec.update(r_axis_m=ra, r_axis_how=how, r_sep_m=rs, r_sep_how=show, r_sep_table_m=r_tab_sep)
    if not np.isfinite(ra) or not rs > ra:
        return no_map("producer R_sep not larger than R_axis")
    xf = (pchip_eval(s, r, d, np.sqrt(CHECK_GRID)) - ra) / (rs - ra)
    rec.update(x_at_axis_before_pin=float(xf[0]), x_at_sep_before_pin=float(xf[-1]))
    if not np.all(np.diff(xf) > 0.0):
        return no_map("producer x not strictly increasing on [0, 1]")
    if abs(xf[0]) > AXIS_ENDPOINT_CHECK:
        return no_map(f"axis endpoint check failed: |x_prod(0)| = {abs(xf[0]):.6g} > {AXIS_ENDPOINT_CHECK:g}")
    if abs(xf[-1] - 1.0) > SEPARATRIX_ENDPOINT_CHECK:
        return no_map(f"separatrix endpoint check failed: |x_prod(1) - 1| = {abs(xf[-1] - 1.0):.6g} > "
                      f"{SEPARATRIX_ENDPOINT_CHECK:g}")
    rec["ok"], rec["reason"] = True, None
    return ProducerMap(ok=True, reason=None, record=rec, s_nodes=s, r_nodes=r, slopes=d, r_axis=ra, r_sep=rs,
                       x_at_axis_raw=float(xf[0]))


# -------------------------------------------------------------------------------------------------------- fit side
@dataclass(frozen=True)
class FitSideMap:
    """The fit equilibrium's outboard-midplane ray: nodes (psi_N, R) from the axis (psi_N = 0) to the LCFS crossing
    (psi_N = 1), interpolated by PCHIP of R in sqrt(psi_N)."""
    r_axis: float
    z_axis: float
    r_sep: float
    psi_n: np.ndarray = field(repr=False)
    r_m: np.ndarray = field(repr=False)
    near_axis: str
    n_dropped_nonpositive: int
    slopes: np.ndarray = field(repr=False)

    def r_of_psi(self, psi_n: np.ndarray) -> np.ndarray:
        """R [m] on the ray at psi_N in [0, 1]."""
        p = np.asarray(psi_n, float)
        if np.any((p < 0.0) | (p > 1.0)) or not np.all(np.isfinite(p)):
            raise ValueError("psi_N outside [0, 1]: the placement is defined inside the separatrix only")
        return pchip_eval(np.sqrt(self.psi_n), self.r_m, self.slopes, np.sqrt(p))

    def x_of_psi(self, psi_n: np.ndarray) -> np.ndarray:
        """x_fit(psi_N) = (R - R_axis) / (R_sep - R_axis)."""
        return (self.r_of_psi(psi_n) - self.r_axis) / (self.r_sep - self.r_axis)

    def table(self) -> Tuple[np.ndarray, np.ndarray]:
        """This ray as a producer-style table (psi_N, R): the input of the identity case."""
        return self.psi_n.copy(), self.r_m.copy()


def _lcfs_crossing(psi_n_on_ray: Callable[[np.ndarray], np.ndarray], r_axis: float,
                   r_max: float) -> Tuple[float, float]:
    """(R_sep, a): the crossing (midpoint of the final bisection bracket, as the engine) and the bracket's inner end,
    where psi_N < 1 was established."""
    r = r_axis + np.arange(LCFS_SCAN_START_M, r_max - r_axis, LCFS_SCAN_STEP_M)
    pn = np.asarray(psi_n_on_ray(r), float)
    ok = np.isfinite(pn)
    idx = np.nonzero(ok[:-1] & ok[1:] & (pn[:-1] < 1.0) & (pn[1:] >= 1.0))[0]
    if not idx.size:
        raise RayFailure("no outboard LCFS crossing on the axis line")
    a, b = float(r[idx[0]]), float(r[idx[0] + 1])
    for _ in range(LCFS_BISECTIONS):
        m = 0.5 * (a + b)
        if float(np.asarray(psi_n_on_ray(np.array([m])), float).ravel()[0]) < 1.0:
            a = m
        else:
            b = m
    return 0.5 * (a + b), a


def fit_side_map(psi_n_on_ray: Callable[[np.ndarray], np.ndarray], r_axis: float, z_axis: float, *, r_max: float,
                 near_axis: str = NEAR_AXIS_DEFAULT) -> FitSideMap:
    """The fit's outboard-midplane map from ``psi_n_on_ray(R)``: psi_N of the fit equilibrium at (R, ``z_axis``) for an
    array of R [m] (NaN where undefined).  ``r_axis``, ``z_axis``: the fit's magnetic axis.  ``r_max``: outer end of
    the LCFS search [m].  ``near_axis``: a key of :data:`NEAR_AXIS_RULES` (the fit's default is UNDECIDED, see the
    module docstring).  Raises :class:`RayFailure`; never falls back."""
    if near_axis not in NEAR_AXIS_RULES:
        raise ValueError(f"near_axis must be one of {sorted(NEAR_AXIS_RULES)}, got {near_axis!r}")
    rule = NEAR_AXIS_RULES[near_axis]
    r_axis, z_axis = float(r_axis), float(z_axis)
    r_sep, r_in = _lcfs_crossing(psi_n_on_ray, r_axis, float(r_max))
    # samples stop at the inner end of the final bisection bracket (at most 1e-12 m inside R_sep): a sample inside the
    # bracket could carry psi_N >= 1 by round-off and fail the strict-increase check spuriously
    r = np.arange(r_axis + rule["first_m"], r_in, rule["step_m"])
    pn = np.asarray(psi_n_on_ray(r), float)
    nd = 0
    within = rule["drop_nonpositive_within_m"]
    if within is not None:
        keep = pn > 0.0
        nd = int(np.sum(~keep))
        if nd and (not np.all(keep[nd:]) or (r[nd - 1] - r_axis) > within):
            raise RayFailure(f"non-positive psi_N on the ray farther than {within * 1e3:g} mm from the axis")
        r, pn = r[keep], pn[keep]
    psi = np.concatenate(([0.0], pn, [1.0]))
    rr = np.concatenate(([r_axis], r, [r_sep]))
    if not (np.all(np.isfinite(psi)) and np.all(np.diff(psi) > 0.0)):
        raise RayFailure("fit psi_N not finite and strictly increasing on the outboard ray")
    if not r_sep > r_axis:
        raise RayFailure("fit R_sep not larger than R_axis")
    return FitSideMap(r_axis=r_axis, z_axis=z_axis, r_sep=float(r_sep), psi_n=psi, r_m=rr, near_axis=near_axis,
                      n_dropped_nonpositive=nd, slopes=pchip_slopes(np.sqrt(psi), rr))


def ray_from_solver(gs) -> Tuple[Callable[[np.ndarray], np.ndarray], float, float, Callable[[], None]]:
    """Thin adapter for a TokaMaker-like solver object (no import of the solver package): ``(psi_n_on_ray, r_axis,
    z_axis, release)`` from ``gs.o_point``, ``gs.get_field_eval("PSI")`` and ``gs.abspsi_to_normalized``; call
    ``release()`` when done with the field evaluator."""
    r_axis, z_axis = (float(v) for v in gs.o_point)
    holder = [gs.get_field_eval("PSI")]

    def psi_n_on_ray(r: np.ndarray) -> np.ndarray:
        pts = np.column_stack((np.asarray(r, float), np.full(np.size(r), z_axis)))
        v = np.asarray(holder[0].eval(np.ascontiguousarray(pts)), float).reshape(-1)
        v = np.where(np.isfinite(v), v, np.nan)
        return np.asarray(gs.abspsi_to_normalized(v), float).reshape(-1)

    def release() -> None:
        holder[0] = None

    return psi_n_on_ray, r_axis, z_axis, release


# ----------------------------------------------------------------------------------------------------- composition
@dataclass(frozen=True)
class Placement:
    """The composed map c(psi_N) = x_prod^-1(x_fit(psi_N)) of one producer table on one fit equilibrium."""
    producer: ProducerMap
    fit: FitSideMap

    def c_of_psi(self, psi_n: np.ndarray) -> np.ndarray:
        """The producer label evaluated at the fit's psi_N in [0, 1]; c(0) = 0, c(1) = 1 exactly.  x_fit lies in
        [0, 1] by construction (exact end values, monotone interpolant); an excursion beyond round-off raises."""
        x = self.fit.x_of_psi(psi_n)
        if np.any((x < -_X_ROUNDOFF) | (x > 1.0 + _X_ROUNDOFF)):
            raise RayFailure("fit x outside [0, 1] beyond round-off")
        return self.producer.c_of_x(np.clip(x, 0.0, 1.0))

    def profile_at(self, profile: Callable[[np.ndarray], np.ndarray], psi_n: np.ndarray) -> np.ndarray:
        """``profile`` (a function of the producer coordinate) evaluated at the fit's psi_N."""
        return profile(self.c_of_psi(psi_n))


def build_placement(producer: ProducerMap, fit: FitSideMap) -> Placement:
    """Compose the two maps; refuses a producer without a map, raises :class:`RayFailure` when the composed map is not
    strictly increasing on the check grid (never expected: both factors are strictly increasing)."""
    producer._require()
    pl = Placement(producer=producer, fit=fit)
    c = pl.c_of_psi(CHECK_GRID)
    if not (c[0] == 0.0 and c[-1] == 1.0 and np.all(np.diff(c) > 0.0)):
        raise RayFailure("composed map c(psi_N) not strictly increasing from 0 to 1")
    return pl


def label_residual(c_used: Callable[[np.ndarray], np.ndarray], now: Placement,
                   psi_n: Optional[np.ndarray] = None) -> dict:
    """How far the labels placed by an earlier map ``c_used(psi_N)`` sit from where the map ``now`` places them, in mm
    on the outboard midplane of ``now``'s equilibrium: d(psi_N) = R_axis + x_prod(c_used(psi_N)) (R_sep - R_axis)
    - R(psi_N).  Positive: ``now`` puts the label further out than the earlier map did.  Max |d| overall and for
    psi_N >= :data:`EDGE_PSI_N`, with the psi_N and signed value."""
    p = CHECK_GRID if psi_n is None else np.asarray(psi_n, float)
    f = now.fit
    cu = np.asarray(c_used(p), float)
    d = 1e3 * (f.r_axis + now.producer.x_of_c(cu) * (f.r_sep - f.r_axis) - f.r_of_psi(p))
    out = dict(sign="positive: the current map puts the label further out than the map used", n_points=int(p.size))
    for key, sel in (("all", np.ones(p.size, bool)), ("edge", p >= EDGE_PSI_N)):
        if not np.any(sel):
            out[key] = None
            continue
        i = int(np.argmax(np.abs(d[sel])))
        out[key] = dict(max_abs_mm=float(abs(d[sel][i])), signed_mm=float(d[sel][i]), psi_n=float(p[sel][i]))
    out["edge_psi_n_min"] = EDGE_PSI_N
    return out


def placement_displacement(pl: Placement, psi_n: Optional[np.ndarray] = None) -> dict:
    """Uncertainty hook (interface only): per psi_N of the fit, the label offset dc = c(psi_N) - psi_N between
    minor-radius and psi_N-kept placement, and dR_mm = R(psi_N) - R(c(psi_N)) on the fit's outboard midplane: the
    distance the producer label c(psi_N) moves when the placement changes from psi_N kept to minor radius (positive:
    the minor-radius placement puts it further out)."""
    p = _RECORD_GRID if psi_n is None else np.asarray(psi_n, float)
    c = pl.c_of_psi(p)
    dr = 1e3 * (pl.fit.r_of_psi(p) - pl.fit.r_of_psi(c))
    i = int(np.argmax(np.abs(dr)))
    return dict(psi_n=p.tolist(), dc=(c - p).tolist(), dR_mm=dr.tolist(), max_abs_mm=float(abs(dr[i])),
                max_psi_n=float(p[i]), sign="positive: minor-radius placement puts the producer label further out")


def placement_family(pl: Placement, lam: float, psi_n: np.ndarray) -> np.ndarray:
    """Uncertainty hook (interface only): c_lambda(psi_N) = psi_N + lam (c(psi_N) - psi_N); lam = 0 is psi_N kept,
    lam = 1 the minor-radius placement."""
    p = np.asarray(psi_n, float)
    return p + float(lam) * (pl.c_of_psi(p) - p)


# ---------------------------------------------------------------------------------------------------------- record
def placement_record(producer: ProducerMap, fit: Optional[FitSideMap] = None, *, requested: str = "minor_radius",
                     residual: Optional[dict] = None, ray_failure: Optional[str] = None) -> dict:
    """JSON-serializable record of one map.  ``used`` is ``"minor_radius"`` when a placement could be built, else
    ``"psi_n"`` with ``fallback = {"stage": "assembly", "reason": ...}`` (producer guard).  A fit-side ray failure is
    passed as ``ray_failure`` and recorded as such (it is not a fallback: the engine treats it as a model failure).
    ``residual``: the dict of :func:`label_residual`, when the caller has one."""
    rec = dict(requested=requested, used="psi_n", fallback=None, near_axis_rule=None, producer=dict(producer.record),
               fit=None, ray_failure=ray_failure, label_residual=residual, dpsi_at=None, displacement=None)
    if requested != "minor_radius":
        return rec
    if not producer.ok:
        rec["fallback"] = dict(stage="assembly", reason=producer.reason)
        return rec
    if fit is None:
        return rec
    rec["near_axis_rule"] = dict(name=fit.near_axis, **NEAR_AXIS_RULES[fit.near_axis],
                                 n_dropped_nonpositive=fit.n_dropped_nonpositive, default_undecided=True)
    rec["fit"] = dict(r_axis_m=fit.r_axis, z_axis_m=fit.z_axis, r_sep_m=fit.r_sep, n_ray_nodes=int(fit.psi_n.size),
                      psi_n_grid=_RECORD_GRID.tolist(), x=fit.x_of_psi(_RECORD_GRID).tolist())
    pl = build_placement(producer, fit)
    rec["used"] = "minor_radius"
    c = pl.c_of_psi(CHECK_GRID)
    slope = np.diff(c) / np.diff(CHECK_GRID)
    rec["dpsi_at"] = {f"{v:g}": float(pl.c_of_psi(np.array([v]))[0] - v) for v in DPSI_RECORD_AT}
    rec["map_slope_min_max"] = [float(slope.min()), float(slope.max())]
    rec["displacement"] = placement_displacement(pl)
    return rec
