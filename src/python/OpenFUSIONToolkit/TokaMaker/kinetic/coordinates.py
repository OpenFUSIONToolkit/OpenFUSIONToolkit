#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Radial coordinates of the current model: rho_tor,norm maps, solver knots and the q-consistency check

Coordinates
-----------
Three radial labels appear in the reconstruction:

* ``psi_N`` -- normalized poloidal flux of the CURRENT equilibrium (0 on axis, 1 on the last closed
  surface); the coordinate in which TokaMaker takes its profiles (``jphi-linterp`` and ``linterp``
  knots);
* ``rho`` -- the standard normalized toroidal-flux radius ``rho_tor,norm = sqrt(Phi / Phi_LCFS)``
  of the same equilibrium (the working coordinate of the current model; transport codes and
  kinetic profile fits tabulate on it);
* ``rho_dom`` -- the toroidal-flux radius of the diffusion DOMAIN, normalized to the toroidal flux
  inside the domain edge ``psi_N = c`` (the current model's flux-surface geometry),
  ``rho_dom = sqrt(Phi / Phi(c))``.
  ``rho = rho_dom sqrt(Phi(c) / Phi_LCFS)`` inside the domain.

The toroidal flux comes from the geometry, never from q:

.. code-block:: text

    dPhi = F <1/R^2> dV / (2 pi)                                   (Lyons eq. 13)
    Phi(psi_N <= c) = Phi(c) rho_dom^2                             (domain geometry)
    Phi(psi_N > c)  = Phi(c) + int_c^psi_N F <1/R^2> / (2 pi) dV  (outer-layer volume tabulation)
    Phi_LCFS        = Phi(c) + int_c^1 F <1/R^2> / (2 pi) dV

The layer integral uses the current model's outer-layer geometry (trapezoid in enclosed volume
plus its logarithmic X-point tail); the integrand ``F <1/R^2>`` is regular through a separatrix
(the logarithmic divergence of q is carried by ``dV/dpsi``, which the volume tabulation absorbs),
so ``Phi_LCFS`` is finite on a diverted boundary.  :class:`RhoMap` holds the resulting
``psi_N <-> rho`` table of one equilibrium (PCHIP both ways in ``psi_N`` and ``rho^2``, the axis point
``(0, 0)`` included).

Knots
-----
The knots are SAMPLING points of the modeled ``<j_phi>`` and ``p`` handed to TokaMaker, never fit
parameters.  :func:`solver_knots` builds them for one pass from that pass's :class:`RhoMap`:

* ``"rho_tor_uniform"`` (default): ``n_knots`` points uniform in rho on [0, 1], mapped to psi_N
  through the current equilibrium (so they pack toward the axis, where ``psi_N ~ rho^2``, and
  toward the edge, where ``d psi_N / d rho -> 0``); they move between passes;
* ``"sqrt_psin_uniform"`` (tested fallback): uniform in ``sqrt(psi_N)`` on [0, c], fixed;
* ``"psin_uniform"`` (the previous default, kept by name): uniform in psi_N on [0, 1], fixed.

Every rule then applies the domain-edge rule: the domain edge ``psi_N = c`` is a knot, the outer
layer ``(c, 1)`` carries ``n_layer_knots`` interior knots uniform in psi_N, and ``psi_N = 1`` is
the last knot (the lumped outer layer's current is a profile on its own samples; a single knot
there leaves the steep edge current represented by one linear segment).  Knots of the core rule
that fall inside the layer, or closer than ``min_gap`` to the edge knot or to another knot, are
dropped (recorded).

Source points.  The kinetic inputs may carry the producer's own points (``source_points`` of
:class:`.kinetics.KineticInputs`: the points of the file the profiles were given on).  Given their psi_N
in ``[psi_n_min, c]`` (``source_psin``), :func:`solver_knots` merges them into the knots as fixed psi_N
points, the way the edge knot and the layer knots are merged (:func:`merge_points`): every source point
is a knot (one closer than ``min_gap`` to the last knot 1 without being 1 excepted: "Ends" below; one that close
to 0 is refused, below), a knot of the core rule closer than ``min_gap`` to a source point is the one removed, and two
source points closer than ``min_gap`` to each other are both kept.  Without source points the knots are
those of the rule alone, as before.  The knots start at exactly 0, so a source point closer than ``min_gap``
to 0 without being 0 is refused (a knot pair that close would carry equal inputs and zero the PCHIP
slope at the axis); with the default window ``psi_n_min`` = 0.9 none can be.

Ends.  :func:`merge_points` keeps both ends of the base grid exactly where they are (0 and 1 for a full grid), so
a merged grid covers the same range as its base.  A point closer than ``min_gap`` to an end without being equal to
it is therefore not inserted: the end stands for it (the pair would hold two inputs at one place).  It is a knot
position, not a measurement: a caller that resamples a file's values onto the grid still has that point's value
in its interpolant.  The record lists such points (``points_at_ends``).  Other base points closer than ``min_gap``
to a merged point yield to it as before.

Held merge decision.  The rule's points move with each pass's equilibrium (``rho_tor_uniform``) and the source points
on psi_N do not, so a rule point lying about ``min_gap`` from a source point can be removed on one pass and kept on the
next: the grid changes by one point between passes, derivative estimates at that surface change by a few percent
(they depend on the spacing of neighboring points), and the pass map has two branches that the pass-consistency loop
can alternate between without end.  The merge therefore takes its keep/drop decision once per consistent solve
(:class:`MergeHold`): the first merge of a grid in a consistent solve decides, by the rule above, which rule points
are removed (identified by their index in the rule, not by position); every later merge of that grid in the same
solve removes the same rule points, which still move with the pass's equilibrium.  A new consistent solve decides
afresh.  The grids held are the physics grid of the current model (``"physics_grid"``) and the solver knots
(``"knots"``).  Without source points nothing is merged and nothing is held.

Guard.  ``min_gap`` exists so that no grid holds two points at one place (equal inputs one point apart, a PCHIP slope
or a three-point stencil over a vanishing spacing).  A rule point the decision keeps may drift toward a source point;
the solve stays well posed as long as the two are distinct surfaces.  A kept rule point closer than
:data:`NEAR_DUPLICATE_GAP` (1e-9 in psi_N, the line below which the physics grid already treats two points as one) to
a source point is removed on that merge, and stays removed for the rest of the solve, so a rule point's membership
changes at most once per solve and cannot alternate.  Such removals are recorded (``n_guard_removed``); the plain rule
removes those points too (1e-9 < ``min_gap``).  The record of each held merge (``hold``) gives the state ("decided" or
"held"), the rule points removed, how many of them the plain rule would have decided differently on that pass
(``n_differ``) and the guard removals; :meth:`MergeHold.summary` gives the counts per consistent solve.

q consistency
-------------
:func:`q_consistency` compares the solver's q(rho) with the diffusion model's q(rho) on the model
grid.  Criterion (a setting; :data:`Q_CHECK_DEFAULT`): ``max |q_eq - q_model| / q_model <= tol_rel``
(1e-2) over ``rho in [rho_min, rho_max]`` = [0.05, 0.95] by default.  ``rho_min=None`` uses the
innermost surface of the equilibrium table.  The current model's pass-consistency loop requires it
in addition to the profile-change criterion.

Axis.  Neither side's innermost values are usable as the axis q: the solver's traced q on the
innermost surfaces (rho below ~0.05) scatters by up to ~2 % around a smooth profile (contour
tracing of small surfaces), a trace at psi_N -> 0 is worse (up to ~27 % off), and the model's q on its
innermost faces deviates from a smooth profile by a similar amount (finite differences next to the
axis).  TokaMaker's ``get_stats()['q_0']`` is q at psi_N = 0.02 by its definition, not an axis
value.  The axis value of each side is therefore the regular-singular extrapolation of its own q
from surfaces where it is smooth: q is an even, regular function of rho at the magnetic axis, so

.. code-block:: text

    q(rho) = q0 + q2 rho^2 + q4 rho^4 + ...

is fitted by least squares (``axis_degree`` terms in rho^2 after q0) on ``rho in axis_window``
(default [0.05, 0.15], where both sides deviate from a smooth fit by ~1e-3, measured) and ``q0`` is
the axis value; the same construction is applied to the equilibrium and to the model.  The axis
test (``test_axis=True``, the default) applies the SAME criterion as the interior, ``|q0_eq - q0_model| /
q0_model <= tol_rel``, and is then part of ``passed``.  With ``test_axis=False`` the axis values and their
difference are computed and recorded on every check but NOT tested.  Because the window starts where the interior
range starts, the axis test checks that the two profiles extrapolate to the same axis value; a
disagreement confined to rho < 0.05 is outside what either side resolves.  The fit's rms deviation
(relative to q0) is recorded for both sides (``axis``).

Where the profile has structure on the window that the even polynomial does not represent (a narrow central peak or
dip), least-squares fits of the two sides on their own points (the traced q on ~21 surfaces of the window, the
model's q on its ~10 faces) weigh it differently, and their axis values differ although the profiles agree point by
point: a sampling difference, not a profile difference.  The default ``axis_method="common_grid"`` therefore
interpolates both sides (PCHIP) onto the same ``axis_n`` points uniform in the window and fits both with the same
basis, so the two axis values differ only where the profiles do (the values of each side on its own points are kept
in ``axis["per_side"]``).  ``axis_method="per_side"`` fits each side on its own points.  The tolerance is the same in
both methods.

On-axis q in closed form (a record; nothing reads it).  Near the magnetic axis psi is quadratic in the distance from
the axis, and the flux-surface integral ``q = (F / 2 pi) oint dl / (R |grad psi|)`` of the elliptic surfaces gives

.. code-block:: text

    q0 = F0 / (R0 sqrt(psi_RR psi_ZZ - psi_RZ^2))

with ``F0`` and ``R0`` at the axis and psi per radian.  :func:`psi_hessian_patch` takes the second derivatives from a
least-squares fit of ``psi = c + g . x + x^T H x / 2`` (``x = (R - R0, Z - Z0)``) to the flux on the solver nodes
nearest the axis: with finite elements of order 2 the second derivatives are constant on each element, so a single
element does not give them at the axis; a patch of nodes around it does.  Patch rule: the
:data:`Q_AXIS_PATCH_NODES` nodes nearest the axis (Euclidean distance in (R, Z)); the record repeats the fit with half
and twice that many nodes and states the spread.  With elements of order 2 (six nodes per element) 48 nodes span
about two rings of elements around the axis, so the fit averages the element-wise second derivatives of several
elements on every side.  On a patch symmetric about the axis the cubic terms of psi do not bias the fitted second
derivatives (odd moments vanish); the leading error is quartic, of relative size ``(patch radius / minor radius)^2``.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

from dataclasses import asdict, dataclass, field
from typing import Any, Dict, Optional, Sequence

import numpy as np
from scipy.interpolate import PchipInterpolator

__all__ = ["RhoMap", "rho_map_from_geometry", "solver_knots", "merge_points", "MergeHold", "NEAR_DUPLICATE_GAP",
           "KNOT_RULES", "KnotSettings",
           "QCheckSettings",
           "Q_CHECK_DEFAULT", "AXIS_METHODS", "q_consistency", "axis_q", "Q_AXIS_PATCH_NODES", "psi_hessian_patch",
           "q_axis_closed_form", "q_axis_linear_extrapolation"]

#: Knot rules understood by :func:`solver_knots`.
KNOT_RULES = ("rho_tor_uniform", "sqrt_psin_uniform", "psin_uniform")
#: psi_N spacing below which two grid points are one surface: the physics grid's near-duplicate line, and the guard of
#: a held merge decision (module docstring, "Held merge decision")
NEAR_DUPLICATE_GAP = 1.0e-9


@dataclass
class RhoMap:
    """``psi_N <-> rho_tor,norm`` table of one equilibrium (module docstring).

    ``psi_n`` and ``rho`` are strictly increasing from (0, 0) to (1, 1); ``psi_n_edge`` is the domain
    edge ``c`` and ``rho_edge`` its rho; ``phi_edge`` / ``phi_lcfs`` the toroidal fluxes [Wb] inside
    ``c`` and inside the last closed surface.  ``rho_dom = rho / rho_edge`` inside the domain.
    """
    psi_n: np.ndarray
    rho: np.ndarray
    psi_n_edge: float
    phi_edge: float
    phi_lcfs: float
    meta: Dict[str, Any] = field(default_factory=dict)

    def __post_init__(self):
        self.psi_n = np.asarray(self.psi_n, dtype=float)
        self.rho = np.asarray(self.rho, dtype=float)
        if self.psi_n.shape != self.rho.shape or self.psi_n.size < 4:
            raise ValueError("psi_n and rho must be matching arrays of at least 4 points")
        if np.any(np.diff(self.psi_n) <= 0) or np.any(np.diff(self.rho) <= 0):
            raise ValueError("the psi_N <-> rho table must increase strictly in both coordinates")
        if abs(self.psi_n[0]) > 1e-14 or abs(self.rho[0]) > 1e-14 or abs(self.psi_n[-1] - 1.0) > 1e-12 \
                or abs(self.rho[-1] - 1.0) > 1e-12:
            raise ValueError("the table must run from (0, 0) to (1, 1)")
        if not (self.phi_lcfs >= self.phi_edge > 0):
            raise ValueError("need Phi_LCFS >= Phi(c) > 0")
        # interpolated in the toroidal-flux fraction s = rho^2, which is smooth in psi_N at the axis
        # (ds/dpsi_N = q / q_avg); rho itself goes like sqrt(psi_N) there and PCHIP in rho would not
        # represent the first interval
        s2 = self.rho ** 2
        self._fwd = PchipInterpolator(self.psi_n, s2, extrapolate=False)
        self._inv = PchipInterpolator(s2, self.psi_n, extrapolate=False)   # starting guess only

    @property
    def rho_edge(self):
        """rho_tor,norm of the domain edge, ``sqrt(Phi(c) / Phi_LCFS)``."""
        return float(np.sqrt(self.phi_edge / self.phi_lcfs))

    def rho_of_psin(self, x):
        """rho_tor,norm at psi_N = x (x in [0, 1]; outside raises)."""
        x = np.asarray(x, dtype=float)
        if np.any(x < -1e-12) or np.any(x > 1.0 + 1e-12):
            raise ValueError("psi_N outside [0, 1]")
        return np.sqrt(np.clip(self._fwd(np.clip(x, 0.0, 1.0)), 0.0, 1.0))

    def psin_of_rho(self, r):
        """psi_N at rho_tor,norm = r (r in [0, 1]; outside raises)."""
        r = np.asarray(r, dtype=float)
        if np.any(r < -1e-12) or np.any(r > 1.0 + 1e-12):
            raise ValueError("rho outside [0, 1]")
        # the exact inverse of rho_of_psin (bisection on the monotone forward interpolant, bracketed
        # around the inverse interpolant's guess), so the two maps round-trip to round-off
        t = np.clip(r, 0.0, 1.0) ** 2
        lo = np.zeros_like(t)
        hi = np.ones_like(t)
        for _ in range(64):
            mid = 0.5 * (lo + hi)
            f = self._fwd(mid)
            below = f < t
            lo = np.where(below, mid, lo)
            hi = np.where(below, hi, mid)
        out = 0.5 * (lo + hi)
        return np.where(t <= 0.0, 0.0, np.where(t >= 1.0, 1.0, out))

    def rho_dom_of_rho(self, r):
        """Domain radius ``rho / rho_edge`` (meaningful for rho <= rho_edge)."""
        return np.asarray(r, dtype=float) / self.rho_edge

    def as_dict(self):
        return dict(psi_n_edge=self.psi_n_edge, rho_edge=self.rho_edge, phi_edge=self.phi_edge,
                    phi_lcfs=self.phi_lcfs, n=int(self.psi_n.size), meta=dict(self.meta))


def rho_map_from_geometry(geom, layer):
    """:class:`RhoMap` of an equilibrium from its diffusion geometry and outer-layer tabulation.

    ``geom`` is the current model's flux-surface geometry of the equilibrium (any object with
    ``meta['psi_n_samples']``, ``meta['rho_samples']``, ``meta['psi_n_edge']`` and ``phi_b`` = Phi(c))
    and ``layer`` its outer-layer tabulation (``psi_n``, ``fpol``, ``avg_inv_r2``, ``meta``, and the
    methods ``cumulative`` and ``integral`` over enclosed volume) (module docstring).
    """
    xs = np.asarray(geom.meta["psi_n_samples"], dtype=float)
    rs = np.asarray(geom.meta["rho_samples"], dtype=float)
    c = float(geom.meta["psi_n_edge"])
    if abs(xs[-1] - c) > 1e-12:
        raise ValueError("the geometry's last sample must be the domain edge")
    phi_c = float(geom.phi_b)
    dens = np.asarray(layer.fpol, float) * np.asarray(layer.avg_inv_r2, float) / (2.0 * np.pi)
    cum = layer.cumulative(dens)
    phi_l = phi_c + layer.integral(dens)
    xl = np.asarray(layer.psi_n, dtype=float)
    if abs(xl[0] - c) > 1e-12:
        raise ValueError("the outer layer must start at the domain edge")
    rho_dom_scale = np.sqrt(phi_c / phi_l)
    x = np.concatenate(([0.0], xs, xl[1:], [1.0]))
    r = np.concatenate(([0.0], rs * rho_dom_scale, np.sqrt((phi_c + cum[1:]) / phi_l), [1.0]))
    if xl[-1] >= 1.0:            # a layer tabulated to psi_N = 1 itself: its last sample is the boundary
        x, r = x[:-1], r[:-1]
        x[-1], r[-1] = 1.0, 1.0
    meta = dict(method="Phi from F <1/R^2> dV/(2 pi): domain geometry + outer-layer volume tabulation",
                layer_tail=layer.meta.get("tail_method"), layer_flux_fraction=float(1.0 - phi_c / phi_l))
    return RhoMap(x, r, c, phi_c, phi_l, meta)


@dataclass
class KnotSettings:
    """How the solver knots are generated (module docstring).  All are recorded settings."""
    rule: str = "rho_tor_uniform"
    n_knots: int = 129                # core rule points (uniform in the rule's coordinate, 0 .. 1 or 0 .. c)
    n_layer_knots: int = 2            # interior knots in the outer layer (c, 1), uniform in psi_N
    min_gap: float = 1.0e-6           # psi_N: knots closer than this to another knot are dropped

    def __post_init__(self):
        if self.rule not in KNOT_RULES:
            raise ValueError(f"knot rule must be one of {KNOT_RULES}")
        if self.n_knots < 8:
            raise ValueError("n_knots must be >= 8")
        if self.n_layer_knots < 0:
            raise ValueError("n_layer_knots must be >= 0")

    def as_dict(self):
        return asdict(self)


def _distance_to_points(base, pts):
    """Distance of each point of ``base`` to the nearest of the sorted points ``pts`` (inf without points)."""
    if not pts.size:
        return np.full(base.size, np.inf)
    k = np.clip(np.searchsorted(pts, base), 1, max(pts.size - 1, 1))
    return np.minimum(np.abs(base - pts[k - 1]), np.abs(base - pts[np.minimum(k, pts.size - 1)]))


def merge_points(base, points, min_gap, protect=None, remove=None):
    """The grid ``base`` merged with the points ``points`` (module docstring, "Source points").

    Every point of ``points`` is in the result exactly, except a point closer than ``min_gap`` to an end of
    ``base`` without being equal to it; a point of ``base`` closer than ``min_gap`` to one of them is removed,
    unless ``protect`` (a boolean mask on ``base``; default: none) keeps it.  The ends of ``base`` are always
    kept (module docstring, "Ends"): the result starts and ends where ``base`` does, and a point that close to an
    end is not inserted (a grid starting [0, 3.6e-24, ...] would hold two inputs at one place), so the end stands
    for it.  Points closer than ``min_gap`` to each other are all kept; the result increases strictly.  ``remove``
    (a boolean mask on ``base``; default None: the rule) gives the points of ``base`` to remove instead of the
    rule, a decision held by :class:`MergeHold`; protected points and the ends are never removed.  Returns
    ``(grid, record)``, the record with the counts: ``n_points`` (distinct points given), ``n_base``,
    ``n_base_removed``, ``n``, ``min_gap``, ``min_spacing``, ``n_points_at_ends`` and ``points_at_ends`` (the
    points not inserted because they lie closer than ``min_gap`` to an end without being equal to it)."""
    base = np.asarray(base, dtype=float)
    pts = np.unique(np.asarray(points, dtype=float))
    if base.ndim != 1 or base.size < 2 or np.any(np.diff(base) <= 0) or not np.all(np.isfinite(base)):
        raise ValueError("merge_points: the base grid must increase strictly (at least 2 finite points)")
    if not np.all(np.isfinite(pts)):
        raise ValueError("merge_points: the points must be finite")
    gap = float(min_gap)
    if not gap > 0.0:
        raise ValueError("merge_points: min_gap must be > 0")
    if protect is None:
        protect = np.zeros(base.size, dtype=bool)
    protect = np.asarray(protect, dtype=bool)
    if protect.shape != base.shape:
        raise ValueError("merge_points: protect must be a mask on the base grid")
    protect = _with_ends(protect)
    at_end = _at_ends(base, pts, gap)
    pts_at_ends = pts[at_end]
    pts = pts[~at_end]
    if remove is not None:
        remove = np.asarray(remove, dtype=bool)
        if remove.shape != base.shape:
            raise ValueError("merge_points: remove must be a mask on the base grid")
        remove = remove & ~protect
    elif pts.size:
        remove = (_distance_to_points(base, pts) < gap) & ~protect
    else:
        remove = np.zeros(base.size, dtype=bool)
    grid = np.unique(np.concatenate((base[~remove], pts)))
    if not np.all(np.isin(pts, grid)) or np.any(np.diff(grid) <= 0):
        raise RuntimeError("merge_points produced an invalid grid")
    rec = dict(n_points=int(pts.size + pts_at_ends.size), n_base=int(base.size),
               n_base_removed=int(np.count_nonzero(remove)), n=int(grid.size), min_gap=gap,
               min_spacing=float(np.min(np.diff(grid))), n_points_at_ends=int(pts_at_ends.size),
               points_at_ends=[float(v) for v in pts_at_ends])
    return grid, rec


def _with_ends(protect):
    """The mask ``protect`` with both ends of its grid set (the ends are never removed; module docstring, "Ends")."""
    out = np.array(protect, dtype=bool)
    out[0] = out[-1] = True
    return out


def _at_ends(base, pts, gap):
    """Which of the sorted points ``pts`` lie closer than ``gap`` to an end of ``base`` without being equal to it
    (not inserted by :func:`merge_points`; module docstring, "Ends")."""
    lo, hi = base[0], base[-1]
    return (((np.abs(pts - lo) < gap) & (pts != lo)) | ((np.abs(pts - hi) < gap) & (pts != hi)))


HOLD_RULE = ("the first merge of a grid in a consistent solve decides which rule points are removed (a rule point "
             "closer than min_gap to a source point); later merges of that grid in the same solve remove the same rule "
             "points (by rule index; they move with the equilibrium); a kept rule point closer than NEAR_DUPLICATE_GAP "
             "to a source point is removed for the rest of the solve (guard); a new consistent solve decides afresh")


class MergeHold:
    """The keep/drop decision of the source-point merge, held for one consistent solve (module docstring, "Held merge
    decision").  :func:`.current_model.consistent_solve` makes one per solve and closes it (:meth:`close`) when the
    solve returns.  A closed hold still answers with its decisions (a forward solve lagged on that solve's geometry
    builds the same knots as its last pass) but decides nothing new and records nothing more."""

    def __init__(self):
        self.removed = {}        # grid name -> set of the rule indices removed (the decision)
        self.stats = {}          # grid name -> counts over the solve (summary)
        self.is_open = True

    def close(self):
        self.is_open = False

    def seed(self, name, removed_rule_index, n_removed=None):
        """Take the decision of a grid evaluated outside this hold (the geometry handed to pass 0, whose merge equals
        the rule's on that state) as this solve's decision."""
        if not self.is_open or name in self.removed:
            return
        self.removed[name] = set(int(i) for i in np.asarray(removed_rule_index, dtype=int).ravel())
        n = len(self.removed[name]) if n_removed is None else int(n_removed)
        self.stats[name] = dict(n_rule_points_removed=n, merges=1, merges_differing=0, max_n_differ=0,
                                n_guard_removed=0, seeded=True)

    def merge(self, name, base, rule_index, points, min_gap, protect=None):
        """:func:`merge_points` of ``base`` (with ``rule_index``: each point's index in its rule, -1 for a point that
        is not a rule point) and ``points`` under the decision held for ``name``.  Returns ``(grid, record, hold
        record, removed rule indices)``."""
        base = np.asarray(base, dtype=float)
        rule_index = np.asarray(rule_index, dtype=int)
        if rule_index.shape != base.shape:
            raise ValueError("MergeHold.merge: rule_index must be given for every base point")
        pts = np.unique(np.asarray(points, dtype=float))
        prot = _with_ends(np.zeros(base.size, dtype=bool) if protect is None else np.asarray(protect, dtype=bool))
        dist = _distance_to_points(base, pts[~_at_ends(base, pts, float(min_gap))])
        plain = (dist < float(min_gap)) & ~prot
        is_rule = rule_index >= 0
        guard = np.zeros(base.size, dtype=bool)
        if name not in self.removed:
            state = "decided"
            remove = plain
            if self.is_open:
                self.removed[name] = set(int(i) for i in rule_index[remove & is_rule])
        else:
            state = "held"
            dec = self.removed[name]
            held = is_rule & ~prot & np.isin(rule_index, np.fromiter(dec, dtype=int, count=len(dec)))
            guard = is_rule & ~prot & ~held & (dist < NEAR_DUPLICATE_GAP)
            remove = held | guard | (~is_rule & plain)
            if self.is_open and np.any(guard):
                dec.update(int(i) for i in rule_index[guard])
        grid, rec = merge_points(base, pts, min_gap, protect=prot, remove=remove)
        n_differ = int(np.count_nonzero(remove != plain))
        hrec = dict(state=state, n_rule_points_removed=int(np.count_nonzero(remove & is_rule)), n_differ=n_differ,
                    n_guard_removed=int(np.count_nonzero(guard)))
        if self.is_open:
            st = self.stats.setdefault(name, dict(n_rule_points_removed=hrec["n_rule_points_removed"], merges=0,
                                                  merges_differing=0, max_n_differ=0, n_guard_removed=0))
            st["merges"] += 1
            st["merges_differing"] += int(n_differ > 0)
            st["max_n_differ"] = max(st["max_n_differ"], n_differ)
            st["n_guard_removed"] += hrec["n_guard_removed"]
        return grid, rec, hrec, rule_index[remove & is_rule]

    def summary(self):
        """Per grid: the rule points removed by the decision, the merges made, how many of them the plain rule would
        have decided differently (and at most by how many points), the guard removals; and the rule."""
        out = {k: dict(v) for k, v in self.stats.items()}
        out["rule"] = HOLD_RULE
        return out


def solver_knots(rho_map, settings=None, source_psin=None, hold=None):
    """psi_N knots for one forward solve (module docstring).  Returns ``(psi_n_knots, record)``.

    ``rho_map`` is the :class:`RhoMap` of the CURRENT equilibrium (needed for ``rho_tor_uniform``; for
    the fixed rules only its ``psi_n_edge`` is used).  The knots run strictly from exactly 0 to exactly 1.
    ``source_psin`` (optional): psi_N of source points inside ``[0, c]``, merged as fixed knots (module docstring,
    "Source points"; the record's ``source_points``).  None: the knots of the rule alone.  ``hold`` (optional): the
    :class:`MergeHold` of the consistent solve, under whose decision the source points are merged (grid ``"knots"``;
    module docstring, "Held merge decision").
    """
    s = settings or KnotSettings()
    c = float(rho_map.psi_n_edge)
    if source_psin is not None:
        return _knots_with_source_points(rho_map, s, c, source_psin, hold)
    core = _rule_points(rho_map, s, c)
    inner = core[core < c - s.min_gap]
    dropped_layer = int(np.count_nonzero((core > c + s.min_gap) & (core < 1.0 - s.min_gap)))
    layer = c + (1.0 - c) * np.arange(1, s.n_layer_knots + 1) / (s.n_layer_knots + 1)
    x = np.concatenate((inner, [c], layer, [1.0]))
    x = np.unique(x)
    gaps = np.diff(x)
    close = np.nonzero(gaps < s.min_gap)[0]
    dropped_close = 0
    if close.size:
        drop = set(int(i) + 1 for i in close if int(i) + 1 < x.size - 1)
        dropped_close = len(drop)
        x = np.array([v for i, v in enumerate(x) if i not in drop])
    if x[0] != 0.0 or x[-1] != 1.0 or np.any(np.diff(x) <= 0):
        raise RuntimeError("knot generation produced an invalid set")
    rho_k = rho_map.rho_of_psin(x)
    rec = dict(settings=s.as_dict(), n=int(x.size), psi_n_edge=c, n_layer=int(np.count_nonzero(x > c)),
               dropped_core_points_in_layer=dropped_layer, dropped_close_points=dropped_close,
               min_spacing_psin=float(np.min(np.diff(x))), rho_first_interior=float(rho_k[1]),
               max_spacing_rho=float(np.max(np.diff(rho_k))))
    return x, rec


def _rule_points(rho_map, s, c):
    """The points of the knot rule ``s.rule`` (``s.n_knots`` of them; psi_N)."""
    if s.rule == "rho_tor_uniform":
        core = rho_map.psin_of_rho(np.linspace(0.0, 1.0, int(s.n_knots)))
        core[0], core[-1] = 0.0, 1.0
    elif s.rule == "sqrt_psin_uniform":
        core = np.linspace(0.0, np.sqrt(c), int(s.n_knots)) ** 2
        core[-1] = c
    else:
        core = np.linspace(0.0, 1.0, int(s.n_knots))
    return np.asarray(core, dtype=float)


def _knots_with_source_points(rho_map, s, c, source_psin, hold=None):
    """:func:`solver_knots` with source points: the rule's knots inside the domain, the edge knot, the layer knots
    and 1, merged with the source points (:func:`merge_points`; the rule's points are the ones removed)."""
    sp = np.unique(np.asarray(source_psin, dtype=float))
    if not np.all(np.isfinite(sp)) or (sp.size and (sp[0] < 0.0 or sp[-1] > c)):
        raise ValueError(f"source points must be finite psi_N inside [0, c = {c:g}]")
    if sp.size and 0.0 < sp[0] < s.min_gap:
        raise ValueError(f"source point psi_N = {sp[0]:.3g} is closer than min_gap = {s.min_gap:g} to the knot 0 "
                         "without being 0: the knots start at exactly 0 and the pair would zero the axis slope; "
                         "refused (raise the source points' window above it)")
    core = _rule_points(rho_map, s, c)
    inner = core[core < c - s.min_gap]
    dropped_layer = int(np.count_nonzero((core > c + s.min_gap) & (core < 1.0 - s.min_gap)))
    layer = c + (1.0 - c) * np.arange(1, s.n_layer_knots + 1) / (s.n_layer_knots + 1)
    base = np.concatenate((inner, [c], layer, [1.0]))
    protect = np.zeros(base.size, dtype=bool)
    protect[0] = True
    protect[inner.size:] = True                 # the edge knot, the layer knots and 1 stay where the rule puts them
    if hold is None:
        x, mrec = merge_points(base, sp, s.min_gap, protect=protect)
        hrec = None
    else:
        rule_index = np.concatenate((np.arange(inner.size), np.full(base.size - inner.size, -1)))
        x, mrec, hrec, _ = hold.merge("knots", base, rule_index, sp, s.min_gap, protect=protect)
    if x[0] != 0.0 or x[-1] != 1.0 or np.any(np.diff(x) <= 0):
        raise RuntimeError("knot generation produced an invalid set")
    rho_k = rho_map.rho_of_psin(x)
    on = np.isin(x, sp)
    edge = (x >= 0.95) & (x <= c)
    rec = dict(settings=s.as_dict(), n=int(x.size), psi_n_edge=c, n_layer=int(np.count_nonzero(x > c)),
               dropped_core_points_in_layer=dropped_layer, dropped_close_points=0,
               min_spacing_psin=float(np.min(np.diff(x))), rho_first_interior=float(rho_k[1]),
               max_spacing_rho=float(np.max(np.diff(rho_k))),
               source_points=dict(n_merged=int(sp.size), n_rule_points_removed=mrec["n_base_removed"],
                                  n_rule_points=int(inner.size), on_knots=int(np.count_nonzero(on)),
                                  psi_n_range=None if not sp.size else [float(sp[0]), float(sp[-1])],
                                  min_gap=float(s.min_gap), n_points_at_ends=mrec["n_points_at_ends"],
                                  max_spacing_psin_0p95_to_c=(float(np.max(np.diff(x[edge]))) if
                                                              np.count_nonzero(edge) > 1 else None),
                                  rule="every source point is a knot; a rule point closer than min_gap to one is "
                                       "removed; source points closer than min_gap to each other are all kept"))
    if hrec is not None:
        rec["source_points"]["hold"] = hrec
    return x, rec


@dataclass
class QCheckSettings:
    """q-consistency criterion (module docstring).  ``tol_rel`` is a decision (recorded).

    ``required=True``: the pass-consistency loop declares consistency only when the check passes
    (``status="q_inconsistent"`` otherwise, once the profile criterion is met)."""
    tol_rel: float = 1.0e-2
    rho_min: Optional[float] = 0.05   # None: the innermost surface of the equilibrium table
    rho_max: float = 0.95
    n_rho: int = 39
    required: bool = True
    test_axis: bool = True                    # True (default): the extrapolated axis values (module docstring) at
    #                                           tol_rel; False: computed and recorded, not tested
    axis_window: Sequence[float] = (0.05, 0.15)
    axis_degree: int = 2                      # terms in rho^2 after q0
    # how the two axis values are extrapolated (module docstring, "Axis"): "common_grid" (default: both sides
    # interpolated onto the same axis_n points of the window, then the same fit) or "per_side" (each side's own
    # points in the window)
    axis_method: str = "common_grid"
    axis_n: int = 21

    def __post_init__(self):
        if self.axis_method not in AXIS_METHODS:
            raise ValueError(f"axis_method must be one of {AXIS_METHODS}")
        if isinstance(self.axis_n, bool) or int(self.axis_n) != self.axis_n or self.axis_n < int(self.axis_degree) + 3:
            raise ValueError("axis_n must be a whole number >= axis_degree + 3")

    def as_dict(self):
        return asdict(self)


#: Axis extrapolation methods of the q check (:class:`QCheckSettings`).
AXIS_METHODS = ("per_side", "common_grid")

Q_CHECK_DEFAULT = QCheckSettings()


def q_consistency(rho_eq, q_eq, rho_model, q_model, settings=None):
    """Compare q of the solved equilibrium with the diffusion model's q on the model grid.

    ``(rho_eq, q_eq)``: the solver's q on rho_tor,norm (positive values); ``(rho_model, q_model)``: the
    model's q on rho_tor,norm.  Both are interpolated (PCHIP) onto ``n_rho`` points uniform in
    ``[rho_min, rho_max]`` (inside both tables; ``rho_min=None``: the larger of the two tables' first
    radii).  Returns a dict with
    ``passed``, ``max_rel``, where it occurs, q of both sides at the first point of the comparison range
    (``q_eq_at_rho_min``, ``q_model_at_rho_min``, at ``rho_min``; not axis values), the axis values and their test
    (``axis``, :func:`axis_q`: ``axis["q0_eq"]`` and ``axis["q0_model"]`` are the extrapolated axis values), and the
    criterion.
    """
    s = settings or Q_CHECK_DEFAULT
    re, qe = np.asarray(rho_eq, float), np.abs(np.asarray(q_eq, float))
    rm, qm = np.asarray(rho_model, float), np.abs(np.asarray(q_model, float))
    for a, b, what in ((re, qe, "equilibrium"), (rm, qm, "model")):
        ok = np.isfinite(a) & np.isfinite(b)
        if np.count_nonzero(ok) < 4:
            return dict(passed=False, reason=f"{what} q table has fewer than 4 finite points",
                        criterion=s.as_dict())
    oke = np.isfinite(re) & np.isfinite(qe)
    okm = np.isfinite(rm) & np.isfinite(qm)
    re, qe, rm, qm = re[oke], qe[oke], rm[okm], qm[okm]
    lo = float(max(re[0], rm[0])) if s.rho_min is None else float(s.rho_min)
    hi = float(s.rho_max)
    if lo < max(re[0], rm[0]) - 1e-9 or hi > min(re[-1], rm[-1]) + 1e-9:
        return dict(passed=False, reason=f"q tables do not cover rho [{lo}, {hi}] "
                                         f"(eq [{re[0]:.3g}, {re[-1]:.3g}], model [{rm[0]:.3g}, {rm[-1]:.3g}])",
                    criterion=s.as_dict())
    r = np.linspace(lo, hi, int(s.n_rho))
    a = PchipInterpolator(re, qe)(r)
    b = PchipInterpolator(rm, qm)(r)
    rel = np.abs(a - b) / np.abs(b)
    i = int(np.argmax(rel))
    interior_ok = bool(rel[i] <= s.tol_rel)
    ax = dict(tested=bool(s.test_axis))
    try:
        ae = axis_q(re, qe, s.axis_window, s.axis_degree)
        am = axis_q(rm, qm, s.axis_window, s.axis_degree)
        arel = abs(ae["q0"] - am["q0"]) / abs(am["q0"])
        ax.update(q0_eq=ae["q0"], q0_model=am["q0"], rel=float(arel), passed=bool(arel <= s.tol_rel),
                  fit_rms_rel_eq=ae["rms_rel"], fit_rms_rel_model=am["rms_rel"], n_eq=ae["n"], n_model=am["n"],
                  window=list(s.axis_window), degree=int(s.axis_degree))
        if s.axis_method == "common_grid":
            # both sides on the same points of the window (PCHIP), then the same least-squares fit: the two
            # extrapolations differ only through the profiles, not through where each side happens to be sampled
            rc = np.linspace(float(s.axis_window[0]), float(s.axis_window[1]), int(s.axis_n))
            if rc[0] < max(re[0], rm[0]) - 1e-9 or rc[-1] > min(re[-1], rm[-1]) + 1e-9:
                raise ValueError(f"axis q: the tables do not cover the window {list(s.axis_window)}")
            ce = axis_q(rc, PchipInterpolator(re, qe)(rc), s.axis_window, s.axis_degree)
            cm = axis_q(rc, PchipInterpolator(rm, qm)(rc), s.axis_window, s.axis_degree)
            crel = abs(ce["q0"] - cm["q0"]) / abs(cm["q0"])
            ax.update(per_side=dict(q0_eq=ae["q0"], q0_model=am["q0"], rel=float(arel), n_eq=ae["n"],
                                    n_model=am["n"]),
                      method="common_grid", n_common=int(s.axis_n),
                      definition="q0_eq, q0_model: axis values (rho = 0) extrapolated from both sides' q interpolated "
                                 "(PCHIP) onto the same n_common points uniform in window, with the same fit "
                                 "(axis_q, degree terms in rho^2 after q0); per_side: each side on its own points",
                      q0_eq=ce["q0"], q0_model=cm["q0"], rel=float(crel), passed=bool(crel <= s.tol_rel),
                      fit_rms_rel_eq=ce["rms_rel"], fit_rms_rel_model=cm["rms_rel"])
    except ValueError as exc:
        ax.update(passed=False, reason=str(exc))
    passed = interior_ok and (ax["passed"] or not s.test_axis)
    return dict(passed=passed, interior_passed=interior_ok, max_rel=float(rel[i]), rho_at_max=float(r[i]),
                q_eq_at_max=float(a[i]), q_model_at_max=float(b[i]), q_eq_at_rho_min=float(a[0]),
                q_model_at_rho_min=float(b[0]), rho_min=float(r[0]),
                axis=ax, criterion=s.as_dict(), rel_profile=dict(rho=r.tolist(), rel=rel.tolist()))


def axis_q(rho, q, window=(0.05, 0.15), degree=2):
    """Axis value of a q profile by regular-singular extrapolation (module docstring): least squares
    ``q = q0 + sum_{j=1..degree} c_j rho^(2j)`` on ``rho in window``.  Returns ``dict(q0, rms_rel, n)``;
    fewer than ``degree + 3`` points in the window raises ``ValueError``."""
    r, qq = np.asarray(rho, float), np.abs(np.asarray(q, float))
    m = np.isfinite(r) & np.isfinite(qq) & (r >= float(window[0]) - 1e-12) & (r <= float(window[1]) + 1e-12)
    n = int(np.count_nonzero(m))
    if n < int(degree) + 3:
        raise ValueError(f"axis q: {n} points in rho {list(window)} (need >= {int(degree) + 3})")
    V = np.vander(r[m] ** 2, int(degree) + 1, increasing=True)
    c, *_ = np.linalg.lstsq(V, qq[m], rcond=None)
    res = qq[m] - V @ c
    return dict(q0=float(c[0]), rms_rel=float(np.sqrt(np.mean(res ** 2)) / abs(c[0])), n=n)


#: Number of solver nodes nearest the magnetic axis in the least-squares patch of :func:`psi_hessian_patch`.
Q_AXIS_PATCH_NODES = 48


def psi_hessian_patch(r, z, psi, r0, z0, n_nodes=Q_AXIS_PATCH_NODES):
    """Second derivatives of psi at ``(r0, z0)`` from a least-squares quadratic fit to the ``n_nodes`` nodes nearest
    that point (module docstring, "On-axis q").  ``r``, ``z``, ``psi``: node coordinates [m] and flux.  Returns
    ``dict(psi_rr, psi_zz, psi_rz, grad=(dpsi/dR, dpsi/dZ), n_nodes, radius_m, rms)``; ``radius_m`` is the distance of
    the farthest node used, ``rms`` the rms residual of the fit.  Fewer than 6 nodes raises ``ValueError``."""
    r, z, psi = (np.asarray(v, dtype=float).ravel() for v in (r, z, psi))
    n = int(n_nodes)
    if n < 6 or r.size < n:
        raise ValueError(f"psi Hessian patch: {n} nodes requested of {r.size} (need 6 <= n <= number of nodes)")
    d = np.hypot(r - float(r0), z - float(z0))
    idx = np.argsort(d, kind="stable")[:n]
    h = float(d[idx[-1]])
    if not h > 0.0:
        raise ValueError("psi Hessian patch: all nodes at the expansion point")
    x, y = (r[idx] - float(r0)) / h, (z[idx] - float(z0)) / h
    A = np.column_stack((np.ones(n), x, y, 0.5 * x * x, x * y, 0.5 * y * y))
    c, *_ = np.linalg.lstsq(A, psi[idx], rcond=None)
    res = psi[idx] - A @ c
    return dict(psi_rr=float(c[3]) / h ** 2, psi_rz=float(c[4]) / h ** 2, psi_zz=float(c[5]) / h ** 2,
                grad=(float(c[1]) / h, float(c[2]) / h), n_nodes=n, radius_m=h,
                rms=float(np.sqrt(np.mean(res ** 2))))


def q_axis_closed_form(f0, r0, hess):
    """Signed on-axis q ``F0 / (R0 sqrt(psi_RR psi_ZZ - psi_RZ^2))`` from :func:`psi_hessian_patch`'s second
    derivatives (the sign is that of ``F0``, as the solver's q); NaN when the determinant is not positive (the point
    is not an extremum of psi)."""
    det = hess["psi_rr"] * hess["psi_zz"] - hess["psi_rz"] ** 2
    if not (np.isfinite(det) and det > 0.0):
        return float("nan")
    return float(f0) / (float(r0) * float(np.sqrt(det)))


def q_axis_linear_extrapolation(psi_n, q):
    """Axis value of a traced q by a straight-line least-squares fit in psi_N (q is regular in psi_N at the axis):
    ``dict(q0, slope, rms_rel, n)`` over the finite points; fewer than 3 raises ``ValueError``."""
    x, qq = np.asarray(psi_n, float), np.abs(np.asarray(q, float))
    m = np.isfinite(x) & np.isfinite(qq)
    n = int(np.count_nonzero(m))
    if n < 3:
        raise ValueError(f"linear axis extrapolation: {n} finite points (need >= 3)")
    V = np.column_stack((np.ones(n), x[m]))
    c, *_ = np.linalg.lstsq(V, qq[m], rcond=None)
    res = qq[m] - V @ c
    return dict(q0=float(c[0]), slope=float(c[1]), rms_rel=float(np.sqrt(np.mean(res ** 2)) / abs(c[0])), n=n)
