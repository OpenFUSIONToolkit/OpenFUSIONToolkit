#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Kinetic inputs of the current model, assembled with provenance for every profile

What is assembled
-----------------
From measured or fitted ``n_e``, ``T_e``, ``T_i``, a CHOSEN effective charge ``Z_eff`` and the
fast-ion (beam-ion) density ``n_fast`` of a source provider, with one impurity species of charge
``Z`` (e.g. carbon, Z = 6) and singly charged main and fast ions:

.. code-block:: text

    quasineutrality   n_e        = n_i + Z n_imp + n_fast                                 (K1)
    effective charge  Z_eff n_e  = n_i + Z^2 n_imp + n_fast                               (K2)
    =>                n_imp      = n_e (Z_eff - 1) / (Z (Z - 1))                          (K3)
                      n_i        = n_e - n_fast - Z n_imp                                 (K4)
    thermal pressure  p_th       = e (n_e T_e + (n_i + n_imp) T_i)                        (K5)

(K3) does not involve ``n_fast`` (a singly charged fast ion adds the same amount to both sides of
(K1) and (K2)); (K4) removes the fast ions from the thermal ion density, so they are not counted
once as thermal ions at ``T_i`` and again in the fast-ion pressure.  The impurity is taken at
``T_i`` (stated).  A Z_eff source given as an impurity DENSITY (e.g. charge-exchange carbon) is
turned into a Z_eff candidate with (K2)-(K1): ``Z_eff = 1 + Z (Z - 1) n_imp / n_e``.

Z_eff source: there is no default.  Every candidate the caller has (e.g. a visible-bremsstrahlung
Z_eff and a CER impurity density) is recorded with the pairwise disagreement, and the caller
either names the one used (``zeff_source=<name>``, the candidate is taken as given) or asks for the
checked-source rule (``zeff_source="checked"``); a run that omits it is refused.  Nothing is
clipped: ``Z_eff < 1``, ``Z_eff > Z`` or a non-positive ``n_i`` inside the plasma is refused with
the location.

Checked source (``zeff_source="checked"``): the rule of :mod:`.zeff_sources`, at the thresholds the
caller supplies (``zeff_rule["thresholds"]``, required: they were calibrated on one device and have
no default), tests each candidate per slice -- an impurity density: I-1
coverage of its measurement points, I-2 not a placeholder, I-3 positive main-ion density with the
fast ions in quasineutrality, I-4 consistency with supplied raw analyses; a line-integrated Z_eff:
L-1 own uncertainty, L-2 median relative uncertainty below a threshold, L-3 not a copy of the
impurity-derived value, L-4 not radially flat -- and decides: a qualified impurity source, else a
qualified line-integrated value, else an unverified impurity source (used, labeled and warned),
else refuse.  A test that cannot be evaluated (no points, no uncertainty, no raw analyses) leaves
its candidate "unverified", never "qualified"; a missing fast-ion density does not (I-3 is then
recorded as evaluated without fast ions).  A candidate named explicitly on the checked route
(``zeff_rule={"override": <name>}``) is used only if it does not fail its tests, unless the caller
also accepts that explicitly (``"accept_failed": True``, recorded and warned).  The full rule record
(every candidate, test value, verdict, threshold and the decision) is stored in
``KineticInputs.record["zeff_rule"]`` and summarized in the provenance.

Ion-temperature coverage (``ti_coverage``, required): the caller passes the ion-temperature measurement points of
the slice (the analysis the ``T_i`` profile was fitted to) and states the core criterion (``core_psi_n_max``: a psi_N,
or ``None`` for none; there is no default, the value depends on the device's diagnostic coverage).  A slice with no
valid point inside the plasma boundary (or, criterion applied, none at psi_N <= ``core_psi_n_max``) has an ion
temperature that is not measured there: it is refused (:class:`TiCoverageRefused`, with the check's record) unless the
caller names an assumption for it (``"assumption": "equal_to_electron"``: ``T_i = T_e`` over the whole table, with a
relative uncertainty the caller states; or ``"assumption": "ratio_to_electron"``: ``T_i = r T_e`` with the ratio
``r`` the caller supplies on the table (``assumption_ratio``; e.g. the measured ``T_i/T_e`` of the neighboring covered
slices interpolated in time), its relative uncertainty (a number or an array on the table) and a description of where
the ratio comes from (``assumption_detail``, recorded as given)).  An applied assumption is recorded (``record["ti_coverage"]``: assumed, the
rule, the radial range, the stated uncertainty), named in the provenance and warned about; it is never applied
silently, and a named assumption on a covered slice is recorded and not applied.

Coordinate (``coordinate``, required, no default: the coordinate the producer gave the profiles on):

* ``coordinate="psi_n"``: profiles on psi_N are used on the fit's own psi_N.  They are evaluated at the
  CURRENT equilibrium's psi_N in every pass (recorded as "psi_N kept ... (mapped through ours)").
* ``coordinate="rho_tor_norm"``: profiles on rho_tor,norm are placed by the CURRENT equilibrium's
  rho_tor,norm in every pass.
Placement (``placement``, for ``coordinate="psi_n"`` only):

* ``placement="psi_n"`` (default): psi_N kept, as above.
* ``placement="minor_radius"`` (opt-in): every pass places the profiles by normalized outboard-midplane minor
  radius x = (R - R_axis) / (R_sep - R_axis).  The producer's map x_prod(c) comes from its midplane table
  (``midplane_radius``, built once here by :func:`.placement.producer_map`); the fit's map x_fit(psi_N) comes
  from the horizontal ray through the magnetic axis of the equilibrium the pass is evaluated on
  (:func:`.current_model.evaluate_geometry`).  A profile is evaluated at the producer label
  c(psi_N) = x_prod^-1(x_fit(psi_N)), through its own interpolant in the producer coordinate.  Every array given on
  ``x`` rides the same map: n_e, T_e, T_i, the chosen Z_eff and with it n_imp and n_i, and n_fast.  The fast-ion
  pressure and the driven current (:class:`.current_model.SourceProfiles`) do not.  When the producer map cannot
  be built (no table, or a guard of :func:`.placement.producer_map` fails) the inputs keep psi_N; that fallback is
  recorded (``record["placement"]``) and warned about (:class:`PlacementFallbackWarning`).  With
  ``coordinate="rho_tor_norm"`` the option is refused.  A fit whose first center does not start under the option is
  made once more with psi_N kept, recorded and warned about (:func:`.fit.reconstruct`).  The fit's reported
  uncertainties do not include the placement's dependence on the fit parameters: the Jacobian columns hold the map of
  the center's pass fixed, so the covariance omits d(placement)/d(parameters) (stated in the fit's placement record).

On the checked Z_eff route the rule's test regions are in psi_N and its point regions in rho_tor,norm, so the
rule needs the producing equilibrium's map between the two: for inputs on rho_tor,norm the psi_N of every ``x``
(``zeff_rule["psi_n"]``, required); for inputs on psi_N the safety factor of every ``x`` (``zeff_rule["q"]``),
from which the map follows as rho_tor,norm = sqrt(Phi_N) with Phi_N(psi_N) = int_0^psi_N q / int_0^1 q
(:func:`.zeff_sources.rho_map_from_q`).  Measurement points (:class:`.zeff_sources.MeasurementPoints`) carry
``rho``, ``psi_N`` or both; a coordinate a point does not carry is taken from the map.  On a psi_N table without
``zeff_rule["q"]`` the points must carry every coordinate a test needs (``rho`` for the fit points; ``rho`` and
``psi_N`` for raw analyses), or the checked route is refused: the chosen source never depends on which coordinate
the points happen to carry.  The map used is named in ``record["zeff_rule"]["radial_map"]``.

The result evaluates on any equilibrium through :meth:`KineticInputs.profiles_at` with that
equilibrium's ``(psi_N, rho)`` pair; the current model calls it on every pass.

Source points (``source_points``, optional): the producer's own points on ``x``'s coordinate (e.g. the points of
the file the profiles were read from), kept on the result.  The current model merges those with psi_N in its
window into its physics grid and its solver knots (:mod:`.current_model`, "Source points").  None (default): the
grids of the model's rules alone.  Refused with ``placement="minor_radius"`` (the points would need the placement's
map); recorded in ``record["source_points"]``.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import json
import warnings
from dataclasses import dataclass, field, replace
from typing import Any, Dict, Optional

import numpy as np
from scipy.interpolate import PchipInterpolator

from . import placement as _pl
from . import zeff_sources as _zr

EC = 1.602176634e-19

__all__ = ["KineticInputs", "assemble_kinetic_inputs", "zeff_from_impurity_density", "COORDINATES",
           "CHECKED", "ZEFF_RULE_OPTIONS", "FAST_IONS_NONE", "ti_coverage_check", "TiCoverageRefused",
           "TiCoverageWarning", "TI_COVERAGE_KEYS", "TI_ASSUMPTIONS", "TI_EQUAL_TO_ELECTRON", "TI_RATIO_TO_ELECTRON", "TI_COVERED",
           "TI_NOT_COVERED", "PLACEMENTS", "PSI_N_KEPT", "PLACEMENT_NEAR_AXIS", "PlacementFallbackWarning"]

#: Coordinates a kinetic table can carry.
COORDINATES = ("rho_tor_norm", "psi_n")
#: Placements of profiles on psi_N (module docstring): psi_N kept (default) and normalized minor radius (opt-in).
PLACEMENTS = ("psi_n", "minor_radius")
#: ``x_map`` value of :meth:`KineticInputs.profiles_at` that evaluates minor-radius inputs with psi_N kept, stated by
#: the caller (a starting state, which has no solved equilibrium to build the map on).
PSI_N_KEPT = "psi_n_kept"
#: Near-axis sampling rule of the fit's ray (:data:`.placement.NEAR_AXIS_RULES`).
PLACEMENT_NEAR_AXIS = "axis_offset_1mm"
#: What the minor-radius placement moves and what it leaves (recorded with the placement).
_PLACEMENT_CARRIED = ["n_e", "T_e", "T_i", "Z_eff (the chosen candidate)", "n_imp (K3)", "n_i (K4)", "n_fast"]
_PLACEMENT_NOT_CARRIED = ["fast-ion pressure and driven current (SourceProfiles: on their own coordinate)",
                          "Z_eff rule and T_i coverage tests (made at assembly, in the producer coordinate)"]


class PlacementFallbackWarning(UserWarning):
    """The minor-radius placement was requested but psi_N is kept (no producer map at assembly, or a fit whose first
    center does not start under it); the reason is in the record."""
#: The ``zeff_source`` value that applies the checked-source rule (module docstring).
CHECKED = "checked"
#: ``n_fast`` value that declares the absence of fast ions (:func:`assemble_kinetic_inputs`; the zero density is
#: then a stated input, recorded, never a silent default).
FAST_IONS_NONE = "none"
#: Keys of the ``zeff_rule`` options: ``thresholds`` (REQUIRED: a :class:`.zeff_sources.ZeffRuleThresholds`
#: or a dict of its fields), and, optional, ``psi_n`` (psi_N of every ``x`` from the producing equilibrium,
#: required for a ``rho_tor_norm`` table: the rule's regions are in psi_N), ``q`` (the safety factor of every ``x``
#: from the producing equilibrium, for a ``psi_n`` table only: it gives the rule its rho_tor,norm map; required
#: when a measurement point lacks a coordinate a test needs; values outside the boundary are not used),
#: ``slice_time`` [s], ``slice_window`` ``(t0, t1)`` [s], ``override`` (a candidate name), ``accept_failed``
#: (bool), ``fast_ions`` (``"none"``: the caller declares there are no fast ions, as ``n_fast="none"`` does;
#: otherwise the ``n_fast`` given is used).
ZEFF_RULE_OPTIONS = ("psi_n", "q", "slice_time", "slice_window", "override", "accept_failed", "fast_ions",
                     "thresholds")
#: Keys a candidate may carry when given as a dict (``value`` and ``kind`` required).
_CANDIDATE_KEYS = ("kind", "value", "sigma", "fit_points", "raw_points", "provenance", "core_median_series")
#: Keys of the ``ti_coverage`` argument of :func:`assemble_kinetic_inputs`: ``points`` and ``core_psi_n_max`` are
#: required (``core_psi_n_max`` may be ``None``, stated), ``slice_window`` (required for points that carry times),
#: ``assumption`` and ``assumption_sigma_rel`` optional; ``assumption_ratio`` and ``assumption_detail`` are required
#: with, and allowed only with, the assumption ``"ratio_to_electron"``.
TI_COVERAGE_KEYS = ("points", "core_psi_n_max", "slice_window", "assumption", "assumption_sigma_rel",
                    "assumption_ratio", "assumption_detail")
#: The assumptions a caller may name for an ion temperature that is not measured inside the boundary: ``T_i = T_e``,
#: and ``T_i = r T_e`` with a ratio ``r`` the caller supplies on the table and describes.
TI_EQUAL_TO_ELECTRON = "equal_to_electron"
TI_RATIO_TO_ELECTRON = "ratio_to_electron"
TI_ASSUMPTIONS = (TI_EQUAL_TO_ELECTRON, TI_RATIO_TO_ELECTRON)
#: Verdicts of :func:`ti_coverage_check`.
TI_COVERED, TI_NOT_COVERED = "covered", "not_covered"


class TiCoverageRefused(ValueError):
    """The ion temperature is not measured inside the plasma boundary on this slice and no assumption was named
    (:func:`assemble_kinetic_inputs`).  ``record`` holds the coverage check's record."""

    def __init__(self, message, record=None):
        super().__init__(message)
        self.record = record


class TiCoverageWarning(UserWarning):
    """An assumed ion temperature is in use (the slice's ion temperature is not measured inside the boundary)."""


def ti_coverage_check(points, *, core_psi_n_max, slice_window=None):
    """Whether the ion temperature is measured inside the plasma boundary on one slice; returns the check's record.

    Parameters
    ----------
    points : :class:`.zeff_sources.MeasurementPoints` or its dict
        The ion-temperature measurement points of the analysis the ``T_i`` profile was fitted to: ``value`` [eV],
        ``psi_N`` (of the producing equilibrium; required), optional ``sigma`` and ``time`` [s].  Padding
        (non-finite or fill-magnitude entries) is dropped.  A valid point has a finite value > 0, a finite psi_N and,
        when an uncertainty is given for it, a finite uncertainty > 0; it is inside the boundary at psi_N <= 1.
    core_psi_n_max : float or None
        Required, no default: the innermost valid point inside the boundary must lie at psi_N <= this value
        (0 < value <= 1); ``None`` states that no core criterion is applied (recorded).
    slice_window : (t0, t1) [s], optional
        Required when the points carry times: only the points inside it (inclusive) count.

    Covered: at least one valid point inside the boundary and, the criterion applied, the innermost of them at
    psi_N <= ``core_psi_n_max``.
    """
    pts = _zr.MeasurementPoints.coerce(points, label="ion-temperature points")
    if pts is None or pts.psi_N is None:
        raise ValueError("ti_coverage points need 'value' and 'psi_N' (psi_N of the producing equilibrium)")
    if core_psi_n_max is not None:
        core_psi_n_max = float(core_psi_n_max)
        if not 0.0 < core_psi_n_max <= 1.0:
            raise ValueError("core_psi_n_max must lie in (0, 1], or be None (no core criterion, stated)")
    big = _zr.FILL_ABS_MIN
    v = np.asarray(pts.value, dtype=float).ravel()
    p = np.asarray(pts.psi_N, dtype=float).ravel()
    if p.shape != v.shape:
        raise ValueError("ti_coverage points: 'value' and 'psi_N' must have the same length")
    with np.errstate(invalid="ignore"):
        ok = np.isfinite(v) & (np.abs(v) < big) & np.isfinite(p) & (np.abs(p) < big)
        n = int(ok.sum())
        valid = ok & (v > 0)
        if pts.sigma is not None:
            s = np.asarray(pts.sigma, dtype=float).ravel()
            if s.shape != v.shape:
                raise ValueError("ti_coverage points: 'sigma' must have the length of 'value'")
            valid &= np.isfinite(s) & (s > 0) & (np.abs(s) < big)
    window = "points carry no times (taken as selected for this slice)"
    if pts.time is not None:
        if slice_window is None:
            raise ValueError("ti_coverage points carry times: pass ti_coverage['slice_window'] = (t0, t1) [s]")
        a, b = float(slice_window[0]), float(slice_window[1])
        t = np.asarray(pts.time, dtype=float).ravel()
        valid &= (t >= a) & (t <= b)
        window = f"the slice's window [{a:.4f}, {b:.4f}] s"
    inside = valid & (p <= 1.0)
    ni = int(inside.sum())
    inner = float(p[inside].min()) if ni else None
    outer = float(p[inside].max()) if ni else None
    why = []
    if ni == 0:
        why.append(f"no valid point inside the boundary ({n} point(s) given, {int(valid.sum())} valid)")
    elif core_psi_n_max is not None and inner > core_psi_n_max:
        why.append(f"innermost valid point at psi_N {inner:.3f} (> core_psi_n_max {core_psi_n_max:g})")
    return dict(verdict=TI_NOT_COVERED if why else TI_COVERED, points=str(pts.label), n_points=n,
                n_valid=int(valid.sum()), n_valid_inside=ni, psi_n_inner=inner, psi_n_outer=outer,
                core_psi_n_max=core_psi_n_max,
                core_criterion=("applied" if core_psi_n_max is not None else
                                "not applied (core_psi_n_max=None, stated by the caller)"),
                window=window, reason="; ".join(why) if why else "covered")


def _ti_coverage(x, coordinate, out, opts):
    """The coverage check on the slice and the refusal or the named assumption (module docstring).  Replaces
    ``out["ti"]`` when an assumption is applied; returns the record."""
    if not isinstance(opts, dict):
        raise ValueError("ti_coverage must be a dict (TI_COVERAGE_KEYS)")
    unknown = set(opts) - set(TI_COVERAGE_KEYS)
    if unknown or "points" not in opts or "core_psi_n_max" not in opts:
        raise ValueError(f"ti_coverage needs 'points' and 'core_psi_n_max' (a psi_N, or None stated) and may carry "
                         f"only {TI_COVERAGE_KEYS} (got {sorted(opts)})")
    rule, sig = opts.get("assumption"), opts.get("assumption_sigma_rel")
    if rule is not None and rule not in TI_ASSUMPTIONS:
        raise ValueError(f"ti_coverage assumption must be one of {TI_ASSUMPTIONS} (or omitted: refuse)")
    ratio, detail = opts.get("assumption_ratio"), opts.get("assumption_detail")
    by_ratio = rule == TI_RATIO_TO_ELECTRON
    if sig is not None:
        sig = np.asarray(sig, dtype=float)
        if sig.ndim and not (by_ratio and sig.shape == x.shape):
            raise ValueError("ti_coverage: 'assumption_sigma_rel' must be one number (with the assumption "
                             f"{TI_RATIO_TO_ELECTRON!r} it may be an array on the table)")
    if rule is not None and not (sig is not None and np.all(np.isfinite(sig)) and np.all(sig > 0)):
        raise ValueError("ti_coverage: an assumption needs 'assumption_sigma_rel', the relative 1-sigma uncertainty "
                         "of the assumed T_i (> 0), stated by the caller")
    if rule is None and sig is not None:
        raise ValueError("ti_coverage: 'assumption_sigma_rel' is given without an assumption")
    if not by_ratio and (ratio is not None or detail is not None):
        raise ValueError(f"ti_coverage: 'assumption_ratio' and 'assumption_detail' belong to the assumption "
                         f"{TI_RATIO_TO_ELECTRON!r} only")
    if by_ratio:
        if ratio is None or not isinstance(detail, dict) or not detail:
            raise ValueError(f"ti_coverage: the assumption {TI_RATIO_TO_ELECTRON!r} needs 'assumption_ratio' (T_i/T_e "
                             "on the table) and 'assumption_detail' (a dict saying where the ratio comes from, "
                             "recorded as given)")
        ratio = np.asarray(ratio, dtype=float)
        if ratio.shape != x.shape or not (np.all(np.isfinite(ratio)) and np.all(ratio > 0)):
            raise ValueError("ti_coverage: 'assumption_ratio' must be finite and > 0 at every point of the table")
        try:
            detail = json.loads(json.dumps(detail))
        except (TypeError, ValueError) as err:
            raise ValueError("ti_coverage: 'assumption_detail' must hold plain numbers, strings, lists and "
                             "dicts") from err
    rec = ti_coverage_check(opts["points"], core_psi_n_max=opts["core_psi_n_max"],
                            slice_window=opts.get("slice_window"))
    rec["assumption_named"] = rule
    if rec["verdict"] == TI_COVERED:
        rec["ti"] = "measured"
        if rec["core_psi_n_max"] is None:
            # no core criterion: "measured" may rest on points near the edge only; the record states how far in
            rec["ti_extent"] = (f"measured points from psi_N {rec['psi_n_inner']:.3f} to {rec['psi_n_outer']:.3f}; no "
                                "core criterion applied (core_psi_n_max=None): inside the innermost point T_i is the "
                                "profile's own shape, not a measurement")
        if rule is not None:
            rec["note"] = f"assumption {rule!r} named but not applied: the ion temperature is measured"
        return rec
    if rule is None:
        raise TiCoverageRefused(
            "ion temperature not measured inside the plasma boundary: " + rec["reason"] + "; refused (pass "
            f"ti_coverage={{..., 'assumption': {TI_EQUAL_TO_ELECTRON!r}, 'assumption_sigma_rel': <stated>}} to fit "
            f"it with T_i = T_e, or the assumption {TI_RATIO_TO_ELECTRON!r} with a supplied T_i/T_e, recorded)", rec)
    rec["ti"] = "assumed"
    note = "stated by the caller and recorded; the kinetic inputs carry no uncertainties"
    if by_ratio:
        out["ti"] = ratio * out["te"]
        statement = "T_i = r T_e, r supplied by the caller"
        sig_rec = float(sig) if not sig.ndim else [float(v) for v in sig]
        sig_txt = f"{float(sig):g}" if not sig.ndim else f"{float(np.median(sig)):g} (median over the table)"
        rec["assumption"] = dict(rule=rule, statement=statement, sigma_rel=sig_rec, sigma_note=note,
                                 ratio=[float(v) for v in ratio], detail=detail, coordinate=coordinate,
                                 range=[float(x[0]), float(x[-1])], extent="the whole table")
    else:
        out["ti"] = out["te"].copy()
        statement, sig_txt = "T_i = T_e", f"{float(sig):g}"
        rec["assumption"] = dict(rule=rule, statement=statement, sigma_rel=float(sig), sigma_note=note,
                                 coordinate=coordinate, range=[float(x[0]), float(x[-1])], extent="the whole table")
    rec["assumption"]["sigma_text"] = sig_txt
    warnings.warn(f"ion temperature ASSUMED ({statement}, rule {rule!r}, stated relative 1-sigma {sig_txt}) over "
                  f"{coordinate} [{x[0]:g}, {x[-1]:g}]: not measured inside the boundary ({rec['reason']})",
                  TiCoverageWarning, stacklevel=3)
    return rec


def zeff_from_impurity_density(ne, nimp, z_imp):
    """``Z_eff = 1 + Z (Z - 1) n_imp / n_e`` (module docstring, (K1)-(K2) with singly charged main and
    fast ions)."""
    ne, nimp = np.asarray(ne, float), np.asarray(nimp, float)
    return 1.0 + float(z_imp) * (float(z_imp) - 1.0) * nimp / ne


@dataclass
class KineticInputs:
    """Kinetic profiles on one coordinate with provenance (build with :func:`assemble_kinetic_inputs`).

    Arrays on ``x`` (``coordinate`` = ``"rho_tor_norm"`` or ``"psi_n"``): ``ne``, ``ni``, ``nimp``,
    ``n_fast`` [m^-3], ``te``, ``ti`` [eV], ``zeff``.  ``provenance`` names the source of every
    profile; ``record`` holds the Z_eff candidates, the choice, the coordinate mapping and checks.
    """
    coordinate: str
    x: np.ndarray
    ne: np.ndarray
    te: np.ndarray
    ti: np.ndarray
    zeff: np.ndarray
    ni: np.ndarray
    nimp: np.ndarray
    n_fast: np.ndarray
    z_imp: float
    provenance: Dict[str, str] = field(default_factory=dict)
    record: Dict[str, Any] = field(default_factory=dict)
    source: str = ""
    #: The producing equilibrium's outboard-midplane major radius against its psi_N (``psi_n``, ``r_m`` [m],
    #: ``source``), when the caller supplied it (:func:`assemble_kinetic_inputs`); read only by the fit's
    #: radial-coordinate record, never by the model.
    midplane_radius: Optional[Dict[str, Any]] = None
    #: The placement state with ``placement="minor_radius"`` (:func:`assemble_kinetic_inputs`): ``requested``,
    #: ``used`` (``"minor_radius"`` or ``"psi_n"``), ``producer`` (:class:`.placement.ProducerMap` or None),
    #: ``near_axis`` and ``fallback`` (None or a dict with ``stage`` and ``reason``).  None: psi_N kept, not requested.
    placement: Optional[Dict[str, Any]] = None
    #: The producer's own points on ``coordinate`` (module docstring, "Source points"); None: not given.
    source_points: Optional[np.ndarray] = None

    def placed_by_minor_radius(self):
        """True when these inputs are placed by normalized minor radius (evaluation needs ``x_map``)."""
        return self.placement is not None and self.placement.get("used") == "minor_radius"

    def _placed_coord(self, psi_n, rho, x_map):
        """The producer coordinate at which to evaluate, with ``x_map`` given or the minor-radius placement in use."""
        if not self.placed_by_minor_radius():
            if x_map is None or (isinstance(x_map, str) and x_map == PSI_N_KEPT):
                return self._coord(psi_n, rho)
            raise ValueError("x_map applies only to kinetic inputs placed by minor radius")
        if x_map is None:
            raise ValueError("these kinetic inputs are placed by normalized minor radius: pass x_map (the placement "
                             "of the equilibrium they are evaluated on, current_model.evaluate_geometry) or "
                             f"x_map={PSI_N_KEPT!r} (psi_N kept, stated by the caller)")
        if isinstance(x_map, str):
            if x_map != PSI_N_KEPT:
                raise ValueError(f"x_map must be a placement.Placement or {PSI_N_KEPT!r}")
            return self._coord(psi_n, None)
        prod = self.placement["producer"]
        if not isinstance(x_map, _pl.Placement) or x_map.producer.record.get("sha256") != prod.record.get("sha256"):
            raise ValueError("x_map is not a placement of these inputs' producer table")
        if psi_n is None:
            raise ValueError("kinetic inputs placed by minor radius: pass psi_n")
        p = np.asarray(psi_n, dtype=float)
        if np.any(p < -1e-12) or np.any(p > 1.0 + 1e-12) or not np.all(np.isfinite(p)):
            raise ValueError("the minor-radius placement is defined for psi_N in [0, 1] (no extrapolation)")
        return x_map.c_of_psi(np.clip(p, 0.0, 1.0))

    def psi_n_kept(self, *, stage, reason, **detail):
        """A copy of minor-radius inputs with psi_N kept (the explicit fallback, ``stage`` and ``reason`` recorded,
        with ``detail``); everything else unchanged."""
        if not self.placed_by_minor_radius():
            raise ValueError("these inputs are not placed by minor radius")
        fb = dict(stage=str(stage), reason=str(reason), **detail)
        rec = dict(self.record)
        rec["placement"] = dict(rec.get("placement") or {}, used="psi_n", fallback=json.loads(json.dumps(fb)))
        rec["mapping"] = (_MAPPING_PSI_N + f"; FALLBACK from the minor-radius placement ({stage}): {reason}")
        return replace(self, placement=dict(self.placement, used="psi_n", fallback=fb), record=rec)

    def _f(self, name):
        cache = self.__dict__.setdefault("_interp", {})
        if name not in cache:
            cache[name] = PchipInterpolator(self.x, getattr(self, name), extrapolate=False)
        return cache[name]

    def _coord(self, psi_n, rho):
        q = rho if self.coordinate == "rho_tor_norm" else psi_n
        if q is None:
            raise ValueError(f"kinetic inputs are on {self.coordinate}: pass it")
        q = np.asarray(q, dtype=float)
        if np.any(q < self.x[0] - 1e-12) or np.any(q > self.x[-1] + 1e-12):
            raise ValueError(f"kinetic inputs cover {self.coordinate} [{self.x[0]:g}, {self.x[-1]:g}]; requested "
                             f"[{q.min():g}, {q.max():g}] (no extrapolation)")
        return np.clip(q, self.x[0], self.x[-1])

    def profiles_at(self, psi_n=None, rho=None, x_map=None):
        """Every profile at the given surfaces of an equilibrium (``psi_N`` and/or ``rho_tor,norm``; the
        one matching ``coordinate`` is used).  Returns ``ne, te, ni, ti, zeff, nimp, n_fast``.  ``x_map``: with the
        minor-radius placement in use, required: the :class:`.placement.Placement` of that equilibrium (the profiles
        are evaluated at its producer label c(psi_N)), or :data:`PSI_N_KEPT`."""
        q = self._coord(psi_n, rho) if x_map is None and self.placement is None else \
            self._placed_coord(psi_n, rho, x_map)
        return {k: self._f(k)(q) for k in ("ne", "te", "ni", "ti", "zeff", "nimp", "n_fast")}

    def with_temperature_factor(self, s):
        """These inputs with BOTH temperatures multiplied by ``s`` (``T_e -> s T_e``, ``T_i -> s T_i``; densities and
        ``Z_eff`` untouched): the kinetic inputs a fit sees at the temperature factor ``s`` (``s_temp`` of
        :mod:`.fit`).  Everything computed from them (thermal pressure, bootstrap current, conductivity) follows.
        ``s = 1`` returns this object itself; the copy's record and provenance name the factor."""
        s = float(s)
        if s == 1.0:
            return self
        if not (np.isfinite(s) and s > 0):
            raise ValueError("the temperature factor must be finite and > 0")
        cache = self.__dict__.setdefault("_scaled", {})
        if s not in cache:
            if len(cache) > 64:
                cache.clear()
            prov = dict(self.provenance)
            for k in ("te", "ti"):
                prov[k] = f"{prov.get(k, 'caller')}; MULTIPLIED by the fitted temperature factor {s:.6g}"
            cache[s] = replace(self, te=self.te * s, ti=self.ti * s, provenance=prov,
                               record=dict(self.record, temperature_factor=s))
        return cache[s]

    def thermal_pressure_at(self, psi_n=None, rho=None, x_map=None):
        """(K5): ``e (n_e T_e + (n_i + n_imp) T_i)`` [Pa], full frame (``x_map`` as :meth:`profiles_at`)."""
        d = self.profiles_at(psi_n, rho, x_map)
        return EC * (d["ne"] * d["te"] + (d["ni"] + d["nimp"]) * d["ti"])


def assemble_kinetic_inputs(x, ne, te, ti, *, zeff_candidates, zeff_source, z_imp, coordinate,
                            n_fast=None, n_fast_source=None, provenance=None, ni_reference=None, source="",
                            disagreement_range=(0.0, 0.9), zeff_rule=None, midplane_radius=None, ti_coverage=None,
                            placement="psi_n", source_points=None):
    """Build :class:`KineticInputs` (module docstring).

    Parameters
    ----------
    x : array
        Radial coordinate of every input array: rho_tor,norm or psi_N (``coordinate``), strictly
        increasing, covering [0, 1] (no extrapolation is done).
    coordinate : ``"psi_n"`` or ``"rho_tor_norm"``
        Required, no default: the coordinate of ``x`` as the producer gave it.  ``"psi_n"``: the profiles are
        used on the fit's own psi_N in every pass.  ``"rho_tor_norm"``: they are placed by the fit's own
        rho_tor,norm in every pass.  There is no default because a psi_N array read as rho_tor,norm would be
        misplaced at every radius.
    ne, te, ti : arrays on x
        [m^-3], [eV], [eV].
    zeff_candidates : dict
        ``name -> ("zeff", array)`` or ``name -> ("impurity_density", array)``, or ``name -> dict``
        with ``kind`` and ``value`` and, for the checked route, optionally ``sigma`` (1-sigma on x),
        ``fit_points`` (the points the profile was fitted to: a :class:`.zeff_sources.MeasurementPoints`
        or its dict), ``raw_points`` (raw analyses with times, for I-1 / I-4), ``provenance`` (str,
        recorded) and, for a line-integrated value, ``core_median_series`` (the advisory); at least
        one entry.  The checked route takes at most one candidate of each kind.
    zeff_source : str
        The candidate used, or ``"checked"`` for the checked-source rule (required: there is no
        default).
    zeff_rule : dict, optional
        Options of the checked route (:data:`ZEFF_RULE_OPTIONS`); refused with a named source.
    z_imp : float
        Charge of the single impurity species (> 1).
    n_fast : array on x, or ``"none"``
        Fast-ion density [m^-3] from the source provider, or :data:`FAST_IONS_NONE` (``"none"``) to declare that
        there are no fast ions (the zero density is then a stated input, recorded).  Required: ``None`` is
        refused (a missing fast-ion density is never taken as zero silently).
    n_fast_source : str, optional
        Name of the fast-ion source, recorded (default: what was declared).
    ni_reference : array on x, optional
        A main-ion density from the producer (e.g. a transport code's), compared, never used.
    midplane_radius : (psi_n, r_m) or (psi_n, r_m, source), optional
        The producing equilibrium's outboard-midplane major radius [m] against its psi_N (both strictly
        increasing, finite).  Kept on the result for the fit's radial-coordinate record (how far the fitted
        surfaces sit from the producer's in real space).  With ``placement="psi_n"`` it does not enter the model;
        with ``placement="minor_radius"`` it is the producer's map (module docstring).  The source defaults to
        "the producing equilibrium".  The records say "not supplied" without it.  A table that is not usable (not
        two finite 1-D arrays of equal length, or not strictly increasing) is not kept: the record names the
        reason, and the minor-radius placement then keeps psi_N (its documented fallback).
    placement : ``"psi_n"`` (default) or ``"minor_radius"``
        How profiles on psi_N are placed on the fit's equilibrium (module docstring, "Placement").
        ``"minor_radius"`` needs ``coordinate="psi_n"`` (refused otherwise) and the producer's ``midplane_radius``;
        without a usable producer map psi_N is kept, recorded in ``record["placement"]`` and warned about.
    ti_coverage : dict
        Required (``None`` is refused): the ion-temperature coverage check of the slice (module docstring;
        :data:`TI_COVERAGE_KEYS`, :func:`ti_coverage_check`).  ``points``: the ion-temperature measurement points;
        ``core_psi_n_max``: a psi_N or ``None`` (stated); ``slice_window``: for points with times; ``assumption``
        (:data:`TI_ASSUMPTIONS`) with ``assumption_sigma_rel`` (and, for ``"ratio_to_electron"``, ``assumption_ratio``
        and ``assumption_detail``): used only when the slice is not covered.  A slice that
        is not covered, with no assumption named, raises :class:`TiCoverageRefused`.  Recorded in
        ``record["ti_coverage"]``.
    source_points : array, optional
        The producer's own points on ``coordinate`` (module docstring, "Source points"): finite, inside ``x``'s
        range; kept on the result (sorted, duplicates removed) and recorded in ``record["source_points"]``.  Refused
        with ``placement="minor_radius"``.
    """
    if coordinate not in COORDINATES:
        raise ValueError(f"coordinate is required and must be one of {COORDINATES} (got {coordinate!r}): the "
                         "coordinate of x as the producer gave it; there is no default")
    if placement not in PLACEMENTS:
        raise ValueError(f"placement must be one of {PLACEMENTS} (got {placement!r})")
    if placement == "minor_radius" and source_points is not None:
        raise ValueError("source_points with placement='minor_radius': not supported (the points would need the "
                         "placement's map); give one or the other")
    if placement == "minor_radius" and coordinate != "psi_n":
        raise ValueError("placement='minor_radius' is for profiles on psi_N (coordinate='psi_n'); profiles on "
                         "rho_tor,norm are placed by the fit's own rho_tor,norm")
    if not zeff_candidates:
        raise ValueError("give at least one Z_eff candidate")
    if CHECKED in zeff_candidates:
        raise ValueError(f"{CHECKED!r} is reserved for the checked-source rule; rename that candidate")
    checked = zeff_source == CHECKED
    if zeff_source is None or not (checked or zeff_source in zeff_candidates):
        raise ValueError(f"zeff_source must name one of the candidates {sorted(zeff_candidates)} or be "
                         f"{CHECKED!r}: there is no default Z_eff source")
    if zeff_rule is not None and not checked:
        raise ValueError(f"zeff_rule options apply only with zeff_source={CHECKED!r}")
    z = float(z_imp)
    if not z > 1.0:
        raise ValueError("z_imp must be > 1")
    x = np.asarray(x, dtype=float)
    if x.ndim != 1 or np.any(np.diff(x) <= 0):
        raise ValueError("x must increase strictly")
    arrs = dict(ne=ne, te=te, ti=ti)
    out = {}
    for k, v in arrs.items():
        v = np.asarray(v, dtype=float)
        if v.shape != x.shape or not np.all(np.isfinite(v)):
            raise ValueError(f"'{k}' must be finite and on x")
        out[k] = v
    inside = x <= 1.0
    for k in ("ne", "te", "ti"):
        if np.any(out[k][inside] <= 0):
            raise ValueError(f"'{k}' must be positive inside the plasma")
    if n_fast is None:
        raise ValueError("n_fast is required: the fast-ion density on x, or n_fast='none' to declare that there are "
                         "no fast ions (a missing fast-ion density is never taken as zero silently)")
    declared_none = isinstance(n_fast, str)
    if declared_none and n_fast != FAST_IONS_NONE:
        raise ValueError(f"n_fast must be an array on x or {FAST_IONS_NONE!r} (declared: no fast ions)")
    nf = np.zeros_like(x) if declared_none else np.asarray(n_fast, dtype=float)
    if nf.shape != x.shape or not np.all(np.isfinite(nf)) or np.any(nf < 0):
        raise ValueError("n_fast must be finite, >= 0 and on x")
    if n_fast_source is None:
        n_fast_source = "declared by the caller: no fast ions" if declared_none else "supplied (source not named)"
    if ti_coverage is None:
        raise ValueError("ti_coverage is required: the ion-temperature measurement points of the slice and the core "
                         "criterion, dict(points=..., core_psi_n_max=<psi_N or None>) (an ion temperature is never "
                         "taken as measured without the check)")
    ti_rec = _ti_coverage(x, coordinate, out, ti_coverage)
    rec = dict(z_imp=z, n_fast_source=n_fast_source, zeff_source=zeff_source, candidates={}, ti_coverage=ti_rec)
    cand = {}
    specs = {}
    for name, spec in zeff_candidates.items():
        if isinstance(spec, dict):
            unknown = set(spec) - set(_CANDIDATE_KEYS)
            if unknown or "kind" not in spec or "value" not in spec:
                raise ValueError(f"Z_eff candidate {name!r}: a dict needs 'kind' and 'value' and may carry only "
                                 f"{_CANDIDATE_KEYS} (got {sorted(spec)})")
            spec = dict(spec)
        else:
            kind_, arr_ = spec
            spec = dict(kind=kind_, value=arr_)
        specs[name] = spec
        kind, arr = spec["kind"], spec["value"]
        arr = np.asarray(arr, dtype=float)
        if arr.shape != x.shape or not np.all(np.isfinite(arr)):
            raise ValueError(f"Z_eff candidate {name!r} must be finite and on x")
        if kind == "zeff":
            zc = arr
        elif kind == "impurity_density":
            if np.any(arr[inside] < 0):
                raise ValueError(f"impurity density {name!r} is negative inside the plasma")
            with np.errstate(divide="ignore", invalid="ignore"):
                zc = zeff_from_impurity_density(out["ne"], arr, z)
            if not np.all(np.isfinite(zc)):
                i = int(np.argmin(np.isfinite(zc)))
                raise ValueError(f"Z_eff from the impurity density {name!r} is not finite at {coordinate} = "
                                 f"{x[i]:.4g} (n_e = {out['ne'][i]:.3e}): an impurity density needs n_e > 0 at every "
                                 "point of the table, also outside the plasma")
        else:
            raise ValueError(f"candidate {name!r}: kind must be 'zeff' or 'impurity_density'")
        cand[name] = zc
        sel = inside & (x >= disagreement_range[0]) & (x <= disagreement_range[1])
        rec["candidates"][name] = dict(kind=kind, min=float(zc[inside].min()), max=float(zc[inside].max()),
                                       median=float(np.median(zc[sel])) if np.any(sel) else None)
        if spec.get("provenance") is not None:
            rec["candidates"][name]["provenance"] = str(spec["provenance"])
    names = sorted(cand)
    pairs = {}
    sel = inside & (x >= disagreement_range[0]) & (x <= disagreement_range[1])
    for i, a in enumerate(names):
        for b in names[i + 1:]:
            d = (cand[a] - cand[b]) / cand[b]
            pairs[f"{a} vs {b}"] = dict(median_rel=float(np.median(d[sel])), max_abs_rel=float(np.max(np.abs(d[sel]))),
                                        range=list(disagreement_range), coordinate=coordinate)
    rec["pairwise_disagreement"] = pairs
    if checked:
        zeff_source = _checked_source(x, coordinate, out["ne"], nf, declared_none, z, specs, cand,
                                      dict(zeff_rule or {}), rec)
        rec["zeff_source"] = zeff_source
    zeff = cand[zeff_source]
    if np.any(zeff[inside] < 1.0):
        i = int(np.argmin(np.where(inside, zeff, np.inf)))
        raise ValueError(f"chosen Z_eff ({zeff_source}) < 1 at {coordinate} = {x[i]:.4g} ({zeff[i]:.4g}): refused, "
                         "nothing is clipped")
    if np.any(zeff[inside] > z):
        i = int(np.argmax(np.where(inside, zeff, -np.inf)))
        raise ValueError(f"chosen Z_eff ({zeff_source}) > Z = {z:g} at {coordinate} = {x[i]:.4g}: impossible with "
                         "one impurity of charge Z")
    nimp = out["ne"] * (zeff - 1.0) / (z * (z - 1.0))
    ni = out["ne"] - nf - z * nimp
    if np.any(ni[inside] <= 0):
        i = int(np.argmin(np.where(inside, ni, np.inf)))
        raise ValueError(f"main-ion density from quasineutrality is <= 0 at {coordinate} = {x[i]:.4g} "
                         f"(n_e {out['ne'][i]:.3e}, n_fast {nf[i]:.3e}, Z n_imp {z * nimp[i]:.3e}): inputs inconsistent")
    for k, v in (("zeff", zeff), ("nimp", nimp), ("ni", ni)):
        if not np.all(np.isfinite(v)):
            i = int(np.argmin(np.isfinite(v)))
            raise ValueError(f"derived {k!r} is not finite at {coordinate} = {x[i]:.4g} (n_e {out['ne'][i]:.3e}, "
                             f"n_fast {nf[i]:.3e}): every stored array must be finite on the whole table")
    rec["fast_ion_fraction_of_ne"] = dict(axis=float(nf[0] / out["ne"][0]), max=float(np.max(nf[inside] / out["ne"][inside])))
    if ni_reference is not None:
        nr = np.asarray(ni_reference, dtype=float)
        rec["ni_vs_reference"] = dict(median_rel=float(np.median((ni[sel] - nr[sel]) / nr[sel])),
                                      max_abs_rel=float(np.max(np.abs((ni[sel] - nr[sel]) / nr[sel]))))
    prov = dict(provenance or {})
    prov.setdefault("ne", "caller")
    prov.setdefault("te", "caller")
    prov.setdefault("ti", "caller")
    if ti_rec["ti"] == "assumed":
        a = ti_rec["assumption"]
        prov["ti"] = (f"ASSUMED: {a['statement']} (rule {a['rule']!r}, stated relative 1-sigma {a['sigma_text']}) over "
                      f"{a['coordinate']} [{a['range'][0]:g}, {a['range'][1]:g}]; not measured: {ti_rec['reason']}; "
                      f"the supplied T_i ({prov['ti']}) is not used")
    prov["zeff"] = f"candidate {zeff_source!r}"
    if checked:
        d = rec["zeff_rule"]["decision"]
        prov["zeff"] += (f" chosen by the checked-source rule ({d['source']}, {d['source_state']}"
                         + (", explicit override" if d.get("override") else "") + f"; {d['row']})")
    elif specs[zeff_source].get("provenance") is not None:
        prov["zeff"] += f" ({specs[zeff_source]['provenance']}; named by the caller, not tested)"
    else:
        prov["zeff"] += " (named by the caller, not tested)"
    prov["nimp"] = f"(K3) from n_e and Z_eff ({zeff_source}), Z = {z:g}"
    prov["ni"] = "(K4) quasineutrality with fast ions"
    prov["n_fast"] = n_fast_source
    prov["pressure"] = "(K5) e (n_e T_e + (n_i + n_imp) T_i), impurity at T_i"
    if coordinate == "psi_n":
        rec["mapping"] = _MAPPING_PSI_N
    else:
        rec["mapping"] = "native rho_tor,norm (placed by rho)"
    if x[0] > 1e-9 or x[-1] < 1.0 - 1e-9:
        raise ValueError(f"kinetic inputs must cover [0, 1] in {coordinate} (got [{x[0]:.4g}, {x[-1]:.4g}]); no "
                         "extrapolation is done")
    mid, unusable = None, None
    if midplane_radius is not None:
        if len(midplane_radius) not in (2, 3):
            raise ValueError("midplane_radius must be (psi_n, r_m) or (psi_n, r_m, source)")
        mp, mr = (np.asarray(v, dtype=float) for v in midplane_radius[:2])
        if mp.ndim != 1 or mp.shape != mr.shape or mp.size < 2 or not (np.all(np.isfinite(mp))
                                                                       and np.all(np.isfinite(mr))):
            unusable = "not two finite 1-D arrays of the same length (psi_n, r_m)"
        elif np.any(np.diff(mp) <= 0) or np.any(np.diff(mr) <= 0) or mr[0] <= 0:
            unusable = "psi_n and r_m do not increase strictly (outboard midplane, r_m > 0)"
        else:
            mid = dict(psi_n=mp, r_m=mr, source=str(midplane_radius[2]) if len(midplane_radius) > 2 else
                       "the producing equilibrium")
    if unusable is not None:
        rec["midplane_radius"] = f"supplied but not usable: {unusable}"
    else:
        rec["midplane_radius"] = ("not supplied" if mid is None else
                                  f"supplied: {mid['source']}, {mp.size} points, psi_N {mp[0]:.4g} to {mp[-1]:.4g}")
    pstate = None
    if placement == "minor_radius":
        pstate = _assembly_placement(mid, rec, unusable)
    spts = None
    if source_points is not None:
        spts = np.unique(np.asarray(source_points, dtype=float))
        if spts.ndim != 1 or not np.all(np.isfinite(spts)) or (spts.size and (spts[0] < x[0] or spts[-1] > x[-1])):
            raise ValueError(f"source_points must be finite points of {coordinate} inside x's range "
                             f"[{x[0]:g}, {x[-1]:g}]")
        rec["source_points"] = dict(n=int(spts.size), on_x=int(np.count_nonzero(np.isin(spts, x))),
                                    coordinate=coordinate, use="merged by the current model into its physics grid and "
                                    "solver knots where psi_N is in its window (current_model, 'Source points')")
    return KineticInputs(coordinate=coordinate, x=x, ne=out["ne"], te=out["te"], ti=out["ti"], zeff=zeff, ni=ni,
                         nimp=nimp, n_fast=nf, z_imp=z, provenance=prov, record=rec, source=source,
                         midplane_radius=mid, placement=pstate, source_points=spts)


#: Record text of the psi_N-kept route.
_MAPPING_PSI_N = "psi_N kept: evaluated at the reconstruction's own psi_N in every pass (mapped through ours)"


def _unplaced_points(spec):
    """The impurity candidate's point sets that lack a coordinate a test needs when there is no rho_tor,norm map:
    ``rho`` for the fit points (I-1), ``rho`` and ``psi_N`` for every raw analysis (I-1, I-4).  One phrase each."""
    out = []
    fit = _zr.MeasurementPoints.coerce(spec.get("fit_points"), "fit points")
    if fit is not None and fit.rho is None:
        out.append("the fit points carry no rho (I-1)")
    raw = spec.get("raw_points")
    raw = raw.items() if isinstance(raw, dict) else enumerate(raw or ())
    for k, p in raw:
        p = _zr.MeasurementPoints.coerce(p, label=k)
        if p is None:
            continue
        lacks = [c for c, v in (("rho", p.rho), ("psi_N", p.psi_N)) if v is None]
        if lacks:
            out.append(f"raw analysis {p.label!r} carries no {' or '.join(lacks)} (I-1, I-4)")
    return out


def _assembly_placement(mid, rec, unusable=None):
    """The producer map of ``placement="minor_radius"`` from the midplane table ``mid`` (or the explicit fallback to
    psi_N kept when it cannot be built); sets ``rec["placement"]`` and ``rec["mapping"]``; returns the state."""
    if mid is None:
        pm, reason = None, ("no producer midplane table supplied (midplane_radius)" if unusable is None else
                            f"the producer midplane table is not usable: {unusable}")
    else:
        pm = _pl.producer_map(mid["psi_n"], mid["r_m"], source=mid["source"], coordinate="psi_n")
        reason = pm.reason
    used = "minor_radius" if pm is not None and pm.ok else "psi_n"
    fb = None if used == "minor_radius" else dict(stage="assembly", reason=reason)
    rec["placement"] = dict(
        requested="minor_radius", used=used, fallback=None if fb is None else dict(fb),
        near_axis_rule=dict(name=PLACEMENT_NEAR_AXIS, **_pl.NEAR_AXIS_RULES[PLACEMENT_NEAR_AXIS]),
        producer=None if pm is None else json.loads(json.dumps(pm.record)),
        rule="profiles evaluated at the producer label c(psi_N) = x_prod^-1(x_fit(psi_N)) of equal normalized "
             "outboard-midplane minor radius; x_fit rebuilt on the equilibrium of every pass",
        carried=list(_PLACEMENT_CARRIED), not_carried=list(_PLACEMENT_NOT_CARRIED))
    if used == "minor_radius":
        rec["mapping"] = ("minor radius: evaluated at the producer psi_N of equal normalized outboard-midplane minor "
                          "radius on the reconstruction's own equilibrium, map rebuilt in every pass")
    else:
        rec["mapping"] = _MAPPING_PSI_N + f"; FALLBACK from the minor-radius placement (assembly): {reason}"
        warnings.warn(f"minor-radius placement requested but psi_N is kept (assembly): {reason}",
                      PlacementFallbackWarning, stacklevel=3)
    return dict(requested="minor_radius", used=used, producer=pm, near_axis=PLACEMENT_NEAR_AXIS, fallback=fb)


def _checked_source(x, coordinate, ne, n_fast, n_fast_none, z, specs, cand, opts, rec):
    """The checked-source rule on the candidates (module docstring); returns the chosen candidate's
    name and stores the rule record in ``rec["zeff_rule"]``.  Refusals raise
    :class:`.zeff_sources.ZeffSourceRefused` with the record attached."""
    unknown = set(opts) - set(ZEFF_RULE_OPTIONS)
    if unknown:
        raise ValueError(f"unknown zeff_rule option(s) {sorted(unknown)}; known: {ZEFF_RULE_OPTIONS}")
    if opts.get("thresholds") is None:
        raise ValueError("the checked route needs zeff_rule['thresholds'] (a ZeffRuleThresholds or a dict of its "
                         "fields): the rule's thresholds were calibrated on one device and have no default")
    th = _zr.ZeffRuleThresholds.coerce(opts["thresholds"])
    by_kind = {}
    for name, spec in specs.items():
        by_kind.setdefault(spec["kind"], []).append(name)
    for kind, names in by_kind.items():
        if len(names) > 1:
            raise ValueError(f"the checked route takes at most one candidate of each kind; {kind!r}: {names}")
    imp_name = (by_kind.get("impurity_density") or [None])[0]
    line_name = (by_kind.get("zeff") or [None])[0]
    # the rule's regions are in psi_N; its point regions in rho_tor,norm, through the producer's map (module docstring)
    if coordinate == "psi_n":
        psi = np.asarray(x, dtype=float)
        if opts.get("psi_n") is not None:
            raise ValueError("zeff_rule 'psi_n' is for a rho_tor_norm table; this table is on psi_N already")
        if opts.get("q") is not None:
            q = np.asarray(opts["q"], dtype=float)
            if q.shape != psi.shape:
                raise ValueError("zeff_rule['q'] must be on x (the safety factor of the producing equilibrium)")
            try:
                rho_map = _zr.rho_map_from_q(psi, q)
            except ValueError as e:
                raise ValueError(f"zeff_rule['q']: no rho_tor_norm map: {e}") from None
            map_source = "rho_tor_norm from the producing equilibrium's q (zeff_rule['q'])"
        else:
            rho_map = None
            map_source = "none: every point carries the coordinates the tests need"
            missing = _unplaced_points(specs[imp_name]) if imp_name is not None else []
            if missing:
                raise ValueError(
                    "the checked route on a psi_N table places the measurement points in rho_tor_norm through the "
                    "producing equilibrium's q: pass zeff_rule['q'] (q on x), or give every point the coordinates "
                    "the tests need; " + "; ".join(missing))
    else:
        if opts.get("q") is not None:
            raise ValueError("zeff_rule 'q' is for a psi_N table; a rho_tor_norm table gives the map through "
                             "zeff_rule['psi_n']")
        if opts.get("psi_n") is None:
            raise ValueError("the checked route on a rho_tor_norm table needs zeff_rule['psi_n'] (psi_N of every x, "
                             "from the producing equilibrium): the rule's test regions are in psi_N")
        psi = np.asarray(opts["psi_n"], dtype=float)
        if psi.shape != np.shape(x) or np.any(np.diff(psi) <= 0):
            raise ValueError("zeff_rule['psi_n'] must be on x and increase strictly")
        inside = psi <= 1.0
        rho_map = (psi[inside], np.asarray(x, dtype=float)[inside])
        map_source = "psi_N of the rho_tor_norm table (zeff_rule['psi_n'])"
    fast = opts.get("fast_ions")
    if fast not in (None, "none"):
        raise ValueError("zeff_rule['fast_ions'] must be 'none' (declared absent) or omitted")
    if fast == "none" or n_fast_none:
        if np.any(n_fast > 0):
            raise ValueError("zeff_rule declares no fast ions but a non-zero n_fast was given")
        nf_rule = "none"
    else:
        nf_rule = n_fast
    st, sw = opts.get("slice_time"), opts.get("slice_window")
    imp = line = None
    sig_zimp = zimp = None
    if imp_name is not None:
        sp = specs[imp_name]
        nimp = np.asarray(sp["value"], dtype=float)
        sig = None if sp.get("sigma") is None else np.asarray(sp["sigma"], dtype=float)
        imp = _zr.impurity_tests(psi, ne, nimp, sig, impurity_Z=z, thresholds=th, n_fast=nf_rule, rho_map=rho_map,
                                 fit_points=sp.get("fit_points"), raw_points=sp.get("raw_points"), slice_time=st,
                                 slice_window=sw)
        zimp = cand[imp_name]
        if sig is not None:
            sig_zimp = z * (z - 1.0) * sig / ne
    if line_name is not None:
        sp = specs[line_name]
        line = _zr.line_tests(psi, cand[line_name], sp.get("sigma"), thresholds=th, zeff_impurity=zimp,
                              core_median_series=sp.get("core_median_series"))
    names = {_zr.IMPURITY: imp_name, _zr.LINE: line_name}
    override = opts.get("override")
    ov_kind = None
    if override is not None:
        if override not in specs:
            raise ValueError(f"zeff_rule override {override!r} is not one of the candidates {sorted(specs)}")
        ov_kind = _zr.IMPURITY if override == imp_name else _zr.LINE
    record = _zr.zeff_source_record(imp, line, thresholds=th, sigma_zeff_imp=sig_zimp, psi_N=psi, zeff_imp=zimp,
                                    zeff_line=None if line_name is None else cand[line_name],
                                    sigma_zeff_line=None if line_name is None else specs[line_name].get("sigma"),
                                    override=ov_kind, time=st)
    record["candidate_names"] = dict(names)
    record["radial_map"] = map_source
    record["accept_failed"] = bool(opts.get("accept_failed", False))
    rec["zeff_rule"] = record
    dec = record["decision"]
    if dec["source"] is None:
        raise _zr.ZeffSourceRefused("Z_eff source refused by the checked-source rule: " + _zr.refusal_message(record),
                                    record)
    if dec.get("override") and dec["source_state"] == _zr.FAILED and not record["accept_failed"]:
        raise _zr.ZeffSourceRefused(
            f"the named Z_eff candidate {override!r} fails "
            + ", ".join(dec["override"]["named_failed_tests"])
            + "; refused (pass zeff_rule={'override': ..., 'accept_failed': True} to use it anyway, recorded)", record)
    msg = _zr.checked_warning(record)
    if msg:
        warnings.warn(msg, _zr.ZeffSourceWarning, stacklevel=3)
    return names[dec["source"]]
