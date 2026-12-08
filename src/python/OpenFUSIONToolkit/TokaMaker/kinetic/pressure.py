#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Separatrix pressure and the two pressure frames, defined in one place for kinetic reconstruction

TokaMaker builds the plasma pressure by integrating P' inward from the boundary starting
at ZERO, then rescales P' uniformly so that the axis value equals its axis-pressure target
(``pax``).  A kinetic pressure is generally NOT zero at psi_N = 1 (``p_sep``), so:

* ``separatrix_pressure="offset"`` (default): the target is ``p_axis - p_sep``, which the
  input's own P' integrates to, so P' is the input's (solver rescale ~1, up to the
  discretization of the integral).  ``p_sep`` is added back wherever pressure, beta or
  stored energy is reported or written.
* ``separatrix_pressure="legacy"``: the target is the full ``p_axis``; the solver then
  inflates P' everywhere by ``p_axis / (p_axis - p_sep)`` and the equilibrium is that of
  ``p_axis (p - p_sep) / (p_axis - p_sep)``.  Kept only to reproduce that behavior; its
  inflation factor is always recorded.

The two frames:

* **solver frame** -- the solver's own pressure, zero at psi_N = 1 (``p - p_sep``); what
  the equilibrium responds to and what TokaMaker's ``get_stats`` reports;
* **full frame** -- the solver's pressure + ``p_sep``.  With V the plasma volume and
  int p dV the solver's own (``vol``, ``W_MHD / 1.5``)::

      W_MHD(full)  = W_MHD(solver) + 1.5 p_sep V
      beta_X(full) = beta_X(solver) * (int p dV + p_sep V) / int p dV      X = pol, tor, n
      P_ax(full)   = P_ax(solver) + p_sep

  (every beta is 2 mu0 <p> / B_ref^2 with one reference field, so a constant adds
  2 mu0 p_sep / B_ref^2).

Where the model stops: a pressure that is ``p_sep`` just inside the boundary and zero just
outside is not physical; the separatrix pressure continues into the scrape-off layer, which
a vacuum-outside free-boundary equilibrium cannot represent.  Only P' enters the
Grad-Shafranov equation, so the constant ``p_sep`` exerts no force: it is bookkeeping for
readers of the pressure.

What the kinetic reconstruction scores does not depend on the frame: magnetics and MSE follow
from the solved fields; Thomson compares n_e and T_e (not pressure) mapped through psi_N; it has
no pressure or beta constraint.  Any pressure-like constraint must compare in the full frame
(:func:`pressure_frames`, :func:`full_pressure`).

Delivery: :func:`save_full_pressure_eqdsk` writes a g-file whose ``PRES`` is the full
pressure (TokaMaker's ``lcfs_pressure``; ``PPRIME`` unchanged, so ``PRES`` still
differentiates to it).  The file ends just inside the solver's separatrix: :data:`GFILE_TRUNCATE_EQ` (True) and
:data:`GFILE_LCFS_PAD` (1e-4) are passed to TokaMaker's ``save_eqdsk`` (``truncate_eq``, ``lcfs_pad``), so the file's
``SIBRY``, its profile grid and its boundary are the solver's surface psi_N = 1 - 1e-4 (:func:`gfile_edge_record`).

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import numpy as np

#: ``lcfs_pad`` of the kinetic g-files (TokaMaker ``save_eqdsk``): with ``truncate_eq=True`` the file ends at the
#: solver's surface psi_N = 1 - pad (``SIBRY``, the profile grid of ``FPOL``, ``PRES``, ``FFPRIM``, ``PPRIME``,
#: ``QPSI`` and the boundary all end there), so every profile point lies inside the plasma.  With
#: ``truncate_eq=False`` the file runs to the separatrix itself and the pad is only where the surfaces are traced
#: (``QPSI`` at psi_N > 1 - pad is q at 1 - pad; the boundary is the surface 1 - pad moved along rays from the
#: O-point onto the separatrix); the last ``FFPRIM`` and ``PPRIME`` are then evaluated on the separatrix flux itself
#: and can come out as zero.  TokaMaker's own defaults (``lcfs_pad=0.01``, ``truncate_eq=True``) end the file at the
#: surface psi_N = 0.99 of the solver.
GFILE_LCFS_PAD = 1e-4
#: ``truncate_eq`` of the kinetic g-files (see :data:`GFILE_LCFS_PAD`).
GFILE_TRUNCATE_EQ = True

#: ``separatrix_pressure`` values.
SEPARATRIX_PRESSURE_CHOICES = ("legacy", "offset")
SEPARATRIX_PRESSURE_DEFAULT = "offset"
FRAME_NOTE = (
    "solver frame: the solver's own pressure (zero at psi_N = 1), what the equilibrium "
    "responds to; full frame: the solver's pressure + p_sep (W_MHD + 1.5 p_sep V; every beta "
    "scaled by (int p dV + p_sep V) / int p dV, V and int p dV from the solved equilibrium)")
_PVOL_KEYS = ("W_MHD", "beta_pol", "beta_tor", "beta_n")


class NegativeSeparatrixPressure(ValueError):
    """A negative pressure at psi_N = 1 under ``"offset"``: unphysical input, refused."""


def _mode(separatrix_pressure):
    if separatrix_pressure not in SEPARATRIX_PRESSURE_CHOICES:
        raise ValueError(f"separatrix_pressure must be one of {SEPARATRIX_PRESSURE_CHOICES}, "
                         f"got {separatrix_pressure!r}")
    return separatrix_pressure


def separatrix_pressure_of(pressure):
    """``p_sep``: the TOTAL pressure array's value at its last node, which must be psi_N = 1 (this function sees the
    values only; :func:`solver_inputs` checks the knots)."""
    return float(np.asarray(pressure, dtype=float)[-1])


def applied_offset(pressure, separatrix_pressure=SEPARATRIX_PRESSURE_DEFAULT):
    """The pressure removed from the axis target and added back when reporting/writing:
    ``p_sep`` under ``"offset"`` (refused if negative or not finite), exactly 0 under ``"legacy"``."""
    if _mode(separatrix_pressure) == "legacy":
        return 0.0
    p_sep = separatrix_pressure_of(pressure)
    if not np.isfinite(p_sep):
        raise ValueError(f"the pressure at psi_N = 1 is not finite ({p_sep!r})")
    if p_sep < 0.0:
        raise NegativeSeparatrixPressure(f"the pressure at psi_N = 1 is negative ({p_sep!r}); a negative "
                                         "separatrix pressure is not physical input")
    return p_sep


def solver_pax(pressure, separatrix_pressure=SEPARATRIX_PRESSURE_DEFAULT):
    """The axis-pressure target: ``p[0] - p_sep`` (``"offset"``; refused unless > 0) or ``p[0]``."""
    p0 = float(np.asarray(pressure, dtype=float)[0])
    pax = p0 - applied_offset(pressure, separatrix_pressure)
    if not (np.isfinite(pax) and pax > 0.0):
        raise ValueError(f"axis target p_axis - p_sep = {pax!r} is not positive")
    return pax


def pressure_gradient(psi_n, pressure):
    """dp/dpsi_N by PCHIP on the native grid (shape-preserving)."""
    from scipy.interpolate import PchipInterpolator
    x = np.asarray(psi_n, dtype=float)
    return PchipInterpolator(x, np.asarray(pressure, dtype=float)).derivative()(x)


def solver_inputs(psi_n, pressure, *, pprime=None, psi_scale=None,
                  separatrix_pressure=SEPARATRIX_PRESSURE_DEFAULT):
    """Solver-frame inputs from a FULL-frame (kinetic) pressure profile.

    ``pprime`` (dp/dpsi on the knots) is used as given and never modified; without it it
    is built as dp/dpsi_N / ``psi_scale`` (PCHIP).  Returns a dict with ``pprime``, ``pax``
    (``p_axis - p_sep`` under ``"offset"``), ``p_sep``, ``p_sep_applied``, ``p_axis``,
    ``frame`` notes and ``legacy_pprime_inflation`` = p_axis / (p_axis - p_sep): the factor
    by which a full-``p_axis`` target would have inflated P' (1 when p_sep = 0).  When
    ``psi_scale`` is known, ``implied_solver_rescale`` = pax / (-psi_scale int P' dpsi_N),
    the uniform rescale the solver will apply (1 up to the discretization of the integral).
    """
    x = np.asarray(psi_n, dtype=float)
    p = np.asarray(pressure, dtype=float)
    if p.shape != x.shape:
        raise ValueError("pressure must be on the psi_n knots")
    if x.ndim != 1 or x.size < 2 or x[-1] != 1.0:
        raise ValueError("the last psi_n knot must be exactly 1: the separatrix pressure is read there")
    if pprime is None:
        if psi_scale is None:
            raise ValueError("give pprime, or psi_scale to build it from the pressure")
        pp = pressure_gradient(x, p) / float(psi_scale)
        pp_source = "dp/dpsi_N (PCHIP) / psi_scale"
    else:
        pp = np.asarray(pprime, dtype=float)
        pp_source = "given (unchanged)"
    p_sep = separatrix_pressure_of(p)
    pax = solver_pax(p, separatrix_pressure)
    p0 = float(p[0])
    out = dict(pprime=pp, pprime_source=pp_source, pax=pax, p_axis=p0, p_sep=p_sep,
               p_sep_over_p_axis=(p_sep / p0 if p0 else None),
               p_sep_applied=applied_offset(p, separatrix_pressure), separatrix_pressure=separatrix_pressure,
               legacy_pprime_inflation=(p0 / (p0 - p_sep) if p0 != p_sep else None),
               frames=dict(pax="solver", p_axis="full", p_sep="full", pprime="frame-independent"),
               implied_solver_rescale=None)
    if psi_scale is not None:
        integ = float(np.sum(0.5 * (pp[1:] + pp[:-1]) * np.diff(x))) * float(psi_scale)
        if integ != 0.0:
            out["implied_solver_rescale"] = pax / (-integ)
    return out


def full_pressure(solver_pressure, p_sep):
    """Full-frame pressure from the solver's (zero at psi_N = 1)."""
    return np.asarray(solver_pressure, dtype=float) + float(p_sep)


def pressure_frames(stats, p_sep):
    """Both frames of the pressure-integral quantities of a solved equilibrium.

    ``stats`` is TokaMaker's ``get_stats()`` dict (``vol``, ``W_MHD``, ``beta_pol``,
    ``beta_tor``, ``beta_n``, ``P_ax``; built from the solver's pressure).  Returns
    ``{"p_sep", "volume", "p_sep_volume", "factor", "solver": {...}, "full": {...}, "note"}``
    (module docstring for the formulas).  With p_sep = 0 both frames are the solver's
    numbers and ``factor`` is exactly 1.  Keys the solver did not report are omitted."""
    p_sep = float(p_sep)
    V = float(stats["vol"])
    W = float(stats["W_MHD"])
    pvol = W / 1.5
    if p_sep == 0.0:
        factor = 1.0
    else:
        if not (np.isfinite(pvol) and pvol > 0.0):
            raise ValueError(f"the solver's int p dV = {pvol!r} is not positive; full-frame betas cannot be formed")
        factor = 1.0 + p_sep * V / pvol
    solver = {k: float(stats[k]) for k in _PVOL_KEYS if k in stats}
    full = {k: (v if p_sep == 0.0 else (v + 1.5 * p_sep * V if k == "W_MHD" else v * factor))
            for k, v in solver.items()}
    if "P_ax" in stats:
        solver["P_ax"] = float(stats["P_ax"])
        full["P_ax"] = float(stats["P_ax"]) + p_sep
    return dict(p_sep=p_sep, volume=V, p_sep_volume=p_sep * V, factor=float(factor), solver=solver, full=full,
                note=FRAME_NOTE)


# ============================================================== delivery
def lcfs_kwargs(p_sep):
    """``{"lcfs_pressure": p_sep}`` for TokaMaker's ``save_eqdsk``/``save_ifile``, or ``{}`` when 0."""
    p_sep = float(p_sep)
    return {} if p_sep == 0.0 else {"lcfs_pressure": p_sep}


def check_gfile_edge_settings(lcfs_pad, truncate_eq):
    """``(lcfs_pad, truncate_eq)`` checked: a finite pad with 0 <= pad < 1 and a bool; ValueError otherwise."""
    ok = not isinstance(lcfs_pad, (bool, np.bool_, str, bytes)) and isinstance(lcfs_pad, (int, float, np.integer,
                                                                                         np.floating))
    if not ok or not np.isfinite(float(lcfs_pad)) or not 0.0 <= float(lcfs_pad) < 1.0:
        raise ValueError(f"lcfs_pad must be a finite number with 0 <= lcfs_pad < 1, not {lcfs_pad!r}")
    if not isinstance(truncate_eq, (bool, np.bool_)):
        raise ValueError(f"truncate_eq must be True or False, not {truncate_eq!r}")
    return float(lcfs_pad), bool(truncate_eq)


def save_full_pressure_eqdsk(eq, filename, p_sep, pressure_factor=None, lcfs_pad=GFILE_LCFS_PAD,
                             truncate_eq=GFILE_TRUNCATE_EQ, **kwargs):
    """Write ``eq``'s equilibrium as a g-file carrying the FULL pressure: ``PRES`` = the
    solver's pressure + ``p_sep``; ``PPRIME`` unchanged.  Refuses an explicit
    ``lcfs_pressure`` (it would replace or double the offset).  Returns the record to keep
    next to the file.  ``pressure_factor``: the fit's pressure-factor record (or its value), kept in
    the returned record because the g-file format has no field for it: at a value other than 1 the
    written pressure is that factor times the pressure of the kinetic profiles.  ``lcfs_pad`` and
    ``truncate_eq`` (TokaMaker's ``save_eqdsk``): default :data:`GFILE_LCFS_PAD` and
    :data:`GFILE_TRUNCATE_EQ`, the file ending at the solver's surface psi_N = 1 - 1e-4; both are in the record."""
    if "lcfs_pressure" in kwargs:
        raise ValueError("pass the separatrix pressure as p_sep, not lcfs_pressure")
    lcfs_pad, truncate_eq = check_gfile_edge_settings(lcfs_pad, truncate_eq)
    eq.save_eqdsk(filename, lcfs_pad=lcfs_pad, truncate_eq=truncate_eq, **kwargs, **lcfs_kwargs(p_sep))
    return dict(file=str(filename), p_sep=float(p_sep), pressure_frame="full",
                pressure_factor=_pressure_factor_value(pressure_factor), lcfs_pad=lcfs_pad, truncate_eq=truncate_eq,
                note="PRES = solver pressure + p_sep (TokaMaker lcfs_pressure); PPRIME unchanged")


def gfile_header_fluxes(text):
    """``(SIMAG, SIBRY)`` of a g-file's text (the third and fourth values of its second line of numbers, 5e16.9)."""
    line = text.splitlines()[2]
    vals = [float(line[16 * i:16 * (i + 1)]) for i in range(5)]
    return vals[2], vals[3]


def gfile_edge_record(text, psi_bounds, lcfs_pad, truncate_eq):
    """Where a g-file written by TokaMaker ends: ``file_edge_ratio`` = (``SIBRY`` - ``SIMAG``) / (solver separatrix
    flux - solver axis flux), from the file's TokaMaker text (native convention) and the solver's ``psi_bounds``
    (separatrix, axis) of the written state.  1 with ``truncate_eq=False`` (the file ends at the separatrix), 1 -
    ``lcfs_pad`` with ``truncate_eq=True``; to the file's precision (9 digits)."""
    simag, sibry = gfile_header_fluxes(text)
    p_lcfs, p_axis = float(psi_bounds[0]), float(psi_bounds[1])
    return dict(lcfs_pad=float(lcfs_pad), truncate_eq=bool(truncate_eq),
                file_edge_ratio=(sibry - simag) / (p_lcfs - p_axis),
                traced_surface_psi_n=1.0 - float(lcfs_pad),
                note=("file_edge_ratio = (SIBRY - SIMAG) / (solver separatrix flux - axis flux); "
                      + ("truncate_eq=False: profiles on psi_N in [0, 1], QPSI at psi_N > 1 - lcfs_pad is q(1 - "
                         "lcfs_pad), boundary = surface 1 - lcfs_pad moved onto the separatrix along rays"
                         if not truncate_eq else
                         "truncate_eq=True: the file's psi_N = 1 is the solver's 1 - lcfs_pad surface")))


def _pressure_factor_value(pressure_factor):
    """The pressure factor to keep with a written pressure: the value of a record (``{"value": ...}``) or a plain
    number; None (not stated by the caller) stays None, never an assumed 1."""
    if pressure_factor is None:
        return None
    if isinstance(pressure_factor, dict):
        pressure_factor = pressure_factor["value"]
    return float(pressure_factor)
