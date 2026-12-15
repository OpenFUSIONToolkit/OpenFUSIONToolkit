#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Current-profile model of the kinetic reconstruction and its pass-consistency loop

Physics (all in Python, iterated with the geometry):

.. code-block:: text

    <J.B>      = <J.B>_ohm + s_bs <J.B>_BS + s_cd <J.B>_CD (+ sum_k a_k g_k)                      (1)
    <J.B>_ohm  = sigma_neo <E.B>,   <E.B> from the steady state of the flux-diffusion equation with
                 I(LCFS) = Ip, held at the q floor                                                 (2)
    <J_phi>    = kappa <J.B> - (dp/dpsi) (<R> - F^2 <1/R> / <B^2>),  kappa = F <1/R> / <B^2>        (3)
    p          = p_thermal(n_e, T_e, n_i, T_i, n_imp) + s_pf p_fast                                (4)

* (2): :class:`.diffusion.CurrentDiffusion` in steady-state mode on the geometry of the
  CURRENT equilibrium (:func:`.geometry.from_tokamaker`), domain to psi_N = 0.995 with the
  lumped outer layer; ``sigma_neo`` from :func:`.conductivity.neoclassical_conductivity`
  (Redl 2021) on the kinetic profiles.  The core treatment is
  :attr:`CurrentModelSettings.core_relaxation` (:data:`CORE_RELAXATIONS`):

  - ``"q_floor"`` (default): the time-averaged state.  The steady state of the MODEL sources
    (bootstrap and driven current) with the RESISTIVE q floor (``q_floor`` default 1, one documented
    setting; :func:`.sawtooth.resistive_floor_steady`, the resistivity step of the
    stationary-sawtooth treatment FUSE runs; FUSE also flattens the non-inductive current in a separate
    sawtooth source actor, which this package does not): where that steady state's q is below the
    floor ON AXIS, the resistivity inside a flattening region from the axis is set to its value at the
    region's outer edge, the outer edge being the smallest whose steady state has q >= floor everywhere,
    found to round-off (cut cells overlap-weighted, so the state is continuous in it and converges with
    the grid); where the model q is below the floor off axis only (reversed shear) the floor does not
    act and the record says so (the branches depend on the model state's q only).  The current
    stays continuous (no jump at the edges), Ip is the steady state's own, q_min ends AT the floor and
    q0 above it (the non-inductive current inside is left hollow) -- or q_min below the floor where
    even the plain state's outermost crossing does not reach it (recorded as ``q_floor_met``).  A
    state whose q at the domain edge is below the floor is refused.  The current corrections are added
    AFTER the floor, as their steady response with the plain resistivity (the steady state with them
    among the sources minus the one without), so the floor never cancels them and the fit may pull q
    below the floor where the data demand it; where the floor does not act the state is the steady
    state with the corrections among the sources, to the bit.  No sawtooth parameter, crash time or
    amplitude is used.  What the floor did is recorded (``core``; :func:`floor_effect_record`);
  - ``"none"``: the plain steady state, q unconstrained.

  Every assembly records the treatment, ``q_floor``, whether the floor acted, the
  flattening (floor) radius and every crossing of the floor by the model q, inner and outer
  (``assembly["core"]``, :func:`core_record`).
* ``<J.B>_BS``: Redl 2021, the solver's own evaluation ``TokaMaker.eval_bootstrap`` on the physics grid
  (:mod:`.bootstrap`), multiplier ``s_bs = 1`` by default.
* ``<J.B>_CD`` and ``p_fast`` are supplied as arrays (:class:`SourceProfiles`) with optional
  scale factors; this module never computes them.
* (3): the Grad-Shafranov identity for the plain surface average <J_phi> that TokaMaker's
  ``jphi-linterp`` profile takes (derived from ``J_phi = -R p' - F F'/(mu0 R)``
  and ``<J.B> = -F p' - F' <B^2>/mu0``; the same expression as ``CurrentDiffusion.profiles``).
  In the outer layer (psi_N > 0.995) ``<J.B>_ohm = sigma (V_layer / 2 pi) F <1/R^2>`` with the
  layer's uniform loop voltage.
* Frames: psi_N is the equilibrium's own (0 on axis, 1 on the LCFS); the "positive frame" of the
  diffusion module (``|F|``, psi increasing outward, co-current positive).  Kinetic profiles and
  sources are given on psi_N in the full pressure frame (``p(1) = p_sep``).

Coordinates (:mod:`.coordinates`): every model profile lives on rho_tor,norm of the CURRENT
equilibrium.  The physics grid is ``n_model_rho`` points uniform in rho (mapped to psi_N through
the current equilibrium) plus the outer-layer samples; kinetic inputs and sources are evaluated
at those surfaces by the coordinate they carry (:class:`.kinetics.KineticInputs`,
``SourceProfiles.coordinate``).  The current-correction Gaussians are on rho_tor,norm.  TokaMaker
receives psi_N knots from :func:`.coordinates.solver_knots` (default: uniform in rho through the
current pass's equilibrium, plus the domain-edge rule's outer-layer knots).  Default: the outer
layer (psi_N > 0.995) is resolved for the solver by the domain-edge knot and two interior knots in
it; four layer knots gave the same reliability and cost on the public fixture, and the flat
solver stall seen on some real cases is not lifted by them.

Source points.  Kinetic inputs that carry the producer's own points (``source_points``, in their
coordinate; a profile file's points) have those with psi_N in ``[source_points_psin_min, c]`` (0.9 to
0.995 by default; points given on rho_tor,norm are placed through the current pass's map) merged
into the physics grid and into the solver knots as fixed points (:func:`.coordinates.merge_points`):
every such point is on both, a rule point closer than ``knot_settings.min_gap`` to one is the one
removed (an end of the physics grid's rule points included; the knots keep 0 exactly and refuse a source
point closer than ``min_gap`` to it), and close source points are all kept.  The counts are recorded (assembly ``knots
["source_points"]`` and ``physics_grid``).  Inputs without source points: the grids of the rules alone.

Pass-consistency loop (:func:`consistent_solve`): evaluate (1)-(4) on the current equilibrium,
solve (:class:`.forward.ForwardModel`), repeat, until

* ``max |j_k - j_{k-1}| / max |j_k| < pass_tol`` on a FIXED comparison grid of ``n_cmp`` points
  uniform in rho (the knots move between passes, so they are not the comparison grid),
* the axis moves < 0.5 mm and l_i(1), q0, Ip change < 1e-3 (relative) between successive solves,
* the lagged probe correction of the forward solve changes by < ``probe_tol_sigma`` probe sigmas (its own setting;
  the same default value as ``pass_tol``),
* the q-consistency check passes (:func:`.coordinates.q_consistency`: the solved equilibrium's q
  against the diffusion model's q on rho; ``q_check.required``),
* every solve converged AND verified.

The passes may be Anderson-accelerated (``pass_acceleration="anderson"``, default; depth 3) on the
comparison-grid profile: the input of the next solve is a mixture of the recent inputs and
assembled profiles (the mixing correction is interpolated onto the knots); the fixed point and the
criterion are unchanged, and a mixed input that does not solve falls back to the plain one.  Safeguard:
when the input of the previous pass was a mixture and the max-norm of the pass residual (assembled
minus input profile on the comparison grid) grew against the pass before, the history is restarted and
that pass takes the plain input (recorded as ``anderson_restart`` in the pass record); growth after a
plain input does not restart (where the plain passes themselves diverge, the mixing is what converges);
the residual and the convergence measure are the same.  Every pass record carries ``residual_cos``, the
cosine between this pass's residual and the previous one on the comparison grid (a record only; near -1
on every pass is the signature of an oscillating pass map).

The q-consistency check of pass k compares the equilibrium solved at pass k-1 with the model q of the assembly
made at pass k-1 (``asm``); when that pass solved a mixed (Anderson) or under-relaxed input rather than the
assembled profile, the solved state belongs to that input, not exactly to that assembly (the difference is the
mixing or damping correction, of the size of the pass residual).

Robustness option of the loop (NON-DEFAULT, EXPERIMENTAL; off by default, and with it off the loop is the one
described above).  It changes how the next input is chosen, never the criterion or the budget:

* ``pass_relaxation = beta`` (0 < beta < 1): every pass is under-relaxed from the first -- a plain step
  takes ``x + beta (G(x) - x)`` and an Anderson step the mixing form with the same factor,
  ``x + beta f - (dX + beta dF) gamma`` (the mixing-parameter form of Anderson acceleration, H. F. Walker and
  P. Ni, SIAM J. Numer. Anal. 49, 1715 (2011)), where ``f = G(x) - x`` is the pass residual on the comparison grid.
  **This option does NOT pass the package's factor-of-two test** (:data:`PASS_RELAXATION_NOTE`): with 0.5 and 0.75
  it closed loops that the default does not, but with 0.25 it lost fits that converge by default (heavy damping
  slows the non-oscillating modes until other loops exhaust the same pass budget), and it moves every converged
  fit within its resolution.  The loop record says so (``robustness.pass_relaxation_note``).

An under-relaxed pass leaves the fixed point unchanged (``G(x) = x``) and the convergence measure ``dj`` is the
same pass residual, now of the damped input that was solved, so closure is not loosened.  The loop's state tests
(axis, l_i(1), q0, Ip between successive solves), however, then compare successive DAMPED solves, whose changes are
about ``beta`` times those of undamped passes.

Where a correction's current returns (:attr:`CurrentModelSettings.corr_return`,
:data:`CORRECTION_RETURNS`).  Default ``"conductivity"``: each correction ``a_k g_k`` is a Gaussian
non-inductive source carrying ``a_k Ip``; at fixed Ip the steady ohmic current gives that current back with a
uniform loop voltage, i.e. distributed like ``sigma_neo F <1/R^2>`` -- mostly on the axis.  On a relaxed state the
axis current then moves by about ``-sum_k a_k`` (relative) whatever the corrections' centers, so every correction
is also a lever on the axis current.  Option ``"local"``: each correction is the Gaussian minus a co-centered
Gaussian ``corr_return_width_ratio`` times wider, scaled to carry zero net current (:func:`correction_shapes` gives
the equations).  A zero-net source leaves the steady loop voltage, hence the ohmic current, unchanged, so the steady
change of ``<J.B>`` is the shape itself: a correction centered at rho 0.2 still changes the core (it is a core
basis function by position), while one at rho 0.5 or 0.8 changes the axis ``<J.B>`` by at most
``exp(-c^2/(2 (r w)^2))`` of its own peak (4.4 % at 0.5, 0.03 % at 0.8 with the default widths) -- its negative
flank does reach inside rho 0.3 for a center at 0.5.  Every fit records what its corrections did
to the core (:func:`correction_core_effect`).

Inner side of the innermost correction (:attr:`CurrentModelSettings.corr_inner_shape`,
:data:`CORRECTION_INNER_SHAPES`).  Default ``"shelf_positive"``: while the innermost amplitude (center 0.2 by
default) is zero or negative its shape is the plain Gaussian; for a positive amplitude the Gaussian is held at its
peak value from its center in to the axis (a flat inner side, zero slope on the axis), blended in smoothly over the
amplitudes 0 to ``corr_inner_shape_blend`` (default 0.02, the amplitude's prior width):

.. code-block:: text

    g = g_plain + w(a) (g_flat - g_plain),   w = t^3 (10 - 15 t + 6 t^2),   t = a / blend  (0 <= t <= 1)

``w`` is 0 for ``a <= 0`` and 1 for ``a >= blend``, with zero first and second derivatives at both ends, so the
correction ``a g`` has continuous first and second derivatives in the amplitude.  Why: a positive correction with the
plain shape adds current in a ring at rho 0.2 and less inside it, a hollow structure that no measurement asks for; a
negative one (current taken out near rho 0.2) keeps the plain shape.  The normalization stays the plain Gaussian's,
so outside its center the shape is unchanged and, for a positive amplitude, the amplitude is no longer exactly the
fraction of Ip the correction carries: a unit amplitude of the flat shape carries ``I_flat / I_plain`` of Ip (about
1.09 for the default center and width; recorded per fit as ``inner_shape_current_ratio``,
:func:`correction_current_ratio`).  ``corr_inner_shape="gaussian"`` keeps the plain Gaussian for every amplitude;
with it, and for every zero or negative amplitude with the default, the model is unchanged to the bit.

:func:`lagged_solve` (geometry-dependent inputs lagged from a center) is kept for callers that
want it; the fit (:mod:`.fit`) now takes its Jacobian columns from consistent solves.

Internal inductance: ``l_i`` in the loop's state tests is the forward model's ``stats["l_i"]``, the
solver's ``get_stats`` value with its default (``'std'``) normalization, i.e. l_i(1); ``li3`` in the
records is l_i(3).

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import contextvars
import copy
import pickle
import time
from dataclasses import asdict, dataclass, field, replace
from typing import Any, Dict, Optional, Sequence

import numpy as np
from scipy.interpolate import PchipInterpolator

from . import diffusion as _dif
from . import sawtooth as _saw
from .bootstrap import EC, solver_jdotb
from .conductivity import neoclassical_conductivity
from .diffusion import CurrentDiffusion, CurrentState, IpBoundary, OuterLayer
from .geometry import from_tokamaker
from .coordinates import (NEAR_DUPLICATE_GAP, KnotSettings, MergeHold, QCheckSettings, merge_points, q_consistency,
                          rho_map_from_geometry, solver_knots)
from . import placement as _pl
from .pressure import pressure_gradient

# numpy's trapezoid-rule integrator: numpy.trapezoid (numpy 2) or numpy.trapz (numpy 1), the same function
_trapezoid = getattr(np, "trapezoid", None) or np.trapz

#: The previous default knots (129 uniform in psi_N), kept by name: ``knot_settings=KnotSettings(
#: rule="psin_uniform")`` reproduces them up to the domain-edge rule; ``knots=DEFAULT_KNOTS``
#: reproduces them exactly (fixed explicit knots, no edge rule).
DEFAULT_KNOTS = np.linspace(0.0, 1.0, 129)
#: The grids of the current model that one point count N sets together (:attr:`CurrentModelSettings.profile_points`):
#: the solver knots (the P' and FF' tables TokaMaker receives), the physics grid (bootstrap, conductivity, pressure),
#: the flux-surface-average geometry (``npsi`` surfaces, ``nrho`` points) and the current-diffusion cells (N - 1
#: cells, i.e. N faces).  Not among them: the pass-consistency comparison grid ``n_cmp`` and the q-consistency check's
#: points (both part of what "consistent" means), the outer layer's own samples ``n_layer`` and knots
#: ``knot_settings.n_layer_knots`` (psi_N 0.995 - 1, resolved by its own rule).
PROFILE_POINT_GRIDS = ("knot_settings.n_knots", "n_model_rho", "nrho", "npsi", "n_cells")
#: Smallest point count N (the knot generation's own lower bound, :class:`.coordinates.KnotSettings`).
PROFILE_POINTS_MIN = 8


def check_profile_points(value):
    """A point count N of :attr:`CurrentModelSettings.profile_points` checked: a whole number >=
    :data:`PROFILE_POINTS_MIN` (an int, or a float with an integral value; a bool or a string is refused).  Returns
    the int."""
    msg = f"profile_points must be a whole number >= {PROFILE_POINTS_MIN}, got {value!r}"
    if isinstance(value, (bool, np.bool_, str, bytes)) or value is None:
        raise ValueError(msg)
    try:
        v = float(value)
    except (TypeError, ValueError):
        raise ValueError(msg) from None
    if not np.isfinite(v) or v != int(v) or int(v) < PROFILE_POINTS_MIN:
        raise ValueError(msg)
    return int(v)


def profile_point_values(n):
    """The value of each grid of :data:`PROFILE_POINT_GRIDS` at the point count ``n``."""
    n = check_profile_points(n)
    return {"knot_settings.n_knots": n, "n_model_rho": n, "nrho": n, "npsi": n, "n_cells": n - 1}


#: psi_N at which the solved equilibrium's axis q is taken for the q-consistency check (traced q limit).
Q_AXIS_PSIN = 1.0e-6
#: Where the net current of a current correction returns (:attr:`CurrentModelSettings.corr_return`, module
#: docstring):
#: ``"conductivity"`` (default) -- each correction is a Gaussian non-inductive source and the ohmic current of the
#: steady state returns its net current with a uniform loop voltage, i.e. distributed like the conductivity (mostly
#: on the axis); ``"local"`` -- each correction is the Gaussian minus a wider co-centered Gaussian scaled to zero net
#: current, so the steady ohmic current is unchanged and the return sits in the correction's own flanks.
CORRECTION_RETURNS = ("conductivity", "local")
#: Inner side of the INNERMOST current correction (:attr:`CurrentModelSettings.corr_inner_shape`, module docstring):
#: ``"shelf_positive"`` (default) -- the plain Gaussian while its amplitude is zero or negative; for a positive
#: amplitude the Gaussian is held at its peak value from its center in to the axis (flat inner side), blended in
#: smoothly over the amplitudes 0 to :attr:`CurrentModelSettings.corr_inner_shape_blend` (:func:`shelf_blend_weight`);
#: ``"gaussian"`` -- the plain Gaussian for every amplitude (the earlier default).
CORRECTION_INNER_SHAPES = ("shelf_positive", "gaussian")
#: Default blend amplitude of ``corr_inner_shape="shelf_positive"`` (fraction of Ip): the prior width of a correction
#: amplitude (0.02), so the shape changes on the amplitude scale the prior calls small.
CORRECTION_SHELF_BLEND_AMPLITUDE = 0.02
#: rho_tor,norm inside which the corrections' change of the enclosed current is reported
#: (:func:`correction_core_effect`).
CORRECTION_CORE_RHO = 0.3
#: rho_tor,norm at which the corrections' change of q is reported beside the axis value.
CORRECTION_Q_RHO = 0.2
#: REPORTING level (not an acceptance criterion; nothing is rejected or changed by it): a result whose corrections
#: change the axis <J.B> by more than this fraction of its uncorrected value carries a plain flag.
CORRECTION_AXIS_REPORT_LEVEL = 0.05
#: Default level of the diagnostic flag ``prior_flag["far_from_prior"]`` of :func:`correction_core_effect`
#: (:attr:`CurrentModelSettings.corr_prior_flag_level`): a result whose current-correction amplitudes have a prior
#: chi^2, ``sum_k (a_k / sigma_k)^2``, above this level is marked as having corrections far outside their priors (a
#: sign that the current model does not represent the measured current profile, e.g. one that has not relaxed).  A
#: DIAGNOSTIC flag only: it steers nothing and is not an acceptance criterion.  PROVISIONAL.
CORRECTION_PRIOR_FLAG_LEVEL = 50.0
#: Core treatments of the current model (:attr:`CurrentModelSettings.core_relaxation`, module docstring):
#: ``"q_floor"`` (default; time-averaged, q held at ``q_floor``) and ``"none"``.
CORE_RELAXATIONS = ("q_floor", "none")

#: What the record says about the EXPERIMENTAL ``pass_relaxation`` option (module docstring).
PASS_RELAXATION_NOTE = ("EXPERIMENTAL: does NOT pass the package's factor-of-two test -- at 0.25 it lost fits that "
                        "converge by default (slow modes exhaust the pass budget); 0.5 and 0.75 did not")


class ModelFailure(RuntimeError):
    """A model evaluation that cannot produce a profile."""


# ============================================================== inputs
@dataclass
class KineticProfiles:
    """Thermal kinetic profiles on psi_N (the equilibrium's own normalization), full frame.

    ``ne``, ``ni``, ``nimp`` [m^-3], ``te``, ``ti`` [eV], ``zeff``.  ``nimp`` (impurity ion density,
    optional) enters the thermal pressure ``p = e (n_e T_e + (n_i + n_imp) T_i)``; ``p_thermal``
    [Pa], when given, replaces that formula (e.g. a source's own total thermal pressure).
    ``source`` names where the profiles came from.
    """
    psi_n: np.ndarray
    ne: np.ndarray
    te: np.ndarray
    ni: np.ndarray
    ti: np.ndarray
    zeff: np.ndarray
    nimp: Optional[np.ndarray] = None
    p_thermal: Optional[np.ndarray] = None
    source: str = ""

    def __post_init__(self):
        for k in ("psi_n", "ne", "te", "ni", "ti", "zeff", "nimp", "p_thermal"):
            v = getattr(self, k)
            if v is not None:
                v = np.asarray(v, dtype=float)
                if v.shape != np.shape(self.psi_n) or not np.all(np.isfinite(v)):
                    raise ValueError(f"kinetic profile '{k}' must be finite and on psi_n")
                setattr(self, k, v)
        if np.any(np.diff(self.psi_n) <= 0):
            raise ValueError("psi_n must increase strictly")
        if self.psi_n[0] > 1e-12 or self.psi_n[-1] < 1.0:
            raise ValueError("kinetic profiles must cover psi_N in [0, 1] (no extrapolation is done; a first "
                             "sample within 1e-12 of 0 counts as the axis)")
        for k in ("ne", "te", "ni", "ti", "zeff"):
            if np.any(getattr(self, k)[self.psi_n <= 1.0] <= 0):
                raise ValueError(f"'{k}' must be positive inside the LCFS")

    def at(self, x):
        """All profiles at psi_N = x (PCHIP; x within the given range)."""
        x = np.asarray(x, dtype=float)
        out = {}
        for k in ("ne", "te", "ni", "ti", "zeff", "nimp", "p_thermal"):
            v = getattr(self, k)
            if v is not None:
                out[k] = PchipInterpolator(self.psi_n, v)(x)
        return out

    def thermal_pressure(self, x):
        d = self.at(x)
        if "p_thermal" in d:
            return d["p_thermal"]
        ni = d["ni"] + (d["nimp"] if "nimp" in d else 0.0)
        return EC * (d["ne"] * d["te"] + ni * d["ti"])

    #: These profiles are tabulated on the equilibrium's own psi_N (the previous container); the
    #: rho_tor,norm container with quasineutrality and provenance is :class:`.kinetics.KineticInputs`.
    coordinate = "psi_n"

    def profiles_at(self, psi_n=None, rho=None):
        """Common interface with :class:`.kinetics.KineticInputs`: evaluated at ``psi_n``."""
        if psi_n is None:
            raise ValueError("KineticProfiles are on psi_N: pass psi_n")
        return self.at(psi_n)

    def thermal_pressure_at(self, psi_n=None, rho=None):
        if psi_n is None:
            raise ValueError("KineticProfiles are on psi_N: pass psi_n")
        return self.thermal_pressure(psi_n)


@dataclass
class SourceProfiles:
    """Non-inductive sources supplied as arrays on psi_N (the provider computes them).

    ``jdotb_cd`` [A T/m^2]: flux-surface-averaged driven current density <j_CD . B>, signed relative
    to Ip (positive = co-current).  Alternatively ``jtor_r0_cd`` [A/m^2] with ``r0_cd`` [m]: the
    transport-code form ``<J_phi R0/R>`` (``I = int J dV / (2 pi R0)``), converted on the
    CURRENT geometry for a parallel driven current ``J = (<J.B>/<B^2>) B``:
    ``<J.B> = J <B^2> / (F R0 <1/R^2>)``.  ``p_fast`` [Pa]: fast-ion pressure as an isotropic-equivalent
    scalar ``(p_par + 2 p_perp)/3`` (what enters the Grad-Shafranov P' in the isotropic model),
    full frame.  Either may be None (zero).
    ``convention`` records units/frames as received; ``source`` names the provider.
    """
    psi_n: np.ndarray
    jdotb_cd: Optional[np.ndarray] = None
    p_fast: Optional[np.ndarray] = None
    convention: Dict[str, str] = field(default_factory=dict)
    source: str = ""
    jtor_r0_cd: Optional[np.ndarray] = None
    r0_cd: Optional[float] = None
    #: coordinate of the ``psi_n`` array: ``"psi_n"`` (the equilibrium's own psi_N, previous behavior)
    #: or ``"rho_tor_norm"`` (transport-code arrays; placed by rho on every equilibrium)
    coordinate: str = "psi_n"

    def __post_init__(self):
        if self.coordinate not in ("psi_n", "rho_tor_norm"):
            raise ValueError("coordinate must be 'psi_n' or 'rho_tor_norm'")
        self.psi_n = np.asarray(self.psi_n, dtype=float)
        if np.any(np.diff(self.psi_n) <= 0):
            raise ValueError("psi_n must increase strictly")
        if self.jdotb_cd is not None and self.jtor_r0_cd is not None:
            raise ValueError("give jdotb_cd OR jtor_r0_cd, not both")
        if self.jtor_r0_cd is not None and not (self.r0_cd and self.r0_cd > 0):
            raise ValueError("jtor_r0_cd needs r0_cd > 0")
        for k in ("jdotb_cd", "p_fast", "jtor_r0_cd"):
            v = getattr(self, k)
            if v is not None:
                v = np.asarray(v, dtype=float)
                if v.shape != self.psi_n.shape or not np.all(np.isfinite(v)):
                    raise ValueError(f"'{k}' must be finite and on psi_n")
                setattr(self, k, v)
        if self.p_fast is not None and np.any(self.p_fast < 0):
            raise ValueError("p_fast must be >= 0")

    def _at(self, name, x, rho=None):
        v = getattr(self, name)
        if v is None:
            return np.zeros_like(np.asarray(x, dtype=float))
        if self.coordinate == "rho_tor_norm":
            if rho is None:
                raise ValueError(f"'{name}' is tabulated on rho_tor_norm: pass rho")
            x = rho
        x = np.asarray(x, dtype=float)
        if np.any(x < self.psi_n[0] - 1e-12) or np.any(x > self.psi_n[-1] + 1e-12):
            raise ValueError(f"'{name}' does not cover {self.coordinate} in [{x.min():g}, {x.max():g}]")
        return PchipInterpolator(self.psi_n, v)(np.clip(x, self.psi_n[0], self.psi_n[-1]))

    def jdotb_at(self, x, b2=None, fpol=None, inv_r2=None, rho=None):
        """<J_CD.B> at psi_N = x (or at rho for a ``rho_tor_norm`` table); for the ``jtor_r0_cd`` form the
        current geometry's <B^2>, |F>, <1/R^2> at x are required (class docstring)."""
        if self.jtor_r0_cd is not None:
            if b2 is None or fpol is None or inv_r2 is None:
                raise ValueError("jtor_r0_cd needs <B^2>, F and <1/R^2> on x")
            return self._at("jtor_r0_cd", x, rho) * np.asarray(b2) / (np.asarray(fpol) * float(self.r0_cd)
                                                                         * np.asarray(inv_r2))
        return self._at("jdotb_cd", x, rho)

    def p_fast_at(self, x, rho=None):
        return self._at("p_fast", x, rho)


@dataclass
class CurrentModelSettings:
    """Settings of the current model and of the pass-consistency loop.  ``r0`` (reference major
    radius for the geometry, e.g. the g-file RCENTR) is device data supplied by the caller: None until it is filled
    in, otherwise a finite number > 0; :func:`consistent_solve` refuses None."""
    r0: float = None
    pass_tol: float = 1.0e-5                 # proposed (a tightening of the earlier 1e-3)
    probe_tol_sigma: float = 1.0e-5          # consistency: probe-correction change between passes [probe sigmas]
    max_passes: int = 15
    state_axis_m: float = 5.0e-4             # consistency: axis change between successive solves
    state_rel: float = 1.0e-3                # consistency: l_i(1), q0, Ip change between successive solves
    n_cells: int = 100
    nrho: int = 201
    npsi: int = 200
    n_layer: int = 40
    psi_n_edge: Any = "auto"                 # domain edge rule: 0.995
    knots: Optional[Sequence[float]] = None  # explicit FIXED psi_N knots (overrides knot_settings)
    knot_settings: KnotSettings = field(default_factory=KnotSettings)
    q_check: QCheckSettings = field(default_factory=QCheckSettings)
    n_model_rho: int = 201                   # physics grid: points uniform in rho_tor,norm (+ layer samples)
    n_cmp: int = 129                         # pass-consistency comparison grid: points uniform in rho
    fsa_pad_axis: float = 1.0e-3
    fsa_pad_edge: float = 5.0e-5
    ln_lambda_model: str = "sauter"          # for sigma_neo (conductivity module default)
    ion_collisionality: str = "spike"        # for the bootstrap (.bootstrap; the solver's ion_charge_model 1)
    bootstrap_ln_lambda_model: str = "sauter"   # bootstrap Coulomb logarithms: "sauter" (S99 18d-e) or "nrl" (earlier)
    pass_acceleration: str = "anderson"      # "anderson" (depth anderson_depth) or "none"
    anderson_depth: int = 3
    # NON-DEFAULT robustness options of the pass loop (module docstring, "Robustness options"); None = off
    pass_relaxation: Optional[float] = None         # EXPERIMENTAL under-relaxation of every pass (0 < beta < 1);
    #                                                 does NOT pass the factor-of-two test (PASS_RELAXATION_NOTE)
    core_relaxation: str = "q_floor"         # CORE_RELAXATIONS: the core treatment (module docstring)
    q_floor: float = _saw.DEFAULT_Q_FLOOR    # floor of the "q_floor" treatment (FUSE ActorQED qmin_desired default)
    corr_centers_rho: Sequence[float] = (0.2, 0.5, 0.8)   # current-correction Gaussians, centers in rho_tor,norm
    corr_width_rho: float = 0.1                           # their width (standard deviation) in rho_tor,norm
    corr_return: str = "conductivity"     # CORRECTION_RETURNS: how a steady-form correction's net current returns
    corr_return_width_ratio: float = 2.0  # "local": width of the compensating Gaussian / corr_width_rho
    corr_inner_shape: str = "shelf_positive"   # CORRECTION_INNER_SHAPES: inner side of the innermost correction
    #                                            ("gaussian": the plain Gaussian for every amplitude)
    corr_inner_shape_blend: float = CORRECTION_SHELF_BLEND_AMPLITUDE   # "shelf_positive": amplitude (fraction of Ip)
    #                                            over which the flat inner side blends in; 0 = a sharp switch at 0
    corr_prior_flag_level: float = CORRECTION_PRIOR_FLAG_LEVEL   # diagnostic flag level of the corrections' prior
    #                                                              chi^2 (correction_prior_record; steers nothing)
    profile_points: Optional[int] = None  # one point count N for the grids of PROFILE_POINT_GRIDS (None: each grid
    #                                       its own value above); left out of as_dict when None
    source_points_psin_min: float = 0.9   # source points of the kinetic inputs (KineticInputs.source_points) with psi_N
    #                                       in [this, c] are merged into the solver knots and the physics grid (module
    #                                       docstring, "Source points"); inputs without source points: not used

    def __post_init__(self):
        if self.profile_points is not None:
            self._set_profile_points()
        if self.r0 is not None:
            r0 = None if isinstance(self.r0, (bool, np.bool_, str, bytes)) else float(self.r0)
            if r0 is None or not (np.isfinite(r0) and r0 > 0.0):
                raise ValueError(f"r0 must be a finite number > 0 [m] (None until the device value is filled in), "
                                 f"got {self.r0!r}")
        if self.core_relaxation not in CORE_RELAXATIONS:
            raise ValueError(f"core_relaxation must be one of {CORE_RELAXATIONS}")
        qf = float(self.q_floor)
        if not (np.isfinite(qf) and qf > 0.0):
            raise ValueError("q_floor must be finite and > 0")
        lv = self.corr_prior_flag_level
        if isinstance(lv, (bool, np.bool_)) or not (np.isfinite(float(lv)) and float(lv) > 0.0):
            raise ValueError("corr_prior_flag_level must be a finite number > 0")
        if self.corr_inner_shape not in CORRECTION_INNER_SHAPES:
            raise ValueError(f"corr_inner_shape must be one of {CORRECTION_INNER_SHAPES}")
        bl = self.corr_inner_shape_blend
        if isinstance(bl, (bool, np.bool_, str, bytes)) or not (np.isfinite(float(bl)) and float(bl) >= 0.0):
            raise ValueError("corr_inner_shape_blend must be a finite number >= 0")
        v = self.pass_relaxation
        if v is not None and (isinstance(v, bool) or not (np.isfinite(float(v)) and 0.0 < float(v) < 1.0)):
            raise ValueError("pass_relaxation must be None (off) or a number strictly between 0 and 1")
        v = self.source_points_psin_min
        if isinstance(v, (bool, np.bool_, str, bytes)) or not (np.isfinite(float(v)) and 0.0 <= float(v) < 1.0):
            raise ValueError("source_points_psin_min must be a number in [0, 1)")

    def _set_profile_points(self):
        """Set every grid of :data:`PROFILE_POINT_GRIDS` to its value at ``profile_points``.  A grid given its own
        value (other than its default and other than the value at N) is refused, as are explicit ``knots``."""
        n = check_profile_points(self.profile_points)
        if self.knots is not None:
            raise ValueError("profile_points sets the generated solver knots: explicit knots cannot be combined "
                             "with it")
        want = profile_point_values(n)
        fields = type(self).__dataclass_fields__
        default = {k: (KnotSettings.n_knots if k == "knot_settings.n_knots" else fields[k].default) for k in want}
        now = {k: (self.knot_settings.n_knots if k == "knot_settings.n_knots" else getattr(self, k)) for k in want}
        bad = sorted(k for k in want if now[k] not in (default[k], want[k]))
        if bad:
            raise ValueError(f"profile_points = {n} sets {list(PROFILE_POINT_GRIDS)} together: {bad} given their own "
                             f"value ({', '.join(f'{k} = {now[k]}' for k in bad)}); set one or the other")
        self.profile_points = n
        for k, v in want.items():
            if k == "knot_settings.n_knots":
                self.knot_settings = replace(self.knot_settings, n_knots=v)
            else:
                setattr(self, k, v)

    def as_dict(self):
        d = asdict(self)
        if d.get("profile_points") is None:
            d.pop("profile_points", None)        # the default leaves records as they were before the setting existed
        if self.knots is None:
            d["knots"] = dict(generated_per_pass=True, **self.knot_settings.as_dict())
        else:
            d["knots"] = dict(rule="explicit fixed psi_N knots", n=len(self.knots),
                              min_spacing=float(np.min(np.diff(self.knots))))
        return d


#: Model parameters and their defaults (the fit decides which are free).
DEFAULT_PARAMS = dict(s_bs=1.0, s_cd=1.0, s_pfast=1.0, s_temp=1.0, s_press=1.0,
                      a_corr=(0.0, 0.0, 0.0), ip_rel=0.0)


#: The range of the pressure factor ``s_press`` outside which a result is FLAGGED as a likely problem in its inputs
#: (the kinetic profiles, the fast-ion pressure or the measurements): 1 +- 0.10.  PROVISIONAL, pending more data.
PRESSURE_FACTOR_FLAG_RANGE = (0.90, 1.10)


def pressure_factor_record(s_press):
    """The record of the pressure factor ``s_press``, kept with every assembly, fit and written pressure.

    ``value``: equilibrium pressure / kinetic pressure (thermal + scaled fast-ion), the same at every radius;
    ``applied``: whether it differs from 1; ``flagged``: whether it lies outside :data:`PRESSURE_FACTOR_FLAG_RANGE`
    (a likely problem in the inputs; the range is provisional and the flag steers nothing).  At a value other than 1 the equilibrium's pressure is NOT the pressure
    of the kinetic profiles: the profiles (and the bootstrap current and conductivity computed from them) are as
    given, and only the pressure of the force balance carries the factor."""
    s = float(s_press)
    if not (np.isfinite(s) and s > 0):
        raise ModelFailure(f"the pressure factor s_press must be finite and > 0, got {s_press!r}")
    lo, hi = PRESSURE_FACTOR_FLAG_RANGE
    return dict(value=s, applied=bool(s != 1.0), flagged=bool(s < lo or s > hi), flag_range=[float(lo), float(hi)],
                flag_note="outside the range: a likely problem in the inputs (kinetic profiles, fast-ion pressure or "
                          "measurements); the range is PROVISIONAL, pending more data; the flag steers nothing",
                definition="equilibrium pressure / kinetic pressure (thermal + scaled fast-ion), uniform in radius",
                scaled=["pressure of the force balance", "pressure-gradient term of <j_phi>"],
                not_scaled=["n_e", "T_e", "n_i", "T_i", "impurity density", "fast-ion pressure and density",
                            "bootstrap current", "conductivity"],
                pedestal_note="the factor is uniform in radius: the pedestal pressure and its gradient carry it, while "
                              "the edge bootstrap current is computed from the unscaled profiles; a pedestal "
                              "stability analysis should be made with and without the factor, and a flagged result "
                              "should not be used for one before its inputs are checked",
                note=("the equilibrium pressure equals the kinetic pressure" if s == 1.0 else
                      "the equilibrium pressure differs from the pressure of the kinetic profiles by this factor; "
                      "it measures the mismatch between the kinetic pressure and the magnetic measurements and "
                      "names no species"))


def kinetics_at(kin, params):
    """The kinetic inputs the model sees at ``params``: ``kin`` itself at the temperature factor ``s_temp`` = 1,
    else ``kin.with_temperature_factor(s_temp)`` (both temperatures scaled; pressure, bootstrap current and
    conductivity follow; the fast-ion sources, computed by the caller beforehand, do NOT)."""
    s = float(full_params(params).get("s_temp", 1.0))
    if s == 1.0:
        return kin
    if not hasattr(kin, "with_temperature_factor"):
        raise ModelFailure("s_temp != 1 needs kinetic inputs with with_temperature_factor (kinetics.KineticInputs)")
    return kin.with_temperature_factor(s)


def full_params(params):
    p = dict(DEFAULT_PARAMS)
    p.update(params or {})
    p["a_corr"] = tuple(float(v) for v in p["a_corr"])
    p["ip_rel"] = float(p["ip_rel"] if p.get("ip_rel") is not None else 0.0)
    return p


def ip_target(base_ip, params):
    """The forward solve's Ip target [A]: ``|base_ip| (1 + ip_rel)`` (``ip_rel`` = 0: the measured value)."""
    return abs(float(base_ip)) * (1.0 + full_params(params)["ip_rel"])


# ============================================================== geometry / physics on the current state
def _psin_to_rho(xs, rs):
    """psi_N -> rho map from the geometry's samples (axis (0, 0) prepended), and its inverse."""
    x = np.concatenate(([0.0], xs))
    r = np.concatenate(([0.0], rs))
    fwd = PchipInterpolator(x, r, extrapolate=True)
    inv = PchipInterpolator(r, x, extrapolate=True)
    return fwd, inv


def evaluate_geometry(gs, kin, cfg, hold=None):
    """Geometry-dependent ("lagged") inputs on the current equilibrium: the diffusion geometry and
    outer layer, the psi_N <-> rho_tor,norm map, flux-surface averages, conductivity and the raw
    bootstrap on the physics grid (``n_model_rho`` points uniform in rho plus the layer samples).
    ``hold``: the :class:`.coordinates.MergeHold` of the consistent solve (the source-point merge of the physics grid
    and, through the returned ``merge_hold``, of the knots under its decision; None: the rule on every call)."""
    t0 = time.perf_counter()
    geom = from_tokamaker(gs, cfg.r0, npsi=cfg.npsi, psi_n_edge=cfg.psi_n_edge, nrho=cfg.nrho,
                          with_trapped_fraction=False, n_layer=cfg.n_layer)
    layer = geom.meta["outer_layer_geometry"]
    c = float(geom.meta["psi_n_edge"])
    xs, rs = np.asarray(geom.meta["psi_n_samples"]), np.asarray(geom.meta["rho_samples"])
    to_rho, to_psin = _psin_to_rho(xs, rs)
    rmap = rho_map_from_geometry(geom, layer)
    if cfg.knots is not None:
        knots = np.asarray(cfg.knots, dtype=float)
        if knots[0] != 0.0 or knots[-1] != 1.0:
            raise ValueError("knots must run from exactly 0 to exactly 1")
    sp, grec = _source_psin(kin, rmap, c, cfg)
    if sp is None:
        grid = np.unique(np.concatenate((rmap.psin_of_rho(np.linspace(0.0, 1.0, int(cfg.n_model_rho))),
                                         layer.psi_n)))
        ge = np.clip(grid, cfg.fsa_pad_axis, 1.0 - cfg.fsa_pad_edge)
        ge = np.unique(ge)
        # drop near-duplicates created by the clipping (gap < 1e-9 in psi_N)
        ge = ge[np.concatenate(([True], np.diff(ge) > NEAR_DUPLICATE_GAP))]
    else:
        # the rule's points (uniform in rho) and the layer samples, then the source points merged (module docstring,
        # "Source points"): the rho-uniform points are the ones removed (its ends too: an end that close to a source
        # point yields to it), the layer samples stay
        uni = rmap.psin_of_rho(np.linspace(0.0, 1.0, int(cfg.n_model_rho)))
        base = np.unique(np.concatenate((uni, layer.psi_n)))
        protect = ~np.isin(base, uni)
        if hold is None:
            grid, mrec = merge_points(base, sp, cfg.knot_settings.min_gap, protect=protect)
            hrec = removed_rule = None
        else:
            # the held decision (coordinates module docstring, "Held merge decision"): rule points by their index
            rule_index = np.where(protect, -1, np.searchsorted(uni, base))
            grid, mrec, hrec, removed_rule = hold.merge("physics_grid", base, rule_index, sp,
                                                        cfg.knot_settings.min_gap, protect=protect)
        ge = np.clip(grid, cfg.fsa_pad_axis, 1.0 - cfg.fsa_pad_edge)
        ge = np.unique(ge)
        # drop near-duplicates created by the clipping (gap < 1e-9 in psi_N); a source point is never dropped
        ge = ge[np.concatenate(([True], np.diff(ge) > NEAR_DUPLICATE_GAP)) | np.isin(ge, sp)]
        if not np.all(np.isin(sp, ge)):
            raise ModelFailure("the physics grid lost a source point")
        edge = (ge >= 0.95) & (ge <= c)
        grec.update(n=int(ge.size), n_merged=mrec["n_points"], n_rule_points=int(uni.size),
                    n_rule_points_removed=mrec["n_base_removed"], min_gap=mrec["min_gap"],
                    max_spacing_psin_0p95_to_c=(float(np.max(np.diff(ge[edge]))) if np.count_nonzero(edge) > 1
                                                else None))
        if hrec is not None:
            grec["hold"] = hrec
    rho_ge = rmap.rho_of_psin(ge)
    fsa = gs.get_fsa(psi=ge)
    # the minor-radius placement (kinetics module docstring, opt-in): this pass's map, built on this equilibrium
    pl = fit_placement(gs, kin) if _placed(kin) else None
    k = kin.profiles_at(psi_n=ge, rho=rho_ge) if pl is None else kin.profiles_at(psi_n=ge, rho=rho_ge, x_map=pl)
    # the bootstrap evaluation traces the Sauter surfaces on ge anyway and returns f_t and eps of that pass, bit for
    # bit those of a separate gs.sauter_fc(psi=ge, return_eps=True); that call is made only for a solver build
    # whose eval_bootstrap does not return them
    jbs, bsettings, bgeo = solver_jdotb(gs, ge, k["te"], k["ti"], k["ne"], k["ni"], k["zeff"], fsa["F"],
                                        nimp=k.get("nimp"), ion_collisionality=cfg.ion_collisionality,
                                        ln_lambda_model=cfg.bootstrap_ln_lambda_model, return_geometry=True)
    if bgeo is None:
        _, fc, _, _, eps = gs.sauter_fc(psi=ge, return_eps=True)
        bgeo = dict(f_t=1.0 - np.asarray(fc, float), eps=eps)
    F = np.abs(np.asarray(fsa["F"], float))
    g1 = np.asarray(fsa["<1/R^2>"], float)
    bp2 = np.asarray(fsa["<Bp^2>"], float)
    phys = dict(psi_n=ge, rho=rho_ge, q=np.abs(np.asarray(fsa["q"], float)), F=F,
                inv_r=np.asarray(fsa["<1/R>"], float), r_avg=np.asarray(fsa["<R>"], float), inv_r2=g1,
                b2=bp2 + F ** 2 * g1, r_geo=0.5 * (np.asarray(fsa["R_min"], float) + np.asarray(fsa["R_max"], float)),
                eps=np.asarray(bgeo["eps"], float), ft=np.asarray(bgeo["f_t"], float))
    dpsi = abs(float(fsa["psi_boundary"]) - float(fsa["psi_axis"]))
    # axis value of the equilibrium's own q profile (limit psi_N -> 0 of the traced q).  TokaMaker's
    # get_stats()['q_0'] is q at psi_N = 0.02 by its definition, not an axis value; this trace is a raw
    # diagnostic (unreliable near the axis); the q check uses extrapolated axis values (coordinates.axis_q)
    try:
        phys["q_axis"] = float(abs(np.asarray(gs.get_q(psi=np.array([Q_AXIS_PSIN]))[1], float)[0]))
    except Exception as exc:  # noqa: BLE001 -- the solver wrapper reports a trace failure as a plain Exception
        phys["q_axis_error"] = f"{type(exc).__name__}: {exc}"[:200]
        phys["q_axis"] = float("nan")
    sig, sparts = neoclassical_conductivity(k["ne"], k["te"], k["zeff"], phys["ft"], phys["q"], phys["r_geo"],
                                            phys["eps"], ln_lambda_model=cfg.ln_lambda_model)
    out = dict(geom=geom, layer=layer, psi_n_edge=c, to_rho=to_rho, to_psin=to_psin, rho_map=rmap, phys=phys,
               dpsi=dpsi, sigma=np.asarray(sig, float), jbs=np.asarray(jbs, float), kin=k,
               kinetics_coordinate=getattr(kin, "coordinate", "psi_n"),
               bootstrap_settings=bsettings, wall_s=round(time.perf_counter() - t0, 4),
               fsa_psi_axis=float(fsa["psi_axis"]), fsa_psi_boundary=float(fsa["psi_boundary"]))
    if pl is not None:
        out["placement"] = pl
    if sp is not None:
        out.update(source_psin=sp, physics_grid=grec)
        if hold is not None:
            # not records: the hold (the knots of the assembly on this geometry merge under it) and the rule indices
            # this merge removed (the decision a hand-off of this geometry gives the next solve)
            out.update(merge_hold=hold, merge_removed_rule_index=np.asarray(removed_rule, dtype=int))
    return out


def _source_psin(kin, rmap, c, cfg):
    """psi_N of the kinetic inputs' source points in ``[cfg.source_points_psin_min, c]`` on this equilibrium (module
    docstring, "Source points") and the start of their record; ``(None, None)`` for inputs without source points."""
    pts = getattr(kin, "source_points", None)
    if pts is None:
        return None, None
    pts = np.asarray(pts, dtype=float)
    coord = getattr(kin, "coordinate", "psi_n")
    if coord == "rho_tor_norm":
        x = rmap.psin_of_rho(np.clip(pts, 0.0, 1.0))
    elif coord == "psi_n":
        x = pts
    else:
        raise ModelFailure(f"source points on the coordinate {coord!r}: not supported")
    lo = float(cfg.source_points_psin_min)
    sel = (x >= lo) & (x <= c)
    sp = np.unique(x[sel])
    return sp, dict(coordinate=coord, psi_n_window=[lo, c], n_given=int(pts.size), n_in_window=int(sp.size))


def _placed(kin):
    """Whether ``kin`` is placed by normalized minor radius (:meth:`.kinetics.KineticInputs.placed_by_minor_radius`)."""
    f = getattr(kin, "placed_by_minor_radius", None)
    return bool(f()) if f is not None else False


def fit_placement(gs, kin):
    """The minor-radius placement of ``kin`` on the equilibrium in ``gs`` (:func:`.placement.build_placement`): the
    fit's outboard-midplane ray at the axis height (:func:`.placement.fit_side_map`, near-axis rule of the inputs;
    LCFS search to the same outer end as the radial-coordinate record of :mod:`.forward`) composed with the
    producer's map.  A ray that gives no map raises :class:`ModelFailure` (never a switch to psi_N in a pass)."""
    st = kin.placement
    psi_fn, ra, za, release = _pl.ray_from_solver(gs)
    try:
        r_ref = max(float(np.asarray(kin.midplane_radius["r_m"], float)[-1]), ra + 0.01)
        fit = _pl.fit_side_map(psi_fn, ra, za, r_max=ra + 1.5 * abs(r_ref - ra) + 0.1, near_axis=st["near_axis"])
        return _pl.build_placement(st["producer"], fit)
    except _pl.RayFailure as exc:
        raise ModelFailure(f"minor-radius placement on this pass's equilibrium: {exc} (no fallback in a pass)") from exc
    finally:
        release()


#: psi_N points of the per-pass label-change record (:func:`consistent_solve`; the edge resolved).
_LABEL_CHANGE_GRID = np.unique(np.concatenate((np.linspace(0.0, 1.0, 201), np.linspace(0.95, 1.0, 51))))


def placement_label_change(prev, now, psi_n=None):
    """Record only: how far (mm, on ``now``'s outboard midplane) the labels placed by the map ``prev`` sit from where
    ``now`` places them (:func:`.placement.label_residual`); a map that cannot be compared is recorded."""
    try:
        r = _pl.label_residual(prev.c_of_psi, now, _LABEL_CHANGE_GRID if psi_n is None else psi_n)
        return dict(max_abs_mm=r["all"]["max_abs_mm"], psi_n=r["all"]["psi_n"],
                    edge_max_abs_mm=r["edge"]["max_abs_mm"], edge_psi_n=r["edge"]["psi_n"])
    except (ValueError, ArithmeticError) as exc:   # a map that cannot be compared is recorded; other errors raise
        return dict(error=f"{type(exc).__name__}: {exc}"[:300])


def _interp(x, y, xq, log=False):
    f = PchipInterpolator(x, np.log(y) if log else y, extrapolate=True)
    v = f(np.asarray(xq, float))
    return np.exp(v) if log else v


def shelf_blend_weight(a, blend):
    """Weight ``w`` of the flat inner side in the innermost correction shape at amplitude ``a``
    (``corr_inner_shape="shelf_positive"``, :data:`CORRECTION_INNER_SHAPES`): 0 for ``a <= 0``, 1 for ``a >= blend``,
    and between them ``w = t^3 (10 - 15 t + 6 t^2)``, ``t = a / blend`` (zero first and second derivatives at both
    ends).  ``blend = 0`` is the sharp switch: 1 for every ``a > 0``."""
    a = float(a)
    if a <= 0.0:
        return 0.0
    blend = float(blend)
    if blend <= 0.0 or a >= blend:
        return 1.0
    t = a / blend
    return t * t * t * (10.0 - 15.0 * t + 6.0 * t * t)


def inner_shelf_weight(cfg, a_corr=None):
    """``(k, w)``: index ``k`` of the innermost correction and the weight ``w`` of its flat inner side (shape =
    plain + w (flat - plain)); ``w = 0`` with ``corr_inner_shape="gaussian"`` and, with ``"shelf_positive"``,
    :func:`shelf_blend_weight` of the innermost amplitude in ``a_corr`` (None: the shapes of zero amplitudes, i.e.
    the plain Gaussian)."""
    if cfg.corr_inner_shape not in CORRECTION_INNER_SHAPES:
        raise ValueError(f"corr_inner_shape must be one of {CORRECTION_INNER_SHAPES}")
    k_in = int(np.argmin(cfg.corr_centers_rho))
    if cfg.corr_inner_shape == "gaussian" or a_corr is None:
        return k_in, 0.0
    return k_in, shelf_blend_weight(a_corr[k_in], cfg.corr_inner_shape_blend)


def correction_gaussian(rho, center, width, shelf=False):
    """``exp(-(rho - center)^2 / (2 width^2))``; with ``shelf`` held at its peak value 1 for ``rho < center`` (the
    flat inner side, :data:`CORRECTION_INNER_SHAPES`; continuous with a continuous first derivative at the center,
    zero slope on the axis).  Without ``shelf`` the plain Gaussian, operation for operation."""
    rho = np.asarray(rho, float)
    g = np.exp(-0.5 * ((rho - center) / width) ** 2)
    return np.where(rho < center, 1.0, g) if shelf else g


def correction_shapes(lag, cfg, ip, a_corr=None):
    """Unit current-correction shapes ``g_k`` on the physics grid (``<J.B>`` [A T/m^2] per unit
    amplitude): Gaussians in rho_tor,norm, centers ``corr_centers_rho``, width ``corr_width_rho``,
    each normalized so that it carries ``I = Ip`` (``I = F_lcfs int <J.B>/(2 pi F^2) dV`` over the
    domain and the outer layer).  An amplitude ``a_k`` is therefore a fraction of Ip.

    With ``cfg.corr_return = "local"`` the shapes are zero-net (:data:`CORRECTION_RETURNS`,
    :func:`local_return_shape`):

    .. code-block:: text

        g_k = Ip / (F_lcfs I_1) [G(rho; c_k, w) - (I_1 / I_r) G(rho; c_k, r w)]
        G(rho; c, s) = exp(-(rho - c)^2 / (2 s^2)),   I_s = int G(rho; c_k, s) dV / (2 pi F^2)  (domain + layer)

    with ``w = corr_width_rho`` and ``r = corr_return_width_ratio``: the first term is the default shape (the
    amplitude stays the fraction of Ip it carries) and the second returns that current in the correction's own
    flanks.

    Inner side of the innermost correction (:data:`CORRECTION_INNER_SHAPES`, module docstring): with the default
    ``corr_inner_shape="shelf_positive"`` its shape is ``plain + w (flat - plain)`` with ``w`` from its amplitude in
    ``a_corr`` (:func:`inner_shelf_weight`; None, or a zero or negative amplitude: the plain shape, to the bit),
    chosen anew on every call.  The flat shape holds the Gaussian (both terms with ``"local"``) at its peak inside
    its center (:func:`correction_gaussian`); the normalization ``norm`` is the plain Gaussian's, so with the default
    return the shape outside the center is the plain one and a unit amplitude carries ``I_flat / I_1`` (> 1) of Ip
    (:func:`correction_current_ratio`); with ``"local"`` the zero-net ratio ``lam`` is taken over the flat terms.
    Center, width, prior and every other correction are unchanged."""
    if cfg.corr_return not in CORRECTION_RETURNS:
        raise ValueError(f"corr_return must be one of {CORRECTION_RETURNS}")
    geom, layer = lag["geom"], lag["layer"]
    rmap = lag["rho_map"]
    ge, rho_ge = lag["phys"]["psi_n"], lag["phys"]["rho"]  # noqa: F841
    gc = geom.evaluate(geom.rho, ["dvol_drho", "fpol"])
    rho_std_g = geom.rho * rmap.rho_edge
    rho_l = rmap.rho_of_psin(layer.psi_n)
    local = cfg.corr_return == "local"
    if local and not float(cfg.corr_return_width_ratio) > 1.0:
        raise ValueError("corr_return_width_ratio must be > 1")
    k_in, w_in = inner_shelf_weight(cfg, a_corr)

    def one(rc0, shelf):
        w = float(cfg.corr_width_rho)
        dom = _trapezoid(gc["dvol_drho"] * np.exp(-0.5 * ((rho_std_g - rc0) / w) ** 2)
                           / (2 * np.pi * gc["fpol"] ** 2), geom.rho)
        lay = layer.integral(layer.source_density(np.exp(-0.5 * ((rho_l - rc0) / w) ** 2)))
        norm = abs(float(ip)) / (layer.fpol_lcfs * (dom + lay))
        if shelf:
            # the plain Gaussian's normalization (the shape outside the center is unchanged); the zero-net return of
            # "local" is taken over the flat shape
            dom = _trapezoid(gc["dvol_drho"] * correction_gaussian(rho_std_g, rc0, w, True)
                             / (2 * np.pi * gc["fpol"] ** 2), geom.rho)
            lay = layer.integral(layer.source_density(correction_gaussian(rho_l, rc0, w, True)))
        if not local:
            return correction_gaussian(rho_ge, rc0, w, shelf) * norm
        wr = float(cfg.corr_return_width_ratio) * w
        dom_r = _trapezoid(gc["dvol_drho"] * correction_gaussian(rho_std_g, rc0, wr, shelf)
                             / (2 * np.pi * gc["fpol"] ** 2), geom.rho)
        lay_r = layer.integral(layer.source_density(correction_gaussian(rho_l, rc0, wr, shelf)))
        return local_return_shape(rho_ge, rc0, w, wr, (dom + lay) / (dom_r + lay_r), shelf=shelf) * norm

    out = []
    for k, rc0 in enumerate(cfg.corr_centers_rho):
        if k != k_in or w_in == 0.0:
            out.append(one(rc0, False))
        elif w_in == 1.0:
            out.append(one(rc0, True))
        else:
            # inside the blend amplitude: plain + w (flat - plain)
            g0 = one(rc0, False)
            out.append(g0 + w_in * (one(rc0, True) - g0))
    return out


def correction_current_ratio(lag, cfg, a_corr=None):
    """Per correction: the current a unit amplitude carries over Ip's, with the default return (1 for the plain
    shape; ``I_flat / I_1`` for the innermost one with its flat inner side and ``1 + w (I_flat / I_1 - 1)`` inside the
    blend, :func:`correction_shapes`; ``a_corr`` as there).  A record only."""
    geom, layer, rmap = lag["geom"], lag["layer"], lag["rho_map"]
    gc = geom.evaluate(geom.rho, ["dvol_drho", "fpol"])
    rho_std_g = geom.rho * rmap.rho_edge
    rho_l = rmap.rho_of_psin(layer.psi_n)
    k_in, w_in = inner_shelf_weight(cfg, a_corr)
    out = []
    for k, rc0 in enumerate(cfg.corr_centers_rho):
        if k != k_in or w_in == 0.0:
            out.append(1.0)
            continue
        w = float(cfg.corr_width_rho)
        tot = []
        for shelf in (False, True):
            tot.append(_trapezoid(gc["dvol_drho"] * correction_gaussian(rho_std_g, rc0, w, shelf)
                                  / (2 * np.pi * gc["fpol"] ** 2), geom.rho)
                       + layer.integral(layer.source_density(correction_gaussian(rho_l, rc0, w, shelf))))
        r = float(tot[1] / tot[0])
        out.append(r if w_in == 1.0 else 1.0 + w_in * (r - 1.0))
    return out


def local_return_shape(rho, center, width, return_width, lam, shelf=False):
    """``G(rho; center, width) - lam G(rho; center, return_width)`` (unnormalized local-return correction shape,
    :func:`correction_shapes`); ``lam = I_1 / I_r`` makes it carry zero net current.  Since ``return_width >
    width``, ``G(rho; c, return_width) >= G(rho; c, width)`` everywhere, so ``I_r >= I_1`` and ``0 < lam <= 1``; at
    the axis ``|shape(0)| <= exp(-center^2 / (2 return_width^2))`` (the larger of the two terms there).  With
    ``shelf`` both terms are held at their peak inside the center (:func:`correction_gaussian`): the shape is the
    constant ``1 - lam`` there, and ``lam`` must then be the ratio of the flat integrals."""
    rho = np.asarray(rho, float)
    if shelf:
        return correction_gaussian(rho, center, width, True) - lam * correction_gaussian(rho, center, return_width, True)
    return np.exp(-0.5 * ((rho - center) / width) ** 2) - lam * np.exp(-0.5 * ((rho - center) / return_width) ** 2)


def _domain_arrays(lag, values_ge, log=False):
    """Values given on the physics grid -> (domain rho grid values, layer sample values)."""
    ge = lag["phys"]["psi_n"]
    geom, layer = lag["geom"], lag["layer"]
    x_g = lag["to_psin"](geom.rho)
    x_g[0] = 0.0
    vg = _interp(ge, values_ge, np.clip(x_g, ge[0], None), log=log)
    vl = _interp(ge, values_ge, layer.psi_n, log=log)
    return vg, vl


def build_solver(lag, jni_ge, ip, sigma=None):
    """Steady (static-geometry) :class:`.diffusion.CurrentDiffusion` on the lagged geometry with
    the conductivity of ``lag`` (or ``sigma`` on the physics grid), ``<J_NI.B>`` = ``jni_ge`` on the
    physics grid, Ip boundary ``ip`` and the lumped outer layer."""
    sig_ge = lag["sigma"] if sigma is None else sigma
    sig_g, sig_l = _domain_arrays(lag, sig_ge, log=True)
    jni_g, jni_l = _domain_arrays(lag, jni_ge)
    rho_g = lag["geom"].rho
    lx = lag["layer"].psi_n
    return CurrentDiffusion(lag["geom"], (rho_g, sig_g), IpBoundary(abs(float(ip))), j_ni=(rho_g, jni_g),
                            outer_layer=OuterLayer.from_profiles(lag["layer"], (lx, sig_l), (lx, jni_l)))


def assemble(lag, kin, src, params, cfg, ip):
    """Profiles for one forward solve from the lagged geometry inputs ``lag``
    (:func:`evaluate_geometry`) and the parameters.

    The corrections are non-inductive sources ``sum_k a_k g_k`` of the diffusion solver.  They enter the core
    treatment of ``cfg.core_relaxation`` (the ohmic part keeps Ip): with the default ``"q_floor"`` their steady
    response is added to the floored model state (module docstring), otherwise they are sources of the steady state.

    Returns a dict with the knots ``x`` (psi_N) and their ``rho_knots``, ``jphi`` [A/m^2] and the
    full-frame pressure ``p`` [Pa] on them, ``jphi_cmp`` on the fixed comparison grid ``rho_cmp``, the
    parts of <J.B> and the current fractions, the model q on rho (``q_model``), the sawtooth record,
    the core-treatment record (``core``, :func:`core_record`) and the diffusion ``state`` used."""
    t0 = time.perf_counter()
    p = full_params(params)
    geom, layer, c = lag["geom"], lag["layer"], lag["psi_n_edge"]
    rmap = lag["rho_map"]
    ph, ge = lag["phys"], lag["phys"]["psi_n"]
    rho_ge = ph["rho"]
    ipv = abs(float(ip))
    # sources on the physics grid (placed by the coordinate they carry)
    jcd = p["s_cd"] * src.jdotb_at(ge, b2=ph["b2"], fpol=ph["F"], inv_r2=ph["inv_r2"], rho=rho_ge)
    jbs = p["s_bs"] * lag["jbs"]
    jcorr = np.zeros_like(ge)
    corr_shapes = []
    if any(a != 0.0 for a in p["a_corr"]):
        if len(p["a_corr"]) != len(cfg.corr_centers_rho):
            raise ValueError("a_corr needs one amplitude per correction center")
        shapes = correction_shapes(lag, cfg, ipv, p["a_corr"])
        k_in, w_in = inner_shelf_weight(cfg, p["a_corr"])
        for k, (a, g, rc0) in enumerate(zip(p["a_corr"], shapes, cfg.corr_centers_rho)):
            jcorr = jcorr + a * g
            corr_shapes.append(dict(center_rho_tor=rc0, width_rho_tor=cfg.corr_width_rho, amplitude_fraction_of_ip=a))
            if k == k_in:
                # the inner side applied (module docstring) and the current a unit amplitude carries over Ip's
                corr_shapes[-1].update(
                    inner_shape=cfg.corr_inner_shape,
                    inner_shape_applied="shelf" if w_in == 1.0 else ("gaussian" if w_in == 0.0 else "blend"),
                    inner_shape_weight=w_in, inner_shape_blend=float(cfg.corr_inner_shape_blend),
                    inner_shape_current_ratio=(correction_current_ratio(lag, cfg, p["a_corr"])[k]
                                               if cfg.corr_return == "conductivity" else None))
    jni_ge = jbs + jcd + jcorr
    sol = build_solver(lag, jni_ge, ipv)
    lx = layer.psi_n
    sig_l = _interp(ge, lag["sigma"], lx, log=True)
    rf = CurrentState.uniform_faces(cfg.n_cells)
    saw = dict(active=False)
    if cfg.core_relaxation == "q_floor":
        # the time-averaged state: the MODEL's steady state (bootstrap + driven current) with the q floor FIRST,
        # then the corrections' steady response -- the steady state with them among the sources minus the one
        # without, plain resistivity -- added, so the floor never cancels a correction; where the floor does not
        # act this is the steady state with the corrections among the sources, to the bit
        sol_m = build_solver(lag, jbs + jcd, ipv)
        st_m = sol_m.steady_state(rf)
        st_f, floor_rec, _ = _saw.resistive_floor_steady(sol_m, rf, cfg.q_floor)
        state = st_f
        if any(a != 0.0 for a in p["a_corr"]):
            st_c = sol.steady_state(rf)
            state = CurrentState(rf, st_c.psi + (st_f.psi - st_m.psi),
                                 st_c.psi_boundary + (st_f.psi_boundary - st_m.psi_boundary), st_c.time,
                                 dict(st_c.meta, **({"q_floor": st_f.meta["q_floor"]} if "q_floor" in st_f.meta
                                                    else {})))
        saw.update(mode="q floor, resistive (time-averaged state; the corrections added after the floor)")
    else:
        state = sol.steady_state(rf)
        floor_rec = dict(core_relaxation="none")
        saw.update(mode="none (steady state, q unconstrained)")
    prof = sol.profiles(state)
    rate_layer = prof["v_loop_boundary"] / (2.0 * np.pi)
    # knots of this pass (from this pass's equilibrium) and the fixed comparison grid
    if cfg.knots is not None:
        xk = np.asarray(cfg.knots, dtype=float)
        krec = dict(rule="explicit fixed psi_N knots", n=int(xk.size))
        if lag.get("source_psin") is not None:
            krec["source_points"] = "not merged: explicit knots are used as given"
    else:
        xk, krec = solver_knots(rmap, cfg.knot_settings, source_psin=lag.get("source_psin"),
                                hold=lag.get("merge_hold"))
    rho_cmp = np.linspace(0.0, 1.0, int(cfg.n_cmp))
    x_cmp = rmap.psin_of_rho(rho_cmp)
    x_cmp[0], x_cmp[-1] = 0.0, 1.0
    xs_c = lag["to_psin"](prof["rho_cells"])
    F_ge, kap_ge = ph["F"], ph["F"] * ph["inv_r"] / ph["b2"]

    def jphi_at(xq):
        xq = np.asarray(xq, dtype=float)
        dom = xq <= c
        jb = np.empty_like(xq)
        jb_ni = np.empty_like(xq)
        jb[dom] = _interp(xs_c, prof["jdotb"], xq[dom])
        xqc = np.clip(xq, ge[0], ge[-1])
        jb_ni[:] = _interp(ge, jni_ge, xqc)
        lay = ~dom
        F_k = _interp(ge, F_ge, xqc)
        g1_k = _interp(ge, ph["inv_r2"], xqc)
        jlay_ohm = _interp(ge, lag["sigma"], xqc[lay], log=True) * rate_layer * F_k[lay] * g1_k[lay]
        jb[lay] = jlay_ohm + jb_ni[lay]
        kap = _interp(ge, kap_ge, xqc)
        rq = rmap.rho_of_psin(xq)
        # the pressure of the force balance: the kinetic pressure (thermal + scaled fast-ion) times the pressure
        # factor ``s_press`` (1 by default).  The kinetic profiles, and with them the bootstrap current and the
        # conductivity, are NOT scaled: at s_press != 1 the equilibrium pressure and the pressure of the kinetic
        # profiles differ by exactly this factor (record ``pressure_factor``).
        pl = lag.get("placement")
        pth = (kin.thermal_pressure_at(psi_n=xq, rho=rq) if pl is None else
               kin.thermal_pressure_at(psi_n=xq, rho=rq, x_map=pl))
        pq = p["s_press"] * (pth + p["s_pfast"] * src.p_fast_at(xq, rho=rq))
        return jb, jb_ni, kap, F_k, pq, xqc, None

    jb, jb_ni, kap, F_k, pk, xkc, _ = jphi_at(xk)
    dp_dpsin = pressure_gradient(xk, pk)
    dp_dpsi = dp_dpsin / lag["dpsi"]
    jpd = -dp_dpsi * (_interp(ge, ph["r_avg"], xkc) - F_k * kap)
    jphi = kap * jb + jpd
    if not np.all(np.isfinite(jphi)):
        raise ModelFailure("assembled <j_phi> is not finite")
    # comparison grid: the same <j_phi> evaluated on fixed rho points (pressure gradient from the knots)
    jb_c, _, kap_c, F_c, _, xcc, _ = jphi_at(x_cmp)
    dpc = PchipInterpolator(xk, dp_dpsi)(x_cmp)
    jphi_cmp = kap_c * jb_c - dpc * (_interp(ge, ph["r_avg"], xcc) - F_c * kap_c)
    # current fractions: I_x = F_lcfs * int <J.B>_x / (2 pi F^2) dV (domain cells + layer)
    gc = geom.evaluate(prof["rho_cells"], ["dvol_drho", "fpol"])
    h = np.diff(rf)
    w = gc["dvol_drho"] / (2 * np.pi * gc["fpol"] ** 2) * h
    xc = np.clip(xs_c, ge[0], None)
    parts_c = dict(bootstrap=_interp(ge, jbs, xc), driven=_interp(ge, jcd, xc), correction=_interp(ge, jcorr, xc))
    parts_c["ohmic"] = prof["jdotb"] - sum(parts_c.values())
    parts_l = dict(bootstrap=_interp(ge, jbs, lx), driven=_interp(ge, jcd, lx), correction=_interp(ge, jcorr, lx),
                   ohmic=sig_l * rate_layer * layer.fpol * layer.avg_inv_r2)
    cur = {kk: float(layer.fpol_lcfs * (np.sum(w * parts_c[kk]) + layer.integral(layer.source_density(parts_l[kk]))))
           for kk in parts_c}
    tot = sum(cur.values())
    rho_faces_std = prof["rho_faces"] * rmap.rho_edge
    core = core_record(floor_rec, cfg, prof["q"], rho_faces_std, rmap.rho_edge)
    out = dict(x=xk, rho_knots=rmap.rho_of_psin(xk), jphi=jphi, p=pk, jdotb=jb, jdotb_ni=jb_ni, kappa=kap,
               jphi_pressure_term=jpd, rho_cmp=rho_cmp, jphi_cmp=jphi_cmp, knots=krec,
               currents_A=cur, current_sum_A=tot, ip=ipv,
               fractions={kk: v / ipv for kk, v in cur.items()},
               v_loop=float(prof["v_loop_boundary"]), q_diffusion=dict(rho=prof["rho_faces"], q=prof["q"]),
               q_model=dict(rho=rho_faces_std, q=prof["q"]),
               profiles_rho=dict(rho=prof["rho_cells"] * rmap.rho_edge, jdotb=prof["jdotb"],
                                 **{f"jdotb_{kk}": v for kk, v in parts_c.items()}),
               li3_diffusion=float(prof["li3"]), outer_layer_current_A=float(prof["outer_layer_current"]),
               sawtooth=saw, core=core, corrections=corr_shapes, state=state, params=p,
               correction_form="source of the steady state" if corr_shapes else None,
               p_sep=float(pk[-1]), pax=float(pk[0] - pk[-1]), wall_s=round(time.perf_counter() - t0, 4),
               p_kinetic=pk / float(p["s_press"]), pressure_factor=pressure_factor_record(p["s_press"]))
    if "physics_grid" in lag:
        out["physics_grid"] = lag["physics_grid"]
    _log_assembly(core)          # the floor's branch, to the open branch log: a record only
    return out


def core_record(floor_rec, cfg, q_model, rho_tor, rho_edge):
    """The core-treatment record of an assembly (``assembly["core"]``; a record only): the treatment, ``q_floor``,
    whether the floor acted, the floor (flattening) radius in rho_tor,norm (``rho_floor``;
    ``rho_floor_domain`` on the diffusion domain's rho), every crossing of the floor by the model q before the floor
    (``rho_floor_crossings``, inner and outer), q_min before the floor (from
    :func:`.sawtooth.resistive_floor_steady`), and the minimum and the
    axis value of the scored model q (after the corrections) with their differences from the floor (negative where the
    corrections pull q below it)."""
    rec = dict(floor_rec or {})
    rec.setdefault("core_relaxation", cfg.core_relaxation)
    rec.setdefault("q_floor", float(cfg.q_floor) if rec["core_relaxation"] == "q_floor" else None)
    if "rho_floor" in rec and "rho_floor_domain" not in rec:
        # the floor works on the diffusion domain's rho (0..1 at the domain edge): rho_tor,norm = rho * rho_edge
        rec["rho_floor_domain"] = rec["rho_floor"]
        if rec.get("rho_floor_inner") is not None:
            rec["rho_floor_inner_domain"] = rec["rho_floor_inner"]
        for k in ("rho_floor", "rho_floor_inner", "rho_q_min_before", "rho_q_min_after"):
            if rec.get(k) is not None:
                rec[k] = float(rec[k]) * float(rho_edge)
        if rec.get("rho_floor_crossings"):
            rec["rho_floor_crossings"] = [dict(c, rho=float(c["rho"]) * float(rho_edge), rho_domain=float(c["rho"]))
                                          for c in rec["rho_floor_crossings"]]
    q = np.asarray(q_model, float)
    ok = np.isfinite(q)
    if np.any(ok):
        j = int(np.argmin(np.where(ok, q, np.inf)))
        rec.update(q_min_model=float(q[j]), rho_q_min_model=float(np.asarray(rho_tor, float)[j]),
                   q_axis_model=float(q[0]))
        if rec.get("q_floor") is not None:
            rec["q_min_model_minus_floor"] = float(q[j] - rec["q_floor"])
            rec["q_axis_model_minus_floor"] = float(q[0] - rec["q_floor"])
    return rec


#: Definition of the extrapolated axis q of the solved equilibrium recorded by :func:`floor_effect_record`
#: (``q_axis_extrapolated_eq``).  It is NOT an achieved (read-back) axis value: it cannot see structure inside the
#: window's inner edge, and the same estimator applied to the model q is off its own axis value by
#: ``q_axis_extrapolation_offset_model``.
Q_AXIS_EXTRAPOLATED_EQ_DEFINITION = (
    "regular-singular extrapolation q0 + q2 rho^2 + q4 rho^4 of the solved equilibrium's traced q, least squares on "
    "rho_tor,norm in the q check's axis window (coordinates.axis_q; the q check's axis.q0_eq): the axis value the "
    "surfaces in that window imply under that smooth form, not a trace of the innermost surface and not the "
    "achieved axis q")
#: Definition of the read-back of the core level (``q_axis_model_readback``): the model's own axis q of the
#: consistent state.
Q_AXIS_MODEL_READBACK_DEFINITION = (
    "the scored model q at the axis face of the consistent state (after the corrections; core_record's q_axis_model): "
    "the axis q of the current profile the solver was given; valid only where the q consistency check of that state "
    "passed (q_axis_model_readback_valid)")


def floor_effect_record(core, q_check=None, q_equilibrium=None, q_traced_innermost=None, q_solver_q0=None):
    """What the q floor did in one result -- a RECORD for the reader (nothing reads it; it cannot change a result).

    From the core record (:func:`core_record`): the rule, the branch (:data:`.sawtooth.FLOOR_BRANCHES`), whether it
    acted and met the floor, the outer and inner edges of the flattening region (rho_tor,norm), the change of the loop
    voltage (relative) and of l_i(3) (``li3``, the full plasma; ``li3_domain``, the diffusion domain) against the same
    model without the floor and the fraction of Ip the floor moved from inside its outer edge to outside it, with
    whether that record was computed (``effect_computed``; NaN values and ``effect_reason`` where it failed).  The
    reference: the steady state of the same model sources (before the corrections) with the plain resistivity.

    The READ-BACK of the core level: ``q_axis_model_readback``, the model's own axis q of the consistent state
    (:data:`Q_AXIS_MODEL_READBACK_DEFINITION`), with ``q_axis_model_readback_valid`` True only where the q consistency
    check of that state passed (``q_check["passed"] is True``; False, with the reason, otherwise).

    The EXTRAPOLATED axis q of the solved equilibrium: ``q_axis_extrapolated_eq``
    (:data:`Q_AXIS_EXTRAPOLATED_EQ_DEFINITION`: the q check's extrapolation ``q_check["axis"]["q0_eq"]``, with its
    window, degree and fit rms) -- the axis value the surfaces in the window imply under a smooth form, NOT an achieved
    axis value -- and the minimum of the equilibrium's traced q (``q_min_traced_eq``, from ``q_equilibrium``), next to
    the scored model q's axis value and minimum (after the corrections).  Named cross-checks (``q_axis_cross_checks``):
    the trace of the innermost surface (``q_traced_innermost``; the equilibrium's q at psi_N = 1e-6 -- a correct trace
    of the discrete field, which is invalid where the field's discrete minimum lies on or next to a mesh element edge,
    where the innermost contours of a kinked minimum give q falling without limit; elsewhere it can be flat and
    correct), the solver's ``q_0`` (``q_solver_q0``; q at psi_N = 0.02 by the solver's definition, not an axis value),
    the same extrapolation applied to the model q (``q_model_axis_extrapolated``) and the model q's own axis face value
    (``q_model_axis``).  ``q_axis_spread``: the largest minus the smallest of the extrapolated value, the innermost
    trace and the solver's ``q_0``; ``q_axis_extrapolation_offset_model``: the extrapolation of the model q minus the
    model's own axis value -- where the axis value is known, how far the estimator is from it."""
    core = core or {}
    ax = ((q_check or {}).get("axis") or {})
    qe = None if q_equilibrium is None else np.asarray(q_equilibrium, float)
    q_min_eq = float(np.min(qe[np.isfinite(qe)])) if qe is not None and np.any(np.isfinite(qe)) else None

    def _f(v):
        try:
            v = abs(float(v))
            return v if np.isfinite(v) else None
        except (TypeError, ValueError):
            return None
    q_ext = _f(ax.get("q0_eq"))
    q_tr, q_s0 = _f(q_traced_innermost), _f(q_solver_q0)
    q_mx, q_ma = _f(ax.get("q0_model")), _f(core.get("q_axis_model"))
    trio = [v for v in (q_ext, q_tr, q_s0) if v is not None]
    passed = (q_check or {}).get("passed")
    rb_valid = passed is True and q_ma is not None
    rb_reason = (None if rb_valid else ("no q check" if q_check is None else
                                        "no model axis q" if q_ma is None else
                                        f"q check not passed ({(q_check or {}).get('max_rel', (q_check or {}).get('reason'))})"))
    out = dict(q_floor=core.get("q_floor"), floor_rule=core.get("floor_rule"), floor_branch=core.get("floor_branch"),
               acted=core.get("acted"), q_floor_met=core.get("q_floor_met"),
               rho_floor=core.get("rho_floor"), rho_floor_inner=core.get("rho_floor_inner"),
               q_axis_model_readback=q_ma, q_axis_model_readback_valid=bool(rb_valid),
               q_axis_model_readback_invalid_reason=rb_reason,
               q_axis_model_readback_definition=Q_AXIS_MODEL_READBACK_DEFINITION,
               q_axis_extrapolated_eq=ax.get("q0_eq"),
               q_axis_extrapolated_eq_definition=Q_AXIS_EXTRAPOLATED_EQ_DEFINITION,
               q_axis_extrapolated_eq_window=ax.get("window"), q_axis_extrapolated_eq_degree=ax.get("degree"),
               q_axis_extrapolated_eq_fit_rms_rel=ax.get("fit_rms_rel_eq"), q_min_traced_eq=q_min_eq,
               q_axis_cross_checks=dict(q_traced_innermost=q_tr, q_solver_q0=q_s0, q_model_axis_extrapolated=q_mx,
                                        q_model_axis=q_ma),
               q_axis_spread=(max(trio) - min(trio)) if len(trio) >= 2 else None,
               q_axis_extrapolation_offset_model=(q_mx - q_ma) if q_mx is not None and q_ma is not None else None,
               q_axis_model=core.get("q_axis_model"), q_min_model=core.get("q_min_model"),
               d_v_loop_rel=core.get("d_v_loop_rel"), d_li3=core.get("d_li3"), d_li3_domain=core.get("d_li3_domain"),
               current_moved_outside_over_ip=core.get("current_moved_outside_over_ip"),
               effect_computed=core.get("floor_effect_computed"), effect_reason=core.get("floor_effect_reason"),
               reference=(core.get("floor_effect_reference") or
                          "steady state of the same model sources without the floor (before the corrections)"),
               note="record only: nothing reads it")
    return out


def core_vs_floor_record(core, correction_effect):
    """Whether the data pull the core below the q floor -- a RECORD for the reader, with no threshold and no verdict
    (nothing reads it: it cannot change a result).  From quantities the result already has: the scored model q at the
    axis and its minimum against the floor (``core``, :func:`core_record`; after the fitted corrections) and the
    signed change the corrections made to the current inside rho_tor,norm :data:`CORRECTION_CORE_RHO` and to the axis
    q (``correction_effect``, :func:`correction_core_effect`).  Negative q differences and a positive change of the
    core current mean the fit pulled the core below the floor."""
    core = core or {}
    cce = correction_effect or {}
    return dict(q_floor=core.get("q_floor"), floor_acted=core.get("acted"), q_floor_met=core.get("q_floor_met"),
                q_axis_model_minus_floor=core.get("q_axis_model_minus_floor"),
                q_min_model_minus_floor=core.get("q_min_model_minus_floor"),
                rho_q_min_model=core.get("rho_q_min_model"),
                core_rho=cce.get("core_rho"), d_current_inside_core_over_ip=cce.get("d_current_inside_core_over_ip"),
                d_q_axis_model=cce.get("d_q_axis_model"), correction_effect_computed=cce.get("computed"),
                note="record only: no threshold, nothing reads it")


# ============================================================== the floor's branch per assembly (recording only)
#: The open log of the q floor's branch at every assembly (a list), or None.  :func:`.fit.reconstruct` opens one per
#: fit (:func:`open_branch_log`); :func:`assemble` appends one entry per
#: assembly to the log that is open.  A RECORD only (:func:`branch_flip_record`): nothing reads it.
_ASSEMBLY_LOG = contextvars.ContextVar("kinetic_floor_branch_log", default=None)


def open_branch_log():
    """Open a branch log (:data:`_ASSEMBLY_LOG`); returns ``(log, token)``; close it with :func:`close_branch_log`."""
    log = []
    return log, _ASSEMBLY_LOG.set(log)


def reopen_branch_log(log):
    """Open an existing branch log again (a fit completed after its log was closed, :func:`.fit.reconstruct`);
    returns the token for :func:`close_branch_log`."""
    return _ASSEMBLY_LOG.set(log)


def close_branch_log(token):
    """Close the branch log opened with ``token`` (the log open before it is open again)."""
    _ASSEMBLY_LOG.reset(token)


def current_branch_log():
    """The open branch log, or None."""
    return _ASSEMBLY_LOG.get()


def _log_assembly(core):
    """Append the floor branch of one assembly to the open branch log (a record only).  Entry: the branch
    (:data:`.sawtooth.FLOOR_BRANCHES`, None for another core treatment), the floor and the plain model state's axis
    q."""
    log = _ASSEMBLY_LOG.get()
    if log is None:
        return
    c = core or {}
    log.append(dict(branch=c.get("floor_branch"), q_floor=c.get("q_floor"), q_axis_plain=c.get("q_axis_before")))


def branch_flip_record(log, jacobians=None, final_core=None):
    """Whether the q floor's branch (:func:`.sawtooth.floor_region`, decided on the plain model state on every
    assembly) changed inside one result -- a RECORD for the reader (nothing reads it; it cannot change a result).

    ``log``: the entries of :func:`_log_assembly` in call order (every pass of every consistent solve, every Jacobian
    column and trial, every lagged solve); ``jacobians``: per Jacobian the branches of its assemblies and of its center
    (``dict(label, branches, mixed)``); ``final_core``: the result's core record.  Returned: the number of assemblies,
    the count per branch, the number of branch changes in call order, whether any Jacobian had assemblies on different
    branches (and which: at most the first 20 listed, with the total count and whether the list is truncated), the
    smallest distance of the plain axis q from the floor seen, the final branch."""
    ents = [e for e in (log or []) if isinstance(e, dict)]
    br = [e.get("branch") for e in ents]
    counts, devs = {}, []
    for b in br:
        counts[str(b)] = counts.get(str(b), 0) + 1
    for e in ents:
        qf, qa = e.get("q_floor"), e.get("q_axis_plain")
        if qf is not None and qa is not None and np.isfinite(qa):
            devs.append(abs(float(qa) - float(qf)))
    jac = [j for j in (jacobians or []) if isinstance(j, dict)]
    mixed = [j for j in jac if j.get("mixed")]
    out = dict(n_assemblies=len(ents), assemblies_per_branch=counts,
               n_branch_changes_in_call_order=sum(1 for a, b in zip(br[:-1], br[1:]) if a != b),
               branch_changed=bool(len(counts) > 1),
               n_jacobians=len(jac), n_jacobians_mixed_branches=len(mixed), jacobians_mixed_branches=mixed[:20],
               jacobians_mixed_branches_total=len(mixed), jacobians_mixed_branches_truncated=len(mixed) > 20,
               min_abs_plain_q_axis_minus_floor=min(devs) if devs else None,
               final_branch=(final_core or {}).get("floor_branch"),
               note="record only: nothing reads it")
    return out


# ============================================================== the corrections' effect on the core (recording only)
def zero_corrections(params):
    """``params`` (full) with every current-correction amplitude set to zero."""
    p = full_params(params)
    p["a_corr"] = tuple(0.0 for _ in p["a_corr"])
    return p


def _enclosed_current(lag, asm, rho):
    """Current [A] inside rho_tor,norm = ``rho`` of an assembly's diffusion state: ``F_lcfs int <J.B>/(2 pi F^2) dV``
    over the state's cells (the definition of the assembly's current fractions), linear between cell faces."""
    rf = np.asarray(asm["state"].rho_faces, float)
    rc = np.asarray(asm["profiles_rho"]["rho"], float) / lag["rho_map"].rho_edge
    gc = lag["geom"].evaluate(rc, ["dvol_drho", "fpol"])
    dens = gc["dvol_drho"] / (2 * np.pi * gc["fpol"] ** 2) * np.diff(rf) * np.asarray(asm["profiles_rho"]["jdotb"], float)
    cum = lag["layer"].fpol_lcfs * np.concatenate(([0.0], np.cumsum(dens)))
    return float(np.interp(rho, rf * lag["rho_map"].rho_edge, cum))


def correction_prior_record(amplitudes, prior_sigmas, level=CORRECTION_PRIOR_FLAG_LEVEL):
    """How far the current-correction amplitudes sit from their priors (a DIAGNOSTIC record; it steers nothing,
    changes no status and is not an acceptance criterion).

    ``prior_chi2`` is ``sum_k (a_k / sigma_k)^2`` over the corrections that have a prior (zero-mean Gaussian prior
    rows of the fit, ``sigma_k`` their prior sigmas), ``max_ratio`` the largest ``|a_k| / sigma_k``, and
    ``far_from_prior`` whether ``prior_chi2`` exceeds ``level``.  None of them when no correction has a prior."""
    lv = float(level)
    r = [abs(float(a)) / float(s) for a, s in zip(amplitudes, prior_sigmas) if s is not None and float(s) > 0.0]
    chi2 = float(np.sum(np.square(r))) if r else None
    return dict(prior_chi2=chi2, max_ratio=(float(max(r)) if r else None), n_with_prior=len(r), level=lv,
                far_from_prior=(None if chi2 is None else bool(chi2 > lv)),
                definition="prior_chi2 = sum over the corrections of (amplitude / prior sigma)^2; far_from_prior = "
                           "prior_chi2 > level",
                note="diagnostic flag only: it steers nothing and is not an acceptance criterion; the level is "
                     "provisional")


def correction_core_effect(lag, asm, asm0, cfg, prior_sigmas, how):
    """What the current corrections do to the core of one result (a RECORD; nothing is changed or rejected).

    ``asm`` is the result's assembly (with its corrections) and ``asm0`` the assembly of the same state with the
    correction amplitudes set to zero, both on the geometry ``lag`` (no new equilibrium solve: the geometry is held);
    ``how`` says how ``asm0`` was made.  Recorded: each correction's amplitude (fraction of Ip), its prior sigma and
    their ratio; the change of the current inside rho_tor,norm = :data:`CORRECTION_CORE_RHO` (as a fraction of Ip
    and of the uncorrected value); the change of the axis current density -- ``<J.B>`` of the innermost cell of the
    diffusion state and the solver input ``<j_phi>`` at psi_N = 0, as fractions of their uncorrected values; the
    change of the model q (diffusion q on the held geometry) at the axis face and at rho_tor,norm =
    :data:`CORRECTION_Q_RHO`.  ``flags`` lists, in plain words, every amplitude above its prior sigma and an axis
    ``<J.B>`` change above :data:`CORRECTION_AXIS_REPORT_LEVEL` of its uncorrected value -- a REPORTING level, not an
    acceptance criterion.  ``prior_flag`` (:func:`correction_prior_record`, level ``cfg.corr_prior_flag_level``)
    records the amplitudes' prior chi^2 and a diagnostic flag; it is kept apart from ``flags`` and steers nothing."""
    amps = [float(a) for a in full_params(asm["params"])["a_corr"]]
    rc = CORRECTION_CORE_RHO
    ip = float(asm["ip"])
    i1, i0 = _enclosed_current(lag, asm, rc), _enclosed_current(lag, asm0, rc)
    jb1, jb0 = (float(np.asarray(a["profiles_rho"]["jdotb"], float)[0]) for a in (asm, asm0))
    jp1, jp0 = (float(np.asarray(a.get("jphi_assembled", a["jphi"]), float)[0]) for a in (asm, asm0))
    q1, q0 = (np.asarray(a["q_model"]["q"], float) for a in (asm, asm0))
    r1, r0 = (np.asarray(a["q_model"]["rho"], float) for a in (asm, asm0))
    qr1, qr0 = float(np.interp(CORRECTION_Q_RHO, r1, q1)), float(np.interp(CORRECTION_Q_RHO, r0, q0))
    corr = []
    flags = []
    for c, a, s in zip(cfg.corr_centers_rho, amps, prior_sigmas):
        ratio = (abs(a) / float(s)) if (s is not None and float(s) > 0) else None
        corr.append(dict(center_rho=float(c), amplitude_fraction_of_ip=a,
                         prior_sigma=None if s is None else float(s), ratio_to_prior_sigma=ratio))
        if ratio is not None and ratio > 1.0:
            flags.append(f"correction at rho {c:g}: amplitude {a:+.4f} of Ip is {ratio:.2f} prior sigmas")
    d_axis = (jb1 - jb0) / jb0 if jb0 != 0.0 else float("nan")
    if not abs(d_axis) <= CORRECTION_AXIS_REPORT_LEVEL:
        flags.append(f"the corrections change the axis <J.B> by {100 * d_axis:+.1f} % (reporting level "
                     f"{100 * CORRECTION_AXIS_REPORT_LEVEL:g} %)")
    return dict(computed=True, how=how, basis=dict(corr_return=cfg.corr_return,
                                                   corr_return_width_ratio=float(cfg.corr_return_width_ratio),
                                                   corr_width_rho=float(cfg.corr_width_rho)),
                corrections=corr, ip_A=ip,
                core_rho=rc, current_inside_core_A=dict(corrected=i1, uncorrected=i0),
                d_current_inside_core_over_ip=(i1 - i0) / ip,
                d_current_inside_core_over_uncorrected=((i1 - i0) / i0 if i0 != 0.0 else float("nan")),
                axis_jdotb=dict(corrected=jb1, uncorrected=jb0, rho=float(np.asarray(asm["profiles_rho"]["rho"])[0])),
                d_axis_jdotb_rel=d_axis,
                axis_jphi=dict(corrected=jp1, uncorrected=jp0),
                d_axis_jphi_rel=((jp1 - jp0) / jp0 if jp0 != 0.0 else float("nan")),
                q_axis_model=dict(corrected=float(q1[0]), uncorrected=float(q0[0])), d_q_axis_model=float(q1[0] - q0[0]),
                q_rho=CORRECTION_Q_RHO, q_at_rho=dict(corrected=qr1, uncorrected=qr0), d_q_at_rho=qr1 - qr0,
                reporting_level_axis=CORRECTION_AXIS_REPORT_LEVEL, flags=flags, flagged=bool(flags),
                prior_flag=correction_prior_record(amps, prior_sigmas, cfg.corr_prior_flag_level),
                note="recording only: the reporting level is not an acceptance criterion")


def steady_correction_effect(lag, asm, kin, src, cfg, prior_sigmas):
    """:func:`correction_core_effect` of a single-slice result (corrections in the steady state): the current model
    re-evaluated on the result's geometry with the amplitudes set to zero (the core treatment the result used: the
    q-floor state or the steady state).  A re-evaluation that fails is recorded with its reason."""
    how = ("steady re-evaluation: the current model (the core treatment the fit used: the q-floor state or the "
           "plain steady state) re-evaluated on the fitted equilibrium's geometry with the "
           "correction amplitudes set to zero; no new equilibrium solve")
    p = full_params(asm["params"])
    if not any(a != 0.0 for a in p["a_corr"]):
        return correction_core_effect(lag, asm, asm, cfg, prior_sigmas, how + " (all amplitudes are zero)")
    try:
        asm0 = assemble(lag, kin, src, zero_corrections(p), cfg, asm["ip"])
    except (ModelFailure, ValueError, RuntimeError) as exc:
        return dict(computed=False, how=how, reason=f"{type(exc).__name__}: {exc}"[:300],
                    amplitudes=list(p["a_corr"]), prior_sigmas=list(prior_sigmas),
                    prior_flag=correction_prior_record(p["a_corr"], prior_sigmas, cfg.corr_prior_flag_level))
    return correction_core_effect(lag, asm, asm0, cfg, prior_sigmas, how)


# ============================================================== pass-consistency loop
@dataclass
class ConsistentResult:
    converged: bool
    status: str
    passes: int
    assembly: Optional[Dict[str, Any]]
    lag: Optional[Dict[str, Any]]
    solve: Any
    record: Dict[str, Any]
    wall_s: float
    #: the geometry evaluated on the converged state by the final (consistency-test) pass, with the kinetic inputs and
    #: settings it was evaluated with (:func:`final_geometry_of`); None unless converged.  Not part of any record.
    final_geometry: Optional[Dict[str, Any]] = None


def _settings_values(cfg):
    """The values of the current-model settings as bytes (exact comparison, arrays included)."""
    return pickle.dumps(cfg.as_dict(), protocol=4)


def final_geometry_of(res, snap):
    """The geometry hand-off of a converged consistent solve ``res`` for ``snap``, a snapshot of the solver's state
    taken after ``res`` returned (with nothing in between that changes the equilibrium other than restoring a copy of
    it), to be passed as ``start_geometry`` to a :func:`consistent_solve` that starts from exactly ``snap``; None when
    ``res`` holds no final geometry (:func:`consistent_solve`, "Geometry hand-off")."""
    g = getattr(res, "final_geometry", None)
    if g is None or snap is None:
        return None
    return dict(g, snap=snap)


def _handed_geometry(start, start_geometry, kin, cfg):
    """The geometry to use for pass 0 instead of evaluating it, or None (evaluate).  Only with the memo of pure
    evaluations on, only for the very snapshot object it was paired with, the same kinetic-input object and the same
    settings object with unchanged values; always a deep copy (a pass never shares objects with another)."""
    g = start_geometry
    if g is None or start is None or not _dif._SPEED_MEMO["on"]:
        return None
    if g.get("snap") is not start or g.get("kin") is not kin or g.get("cfg") is not cfg:
        return None
    if g.get("cfg_values") != _settings_values(cfg):
        return None
    if (g["lag"].get("physics_grid") or {}).get("hold", {}).get("n_differ", 0) != 0:
        # its physics grid kept a held decision the rule would not take on this state: evaluating afresh decides
        # differently, so the hand-off would not be the same geometry (coordinates module docstring, "Held merge
        # decision")
        return None
    return copy.deepcopy(g["lag"])


def _state_change(a, b):
    try:
        ax = float(np.hypot(a["R_axis"] - b["R_axis"], a["Z_axis"] - b["Z_axis"]))
        rel = {k: abs(a[k] - b[k]) / max(abs(b[k]), 1e-300) for k in ("l_i", "q_0", "Ip")}
    except (KeyError, TypeError):
        return np.inf, {"missing": True}
    return ax, rel


def q_check(lag, asm, stats, cfg):
    """q consistency of the solved equilibrium (``lag``: its traced q on the physics grid) against the
    model q of the assembly that produced it (:func:`.coordinates.q_consistency`).  The two sides'
    extrapolated axis values are always computed and recorded (``axis``), but they enter the pass/fail
    verdict only with ``QCheckSettings(test_axis=True)`` (the default); ``test_axis=False`` tests the
    interior only, and ``axis["tested"]`` says which.  ``q_eq_traced_innermost`` (the equilibrium's traced q at
    psi_N = :data:`Q_AXIS_PSIN`), ``q_model_innermost_face`` (the model's q on its innermost face) and their relative
    difference ``innermost_rel`` are raw near-axis values, kept as diagnostics only: neither is an axis estimate the
    test uses (those are ``axis["q0_eq"]`` and ``axis["q0_model"]``)."""
    ph = lag["phys"]
    out = q_consistency(ph["rho"], ph["q"], asm["q_model"]["rho"], asm["q_model"]["q"], cfg.q_check)
    out["q_eq_traced_innermost"] = ph.get("q_axis", np.nan)
    out["q_model_innermost_face"] = float(np.asarray(asm["q_model"]["q"])[0])
    out["innermost_rel"] = abs(out["q_eq_traced_innermost"] - out["q_model_innermost_face"]) / \
        out["q_model_innermost_face"]
    return out


def _knot_input(asm, x_in_cmp):
    """TokaMaker input on the knots for a (possibly Anderson-mixed) comparison-grid profile: the
    assembled knot values plus the mixing correction interpolated in rho."""
    d = np.asarray(x_in_cmp, float) - asm["jphi_cmp"]
    if not np.any(d):
        return asm["jphi"]
    return asm["jphi"] + PchipInterpolator(asm["rho_cmp"], d)(np.clip(asm["rho_knots"], 0.0, 1.0))


def consistent_solve(fm, kin, src, params, cfg, ip=None, start=None, label="consistent",
                     initial_profiles=None, start_geometry=None):
    """Iterate model evaluation and forward solve to full consistency (module docstring).

    ``fm`` is a :class:`.forward.ForwardModel`; ``start`` an optional snapshot (or psi array) to
    start from (default: the solver's current state).
    The kinetic inputs are taken at the temperature factor of ``params`` (:func:`kinetics_at`).
    ``initial_profiles`` = ``(x, jphi, p)``: for the FIRST solve of a case, whose starting psi is
    only an initial guess (no solved equilibrium to evaluate the model on yet), one forward solve
    with these profiles (e.g. the reference equilibrium's <j_phi> and the kinetic pressure) is made
    before the loop ("pass -1"; recorded); it is a starting state, not part of the answer.

    Geometry hand-off (no value changes; with the memo of pure evaluations on, :mod:`.speed`): a converged result
    holds the geometry its final pass evaluated on the converged state (``final_geometry``), which the loop otherwise
    discards.  ``start_geometry`` (:func:`final_geometry_of`: that geometry paired with a snapshot of the converged
    state) is used for pass 0 -- a deep copy, instead of evaluating the same geometry again -- only when ``start`` is
    that very snapshot object, the kinetic inputs at ``params`` are the same object it was evaluated with (the
    ``s_temp`` = 1 path), ``cfg`` is the same settings object with unchanged values and no ``initial_profiles`` are
    given; otherwise pass 0 evaluates as always.  Restoring a snapshot gives the solver a copy of the equilibrium the
    geometry was evaluated on, so the evaluation would repeat the same arithmetic on the same state.
    Failures (a model failure, a solve that does not converge or verify, no consistency within
    ``max_passes``, or a q-consistency failure once the profiles have converged) are returned with
    ``converged=False`` and the reason; the solver is then left in its last state (the caller
    restores a snapshot).  A setting the model cannot run without (``cfg.r0`` not given) raises ``ValueError`` before
    any solve.

    Held merge decision (:class:`.coordinates.MergeHold`; coordinates module docstring): one consistent solve is one
    call of this function, from its pass 0 (or the starting solve with ``initial_profiles``) to its return, whatever
    the outcome.  The call makes one hold; the first source-point merge of the physics grid and of the knots in the
    call decides which rule points are removed, every later pass of the call keeps that decision, and the hold is
    closed when the call returns (the returned ``lag`` keeps it, closed: a solve lagged on it builds the same knots).
    The next call decides afresh.  A geometry handed to pass 0 carries its own merge, the rule's on that state (a
    geometry whose merge differs from the rule's is not handed), and that merge is this call's decision.  The record
    gives the merge of each pass (``passes[k]["merge_hold"]``) and the counts of the call (``merge_hold``), with
    source points only."""
    if cfg.r0 is None:
        raise ValueError("CurrentModelSettings.r0 (the reference major radius, device data) must be given before a "
                         "consistent solve")
    hold = MergeHold()
    try:
        res = _consistent_solve(fm, kin, src, params, cfg, ip, start, label, initial_profiles, start_geometry, hold)
    finally:
        hold.close()
    if hold.stats:
        res.record["merge_hold"] = hold.summary()
    return res


def _pass_merge_record(lag, asm):
    """The merge of one pass under the hold (physics grid and knots; nothing without source points)."""
    out = {}
    g = (lag or {}).get("physics_grid")
    if isinstance(g, dict) and "hold" in g:
        out["physics_grid"] = dict(g["hold"])
    s = ((asm or {}).get("knots") or {}).get("source_points")
    if isinstance(s, dict) and "hold" in s:
        out["knots"] = dict(s["hold"])
    return out


def _consistent_solve(fm, kin, src, params, cfg, ip, start, label, initial_profiles, start_geometry, hold):
    """:func:`consistent_solve` under the merge hold ``hold``."""
    kin = kinetics_at(kin, params)
    t0 = time.perf_counter()
    ipv = ip_target(fm.ip_measured if ip is None else ip, params)
    if start is not None:
        if isinstance(start, np.ndarray):
            fm.set_psi(start)
        else:
            fm.restore(start)
    passes = []
    prev_j = prev_stats = None
    last_probe_change = None
    asm = lag = res = None
    used = None
    if initial_profiles is not None:
        x0, j0, p0 = (np.asarray(v, float) for v in initial_profiles)
        r0 = fm.solve((x0, j0), (x0, p0), ipv, init="keep", label=f"{label}:initial")
        passes.append(dict(k=-1, initial_profiles=True, solve_status=r0.status,
                           its=r0.record["attempts"][-1].get("its"), solve_wall_s=r0.wall_s))
        if not r0.converged:
            return ConsistentResult(False, "initial_solve_failed", 0, None, None, r0,
                                    dict(passes=passes, reason=r0.status), round(time.perf_counter() - t0, 3))
        try:
            fm.update_probe_correction()
        except RuntimeError as exc:
            return ConsistentResult(False, "probe_correction_failed", 0, None, None, r0,
                                    dict(passes=passes, reason=str(exc)), round(time.perf_counter() - t0, 3))
    if cfg.pass_acceleration not in ("anderson", "none"):
        raise ValueError("pass_acceleration must be 'anderson' or 'none'")
    hx, hf = [], []          # Anderson histories: inputs and residuals G(x) - x on the comparison grid
    x_prev = None
    prev_mixed = False       # whether the input of the previous pass was an Anderson mixture
    qrec = None
    # robustness option (module docstring; off by default): the under-relaxation factor in effect (None = none)
    beta = None if getattr(cfg, "pass_relaxation", None) is None else float(cfg.pass_relaxation)
    last_f = None            # the previous pass residual (for residual_cos)

    def _opts():
        """The loop record of the robustness option (nothing when it is off)."""
        if beta is None:
            return {}
        return dict(robustness=dict(pass_relaxation=beta, pass_relaxation_note=PASS_RELAXATION_NOTE))
    t_h = time.perf_counter()
    handed = None if initial_profiles is not None else _handed_geometry(start, start_geometry, kin, cfg)
    if handed is not None:
        handed["wall_s"] = round(time.perf_counter() - t_h, 4)      # the copy's time (a timing only)
    for k in range(int(cfg.max_passes)):
        try:
            if k == 0 and handed is not None:
                lag_k = handed
                if "merge_hold" in lag_k:
                    # the handed merge (the rule's on this state) is this solve's decision; its knots merge under
                    # this solve's hold
                    lag_k["merge_hold"] = hold
                    g = lag_k["physics_grid"]["hold"]
                    hold.seed("physics_grid", lag_k["merge_removed_rule_index"], g["n_rule_points_removed"])
                    lag_k["physics_grid"]["hold"] = dict(state="decided",
                                                         n_rule_points_removed=g["n_rule_points_removed"],
                                                         n_differ=0, n_guard_removed=0)
            else:
                lag_k = evaluate_geometry(fm.gs, kin, cfg, hold=hold)
            asm_k = assemble(lag_k, kin, src, params, cfg, ipv)
        except (ModelFailure, ValueError, RuntimeError) as exc:
            return ConsistentResult(False, "model_failure", k, asm, lag, res,
                                    dict(passes=passes, reason=f"{type(exc).__name__}: {exc}", q_check=qrec, **_opts()),
                                    round(time.perf_counter() - t0, 3))
        rec = dict(k=k, geometry_wall_s=lag_k["wall_s"], assembly_wall_s=asm_k["wall_s"],
                   fractions=asm_k["fractions"], sawtooth_active=asm_k["sawtooth"].get("active"),
                   n_knots=asm_k["knots"].get("n"))
        mh = _pass_merge_record(lag_k, asm_k)
        if mh:
            rec["merge_hold"] = mh
        if "placement" in lag_k and lag is not None and "placement" in lag:
            # minor-radius placement (opt-in): the label change from the previous pass's map; a record only
            rec["placement_label_change"] = placement_label_change(lag["placement"], lag_k["placement"])
        if asm is not None and res is not None:
            qrec = q_check(lag_k, asm, res.stats, cfg)
            rec.update(q_max_rel=qrec.get("max_rel"), q_passed=qrec.get("passed"))
        if prev_j is not None:
            dj = float(np.max(np.abs(asm_k["jphi_cmp"] - prev_j)) / np.max(np.abs(asm_k["jphi_cmp"])))
            ax, rel = _state_change(res.stats, prev_stats) if prev_stats is not None else (np.inf, {})
            rec.update(dj=dj, d_axis_m=ax, d_rel=rel, d_probe_sigma=last_probe_change)
            ok_state = prev_stats is not None and ax < cfg.state_axis_m and all(v < cfg.state_rel for v in rel.values())
            ok_probe = last_probe_change is None or last_probe_change < cfg.probe_tol_sigma
            if dj < cfg.pass_tol and ok_state and ok_probe:
                passes.append(rec)
                crit = dict(pass_tol=cfg.pass_tol, probe_tol_sigma=cfg.probe_tol_sigma, axis_m=cfg.state_axis_m,
                            rel=cfg.state_rel,
                            q_check=cfg.q_check.as_dict(), comparison_grid=f"{cfg.n_cmp} points uniform in rho_tor")
                q_ok = bool(qrec and qrec.get("passed"))
                if cfg.q_check.required and not q_ok:
                    return ConsistentResult(False, "q_inconsistent", k, used, lag, res,
                                            dict(passes=passes, criterion=crit, q_check=qrec, **_opts(),
                                                 reason=f"profiles consistent but q check failed: "
                                                        f"{(qrec or {}).get('max_rel', (qrec or {}).get('reason'))}"),
                                            round(time.perf_counter() - t0, 3))
                fin_geo = dict(lag=lag_k, kin=kin, cfg=cfg, cfg_values=_settings_values(cfg))
                return ConsistentResult(True, "consistent", k, used, lag, res,
                                        dict(passes=passes, criterion=crit, q_check=qrec,
                                             assembly_on_final_state=dict(dj=dj), **_opts()),
                                        round(time.perf_counter() - t0, 3), final_geometry=fin_geo)
        prev_stats = None if res is None else res.stats
        x_in, mixed = asm_k["jphi_cmp"], False
        relaxed = False          # robustness options: the input is an under-relaxed (damped) step
        if x_prev is not None:
            f_k = asm_k["jphi_cmp"] - x_prev
            if last_f is not None:
                nrm = float(np.linalg.norm(f_k) * np.linalg.norm(last_f))
                rec["residual_cos"] = float(f_k @ last_f) / nrm if nrm > 0 else None
            last_f = f_k
            hx.append(x_prev)
            hf.append(f_k)
            del hx[:-(cfg.anderson_depth + 1)], hf[:-(cfg.anderson_depth + 1)]
            if (cfg.pass_acceleration == "anderson" and prev_mixed and len(hf) >= 2
                    and np.max(np.abs(hf[-1])) > np.max(np.abs(hf[-2]))):
                # safeguard: the Anderson-mixed input of the previous pass made the residual grow -> restart the
                # history; this pass takes the plain input
                del hx[:-1], hf[:-1]
                rec["anderson_restart"] = True
            if cfg.pass_acceleration == "anderson" and len(hf) >= 2:
                dF = np.column_stack([hf[i + 1] - hf[i] for i in range(len(hf) - 1)])
                dX = np.column_stack([hx[i + 1] - hx[i] for i in range(len(hx) - 1)])
                gam = np.linalg.lstsq(dF, hf[-1], rcond=None)[0]
                if beta is None:
                    cand = hx[-1] + hf[-1] - (dX + dF) @ gam
                else:
                    cand = hx[-1] + beta * hf[-1] - (dX + beta * dF) @ gam
                if np.all(np.isfinite(cand)):
                    x_in, mixed = cand, True
            if beta is not None and not mixed:
                x_in, relaxed = x_prev + beta * hf[-1], True
            if beta is not None:
                rec["relaxation"] = beta
        moved = mixed or relaxed     # the input is not the assembled profile
        snap_k = fm.snapshot() if moved else None
        jk = _knot_input(asm_k, x_in) if moved else asm_k["jphi"]
        res = fm.solve((asm_k["x"], jk), (asm_k["x"], asm_k["p"]), ipv, init="keep", label=f"{label}:pass{k}")
        if moved and not res.converged:
            rec["anderson_fallback" if mixed else "relaxation_fallback"] = res.status
            fm.restore(snap_k)
            x_in, mixed, relaxed, moved = asm_k["jphi_cmp"], False, False, False
            jk = asm_k["jphi"]
            hx.clear()
            hf.clear()
            res = fm.solve((asm_k["x"], jk), (asm_k["x"], asm_k["p"]), ipv, init="keep",
                           label=f"{label}:pass{k}:plain")
        rec.update(solve_status=res.status, its=res.record["attempts"][-1].get("its"), solve_wall_s=res.wall_s,
                   anderson_mixed=mixed)
        if relaxed:
            rec["relaxed_plain_step"] = True
        passes.append(rec)
        if not res.converged:
            return ConsistentResult(False, "solve_failed", k, asm_k, lag_k, res,
                                    dict(passes=passes, reason=res.status, q_check=qrec, **_opts()),
                                    round(time.perf_counter() - t0, 3))
        try:
            last_probe_change = fm.update_probe_correction()
        except RuntimeError as exc:
            return ConsistentResult(False, "probe_correction_failed", k, asm_k, lag_k, res,
                                    dict(passes=passes, reason=str(exc), **_opts()), round(time.perf_counter() - t0, 3))
        prev_j = x_in
        x_prev = x_in
        prev_mixed = mixed
        used = dict(asm_k, jphi=jk, jphi_assembled=asm_k["jphi"], jphi_cmp_used=x_in) if moved else asm_k
        lag, asm = lag_k, asm_k
    return ConsistentResult(False, "max_passes", int(cfg.max_passes), used, lag, res,
                            dict(passes=passes, reason=f"not consistent within {cfg.max_passes} passes", q_check=qrec,
                                 **_opts()),
                            round(time.perf_counter() - t0, 3))


def lagged_solve(fm, lag, kin, src, params, cfg, ip=None, start=None, label="column"):
    """One forward solve with the geometry-dependent inputs lagged from ``lag``.  Returns
    ``(SolveResult or None, assembly or None, reason)``.  The kinetic inputs are taken at the temperature factor of
    ``params`` (:func:`kinetics_at`): the pressure follows it, the lagged conductivity and bootstrap do not."""
    kin = kinetics_at(kin, params)
    ipv = ip_target(fm.ip_measured if ip is None else ip, params)
    if start is not None:
        fm.restore(start)
    try:
        asm = assemble(lag, kin, src, params, cfg, ipv)
    except (ModelFailure, ValueError, RuntimeError) as exc:
        return None, None, f"{type(exc).__name__}: {exc}"
    res = fm.solve((asm["x"], asm["jphi"]), (asm["x"], asm["p"]), ipv, init="keep", label=label)
    return res, asm, res.status
