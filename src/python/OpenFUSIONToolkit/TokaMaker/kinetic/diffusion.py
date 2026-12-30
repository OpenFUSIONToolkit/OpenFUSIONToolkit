#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! 1-D flux-surface-averaged poloidal-flux (current) diffusion of the current model

Formulation
-----------
Field ``B = grad(phi) x grad(psi) + F grad(phi)`` with ``psi`` the poloidal flux
per radian [Wb/rad] (Lyons eq. 1).  In flux coordinates that keep the
toroidal flux Phi fixed, Faraday's law and a parallel Ohm's law
``E + u x B = eta_par (J - J_NI)`` give (Lyons eqs. 5, 23, 25; Jardin 2010,
surface-averaged poloidal-flux equation)

.. code-block:: text

    dpsi/dt |_Phi = <B . R> / <B . grad phi> = eta_par (<J.B> - <J_NI.B>) / (F <1/R^2>)    (1)
    V_loop(rho)   = 2 pi dpsi/dt |_Phi                                                      (2)

Ampere's law averaged over a surface (Lyons eq. 28 with ``Phi' iota / 2pi =
dpsi/drho``) gives, with ``V' = dV/drho`` and ``g2 = <|grad rho|^2/R^2>``,

.. code-block:: text

    I(rho)  = V' g2 psi' / (2 pi mu0)                 enclosed toroidal current          (3)
    <J.B>   = (2 pi F^2 / V') d/drho ( I / F )                                           (4)
    <J_phi/R> = (2 pi / V') dI/drho                                                       (5)

Substituting (3)-(4) in (1) gives the conservative diffusion equation, on
``rho = rho_tor_norm`` (``' = d/drho``), whose steady state is solved here:

.. code-block:: text

    a dpsi/dt|_Phi = d/drho ( k psi' ) - S                                               (6)
    a = V' <1/R^2> sigma_par / (2 pi F),   k = V' g2 / (2 pi mu0 F) = I / (F psi'),
    S = V' <J_NI.B> / (2 pi F^2)

``k psi' = I/F`` is the flux of (6), so the Ip boundary condition is a flux
(Neumann) condition and the total current is conserved by construction.

Boundary conditions: ``k psi' = 0`` on axis (``I(0) = 0``; also ``V'(0) = 0``);
``I(1) = Ip`` at ``rho = 1``.

Domain edge and the lumped outer layer
--------------------------------------
On a diverted boundary the domain ends at a closed surface ``psi_N = c``
inside the last closed surface (default 0.995; see
:func:`.geometry.choose_psi_n_edge`), and ``rho = 1`` is that cutoff.  The
layer ``c < psi_N < 1`` is a lumped element with uniform parallel electric
field, i.e. ``dpsi/dt|_Phi`` uniform across it (quasi-static layer).
Integrating (6) across the layer gives exactly

.. code-block:: text

    I_lcfs/F_lcfs - I(c)/F(c) = A_layer dpsi/dt|_Phi + B_layer                         (8)
    A_layer = int a drho = int sigma <1/R^2> / (2 pi F) dV,  B_layer = int <J_NI.B> / (2 pi F^2) dV

(volume integrals over the layer; :class:`OuterLayer`).  Coupling:

* Ip is the total current at the last closed surface; the layer shares the
  last cell's ``dpsi/dt|_Phi`` and the flux through the cutoff face follows
  from (8) with that rate.

In steady state this is exact (uniform ``dpsi/dt`` everywhere).  Outputs report
the layer current and name the surface of every edge quantity
(``profiles()['surfaces']``).  ``outer_layer="none"`` keeps the previous
behavior explicitly (boundary condition applied at the domain edge).

Steady state ("fully relaxed"): ``dpsi/dt|_Phi = V/2pi`` uniform in rho.  Then
(6) integrates to ``I/F = int_0^rho (a V/2pi + S) drho'``; ``V`` follows from
``I(1) = Ip``.

Sign convention ("positive frame"): ``F > 0`` and positive ``Ip`` gives
``psi' > 0``, ``q > 0`` and positive co-current ``<J.B>``.  All current inputs
(``<J_NI.B>``) are signed relative to the plasma current, and ``V_loop > 0``
drives co-current.  A discharge with Ip anti-parallel to B_phi maps onto
this frame by the parity symmetry of (1)-(6); reverse signs on output if a
COCOS-signed result is needed.

Units: SI, ``psi`` in Wb/rad, ``mu0 = 4 pi 1e-7``.

Discretization
--------------
Cell-centered conservative finite volumes on faces ``rho_f`` (uniform by
default, any strictly increasing set from 0 to 1, at least 3 cells): the
unknowns are cell values ``psi_c``.  Face fluxes are
``k_f (psi_{c+1} - psi_c)/(rho_{c+1} - rho_c)``; cell integrals of ``a`` and
``S`` use the midpoint rule.  Second order in space, including the axis (the
cylindrical singularity is handled by ``k(0) = 0``).  At ``rho = 1`` the
gradient is the second-order one-sided formula through ``psi_b`` and the two
outer cell values (``(8, -9, 1)/(3h)`` on uniform cells), so ``psi_b`` is
second order as well.  Inputs given as tables (profiles in rho) are
interpolated inside the table only: a request outside the tabulated range
raises unless ``extrapolate=True`` was asked for explicitly
(:func:`as_profile_function`, :func:`as_time_function`).

Resistivity hook: ``resistivity_modifier(t, rho, eta, state) -> eta`` modifies the resistivity of the cells (the
resistive q floor of :mod:`.sawtooth` uses it); the outer layer is not touched.

Design choices (documented defaults)
------------------------------------
* Steady state by direct quadrature of the integrated equation (above).
* The Ip condition is a flux condition ``I/F`` at the last face (``Ip/F_lcfs`` with the outer
  layer).
* Conductivity tables are interpolated in log space (PCHIP).
* Tables are evaluated inside their range only; extrapolation must be asked for
  (``extrapolate=True``).
* Geometry from an equilibrium (:func:`.geometry.from_tokamaker`): samples uniform in
  ``sqrt(psi_N)`` from the axis pad to the domain edge (0.995 by the domain-edge rule), the outer
  layer from its own traced surfaces.

Credits
-------
Formulation after B. C. Lyons, "Neoclassical current diffusion solver"
(``equations_readme.pdf`` in QED.jl, General Atomics, Apache-2.0) and S. C.
Jardin, *Computational Methods in Plasma Physics* (CRC Press, 2010).  The
equations were re-derived independently and the code is written
independently; QED.jl is used only as a numerical benchmark.  The
conductivity model is in :mod:`.conductivity` (Sauter 1999, Redl 2021).

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

from collections import OrderedDict
from dataclasses import dataclass, field
from typing import Dict

import numpy as np
from scipy.interpolate import PchipInterpolator

from .geometry import MU0, FluxSurfaceGeometry, OuterLayerGeometry

# numpy's trapezoid-rule integrator: numpy.trapezoid (numpy 2) or numpy.trapz (numpy 1), the same function
_trapezoid = getattr(np, "trapezoid", None) or np.trapz

__all__ = [
    "CurrentState",
    "IpBoundary",
    "PositiveFrameError",
    "OuterLayer",
    "CurrentDiffusion",
    "as_profile_function",
    "as_time_function",
    "known_pure",
]

_RANGE_RTOL = 1e-12     # a table "covers" a request that lies outside it by no more than this fraction of its span
_BASE_CACHE_SIZE = 256   # coefficients kept per solver with the memo (set_speed_memo; a cache size: changes no number)
_PROFILE_MEMO_SIZE = 64   # evaluations kept per table profile function with the memo (a cache size)

#: Memo of pure evaluations (:func:`set_speed_memo`; off outside a speed scope, and the reconstruction's entry points
#: set it on by default with their in-process speed options).
_SPEED_MEMO = dict(on=False)


def set_speed_memo(on):
    """Switch the memo of pure evaluations on or off (process-wide; off outside a speed scope -- the reconstruction's
    entry points set it on by default with their in-process speed options); returns the previous value.

    With it on, a table profile function of :func:`as_profile_function` (conductivity, ``<J_NI.B>``) returns a copy
    of its earlier result for the same time and the same requested points instead of evaluating again.  These are
    evaluations of fixed functions of their arguments, so every value is the same with the memo on or off (the speed
    tier's tests and comparisons show it bit for bit); only repeated work is skipped -- the q-floor region search
    evaluates the same coefficients for every trial radius.  A solver's coefficients that do not depend on the conductivity
    are stored per (time, faces) only when its ``<J_NI.B>``, boundary and outer layer are known pure
    (:func:`known_pure`: constants and tables this module copied); a caller's callable among them may hold state,
    so for such a solver nothing is stored and every evaluation calls the inputs again (the memo of a table profile
    function applies to tables only for the same reason: a callable is used as is)."""
    prev = bool(_SPEED_MEMO["on"])
    _SPEED_MEMO["on"] = bool(on)
    return prev


def _pure(fn):
    """Mark ``fn`` as a function this module made from values it holds itself (a constant or a copied table), so a
    fixed function of its arguments; returns ``fn``."""
    fn._kinetic_pure = True
    return fn


def known_pure(obj):
    """True when ``obj`` is an input this module can know to be a fixed function of time (and radius): ``None``, a
    function made by :func:`as_profile_function` / :func:`as_time_function` from a constant or a table (copied when
    it was made), an :class:`IpBoundary` of such a function, or an :class:`OuterLayer`
    whose every input is such a function.  A caller's callable is not known to be pure (it may hold state), so it is
    False for it and for the objects built on it.  The coefficient memo of :class:`CurrentDiffusion` applies only
    when its ``<J_NI.B>``, boundary and outer layer are all known pure (:meth:`CurrentDiffusion.coefficients`)."""
    if obj is None:
        return True
    if isinstance(obj, IpBoundary):
        return known_pure(getattr(obj, "_f", object()))
    if isinstance(obj, OuterLayer):
        return all(known_pure(getattr(obj, n, object())) for n in ("_A", "_B", "_sigma", "_jni"))
    return bool(getattr(obj, "_kinetic_pure", False))


def _memo_key(t, rho):
    r = np.asarray(rho)
    return (float(t), r.dtype.str, r.shape, r.tobytes())


def _memoized(fn):
    """``fn(t, rho)`` with the memo (:func:`set_speed_memo`): a hit returns a copy of the stored result; a call
    that raises stores nothing."""
    store = OrderedDict()

    def g(t, rho):
        if not _SPEED_MEMO["on"]:
            return fn(t, rho)
        key = _memo_key(t, rho)
        hit = store.get(key)
        if hit is not None:
            store.move_to_end(key)
            return hit.copy()
        out = fn(t, rho)
        if isinstance(out, np.ndarray):
            store[key] = out.copy()
            while len(store) > _PROFILE_MEMO_SIZE:
                store.popitem(last=False)
        return out

    return _pure(g)


class PositiveFrameError(ValueError):
    """An input or state is not in the positive frame of the module docstring (Ip > 0, psi' > 0, Phi_b > 0)."""


def _check_inside(x, lo, hi, what):
    x = np.asarray(x, dtype=float)
    if x.size == 0:
        return
    tol = _RANGE_RTOL * max(hi - lo, abs(hi), abs(lo), 1.0)
    xmin, xmax = float(np.min(x)), float(np.max(x))
    if xmin < lo - tol or xmax > hi + tol:
        raise ValueError(f"{what}: requested [{xmin:.6g}, {xmax:.6g}] lies outside the tabulated range "
                         f"[{lo:.6g}, {hi:.6g}]; extend the table or pass extrapolate=True explicitly")


# ====================================================================== inputs
def as_time_function(spec, extrapolate=False, name="time table"):
    """Scalar time function from a constant, a callable ``f(t)`` or ``(times, values)`` (linear).

    A table is evaluated only inside ``[times[0], times[-1]]``: outside it a ``ValueError`` is raised, unless
    ``extrapolate=True`` is passed, which holds the end values (the previous, silent behavior).  The table arrays are
    copied when the function is made (a later in-place change of the caller's arrays changes no value).
    """
    if callable(spec):
        return spec                                       # a caller's callable: not known pure (known_pure)
    if np.isscalar(spec):
        v = float(spec)
        return _pure(lambda t: v)
    times, values = spec
    # copies: the function holds its own table, so a later in-place change of the caller's arrays reaches no result
    times = np.array(times, dtype=float)
    values = np.array(values, dtype=float)
    if np.any(np.diff(times) <= 0):
        raise ValueError("times must increase strictly")
    if extrapolate:
        return _pure(lambda t: float(np.interp(t, times, values)))
    t0, t1 = float(times[0]), float(times[-1])

    def f(t):
        _check_inside(t, t0, t1, name)
        return float(np.interp(t, times, values))

    return _pure(f)


def as_profile_function(spec, log=False, extrapolate=False, name="profile table"):
    """Radial profile ``f(t, rho)`` from several input forms.

    * ``None`` -> zero; a scalar -> constant;
    * a callable ``f(t, rho)`` -> used as is;
    * ``(rho, values)`` -> PCHIP in rho, constant in time.

    ``log=True`` interpolates ``log(values)`` (for conductivity, which varies
    by orders of magnitude near the edge), as QED.jl does for resistivity.

    Tables are evaluated only inside their rho range: a request outside it
    raises ``ValueError``.  ``extrapolate=True`` asks for PCHIP extrapolation in
    rho explicitly (in log space for ``log=True``).

    The table arrays are copied when the function is made: a later in-place
    change of the caller's arrays changes no value of the function (with the
    memo of :func:`set_speed_memo` on or off).
    """
    if spec is None:
        return _pure(lambda t, rho: np.zeros_like(np.asarray(rho, dtype=float)))
    if callable(spec):
        return spec                                       # a caller's callable: not known pure (known_pure)
    if np.isscalar(spec):
        v = float(spec)
        return _pure(lambda t, rho: np.full_like(np.asarray(rho, dtype=float), v))
    fwd = np.log if log else (lambda x: x)
    inv = np.exp if log else (lambda x: x)
    if len(spec) == 2:
        rho_in, vals = (np.array(x, dtype=float) for x in spec)
        p = PchipInterpolator(rho_in, fwd(vals), extrapolate=True)
        r0, r1 = float(rho_in[0]), float(rho_in[-1])

        def f2(t, rho):
            if not extrapolate:
                _check_inside(rho, r0, r1, name)
            return inv(p(rho))

        return _memoized(f2)
    raise ValueError("unrecognized profile specification")


@dataclass
class IpBoundary:
    """Total plasma current boundary condition I(rho = 1) = Ip(t) [A] (positive frame).

    A negative value raises :class:`PositiveFrameError` when it is evaluated (map the discharge onto the
    positive frame first, module docstring); zero is allowed (linear-response checks).  ``extrapolate=True``
    lets a ``(times, values)`` table hold its end values outside its range (otherwise refused).
    """

    ip: object
    extrapolate: bool = False

    def __post_init__(self):
        self._f = as_time_function(self.ip, self.extrapolate, "Ip(t) table")

    def __call__(self, t):
        v = self._f(t)
        if not v >= 0:
            raise PositiveFrameError(f"Ip({t!r}) = {v!r} < 0 (or not a number): the diffusion runs in the positive "
                                     "frame (Ip > 0); reverse the signs of Ip and psi before solving")
        return v


class OuterLayer:
    r"""Lumped uniform-E_par element for the layer ``psi_n_edge < psi_N < 1`` (equation (8)).

    Direct form: ``OuterLayer(psi_n_edge, fpol_lcfs, conductance, source)``
    with the layer integrals ``A_layer`` [A s / (Wb T m) = 1/(Ohm T m)] and
    ``B_layer`` [A/(T m)] as constants, callables ``f(t)`` or ``(times,
    values)``.  ``fpol_lcfs`` (``|F|`` at the last closed surface, where the
    outer flux ``Ip/F_lcfs`` applies) is a positive constant.  Full-plasma
    q95 / l_i(3) are then not available (no layer profile).

    Profile form: :meth:`from_profiles` with an
    :class:`.geometry.OuterLayerGeometry` and the layer's conductivity and
    ``<J_NI.B>`` on its psi_N samples.  The layer is not touched by
    ``resistivity_modifier`` (the q floor acts on the core).
    """

    def __init__(self, psi_n_edge, fpol_lcfs, conductance, source=0.0, extrapolate=False):
        self.psi_n_edge = float(psi_n_edge)
        if not 0.0 < self.psi_n_edge < 1.0:
            raise ValueError("psi_n_edge must lie in (0, 1)")
        self.fpol_lcfs = float(fpol_lcfs)
        if not (np.isfinite(self.fpol_lcfs) and self.fpol_lcfs > 0):
            raise ValueError("fpol_lcfs must be positive (|F| at the last closed surface)")
        self._A = as_time_function(conductance, extrapolate, "outer-layer conductance table")
        self._B = as_time_function(source, extrapolate, "outer-layer source table")
        self.geometry = None
        self._sigma = None
        self._jni = None

    @classmethod
    def from_profiles(cls, geometry, conductivity, j_ni=None, extrapolate=False):
        """Layer element from an :class:`.geometry.OuterLayerGeometry`.

        ``conductivity`` and ``j_ni`` are given on the layer's psi_N (any form
        of :func:`as_profile_function` with ``rho`` read as psi_N: a callable
        ``f(t, psi_n)``, ``(psi_n, values)``, ``(times, psi_n, values)`` or a
        constant; conductivity arrays interpolated in log space).
        """
        if not isinstance(geometry, OuterLayerGeometry):
            raise TypeError("geometry must be an OuterLayerGeometry")
        obj = cls(geometry.psi_n_edge, geometry.fpol_lcfs, 1.0, 0.0)
        obj.geometry = geometry
        obj._sigma = as_profile_function(conductivity, log=True, extrapolate=extrapolate,
                                         name="outer-layer conductivity table")
        obj._jni = as_profile_function(j_ni, extrapolate=extrapolate, name="outer-layer <J_NI.B> table")
        # made here from the layer's own profile functions (known_pure checks _sigma and _jni themselves)
        obj._A = _pure(lambda t: geometry.integral(geometry.conductance_density(obj._sigma(t, geometry.psi_n))))
        obj._B = _pure(lambda t: geometry.integral(geometry.source_density(obj._jni(t, geometry.psi_n))))
        return obj

    def integrals(self, t):
        """``(A_layer, B_layer)`` at time ``t``."""
        a, b = float(self._A(t)), float(self._B(t))
        if not (np.isfinite(a) and a > 0 and np.isfinite(b)):
            raise ValueError("outer-layer conductance must be positive and finite, source finite")
        return a, b

    def layer_profile(self, t, gam_c, rate):
        """Enclosed current I(psi_N) [A] in the layer for cutoff flux ``gam_c = I(c)/F(c)`` and
        ``dpsi/dt|_Phi = rate`` (uniform), at the layer samples (equation (8) integrated partially)."""
        g = self.geometry
        sig = np.asarray(self._sigma(t, g.psi_n), dtype=float)
        jni = np.asarray(self._jni(t, g.psi_n), dtype=float)
        gam = gam_c + rate * g.cumulative(g.conductance_density(sig)) + g.cumulative(g.source_density(jni))
        return g.fpol * gam


def _boundary_gradient_weights(rc):
    """Weights (w_b, w_1, w_2) of the second-order one-sided derivative at rho = 1.

    psi'(1) = w_b psi_b + w_1 psi_{n-1} + w_2 psi_{n-2}, from the parabola through
    (1, psi_b), (rc[-1], psi_{n-1}), (rc[-2], psi_{n-2}); with d1 = 1 - rc[-1], d2 = 1 - rc[-2]:
    w_b = (d1 + d2)/(d1 d2), w_1 = -d2/(d1 (d2 - d1)), w_2 = d1/(d2 (d2 - d1)).  Uniform cells of
    width h: (8, -9, 1)/(3h).
    """
    d1, d2 = 1.0 - rc[-1], 1.0 - rc[-2]
    return (d1 + d2) / (d1 * d2), -d2 / (d1 * (d2 - d1)), d1 / (d2 * (d2 - d1))


def _psi_boundary_from_flux(psi, rc, dpsi_b):
    """psi_b such that the one-sided derivative at rho = 1 equals ``dpsi_b``."""
    wb, w1, w2 = _boundary_gradient_weights(rc)
    return float((dpsi_b - w1 * psi[-1] - w2 * psi[-2]) / wb)


# ====================================================================== state
@dataclass
class CurrentState:
    """State of the diffusion: psi on a fixed rho_tor_norm finite-volume grid.

    ``rho_faces`` (n+1): cell faces, 0 ... 1.  ``psi`` (n): cell values of the
    poloidal flux per radian [Wb/rad] at the cell midpoints.  ``psi_boundary``:
    psi at rho = 1.  ``time`` [s].  Only differences of psi are physical.
    """

    rho_faces: np.ndarray
    psi: np.ndarray
    psi_boundary: float
    time: float = 0.0
    meta: Dict[str, object] = field(default_factory=dict)

    def __post_init__(self):
        self.rho_faces = np.array(self.rho_faces, dtype=float)
        self.psi = np.array(self.psi, dtype=float)
        f = self.rho_faces
        if abs(f[0]) > 1e-14 or abs(f[-1] - 1.0) > 1e-14 or np.any(np.diff(f) <= 0):
            raise ValueError("rho_faces must increase strictly from 0 to 1")
        if self.psi.size != f.size - 1:
            raise ValueError("psi must have one value per cell (len(rho_faces) - 1)")
        if not np.all(np.isfinite(self.psi)):
            raise ValueError("psi contains non-finite values")
        self.psi_boundary = float(self.psi_boundary)
        self.time = float(self.time)

    @property
    def rho_cells(self):
        return 0.5 * (self.rho_faces[1:] + self.rho_faces[:-1])

    def copy(self):
        return CurrentState(self.rho_faces.copy(), self.psi.copy(), self.psi_boundary, self.time, dict(self.meta))

    # -------------------------------------------------------------- constructors
    @staticmethod
    def uniform_faces(n_cells):
        return np.linspace(0.0, 1.0, int(n_cells) + 1)

    @classmethod
    def from_psi(cls, rho, psi, rho_faces, time=0.0):
        """Sample a psi(rho) profile [Wb/rad] (PCHIP) onto the cells and the boundary."""
        p = PchipInterpolator(np.asarray(rho, dtype=float), np.asarray(psi, dtype=float), extrapolate=True)
        rf = np.asarray(rho_faces, dtype=float)
        rc = 0.5 * (rf[1:] + rf[:-1])
        return cls(rf, p(rc), float(p(1.0)), time)

    @classmethod
    def from_q(cls, geometry, rho, q, rho_faces, psi_axis=0.0, time=0.0):
        r"""State from a safety-factor profile (positive frame).

        ``psi' = Phi_b rho / (pi q)`` (from ``q = dPhi/drho / (2 pi psi')`` and
        ``Phi = Phi_b rho^2``), integrated from ``psi(0) = psi_axis`` with the
        PCHIP antiderivative of ``rho / q``.
        """
        rho = np.asarray(rho, dtype=float)
        integrand = geometry.phi_b * rho / (np.pi * np.asarray(q, dtype=float))
        anti = PchipInterpolator(rho, integrand, extrapolate=True).antiderivative()
        rf = np.asarray(rho_faces, dtype=float)
        rc = 0.5 * (rf[1:] + rf[:-1])
        return cls(rf, psi_axis + anti(rc) - anti(0.0), psi_axis + float(anti(1.0) - anti(0.0)), time)


# ====================================================================== solver
@dataclass
class _Coeffs:
    t: float
    k_f: np.ndarray      # face conductance k = V' g2 / (2 pi mu0 F)            (n+1)
    F_f: np.ndarray      # F at faces                                         (n+1)
    m_c: np.ndarray      # cell mass  int a drho, a = V' <1/R^2> sigma /(2 pi F)  (n)
    s_c: np.ndarray      # cell source int V' <J_NI.B> /(2 pi F^2) drho          (n)
    sigma_c: np.ndarray
    jni_c: np.ndarray
    geo_c: Dict[str, np.ndarray]
    geo: FluxSurfaceGeometry
    bc_value: float
    layer_A: float = 0.0   # outer-layer conductance A_layer (eq. 8); 0 without a layer
    layer_B: float = 0.0   # outer-layer source B_layer
    F_lcfs: float = 0.0    # |F| where the boundary condition applies (last closed surface with a layer)


class CurrentDiffusion:
    r"""Solver for equation (6) of the module docstring.

    Parameters
    ----------
    geometry
        :class:`FluxSurfaceGeometry` (static: ``dphib_dt`` = 0).
    conductivity
        Parallel conductivity sigma_par(t, rho) [1/(Ohm m)] in any form
        accepted by :func:`as_profile_function` (arrays are interpolated in
        log space).  See :mod:`.conductivity` for Spitzer/Redl values.
    boundary
        :class:`IpBoundary`.
    j_ni
        ``<J_NI . B>`` (t, rho) [A T / m^2], signed relative to Ip
        (bootstrap + driven currents).  Default zero.  A callable here (or
        in the boundary or the outer layer) is called again at every
        evaluation, also with the memo of :func:`set_speed_memo` on: only
        constants and tables (copied when given) are known to be fixed
        functions of time (:func:`known_pure`).
    resistivity_modifier
        Optional ``(t, rho_cells, eta, state) -> eta`` (the q floor's hook;
        module docstring).
    extrapolate_inputs
        ``False`` (default): ``conductivity`` and ``j_ni`` tables are evaluated
        only inside their rho range, and a request outside raises.
        ``True``: PCHIP extrapolation (log space for conductivity),
        explicitly.  Recorded in
        :attr:`settings`.
    outer_layer
        :class:`OuterLayer` -- the lumped layer between the domain edge and the
        last closed surface; the boundary condition then applies at the
        last closed surface.  ``"none"`` -- explicitly the previous behavior:
        the boundary condition applies at the domain edge and nothing lies
        outside it.  ``None`` (default) -- allowed only when the geometry is
        not truncated (``geometry.meta['psi_n_edge']`` absent or 1); a
        geometry that ends inside the boundary raises ``ValueError`` rather
        than silently dropping the layer.
    """

    def __init__(self, geometry, conductivity, boundary, j_ni=None, resistivity_modifier=None, outer_layer=None,
                 extrapolate_inputs=False):
        if not isinstance(geometry, FluxSurfaceGeometry):
            raise TypeError("geometry must be a FluxSurfaceGeometry")
        if float(geometry.dphib_dt) != 0.0:
            raise ValueError(f"the geometry carries dphib_dt = {geometry.dphib_dt!r} != 0: the solver has no moving "
                             "boundary; set dphib_dt = 0")
        self._geo_static = geometry
        self.extrapolate_inputs = bool(extrapolate_inputs)
        self.sigma_fn = as_profile_function(conductivity, log=True, extrapolate=self.extrapolate_inputs,
                                            name="conductivity table")
        self.jni_fn = as_profile_function(j_ni, extrapolate=self.extrapolate_inputs, name="<J_NI.B> table")
        if not isinstance(boundary, IpBoundary):
            raise TypeError("boundary must be IpBoundary")
        self.boundary = boundary
        self.resistivity_modifier = resistivity_modifier
        self._static_cache = {}
        self._base_cache = OrderedDict()      # the memo: (t, faces) -> coefficients that do not depend on sigma
        if isinstance(outer_layer, str):
            if outer_layer != "none":
                raise ValueError("outer_layer must be an OuterLayer, 'none' or None")
            self.outer_layer, self.edge_mode = None, "none"
        elif outer_layer is None:
            self.outer_layer, self.edge_mode = None, "auto"
        elif isinstance(outer_layer, OuterLayer):
            self.outer_layer, self.edge_mode = outer_layer, "lumped"
        else:
            raise TypeError("outer_layer must be an OuterLayer, 'none' or None")
        self._edge_checked = False
        self._check_edge(self._geo_static)

    @property
    def settings(self):
        """Solver choices that are not inputs (recorded so that nothing is assumed silently)."""
        return dict(extrapolate_inputs=self.extrapolate_inputs, edge_treatment=self.edge_mode,
                    boundary=type(self.boundary).__name__,
                    boundary_extrapolate=bool(getattr(self.boundary, "extrapolate", False)),
                    frame="positive (Ip >= 0 enforced at evaluation)")

    def _check_edge(self, geo):
        """Refuse a truncated geometry without an explicit edge treatment; check the layer's cutoff."""
        if self._edge_checked:
            return
        c = float(geo.meta.get("psi_n_edge", 1.0))
        if self.edge_mode == "auto" and c < 1.0:
            raise ValueError(f"the geometry ends at psi_N = {c:g}, inside the last closed surface: pass "
                             "outer_layer=OuterLayer(...) (lumped outer layer, Ip at the last closed surface) or "
                             "outer_layer='none' to apply the boundary condition at the domain edge (previous behavior)")
        if self.edge_mode == "lumped" and abs(c - self.outer_layer.psi_n_edge) > 1e-12 and "psi_n_edge" in geo.meta:
            raise ValueError(f"outer layer starts at psi_N = {self.outer_layer.psi_n_edge:g} but the geometry ends at "
                             f"psi_N = {c:g}")
        self._edge_checked = True

    @property
    def psi_n_edge(self):
        """psi_N of the domain edge (1.0 when the geometry is not truncated)."""
        if self.outer_layer is not None:
            return self.outer_layer.psi_n_edge
        return float(self._geo_static.meta.get("psi_n_edge", 1.0))

    def geometry_at(self, t):
        return self._geo_static

    # -------------------------------------------------------------- coefficients
    def coefficients(self, t, rho_faces, state=None):
        rf = np.asarray(rho_faces, dtype=float)
        if rf.size < 4:
            raise ValueError(f"the grid needs at least 3 cells (got {rf.size - 1}): the boundary gradient uses the "
                             "two outer cell values")
        rc = 0.5 * (rf[1:] + rf[:-1])
        h = np.diff(rf)
        key = rf.tobytes()
        if key in self._static_cache:
            geo, gf, gc = self._static_cache[key]
        else:
            geo = self._geo_static
            gf = geo.evaluate(rf, ["dvol_drho", "avg_grad_rho2_r2", "fpol"])
            gf["dvol_drho"][0] = 0.0
            gc = geo.evaluate(rc)
            self._static_cache[key] = (geo, gf, gc)
        sigma = np.asarray(self.sigma_fn(t, rc), dtype=float)
        if self.resistivity_modifier is not None:
            sigma = 1.0 / np.asarray(self.resistivity_modifier(t, rc, 1.0 / sigma, state), dtype=float)
        if np.any(~np.isfinite(sigma)) or np.any(sigma <= 0):
            raise ValueError("conductivity must be positive and finite")
        Fc, Vc = gc["fpol"], gc["dvol_drho"]
        base = None
        # the memo (set_speed_memo) of everything below that does not depend on the conductivity: a fixed function of
        # (t, faces) and of the solver's inputs only when those inputs are known pure (known_pure: constants and
        # tables this module copied); with a caller's callable <J_NI.B>, boundary or layer input nothing is stored
        memo = _SPEED_MEMO["on"] and known_pure(self.jni_fn) and known_pure(self.boundary) \
            and known_pure(self.outer_layer)
        if memo:
            # reused when the same inputs and geometry are in use
            bkey = (float(t), key)
            fns = (self.jni_fn, self.boundary, self.outer_layer, self._geo_static, geo)
            hit = self._base_cache.get(bkey)
            if hit is not None and all(x is y for x, y in zip(hit[0], fns)):
                base = hit[1]
                self._base_cache.move_to_end(bkey)
        if base is None:
            jni = np.asarray(self.jni_fn(t, rc), dtype=float)
            k_f = gf["dvol_drho"] * gf["avg_grad_rho2_r2"] / (2.0 * np.pi * MU0 * gf["fpol"])
            s_c = Vc * jni / (2.0 * np.pi * Fc ** 2) * h
            if self.outer_layer is not None:
                lay_a, lay_b = self.outer_layer.integrals(t)
                f_lcfs = self.outer_layer.fpol_lcfs
            else:
                lay_a, lay_b, f_lcfs = 0.0, 0.0, float(gf["fpol"][-1])
            bc = self.boundary(t)
            base = (jni, k_f, s_c, lay_a, lay_b, f_lcfs, bc)
            if memo:
                self._base_cache[bkey] = (fns, base)
                while len(self._base_cache) > _BASE_CACHE_SIZE:
                    self._base_cache.popitem(last=False)
        jni, k_f, s_c, lay_a, lay_b, f_lcfs, bc = base
        m_c = Vc * gc["avg_inv_r2"] * sigma / (2.0 * np.pi * Fc) * h
        return _Coeffs(t=t, k_f=k_f, F_f=gf["fpol"], m_c=m_c, s_c=s_c, sigma_c=sigma, jni_c=jni, geo_c=gc, geo=geo,
                       bc_value=bc, layer_A=lay_a, layer_B=lay_b, F_lcfs=f_lcfs)

    def _cutoff_flux(self, c, psi, rc):
        """(I/F at the domain edge, layer dpsi/dt|_Phi) for cell values ``psi``.

        Without a layer: ``(Ip/F_edge, nan)``.  With a layer, the last cell
        and the layer share ``dpsi/dt|_Phi`` (eq. 8):
        ``rate = (Ip/F_lcfs - Gamma_{n-1/2} - s_last - B_layer) / (m_last + A_layer)`` and
        ``Gamma_c = Ip/F_lcfs - A_layer rate - B_layer``.
        """
        if self.outer_layer is None:
            return c.bc_value / c.F_f[-1], np.nan
        gam_b = c.bc_value / c.F_lcfs
        gam_in = c.k_f[-2] * (psi[-1] - psi[-2]) / (rc[-1] - rc[-2])
        rate = (gam_b - gam_in - c.s_c[-1] - c.layer_B) / (c.m_c[-1] + c.layer_A)
        return gam_b - c.layer_A * rate - c.layer_B, rate

    # -------------------------------------------------------------- steady state
    def steady_state(self, rho_faces, t=0.0, psi_boundary=0.0):
        r"""Fully relaxed state: ``dpsi/dt|_Phi = V/2pi`` uniform (module docstring).

        ``V = 2 pi (Ip/F_b - sum S - B_layer) / (sum m + A_layer)``
        (``F_b`` and the layer terms of eq. (8) at the last closed surface when
        an :class:`OuterLayer` is attached; without one, at the domain edge
        and zero).
        ``psi_boundary`` fixes the arbitrary offset (psi at the domain edge).
        The returned state's ``meta`` holds ``v_loop`` [V], ``ip`` (the total
        current at the last closed surface, or at the domain edge without a
        layer), ``ip_domain_edge`` = I(c) and ``outer_layer_current`` =
        ``ip - ip_domain_edge`` [A].
        """
        rf = np.asarray(rho_faces, dtype=float)
        rc = 0.5 * (rf[1:] + rf[:-1])
        n = rf.size - 1
        c = self.coefficients(t, rf)
        ip = c.bc_value
        rate = (ip / c.F_lcfs - c.s_c.sum() - c.layer_B) / (c.m_c.sum() + c.layer_A)     # dpsi/dt|_Phi
        gam = np.cumsum(c.m_c * rate + c.s_c)                      # I/F at faces 1..n
        dpsi = gam[:n - 1] * np.diff(rc) / c.k_f[1:n]
        psi = np.concatenate(([0.0], np.cumsum(dpsi)))
        psi_b_rel = _psi_boundary_from_flux(psi, rc, gam[-1] / c.k_f[-1])
        psi += psi_boundary - psi_b_rel
        i_c = float(gam[-1] * c.F_f[-1])
        return CurrentState(rf, psi, psi_boundary, t, dict(v_loop=2.0 * np.pi * rate, ip=float(ip), ip_domain_edge=i_c,
                                                           outer_layer_current=float(ip) - i_c,
                                                           psi_n_edge=float(self._edge_value(c.geo))))

    def _edge_value(self, geo):
        if self.outer_layer is not None:
            return self.outer_layer.psi_n_edge
        return float(geo.meta.get("psi_n_edge", 1.0))

    # -------------------------------------------------------------- outputs
    def profiles(self, state, dpressure_drho=None):
        r"""Derived profiles of ``state`` at ``state.time``.

        Face quantities (``rho_faces``): ``psi``, ``dpsi_drho``, ``I_enclosed``
        [A] (eq. 3), ``q`` and ``iota = 1/q`` (positive frame; axis value
        extrapolated as ``q0 + c rho^2``).

        Cell quantities (``rho_cells``): ``jdotb`` = <J.B> (eq. 4),
        ``jdotb_ni``, ``jdotb_ohmic`` = <J.B> - <J_NI.B> [A T/m^2],
        ``j_par`` = <J.B>/B0 [A/m^2] (IMAS ``j_parallel`` convention),
        ``jt_over_r`` = <J_phi/R> (eq. 5) [A/m^3], ``j_tor`` =
        <J_phi/R>/<1/R> [A/m^2] (IMAS ``j_tor``; needs ``avg_inv_r``),
        ``v_loop`` = 2 pi eta <J_ohm.B>/(F <1/R^2>) [V] (eqs. 1-2),
        ``conductivity``.  With ``dpressure_drho`` (callable rho -> dp/drho
        [Pa], or an array on the cells) and ``avg_r``, ``avg_b2`` in the
        geometry also ``jphi_avg`` = <J_phi> (plain surface average, the
        TokaMaker ``jphi`` input), from the Grad-Shafranov identity

        .. code-block:: text

            <J_phi> = (F <1/R> / <B^2>) <J.B> - (dp/dpsi) (<R> - F^2 <1/R> / <B^2>)

        (derived from J_phi = -R p' - F F'/(mu0 R) and
        <J.B> = -F p' - F' <B^2>/mu0 for the field of eq. 1, p' = dp/dpsi).

        Scalars: ``ip`` [A], ``v_loop_boundary`` [V], ``w_pol`` = int B_p^2/(2 mu0) dV [J],
        ``li3`` = 2 int B_p^2 dV / (mu0^2 Ip^2 R0), ``q95``.

        Edge quantities and the surface each refers to (also returned, as
        text, in ``surfaces``; ``c = psi_n_edge``, the domain edge):

        * ``ip`` -- total plasma current at the last closed surface
          (psi_N = 1), including the lumped outer layer; without a layer, the
          current at the domain edge (which is then the boundary);
        * ``ip_domain_edge`` -- I(c); ``outer_layer_current`` = ``ip - I(c)``
          and ``outer_layer_current_noninductive`` (its non-inductive part, the
          layer increment of I/F split in the ratio ``B_layer : A_layer rate``,
          exact when F is constant across the layer); 0 without a layer;
        * ``q``, ``psi`` at the last face -- the domain edge c;
        * ``v_loop_boundary`` -- loop voltage at the last closed surface (with
          a layer: ``2 pi dpsi/dt|_Phi`` of the uniform-E_par layer);
        * ``w_pol``, ``li3_domain`` -- the domain psi_N <= c, l_i(3) normalized
          with I(c);
        * ``li3``, ``w_pol_full``, ``q95`` -- the full plasma to the last
          closed surface: inside c from the solution, in the layer from the
          same uniform-E_par current on the reference surfaces (needs an
          :class:`OuterLayer` built :meth:`~OuterLayer.from_profiles` with an
          ``ampere_current`` and ``dpsi_ref``; otherwise NaN, with the reason
          in ``surfaces``).  ``q95`` is q at psi_N = 0.95 normalized to the
          flux of the last closed surface, ``psi(c)`` plus the layer's flux
          ``dpsi_ref int I/I_ref dpsi_N`` (on fixed surfaces dpsi/dpsi_N scales
          with the enclosed current).
          Without a layer these are the domain values (the domain edge is the
          boundary).
        """
        rf = state.rho_faces
        rc = state.rho_cells
        n = rc.size
        h = np.diff(rf)
        c = self.coefficients(state.time, rf, state)
        geo = c.geo
        gc = c.geo_c
        lay = self.outer_layer
        # face gradients and fluxes
        dpsi_f = np.zeros(n + 1)
        dpsi_f[1:n] = np.diff(state.psi) / np.diff(rc)
        wb, w1, w2 = _boundary_gradient_weights(rc)
        dpsi_f[n] = wb * state.psi_boundary + w1 * state.psi[-1] + w2 * state.psi[-2]
        gam_f = c.k_f * dpsi_f                       # I/F
        gam_f[n], rate_layer = self._cutoff_flux(c, state.psi, rc)
        dpsi_f[n] = gam_f[n] / c.k_f[-1]
        I_f = gam_f * c.F_f
        ip_c = float(I_f[-1])
        ip = ip_c if lay is None else float(c.bc_value)
        Vc = gc["dvol_drho"]
        jdotb = 2.0 * np.pi * gc["fpol"] ** 2 * np.diff(gam_f) / (Vc * h)
        jt_r = 2.0 * np.pi * np.diff(I_f) / (Vc * h)
        j_ohm = jdotb - c.jni_c
        v_loop = 2.0 * np.pi * j_ohm / (c.sigma_c * gc["fpol"] * gc["avg_inv_r2"])
        v_b = v_loop[-1] + (v_loop[-1] - v_loop[-2]) * (1.0 - rc[-1]) / (rc[-1] - rc[-2])
        if lay is not None:
            v_b = 2.0 * np.pi * rate_layer
        # psi on faces
        psi_f = np.empty(n + 1)
        psi_f[1:n] = state.psi[:-1] + (state.psi[1:] - state.psi[:-1]) * (rf[1:n] - rc[:-1]) / np.diff(rc)
        psi_f[0] = state.psi[0] - (state.psi[1] - state.psi[0]) * rc[0] ** 2 / (rc[1] ** 2 - rc[0] ** 2)
        psi_f[n] = state.psi_boundary
        with np.errstate(divide="ignore", invalid="ignore"):
            q_f = geo.phi_b * rf / (np.pi * dpsi_f)
        q_f[0] = q_f[1] - (q_f[2] - q_f[1]) * rf[1] ** 2 / (rf[2] ** 2 - rf[1] ** 2)
        # poloidal field energy: int B_p^2 dV = int psi'^2 g2 V' drho = 2 pi mu0 int I psi' drho
        bp2_int = 2.0 * np.pi * MU0 * _trapezoid(I_f * dpsi_f, rf)
        li3_dom = 2.0 * bp2_int / (MU0 ** 2 * ip_c ** 2 * geo.R0) if ip_c != 0 else np.nan
        c_edge = self._edge_value(geo)

        def q_at(psin_full, psi_lcfs):
            pn = (psi_f - psi_f[0]) / (psi_lcfs - psi_f[0])
            if not np.all(np.diff(pn) > 0) or psin_full > pn[-1]:
                return np.nan
            return float(PchipInterpolator(pn, q_f)(psin_full))

        lay_I = lay_dI_ni = 0.0
        surf = dict(ip_domain_edge=f"domain edge psi_N = {c_edge:g}", q_last_face=f"domain edge psi_N = {c_edge:g}",
                    w_pol=f"domain psi_N <= {c_edge:g}", li3_domain=f"domain psi_N <= {c_edge:g}, normalized with I(c)")
        if lay is None:
            what = "last closed surface" if c_edge >= 1.0 else f"domain edge psi_N = {c_edge:g} (no outer layer: " \
                                                                 "outer_layer='none', previous behavior)"
            surf.update(ip=what, v_loop_boundary=what, li3=what, q95=f"psi_N = 0.95 normalized to the {what}",
                        w_pol_full=what)
            li3, w_full, q95 = li3_dom, bp2_int / (2.0 * MU0), q_at(0.95, psi_f[-1])
        else:
            lay_I = ip - ip_c
            dgam = c.layer_A * rate_layer + c.layer_B
            lay_dI_ni = lay_I * (c.layer_B / dgam) if dgam != 0 else np.nan
            surf.update(ip="last closed surface psi_N = 1 (domain + lumped outer layer)",
                        v_loop_boundary="last closed surface (uniform-E_par outer layer)")
            g = lay.geometry
            if g is not None and g.ampere_current is not None and g.dpsi_ref is not None:
                I_l = lay.layer_profile(state.time, gam_f[n], rate_layer)
                ratio = I_l / g.ampere_current
                tail = 1.0 - g.psi_n[-1]
                dpsi_l = g.dpsi_ref * (_trapezoid(ratio, g.psi_n) + ratio[-1] * tail)
                bp2_l = 2.0 * np.pi * MU0 * g.dpsi_ref * (_trapezoid(I_l * ratio, g.psi_n) + I_l[-1] * ratio[-1] * tail)
                w_full = (bp2_int + bp2_l) / (2.0 * MU0)
                li3 = 2.0 * (bp2_int + bp2_l) / (MU0 ** 2 * ip ** 2 * geo.R0)
                q95 = q_at(0.95, psi_f[-1] + dpsi_l)
                txt = "full plasma to the last closed surface (layer on the reference surfaces, uniform E_par)"
                surf.update(li3=txt, w_pol_full=txt, q95="psi_N = 0.95 normalized to the last closed surface flux "
                                                         "(domain psi(c) + layer flux on the reference surfaces)")
            else:
                li3 = w_full = q95 = np.nan
                why = "not available: the OuterLayer has no layer geometry with ampere_current and dpsi_ref"
                surf.update(li3=why, w_pol_full=why, q95=why)
        out = dict(time=state.time, rho_faces=rf.copy(), rho_cells=rc.copy(), psi=psi_f, dpsi_drho=dpsi_f,
                   I_enclosed=I_f, q=q_f, iota=1.0 / q_f, jdotb=jdotb, jdotb_ni=c.jni_c.copy(), jdotb_ohmic=j_ohm,
                   j_par=jdotb / geo.B0, jt_over_r=jt_r, v_loop=v_loop, conductivity=c.sigma_c.copy(), ip=ip,
                   v_loop_boundary=float(v_b), w_pol=bp2_int / (2.0 * MU0), li3=li3, li3_domain=li3_dom,
                   w_pol_full=w_full, q95=q95, ip_domain_edge=ip_c, outer_layer_current=float(lay_I),
                   outer_layer_current_noninductive=float(lay_dI_ni), psi_n_edge=c_edge,
                   edge_treatment=self.edge_mode, surfaces=surf)
        if "avg_inv_r" in gc:
            out["j_tor"] = jt_r / gc["avg_inv_r"]
        if dpressure_drho is not None and "avg_r" in gc and "avg_b2" in gc:
            dp = dpressure_drho(rc) if callable(dpressure_drho) else np.asarray(dpressure_drho, dtype=float)
            dpsi_c = 0.5 * (dpsi_f[1:] + dpsi_f[:-1])
            dpsi_c[0] = dpsi_f[1] * rc[0] / rf[1]     # psi' ~ rho near the axis
            kap = gc["fpol"] * gc["avg_inv_r"] / gc["avg_b2"]
            out["jphi_avg"] = kap * jdotb - (dp / dpsi_c) * (gc["avg_r"] - gc["fpol"] * kap)
        return out
