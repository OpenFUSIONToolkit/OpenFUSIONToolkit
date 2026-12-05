#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Flux-surface geometry and the starting current of a g-file equilibrium

:func:`gfile_geometry` reads a g-file through TokaMaker's own reader
(:class:`OpenFUSIONToolkit.TokaMaker.eqdsk.GEQDSKEquilibrium`) and returns what a kinetic fit needs from a prior
equilibrium before its first solve:

* the flux-surface geometry on ``rho = sqrt(Phi / Phi_b)`` (rho_tor_norm): ``dV/drho``, the trapped fraction
  ``f_t``, ``<R>``, ``<1/R>`` and the rest of :class:`.geometry.FluxSurfaceGeometry`, built by
  :meth:`.geometry.FluxSurfaceGeometry.from_psi_coordinates` exactly as :func:`.geometry.from_tokamaker` builds it
  from a solved TokaMaker equilibrium (the same tabulations, here from the g-file);
* ``rho(R, Z)``, ``|B|(R, Z)`` and the field components of the same equilibrium, and per traced surface the samples of ``|B|`` and of the
  transit weight ``dl / B_p`` (the inputs of ``sources.FluxSurfaceField``), for a beam deposition and trapping model;
* :meth:`GfileGeometry.jphi`: the flux-surface-averaged toroidal current density of the file, the plain
  ``<j_phi>`` that the current model uses (``initial_profiles`` of a fit).

Conventions
-----------
* Poloidal flux is used per radian, ``psi = psi_file / (2 pi)^e`` with ``e`` the COCOS exponent of the file
  (0 for COCOS 1-8, 1 for 11-18); ``B_p = |grad psi| / R``.  Signs are dropped from every geometric quantity
  (magnitudes); ``psi_N = (psi - psi_axis) / (psi_boundary - psi_axis)`` from the file's ``SIMAG`` and ``SIBRY``.
* ``<A> = oint A dl / B_p / oint dl / B_p``; ``dV/dpsi = 2 pi oint dl / B_p``.
* ``f_t = 1 - f_c``, ``f_c = (3/4) <B^2> int_0^{1/B_max} lambda dlambda / <sqrt(1 - lambda |B|)>`` (the
  circulating fraction of Sauter, Angioni and Lin-Liu, Phys. Plasmas 6, 2834 (1999), eq. 8; the definition of
  TokaMaker's ``sauter_fc``).
* ``rho`` is normalized to the toroidal flux inside ``psi_N = 1``: the surfaces are traced up to
  ``1 - psi_pad_edge`` and ``Phi_b`` is extrapolated to ``psi_N = 1`` (``from_psi_coordinates`` with
  ``psi_n_edge=None``; the extrapolated fraction of ``Phi_b`` is recorded).  This is the standard rho_tor_norm of
  a profile file, not the truncated domain of the current-diffusion geometry (:func:`.geometry.choose_psi_n_edge`).
* ``<j_phi>`` is returned in the positive-current frame of the fit (the solver's frame, flux maximum on the axis),
  ``<j_phi> = p'<R> + FF'<1/R> / mu0`` with ``p' = dp/dpsi`` and ``FF'`` in that frame:
  ``p'_frame = -sign(SIBRY - SIMAG) (2 pi)^e PPRIME`` (and the same for ``FFPRIM``).  It is positive where the
  current flows in the direction of the plasma current, for either current direction of the file.  ``PPRIME``
  and ``FFPRIM`` are the file's own (cubic interpolation on its uniform psi_N grid; a zero last value is kept).

Numerics (the resolution arguments of :func:`gfile_geometry`)
-------------------------------------------------------------
The file's ``PSIRZ`` is interpolated bicubically (``RectBivariateSpline``, no smoothing).  Each surface is traced on
the spline evaluated on a grid ``refine`` times finer than the file's (``contourpy``, through the reader's own
contour selection), resampled to ``npts`` points equally spaced in arc length (the reader's periodic spline), and
every point is then projected onto the spline's level set by ``N_PROJECT`` Newton steps along ``grad psi``.
Surface integrals use the periodic trapezoid rule on those points; ``f_c`` uses ``n_lambda`` Gauss-Legendre
nodes in ``lambda``.  ``npsi`` surfaces are spaced uniformly in ``sqrt(psi_N)`` from ``psi_pad_axis`` to
``1 - psi_pad_edge`` (as :func:`.geometry.from_tokamaker`).  The accuracy is then set by the file's grid (the
bicubic interpolation of ``PSIRZ``); the tests show the convergence with the file's grid on an analytic
equilibrium.

@authors Daniel Burgess
@date December 2026
@ingroup doxy_oft_python
'''

from dataclasses import dataclass, field
from typing import Dict, List

import numpy as np
from scipy.interpolate import InterpolatedUnivariateSpline, PchipInterpolator, RectBivariateSpline

from ..eqdsk import (GEQDSKEquilibrium, _cocos_params, _crop_at_xpoint, _resample_contour,
                     _select_main_contour, _trace_contours)
from .geometry import FluxSurfaceGeometry

__all__ = ["GfileGeometry", "gfile_geometry", "N_PROJECT"]

MU0 = 4.0e-7 * np.pi  # vacuum permeability [H/m]

#: Newton steps that project each traced point onto the level set of the bicubic flux map.
N_PROJECT = 2


@dataclass
class GfileGeometry:
    """Geometry of a g-file equilibrium (module docstring); built by :func:`gfile_geometry`.

    ``geometry`` -- :class:`.geometry.FluxSurfaceGeometry` on the uniform ``rho`` grid (``geometry.rho``,
    ``geometry.dvol_drho``, ``geometry.trapped_fraction``, ``geometry.avg_r``, ...); ``psi_n``, ``rho_n`` -- psi_N
    and rho of the traced surfaces; ``surface_B``, ``surface_w`` -- per traced surface ``|B|`` [T] at its points
    and the transit weight ``dl / B_p`` of each point; ``avg_r``, ``avg_inv_r`` -- ``<R>``, ``<1/R>`` of the traced
    surfaces; ``record`` -- the conventions, resolution and self-checks.
    """

    geometry: FluxSurfaceGeometry
    psi_n: np.ndarray
    rho_n: np.ndarray
    surface_B: List[np.ndarray]
    surface_w: List[np.ndarray]
    avg_r: np.ndarray
    avg_inv_r: np.ndarray
    record: Dict[str, object] = field(default_factory=dict)
    _eq: object = field(default=None, repr=False)
    _spl: object = field(default=None, repr=False)
    _psi_ax: float = 0.0
    _dpsi: float = 1.0
    _frame: float = 1.0
    _fpol: object = field(default=None, repr=False)
    _boundary: object = field(default=None, repr=False)

    # ------------------------------------------------------------------ coordinates
    def psi_n_of_rz(self, R, Z):
        """psi_N at points (R, Z) [m] from the bicubic flux map (any shape; no masking)."""
        R, Z = np.asarray(R, float), np.asarray(Z, float)
        return (self._spl.ev(Z, R) - self._psi_ax) / self._dpsi

    def rho_of_psi_n(self, x):
        """rho_tor_norm at psi_N in [0, 1]: PCHIP of ``rho^2`` (the normalized toroidal flux) through the traced
        surfaces, with ``rho = 0`` on the axis and ``rho = 1`` at psi_N = 1."""
        x = np.asarray(x, float)
        if np.any(x < 0.0) or np.any(x > 1.0):
            raise ValueError("rho_of_psi_n: psi_N must lie in [0, 1]")
        xs = np.concatenate(([0.0], self.psi_n, [1.0]))
        ys = np.concatenate(([0.0], self.rho_n ** 2, [1.0]))
        return np.sqrt(np.clip(PchipInterpolator(xs, ys)(x), 0.0, 1.0))

    def psi_rho_tables(self):
        """``(psi_n_table, rho_table)``: the traced surfaces' psi_N and rho with the axis (0, 0) and the boundary
        (1, 1) added; the tables of ``sources.fast_ion_density(..., coordinate="psi_n")`` and :meth:`psi_n_of_rho`."""
        return (np.concatenate(([0.0], self.psi_n, [1.0])), np.concatenate(([0.0], self.rho_n, [1.0])))

    def psi_n_of_rho(self, rho):
        """psi_N at rho_tor_norm in [0, 1]: linear interpolation in the tables of :meth:`psi_rho_tables`.  It is not
        the exact inverse of :meth:`rho_of_psi_n` (PCHIP of ``rho^2``): the two differ between traced surfaces by
        the interpolation error, which shrinks with the number of traced surfaces (``npsi``)."""
        rho = np.asarray(rho, float)
        if np.any(rho < 0.0) or np.any(rho > 1.0):
            raise ValueError("psi_n_of_rho: rho must lie in [0, 1]")
        psi_tab, rho_tab = self.psi_rho_tables()
        return np.interp(rho, rho_tab, psi_tab)

    def rho_of_rz(self, R, Z):
        """rho_tor_norm at points (R, Z) [m]; NaN outside the file's boundary polygon or where psi_N > 1 (psi_N
        below 0, the interpolation's round-off next to the axis, counts as 0)."""
        R, Z = np.asarray(R, float), np.asarray(Z, float)
        pn = self.psi_n_of_rz(R, Z)
        inside = _inside(self._boundary, R, Z) & (pn <= 1.0)
        out = np.full(pn.shape, np.nan)
        if np.any(inside):
            out[inside] = self.rho_of_psi_n(np.clip(pn[inside], 0.0, 1.0))
        return out

    def b_of_rz(self, R, Z):
        """``|B|`` [T] at points (R, Z) [m]: ``sqrt(B_p^2 + (F / R)^2)``, ``F`` of psi_N clipped to [0, 1] (the
        file's vacuum ``F`` outside the boundary)."""
        R, Z = np.asarray(R, float), np.asarray(Z, float)
        bp = np.hypot(self._spl.ev(Z, R, dx=0, dy=1), self._spl.ev(Z, R, dx=1, dy=0)) / R
        F = np.abs(self._fpol(np.clip(self.psi_n_of_rz(R, Z), 0.0, 1.0)))
        return np.sqrt(bp ** 2 + (F / R) ** 2)

    def field(self, R, Z):
        """``(B_R, B_phi, B_Z)`` [T] at points (R, Z) [m], shape (n, 3), in the lab and in the right-handed
        ``(R, phi, Z)`` frame (the frame of the MSE coefficients, ``diagnostics.mse_from_field``), with the signs
        the file's COCOS gives them: ``B_R = s psi_Z / R``, ``B_Z = -s psi_R / R`` (``s = sigma_RpZ sigma_Bp``, flux
        per radian, the formulas of the reader), ``B_phi = sigma_RpZ F / R`` (``F`` of psi_N clipped to [0, 1]).  A
        file whose flux does not follow the COCOS it is read with (for example a facility file of a reversed current
        written with the flux sign of a positive one) gives ``B_R`` and ``B_Z`` of the wrong sign; ``B_phi`` takes
        its sign from ``FPOL``."""
        R, Z = np.asarray(R, float).ravel(), np.asarray(Z, float).ravel()
        cc = _cocos_params(self._eq.cocos)
        s = cc["sigma_RpZ"] * cc["sigma_Bp"]
        F = self._fpol(np.clip(self.psi_n_of_rz(R, Z), 0.0, 1.0))
        return np.column_stack((s * self._spl.ev(Z, R, dx=1, dy=0) / R, cc["sigma_RpZ"] * F / R,
                                -s * self._spl.ev(Z, R, dx=0, dy=1) / R))

    def field_surfaces(self):
        """``(rho, B, w)`` of the traced surfaces: the first three arguments of ``sources.FluxSurfaceField``
        (with :meth:`b_of_rz` as its fourth)."""
        return self.rho_n.copy(), list(self.surface_B), list(self.surface_w)

    # ------------------------------------------------------------------ current
    def jphi(self, x):
        """Plain ``<j_phi>`` [A/m^2] at psi_N ``x`` in [0, 1] in the fit's positive-current frame (module
        docstring): ``p'<R> + FF'<1/R> / mu0``; ``<R>`` and ``<1/R>`` by PCHIP through the traced surfaces, with
        their axis values ``R_axis`` and ``1 / R_axis`` and the outermost surface's values held to psi_N = 1."""
        x = np.asarray(x, float)
        if np.any(x < 0.0) or np.any(x > 1.0):
            raise ValueError("jphi: psi_N must lie in [0, 1]")
        r_ax = float(self._eq.R_mag)
        xs = np.concatenate(([0.0], self.psi_n))
        avg_r = PchipInterpolator(xs, np.concatenate(([r_ax], self.avg_r)), extrapolate=True)
        avg_ir = PchipInterpolator(xs, np.concatenate(([1.0 / r_ax], self.avg_inv_r)), extrapolate=True)
        xc = np.minimum(x, self.psi_n[-1])
        grid = np.linspace(0.0, 1.0, len(self._eq.pprime))
        pp = self._frame * InterpolatedUnivariateSpline(grid, self._eq.pprime, k=3)(x)
        ffp = self._frame * InterpolatedUnivariateSpline(grid, self._eq.ffprim, k=3)(x)
        return pp * avg_r(xc) + ffp * avg_ir(xc) / MU0


def _inside(poly, R, Z):
    """Points inside a closed polygon (even-odd rule), vectorized; ``poly`` is (n, 2)."""
    px, pz = poly[:, 0], poly[:, 1]
    x2, z2 = np.roll(px, -1), np.roll(pz, -1)
    R, Z = np.asarray(R, float), np.asarray(Z, float)
    inside = np.zeros(R.shape, bool)
    for xa, za, xb, zb in zip(px, pz, x2, z2):
        if za == zb:
            continue
        cross = ((za > Z) != (zb > Z)) & (R < xa + (Z - za) * (xb - xa) / (zb - za))
        inside ^= cross
    return inside


def _project(spl, r, z, level, n):
    """``n`` Newton steps along grad psi that move (r, z) onto ``psi = level`` of the spline."""
    for _ in range(n):
        f = spl.ev(z, r) - level
        pr = spl.ev(z, r, dx=0, dy=1)
        pz = spl.ev(z, r, dx=1, dy=0)
        g2 = pr ** 2 + pz ** 2
        r = r - f * pr / g2
        z = z - f * pz / g2
    return r, z


def gfile_geometry(eq, cocos=1, R0=None, B0=None, npsi=100, psi_pad_axis=1.0e-3, psi_pad_edge=1.0e-3, nrho=201,
                   refine=4, npts=257, n_lambda=64):
    r"""Flux-surface geometry of a g-file equilibrium (module docstring).

    Parameters
    ----------
    eq : str or GEQDSKEquilibrium
        A g-file path (read with ``GEQDSKEquilibrium(eq, cocos=cocos)``) or an equilibrium already read with
        TokaMaker's reader (its own COCOS index is used; ``cocos`` is then ignored).
    cocos : int
        COCOS index of the file when ``eq`` is a path (default 1; a TokaMaker-written file is 7 unless stated).
    R0, B0 : float, optional
        Reference major radius and field of the :class:`.geometry.FluxSurfaceGeometry` (used only for
        ``j_par = <j.B>/B0`` and l_i(3) there); default the file's ``RCENTR`` and ``|BCENTR|``.
    npsi, psi_pad_axis, psi_pad_edge : int, float, float
        Number of traced surfaces, uniform in ``sqrt(psi_N)`` from ``psi_pad_axis`` to ``1 - psi_pad_edge``.
    nrho : int
        Size of the uniform rho grid of the returned geometry.
    refine, npts, n_lambda : int
        Contouring grid refinement, points per surface, Gauss-Legendre nodes of the ``f_c`` integral.

    Returns
    -------
    GfileGeometry
    """
    if not isinstance(eq, GEQDSKEquilibrium):
        eq = GEQDSKEquilibrium(eq, cocos=cocos)
    for name, v, lo in (("npsi", npsi, 4), ("nrho", nrho, 2), ("refine", refine, 1), ("npts", npts, 16),
                        ("n_lambda", n_lambda, 4)):
        if int(v) != v or v < lo:
            raise ValueError(f"{name} must be an integer >= {lo}")
    if not (0.0 < psi_pad_axis < 0.5 and 0.0 < psi_pad_edge < 0.5):
        raise ValueError("psi_pad_axis and psi_pad_edge must lie in (0, 0.5)")
    cc = _cocos_params(eq.cocos)
    scale = (2.0 * np.pi) ** cc["exp_Bp"]                 # psi per radian = psi_file / scale
    R, Z = np.asarray(eq.R_grid, float), np.asarray(eq.Z_grid, float)
    psi = np.asarray(eq.psi_RZ, float) / scale
    psi_ax, psi_b = float(eq.psi_axis) / scale, float(eq.psi_boundary) / scale
    dpsi = psi_b - psi_ax
    if dpsi == 0.0:
        raise ValueError("the file's SIMAG and SIBRY are equal")
    spl = RectBivariateSpline(Z, R, psi, kx=3, ky=3, s=0)
    Rf = np.linspace(R[0], R[-1], (R.size - 1) * int(refine) + 1)
    Zf = np.linspace(Z[0], Z[-1], (Z.size - 1) * int(refine) + 1)
    psif = spl(Zf, Rf)
    fgrid = np.linspace(0.0, 1.0, len(eq.fpol))
    fpol = InterpolatedUnivariateSpline(fgrid, np.asarray(eq.fpol, float), k=3)
    r_ax, z_ax = float(eq.R_mag), float(eq.Z_mag)
    x = np.linspace(np.sqrt(psi_pad_axis), np.sqrt(1.0 - psi_pad_edge), int(npsi)) ** 2
    contours = _trace_contours(Rf, Zf, psif, psi_ax + x * dpsi)
    lam_nodes, lam_weights = np.polynomial.legendre.leggauss(int(n_lambda))
    tab = {k: np.zeros(x.size) for k in ("vp", "bp2", "inv_r2", "inv_r", "r", "F", "ft", "b2")}
    Bs, ws, off = [], [], np.zeros(x.size)
    for k, (xk, segs) in enumerate(zip(x, contours)):
        seg = _select_main_contour(segs, r_ax, z_ax, cc["sigma_RpZ"], cc["sigma_rhotp"])
        if seg is not None and len(seg) >= 10:
            seg = _crop_at_xpoint(seg, r_ax, z_ax)
        if seg is None or len(seg) < 8:
            raise RuntimeError(f"gfile_geometry: no closed surface around the axis at psi_N = {xk:.6g}")
        rs, zs = _resample_contour(seg[:, 0], seg[:, 1], npts=int(npts))
        rs, zs = _project(spl, rs[:-1], zs[:-1], psi_ax + xk * dpsi, N_PROJECT)
        off[k] = float(np.max(np.abs(spl.ev(zs, rs) - (psi_ax + xk * dpsi)))) / abs(dpsi)
        dl = np.hypot(np.diff(np.append(rs, rs[0])), np.diff(np.append(zs, zs[0])))
        dl = 0.5 * (dl + np.roll(dl, 1))                   # periodic trapezoid weight of each point
        bp = np.hypot(spl.ev(zs, rs, dx=0, dy=1), spl.ev(zs, rs, dx=1, dy=0)) / rs
        F = abs(float(fpol(xk)))
        B = np.sqrt(bp ** 2 + (F / rs) ** 2)
        w = dl / bp
        sw = w.sum()

        def avg(a, w=w, sw=sw):
            return float(np.sum(a * w) / sw)
        b2 = avg(B ** 2)
        bmax = float(B.max())
        lam = 0.5 * (lam_nodes + 1.0) / bmax              # Gauss-Legendre nodes on [0, 1/B_max]
        den = np.array([avg(np.sqrt(np.clip(1.0 - lv * B, 0.0, None))) for lv in lam])
        fc = 0.75 * b2 * float(np.sum(0.5 / bmax * lam_weights * lam / den))
        tab["vp"][k] = 2.0 * np.pi * sw
        tab["bp2"][k] = avg(bp ** 2)
        tab["inv_r2"][k] = avg(1.0 / rs ** 2)
        tab["inv_r"][k] = avg(1.0 / rs)
        tab["r"][k] = avg(rs)
        tab["F"][k] = F
        tab["b2"][k] = b2
        tab["ft"][k] = 1.0 - fc
        Bs.append(B)
        ws.append(w)
    R0 = float(eq.R_center) if R0 is None else float(R0)
    B0 = abs(float(eq.B_center)) if B0 is None else float(B0)
    geom = FluxSurfaceGeometry.from_psi_coordinates(
        x, psi_ax, psi_b, tab["vp"], tab["bp2"], tab["inv_r2"], tab["F"], B0=B0, R0=R0, nrho=nrho,
        extras=dict(avg_inv_r=tab["inv_r"], avg_r=tab["r"], avg_b2=tab["b2"], trapped_fraction=tab["ft"]),
        meta=dict(source="g-file (gfile_geometry)"), psi_n_edge=None)
    rho_n = np.asarray(geom.meta["rho_samples"], float)
    bnd = np.column_stack((np.asarray(eq.boundary_R, float), np.asarray(eq.boundary_Z, float)))
    # fraction of Phi_b from the strip between the last traced surface and psi_N = 1 (extrapolated)
    rec = dict(source="g-file read by TokaMaker.eqdsk.GEQDSKEquilibrium", cocos=int(eq.cocos), grid=[R.size, Z.size],
               npsi=int(npsi), psi_pad_axis=float(psi_pad_axis), psi_pad_edge=float(psi_pad_edge), nrho=int(nrho),
               refine=int(refine), npts=int(npts), n_lambda=int(n_lambda), n_project=N_PROJECT,
               max_level_offset_psi_n=float(off.max()), edge_treatment=geom.meta["edge_treatment"],
               phi_b_extrapolated_fraction=float(1.0 - rho_n[-1] ** 2), R0=R0, B0=B0,
               frame="positive-current frame: p' and FF' times -sign(SIBRY - SIMAG) (2 pi)^e",
               ft_definition="1 - (3/4) <B^2> int_0^(1/B_max) lambda dlambda / <sqrt(1 - lambda B)> (Sauter 1999 eq. 8)")
    return GfileGeometry(geometry=geom, psi_n=x, rho_n=rho_n, surface_B=Bs, surface_w=ws, avg_r=tab["r"],
                         avg_inv_r=tab["inv_r"], record=rec, _eq=eq, _spl=spl, _psi_ax=psi_ax, _dpsi=dpsi,
                         _frame=-float(np.sign(dpsi)) * scale, _fpol=fpol, _boundary=bnd)
