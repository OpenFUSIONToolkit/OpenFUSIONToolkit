#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, geometry and starting current of a g-file (``kinetic.gfile_geometry``)
on an analytic Solov'ev equilibrium (no solver).

Equilibrium: ``psi = S ((R^2 - R0^2)^2 + b R^2 Z^2)`` with ``b = 4 / kappa^2`` (elongation ``kappa`` near the
axis), ``F = F0`` constant, so ``Delta* psi = S (8 + 2 b) R^2``: ``p'`` constant, ``FF' = 0`` and the plain
``<j_phi> = |p'| <R>`` exactly.  It is written as a g-file dict and read by TokaMaker's reader
(``GEQDSKEquilibrium.from_raw``; one case through a file on disk).

References (independent of the code under test): with ``u = R^2`` a surface ``psi = S c`` is
``Z = +-sqrt((c - (u - R0^2)^2) / (b u))``; the volume, ``int R dV``, ``int dV / R`` and the toroidal flux inside it
are one-dimensional integrals, evaluated by Gauss-Legendre quadrature in ``theta`` (``u = R0^2 + sqrt(c) sin
theta``, smooth integrands); flux-surface averages follow as ``<A> = (d/dc int A dV) / (dV/dc)`` (central
differences, step 1e-6 c).  These references are accurate to about 1e-9.

Tolerances: measured at the default resolution (file grid 129 x 129, 257 points per surface, 64 nodes in lambda)
the largest relative errors over the traced surfaces are ``<R>`` 1.9e-6, ``<1/R>`` 2.2e-7, ``rho`` 7e-7,
``<j_phi>`` 1.9e-6, ``dV/dpsi`` 3.8e-5; the error falls as (points per surface)^-2 (65 / 129 / 257 / 513 points:
``dV/dpsi`` 6.0e-4 / 1.5e-4 / 3.8e-5 / 9.5e-6) and does not depend on the file grid from 65 x 65 up (the bicubic
interpolation of this quartic flux is exact to round-off at these grids).  Each bound below is about 3 to 5 times the
measured error; the convergence order is asserted separately (factor >= 3 per doubling, 4 expected).  The trapped
fraction has no closed form here: it is checked against the same definition at much higher resolution (1025 points,
256 nodes in lambda; measured difference 1.4e-5) and, independently, against TokaMaker's own ``sauter_fc`` in
``test_TokaMaker_kinetic_gfile_geometry_solver``.
"""
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium, write_geqdsk
from OpenFUSIONToolkit.TokaMaker.kinetic.gfile_geometry import gfile_geometry

MU0 = 4.0e-7 * np.pi
R0, KAPPA, S, F0 = 1.7, 1.5, 0.05, 3.4          # m, -, Wb/rad/m^4, T m
BZ = 4.0 / KAPPA ** 2
C_B = (2.2 ** 2 - R0 ** 2) ** 2                  # boundary level: outboard midplane at R = 2.2 m
PPRIME = -S * (8.0 + 2.0 * BZ) / MU0             # dp/dpsi of the file (flux increasing outward)


def _psi(R, Z):
    return S * ((R ** 2 - R0 ** 2) ** 2 + BZ * R ** 2 * Z ** 2)


def solovev_raw(n, sign=1.0, cocos11=False):
    """g-file dict of the Solov'ev equilibrium on an n x n grid; ``sign=-1`` flips the flux (and p', the stored
    flux values); ``cocos11`` stores the flux in Wb (times 2 pi) and p' per Wb."""
    pad = 0.15
    rmin, zmax = np.sqrt(R0 ** 2 - np.sqrt(C_B)), 1.1 * np.sqrt(C_B / (BZ * R0 ** 2))
    R = np.linspace(rmin - pad, 2.2 + pad, n)
    Z = np.linspace(-zmax - pad, zmax + pad, n)
    RR, ZZ = np.meshgrid(R, Z)
    th = np.linspace(0.0, 2.0 * np.pi, 401)[:-1]
    u = R0 ** 2 + np.sqrt(C_B) * np.cos(th)
    zb = np.sign(np.sin(th)) * np.sqrt(np.clip((C_B - (u - R0 ** 2) ** 2) / (BZ * u), 0.0, None))
    k = 2.0 * np.pi if cocos11 else 1.0
    x = np.linspace(0.0, 1.0, n)
    return dict(NW=n, NH=n, RDIM=R[-1] - R[0], ZDIM=Z[-1] - Z[0], RCENTR=R0, RLEFT=R[0], ZMID=0.0, RMAXIS=R0,
                ZMAXIS=0.0, SIMAG=0.0, SIBRY=sign * k * S * C_B, BCENTR=F0 / R0, CURRENT=1.0e6,
                FPOL=np.full(n, F0), PRES=-PPRIME * S * C_B * (1.0 - x), FFPRIM=np.zeros(n),
                PPRIME=np.full(n, sign * PPRIME / k), PSIRZ=sign * k * _psi(RR, ZZ), QPSI=np.ones(n),
                RBBBS=np.sqrt(u), ZBBBS=zb, NBBBS=th.size, RLIM=np.array([R[0], R[-1], R[-1], R[0]]),
                ZLIM=np.array([Z[0], Z[0], Z[-1], Z[-1]]), LIMITR=4)


_GX, _GW = np.polynomial.legendre.leggauss(200)


def _integrals(c):
    th, wt = 0.5 * np.pi * _GX, 0.5 * np.pi * _GW
    u = R0 ** 2 + np.sqrt(c) * np.sin(th)
    zm = np.sqrt(c) * np.cos(th) / np.sqrt(BZ * u)
    du = np.sqrt(c) * np.cos(th) * wt
    return np.array([2 * np.pi * np.sum(zm * du), 2 * np.pi * np.sum(np.sqrt(u) * zm * du),
                     2 * np.pi * np.sum(zm / np.sqrt(u) * du), F0 * np.sum(zm / u * du)])


def reference(psi_n):
    """Exact volume, <R>, <1/R>, dV/dpsi and rho at psi_N (module docstring)."""
    out = []
    phib = _integrals(C_B)[3]
    for x in np.atleast_1d(psi_n):
        c, h = x * C_B, 1e-6 * C_B
        i0 = _integrals(c)
        di = (_integrals(c + h) - _integrals(c - h)) / (2 * h)
        out.append(dict(V=i0[0], avg_r=di[1] / di[0], avg_inv_r=di[2] / di[0], vp=di[0] / S, rho=np.sqrt(i0[3] / phib)))
    return out


def errors(g, every=7):
    sel = slice(0, None, every)
    ref = reference(g.psi_n[sel])
    vp = np.array([2 * np.pi * w.sum() for w in g.surface_w])[sel]
    rel = lambda a, key: float(np.max(np.abs(np.asarray(a) / np.array([r[key] for r in ref]) - 1.0)))  # noqa: E731
    return dict(avg_r=rel(g.avg_r[sel], "avg_r"), avg_inv_r=rel(g.avg_inv_r[sel], "avg_inv_r"),
                rho=rel(g.rho_n[sel], "rho"), vp=rel(vp, "vp"),
                jphi=float(np.max(np.abs(g.jphi(g.psi_n[sel]) / np.array([-PPRIME * r["avg_r"] for r in ref]) - 1.0))))


@pytest.fixture(scope="module")
def geo():
    return gfile_geometry(GEQDSKEquilibrium.from_raw(solovev_raw(129)))


def test_against_analytic_at_default_resolution(geo):
    e = errors(geo)
    assert e["avg_r"] < 1e-5 and e["avg_inv_r"] < 1e-6 and e["rho"] < 5e-6, e
    assert e["jphi"] < 1e-5 and e["vp"] < 2e-4, e


def test_second_order_in_points_per_surface():
    eq = GEQDSKEquilibrium.from_raw(solovev_raw(129))
    e = [errors(gfile_geometry(eq, npts=n))["vp"] for n in (65, 129, 257)]
    assert e[0] / e[1] >= 3.0 and e[1] / e[2] >= 3.0, e


def test_volume_on_the_rho_grid(geo):
    G = geo.geometry
    vol = np.concatenate(([0.0], np.cumsum(0.5 * (G.dvol_drho[1:] + G.dvol_drho[:-1]) * np.diff(G.rho))))
    ref = reference([0.2, 0.5, 0.8])
    got = np.interp([r["rho"] for r in ref], G.rho, vol)
    # trapezoid rule on the 201-point rho grid: measured 8e-5
    assert np.max(np.abs(got / np.array([r["V"] for r in ref]) - 1.0)) < 3e-4


def test_trapped_fraction_converged(geo):
    hi = gfile_geometry(GEQDSKEquilibrium.from_raw(solovev_raw(129)), npts=1025, n_lambda=256, refine=8)
    G, H = geo.geometry, hi.geometry
    assert np.max(np.abs(G.trapped_fraction - H.trapped_fraction)) < 5e-5
    assert G.trapped_fraction[0] == 0.0 and np.all(np.diff(G.trapped_fraction) > 0)


def test_frame_and_cocos_independence(geo):
    x = np.linspace(0.0, 1.0, 11)
    for raw, cocos in ((solovev_raw(129, sign=-1.0), 1), (solovev_raw(129, cocos11=True), 11)):
        g = gfile_geometry(GEQDSKEquilibrium.from_raw(raw, cocos=cocos))
        assert np.allclose(g.jphi(x), geo.jphi(x), rtol=1e-9, atol=0.0)
        assert np.allclose(g.geometry.dvol_drho, geo.geometry.dvol_drho, rtol=1e-9, atol=1e-12)
        assert np.allclose(g.rho_n, geo.rho_n, rtol=1e-9, atol=0.0)
    assert np.all(geo.jphi(x) > 0)


def test_coordinates_and_field(geo):
    pts_r = np.array([R0 + 0.1, R0 + 0.3, 2.3, R0])     # the third point is outside the boundary
    pts_z = np.array([0.0, 0.2, 0.0, 0.0])
    rho = geo.rho_of_rz(pts_r, pts_z)
    pn = (_psi(pts_r[:2], pts_z[:2])) / (S * C_B)
    assert np.allclose(rho[:2], [r["rho"] for r in reference(pn)], rtol=1e-5)
    assert np.isnan(rho[2]) and rho[3] == pytest.approx(0.0, abs=1e-6)
    gr = 2 * S * (2 * pts_r * (pts_r ** 2 - R0 ** 2) + BZ * pts_r * pts_z ** 2)
    gz = 2 * S * BZ * pts_r ** 2 * pts_z
    b = np.sqrt((gr ** 2 + gz ** 2) / pts_r ** 2 + (F0 / pts_r) ** 2)
    assert np.allclose(geo.b_of_rz(pts_r, pts_z), b, rtol=1e-6)
    r, B, w = geo.field_surfaces()
    assert np.all(np.diff(r) > 0) and len(B) == len(w) == r.size
    assert all(np.all(b_ > 0) and np.all(w_ > 0) and b_.shape == w_.shape for b_, w_ in zip(B, w))


def test_field_components_in_the_files_cocos():
    """COCOS 1: ``B_R = psi_Z / R``, ``B_Z = -psi_R / R``, ``B_phi = F / R``; the same field from a COCOS 11 file
    (flux in Wb) and, with every sign reversed, from a file with the flux of the other sign."""
    R, Z = np.array([1.9, 2.0, 1.5]), np.array([0.1, -0.3, 0.2])
    psi_r = 2 * S * (2 * R * (R ** 2 - R0 ** 2) + BZ * R * Z ** 2)
    psi_z = 2 * S * BZ * R ** 2 * Z
    exact = np.column_stack((psi_z / R, F0 / R, -psi_r / R))
    for raw, cocos, sign in ((solovev_raw(129), 1, 1.0), (solovev_raw(129, cocos11=True), 11, 1.0),
                             (solovev_raw(129, sign=-1.0), 1, -1.0)):
        b = gfile_geometry(GEQDSKEquilibrium.from_raw(raw, cocos=cocos), npsi=8).field(R, Z)
        assert np.allclose(b[:, [0, 2]], sign * exact[:, [0, 2]], rtol=1e-6, atol=0.0)
        assert np.allclose(b[:, 1], exact[:, 1], rtol=1e-12, atol=0.0)        # F constant: round-off of its spline


def test_reads_a_file_written_by_the_writer(tmp_path, geo):
    path = str(tmp_path / "solovev.geqdsk")
    write_geqdsk(solovev_raw(129), path)
    g = gfile_geometry(path)
    # the file stores 10 significant digits: the result agrees with the in-memory dict to that order
    assert np.allclose(g.avg_r, geo.avg_r, rtol=1e-7)
    assert np.allclose(g.geometry.trapped_fraction, geo.geometry.trapped_fraction, rtol=0.0, atol=1e-7)


def test_arguments_checked():
    eq = GEQDSKEquilibrium.from_raw(solovev_raw(33))
    for kw in (dict(npsi=2), dict(refine=0), dict(npts=8), dict(n_lambda=2.5), dict(psi_pad_edge=0.0)):
        with pytest.raises(ValueError):
            gfile_geometry(eq, **kw)
    with pytest.raises(ValueError):
        gfile_geometry(eq).jphi([1.1])
