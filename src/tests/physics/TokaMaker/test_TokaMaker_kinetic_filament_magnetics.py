#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, the synthetic flux-loop and probe signals against the closed-form field
of a toroidal current loop.

A circular loop of radius ``a`` at height ``z0`` carrying the current ``I`` along +phi of the right-handed
``(R, phi, Z)`` frame has the vector potential (J. D. Jackson, Classical Electrodynamics, 3rd ed., Sec. 5.5; W. R.
Smythe, Static and Dynamic Electricity, Sec. 7.10), with ``zeta = Z - z0`` and ``m = 4 a R / ((a + R)^2 + zeta^2)``,

    A_phi = (mu0 I / (pi sqrt(m))) sqrt(a / R) ((1 - m/2) K(m) - E(m)),

``K``, ``E`` the complete elliptic integrals of parameter ``m`` (``scipy.special.ellipk`` / ``ellipe``), and

    B_R = mu0 I zeta / (2 pi R sqrt((a + R)^2 + zeta^2)) (-K + (a^2 + R^2 + zeta^2) / ((a - R)^2 + zeta^2) E),
    B_Z = mu0 I / (2 pi sqrt((a + R)^2 + zeta^2)) (K + (a^2 - R^2 - zeta^2) / ((a - R)^2 + zeta^2) E).

The flux through a coaxial toroidal loop at ``(R, Z)`` is ``2 pi R A_phi`` with the normal of the loop's surface
along +Z (Stokes, the loop run along +phi).  IMAS ``magnetics.flux_loop[:].flux`` is defined with that normal
directed downwards (data dictionary 3: "Z component of normal to loop is directed downwards"), so the measured
loop flux is ``-2 pi R A_phi``.

The solver side: a TokaMaker object on an in-code mesh whose only current is one coil of 2 cm x 2 cm cross section
(uniform current density, as TokaMaker distributes a coil current), solved in vacuum (``vac_solve``, free-boundary
Green's function boundary condition).  The reference integrates the loop formulas over that cross section
(6 x 6 Gauss-Legendre points), so the finite cross section is not an error of the comparison; what remains is the
finite-element error of the vacuum solve.

Checked, on three rings of 8 points 5, 10 and 30 cm from the coil center:
(a) the reference itself: the closed-form B_R, B_Z equal the derivatives of ``R A_phi`` (central differences),
    and B_Z on the loop's axis is the textbook ``mu0 I a^2 / (2 (a^2 + zeta^2)^(3/2))``;
(b) ``diagnostics.flux_loop`` equals ``-2 pi R A_phi`` (sign and magnitude: this pins the factor between
    TokaMaker's flux per radian and the measured loop flux, ``diagnostics.PSI_TM_TO_IMAS``, without restating it);
(c) ``diagnostics.bpol_probe`` with normals along R and along Z equals B_R and B_Z (sign and magnitude);
(d) ``diagnostics.pf_current`` returns the coil current that was set.
The tolerances are stated at the bounds below with the measured errors.

``OFT_env`` is a per-process singleton, so the solve runs in one child interpreter that writes JSON.
"""
import json
import os
import sys

import numpy as np
import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import kinetic_fit_testing as B  # noqa: E402

MU0 = 4.0e-7 * np.pi
#: Coil: center (R, Z) [m], side [m], current [A].
_COIL = (0.9, 0.3, 0.02, 1.0e4)
#: Evaluation rings: distances [m] from the coil center, 8 angles each.
_DIST = (0.05, 0.10, 0.30)
_ANGLES = np.linspace(0.0, 2.0 * np.pi, 8, endpoint=False) + 0.1
#: Mesh resolution [m] of the vacuum region and of the coil.
_DX_AIR, _DX_COIL = 0.01, 0.004
#: Bounds per ring, on max |model - reference| / max |reference| over the ring: the finite-element error of the
#: vacuum solve (order 2) at this resolution, with margin.  Measured (rings 5, 10, 30 cm): flux 2.9e-5, 8.7e-6,
#: 9.4e-6; B_R 5.5e-3, 1.5e-3, 1.6e-4; B_Z 5.3e-3, 1.4e-3, 1.6e-4 (the field, a derivative of the flux, carries the
#: larger error, largest on the ring nearest the coil).  A sign error gives 2, a missing or extra factor 2 pi at
#: least 0.84.
_FLUX_REL = 2.0e-4
_FIELD_REL = 1.0e-2


def loop_rapsi(R, Z, a, z0, current):
    """``R A_phi`` [Wb/rad] of a circular loop (module docstring)."""
    from scipy.special import ellipe, ellipk
    zeta = Z - z0
    m = 4.0 * a * R / ((a + R) ** 2 + zeta ** 2)
    a_phi = MU0 * current / (np.pi * np.sqrt(m)) * np.sqrt(a / R) * ((1.0 - 0.5 * m) * ellipk(m) - ellipe(m))
    return R * a_phi


def loop_field(R, Z, a, z0, current):
    """``(B_R, B_Z)`` [T] of a circular loop (module docstring)."""
    from scipy.special import ellipe, ellipk
    zeta = Z - z0
    s = (a + R) ** 2 + zeta ** 2
    m = 4.0 * a * R / s
    k, e = ellipk(m), ellipe(m)
    d = (a - R) ** 2 + zeta ** 2
    c = MU0 * current / (2.0 * np.pi * np.sqrt(s))
    return c * zeta / R * (-k + (a ** 2 + R ** 2 + zeta ** 2) / d * e), c * (k + (a ** 2 - R ** 2 - zeta ** 2) / d * e)


def points():
    rc, zc = _COIL[:2]
    return np.array([(rc + d * np.cos(t), zc + d * np.sin(t)) for d in _DIST for t in _ANGLES])


def reference(pts):
    """Loop flux ``-2 pi R A_phi`` (IMAS orientation) and ``(B_R, B_Z)`` of the coil's square cross section, uniform
    current density."""
    rc, zc, w, cur = _COIL
    x, wq = np.polynomial.legendre.leggauss(6)
    flux, br, bz = np.zeros(len(pts)), np.zeros(len(pts)), np.zeros(len(pts))
    for xi, wi in zip(x, wq):
        for xj, wj in zip(x, wq):
            a, z0, i_f = rc + 0.5 * w * xi, zc + 0.5 * w * xj, cur * 0.25 * wi * wj
            flux -= 2.0 * np.pi * loop_rapsi(pts[:, 0], pts[:, 1], a, z0, i_f)
            f = loop_field(pts[:, 0], pts[:, 1], a, z0, i_f)
            br += f[0]
            bz += f[1]
    return flux, br, bz


def child(out):
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    from OpenFUSIONToolkit.TokaMaker.kinetic import diagnostics as D
    from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
    rc, zc, w, cur = _COIL
    dom = gs_Domain(rextent=1.6, zextents=[-0.6, 1.0])
    dom.define_region("air", _DX_AIR, "boundary")
    dom.define_region("plasma", _DX_AIR, "plasma")
    dom.define_region("coil1", _DX_COIL, "coil")
    dom.add_rectangle(0.4, -0.3, 0.2, 0.2, "plasma")
    dom.add_rectangle(rc, zc, w, w, "coil1")
    pts_m, lc, reg = dom.build_mesh()
    env = OFT_env(nthreads=1)
    gs = TokaMaker(env)
    gs.setup_model(pts_m, lc, reg=reg, cond_dict=dom.get_conductors(), coil_dict=dom.get_coils(), order=2)
    name = list(gs.coil_sets)[0]
    gs.set_coil_currents({name: cur})
    eq = gs.vac_solve()
    p = points()
    geo = dict(r=p[:, 0], z=p[:, 1])
    ones, zeros = np.ones(len(p)), np.zeros(len(p))
    rec = dict(n_cells=int(lc.shape[0]), coil=name, points=p,
               flux=D.flux_loop(eq, geo).value, flux_reason=D.flux_loop(eq, geo).reason,
               b_r=D.bpol_probe(eq, dict(geo, direction_r=ones, direction_z=zeros)).value,
               b_z=D.bpol_probe(eq, dict(geo, direction_r=zeros, direction_z=ones)).value,
               pf=D.pf_current(eq, dict(coil_names=[name])).value)
    with open(out, "w") as fh:
        json.dump(B._jsonable(rec), fh, indent=1)


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    try:
        return B.run_child(__file__, tmp_path_factory.mktemp("kinetic_filament"), timeout=1200)
    except RuntimeError as exc:
        pytest.fail(str(exc))


def test_reference_field_is_the_curl_of_the_reference_potential():
    p = points()
    h = 1.0e-5
    rc, zc, _w, cur = _COIL
    br, bz = loop_field(p[:, 0], p[:, 1], rc, zc, cur)
    f = lambda r, z: loop_rapsi(r, z, rc, zc, cur)                                # noqa: E731
    br_fd = -(f(p[:, 0], p[:, 1] + h) - f(p[:, 0], p[:, 1] - h)) / (2.0 * h) / p[:, 0]
    bz_fd = (f(p[:, 0] + h, p[:, 1]) - f(p[:, 0] - h, p[:, 1])) / (2.0 * h) / p[:, 0]
    scale = np.max(np.hypot(br, bz))
    assert np.max(np.abs(br - br_fd)) < 1e-6 * scale and np.max(np.abs(bz - bz_fd)) < 1e-6 * scale
    # on the axis of the loop: B_Z = mu0 I a^2 / (2 (a^2 + zeta^2)^(3/2)) (the textbook limit)
    bz_axis = loop_field(np.array([1.0e-6]), np.array([zc + 0.2]), rc, zc, cur)[1][0]
    assert bz_axis == pytest.approx(MU0 * cur * rc ** 2 / (2.0 * (rc ** 2 + 0.04) ** 1.5), rel=1e-6)


def ring_errors(model, ref):
    """max |model - ref| / max |ref| on each ring."""
    n = len(_ANGLES)
    m = np.asarray(model, float)
    return [float(np.max(np.abs(m[k * n:(k + 1) * n] - ref[k * n:(k + 1) * n])) / np.max(np.abs(ref[k * n:(k + 1) * n])))
            for k in range(len(_DIST))]


def test_flux_loop_is_the_loop_flux(result):
    p = np.asarray(result["points"], float)
    flux, _br, _bz = reference(p)
    assert all(r == "" for r in result["flux_reason"]), result["flux_reason"]
    err = ring_errors(result["flux"], flux)
    assert max(err) < _FLUX_REL, err


def test_probes_measure_the_loop_field(result):
    p = np.asarray(result["points"], float)
    _flux, br, bz = reference(p)
    e_r, e_z = ring_errors(result["b_r"], br), ring_errors(result["b_z"], bz)
    assert max(e_r) < _FIELD_REL and max(e_z) < _FIELD_REL, (e_r, e_z)


def test_coil_current_reads_back(result):
    assert result["pf"] == pytest.approx([_COIL[3]], rel=1e-12)


if __name__ == "__main__":
    child(sys.argv[1])
