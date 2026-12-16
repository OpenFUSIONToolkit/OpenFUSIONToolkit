#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""EFIT AA1GAM..AA7GAM -> IMAS 9-coefficient mapping (synthetic values), and the sign and convention of the
coefficient form against the polarization of the motional Stark light computed from the geometry.

Geometry of the convention check: the chord's point in the midplane at toroidal angle 0, local right-handed frame
``(R, phi, Z)``.  The beam moves horizontally along ``u = (cos a, sin a, 0)`` (angle ``a`` from +R toward +phi), the
line of sight is horizontal along ``s = (cos b, sin b, 0)``.  The field in the beam frame is ``E = v u x B +
E_lab`` with ``E_lab = (E_R, 0, E_Z)``.  Seen along ``s``, the plane of the image has the horizontal unit vector
``h = (-sin b, cos b, 0)`` and the vertical unit vector ``Z``; the sigma light is polarized perpendicular to the
projection of ``E`` on that plane, and gamma is its angle from ``h`` toward ``Z``:
``tan(gamma) = -(E . h) / (E . Z)``.  Written out,

    E . h = -v cos(a - b) B_Z - sin(b) E_R,      E . Z = v (cos(a) B_phi - sin(a) B_R) + E_Z,

which is the EFIT form with ``A1 = cos(a - b)``, ``A2 = cos a``, ``A3 = -sin a``, ``A4 = 0``, ``A5 = sin(b) / v``,
``A6 = 1 / v``, ``A7 = 0``.  The test computes ``E`` and the angle with vector algebra (``numpy.cross`` and
projections) and compares with the package's coefficient form, so a swapped coefficient slot or sign shows.

The E_r correction (``mse_er_correction``) is checked on synthetic chords: angles made by the coefficient form with
an electric field and corrected with the same field return the angle of the same magnetic field without one, to
round-off (a few operations on values of order one: about 1e-15; the bound 1e-12 leaves three decades); with no
electric field the measured value is returned unchanged; chords with only A1, A2 and A5 give the first-order form.
"""
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import mse_er_correction, mse_from_field
from OpenFUSIONToolkit.TokaMaker.kinetic.measurements import (efit_to_imas_coefficients,
                                           imas_to_efit_coefficients, tan_gamma_imas)


def _efit_tan(A, b_r, b_z, b_phi, e_r, e_z):
    """The EFIT form written out independently of the mapping."""
    num = A[1] * b_z + A[5] * e_r
    den = A[2] * b_phi + A[3] * b_r + A[4] * b_z + A[6] * e_z + A[7] * e_r
    return num / den


def test_order_matches_dd_documentation():
    c = efit_to_imas_coefficients(1.0, 2.0, 3.0, 4.0, 5.0, 6.0, 7.0)
    # numerator BZ, BR, Bphi, ER ; denominator BZ, BR, Bphi, ER, EZ
    np.testing.assert_array_equal(c, [[1.0, 0.0, 0.0, 5.0, 4.0, 3.0, 2.0, 7.0, 6.0]])


def test_forward_model_agrees_with_efit_form():
    rng = np.random.default_rng(3)
    n = 50
    A = {i: rng.normal(size=n) for i in range(1, 8)}
    A[2] = A[2] + 3.0  # keep the denominator away from zero
    b_r, b_z, b_phi = rng.normal(size=(3, n)) * [[0.2], [0.3], [2.0]]
    e_r, e_z = rng.normal(size=(2, n)) * 1e4
    c = efit_to_imas_coefficients(A[1], A[2], A[3], A[4], A[5], A[6], A[7])
    np.testing.assert_allclose(tan_gamma_imas(c, b_r, b_z, b_phi, e_r, e_z),
                               _efit_tan(A, b_r, b_z, b_phi, e_r, e_z), rtol=1e-12)


def test_missing_coefficients_are_zero_and_inverse_round_trips():
    a1, a2, a3, a4 = (np.array([0.1, 0.2]) * k for k in (1, 2, 3, 4))
    c = efit_to_imas_coefficients(a1, a2, a3, a4)
    assert c.shape == (2, 9)
    np.testing.assert_array_equal(c[:, [1, 2, 3, 7, 8]], 0.0)
    back = imas_to_efit_coefficients(c)
    for k, v in (("A1", a1), ("A2", a2), ("A3", a3), ("A4", a4)):
        np.testing.assert_array_equal(back[k], v)


@pytest.mark.parametrize("k", [1, 2])
def test_br_and_bphi_numerators_have_no_efit_slot(k):
    c = np.zeros((1, 9))
    c[0, k] = 1.0
    with pytest.raises(ValueError, match="B_R or B_phi"):
        imas_to_efit_coefficients(c)


def _sigma_tan_gamma(a, b, v, B_rphiz, e_r=0.0, e_z=0.0):
    """tan(gamma) of the sigma light from the geometry (module docstring), by vector algebra."""
    u = np.array([np.cos(a), np.sin(a), 0.0])
    h = np.array([-np.sin(b), np.cos(b), 0.0])
    zhat = np.array([0.0, 0.0, 1.0])
    E = v * np.cross(u, np.asarray(B_rphiz, float)) + np.array([e_r, 0.0, e_z])
    return -float(E @ h) / float(E @ zhat)


def _coefficients(a, b, v):
    return efit_to_imas_coefficients(np.cos(a - b), np.cos(a), -np.sin(a), 0.0, np.sin(b) / v, 1.0 / v, 0.0)


def test_one_chord_by_hand():
    # radial beam (a = 0), sight line 60 degrees from +R toward +phi (b = pi/3): A1 = cos(-60 deg) = 0.5, A2 = 1,
    # A3 = 0, so tan(gamma) = 0.5 B_Z / B_phi; with B_Z = 0.3 T and B_phi = -2.0 T: tan(gamma) = 0.5 * 0.3 / (-2.0)
    # = -0.075
    a, b, v = 0.0, np.pi / 3.0, 1.0
    B = (0.1, -2.0, 0.3)                                   # (B_R, B_phi, B_Z) [T]
    assert _sigma_tan_gamma(a, b, v, B) == pytest.approx(-0.075, rel=1e-14)
    c = _coefficients(a, b, v)
    assert float(tan_gamma_imas(c, b_r=0.1, b_z=0.3, b_phi=-2.0)[0]) == pytest.approx(-0.075, rel=1e-14)
    gamma = float(mse_from_field(np.array([B]), c)[0])
    assert gamma == pytest.approx(np.arctan(-0.075), rel=1e-14) and gamma < 0.0


@pytest.mark.parametrize("a,b", [(0.3, -0.5), (1.1, 0.4), (-0.7, 1.2), (2.0, 0.1)])
def test_coefficient_form_is_the_sigma_polarization_of_the_geometry(a, b):
    v = 2.5e6                                              # beam speed [m/s]
    rng = np.random.default_rng(11)
    for _ in range(20):
        B = rng.normal(size=3) * (0.3, 2.0, 0.3)
        B[1] = np.copysign(abs(B[1]) + 1.0, B[1])         # a toroidal field of either sign, away from zero
        e_r, e_z = rng.normal(size=2) * 3.0e4
        ref = _sigma_tan_gamma(a, b, v, B, e_r, e_z)
        c = _coefficients(a, b, v)
        got = float(mse_from_field(np.array([B]), c, e_r=e_r, e_z=e_z, quantity="tan_polarisation_angle")[0])
        assert got == pytest.approx(ref, rel=1e-10)


def test_signs_follow_the_field():
    """Reversing B_Z reverses gamma; reversing the poloidal field and the toroidal field together leaves it (no E);
    the stated orientation map (sign_pol, sign_tor) acts as reversing those components of the field."""
    a, b, v = 0.4, -0.3, 1.0
    c = _coefficients(a, b, v)
    B = np.array([0.05, 1.8, 0.25])
    g = float(mse_from_field(B[None, :], c)[0])
    assert float(mse_from_field((B * (1, 1, -1))[None, :], c)[0]) == pytest.approx(-g, rel=1e-14)
    assert float(mse_from_field((-B)[None, :], c)[0]) == pytest.approx(g, rel=1e-14)
    for sp, st in ((-1.0, 1.0), (1.0, -1.0), (-1.0, -1.0)):
        mapped = float(mse_from_field(B[None, :], c, sign_pol=sp, sign_tor=st)[0])
        assert mapped == pytest.approx(float(mse_from_field((B * (sp, st, sp))[None, :], c)[0]), rel=1e-14)
        assert mapped == pytest.approx(np.arctan(_sigma_tan_gamma(a, b, v, B * (sp, st, sp))), rel=1e-12)


def _chords(n, rng, full):
    """n synthetic chords: EFIT-form coefficients near those of a tangential beam view, or (full) all 9 IMAS
    coefficients; fields of a tokamak edge-to-core range, E_R and E_Z up to 50 kV/m."""
    if full:
        c = rng.uniform(-0.3, 0.3, size=(n, 9))
        c[:, 0] = rng.uniform(0.6, 1.0, n)
        c[:, 6] = rng.uniform(0.6, 1.0, n)
        c[:, 3] = rng.uniform(-2e-6, 2e-6, n)
        c[:, 7:9] = rng.uniform(-2e-6, 2e-6, size=(n, 2))
    else:
        c = np.array([efit_to_imas_coefficients(rng.uniform(0.6, 1.0), rng.uniform(0.6, 1.0), rng.uniform(-0.3, 0.3),
                                                rng.uniform(-0.05, 0.05), rng.uniform(-2e-6, 2e-6),
                                                rng.uniform(-2e-6, 2e-6), rng.uniform(-1e-7, 1e-7)) for _ in range(n)])
    B = np.column_stack((rng.uniform(-0.3, 0.3, n), rng.choice([-1.0, 1.0], n) * rng.uniform(1.0, 2.5, n),
                         rng.uniform(-0.4, 0.4, n)))
    return c, B, rng.uniform(-5e4, 5e4, n), rng.uniform(-5e4, 5e4, n)


@pytest.mark.parametrize("full", [False, True])
@pytest.mark.parametrize("quantity", ["polarisation_angle", "tan_polarisation_angle"])
def test_er_correction_recovers_the_angle_without_electric_field(full, quantity):
    rng = np.random.default_rng(7)
    c, B, er, ez = _chords(200, rng, full)
    measured = mse_from_field(B, c, er, ez, quantity=quantity)
    clean = mse_from_field(B, c, 0.0, 0.0, quantity=quantity)
    got = mse_er_correction(measured, c, B, er, ez, quantity=quantity)
    assert np.max(np.abs(got - clean)) < 1e-12
    assert np.max(np.abs(measured - clean)) > 1e-3          # the electric field matters at this size


def test_er_correction_is_the_identity_without_electric_field():
    rng = np.random.default_rng(11)
    c, B, _, _ = _chords(50, rng, True)
    measured = mse_from_field(B, c, 0.0, 0.0)
    assert np.array_equal(mse_er_correction(measured, c, B, 0.0), measured)
    assert np.array_equal(mse_er_correction(measured, c, B, np.zeros(50), np.zeros(50)), measured)


def test_er_correction_first_order_form_for_a1_a2_a5_chords():
    rng = np.random.default_rng(3)
    n = 40
    a1, a2, a5 = rng.uniform(0.6, 1.0, n), rng.uniform(0.6, 1.0, n), rng.uniform(-2e-6, 2e-6, n)
    c = np.array([efit_to_imas_coefficients(x, y, 0.0, 0.0, z, 0.0, 0.0) for x, y, z in zip(a1, a2, a5)])
    B = np.column_stack((rng.uniform(-0.3, 0.3, n), rng.uniform(1.0, 2.5, n), rng.uniform(-0.4, 0.4, n)))
    er = rng.uniform(-5e4, 5e4, n)
    t = mse_from_field(B, c, er, 0.0, quantity="tan_polarisation_angle")
    got = mse_er_correction(t, c, B, er, quantity="tan_polarisation_angle")
    assert np.max(np.abs(got - (t - a5 * er / (a2 * B[:, 1])))) < 1e-12


def test_er_correction_checks_its_inputs():
    c, B = np.ones((2, 9)), np.ones((2, 3))
    with pytest.raises(ValueError):
        mse_er_correction([0.1, 0.2], c, B, 1.0, quantity="angle")
    with pytest.raises(ValueError):
        mse_er_correction([0.1, 0.2, 0.3], c, B, 1.0)
