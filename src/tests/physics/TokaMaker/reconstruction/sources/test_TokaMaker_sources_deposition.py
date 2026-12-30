#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, binning and smoothing of beam births on the rho grid (eqs. B9-B10 of the beam
# module) against analytic depositions, and the power balance of a beam through the axis integrated independently of
# the module's own weights.  Synthetic circular geometry (V' proportional to rho); pure Python.
import numpy as np

from OpenFUSIONToolkit.TokaMaker.sources import IonSpecies, NeutralBeam, SimpleBeamModel
from OpenFUSIONToolkit.TokaMaker.sources import beam as bm

R0, A = 1.7, 0.6
C_V = 4 * np.pi ** 2 * R0 * A ** 2          # dV/drho = C_V rho for concentric circles (rho = r/a)
M = 200_000
RHO_B = (np.arange(M) + 0.5) / M            # birth positions: midpoints of M equal cells in rho


def _births(density):
    '''Point births that sample ``density`` (per volume) uniformly in volume: weight density * V' drho.'''
    return density(RHO_B) * C_V * RHO_B / M


def test_cloud_in_cell_keeps_a_uniform_deposition_uniform_at_the_axis():
    # every node of a uniform deposition is recovered, the axis included (divided by trapezoid weights in V the
    # axis node came out at 2/3)
    for n in (11, 51, 201):
        rho = np.linspace(0.0, 1.0, n)
        out, w = bm._bin(rho, C_V * rho, RHO_B, _births(np.ones_like)[None, :], 0.0)
        np.testing.assert_allclose(out[0], 1.0, rtol=1e-6)      # the M-point sampling of the births: ~3e-8
        np.testing.assert_allclose(out[0] @ w, C_V / 2, rtol=1e-9)        # int_0^1 C_V rho drho
    # a peaked deposition: the axis node to second order in the cell size (the old binning gave 0.656)
    rho = np.linspace(0.0, 1.0, 101)
    out, _ = bm._bin(rho, C_V * rho, RHO_B, _births(lambda r: 1 - r ** 2)[None, :], 0.0)
    assert abs(out[0, 0] - 1.0) < (rho[1] - rho[0]) ** 2


def test_smoothing_conserves_the_volume_integral_and_keeps_a_uniform_deposition_uniform():
    for n, width in ((101, 0.05), (201, 0.05), (201, 0.12)):
        rho = np.linspace(0.0, 1.0, n)
        out, w = bm._bin(rho, C_V * rho, RHO_B, _births(np.ones_like)[None, :], width)
        # with the axis-mirrored Gaussian normalized per birth: 0.63 on axis, 0.74 at rho 0.05, 0.71 at the edge
        np.testing.assert_allclose(out[0], 1.0, rtol=1e-6)
        np.testing.assert_allclose(out[0] @ w, C_V / 2, rtol=1e-9)
    # a non-circular V' (not linear in rho): still exactly uniform and conserving on the grid
    rho = np.linspace(0.0, 1.0, 101)
    vp = C_V * rho * (1 + 0.3 * rho ** 2)
    uniform = np.ones((1, rho.size))
    smoothed = uniform @ bm.smoothing_operator(rho, vp, 0.05).T
    np.testing.assert_allclose(smoothed, 1.0, rtol=1e-10)
    peaked = np.exp(-rho ** 2 / 0.02)[None, :]
    w = bm.volume_weights(rho, vp)
    np.testing.assert_allclose((peaked @ bm.smoothing_operator(rho, vp, 0.05).T) @ w, peaked @ w, rtol=1e-11)


def test_smoothing_is_the_two_dimensional_gaussian_blur_near_the_axis():
    # V' proportional to rho: the smoothing is the 2-D Gaussian blur of width sigma in the poloidal plane, so a 2-D
    # Gaussian deposition of width a stays a 2-D Gaussian: n(rho) = a^2/(a^2+sigma^2) exp(-rho^2 / 2(a^2+sigma^2))
    a, sigma = 0.15, 0.05
    rho = np.linspace(0.0, 1.0, 201)
    births = _births(lambda r: np.exp(-r ** 2 / (2 * a ** 2)))
    out, w = bm._bin(rho, C_V * rho, RHO_B, births[None, :], sigma)
    s2 = a ** 2 + sigma ** 2
    exact = a ** 2 / s2 * np.exp(-rho ** 2 / (2 * s2))
    inner = rho <= 0.6                     # the analytic form ignores the edge, where both are below 1e-4
    np.testing.assert_allclose(out[0][inner], exact[inner], rtol=0, atol=5e-4)
    # the known integral of the deposition, C_V a^2 (1 - exp(-1/(2 a^2))), is conserved
    np.testing.assert_allclose(out[0] @ w, C_V * a ** 2 * (1 - np.exp(-1 / (2 * a ** 2))), rtol=1e-8)


def _plasma(rho):
    ne, te = 5e19 * (1 - 0.8 * rho ** 2), 3000.0 * (1 - 0.9 * rho ** 2) + 50
    nc = 0.015 * ne
    ions = [IonSpecies("D", 2.0, 1.0, ne - 6 * nc), IonSpecies("C", 12.0, 6.0, nc)]
    return ne, te, ions, (ions[0].n + 36 * nc) / ne


def _rho_of_rz(R, Z):
    r = np.sqrt((R - R0) ** 2 + Z ** 2) / A
    return np.where(r <= 1.0, r, np.nan)


def _independent_volume_integral(rho, f):
    '''int f dV of the piecewise-linear interpolant of f with the exact V' = C_V rho, on a fine grid.'''
    x = np.linspace(0.0, 1.0, 400_001)
    g = np.interp(x, rho, f) * C_V * x
    return float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(x)))


def test_injected_power_is_deposited_plus_shine_through():
    # a beam aimed through the axis on a coarse grid: the heating integrated independently of the module's weights
    # plus the transmitted power equals the injected power (the heating is S E0 per component, eq. S12)
    rho = np.linspace(0.0, 1.0, 21)
    ne, te, ions, zeff = _plasma(rho)
    beam = NeutralBeam(name="b1", power=2.0e6, energy=80e3, A=2.0, Z=1.0, direction=1,
                       power_fractions=(0.6, 0.25, 0.15), tangency_radius=0.05, source_r=5.0, source_z=0.0,
                       vertical_angle=0.0)
    for width in (0.0, 0.05):
        s = SimpleBeamModel([beam], smoothing_width=width).compute(
            rho, time=0.0, ne=ne, te_ev=te, ions=ions, zeff=zeff, ft=np.zeros_like(rho), B0=2.0, R0=R0,
            dvol_drho=C_V * rho, rho_of_rz=_rho_of_rz)
        qe, qi = s.heating["b1"]
        deposited = _independent_volume_integral(rho, qe + qi)
        shine = np.asarray(s.meta["beams"]["b1"]["shine_through"])
        transmitted = float(np.sum(beam.p_frac * beam.power * shine))
        assert 0.01 < transmitted / beam.power < 0.9
        np.testing.assert_allclose(deposited + transmitted, beam.power, rtol=1e-6)
    # the same balance per component in particles: births + transmitted neutrals = launched neutrals
    dep = bm.pencil_beam_deposition(beam, _rho_of_rz, rho, C_V * rho, ne, te, [(ions[0].n, 1.0)],
                                    [(ions[1].n, 6.0)], smoothing_width=0.0)
    for k in range(3):
        np.testing.assert_allclose(_independent_volume_integral(rho, dep.births[k])
                                   + beam.particle_rates[k] * dep.shine_through[k], beam.particle_rates[k], rtol=1e-6)
