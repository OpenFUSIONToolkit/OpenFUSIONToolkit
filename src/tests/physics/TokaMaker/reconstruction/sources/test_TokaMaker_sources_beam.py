#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, built-in beam model (attenuation, conservation, energy fractions, input
# refusals).  Synthetic circular geometry; no device data; pure Python.
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.sources import BeamOptics, IonSpecies, NeutralBeam, SimpleBeamModel
from OpenFUSIONToolkit.TokaMaker.sources import beam as bm
from OpenFUSIONToolkit.TokaMaker.sources.conventions import E_CHARGE, M_AMU

_trapezoid = getattr(np, "trapezoid", None) or np.trapz      # numpy 2 / numpy 1 name of the same integrator

R0, A = 1.7, 0.6
RHO = np.linspace(0.0, 1.0, 101)
DV = 4 * np.pi ** 2 * R0 * A ** 2 * RHO          # dV/drho of concentric circles (rho = r/a)


def rho_of_rz(R, Z):
    r = np.sqrt((R - R0) ** 2 + Z ** 2) / A
    return np.where(r <= 1.0, r, np.nan)


def _plasma(ne0=5e19, te0=3000.0, uniform=False):
    if uniform:
        ne, te = np.full(RHO.size, ne0), np.full(RHO.size, te0)
    else:
        ne, te = ne0 * (1 - 0.8 * RHO ** 2), te0 * (1 - 0.9 * RHO ** 2) + 50
    nc = 0.015 * ne
    ions = [IonSpecies("D", 2.0, 1.0, ne - 6 * nc), IonSpecies("C", 12.0, 6.0, nc)]
    zeff = (ions[0].n + 36 * nc) / ne
    return ne, te, ions, zeff


def _beam(**kw):
    d = dict(name="b1", power=2.0e6, energy=80e3, A=2.0, Z=1.0, direction=1, power_fractions=(0.7, 0.2, 0.1),
             tangency_radius=1.2, source_r=5.0, source_z=0.0, vertical_angle=0.0)
    d.update(kw)
    return NeutralBeam(**d)


def test_energy_fractions_hand_computed():
    # current (particle) fractions c = (1/2, 3/10, 1/5): eq. B1 gives p_k ~ c_k / k = (1/2, 3/20, 1/15), i.e.
    # p = (30, 9, 4) / 43; the particle rates Gamma_k = p_k P / (e E / k) are then in the ratio of c
    c = (0.5, 0.3, 0.2)
    p = np.array([30.0, 9.0, 4.0]) / 43.0
    np.testing.assert_allclose(bm.power_fractions_from_current(c), p, rtol=1e-14)
    np.testing.assert_allclose(bm.current_fractions_from_power(p), c, rtol=1e-14)
    b = _beam(power_fractions=None, current_fractions=c)
    np.testing.assert_allclose(b.p_frac, p, rtol=1e-14)
    gamma_full = (30.0 / 43.0) * b.power / (E_CHARGE * b.energy)
    np.testing.assert_allclose(b.particle_rates, gamma_full * np.array([1.0, 0.6, 0.4]), rtol=1e-14)
    np.testing.assert_allclose(b.particle_rates / b.particle_rates.sum(), c, rtol=1e-14)
    # a beam given by its power fractions keeps them and has the current fractions of eq. B2
    b2 = _beam(power_fractions=tuple(p))
    np.testing.assert_allclose(b2.c_frac, c, rtol=1e-14)
    np.testing.assert_allclose(b2.particle_rates, b.particle_rates, rtol=1e-14)
    with pytest.raises(ValueError):
        _beam(power_fractions=(0.7, 0.2, 0.2))
    with pytest.raises(ValueError):
        _beam(current_fractions=(0.5, 0.3, 0.2))           # both given


def test_volume_integral_is_the_correctly_rounded_sum():
    '''The volume integral is the correctly rounded sum of the products f_j w_j (computed here exactly with
    fractions), so it does not depend on the order of the terms or the memory layout; a profile on another grid
    is refused'''
    from fractions import Fraction
    w = bm.volume_weights(RHO, DV)
    rng = np.random.default_rng(7)
    for _ in range(200):
        f = rng.uniform(0.0, 1.0e19, RHO.size)
        exact = sum(Fraction(float(p)) for p in f * w)
        assert bm.volume_integral(RHO, DV, f) == float(exact)
        assert bm.volume_integral(RHO, DV, np.repeat(f, 2)[1::2]) == float(exact)
    with pytest.raises(ValueError):
        bm.volume_integral(RHO, DV, np.ones(RHO.size + 1))


def test_non_hydrogenic_beams_are_refused():
    for A, Z in ((4.0, 2.0), (4.0, 1.0), (2.0, 2.0), (7.0, 3.0)):
        with pytest.raises(ValueError, match="hydrogenic beams only"):
            _beam(A=A, Z=Z)
    for A in (1.0, 1.008, 2.0, 2.014, 3.016):
        assert _beam(A=A).A == A


def test_cross_section_clamps_are_counted_once_per_path_point():
    # a plasma whose T_e is below the fit's 1 eV floor everywhere: every path point inside is counted once, not once
    # per energy component; the E/3 component of a 270 eV hydrogen beam is below 0.1 keV/u (counted once)
    ne = np.full(RHO.size, 1e19)
    te = np.full(RHO.size, 0.5)
    ions = [IonSpecies("H", 1.0, 1.0, ne)]
    b = _beam(energy=270.0, A=1.0)
    log = {}
    dep = bm.pencil_beam_deposition(b, rho_of_rz, RHO, DV, ne, te, [(ne, 1.0)], [], clamp_log=log)
    inside = np.isfinite(rho_of_rz(dep.path["R"], dep.path["Z"]))
    assert log == {"te_clamped_points": int(inside.sum()), "proton_impact_zeroed_components": 1}
    s = SimpleBeamModel([b], smoothing_width=0.0).compute(RHO, time=0, ne=ne, te_ev=np.full(RHO.size, 2.0),
                                                          ions=ions, zeff=1.0, ft=0.2 * RHO, B0=2, R0=R0,
                                                          dvol_drho=DV, rho_of_rz=rho_of_rz)
    assert s.provenance.inputs["cross_section_clamps"] == {"te_clamped_points": 0,
                                                           "proton_impact_zeroed_components": 1}


def test_straight_beam_attenuation_matches_exp_minus_n_sigma_L():
    ne, te, ions, _ = _plasma(uniform=True)
    b = _beam(tangency_radius=1.5)
    dep = bm.pencil_beam_deposition(b, rho_of_rz, RHO, DV, ne, te, [(ions[0].n, 1.0)], [(ions[1].n, 6.0)],
                                    n_steps=40000)
    L = 2 * np.sqrt((R0 + A) ** 2 - 1.5 ** 2)           # midplane chord outside R0 - a < R_t
    xs = bm.FreyaCrossSections()
    for k, Ek in enumerate(b.energies):
        vb = np.sqrt(2 * Ek * E_CHARGE / (2.0 * M_AMU))
        lam = xs.inverse_mfp(Ek / 2.0, vb, ne[:1], te[:1], [(ions[0].n[:1], 1.0)], [(ions[1].n[:1], 6.0)])[0]
        assert abs(np.log(dep.shine_through[k]) / (-lam * L) - 1) < 2e-3


def test_particle_conservation_and_pitch():
    ne, te, ions, _ = _plasma()
    b = _beam()
    for width in (0.0, 0.08):
        dep = bm.pencil_beam_deposition(b, rho_of_rz, RHO, DV, ne, te, [(ions[0].n, 1.0)], [(ions[1].n, 6.0)],
                                        n_steps=20000, smoothing_width=width)
        for k in range(3):
            born = bm.volume_integral(RHO, DV, dep.births[k])
            assert abs(born + dep.shine_through[k] * b.particle_rates[k] - b.particle_rates[k]) \
                < 1e-9 * b.particle_rates[k]
        # xi0 = R_t / R at birth: bounded by R_t/(R0+a) and 1, and largest where R ~ R_t
        live = dep.births[0] > 1e-3 * dep.births[0].max()
        assert np.all(dep.xi0[0][live] >= 1.2 / (R0 + A) - 1e-9) and np.all(dep.xi0[0][live] <= 1 + 1e-12)


@pytest.mark.parametrize("n_rho, rt", [(101, 2.1), (201, 2.25)])
def test_smoothed_pencil_births_of_an_edge_grazing_beam(n_rho, rt):
    """An edge-grazing pencil beam with smoothing gives births and pitch moments in range, as the beamlet route does.

    The smoothing operator exp(-tau M^-1 K) has no negative entry, so a smoothed birth profile is >= 0 and
    |xi0| <= 1, -1/2 <= P2(xi0) <= 1 hold in exact arithmetic; round-off of the operator leaves cells about 1e-15
    of the peak below zero, or a ratio of two round-off sized numbers out of range, far from the births.  The pencil
    route holds them as the beamlet route does (births >= 0 after smoothing, the averages clipped to their ranges),
    so the model computes instead of refusing its own output.  Checked: births, xi0 and P2 in range; births
    conserved to the same 1e-9 as the unsmoothed test; and SimpleBeamModel.compute runs.
    """
    rho = np.linspace(0.0, 1.0, n_rho)
    dv = 4 * np.pi ** 2 * R0 * A ** 2 * rho
    ne, te = 5e19 * (1 - 0.8 * rho ** 2), 3000.0 * (1 - 0.9 * rho ** 2) + 50
    nc = 0.015 * ne
    ions = [IonSpecies("D", 2.0, 1.0, ne - 6 * nc), IonSpecies("C", 12.0, 6.0, nc)]
    zeff = (ions[0].n + 36 * nc) / ne
    b = _beam(tangency_radius=rt)
    dep = bm.pencil_beam_deposition(b, rho_of_rz, rho, dv, ne, te, [(ions[0].n, 1.0)], [(ions[1].n, 6.0)],
                                    smoothing_width=0.05)
    assert np.all(dep.births >= 0)
    assert np.all(np.abs(dep.xi0) <= 1) and np.all((dep.p2_xi0 >= -0.5) & (dep.p2_xi0 <= 1))
    for k in range(3):
        born = bm.volume_integral(rho, dv, dep.births[k])
        assert abs(born + dep.shine_through[k] * b.particle_rates[k] - b.particle_rates[k]) \
            < 1e-9 * b.particle_rates[k]
    SimpleBeamModel([b], smoothing_width=0.05).compute(rho, time=1.0, ne=ne, te_ev=te, ions=ions, zeff=zeff,
                                                       ft=1.46 * np.sqrt(A * rho / R0), B0=2.0, R0=R0,
                                                       dvol_drho=dv, rho_of_rz=rho_of_rz)


@pytest.mark.parametrize("side", [-1.0, 1.0])
def test_vertical_angle_is_positive_upward(side):
    """A beam launched from below (above) the midplane with a positive (negative) vertical angle reaches the axis.

    Geometry: the source is at height Z_s = side * h with h = 1.0 m (outside the plasma, |Z| <= a = 0.6 m), and the
    tangency radius is R_t = R0, so the horizontal projection of the beam touches the circle R = R0 after a
    horizontal distance sqrt(R_s^2 - R_t^2).  With the documented convention (positive angle = upward) the angle
    theta = -side * atan(h / sqrt(R_s^2 - R_t^2)) brings the beam to Z = Z_s + sqrt(R_s^2 - R_t^2) tan(theta) = 0
    exactly there, i.e. through the magnetic axis (R0, 0).  The opposite sign moves it away from the midplane, where
    it never meets the plasma (|Z| >= h > a everywhere along the path).
    Bounds: the path is sampled every ds = L / (n_steps - 1); the sample nearest the axis is within ds / 2 of it, so
    its rho is below ds / (2 a) (checked against ds / a), and its height within (ds / 2) |sin theta| of zero (checked
    against ds |sin theta|).  The single-beamlet route (point source, no divergence) shares the frame and is held to
    the same closest approach.
    """
    ne, te, ions, _ = _plasma()
    hyd, imp = [(ions[0].n, 1.0)], [(ions[1].n, 6.0)]
    h, Rs = 1.0, 5.0
    th = -side * np.arctan(h / np.sqrt(Rs ** 2 - R0 ** 2))
    b = _beam(tangency_radius=R0, source_r=Rs, source_z=side * h, vertical_angle=th)
    dep = bm.pencil_beam_deposition(b, rho_of_rz, RHO, DV, ne, te, hyd, imp)
    rr, s = dep.path["rho"], dep.path["s"]
    ds = s[1] - s[0]
    assert np.any(np.isfinite(rr)), "the beam never enters the plasma"
    assert np.nanmin(rr) < ds / A
    i = np.argmin(dep.path["R"])                     # tangency point of the horizontal projection
    assert abs(dep.path["Z"][i]) < ds * abs(np.sin(th))
    assert np.all(dep.shine_through < 1.0) and np.all(dep.births[:, 0] > 0)
    point = BeamOptics(width_h=0.0, width_v=0.0, focal_h=None, focal_v=None, divergence=())
    q = bm.beamlet_deposition(b, point, rho_of_rz, RHO, DV, ne, te, hyd, imp, n_beamlets=1)
    assert q.info["rho_closest_approach"]["min"] is not None
    assert q.info["rho_closest_approach"]["min"] < ds / A


def test_model_energy_conservation_and_outputs():
    ne, te, ions, zeff = _plasma()
    ft = 1.46 * np.sqrt(A * RHO / R0)
    model = SimpleBeamModel([_beam(), _beam(name="b2", direction=-1, tangency_radius=0.8, power=1e6)],
                            smoothing_width=0.06, compute_nbcd=True)
    s = model.compute(RHO, time=1.0, ne=ne, te_ev=te, ions=ions, zeff=zeff, ft=ft, B0=2.0, R0=R0, dvol_drho=DV,
                      rho_of_rz=rho_of_rz)
    for b in model.beams:
        qe, qi = s.heating[b.name]
        births = s.meta["beams"][b.name]["births_per_s"]
        absorbed = np.sum(np.array(births) * b.energies * E_CHARGE)
        assert abs(bm.volume_integral(RHO, DV, qe + qi) / absorbed - 1) < 1e-9
    # the built-in driven current is flagged NOT validated: read only after an explicit acknowledgement
    j = s.acknowledge_not_validated("*", reason="sign check in a unit test")
    assert _trapezoid(j["b1"] * DV, RHO) > 0 > _trapezoid(j["b2"] * DV, RHO)   # co / counter
    np.testing.assert_allclose((s.p_par["beam_A2_Z1"] + 2 * s.p_perp["beam_A2_Z1"]) / 3, s.p_fast["beam_A2_Z1"],
                               rtol=1e-10)
    assert s.provenance.limitations and "no anomalous fast-ion transport" in " ".join(s.provenance.limitations)
    assert s.provenance.settings["smoothing_width"] == 0.06


def test_given_deposition_route_requires_shine_through():
    ne, te, ions, zeff = _plasma()
    shape = np.exp(-(RHO / 0.4) ** 2)
    dep = {"rho": RHO, "shape": shape, "xi0": 0.6}
    with pytest.raises(ValueError):
        SimpleBeamModel([_beam(tangency_radius=None, source_r=None, source_z=None, vertical_angle=None,
                               deposition=dep)], smoothing_width=0.0).compute(
            RHO, time=0, ne=ne, te_ev=te, ions=ions, zeff=zeff, ft=0.2 * RHO, B0=2, R0=R0, dvol_drho=DV)
    dep["shine_through"] = [0.05, 0.02, 0.01]
    b = _beam(tangency_radius=None, source_r=None, source_z=None, vertical_angle=None, deposition=dep)
    s = SimpleBeamModel([b], smoothing_width=0.0).compute(RHO, time=0, ne=ne, te_ev=te, ions=ions, zeff=zeff,
                                                          ft=0.2 * RHO, B0=2, R0=R0, dvol_drho=DV)
    born = s.meta["beams"]["b1"]["births_per_s"]
    np.testing.assert_allclose(born, b.particle_rates * (1 - np.array([0.05, 0.02, 0.01])), rtol=1e-12)


def test_given_deposition_pitch_sign_follows_direction():
    # xi0 is signed relative to Ip: a co beam (direction +1) has xi0 >= 0, a counter beam xi0 <= 0; a contradiction
    # is refused.  The counter beam's current is the co beam's with the sign reversed, and it is flagged.
    ne, te, ions, zeff = _plasma()
    geo = dict(tangency_radius=None, source_r=None, source_z=None, vertical_angle=None)
    shape = np.exp(-(RHO / 0.4) ** 2)
    for direction, xi0 in ((1, -0.6), (-1, 0.6), (-1, np.full(RHO.size, 0.6))):
        with pytest.raises(ValueError, match="sign opposite to direction"):
            _beam(direction=direction, deposition={"rho": RHO, "shape": shape, "xi0": xi0, "shine_through": 0.0},
                  **geo)
    with pytest.raises(ValueError, match="needs xi0"):
        _beam(deposition={"rho": RHO, "shape": shape, "shine_through": 0.0}, **geo)
    out = {}
    for direction in (1, -1):
        b = _beam(direction=direction, deposition={"rho": RHO, "shape": shape, "xi0": 0.6 * direction,
                                                   "shine_through": 0.0}, **geo)
        s = SimpleBeamModel([b], smoothing_width=0.0, compute_nbcd=True).compute(
            RHO, time=0, ne=ne, te_ev=te, ions=ions, zeff=zeff, ft=0.2 * RHO, B0=2, R0=R0, dvol_drho=DV)
        out[direction] = (s.acknowledge_not_validated("*", reason="unit test")["b1"], s.meta["counter_injection"])
    np.testing.assert_allclose(out[-1][0], -out[1][0], rtol=1e-12)
    assert np.all(out[1][0] >= 0) and np.any(out[1][0] > 0)
    assert out[-1][1]["flag"] and not out[1][1]["flag"]


# --------------------------------------------------------------------------- energy components
def test_each_energy_component_is_attenuated_at_its_own_energy():
    # reference: a cross-section object that evaluates the ion processes at the full energy for every component
    ne, te, ions, _ = _plasma()
    b = _beam()
    xs = bm.FreyaCrossSections()

    class FullEnergyXS:
        name = "full_energy"

        def inverse_mfp(self, e_per_amu, vb, ne_, te_, hyd, imp):
            lam_e = xs.inverse_mfp(1e9, vb, ne_, te_, [], [])            # electron part only (E -> inf kills ions)
            return lam_e + (xs.inverse_mfp(b.energy / b.A, vb, ne_ * 0, te_, hyd, imp) -
                            xs.inverse_mfp(b.energy / b.A, vb, ne_ * 0, te_, [], []))
    good = bm.pencil_beam_deposition(b, rho_of_rz, RHO, DV, ne, te, [(ions[0].n, 1.0)], [(ions[1].n, 6.0)])
    bad = bm.pencil_beam_deposition(b, rho_of_rz, RHO, DV, ne, te, [(ions[0].n, 1.0)], [(ions[1].n, 6.0)],
                                    cross_sections=FullEnergyXS())
    np.testing.assert_allclose(bad.shine_through[0], good.shine_through[0], rtol=1e-12)   # full component same
    assert bad.shine_through[2] > 1.2 * good.shine_through[2]          # E/3 at the full energy penetrates further


def test_shielding_models():
    from OpenFUSIONToolkit.TokaMaker.sources import nbcd
    eps = np.array([1e-4])
    for z in (1.0, 2.0):
        g_s = nbcd.trapped_electron_correction(np.array([z]), "sauter_l31", ft=1.46 * np.sqrt(eps))
        g_c = nbcd.trapped_electron_correction(np.array([z]), "start_cordey_fit", eps=eps)
        assert abs(g_c[0] / g_s[0] - 1) < 0.10          # large-aspect-ratio fit ~ L31 (Sauter) at small eps
    for model in ("redl_l31", "sauter_l31"):
        np.testing.assert_allclose(nbcd.trapped_electron_correction(np.array([1.5]), model, ft=np.array([1.0])), 1.0)
    np.testing.assert_allclose(nbcd.shielding_factor(np.array([1.0]), 1.0, "none"), 0.0)   # Z_eff = Z_b: full shielding
    np.testing.assert_allclose(nbcd.shielding_factor(np.array([2.0]), 1.0, "none"), 0.5)
    with pytest.raises(ValueError):
        nbcd.trapped_electron_correction(np.array([2.0]), "redl_l31")
