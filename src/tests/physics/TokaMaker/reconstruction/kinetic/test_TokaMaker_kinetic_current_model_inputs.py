#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, input containers of ``kinetic.current_model`` (no solver): units,
frames, refusals."""
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.bootstrap import EC
from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import KineticProfiles, SourceProfiles, full_params, ip_target


def _kin(**kw):
    x = np.linspace(0.0, 1.1, 23)
    d = dict(ne=4e19 * (1.2 - 0.5 * x), te=2e3 * (1.2 - x) + 50, ni=3.4e19 * (1.2 - 0.5 * x),
             ti=1.5e3 * (1.2 - x) + 60, zeff=np.full_like(x, 1.8))
    d.update(kw)
    return KineticProfiles(x, d["ne"], d["te"], d["ni"], d["ti"], d["zeff"], nimp=d.get("nimp"),
                           p_thermal=d.get("p_thermal"))


def test_thermal_pressure_formula_and_impurities():
    k = _kin()
    x = np.array([0.0, 0.5, 1.0])
    d = k.at(x)
    np.testing.assert_allclose(k.thermal_pressure(x), EC * (d["ne"] * d["te"] + d["ni"] * d["ti"]), rtol=1e-14)
    xx = np.linspace(0.0, 1.1, 23)
    nimp = 1e18 * np.ones_like(xx)
    k2 = _kin(nimp=nimp)
    np.testing.assert_allclose(k2.thermal_pressure(x) - k.thermal_pressure(x), EC * 1e18 * d["ti"], rtol=1e-12)
    k3 = _kin(p_thermal=np.full_like(xx, 7.0))
    np.testing.assert_allclose(k3.thermal_pressure(x), 7.0)


def test_kinetic_profiles_refuse_bad_input():
    x = np.linspace(0.0, 0.9, 10)                        # does not reach the LCFS
    with pytest.raises(ValueError, match="cover"):
        KineticProfiles(x, *(np.ones(10) for _ in range(5)))
    x = np.linspace(0.0, 1.0, 10)
    with pytest.raises(ValueError, match="positive"):
        KineticProfiles(x, np.ones(10), -np.ones(10), np.ones(10), np.ones(10), np.ones(10))


def test_source_forms_and_conversions():
    x = np.linspace(0.0, 1.0, 11)
    s = SourceProfiles(x, jdotb_cd=np.full(11, -4.0e5), p_fast=np.full(11, 1e3))
    np.testing.assert_allclose(s.jdotb_at([0.3]), [-4.0e5])
    # ONETWO form <J_phi R0/R> -> <J.B> = J <B^2> / (F R0 <1/R^2>) for a parallel current
    t = SourceProfiles(x, jtor_r0_cd=np.full(11, 1.0e5), r0_cd=1.7)
    b2, F, g1 = np.array([4.1]), np.array([3.4]), np.array([0.36])
    np.testing.assert_allclose(t.jdotb_at([0.5], b2=b2, fpol=F, inv_r2=g1), 1.0e5 * 4.1 / (3.4 * 1.7 * 0.36))
    with pytest.raises(ValueError):
        t.jdotb_at([0.5])
    with pytest.raises(ValueError):
        SourceProfiles(x, jdotb_cd=np.ones(11), jtor_r0_cd=np.ones(11), r0_cd=1.0)
    with pytest.raises(ValueError):
        SourceProfiles(x, p_fast=-np.ones(11))
    z = SourceProfiles(x)
    np.testing.assert_array_equal(z.p_fast_at([0.2, 0.4]), [0.0, 0.0])
    with pytest.raises(ValueError, match="cover"):
        SourceProfiles(np.linspace(0, 0.9, 5), p_fast=np.ones(5)).p_fast_at([0.95])


def test_parameter_defaults():
    p = full_params({"s_bs": 1.2})
    assert p["s_bs"] == 1.2 and p["s_press"] == 1.0 and p["a_corr"] == (0.0, 0.0, 0.0)


def test_ip_target_is_the_magnitude_times_one_plus_ip_rel():
    """Catches a bug that flips the sign of ``ip_rel``: the forward solve's Ip target is ``|base_ip| (1 + ip_rel)``,
    ``ip_rel`` = 0 by default."""
    assert ip_target(1.2e6, {}) == 1.2e6 and ip_target(-1.2e6, None) == 1.2e6
    assert ip_target(1.2e6, {"ip_rel": 0.01}) == pytest.approx(1.212e6, rel=1e-15)
    assert ip_target(-1.2e6, {"ip_rel": -0.02}) == pytest.approx(1.176e6, rel=1e-15)


def test_profile_points_set_the_profile_grids_together():
    '''CurrentModelSettings(profile_points=N): the solver knots, the physics grid, the flux-surface-average geometry
    and the current-diffusion cells (N - 1) set to N together; the comparison grid of the consistency criterion, the
    q check and the outer layer unchanged; None (default) changes nothing and is left out of the record; a grid given
    its own other value, explicit knots and a count that is not a whole number >= 8 are refused; filling in r0 later
    (dataclasses.replace, as the reconstruction class does) keeps the grids.'''
    import dataclasses
    from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import (PROFILE_POINT_GRIDS, CurrentModelSettings,
                                                                   check_profile_points)
    d = CurrentModelSettings()
    assert d.profile_points is None and "profile_points" not in d.as_dict()
    assert (d.knot_settings.n_knots, d.n_model_rho, d.nrho, d.npsi, d.n_cells) == (129, 201, 201, 200, 100)
    for n in (257, 513):
        c = CurrentModelSettings(profile_points=n)
        assert (c.knot_settings.n_knots, c.n_model_rho, c.nrho, c.npsi, c.n_cells) == (n, n, n, n, n - 1)
        assert (c.n_cmp, c.q_check.n_rho, c.n_layer, c.knot_settings.n_layer_knots) == (129, 39, 40, 2)
        a = c.as_dict()
        assert a["profile_points"] == n and a["knots"]["n_knots"] == n and a["n_cmp"] == 129
        r = dataclasses.replace(c, r0=1.7)
        assert r.r0 == 1.7 and r.as_dict() == dict(a, r0=1.7)
    assert set(PROFILE_POINT_GRIDS) == {"knot_settings.n_knots", "n_model_rho", "nrho", "npsi", "n_cells"}
    assert CurrentModelSettings(profile_points=257, n_model_rho=257).n_model_rho == 257
    with pytest.raises(ValueError, match="n_model_rho = 301"):
        CurrentModelSettings(profile_points=257, n_model_rho=301)
    with pytest.raises(ValueError, match="explicit knots cannot be combined"):
        CurrentModelSettings(profile_points=257, knots=np.linspace(0.0, 1.0, 9))
    for bad in (7, 257.5, True, "257", float("nan")):
        with pytest.raises(ValueError, match="profile_points must be a whole number >= 8"):
            CurrentModelSettings(profile_points=bad)
    assert check_profile_points(257.0) == 257
