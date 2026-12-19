#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, conversion of the sources into the kinetic reconstruction's inputs (SourceProfiles
# and the fast-ion density of the kinetic inputs) on hand-built cases, for both signs of Ip.  Synthetic; pure Python.
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import SourceProfiles
from OpenFUSIONToolkit.TokaMaker.kinetic.kinetics import assemble_kinetic_inputs
from OpenFUSIONToolkit.TokaMaker.sources import (IonSpecies, NeutralBeam, NonInductiveSources, Provenance,
                                                 SimpleBeamModel, from_imas)
from OpenFUSIONToolkit.TokaMaker.sources.conventions import psi_n_to_rho
from OpenFUSIONToolkit.TokaMaker.sources.fit_inputs import fast_ion_density, resample_on_rho, to_source_profiles
from OpenFUSIONToolkit.TokaMaker.sources.provider import NotValidatedError

RHO = np.linspace(0.0, 1.0, 41)
CO = 3e5 * np.exp(-(RHO / 0.3) ** 2)                  # <J.B> of a co-Ip source [A T/m^2]
CTR = 1e5 * np.exp(-((RHO - 0.4) / 0.05) ** 2)        # |<J.B>| of a counter-Ip source
P_PAR, P_PERP = 2e4 * (1 - RHO ** 2) ** 2, 1e4 * (1 - RHO ** 2) ** 2
P_T = 3e3 * (1 - RHO ** 2)                            # isotropic pressure of a second species
N_D, N_T, N_E = 2e18 * (1 - RHO ** 2), 5e17 * (1 - RHO ** 2), 1e17 * np.ones_like(RHO)


def _prov():
    return Provenance(provider="test", source_code="synthetic", source_version="0", inputs={}, conventions={},
                      settings={}, assumptions=["a"], limitations=["l"])


def _sources():
    return NonInductiveSources(rho=RHO, time=1.0, time_window=0.0, B0=2.0, R0=1.7,
                               jdotb={"nbi": CO, "ec": -CTR},
                               p_fast={"D": (P_PAR + 2 * P_PERP) / 3, "T": P_T}, p_par={"D": P_PAR},
                               p_perp={"D": P_PERP}, n_fast={"D": N_D, "T": N_T, "electrons": N_E},
                               provenance=_prov())


def test_source_profiles_carry_each_quantity_in_its_convention():
    sp = to_source_profiles(_sources())
    assert isinstance(sp, SourceProfiles) and sp.coordinate == "rho_tor_norm"
    # on the grid points the fit's interpolation returns the hand-computed sums exactly
    np.testing.assert_allclose(sp.jdotb_at(RHO, rho=RHO), CO - CTR, rtol=1e-12, atol=1e-9)
    np.testing.assert_allclose(sp.p_fast_at(RHO, rho=RHO), (P_PAR + 2 * P_PERP) / 3 + P_T, rtol=1e-12, atol=1e-9)
    assert "relative to Ip" in sp.convention["jdotb_cd"] and "parallel" in sp.convention["jdotb_cd"]
    assert sp.source.startswith("test")
    only = to_source_profiles(_sources(), include=["nbi"])
    np.testing.assert_allclose(only.jdotb_at(RHO, rho=RHO), CO, rtol=1e-12)
    with pytest.raises(KeyError):
        to_source_profiles(_sources(), include=["lh"])
    with pytest.raises(ValueError):                            # the fit's own refusal: no extrapolation
        sp.p_fast_at(np.array([0.5]), rho=np.array([1.2]))


def test_fast_ion_density_on_rho_and_on_psi_n():
    s = _sources()
    x = np.linspace(0.0, 1.0, 17)
    n, src = fast_ion_density(s, x, coordinate="rho_tor_norm", method="linear")
    lin = (RHO[1] - RHO[0]) ** 2 / 8 * 2 * 2.5e18                       # linear-interpolation bound h^2 |n''| / 8
    np.testing.assert_allclose(n, 2.5e18 * (1 - x ** 2), rtol=0, atol=lin)  # D + T, fast electrons excluded
    assert "D, T" in src and "electrons" not in src
    psi_tab = np.linspace(0.0, 1.0, 201)                                   # a hand table: rho = sqrt(psi_N)
    n_psi, _ = fast_ion_density(s, psi_tab[::20], coordinate="psi_n", psi_n_table=psi_tab, rho_table=np.sqrt(psi_tab),
                                method="linear")
    np.testing.assert_allclose(n_psi, 2.5e18 * (1 - psi_tab[::20]), rtol=0, atol=1.01 * lin)
    with pytest.raises(ValueError):
        fast_ion_density(s, x, coordinate="psi_n")                         # no table: never inferred
    with pytest.raises(ValueError, match="outside"):
        fast_ion_density(s, np.linspace(0.0, 1.1, 5), coordinate="rho_tor_norm")
    with pytest.raises(ValueError, match="n_fast='none'"):
        fast_ion_density(NonInductiveSources(rho=RHO, time=1.0, time_window=0.0, B0=2.0, R0=1.7, jdotb={},
                                             p_fast={}, n_fast={"electrons": N_E}, provenance=_prov()),
                         x, coordinate="rho_tor_norm")
    # the result is accepted as the kinetic inputs' fast-ion density
    ne, te = 5e19 * (1 - 0.8 * x ** 2) + 1e18, 3e3 * (1 - 0.9 * x ** 2) + 50
    k = assemble_kinetic_inputs(x, ne, te, te, zeff_candidates={"z": ("zeff", np.full(x.size, 1.8))}, zeff_source="z",
                                z_imp=6.0, coordinate="rho_tor_norm", n_fast=n, n_fast_source=src,
                                ti_coverage=dict(points=dict(value=[2.0e3, 1.0e3], psi_N=[0.1, 0.6]),
                                                 core_psi_n_max=None))
    np.testing.assert_allclose(k.n_fast, n)


def test_flagged_driven_current_needs_an_acknowledgement():
    rho = RHO
    ne, te = np.full(rho.size, 4e19), np.full(rho.size, 2500.0)
    ions = [IonSpecies("D", 2.0, 1.0, ne)]
    dep = {"rho": rho, "shape": np.exp(-(rho / 0.35) ** 2), "xi0": 0.5, "shine_through": 0.0}
    b = NeutralBeam(name="nb", power=1e6, energy=80e3, A=2.0, Z=1.0, direction=1, power_fractions=(0.7, 0.2, 0.1),
                    deposition=dep)
    s = SimpleBeamModel([b], smoothing_width=0.0, compute_nbcd=True).compute(
        rho, time=0.0, ne=ne, te_ev=te, ions=ions, zeff=1.0, ft=0.3 * rho, B0=2.0, R0=1.7,
        dvol_drho=4 * np.pi ** 2 * 1.7 * 0.36 * rho)
    with pytest.raises(NotValidatedError):
        to_source_profiles(s)
    sp = to_source_profiles(s, acknowledge="unit test")
    assert sp.convention["acknowledgement"] == "unit test" and "nb" in sp.convention["not_validated_acknowledged"]
    assert s.meta["acknowledged_not_validated"][0]["source"] == "nb"
    assert np.all(sp.jdotb_at(rho, rho=rho) >= 0)
    np.testing.assert_allclose(sp.p_fast_at(rho, rho=rho), s.p_fast["beam_A2_Z1"], rtol=1e-12)
    # without the driven current (the default) nothing needs acknowledging
    s0 = SimpleBeamModel([b], smoothing_width=0.0).compute(
        rho, time=0.0, ne=ne, te_ev=te, ions=ions, zeff=1.0, ft=0.3 * rho, B0=2.0, R0=1.7,
        dvol_drho=4 * np.pi ** 2 * 1.7 * 0.36 * rho)
    assert to_source_profiles(s0).jdotb_cd is None


@pytest.mark.parametrize("ip,bt", [(1, 1), (1, -1), (-1, 1), (-1, -1)])
def test_co_current_stays_positive_through_the_conversion_for_either_sign_of_ip(ip, bt):
    # an IDS written for Ip of sign ip and B_phi of sign bt: <J.B> of the co source = ip bt CO, j_par = <J.B>/B0
    b0 = 2.0 * bt
    dd = {"core_sources": {"time": [1.0], "vacuum_toroidal_field": {"b0": [b0], "r0": 1.7},
                           "source": [{"identifier": {"index": 2, "name": "nbi"},
                                       "profiles_1d": [{"time": 1.0, "grid": {"rho_tor_norm": RHO.tolist()},
                                                        "j_parallel": (ip * bt * CO / b0).tolist()}]}]},
          "core_profiles": {"time": [1.0], "global_quantities": {"ip": [ip * 1e6]}}}
    sp = to_source_profiles(from_imas(dd, 1.0, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6))
    np.testing.assert_allclose(sp.jdotb_at(RHO, rho=RHO), CO, rtol=1e-12, atol=1e-9)


def test_fast_ion_density_pchip_and_linear():
    """method="pchip" (default): PCHIP in rho through the sources' own points, their values returned exactly there,
    between them within the neighbors' range (shape-preserving); method="linear": np.interp on the clipped rho, bit
    for bit the earlier expression; any other method refused."""
    s = _sources()
    total = sum(v for k, v in s.n_fast.items() if k != "electrons")
    x = np.unique(np.concatenate((np.linspace(0.0, 1.0, 23), RHO)))
    lin, src_l = fast_ion_density(s, x, coordinate="rho_tor_norm", method="linear")
    assert np.array_equal(lin, np.interp(np.clip(x, RHO[0], RHO[-1]), RHO, total)) and "PCHIP" not in src_l
    pc, src_p = fast_ion_density(s, x, coordinate="rho_tor_norm")
    on = np.isin(x, RHO)
    assert np.array_equal(pc[on], total[np.searchsorted(RHO, x[on])]) and "PCHIP" in src_p
    k = np.clip(np.searchsorted(RHO, x), 1, RHO.size - 1)
    lo, hi = np.minimum(total[k - 1], total[k]), np.maximum(total[k - 1], total[k])
    assert np.all(pc >= lo * (1 - 1e-14)) and np.all(pc <= hi * (1 + 1e-14))
    assert not np.array_equal(pc, lin)                                   # a curved profile: the two differ
    psi_tab = np.linspace(0.0, 1.0, 201)
    a, _ = fast_ion_density(s, psi_tab[::7], coordinate="psi_n", psi_n_table=psi_tab, rho_table=np.sqrt(psi_tab))
    b = resample_on_rho(psi_n_to_rho(psi_tab[::7], psi_tab, np.sqrt(psi_tab)), RHO, total)
    assert np.array_equal(a, b)
    with pytest.raises(ValueError, match="method must be one of"):
        fast_ion_density(s, x, coordinate="rho_tor_norm", method="cubic")
