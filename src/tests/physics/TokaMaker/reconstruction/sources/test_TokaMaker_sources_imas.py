#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, IMAS provider against IDS dicts written by hand from the data-dictionary
# definitions (j_parallel = <J.B>/B0 with the signed B0; fast pressures as one-third components), for both signs
# of Ip and of B0; refusals.  Synthetic IDS only; pure Python.
import copy

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.sources import AmbiguousConventionError, from_imas

RHO = np.linspace(0.0, 1.0, 41)
B0_ABS, R0 = 1.8, 1.7
CO = 3e5 * np.exp(-(RHO / 0.3) ** 2)                   # a co-Ip source, |<J.B>| [A T/m^2]
CTR = 1e5 * np.exp(-((RHO - 0.4) / 0.05) ** 2)         # a counter-Ip source, |<J.B>|
P_PAR, P_PERP = 2e4 * (1 - RHO ** 2) ** 2, 1e4 * (1 - RHO ** 2) ** 2     # true pressures [Pa]
N_FAST = 2e18 * (1 - RHO ** 2)


def _ids(ip, bt, time=2.5):
    '''IDS dict as a producer writes it, with Ip of sign ``ip`` and B_phi of sign ``bt``.

    A co-Ip current has J_phi with the sign of Ip and B_phi has the sign of B0, so its <J.B> = ip bt |<J.B>|, and
    j_parallel = <J.B> / B0_signed; a counter-Ip current has the opposite sign.  The fast pressures are written as
    one-third components of the true pressures.'''
    grid = {"rho_tor_norm": RHO.tolist()}
    b0 = bt * B0_ABS
    jpar_co = (ip * bt * CO) / b0
    jpar_ctr = (-ip * bt * CTR) / b0
    return {
        "core_sources": {"time": [time], "vacuum_toroidal_field": {"b0": [b0], "r0": R0},
                         "source": [{"identifier": {"index": 2, "name": "nbi_co"},
                                     "profiles_1d": [{"time": time, "grid": grid, "j_parallel": jpar_co.tolist()}]},
                                    {"identifier": {"index": 3, "name": "ec_ctr"},
                                     "profiles_1d": [{"time": time, "grid": grid, "j_parallel": jpar_ctr.tolist()}]}]},
        "core_profiles": {"time": [time], "global_quantities": {"ip": [ip * 1.2e6]},
                          "profiles_1d": [{"time": time, "grid": grid,
                                           "ion": [{"label": "D", "pressure_fast_parallel": (P_PAR / 3).tolist(),
                                                    "pressure_fast_perpendicular": (P_PERP / 3).tolist(),
                                                    "density_fast": N_FAST.tolist()}]}]},
    }


@pytest.mark.parametrize("ip,bt", [(1, 1), (1, -1), (-1, 1), (-1, -1)])
def test_driven_current_relative_to_ip_for_every_sign_of_ip_and_b0(ip, bt):
    dd = _ids(ip, bt)
    # the co source's j_parallel has the sign of Ip whatever the sign of B0 (DD definition)
    jpar = np.asarray(dd["core_sources"]["source"][0]["profiles_1d"][0]["j_parallel"])
    assert np.all(np.sign(jpar[CO > 0]) == ip)
    r = from_imas(dd, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    np.testing.assert_allclose(r.jdotb["nbi_co"], CO, rtol=1e-12)             # co-Ip positive
    np.testing.assert_allclose(r.jdotb["ec_ctr"], -CTR, rtol=1e-12)           # counter-Ip negative
    assert r.B0 == pytest.approx(B0_ABS) and r.R0 == pytest.approx(R0)
    assert r.provenance.conventions["ip_sign"] == ip and r.provenance.conventions["B0_signed"] == bt * B0_ABS
    # a caller-given ip_sign overrides the IDS
    r2 = from_imas(dd, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6, ip_sign=-ip)
    np.testing.assert_allclose(r2.jdotb["nbi_co"], -CO, rtol=1e-12)


def test_fast_pressure_components_by_declaration():
    dd = _ids(1, 1)
    a = from_imas(dd, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    np.testing.assert_allclose(a.p_par["D"], P_PAR, rtol=1e-12)
    np.testing.assert_allclose(a.p_perp["D"], P_PERP, rtol=1e-12)
    np.testing.assert_allclose(a.p_fast["D"], (P_PAR + 2 * P_PERP) / 3, rtol=1e-12)    # eq. C8
    np.testing.assert_allclose(a.n_fast["D"], N_FAST, rtol=1e-12)
    b = from_imas(dd, 2.5, RHO, fast_pressure_components="true_pressures", max_time_offset=1e-6)
    np.testing.assert_allclose(a.p_fast["D"], 3 * b.p_fast["D"], rtol=1e-12)


def test_refusals():
    dd = _ids(1, 1)
    with pytest.raises(AmbiguousConventionError):
        from_imas(dd, 2.5, RHO, fast_pressure_components=None, max_time_offset=1e-6)
    with pytest.raises(AmbiguousConventionError):                      # nearest slice without a tolerance
        from_imas(dd, 2.5, RHO, fast_pressure_components="imas_one_third")
    with pytest.raises(AmbiguousConventionError):                      # too far from the only slice (Ip read first)
        from_imas(dd, 3.0, RHO, fast_pressure_components="imas_one_third", max_time_offset=0.01)
    with pytest.raises(ValueError, match="nearest slice"):             # the same with the Ip sign given
        from_imas(dd, 3.0, RHO, fast_pressure_components="imas_one_third", max_time_offset=0.01, ip_sign=1)
    d2 = copy.deepcopy(dd)
    d2["core_sources"]["source"].append({"identifier": {"index": 999, "name": "mystery"},
                                         "profiles_1d": [{"time": 2.5, "grid": {"rho_tor_norm": RHO.tolist()},
                                                          "j_parallel": np.ones(41).tolist()}]})
    with pytest.raises(AmbiguousConventionError):
        from_imas(d2, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    r = from_imas(d2, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6,
                  classify={999: "exclude"})
    assert "mystery" not in r.jdotb
    d3 = copy.deepcopy(dd)
    del d3["core_sources"]["vacuum_toroidal_field"]["b0"]
    with pytest.raises(AmbiguousConventionError):
        from_imas(d3, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    d4 = copy.deepcopy(dd)
    del d4["core_profiles"]["global_quantities"]
    with pytest.raises(AmbiguousConventionError):
        from_imas(d4, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    with pytest.raises(ValueError):                                    # beyond the producer's grid
        from_imas(dd, 2.5, np.linspace(0, 1.1, 5), fast_pressure_components="imas_one_third", max_time_offset=1e-6)


def test_bootstrap_and_ohmic_excluded_and_window_mean():
    dd = _ids(1, 1)
    grid = {"rho_tor_norm": RHO.tolist()}
    for idx, name in ((13, "bootstrap_current"), (7, "ohmic"), (1, "total")):
        dd["core_sources"]["source"].append({"identifier": {"index": idx, "name": name},
                                             "profiles_1d": [{"time": 2.5, "grid": grid,
                                                              "j_parallel": (1e6 * np.ones(41)).tolist()}]})
    # a second slice of every source at t = 2.6 with double current: window mean = 1.5x
    for src in dd["core_sources"]["source"]:
        p0 = src["profiles_1d"][0]
        src["profiles_1d"].append(dict(p0, time=2.6, j_parallel=(2 * np.asarray(p0["j_parallel"])).tolist()))
    r = from_imas(dd, 2.55, RHO, fast_pressure_components="imas_one_third", time_window=0.2)
    assert set(r.jdotb) == {"nbi_co", "ec_ctr"}
    np.testing.assert_allclose(r.jdotb["nbi_co"], 1.5 * CO, rtol=1e-12)
    assert "bootstrap_current (index 13)" in r.provenance.inputs["sources_excluded"]


def test_window_mean_refuses_missing_slices_and_changed_species():
    dd = _ids(1, 1)
    src0 = dd["core_sources"]["source"][0]
    blk = dict(src0["profiles_1d"][0], time=2.6)
    del blk["j_parallel"]
    src0["profiles_1d"].append(blk)                 # a slice in the window without j_parallel
    with pytest.raises(ValueError, match="missing"):
        from_imas(dd, 2.55, RHO, fast_pressure_components="imas_one_third", time_window=0.2)
    dd = _ids(1, 1)
    dd["core_sources"]["source"] = []
    cp = dd["core_profiles"]
    second = copy.deepcopy(cp["profiles_1d"][0])
    second["time"] = 2.6
    second["ion"] = [dict(second["ion"][0], label="H"), second["ion"][0]]     # another species first
    cp["profiles_1d"].append(second)
    cp["time"] = [2.5, 2.6]
    cp["global_quantities"]["ip"] = [1.2e6, 1.2e6]
    with pytest.raises(ValueError, match="differ between the slices"):
        from_imas(dd, 2.55, RHO, fast_pressure_components="imas_one_third", time_window=0.2)


def test_ip_sign_read_at_the_requested_time_within_the_tolerance():
    dd = _ids(1, 1)
    del dd["core_profiles"]["global_quantities"]
    dd["equilibrium"] = {"time": [1.0, 2.5], "time_slice": [{"global_quantities": {"ip": -1e6}},
                                                            {"global_quantities": {"ip": 1e6}}]}
    r = from_imas(dd, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    assert "time_slice[1]" in r.provenance.conventions["ip_sign_origin"]
    d2 = copy.deepcopy(dd)
    del d2["equilibrium"]["time"]
    with pytest.raises(AmbiguousConventionError):
        from_imas(d2, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    d3 = copy.deepcopy(dd)                          # Ip only at times far from the slice: refused, not taken
    d3["equilibrium"]["time"] = [1.0, 1.5]
    with pytest.raises(AmbiguousConventionError, match="pass ip_sign"):
        from_imas(d3, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-3)
