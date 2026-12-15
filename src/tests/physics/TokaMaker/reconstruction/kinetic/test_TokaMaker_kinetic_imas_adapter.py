#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""OpenFUSIONToolkit.TokaMaker.kinetic.adapters.imas_json on a small made-up IDS dict: window reduction, validity,
the data-dictionary version, COCOS and time-base rules, loops that are not modeled, probe lengths, coil names and
roles, the flux-loop gauge and the channel labels shared with the machine bundle.
"""
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.adapters.imas_json import (REASON_MULTI_POINT_LOOP, REASON_NON_TOROIDAL_LOOP,
                                                                     ImasLayoutError, machine_from_imas,
                                                                     measurements_from_imas)
from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import PROBE_LENGTH_CONVENTION
from OpenFUSIONToolkit.TokaMaker.kinetic.measurements import probe_direction

T = np.round(np.arange(0.0, 1.0001, 0.01), 10)  # 101 samples, 10 ms apart
ROLES = {"C0": "fitted"}


def _props(version="3.41.0", **kw):
    return {"ids_properties": dict({"version_put": {"data_dictionary": version}, "homogeneous_time": 0}, **kw)}


def _sig(values, errors, validity=0, timed=None, t=T):
    blk = {"time": list(t), "data": list(values), "data_error_upper": list(errors)}
    if validity is not None:
        blk["validity"] = validity
    if timed is not None:
        blk["validity_timed"] = list(timed)
    return blk


def _ids():
    ramp = 1.0 + T                      # value = 1 + t
    loops = [
        {"name": "L0", "position": [{"r": 1.0, "z": 0.5}], "flux": _sig(ramp, 0.1 * np.ones_like(T))},
        {"name": "L1", "position": [{"r": 1.1, "z": -0.5}], "flux": _sig(ramp, np.ones_like(T), validity=-2)},
        # sample at t=0.5 flagged invalid by validity_timed
        {"name": "L2", "position": [{"r": 1.2, "z": 0.0}],
         "flux": _sig(np.where(np.isclose(T, 0.5), 99.0, ramp), 0.1 * np.ones_like(T),
                      timed=np.where(np.isclose(T, 0.5), -2, 0))},
        # excluded the OMAS way: sigma 1e30
        {"name": "L3", "position": [{"r": 1.3, "z": 0.0}], "flux": _sig(ramp, 1e30 * np.ones_like(T))},
    ]
    probes = [{"name": "P0", "position": {"r": 1.5, "z": 0.1}, "poloidal_angle": -np.pi / 2,
               "field": _sig(0.2 * np.ones_like(T), 0.01 * np.ones_like(T))}]
    coils = [{"name": "C0", "element": [{"turns_with_sign": 2.0}, {"turns_with_sign": 3.0}],
              "current": _sig(1e3 * ramp, 10.0 * np.ones_like(T), validity=None)}]
    t_ts = np.array([0.40, 0.48, 0.52, 0.70])
    ts = [{"name": "TS0", "position": {"r": 1.9, "z": 0.0},
           "n_e": _sig([1e19, 2e19, 4e19, 8e19], [1e18, 1e18, 3e18, 1e18], None, t=t_ts),
           "t_e": _sig([100.0, 200.0, 300.0, 400.0], [10.0, 0.0, 10.0, 10.0], None, t=t_ts)},
          {"name": "TS1", "position": {"r": 2.0, "z": 0.0},
           "n_e": _sig([1e19], [1e18], None, t=[0.9]),
           "t_e": _sig([1.0], [1.0], None, t=[0.9])}]
    tg = 0.2
    mse = [{"name": "M0",
            "active_spatial_resolution": [
                {"time": 0.0, "centre": {"r": 1.8, "z": 0.0},
                 "geometric_coefficients": [1, 0, 0, 0, 0, 0, 1, 0, 0]},
                {"time": 0.5, "centre": {"r": 1.81, "z": 0.01},
                 "geometric_coefficients": [2, 0, 0, 0, 0, 0, 1, 0, 0]}],
            "polarisation_angle": _sig(np.arctan(tg) * np.ones_like(T), 1e-3 * np.ones_like(T))}]
    return {"magnetics": dict(_props(), flux_loop=loops, b_field_pol_probe=probes,
                              ip=[_sig(1e6 * np.ones_like(T), 1e4 * np.ones_like(T), None)]),
            "pf_active": dict(_props(), coil=coils),
            "thomson_scattering": dict(_props(), channel=ts),
            "mse": dict(_props(), channel=mse)}


def test_window_mean_and_validity():
    ms = measurements_from_imas(_ids(), time=0.5, time_window=0.1, machine="toy",
                                mse_er_corrected=True, coil_roles=ROLES)
    g = ms.groups["flux_loop"]
    assert g.labels == ["L0", "L1", "L2", "L3"]
    # samples t = 0.45..0.55 (11 of them); mean of 1 + t is 1.5
    assert g.meta["n_samples"].tolist() == [11, 11, 10, 0]
    np.testing.assert_allclose(g.measured[0], 1.5, rtol=1e-12)
    np.testing.assert_allclose(g.sigma[0], 0.1, rtol=1e-12)
    np.testing.assert_allclose(g.measured[2], 1.5, rtol=1e-12)  # the 99 was excluded
    assert g.valid.tolist() == [True, False, True, False]
    assert np.isnan(g.measured[3]) and np.isnan(g.sigma[3])
    assert g.meta["sigma_model"] == "data_error_upper+window_mean"
    np.testing.assert_array_equal(g.geometry["r"], [1.0, 1.1, 1.2, 1.3])
    assert ms.meta["time_window_s"] == [0.45, 0.55]


def test_reductions_recorded_by_name():
    ids = _ids()
    sem = measurements_from_imas(ids, 0.5, 0.1, reduction="window_sem",
                                 groups=["flux_loop"]).groups["flux_loop"]
    np.testing.assert_allclose(sem.sigma[0], 0.1 / np.sqrt(11), rtol=1e-12)
    assert sem.meta["sigma_model"] == "data_error_upper+window_sem"
    spr = measurements_from_imas(ids, 0.5, 0.1, reduction="window_spread",
                                 groups=["flux_loop"]).groups["flux_loop"]
    vals = 1.0 + T[(T >= 0.45 - 1e-12) & (T <= 0.55 + 1e-12)]
    np.testing.assert_allclose(spr.sigma[0], np.sqrt(0.1 ** 2 + vals.var()), rtol=1e-10)
    with pytest.raises(ValueError, match="reduction"):
        measurements_from_imas(ids, 0.5, 0.1, reduction="median", groups=["flux_loop"])


def test_probe_coil_ip_geometry():
    ms = measurements_from_imas(_ids(), 0.5, 0.1, groups=["bpol_probe", "pf_current", "ip"], coil_roles=ROLES)
    p = ms.groups["bpol_probe"]
    dr, dz = probe_direction(-np.pi / 2)
    assert (p.geometry["direction_r"][0], p.geometry["direction_z"][0]) == (dr, dz)
    np.testing.assert_allclose(p.geometry["direction_z"][0], 1.0)
    assert "length" not in p.geometry and "point probes" in p.meta["probe_length_absent"]
    c = ms.groups["pf_current"]
    assert c.geometry == {"coil_names": ["C0"]} and c.meta["coil_roles"] == ROLES
    np.testing.assert_allclose(c.measured, [1.5e3])
    assert c.valid.all()
    assert ms.groups["ip"].measured.tolist() == [1e6]
    assert ms.meta["data_dictionary"] == {"magnetics": "3.41.0", "pf_active": "3.41.0"} and ms.meta["cocos"] == 11


def test_thomson_sparse_samples():
    ms = measurements_from_imas(_ids(), 0.5, 0.1, groups=["thomson_ne", "thomson_te"])
    ne, te = ms.groups["thomson_ne"], ms.groups["thomson_te"]
    np.testing.assert_allclose(ne.measured[0], 3e19)         # pulses at 0.48 and 0.52
    np.testing.assert_allclose(ne.sigma[0], 2e18)
    np.testing.assert_allclose(te.measured[0], 300.0)        # the sigma = 0 sample is dropped
    assert ne.valid.tolist() == [True, False]                # TS1 has no pulse in the window
    assert te.meta["n_samples"].tolist() == [1, 0]


def test_mse_tan_gamma_and_er_flag():
    ids = _ids()
    with pytest.raises(ValueError, match="mse_er_corrected"):
        measurements_from_imas(ids, 0.5, 0.1, groups=["mse"])
    # not requested explicitly: refused as well, never skipped silently; left out of groups it is absent by choice
    with pytest.raises(ValueError, match="mse_er_corrected"):
        measurements_from_imas(ids, 0.5, 0.1, coil_roles=ROLES)
    rest = [g for g in measurements_from_imas(ids, 0.5, 0.1, mse_er_corrected=False, coil_roles=ROLES).groups
            if g != "mse"]
    assert "mse" not in measurements_from_imas(ids, 0.5, 0.1, groups=rest, coil_roles=ROLES).groups
    g = measurements_from_imas(ids, 0.5, 0.1, groups=["mse"], mse_er_corrected=False).groups["mse"]
    np.testing.assert_allclose(g.measured, [0.2], rtol=1e-12)
    np.testing.assert_allclose(g.sigma, [1e-3 * (1 + 0.2 ** 2)], rtol=1e-12)
    assert g.meta["quantity"] == "tan_polarisation_angle" and g.meta["er_corrected"] is False
    np.testing.assert_array_equal(g.geometry["coefficients"][0], [2, 0, 0, 0, 0, 0, 1, 0, 0])
    assert g.geometry["r"].tolist() == [1.81]


def test_requested_absent_group_raises():
    with pytest.raises(ValueError, match="absent"):
        measurements_from_imas(_ids(), 0.5, 0.1, groups=["diamagnetic_flux"])


def test_machine_from_imas():
    with pytest.raises(ValueError, match="state the time"):
        machine_from_imas(_ids(), "toy", mesh_file="mesh.h5")
    b = machine_from_imas(_ids(), "toy", mesh_file="mesh.h5", time=0.5)
    assert b.labels("flux_loop") == ["L0", "L1", "L2", "L3"]
    np.testing.assert_allclose(b.sensors["bpol_probe"]["direction_z"], [1.0])
    assert b.sensors["pf_current"]["coil_names"].tolist() == ["C0"]
    assert b.sensors["mse"]["coefficients"].shape == (1, 9)
    np.testing.assert_array_equal(b.sensors["mse"]["coefficients"][0], [2, 0, 0, 0, 0, 0, 1, 0, 0])
    assert b.meta["data_dictionary"]["magnetics"] == "3.41.0"


# ------------------------------------------------------------------ data dictionary, COCOS, time base
def _loops_only(props=None, blk=None, ids_time=None):
    mag = {"flux_loop": [{"name": "L0", "position": [{"r": 1.0, "z": 0.0}],
                          "flux": blk if blk is not None else _sig(1.0 + T, 0.1 * np.ones_like(T))}]}
    if props is not None:
        mag["ids_properties"] = props
    if ids_time is not None:
        mag["time"] = list(ids_time)
    return {"magnetics": mag}


def test_data_dictionary_version_read_recorded_or_refused():
    ms = measurements_from_imas(_loops_only(_props("3.39.0")["ids_properties"]), 0.5, 0.1)
    assert ms.meta["data_dictionary"] == {"magnetics": "3.39.0"} and ms.meta["cocos"] == 11
    assert ms.meta["homogeneous_time"] == {"magnetics": 0}
    with pytest.raises(ImasLayoutError, match="major version"):
        measurements_from_imas(_loops_only(_props("4.0.0")["ids_properties"]), 0.5, 0.1)
    with pytest.raises(ImasLayoutError, match="no data-dictionary version"):
        measurements_from_imas(_loops_only(), 0.5, 0.1)
    # a version the IDS does not state is stated by the caller; a disagreement is refused
    ms = measurements_from_imas(_loops_only(), 0.5, 0.1, data_dictionary="3.41.0")
    assert ms.meta["data_dictionary"] == {"magnetics": "3.41.0"}
    with pytest.raises(ImasLayoutError, match="caller"):
        measurements_from_imas(_loops_only(_props("3.39.0")["ids_properties"]), 0.5, 0.1, data_dictionary="3.41.0")
    with pytest.raises(ImasLayoutError, match="COCOS"):
        measurements_from_imas(_loops_only(_props(cocos=17)["ids_properties"]), 0.5, 0.1)


def test_homogeneous_time_uses_the_ids_time_or_is_refused():
    blk = {"data": list(1.0 + T), "data_error_upper": list(0.1 * np.ones_like(T)), "time": []}
    g = measurements_from_imas(_loops_only(_props(homogeneous_time=1)["ids_properties"], blk, T),
                               0.5, 0.1).groups["flux_loop"]
    np.testing.assert_allclose(g.measured[0], 1.5, rtol=1e-12)
    assert g.meta["n_samples"].tolist() == [11]
    # heterogeneous: the same block has no time base of its own and is invalid with the reason recorded
    g = measurements_from_imas(_loops_only(_props()["ids_properties"], blk, T), 0.5, 0.1).groups["flux_loop"]
    assert not g.valid[0] and "no time base" in g.meta["invalid_reason"]["L0"]
    own = dict(blk, time=list(T + 0.5))
    with pytest.raises(ImasLayoutError, match="time base of its own"):
        measurements_from_imas(_loops_only(_props(homogeneous_time=1)["ids_properties"], own, T), 0.5, 0.1)
    with pytest.raises(ImasLayoutError, match="no time"):
        measurements_from_imas(_loops_only(_props(homogeneous_time=1)["ids_properties"], blk), 0.5, 0.1)
    with pytest.raises(ImasLayoutError, match="homogeneous_time = 2"):
        measurements_from_imas(_loops_only(_props(homogeneous_time=2)["ids_properties"], blk, T), 0.5, 0.1)


# ------------------------------------------------------------------ loops, probe lengths, coils, gauge, labels
def test_saddle_and_non_toroidal_loops_are_not_modeled():
    ids = _loops_only(_props()["ids_properties"])
    flux = _sig(1.0 + T, 0.1 * np.ones_like(T))
    ids["magnetics"]["flux_loop"] += [
        {"name": "S0", "position": [{"r": 1.0, "z": 0.1}, {"r": 1.1, "z": 0.1}, {"r": 1.1, "z": 0.2},
                                    {"r": 1.0, "z": 0.2}], "type": {"index": 2}, "flux": flux},
        {"name": "D0", "position": [{"r": 1.5, "z": 0.0}], "type": {"index": 3}, "flux": flux},
        {"name": "T0", "position": [{"r": 1.6, "z": 0.0}], "type": {"index": 1}, "flux": flux}]
    g = measurements_from_imas(ids, 0.5, 0.1).groups["flux_loop"]
    assert g.labels == ["L0", "S0", "D0", "T0"] and g.valid.tolist() == [True, False, False, True]
    assert g.meta["invalid_reason"] == {"S0": REASON_MULTI_POINT_LOOP, "D0": REASON_NON_TOROIDAL_LOOP}
    assert np.isnan(g.geometry["r"][1]) and np.isnan(g.geometry["z"][2])     # never reduced to one point
    np.testing.assert_array_equal(g.geometry["r"][[0, 3]], [1.0, 1.6])
    b = machine_from_imas(ids, "toy")
    assert b.meta["not_modeled"]["flux_loop"] == {"S0": REASON_MULTI_POINT_LOOP, "D0": REASON_NON_TOROIDAL_LOOP}


def test_absolute_flux_gauge_is_set():
    g = measurements_from_imas(_ids(), 0.5, 0.1, groups=["flux_loop"]).groups["flux_loop"]
    assert g.meta["coils_form"] == "absolute" and g.meta["absolute_offset"] == 0.0


def test_probe_lengths_read_and_absent_ones_recorded():
    ids = _ids()
    p0 = ids["magnetics"]["b_field_pol_probe"][0]
    ids["magnetics"]["b_field_pol_probe"] = [dict(p0, name="P0", length=0.05), dict(p0, name="P1"),
                                             dict(p0, name="P2", length=-9e40), dict(p0, name="P3", length=-0.02)]
    g = measurements_from_imas(ids, 0.5, 0.1, groups=["bpol_probe"]).groups["bpol_probe"]
    np.testing.assert_array_equal(g.geometry["length"], [0.05, 0.0, 0.0, -0.02])
    assert g.meta["probe_length_absent"] == ["P1", "P2"]
    assert g.meta["probe_length_convention"] == PROBE_LENGTH_CONVENTION
    b = machine_from_imas(ids, "toy", time=0.5)
    np.testing.assert_array_equal(b.sensors["bpol_probe"]["length"], [0.05, 0.0, 0.0, -0.02])


def test_coil_roles_required_for_coil_currents():
    with pytest.raises(ValueError, match="coil_roles"):
        measurements_from_imas(_ids(), 0.5, 0.1, groups=["pf_current"])
    with pytest.raises(ValueError, match="missing"):
        measurements_from_imas(_ids(), 0.5, 0.1, groups=["pf_current"], coil_roles={"C9": "held"})
    with pytest.raises(ValueError, match="unknown roles"):
        measurements_from_imas(_ids(), 0.5, 0.1, groups=["pf_current"], coil_roles={"C0": "fixed"})


def test_nameless_channels_get_the_same_labels_in_the_set_and_the_bundle():
    ids = _loops_only(_props()["ids_properties"])
    loop = dict(ids["magnetics"]["flux_loop"][0])
    loop.pop("name")
    ids["magnetics"]["flux_loop"] = [loop, dict(loop, position=[{"r": 1.2, "z": 0.0}])]
    g = measurements_from_imas(ids, 0.5, 0.1).groups["flux_loop"]
    b = machine_from_imas(ids, "toy")
    assert g.labels == b.labels("flux_loop") == ["flux_loop_000", "flux_loop_001"]
