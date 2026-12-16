#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d kinetic inputs from the discharge file -- the machine description in the public OMAS
# form, the EFIT run's g-file, profile units, neutral beams, the E_r of the MSE chords and the one call to the
# inputs of a kinetic fit.  Synthetic data only, served by the fake login host of the discharge-file tests; any
# attempt to start a process fails the test.  Expected values are computed by hand in the comments.
import json
import subprocess

import h5py  # noqa: F401  (imported before the process guard below: its first import queries the platform)
import numpy as np
import pytest

import test_TokaMaker_machines_d3d as base
import test_TokaMaker_machines_d3d_shot_file as sfile
from OpenFUSIONToolkit.machines import d3d

TREE, ARR = sfile.TREE, sfile.ARR
MEAS = dict(ARR, mesh_coil_turns=base.MESH_TURNS)


@pytest.fixture(autouse=True)
def no_process(monkeypatch):
    def refuse(*a, **k):
        raise AssertionError("a test tried to start a process")
    monkeypatch.setattr(subprocess, "run", refuse)
    monkeypatch.setattr(subprocess, "Popen", refuse)


@pytest.fixture
def device(tmp_path):
    p = tmp_path / "mhdin.dat"
    from d3d_testing import mhdin_text
    p.write_text(mhdin_text(base.LOOPS, base.PROBES, base.TURNS, base.ECID))
    return d3d.device_from_mhdin(str(p))


def fetched(tmp_path, device, nodes=None, **options):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, sfile.conn(tmp_path), efit_tree=TREE, device=device,
                        execute=sfile.host(nodes=nodes or {}), **options)
    return path


# ------------------------------------------------------------------------------------------------ description
def _omas(path, outline=False, drop=None):
    coils = [{"name": e, "element": [{"geometry": {"rectangle": {"r": 0.8, "z": 0.0, "width": 0.01, "height": 0.1}},
                                      "turns_with_sign": 1.0}]} for e in d3d.E_COILS]
    for i, f in enumerate(d3d.F_COILS):
        geo = {"rectangle": {"r": 1.0 + 0.05 * i, "z": 0.1 * i - 0.9, "width": 0.05, "height": 0.2}}
        if outline and f == "F6A":
            geo = {"outline": {"r": [2.0, 2.2, 2.2, 2.0], "z": [0.0, 0.1, 0.5, 0.4]}}
        coils.append({"name": f, "element": [{"geometry": geo, "turns_with_sign": -29.0 if i < 9 else 27.5},
                                             {"geometry": geo, "turns_with_sign": 29.0 if i < 9 else 27.5}]})
    d = {"magnetics": {
        "flux_loop": [{"identifier": n, "position": [{"r": r, "z": z}]} for n, r, z in zip(*base.LOOPS)],
        "b_field_pol_probe": [{"identifier": n, "position": {"r": r, "z": z}, "poloidal_angle": -np.radians(a),
                               "length": ln} for n, r, z, a, ln in zip(*base.PROBES)]},
        "pf_active": {"coil": [c for c in coils if c["name"] != drop]}}
    path.write_text(json.dumps(d))
    return str(path)


def test_device_from_the_public_omas_description(tmp_path, device):
    '''The OMAS description gives the tables of the equivalent mhdin.dat: AMP2 = -poloidal_angle, TURNFC = the sum of
    the element turns (58 = 29 + 29, 55 = 27.5 + 27.5); no probe averaging count unless stated; stored and read back
    from the discharge file; an outline coil is recorded; a missing coil is refused.'''
    dev = d3d.device_from_omas(_omas(tmp_path / "d.json"), probe_n_avg=25)
    for part in ("flux_loops", "e_coils"):
        assert getattr(dev, part) == getattr(device, part), part
    for k in ("labels", "r", "z", "length"):
        assert dev.probes[k] == device.probes[k], k
    assert dev.probes["angle_deg"] == pytest.approx(device.probes["angle_deg"], abs=1e-12)
    assert dev.f_coils["turns"] == device.f_coils["turns"] and dev.f_coils["r"] == pytest.approx(device.f_coils["r"])
    assert dev.probe_n_avg == 25 and d3d.device_from_omas(_omas(tmp_path / "e.json")).probe_n_avg is None
    path = str(tmp_path / "f.h5")
    d3d.store_device(path, dev, 5)
    back = d3d.load_device(path)
    assert back.f_coils == dev.f_coils and back.source["format"] == "OMAS JSON"
    out = d3d.device_from_omas(_omas(tmp_path / "o.json", outline=True))
    i = d3d.F_COILS.index("F6A")
    assert (out.f_coils["r"][i], out.f_coils["w"][i], out.f_coils["h"][i]) == pytest.approx((2.1, 0.2, 0.5))
    assert "F6A" in out.source["coil_shapes"]
    with pytest.raises(ValueError, match=r"coils \['F9B'\] not in pf_active"):
        d3d.device_from_omas(_omas(tmp_path / "m.json", drop="F9B"))


# ------------------------------------------------------------------------------------------------ g-file
def test_gfile_from_the_fetched_equilibrium(tmp_path, device):
    '''The g-file of a stored time, written with TokaMaker's writer, reads back with TokaMaker's reader as stored;
    other times and an incomplete block are refused.'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    path = fetched(tmp_path, device, equilibrium=True)
    rec = d3d.write_gfile(path, 2.51, str(tmp_path / "g.eqdsk"))
    g = _read_geqdsk(str(tmp_path / "g.eqdsk"))
    assert (g["NW"], g["NH"]) == (9, 11) and rec["time_s"] == pytest.approx(2.51) and rec["limiter"] == "stored"
    assert np.allclose(g["PSIRZ"], sfile.gfile_psi(3), rtol=1e-9, atol=1e-12)     # time index 3: 2510 ms
    assert g["SIMAG"] == pytest.approx(0.5 * 1.03) and g["BCENTR"] == -2.0 and g["RCENTR"] == pytest.approx(1.6955)
    assert g["RLEFT"] == 1.0 and g["RDIM"] == pytest.approx(1.4) and g["ZDIM"] == pytest.approx(2.0)
    assert np.allclose(g["FPOL"], np.linspace(1.0, 2.0, 9) * 1.03) and g["NBBBS"] == 18
    assert rec["boundary"].shape == (18, 2) and rec["boundary"][0] == pytest.approx([2.2, 0.0])
    with pytest.raises(ValueError, match=r"t = 2.505 s is not a stored g-file \(GTIME\) time"):
        d3d.write_gfile(path, 2.505, str(tmp_path / "h.eqdsk"))
    p2 = str(tmp_path / "e.h5")
    d3d.fetch_discharge(5, p2, sfile.conn(tmp_path), efit_tree=TREE, device=device, execute=sfile.host())
    with pytest.raises(ValueError, match=r"lacks g-file nodes \['R', 'Z', 'PSIRZ'.*equilibrium=True"):
        d3d.gfile_arrays(p2, 2.5)
    bad = sfile.equilibrium_nodes()
    key = f"\\{TREE}::TOP.RESULTS.GEQDSK.PSIRZ"
    bad[key] = {"data": np.transpose(bad[key]["data"], (0, 2, 1))}
    p3 = str(tmp_path / "b.h5")
    d3d.fetch_discharge(5, p3, sfile.conn(tmp_path), efit_tree=TREE, device=device, equilibrium=True,
                        execute=sfile.host(nodes=bad))
    with pytest.raises(ValueError, match=r"PSIRZ of shape \(9, 11\) at one time is not \(Z, R\) = \(11, 9\)"):
        d3d.gfile_arrays(p3, 2.5)


# ------------------------------------------------------------------------------------------------ profiles, beams
ITEMP = {"\\TOP.PROFILES.ITEMPFIT": {"data": np.array([1.5 * (1.0 - sfile.RHO ** 2)] * 3), "units": "",
                                     "dims": [sfile.RHO, sfile.TP], "dim_units": ["", "ms"]}}


def test_profile_units_are_converted_or_refused(tmp_path, device):
    '''Profiles at a slice in m^-3 and eV from their stored units; an empty unit is refused unless stated; a stated
    unit that contradicts the stored one is refused; every conversion is recorded.'''
    path = fetched(tmp_path, device, nodes=ITEMP, profile_tree="PROF")
    with pytest.raises(ValueError, match=r"profile fit ITEMPFIT: stored unit '' is empty .*units=\{\.\.\.\}"):
        d3d.profiles_at(path, 2.5, max_gap_s=0.040)
    p = d3d.profiles_at(path, 2.5, max_gap_s=0.040, units={"ITEMPFIT": "keV"})
    # at the stored time 2500 ms (factor 1.1): n_e 5.5e19 (1 - rho^2) m^-3, T_e 2.2 keV -> 2200 eV, T_i 1.5 keV
    assert np.allclose(p["values"]["EDENSFIT"], 5.5e19 * (1 - sfile.RHO ** 2), rtol=1e-14)
    assert np.allclose(p["values"]["ETEMPFIT"], 2200.0 * (1 - sfile.RHO ** 2), rtol=1e-14)
    assert np.allclose(p["values"]["ITEMPFIT"], 1500.0 * (1 - sfile.RHO ** 2), rtol=1e-14)
    assert p["units"]["EDENSFIT"] == {"stored": "10^19/m^3", "used": "10^19/m^3", "source": "server", "factor": 1e19,
                                      "quantity": "electron density", "si": "m^-3"}
    assert p["units"]["ITEMPFIT"]["source"] == "caller" and np.array_equal(p["x"], sfile.RHO)
    with pytest.raises(ValueError, match="contradicts the stored unit 'keV'"):
        d3d.profiles_at(path, 2.5, max_gap_s=0.040, units={"ITEMPFIT": "keV", "ETEMPFIT": "eV"})
    # halfway between the stored times 2500 and 2520 ms: factor (1.1 + 1.2) / 2 = 1.15, linear in time
    mid = d3d.profiles_at(path, 2.51, max_gap_s=0.040, units={"ITEMPFIT": "keV"})
    assert np.allclose(mid["values"]["EDENSFIT"], 5.75e19 * (1 - sfile.RHO ** 2), rtol=1e-14)
    assert mid["coverage"]["EDENSFIT"]["bracket"] == [1, 2]
    with pytest.raises(ValueError, match="does not cover"):
        d3d.profiles_at(path, 2.51, max_gap_s=0.010, units={"ITEMPFIT": "keV"})
    with pytest.raises(ValueError, match="profile fit ZDENSFIT of 'PROF': .*TreeNNF"):
        d3d.profiles_at(path, 2.5, max_gap_s=0.040, nodes=("ZDENSFIT",))


BEAM = {"\\NB::TOP.NB30L.VBEAM": {"data": np.array(80.0), "units": "kV"},
        "\\NB::TOP.NB30L.GAS": {"data": "D"},
        "\\NB::TOP.NB30R.PINJ_30R": {"data": np.zeros(5), "units": "W",
                                      "dims": [np.array([2490.0, 2495.0, 2500.0, 2505.0, 2510.0])],
                                      "dim_units": ["ms"]}}
GEO = {"30L": dict(tangency_radius=1.15, source_r=8.0, source_z=0.0, vertical_angle=0.0, direction_phi=-1,
                   current_fractions=(0.6, 0.3, 0.1))}


def test_neutral_beams_from_the_beam_nodes(tmp_path, device):
    '''Beam 30L: mean PINJ over the window (4 MW, the three samples within 10 ms of 2510 ms), full energy 80 kV ->
    8e4 eV, deuterium, direction -phi with Ip along +phi -> counter-Ip; 30R (zero power) is off; a beam that injects
    without geometry, or with an unknown gas, is refused.'''
    from OpenFUSIONToolkit.TokaMaker.sources import NeutralBeam
    path = fetched(tmp_path, device, nodes=BEAM, beam_tree="NB")
    beams, rec = d3d.neutral_beams(path, 2.51, time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=1)
    assert len(beams) == 1 and isinstance(beams[0], NeutralBeam)
    b = beams[0]
    assert (b.name, b.power, b.energy, b.A, b.direction) == ("30L", pytest.approx(4.0e6), 8.0e4, 2.0, -1)
    assert rec["beams"]["30L"]["n_samples"] == 3
    # the window is tested in the stored unit (ms): around 2500 ms both edge samples (2490, 2510 ms) are kept, which
    # the same test on the axis converted to s would not do (2490 ms falls outside by round-off)
    edge = d3d.neutral_beams(path, 2.5, time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=1)[1]["beams"]["30L"]
    assert edge["n_samples"] == 5 and edge["power_mean_w"] == 3.0e6
    assert edge["window_stored_unit"] == {"unit": "ms", "t": 2500.0, "half_width": 10.0}
    assert rec["beams"]["30R"]["used"] is False and "min_power_w" in rec["beams"]["30R"]["reason"]
    assert d3d.neutral_beams(path, 2.51, time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=-1)[0][0] \
        .direction == 1
    with pytest.raises(ValueError, match="geometry has no entry"):
        d3d.neutral_beams(path, 2.51, time_window=0.02, geometry={}, min_power_w=1e4, ip_sign=1)
    p2 = str(tmp_path / "x.h5")
    d3d.fetch_discharge(5, p2, sfile.conn(tmp_path), efit_tree=TREE, device=device, beam_tree="NB",
                        execute=sfile.host(nodes=dict(BEAM, **{"\\NB::TOP.NB30L.GAS": {"data": "HE"}})))
    with pytest.raises(ValueError, match="gas 'HE' is not one of"):
        d3d.neutral_beams(p2, 2.51, time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=1)


# ------------------------------------------------------------------------------------------------ E_r of the chords
def psi_n_map(R, Z):
    '''psi_N = ((R - 1.7)^2 + (Z / 2)^2) / 0.25: d psi_N / dR = 8 (R - 1.7)'''
    return ((np.asarray(R) - 1.7) ** 2 + (np.asarray(Z) / 2.0) ** 2) / 0.25


def field_map(R, Z):
    '''(B_R, B_phi, B_Z) = (0.1, -3.4 / R, -0.3) T'''
    R = np.asarray(R, float)
    return np.column_stack((0.1 + 0.0 * R, -3.4 / R, -0.3 + 0.0 * R))


def test_er_on_the_mse_chords_by_hand():
    '''E_r = 1e4 psi_N at the midplane, where d psi_N/dR = 8 (R_mid - 1.7) = 8 sqrt(psi_N / 4) = 4 sqrt(psi_N); at a
    chord (2.0, 0.2): psi_N = (0.09 + 0.01) / 0.25 = 0.4, d psi_N/dR = 2.4, so E_R = 4000 x 2.4 / (4 sqrt(0.4));
    the field is the equilibrium's at the chord.  A chord outside the plasma is dropped when allowed, refused
    otherwise.'''
    x = np.linspace(0.0, 1.0, 201)                       # psi_N = 0.4 is a grid point
    er = {"psi_n": x, "e_r": 1e4 * x, "dpsin_dr": 4.0 * np.sqrt(x)}
    r, z = np.array([2.0, 2.4, 1.9]), np.array([0.2, 0.0, 0.0])
    act = np.array([True, True, False])
    out = d3d.mse_er_on_chords(r, z, act, er, psi_n_of_rz=psi_n_map, field_of_rz=field_map, max_dropped=1)
    assert out["dropped"] == [1] and out["evaluated"] == [0]                   # chord 2: psi_N = 1.96 > 1
    assert out["E_R"][0] == pytest.approx(4000.0 * 2.4 / (4.0 * np.sqrt(0.4)), rel=1e-6)
    # E_Z: d psi_N/dZ = Z / 0.5 = 0.4 at the chord
    assert out["E_Z"][0] == pytest.approx(4000.0 * 0.4 / (4.0 * np.sqrt(0.4)), rel=1e-6) and np.isnan(out["E_Z"][2])
    assert np.allclose(out["B"][0], [0.1, -1.7, -0.3]) and np.isnan(out["E_R"][2]) and np.all(np.isnan(out["B"][1]))
    with pytest.raises(ValueError, match=r"1 active chords lie outside .* more than max_dropped = 0; refused"):
        d3d.mse_er_on_chords(r, z, act, er, psi_n_of_rz=psi_n_map, field_of_rz=field_map, max_dropped=0)


def _axis_defect_table():
    '''An E_r table whose ratio E_r/(d psi_N/dR) = -dPhi/dpsi_N = 2e4 (1 - psi_N) is smooth, with the first-node
    pattern of the IDA-lite files: the axis node holds a small negative d psi_N/dR and a nonzero E_r.'''
    x = np.linspace(0.0, 1.0, 41)                                   # first interval [0, 0.025]
    d = 4.0 * np.sqrt(x)
    e = 2e4 * (1.0 - x) * d
    d[0], e[0] = -0.02, -300.0                                      # the artifact at the axis node
    return {"psi_n": x, "e_r": e, "dpsin_dr": d}


def test_er_ratio_has_no_pole_beside_the_axis():
    '''The two factors interpolated separately and divided put a pole inside the first interval (at psi_N =
    0.025 x 0.02 / (0.02 + 4 sqrt(0.025)) = 7.67e-4); the ratio interpolated itself has none: on [0, 0.025] it is the
    next node's ratio 2e4 (1 - 0.025) = 19500 V (the axis-node rule), so E_R = 19500 d psi_N/dR at every chord there.
    The table is not changed and the rule is recorded with the axis node's own values.'''
    er = _axis_defect_table()
    keep = {k: v.copy() for k, v in er.items()}
    pole = 0.025 * 0.02 / (0.02 + 4.0 * np.sqrt(0.025))
    pn = np.array([1e-5, 2e-4, pole * (1 - 1e-6), pole * (1 + 1e-6), 2e-3, 0.02])
    r = 1.7 + np.sqrt(0.25 * pn)                                    # outboard midplane chords of psi_n_map
    z = np.zeros_like(r)
    out = d3d.mse_er_on_chords(r, z, np.ones(r.size, bool), er, psi_n_of_rz=psi_n_map, field_of_rz=field_map,
                               max_dropped=0)
    assert np.allclose(out["psi_n"], pn, rtol=1e-9, atol=1e-15)
    dpdr = 8.0 * (r - 1.7)
    assert np.allclose(out["E_R"], 19500.0 * dpdr, rtol=1e-6)
    sep = np.interp(pn, er["psi_n"], er["e_r"]) / np.interp(pn, er["psi_n"], er["dpsin_dr"])
    assert np.max(np.abs(sep)) > 1e6 and np.sign(sep[2]) != np.sign(sep[3])            # the separate rule's pole
    rec = out["ratio"]
    assert rec["n_axis_nodes"] == 1 and rec["rule"] == d3d.ER_AXIS_RULE
    assert rec["axis_node"] == {"psi_n": 0.0, "e_r": -300.0, "dpsin_dr": -0.02, "ratio_used": 19500.0}
    assert all(np.array_equal(er[k], keep[k]) for k in er)                               # the input is not changed
    x, ratio, _ = d3d.er_ratio_table(er)
    assert ratio[0] == ratio[1] == 19500.0 and np.allclose(ratio[1:], 2e4 * (1.0 - x[1:]), rtol=1e-12)


@pytest.mark.parametrize("sign_ip, sign_bt", [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)])
def test_er_and_ez_correction_under_all_four_directions(sign_ip, sign_bt):
    '''An analytic equilibrium with flux sign_ip psi0 psi_N(R, Z) (psi_N of psi_n_map, psi0 = 0.5 Wb/rad) and
    toroidal field sign_bt 3.4 / R, and the potential with -dPhi/dpsi_N = 2e4 (1 - psi_N): E = 2e4 (1 - psi_N)
    grad psi_N, the same for every direction of the current and the field.  Angles made by the full MSE model (EFIT
    form, A5 and A6 set) at chords above and below the midplane, inboard and outboard, are corrected to the angles
    without the electric field, for all four directions; E_R and E_Z at the chords are the analytic ones and do not
    depend on the directions; with E_Z left out (or its sign reversed) the correction misses by far more.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import mse_er_correction, mse_from_field
    from OpenFUSIONToolkit.TokaMaker.kinetic.measurements import efit_to_imas_coefficients
    psi0 = 0.5

    def field(R, Z):
        R, Z = np.asarray(R, float), np.asarray(Z, float)
        dpdr, dpdz = 8.0 * (R - 1.7), 2.0 * Z
        return np.column_stack((-sign_ip * psi0 * dpdz / R, sign_bt * 3.4 / R, sign_ip * psi0 * dpdr / R))
    er = _axis_defect_table()
    r = np.array([1.95, 1.95, 1.50, 1.78, 2.05])            # psi_N 0.34, 0.31, 0.2, 0.028, 0.49
    z = np.array([0.30, -0.25, 0.20, -0.05, 0.00])
    out = d3d.mse_er_on_chords(r, z, np.ones(r.size, bool), er, psi_n_of_rz=psi_n_map, field_of_rz=field,
                               max_dropped=0)
    pn = psi_n_map(r, z)
    g = 2e4 * (1.0 - pn)
    assert np.allclose(out["E_R"], g * 8.0 * (r - 1.7), rtol=1e-6)
    assert np.allclose(out["E_Z"], g * 2.0 * z, rtol=1e-6, atol=1e-9) and out["E_Z"][4] == 0.0
    assert np.all(np.sign(out["E_Z"][:4]) == np.sign(z[:4]))                  # E along +grad psi_N: up above
    n = r.size
    coef = efit_to_imas_coefficients(np.full(n, 0.8), np.full(n, -0.6), np.full(n, 0.05), np.full(n, 0.1),
                                     np.full(n, -3.0e-7 * 3.4), np.full(n, -3.0e-7 * 3.4), np.full(n, 5e-9))
    B = field(r, z)
    meas = mse_from_field(B, coef, out["E_R"], out["E_Z"], quantity="tan_polarisation_angle")
    ref = mse_from_field(B, coef, 0.0, 0.0, quantity="tan_polarisation_angle")
    got = mse_er_correction(meas, coef, out["B"], out["E_R"], out["E_Z"], quantity="tan_polarisation_angle")
    assert np.allclose(got, ref, rtol=1e-10, atol=1e-13)
    for wrong in (0.0, -out["E_Z"]):
        miss = mse_er_correction(meas, coef, out["B"], out["E_R"], wrong, quantity="tan_polarisation_angle")
        assert np.max(np.abs(miss[:4] - ref[:4])) > 1e4 * np.max(np.abs(got - ref)) + 1e-8


def test_er_ratio_axis_rule_and_refusals():
    '''A table starting off the axis takes no rule; a float32 near-zero first node is the axis node; a node off
    the axis with d psi_N/dR <= 0 is refused (no ratio exists there), wherever it is.'''
    er = _axis_defect_table()
    off = {k: v[1:] for k, v in er.items()}
    assert d3d.er_ratio_table(off)[2]["n_axis_nodes"] == 0 and d3d.er_ratio_table(off)[2]["axis_node"] is None
    near = {k: v.copy() for k, v in er.items()}
    near["psi_n"][0] = float(np.float32(2.4e-24))
    assert d3d.er_ratio_table(near)[2]["n_axis_nodes"] == 1
    bad = {k: v.copy() for k, v in er.items()}
    bad["dpsin_dr"][7] = 0.0
    with pytest.raises(ValueError, match=r"must be > 0 off the magnetic axis; 1 node\(s\) are not .*refused"):
        d3d.er_ratio_table(bad)
    neg = {k: v[1:].copy() for k, v in er.items()}
    neg["dpsin_dr"][0] = -1e-3
    with pytest.raises(ValueError, match="must be > 0 off the magnetic axis"):
        d3d.er_ratio_table(neg)
    with pytest.raises(ValueError, match="must be finite"):
        d3d.er_ratio_table(dict(er, e_r=np.where(np.arange(41) == 3, np.nan, er["e_r"])))


def test_profile_time_axis_without_a_stored_unit_is_stated(tmp_path, device):
    '''Profile fits whose time dimension carries no stored unit: refused, naming time_axis; with the unit stated
    by time_axis the profiles equal those of the same fits stored with the unit; a stated unit that contradicts a
    stored one is refused.'''
    def profile_nodes(time_units):
        nodes = {}
        for name, val, units in (("ITEMPFIT", 1.5 * (1.0 - sfile.RHO ** 2), "keV"),
                                 ("ZDENSFIT", 0.5 * (1.1 - sfile.RHO ** 2), "10^19/m^3"),
                                 ("TROTFIT", 20.0 * (1.0 - sfile.RHO), "krad/s")):
            nodes[f"\\TOP.PROFILES.{name}"] = {"data": np.array([val] * 3), "units": units,
                                               "dims": [sfile.RHO, sfile.TP], "dim_units": ["", time_units]}
        return nodes
    (tmp_path / "a").mkdir()
    (tmp_path / "b").mkdir()
    stored = fetched(tmp_path / "a", device, nodes=profile_nodes("ms"), profile_tree="PROF")
    silent = fetched(tmp_path / "b", device, nodes=profile_nodes(""), profile_tree="PROF")
    opts = dict(max_gap_s=0.040, nodes=("ZDENSFIT", "ITEMPFIT", "TROTFIT"))
    with pytest.raises(ValueError, match=r"profile fit ZDENSFIT: no time base .*time_axis=\(dimension, unit\)"):
        d3d.profiles_at(silent, 2.51, **opts)
    ref = d3d.profiles_at(stored, 2.51, **opts)
    got = d3d.profiles_at(silent, 2.51, time_axis=(1, "ms"), **opts)
    assert np.array_equal(got["x"], ref["x"])
    for k in opts["nodes"]:
        assert np.array_equal(got["values"][k], ref["values"][k]) and np.any(got["values"][k] != 0), k
    assert got["coverage"]["TROTFIT"]["time_axis"] == {"dimension": 1, "stored": "", "used": "ms", "source": "caller"}
    assert ref["coverage"]["TROTFIT"]["time_axis"] == "as stored"
    assert got["coverage"]["TROTFIT"]["bracket"] == ref["coverage"]["TROTFIT"]["bracket"] == [1, 2]
    # a stated unit equal to the stored one is accepted; one that contradicts it, or no time unit, is refused
    r2 = d3d.profiles_at(stored, 2.51, time_axis=(1, "msec"), **opts)
    assert r2["coverage"]["ZDENSFIT"]["time_axis"]["source"] == "server"
    with pytest.raises(ValueError, match="stated time unit 's' contradicts the stored unit 'ms' of dimension 1"):
        d3d.profiles_at(stored, 2.51, time_axis=(1, "s"), **opts)
    with pytest.raises(ValueError, match="stated time unit 'V' is not one of"):
        d3d.profiles_at(silent, 2.51, time_axis=(1, "V"), **opts)
    with pytest.raises(ValueError, match=r"time_axis must be \(dimension, unit\)"):
        d3d.profiles_at(silent, 2.51, time_axis="ms", **opts)


def test_er_correction_of_the_mse_angles(tmp_path, device):
    '''Refused on angles already corrected.  With uncorrected angles the corrected table states er_corrected=True,
    keeps the uncorrected angles, and E_r = 0 leaves them unchanged.  Angles made by the MSE forward model with an
    E_R field are corrected to the angles the same model gives without it (the correction is the kinetic package's
    diagnostics.mse_er_correction, with E_R from mse_er_on_chords and the field of the caller's equilibrium).'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import mse_from_field
    st = d3d.efit_array_tables(sfile.arrays_at(2), device, groups=["mse"], er_corrected=True, **ARR)
    er = {"psi_n": np.linspace(0.0, 1.0, 50), "e_r": np.zeros(50), "dpsin_dr": np.ones(50)}
    kw = dict(psi_n_of_rz=psi_n_map, field_of_rz=field_map, max_dropped=0)
    with pytest.raises(ValueError, match="does not state er_corrected=False"):
        d3d.er_correct_mse(st, er, **kw)
    unc = d3d.efit_array_tables(sfile.arrays_at(2), device, groups=["mse"], er_corrected=False, **ARR)
    out = d3d.er_correct_mse(unc, er, er_source="zero field", **kw)
    t = out.tables["mse"]
    assert t.meta["er_corrected"] is True and unc.tables["mse"].meta["er_corrected"] is False
    assert np.array_equal(t.meta["tan_gamma_uncorrected"], unc.tables["mse"].measured)
    assert np.array_equal(t.measured, unc.tables["mse"].measured)                       # E_r = 0: unchanged
    # a field: chord 0 at (1.8, 0), psi_N = 0.04, d psi_N/dR = 0.8; E_r,mid = 1e4 psi_N, (d psi_N/dR)_mid = 4 sqrt(psi_N)
    arr = dict(sfile.arrays_at(2), A5GAM=np.array([0.05, 0.05]))
    unc = d3d.efit_array_tables(arr, device, groups=["mse"], er_corrected=False, **ARR)
    tab = unc.tables["mse"]
    x = np.linspace(0.0, 1.0, 101)
    er = {"psi_n": x, "e_r": 1e4 * x, "dpsin_dr": 4.0 * np.sqrt(x)}
    e_r = 1e4 * 0.04 * 0.8 / (4.0 * 0.2)
    B = field_map(tab.geometry["r"], tab.geometry["z"])
    coef = np.asarray(tab.geometry["coefficients"], float)
    tab.measured = np.where(tab.valid, mse_from_field(B, coef, e_r, 0.0, quantity="tan_polarisation_angle"),
                            tab.measured)
    out = d3d.er_correct_mse(unc, er, er_source="synthetic", **kw).tables["mse"]
    assert out.meta["er_correction"]["applied_to"] == ["mse_000"]
    assert out.meta["er_correction"]["E_R"][0] == pytest.approx(e_r, rel=1e-6)
    ref = mse_from_field(B, coef, 0.0, 0.0, quantity="tan_polarisation_angle")
    assert abs(tab.measured[0] - ref[0]) > 1e-3 and out.measured[0] == pytest.approx(ref[0], rel=1e-9)
    # no field at a chord: refused, naming the field (not a zero denominator)
    nan_field = dict(kw, field_of_rz=lambda R, Z: np.full((np.size(R), 3), np.nan))
    with pytest.raises(ValueError, match=r"non-finite E_R, E_Z or field at chords \['mse_000'\]"):
        d3d.er_correct_mse(unc, er, **nan_field)
    # off the midplane with an A6 coefficient: chord 0 at (1.8, 0.1), psi_N = (0.01 + 0.0025) / 0.25 = 0.05,
    # d psi_N/dR = 0.8, d psi_N/dZ = 0.2; E_r,mid / (d psi_N/dR)_mid = 1e4 psi_N / (4 sqrt(psi_N)) = 2500 sqrt(0.05)
    zz = np.asarray(sfile.arrays_at(2)["ZZGAM"], float).copy()
    zz[0] = 0.1
    arr = dict(sfile.arrays_at(2), A5GAM=np.array([0.05, 0.05]), A6GAM=np.array([0.04, 0.04]), ZZGAM=zz)
    unc = d3d.efit_array_tables(arr, device, groups=["mse"], er_corrected=False, **ARR)
    tab = unc.tables["mse"]
    f = 2500.0 * np.sqrt(0.05)
    e_r, e_z = f * 0.8, f * 0.2
    B = field_map(tab.geometry["r"], tab.geometry["z"])
    coef = np.asarray(tab.geometry["coefficients"], float)
    assert coef[0, 8] == 0.04                                                   # A6 is the E_Z coefficient c8
    tab.measured = np.where(tab.valid, mse_from_field(B, coef, e_r, e_z, quantity="tan_polarisation_angle"),
                            tab.measured)
    out = d3d.er_correct_mse(unc, er, er_source="synthetic", **kw).tables["mse"]
    rec = out.meta["er_correction"]
    assert rec["E_R"][0] == pytest.approx(e_r, rel=1e-6) and rec["E_Z"][0] == pytest.approx(e_z, rel=1e-6)
    assert rec["correction"] == "kinetic.diagnostics.mse_er_correction (E_R and E_Z)"
    assert "does not re-evaluate" in rec["evaluated_once"] and rec["ratio"]["n_axis_nodes"] == 1
    ref = mse_from_field(B, coef, 0.0, 0.0, quantity="tan_polarisation_angle")
    assert out.measured[0] == pytest.approx(ref[0], rel=1e-9)
    from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import mse_er_correction
    no_ez = mse_er_correction(tab.measured[:1], coef[:1], B[:1], rec["E_R"][:1], 0.0, quantity="tan_polarisation_angle")
    assert abs(no_ez[0] - ref[0]) > 1e3 * abs(out.measured[0] - ref[0]) + 1e-6           # E_Z omitted: not recovered


# ------------------------------------------------------------------------------------------------ the one call
def test_kinetic_inputs_in_one_call(tmp_path, device):
    '''Measurement set, profiles in SI with their unit table, the assembled kinetic inputs, beams, the g-file and
    its boundary, the discharge's directions and signed F0: each part present or absent with its reason.'''
    nodes = dict(BEAM)
    for name, scale, units in (("EDENSFIT", 5.0, "10^19/m^3"), ("ETEMPFIT", 2.0, "keV"), ("ITEMPFIT", 1.5, "")):
        nodes[f"\\TOP.PROFILES.{name}"] = {"data": np.array([scale * (1.05 - sfile.RHO ** 2)] * 3), "units": units,
                                            "dims": [sfile.RHO, sfile.TP], "dim_units": ["", "ms"]}
    path = fetched(tmp_path, device, nodes=nodes, profile_tree="PROF", beam_tree="NB", equilibrium=True)
    ki = d3d.kinetic_inputs(path, 2.5, measurements=MEAS)
    assert ki["parts"]["measurements"]["present"] and not ki["parts"]["profiles"]["present"]
    assert ki["parts"]["kinetics"]["reason"] == "not requested" and ki["F0"] == -2.0 * 1.6955
    assert ki["orientation"] == {"ip_sign": 1.0, "bt_sign": -1.0}
    with pytest.raises(ValueError, match="state coordinate='psi_n' or 'rho_tor_norm'"):
        d3d.kinetic_inputs(path, 2.5, measurements=MEAS, profiles=dict(max_gap_s=0.040))
    pts = {"value": np.array([1400.0, 800.0]), "psi_N": np.array([0.1, 0.5]), "sigma": np.array([50.0, 50.0])}
    asm = dict(zeff_candidates={"flat": ("zeff", 1.8 * np.ones(11))}, zeff_source="flat", z_imp=6.0,
               n_fast="none", ti_coverage=dict(points=pts, core_psi_n_max=None))
    ki = d3d.kinetic_inputs(path, 2.5, measurements=MEAS, beams=dict(time_window=0.02, geometry=GEO, min_power_w=1e4),
                            profiles=dict(max_gap_s=0.040, coordinate="psi_n", units={"ITEMPFIT": "keV"},
                                          assemble=asm), equilibrium=dict(gfile=str(tmp_path / "g.eqdsk"), cocos=1,
                                                                        geometry=dict(psi_pad_axis=0.05)))
    assert all(ki["parts"][p]["present"] for p in ("measurements", "profiles", "kinetics", "beams", "equilibrium",
                                                   "orientation"))
    assert not ki["parts"]["mse_er_correction"]["present"] and not ki["parts"]["transport_code"]["present"]
    assert ki["profiles"]["coordinate"] == "psi_n" and ki["profiles"]["units"]["ETEMPFIT"]["si"] == "eV"
    kin = ki["kinetics"]
    prof = kin.profiles_at(psi_n=np.array([0.0]))
    assert prof["ne"][0] == pytest.approx(5.25e19) and prof["te"][0] == pytest.approx(2100.0)
    assert [b.name for b in ki["beams"]] == ["30L"] and ki["beams"][0].direction == -1
    assert ki["equilibrium"]["boundary"].shape == (18, 2)
    # the starting flux on any nodes: the file's flux (0.51 on the axis at 2500 ms) times -sign(SIBRY - SIMAG) = +1
    # (the coarse 9 x 11 test grid resolves no surface near the axis: the geometry starts at psi_N = 0.05)
    eqp = ki["equilibrium"]
    assert eqp["start"](np.array([[1.7, 0.0], [2.2, 0.0]])) == pytest.approx([0.51, 0.0], abs=1e-9)
    assert eqp["geometry"].psi_n_of_rz(np.array([2.2]), np.array([0.0]))[0] == pytest.approx(1.0, abs=1e-9)
    assert eqp["jphi"][0].shape == eqp["jphi"][1].shape == (129,) and eqp["cocos"] == 1
    with pytest.raises(ValueError, match="state the COCOS index"):
        d3d.kinetic_inputs(path, 2.5, measurements=MEAS, equilibrium=dict(gfile=str(tmp_path / "g2.eqdsk")))
    ms = ki["measurements"]
    assert ms.groups["pf_current"].meta["coil_turns"]["differ"] == {} and ms.meta["F0"] == ki["F0"]


# ------------------------------------------------------------------------------------------------ beam power and voltage
TAG30L = "\\NB::PINJ_30L"
PATH30L = "\\NB::TOP.NB30L.PINJ_30L"          # served by the fake host: 1 .. 5 MW at 2490 .. 2510 ms


def _beam_file(tmp_path, device, name, nodes, drop=()):
    path = str(tmp_path / name)
    d3d.fetch_discharge(5, path, sfile.conn(tmp_path), efit_tree=TREE, device=device, beam_tree="NB",
                        execute=sfile.host(nodes=nodes, drop=drop))
    return path


def test_beam_power_by_tag_or_node_path(tmp_path, device):
    '''Power by the tag when it holds data, by the node path otherwise; both identical: tag, recorded; both holding
    different data: refused.  The mean is 4 MW in every accepted case (samples 3, 4, 5 MW within 10 ms of 2510 ms).'''
    opts = dict(time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=1)
    served = sfile.optional_server()[PATH30L]
    both = _beam_file(tmp_path, device, "both.h5", dict(BEAM, **{TAG30L: dict(served)}))
    b, rec = d3d.neutral_beams(both, 2.51, **opts)
    assert b[0].power == pytest.approx(4.0e6) and rec["beams"]["30L"]["power_node"]["rule"] == \
        "tag; node path identical"
    tag_only = _beam_file(tmp_path, device, "tag.h5", dict(BEAM, **{TAG30L: dict(served)}), drop=[PATH30L])
    b, rec = d3d.neutral_beams(tag_only, 2.51, **opts)
    assert b[0].power == pytest.approx(4.0e6) and rec["beams"]["30L"]["power_node"] == {
        "node": "PINJ", "expression": TAG30L, "rule": "tag"}
    path_only = _beam_file(tmp_path, device, "path.h5", BEAM)
    b, rec = d3d.neutral_beams(path_only, 2.51, **opts)
    assert b[0].power == pytest.approx(4.0e6) and rec["beams"]["30L"]["power_node"]["node"] == "PINJ_PATH"
    assert rec["beams"]["30L"]["power_node"]["rule"].startswith("node path (the tag gave no data")
    differ = _beam_file(tmp_path, device, "differ.h5", dict(BEAM, **{TAG30L: dict(served, data=2 * served["data"])}))
    with pytest.raises(ValueError, match="by tag .* and by node path .* differ; refused"):
        d3d.neutral_beams(differ, 2.51, **opts)
    none = _beam_file(tmp_path, device, "none.h5", BEAM, drop=[PATH30L])
    _, rec = d3d.neutral_beams(none, 2.51, **opts)
    assert rec["beams"]["30L"] == {"used": False, "reason": "no power node with data in the file (PINJ by tag or "
                                                            "PINJ_PATH)"}


def test_beam_scalar_voltage_when_vbeam_has_no_data(tmp_path, device):
    '''Without VBEAM (not stored, or stored empty) the full energy is the source's scalar NBVAC_SCALAR: 80.8 kV ->
    8.08e4 eV, recorded; VBEAM with data keeps precedence; neither: refused.'''
    opts = dict(time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=1)
    scalar = {"\\NB::TOP.NB30L:NBVAC_SCALAR": {"data": np.array(80.8e3), "units": "V"}}
    no_vb = {k: v for k, v in BEAM.items() if not k.endswith("VBEAM")}
    p1 = _beam_file(tmp_path, device, "s1.h5", dict(no_vb, **scalar))
    b, rec = d3d.neutral_beams(p1, 2.51, **opts)
    assert b[0].energy == pytest.approx(8.08e4, rel=1e-15)
    assert rec["beams"]["30L"]["energy_rule"].startswith("NBVAC_SCALAR: stored scalar voltage (VBEAM ")
    p2 = _beam_file(tmp_path, device, "s2.h5", dict(BEAM, **{"\\NB::TOP.NB30L.VBEAM": {"data": np.array([]),
                                                                                       "units": "V"}}, **scalar))
    b, rec = d3d.neutral_beams(p2, 2.51, **opts)
    assert b[0].energy == pytest.approx(8.08e4, rel=1e-15) and "NBVAC_SCALAR" in rec["beams"]["30L"]["energy_rule"]
    p3 = _beam_file(tmp_path, device, "s3.h5", dict(BEAM, **scalar))
    b, rec = d3d.neutral_beams(p3, 2.51, **opts)
    assert b[0].energy == 8.0e4 and rec["beams"]["30L"]["energy_rule"] == "VBEAM: stored value"
    p4 = _beam_file(tmp_path, device, "s4.h5", no_vb)
    with pytest.raises(ValueError, match="neither VBEAM nor NBVAC_SCALAR holds data"):
        d3d.neutral_beams(p4, 2.51, **opts)


def test_beam_time_axis_without_a_stored_unit_is_stated(tmp_path, device):
    '''Power stored with an empty time unit: the module states BEAM_TIME_UNIT (ms), recorded as the module's and not
    the file's, and the beam equals that of the same node stored with 'ms'; refused when the slice time in that unit
    lies outside the node's time range (2490 .. 2510 ms); the caller's time_axis wins and is recorded as the caller's;
    a stored unit always wins over the module's ('s' read as s); an unknown stored unit is refused; a stated unit that
    contradicts a stored one is refused.'''
    opts = dict(time_window=0.02, geometry=GEO, min_power_w=1e4, ip_sign=1)
    served = sfile.optional_server()[PATH30L]
    assert d3d.BEAM_TIME_UNIT == "ms"
    ref_b, ref = d3d.neutral_beams(_beam_file(tmp_path, device, "ref.h5", BEAM), 2.51, **opts)
    assert ref["time_axis"] == "as stored" and ref["beams"]["30L"]["time_axis"] == "as stored"
    p = _beam_file(tmp_path, device, "t.h5", dict(BEAM, **{PATH30L: dict(served, dim_units=[""])}))
    b, rec = d3d.neutral_beams(p, 2.51, **opts)
    assert (b[0].power, b[0].energy, rec["beams"]["30L"]["n_samples"]) == (ref_b[0].power, ref_b[0].energy, 3)
    assert rec["beams"]["30L"]["window_stored_unit"] == ref["beams"]["30L"]["window_stored_unit"]
    ta = rec["beams"]["30L"]["time_axis"]
    assert (ta["dimension"], ta["stored"], ta["used"], ta["source"]) == (0, "", "ms", "module")
    assert "not read from the file" in ta["statement"] and ta["check"]["range"] == [2490.0, 2510.0]
    assert ta["check"]["t"] == pytest.approx(2510.0) and ta["check"]["rule"].startswith("min(dim0) <= t <= max(dim0)")
    assert rec["time_axis"]["source"] == "module" and rec["time_axis"]["where_no_unit_stored"] == ["30L PINJ"]
    with pytest.raises(ValueError, match=r"30L PINJ: the file states no unit .* 2600 lies outside the stored range "
                                         r"\[2490, 2510\]; refused"):
        d3d.neutral_beams(p, 2.6, **opts)
    b, rec = d3d.neutral_beams(p, 2.51, time_axis="ms", **opts)
    assert b[0].power == ref_b[0].power and rec["beams"]["30L"]["time_axis"]["source"] == "caller"
    assert rec["time_axis"] == "ms"
    with pytest.raises(ValueError, match="no power sample within"):                 # the caller's unit wins
        d3d.neutral_beams(p, 2.51, time_axis="s", **opts)
    secs = _beam_file(tmp_path, device, "s.h5", dict(BEAM, **{PATH30L: dict(served, dims=[served["dims"][0] * 1e-3],
                                                                              dim_units=["s"])}))
    b, rec = d3d.neutral_beams(secs, 2.51, **opts)
    assert b[0].power == pytest.approx(4.0e6) and rec["beams"]["30L"]["time_axis"] == "as stored"
    assert rec["beams"]["30L"]["window_stored_unit"]["unit"] == "s" and rec["time_axis"] == "as stored"
    odd = _beam_file(tmp_path, device, "u.h5", dict(BEAM, **{PATH30L: dict(served, dim_units=["furlong"])}))
    with pytest.raises(ValueError, match="no usable time base"):
        d3d.neutral_beams(odd, 2.51, **opts)
    with pytest.raises(ValueError, match="contradicts the stored unit 'ms'"):
        d3d.neutral_beams(_beam_file(tmp_path, device, "t2.h5", BEAM), 2.51, time_axis="s", **opts)


# ------------------------------------------------------------------------------------------------ fast-ion source route
def test_fast_ion_source_route(tmp_path, device):
    '''Default 'classical_slowing_down' (unchanged): the transport-code part only when asked, recorded as not used;
    'transport_code' uses the run for the pressure, the driven current and -- in the kinetics part -- the fast-ion
    density (an n_fast of the caller is refused); refused where it does not cover the slice; no automatic choice.'''
    nodes = dict(BEAM)
    for name, scale, units in (("EDENSFIT", 5.0, "10^19/m^3"), ("ETEMPFIT", 2.0, "keV"), ("ITEMPFIT", 1.5, "keV")):
        nodes[f"\\TOP.PROFILES.{name}"] = {"data": np.array([scale * (1.05 - sfile.RHO ** 2)] * 3), "units": units,
                                            "dims": [sfile.RHO, sfile.TP], "dim_units": ["", "ms"]}
    path = fetched(tmp_path, device, nodes=nodes, beam_tree="NB", transport_tree="TC", profile_tree="PROF")
    beams = dict(time_window=0.02, geometry=GEO, min_power_w=1e4)
    tc = dict(source="TC", rho="stored", max_offset_s=0.010, driven_current="NBI:J_NBCD", max_psi_n_diff=0.02,
              psi_n_of_rho=lambda r: np.asarray(r) ** 2)
    ki = d3d.kinetic_inputs(path, 2.51, measurements=MEAS, beams=beams)
    assert ki["fast_ion_source"] == {"requested": "classical_slowing_down", "transport_code_in_file": ["TC"],
                                     "used": "classical_slowing_down",
                                     "reason": "a transport-code run is in the file; not requested"}
    assert ki["sources"] is None and not ki["parts"]["transport_code"]["present"]
    ki = d3d.kinetic_inputs(path, 2.51, measurements=MEAS, beams=beams, transport_code=tc)
    assert ki["fast_ion_source"]["used"] == "classical_slowing_down" and "for comparison" in \
        ki["fast_ion_source"]["reason"]
    assert ki["parts"]["transport_code"]["present"] and ki["sources"] is None
    ref = ki["transport_code"]
    pts = {"value": np.array([1400.0, 800.0]), "psi_N": np.array([0.1, 0.5]), "sigma": np.array([50.0, 50.0])}
    asm = dict(zeff_candidates={"flat": ("zeff", 1.8 * np.ones(11))}, zeff_source="flat", z_imp=6.0,
               ti_coverage=dict(points=pts, core_psi_n_max=None))
    prof = dict(max_gap_s=0.040, coordinate="rho_tor_norm", assemble=asm)
    ki = d3d.kinetic_inputs(path, 2.51, measurements=MEAS, transport_code=tc, fast_ion_source="transport_code",
                            profiles=prof)
    assert ki["fast_ion_source"]["used"] == "transport_code" and ki["sources"] is ki["transport_code"]
    assert "TC at the stored time 2.5 s" in ki["fast_ion_source"]["reason"]
    assert np.array_equal(ki["sources"].p_fast, ref.p_fast) and np.array_equal(ki["sources"].jtor_r0_cd,
                                                                               ref.jtor_r0_cd)
    # the kinetics part's fast-ion density is the run's NBI:ENBEAM at the stored time (2500 ms), linear in rho
    rho = np.linspace(0.0, 1.0, 11)
    kin = ki["kinetics"]
    assert np.allclose(kin.x, rho) and np.allclose(kin.n_fast, 2e18 * (1 - rho ** 2) * 1.1, rtol=1e-12, atol=0.0)
    with pytest.raises(ValueError, match="the fast-ion density is the run's NBI:ENBEAM"):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, transport_code=tc, fast_ion_source="transport_code",
                           profiles=dict(prof, assemble=dict(asm, n_fast="none")))
    with pytest.raises(d3d.TransportCodeNotCovered):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, transport_code=dict(tc, max_offset_s=0.005),
                           fast_ion_source="transport_code")
    with pytest.raises(ValueError, match="needs the transport_code options"):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, fast_ion_source="transport_code")
    with pytest.raises(ValueError, match="give psi_n_of_rho, or the equilibrium part"):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, transport_code={k: v for k, v in tc.items()
                                                                          if k != "psi_n_of_rho"})
    for gone in ("auto", "beam_model", "transport_code_where_covered"):          # removed values: no alias
        with pytest.raises(ValueError, match="fast_ion_source must be one of"):
            d3d.kinetic_inputs(path, 2.51, measurements=MEAS, fast_ion_source=gone)
    assert d3d.FAST_ION_SOURCES == ("classical_slowing_down", "transport_code")


# ------------------------------------------------------------------------------------------------ IDA-lite files
IDA_X = np.linspace(0.0, 1.2, 25)


def _ida_file(path, times=(2500, 2520), layout=2, units=None, nan_at=None):
    '''A synthetic IDA-lite file of the direct layout: per time k the profiles (1 + 0.1 k) x shape, with _err'''
    import h5py
    u = dict({"n_e": "m^-3", "T_e": "eV", "T_12C6": "keV", "n_12C6": "m^-3", "omega_tor_12C6": "1/s"},
             **(units or {}))
    base_vals = {"n_e": 4e19, "T_e": 3e3, "T_12C6": 2.5, "n_12C6": 2e17, "omega_tor_12C6": 1e5}
    with h5py.File(path, "w") as f:
        f["psi_n"] = IDA_X.astype(np.float32)
        f["time"] = np.asarray(times, np.int64)
        f["time_win_start"] = np.asarray(times, float) * 1e-3 - 0.1
        f["time_win_end"] = np.asarray(times, float) * 1e-3 + 0.1
        for v, b in base_vals.items():
            a = np.array([b * (1.0 + 0.1 * k) * (1.3 - IDA_X ** 2) for k in range(len(times))])
            if nan_at is not None and v == "T_e":
                a[:, nan_at] = np.nan
            if layout == 3:
                a = np.array([a] * 4).transpose(1, 0, 2)
            f[v] = a
            f[v + "_err"] = 0.1 * a
            for name in (v, v + "_err"):
                if u[v] is not None:
                    f[name].attrs["unit"] = u[v]
    return str(path)


def test_ida_lite_profiles(tmp_path):
    '''SI values on the file's psi_N, linear in time between stored times or the nearest stored time within a stated
    offset; uncertainties carried; refused: no time rule, no time unit, an empty unit, fill values, a 3-D layout.'''
    p = _ida_file(tmp_path / "a.cdf")
    shape = 1.3 - IDA_X ** 2
    out = d3d.ida_lite_profiles(p, 2.51, time_unit="ms", max_gap_s=0.040,
                                nodes=("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT", "TROTFIT"))
    # halfway between 2500 ms (factor 1.0) and 2520 ms (1.1): 1.05; T_12C6 stored in keV -> x 1e3 eV
    assert out["coordinate"] == "psi_n" and np.array_equal(out["x"], IDA_X.astype(np.float32).astype(float))
    assert np.allclose(out["values"]["EDENSFIT"], 4e19 * 1.05 * shape, rtol=1e-6)
    assert np.allclose(out["values"]["ITEMPFIT"], 2.5e3 * 1.05 * shape, rtol=1e-6)
    assert np.allclose(out["errors"]["ITEMPFIT"], 0.1 * 2.5e3 * 1.05 * shape, rtol=1e-6)
    assert out["variables"]["ITEMPFIT"] == "T_12C6" and out["units"]["ITEMPFIT"]["factor"] == 1e3
    assert out["units"]["TROTFIT"]["si"] == "rad/s" and out["coverage"]["EDENSFIT"]["bracket"] == [0, 1]
    one = _ida_file(tmp_path / "one.cdf", times=(2500,))
    near = d3d.ida_lite_profiles(one, 2.51, time_unit="ms", max_offset_s=0.030)
    assert np.allclose(near["values"]["ETEMPFIT"], 3e3 * shape, rtol=1e-6)
    assert near["coverage"]["ETEMPFIT"]["offset_s"] == pytest.approx(-0.01)
    with pytest.raises(d3d.IdaLiteNotCovered, match="nearest stored time"):
        d3d.ida_lite_profiles(one, 2.51, time_unit="ms", max_offset_s=0.005)
    with pytest.raises(ValueError, match="state max_gap_s and/or max_offset_s"):
        d3d.ida_lite_profiles(one, 2.51, time_unit="ms")
    with pytest.raises(ValueError, match="time_unit"):
        d3d.ida_lite_profiles(one, 2.51, time_unit="", max_offset_s=0.03)
    bare = _ida_file(tmp_path / "bare.cdf", units={"T_e": None})
    with pytest.raises(ValueError, match="IDA-lite T_e: stored unit '' is empty"):
        d3d.ida_lite_profiles(bare, 2.51, time_unit="ms", max_gap_s=0.040)
    assert d3d.ida_lite_profiles(bare, 2.51, time_unit="ms", max_gap_s=0.040, units={"ETEMPFIT": "eV"})[
        "units"]["ETEMPFIT"]["source"] == "caller"
    with pytest.raises(ValueError, match="T_e: 1 grid points hold no value"):
        d3d.ida_lite_profiles(_ida_file(tmp_path / "nan.cdf", nan_at=24), 2.51, time_unit="ms", max_gap_s=0.040)
    with pytest.raises(ValueError, match="3-D sample layout is not read"):
        d3d.ida_lite_profiles(_ida_file(tmp_path / "ens.cdf", layout=3), 2.51, time_unit="ms", max_gap_s=0.040)


def test_ida_lite_nearest_time_tie_goes_to_the_earlier(tmp_path):
    '''The nearest stored IDA-lite time (max_offset_s): a slice exactly halfway between two stored times takes the
    earlier one, whichever way the float round-off of t_k - t falls, and the choice is recorded (stored time, offset,
    tie, rule); a slice nearer to the later time takes the later one, not a tie.'''
    shape = 1.3 - IDA_X ** 2
    for times, t in (((2215, 2225), 2.22), ((1875, 1885), 1.88), ((1975, 1985), 1.98)):
        p = _ida_file(tmp_path / f"tie{times[0]}.cdf", times=times)
        out = d3d.ida_lite_profiles(p, t, time_unit="ms", max_offset_s=0.030)
        tc = out["time_choice"]
        assert tc["stored_time_s"] == times[0] * 1e-3 and tc["tie"] is True and out["time_index"] == 0
        assert tc["offset_s"] == pytest.approx(-0.005, abs=1e-12) and "a tie" in tc["rule"]
        assert tc["neighbors_s"] == [None, times[1] * 1e-3] and tc["max_offset_s"] == 0.030
        assert np.allclose(out["values"]["ETEMPFIT"], 3e3 * shape, rtol=1e-6)          # time 0: factor 1.0
    p = _ida_file(tmp_path / "late.cdf", times=(2215, 2225))
    late = d3d.ida_lite_profiles(p, 2.221, time_unit="ms", max_offset_s=0.030)
    assert late["time_choice"]["stored_time_s"] == 2.225 and late["time_choice"]["tie"] is False
    assert late["time_index"] == 1
    lin = d3d.ida_lite_profiles(p, 2.22, time_unit="ms", max_gap_s=0.040)            # linear in time: no choice
    assert "time_choice" not in lin and lin["coverage"]["ETEMPFIT"]["weight"] == pytest.approx(0.5)
    with pytest.raises(d3d.IdaLiteNotCovered, match="nearest stored time"):         # the limit is unchanged
        d3d.ida_lite_profiles(p, 2.22, time_unit="ms", max_offset_s=0.004)


def test_nearest_stored_time_rule():
    '''The shared rule: the nearest stored time, a tie (distances equal within TIE_ROUNDOFF_S) to the earlier; the
    float round-off of t_k - t (2.225 - 2.22 < 2.22 - 2.215 in binary) does not decide.'''
    tt = np.array([2215.0, 2225.0]) * 1e-3
    assert int(np.argmin(np.abs(tt - 2.22))) == 1                       # what round-off alone would pick
    assert d3d.nearest_stored_time(tt, 2.22) == (0, pytest.approx(0.005), True)
    assert d3d.nearest_stored_time(tt, 2.2201)[0:3:2] == (1, False)
    assert d3d.nearest_stored_time([2.5], 2.51)[0:3:2] == (0, False)
    assert d3d.nearest_stored_time([2.48, 2.50, 2.52], 2.51) == (1, pytest.approx(0.01), True)
    assert d3d.TIE_ROUNDOFF_S == 1e-9


def test_kinetic_inputs_ida_lite_with_profile_fit_fallback(tmp_path, device):
    '''IDA-lite preferred when given and covering; the profile fits only as the stated fallback (file absent or not
    covering), with the route recorded; no fallback stated: refused.'''
    nodes = dict(BEAM)
    for name, scale, units in (("EDENSFIT", 5.0, "10^19/m^3"), ("ETEMPFIT", 2.0, "keV"), ("ITEMPFIT", 1.5, "keV")):
        nodes[f"\\TOP.PROFILES.{name}"] = {"data": np.array([scale * (1.05 - sfile.RHO ** 2)] * 3), "units": units,
                                            "dims": [sfile.RHO, sfile.TP], "dim_units": ["", "ms"]}
    path = fetched(tmp_path, device, nodes=nodes, profile_tree="PROF")
    ida = dict(path=_ida_file(tmp_path / "i.cdf"), time_unit="ms", max_gap_s=0.040)
    ki = d3d.kinetic_inputs(path, 2.51, measurements=MEAS, profiles=dict(ida_lite=ida))
    pr = ki["profiles"]
    assert pr["route"]["used"] == "ida_lite" and pr["coordinate"] == "psi_n" and pr["x"].size == IDA_X.size
    assert ki["parts"]["profiles"] == {"present": True, "reason": "ida_lite"}
    fb = dict(ida_lite=dict(ida, max_gap_s=0.010), fallback="profile_fits", max_gap_s=0.040, coordinate="psi_n")
    ki = d3d.kinetic_inputs(path, 2.51, measurements=MEAS, profiles=fb)
    assert ki["profiles"]["route"]["used"] == "profile_fits" and "does not cover" in ki["profiles"]["route"]["reason"]
    assert np.allclose(ki["profiles"]["values"]["EDENSFIT"], 5e19 * (1.05 - sfile.RHO ** 2), rtol=1e-14)
    ki = d3d.kinetic_inputs(path, 2.51, measurements=MEAS, profiles=dict(fb, ida_lite=dict(ida, path=str(
        tmp_path / "absent.cdf"))))
    assert ki["profiles"]["route"]["used"] == "profile_fits" and "not found" in ki["profiles"]["route"]["reason"]
    with pytest.raises(d3d.IdaLiteNotCovered):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, profiles=dict(ida_lite=dict(ida, max_gap_s=0.010)))
    with pytest.raises(ValueError, match="state coordinate="):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, profiles=dict(ida_lite=ida, fallback="profile_fits"))
    with pytest.raises(ValueError, match="fallback must be one of"):
        d3d.kinetic_inputs(path, 2.51, measurements=MEAS, profiles=dict(ida_lite=ida, fallback="zipfit"))
