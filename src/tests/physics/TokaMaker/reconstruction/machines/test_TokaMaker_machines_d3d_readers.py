#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d readers of a kinetic fit's further inputs -- the IDA-lite file's effective charge,
# raw points, E_r, d psi_N/dR, midplane radius and q; beams from an IMAS nbi description with their optics; the
# EFIT run's averaging window (TAVEM); psi_N of rho on a g-file geometry; the stated defaults.  Synthetic data only;
# any attempt to start a process fails the test.  Expected values are computed by hand in the comments.
import subprocess

import h5py
import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

import test_TokaMaker_machines_d3d as base
import test_TokaMaker_machines_d3d_shot_file as sfile
from OpenFUSIONToolkit.machines import d3d

TREE = sfile.TREE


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


# ------------------------------------------------------------------------------------------------ IDA-lite file
X = np.linspace(0.0, 1.2, 25)            # the file's psi_N (0.05 apart)
NPTS = 6                                  # raw-point slots per time (padded with fill values)
FILL = 9.96921e36


def _ida_file(path, times=(2500, 2525), zeff_nan_at=None, drop=()):
    '''A synthetic IDA-lite file: per time k, n_e etc. (1 + 0.1 k) x (1.3 - psi^2); Zeff = 1.5 + 0.1 k + 0.5 psi;
    q = -(1 + 3 psi^2) (signed); Rmaj = 1.7 + 0.6 psi; E_r = 1e4 (psi - 0.5), NaN beyond psi = 1.12;
    dPsiN/dR = 2.0; raw carbon density and temperature points: 3 real points, then padding'''
    vals = {"n_e": (4e19, "m^-3"), "T_e": (3e3, "eV"), "T_12C6": (2.5e3, "eV"), "n_12C6": (2e17, "m^-3")}
    with h5py.File(path, "w") as f:
        f["psi_n"] = X.astype(np.float32)
        f["time"] = np.asarray(times, np.int64)
        f["time_win_start"] = np.asarray(times, float) * 1e-3 - 0.0125
        f["time_win_end"] = np.asarray(times, float) * 1e-3 + 0.0125
        nt = len(times)

        def put(name, a, unit):
            f[name] = np.asarray(a, np.float32)
            if unit is not None:
                f[name].attrs["unit"] = np.bytes_(unit)
        for v, (b, u) in vals.items():
            a = np.array([b * (1.0 + 0.1 * k) * (1.3 - X ** 2) for k in range(nt)])
            put(v, a, u)
            put(v + "_err", 0.1 * a, u)
        z = np.array([1.5 + 0.1 * k + 0.5 * X for k in range(nt)])
        if zeff_nan_at is not None:
            z[:, zeff_nan_at] = np.nan
        put("Zeff", z, "-")
        put("Zeff_err", 0.2 * np.ones_like(z), "-")
        put("q", np.array([-(1.0 + 3.0 * X ** 2)] * nt), "-")
        put("Rmaj_midplane", np.array([1.7 + 0.6 * X] * nt), "m")
        er = np.array([1e4 * (X - 0.5)] * nt)
        er[:, X > 1.12] = np.nan
        put("E_r", er, "V/m")
        put("dPsiN_dR_midplane", np.array([2.0 * np.ones_like(X)] * nt), "1/m")
        for q, scale, u in (("n_12C6", 2e17, "m^-3"), ("T_12C6", 2.5e3, "eV")):
            v = np.full((nt, NPTS), np.nan)
            e = np.full((nt, NPTS), np.nan)
            p = np.full((nt, NPTS), np.nan)
            v[:, :3] = scale * np.array([1.0, 0.8, 0.5])
            e[:, :3] = scale * np.array([0.1, 0.1, FILL])        # third uncertainty is a fill value -> NaN
            p[:, :3] = [0.1, 0.4, 0.8]
            v[:, 3] = FILL                                         # a fill-value point -> removed
            p[:, 3] = 0.9
            put("raw_" + q, v, u)
            put("raw_" + q + "_err", e, u)
            put("psin_" + q, p, None)
        for name in drop:
            del f[name]
    return str(path)


def test_ida_lite_further_quantities_and_raw_points(tmp_path):
    '''Z_eff, q, midplane radius, E_r and d psi_N/dR at the nearest stored time (2500 ms, 10 ms from 2.51 s), as
    stored; E_r keeps its missing points as NaN (2 points beyond psi_N 1.12) and counts them; raw points without
    padding, a fill-value uncertainty as NaN; the slice's averaging window as stored.'''
    p = _ida_file(tmp_path / "a.cdf")
    out = d3d.ida_lite_profiles(p, 2.51, time_unit="ms", max_offset_s=0.030,
                                nodes=("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT"),
                                quantities=("zeff", "q", "midplane_radius", "e_r", "dpsin_dr"),
                                raw_points=("ZDENSFIT", "ITEMPFIT"))
    x32 = X.astype(np.float32).astype(float)
    q = out["quantities"]
    assert np.array_equal(q["zeff"], (1.5 + 0.5 * X).astype(np.float32).astype(float))
    assert np.array_equal(q["q"], (-(1.0 + 3.0 * X ** 2)).astype(np.float32).astype(float))
    assert np.array_equal(out["quantity_errors"]["zeff"], np.full(X.size, np.float32(0.2)).astype(float))
    assert out["quantity_units"]["e_r"]["n_missing"] == 2 and np.all(np.isnan(q["e_r"][-2:]))
    assert out["quantity_units"]["zeff"]["si"] == "-" and out["quantity_units"]["midplane_radius"]["factor"] == 1.0
    assert out["time_index"] == 0 and out["slice_window"] == pytest.approx((2.4875, 2.5125), abs=1e-12)
    rn = out["raw_points"]["ZDENSFIT"]
    assert np.array_equal(rn["value"], (2e17 * np.array([1.0, 0.8, 0.5])).astype(np.float32).astype(float))
    assert np.array_equal(rn["psi_N"], np.array([0.1, 0.4, 0.8], np.float32).astype(float))
    assert np.isfinite(rn["sigma"][:2]).all() and np.isnan(rn["sigma"][2])
    assert out["raw_points"]["ITEMPFIT"]["units"]["si"] == "eV"
    # the effective charge is a profile: a missing point is refused (as n_e); raw points between two stored times:
    # refused; a file without the raw variables gives None, recorded
    with pytest.raises(ValueError, match="Zeff: 1 grid points hold no value"):
        d3d.ida_lite_profiles(_ida_file(tmp_path / "n.cdf", zeff_nan_at=3), 2.51, time_unit="ms", max_offset_s=0.03,
                              quantities=("zeff",))
    with pytest.raises(ValueError, match="raw points belong to one stored time"):
        d3d.ida_lite_profiles(p, 2.51, time_unit="ms", max_gap_s=0.040, raw_points=("ITEMPFIT",))
    none = d3d.ida_lite_profiles(_ida_file(tmp_path / "d.cdf", drop=("psin_T_12C6",)), 2.51, time_unit="ms",
                                 max_offset_s=0.03, raw_points=("ITEMPFIT",))
    assert none["raw_points"]["ITEMPFIT"] is None and "psin_T_12C6" in none["raw_points_absent"]["ITEMPFIT"]
    with pytest.raises(ValueError, match="no IDA-lite quantity 'zef'"):
        d3d.ida_lite_profiles(p, 2.51, time_unit="ms", max_offset_s=0.03, quantities=("zef",))
    # between the two stored times (max_gap_s): linear in time, as the profiles; no single slice window
    mid = d3d.ida_lite_profiles(p, 2.5125, time_unit="ms", max_gap_s=0.030, quantities=("zeff",))
    assert np.allclose(mid["quantities"]["zeff"], 1.55 + 0.5 * x32, rtol=1e-6) and "slice_window" not in mid


def test_profile_on_grid_pchip_and_linear():
    '''The resample onto the profile grid: PCHIP (default) reproduces the file's own values exactly at its points,
    stays between neighboring values (no overshoot; a non-negative profile or uncertainty stays non-negative, even
    across a pedestal step), leaves a point without a value as none at the same places as the linear resample, and
    refuses beyond the grid, an unknown method and a grid that does not increase; "linear" is np.interp.'''
    g = np.concatenate([np.linspace(0.0, 0.9, 10), np.linspace(0.92, 1.0, 9), [1.1, 1.2]])
    v = np.where(g < 0.95, 3.0 - g, 0.05)                    # a pedestal step: overshoot would show below 0.05
    v[-2:] = [0.0, 0.0]
    x = np.unique(np.concatenate([np.linspace(0.0, 1.0, 513), g[g <= 1.0]]))
    y = d3d.profile_on_grid(x, g, v, "n_e")
    k = np.searchsorted(g, x)
    on = (k < g.size) & (g[np.minimum(k, g.size - 1)] == x)
    assert on.sum() == np.sum(g <= 1.0) and np.array_equal(y[on], v[k[on]])
    lo, hi = np.minimum(v[k - 1], v[k]), np.maximum(v[k - 1], v[k])
    inner = ~on
    assert np.all(y[inner] >= lo[inner]) and np.all(y[inner] <= hi[inner]) and np.all(y >= 0.0)
    assert np.array_equal(y, d3d.profile_on_grid(x, g, v, "n_e", method="pchip"))
    assert np.allclose(y[inner], PchipInterpolator(g, v)(x[inner]), rtol=1e-14, atol=0)
    assert np.array_equal(d3d.profile_on_grid(x, g, v, "n_e", method="linear"), np.interp(x, g, v))
    vn = v.copy()
    vn[-1] = np.nan                                         # no value at psi_N 1.2
    yn, ln = d3d.profile_on_grid(g, g, vn, "q"), d3d.profile_on_grid(g, g, vn, "q", method="linear")
    assert np.array_equal(np.isnan(yn), np.isnan(ln)) and np.array_equal(yn[:-1], vn[:-1])
    with pytest.raises(ValueError, match="outside the file's grid"):
        d3d.profile_on_grid([1.3], g, v, "n_e")
    with pytest.raises(ValueError, match="method must be one of"):
        d3d.profile_on_grid(x, g, v, "n_e", method="cubic")
    with pytest.raises(ValueError, match="not strictly increasing"):
        d3d.profile_on_grid([0.5], [0.0, 0.5, 0.5, 1.0], [1.0, 2.0, 2.0, 3.0], "n_e")


def test_ida_lite_to_the_fit_inputs(tmp_path):
    '''Z_eff candidates and rule on a fit grid (PCHIP in psi_N by default, linear when named; refused beyond the
    file's grid), the E_r table of the MSE step (finite points only), the midplane radius up to the first point
    beyond psi_N = 1.'''
    p = _ida_file(tmp_path / "a.cdf")
    out = d3d.ida_lite_profiles(p, 2.51, time_unit="ms", max_offset_s=0.030, nodes=("ZDENSFIT",),
                                quantities=("zeff", "q", "midplane_radius", "e_r", "dpsin_dr"),
                                raw_points=("ZDENSFIT",))
    xf = np.linspace(0.0, 1.0, 201)
    th = d3d.KINETIC_DEFAULTS["zeff_thresholds"]["value"]
    cands, rule = d3d.ida_lite_zeff_inputs(out, xf, slice_time=2.51, thresholds=th)
    g = out["x"]
    pch = [PchipInterpolator(g, out[a][b])(xf) for a, b in (("values", "ZDENSFIT"), ("quantity_errors", "zeff"))]
    assert np.allclose(cands["cer_carbon"]["value"], pch[0], rtol=1e-13, atol=0)
    assert np.allclose(cands["vb_zeff"]["sigma"], pch[1], rtol=1e-13, atol=0)
    lc, _ = d3d.ida_lite_zeff_inputs(out, xf, slice_time=2.51, thresholds=th, method="linear")
    assert np.array_equal(lc["cer_carbon"]["value"], np.interp(xf, g, out["values"]["ZDENSFIT"]))
    assert np.array_equal(lc["vb_zeff"]["sigma"], np.interp(xf, g, out["quantity_errors"]["zeff"]))
    assert cands["cer_carbon"]["kind"] == "impurity_density" and cands["vb_zeff"]["kind"] == "zeff"
    assert cands["cer_carbon"]["fit_points"]["value"].size == 3
    assert np.all(rule["q"] > 0) and rule["q"][0] == pytest.approx(1.0) and rule["thresholds"] == th
    assert rule["slice_window"] == out["slice_window"] and rule["slice_time"] == 2.51
    with pytest.raises(ValueError, match="outside the file's grid"):
        d3d.ida_lite_zeff_inputs(out, np.linspace(0.0, 1.3, 5), slice_time=2.51, thresholds=th)
    er = d3d.ida_lite_mse_er(out)
    assert er["psi_n"].size == X.size - 2 and np.all(np.isfinite(er["e_r"])) and np.all(er["dpsin_dr"] == 2.0)
    xm, rm, lab = d3d.ida_lite_midplane_radius(out)
    # psi_N 0 .. 1.0 is 21 points, plus the first beyond: 22
    assert xm.size == 22 and xm[-1] > 1.0 and xm[-2] <= 1.0 and np.array_equal(rm, out["quantities"][
        "midplane_radius"][:22]) and "Rmaj_midplane" in lab
    with pytest.raises(ValueError, match="quantities=\\('e_r', 'dpsin_dr'"):
        d3d.ida_lite_mse_er(d3d.ida_lite_profiles(p, 2.51, time_unit="ms", max_offset_s=0.03))


# ------------------------------------------------------------------------------------------------ beams, nbi IDS
#: Beam power nodes of every source (the node path), 5 samples at 2490 .. 2510 ms; within 10 ms of 2510 ms the last
#: three are used.  30L: 3, 4, 5 MW -> 4 MW; 15L: 2 MW; 21L: 1 MW; the others 0 (off).
PT = np.array([2490.0, 2495.0, 2500.0, 2505.0, 2510.0])
POWER = {"30L": [1e6, 2e6, 3e6, 4e6, 5e6], "15L": [2e6] * 5, "21L": [1e6] * 5}


def _beam_nodes(time_unit="ms"):
    out = {}
    for b in d3d.BEAM_NAMES:
        out[f"\\NB::TOP.NB{b}.PINJ_{b}"] = {"data": np.array(POWER.get(b, [0.0] * 5)), "units": "W",
                                            "dims": [PT], "dim_units": [time_unit]}
    return out


TI = np.array([2.48, 2.502, 2.506, 2.51, 2.514, 2.518, 2.55])       # description times [s]; window: indices 1 .. 5
INW = np.array([0, 1, 1, 1, 1, 1, 0], bool)


def _unit(f, i, name, power, energy, direction=1, aperture=True):
    U = f.create_group(f"nbi/unit/{i}")
    U["name"] = np.bytes_(name)
    U["species/a"], U["species/z_n"] = 2.0, 1.0
    U["power_launched/data"] = np.asarray(power, float)
    U["energy/data"] = np.asarray(energy, float)
    U["beam_current_fraction/data"] = np.array([[5.0] * TI.size, [3.0] * TI.size, [2.0] * TI.size])
    G = U.create_group("beamlets_group/0")
    G["tangency_radius"], G["angle"], G["direction"] = 1.15, 0.0, direction
    G["position/r"], G["position/z"] = 8.0, 0.0
    G["width_horizontal"], G["width_vertical"] = 0.12, 0.48
    G["focus/focal_length_horizontal"], G["focus/focal_length_vertical"] = 1e31, 10.0
    G["divergence_component/0/particles_fraction"] = 1.0
    G["divergence_component/0/horizontal"], G["divergence_component/0/vertical"] = 0.0087, 0.0227
    if aperture:
        A = U.create_group("aperture/0")
        A["centre/r"], A["centre/z"], A["geometry_type"], A["radius"] = 6.0, 0.0, 2, 0.3


def _ids(path, split_21l_inside=True, drop_30l=False):
    '''30L (one group): 2 MW in the window, energy 80.0 keV then 81.0 keV -> median 81 keV; 15L: groups UP (1 MW)
    and LO (3 MW) -> weights 1/4, 3/4; MU without power in the window; 21L: one group, power in the window or (bad
    file) only outside it'''
    on = np.where(INW, 1.0, 0.0)
    with h5py.File(path, "w") as f:
        f["nbi/time"] = TI
        f["nbi/code/name"] = np.bytes_("synthetic beam module")
        f["nbi/ids_properties/source"] = np.bytes_("synthetic test description")
        e30 = np.array([7e4, 8.0e4, 8.1e4, 8.1e4, 8.1e4, 8.1e4, 9e4])
        units = [] if drop_30l else [("30L", 2e6 * on, e30)]
        units += [("15L_UP", 1e6 * on, 7.5e4 * np.ones(TI.size)),
                  ("15L_MU", np.where(INW, 0.0, 1e6), 7.0e4 * np.ones(TI.size)),
                  ("15L_LO", 3e6 * on, 7.6e4 * np.ones(TI.size)),
                  ("21L_UP", 1e6 * (on if split_21l_inside else 1.0 - on), 7.7e4 * np.ones(TI.size)),
                  ("33L", 0.0 * on, 8e4 * np.ones(TI.size))]
        for i, (n, p, e) in enumerate(units):
            _unit(f, i, n, p, e, aperture=(i == 0))
    return str(path)


def test_beams_from_an_nbi_description(tmp_path, device):
    '''Power from the beam nodes (30L 4 MW, 15L 2 MW split 0.5 / 1.5 MW over UP / LO, 21L 1 MW), energy and current
    fractions from the description's in-window samples (30L: median 81 keV; fractions 0.5, 0.3, 0.2), direction
    sign(direction x ip_sign); the group without in-window power gets no beam (recorded); the description's own
    provenance is recorded; optics from the same groups.'''
    from OpenFUSIONToolkit.TokaMaker.sources import NeutralBeam
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, sfile.conn(tmp_path), efit_tree=TREE, device=device, beam_tree="NB",
                        execute=sfile.host(nodes=_beam_nodes()))
    ids = _ids(tmp_path / "nbi.h5")
    opts = dict(ip_sign=-1, time_window=0.02, min_power_w=1e4, on_fraction=0.05)
    beams, rec = d3d.beams_from_nbi_ids(ids, path, 2.51, **opts)
    by = {b.name: b for b in beams}
    assert list(by) == ["30L", "15L_UP", "15L_LO", "21L_UP"] and all(isinstance(b, NeutralBeam) for b in beams)
    assert by["30L"].power == pytest.approx(4e6, rel=1e-15) and by["30L"].energy == 8.1e4
    assert by["30L"].current_fractions == pytest.approx((0.5, 0.3, 0.2), rel=1e-15)
    assert by["15L_UP"].power == pytest.approx(0.5e6) and by["15L_LO"].power == pytest.approx(1.5e6)
    assert by["15L_LO"].energy == 7.6e4 and all(b.direction == -1 for b in beams)
    assert (by["30L"].tangency_radius, by["30L"].source_r, by["30L"].vertical_angle) == (1.15, 8.0, 0.0)
    assert rec["sources"]["15L"]["groups_without_power"] == ["15L_MU"]
    assert rec["sources"]["15L"]["weights"] == pytest.approx({"15L_UP": 0.25, "15L_MU": 0.0, "15L_LO": 0.75})
    assert rec["sources"]["30R"]["used"] is False and rec["sources"]["30L"]["n_samples"] == 3
    assert rec["description"]["provenance"]["code/name"] == "synthetic beam module"
    assert rec["P_total_W"] == pytest.approx(7e6)
    # the window is tested in the stored unit (ms): around 2500 ms both edge samples (2490, 2510 ms) are kept
    edge = d3d.beams_from_nbi_ids(ids, path, 2.5, **opts)[1]["sources"]["30L"]
    assert edge["n_samples"] == 5 and edge["power_mean_w"] == 3.0e6
    assert edge["window_stored_unit"] == {"unit": "ms", "t": 2500.0, "half_width": 10.0}
    assert d3d.beams_from_nbi_ids(ids, path, 2.51, **dict(opts, ip_sign=1))[0][0].direction == 1
    optics, orec = d3d.beam_optics_from_nbi_ids(ids, beams)
    assert set(optics) == set(by) and optics["30L"].width_h == 0.12 and len(optics["30L"].apertures) == 1
    assert optics["30L"].divergence[0].vertical == 0.0227 and orec["units"]["15L_UP"]["apertures"] == []
    # a source on with no group power in the window: refused, never split by power from outside the window
    with pytest.raises(d3d.BeamSplitOutsideWindow, match="21L: injects .* outside the window: refused"):
        d3d.beams_from_nbi_ids(_ids(tmp_path / "bad.h5", split_21l_inside=False), path, 2.51, **opts)
    with pytest.raises(ValueError, match="30L: on .* absent from the beam description"):
        d3d.beams_from_nbi_ids(_ids(tmp_path / "no30.h5", drop_30l=True), path, 2.51, **opts)
    with pytest.raises(ValueError, match="on_fraction must be a finite number"):
        d3d.beams_from_nbi_ids(ids, path, 2.51, **dict(opts, on_fraction=None))


def test_beams_from_an_nbi_description_without_a_stored_time_unit(tmp_path, device):
    '''Power nodes stored with an empty time unit (as a live fetch stores them): the module's BEAM_TIME_UNIT (ms) is
    taken, recorded per source as the module's and not the file's, and the beams equal those of the same nodes stored
    with 'ms'; the caller's time_axis wins (recorded as the caller's); a slice time outside the nodes' time range in
    that unit is refused; the stored-unit file is recorded "as stored" as before.'''
    ids = _ids(tmp_path / "nbi.h5")
    opts = dict(ip_sign=-1, time_window=0.02, min_power_w=1e4, on_fraction=0.05)
    paths = {}
    for unit in ("ms", ""):
        paths[unit] = str(tmp_path / f"d{unit or '_blank'}.h5")
        d3d.fetch_discharge(5, paths[unit], sfile.conn(tmp_path), efit_tree=TREE, device=device, beam_tree="NB",
                            execute=sfile.host(nodes=_beam_nodes(unit)))
    ref, rrec = d3d.beams_from_nbi_ids(ids, paths["ms"], 2.51, **opts)
    assert rrec["time_axis"] == "as stored" and all(r["time_axis"] == "as stored" for r in rrec["sources"].values())
    beams, rec = d3d.beams_from_nbi_ids(ids, paths[""], 2.51, **opts)
    assert [(b.name, b.power, b.energy, b.direction) for b in beams] == [(b.name, b.power, b.energy, b.direction)
                                                                         for b in ref]
    assert rec["P_total_W"] == rrec["P_total_W"]
    for src, r in rec["sources"].items():
        assert (r["n_samples"], r["power_mean_w"], r["window_stored_unit"]) == (
            rrec["sources"][src]["n_samples"], rrec["sources"][src]["power_mean_w"],
            rrec["sources"][src]["window_stored_unit"])
        ta = r["time_axis"]
        assert (ta["stored"], ta["used"], ta["source"], ta["check"]["range"]) == ("", "ms", "module", [2490.0, 2510.0])
    assert rec["time_axis"]["source"] == "module" and rec["time_axis"]["used"] == "ms"
    assert rec["time_axis"]["where_no_unit_stored"] == sorted(f"{b} PINJ" for b in d3d.BEAM_NAMES)
    _, crec = d3d.beams_from_nbi_ids(ids, paths[""], 2.51, time_axis="ms", **opts)
    assert crec["time_axis"] == "ms" and all(r["time_axis"]["source"] == "caller" for r in crec["sources"].values())
    with pytest.raises(ValueError, match=r"30L PINJ: the file states no unit .* 2489 lies outside the stored range"):
        d3d.beams_from_nbi_ids(ids, paths[""], 2.489, **opts)


# ------------------------------------------------------------------------------------------------ TAVEM
def test_efit_averaging_window_from_tavem(tmp_path, device):
    '''time_window = 2 x TAVEM at the slice, on the a-file time base ATIME by exact match: TAVEM stored in s
    (0.01 + 0.001 k at index k) -> 2510 ms (k = 3): 2 x 0.013 = 0.026 s; stored in ms: the same window; an empty
    unit is refused unless stated; a time not on ATIME is refused; a file without TAVEM is refused.'''
    a = f"\\{TREE}::TOP.RESULTS.AEQDSK."
    assert "TAVEM" in [n.expression.rsplit(".", 1)[1] for n in d3d.request_nodes(efit_tree=TREE)["magnetics"]]
    tav = 0.01 + 0.001 * np.arange(sfile.MT.size)
    path = str(tmp_path / "s.h5")
    d3d.fetch_discharge(5, path, sfile.conn(tmp_path), efit_tree=TREE, device=device,
                        execute=sfile.host(nodes={a + "TAVEM": {"data": tav, "units": "s"}}))
    w, rec = d3d.efit_averaging_window(path, 2.51)
    assert w == 2.0 * tav[3] and rec["tavem_s"] == tav[3] and rec["index"] == 3 and rec["unit_source"] == "server"
    p2 = str(tmp_path / "m.h5")
    d3d.fetch_discharge(5, p2, sfile.conn(tmp_path), efit_tree=TREE, device=device,
                        execute=sfile.host(nodes={a + "TAVEM": {"data": tav * 1e3, "units": "ms"}}))
    assert d3d.efit_averaging_window(p2, 2.51)[0] == pytest.approx(0.026, rel=1e-15)
    p3 = str(tmp_path / "e.h5")
    d3d.fetch_discharge(5, p3, sfile.conn(tmp_path), efit_tree=TREE, device=device,
                        execute=sfile.host(nodes={a + "TAVEM": {"data": tav, "units": ""}}))
    with pytest.raises(ValueError, match="TAVEM: stored unit '' is not a time unit"):
        d3d.efit_averaging_window(p3, 2.51)
    assert d3d.efit_averaging_window(p3, 2.51, units="s")[1]["unit_source"] == "caller"
    with pytest.raises(ValueError, match="contradicts the stored unit"):
        d3d.efit_averaging_window(path, 2.51, units="ms")
    with pytest.raises(ValueError, match="holds this time 0 times"):
        d3d.efit_averaging_window(path, 2.505)
    p4 = str(tmp_path / "n.h5")
    d3d.fetch_discharge(5, p4, sfile.conn(tmp_path), efit_tree=TREE, device=device,
                        execute=sfile.host(drop=[a + "TAVEM"]))
    with pytest.raises(ValueError, match="TAVEM not readable: .*recorded as not available by the fetch.*refetch=True"):
        d3d.efit_averaging_window(p4, 2.51)


# ------------------------------------------------------------------------------------------------ psi_N of rho
def test_psi_n_of_rho_on_the_gfile_tables():
    '''Linear in the traced surfaces' tables with the axis (0, 0) and the boundary (1, 1) added: rho_n = sqrt(psi_n)
    on psi_n = 0.1 .. 0.9 -> psi_N(rho) at the table points exactly, linear between them; outside [0, 1] refused.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.gfile_geometry import GfileGeometry
    psi = np.linspace(0.1, 0.9, 9)
    g = GfileGeometry(geometry=None, psi_n=psi, rho_n=np.sqrt(psi), surface_B=[], surface_w=[], avg_r=psi,
                      avg_inv_r=psi)
    pt, rt = g.psi_rho_tables()
    assert pt[0] == 0.0 and pt[-1] == 1.0 and rt[0] == 0.0 and rt[-1] == 1.0 and pt.size == 11
    assert np.array_equal(g.psi_n_of_rho(np.sqrt(psi)), psi)
    r = 0.5 * (np.sqrt(0.1) + np.sqrt(0.2))
    assert g.psi_n_of_rho(r) == pytest.approx(0.15, rel=1e-14)
    assert g.psi_n_of_rho(0.0) == 0.0 and g.psi_n_of_rho(1.0) == 1.0
    with pytest.raises(ValueError, match="rho must lie in"):
        g.psi_n_of_rho([1.1])


# ------------------------------------------------------------------------------------------------ stated defaults
def test_kinetic_defaults_carry_values_and_sources():
    '''Every entry has a value and a one-line source; the Z_eff thresholds are the rule's full key set (accepted by
    the rule's own threshold class); the values the validation suite used.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.zeff_sources import THRESHOLD_KEYS, ZeffRuleThresholds
    K = d3d.KINETIC_DEFAULTS
    assert d3d.KINETIC_DEFAULTS_VERSION == 13
    assert K["export_order"]["value"] == 3 and K["write_pfile"]["value"] is True
    assert (K["output_lcfs_pad"]["value"], K["output_truncate_eq"]["value"]) == (1e-4, True)
    for k, v in K.items():
        assert set(v) == {"value", "source"} and isinstance(v["source"], str) and v["source"], k
        assert "\n" not in v["source"] and v["source"].isascii(), k
    th = K["zeff_thresholds"]["value"]
    assert set(th) == set(THRESHOLD_KEYS) and ZeffRuleThresholds.coerce(th).as_dict() == th
    assert (K["ti_core_psi_n_max"]["value"], K["beam_window_s"]["value"], K["beam_min_power_w"]["value"]) == \
        (0.5, 0.1, 1e4)
    assert K["beam_model"]["value"]["n_beamlets"] == 128 and K["beam_model"]["value"]["smoothing_width"] == 0.05
    assert K["profile_max_offset_s"]["value"] == 0.03 and K["z_imp"]["value"] == 6.0
    assert K["efit_tree"]["value"] == "EFIT02" and K["profile_resample"]["value"] == "pchip"
    assert "validation suite" in K["beam_on_fraction"]["source"]
