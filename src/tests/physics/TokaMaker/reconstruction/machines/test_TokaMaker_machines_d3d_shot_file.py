#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d fetch entry point and discharge file.  No network and no experimental data: a fake
# login host (d3d_testing.FakeLoginHost) runs the module's real remote pull script against a fake MDSplus serving
# synthetic nodes, on the local file system; any attempt to start a process fails the test.
import json
import os
import re
import subprocess

import numpy as np
import pytest

import test_TokaMaker_machines_d3d as base
from d3d_testing import FakeLoginHost, FakeMDSplus, kfile_text, mhdin_text
from OpenFUSIONToolkit.machines import d3d

TREE, MT = "MYEFIT", np.array([2480.0, 2490.0, 2500.0, 2510.0, 2520.0])    # 5 EFIT times [ms]
MEASURED = {"SILOPT", "EXPMPI", "FCCURT", "ECCURT", "PLASMA", "DIAMAG", "TANGAM"}
PER_TIME = ("PSIREF", "PLASMA", "SIGPASMA", "FWTPASMA", "CPASMA", "CHIPASMA", "DIAMAG", "SIGDIA", "FWTDIA", "CDFLUX",
            "CHIDFLUX")


@pytest.fixture(autouse=True)
def no_process(monkeypatch):
    def refuse(*a, **k):
        raise AssertionError("a test tried to start a process")
    monkeypatch.setattr(subprocess, "run", refuse)
    monkeypatch.setattr(subprocess, "Popen", refuse)


@pytest.fixture
def device(tmp_path):
    p = tmp_path / "mhdin.dat"
    p.write_text(mhdin_text(base.LOOPS, base.PROBES, base.TURNS, base.ECID))
    return d3d.device_from_mhdin(str(p))


def arrays_at(k):
    '''EFIT arrays at time index k: the base test's arrays (at k = 2, 2500 ms, exactly) with the measured values
    shifted by 0.001 (k - 2), plus a diamagnetic group'''
    a = {key.upper(): np.asarray(v, float) for key, v in base._arrays().items()}
    a.update(DIAMAG=np.array([1.5e-3]), SIGDIA=np.array([1e-4]), FWTDIA=np.array([1.0]), CDFLUX=np.array([1.5e-3]),
             CHIDFLUX=np.array([0.0]))
    for key in MEASURED:
        a[key] = a[key] + 0.001 * (k - 2)
    a["MTIME"] = np.array([MT[k]])
    return a


def efit_server(tree=TREE, mtime_units="ms", drop=()):
    '''Synthetic EFIT nodes: per-time arrays as (time, channel), per-time scalars as (time,), MTIME (time,)'''
    rows = [arrays_at(k) for k in range(MT.size)]
    out = {}
    for key in rows[0]:
        if key in drop:
            continue
        stack = np.array([r[key] for r in rows])
        data = stack[:, 0] if (key in PER_TIME or key == "MTIME") else stack
        out[f"\\{tree}::TOP.MEASUREMENTS.{key}"] = {"data": data, "units": mtime_units if key == "MTIME" else ""}
    g = f"\\{tree}::TOP.RESULTS.GEQDSK."
    out.update({g + "BCENTR": {"data": -2.0 * np.ones(MT.size), "units": "T"}, g + "RZERO": {"data": 1.6955},
                g + "GTIME": {"data": MT.copy(), "units": "ms"}})
    return out


RHO = np.linspace(0.0, 1.0, 11)
TP = np.array([2480.0, 2500.0, 2520.0])                    # profile-fit times [ms]


def optional_server():
    '''Thomson (CORE, 3 channels x 4 frames), profile fits (3 times x 11 radii), one beam, transport code, extra'''
    out = {}
    ts = "\\TSTREE::TOP.TS.BLESSED.CORE:"
    ne = np.array([[4.0e19, 3.0e19, 2.0e19]] * 4)          # (frame, channel) [m^-3]
    out.update({ts + "TIME": {"data": np.array([2490.0, 2498.0, 2502.0, 2530.0]), "units": "ms"},
                ts + "R": {"data": np.array([1.9, 2.0, 2.1]), "units": "m"},
                ts + "Z": {"data": np.zeros(3), "units": "m"},
                ts + "DENSITY": {"data": ne, "units": "m^-3"}, ts + "DENSITY_E": {"data": 0.1 * ne, "units": "m^-3"},
                ts + "TEMP": {"data": 1e3 * ne / 1e19, "units": "eV"},
                ts + "TEMP_E": {"data": 1e2 * ne / 1e19, "units": "eV"}})
    for name, scale, units in (("EDENSFIT", 5.0, "10^19/m^3"), ("ETEMPFIT", 2.0, "keV")):
        prof = np.array([scale * (1.0 - RHO ** 2) * (1.0 + 0.1 * j) for j in range(TP.size)])   # (time, rho)
        out[f"\\TOP.PROFILES.{name}"] = {"data": prof, "dims": [RHO, TP], "units": units, "dim_units": ["", "ms"]}
    out["\\NB::TOP.NB30L.PINJ_30L"] = {"data": np.array([1.0e6, 2.0e6, 3.0e6, 4.0e6, 5.0e6]), "units": "W",
                                       "dims": [np.array([2490.0, 2495.0, 2500.0, 2505.0, 2510.0])],
                                       "dim_units": ["ms"]}
    pulled, _ = base._tc_pulled([2480.0, 2500.0, 2520.0], tree="TC")
    for (_, expr), rec in pulled.items():
        out[expr] = {"data": rec["data"], "dims": [rec["dim0"]], "units": rec["units"],
                     "dim_units": [rec["dim0_units"]]}
    out["\\X::TOP.EXTRA"] = {"data": np.arange(4.0), "units": "V"}
    return out


def conn(tmp_path, **kw):
    return d3d.Connection(host="userhost", server="dataserver", scratch_dir=str(tmp_path / "scratch"),
                          setup=[["module", "load", "x"]], **kw)


def host(**kw):
    nodes = efit_server()
    nodes.update(optional_server())
    nodes.update(kw.pop("nodes", {}))
    for k in kw.pop("drop", ()):
        nodes.pop(k)
    return FakeLoginHost(FakeMDSplus(nodes), **kw)


ALL_OPTIONS = dict(mse=True, thomson_tree="TSTREE", profile_tree="PROF", beam_tree="NB", transport_tree="TC",
                   extra=[("X", "\\X::TOP.EXTRA")])


# ------------------------------------------------------------------------------------------------ file
def test_fetch_round_trip_and_layout(tmp_path, device):
    path = str(tmp_path / "d.h5")
    fake = host()
    rep = d3d.fetch_discharge(12345, path, conn(tmp_path), efit_tree=TREE, device=device, execute=fake)
    assert rep["items"]["magnetics"]["status"] == "fetched" and set(rep["items"]) == {"magnetics"}
    data = d3d.read_shot_file(path)
    meta = data["meta"]
    assert meta["format"] == "OpenFUSIONToolkit DIII-D discharge file" and meta["discharge"] == 12345
    assert meta["status"]["magnetics"][TREE]["status"] == "fetched"
    # A5GAM .. are not magnetics; the optional magnetics nodes are all served: nothing missing
    assert meta["status"]["magnetics"][TREE]["missing_optional"] == []
    req = meta["requests"]["000"]["request"]
    assert req["options"]["efit_tree"] == TREE and req["outcome"] == "done"
    assert req["items"]["magnetics"]["commands"][0][:5] == ["ssh", "-o", "BatchMode=yes", "--", "userhost"]
    sil = data["efit"][TREE]["measurements"]["SILOPT"]
    assert sil["expression"] == "\\MYEFIT::TOP.MEASUREMENTS.SILOPT" and sil["tree"] == TREE
    assert sil["status"] == "fetched" and sil["item"] == "magnetics" and sil["reader_units"] == "Wb/rad, EFIT sign"
    assert sil["units"] == "" and np.array_equal(sil["data"], np.array([arrays_at(k)["SILOPT"] for k in range(5)]))
    assert data["efit"][TREE]["measurements"]["MTIME"]["units"] == "ms"
    assert data["efit"][TREE]["geqdsk"]["RZERO"]["data"] == 1.6955
    # the device is stored and read back as it was
    back = d3d.load_device(data)
    assert back.flux_loops == device.flux_loops and back.probes == device.probes and back.f_coils == device.f_coils
    assert back.e_coils == device.e_coils and back.probe_n_avg == 25 and back.source == device.source
    # no transfer file is left, locally or on the login host
    assert not os.path.exists(path + ".transfer") and os.listdir(tmp_path / "scratch") == []
    text = d3d.describe_shot_file(path)
    assert "discharge 12345" in text and re.search(r"magnetics +MYEFIT: fetched \(35 nodes stored, 0 not", text)
    assert re.search(r"mse +not requested", text)


def test_file_of_another_discharge_is_refused(tmp_path):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(1, path, conn(tmp_path), efit_tree=TREE, execute=host())
    with pytest.raises(ValueError, match="holds discharge 1, not 2"):
        d3d.fetch_discharge(2, path, conn(tmp_path), efit_tree=TREE, execute=host())


@pytest.mark.parametrize("item,option", [("mse", dict(mse=True)), ("thomson", dict(thomson_tree="TSTREE")),
                                         ("profiles", dict(profile_tree="PROF")), ("beams", dict(beam_tree="NB")),
                                         ("transport_code", dict(transport_tree="TC")),
                                         ("extra", dict(extra=[("X", "\\X::TOP.EXTRA")]))])
def test_each_opt_in_item(tmp_path, item, option):
    off, on = str(tmp_path / "off.h5"), str(tmp_path / "on.h5")
    f_off, f_on = host(), host()
    d3d.fetch_discharge(5, off, conn(tmp_path), efit_tree=TREE, execute=f_off)
    rep = d3d.fetch_discharge(5, on, conn(tmp_path), efit_tree=TREE, execute=f_on, **option)
    assert item not in d3d.read_shot_file(off)["meta"]["status"]
    assert len(f_off.pulled_specs) == 1 and len(f_on.pulled_specs) == 2
    assert rep["items"][item]["status"] == "fetched"
    data = d3d.read_shot_file(on)
    assert data["meta"]["status"][item][rep["items"][item]["source"]]["status"] == "fetched"
    stored = [n for _, n in d3d.shot_file.iter_nodes(data) if n["item"] == item and n["status"] == "fetched"]
    assert stored and {n["expression"] for n in stored} <= {e for _, e in f_on.pulled_specs[1]}


def test_mse_is_opt_in_and_only_mse_nodes_are_pulled(tmp_path):
    nodes = d3d.request_nodes(efit_tree=TREE)
    assert set(nodes) == {"magnetics"}
    assert not any("GAM" in n.expression for n in nodes["magnetics"])
    req = [n.expression.rsplit(".", 1)[1] for n in nodes["magnetics"] if n.required]
    assert req == ["MTIME", "SILOPT", "SIGSIL", "FWTSI", "CSILOP", "SAISIL", "EXPMPI", "SIGMPI", "FWTMP2", "CMPR2",
                   "SAIMPI", "FCCURT", "SIGFCC", "FWTFC", "CCBRSP", "CHIFCC", "ECCURT", "SIGECC", "FWTEC", "CECURR",
                   "CHIECC", "PLASMA", "SIGPASMA", "FWTPASMA", "CPASMA", "CHIPASMA"]
    m = d3d.request_nodes(efit_tree=TREE, mse=True)["mse"]
    assert [n.expression.rsplit(".", 1)[1] for n in m if not n.required] == ["A5GAM", "A6GAM", "A7GAM"]


def test_optional_item_absent_is_recorded_not_failed(tmp_path):
    path = str(tmp_path / "d.h5")
    ts = [e for e in optional_server() if "TSTREE" in e]
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, thomson_tree="TSTREE", mse=True,
                              execute=host(drop=ts))
    assert rep["items"]["magnetics"]["status"] == "fetched" and rep["items"]["mse"]["status"] == "fetched"
    th = d3d.read_shot_file(path)["meta"]["status"]["thomson"]["TSTREE"]
    assert th["status"] == "not available" and "TreeNNF" in th["reason"]
    node = d3d.read_shot_file(path)["thomson"]["TSTREE"]["CORE"]["DENSITY"]
    assert node["status"] == "not available" and "data" not in node and "TreeNNF" in node["reason"]
    # MSE: the optional coefficients A5..A7 are not served; recorded, the item is fetched
    mse = d3d.read_shot_file(path)["meta"]["status"]["mse"][TREE]
    assert mse["status"] == "fetched" and len(mse["missing_optional"]) == 3


def test_required_item_absent_fails_with_the_node_and_keeps_the_file(tmp_path):
    path = str(tmp_path / "d.h5")
    with pytest.raises(d3d.FetchError, match=r"required item 'magnetics'.*TOP\.MEASUREMENTS\.FCCURT.*TreeNNF.*EFIT "
                                             r"tree name"):
        d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host(
            drop=["\\MYEFIT::TOP.MEASUREMENTS.FCCURT"]))
    data = d3d.read_shot_file(path)
    st = data["meta"]["status"]["magnetics"][TREE]
    assert st["status"] == "not available" and st["missing_required"] == ["\\MYEFIT::TOP.MEASUREMENTS.FCCURT"]
    assert data["efit"][TREE]["measurements"]["SILOPT"]["status"] == "fetched"
    assert data["meta"]["requests"]["000"]["request"]["outcome"] == "required item not available"
    # a tree that cannot be opened: every node not available, same error
    with pytest.raises(d3d.FetchError, match="TreeFOPENR"):
        d3d.fetch_discharge(5, str(tmp_path / "e.h5"), conn(tmp_path), efit_tree=TREE,
                            execute=FakeLoginHost(FakeMDSplus(efit_server(), bad_trees=[TREE])))


def test_append_mse_to_an_existing_file_fetches_only_mse(tmp_path):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host())
    before = d3d.read_shot_file(path)["efit"][TREE]["measurements"]["SILOPT"]
    fake = host()
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, execute=fake)
    assert len(fake.pulled_specs) == 1 and all("GAM" in e for _, e in fake.pulled_specs[0])
    assert rep["items"]["magnetics"]["status"] == "fetched" and rep["items"]["magnetics"]["in_file"] > 0
    data = d3d.read_shot_file(path)
    after = data["efit"][TREE]["measurements"]["SILOPT"]
    assert after["request"] == before["request"] == "000" and after["fetched_utc"] == before["fetched_utc"]
    assert data["efit"][TREE]["mse"]["TANGAM"]["request"] == "001"
    assert data["meta"]["status"]["mse"][TREE]["status"] == "fetched" and len(data["meta"]["requests"]) == 2
    # refetch asks again for everything requested
    fake = host()
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, refetch=True, execute=fake)
    assert len(fake.pulled_specs) == 1 and len(fake.pulled_specs[0]) == len(d3d.request_nodes(
        efit_tree=TREE)["magnetics"])


def test_dry_run_runs_nothing_and_writes_nothing(tmp_path):
    def refuse(argv, timeout, stdout=None):
        raise AssertionError("dry run executed a command")
    path = str(tmp_path / "d.h5")
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, kfiles=["/runs/k000005.02500"],
                              execute=refuse, dry_run=True, **ALL_OPTIONS)
    assert not os.path.exists(path) and not os.path.exists(path + ".transfer")
    assert set(rep["items"]) == {"magnetics", "mse", "thomson", "profiles", "beams", "transport_code", "extra",
                                 "kfiles"}
    assert all(r["status"] == "would fetch" for r in rep["items"].values())
    pull = rep["items"]["mse"]["commands"]
    assert [c[-1].split()[0] for c in pull] == ["bash", "cat", "rm"]
    assert "\\MYEFIT::TOP.MEASUREMENTS.TANGAM" in rep["items"]["mse"]["fetch"]
    assert rep["items"]["kfiles"]["commands"] == [["ssh", "-o", "BatchMode=yes", "--", "userhost",
                                                   "cat -- /runs/k000005.02500"]]
    # a dry run on a file that holds magnetics reports them as in the file, with no command
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host())
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, execute=refuse, dry_run=True)
    assert rep["items"]["magnetics"]["status"] == "in file" and "commands" not in rep["items"]["magnetics"]
    assert rep["items"]["mse"]["status"] == "would fetch"


def test_partial_fetch_resumes(tmp_path):
    path = str(tmp_path / "d.h5")
    # steps 1-3 magnetics (pull, copy back, cleanup); step 4 = the MSE pull fails as a lost connection does
    fake = host(fail={4: 255})
    with pytest.raises(d3d.FetchError, match=r"step 'pull' failed \(return code 255\).*call fetch_discharge again"):
        d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, profile_tree="PROF", execute=fake)
    assert len(fake.calls) == 4
    st = d3d.read_shot_file(path)["meta"]["status"]
    assert st["magnetics"][TREE]["status"] == "fetched" and st["mse"][TREE]["status"] == "failed"
    assert st["profiles"]["PROF"]["status"] == "not fetched"
    assert d3d.read_shot_file(path)["meta"]["requests"]["000"]["request"]["outcome"] == "stopped"
    fake = host()
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, profile_tree="PROF", execute=fake)
    assert len(fake.pulled_specs) == 2 and not any("SILOPT" in e for s in fake.pulled_specs for _, e in s)
    assert rep["items"]["mse"]["status"] == rep["items"]["profiles"]["status"] == "fetched"


def test_timeout_and_closed_master_stop_the_fetch(tmp_path):
    with pytest.raises(d3d.FetchError, match=r"step 'pull' failed \(timed out after 3600 s\)"):
        d3d.fetch_discharge(5, str(tmp_path / "a.h5"), conn(tmp_path), efit_tree=TREE, execute=host(timeout_at={1}))
    fake = host(fail={1: 255})
    with pytest.raises(d3d.FetchError, match="master connection is not open"):
        d3d.fetch_discharge(5, str(tmp_path / "b.h5"), conn(tmp_path, require_existing_connection=True,
                                                            control_path="/s"), efit_tree=TREE, execute=fake)
    assert len(fake.calls) == 1 and fake.calls[0][0] == "check"


def test_kfiles_fetch_and_slice(tmp_path, device):
    path = str(tmp_path / "d.h5")
    text = kfile_text(base._in1(), base._ins())
    fake = host(files={"/runs/k000005.02500": text})
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=fake,
                              kfiles=["/runs/k000005.02500", "/runs/missing"])
    # the unreadable k-file (remote cat fails, return code 1) is recorded; the other is stored with its time
    assert rep["items"]["kfiles"]["status"] == "not available" and "/runs/missing" in rep["items"]["kfiles"]["reason"]
    k = d3d.read_shot_file(path)["efit"][TREE]["kfiles"]["k000005.02500"]
    assert k["data"] == text and k["time_s"] == 2.5 and k["expression"] == "/runs/k000005.02500"
    st = d3d.slice_tables(path, 2.5, kfile=True, efit_constants=d3d.EFIT_DEFAULTS)
    ref = d3d.kfile_tables(base._kfile(tmp_path), device, groups=["flux_loop", "bpol_probe", "pf_current", "ip",
                                                                  "diamagnetic_flux"],
                           efit_constants=d3d.EFIT_DEFAULTS)
    _same_tables(st, ref)
    with pytest.raises(ValueError, match=r"no stored k-file .* at t = 2.51 s \(stored k-file times \[2.5\] s\)"):
        d3d.slice_tables(path, 2.51, kfile=True)
    # a failed connection while copying a k-file stops the fetch
    with pytest.raises(d3d.FetchError, match="return code 255"):
        d3d.fetch_discharge(5, str(tmp_path / "e.h5"), conn(tmp_path), efit_tree=TREE, kfiles=["/runs/x"],
                            execute=host(fail={4: 255}))


def test_add_local_kfile(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.store_device(path, device, 5)
    p = d3d.add_kfile(path, 5, base._kfile(tmp_path), source="MYRUN")
    assert p == "efit/MYRUN/kfiles/kfile_test"
    st = d3d.slice_tables(path, 2.5, kfile=True, fit="magnetics_mse", er_corrected=True,
                          efit_constants=d3d.EFIT_DEFAULTS)
    assert set(st.tables) == {"flux_loop", "bpol_probe", "pf_current", "ip", "diamagnetic_flux", "mse"}


# ------------------------------------------------------------------------------------------------ to the fit
def _same_tables(a, b):
    assert set(a.tables) == set(b.tables) and a.time == b.time and a.time_window == b.time_window
    for g in a.tables:
        x, y = a.tables[g], b.tables[g]
        assert x.labels == y.labels, g
        for f in ("measured", "sigma", "weight", "valid"):
            assert np.array_equal(np.asarray(getattr(x, f)), np.asarray(getattr(y, f)), equal_nan=True), (g, f)


ARR = dict(time_window=0.02, flux_storage="relative", flux_reference="PSF1A")


def test_fit_kinds_choose_the_groups(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, device=device, execute=host())
    magnetic = {"flux_loop", "bpol_probe", "pf_current", "ip", "diamagnetic_flux"}
    mag = d3d.slice_tables(path, 2.5, **ARR)
    assert set(mag.tables) == magnetic and mag.meta["fit_kind"] == "magnetics"
    # the tables from the file equal the reader's on the same arrays
    ref = d3d.efit_array_tables(arrays_at(2), device, groups=sorted(magnetic), **ARR)
    _same_tables(mag, ref)
    assert set(d3d.to_measurement_set(mag).groups) == magnetic
    assert set(d3d.to_constraints(mag, missing_coils="skip")["constraints"]) == magnetic
    kin = d3d.slice_tables(path, 2.5, fit="kinetic", **ARR)
    assert set(kin.tables) == magnetic
    with pytest.raises(ValueError, match="er_corrected"):
        d3d.slice_tables(path, 2.5, fit="magnetics_mse", **ARR)
    mm = d3d.slice_tables(path, 2.5, fit="magnetics_mse", er_corrected=True, **ARR)
    assert set(mm.tables) == magnetic | {"mse"}
    _same_tables(mm, d3d.efit_array_tables(arrays_at(2), device, er_corrected=True, groups=sorted(magnetic) + ["mse"],
                                           **ARR))
    km = d3d.slice_tables(path, 2.5, fit="kinetic", mse=True, er_corrected=True, **ARR)
    assert set(d3d.to_measurement_set(km).groups) == magnetic | {"mse"}
    with pytest.raises(ValueError, match="fit='magnetics_mse'"):
        d3d.slice_tables(path, 2.5, mse=True, er_corrected=True, **ARR)
    with pytest.raises(ValueError, match="fit must be one of"):
        d3d.slice_tables(path, 2.5, fit="mse", **ARR)
    # another stored time: the values of that time
    _same_tables(d3d.slice_tables(path, 2.51, **ARR),
                 d3d.efit_array_tables(arrays_at(3), device, groups=sorted(magnetic), **ARR))


def test_mse_required_by_the_fit_kind_but_not_fetched(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host())
    with pytest.raises(ValueError, match=r"MSE is not in the discharge file: fetch it with .*mse=True"):
        d3d.slice_tables(path, 2.5, fit="magnetics_mse", er_corrected=True, **ARR)


def test_slice_time_and_statements_are_checked(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host())
    with pytest.raises(ValueError, match=r"t = 2.505 s is not a stored EFIT \(MTIME\) time .*nearest stored times"):
        d3d.slice_tables(path, 2.505, **ARR)
    with pytest.raises(ValueError, match="time_window=.*flux_storage"):
        d3d.slice_tables(path, 2.5)
    # F0 from the run's BCENTR x RZERO, with the directions declared to the fit
    st = d3d.slice_tables(path, 2.5, **ARR)
    assert st.meta["F0"] == -2.0 * 1.6955 and "BCENTR x RZERO" in st.meta["F0_source"]
    assert d3d.to_measurement_set(st).meta["discharge_orientation"] == {"ip_sign": 1.0, "bt_sign": -1.0}
    # a time base the server states in seconds is read in seconds
    p2 = str(tmp_path / "s.h5")
    nodes = efit_server()
    nodes["\\MYEFIT::TOP.MEASUREMENTS.MTIME"] = {"data": MT * 1e-3, "units": "s"}
    d3d.fetch_discharge(5, p2, conn(tmp_path), efit_tree=TREE, device=device, execute=host(nodes=nodes))
    _same_tables(d3d.slice_tables(p2, 2.5, **ARR), st)
    # a time base in units that are not time units is refused
    p3 = str(tmp_path / "v.h5")
    nodes["\\MYEFIT::TOP.MEASUREMENTS.MTIME"] = {"data": MT, "units": "V"}
    d3d.fetch_discharge(5, p3, conn(tmp_path), efit_tree=TREE, device=device, execute=host(nodes=nodes))
    with pytest.raises(ValueError, match="MTIME has units 'V'"):
        d3d.slice_tables(p3, 2.5, **ARR)
    # coverage report of requested times
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host(), times=[2.5, 2.505])
    assert rep["coverage"][2.5]["magnetics"][TREE]["covered"] is True
    assert rep["coverage"][2.505]["magnetics"][TREE]["covered"] is False


def test_kinetic_inputs_and_transport_code_from_the_file(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host(), **ALL_OPTIONS)
    ki = d3d.kinetic_inputs(path, 2.51, max_gap_s=0.040, time_window=0.02)
    # halfway between the profile times 2500 and 2520 ms: factor (1.1 + 1.2) / 2 = 1.15; units as stored
    ne = ki["profiles"]["EDENSFIT"]
    assert np.allclose(ne["values"], 5.0 * (1 - RHO ** 2) * 1.15) and ne["units"] == "10^19/m^3"
    assert np.array_equal(ne["coordinate"], RHO) and ne["coverage"]["bracket"] == [1, 2]
    # beam 30L: the samples at 2500, 2505 and 2510 ms lie within half the 20 ms window of 2510 ms: mean 4 MW
    assert ki["beams"]["30L"]["power_mean"] == pytest.approx(4.0e6) and ki["beams"]["30L"]["n_samples"] == 3
    narrow = d3d.kinetic_inputs(path, 2.51, max_gap_s=0.010)
    assert "EDENSFIT" not in narrow["profiles"] and "does not cover" in narrow["unusable"]["EDENSFIT"]
    pulled, rho = base._tc_pulled([2480.0, 2500.0, 2520.0], tree="TC")
    sp, _ = d3d.transport_code_sources(d3d.node_records(path), "TC", 2.51, rho, 0.040)
    ref, _ = d3d.transport_code_sources(pulled, "TC", 2.51, rho, 0.040)
    assert np.array_equal(sp.jtor_r0_cd, ref.jtor_r0_cd) and np.array_equal(sp.p_fast, ref.p_fast)


def test_thomson_check_reports_and_steers_nothing(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host(),
                        thomson_tree="TSTREE", profile_tree="PROF")
    before = d3d.slice_tables(path, 2.5, **ARR)
    # rho = (R - 1.7) / 0.6: channels at R = 1.9, 2.0, 2.1 -> rho = 1/3, 1/2, 2/3
    rep = d3d.thomson_check(path, 2.5, window_s=0.01, coordinate_of=lambda r, z: (r - 1.7) / 0.6, max_gap_s=0.040)
    core = rep["systems"]["CORE"]
    assert core["frames_s"] == pytest.approx([2.498, 2.502]) and core["n_channels"] == 3
    assert core["n_valid"]["DENSITY"] == 6
    # fit at 2500 ms (factor 1.1): 5.5e19 (1 - rho^2) on the 11 radii, linear between them; Thomson [4, 3, 2]e19
    # with 10 % errors
    rho = (np.array([1.9, 2.0, 2.1]) - 1.7) / 0.6
    z = (np.array([4.0, 3.0, 2.0]) - np.interp(rho, RHO, 5.5 * (1 - RHO ** 2))) / np.array([0.4, 0.3, 0.2])
    dens = core["compare"]["DENSITY"]
    assert dens["n"] == 6 and dens["max_abs_z"] == pytest.approx(np.max(np.abs(z)), rel=1e-12)
    assert dens["median_z"] == pytest.approx(np.median(np.repeat(z, 2)), rel=1e-12)
    # temperature: fit in keV, Thomson in eV; fit 2.2 keV (1 - rho^2), Thomson [4000, 3000, 2000] eV +- 10 %
    zt = (np.array([4000.0, 3000.0, 2000.0]) - np.interp(rho, RHO, 2200.0 * (1 - RHO ** 2))) / np.array(
        [400.0, 300.0, 200.0])
    assert core["compare"]["TEMP"]["max_abs_z"] == pytest.approx(np.max(np.abs(zt)), rel=1e-12)
    # without the map, no comparison; the tables are the same before and after
    assert "not compared" in d3d.thomson_check(path, 2.5, window_s=0.01)["systems"]["CORE"]["compare"]["DENSITY"]
    _same_tables(d3d.slice_tables(path, 2.5, **ARR), before)
    # no Thomson in the file: a report, not an error
    p2 = str(tmp_path / "e.h5")
    d3d.fetch_discharge(5, p2, conn(tmp_path), efit_tree=TREE, execute=host())
    assert "thomson" in d3d.thomson_check(p2, 2.5, window_s=0.01)["not_checked"]


def test_request_is_recorded_exactly(tmp_path):
    path = str(tmp_path / "d.h5")
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host(), **ALL_OPTIONS)
    req = d3d.read_shot_file(path)["meta"]["requests"]["000"]["request"]
    assert req["options"]["thomson_tree"] == "TSTREE" and req["connection"]["host"] == "userhost"
    for item in ("magnetics", "mse", "thomson", "profiles", "beams", "transport_code", "extra"):
        assert req["items"][item]["commands"] == json.loads(json.dumps(rep["items"][item]["commands"]))
        assert req["status"][item] in ("fetched", "not available")
