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

import h5py  # imported before the process guard below: its first import queries the platform
import numpy as np
import pytest

import test_TokaMaker_machines_d3d as base
from d3d_testing import FakeLoginHost, FakeMDSplus, kfile_text, mhdin_text
from OpenFUSIONToolkit.machines import d3d
from OpenFUSIONToolkit.machines.d3d import fetch as d3d_fetch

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
    a.update(DIAMAG=np.array([1.5e-3]), SIGDIA=np.array([1e-4]), FWTDIA=np.array([1e4]), CDFLUX=np.array([1.5e-3]),
             CHIDFLUX=np.array([0.0]))
    for key in MEASURED:
        a[key] = a[key] + 0.001 * (k - 2)
    a["MTIME"] = np.array([MT[k]])
    return a


def efit_server(tree=TREE, mtime_units="ms", drop=(), a_times=None):
    '''Synthetic EFIT nodes: per-time arrays as (time, channel), per-time scalars as (time,), MTIME (time,); the
    reference flux PSIREF and the averaging half-width TAVEM with the a-file results, on their time base ATIME: the
    indices ``a_times`` of MTIME (all)'''
    rows = [arrays_at(k) for k in range(MT.size)]
    out = {}
    for key in rows[0]:
        if key in drop or key == "PSIREF":
            continue
        stack = np.array([r[key] for r in rows])
        data = stack[:, 0] if (key in PER_TIME or key == "MTIME") else stack
        out[f"\\{tree}::TOP.MEASUREMENTS.{key}"] = {"data": data, "units": mtime_units if key == "MTIME" else ""}
    ka = list(range(MT.size)) if a_times is None else list(a_times)
    a = f"\\{tree}::TOP.RESULTS.AEQDSK."
    out.update({a + "PSIREF": {"data": np.array([rows[k]["PSIREF"][0] for k in ka]), "units": ""},
                a + "ATIME": {"data": MT[ka].copy(), "units": mtime_units},
                a + "TAVEM": {"data": 0.01 * np.ones(len(ka)), "units": "s"}})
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
    out.update(tc_nodes())
    out["\\X::TOP.EXTRA"] = {"data": np.arange(4.0), "units": "V"}
    out.update(equilibrium_nodes())
    out.update(profile_point_nodes())
    return out


def tc_nodes(tree="TC", **kw):
    '''The transport-code run of the base test (:func:`_tc_pulled`, with the profiles' own radial grid) as the
    server returns it: profiles with dim0 the time, dim1 rho; scalars with dim0 the time; the run nodes without
    dimensions'''
    pulled, _ = base._tc_pulled([2480.0, 2500.0, 2520.0], tree=tree, stored_rho=True, **kw)
    out = {}
    for (_, expr), rec in pulled.items():
        dims = [rec[k] for k in ("dim0", "dim1") if k in rec]
        out[expr] = {"data": rec["data"], "units": rec["units"], "dims": dims,
                     "dim_units": [rec[k] for k in ("dim0_units", "dim1_units") if k in rec]}
    return out


#: Input points of the ion-temperature fit (3 times x 6 slots): five carbon points at rho 0.1 .. 0.9 and, per row, an
#: edge point at rho 1.2 with no channel name; the last row has one slot of padding (NaN) in place of its last point.
PT_RHO = np.array([0.1, 0.3, 0.5, 0.7, 0.9, 1.2])


def profile_point_nodes(tree_expr="\\TOP.PROFILES.ITEMPFIT"):
    '''The ITEMPFIT input points as the server returns them: values (time, point) in keV, positions (time, point) as
    dim0 and the fit's times as dim1, both without units; the uncertainty and the channel names'''
    x = np.array([PT_RHO] * TP.size)
    v = np.array([1.5 * (1.05 - PT_RHO ** 2) * (1.0 + 0.1 * j) for j in range(TP.size)])
    v[:, -1] = 0.001
    e = np.full(v.shape, 0.2)
    e[:, -1] = 1e-6
    for a in (x, v, e):
        a[-1, -2:] = np.nan
    names = np.array([["TANG1 ", "TANG2 ", "TANG3 ", "TANG4 ", "TANG5 ", "      "]] * TP.size)
    names[-1, -2:] = "      "
    return {f"{tree_expr}:RAWDATA": {"data": v, "dims": [x, TP], "units": "keV", "dim_units": ["", ""]},
            f"error_of({tree_expr}:RAWDATA)": {"data": e, "units": ""},
            f"{tree_expr}:RAWDATA:CHORD": {"data": names, "dims": [x, TP], "units": "", "dim_units": ["", ""]}}


GR, GZ = np.linspace(1.0, 2.4, 9), np.linspace(-1.0, 1.0, 11)        # g-file grids (NW = 9, NH = 11)


def gfile_psi(k):
    '''PSIRZ at EFIT time index k: an elliptic flux map, 0.5 (1 + 0.01 k) on the axis (1.7, 0), 0 on the boundary'''
    rr, zz = np.meshgrid(GR, GZ)
    return 0.5 * (1.0 + 0.01 * k) * (1.0 - (rr - 1.7) ** 2 / 0.5 ** 2 - zz ** 2 / 0.8 ** 2)


def equilibrium_nodes(tree=TREE):
    '''The run's g-file block per EFIT time (time first), as the equilibrium item fetches it'''
    g = f"\\{tree}::TOP.RESULTS.GEQDSK."
    nt, th = MT.size, np.linspace(0.0, 2.0 * np.pi, 20)
    per_time = {"RMAXIS": 1.7 * np.ones(nt), "ZMAXIS": np.zeros(nt), "SSIMAG": 0.5 * (1 + 0.01 * np.arange(nt)),
                "SSIBRY": np.zeros(nt), "CPASMA": 1.0e6 * np.ones(nt), "NBBBS": 18.0 * np.ones(nt),
                "PSIRZ": np.array([gfile_psi(k) for k in range(nt)]),
                "RBBBS": np.array([1.7 + 0.5 * np.cos(th)] * nt), "ZBBBS": np.array([0.8 * np.sin(th)] * nt)}
    for i, name in enumerate(("FPOL", "PRES", "FFPRIM", "PPRIME", "QPSI")):
        per_time[name] = np.array([(i + 1.0) * np.linspace(1.0, 2.0, GR.size) * (1 + 0.01 * k) for k in range(nt)])
    out = {g + k: {"data": v} for k, v in per_time.items()}
    out.update({g + "R": {"data": GR, "units": "m"}, g + "Z": {"data": GZ, "units": "m"},
                g + "XLIM": {"data": np.array([1.0, 2.4, 2.4, 1.0])}, g + "YLIM": {"data": np.array([-1.0, -1.0, 1.0,
                                                                                                   1.0])}})
    return out


def conn(tmp_path, **kw):
    kw.setdefault("control_path", None if kw.get("allow_new_login") else "/sock")
    return d3d.Connection(host="userhost", server="dataserver", scratch_dir=str(tmp_path / "scratch"),
                          setup=[["module", "load", "x"]], **kw)


CHECK = ["ssh", "-S", "/sock", "-O", "check", "--", "userhost"]


def host(**kw):
    nodes = efit_server()
    nodes.update(optional_server())
    nodes.update(kw.pop("nodes", {}))
    for k in kw.pop("drop", ()):
        nodes.pop(k)
    return FakeLoginHost(FakeMDSplus(nodes), **kw)


ALL_OPTIONS = dict(mse=True, equilibrium=True, thomson_tree="TSTREE", profile_tree="PROF", beam_tree="NB", transport_tree="TC",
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
    # one pull and one copy back, each after the check of the user's connection
    assert req["commands"][0] == req["commands"][2] == CHECK and len(req["commands"]) == 4
    assert req["connection"]["mode"] == "existing connection only"
    sil = data["efit"][TREE]["measurements"]["SILOPT"]
    assert sil["expression"] == "\\MYEFIT::TOP.MEASUREMENTS.SILOPT" and sil["tree"] == TREE
    assert sil["status"] == "fetched" and sil["item"] == "magnetics" and sil["reader_units"] == "Wb/rad, EFIT sign"
    assert sil["units"] == "" and np.array_equal(sil["data"], np.array([arrays_at(k)["SILOPT"] for k in range(5)]))
    assert re.fullmatch(r"[0-9a-f]{64}", sil["data_sha256"])
    assert data["efit"][TREE]["measurements"]["MTIME"]["units"] == "ms"
    assert data["efit"][TREE]["geqdsk"]["RZERO"]["data"] == 1.6955
    # the device is stored and read back as it was
    back = d3d.load_device(data)
    assert back.flux_loops == device.flux_loops and back.probes == device.probes and back.f_coils == device.f_coils
    assert back.e_coils == device.e_coils and back.probe_n_avg == 25 and back.source == device.source
    # no transfer file is left, locally or on the login host
    assert not os.path.exists(path + ".transfer") and os.listdir(tmp_path / "scratch") == []
    text = d3d.describe_shot_file(path)
    assert "discharge 12345" in text and re.search(r"magnetics +MYEFIT: fetched \(37 nodes stored, 0 not", text)
    assert re.search(r"mse +not requested", text)


def test_file_of_another_discharge_is_refused(tmp_path):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(1, path, conn(tmp_path), efit_tree=TREE, execute=host())
    with pytest.raises(ValueError, match="holds discharge 1, not 2"):
        d3d.fetch_discharge(2, path, conn(tmp_path), efit_tree=TREE, execute=host())


@pytest.mark.parametrize("item,option", [("mse", dict(mse=True)), ("equilibrium", dict(equilibrium=True)),
                                         ("thomson", dict(thomson_tree="TSTREE")),
                                         ("profiles", dict(profile_tree="PROF")),
                                         ("profile_fit_points", dict(profile_tree="PROF")), ("beams", dict(beam_tree="NB")),
                                         ("transport_code", dict(transport_tree="TC")),
                                         ("extra", dict(extra=[("X", "\\X::TOP.EXTRA")]))])
def test_each_opt_in_item(tmp_path, item, option):
    off, on = str(tmp_path / "off.h5"), str(tmp_path / "on.h5")
    f_off, f_on = host(), host()
    d3d.fetch_discharge(5, off, conn(tmp_path), efit_tree=TREE, execute=f_off)
    rep = d3d.fetch_discharge(5, on, conn(tmp_path), efit_tree=TREE, execute=f_on, **option)
    assert item not in d3d.read_shot_file(off)["meta"]["status"]
    # one pull per call, holding the opt-in item's nodes as well
    assert len(f_off.pulled_specs) == 1 and len(f_on.pulled_specs) == 1
    assert len(f_on.pulled_specs[0]) > len(f_off.pulled_specs[0])
    assert rep["items"][item]["status"] == "fetched"
    data = d3d.read_shot_file(on)
    assert data["meta"]["status"][item][rep["items"][item]["source"]]["status"] == "fetched"
    stored = [n for _, n in d3d.shot_file.iter_nodes(data) if n["item"] == item and n["status"] == "fetched"]
    assert stored and {n["expression"] for n in stored} <= {e for _, e in f_on.pulled_specs[0]}


def test_mse_is_opt_in_and_only_mse_nodes_are_pulled(tmp_path):
    nodes = d3d.request_nodes(efit_tree=TREE)
    assert set(nodes) == {"magnetics"}
    assert not any("GAM" in n.expression for n in nodes["magnetics"])
    req = [n.expression.rsplit(".", 1)[1] for n in nodes["magnetics"] if n.required]
    # required: what a magnetics fit needs (measured values, their fit weights, the time base, coil currents, Ip)
    assert req == ["MTIME", "SILOPT", "FWTSI", "EXPMPI", "FWTMP2", "FCCURT", "FWTFC", "ECCURT", "FWTEC", "PLASMA"]
    opt = [n.expression.rsplit(".", 1)[1] for n in nodes["magnetics"] if not n.required]
    assert {"SIGSIL", "SIGMPI", "SIGFCC", "SIGECC", "SIGPASMA", "CHIFCC", "CHIECC", "CHIPASMA", "FWTPASMA", "PSIREF",
            "ATIME", "TAVEM", "FWTDIA", "CHIDFLUX", "CSILOP", "BCENTR"} <= set(opt) and len(opt) == 27
    m = d3d.request_nodes(efit_tree=TREE, mse=True)["mse"]
    assert [n.expression.rsplit(".", 1)[1] for n in m if not n.required] == ["SIGGAM", "CMGAM", "CHIGAM", "A5GAM",
                                                                              "A6GAM", "A7GAM"]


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
    assert set(rep["items"]) == {"magnetics", "mse", "equilibrium", "thomson", "profiles", "profile_fit_points", "beams",
                                 "transport_code", "extra", "kfiles"}
    assert all(r["status"] == "would fetch" for r in rep["items"].values())
    # the mode in force; one pull and one copy back for every item, one copy per k-file, each after the check
    assert rep["connection_mode"] == "existing connection only"
    kinds = ["check" if c == CHECK else c[-1].split()[0] for c in rep["commands"]]
    assert kinds == ["check", "bash", "check", "cat", "check", "cat"]
    assert rep["commands"][-1][-1] == "cat -- /runs/k000005.02500"
    assert "\\MYEFIT::TOP.MEASUREMENTS.TANGAM" in rep["items"]["mse"]["fetch"]
    opt_out = d3d.fetch_discharge(5, path, conn(tmp_path, allow_new_login=True), efit_tree=TREE, execute=refuse,
                                  dry_run=True)
    assert opt_out["connection_mode"].startswith("may open new connections") and opt_out["commands"][0][:3] == [
        "ssh", "-o", "BatchMode=yes"]
    # a dry run on a file that holds magnetics reports them as in the file, and pulls only MSE
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host())
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, execute=refuse, dry_run=True)
    assert rep["items"]["magnetics"]["status"] == "in file" and rep["items"]["magnetics"]["fetch"] == []
    assert rep["items"]["mse"]["status"] == "would fetch" and "SILOPT" not in json.dumps(rep["commands"])


def test_everything_in_the_file_runs_no_remote_command(tmp_path):
    def refuse(argv, timeout, stdout=None):
        raise AssertionError("a remote command ran")
    path = str(tmp_path / "d.h5")
    text = kfile_text(base._in1(), base._ins())
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, kfiles=["/runs/k000005.02500"],
                        execute=host(files={"/runs/k000005.02500": text}))
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, kfiles=["/runs/k000005.02500"],
                              execute=refuse)
    assert rep["commands"] == [] and {r["status"] for r in rep["items"].values()} == {"fetched"}


def test_partial_fetch_resumes(tmp_path):
    path = str(tmp_path / "d.h5")
    text = kfile_text(base._in1(), base._ins())
    files = {"/runs/k000005.02500": text}
    opts = dict(efit_tree=TREE, mse=True, profile_tree="PROF", kfiles=["/runs/k000005.02500"])
    # steps 1-4: check, the one pull, check, the copy back; step 6, the k-file copy, fails as a lost connection does
    fake = host(fail={6: 255}, files=files)
    with pytest.raises(d3d.FetchError, match=r"step 'copy' failed \(return code 255\).*call fetch_discharge again"):
        d3d.fetch_discharge(5, path, conn(tmp_path), execute=fake, **opts)
    assert len(fake.calls) == 6 and len(fake.pulled_specs) == 1
    st = d3d.read_shot_file(path)["meta"]["status"]
    assert st["magnetics"][TREE]["status"] == st["mse"][TREE]["status"] == st["profiles"]["PROF"]["status"] == \
        "fetched"
    assert st["kfiles"][TREE]["status"] == "failed"
    assert d3d.read_shot_file(path)["meta"]["requests"]["000"]["request"]["outcome"] == "stopped"
    fake = host(files=files)
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), execute=fake, **opts)
    assert fake.pulled_specs == [] and [k for k, _ in fake.calls] == ["check", "cat"]
    assert rep["items"]["kfiles"]["status"] == rep["items"]["mse"]["status"] == "fetched"
    # the copy back of the pull fails: nothing of that call is stored, its items are recorded as failed
    p2 = str(tmp_path / "e.h5")
    with pytest.raises(d3d.FetchError, match=r"step 'fetch_result' failed.*may remain: remove it yourself"):
        d3d.fetch_discharge(5, p2, conn(tmp_path), efit_tree=TREE, mse=True, execute=host(fail={4: 255}))
    data = d3d.read_shot_file(p2)
    assert data["meta"]["status"]["magnetics"][TREE]["status"] == data["meta"]["status"]["mse"][TREE]["status"] == \
        "failed"
    assert "efit" not in data


def test_timeout_and_closed_connection_stop_the_fetch(tmp_path):
    with pytest.raises(d3d.FetchError, match=r"step 'pull' failed \(timed out after 3600 s\)"):
        d3d.fetch_discharge(5, str(tmp_path / "a.h5"), conn(tmp_path), efit_tree=TREE, execute=host(timeout_at={2}))
    # the user's connection is closed: one check, then a stop with what to do; nothing retried, no other mode
    fake = host(fail={1: 255})
    with pytest.raises(d3d.FetchError, match="connection you opened is not open.*open it first.*control_path"):
        d3d.fetch_discharge(5, str(tmp_path / "b.h5"), conn(tmp_path), efit_tree=TREE, execute=fake)
    assert [k for k, _ in fake.calls] == ["check"]
    # no control socket and no opt-out: refused before anything runs
    with pytest.raises(ValueError, match="no control_path: the fetch uses only an ssh connection you opened"):
        d3d.Connection(host="userhost", server="dataserver", scratch_dir="/x")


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
    st = d3d.slice_tables(path, 2.5, kfile=True, sigma_model="default", efit_constants=d3d.EFIT_DEFAULTS)
    ref = d3d.kfile_tables(base._kfile(tmp_path), device, groups=["flux_loop", "bpol_probe", "pf_current", "ip",
                                                                  "diamagnetic_flux"],
                           efit_constants=d3d.EFIT_DEFAULTS)
    _same_tables(st, ref)
    assert st.meta["uncertainty_source"]["route"] == "k-file" and st.meta["uncertainty_source"]["model"] == \
        "efit_kersil:source"
    # the uncertainty model is named by the caller: never chosen silently
    with pytest.raises(ValueError, match="name the uncertainty model with sigma_model"):
        d3d.slice_tables(path, 2.5, kfile=True, efit_constants=d3d.EFIT_DEFAULTS)
    with pytest.raises(ValueError, match=r"no stored k-file .* at t = 2.51 s \(stored k-file times \[2.5\] s\)"):
        d3d.slice_tables(path, 2.51, kfile=True, sigma_model="default")
    # a failed connection while copying a k-file stops the fetch
    with pytest.raises(d3d.FetchError, match="return code 255"):
        d3d.fetch_discharge(5, str(tmp_path / "e.h5"), conn(tmp_path), efit_tree=TREE, kfiles=["/runs/x"],
                            execute=host(fail={6: 255}))


def test_add_local_kfile(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.store_device(path, device, 5)
    p = d3d.add_kfile(path, 5, base._kfile(tmp_path), source="MYRUN")
    assert p == "efit/MYRUN/kfiles/kfile_test"
    st = d3d.slice_tables(path, 2.5, kfile=True, fit="magnetics_mse", er_corrected=True, sigma_model="default",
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
    us = mag.meta["uncertainty_source"]
    assert us["route"] == "stored" and us["weight_convention"] == "folded"
    assert us["nodes"]["pf_current"] == {"weights": ["FWTFC", "FWTEC"],
                                         "stored_uncertainty_checked": ["SIGFCC", "SIGECC"]}
    # the tables from the file equal the reader's on the same arrays
    ref = d3d.efit_array_tables(arrays_at(2), device, groups=sorted(magnetic), **ARR)
    _same_tables(mag, ref)
    assert set(d3d.to_measurement_set(mag, mesh_coil_turns=base.MESH_TURNS).groups) == magnetic
    assert set(d3d.to_constraints(mag, missing_coils="skip", mesh_coil_turns=base.MESH_TURNS)["constraints"]) == \
        magnetic
    kin = d3d.slice_tables(path, 2.5, fit="kinetic", **ARR)
    assert set(kin.tables) == magnetic
    with pytest.raises(ValueError, match="er_corrected"):
        d3d.slice_tables(path, 2.5, fit="magnetics_mse", **ARR)
    mm = d3d.slice_tables(path, 2.5, fit="magnetics_mse", er_corrected=True, **ARR)
    assert set(mm.tables) == magnetic | {"mse"}
    _same_tables(mm, d3d.efit_array_tables(arrays_at(2), device, er_corrected=True, groups=sorted(magnetic) + ["mse"],
                                           **ARR))
    km = d3d.slice_tables(path, 2.5, fit="kinetic", mse=True, er_corrected=True, **ARR)
    assert set(d3d.to_measurement_set(km, mesh_coil_turns=base.MESH_TURNS).groups) == magnetic | {"mse"}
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
    assert d3d.to_measurement_set(st, mesh_coil_turns=base.MESH_TURNS).meta["discharge_orientation"] == {
        "ip_sign": 1.0, "bt_sign": -1.0}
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


PSI = 0.2 + 0.01 * np.arange(MT.size)        # a distinct reference flux PSIREF at each EFIT time [Wb/rad]


def with_psiref(k):
    a = arrays_at(k)
    a["PSIREF"] = PSI[k:k + 1]
    return a


def test_reference_flux_on_its_own_time_base(tmp_path, device, monkeypatch):
    '''Relative loop storage takes the run's PSIREF from its a-file block, on that block's time base ATIME, at the
    slice time by exact time match: a run with no a-file result at some times (ATIME a strict subset of MTIME) gives
    the reader's tables at every time it holds; a time it does not hold, or holds only nearly, is refused for
    relative storage only; a file that holds PSIREF with the measurements (on MTIME) is read as before.'''
    magnetic = sorted({"flux_loop", "bpol_probe", "pf_current", "ip", "diamagnetic_flux"})
    absolute = dict(time_window=0.02, flux_storage="absolute")

    def write(name, a_times=None, measurements=False, aeqdsk=True, shift_ms=0.0):
        nodes = efit_server(a_times=a_times)
        ka = list(range(MT.size)) if a_times is None else list(a_times)
        nodes[A + "PSIREF"]["data"] = PSI[ka]
        nodes[A + "ATIME"]["data"] = MT[ka] + shift_ms
        if measurements:
            nodes[M + "PSIREF"] = {"data": PSI.copy(), "units": ""}
        with monkeypatch.context() as mp:
            if measurements:                    # the request of a file written before: PSIREF with the measurements
                mp.setattr(d3d_fetch, "MAGNETICS_OPTIONAL_NODES", d3d_fetch.MAGNETICS_OPTIONAL_NODES + ("PSIREF",))
            if not aeqdsk:
                mp.setattr(d3d_fetch, "AEQDSK_NODES", ())
            path = str(tmp_path / f"{name}.h5")
            d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host(nodes=nodes))
        return path

    full, sub = write("full"), write("sub", a_times=[0, 2, 3, 4])            # no a-file result at 2490 ms
    old = write("old", measurements=True, aeqdsk=False)
    assert "aeqdsk" not in d3d.read_shot_file(old)["efit"][TREE]
    assert d3d.read_shot_file(sub)["efit"][TREE]["aeqdsk"]["ATIME"]["data"].size == 4
    for t, k in ((2.5, 2), (2.51, 3)):
        ref = d3d.efit_array_tables(with_psiref(k), device, groups=magnetic, **ARR)
        for path in (full, sub, old):
            st = d3d.slice_tables(path, t, **ARR)
            _same_tables(st, ref)
            assert st.tables["flux_loop"].meta["absolute_offset"] == pytest.approx(-2.0 * np.pi * PSI[k], rel=1e-15)
            assert st.tables["flux_loop"].meta["absolute_offset"] == ref.tables["flux_loop"].meta["absolute_offset"]
        assert "psiref" not in d3d.slice_tables(old, t, **ARR).meta
    rec = d3d.slice_tables(sub, 2.5, **ARR).meta["psiref"]
    assert rec["index"] == 1 and rec["n_times"] == 4 and rec["match"] == "exact time"
    assert rec["node"] == A + "PSIREF" and rec["time_base"] == "ATIME [ms]"
    # 2490 ms has no a-file result: refused for relative storage, naming the time and the cause; absolute is read
    with pytest.raises(ValueError, match=r"t = 2.49 s: the EFIT run stores no reference flux PSIREF at this time "
                                         r"\(its a-file time base ATIME holds 4 times"):
        d3d.slice_tables(sub, 2.49, **ARR)
    _same_tables(d3d.slice_tables(sub, 2.49, **absolute),
                 d3d.efit_array_tables(with_psiref(1), device, groups=magnetic, **absolute))
    # an a-file time 1e-4 ms away from the slice time is not the slice time: no nearest time is taken
    near = write("near", shift_ms=1.0e-4)
    with pytest.raises(ValueError, match=r"t = 2.5 s: the EFIT run stores no reference flux PSIREF"):
        d3d.slice_tables(near, 2.5, **ARR)
    # an a-file time base in seconds against MTIME in ms: the same times, matched
    nodes = efit_server()
    nodes[A + "PSIREF"]["data"] = PSI.copy()
    nodes[A + "ATIME"] = {"data": MT * 1e-3, "units": "s"}
    sec = str(tmp_path / "sec.h5")
    d3d.fetch_discharge(5, sec, conn(tmp_path), efit_tree=TREE, device=device, execute=host(nodes=nodes))
    for t, k in ((2.5, 2), (2.51, 3)):
        _same_tables(d3d.slice_tables(sec, t, **ARR),
                     d3d.efit_array_tables(with_psiref(k), device, groups=magnetic, **ARR))
    # PSIREF stored both with the measurements and with the a-file results: refused, not chosen
    both = write("both", measurements=True)
    with pytest.raises(ValueError, match="holds PSIREF of this EFIT source twice"):
        d3d.slice_tables(both, 2.5, **ARR)


def test_transport_code_route_from_the_file(tmp_path, device):
    '''The transport-code run is opt-in at fetch (its points and run nodes) and explicit at use: kinetic_inputs gives
    the same sources as the pulled-data route; a time it does not cover is refused; not asked for, the part is
    recorded absent.'''
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host(), transport_tree="TC")
    data = d3d.read_shot_file(path)
    assert data["transport_code"]["TC"]["run"]["GOOD_TIMES"]["status"] == "fetched"
    assert data["transport_code"]["TC"]["NBI:ENBEAM"]["dim1_units"] == "rho"
    pulled, rho = base._tc_pulled([2480.0, 2500.0, 2520.0], tree="TC", stored_rho=True)
    opts = dict(base.TC_OPTS, ip_sign=1.0, bt_sign=-1.0)
    ref, _ = d3d.transport_code_sources(pulled, "TC", 2.51, rho="stored", **opts)
    meas = dict(ARR, mesh_coil_turns=base.MESH_TURNS)
    tc = dict(source="TC", rho="stored", max_offset_s=0.010, driven_current="NBI:J_NBCD", max_psi_n_diff=0.02,
              psi_n_of_rho=opts["psi_n_of_rho"])
    ki = d3d.kinetic_inputs(path, 2.51, measurements=meas, transport_code=tc)
    sp = ki["transport_code"]
    assert np.array_equal(sp.jtor_r0_cd, ref.jtor_r0_cd) and np.array_equal(sp.p_fast, ref.p_fast)
    assert ki["parts"]["transport_code"]["present"] and "nearest good stored time" in \
        ki["parts"]["transport_code"]["reason"]
    assert ki["transport_code_record"]["time"]["stored_time_s"] == pytest.approx(2.50)
    with pytest.raises(d3d.TransportCodeNotCovered, match="does not cover t = 2.51 s"):
        d3d.kinetic_inputs(path, 2.51, measurements=meas, transport_code=dict(tc, max_offset_s=0.005))
    ki = d3d.kinetic_inputs(path, 2.51, measurements=meas)
    assert ki["transport_code"] is None and ki["parts"]["transport_code"]["reason"] == "not requested"
    assert set(ki["parts"]) == set(d3d.KINETIC_PARTS)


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
    assert req["commands"] == json.loads(json.dumps(rep["commands"])) and len(req["commands"]) == 4
    for item in ("magnetics", "mse", "equilibrium", "thomson", "profiles", "beams", "transport_code", "extra"):
        assert req["items"][item]["fetch"] == rep["items"][item]["fetch"]
        assert req["status"][item] in ("fetched", "not available")


# ------------------------------------------------------------------------------------------------ trees as stored
M = f"\\{TREE}::TOP.MEASUREMENTS."
A = f"\\{TREE}::TOP.RESULTS.AEQDSK."


def stored_path(k):
    '''Expression of the EFIT node ``k``: the a-file block for PSIREF and ATIME, else the measurement block'''
    return (A if k in ("PSIREF", "ATIME") else M) + k
#: Nodes an EFIT run's tree may hold no data for (or not have): stored uncertainties, chi-squared values, the Ip and
#: diamagnetic fit weights and the reference flux.
NOT_STORED = ("SIGSIL", "SIGMPI", "SIGFCC", "SIGECC", "SIGPASMA", "CHIFCC", "CHIECC", "CHIPASMA", "FWTPASMA",
              "PSIREF", "FWTDIA", "CHIDFLUX")


def stored_like(drop=NOT_STORED, inverse_mse=True):
    '''A host whose EFIT tree is shaped like a stored run: the nodes of ``drop`` absent, A5GAM .. A7GAM absent, no
    units on any measurement node or MTIME, and the MSE weight stored as the inverse of the stored uncertainty'''
    nodes = efit_server(mtime_units="")
    if inverse_mse:
        nodes[M + "FWTGAM"] = {"data": 1.0 / nodes[M + "SIGGAM"]["data"], "units": ""}
    return host(nodes=nodes, drop=[stored_path(k) for k in drop])


def test_stored_tree_shape_fetches_magnetics_and_mse(tmp_path, device):
    path = str(tmp_path / "d.h5")
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=stored_like())
    assert rep["items"]["magnetics"]["status"] == "fetched"
    st = d3d.read_shot_file(path)["meta"]["status"]["magnetics"][TREE]
    assert st["missing_required"] == [] and sorted(st["missing_optional"]) == sorted(stored_path(k) for k in NOT_STORED)
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, execute=stored_like())
    assert rep["items"]["mse"]["status"] == "fetched"
    data = d3d.read_shot_file(path)
    assert M + "A7GAM" in data["meta"]["status"]["mse"][TREE]["missing_optional"]
    assert data["efit"][TREE]["measurements"]["MTIME"]["units"] == ""
    assert data["efit"][TREE]["measurements"]["SIGSIL"]["status"] == "not available"
    assert re.search(r"magnetics +MYEFIT: fetched \(25 nodes stored, 12 not available\)", d3d.describe_shot_file(path))
    # the folded weights give every uncertainty but the plasma current's and the E-coils', which must be given (the
    # E-coils, fitted by default, held here): never assumed
    with pytest.raises(ValueError, match=r"e_coil_role='fitted' \(the default role\).*State e_coil_sigma"):
        d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", ip_sigma=4.0e3)
    with pytest.raises(ValueError, match=r"stores no plasma-current fit weight .*holds no k-file .*ip_sigma=<value in "
                                         r"A>.*No uncertainty is assumed"):
        d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", e_coil_role="held")
    ref = d3d.efit_array_tables(arrays_at(2), device, time_window=0.02, flux_storage="absolute",
                                groups=["flux_loop", "bpol_probe", "pf_current"], e_coil_role="held")
    st = d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", ip_sigma=4.0e3, e_coil_role="held")
    assert set(st.tables) == {"flux_loop", "bpol_probe", "pf_current", "ip"}
    for g in ("flux_loop", "bpol_probe", "pf_current"):         # equal on every channel the run fitted
        fitted = np.asarray(ref.tables[g].meta["efit_fit_weight"]) > 0
        assert np.array_equal(st.tables[g].sigma[fitted], ref.tables[g].sigma[fitted]), g
        assert np.array_equal(st.tables[g].valid[fitted], ref.tables[g].valid[fitted]), g
    assert st.tables["ip"].sigma[0] == 4.0e3 and st.meta["uncertainty_source"]["nodes"]["ip"]["route"] == "caller"
    # with a k-file of the discharge: EFIT's bit rule, max(SERROR |Ip|, VBIT BITIP) = max(0.03 x 1.001e6, 10 x 100)
    d3d.add_kfile(path, 5, base._kfile(tmp_path), source=TREE)
    with pytest.raises(ValueError, match=r"holds k-file\(s\) \['kfile_test'\].*ip_sigma='kfile'"):
        d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", e_coil_role="held")
    st = d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", ip_sigma="kfile", e_coil_role="held")
    ip = st.tables["ip"]
    assert ip.measured[0] == pytest.approx(1.0e6 + 0.0) and ip.sigma[0] == pytest.approx(0.03 * 1.0e6, rel=1e-14)
    assert st.meta["uncertainty_source"]["nodes"]["ip"] == {"route": "k-file bit rule", "kfile": "kfile_test",
                                                            "rule": "max(SERROR |x|, VBIT bit)"}
    # E-coils stated held, their uncertainty by the same k-file's bit rule: max(0.03 x 1.0, 10 x 10) = 100 A
    st3 = d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", ip_sigma="kfile", e_coil_role="held",
                           e_coil_sigma="kfile")
    pf = st3.tables["pf_current"]
    e = [pf.labels.index(c) for c in d3d.E_COILS]
    assert all(pf.meta["coil_roles"][c] == "held" for c in d3d.E_COILS) and pf.meta["e_coil_role"]["role"] == "held"
    assert np.allclose(pf.sigma[e], 100.0, rtol=1e-14) and pf.valid[e].all() and np.all(pf.weight[e] == 1.0)
    assert st3.meta["uncertainty_source"]["nodes"]["e_coil"]["kfile"] == "kfile_test"
    assert pf.meta["coil_roles"]["F1A"] == st.tables["pf_current"].meta["coil_roles"]["F1A"] == "fitted"
    # the default E-coil role, fitted, with the same k-file's bit rule: the same E-coil rows, scored and fitted
    st4 = d3d.slice_tables(path, 2.5, time_window=0.02, flux_storage="absolute", ip_sigma="kfile", e_coil_sigma="kfile")
    pf4 = st4.tables["pf_current"]
    assert all(pf4.meta["coil_roles"][c] == "fitted" for c in d3d.E_COILS) and pf4.meta["e_coil_role"]["stated"] is False
    for name in ("measured", "sigma", "weight", "valid"):
        assert np.array_equal(getattr(pf4, name), getattr(pf, name), equal_nan=name == "sigma"), name
    st2 = d3d.slice_tables(path, 2.51, time_window=0.02, flux_storage="absolute", ip_sigma="kfile", e_coil_role="held")
    assert st2.tables["ip"].measured[0] == pytest.approx(1.0e6 + 0.001)       # the stored Ip of that time
    # a run that stores its Ip weight takes no ip_sigma
    full = str(tmp_path / "full.h5")
    d3d.fetch_discharge(5, full, conn(tmp_path), efit_tree=TREE, device=device, execute=host())
    with pytest.raises(ValueError, match="remove ip_sigma"):
        d3d.slice_tables(full, 2.5, time_window=0.02, flux_storage="absolute", ip_sigma=1.0)
    # with the run's k-file, each named rule-based model gives the reader's tables, and the source is recorded
    groups = ["flux_loop", "bpol_probe", "pf_current", "ip", "diamagnetic_flux"]
    for opts in (dict(sigma_model="efit_kersil", kersil_reference="source", efit_constants=d3d.EFIT_DEFAULTS),
                 dict(sigma_model="efit_kersil", kersil_reference="siref", efit_constants=d3d.EFIT_DEFAULTS),
                 dict(sigma_model="efit_vbit")):
        st = d3d.slice_tables(path, 2.5, kfile=True, **opts)
        _same_tables(st, d3d.kfile_tables(base._kfile(tmp_path), device, groups=groups, **opts))
        assert st.meta["uncertainty_source"]["model"] == st.meta["sigma_model_id"] != "unstated"
        assert st.meta["uncertainty_source"]["selection"] == "named by the caller"


def test_stored_weights_are_read_folded_and_checked(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, device=device,
                        execute=stored_like(drop=()))
    st = d3d.slice_tables(path, 2.5, fit="magnetics_mse", er_corrected=True, **ARR)
    assert st.meta["uncertainty_source"]["route"] == "stored"
    assert st.tables["mse"].sigma == pytest.approx([0.01, 0.01], rel=1e-14)          # 1 / FWTGAM, = SIGGAM
    # MTIME without units: read in the reader's unit, and the assumption is recorded, as are the silent node units
    assert st.time == 2.5 and "server silent" in st.meta["time_base"]
    assert st.meta["assumptions"][0].startswith("MTIME carries no units from the server: read in ms")
    assert "carry no units from the server, read in their reader_units" in st.meta["assumptions"][1]
    _same_tables(st, d3d.efit_array_tables(arrays_at(2), device, groups=sorted(st.tables), er_corrected=True, **ARR))
    # a tree whose stored uncertainty disagrees with its weights is refused, naming the group
    nodes = efit_server()
    nodes[M + "FWTGAM"] = {"data": np.ones_like(nodes[M + "FWTGAM"]["data"]), "units": ""}
    p2 = str(tmp_path / "e.h5")
    d3d.fetch_discharge(5, p2, conn(tmp_path), efit_tree=TREE, mse=True, device=device, execute=host(nodes=nodes))
    with pytest.raises(ValueError, match="group 'mse': stored uncertainty x fit weight is not 1"):
        d3d.slice_tables(p2, 2.5, fit="magnetics_mse", er_corrected=True, **ARR)


def test_fetch_and_file_need_no_compiled_library(tmp_path, monkeypatch):
    '''With the compiled library unavailable (its loader modules and the solver package cannot be imported), the
    real packages import -- the top-level package, the machines package and this module, none of them replaced --
    and a fetch writes the discharge file; only reading the description into tables needs the solver's reader.'''
    import importlib
    import importlib.abc
    import sys
    blocked = ("OpenFUSIONToolkit._interface", "OpenFUSIONToolkit._core", "OpenFUSIONToolkit.TokaMaker")

    class Unavailable(importlib.abc.MetaPathFinder):
        def find_spec(self, name, path=None, target=None):
            if name.startswith(blocked):
                raise ImportError(f"compiled library unavailable: {name}")
            return None

    before = [k for k in sys.modules if k.split(".")[0] == "OpenFUSIONToolkit"]
    for k in before:
        monkeypatch.delitem(sys.modules, k)
    monkeypatch.setattr(sys, "meta_path", [Unavailable()] + sys.meta_path)
    try:
        fresh = importlib.import_module("OpenFUSIONToolkit.machines.d3d")
        top = sys.modules["OpenFUSIONToolkit"]
        assert top.__file__.endswith("__init__.py") and sys.modules["OpenFUSIONToolkit.machines"].__file__
        with pytest.raises(ImportError, match="compiled library unavailable"):
            top.OFT_env
        mhdin = tmp_path / "mhdin.dat"
        mhdin.write_text(mhdin_text(base.LOOPS, base.PROBES, base.TURNS, base.ECID))
        path = str(tmp_path / "d.h5")
        c = fresh.Connection(host="userhost", server="dataserver", scratch_dir=str(tmp_path / "scratch"),
                             control_path="/sock")
        rep = fresh.fetch_discharge(5, path, c, efit_tree=TREE, mse=True, device=str(mhdin), execute=host())
        assert rep["items"]["magnetics"]["status"] == rep["items"]["mse"]["status"] == "fetched"
        assert "mhdin.dat" in fresh.describe_shot_file(path)
        assert not any(k.startswith(blocked) for k in sys.modules)
        # reading the stored description into tables uses the solver's reader
        with pytest.raises(ImportError, match="compiled library unavailable"):
            fresh.load_device(path)
    finally:
        for k in [k for k in sys.modules if k.split(".")[0] == "OpenFUSIONToolkit" and k not in before]:
            del sys.modules[k]


def test_stored_description_file_reads_back_as_the_description(tmp_path):
    mhdin = tmp_path / "mhdin.dat"
    mhdin.write_text(mhdin_text(base.LOOPS, base.PROBES, base.TURNS, base.ECID))
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=str(mhdin), execute=host())
    back, ref = d3d.load_device(path), d3d.device_from_mhdin(str(mhdin))
    for part in ("flux_loops", "probes", "f_coils", "e_coils", "probe_n_avg", "source"):
        assert getattr(back, part) == getattr(ref, part), part
    with h5py.File(path, "a") as h5:
        h5["device/mhdin"][0] ^= 1
    with pytest.raises(ValueError, match="does not match its SHA-256"):
        d3d.load_device(path)


def test_checksum_refuses_a_changed_file(tmp_path, device):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, device=device, execute=host())
    d3d.add_kfile(path, 5, base._kfile(tmp_path), source=TREE)
    d3d.read_shot_file(path)
    with h5py.File(path, "a") as h5:
        h5[f"efit/{TREE}/measurements/SILOPT/data"][0, 0] += 1e-9
    with pytest.raises(ValueError, match=r"node /efit/MYEFIT/measurements/SILOPT: the stored values do not match "
                                         r"the checksum .*refetch=True"):
        d3d.read_shot_file(path)
    p2 = str(tmp_path / "k.h5")
    d3d.add_kfile(p2, 5, base._kfile(tmp_path), source=TREE)
    with h5py.File(p2, "a") as h5:
        ds = h5[f"efit/{TREE}/kfiles/kfile_test/data"]
        ds[()] = ds[()].decode().replace("2500", "2510")
    with pytest.raises(ValueError, match="kfiles/kfile_test: the stored values do not match the checksum"):
        d3d.read_shot_file(p2)
    with h5py.File(p2, "a") as h5:
        h5["meta"].attrs["format_version"] = 1
    with pytest.raises(ValueError, match="format version 1; this module reads version 2"):
        d3d.read_shot_file(p2)


def test_interrupted_write_leaves_the_file_as_it_was(tmp_path, monkeypatch):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host())
    with open(path, "rb") as fh:
        before = fh.read()
    with pytest.raises(RuntimeError, match="stopped"):
        with d3d.shot_file.writing(path, 5) as h5:
            del h5["efit"]
            raise RuntimeError("stopped")
    with open(path, "rb") as fh:
        assert fh.read() == before
    # a fetch that stops while writing an item: the file stays readable, without any part of that item
    real, n = d3d.shot_file.write_node, []

    def failing(*a, **k):
        n.append(1)
        if len(n) == 3:
            raise OSError("no space left on device")
        return real(*a, **k)
    monkeypatch.setattr(d3d.shot_file, "write_node", failing)
    with pytest.raises(OSError, match="no space left"):
        d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, mse=True, execute=host())
    data = d3d.read_shot_file(path)
    assert "mse" not in data["efit"][TREE] and data["efit"][TREE]["measurements"]["SILOPT"]["request"] == "000"
    assert not [f for f in os.listdir(tmp_path) if ".writing-" in f]


# ------------------------------------------------------------------------------------------------ older-file gaps
def test_padded_labels_are_normalized_once_and_recorded(tmp_path):
    '''A machine description that writes its names as fixed-width quoted text: the labels are normalized once, when
    the description is read (blank padding removed), for the description file stored in a discharge file too; the
    default reference loop name and a padded spelling of it both match; the record states both forms.  Two labels
    that become one name are refused.'''
    padded = (["PSF1A    ", "LOOPB ", "LOOPC"],) + tuple(base.LOOPS[1:])
    probes = (["PRB1  ", "PRB2"],) + tuple(base.PROBES[1:])
    mhdin, plain = tmp_path / "padded.dat", tmp_path / "plain.dat"
    mhdin.write_text(mhdin_text(padded, probes, base.TURNS, base.ECID))
    plain.write_text(mhdin_text(base.LOOPS, base.PROBES, base.TURNS, base.ECID))
    dev = d3d.device_from_mhdin(str(mhdin))
    assert dev.labels("flux_loop") == ["PSF1A", "LOOPB", "LOOPC"] and dev.labels("bpol_probe") == ["PRB1", "PRB2"]
    assert dev.label_normalization == {"flux_loops": {"PSF1A": "PSF1A    ", "LOOPB": "LOOPB "},
                                       "probes": {"PRB1": "PRB1  "}}
    assert d3d.device_from_mhdin(str(plain)).label_normalization == {}
    assert d3d.normalize_label(" PSF1A   ") == "PSF1A"
    files = {}
    for name, src in (("padded", mhdin), ("plain", plain)):
        files[name] = str(tmp_path / f"{name}.h5")
        d3d.fetch_discharge(5, files[name], conn(tmp_path), efit_tree=TREE, device=str(src), execute=host())
    assert d3d.load_device(files["padded"]).labels("flux_loop") == ["PSF1A", "LOOPB", "LOOPC"]
    ref = d3d.slice_tables(files["plain"], 2.5, **ARR)
    for stated in ("PSF1A", "PSF1A    ", " PSF1A"):
        st = d3d.slice_tables(files["padded"], 2.5, **dict(ARR, flux_reference=stated))
        _same_tables(st, ref)
        fl = st.tables["flux_loop"].meta
        assert fl["flux_reference"] == "PSF1A"
        assert fl["flux_reference_label"]["normalized"] == "PSF1A"
        assert fl["flux_reference_label"]["as_read"] == "PSF1A    "
        assert st.meta["device_label_normalization"]["flux_loops"]["PSF1A"] == "PSF1A    "
    assert ref.tables["flux_loop"].meta["flux_reference_label"]["as_read"] == "PSF1A"
    with pytest.raises(ValueError, match="'NOPE' is not a flux-loop label"):
        d3d.slice_tables(files["padded"], 2.5, **dict(ARR, flux_reference="NOPE  "))
    clash = tmp_path / "clash.dat"
    clash.write_text(mhdin_text((["PSF1A ", "PSF1A", "LOOPC"],) + tuple(base.LOOPS[1:]), base.PROBES, base.TURNS,
                                base.ECID))
    with pytest.raises(ValueError, match=r"flux_loops labels \['PSF1A'\] occur more than once"):
        d3d.device_from_mhdin(str(clash))


def test_file_without_tavem_is_refused_with_where_and_remedy(tmp_path, monkeypatch):
    '''A discharge file whose magnetics item was fetched before TAVEM was requested (TAVEM only as a user-named
    extra node): the default window rule is refused, naming the node looked for, the extra node that is not read and
    the remedy; fetching again with the current version adds only TAVEM, and the rule then reads it.'''
    from OpenFUSIONToolkit.machines.d3d.kinetic_fit import KineticInputMissing, _time_window
    path = str(tmp_path / "old.h5")
    with monkeypatch.context() as mp:
        mp.setattr(d3d_fetch, "AEQDSK_NODES", ("PSIREF", "ATIME"))
        d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host(), extra=[(TREE, A + "TAVEM")])
    assert "TAVEM" not in d3d.read_shot_file(path)["efit"][TREE]["aeqdsk"]
    msg = (r"TAVEM not readable: the discharge file holds no node /efit/MYEFIT/aeqdsk/TAVEM, the only place it is "
           r"looked for .*extra nodes hold .*AEQDSK\.TAVEM.*which are not read .*Remedy: call fetch_discharge on this "
           r"file again with the current version")
    with pytest.raises(ValueError, match=msg):
        d3d.efit_averaging_window(path, 2.5)
    with pytest.raises(KineticInputMissing, match="default time_window_rule '2 x TAVEM': .*time_window_rule=<seconds>"):
        _time_window(path, 2.5, TREE, "2 x TAVEM")
    rep = d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host(), extra=[(TREE, A + "TAVEM")])
    assert rep["items"]["magnetics"]["fetch"] == [A + "TAVEM"]
    w, rec = d3d.efit_averaging_window(path, 2.5)
    assert w == 0.02 and rec["node"] == A + "TAVEM" and rec["units"] == "s"


def test_blank_time_units_read_by_the_stated_rules(tmp_path):
    '''Thomson TIME and a beam power node's time dimension stored with no unit (the server states none): the time
    base is read by the stated reader rules (THOMSON_TIME_UNIT, BEAM_TIME_UNIT, both ms) and says so; the stored
    units stay empty (nothing is rewritten); a stored unit is used when there is one.'''
    ts = "\\TSTREE::TOP.TS.BLESSED.CORE:"
    pinj = "\\NB::TOP.NB30L.PINJ_30L"
    srv = optional_server()
    nodes = {ts + "TIME": dict(srv[ts + "TIME"], units=""), pinj: dict(srv[pinj], dim_units=[""])}
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, conn(tmp_path), efit_tree=TREE, execute=host(nodes=nodes), thomson_tree="TSTREE",
                        beam_tree="NB")
    data = d3d.read_shot_file(path)
    tnode = data["thomson"]["TSTREE"]["CORE"]["TIME"]
    assert tnode["units"] == "" and data["beams"]["NB"]["30L"]["PINJ_PATH"]["dim0_units"] == ""
    assert tnode["reader_units"] == "ms, the reader's unit when the server states none"
    assert d3d.THOMSON_TIME_UNIT == d3d.BEAM_TIME_UNIT == "ms"
    tb, how = d3d.shot_file.time_base(data["thomson"]["TSTREE"]["CORE"]["DENSITY"], data)
    assert np.array_equal(tb, np.array([2490.0, 2498.0, 2502.0, 2530.0]) * 1e-3)
    assert how == "Thomson CORE TIME [ms, the reader's unit (THOMSON_TIME_UNIT); server silent]"
    tb, how = d3d.shot_file.time_base(data["beams"]["NB"]["30L"]["PINJ_PATH"], data)
    assert np.array_equal(tb, np.array([2490.0, 2495.0, 2500.0, 2505.0, 2510.0]) * 1e-3)
    assert how == "dim0 [ms, the reader's unit (BEAM_TIME_UNIT); server silent]"
    cov = d3d.time_coverage(path, 2.5)
    assert cov["beams"]["NB"]["covered"] is True and "BEAM_TIME_UNIT" in cov["beams"]["NB"]["time_base"]
    assert cov["thomson"]["TSTREE"]["covered"] is True and "THOMSON_TIME_UNIT" in cov["thomson"]["TSTREE"]["time_base"]
    assert d3d.time_coverage(path, 2.6)["beams"]["NB"]["covered"] is False
    assert d3d.thomson_check(path, 2.5, window_s=0.01)["systems"]["CORE"]["frames_s"] == pytest.approx([2.498, 2.502])
    # a stored unit is used instead of the rule
    sec = str(tmp_path / "s.h5")
    nodes = {ts + "TIME": dict(srv[ts + "TIME"], data=srv[ts + "TIME"]["data"] * 1e-3, units="s")}
    d3d.fetch_discharge(5, sec, conn(tmp_path), efit_tree=TREE, execute=host(nodes=nodes), thomson_tree="TSTREE")
    d2 = d3d.read_shot_file(sec)
    tb, how = d3d.shot_file.time_base(d2["thomson"]["TSTREE"]["CORE"]["DENSITY"], d2)
    assert how == "Thomson CORE TIME [s]" and tb == pytest.approx([2.49, 2.498, 2.502, 2.53], rel=1e-15)
