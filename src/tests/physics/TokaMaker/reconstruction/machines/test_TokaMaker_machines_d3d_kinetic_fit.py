#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d one-call kinetic route -- fetch_kinetic (with the k-file generated on a fake login
# host from a synthetic snap namelist), fit_kinetic_slice up to its assembled inputs (setup_only, no solve) in the four
# directions of the plasma current and the toroidal field, kinetic_case and the named refusals.  Synthetic data
# only; any attempt to start a process fails the test.
import json
import os
import shlex
import shutil
import subprocess

import h5py
import numpy as np
import pytest

import test_TokaMaker_machines_d3d as base
import test_TokaMaker_machines_d3d_kinetic as kinetic
import test_TokaMaker_machines_d3d_readers as readers
import test_TokaMaker_machines_d3d_shot_file as sfile
from d3d_testing import FakeLoginHost, FakeMDSplus, kfile_text, mhdin_text
from OpenFUSIONToolkit.machines import d3d

TREE = sfile.TREE
T = 2.51                                    # the slice [s]: EFIT time index 3
SNAP = (" &efitin\n  scrape=0.04      nextra=2\n  fwtsi = 3*1.0\n  mse_usecer = 1\n  MSE_CERTREE=2\n"
        "  write_kfile = .false.\n  keecur=0\n  iout=4\n /\n")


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


# ------------------------------------------------------------------------------------------------ fake login host
class Proc:
    def __init__(self, rc, err=b""):
        self.returncode, self.stderr = rc, err


class KfileHost(FakeLoginHost):
    '''The fake login host of the fetch tests, plus the k-file generation: the snap step runs the module's real
    remote script against the fake MDSplus (which serves the run's snap namelist); "EFIT" (not run) writes the
    k-file of each time named in the command, with the constants of a synthetic k-file, unless the snap namelist
    holds a line of ``rejected`` (then nothing is written, the log says so, and the command fails with code 3, as
    the composed command does); ``rm -rf`` removes the directory.'''

    def __init__(self, mds, rejected=None, **kw):
        super().__init__(mds, **kw)
        self.rejected, self.generated = rejected, []

    def __call__(self, argv, timeout, stdout=None):
        import contextlib
        import io
        import sys
        cmd = argv[-1]
        words = shlex.split(cmd)
        if words[:3] == ["bash", "-l", "-c"] and "TREE_CHECK_DONE" in words[3]:
            self.calls.append(("tree_check", list(argv)))
            tok = shlex.split(words[3])
            i = tok.index("-c")
            saved_argv, saved_mod = sys.argv, sys.modules.get("MDSplus")
            sys.argv, sys.modules["MDSplus"] = ["-c"] + tok[i + 2:], self.mds
            err, rc = io.StringIO(), 0
            try:
                with contextlib.redirect_stderr(err), contextlib.redirect_stdout(io.StringIO()):
                    exec(compile(tok[i + 1], "<remote tree check>", "exec"), {"__name__": "__main__"})
            except SystemExit as e:
                rc = int(e.code or 0)
            finally:
                sys.argv = saved_argv
                if saved_mod is None:
                    del sys.modules["MDSplus"]
                else:
                    sys.modules["MDSplus"] = saved_mod
            return Proc(rc, err.getvalue().encode())
        if words[:3] == ["bash", "-l", "-c"] and "efit_snap.dat" in words[3]:
            n = len(self.calls) + 1
            self.calls.append(("generate", list(argv)))
            if n in self.fail:
                return self.fail[n]
            tok = shlex.split(words[3])
            rdir = tok[tok.index("cd") + 2]
            os.makedirs(rdir, exist_ok=True)
            i = tok.index("-c")
            script, args = tok[i + 1], tok[i + 2:i + 8]
            saved_argv, saved_mod = sys.argv, sys.modules.get("MDSplus")
            sys.argv, sys.modules["MDSplus"] = ["-c"] + args, self.mds
            cwd = os.getcwd()
            try:
                os.chdir(rdir)
                exec(compile(script, "<remote snap>", "exec"), {"__name__": "__main__"})
            finally:
                os.chdir(cwd)
                sys.argv = saved_argv
                if saved_mod is None:
                    del sys.modules["MDSplus"]
                else:
                    sys.modules["MDSplus"] = saved_mod
            snap = open(os.path.join(rdir, "efit_snap.dat")).read()
            for j, w in enumerate(tok):
                if w == "printf":
                    shot, t0 = int(tok[j + 2]), int(tok[j + 3])
                    name = f"k{shot:06d}.{t0:05d}"
                    if self.rejected and self.rejected in snap:
                        return Proc(3, f"EFIT mode 5 wrote no k-file {name}; end of its log:\n Invalid line in "
                                       f"namelist: {self.rejected}".encode())
                    in1 = base._in1(ITIME=[float(t0)], ISHOT=[float(shot)])
                    with open(os.path.join(rdir, name), "w") as fh:
                        fh.write(kfile_text(in1, base._ins()))
                    self.generated.append(name)
            return Proc(0)
        if words[:3] == ["rm", "-rf", "--"]:
            self.calls.append(("rm", list(argv)))
            shutil.rmtree(words[3], ignore_errors=True)
            return Proc(0)
        return super().__call__(argv, timeout, stdout)


def gfile_nodes(ip_sign=1.0, bt_sign=-1.0, tree=TREE):
    '''The EFIT run's g-file block in the facility's convention (psi increasing outward, SIMAG < SIBRY, QPSI > 0;
    CURRENT, BCENTR and FPOL signed as in the lab) on a 65 x 65 grid: psi = -0.5 (1 - rho^2) with rho^2 =
    ((R - 1.7) / 0.5)^2 + (Z / 0.8)^2; the boundary is the ellipse rho = 1.'''
    g = f"\\{tree}::TOP.RESULTS.GEQDSK."
    nt, n = sfile.MT.size, 65
    R, Z = np.linspace(1.0, 2.4, n), np.linspace(-1.0, 1.0, n)
    rr, zz = np.meshgrid(R, Z)
    psi = -0.5 * (1.0 - ((rr - 1.7) / 0.5) ** 2 - (zz / 0.8) ** 2)
    psin = np.linspace(0.0, 1.0, n)
    p0, f0 = 4.0e4, bt_sign * 2.0 * 1.6955
    pres = p0 * (1.0 - psin) ** 2
    pprime = -2.0 * p0 * (1.0 - psin) / 0.5
    fpol = f0 * (1.0 + 0.02 * (1.0 - psin))
    ffprim = fpol * f0 * (-0.02) / 0.5
    th = np.linspace(0.0, 2.0 * np.pi, 61)[:-1]
    per_time = {"RMAXIS": 1.7 * np.ones(nt), "ZMAXIS": np.zeros(nt), "SSIMAG": -0.5 * np.ones(nt),
                "SSIBRY": np.zeros(nt), "CPASMA": ip_sign * 1.0e6 * np.ones(nt), "NBBBS": 60.0 * np.ones(nt),
                "PSIRZ": np.array([psi] * nt), "RBBBS": np.array([1.7 + 0.5 * np.cos(th)] * nt),
                "ZBBBS": np.array([0.8 * np.sin(th)] * nt), "FPOL": np.array([fpol] * nt),
                "PRES": np.array([pres] * nt), "FFPRIM": np.array([ffprim] * nt), "PPRIME": np.array([pprime] * nt),
                "QPSI": np.array([1.0 + 3.0 * psin ** 2] * nt)}
    out = {g + k: {"data": v} for k, v in per_time.items()}
    out.update({g + "R": {"data": R, "units": "m"}, g + "Z": {"data": Z, "units": "m"},
                g + "BCENTR": {"data": bt_sign * 2.0 * np.ones(nt), "units": "T"},
                f"\\{tree}::TOP.MEASUREMENTS.PLASMA": {"data": ip_sign * 1.0e6 * np.ones(nt), "units": ""}})
    return out


#: Beam power nodes: 30L (co-current in the description, 2 MW) and 21L (counter, 1 MW) on, the others off
BEAM_POWER = {"30L": 2e6, "21L": 1e6}


def beam_nodes():
    pt = np.arange(2440.0, 2581.0, 5.0)
    return {f"\\NB::TOP.NB{b}.PINJ_{b}": {"data": BEAM_POWER.get(b, 0.0) * np.ones(pt.size), "units": "W",
                                         "dims": [pt], "dim_units": ["ms"]} for b in d3d.BEAM_NAMES}


def nbi_description(path):
    '''30L injecting counter-clockwise seen from above (IMAS direction +1), 21L_UP clockwise (-1)'''
    ti = np.linspace(2.40, 2.60, 21)
    with h5py.File(path, "w") as f:
        f["nbi/time"] = ti
        for i, (name, p, direction) in enumerate((("30L", 2e6, 1), ("21L_UP", 1e6, -1))):
            readers._unit(f, i, name, p * np.ones(ti.size), 8.0e4 * np.ones(ti.size), direction=direction)
            del f[f"nbi/unit/{i}/beam_current_fraction/data"]
            f[f"nbi/unit/{i}/beam_current_fraction/data"] = np.array([[5.0] * ti.size, [3.0] * ti.size,
                                                                     [2.0] * ti.size])
    return str(path)


def ida_file(path):
    '''An IDA-lite file at 2500 and 2525 ms: n_e 4e19 (1.3 - psi^2), T_e 3 keV, T_C 2.5 keV and n_C 2e17 times the
    same shape; Z_eff 1.4 + 0.2 psi; q = -(1 + 3 psi^2); E_r = 1e4 (psi - 0.5); 12 raw carbon points from psi_N 0.05
    to 0.95 on the n_C and T_C profiles'''
    x = np.linspace(0.0, 1.2, 49)
    times = (2500, 2525)
    pr = np.linspace(0.05, 0.95, 12)
    with h5py.File(path, "w") as f:
        f["psi_n"] = x.astype(np.float32)
        f["time"] = np.asarray(times, np.int64)
        f["time_win_start"] = np.asarray(times, float) * 1e-3 - 0.0125
        f["time_win_end"] = np.asarray(times, float) * 1e-3 + 0.0125

        def put(name, a, unit):
            f[name] = np.asarray(a, np.float32)
            if unit is not None:
                f[name].attrs["unit"] = np.bytes_(unit)
        for v, b, u in (("n_e", 4e19, "m^-3"), ("T_e", 3e3, "eV"), ("T_12C6", 2.5e3, "eV"), ("n_12C6", 2e17, "m^-3")):
            a = np.array([b * (1.3 - x ** 2)] * 2)
            put(v, a, u)
            put(v + "_err", 0.05 * a, u)
        put("Zeff", np.array([1.4 + 0.2 * x] * 2), "-")
        put("Zeff_err", 0.1 * np.ones((2, x.size)), "-")
        put("q", np.array([-(1.0 + 3.0 * x ** 2)] * 2), "-")
        put("Rmaj_midplane", np.array([1.7 + 0.5 * np.sqrt(x)] * 2), "m")
        put("E_r", np.array([1e4 * (x - 0.5)] * 2), "V/m")
        put("dPsiN_dR_midplane", np.array([4.0 * np.ones_like(x)] * 2), "1/m")
        for q, scale, u in (("n_12C6", 2e17, "m^-3"), ("T_12C6", 2.5e3, "eV")):
            put("raw_" + q, np.array([scale * (1.3 - pr ** 2)] * 2), u)
            put("raw_" + q + "_err", np.array([0.05 * scale * (1.3 - pr ** 2)] * 2), u)
            put("psin_" + q, np.array([pr] * 2), None)
    return str(path)


def mesh_file(path, turns=None):
    '''A mesh file with the description's F-coil turns (one triangle: only the coil table is read without a
    solve)'''
    turns = dict(base.MESH_TURNS if turns is None else turns)
    with h5py.File(path, "w") as f:
        f["mesh/r"] = np.array([[1.0, 0.0], [2.0, 0.0], [1.5, 1.0]])
        f["mesh/lc"] = np.array([[0, 1, 2]])
        f["mesh/reg"] = np.array([1])
        f["mesh/coil_dict"] = json.dumps({k: {"reg_id": i + 2, "coil_id": i, "nturns": v}
                                          for i, (k, v) in enumerate(turns.items())})
        f["mesh/cond_dict"] = json.dumps({})
    return str(path)


def profile_fit_nodes():
    '''Profile fits on normalized toroidal rho 0..1 at 2480, 2500 and 2520 ms: n_e 5e19 (1.05 - rho^2), T_e 2 keV,
    T_C 1.5 keV and n_C 1e18 times the same shape (Z_eff 1.6), rotation 20 krad/s (1 - rho)'''
    out = {}
    for name, val, units in (("EDENSFIT", 5.0, "10^19/m^3"), ("ETEMPFIT", 2.0, "keV"), ("ITEMPFIT", 1.5, "keV"),
                             ("ZDENSFIT", 0.1, "10^19/m^3")):
        out[f"\\TOP.PROFILES.{name}"] = {"data": np.array([val * (1.05 - sfile.RHO ** 2)] * 3), "units": units,
                                         "dims": [sfile.RHO, sfile.TP], "dim_units": ["", "ms"]}
    out["\\TOP.PROFILES.TROTFIT"] = {"data": np.array([20.0 * (1.0 - sfile.RHO)] * 3), "units": "krad/s",
                                     "dims": [sfile.RHO, sfile.TP], "dim_units": ["", "ms"]}
    return out


def kinetic_host(ip_sign=1.0, bt_sign=-1.0, rejected=None, snap=SNAP, bad_trees=(), **kw):
    nodes = sfile.efit_server()
    nodes.update(sfile.optional_server())
    nodes.update(gfile_nodes(ip_sign, bt_sign))
    nodes.update(beam_nodes())
    nodes.update(profile_fit_nodes())
    nodes[f"\\{TREE}::TOP.NAMELIST"] = {"data": snap}
    # as on many EFIT runs: no stored Ip weight or uncertainty, no stored E-coil uncertainty (the k-file rule)
    for k in ("FWTPASMA", "SIGPASMA", "SIGECC"):
        nodes.pop(f"\\{TREE}::TOP.MEASUREMENTS.{k}")
    return KfileHost(FakeMDSplus(nodes, bad_trees=bad_trees), rejected=rejected, **kw)


def fetch(tmp_path, device, name="d.h5", host=None, **kw):
    path = str(tmp_path / name)
    kw.setdefault("times", [T])
    kw.setdefault("efit_support_dir", "/efit/support")
    rep = d3d.fetch_kinetic(5, path, sfile.conn(tmp_path), efit_tree=TREE, beam_tree="NB", device=device,
                            execute=host or kinetic_host(), **kw)
    return path, rep


def inputs(tmp_path):
    return dict(mesh=mesh_file(tmp_path / "mesh.h5"), ida_lite=ida_file(tmp_path / "ida.cdf"),
                beam_description=nbi_description(tmp_path / "nbi.h5"), efit_tree=TREE)


# ------------------------------------------------------------------------------------------------ k-file generation
def test_snap_namelist_edit():
    '''Every line setting one of the switches (any case) is removed; write_kfile on and the MSE E_r switches (EFIT's
    own E_r correction off by default) are inserted before the closing '/'; refused without &efitin or '/'.'''
    out = d3d.edit_snap_namelist(SNAP)
    lines = out.splitlines()
    assert "  MSE_CERTREE=2" not in lines and "  mse_usecer = 1" not in lines and "  write_kfile = .false." not in lines
    # inserted at the closing '/' itself (after the blank before it, as the facility's scripted edit does)
    assert lines[-6:] == ["  write_kfile = .true.", " mse_usecer = 0", " mse_certree = 1", " mse_use_cer330 = 0",
                          " mse_use_cer210 = 0", "/"]
    assert "  keecur=0" in lines and "  fwtsi = 3*1.0" in lines
    assert " mse_usecer = 1" in d3d.edit_snap_namelist(SNAP, mse_usecer=1).splitlines()
    with pytest.raises(SystemExit, match="no &efitin"):
        d3d.edit_snap_namelist("&in1\n /\n")
    with pytest.raises(SystemExit, match="no closing"):
        d3d.edit_snap_namelist(" &efitin\n  a=1\n")


def test_kfile_generated_on_the_login_host(tmp_path, device):
    '''Without kfiles=, the k-file of each slice time is generated: the fetch's own pull and copy back, then ONE
    generate command (snap namelist of the fit's own EFIT run, edited, EFIT input mode 5 per time with
    link_efit set), one copy per k-file and the removal of the generation's directory, each after the check of the
    user's connection; the k-files are stored under the EFIT run with their slice time; a second call generates
    nothing.'''
    fake = kinetic_host()
    path, rep = fetch(tmp_path, device, host=fake, times=[2.5, T])
    assert rep["kfile_route"] == "generated" and rep["items"]["kfiles"]["status"] == "fetched"
    assert rep["items"]["kfiles"]["generated"] == ["k000005.02500", "k000005.02510"]
    kinds = [k for k, _ in fake.calls]
    assert kinds == ["check", "tree_check", "check", "pull", "check", "cat", "check", "generate", "check", "cat",
                     "check", "cat", "check", "rm"]
    assert shlex.split(shlex.split(fake.calls[1][1][-1])[3])[-3:] == ["5", TREE, "NB"]   # each named tree once
    assert rep["tree_check"] == {"trees": [TREE, "NB"], "status": "all opened"}
    gen = fake.calls[7][1]
    assert gen[:3] == ["ssh", "-S", "/sock"] and "BatchMode=yes" in gen and "ProxyCommand=false" in gen
    script = shlex.split(gen[-1])[3]
    tok = shlex.split(script)
    i = tok.index("-c")
    assert tok[i + 2:i + 8] == ["dataserver", TREE, "5", "efit_snap.dat", "0", "1"]
    assert tok[:4] == ["mkdir", "-p", "--", rep["kfile_generation"]["remote_dir"]] and "module load x" in script
    assert "module purge >/dev/null 2>&1 ; module load efit/gnu_ser >/dev/null 2>&1" in script
    assert "export link_efit=/efit/support" in script
    assert script.count("| OPENBLAS_NUM_THREADS=1 timeout 600 efit 65 >") == 2
    assert "printf '5\\n0\\n0\\n%s\\n%s\\n%s\\n%s\\n' 5 2510 20 1" in script
    assert "test -s k000005.02510 ||" in script and "exit 3" in script
    assert rep["kfile_generation"]["options"]["snap_node"] == f"\\{TREE}::TOP.NAMELIST"
    assert fake.mds.queries[-1] == f"\\{TREE}::TOP.NAMELIST"
    data = d3d.read_shot_file(path)
    ks = data["efit"][TREE]["kfiles"]
    assert sorted(ks) == ["k000005.02500", "k000005.02510"] and ks["k000005.02510"]["time_s"] == pytest.approx(T)
    assert ks["k000005.02510"]["expression"].endswith("/k000005.02510")
    assert data["meta"]["status"]["kfiles"][TREE]["status"] == "fetched"
    assert not os.path.exists(rep["kfile_generation"]["remote_dir"])          # removed on the login host
    assert not os.path.exists(path + ".transfer")
    # what the file holds is not fetched or generated again
    again = kinetic_host()
    rep2 = fetch(tmp_path, device, host=again, times=[2.5, T])[1]
    assert rep2["kfile_route"] == "in file" and [k for k, _ in again.calls] == []
    # the k-file's constants feed the fit's bit rules
    st = d3d.slice_tables(path, T, "kinetic", source=TREE, time_window=0.02, flux_storage="absolute",
                          ip_sigma="kfile", e_coil_sigma="kfile", mse=True, er_corrected=False)
    assert st.tables["ip"].meta["sigma_source"].startswith("EFIT's bit rule with the constants of k-file k000005.02510")


def test_supplied_kfiles_take_precedence(tmp_path, device):
    '''kfiles= are copied and nothing is generated (no generate command, no snap read)'''
    fake = kinetic_host()
    fake.files["/remote/k000005.02510"] = kfile_text(base._in1(ITIME=[2510.0]), base._ins())
    path, rep = fetch(tmp_path, device, host=fake, kfiles=["/remote/k000005.02510"], efit_support_dir=None)
    assert rep["kfile_route"] == "supplied" and "kfile_generation" not in rep
    assert "generate" not in [k for k, _ in fake.calls] and f"\\{TREE}::TOP.NAMELIST" not in fake.mds.queries
    assert list(d3d.read_shot_file(path)["efit"][TREE]["kfiles"]) == ["k000005.02510"]


def test_rejected_snap_namelist(tmp_path, device):
    '''A stored snap namelist with a line the EFIT build rejects gives no k-file: the fetch stores everything else,
    records the k-files as not available with EFIT's message, keeps the generation's directory and raises
    KfileGenerationError saying what to supply.'''
    fake = kinetic_host(snap=SNAP.replace("  iout=4\n", "  ok_30rt = 1\n  iout=4\n"), rejected="ok_30rt")
    with pytest.raises(d3d.KfileGenerationError, match=r"Invalid line in namelist.*kept on the login host.*kfiles="):
        fetch(tmp_path, device, host=fake)
    data = d3d.read_shot_file(str(tmp_path / "d.h5"))
    assert data["meta"]["status"]["magnetics"][TREE]["status"] == "fetched"
    assert data["meta"]["status"]["mse"][TREE]["status"] == "fetched"
    st = data["meta"]["status"]["kfiles"][TREE]
    assert st["status"] == "not available" and "ok_30rt" in st["reason"]
    assert "kfiles" not in data["efit"][TREE] and "rm" not in [k for k, _ in fake.calls]


def test_fetch_kinetic_dry_run_and_refusals(tmp_path, device):
    '''dry_run lists every command (the generation's included) and writes nothing; refused before any command: no
    machine description, no times for the generation, a time not on a whole ms, an
    option fetch_kinetic sets itself.'''
    fake = kinetic_host()
    rep = fetch(tmp_path, device, host=fake, dry_run=True)[1]
    assert fake.calls == [] and not os.path.exists(tmp_path / "d.h5")
    assert rep["items"]["kfiles"]["status"] == "would generate" and len(rep["commands"]) == 2 + 4 + 6
    assert rep["tree_check"]["status"] == "would check"
    c = sfile.conn(tmp_path)
    kw = dict(efit_tree=TREE, beam_tree="NB", execute=fake)
    p = str(tmp_path / "e.h5")
    with pytest.raises(d3d.KineticInputMissing, match="no machine description"):
        d3d.fetch_kinetic(5, p, c, times=[T], efit_support_dir="/s", **kw)
    with pytest.raises(d3d.KineticInputMissing, match="pass times="):
        d3d.fetch_kinetic(5, p, c, device=device, efit_support_dir="/s", **kw)
    with pytest.raises(ValueError, match="whole number of milliseconds"):
        d3d.fetch_kinetic(5, p, c, device=device, times=[2.5105], efit_support_dir="/s", **kw)
    with pytest.raises(d3d.KineticOverrideRefused, match="sets \\['mse'\\] itself"):
        d3d.fetch_kinetic(5, p, c, device=device, times=[T], efit_support_dir="/s", mse=False, **kw)
    with pytest.raises(d3d.KineticInputMissing, match="no k-file"):
        d3d.fetch_kinetic(5, p, c, device=device, times=[T], generate_kfile=False, **kw)
    assert fake.calls == [] and not os.path.exists(p)


def test_device_of_the_discharge_period(tmp_path):
    '''The public description of the period: the largest period directory not above the discharge'''
    root = tmp_path / "omas"
    for period in (100, 200, 300):
        d = root / "machine_mappings" / "support_files" / "d3d" / str(period)
        d.mkdir(parents=True)
        kinetic._omas(d / "mhdin_ods.json")
    dev, rec = d3d.device_for_discharge(str(root), 250)
    assert rec["period"] == 200 and rec["probe_n_avg"] == 25 and dev.probe_n_avg == 25
    with pytest.raises(d3d.KineticInputMissing, match="no period directory"):
        d3d.device_for_discharge(str(root), 50)


# ------------------------------------------------------------------------------------------------ the fit, setup only
@pytest.mark.parametrize("bt_sign", [1.0, -1.0])
def test_setup_only_in_the_four_directions(tmp_path, device, bt_sign):
    '''Assembled inputs, no solve, for Ip > 0 with either field direction: the beams' direction from the
    description times the measured Ip (30L co-current, 21L counter), F0 signed as the field, the vertical stability
    coil pair, the EFIT run's g-file in the facility's convention (CURRENT and BCENTR signed, SIMAG < SIBRY, QPSI >
    0), the k-file rule for Ip, the flux storage from PSIREF, the stated window 2 x TAVEM.  Ip < 0 with either field
    direction: refused (the temporary refusal, test_negative_plasma_current_is_refused).'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_slice_data
    path = fetch(tmp_path, device, host=kinetic_host(1.0, bt_sign))[0]
    out = tmp_path / "out"
    fit = d3d.fit_kinetic_slice(path, T, out_dir=str(out), setup_only=True, **inputs(tmp_path))
    assert fit.status == "setup_only" and fit.result is None and fit.gfile is None
    sl = fit.inputs["slice_data"]
    assert isinstance(sl, kinetic_slice_data) and sl.time == pytest.approx(T)
    beams = {b.name: b.direction for b in fit.inputs["beams"]}
    assert beams == {"30L": 1, "21L_UP": -1}
    assert np.sign(sl.F0) == bt_sign and sl.F0 == pytest.approx(bt_sign * 2.0 * 1.6955)
    assert fit.inputs["machine"] == {"name": "DIII-D", "vsc": {"F9A": 1.0, "F9B": -1.0}, "r0": pytest.approx(1.6955)}
    g = _read_geqdsk(fit.paths["anchor_gfile"])
    assert np.sign(g["CURRENT"]) == 1.0 and np.sign(g["BCENTR"]) == bt_sign and g["SIMAG"] < g["SIBRY"]
    assert np.all(np.asarray(g["QPSI"]) > 0)
    ms = sl.measurements
    assert ms.meta["discharge_orientation"]["ip_sign"] == 1.0 and set(ms.groups) == set(
        d3d.KINETIC_DEFAULTS["fit_groups"]["value"])
    m = fit.record["measurements"]
    assert m["time_window"]["tavem_s"] == 0.01 and m["options"]["time_window"] == 0.02
    assert m["flux_storage"]["storage"] == "relative" and m["options"]["flux_reference"] == "PSF1A"
    assert m["ip_weight_stored"] is False and m["options"]["ip_sigma"] == "kfile"
    assert bool(ms.groups["mse"].meta["er_corrected"])
    assert fit.mesh_check["checked"] is False
    xj, jj, pg = sl.initial_profiles
    assert xj.shape == jj.shape == pg.shape == (129,) and np.all(np.isfinite(pg)) and pg[0] > pg[-1]
    assert sl.kinetics.coordinate == "psi_n" and np.all(np.asarray(sl.sources.p_fast) >= 0.0)
    assert fit.inputs["reconstruction"].forward_settings.fe_order == 2
    rec = json.load(open(out / "record.json"))
    assert rec["status"] == "setup_only" and rec["front_end"]["overrides"] == {"efit_tree": TREE}
    assert rec["front_end"]["defaults_version"] == d3d.KINETIC_DEFAULTS_VERSION
    neg = fetch(tmp_path, device, name="n.h5", host=kinetic_host(-1.0, bt_sign))[0]
    with pytest.raises(d3d.PlasmaCurrentDirectionRefused):
        d3d.fit_kinetic_slice(neg, T, setup_only=True, **inputs(tmp_path))


def test_negative_plasma_current_is_refused(tmp_path, device):
    '''The temporary refusal of Ip < 0 (one place): raised, or recorded with on_refusal="record"; never a fit'''
    path = fetch(tmp_path, device, host=kinetic_host(-1.0, -1.0))[0]
    with pytest.raises(d3d.PlasmaCurrentDirectionRefused, match="measured plasma current is negative: not supported"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, **inputs(tmp_path))
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, on_refusal="record", out_dir=str(tmp_path / "o"),
                                **inputs(tmp_path))
    assert fit.status == "refused_inputs" and fit.result is None and "slice_data" not in fit.inputs
    assert fit.record["refusal"]["class"] == "PlasmaCurrentDirectionRefused"
    assert json.load(open(tmp_path / "o" / "record.json"))["status"] == "refused_inputs"


def test_overrides_and_refusals(tmp_path, device, monkeypatch):
    '''An override replaces its default and is recorded; an unknown key, a missing required input, a file without
    the k-file the default rules need, an unsupported impurity and a fit without the solver's unbuffered output are
    refused with a named exception; a refused input is recorded with on_refusal="record".'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, time_window_rule=0.03, flux_storage_rule="absolute",
                                zeff_thresholds={"coverage_min_points": 4}, **ins)
    assert fit.record["measurements"]["options"]["time_window"] == 0.03
    assert fit.record["measurements"]["flux_storage"]["storage"] == "absolute"
    assert fit.record["front_end"]["values"]["zeff_thresholds"]["coverage_min_points"] == 4
    assert fit.record["front_end"]["overrides"]["time_window_rule"] == 0.03
    with pytest.raises(d3d.KineticOverrideRefused, match="unknown override\\(s\\) \\['n_beamlets'\\]"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, n_beamlets=64, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="beam_model: unknown entries"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, beam_model={"beamlets": 64}, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="z_imp: this front end models carbon"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, z_imp=8.0, **ins)
    for key in ("mesh", "ida_lite", "beam_description"):
        with pytest.raises(d3d.KineticInputMissing, match=f"{key}=<path> \\(required, no default\\)"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, **dict(ins, **{key: None}))
    monkeypatch.delenv("GFORTRAN_UNBUFFERED_PRECONNECTED", raising=False)
    with pytest.raises(d3d.SolverOutputBuffered, match="GFORTRAN_UNBUFFERED_PRECONNECTED=y"):
        d3d.fit_kinetic_slice(path, T, **ins)
    with pytest.raises(d3d.KineticInputMissing, match="no EFIT run 'OTHER'"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, **dict(ins, efit_tree="OTHER"))
    # a discharge file without a k-file: the default Ip rule names what to supply
    bare = str(tmp_path / "b.h5")
    d3d.fetch_discharge(5, bare, sfile.conn(tmp_path), efit_tree=TREE, device=device, mse=True, equilibrium=True,
                        beam_tree="NB", execute=kinetic_host())
    with pytest.raises(d3d.KineticInputMissing, match="holds no k-file of MYEFIT.*fetch_kinetic"):
        d3d.fit_kinetic_slice(bare, T, setup_only=True, **ins)
    fit = d3d.fit_kinetic_slice(bare, T, setup_only=True, on_refusal="record", **ins)
    assert fit.status == "refused_inputs" and fit.record["refusal"]["stage"] == "measurements"
    # the IDA-lite file does not cover the slice: the reader's own refusal
    with pytest.raises(d3d.IdaLiteNotCovered):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_max_offset_s=0.005, **ins)


def test_kinetic_case_layout(tmp_path, device):
    '''Paths only: <root>/<discharge>/discharge.h5 and t<ms>/ per slice with record.json and efit.geqdsk'''
    case = d3d.kinetic_case(str(tmp_path / "cases"), 5)
    assert case.discharge_file == str(tmp_path / "cases" / "5" / "discharge.h5")
    d3d.fetch_kinetic(5, case.discharge_file, sfile.conn(tmp_path), times=[T], efit_tree=TREE, beam_tree="NB",
                      device=device, efit_support_dir="/s", execute=kinetic_host())
    fit = d3d.fit_kinetic_slice(case, T, setup_only=True, **inputs(tmp_path))
    d = tmp_path / "cases" / "5" / "t02510"
    assert fit.paths == {"record": str(d / "record.json"), "anchor_gfile": str(d / "efit.geqdsk")}
    assert os.path.isfile(d / "record.json") and os.path.isfile(d / "efit.geqdsk")


# ------------------------------------------------------------------------------------------------ follow-up rulings
def test_tree_check_before_the_pull(tmp_path, device):
    '''Each named tree is opened once for the discharge before anything is pulled; a tree that does not exist gives
    ONE TreeNotFound naming the tree and the discharge, and nothing is pulled or written.'''
    fake = kinetic_host(bad_trees=("NOBEAMS",))
    with pytest.raises(d3d.TreeNotFound, match=r"^tree NOBEAMS cannot be opened for discharge 5 on the data server"):
        d3d.fetch_kinetic(5, str(tmp_path / "d.h5"), sfile.conn(tmp_path), times=[T], efit_tree=TREE,
                          beam_tree="NOBEAMS", device=device, execute=fake)
    assert [k for k, _ in fake.calls] == ["check", "tree_check"] and not os.path.exists(tmp_path / "d.h5")
    two = kinetic_host(bad_trees=("NOBEAMS", "NOPROF"))
    with pytest.raises(d3d.TreeNotFound, match=r"^trees NOBEAMS, NOPROF cannot be opened for discharge 5"):
        d3d.fetch_kinetic(5, str(tmp_path / "e.h5"), sfile.conn(tmp_path), times=[T], efit_tree=TREE,
                          beam_tree="NOBEAMS", profile_tree="NOPROF", device=device, execute=two)
    assert [k for k, _ in two.calls] == ["check", "tree_check"]


def test_beam_tree_and_efit_support_defaults(tmp_path, device):
    '''The beam tree defaults to the published NB (KINETIC_DEFAULTS, with its source); the EFIT support directory
    defaults to the k-file backend's constant, which is not among the published defaults; the profile fits are
    fetched only when asked for.'''
    from OpenFUSIONToolkit.machines.d3d import kinetic_fit
    assert d3d.KINETIC_DEFAULTS["beam_tree"]["value"] == "NB" and d3d.KINETIC_DEFAULTS["beam_tree"]["source"]
    assert "efit_support_dir" not in d3d.KINETIC_DEFAULTS and not hasattr(d3d, "EFIT_SUPPORT_DIR_DEFAULT")
    fake = kinetic_host()
    path = str(tmp_path / "d.h5")
    rep = d3d.fetch_kinetic(5, path, sfile.conn(tmp_path), times=[T], efit_tree=TREE, device=device, execute=fake)
    script = shlex.split([a for k, a in fake.calls if k == "generate"][0][-1])[3]
    assert "export link_efit=" + shlex.quote(kinetic_fit.EFIT_SUPPORT_DIR_DEFAULT) in script
    assert rep["kfile_generation"]["options"]["efit_support_dir"] is None
    data = d3d.read_shot_file(path)
    assert "NB" in data["beams"] and not data.get("profiles")
    fake2 = kinetic_host()
    d3d.fetch_kinetic(5, str(tmp_path / "p.h5"), sfile.conn(tmp_path), times=[T], efit_tree=TREE, device=device,
                      profile_tree="PROF", execute=fake2)
    assert list(d3d.read_shot_file(str(tmp_path / "p.h5"))["profiles"]) == ["PROF"]
    assert shlex.split(shlex.split(fake2.calls[1][1][-1])[3])[-3:] == [TREE, "NB", "PROF"]


def test_profile_fits_only_when_named(tmp_path, device):
    '''Without an IDA-lite file the default route is refused with a message naming profile_source; the profile fits
    are used only with profile_source="profile_fits": on normalized toroidal rho, Z_eff from the named carbon-density
    candidate, no midplane radius, the IDA-lite file (when given) supplying only the MSE E_r and the T_i coverage
    points, each source stated in the record.  Without an IDA-lite file the E_r options must be stated.'''
    path = str(tmp_path / "d.h5")
    d3d.fetch_kinetic(5, path, sfile.conn(tmp_path), times=[T], efit_tree=TREE, device=device, profile_tree="PROF",
                      execute=kinetic_host())
    ins = inputs(tmp_path)
    ida = ins.pop("ida_lite")
    with pytest.raises(d3d.KineticInputMissing, match="profile_source='profile_fits' \\(an explicit alternative"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="profile_source must be one of"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="zipfit", ida_lite=ida, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="apply only with profile_source='profile_fits'"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, profile_tree="PROF", **ins)
    a = d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, **ins)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, profile_source="profile_fits", **ins)
    assert fit.status == "setup_only" and fit.record["profile_source"] == "profile_fits"
    kin = fit.inputs["slice_data"].kinetics
    assert kin.coordinate == "rho_tor_norm" and a.inputs["slice_data"].kinetics.coordinate == "psi_n"
    k = fit.record["kinetics"]
    assert k["zeff_source"] == "profile_fit_impurity_density" and k["profile_fits"]["source"] == "PROF"
    assert k["profile_fits"]["coverage"]["EDENSFIT"]["bracket"] == [1, 2]
    so = k["sources_of"]
    assert so["profiles"].startswith("profile fits of PROF") and so["midplane_radius"] == "not supplied"
    assert so["mse_er"].startswith("IDA-lite file") and so["ti_coverage_points"].startswith("IDA-lite file")
    assert "checked rule is not used" in so["zeff"]
    # the same MSE E_r correction as the IDA-lite route (the IDA-lite file supplies it in both)
    me_a, me_z = (f.inputs["slice_data"].measurements.groups["mse"] for f in (a, fit))
    assert np.array_equal(me_a.measured, me_z.measured)
    # n_e on rho: the profile fits' values at rho (linear onto the 201-point grid)
    x = np.linspace(0.0, 1.0, 201)
    ref = np.interp(x, sfile.RHO, 5e19 * (1.05 - sfile.RHO ** 2))
    assert np.allclose(kin.profiles_at(rho=x)["ne"], ref, rtol=1e-12)
    with pytest.raises(d3d.KineticOverrideRefused, match="Z_eff is the named candidate"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, profile_source="profile_fits",
                              zeff_source="checked", **ins)
    # without an IDA-lite file: the E_r options are required (no defaults) ...
    with pytest.raises(d3d.KineticInputMissing, match="state profile_fit_er="):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits", **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="profile_fit_er: unknown options"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits",
                              profile_fit_er={"rotation_sign": 1, "sign": 1}, **ins)
    # ... and with them the E_r step of the measurements runs the public route (kinetic_inputs, from_profile_fits),
    # which gives no E_r table for these fits: the slice is refused there, nothing is fitted
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits", on_refusal="record",
                                profile_fit_er={"rotation_sign": 1, "poloidal_rotation": "neglected"}, **ins)
    assert fit.status == "refused_inputs" and fit.record["refusal"]["stage"] == "measurements"
    assert fit.record["ida_lite"] is None and "slice_data" not in fit.inputs
