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
import re
import shlex
import shutil
import subprocess

from types import SimpleNamespace

import h5py
import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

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
    k-file of each time named in the command, with the constants of a synthetic k-file (with EFIT's own MSE E_r
    switch on in the edited snap namelist: the k-file of :func:`efit_er_kfile_text`), unless the snap namelist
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
                    on = " mse_usecer = 1" in snap.splitlines()
                    with open(os.path.join(rdir, name), "w") as fh:
                        fh.write(efit_er_kfile_text(in1) if on else kfile_text(in1, base._ins()))
                    self.generated.append(name)
            return Proc(0)
        if words[:3] == ["rm", "-rf", "--"]:
            self.calls.append(("rm", list(argv)))
            shutil.rmtree(words[3], ignore_errors=True)
            return Proc(0)
        return super().__call__(argv, timeout, stdout)


#: EFIT's corrected and uncorrected angles of the synthetic switch-on k-file (chord 3 is not fitted, FWTGAM 0)
TGAMMA_ER, TGAMMA_RAW = [0.102, 0.049, -0.05], [0.1, 0.05, -0.05]


def efit_er_kfile_text(in1, tgamma=None):
    '''A k-file as EFIT writes it with its own MSE E_r correction on: TGAMMA corrected (:data:`TGAMMA_ER`, or
    ``tgamma``), TGAMMAUNCOR the raw angle, and MSE_USECER = 1 in its INS group'''
    text = kfile_text(in1, base._ins(TGAMMA=TGAMMA_ER if tgamma is None else tgamma, TGAMMAUNCOR=TGAMMA_RAW))
    assert text.endswith("/\n")
    return text[:-2] + "  MSE_USECER = 1  MSE_CERTREE = 1\n/\n"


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


def nbi_description(path, mirror=False):
    '''30L injecting counter-clockwise seen from above (IMAS direction +1), 21L_UP clockwise (-1); ``mirror``: both
    directions reversed (the beams of the mirror image of a discharge)'''
    ti = np.linspace(2.40, 2.60, 21)
    turn = -1 if mirror else 1
    with h5py.File(path, "w") as f:
        f["nbi/time"] = ti
        for i, (name, p, direction) in enumerate((("30L", 2e6, 1), ("21L_UP", 1e6, -1))):
            readers._unit(f, i, name, p * np.ones(ti.size), 8.0e4 * np.ones(ti.size), direction=turn * direction)
            del f[f"nbi/unit/{i}/beam_current_fraction/data"]
            f[f"nbi/unit/{i}/beam_current_fraction/data"] = np.array([[5.0] * ti.size, [3.0] * ti.size,
                                                                     [2.0] * ti.size])
    return str(path)


def ida_file(path, er_sign=1.0):
    '''An IDA-lite file at 2500 and 2525 ms: n_e 4e19 (1.3 - psi^2), T_e 3 keV, T_C 2.5 keV and n_C 2e17 times the
    same shape; Z_eff 1.4 + 0.2 psi; q = -(1 + 3 psi^2); E_r = er_sign 1e4 (psi - 0.5); 12 raw carbon points from
    psi_N 0.05 to 0.95 on the n_C and T_C profiles'''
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
        put("E_r", np.array([er_sign * 1e4 * (x - 0.5)] * 2), "V/m")
        put("dPsiN_dR_midplane", np.array([4.0 * np.ones_like(x)] * 2), "1/m")
        for q, scale, u in (("n_12C6", 2e17, "m^-3"), ("T_12C6", 2.5e3, "eV")):
            put("raw_" + q, np.array([scale * (1.3 - pr ** 2)] * 2), u)
            put("raw_" + q + "_err", np.array([0.05 * scale * (1.3 - pr ** 2)] * 2), u)
            put("psin_" + q, np.array([pr] * 2), None)
    return str(path)


def mesh_file(path, turns=None, coil_sets=None):
    '''A mesh file with the description's F-coil turns (one triangle: only the coil table is read without a
    solve); ``coil_sets``: ``{coil: coil set}`` for the coils given (others: no coil_set entry, their own set)'''
    turns = dict(base.MESH_TURNS if turns is None else turns)
    sets = dict(coil_sets or {})
    with h5py.File(path, "w") as f:
        f["mesh/r"] = np.array([[1.0, 0.0], [2.0, 0.0], [1.5, 1.0]])
        f["mesh/lc"] = np.array([[0, 1, 2]])
        f["mesh/reg"] = np.array([1])
        f["mesh/coil_dict"] = json.dumps({k: dict({"reg_id": i + 2, "coil_id": i, "nturns": v},
                                                  **({"coil_set": sets[k]} if k in sets else {}))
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
    kw.setdefault("make_beam_description", False)              # the beam description's own tests set it
    rep = d3d.fetch_kinetic(5, path, sfile.conn(tmp_path), efit_tree=TREE, beam_tree="NB", device=device,
                            execute=host or kinetic_host(), **kw)
    return path, rep


def inputs(tmp_path):
    return dict(mesh=mesh_file(tmp_path / "mesh.h5"), ida_lite=ida_file(tmp_path / "ida.cdf"),
                beam_description=nbi_description(tmp_path / "nbi.h5"), efit_tree=TREE, export_mesh=False)


# ------------------------------------------------------------------------------------------------ k-file generation
def test_shell_join_equals_shlex_join():
    '''The command lines of the remote steps are the words quoted and joined exactly as shlex.join (Python 3.8)
    does; the module's own helper keeps them on Python 3.7.'''
    from OpenFUSIONToolkit.machines.d3d.fetch import _shell_join
    cases = [[], [""], ["cat", "--", "/home/u/a b.h5"], ["bash", "-l", "-c", "a && b; echo $HOME 'x' \"y\""],
             ["python", "-c", d3d.kinetic_fit._REMOTE_SNAP, "server", "TREE", "1", "snap.dat", "0", "2"],
             ["rm", "-rf", "--", "~/scratch/*", "it's", "tab\tx", "new\nline", "\u00e9"]]
    expected = [" ".join(shlex.quote(x) for x in c) for c in cases]
    assert [_shell_join(c) for c in cases] == expected
    assert _shell_join(iter(["a b", "c"])) == "'a b' c"
    if hasattr(shlex, "join"):
        assert [shlex.join(c) for c in cases] == expected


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
    kw = dict(efit_tree=TREE, beam_tree="NB", execute=fake, make_beam_description=False)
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
@pytest.mark.parametrize("ip_sign", [1.0, -1.0])
@pytest.mark.parametrize("bt_sign", [1.0, -1.0])
def test_setup_only_in_the_four_directions(tmp_path, device, ip_sign, bt_sign):
    '''Assembled inputs, no solve, for both directions of the plasma current and of the toroidal field: the EFIT run's
    g-file in the facility's convention (CURRENT and BCENTR signed, SIMAG < SIBRY, QPSI > 0) read with COCOS 1 for
    Ip > 0 and 7 for Ip < 0, every sign check of it passing; the beams' direction from the description times the
    measured Ip (30L co-current and 21L counter for Ip > 0, the other way round for Ip < 0); F0 signed as the field;
    the g-file geometry's B_R and B_Z sign(Ip) times those of the Ip > 0 file and B_phi equal; the vertical stability
    coil pair, the k-file rule for Ip, the flux storage from PSIREF, the stated window 2 x TAVEM; the frame block.'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_slice_data
    path = fetch(tmp_path, device, host=kinetic_host(ip_sign, bt_sign))[0]
    out = tmp_path / "out"
    fit = d3d.fit_kinetic_slice(path, T, out_dir=str(out), setup_only=True, **inputs(tmp_path))
    assert fit.status == "setup_only" and fit.result is None and fit.gfile is None
    sl = fit.inputs["slice_data"]
    assert isinstance(sl, kinetic_slice_data) and sl.time == pytest.approx(T)
    beams = {b.name: b.direction for b in fit.inputs["beams"]}
    assert beams == {"30L": int(ip_sign), "21L_UP": -int(ip_sign)}
    assert np.sign(sl.F0) == bt_sign and sl.F0 == pytest.approx(bt_sign * 2.0 * 1.6955)
    assert fit.inputs["machine"] == {"name": "DIII-D", "vsc": {"F9A": 1.0, "F9B": -1.0}, "r0": pytest.approx(1.6955)}
    g = _read_geqdsk(fit.paths["anchor_gfile"])
    assert np.sign(g["CURRENT"]) == ip_sign and np.sign(g["BCENTR"]) == bt_sign and g["SIMAG"] < g["SIBRY"]
    assert np.all(np.asarray(g["QPSI"]) > 0)
    ms = sl.measurements
    assert ms.meta["discharge_orientation"] == {"ip_sign": ip_sign, "bt_sign": bt_sign} and set(ms.groups) == set(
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
    assert fit.inputs["reconstruction"].forward_settings.order == 3
    rec = json.load(open(out / "record.json"))
    assert rec["status"] == "setup_only" and rec["front_end"]["overrides"] == {"efit_tree": TREE}
    assert rec["front_end"]["defaults_version"] == d3d.KINETIC_DEFAULTS_VERSION == 17
    tc = rec["kinetics"]["ida_lite"]["time_choice"]                    # the nearest stored IDA-lite time, recorded
    assert tc["stored_time_s"] == 2.5 and tc["offset_s"] == pytest.approx(-0.01) and tc["tie"] is False
    assert "a tie (distances equal within 1e-09 s) to the earlier time" in tc["rule"] and tc["max_offset_s"] == 0.03
    a = rec["anchor"]
    assert a["cocos"] == d3d.GFILE_COCOS_BY_IP_SIGN[ip_sign] == (1 if ip_sign > 0 else 7)
    assert a["cocos_rule"].startswith(f"by the sign of the measured plasma current ({ip_sign:+.0f})")
    checks = {k: v for k, v in a["sign_checks"].items() if k != "refusing"}
    assert set(checks) == {"ip_sign", "bcentr_sign", "fpol_sign", "psi_increasing_outward", "qpsi_sign"}
    assert all(c["pass"] for c in checks.values()) and a["sign_checks"]["refusing"] == ["ip_sign", "bcentr_sign"]
    assert checks["ip_sign"]["read"] == ip_sign and checks["bcentr_sign"]["read"] == bt_sign
    fr = rec["frame"]
    assert fr["solved_frame"].startswith("Ip > 0") and fr["discharge"] == {"ip_sign": ip_sign, "bt_sign": bt_sign}
    assert fr["ip_measured_A"] == ip_sign * 1.0e6 and "stats" in fr["solved_frame_entries"]
    assert "gfile_cocos" not in d3d.KINETIC_DEFAULTS
    with pytest.raises(d3d.KineticOverrideRefused, match="unknown override"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, gfile_cocos=1, **inputs(tmp_path))
    # the field of the g-file geometry against the Ip > 0 file of the same field direction
    ref = fit if ip_sign > 0 else d3d.fit_kinetic_slice(
        fetch(tmp_path, device, name="p.h5", host=kinetic_host(1.0, bt_sign))[0], T, setup_only=True,
        **inputs(tmp_path))
    geo, geo_p = (f.inputs["kinetic_inputs"]["equilibrium"]["geometry"] for f in (fit, ref))
    r, z = np.array([1.45, 1.7, 1.95, 1.7]), np.array([0.0, 0.4, 0.1, -0.3])
    b, bp = np.asarray(geo.field(r, z), float), np.asarray(geo_p.field(r, z), float)
    assert np.all(np.abs(bp[:, [0, 2]]) > 0)
    assert np.array_equal(b[:, [0, 2]], ip_sign * bp[:, [0, 2]]) and np.array_equal(b[:, 1], bp[:, 1])
    assert np.sign(bp[1, 1]) == bt_sign


#: The EFIT run's stored poloidal-field quantities (flux loops, probes, F- and E-coil currents, plasma current and
#: MSE angle, measured and computed): negated in the mirror image of a discharge
_POLOIDAL = ("SILOPT", "CSILOP", "EXPMPI", "CMPR2", "FCCURT", "CCBRSP", "ECCURT", "CECURR", "CPASMA", "TANGAM", "CMGAM")


def mirror_host(ip_sign, bt_sign):
    '''The kinetic host with every poloidal-field quantity times ``ip_sign`` (the reference flux PSIREF too; the g-file
    in the facility's convention of either current direction), the toroidal field and the diamagnetic flux kept.  The
    MSE chords' radial- and vertical-field coefficients of the denominator (A3, A4) are zero in both images, so that
    the measured angle is odd in the poloidal field.'''
    h = kinetic_host(ip_sign, bt_sign)
    nodes = h.mds.nodes
    m = f"\\{TREE}::TOP.MEASUREMENTS."
    for k in _POLOIDAL:
        nodes[m + k] = dict(nodes[m + k], data=ip_sign * np.asarray(nodes[m + k]["data"], float))
    a = f"\\{TREE}::TOP.RESULTS.AEQDSK.PSIREF"
    nodes[a] = dict(nodes[a], data=ip_sign * np.asarray(nodes[a]["data"], float))
    for k in ("A3GAM", "A4GAM"):
        nodes[m + k] = dict(nodes[m + k], data=np.zeros_like(np.asarray(nodes[m + k]["data"], float)))
    return h


def _same_bits(a, b):
    a, b = np.asarray(a), np.asarray(b)
    return a.shape == b.shape and a.dtype == b.dtype and a.tobytes() == b.tobytes()


@pytest.mark.parametrize("bt_sign", [1.0, -1.0])
def test_mirror_image_gives_the_same_positive_frame_setup(tmp_path, device, bt_sign):
    '''A discharge with Ip < 0 that is the exact mirror image of one with Ip > 0 (every poloidal-field quantity and
    the reference flux negated, the beams' directions reversed, E_r negated with the MSE angle; the toroidal field
    and the g-file's flux kept, as the facility's convention writes both) gives the same setup in the solver's
    positive-current frame bit for bit: the starting flux on nodes, the starting profiles, the boundary, F0, the
    kinetic profiles, the fast-ion sources and the beams; the measurements keep the lab signs (the poloidal groups,
    the E_r-corrected MSE angle included, exactly negated; uncertainties, weights and validity equal).'''
    fits = {}
    for sgn in (1.0, -1.0):
        path = fetch(tmp_path, device, name=f"m{sgn:+.0f}.h5", host=mirror_host(sgn, bt_sign))[0]
        ins = dict(inputs(tmp_path), ida_lite=ida_file(tmp_path / f"ida{sgn:+.0f}.cdf", er_sign=sgn),
                   beam_description=nbi_description(tmp_path / f"nbi{sgn:+.0f}.h5", mirror=sgn < 0))
        fits[sgn] = d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    p, n = fits[1.0], fits[-1.0]
    assert p.status == n.status == "setup_only"
    assert p.record["anchor"]["cocos"] == 1 and n.record["anchor"]["cocos"] == 7
    sp, sn = p.inputs["slice_data"], n.inputs["slice_data"]
    rr, zz = np.meshgrid(np.linspace(1.3, 2.1, 9), np.linspace(-0.6, 0.6, 7))
    nodes = np.column_stack([rr.ravel(), zz.ravel()])
    assert _same_bits(sp.start(nodes), sn.start(nodes)) and np.any(np.asarray(sp.start(nodes)) != 0)
    for a, b in zip(sp.initial_profiles, sn.initial_profiles):
        assert _same_bits(a, b)
    assert _same_bits(sp.boundary, sn.boundary) and sp.F0 == sn.F0 and np.sign(sp.F0) == bt_sign
    xs = np.linspace(0.0, 1.0, 41)
    kp, kn = sp.kinetics.profiles_at(psi_n=xs), sn.kinetics.profiles_at(psi_n=xs)
    assert set(kp) == set(kn) and all(_same_bits(kp[k], kn[k]) for k in kp)
    for f in ("psi_n", "p_fast", "jdotb_cd", "jtor_r0_cd"):
        assert _same_bits(getattr(sp.sources, f), getattr(sn.sources, f)), f
    assert [(b.name, b.power, b.energy, b.direction) for b in p.inputs["beams"]] == \
        [(b.name, b.power, b.energy, b.direction) for b in n.inputs["beams"]]
    assert {b.name: b.direction for b in n.inputs["beams"]} == {"30L": 1, "21L_UP": -1}
    assert p.inputs["machine"] == n.inputs["machine"]
    gp, gn = sp.measurements.groups, sn.measurements.groups
    assert set(gp) == set(gn) == {"flux_loop", "bpol_probe", "pf_current", "ip", "mse"}
    for name in gp:
        a, b = gp[name], gn[name]
        assert _same_bits(np.negative(np.asarray(a.measured, float)), np.asarray(b.measured, float)), name
        assert np.any(np.asarray(a.measured)[np.asarray(a.valid, bool)] != 0), name
        for attr in ("sigma", "weight", "valid"):
            assert _same_bits(getattr(a, attr), getattr(b, attr)), (name, attr)
    assert bool(gn["mse"].meta["er_corrected"])
    ep, en = (np.asarray(f.record["mse_er_correction"]["E_R"], float) for f in (p, n))
    ok = np.isfinite(ep)
    assert np.any(ep[ok] != 0) and _same_bits(np.negative(ep[ok]), en[ok])           # E_R at the chords mirrored
    zp, zn = (np.asarray(f.record["mse_er_correction"]["E_Z"], float) for f in (p, n))
    assert _same_bits(np.isfinite(zp), ok)
    assert _same_bits(np.negative(zp[ok]), zn[ok])                                   # E_Z at the chords mirrored
    tn = n.inputs["kinetic_inputs"]["slice_tables"].tables["mse"]
    assert np.any(np.asarray(tn.measured) != np.asarray(tn.meta["tan_gamma_uncorrected"]))   # a correction applied
    assert sp.measurements.meta["discharge_orientation"]["ip_sign"] == 1.0
    assert sn.measurements.meta["discharge_orientation"]["ip_sign"] == -1.0


def test_anchor_of_the_other_current_direction_is_refused(tmp_path, device):
    '''A g-file whose CURRENT has the other sign than the measured plasma current is refused before any fit (read
    with the label of the measured direction its fields would have wrong signs), for either measured direction;
    raised, or recorded with on_refusal="record".'''
    for ip_sign in (1.0, -1.0):
        h = kinetic_host(ip_sign, -1.0)
        c = f"\\{TREE}::TOP.RESULTS.GEQDSK.CPASMA"
        h.mds.nodes[c] = dict(h.mds.nodes[c], data=-np.asarray(h.mds.nodes[c]["data"], float))
        path = fetch(tmp_path, device, name=f"x{ip_sign:+.0f}.h5", host=h)[0]
        msg = f"ip_sign: file {-ip_sign:+g}, measured {ip_sign:+g}"
        with pytest.raises(d3d.AnchorDirectionRefused, match=re.escape(msg)):
            d3d.fit_kinetic_slice(path, T, setup_only=True, **inputs(tmp_path))
        out = tmp_path / f"o{ip_sign:+.0f}"
        fit = d3d.fit_kinetic_slice(path, T, setup_only=True, on_refusal="record", out_dir=str(out),
                                    **inputs(tmp_path))
        assert fit.status == "refused_inputs" and fit.result is None and "slice_data" not in fit.inputs
        assert fit.record["refusal"]["class"] == "AnchorDirectionRefused"
        assert json.load(open(out / "record.json"))["status"] == "refused_inputs"


@pytest.mark.parametrize("bt_sign", [1.0, -1.0])
def test_profile_fit_route_with_a_negative_current(tmp_path, device, bt_sign):
    '''The profile-fit route (EFIT's own E_r-corrected MSE of the k-file) with Ip < 0: the g-file read with COCOS 7,
    the beams counter to the description's direction times the current, the record's route and frame'''
    path = fetch(tmp_path, device, host=kinetic_host(-1.0, bt_sign), profile_tree="PROF")[0]
    ins = inputs(tmp_path)
    ins.pop("ida_lite")
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits", **ins)
    assert fit.status == "setup_only"
    assert fit.record["anchor"]["cocos"] == 7 and all(
        v["pass"] for k, v in fit.record["anchor"]["sign_checks"].items() if k != "refusing")
    assert fit.record["mse_er_correction"]["route"] == "EFIT's own (k-file with MSE_USECER = 1)"
    assert {b.name: b.direction for b in fit.inputs["beams"]} == {"30L": -1, "21L_UP": 1}
    assert fit.record["frame"]["discharge"] == {"ip_sign": -1.0, "bt_sign": bt_sign}
    assert np.sign(fit.inputs["slice_data"].F0) == bt_sign and fit.inputs["slice_data"].kinetics.coordinate == \
        d3d.kinetic_fit.PROFILE_FIT_COORDINATE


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


# ------------------------------------------------------------------------------------------------ study settings
def _grids(fit):
    '''The point counts of every profile grid of a setup: solver knots, physics grid, flux-surface averages (npsi,
    nrho), diffusion cells, input profiles (the uniform part; the file's own points are merged into it,
    file_points_in_grids), starting current, anchor g-file geometry (npsi, nrho)'''
    ms = fit.inputs["reconstruction"].model_settings
    sl = fit.inputs["slice_data"]
    geo = fit.inputs["kinetic_inputs"]["equilibrium"]["geometry"]
    assert sl.kinetics.x.size == fit.record["file_points_in_grids"]["grid_points"]
    return (ms.knot_settings.n_knots, ms.n_model_rho, ms.npsi, ms.nrho, ms.n_cells,
            fit.record["file_points_in_grids"]["uniform_points"],
            sl.initial_profiles[0].size, geo.psi_n.size, geo.geometry.rho.size)


@pytest.mark.parametrize("n", [257, 513])
def test_npsi_sets_every_profile_grid(tmp_path, device, n):
    '''npsi=N (one setting of the one-call fit) sets every grid that carries a profile to N together --
    the solver knots, the physics grid, the flux-surface averages, the diffusion cells (N - 1), the input profiles,
    the starting current and the anchor g-file geometry --, and is recorded; the comparison grid of the consistency
    criterion and the q check are not changed; the default (None) keeps today's grids and leaves the record as it
    was; a count that is not a whole number >= 8, and a different profile_grid_points with it, are refused.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    d = d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    assert d3d.KINETIC_DEFAULTS["npsi"]["value"] is None
    assert _grids(d) == (129, 201, 200, 201, 100, 201, 129, 100, 201)
    assert "npsi" not in d.record and "profile_points" not in d.record["settings_in"]["model"]
    assert "start_points" not in d.record["anchor"] and d.record["anchor"]["geometry_options"] == {}
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, npsi=n, **ins)
    assert _grids(fit) == (n, n, n, n, n - 1, n, n, n, n)
    ms = fit.inputs["reconstruction"].model_settings
    assert (ms.n_cmp, ms.q_check.n_rho, ms.n_layer, ms.knot_settings.n_layer_knots) == (129, 39, 40, 2)
    r = fit.record
    assert r["front_end"]["values"]["npsi"] == n and r["front_end"]["overrides"]["npsi"] == n
    assert r["npsi"]["n"] == n and set(r["npsi"]["not_set"]) >= {"current_model.n_cmp"}
    assert r["settings_in"]["model"]["profile_points"] == n and r["settings_in"]["model"]["knots"]["n_knots"] == n
    assert r["anchor"]["start_points"] == n and r["anchor"]["geometry_options"] == {"npsi": n, "nrho": n}
    # the measurements do not depend on it
    for name, g in d.inputs["slice_data"].measurements.groups.items():
        h = fit.inputs["slice_data"].measurements.groups[name]
        assert all(_same_bits(getattr(g, a), getattr(h, a)) for a in ("measured", "sigma", "weight", "valid")), name
    for bad in (7, 257.5, True, "257"):
        with pytest.raises(d3d.KineticOverrideRefused, match="npsi must be a whole number >= 8"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, npsi=bad, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="drop the profile_grid_points override"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, npsi=n, profile_grid_points=201, **ins)


def test_profile_resample_setting(tmp_path, device):
    '''profile_resample (default "pchip") selects the resample of the IDA-lite file's profiles onto the profile
    grid: PCHIP through the file's own points, or "linear" (np.interp, the earlier resample); recorded with the
    file's point count; any other value is refused before anything is read.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    assert d3d.KINETIC_DEFAULTS["profile_resample"]["value"] == "pchip"
    d = d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    lin = d3d.fit_kinetic_slice(path, T, setup_only=True, profile_resample="linear", **ins)
    ida = d3d.ida_lite_profiles(ins["ida_lite"], T, time_unit="ms", max_offset_s=0.03)
    x = d.inputs["slice_data"].kinetics.x
    g, ne = ida["x"], ida["values"]["EDENSFIT"]
    assert np.array_equal(d.inputs["slice_data"].kinetics.ne, d3d.profile_on_grid(x, g, ne, "n_e"))
    assert np.array_equal(lin.inputs["slice_data"].kinetics.ne, np.interp(x, g, ne))
    r, rl = d.record["profile_resample"], lin.record["profile_resample"]
    assert r["method"] == "pchip" and rl["method"] == "linear" and r["coordinate"] == "psi_n"
    assert r["grid_points"] == 201 and r["file_points"] == g.size
    assert r["file_points_in_0_1"] == int(np.sum((g >= 0) & (g <= 1)))
    assert lin.record["front_end"]["values"]["profile_resample"] == "linear"
    # the beam model's fast-ion density follows the same setting (PCHIP in rho through the model's points, or linear)
    kd, kl = d.inputs["slice_data"].kinetics, lin.inputs["slice_data"].kinetics
    assert "PCHIP in rho" in kd.provenance["n_fast"] and "PCHIP" not in kl.provenance["n_fast"]
    assert r["fast_ion_density"].startswith("PCHIP") and rl["fast_ion_density"].startswith("linear")
    for bad in ("cubic", None, 1):
        with pytest.raises(d3d.KineticOverrideRefused, match="profile_resample must be one of"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, profile_resample=bad, **ins)


def test_order_through_the_one_call_fit(tmp_path, device):
    '''order (default 3) reaches the forward model's settings and the record; 2 is taken on the same mesh; an
    order outside kinetic.forward.FE_ORDERS is refused before anything is read.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, order=3, **ins)
    assert fit.inputs["reconstruction"].forward_settings.order == 3
    assert fit.record["settings_in"]["forward"]["order"] == 3 and fit.record["front_end"]["values"]["order"] == 3
    d = d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    assert d3d.KINETIC_DEFAULTS["order"]["value"] == 3 and d.inputs["reconstruction"].forward_settings.order == 3
    assert d.record["front_end"]["values"]["order"] == 3 and d.record["settings_in"]["forward"]["order"] == 3
    two = d3d.fit_kinetic_slice(path, T, setup_only=True, order=2, **ins)
    assert two.inputs["reconstruction"].forward_settings.order == 2 and two.record["front_end"]["values"]["order"] == 2
    assert "order" not in two.record["settings_in"]["forward"]     # the forward model's own default: not recorded
    for bad in (1, 5, 2.5, "3"):
        with pytest.raises(d3d.KineticOverrideRefused, match="order must be one of"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, order=bad, **ins)


# ------------------------------------------------------------------------------------------------ a fake fit
class _FakeGS:
    calls = []

    def get_q(self, psi):
        '''q = -(1 + psi_N) (signed, as the solver's q can be); the trace "fails" (NaN) beyond psi_N 0.999'''
        psi = np.asarray(psi, float)
        _FakeGS.calls.append(psi.copy())
        return None, np.where(psi > 0.999, np.nan, -(1.0 + psi)), None, None, None, None

    def trace_surf(self, x):
        return np.array([[1.7, 0.6], [2.2, 0.0], [1.7, -0.6], [1.2, 0.0]])

    def get_stats(self, li_normalization):
        return {"Ip": 1.0e6}


class _FakeResult:
    '''The result of the fake fit: the fitted MSE angle of every used chord is the measured one plus half its sigma
    (chi2 0.25 per chord); a g-file is "written" (its keyword arguments kept in ``written``).'''

    def __init__(self, sl, written):
        g = sl.measurements.groups["mse"]
        rows = []
        for i in np.nonzero(np.asarray(g.valid, bool) & (np.asarray(g.weight, float) != 0))[0]:
            m, s, w = float(g.measured[i]), float(g.sigma[i]), float(g.weight[i])
            rows.append(dict(source=str(g.labels[i]), measured=m, measured_error_upper=s, reconstructed=m + 0.5 * s / w,
                             weight=w, chi_squared=0.25))
        self.status, self.free, self.theta, self.sigma = "converged", ["s_bs"], np.ones(1), np.full(1, 0.1)
        self.params, self.covariance = {"s_bs": 1.0}, np.full((1, 1), 0.01)
        self.chi2 = {"fit_groups": {"mse": 0.25 * len(rows)}}
        self.record = {"constraints": {"mse_polarisation_angle": rows}, "q_axis": {"q0": 1.1}}
        self._written = written
        # what the export's g-file writer reads of the fit (separatrix pressure, pressure factor, orientation) and
        # what the p-file reads (the final assembly's geometry, parameters, knots and kinetic pressure; a fake rho
        # map rho = sqrt(psi_N), and the kinetic pressure evaluated the p-file's way: consistent by construction)
        from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
        from OpenFUSIONToolkit.TokaMaker.kinetic import pfile as PF
        lag = {"rho_map": SimpleNamespace(rho_of_psin=lambda p: np.sqrt(np.asarray(p, float)))}
        params, xk = CM.full_params({"s_press": 1.05}), np.linspace(0.0, 1.0, 21)
        asm = dict(params=params, x=xk, p_kinetic=PF.fit_profile_blocks(sl.kinetics, sl.sources, lag, params,
                                                                        xk)["ptot"])
        self.fit = SimpleNamespace(record={"center": {"res": SimpleNamespace(assembly=asm, lag=lag, solve=SimpleNamespace(
            record={"p_sep": 0.0}))}, "forward": {"rows": {"orientation": {}}}})

    def equilibrium(self):
        return "snap"

    def save_geqdsk(self, filename, convention="facility", **kw):
        self._written.append(dict(kw))
        with open(filename, "w") as fh:
            fh.write("fake g-file\n")
        return {"file": str(filename), "convention": convention}


class _FakeRecon:
    written = []

    def __init__(self, env, mesh, machine, forward_settings=None, fit_settings=None, model_settings=None):
        import dataclasses
        from types import SimpleNamespace
        from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import CurrentModelSettings
        from OpenFUSIONToolkit.TokaMaker.kinetic.fit import FitSettings
        self.forward_settings, self.fit_settings = forward_settings, fit_settings or FitSettings()
        self.model_settings = dataclasses.replace(model_settings or CurrentModelSettings(), r0=machine["r0"])
        self.gs = _FakeGS()
        self.forward_model = SimpleNamespace(restore=lambda snap: None, gs=self.gs, F0=-3.4,
                                             settings=SimpleNamespace(vsc=dict(machine["vsc"]),
                                                                      lcfs_cut_cells="if_available",
                                                                      solver_maxits=None))

    def run(self, sl, time, mode, label):
        self.slice_data = sl
        return _FakeResult(sl, _FakeRecon.written)


@pytest.fixture
def fake_fit(monkeypatch):
    '''fit_kinetic_slice with the reconstruction replaced by a fake (no solver): the written g-files' keyword
    arguments are collected in the returned list'''
    import OpenFUSIONToolkit
    from OpenFUSIONToolkit.TokaMaker import reconstruction
    _FakeRecon.written = []
    monkeypatch.setattr(reconstruction, "kinetic_reconstruction", _FakeRecon)
    monkeypatch.setattr(OpenFUSIONToolkit, "OFT_env", lambda nthreads=1: None)
    monkeypatch.setenv("GFORTRAN_UNBUFFERED_PRECONNECTED", "y")
    return _FakeRecon.written


def _without(rec, paths, out_dir=None):
    '''``rec`` as JSON with the entries at the dotted ``paths`` removed (and the output directory ``out_dir`` named
    "OUT" in every string)'''
    text = json.dumps(d3d.kinetic_fit.jsonable(rec))
    r = json.loads(text if out_dir is None else text.replace(str(out_dir), "OUT"))
    for p in paths:
        *head, last = p.split(".")
        d = r
        for k in head:
            d = d[k]
        d.pop(last, None)
    return r


def test_nr_nz_of_the_written_gfile(tmp_path, device, fake_fit):
    '''The fit's g-file is written on 257 x 257 by default and on the grid the settings nr and nz name, recorded
    with the file; nothing else of the record or the fit's inputs changes with it; an invalid nr or nz is refused
    before anything is read; the removed name output_grid is refused as an unknown setting.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    assert (d3d.KINETIC_DEFAULTS["nr"]["value"], d3d.KINETIC_DEFAULTS["nz"]["value"]) == (257, 257)
    a = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "a"), **ins)
    assert a.status == "converged" and a.gfile and fake_fit[-1] == {"nr": 257, "nz": 257, "lcfs_pad": 1e-4, "truncate_eq": True}
    assert a.record["eqdsk"]["grid"] == {"nr": 257, "nz": 257, "setting": "nr, nz"}
    b = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "b"), nr=65, nz=65, **ins)
    assert fake_fit[-1] == {"nr": 65, "nz": 65, "lcfs_pad": 1e-4, "truncate_eq": True} and b.record["eqdsk"]["grid"]["nr"] == 65
    c = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "c"), nr=129, **ins)
    assert fake_fit[-1] == {"nr": 129, "nz": 257, "lcfs_pad": 1e-4, "truncate_eq": True}
    # the record's q profile is on the file's psi_N grid: nr points (checked in test_q_profile_on_the_file_grid)
    assert [f.record["q_profile"]["n"] for f in (a, b, c)] == [257, 65, 129]
    keys = ("front_end.values.nr", "front_end.values.nz", "front_end.overrides", "eqdsk", "q_profile", "pfile")
    # the p-file is on the g-file's psi_N column: nr points
    assert [f.record["pfile"]["psi_n"]["n"] for f in (a, b, c)] == [257, 65, 129]
    ra, rb, rc = (_without(f.record, keys, tmp_path / n) for f, n in ((a, "a"), (b, "b"), (c, "c")))
    assert ra == rb == rc
    sa, sb = a.inputs["slice_data"], b.inputs["slice_data"]
    assert all(_same_bits(x, y) for x, y in zip(sa.initial_profiles, sb.initial_profiles))
    for name in ("nr", "nz"):
        for bad in (2, 129.5, "257", (129, 129), True, None):
            with pytest.raises(d3d.KineticOverrideRefused, match=f"{name}: a whole number >= 3"):
                d3d.fit_kinetic_slice(path, T, setup_only=True, **{name: bad}, **ins)
    for old in ("output_grid", "profile_points", "fe_order", "export_fe_order"):
        with pytest.raises(d3d.KineticOverrideRefused, match="unknown override"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, **{old: 3}, **ins)


def test_q_profile_on_the_file_grid(tmp_path, device, fake_fit):
    '''record["q_profile"]: |q| on nr points uniform in psi_N from 0 to 1 - output_lcfs_pad (the written g-file's
    grid); psi_N = 0 is q_axis.q0 and is not traced; every other point is one get_q call; a failed trace stays NaN
    (null in record.json) and is counted, nothing is filled; the edge follows output_lcfs_pad.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    _FakeGS.calls = []
    a = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "a"), **ins)
    qp = a.record["q_profile"]
    x, q = np.asarray(qp["psi_n"], float), np.asarray(qp["q"], float)
    assert qp["n"] == x.size == q.size == d3d.KINETIC_DEFAULTS["nr"]["value"] == 257
    assert x[0] == 0.0 and x[-1] == qp["edge_psi_n"] == 1.0 - 1e-4 and np.all(np.diff(x) > 0)
    assert np.max(np.abs(np.diff(x) - (1.0 - 1e-4) / 256)) < 1e-15
    assert q[0] == a.record["q_axis"]["q0"] == 1.1 and qp["axis_point"] == "q_axis.q0, not traced"
    assert len(_FakeGS.calls) == 1 and np.array_equal(_FakeGS.calls[0], x[1:])     # the axis is not traced
    fin = np.isfinite(q[1:])
    assert qp["n_failed"] == int(np.count_nonzero(~fin)) == 1 and np.isnan(q[-1])  # the fake fails beyond 0.999
    assert np.array_equal(q[1:][fin], 1.0 + x[1:][fin])                             # |q| of the traced points
    assert qp["equilibrium"] == "fit mesh" and qp["rule"] == d3d.kinetic_fit.Q_PROFILE_RULE
    with open(tmp_path / "a" / "record.json") as fh:
        on_disk = json.load(fh)["q_profile"]
    assert on_disk["q"][-1] is None and on_disk["n_failed"] == 1 and len(on_disk["psi_n"]) == 257
    b = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "b"), output_lcfs_pad=0.01, nr=65, **ins)
    qb = b.record["q_profile"]
    assert qb["n"] == len(qb["psi_n"]) == 65 and qb["edge_psi_n"] == qb["psi_n"][-1] == 0.99 and qb["n_failed"] == 0


class _Opaque:
    '''An object without a JSON form and with the default repr (which names its memory address)'''


def test_record_holds_no_memory_address_and_no_source_tree_path(tmp_path, device, fake_fit, monkeypatch):
    '''The written record of two runs of one slice: no memory address (an object without a JSON form is written as
    its repr without the address, i.e. its class or function), no path into the installed package or its library
    (the solver build is recorded by file name and hash); apart from the output directory the two records are
    identical.'''
    import OpenFUSIONToolkit
    roots = [os.path.dirname(os.path.abspath(OpenFUSIONToolkit.__file__))]
    try:
        from OpenFUSIONToolkit import _interface
        from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
        build = FW.solver_build()
        roots += [os.path.dirname(os.path.abspath(_interface.oftpy_lib._name)),
                  os.path.dirname(os.path.realpath(_interface.oftpy_lib._name))]
    except (ImportError, OSError, AttributeError):         # no library loaded: the record part only
        build = None
    init = _FakeResult.__init__

    def with_objects(self, sl, written):
        init(self, sl, written)
        lag = dict(to_rho=PchipInterpolator([0.0, 0.5, 1.0], [0.0, 0.6, 1.0]), rule=lambda x: x)
        self.record["center"] = dict(snap=_Opaque(), lag=lag, geometry=dict(snap=_Opaque(), lag=dict(lag)))
        self.record["forward"] = dict(solver=dict(build=build))
    monkeypatch.setattr(_FakeResult, "__init__", with_objects)
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    text = {}
    for n in ("a", "b"):
        fit = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / n), **ins)
        assert fit.status == "converged"
        with open(tmp_path / n / "record.json") as fh:
            text[n] = fh.read()
        assert not re.search(r"0x[0-9a-fA-F]+", text[n])
        assert not any(r in text[n] for r in roots)
        c = json.loads(text[n])["fit_record"]["center"]
        assert c["snap"] == f"<{__name__}._Opaque object>"
        assert c["lag"]["to_rho"].startswith("<scipy.interpolate.") and c["lag"]["to_rho"].endswith(
            ".PchipInterpolator object>")
        assert c["lag"]["rule"].startswith("<function test_record_holds_no_memory_address")
    assert text["a"].replace(str(tmp_path / "a"), "OUT") == text["b"].replace(str(tmp_path / "b"), "OUT")


class _FakeEnv:
    '''An OFT environment stand-in: its thread count, and the number made'''
    made = 0

    def __init__(self, nthreads=2):
        type(self).made += 1
        self.nthreads = nthreads


@pytest.fixture
def fake_env(monkeypatch, fake_fit):
    '''fake_fit with an OFT environment class that counts the environments made; no environment kept before'''
    import OpenFUSIONToolkit
    _FakeEnv.made = 0
    monkeypatch.setattr(OpenFUSIONToolkit, "OFT_env", _FakeEnv)
    monkeypatch.setattr(d3d.kinetic_fit, "_OFT_ENV", None)
    return _FakeEnv


def test_second_fit_reuses_the_environment(tmp_path, device, fake_env):
    '''A second fit in one process reuses the environment the first created (one per process); a given environment
    is used and none is made.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    a = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "a"), **ins)
    env = d3d.kinetic_fit._OFT_ENV
    assert a.status == "converged" and fake_env.made == 1 and env.nthreads == 1
    b = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "b"), **ins)
    assert b.status == "converged" and fake_env.made == 1 and d3d.kinetic_fit._OFT_ENV is env
    d3d.kinetic_fit._OFT_ENV = None
    own = _FakeEnv(nthreads=1)
    c = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "c"), oft_env=own, **ins)
    assert c.status == "converged" and fake_env.made == 2 and d3d.kinetic_fit._OFT_ENV is None


def test_environment_refusals_write_nothing(tmp_path, device, fake_env, monkeypatch):
    '''A fit whose thread count differs from the process's environment, or with an environment that exists but is
    not given, is refused before anything is written: the record of an earlier fit in the same directory is kept.'''
    import OpenFUSIONToolkit
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    out = tmp_path / "a"
    a = d3d.fit_kinetic_slice(path, T, out_dir=str(out), **ins)
    assert a.status == "converged"
    before = {p.name: p.read_bytes() for p in out.iterdir()}
    with pytest.raises(d3d.KineticFitRefused, match="nthreads: the OFT environment of this process has 1 threads"):
        d3d.fit_kinetic_slice(path, T, out_dir=str(out), nthreads=2, **ins)
    with pytest.raises(d3d.KineticFitRefused, match="has 2 threads"):
        d3d.fit_kinetic_slice(path, T, out_dir=str(out), oft_env=_FakeEnv(nthreads=2), **ins)
    d3d.kinetic_fit._OFT_ENV = None
    monkeypatch.setattr(_FakeEnv, "instance", _FakeEnv(nthreads=1), raising=False)
    with pytest.raises(d3d.KineticFitRefused, match="pass it as oft_env="):
        d3d.fit_kinetic_slice(path, T, out_dir=str(out), **ins)
    assert {p.name: p.read_bytes() for p in out.iterdir()} == before
    assert json.loads(before["record.json"])["status"] == "converged"
    # setup_only makes no environment and is not refused
    assert d3d.fit_kinetic_slice(path, T, setup_only=True, **ins).status == "setup_only"
    assert OpenFUSIONToolkit.OFT_env is _FakeEnv


def test_mse_sigma_rescore_steers_nothing(tmp_path, device, fake_fit, monkeypatch):
    '''record["mse_sigma_rescore"] after a fit: the fitted state's MSE chi2, total and per chord, recomputed with the
    other sigma -- on the IDA-lite route with the k-file's SGAMMA / FWTGAM, on the profile-fit route with the EFIT
    run's stored 1 / FWTGAM -- chords matched by index; the fit's own sigma is the one of its measurement set.  The
    fit's inputs, its result and the rest of the record are bit-identical when the other sigma is not stored ("not
    stored" then recorded).'''
    path = fetch(tmp_path, device, profile_tree="PROF")[0]
    ins = inputs(tmp_path)
    ida = ins.pop("ida_lite")
    sig_fit = {}
    for route, kw, other in (("ida_lite", dict(ida_lite=ida), "kfile"),
                             ("profile_fits", dict(profile_source="profile_fits"), "efit_tree")):
        oa, ob = tmp_path / f"{route}_a", tmp_path / f"{route}_b"
        fit = d3d.fit_kinetic_slice(path, T, out_dir=str(oa), **kw, **ins)
        r = fit.record["mse_sigma_rescore"]
        assert r["status"] == "rescored" and r["record_only"].startswith("steers nothing"), route
        o = d3d.mse_sigma_of(path, T, other, source=TREE)
        assert r["other_sigma"] == o["rule"] and r["chord_match"].startswith("by chord index")
        rows = fit.record["fit_record"]["constraints"]["mse_polarisation_angle"]
        g = fit.inputs["slice_data"].measurements.groups["mse"]
        assert r["n_chords"] + len(r["not_scored"]) == len(rows) and r["n_chords"] >= 1
        for c in r["per_chord"]:
            i = int(c["label"].split("_")[1])
            assert c["sigma_other"] == o["sigma"][i] and c["sigma_fit"] == pytest.approx(g.sigma[i] / g.weight[i])
            assert c["chi2_fit"] == pytest.approx(0.25) and c["chi2_other"] == pytest.approx(
                0.25 * (c["sigma_fit"] / c["sigma_other"]) ** 2)
        assert r["chi2_other"] == pytest.approx(sum(c["chi2_other"] for c in r["per_chord"]))
        sig_fit[route] = {c["label"]: c for c in r["per_chord"]}
        # the same fit with the other sigma not stored: identical but for the rescore's own entry
        with monkeypatch.context() as mp:
            def absent(*a, **k):
                raise ValueError("not in the file")
            mp.setattr(d3d.fit_inputs, "mse_sigma_of", absent)
            bare = d3d.fit_kinetic_slice(path, T, out_dir=str(ob), **kw, **ins)
        assert bare.record["mse_sigma_rescore"]["status"] == "not stored"
        assert _without(bare.record, ("mse_sigma_rescore",), ob) == _without(fit.record, ("mse_sigma_rescore",), oa)
        sa, sb = fit.inputs["slice_data"], bare.inputs["slice_data"]
        for name, ga in sa.measurements.groups.items():
            gb = sb.measurements.groups[name]
            assert all(_same_bits(getattr(ga, a), getattr(gb, a)) for a in ("measured", "sigma", "weight", "valid"))
        assert all(_same_bits(x, y) for x, y in zip(sa.initial_profiles, sb.initial_profiles))
        assert _same_bits(sa.kinetics.ne, sb.kinetics.ne) and _same_bits(sa.sources.p_fast, sb.sources.p_fast)
    # the profile-fit route's other sigma is the default route's own (the EFIT run's 1 / FWTGAM)
    for lab, c in sig_fit["profile_fits"].items():
        if lab in sig_fit["ida_lite"]:
            assert c["sigma_other"] == pytest.approx(sig_fit["ida_lite"][lab]["sigma_fit"], rel=1e-14)


def test_kinetic_case_layout(tmp_path, device):
    '''Paths only: <root>/<discharge>/discharge.h5 and t<ms>/ per slice with record.json and efit.geqdsk'''
    case = d3d.kinetic_case(str(tmp_path / "cases"), 5)
    assert case.discharge_file == str(tmp_path / "cases" / "5" / "discharge.h5")
    d3d.fetch_kinetic(5, case.discharge_file, sfile.conn(tmp_path), times=[T], efit_tree=TREE, beam_tree="NB",
                      device=device, efit_support_dir="/s", execute=kinetic_host(), make_beam_description=False)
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
                          beam_tree="NOBEAMS", device=device, execute=fake, make_beam_description=False)
    assert [k for k, _ in fake.calls] == ["check", "tree_check"] and not os.path.exists(tmp_path / "d.h5")
    two = kinetic_host(bad_trees=("NOBEAMS", "NOPROF"))
    with pytest.raises(d3d.TreeNotFound, match=r"^trees NOBEAMS, NOPROF cannot be opened for discharge 5"):
        d3d.fetch_kinetic(5, str(tmp_path / "e.h5"), sfile.conn(tmp_path), times=[T], efit_tree=TREE,
                          beam_tree="NOBEAMS", profile_tree="NOPROF", device=device, execute=two,
                          make_beam_description=False)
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
    rep = d3d.fetch_kinetic(5, path, sfile.conn(tmp_path), times=[T], efit_tree=TREE, device=device, execute=fake,
                            make_beam_description=False)
    script = shlex.split([a for k, a in fake.calls if k == "generate"][0][-1])[3]
    assert "export link_efit=" + shlex.quote(kinetic_fit.EFIT_SUPPORT_DIR_DEFAULT) in script
    assert rep["kfile_generation"]["options"]["efit_support_dir"] is None
    data = d3d.read_shot_file(path)
    assert "NB" in data["beams"] and not data.get("profiles")
    fake2 = kinetic_host()
    d3d.fetch_kinetic(5, str(tmp_path / "p.h5"), sfile.conn(tmp_path), times=[T], efit_tree=TREE, device=device,
                      profile_tree="PROF", execute=fake2, make_beam_description=False)
    assert list(d3d.read_shot_file(str(tmp_path / "p.h5"))["profiles"]) == ["PROF"]
    assert shlex.split(shlex.split(fake2.calls[1][1][-1])[3])[-3:] == [TREE, "NB", "PROF"]


def test_profile_fits_only_when_named(tmp_path, device):
    '''Without an IDA-lite file the default route is refused with a message naming profile_source; the profile fits
    are used only with profile_source="profile_fits": on normalized toroidal rho, Z_eff from the named carbon-density
    candidate, no midplane radius, each source stated in the record.  An IDA-lite file given with the profile fits is
    refused (nothing of that route comes from it).'''
    path = str(tmp_path / "d.h5")
    d3d.fetch_kinetic(5, path, sfile.conn(tmp_path), times=[T], efit_tree=TREE, device=device, profile_tree="PROF",
                      execute=kinetic_host(), make_beam_description=False)
    ins = inputs(tmp_path)
    ida = ins.pop("ida_lite")
    with pytest.raises(d3d.KineticInputMissing, match="profile_source='profile_fits' \\(an explicit alternative"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="profile_source must be one of"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="zipfit", ida_lite=ida, **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="apply only with profile_source='profile_fits'"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, profile_tree="PROF", **ins)
    with pytest.raises(d3d.KineticOverrideRefused, match="ida_lite: an IDA-lite file is not taken with "
                                                         "profile_source='profile_fits'"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, profile_source="profile_fits", **ins)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=None, profile_source="profile_fits",
                                on_refusal="record", **ins)
    assert fit.status == "setup_only" and fit.record["profile_source"] == "profile_fits"
    assert fit.record["ida_lite"] is None and fit.record["kinetics"]["ida_lite"] is None
    a = d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, **ins)
    kin = fit.inputs["slice_data"].kinetics
    assert kin.coordinate == "rho_tor_norm" and a.inputs["slice_data"].kinetics.coordinate == "psi_n"
    k = fit.record["kinetics"]
    assert k["zeff_source"] == "profile_fit_impurity_density" and k["profile_fits"]["source"] == "PROF"
    assert k["profile_fits"]["coverage"]["EDENSFIT"]["bracket"] == [1, 2]
    so = k["sources_of"]
    assert so["profiles"].startswith("profile fits of PROF") and so["midplane_radius"] == "not supplied"
    assert so["mse_er"].startswith("EFIT's own MSE E_r correction")
    assert so["ti_coverage_points"].startswith("profile fits of PROF ITEMPFIT input points")
    assert "checked rule is not used" in so["zeff"]
    # n_e on rho: the profile fits' values at rho (PCHIP onto the 201-point grid by default; linear when named)
    x = np.linspace(0.0, 1.0, 201)
    ne_file = 5e19 * (1.05 - sfile.RHO ** 2)
    assert np.allclose(kin.profiles_at(rho=x)["ne"], PchipInterpolator(sfile.RHO, ne_file)(x), rtol=1e-12)
    assert fit.record["profile_resample"]["method"] == "pchip" and fit.record["profile_resample"]["grid_points"] == 201
    assert fit.record["profile_resample"]["coordinate"] == "rho_tor_norm"
    assert fit.record["profile_resample"]["file_points"] == sfile.RHO.size
    lin = d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=None, profile_source="profile_fits",
                                on_refusal="record", profile_resample="linear", **ins)
    ref = np.interp(x, sfile.RHO, ne_file)
    assert np.allclose(lin.inputs["slice_data"].kinetics.profiles_at(rho=x)["ne"], ref, rtol=1e-12)
    assert lin.record["kinetics"]["profile_fits"]["grid"].endswith("(linear interpolation)")
    with pytest.raises(d3d.KineticOverrideRefused, match="Z_eff is the named candidate"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits", zeff_source="checked", **ins)
    # the E_r from the profile fits is not an option of the front end
    with pytest.raises(d3d.KineticOverrideRefused, match="unknown override\\(s\\) \\['profile_fit_er'\\]"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits",
                              profile_fit_er={"rotation_sign": 1, "poloidal_rotation": "neglected"}, **ins)


# ------------------------------------------------------------------------------------------------ profile fits, no IDA-lite
def test_switch_on_kfiles_stored_apart(tmp_path, device):
    '''With profile_tree the fetch also generates, at every slice time, the k-file with EFIT's own MSE E_r correction
    on (mse_usecer = 1 in the edited snap namelist) and stores it apart (/efit/<run>/kfiles_mse_er); the switch-off
    k-files of the bit rules are generated as before.  Neither store is satisfied by a k-file of the other kind, and
    add_kfile refuses a switch-off k-file in the switch-on store.'''
    fake = kinetic_host()
    path, rep = fetch(tmp_path, device, host=fake, profile_tree="PROF")
    assert rep["kfile_route"] == "generated" and rep["kfile_mse_er_route"] == "generated"
    args = []
    for g in [a for k, a in fake.calls if k == "generate"]:
        tok = shlex.split(shlex.split(g[-1])[3])
        i = tok.index("-c")
        args.append(tok[i + 2:i + 8])
    assert args == [["dataserver", TREE, "5", "efit_snap.dat", "0", "1"],
                    ["dataserver", TREE, "5", "efit_snap.dat", "1", "1"]]
    assert rep["kfile_generation"]["options"]["mse_usecer"] == 0 and "store" not in rep["kfile_generation"]
    assert rep["kfile_mse_er_generation"]["options"]["mse_usecer"] == 1
    assert rep["kfile_mse_er_generation"]["store"] == "kfiles_mse_er"
    assert rep["kfile_mse_er_generation"]["remote_dir"] != rep["kfile_generation"]["remote_dir"]
    data = d3d.read_shot_file(path)
    off, on = data["efit"][TREE]["kfiles"], data["efit"][TREE]["kfiles_mse_er"]
    assert list(off) == list(on) == ["k000005.02510"]
    assert d3d.kfile_mse_usecer(off["k000005.02510"]["data"]) is None
    assert d3d.kfile_mse_usecer(on["k000005.02510"]["data"]) == 1 and on["k000005.02510"]["item"] == "kfiles_mse_er"
    assert data["meta"]["status"]["kfiles_mse_er"][TREE]["status"] == "fetched"
    assert rep["items"]["kfiles_mse_er"]["generated"] == ["k000005.02510"]
    again = kinetic_host()
    rep2 = fetch(tmp_path, device, host=again, profile_tree="PROF")[1]
    assert rep2["kfile_route"] == rep2["kfile_mse_er_route"] == "in file" and again.calls == []
    # without profile_tree the switch-on store is not asked for
    assert "kfile_mse_er_route" not in fetch(tmp_path, device, host=kinetic_host())[1]
    # a switch-on k-file in the bit rules' store counts for neither generation
    on_txt = tmp_path / "on" / "k000005.02510"
    on_txt.parent.mkdir()
    on_txt.write_text(efit_er_kfile_text(base._in1(ITIME=[2510.0], ISHOT=[5.0])))
    other = str(tmp_path / "o.h5")
    d3d.fetch_discharge(5, other, sfile.conn(tmp_path), efit_tree=TREE, device=device, mse=True, equilibrium=True,
                        beam_tree="NB", profile_tree="PROF", execute=kinetic_host())
    d3d.add_kfile(other, 5, str(on_txt), source=TREE)
    rep3 = fetch(tmp_path, device, name="o.h5", host=kinetic_host(), profile_tree="PROF", dry_run=True)[1]
    assert rep3["kfile_route"] == "generated" and rep3["kfile_mse_er_route"] == "generated"
    off_txt = tmp_path / "off" / "k000005.02500"
    off_txt.parent.mkdir()
    off_txt.write_text(kfile_text(base._in1(ITIME=[2500.0], ISHOT=[5.0]), base._ins()))
    with pytest.raises(ValueError, match="MSE_USECER is None \\(not set\\).*item='kfiles'"):
        d3d.add_kfile(other, 5, str(off_txt), source=TREE, item="kfiles_mse_er")
    with pytest.raises(ValueError, match="item must be one of"):
        d3d.add_kfile(other, 5, str(off_txt), source=TREE, item="kfiles_er")
    assert d3d.kfile_mse_usecer(" &efitin\n  a=1  mse_usecer = 0\n /\n") == 0
    with pytest.raises(ValueError, match="different values"):
        d3d.kfile_mse_usecer("  MSE_USECER = 1\n mse_usecer = 0\n")


def test_profile_fit_points_fetched_and_read(tmp_path, device):
    '''With profile_tree the fetch also stores the input points of the ion-temperature fit (values, the uncertainty,
    the channel names; the item profile_fit_points, with the reader's time unit stated where the server gives none);
    without it the item is not asked for.  The reader selects the points by the fits' time rule (the stored row, or
    both rows around t), converts the values to eV and keeps the padding; refusals name what to fetch or state.'''
    path = fetch(tmp_path, device, profile_tree="PROF")[0]
    data = d3d.read_shot_file(path)
    assert data["meta"]["status"]["profile_fit_points"]["PROF"]["status"] == "fetched"
    parts = data["profile_fit_points"]["PROF"]["ITEMPFIT"]
    assert sorted(parts) == ["CHORD", "ERROR", "RAWDATA"]
    raw = parts["RAWDATA"]
    assert raw["expression"] == "\\TOP.PROFILES.ITEMPFIT:RAWDATA" and raw["dim1_units"] == "" and raw["units"] == "keV"
    assert "dim1: ms, the reader's unit" in raw["reader_units"]
    assert parts["ERROR"]["expression"] == "error_of(\\TOP.PROFILES.ITEMPFIT:RAWDATA)"
    assert "profile_fit_points" not in d3d.read_shot_file(fetch(tmp_path, device, name="n.h5")[0])["meta"]["status"]
    # t between two stored rows: both rows, as stored (padding kept), in eV
    p = d3d.profile_fit_points_at(path, T, max_gap_s=0.04, time_axis=(1, "ms"))
    assert p["rows"] == [1, 2] and p["n_stored"] == 12 and p["row_times_s"] == [2.5, 2.52]
    v = np.array([1.5e3 * (1.05 - sfile.PT_RHO ** 2) * f for f in (1.1, 1.2)])
    v[:, -1] = 1.0
    v[-1, -2:] = np.nan
    assert np.allclose(p["value"], v.ravel(), equal_nan=True, rtol=1e-14)
    assert np.isnan(p["x"][-2:]).all() and np.array_equal(p["x"][:6], sfile.PT_RHO)
    assert np.allclose(p["sigma"][:6], [200.0] * 5 + [1e-3]) and p["sigma_source"].startswith("stored (error_of(")
    assert list(p["channel"][:6]) == ["TANG1", "TANG2", "TANG3", "TANG4", "TANG5", ""]
    assert p["coverage"]["time_axis"]["source"] == "caller" and p["units"]["si"] == "eV"
    assert d3d.profile_fit_points_at(path, 2.5, max_gap_s=0.04, time_axis=(1, "ms"))["rows"] == [1]
    with pytest.raises(ValueError, match="no time base"):
        d3d.profile_fit_points_at(path, T, max_gap_s=0.04)
    with pytest.raises(ValueError, match="do not cover t = 2.6 s"):
        d3d.profile_fit_points_at(path, 2.6, max_gap_s=0.04, time_axis=(1, "ms"))
    bare = str(tmp_path / "bare.h5")
    d3d.fetch_discharge(5, bare, sfile.conn(tmp_path), efit_tree=TREE, execute=kinetic_host())
    with pytest.raises(ValueError, match="holds no input points of the profile fits.*profile_tree"):
        d3d.profile_fit_points_at(bare, T, max_gap_s=0.04, time_axis=(1, "ms"))


def test_profile_fits_without_ida_lite(tmp_path, device):
    '''profile_source="profile_fits" with no IDA-lite file: the MSE group is the MSE block of the switch-on k-file
    at the slice (TGAMMA, EFIT's corrected angle, with SGAMMA, FWTGAM and its chord geometry), stated E_r-corrected,
    with no E_r step of ours; the magnetics are those of the default route.  The T_i coverage check (unchanged, with
    its criterion) takes the input points of the ion-temperature fit at the slice, rho mapped to psi_N by the anchor
    g-file, points beyond rho 1 and padding not handed to it.  Refused: a file without those points or with only
    padding at the slice, a file without a switch-on k-file at the slice (naming the other store when it has one), a
    switch-on k-file in which EFIT did not apply the correction.'''
    path = fetch(tmp_path, device, profile_tree="PROF")[0]
    ins = inputs(tmp_path)
    ida = ins.pop("ida_lite")
    kw = dict(source=TREE, time_window=0.02, flux_storage="absolute", ip_sigma="kfile", e_coil_sigma="kfile",
              mse=True)
    st = d3d.slice_tables(path, T, "kinetic", er_corrected=True, mse_from_kfile=True, **kw)
    m = st.tables["mse"]
    assert np.array_equal(m.measured, TGAMMA_ER) and np.array_equal(m.sigma, [0.01, 0.02, 0.01])
    assert list(m.valid) == [True, True, False] and m.meta["er_corrected"] is True and m.meta["MSE_USECER"] == 1
    assert np.array_equal(m.meta["tan_gamma_uncorrected"], TGAMMA_RAW) and m.meta["input"].startswith("k-file k000005")
    assert st.meta["uncertainty_source"]["nodes"]["mse"]["kfile"] == "k000005.02510"
    ref = d3d.slice_tables(path, T, "kinetic", er_corrected=False, **kw)
    assert set(st.tables) == set(ref.tables)
    for g in set(ref.tables) - {"mse"}:
        assert np.array_equal(st.tables[g].measured, ref.tables[g].measured)
        assert np.array_equal(st.tables[g].sigma, ref.tables[g].sigma, equal_nan=True)
    with pytest.raises(ValueError, match="state er_corrected=True"):
        d3d.slice_tables(path, T, "kinetic", er_corrected=False, mse_from_kfile=True, **kw)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, profile_source="profile_fits", on_refusal="record",
                                out_dir=str(tmp_path / "o"), **ins)
    assert fit.status == "setup_only" and fit.record["ida_lite"] is None
    tp = fit.record["ti_coverage_points"]
    assert tp["rows"] == [1, 2] and tp["n_stored"] == 12 and tp["n_padding"] == 2 and tp["n_beyond_rho_1"] == 1
    assert tp["n_handed_to_check"] == 9 and tp["n_channels"] == 5 and tp["source"] == "PROF"
    cov = fit.record["kinetics"]["ti_coverage"]
    assert cov["verdict"] == "covered" and cov["n_valid_inside"] == 9 and cov["core_psi_n_max"] == 0.5
    assert cov["core_criterion"] == "applied" and cov["points"].startswith("profile fits of PROF ITEMPFIT input points")
    geo = fit.inputs["kinetic_inputs"]["equilibrium"]["geometry"]
    assert np.isclose(cov["psi_n_inner"], geo.psi_n_of_rho(0.1), rtol=1e-14)
    assert np.isclose(cov["psi_n_outer"], geo.psi_n_of_rho(0.9), rtol=1e-14)
    assert fit.record["kinetics"]["sources_of"]["ti_coverage_points"] == cov["points"]
    opts = fit.record["measurements"]["options"]
    assert opts["mse_from_kfile"] is True and opts["er_corrected"] is True
    g = fit.record["measurements"]["groups"]["mse"]
    assert g["n"] == 3 and g["n_valid"] == 2 and g["meta"]["er_corrected"] is True
    assert fit.record["mse_er_correction"]["route"].startswith("EFIT's own")
    assert fit.record["mse_er_correction"]["kfile"]["kfile"] == "k000005.02510"
    # the default route reads neither the switch-on store nor the points; the profile fits refuse an IDA-lite file
    with pytest.raises(d3d.KineticOverrideRefused, match="ida_lite: an IDA-lite file is not taken"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, profile_source="profile_fits", **ins)
    for f in (d3d.fit_kinetic_slice(path, T, setup_only=True, ida_lite=ida, **ins),):
        assert "mse_from_kfile" not in f.record["measurements"]["options"]
        assert f.record["measurements"]["options"]["er_corrected"] is False
        assert f.record["kinetics"]["sources_of"]["mse_er"].startswith("IDA-lite file")
        assert f.record["kinetics"]["sources_of"]["ti_coverage_points"].startswith("IDA-lite file")
        assert "ti_coverage_points" not in f.record
    # without the points, or with padding only at the slice: refused, saying what is missing
    for drop, match in (("RAWDATA", "takes the input points of the ion-temperature fit.*node not found.*profile_tree"),
                        (None, "no finite input point of ITEMPFIT in the stored row\\(s\\) at 2500 ms, 2520 ms")):
        h = kinetic_host()
        if drop:
            for k in [k for k in h.mds.nodes if ":RAWDATA" in k]:
                h.mds.nodes.pop(k)
        else:
            for k in [k for k in h.mds.nodes if ":RAWDATA" in k and "CHORD" not in k]:
                h.mds.nodes[k]["data"][1:] = np.nan
            h.mds.nodes["\\TOP.PROFILES.ITEMPFIT:RAWDATA"]["dims"][0][1:] = np.nan
        other = fetch(tmp_path, device, name=f"p{drop}.h5", host=h, profile_tree="PROF")[0]
        f = d3d.fit_kinetic_slice(other, T, setup_only=True, profile_source="profile_fits", on_refusal="record",
                                  **ins)
        assert f.status == "refused_inputs" and f.record["refusal"]["class"] == "KineticInputMissing"
        assert re.search(match, f.record["refusal"]["message"]), f.record["refusal"]["message"]
    # a file with the profile fits and only the bit rules' k-file: refused, naming the other store
    bare = str(tmp_path / "b.h5")
    d3d.fetch_discharge(5, bare, sfile.conn(tmp_path), efit_tree=TREE, device=device, mse=True, equilibrium=True,
                        beam_tree="NB", profile_tree="PROF", execute=kinetic_host())
    plain = tmp_path / "plain" / "k000005.02510"
    plain.parent.mkdir()
    plain.write_text(kfile_text(base._in1(ITIME=[2510.0], ISHOT=[5.0]), base._ins()))
    d3d.add_kfile(bare, 5, str(plain), source=TREE)
    with pytest.raises(ValueError, match="no k-file of EFIT run 'MYEFIT' with EFIT's MSE E_r switch on .*of the "
                                         "other kind.*profile_tree"):
        d3d.fit_kinetic_slice(bare, T, setup_only=True, profile_source="profile_fits", **ins)
    # a switch-on k-file in which EFIT applied no correction (no CER data: TGAMMA = TGAMMAUNCOR)
    flat = tmp_path / "flat" / "k000005.02510"
    flat.parent.mkdir()
    flat.write_text(efit_er_kfile_text(base._in1(ITIME=[2510.0], ISHOT=[5.0]), tgamma=TGAMMA_RAW))
    d3d.add_kfile(bare, 5, str(flat), source=TREE, item="kfiles_mse_er")
    fit = d3d.fit_kinetic_slice(bare, T, setup_only=True, profile_source="profile_fits", on_refusal="record", **ins)
    assert fit.status == "refused_inputs" and fit.record["refusal"]["stage"] == "measurements"
    assert "correction was not applied (TGAMMA equals TGAMMAUNCOR on 2 of 2 active" in fit.record["refusal"]["message"]


# ------------------------------------------------------------------------------------------------ fast-ion source
def _tc_host(ip_sign=1.0, bt_sign=-1.0, run_ip=None, run_bt=None, drop=(), thermal=False):
    '''The kinetic host with a stored transport-code run "TC" whose own signs are ``run_ip`` / ``run_bt`` (default:
    the measured ones); ``drop``: points of the run the server does not hold; ``thermal``: the run's own thermal
    profiles too'''
    h = kinetic_host(ip_sign, bt_sign)
    h.mds.nodes.update(sfile.tc_nodes(ip=ip_sign if run_ip is None else run_ip, bt=bt_sign if run_bt is None
                                      else run_bt, thermal=thermal))
    for p in drop:
        del h.mds.nodes[f"\\TC::TOP.{p}"]
    return h


def test_classical_slowing_down_is_the_default_route(tmp_path, device):
    '''The built-in model is the default and is recorded as such; a transport-code key without the transport-code
    source, or a removed or unknown source name, is refused; the beam description stays required on this route.'''
    path, rep = fetch(tmp_path, device, host=_tc_host(), transport_tree="TC")
    assert rep["tree_check"]["trees"] == [TREE, "NB", "TC"]                     # the named transport tree is checked
    assert d3d.read_shot_file(path)["transport_code"]["TC"]["run"]["SUCCESS"]["status"] == "fetched"
    ins = inputs(tmp_path)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, **ins)
    assert fit.record["fast_ion_source"] == {"requested": "classical_slowing_down", "used": "classical_slowing_down"}
    assert fit.record["kinetics"]["sources_of"]["fast_ions"].startswith("the built-in model (classical_slowing_down)")
    assert "used_for" not in fit.record["beams"] and fit.inputs["sources"] is not None
    for key, val in (("transport_tree", "TC"), ("transport_max_offset_s", 0.02),
                     ("transport_driven_current", "HCD:J_CD"), ("transport_psi_rho_max_diff", 0.05)):
        with pytest.raises(d3d.KineticOverrideRefused, match="apply only with fast_ion_source='transport_code'"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, **dict(ins, **{key: val}))
    for gone in ("beam_model", "transport_code_where_covered", "auto"):          # removed values: no alias
        with pytest.raises(d3d.KineticOverrideRefused, match="fast_ion_source must be one of"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source=gone, **ins)
    with pytest.raises(d3d.KineticInputMissing, match="beam_description=<path> \\(required, no default\\)"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, **dict(ins, beam_description=None))
    K = d3d.KINETIC_DEFAULTS
    assert (K["transport_tree"]["value"], K["transport_max_offset_s"]["value"], K["transport_driven_current"]["value"],
            K["transport_psi_rho_max_diff"]["value"]) == ("AOT", 0.010, "NBI:J_NBCD", 0.02)
    assert d3d.KINETIC_DEFAULTS_VERSION == 17


@pytest.mark.parametrize("route", ["ida_lite", "profile_fits"])
def test_file_points_in_grids(tmp_path, device, route):
    '''file_points_in_grids (default True): every file point in [0, 1] is on the input profile grid with the file's
    own value, a uniform point within the knot rule's min_gap of one is the one removed, and the file points are the
    kinetic inputs' source points (merged by the current model into its physics grid and knots); False: the uniform
    grid alone and no source points; recorded with the counts; anything but True or False is refused.  A uniform
    grid of 150 points puts the synthetic files' points between its points.'''
    path = fetch(tmp_path, device, **({"profile_tree": "PROF"} if route == "profile_fits" else {}))[0]
    ins = inputs(tmp_path)
    kw = dict(setup_only=True, profile_grid_points=150)
    if route == "profile_fits":
        kw.update(profile_source="profile_fits")
        ins["ida_lite"] = None
    assert d3d.KINETIC_DEFAULTS["file_points_in_grids"]["value"] is True
    on = d3d.fit_kinetic_slice(path, T, **kw, **ins)
    off = d3d.fit_kinetic_slice(path, T, file_points_in_grids=False, **kw, **ins)
    kon, koff = on.inputs["slice_data"].kinetics, off.inputs["slice_data"].kinetics
    if route == "profile_fits":
        g = sfile.RHO
        ne = 5e19 * (1.05 - g ** 2)
    else:
        ida = d3d.ida_lite_profiles(ins["ida_lite"], T, time_unit="ms", max_offset_s=0.03)
        g, ne = ida["x"], ida["values"]["EDENSFIT"]
    fp = g[(g >= 0.0) & (g <= 1.0)]
    assert np.array_equal(koff.x, np.linspace(0.0, 1.0, 150)) and koff.source_points is None
    assert np.all(np.isin(fp, kon.x)) and np.array_equal(kon.source_points, fp)
    i = np.searchsorted(kon.x, fp)
    np.testing.assert_allclose(kon.ne[i], np.interp(fp, g, ne), rtol=1e-12)    # the file's own values
    if route == "ida_lite":
        assert np.array_equal(kon.ne[i], np.asarray(ne)[(g >= 0.0) & (g <= 1.0)])
    removed = [v for v in np.linspace(0.0, 1.0, 150) if v not in kon.x]
    assert all(np.min(np.abs(fp - v)) < 1e-6 for v in removed)
    r, ro = on.record["file_points_in_grids"], off.record["file_points_in_grids"]
    assert r["on"] is True and r["uniform_points"] == 150 and r["file_points_merged"] == fp.size
    kept = np.setdiff1d(np.linspace(0.0, 1.0, 150), removed)
    assert r["grid_points"] == kon.x.size == kept.size + np.setdiff1d(fp, kept).size
    assert ro == dict(on=False, coordinate=r["coordinate"], uniform_points=150, grid_points=150,
                      rule="the uniform grid alone (file_points_in_grids = False)")
    assert on.record["front_end"]["values"]["file_points_in_grids"] is True
    assert off.record["front_end"]["overrides"]["file_points_in_grids"] is False
    with pytest.raises(d3d.KineticOverrideRefused, match="file_points_in_grids must be True or False"):
        d3d.fit_kinetic_slice(path, T, file_points_in_grids="yes", **kw, **ins)


def test_beam_power_without_a_stored_time_unit(tmp_path, device):
    '''A file whose beam power nodes carry no time unit (as a live fetch stores them) needs no beam_time_axis: the
    beams, the starting pressure and the beam record equal those of the same nodes stored with 'ms', except the
    entries that say the unit was stated by the module (BEAM_TIME_UNIT) and not read from the file; beam_time_axis='ms'
    still works and is recorded as the caller's; the file with stored units is recorded "as stored".'''
    blank = kinetic_host()
    for k in beam_nodes():
        blank.mds.nodes[k] = dict(blank.mds.nodes[k], dim_units=[""])
    p_ms, _ = fetch(tmp_path, device, name="ms.h5")
    p_blank, _ = fetch(tmp_path, device, name="blank.h5", host=blank)
    ins = inputs(tmp_path)
    fits = {"stored": d3d.fit_kinetic_slice(p_ms, T, setup_only=True, **ins),
            "module": d3d.fit_kinetic_slice(p_blank, T, setup_only=True, **ins),
            "caller": d3d.fit_kinetic_slice(p_blank, T, setup_only=True, beam_time_axis="ms", **ins)}

    def without_time_axis(r):
        r = json.loads(json.dumps(r["beams"]["beams"], default=str))
        r.pop("time_axis")
        for s in r["sources"].values():
            s.pop("time_axis")
        return r
    ref = fits["stored"]
    for how, fit in fits.items():
        assert fit.status == "setup_only"
        assert [(b.name, b.power, b.energy, b.direction) for b in fit.inputs["beams"]] == \
            [(b.name, b.power, b.energy, b.direction) for b in ref.inputs["beams"]]
        assert fit.record["starting_state"]["p_axis"] == ref.record["starting_state"]["p_axis"]
        assert without_time_axis(fit.record) == without_time_axis(ref.record)
        top, per = fit.record["beams"]["beams"]["time_axis"], fit.record["beams"]["beams"]["sources"]
        if how == "stored":
            assert top == "as stored" and all(s["time_axis"] == "as stored" for s in per.values())
        elif how == "module":
            assert top["source"] == "module" and top["used"] == d3d.BEAM_TIME_UNIT == "ms"
            assert all(s["time_axis"]["source"] == "module" and s["time_axis"]["stored"] == "" and
                       "not read from the file" in s["time_axis"]["statement"] for s in per.values())
        else:
            assert top == "ms" and all(s["time_axis"]["source"] == "caller" for s in per.values())


@pytest.mark.parametrize("ip_sign", [1.0, -1.0])
@pytest.mark.parametrize("bt_sign", [1.0, -1.0])
def test_transport_code_fast_ions_only_when_named(tmp_path, device, ip_sign, bt_sign):
    '''fast_ion_source="transport_code": the run's fast-ion pressure, fast-ion density and beam-driven current (lab
    frame times the run's Ip sign) at its nearest good stored time, placed by rho; the beam description optional (when
    given, the built-in model runs for comparison only); the record states the source, the run, the time, the
    coordinate check and the power balance.  Both directions of the plasma current and of the field: the run's Ip and
    B_T signs equal the measured ones, and the co-injected run's driven current is co-current in either direction.'''
    path = fetch(tmp_path, device, host=_tc_host(ip_sign, bt_sign), transport_tree="TC")[0]
    ins = dict(inputs(tmp_path), beam_description=None)
    out = tmp_path / "out"
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC",
                                out_dir=str(out), **ins)
    assert fit.status == "setup_only"
    src = fit.inputs["sources"]
    rho = np.linspace(0.0, 1.0, 11)
    # T = 2510 ms: 2500 and 2520 ms are both 10 ms away: the earlier stored time, profile factor 1.1
    assert src.coordinate == "rho_tor_norm" and np.allclose(src.p_fast, 1e4 * (1 - rho ** 2) * 1.1)
    assert np.allclose(src.jtor_r0_cd, 5e4 * (1 - rho ** 2) * 1.1)            # co-injected run: co-current
    kin = fit.inputs["kinetics"]
    xs = np.array([0.2, 0.5])
    nf = kin.profiles_at(psi_n=xs)["n_fast"]
    geo = fit.inputs["kinetic_inputs"]["equilibrium"]["geometry"]
    assert np.allclose(nf, np.interp(geo.rho_of_psi_n(xs), rho, 2e18 * (1 - rho ** 2) * 1.1), rtol=2e-2)
    r = json.load(open(out / "record.json"))
    f = r["fast_ion_source"]
    assert f["requested"] == f["used"] == "transport_code" and f["tree"] == "TC" and f["run_label"] == "TC02"
    assert f["stored_time_s"] == pytest.approx(2.50) and f["offset_s"] == pytest.approx(-0.01) and f["time"]["tie"]
    assert f["driven_current"] == "NBI:J_NBCD x IPSIGN, taken as <J_phi R0/R>" and f["n_fast"] == "NBI:ENBEAM"
    assert f["efitid"] == "EFIT02" and f["efitid_matches_efit_tree"] is False and f["efit_tree"] == TREE
    assert isinstance(f["run_date"], str) and f["run_date_rule"]
    assert f["signs"]["run_ipsign"] == ip_sign and f["signs"]["run_btsign"] == bt_sign
    assert r["anchor"]["cocos"] == (1 if ip_sign > 0 else 7)
    assert f["coordinate_check"]["max_abs_diff"] <= 0.02 and f["power_balance"]["PFLOSS_W"] == 4.0e5
    assert f["power_balance"]["beam_tree_mean_power_W"] is None
    assert f["classical_slowing_down_comparison"] == {"not_run": "no beam description given"}
    assert r["beam_description"] is None and r["beams"] == {"not_run": "no beam description given"}
    assert r["kinetics"]["sources_of"]["fast_ions"].startswith("transport-code run TC (run TC02) at the stored time")
    assert r["front_end"]["overrides"]["transport_tree"] == "TC"
    # with the beam description: the built-in model runs for comparison only, the sources stay the run's
    fit2 = d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC",
                                 **inputs(tmp_path))
    assert np.array_equal(fit2.inputs["sources"].p_fast, src.p_fast)
    c = fit2.record["fast_ion_source"]["classical_slowing_down_comparison"]
    assert c["used"] == "no: comparison only" and c["W_fast_J"]["classical_slowing_down"] > 0
    assert c["W_fast_J"]["transport_code"] > 0 and c["injected_power_W"] == pytest.approx(3.0e6)
    assert 0 < c["deposited_power_W"] <= c["injected_power_W"] and len(c["p_fast_Pa"]["transport_code"]) == 3
    assert fit2.record["beams"]["used_for"] == "comparison only (fast_ion_source='transport_code')"
    assert fit2.record["fast_ion_source"]["power_balance"]["beam_tree_mean_power_W"] == pytest.approx(3.0e6)


@pytest.mark.parametrize("profile_source", ["ida_lite", "profile_fits"])
def test_transport_code_profile_consistency_steers_nothing(tmp_path, device, profile_source):
    '''The record of how far the fit's own n_e, T_e, T_i and Z_eff are from the transport-code run's: present when
    the file holds the run's thermal profiles ("not stored" otherwise), and the sources, kinetic inputs and the slice
    data of the fit bit-identical with and without them in the file: it steers and refuses nothing.'''
    ins = dict(inputs(tmp_path), beam_description=None)
    kw = dict(profile_tree="PROF") if profile_source == "profile_fits" else {}
    if profile_source == "profile_fits":
        ins.pop("ida_lite")
        ins["profile_source"] = "profile_fits"
    fits = []
    for name, thermal in (("plain.h5", False), ("thermal.h5", True)):
        path = fetch(tmp_path, device, name=name, host=_tc_host(thermal=thermal), transport_tree="TC", **kw)[0]
        fits.append(d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source="transport_code",
                                          transport_tree="TC", **ins))
    a, b = fits
    pa, pb = a.record["fast_ion_source"]["profile_consistency"], b.record["fast_ion_source"]["profile_consistency"]
    assert {k: v["status"] for k, v in pa["profiles"].items()} == dict.fromkeys(("n_e", "T_e", "T_i", "Z_eff"),
                                                                                "not stored")
    assert {k: v["status"] for k, v in pb["profiles"].items()} == dict.fromkeys(("n_e", "T_e", "T_i", "Z_eff"),
                                                                                "compared")
    assert pb["weights"] == "the anchor's dV/drho" and pb["stored_time_s"] == pytest.approx(2.50)
    est = pb["classical_scaling_estimate"]
    assert est["label"] == "ESTIMATE" and np.isfinite(est["p_fast_weighted_mean"])
    assert "not_run" in pa["classical_scaling_estimate"]
    # the fit's own profiles on the run's grid are the kinetic inputs the fit uses
    kin, geo = b.inputs["kinetics"], b.inputs["kinetic_inputs"]["equilibrium"]["geometry"]
    rho = np.linspace(0.0, 1.0, 11)
    own = kin.profiles_at(rho=rho) if profile_source == "profile_fits" else kin.profiles_at(psi_n=geo.psi_n_of_rho(rho))
    assert np.array_equal(pb["profiles"]["T_e"]["fit"], own["te"]) and np.array_equal(pb["profiles"]["n_e"]["fit"],
                                                                                      own["ne"])
    assert np.allclose(pb["profiles"]["T_e"]["run"], 1e3 * 1.1 * 3.0 * (1.0 - 0.9 * rho ** 2))
    # nothing the fit uses changes
    sa, sb = a.inputs["sources"], b.inputs["sources"]
    for f in ("psi_n", "p_fast", "jtor_r0_cd"):
        assert np.asarray(getattr(sa, f)).tobytes() == np.asarray(getattr(sb, f)).tobytes()
    xs = np.linspace(0.0, 1.0, 41)
    ka, kb = (f.inputs["kinetics"].profiles_at(**({"rho": xs} if profile_source == "profile_fits" else {"psi_n": xs}))
              for f in fits)
    assert all(ka[k].tobytes() == kb[k].tobytes() for k in ka)
    la, lb = a.inputs["slice_data"], b.inputs["slice_data"]
    for x, y in zip(la.initial_profiles, lb.initial_profiles):
        assert np.asarray(x).tobytes() == np.asarray(y).tobytes()
    assert np.asarray(la.boundary).tobytes() == np.asarray(lb.boundary).tobytes() and la.F0 == lb.F0
    # the slice against the rest of its run: present on both, the same with and without the thermal profiles
    for f in fits:
        sr = f.record["fast_ion_source"]["slice_against_run"]
        assert sr["used_for"].startswith("record only") and sr["stored_time_s"] == pytest.approx(2.50)
        assert sr["fast_ion_energy"]["status"] == "compared" and sr["fast_ion_energy"]["units"] == "J"
        assert sr["energy_per_absorbed_power"]["status"] == "compared" and sr["n_good"] == sr["fast_ion_energy"]["n"]
    ra, rb = (dict(f.record["fast_ion_source"]) for f in fits)
    ra.pop("profile_consistency"), rb.pop("profile_consistency")
    assert json.dumps(ra, sort_keys=True, default=str) == json.dumps(rb, sort_keys=True, default=str)
    assert a.record["kinetics"]["sources_of"] == b.record["kinetics"]["sources_of"]


def test_transport_code_refusals(tmp_path, device):
    '''Refused with what to supply: no run of the tree in the file, a point it needs missing (both naming the fetch);
    a time the run does not cover; the run's B_T or Ip sign against the measured one, for either measured current
    direction.'''
    path = fetch(tmp_path, device, host=_tc_host(), transport_tree="TC")[0]
    ins = inputs(tmp_path)
    with pytest.raises(d3d.KineticInputMissing, match=r"no transport-code run 'AOT' .*transport_tree='AOT'"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source="transport_code", **ins)
    with pytest.raises(d3d.TransportCodeNotCovered):
        d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC",
                              transport_max_offset_s=0.005, **ins)
    fit = d3d.fit_kinetic_slice(path, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC",
                                transport_max_offset_s=0.005, on_refusal="record", **ins)
    assert fit.status == "refused_inputs" and fit.record["refusal"]["class"] == "TransportCodeNotCovered"
    p2 = fetch(tmp_path, device, name="e.h5", host=_tc_host(drop=("NBI:ENBEAM",)), transport_tree="TC")[0]
    with pytest.raises(d3d.KineticInputMissing, match=r"lacks \['NBI:ENBEAM'\]: fetch it with fetch_kinetic"):
        d3d.fit_kinetic_slice(p2, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC", **ins)
    p3 = fetch(tmp_path, device, name="b.h5", host=_tc_host(1.0, -1.0, run_bt=1.0), transport_tree="TC")[0]
    with pytest.raises(d3d.TransportCodeRefused, match="orientation mismatch"):
        d3d.fit_kinetic_slice(p3, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC", **ins)
    p4 = fetch(tmp_path, device, name="i.h5", host=_tc_host(1.0, -1.0, run_ip=-1.0), transport_tree="TC")[0]
    with pytest.raises(d3d.TransportCodeRefused, match="orientation mismatch"):
        d3d.fit_kinetic_slice(p4, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC", **ins)
    p5 = fetch(tmp_path, device, name="n.h5", host=_tc_host(-1.0, -1.0, run_ip=1.0), transport_tree="TC")[0]
    with pytest.raises(d3d.TransportCodeRefused, match="orientation mismatch"):
        d3d.fit_kinetic_slice(p5, T, setup_only=True, fast_ion_source="transport_code", transport_tree="TC", **ins)


# ------------------------------------------------------------------------------------------------ export solve
@pytest.fixture
def fake_export(monkeypatch):
    '''The export solve's solver calls replaced by fakes (no solver): ``ctl["converged"]`` sets the outcome of the
    export solve, ``ctl["raise"]`` makes the hand-off raise; the calls are collected in ``ctl["calls"]``.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    ctl = {"converged": True, "calls": [], "raise": None}
    summ = dict(Ip=1.0e6, P_ax=1.0e5, W_MHD=3.0e5, l_i=1.0, q_95=4.0, q_0=1.05, R_sep_outboard_midplane=2.25)

    def setup(env, mesh, order, F0, vsc, cut, maxits):
        ctl["calls"].append(("setup", int(order)))
        return SimpleNamespace(r=np.zeros((5, 3)), tag="export"), dict(order=int(order), n_nodes=5)

    def capture(fm, snap, nodes):
        ctl["calls"].append(("capture", nodes.shape))
        if ctl["raise"]:
            raise ctl["raise"]
        z = np.zeros(3)
        return dict(jphi_x=z, jphi_y=z, pprime_x=z, pprime_y=z, separatrix=np.zeros((4, 2)), psi_start=np.zeros(5),
                    meta=dict(version=X.EXPORT_STATE_VERSION, Ip=1.0e6, pax=1.0e5, foffset=-3.4, isoflux_weight=1.0,
                              separatrix={"n": 4}, psi_start={"n_nodes": 5}, coil_currents={},
                              solver_settings=dict(nl_tol=1e-6, urf=0.2, maxits=40)))

    def solve(gs, state):
        ctl["calls"].append(("solve",))
        ok = ctl["converged"]
        return dict(converged=ok, error=None if ok else "Exception: Nonlinear solve failed to converge",
                    iterations=3 if ok else 40, final_residual=5e-7 if ok else None, solve_wall_s=1.0)

    def summary(gs):
        return dict(summ, Ip=summ["Ip"] + (1.0 if getattr(gs, "tag", "") == "export" else 0.0))

    def write(eq, filename, p_sep, orientation, pressure_factor=None, convention="facility", **kw):
        ctl["calls"].append(("write", dict(kw)))
        with open(filename, "w") as fh:
            fh.write("fake export g-file\n")
        return {"file": str(filename), "convention": convention}
    for name, f in (("setup_export_solver", setup), ("capture_export_state", capture), ("run_export_solve", solve),
                    ("equilibrium_summary", summary), ("write_kinetic_geqdsk", write)):
        monkeypatch.setattr(X, name, f)
    return ctl


def test_export_mesh_must_be_given_or_switched_off(tmp_path, device, fake_fit):
    '''export_mesh has no default: omitted it is refused naming both choices; not a file, True, or a mesh with other
    coils is refused before anything is read; an invalid export_order is refused.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    ins.pop("export_mesh")
    for bad in ({}, {"export_mesh": None}, {"export_mesh": True}, {"export_mesh": str(tmp_path / "none.h5")}):
        with pytest.raises(d3d.KineticInputMissing, match="export_mesh=<path>.*export_mesh=False"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, **bad, **ins)
    turns = dict(base.MESH_TURNS)
    turns.pop(sorted(turns)[0])
    other = mesh_file(tmp_path / "other.h5", turns=turns)
    with pytest.raises(d3d.KineticOverrideRefused, match="export_mesh: its coils"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, export_mesh=other, **ins)
    for bad in (1, 5, "3", True, None):
        with pytest.raises(d3d.KineticOverrideRefused, match="export_order: the export order must be one of"):
            d3d.fit_kinetic_slice(path, T, setup_only=True, export_mesh=False, export_order=bad, **ins)


def test_export_mesh_with_other_turns_or_coil_sets_is_refused(tmp_path):
    '''An export mesh with the fit mesh's coil names but another turn count, or another coil-set grouping, is refused
    before anything is read (the export pins the fitted per-turn coil-set currents); the same coils are accepted,
    also with the coil sets stated explicitly as the coils' own names.'''
    fit_mesh = mesh_file(tmp_path / "fit.h5")
    names = sorted(base.MESH_TURNS)
    check = d3d.kinetic_fit._check_export_mesh
    assert check(mesh_file(tmp_path / "same.h5"), fit_mesh) is True
    assert check(mesh_file(tmp_path / "own_sets.h5", coil_sets={k: k for k in names}), fit_mesh) is True
    turns = dict(base.MESH_TURNS)
    turns[names[0]] = 58.0 * turns[names[0]]
    with pytest.raises(d3d.KineticOverrideRefused, match="differ from the fit mesh's in coil set or turns.*"
                                                         + names[0] + ".*nturns"):
        check(mesh_file(tmp_path / "turns.h5", turns=turns), fit_mesh)
    with pytest.raises(d3d.KineticOverrideRefused, match="coil set or turns.*" + names[1]):
        check(mesh_file(tmp_path / "grouped.h5", coil_sets={names[1]: names[0]}), fit_mesh)


def test_export_off_writes_the_fit_mesh_file_as_before(tmp_path, device, fake_fit, fake_export):
    '''export_mesh=False: no export solve; fit.geqdsk is the fit mesh's file (gfile = fit_mesh_gfile), no other
    file, record["export"] = {"on": False, ...}.'''
    path = fetch(tmp_path, device)[0]
    out = tmp_path / "off"
    fit = d3d.fit_kinetic_slice(path, T, out_dir=str(out), **inputs(tmp_path))
    assert fit.status == "converged" and not fake_export["calls"]
    assert fit.gfile == fit.fit_mesh_gfile == str(out / "fit.geqdsk") and fit.export_gfile is None
    assert sorted(os.listdir(out)) == ["efit.geqdsk", "fit.geqdsk", "fit.peqdsk", "record.json"]
    assert fit.record["export"] == {"on": False, "setting": "export_mesh=False"}
    assert fit.record["eqdsk"]["path"] == str(out / "fit.geqdsk")
    assert json.load(open(out / "record.json"))["export"] == {"on": False, "setting": "export_mesh=False"}


def test_export_on_makes_the_export_the_written_equilibrium(tmp_path, device, fake_fit, fake_export):
    '''A converged export: fit.geqdsk is the export solve's file (gfile = export_gfile), the fit's own solution is
    fit_mesh.geqdsk (fit_mesh_gfile) with the record of the fit-mesh file as before, the hand-off is written; the
    record names each file's mesh and order and holds the differences; the export runs at export_order (3 by
    default, independent of order, whose default is also 3); everything else of the record is the record with the export off.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    ins["export_mesh"] = mesh_file(tmp_path / "export_mesh.h5")
    out = tmp_path / "on"
    fit = d3d.fit_kinetic_slice(path, T, out_dir=str(out), **ins)
    assert fit.status == "converged"
    assert fit.gfile == fit.export_gfile == str(out / "fit.geqdsk")
    assert fit.fit_mesh_gfile == str(out / d3d.FIT_MESH_GFILE)
    assert sorted(os.listdir(out)) == sorted(["efit.geqdsk", "fit.geqdsk", "fit.peqdsk", d3d.FIT_MESH_GFILE,
                                             d3d.EXPORT_STATE_FILE, "record.json"])
    assert fit.pfile == str(out / "fit.peqdsk") and fit.record["pfile"]["equilibrium"] == "the export solve's (export mesh)"
    assert open(out / "fit.geqdsk").read() == "fake export g-file\n"
    assert open(out / d3d.FIT_MESH_GFILE).read() == "fake g-file\n"
    assert ("setup", 3) in fake_export["calls"] and fake_export["calls"][-1] == ("write", {"nr": 257, "nz": 257,
                                                                                      "lcfs_pad": 1e-4, "truncate_eq": True})
    x = fit.record["export"]
    assert x["on"] and x["status"] == "converged" and x["gfile_written"] and x["order"] == 3
    assert x["mesh"]["sha256"] == d3d.kinetic_fit._sha256(ins["export_mesh"])
    assert x["files"]["fit.geqdsk"]["solve"] == "export" and x["files"]["fit.geqdsk"]["order"] == 3
    assert x["files"][d3d.FIT_MESH_GFILE] == dict(solve="fit", mesh_sha256=fit.record["mesh"]["sha256"], order=3)
    assert x["export_minus_fit"]["Ip"] == 1.0 and x["solve"]["iterations"] == 3
    assert x["state"]["file"] == d3d.EXPORT_STATE_FILE and "data_chi2" in x
    assert fit.record["eqdsk"]["path"] == str(out / d3d.FIT_MESH_GFILE)
    json.dumps(d3d.kinetic_fit.jsonable(fit.record))
    off = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "off"), **inputs(tmp_path))
    keys = ("export", "eqdsk.path", "eqdsk.file", "pfile.equilibrium", "pfile.psi_n.equilibrium")
    assert _without(fit.record, keys, out) == _without(off.record, keys, tmp_path / "off")
    o4 = tmp_path / "o4"
    d3d.fit_kinetic_slice(path, T, out_dir=str(o4), export_order=4, order=3, **ins)
    assert ("setup", 4) in fake_export["calls"]
    assert json.load(open(o4 / "record.json"))["export"]["files"][d3d.FIT_MESH_GFILE]["order"] == 3


@pytest.mark.parametrize("how", ["not_converged", "raised"])
def test_export_failure_writes_no_export_file(tmp_path, device, fake_fit, fake_export, how):
    '''An export solve that does not converge (or a hand-off that raises): no fit.geqdsk, gfile None, the fit's
    status and its fit_mesh.geqdsk unchanged, ExportSolveWarning, and the record says why.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    ins["export_mesh"] = mesh_file(tmp_path / "export_mesh.h5")
    if how == "raised":
        fake_export["raise"] = RuntimeError("hand-off failed")
    else:
        fake_export["converged"] = False
    out = tmp_path / how
    with pytest.warns(d3d.ExportSolveWarning):
        fit = d3d.fit_kinetic_slice(path, T, out_dir=str(out), **ins)
    assert fit.status == "converged" and fit.gfile is None and fit.export_gfile is None
    assert fit.fit_mesh_gfile == str(out / d3d.FIT_MESH_GFILE) and os.path.isfile(fit.fit_mesh_gfile)
    assert not os.path.exists(out / "fit.geqdsk")
    assert not os.path.exists(out / "fit.peqdsk") and fit.pfile is None and "pfile" not in fit.paths
    pr = json.load(open(out / "record.json"))["pfile"]
    assert pr["written"] is False and pr["reason"] == "no g-file of the fit was written (the p-file follows the g-file)"
    x = json.load(open(out / "record.json"))["export"]
    assert x["gfile_written"] is False and "fit.geqdsk" not in x["files"]
    if how == "raised":
        assert x["status"] == "failed" and "hand-off failed" in x["error"]
    else:
        assert x["status"] == "not_converged" and "failed to converge" in x["error"]
        assert not any(c[0] == "write" for c in fake_export["calls"])


@pytest.fixture
def fake_rescore(monkeypatch):
    '''The re-score's evaluations replaced by fakes (no solver): the fit's data rows give chi^2 7.0 (mse) on the
    fit-mesh state and 9.5 on the export state; the side-by-side states give l_i 1.0 and 1.1.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as F
    calls = []

    def score_state(fm, settings, groups, gs=None):
        calls.append((tuple(groups), "export" if gs is not None else "fit"))
        v = 7.0 if gs is None else 9.5
        return dict(by_group={"mse": v}, data=v, n_data=3, index=[["mse", "a"]], excluded={}, notes=[])

    def state_record(gs):
        return {"l_i": 1.1 if getattr(gs, "tag", "") == "export" else 1.0}
    monkeypatch.setattr(F, "score_state", score_state)
    monkeypatch.setattr(X, "state_record", state_record)
    return calls


def _files(d):
    return {f: open(os.path.join(d, f), "rb").read() for f in sorted(os.listdir(d)) if f != "record.json"}


def test_export_rescore_is_record_only(tmp_path, device, fake_fit, fake_export, fake_rescore, monkeypatch):
    '''The export re-score (record["export"]["rescore"]) steers nothing: with the re-score replaced by an empty record
    every written file is byte-identical and the records differ only in that entry.  Its content: the fit's own
    chi^2 by group, the same rows on the fit-mesh state (self-check) and on the export state, export minus fit, the
    states side by side; both evaluations use the fit's groups; a failing evaluation is recorded, never raised.'''
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    ins["export_mesh"] = mesh_file(tmp_path / "export_mesh.h5")
    on = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "on"), **ins)
    r = on.record["export"]["rescore"]
    fo = on.result.chi2["fit_groups"]["mse"]
    assert {c[1] for c in fake_rescore} == {"fit", "export"} and all(c[0] == tuple(r["fit_groups"]) for c in fake_rescore)
    assert r["fit_own"]["by_group"]["mse"] == fo and r["export"]["by_group"]["mse"] == 9.5
    assert r["fit_mesh_rescored"]["by_group"]["mse"] == 7.0 and r["self_check_max_abs"] == abs(7.0 - fo)
    assert r["export_minus_fit"]["by_group"]["mse"] == 9.5 - fo and r["same_rows"] is True
    assert r["states"] == {"fit_mesh": {"l_i": 1.0}, "export": {"l_i": 1.1}} and "error" not in r
    assert json.load(open(tmp_path / "on" / "record.json"))["export"]["rescore"]["export"]["by_group"]["mse"] == 9.5
    orig = d3d.kinetic_fit._export_rescore
    monkeypatch.setattr(d3d.kinetic_fit, "_export_rescore", lambda res, fm, gs_x: {})
    off = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "off"), **ins)
    assert _files(tmp_path / "on") == _files(tmp_path / "off")
    keys = ("export.rescore", "export.wall_s")
    assert _without(on.record, keys, tmp_path / "on") == _without(off.record, keys, tmp_path / "off")
    monkeypatch.setattr(d3d.kinetic_fit, "_export_rescore", orig)

    def boom(*a, **k):
        raise RuntimeError("no rows")
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as F
    monkeypatch.setattr(F, "score_state", boom)
    fb = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "boom"), **ins)
    assert fb.status == "converged" and "no rows" in fb.record["export"]["rescore"]["error"]


def test_pfile_beside_the_gfile(tmp_path, device, fake_fit):
    '''write_pfile (default True): fit.peqdsk beside fit.geqdsk on the g-file's psi_N column (nr points; the row x is
    the solver's surface x (1 - output_lcfs_pad)), the profiles the fit used in the p-file's units, the species block
    last (carbon, deuterium, the beams' own ion), record["pfile"] with the pressure factor stated and applied to no
    block; write_pfile=False writes none and says so; a value other than True or False is refused.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import pfile as PF
    path = fetch(tmp_path, device)[0]
    ins = inputs(tmp_path)
    out = tmp_path / "p"
    fit = d3d.fit_kinetic_slice(path, T, out_dir=str(out), nr=65, nz=65, **ins)
    assert fit.status == "converged" and fit.pfile == fit.paths["pfile"] == str(out / "fit.peqdsk")
    r = PF.read_pfile(fit.pfile)
    assert r["order"] == ["ne", "te", "ni", "ti", "nb", "pb", "ptot", "nz1", "N Z A"]
    pr = fit.record["pfile"]
    assert pr["written"] and pr["sha256"] == d3d.kinetic_fit._sha256(fit.pfile) and pr["blocks"] == r["order"][:-1]
    assert pr["units"] == {k: r["blocks"][k]["units"] for k in pr["blocks"]} and pr["units"]["ptot"] == "KPa"
    assert pr["gfile"] == "fit.geqdsk" and pr["equilibrium"] == "the fit's (fit mesh)"
    assert pr["psi_n"]["n"] == 65 and pr["psi_n"]["solver_edge"] == 1.0 - 1e-4 and pr["psi_n"]["truncate_eq"]
    assert pr["factors"]["s_press"] == 1.05 and pr["factors"]["applied"].endswith("s_press applied to no block")
    assert pr["check"]["max_rel_diff"] <= d3d.kinetic_fit.PFILE_ASSEMBLY_CHECK
    sp = np.asarray(pr["species"]["rows"], float)
    assert np.array_equal(r["species"], sp) and np.array_equal(sp[:2], [[6, 6, 12], [1, 1, 2]]) and sp.shape == (3, 3)
    x = np.linspace(0.0, 1.0, 65)
    for b in r["blocks"].values():
        assert np.max(np.abs(b["psinorm"] - x)) <= PF.FORMAT_ROUNDING
    s = x * (1.0 - 1e-4)
    prof = fit.inputs["kinetics"].profiles_at(psi_n=s, rho=np.sqrt(s))
    for key, name, f in (("ne", "ne", 1e-20), ("te", "te", 1e-3), ("ni", "ni", 1e-20), ("nb", "n_fast", 1e-20),
                         ("nz1", "nimp", 1e-20)):
        assert np.max(np.abs(r["blocks"][key]["value"] - prof[name] * f)) <= PF.FORMAT_ROUNDING, key
    assert json.load(open(out / "record.json"))["pfile"]["sha256"] == pr["sha256"]
    off = d3d.fit_kinetic_slice(path, T, out_dir=str(tmp_path / "q"), write_pfile=False, **ins)
    assert off.pfile is None and not os.path.exists(tmp_path / "q" / "fit.peqdsk")
    assert off.record["pfile"]["written"] is False and off.record["pfile"]["reason"] == "write_pfile is False"
    with pytest.raises(d3d.KineticOverrideRefused, match="write_pfile: True or False"):
        d3d.fit_kinetic_slice(path, T, setup_only=True, write_pfile="yes", **ins)


# ------------------------------------------------------------------------------------------------ beam description
OMFIT = ["python", "-u", "/omfit/omfit.py"]


def nbi_window_description(path, tmax, power_scale=1.0):
    '''The description of :func:`nbi_description` on a time base 0 .. ``tmax`` s (as the beam module trims it)'''
    ti = np.linspace(0.0, tmax, int(round(tmax / 0.01)) + 1)
    with h5py.File(path, "w") as f:
        f["nbi/time"] = ti
        for i, (name, p, direction) in enumerate((("30L", 2e6, 1), ("21L_UP", 1e6, -1))):
            readers._unit(f, i, name, power_scale * p * np.ones(ti.size), 8.0e4 * np.ones(ti.size),
                          direction=direction)
            del f[f"nbi/unit/{i}/beam_current_fraction/data"]
            f[f"nbi/unit/{i}/beam_current_fraction/data"] = np.array([[5.0] * ti.size, [3.0] * ti.size,
                                                                     [2.0] * ti.size])
    return str(path)


class BeamHost(KfileHost):
    '''The fake login host of the k-file tests, plus the beam description: "OMFIT" (not run) writes the description
    of :func:`nbi_window_description` up to the command's trim_tmax into the run's directory, after checking that
    the uploaded script is the module's; ``beam_fail``: return code and standard error of a failed run instead (no
    file written).  ``beam_runs`` records the parsed OMFIT arguments.'''

    def __init__(self, mds, beam_fail=None, **kw):
        super().__init__(mds, **kw)
        self.beam_fail, self.beam_runs = beam_fail, []

    def __call__(self, argv, timeout, stdout=None):
        words = shlex.split(argv[-1])
        if words[:3] == ["bash", "-l", "-c"] and "oft_d3d_beam_description.py" in words[3]:
            n = len(self.calls) + 1
            self.calls.append(("beam", list(argv)))
            if n in self.timeout_at:
                raise subprocess.TimeoutExpired(argv, timeout)
            tok = shlex.split(words[3])
            rdir = tok[tok.index("cd") + 2]
            assert tok[tok.index("printf") + 2] == d3d.OMFIT_BEAM_SCRIPT
            i = tok.index("timeout")
            args = dict(a.split("=", 1) for a in tok[i + 6:i + 10])
            self.beam_runs.append(dict(args, timeout=tok[i + 1], launcher=tok[i + 2:i + 5], script=tok[i + 5]))
            if self.beam_fail is not None:
                return Proc(*self.beam_fail)
            os.makedirs(rdir, exist_ok=True)
            nbi_window_description(os.path.join(rdir, f"nbi_ods_{args['shot']}.h5"), float(args["trim_tmax"]))
            return Proc(0)
        return super().__call__(argv, timeout, stdout)


def beam_host(**kw):
    host = kinetic_host()
    return BeamHost(host.mds, **kw)


def beam_fetch(tmp_path, device, host, name="d.h5", **kw):
    kw.setdefault("make_beam_description", True)
    kw.setdefault("omfit_command", OMFIT)
    return fetch(tmp_path, device, name=name, host=host, **kw)


def test_beam_description_made_on_the_login_host(tmp_path, device):
    '''After the k-files: ONE remote run (the module's OMFIT script uploaded into a new directory of its own, OMFIT's
    environment and PYTHONPATH, the launcher under timeout with the trim window, its output tested), one copy back
    and the removal of the directory, each after the connection check; the description lands beside the discharge
    file, is recorded with its SHA-256, time range and trim window, and a second call runs nothing.'''
    fake = beam_host()
    path, rep = beam_fetch(tmp_path, device, fake, omfit_pythonpath=["/opt/omas", "/opt/more"])
    kinds = [k for k, _ in fake.calls]
    assert kinds[-6:] == ["check", "beam", "check", "cat", "check", "rm"] and kinds.count("beam") == 1
    assert rep["beam_description_route"] == "made" and rep["items"]["beam_description"]["status"] == "fetched"
    local = str(tmp_path / "beam_description.h5")
    assert d3d.beam_description_path(path) == local and os.path.isfile(local)
    argv = [a for k, a in fake.calls if k == "beam"][0]
    assert argv[:3] == ["ssh", "-S", "/sock"] and "BatchMode=yes" in argv and "ProxyCommand=false" in argv
    script = shlex.split(argv[-1])[3]
    rdir = rep["beam_description"]["remote_dir"]
    assert rdir.startswith(str(tmp_path / "scratch") + "/d3d_beams_5_")
    assert script.startswith(f"mkdir -p -- {rdir} && cd -- {rdir} && rm -f -- nbi_ods_5.h5 "
                             "omfit_beam_description.log && printf %s ")
    assert ("module purge >> omfit_beam_description.log 2>&1 ; module load omfit >> omfit_beam_description.log 2>&1"
            in script)
    assert "export PYTHONPATH=/opt/omas:/opt/more\"${PYTHONPATH:+:$PYTHONPATH}\"" in script
    assert (f"OPENBLAS_NUM_THREADS=1 timeout 900 python -u /omfit/omfit.py oft_d3d_beam_description.py shot=5 "
            f"{shlex.quote('output_path=' + repr(rdir))} trim_tmin=0.0 trim_tmax=6.0 >> omfit_beam_description.log "
            "2>&1 ; rc=$?") in script
    assert 'test "$rc" = 0 && test -s nbi_ods_5.h5 ||' in script and "tail -n 60" in script and "exit 3" in script
    run = fake.beam_runs[0]
    assert run["launcher"] == OMFIT and run["output_path"] == repr(rdir) and run["trim_tmax"] == "6.0"
    copy = [a for k, a in fake.calls if k == "cat"][-1]
    assert shlex.split(copy[-1]) == ["cat", "--", rdir + "/nbi_ods_5.h5"]
    assert not os.path.exists(rdir) and not os.path.exists(path + ".transfer")
    # the record
    st = d3d.read_shot_file(path)["meta"]["status"]["beam_description"]["RABBIT"]
    assert st["status"] == "fetched" and st["file"] == "beam_description.h5" and st["route"] == "made"
    assert st["sha256"] == kinetic_fit_module()._sha256(local) and st["time_range_s"] == [0.0, 6.0]
    assert st["trim_window_s"] == [0.0, 6.0] and st["units"] == ["30L", "21L_UP"]
    assert st["requested_times_s"] == [T]
    req = d3d.read_shot_file(path)["meta"]["requests"]
    last = req[sorted(req)[-1]]["request"]
    assert last["outcome"] == "done" and last["options"]["omfit_command"] == OMFIT
    assert last["options"]["trim_window_s"] == [0.0, 6.0] and last["commands"] == rep["beam_description"]["commands"]
    assert re.search(r"beam_description RABBIT: fetched \(file beam_description.h5 beside this file, time 0 \.\. 6 s",
                     d3d.describe_shot_file(path))
    cov = d3d.time_coverage(path, T)["beam_description"]["RABBIT"]
    assert cov["covered"] is True and cov["range_s"] == [0.0, 6.0]
    assert d3d.time_coverage(path, 6.5)["beam_description"]["RABBIT"]["covered"] is False
    assert rep["coverage"][T]["beam_description"]["RABBIT"]["covered"] is True
    # present and covering: nothing runs
    again = beam_host()
    rep2 = beam_fetch(tmp_path, device, again)[1]
    assert again.calls == [] and rep2["beam_description_route"] == "present"
    assert rep2["items"]["beam_description"]["status"] == "present"
    # nothing about it without the option, and the option's commands are absent from the k-file call sequence
    rep3 = beam_fetch(tmp_path, device, beam_host(), make_beam_description=False)[1]
    assert rep3["beam_description_route"] == "not made" and "beam_description" not in rep3["items"]


def kinetic_fit_module():
    from OpenFUSIONToolkit.machines.d3d import kinetic_fit
    return kinetic_fit


def test_beam_trim_window_rule(tmp_path, device):
    '''Start 0; end the latest time plus 0.5 s, never before the module's 6.0 s; a stated end wins unless it ends
    before the latest time'''
    assert d3d.beam_trim_window([2.495]) == (0.0, 6.0) and d3d.beam_trim_window() == (0.0, 6.0)
    assert d3d.beam_trim_window([2.5, 7.0]) == (0.0, 7.5)
    assert d3d.beam_trim_window([2.5], trim_tmax=8.0) == (0.0, 8.0)
    with pytest.raises(d3d.KineticOverrideRefused, match="beam_trim_tmax"):
        d3d.beam_trim_window([6.5], trim_tmax=6.0)
    fake = beam_host()
    rep = beam_fetch(tmp_path, device, fake, times=[6.81])[1]
    assert fake.beam_runs[0]["trim_tmax"] == repr(6.81 + 0.5) and rep["beam_description"]["options"][
        "trim_window_s"] == [0.0, 6.81 + 0.5]
    os.makedirs(tmp_path / "other")
    fake2 = beam_host()
    beam_fetch(tmp_path, device, fake2, name="other/e.h5", times=[T], beam_trim_tmax=9.0)
    assert fake2.beam_runs[0]["trim_tmax"] == "9.0" and os.path.isfile(tmp_path / "other" / "beam_description.h5")


def test_beam_description_not_covering_is_made_again(tmp_path, device):
    '''A recorded description that does not cover a requested time: reported and warned with
    remake_beam_description=False (nothing runs for it), made again with a covering window otherwise (replacing
    the file only once the new one is copied and read)'''
    path, _ = beam_fetch(tmp_path, device, beam_host())
    local = str(tmp_path / "beam_description.h5")
    sha0 = d3d.read_shot_file(path)["meta"]["status"]["beam_description"]["RABBIT"]["sha256"]
    fake = beam_host()
    with pytest.warns(UserWarning, match="not the slice time"):
        rep = beam_fetch(tmp_path, device, fake, times=[T, 6.4], remake_beam_description=False)[1]
    assert "beam" not in [k for k, _ in fake.calls] and rep["beam_description_route"] == "not covering"
    assert rep["items"]["beam_description"]["status"] == "does not cover"
    assert rep["items"]["beam_description"]["covers"] == {T: True, 6.4: False}
    fake = beam_host()
    rep = beam_fetch(tmp_path, device, fake, times=[T, 6.4])[1]
    assert [k for k, _ in fake.calls].count("beam") == 1 and fake.beam_runs[0]["trim_tmax"] == repr(6.4 + 0.5)
    assert rep["beam_description_route"] == "made" and "6.4" in rep["beam_description"]["reason"]
    st = d3d.read_shot_file(path)["meta"]["status"]["beam_description"]["RABBIT"]
    assert st["sha256"] != sha0 and st["sha256"] == kinetic_fit_module()._sha256(local)
    assert st["time_range_s"] == [0.0, pytest.approx(6.9)]
    assert d3d.beam_description_coverage(local, [6.4])["covers"] == {6.4: True}


def test_beam_description_refusals_before_any_command(tmp_path, device):
    '''No launcher, or a file beside the discharge file that the discharge file does not record: refused before any
    command; the file is left as it is'''
    fake = beam_host()
    with pytest.raises(d3d.KineticInputMissing, match="omfit_command"):
        beam_fetch(tmp_path, device, fake, omfit_command=None)
    assert fake.calls == [] and not os.path.exists(tmp_path / "d.h5")
    local = nbi_window_description(tmp_path / "beam_description.h5", 6.0)
    sha = kinetic_fit_module()._sha256(local)
    with pytest.raises(d3d.KineticInputMissing, match="does not record it"):
        beam_fetch(tmp_path, device, fake)
    assert fake.calls == [] and kinetic_fit_module()._sha256(local) == sha
    os.remove(local)
    with pytest.raises(ValueError, match="argument vector"):
        beam_fetch(tmp_path, device, fake, omfit_command="python omfit.py", dry_run=True)
    assert fake.calls == []


def test_beam_description_dry_run(tmp_path, device):
    '''dry_run lists the three beam commands (each after its connection check) and writes nothing'''
    fake = beam_host()
    rep = beam_fetch(tmp_path, device, fake, dry_run=True)[1]
    assert fake.calls == [] and not os.path.exists(tmp_path / "d.h5")
    assert not os.path.exists(tmp_path / "beam_description.h5")
    assert rep["items"]["beam_description"]["status"] == "would make" and len(rep["commands"]) == 2 + 4 + 6 + 6
    assert rep["commands"][-6:] == rep["beam_description"]["commands"]
    assert rep["beam_description"]["options"]["trim_window_s"] == [0.0, 6.0]


@pytest.mark.parametrize("how", ["failed", "timeout"])
def test_beam_description_failure(tmp_path, device, how):
    '''A run that fails (OMFIT's log tail in the message) or times out: BeamDescriptionError after recording it,
    nothing retried, nothing written beside the discharge file (an existing description kept), the run's directory
    kept and named; everything else stored'''
    tail = "Traceback (most recent call last):\n" + "x" * 1500 + "\nKeyError: 'trim_tmax'"
    kw = dict(beam_fail=(3, ("OMFIT gave no beam description nbi_ods_5.h5 (its exit code follows; 124: timed out "
                             "after 900 s); end of its log: 1\n" + tail).encode())) if how == "failed" else {}
    fake = beam_host(**kw)
    if how == "timeout":
        fetch(tmp_path, device, host=beam_host())       # everything else first: then check, tree_check, check, beam
        fake.timeout_at = {4}
    match = "KeyError: 'trim_tmax'" if how == "failed" else "timed out after 1500 s"
    with pytest.raises(d3d.BeamDescriptionError, match=match) as err:
        beam_fetch(tmp_path, device, fake)
    assert "kept on the login host" in str(err.value) and "nothing was retried" in str(err.value)
    if how == "failed":
        assert "Traceback" in str(err.value)                     # the log tail is not cut to 400 characters
    kinds = [k for k, _ in fake.calls]
    assert kinds.count("beam") == 1 and kinds[-1] == "beam" and "rm" not in kinds[kinds.index("beam"):]
    assert not os.path.exists(tmp_path / "beam_description.h5")
    data = d3d.read_shot_file(str(tmp_path / "d.h5"))
    st = data["meta"]["status"]["beam_description"]["RABBIT"]
    assert st["status"] == "failed" and match.split()[0] in st["reason"]
    assert data["meta"]["status"]["kfiles"][TREE]["status"] == "fetched"
    assert "beam_description" not in d3d.time_coverage(str(tmp_path / "d.h5"), T)


def test_failed_remake_keeps_the_description(tmp_path, device):
    path, _ = beam_fetch(tmp_path, device, beam_host())
    local = str(tmp_path / "beam_description.h5")
    sha = kinetic_fit_module()._sha256(local)
    with pytest.raises(d3d.BeamDescriptionError, match=f"{local} is unchanged"):
        beam_fetch(tmp_path, device, beam_host(beam_fail=(3, b"end of its log: 1")), refetch=True)
    assert kinetic_fit_module()._sha256(local) == sha


def test_fit_takes_the_case_beam_description(tmp_path, device):
    '''Given a case without beam_description=, the fit takes the case's file and records it (path, SHA-256, from the
    case, recorded by the fetch); an explicit path wins; a case without the file is refused, naming it'''
    case = d3d.kinetic_case(str(tmp_path / "cases"), 5)
    ins = inputs(tmp_path)
    explicit = ins.pop("beam_description")
    kw = dict(times=[T], efit_tree=TREE, beam_tree="NB", device=device, efit_support_dir="/s")
    d3d.fetch_kinetic(5, case.discharge_file, sfile.conn(tmp_path), execute=beam_host(), make_beam_description=False,
                      **kw)
    with pytest.raises(d3d.KineticInputMissing, match="the case's .*beam_description.h5 is absent"):
        d3d.fit_kinetic_slice(case, T, setup_only=True, **ins)
    d3d.fetch_kinetic(5, case.discharge_file, sfile.conn(tmp_path), execute=beam_host(), omfit_command=OMFIT, **kw)
    assert case.beam_description == str(tmp_path / "cases" / "5" / "beam_description.h5")
    assert os.path.isfile(case.beam_description)
    fit = d3d.fit_kinetic_slice(case, T, setup_only=True, **ins)
    r = fit.record["beam_description"]
    assert r["path"] == case.beam_description and r["from_case"] is True and r["recorded_by_fetch"] is True
    assert r["sha256"] == kinetic_fit_module()._sha256(case.beam_description)
    assert r["fetch_record"]["trim_window_s"] == [0.0, 6.0]
    assert fit.record["beams"]["beams"]["description"]["path"] == case.beam_description
    # the same inputs as with the explicit path to the same file
    same = d3d.fit_kinetic_slice(case.discharge_file, T, setup_only=True, beam_description=case.beam_description,
                                 **ins)
    assert same.record["beam_description"] == {"path": case.beam_description, "sha256": r["sha256"]}
    js = kinetic_fit_module().jsonable
    assert json.dumps(js(fit.record["beams"]), sort_keys=True) == json.dumps(js(same.record["beams"]), sort_keys=True)
    # an explicit path wins over the case's file
    other = d3d.fit_kinetic_slice(case, T, setup_only=True, beam_description=explicit, **ins)
    assert other.record["beam_description"] == {"path": os.path.abspath(explicit),
                                                "sha256": kinetic_fit_module()._sha256(explicit)}
