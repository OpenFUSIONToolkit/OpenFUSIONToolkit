#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d (device layer of kinetic reconstruction).  No network and no experimental data:
# synthetic machine descriptions and k-files written by the tests; fetch commands composed and run only with a fake
# executor (no host is contacted).  Expected values are computed by hand in the comments.
import json
import os
import re
import shlex
import subprocess
import sys

import numpy as np
import pytest

from d3d_testing import kfile_text, mhdin_text
from OpenFUSIONToolkit.machines import d3d

TWO_PI = 2.0 * np.pi
LOOPS = (["PSF1A", "LOOPB", "LOOPC"], [1.0, 1.5, 2.0], [0.5, 1.0, -0.5])
PROBES = (["PRB1", "PRB2"], [1.1, 2.2], [0.1, -0.2], [90.0, 30.0], [0.1, -0.05])
TURNS = [58.0] * 9 + [55.0] * 9
ECID = [1, 1, 2, 3, 4, 5, 6]
#: Coil turns of a solver mesh that has the description's turns
MESH_TURNS = dict(zip(d3d.F_COILS, TURNS))


@pytest.fixture
def device(tmp_path):
    p = tmp_path / "mhdin.dat"
    p.write_text(mhdin_text(LOOPS, PROBES, TURNS, ECID))
    return d3d.device_from_mhdin(str(p))


def _in1(**over):
    d = dict(ISHOT=[12345.0], ITIME=[2500.0], IAVEM=[10.0], SERROR=[0.03], VBIT=[10.0], PLASMA=[1.0e6], FWTCUR=[1.0],
             BITIP=[100.0], COILS=[0.0, 0.5, -0.25], FWTSI=[1.0, 1.0, 1.0], PSIBIT=[1e-4, 1e-4, 1e-4], SIREF=[0.2],
             FITSIREF=[False], KERSIL=[3.0], NSLREF=[1.0], IECURR=[1.0], EXPMP2=[0.1, -0.2], FWTMP2=[1.0, 0.0],
             BITMPI=[1e-4, 1e-3], BRSP=[58000.0] * 18 + [0.0, 0.0], FWTFC=[1.0] * 17 + [0.0], BITFC=[10.0] * 18,
             ECURRT=[2.0e3] * 6, FWTEC=[0.0] * 6, BITEC=[10.0] * 6, DFLUX=[1.5], FWTDLC=[1.0], SIGDLC=[0.1])
    d.update(over)
    return {k: v for k, v in d.items() if v is not None}


def _ins(**over):
    d = dict(TGAMMA=[0.1, 0.05, -0.05], SGAMMA=[0.01, 0.02, 0.01], FWTGAM=[1.0, 1.0, 0.0], RRRGAM=[1.8, 1.9, 2.0],
             ZZZGAM=[0.0, 0.01, 0.02], AA1GAM=[0.7, 0.71, 0.72], AA2GAM=[0.6, 0.61, 0.62], AA3GAM=[0.1, 0.11, 0.12],
             AA4GAM=[0.02, 0.03, 0.04], AA5GAM=[0.5, 0.5, 0.5], AA6GAM=[0.0, 0.0, 0.0], AA7GAM=[0.3, 0.3, 0.3])
    d.update(over)
    return {k: v for k, v in d.items() if v is not None}


def _kfile(tmp_path, in1=None, ins=None, name="kfile_test"):
    p = tmp_path / name
    p.write_text(kfile_text(in1 or _in1(), ins if ins is not None else _ins()))
    return str(p)


KW = dict(efit_constants=d3d.EFIT_DEFAULTS)


# ------------------------------------------------------------------------------------------------ naming rule
def test_module_source_carries_no_private_names():
    pkg = os.path.dirname(d3d.__file__)
    src = "".join(open(os.path.join(pkg, f)).read() for f in sorted(os.listdir(pkg)) if f.endswith(".py"))
    assert "def kfile_tables" in src and "def compose_fetch" in src
    assert not re.search(r"(^|[^0-9.])(1[4-9][0-9]{4}|20[0-9]{4})([^0-9]|$)", src)   # no discharge-like numbers
    assert not re.search(r"[A-Za-z0-9-]+\.(com|edu|gov|org|net)\b", src)              # no host names
    assert not re.search(r"\w@\w", src)                                              # no user@host
    # no private paths; the one exception is the facility's EFIT support directory, the k-file generation's default
    # (one module-level constant of kinetic_fit, on a line of its own)
    paths = [ln for ln in src.splitlines() if re.search(r"/(Users|home|mnt|fusion|cscratch)/", ln)]
    assert len(paths) <= 1
    if paths:
        assert re.fullmatch(r'EFIT_SUPPORT_DIR_DEFAULT = "/fusion/[A-Za-z0-9_./-]+"', paths[0])
        assert paths[0] in open(os.path.join(pkg, "kinetic_fit.py")).read().splitlines()
    assert not re.search(r"ZIPFIT0[0-9]", src)                                       # profile tree names are arguments
    # EFIT tree names (EFIT01, EFIT02, ...) are allowed: the EFIT run of the validated route is a stated default
    assert src.isascii()


def test_request_nodes_trees_are_arguments():
    with pytest.raises(ValueError, match="efit_tree"):
        d3d.request_nodes(efit_tree="")
    nodes = d3d.request_nodes(efit_tree="MYEFIT", profile_tree="MYPROF", transport_tree="MYTC", beam_tree="MYNB")
    spec = [(n.tree, n.expression) for ns in nodes.values() for n in ns]
    assert {t for t, _ in spec} == {"MYEFIT", "MYPROF", "MYTC", "MYNB"}
    assert ("MYEFIT", "\\MYEFIT::TOP.MEASUREMENTS.SILOPT") in spec
    # the reference flux is asked for where an EFIT run stores it: with the a-file results, on their time base ATIME
    assert ("MYEFIT", "\\MYEFIT::TOP.RESULTS.AEQDSK.PSIREF") in spec and ("MYEFIT", "\\MYEFIT::TOP.RESULTS.AEQDSK.ATIME") in spec
    assert ("MYEFIT", "\\MYEFIT::TOP.MEASUREMENTS.PSIREF") not in spec
    assert ("MYPROF", "\\TOP.PROFILES.EDENSFIT") in spec and ("MYTC", "\\MYTC::TOP.HCD:J_CD") in spec
    # the transport-code run: its points (TOP.<BRANCH>:<NODE>) and its own run nodes (TOP:<NODE>), all optional
    tcn = {n.path: (n.expression, n.required) for n in nodes["transport_code"]}
    assert tcn["transport_code/MYTC/NBI:ENBEAM"] == ("\\MYTC::TOP.NBI:ENBEAM", False)
    assert tcn["transport_code/MYTC/run/GOOD_TIMES"] == ("\\MYTC::TOP:GOOD_TIMES", False)
    assert tcn["transport_code/MYTC/EQU:T_E"] == ("\\MYTC::TOP.EQU:T_E", False)
    assert len(tcn) == len(d3d.TRANSPORT_CODE_POINTS) + len(d3d.TRANSPORT_CODE_THERMAL_POINTS) + \
        len(d3d.TRANSPORT_CODE_RUN_NODES) == 15 + 4 + 7
    assert ("MYNB", "\\MYNB::TOP.NB30L.PINJ_30L") in spec and ("MYNB", "\\MYNB::TOP.NB33R.GAS") in spec
    # beam power by its tag and by the source's node path; the stored scalar voltage of each source
    assert ("MYNB", "\\MYNB::PINJ_30L") in spec and ("MYNB", "\\MYNB::TOP.NB15R:NBVAC_SCALAR") in spec
    beams = {n.path: n.expression for n in nodes["beams"]}
    assert beams["beams/MYNB/21L/PINJ"] == "\\MYNB::PINJ_21L" and beams["beams/MYNB/21L/PINJ_PATH"] == \
        "\\MYNB::TOP.NB21L.PINJ_21L" and not any(n.required for n in nodes["beams"])
    # magnetics: MTIME and 6 groups of 5 EFIT nodes (MSE only on request), the run's BCENTR, RZERO, GTIME, PSIREF, ATIME, TAVEM
    # with the profile fits, the input points of the ion-temperature fit: values, their uncertainty, channel names
    assert len(spec) == 1 + 6 * 5 + 3 + 3 + 5 + 3 + 26 + len(d3d.BEAM_FIELDS) * 8 and len(d3d.BEAM_FIELDS) == 6
    assert [(n.path, n.expression, n.required) for n in nodes["profile_fit_points"]] == [
        ("profile_fit_points/MYPROF/ITEMPFIT/RAWDATA", "\\TOP.PROFILES.ITEMPFIT:RAWDATA", True),
        ("profile_fit_points/MYPROF/ITEMPFIT/ERROR", "error_of(\\TOP.PROFILES.ITEMPFIT:RAWDATA)", False),
        ("profile_fit_points/MYPROF/ITEMPFIT/CHORD", "\\TOP.PROFILES.ITEMPFIT:RAWDATA:CHORD", False)]
    assert "profile_fit_points" not in d3d.request_nodes(efit_tree="E")
    assert len(d3d.request_nodes(efit_tree="E", mse=True)["mse"]) == 5 + 9
    with pytest.raises(ValueError, match="control character"):
        d3d.request_nodes(efit_tree="E", extra=[("A\t", "x")])


def test_efit_defaults_are_efit_source_values():
    # EFIT: errsil = 0.03, nslref = 1 (set_defaults); sicont = tmu drslop / aaslop = 2e-7 * 0.003 / 0.6; ersil8 = 1e-3
    assert d3d.EFIT_DEFAULTS["ERRSIL"] == 0.03 and d3d.EFIT_DEFAULTS["NSLREF"] == 1
    assert d3d.EFIT_DEFAULTS["SICONT"] == pytest.approx(1.0e-9, rel=1e-15) and d3d.EFIT_DEFAULTS["ERSIL8"] == 1.0e-3


# ------------------------------------------------------------------------------------------------ namelists, device
def test_device_from_mhdin(tmp_path, device):
    assert device.labels("flux_loop") == LOOPS[0] and device.labels("bpol_probe") == PROBES[0]
    assert device.flux_loops["r"] == [1.0, 1.5, 2.0] and device.probes["length"] == [0.1, -0.05]
    assert device.probes["angle_deg"] == [90.0, 30.0] and device.f_coils["turns"] == TURNS
    assert device.labels("pf_current") == list(d3d.F_COILS) + list(d3d.E_COILS) and device.probe_n_avg == 25
    # the description written one key per line reads the same
    p = tmp_path / "mhdin_one.dat"
    p.write_text(mhdin_text(LOOPS, PROBES, TURNS, ECID, per_line=1))
    assert d3d.device_from_mhdin(str(p)).flux_loops == device.flux_loops
    # E-coil groups must be 1..n: ECURRT is indexed by group number
    p.write_text(mhdin_text(LOOPS, PROBES, TURNS, [1, 1, 3]))
    with pytest.raises(ValueError, match="ECID"):
        d3d.device_from_mhdin(str(p))
    p.write_text(mhdin_text(LOOPS, PROBES, TURNS, [1, 2], n_avg=None))
    dev = d3d.device_from_mhdin(str(p))
    assert dev.probe_n_avg is None and dev.labels("pf_current")[-2:] == ["ECOILA", "ECOILB"]


def test_namelist_reading_refusals(tmp_path, device):
    # an element assignment is read as Fortran reads it: a later whole assignment replaces it; an element of an
    # array never assigned whole leaves the other entries null (NaN), refused as a short or null array; a text
    # element the reader cannot apply is a subscripted key, refused
    p = tmp_path / "k_sub"
    p.write_text(kfile_text(_in1()).replace("&IN1\n", "&IN1\n  COILS(2) = 0.5\n"))
    st = d3d.kfile_tables(str(p), device, groups=["flux_loop"], **KW)
    ref = d3d.kfile_tables(_kfile(tmp_path, _in1()), device, groups=["flux_loop"], **KW)
    assert np.array_equal(st.tables["flux_loop"].measured, ref.tables["flux_loop"].measured)
    p.write_text(kfile_text(_in1(PSIBIT=None)).replace("&IN1\n", "&IN1\n  PSIBIT(2) = 0.0001\n"))
    with pytest.raises(ValueError, match="PSIBIT has 2 entries for 3"):
        d3d.kfile_tables(str(p), device, groups=["flux_loop"], **KW)
    p.write_text(kfile_text(_in1()).replace("&IN1\n", "&IN1\n  LABEL(2) = 'x'\n"))
    with pytest.raises(ValueError, match="subscripted"):
        d3d.kfile_tables(str(p), device, groups=["flux_loop"], **KW)
    # short digitizer-bit arrays are refused, not padded (3 loops, 2 entries; 2 probes, 1 entry)
    with pytest.raises(ValueError, match="PSIBIT has 2 entries for 3"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(PSIBIT=[1e-4, 1e-4])), device, groups=["flux_loop"], **KW)
    with pytest.raises(ValueError, match="BITMPI has 1 entries for 2"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(BITMPI=[1e-4])), device, groups=["bpol_probe"], **KW)
    # a null inside a bit array is refused
    p.write_text(kfile_text(_in1()).replace("PSIBIT = 0.0001, 0.0001, 0.0001", "PSIBIT = 0.0001, , 0.0001"))
    with pytest.raises(ValueError, match="PSIBIT has null"):
        d3d.kfile_tables(str(p), device, groups=["flux_loop"], **KW)
    # MSE arrays shorter than TGAMMA are refused (not truncated to the shortest)
    with pytest.raises(ValueError, match="ZZZGAM has 2 entries for 3"):
        d3d.kfile_tables(_kfile(tmp_path, ins=_ins(ZZZGAM=[0.0, 0.01])), device, groups=["mse"], er_corrected=True)
    # padding beyond the description with zeros is accepted; nonzero values there are refused
    st = d3d.kfile_tables(_kfile(tmp_path, _in1(COILS=[0.0, 0.5, -0.25, 0.0], FWTSI=[1.0] * 3 + [0.0],
                                               PSIBIT=[1e-4] * 3 + [0.0])), device, groups=["flux_loop"], **KW)
    assert st.tables["flux_loop"].measured.size == 3
    with pytest.raises(ValueError, match="beyond"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(COILS=[0.0, 0.5, -0.25, 0.3], FWTSI=[1.0] * 4)), device,
                         groups=["flux_loop"], **KW)


# ------------------------------------------------------------------------------------------------ flux loops
def test_flux_storage_absolute_and_relative(tmp_path, device):
    # relative (reference entry exactly 0, SIREF = 0.2, NSLREF = 1): absolute flux 2 pi (COILS + SIREF) [Wb]
    # = 2 pi [0.2, 0.7, -0.05] = [1.2566, 4.3982, -0.3142]
    rel = d3d.kfile_tables(_kfile(tmp_path), device, groups=["flux_loop"], **KW)
    t = rel.tables["flux_loop"]
    assert t.meta["coils_form"] == "relative" and t.meta["coils_form_rule"] == "reference_entry_zero"
    assert t.meta["flux_reference"] == "PSF1A" and t.meta["absolute_offset"] == pytest.approx(-TWO_PI * 0.2)
    c = d3d.to_constraints(rel)["constraints"]["flux_loop"]
    assert [x.val for x in c] == pytest.approx([1.2566370614359172, 4.398229715025710, -0.3141592653589793])
    g = d3d.to_measurement_set(rel).groups["flux_loop"]
    assert g.meta["flux_reference"] == "PSF1A" and g.meta["coils_form"] == "relative"
    assert g.measured == pytest.approx([0.0, -3.141592653589793, 1.5707963267948966])    # -2 pi COILS
    assert g.meta["absolute_offset"] == pytest.approx(-1.2566370614359172)               # -2 pi SIREF
    # absolute, stated by the caller, with SIREF = 0.30 != 0: no offset; 2 pi COILS = [1.885, 3.142, -1.571]
    kf = _kfile(tmp_path, _in1(COILS=[0.30, 0.50, -0.25], SIREF=[0.30]))
    und = d3d.kfile_tables(kf, device, groups=["flux_loop"], **KW)
    assert und.tables["flux_loop"].meta["coils_form"] == "undetermined"
    with pytest.raises(ValueError, match="storage form"):
        d3d.to_constraints(und)
    with pytest.raises(ValueError, match="storage form"):
        d3d.to_measurement_set(und)
    ab = d3d.kfile_tables(kf, device, groups=["flux_loop"], flux_storage="absolute", **KW)
    assert ab.tables["flux_loop"].meta["absolute_offset"] == 0.0
    c = d3d.to_constraints(ab)["constraints"]["flux_loop"]
    assert [x.val for x in c] == pytest.approx([1.8849555921538759, 3.141592653589793, -1.5707963267948966])
    g = d3d.to_measurement_set(ab).groups["flux_loop"]
    assert g.meta["absolute_offset"] == 0.0 and "flux_reference" not in g.meta
    # SIREF = 0 with a reference entry exactly 0: both forms agree, absolute, labeled as such
    z = d3d.kfile_tables(_kfile(tmp_path, _in1(SIREF=[0.0])), device, groups=["flux_loop"], **KW)
    assert z.tables["flux_loop"].meta["coils_form"] == "absolute"
    assert z.tables["flux_loop"].meta["coils_form_evidence"].startswith("SIREF = 0")
    # FITSIREF: the reference is EFIT's fitted value; refused as measured unless asked
    fs = d3d.kfile_tables(_kfile(tmp_path, _in1(FITSIREF=[True])), device, groups=["flux_loop"], **KW)
    assert fs.tables["flux_loop"].meta["reference_convention"] == "fitted"
    with pytest.raises(ValueError, match="fitted_reference"):
        d3d.to_constraints(fs)
    assert d3d.to_measurement_set(fs).groups["flux_loop"].meta["flux_offset"] == "fitted"


def test_reference_loop_settings_must_agree(tmp_path, device):
    with pytest.raises(ValueError, match="disagrees with NSLREF"):
        d3d.kfile_tables(_kfile(tmp_path), device, groups=["flux_loop"], flux_reference="LOOPB", **KW)
    with pytest.raises(ValueError, match="outside"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(NSLREF=[4.0])), device, groups=["flux_loop"], **KW)
    st = d3d.kfile_tables(_kfile(tmp_path, _in1(NSLREF=None)), device, groups=["flux_loop"],
                          flux_reference="PSF1A", **KW)
    assert st.tables["flux_loop"].meta["NSLREF_source"] == "caller (efit_constants)"


def test_kersil_rule_by_hand(tmp_path, device):
    # COILS = [0, 0.5, -0.25] relative to SIREF = 0.2; R = [1, 1.5, 2]; Ip = 1e6; VBIT PSIBIT = 1e-3
    # sigma_m = max(0.03 |COILS_m|, 1e-9 R_m Ip, 1e-3): loop 2 max(0.015, 1.5e-3, 1e-3) = 0.015,
    # loop 3 max(0.0075, 2e-3, 1e-3) = 0.0075; reference max(0.03 * 0.2, 1e-3, 1e-3) = 0.006  (all x 2 pi)
    t = d3d.kfile_tables(_kfile(tmp_path), device, groups=["flux_loop"], **KW).tables["flux_loop"]
    assert t.sigma == pytest.approx(TWO_PI * np.array([0.006, 0.015, 0.0075]), rel=1e-14)
    # named explicitly: IECURR = 1, FITSIREF false -> SIREF added to every loop, same numbers
    src = d3d.kfile_tables(_kfile(tmp_path), device, groups=["flux_loop"], sigma_model="efit_kersil",
                           kersil_reference="source", **KW).tables["flux_loop"]
    assert src.sigma == pytest.approx(TWO_PI * np.array([0.006, 0.015, 0.0075]), rel=1e-14)
    # IECURR = 0: EFIT does not add SIREF; psi_ref = COILS_ref = 0 -> reference sigma max(0, 1e-3, 1e-3) = 1e-3
    src0 = d3d.kfile_tables(_kfile(tmp_path, _in1(IECURR=[0.0])), device, groups=["flux_loop"],
                            sigma_model="efit_kersil", kersil_reference="source", **KW).tables["flux_loop"]
    assert src0.sigma[0] == pytest.approx(TWO_PI * 1e-3, rel=1e-14)
    # KERSIL = 2: the reference loop gets ERSIL8 = 1e-3
    k2 = d3d.kfile_tables(_kfile(tmp_path, _in1(KERSIL=[2.0])), device, groups=["flux_loop"], **KW)
    assert k2.tables["flux_loop"].sigma[0] == pytest.approx(TWO_PI * 1e-3, rel=1e-14)
    # absolute storage declared by the caller, COILS = [0.3, 0.5, -0.25], SIREF = 0.3.  Default ('source' reading):
    # EFIT still adds SIREF to every loop, psi = [0.6, 0.8, 0.05], psi_m - psi_ref = [0, 0.2, -0.55]:
    # loop 2 max(0.006, 1.5e-3, 1e-3) = 0.006, loop 3 max(0.0165, 2e-3, 1e-3) = 0.0165, reference 0.03 * 0.6 = 0.018
    ab_in1 = _in1(COILS=[0.3, 0.5, -0.25], SIREF=[0.3])
    ab = d3d.kfile_tables(_kfile(tmp_path, ab_in1), device, groups=["flux_loop"],
                          flux_storage="absolute", **KW).tables["flux_loop"]
    assert ab.sigma == pytest.approx(TWO_PI * np.array([0.018, 0.006, 0.0165]), rel=1e-14)
    # the 'siref' reading takes the stored values as the fluxes: same differences, reference 0.03 * 0.3 = 0.009
    ab = d3d.kfile_tables(_kfile(tmp_path, ab_in1), device, groups=["flux_loop"], flux_storage="absolute",
                          sigma_model="efit_kersil", kersil_reference="siref", **KW).tables["flux_loop"]
    assert ab.sigma == pytest.approx(TWO_PI * np.array([0.009, 0.006, 0.0165]), rel=1e-14)
    assert ab.meta["kersil"]["assumption"] is None


# ------------------------------------------------------------------------------------------------ coils
def test_coil_currents_per_turn_and_unfitted_coils(tmp_path, device):
    st = d3d.kfile_tables(_kfile(tmp_path), device, groups=["pf_current"])
    pf = st.tables["pf_current"]
    # BRSP 58000 ampere-turns on 58-turn coils = 1000 A; on 55-turn coils 1054.545... A; ECURRT 2000 A as written
    assert pf.measured[0] == pytest.approx(1000.0, rel=1e-15) and pf.measured[9] == pytest.approx(58000.0 / 55.0)
    assert pf.measured[18] == 2000.0
    # sigma = max(SERROR |I|, VBIT BITFC / turns) = max(30, 10 * 10 / 58) = 30 A
    assert pf.sigma[0] == pytest.approx(30.0, rel=1e-14)
    # F9B (EFIT weight 0) and the E-coils (IECURR = 1, held) stay valid with weight 1 (scored)
    roles = pf.meta["coil_roles"]
    assert roles["F1A"] == "fitted" and roles["F9B"] == "free" and roles["ECOILA"] == "held"
    assert pf.valid.all() and pf.weight[17] == 1.0
    idx = {c: i for i, c in enumerate(d3d.F_COILS + d3d.E_COILS)}
    out = d3d.to_constraints(st, idx, mesh_coil_turns=MESH_TURNS)
    use = {lab: c.use for lab, c in zip(out["labels"]["pf_current"], out["constraints"]["pf_current"])}
    assert use["F1A"] is True and use["F9B"] is False and use["ECOILA"] is False
    out = d3d.to_constraints(st, idx, fit_unfitted_coils=True, mesh_coil_turns=MESH_TURNS)
    assert all(c.use for c in out["constraints"]["pf_current"])
    dropped = d3d.kfile_tables(_kfile(tmp_path), device, groups=["pf_current"], unfitted_coils="drop")
    assert not dropped.tables["pf_current"].valid[17]
    g = d3d.to_measurement_set(st, mesh_coil_turns=MESH_TURNS).groups["pf_current"]
    assert g.geometry["coil_names"][17] == "F9B" and g.valid[17] and g.weight[17] == 1.0
    assert g.meta["coil_roles"]["F9B"] == "free"


def test_coil_turns_of_the_description_and_of_the_mesh(tmp_path, device):
    '''Coil currents are per turn of the description; a mesh whose coils carry other turns is refused unless the
    caller states the conversion, which gives ampere-turns per mesh turn; both converters run the check.'''
    st = d3d.kfile_tables(_kfile(tmp_path), device, groups=["pf_current", "ip"])
    assert st.tables["pf_current"].meta["device_turns"]["F1A"] == 58.0
    one = {c: {"nturns": 1.0} for c in d3d.F_COILS + d3d.E_COILS}          # a mesh file's coil dictionary
    idx = {c: i for i, c in enumerate(d3d.F_COILS + d3d.E_COILS)}
    for convert in (lambda **k: d3d.to_measurement_set(st, **k), lambda **k: d3d.to_constraints(st, idx, **k)):
        with pytest.raises(ValueError, match=r"pass mesh_coil_turns=.*load_gs_mesh"):
            convert()
        with pytest.raises(ValueError, match=r"differ for 18 F-coil\(s\): F1A \(58 vs 1\).*coil_turn_conversion="
                                             r"'per_mesh_turn'"):
            convert(mesh_coil_turns=one)
    # stated conversion: 1000 A per description turn x 58 turns = 58000 A per mesh turn; sigma 30 A x 58
    g = d3d.to_measurement_set(st, mesh_coil_turns=one, coil_turn_conversion="per_mesh_turn").groups["pf_current"]
    assert g.measured[0] == pytest.approx(58000.0, rel=1e-15) and g.sigma[0] == pytest.approx(30.0 * 58, rel=1e-14)
    assert g.measured[9] == pytest.approx(58000.0, rel=1e-15) and g.measured[18] == 2000.0      # E-coils as stored
    assert len(g.meta["coil_turns"]["differ"]) == 18 and g.meta["coil_turns"]["differ"]["F9B"]["ratio"] == 55.0
    c = d3d.to_constraints(st, idx, mesh_coil_turns=one, coil_turn_conversion="per_mesh_turn")
    assert c["constraints"]["pf_current"][0].val == pytest.approx(58000.0, rel=1e-15)
    assert c["record"]["coil_turns"]["conversion"] == "per_mesh_turn"
    # equal turns: nothing converted, nothing differs; without coil currents no mesh turns are needed
    same = d3d.to_measurement_set(st, mesh_coil_turns=MESH_TURNS).groups["pf_current"]
    assert np.array_equal(same.measured, st.tables["pf_current"].measured) and same.meta["coil_turns"]["differ"] == {}
    d3d.to_measurement_set(st, groups=["ip"])
    with pytest.raises(ValueError, match="conversion must be"):
        d3d.coil_turns_check(st, one, conversion="per_device_turn")


# ------------------------------------------------------------------------------------------------ MSE
def test_mse_er_rule(tmp_path, device):
    kf = _kfile(tmp_path)
    cor = d3d.kfile_tables(kf, device, groups=["mse"], er_corrected=True)
    with pytest.raises(ValueError, match="counted twice"):
        d3d.to_constraints(cor, mse_E_R=[1e3, 2e3, 0.0])
    m = d3d.to_constraints(cor)["constraints"]["mse"]
    assert [c.E_R for c in m] == [0.0, 0.0] and m[0].coefs[6] == 0.6      # A2 in IMAS slot 6
    unc = d3d.kfile_tables(kf, device, groups=["mse"], er_corrected=False)
    with pytest.raises(ValueError, match="supply mse_E_R"):
        d3d.to_constraints(unc)
    m = d3d.to_constraints(unc, mse_E_R=[1e3, 2e3, 0.0])["constraints"]["mse"]
    assert [c.E_R for c in m] == [1e3, 2e3]
    # a TGAMMA that differs from TGAMMAUNCOR on every active chord is corrected: stating otherwise is refused
    with pytest.raises(ValueError, match="er_corrected=False was stated"):
        d3d.kfile_tables(_kfile(tmp_path, ins=_ins(TGAMMAUNCOR=[0.11, 0.06, -0.05])), device, groups=["mse"],
                         er_corrected=False)
    g = d3d.to_measurement_set(cor).groups["mse"]
    assert g.meta["quantity"] == "tan_polarisation_angle" and g.meta["er_corrected"] is True
    assert g.geometry["coefficients"][0] == pytest.approx([0.7, 0, 0, 0.5, 0.02, 0.1, 0.6, 0.3, 0.0])
    assert list(g.valid) == [True, True, False]


# ------------------------------------------------------------------------------------------------ k-file models
def test_kfile_stored_sigma_and_vbit(tmp_path, device):
    kf = _kfile(tmp_path)
    stored = {"flux_loop": [1e-3, 0.0, 2e-3], "bpol_probe": [1e-3, 1e-3], "ip": [5e3], "pf_current": [580.0] * 24,
              "diamagnetic_flux": [2e-5], "mse": [0.02, 0.02, 0.02]}
    st = d3d.kfile_tables(kf, device, er_corrected=False, stored_sigma=stored)
    fl = st.tables["flux_loop"]
    assert st.meta["sigma_model"] == "efit_stored" and np.isnan(fl.sigma[1]) and not fl.valid[1]
    assert fl.sigma[0] == pytest.approx(TWO_PI * 1e-3) and st.tables["mse"].sigma[0] == 0.02
    assert st.tables["pf_current"].sigma[0] == pytest.approx(10.0)          # 580 ampere-turns / 58 turns
    vb = d3d.kfile_tables(kf, device, sigma_model="efit_vbit", groups=["flux_loop", "ip"])
    assert vb.tables["flux_loop"].sigma[0] == pytest.approx(TWO_PI * 10.0 * 1e-4)    # reference loop: VBIT bit
    assert vb.tables["ip"].sigma[0] == pytest.approx(0.03e6)                          # SERROR |PLASMA|


def test_kfile_refusals(tmp_path, device):
    kw = dict(KW, er_corrected=True)
    with pytest.raises(ValueError, match="SERROR"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(SERROR=None)), device, groups=["bpol_probe"], **kw)
    with pytest.raises(ValueError, match="VBIT"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(VBIT=None)), device, groups=["bpol_probe"], **kw)
    assert d3d.kfile_tables(_kfile(tmp_path, _in1(VBIT=None)), device, groups=["bpol_probe"], vbit=10.0,
                            **kw).meta["VBIT_source"] == "caller"
    with pytest.raises(ValueError, match="calibration-error"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(IMAGSIGMA=[1.0])), device, **kw)
    with pytest.raises(ValueError, match="KERSIL = 1"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(KERSIL=[1.0])), device, groups=["flux_loop"], **kw)
    with pytest.raises(ValueError, match="ERRSIL"):
        d3d.kfile_tables(_kfile(tmp_path), device, groups=["flux_loop"])
    with pytest.raises(ValueError, match="er_corrected"):
        d3d.kfile_tables(_kfile(tmp_path), device, groups=["mse"])
    with pytest.raises(ValueError, match="only some chords"):
        d3d.kfile_tables(_kfile(tmp_path, ins=_ins(TGAMMAUNCOR=[0.1, 0.06, -0.05])), device, groups=["mse"], **kw)
    with pytest.raises(ValueError, match="counted twice"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(KEECUR=[1.0])), device, groups=["mse"], **kw)
    with pytest.raises(ValueError, match="requested but absent"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(DFLUX=None)), device, groups=["diamagnetic_flux"], **kw)
    with pytest.raises(ValueError, match="digitizer-bit array BITMPI absent"):
        d3d.kfile_tables(_kfile(tmp_path, _in1(BITMPI=None)), device, groups=["bpol_probe"], **kw)


# ------------------------------------------------------------------------------------------------ directions
_MIRROR = ("PLASMA", "COILS", "SIREF", "EXPMP2", "BRSP", "ECURRT")
_NO_MSE = ["flux_loop", "bpol_probe", "ip", "diamagnetic_flux", "pf_current"]


def _mirrored_in1(**over):
    d = _in1(**over)
    return dict(d, **{k: [-float(v) for v in d[k]] for k in _MIRROR})


def test_reversed_current_constraints_are_the_mirror_image(tmp_path, device):
    '''A k-file with Ip < 0 and the file of the same discharge with Ip > 0 (every poloidal-field quantity negated,
    the toroidal field and the diamagnetic flux unchanged) give the same constraints bit for bit: |Ip|, and loops,
    probes and coils times sign(Ip).  The record holds the directions and the signed F0 = BTOR x RCENTR; without
    BTOR the current direction alone sets the maps.  MSE constraints of the reversed discharge are refused.'''
    idx = {c: i for i, c in enumerate(d3d.F_COILS + d3d.E_COILS)}
    bt = dict(BTOR=[-2.0], RCENTR=[1.6955])
    pos = d3d.kfile_tables(_kfile(tmp_path, _in1(**bt), {}, "kpos"), device, groups=_NO_MSE, **KW)
    neg = d3d.kfile_tables(_kfile(tmp_path, _mirrored_in1(**bt), {}, "kneg"), device, groups=_NO_MSE, **KW)
    assert pos.meta["F0"] == neg.meta["F0"] == -2.0 * 1.6955
    cp, cn = (d3d.to_constraints(x, idx, mesh_coil_turns=MESH_TURNS) for x in (pos, neg))
    for g in _NO_MSE:
        assert len(cp["constraints"][g]) == len(cn["constraints"][g]) > 0, g
        for a, b in zip(cp["constraints"][g], cn["constraints"][g]):
            assert (a.val, a.err, a.use) == (b.val, b.err, b.use), g
    assert cn["constraints"]["ip"][0].val == 1.0e6
    for g in ("flux_loop", "bpol_probe", "pf_current", "ip"):
        assert np.array_equal(neg.tables[g].measured, -pos.tables[g].measured) and np.any(pos.tables[g].measured)
    assert np.array_equal(neg.tables["diamagnetic_flux"].measured, pos.tables["diamagnetic_flux"].measured)
    rp, rn = cp["record"]["orientation"], cn["record"]["orientation"]
    assert rp["identity"] and rp["discharge"] == {"ip_sign": 1.0, "bt_sign": -1.0, "source": rp["discharge"]["source"]}
    assert (not rn["identity"]) and rn["discharge"]["ip_sign"] == -1.0 and rn["discharge"]["bt_sign"] == -1.0
    assert rn["F0"] == -2.0 * 1.6955
    # without BTOR: the same mirror from the current's sign, no field direction recorded
    nob = d3d.kfile_tables(_kfile(tmp_path, _mirrored_in1(), {}, "knob"), device, groups=_NO_MSE, **KW)
    cb = d3d.to_constraints(nob, idx, mesh_coil_turns=MESH_TURNS)
    assert [c.val for c in cb["constraints"]["flux_loop"]] == [c.val for c in cn["constraints"]["flux_loop"]]
    assert cb["record"]["orientation"]["discharge"]["bt_sign"] is None and cb["record"]["orientation"]["F0"] is None
    # with the MSE group
    two = d3d.kfile_tables(_kfile(tmp_path, _mirrored_in1(**bt), None, "kmse"), device, er_corrected=True, **KW)
    with pytest.raises(ValueError, match="MSE"):
        d3d.to_constraints(two, idx, mesh_coil_turns=MESH_TURNS)


def test_measurement_set_declares_the_discharge_directions_and_signed_f0(tmp_path, device):
    '''The set of a reversed-current, reversed-field file declares ip_sign = bt_sign = -1 and F0 = BTOR x RCENTR
    (signed); the fit reads the same directions and refuses an F0 of the other sign.  Values keep the file's
    signs.  A caller's f0 takes the place of the file's; without either, nothing is declared.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.forward import orientation_record
    st = d3d.kfile_tables(_kfile(tmp_path, _mirrored_in1(BTOR=[-2.0], RCENTR=[1.6955])), device, er_corrected=True,
                          **KW)
    ms = d3d.to_measurement_set(st, mesh_coil_turns=MESH_TURNS)
    assert ms.meta["discharge_orientation"] == {"ip_sign": -1.0, "bt_sign": -1.0}
    assert ms.meta["F0"] == -2.0 * 1.6955 and ms.groups["ip"].measured[0] == -1.0e6
    o, rec = orientation_record(ms, ms.meta["F0"])
    assert (o.sign_ip, o.sign_bt) == (-1.0, -1.0)
    with pytest.raises(ValueError, match="B_T sign"):
        orientation_record(ms, -ms.meta["F0"])
    ms3 = d3d.to_measurement_set(st, f0=3.0, mesh_coil_turns=MESH_TURNS)
    assert ms3.meta["discharge_orientation"]["bt_sign"] == 1.0
    plain = d3d.kfile_tables(_kfile(tmp_path, _in1(), None, "kplain"), device, er_corrected=True, **KW)
    assert d3d.discharge_orientation(plain) == (None, None)
    assert "discharge_orientation" not in d3d.to_measurement_set(plain, mesh_coil_turns=MESH_TURNS).meta
    o, f0 = d3d.discharge_orientation(plain, f0=-3.4)
    assert (o.sign_ip, o.sign_bt, f0) == (1.0, -1.0, -3.4)


# ------------------------------------------------------------------------------------------------ EFIT arrays
def _arrays():
    '''Stored EFIT arrays of one time, as a run writes them: each fit weight folded with the uncertainty,
    FWT = 1 / SIG on the fitted channels and 0 on the others'''
    return {"MTIME": [2500.0], "PSIREF": [0.2], "SILOPT": [0.0, 0.2, 0.3], "SIGSIL": [1e-3, 0.0, 1e-3],
            "FWTSI": [1e3, 0, 0], "CSILOP": [0.1, 0.2, 0.3], "SAISIL": [0, 0, 0], "EXPMPI": [0.1, 0.2],
            "SIGMPI": [1e-3, 1e-3], "FWTMP2": [1e3, 1e3], "CMPR2": [0.1, 0.2], "SAIMPI": [0, 0],
            "FCCURT": [5.8e4] * 18, "SIGFCC": [580.0] * 18, "FWTFC": [1.0 / 580.0] * 17 + [0.0],
            "CCBRSP": [5.8e4] * 18, "CHIFCC": [0.0] * 18, "ECCURT": [1.0] * 6, "SIGECC": [1.0] * 6,
            "FWTEC": [0.0] * 6, "CECURR": [1.0] * 6, "CHIECC": [0.0] * 6, "plasma": [1e6], "SIGPASMA": [3e3],
            "FWTPASMA": [1.0 / 3e3], "CPASMA": [1e6], "CHIPASMA": [0.0], "TANGAM": [0.1, 0.0], "SIGGAM": [0.01, 0.01],
            "FWTGAM": [100.0, 100.0], "CMGAM": [0.1, 0.0], "CHIGAM": [0, 0], "RRGAM": [1.8, 1.9], "ZZGAM": [0, 0],
            "A1GAM": [0.7, 0.7], "A2GAM": [0.6, 0.6], "A3GAM": [0.1, 0.1], "A4GAM": [0.0, 0.0]}


def test_e_coil_roles_alike_on_the_kfile_and_stored_array_routes(tmp_path, device):
    '''A k-file with IECURR = 1 holds its E-coils; the stored arrays of the same slice with e_coil_role="held" and
    the k-file's bit-rule uncertainty, max(0.03 x 2000, 10 x 10) = 100 A, give the same roles and the same E-coil
    values; the F-coil roles follow the fit weights on both routes.'''
    kt = d3d.kfile_tables(_kfile(tmp_path), device, er_corrected=True, **KW).tables["pf_current"]
    arr = {k: v for k, v in _arrays().items() if k != "SIGECC"}
    arr["ECCURT"] = [2.0e3] * 6
    at = d3d.efit_array_tables(arr, device, time_window=0.02, flux_storage="absolute", groups=["pf_current"],
                               e_coil_role="held", e_coil_sigma=100.0).tables["pf_current"]
    assert at.labels == kt.labels and at.meta["coil_roles"] == kt.meta["coil_roles"]
    assert all(kt.meta["coil_roles"][c] == "held" for c in d3d.E_COILS)
    assert at.meta["e_coil_role"]["role"] == kt.meta["e_coil_role"]["role"] == "held"
    e = [kt.labels.index(c) for c in d3d.E_COILS]
    for name in ("measured", "sigma", "weight", "valid"):
        assert np.array_equal(getattr(at, name)[e], getattr(kt, name)[e]), name
    assert np.allclose(at.measured[:18], kt.measured[:18], rtol=1e-15)                  # amperes per turn on both
    # the same with the uncertainty one per coil
    at2 = d3d.efit_array_tables(arr, device, time_window=0.02, flux_storage="absolute", groups=["pf_current"],
                                e_coil_role="held", e_coil_sigma=[100.0] * 6).tables["pf_current"]
    assert np.array_equal(at2.sigma, at.sigma, equal_nan=True)


def test_stated_e_coil_roles_score_free_and_fitted_coils(device):
    '''A "free" or "fitted" role needs an uncertainty and scores every E-coil (valid, weight 1); without one the call
    is refused; "held" without one holds the coils without scoring them.'''
    kw = dict(time_window=0.02, flux_storage="absolute", groups=["pf_current"])
    bare = {k: v for k, v in _arrays().items() if k != "SIGECC"}
    d = d3d.efit_array_tables(bare, device, e_coil_role="held", **kw).tables["pf_current"]
    e = [d.labels.index(c) for c in d3d.E_COILS]
    assert not d.valid[e].any() and d.meta["not_scored"] == ["F9B"] + list(d3d.E_COILS)   # F9B: unfitted, no SIGFCC
    for role in ("free", "fitted"):
        with pytest.raises(ValueError, match=f"e_coil_role='{role}': E-coils .* have no uncertainty"):
            d3d.efit_array_tables(bare, device, e_coil_role=role, **kw)
        t = d3d.efit_array_tables(bare, device, e_coil_role=role, e_coil_sigma=50.0, **kw).tables["pf_current"]
        assert t.valid[e].all() and np.all(t.weight[e] == 1.0) and np.all(t.sigma[e] == 50.0)
        assert all(t.meta["coil_roles"][c] == role for c in d3d.E_COILS) and t.meta["not_scored"] == ["F9B"]
        assert t.meta["e_coil_role"]["stated"] is True
        assert np.array_equal(t.sigma[:18], d.sigma[:18], equal_nan=True)            # F-coils unchanged
    # stored SIGECC is used before a stated value
    t = d3d.efit_array_tables(_arrays(), device, e_coil_role="free", e_coil_sigma=50.0, **kw).tables["pf_current"]
    assert np.all(t.sigma[e] == 1.0)
    h = d3d.efit_array_tables(bare, device, e_coil_role="held", **kw).tables["pf_current"]
    assert all(h.meta["coil_roles"][c] == "held" for c in d3d.E_COILS) and h.meta["e_coil_role"]["scored"] == []
    with pytest.raises(ValueError, match="e_coil_role must be None"):
        d3d.efit_array_tables(bare, device, e_coil_role="pinned", **kw)
    with pytest.raises(ValueError, match="e_coil_sigma must be one finite value"):
        d3d.efit_array_tables(bare, device, e_coil_role="free", e_coil_sigma=[1.0, 2.0], **kw)


def test_default_e_coil_role_is_fitted_or_refused_with_the_arguments_to_state(device):
    '''With no stated role every E-coil is "fitted" (d3d.E_COIL_ROLE_DEFAULT): the same table as a stated "fitted",
    recorded as not stated; with no uncertainty in the arrays the call is refused and the message names e_coil_sigma
    and e_coil_role="held" (no other role is taken, no uncertainty assumed); e_coil_sigma alone is accepted.'''
    assert d3d.E_COIL_ROLE_DEFAULT == "fitted" and d3d.E_COIL_ROLE_DEFAULT in d3d.E_COIL_ROLES
    kw = dict(time_window=0.02, flux_storage="absolute", groups=["pf_current"])
    t0 = d3d.efit_array_tables(_arrays(), device, **kw).tables["pf_current"]
    t1 = d3d.efit_array_tables(_arrays(), device, e_coil_role="fitted", **kw).tables["pf_current"]
    for name in ("labels", "measured", "sigma", "weight", "valid"):
        assert np.array_equal(np.asarray(getattr(t0, name)), np.asarray(getattr(t1, name))), name
    assert t0.meta["coil_roles"] == t1.meta["coil_roles"]
    assert all(t0.meta["coil_roles"][c] == "fitted" for c in d3d.E_COILS)
    assert t0.meta["e_coil_role"]["role"] == "fitted" and t0.meta["e_coil_role"]["stated"] is False
    assert t1.meta["e_coil_role"]["stated"] is True
    e = [t0.labels.index(c) for c in d3d.E_COILS]
    assert t0.valid[e].all() and np.all(t0.sigma[e] == 1.0)                          # the stored SIGECC
    bare = {k: v for k, v in _arrays().items() if k != "SIGECC"}
    with pytest.raises(ValueError) as exc:
        d3d.efit_array_tables(bare, device, **kw)
    msg = str(exc.value)
    assert "(the default role)" in msg and "e_coil_sigma" in msg and "e_coil_role='held'" in msg
    t2 = d3d.efit_array_tables(bare, device, e_coil_sigma=50.0, **kw).tables["pf_current"]
    assert np.all(t2.sigma[e] == 50.0) and t2.valid[e].all() and t2.meta["e_coil_role"]["stated"] is False


def test_efit_array_tables_read_folded_weights(device):
    '''The uncertainty is 1 / FWT with weight 1 (FWT = 0: not fitted); a stored SIG is only checked; the same
    tables without any stored SIG; SIG x FWT != 1 is refused; the convention is recorded in every table.'''
    kw = dict(time_window=0.02, flux_storage="absolute", er_corrected=True)
    st = d3d.efit_array_tables(_arrays(), device, **kw)
    for g, t in st.tables.items():
        assert t.meta["weight_convention"] == "folded" and t.meta["sigma_model_id"] == "efit_stored", g
    fl, pr, ip, mse = (st.tables[g] for g in ("flux_loop", "bpol_probe", "ip", "mse"))
    assert fl.sigma[0] == pytest.approx(TWO_PI * 1e-3, rel=1e-15) and list(fl.weight) == [1.0, 0.0, 0.0]
    assert pr.sigma == pytest.approx([1e-3, 1e-3], rel=1e-15) and ip.sigma[0] == pytest.approx(3e3, rel=1e-15)
    assert mse.sigma == pytest.approx([0.01, 0.01], rel=1e-15) and list(mse.weight) == [1.0, 1.0]
    ms = d3d.to_measurement_set(st, mesh_coil_turns=MESH_TURNS)
    assert ms.groups["mse"].sigma[0] == pytest.approx(0.01, rel=1e-15)   # not 0.01^2: the weight is not folded twice
    # the arrays without any stored uncertainty: the same uncertainties on every fitted channel
    bare = {k: v for k, v in _arrays().items() if not k.startswith("SIG")}
    sb = d3d.efit_array_tables(bare, device, e_coil_role="held", **kw)    # no E-coil uncertainty: held, not scored
    for g, t in st.tables.items():
        b = sb.tables[g]
        fitted = np.asarray(t.meta["efit_fit_weight"]) > 0
        assert np.array_equal(b.sigma[fitted], t.sigma[fitted]) and np.array_equal(b.valid[fitted], t.valid[fitted])
    # a coil EFIT did not fit is scored with its stored uncertainty, and has none without it
    assert st.tables["pf_current"].valid[17] and not sb.tables["pf_current"].valid[17]
    assert "SIGFCC" in sb.tables["pf_current"].meta["not_stored"]
    # weights that are not the inverse of the stored uncertainties: refused (here: input weights 0/1)
    unfolded = dict(_arrays(), FWTGAM=[1.0, 1.0])
    with pytest.raises(ValueError, match=r"group 'mse': stored uncertainty x fit weight is not 1 on 2 of 2 weighted"):
        d3d.efit_array_tables(unfolded, device, **kw)
    with pytest.raises(ValueError, match="group 'flux_loop'"):
        d3d.efit_array_tables(dict(_arrays(), SIGSIL=[1e-3 * (1 + 2e-6), 0.0, 1e-3]), device, **kw)
    d3d.efit_array_tables(dict(_arrays(), SIGSIL=[1e-3 * (1 + 5e-7), 0.0, 1e-3]), device, **kw)


def test_efit_array_tables(device):
    st = d3d.efit_array_tables(_arrays(), device, time_window=0.02, flux_storage="relative", flux_reference="PSF1A",
                               er_corrected=True)
    assert st.time == 2.5 and set(st.tables) == {"flux_loop", "bpol_probe", "pf_current", "ip", "mse"}
    fl = st.tables["flux_loop"]
    assert list(fl.valid) == [True, False, False] and fl.meta["absolute_offset"] == pytest.approx(-TWO_PI * 0.2)
    c = d3d.to_constraints(st, missing_coils="skip", mesh_coil_turns=MESH_TURNS)["constraints"]["flux_loop"]
    assert c[0].val == pytest.approx(TWO_PI * 0.2)                   # 2 pi (SILOPT + PSIREF) of the reference loop
    pf = st.tables["pf_current"]
    assert pf.measured[0] == pytest.approx(1000.0) and pf.sigma[0] == pytest.approx(10.0)   # / 58 turns
    assert pf.valid.all() and pf.weight[17] == 1.0 and pf.meta["coil_roles"]["F9B"] == "free"
    assert list(st.tables["mse"].valid) == [True, False]
    ab = d3d.efit_array_tables(_arrays(), device, time_window=0.02, flux_storage="absolute", groups=["flux_loop"])
    assert ab.tables["flux_loop"].meta["absolute_offset"] == 0.0
    # computed signals and chi-squared values are records only: when absent they are NaN and named, nothing else changes
    part = {k: v for k, v in _arrays().items() if k not in ("CSILOP", "SAISIL")}
    fl2 = d3d.efit_array_tables(part, device, time_window=0.02, flux_storage="absolute",
                                groups=["flux_loop"]).tables["flux_loop"]
    assert fl2.meta["not_stored"] == ["CSILOP", "SAISIL"] and np.isnan(fl2.meta["efit_chi2"]).all()
    for f in ("measured", "sigma", "weight", "valid"):
        assert np.array_equal(getattr(fl2, f), getattr(ab.tables["flux_loop"], f), equal_nan=True)
    assert ab.tables["flux_loop"].meta["not_stored"] == []
    with pytest.raises(ValueError, match="flux_storage"):
        d3d.efit_array_tables(_arrays(), device, time_window=0.02, flux_storage=None)
    with pytest.raises(ValueError, match="MTIME"):
        d3d.efit_array_tables({"SILOPT": [0.1]}, device, time_window=0.02, flux_storage="absolute")


def _loop_arrays(silopt, psiref, sig_ref):
    '''Stored arrays of the flux loops only, every loop fitted (FWT = 1 / SIG): reference loop PSF1A first.'''
    sig = [sig_ref, 1e-3, 1e-3]
    return {"MTIME": [2500.0], "PSIREF": [psiref], "SILOPT": list(silopt), "SIGSIL": sig,
            "FWTSI": [1.0 / s for s in sig]}


def test_flux_offset_fitted_states_the_prior_row(device):
    '''flux_offset="fitted" adds the offset model and its prior row (c0 = -absolute_offset = 2 pi PSIREF,
    s0 = the reference loop's uncertainty 2 pi x 4e-3) and nothing else; the default and an explicit "reference"
    give the tables of a call without the argument; the measurement set carries the prior row in its own units and
    no reference loop; the refusals.'''
    kw = dict(time_window=0.02, flux_storage="relative", flux_reference="PSF1A", groups=["flux_loop"])
    arr = _loop_arrays([0.0, 0.2, 0.3], 0.2, 4e-3)
    plain = d3d.efit_array_tables(arr, device, **kw).tables["flux_loop"]
    ref = d3d.efit_array_tables(arr, device, flux_offset="reference", **kw).tables["flux_loop"]
    fit = d3d.efit_array_tables(arr, device, flux_offset="fitted", **kw).tables["flux_loop"]
    assert set(ref.meta) == set(plain.meta) and not any(k.startswith("flux_offset") for k in plain.meta)
    for t in (ref, fit):
        for f in ("measured", "sigma", "weight", "valid"):
            assert np.array_equal(getattr(t, f), getattr(plain, f), equal_nan=True), f
        assert t.meta["absolute_offset"] == plain.meta["absolute_offset"] == pytest.approx(-TWO_PI * 0.2)
    assert fit.meta["flux_offset"] == "fitted" and fit.meta["flux_offset_reference"] == "PSF1A"
    assert fit.meta["flux_offset_prior"] == pytest.approx([TWO_PI * 0.2, TWO_PI * 4e-3], rel=1e-15)
    assert set(fit.meta) - set(plain.meta) == {"flux_offset", "flux_offset_reference", "flux_offset_prior",
                                               "flux_offset_rule"}
    g0 = d3d.to_measurement_set(d3d.efit_array_tables(arr, device, **kw)).groups["flux_loop"]
    g = d3d.to_measurement_set(d3d.efit_array_tables(arr, device, flux_offset="fitted", **kw)).groups["flux_loop"]
    assert g0.meta["flux_reference"] == "PSF1A" and "flux_offset" not in g0.meta
    assert "flux_reference" not in g.meta and g.meta["flux_offset"] == "fitted"
    assert g.meta["flux_offset_reference"] == "PSF1A" and g.meta["reference_convention"] == "measured"
    assert g.meta["flux_offset_prior"] == pytest.approx([-g.meta["absolute_offset"], g.sigma[0]], rel=1e-15)
    assert g.meta["flux_offset_prior"] == pytest.approx([TWO_PI * 0.2, TWO_PI * 4e-3], rel=1e-15)
    for f in ("measured", "sigma", "weight", "valid"):
        assert np.array_equal(getattr(g, f), getattr(g0, f), equal_nan=True), f
    with pytest.raises(ValueError, match="flux_offset must be one of"):
        d3d.efit_array_tables(arr, device, flux_offset="free", **kw)
    with pytest.raises(ValueError, match="flux_offset='fitted' needs flux_storage='relative'"):
        d3d.efit_array_tables(arr, device, time_window=0.02, flux_storage="absolute", groups=["flux_loop"],
                              flux_offset="fitted")
    with pytest.raises(ValueError, match="cannot fit"):
        d3d.to_constraints(d3d.efit_array_tables(arr, device, flux_offset="fitted", **kw))


def test_flux_offset_fitted_recovers_a_known_common_offset(device, monkeypatch):
    '''Loops measured relative to PSF1A, whose measured reference flux is 2 x its sigma off the true one: the
    fitted offset is the weighted mean of the loops' common offset and the prior row (closed form below): the true
    offset to 1/34 of the reference error here (the prior row has 1/34 of the total weight), with one extra datum and
    one extra parameter.  The reference model scores the loops relative to PSF1A and records no offset.'''
    import importlib
    from types import SimpleNamespace
    SC = importlib.import_module("OpenFUSIONToolkit.TokaMaker.kinetic.score")
    psi = np.array([0.50, 0.70, 0.80])                  # true absolute loop fluxes [Wb/rad, EFIT sign]
    s_ref, err = 4e-3, 8e-3                             # reference loop sigma and the error of the measured PSIREF
    arr = _loop_arrays(psi - psi[0], psi[0] + err, s_ref)
    model = -TWO_PI * psi                               # exact absolute model in the set's units (-2 pi x EFIT flux)

    def flux_loop(eq, geo, reference=None):
        return SimpleNamespace(value=model - (model[0] if reference is not None else 0.0), reason=[""] * 3)
    monkeypatch.setattr(SC._diag, "flux_loop", flux_loop)
    monkeypatch.setattr(SC, "resolve_orientation", lambda eq, ms, o=None: dict(sign_ip=1.0, sign_bt=1.0,
                                                                                  source="test"))
    kw = dict(time_window=0.02, flux_storage="relative", flux_reference="PSF1A", groups=["flux_loop"])
    ms = d3d.to_measurement_set(d3d.efit_array_tables(arr, device, flux_offset="fitted", **kw))
    tab = SC.score(0, ms, groups=["flux_loop"])
    c_true = TWO_PI * psi[0]                            # measured (relative) - absolute model, on every loop
    w = np.array([1.0 / s_ref ** 2, 1e6, 1e6]) / TWO_PI ** 2
    c0, w0 = TWO_PI * (psi[0] + err), 1.0 / (TWO_PI * s_ref) ** 2
    expect = (np.sum(w) * c_true + w0 * c0) / (np.sum(w) + w0)
    rec = SC.flux_offset_record(tab)
    assert rec["offset"] == pytest.approx(expect, rel=1e-12)
    assert rec["offset"] - c_true == pytest.approx(TWO_PI * err / 34.0, rel=1e-9)   # weights 1 : 16 : 16 + prior 1
    assert rec["prior"] == pytest.approx([c0, TWO_PI * s_ref], rel=1e-15)
    assert rec["n_extra_data"] == 1 and rec["n_extra_params"] == 1
    assert rec["prior_chi2"] == pytest.approx((33.0 / 34.0 * err / s_ref) ** 2, rel=1e-9)
    assert tab.chi2("flux_loop") == pytest.approx(33.0 / 34.0 ** 2 * (err / s_ref) ** 2, rel=1e-9)
    # the reference model: loops scored relative to PSF1A, no fitted offset
    ms0 = d3d.to_measurement_set(d3d.efit_array_tables(arr, device, **kw))
    tab0 = SC.score(0, ms0, groups=["flux_loop"])
    assert SC.flux_offset_record(tab0) is None
    assert tab0.chi2("flux_loop") == pytest.approx(0.0, abs=1e-12)    # relative data minus relative model: exact


# ------------------------------------------------------------------------------------------------ measurement set
def test_measurement_set_passes_the_fit_checks(tmp_path, device):
    from OpenFUSIONToolkit.TokaMaker.kinetic import measurements as M
    from OpenFUSIONToolkit.TokaMaker.kinetic.fit import FitSettings, fit_groups
    from OpenFUSIONToolkit.TokaMaker.kinetic.forward import orientation_record
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import MeasurementSet
    st = d3d.kfile_tables(_kfile(tmp_path), device, er_corrected=True, **KW)
    ms = d3d.to_measurement_set(st, mesh_coil_turns=MESH_TURNS)
    assert isinstance(ms, MeasurementSet) and ms.time == 2.5 and ms.time_window == pytest.approx(0.02)
    assert set(ms.groups) == {"flux_loop", "bpol_probe", "ip", "diamagnetic_flux", "pf_current", "mse"}
    # probe directions (cos AMP2, sin AMP2): 90 deg -> (0, 1); 30 deg -> (0.8660..., 0.5); lengths SMP2; NSMP2 25
    pr = ms.groups["bpol_probe"]
    assert pr.geometry["direction_r"] == pytest.approx([0.0, 0.8660254037844387], abs=1e-15)
    assert pr.geometry["direction_z"] == pytest.approx([1.0, 0.5])
    assert list(pr.geometry["length"]) == [0.1, -0.05] and pr.meta["probe_n_avg"] == 25
    assert list(pr.valid) == [True, False] and list(pr.weight) == [1.0, 0.0]
    # the IMAS probe angle of the fit's convention is -AMP2
    assert M.probe_direction(-np.deg2rad(30.0)) == pytest.approx((0.8660254037844387, 0.5))
    # the fit's own checks: frame record (Ip > 0, MSE orientation), fit groups (MSE declared corrected), file round trip
    _o, rec = orientation_record(ms, 1.7 * 2.0)
    assert rec["discharge"]["ip_sign"] == 1.0 and rec["identity"]
    use, _ = fit_groups(ms, FitSettings())
    assert "mse" in use and "flux_loop" in use
    back = M.from_dict(json.loads(json.dumps(M.to_dict(ms))))
    for g in ms.groups:
        assert np.array_equal(back.groups[g].measured, ms.groups[g].measured, equal_nan=True)
        assert np.array_equal(back.groups[g].sigma, ms.groups[g].sigma, equal_nan=True)
        assert back.groups[g].labels == ms.groups[g].labels
    assert back.groups["flux_loop"].meta["absolute_offset"] == ms.groups["flux_loop"].meta["absolute_offset"]
    # weights folded into sigma: a loop with FWTSI = 0.5 has sigma / 0.5 and weight 1
    st2 = d3d.kfile_tables(_kfile(tmp_path, _in1(FWTSI=[1.0, 0.5, 1.0])), device, groups=["flux_loop"], **KW)
    g = d3d.to_measurement_set(st2).groups["flux_loop"]
    assert g.sigma[1] == pytest.approx(TWO_PI * 0.015 / 0.5) and g.weight[1] == 1.0
    # finite-length probes need a stated averaging count
    p = tmp_path / "mhdin_no_navg.dat"
    p.write_text(mhdin_text(LOOPS, PROBES, TURNS, ECID, n_avg=None))
    st3 = d3d.kfile_tables(_kfile(tmp_path), d3d.device_from_mhdin(str(p)), groups=["bpol_probe"])
    with pytest.raises(ValueError, match="probe_n_avg"):
        d3d.to_measurement_set(st3)
    assert d3d.to_measurement_set(st3, point_probes=True).groups["bpol_probe"].meta["probe_model"] == "point"


# ------------------------------------------------------------------------------------------------ fetch and cache
FETCH = dict(host="userhost", scratch_dir="/scratch/me/pull", server="dataserver", setup=[["module", "load", "x"]],
             control_path="/my sock/cm")
CHECK = ["ssh", "-S", "/my sock/cm", "-O", "check", "--", "userhost"]
OPTS = ["ssh", "-S", "/my sock/cm", "-o", "ControlMaster=no", "-o", "ProxyCommand=false", "-o",
        "CanonicalizeHostname=no", "-o", "BatchMode=yes", "--", "userhost"]


def _no_process(monkeypatch):
    def refuse(*a, **k):
        raise AssertionError("a test tried to start a process")
    monkeypatch.setattr(subprocess, "run", refuse)
    monkeypatch.setattr(subprocess, "Popen", refuse)


def test_compose_fetch_argument_vectors(tmp_path, monkeypatch):
    _no_process(monkeypatch)
    spec = [(n.tree, n.expression) for n in d3d.request_nodes(efit_tree="MYEFIT")["magnetics"]]
    plan = d3d.compose_fetch(12345, spec, local_dir=str(tmp_path), **FETCH)
    remote = plan.remote_file
    assert re.fullmatch(r"/scratch/me/pull/d3d_12345_[0-9a-f]{16}\.npz", remote)
    assert plan.result == os.path.join(str(tmp_path), os.path.basename(remote))
    assert d3d.compose_fetch(12345, spec[:-1], local_dir=str(tmp_path), **FETCH).remote_file != remote
    assert [s[0] for s in plan.steps] == ["check_master", "pull", "check_master", "fetch_result"]
    pull = plan.steps[1][1]
    assert pull[:-1] == OPTS and len(pull) == len(OPTS) + 1
    outer = shlex.split(pull[-1])
    assert outer[:3] == ["bash", "-l", "-c"] and len(outer) == 4
    words = shlex.split(outer[3])
    assert words[:4] == ["mkdir", "-p", "--", "/scratch/me/pull"] and words[4:8] == ["&&", "module", "load", "x"]
    assert words[8:11] == ["&&", "python3", "-c"] and words[12:] == ["dataserver", json.dumps(spec), remote, "12345"]
    # one copy back that also removes the remote file
    assert plan.steps[3] == ("fetch_result", OPTS + [f"cat -- {remote} && rm -f -- {remote}"], 900, plan.result)
    compile(words[11], "<remote pull>", "exec")                     # the remote script compiles (never run here)


def test_compose_fetch_existing_connection_only(tmp_path, monkeypatch):
    _no_process(monkeypatch)
    spec = [("T", "\\T::TOP.MEASUREMENTS.SILOPT")]
    plan = d3d.compose_fetch(7, spec, local_dir=str(tmp_path), **FETCH)
    assert plan.mode == "existing connection only"
    # the control socket is checked before every remote command; no remote command can open a connection
    for i, (name, argv, _, _) in enumerate(plan.steps):
        assert (argv == CHECK) if i % 2 == 0 else (argv[:-1] == OPTS), name
    plain = dict(FETCH, control_path=None)
    with pytest.raises(ValueError, match="no control_path: the fetch uses only an ssh connection you opened"):
        d3d.compose_fetch(7, spec, local_dir=str(tmp_path), **plain)
    # the opt-out is explicit and named; it takes no control socket
    new = d3d.compose_fetch(7, spec, local_dir=str(tmp_path), allow_new_login=True, **plain)
    assert [s[0] for s in new.steps] == ["pull", "fetch_result"] and new.mode.startswith("may open new connections")
    assert all(s[1][:5] == ["ssh", "-o", "BatchMode=yes", "--", "userhost"] for s in new.steps)
    with pytest.raises(ValueError, match="not used with allow_new_login"):
        d3d.compose_fetch(7, spec, local_dir=str(tmp_path), allow_new_login=True, **FETCH)
    with pytest.raises(ValueError, match="no control_path"):
        d3d.Connection(host="h", server="s", scratch_dir="/x")


def test_compose_fetch_hostile_inputs(tmp_path, monkeypatch):
    _no_process(monkeypatch)
    spec = [("T'; rm -rf ~ ;'", "\\T::TOP.A \"quoted\" ; x")]
    hostile = dict(scratch_dir="/scr atch/it's; here/-dir", server="srv; touch x", setup=[["-n", "a b", "'c'"]],
                   control_path="/s")
    plan = d3d.compose_fetch(1, spec, host="h", local_dir=str(tmp_path), **hostile)
    words = shlex.split(shlex.split(plan.steps[1][1][-1])[3])
    # every user string comes back as exactly one word
    assert words[3] == "/scr atch/it's; here/-dir" and words[5:8] == ["-n", "a b", "'c'"]
    assert words[12] == "srv; touch x" and json.loads(words[13]) == [list(s) for s in spec]
    assert shlex.split(plan.steps[3][1][-1]) == ["cat", "--", plan.remote_file, "&&", "rm", "-f", "--",
                                                 plan.remote_file]
    assert plan.remote_file.startswith("/scr atch/it's; here/-dir/")
    for bad, match in ((dict(host="-oProxyCommand=x"), "host"), (dict(host="a b"), "host"),
                       (dict(scratch_dir="scratch"), "absolute"), (dict(scratch_dir="/a/../b"), "absolute"),
                       (dict(server="a\nb"), "control character"), (dict(setup="module load x"), "setup"),
                       (dict(server=""), "server is required"), (dict(control_path="a\nb"), "control character")):
        with pytest.raises(ValueError, match=match):
            d3d.compose_fetch(1, spec, local_dir=str(tmp_path), **dict(dict(FETCH, host="h"), **bad))


def _pulled_file(path):
    np.savez(path, nodes=np.array(["T\tx", "T\ty"]), errors='{"1": "TreeNNF: no node"}', n0_data=np.arange(3.0),
             n0_dim0=np.arange(3.0), n0_units=np.array("V"), n0_dim0_units=np.array("s"))


def test_run_fetch_stops_at_first_failure(tmp_path, monkeypatch):
    _no_process(monkeypatch)
    spec = [("T", "\\T::TOP.MEASUREMENTS.SILOPT")]
    mux = d3d.compose_fetch(7, spec, local_dir=str(tmp_path), **FETCH)
    calls = []

    def fake(fail_at):
        def run(argv, timeout, stdout=None):
            calls.append(argv)
            if len(calls) == fail_at:
                return 255
            if stdout is not None:
                with open(stdout, "wb") as fh:
                    _pulled_file(fh)
            return 0
        return run

    with pytest.raises(d3d.FetchError, match="connection you opened is not open.*open it first.*no new connection"):
        d3d.run_fetch(mux, fake(1))
    assert len(calls) == 1
    calls.clear()
    with pytest.raises(d3d.FetchError, match="step 'pull' failed.*nothing retried"):
        d3d.run_fetch(mux, fake(2))
    assert len(calls) == 2
    calls.clear()
    with pytest.raises(d3d.FetchError, match="may remain: remove it yourself"):
        d3d.run_fetch(mux, fake(4))
    assert len(calls) == 4 and calls[-1][-1].startswith("cat ")
    with pytest.raises(ValueError, match="execute="):
        d3d.run_fetch(mux, None)
    calls.clear()
    path = d3d.run_fetch(mux, fake(0))
    assert len(calls) == 4 and calls[-1][-1].startswith("cat ") and " && rm -f -- " in calls[-1][-1]
    pulled = d3d.load_pull(path)
    assert pulled[("T", "x")]["units"] == "V" and pulled[("T", "x")]["dim0_units"] == "s"
    assert "error" in pulled[("T", "y")]


def test_run_command_takes_argument_vectors(tmp_path):
    out = tmp_path / "out.txt"
    res = d3d.run_command([sys.executable, "-c", "import sys; print(sys.argv[1])", "a b; c"], timeout=60,
                          stdout=str(out))
    assert res.returncode == 0 and out.read_text() == "a b; c\n"


# ------------------------------------------------------------------------------------------------ transport code
TC_PROFILES = ("EQU:PRESS_BEAM", "NBI:ENBEAM", "NBI:J_NBCD", "HCD:J_CD", "EQU:POL_FLUX", "EQU:ENN_D")
#: The run's own thermal profiles of the tests on rho 0..1 (11 points), at the first stored time (n_e /m^3, T keV)
_TC_RHO = np.linspace(0.0, 1.0, 11)
TC_THERMAL = {"EQU:DENS_E": 4e19 * (1.0 - 0.6 * _TC_RHO ** 2), "EQU:T_E": 3.0 * (1.0 - 0.9 * _TC_RHO ** 2),
              "EQU:T_I": 2.5 * (1.0 - 0.9 * _TC_RHO ** 2), "EQU:Z_EFF": 2.0 + 0.0 * _TC_RHO}


def _tc_pulled(times, time_units="ms", units=None, tree="TC", stored_rho=False, ip=1.0, bt=-1.0, co=1.0,
               failed=(), extra_times=(), thermal=False):
    '''A stored transport-code run as the pull returns it: profiles (rho, time) on 11 points of rho 0..1 with the
    time on the last axis; per stored time the scalars; the run nodes TIME (``times`` plus ``extra_times``, attempted
    times that failed), SUCCESS (0 at those and at the times in ``failed``) and GOOD_TIMES (``times`` minus
    ``failed``).  The run's own signs are ``ip`` / ``bt``; its currents are stored in the lab frame: the beam-driven
    current of a co-injected run (``co`` = +1) has the sign of ``ip``, of a counter-injected one (``co`` = -1) the
    opposite.  psi_N(rho) = rho^2.  ``thermal``: also the run's own thermal profiles (:data:`TC_THERMAL`: n_e in /m^3,
    T_e and T_i in keV, Z_eff without units).'''
    rho = np.linspace(0.0, 1.0, 11)
    nt = len(times)
    prof = np.outer(1.0 - rho ** 2, 1.0 + 0.1 * np.arange(nt))          # (rho, time): time on the last axis
    u = dict({"EQU:PRESS_BEAM": "Pa", "NBI:ENBEAM": "/m^3", "HCD:J_CD": "A/m^2", "NBI:J_NBCD": "A/m^2",
              "EQU:POL_FLUX": "V-s/radian", "EQU:ENN_D": "/m^3", "EQU:RMAJ0": "m", "EQU:IPSIGN": "",
              "EQU:BTSIGN": "", "NBI:PINJ": "W", "NBI:PNB_INJ": "W", "NBI:PNB_ABS": "W", "HCD:PFLOSS": "W",
              "NBI:I_NBCD": "A", "HCD:I_EC": "A"}, **(units or {}))
    one = np.ones(nt)
    data = {"EQU:PRESS_BEAM": 1e4 * prof, "NBI:ENBEAM": 2e18 * prof, "HCD:J_CD": ip * co * 1e5 * prof,
            "NBI:J_NBCD": ip * co * 5e4 * prof, "EQU:POL_FLUX": -0.3 * ip * np.outer(rho ** 2, one) + 0.1,
            "EQU:ENN_D": 1e16 * np.outer(rho ** 4, one), "EQU:RMAJ0": 1.7 * one, "EQU:IPSIGN": ip * one,
            "EQU:BTSIGN": bt * one, "NBI:PINJ": 3.0e6 * one, "NBI:PNB_INJ": 2.9e6 * one, "NBI:PNB_ABS": 2.5e6 * one,
            "HCD:PFLOSS": 4.0e5 * one, "NBI:I_NBCD": ip * co * 1.2e5 * one, "HCD:I_EC": 0.0 * one}
    if thermal:
        u = dict({"EQU:DENS_E": "/m^3", "EQU:T_E": "keV", "EQU:T_I": "keV", "EQU:Z_EFF": ""}, **u)
        data.update({p: np.outer(f, 1.0 + 0.1 * np.arange(nt)) for p, f in TC_THERMAL.items()})
    out = {(tree, f"\\{tree}::TOP.{p}"): {"data": d, "dim0": np.asarray(times, float), "units": u[p],
                                          "dim0_units": time_units} for p, d in data.items()}
    if stored_rho:          # the profiles' own radial grid, as the server returns it (dim1, label 'rho')
        for p in TC_PROFILES + (tuple(TC_THERMAL) if thermal else ()):
            out[(tree, f"\\{tree}::TOP.{p}")].update(dim1=rho.copy(), dim1_units="rho")
    tall = np.array(sorted(list(times) + list(extra_times)), float)
    ok = np.array([float(x in times and x not in failed) for x in tall])
    good = np.array([x for x in times if x not in failed], float)
    for n, d, un in (("TIME", tall, time_units), ("SUCCESS", ok, ""), ("GOOD_TIMES", good, time_units),
                     ("TREE", "TC02", ""), ("EFITID", "EFIT02", ""), ("RUN_DATE", "01-Jan-2000", ""),
                     ("TREE_VERSION", "1.0", "")):
        out[(tree, f"\\{tree}::TOP:{n}")] = {"data": d, "units": un}
    return out, rho


#: The transport-code options of the tests: the anchor's psi_N(rho) is the run's own (rho^2)
TC_OPTS = dict(max_offset_s=0.010, driven_current="NBI:J_NBCD", ip_sign=1.0, bt_sign=-1.0,
               psi_n_of_rho=lambda r: np.asarray(r) ** 2, max_psi_n_diff=0.02)


def test_transport_code_time_rule():
    '''The nearest good stored time within the offset, a tie to the earlier time; a failed time (SUCCESS 0) or a
    time not in GOOD_TIMES is never chosen; nothing within the offset is refused; never interpolated.'''
    pulled, _ = _tc_pulled([2480.0, 2500.0, 2520.0, 2600.0], extra_times=[2460.0])
    k, rec = d3d.transport_code_time(pulled, "TC", 2.504, 0.010)
    assert k == 1 and rec["stored_time_s"] == pytest.approx(2.50) and rec["offset_s"] == pytest.approx(-0.004)
    assert rec["neighbors_s"] == [pytest.approx(2.48), pytest.approx(2.52)] and rec["tie"] is False
    k, rec = d3d.transport_code_time(pulled, "TC", 2.51, 0.010)          # 10 ms from 2500 and from 2520: the earlier
    assert k == 1 and rec["tie"] is True and "tie to the earlier" in rec["rule"]
    assert d3d.transport_code_time(pulled, "TC", 2.517, 0.010)[0] == 2
    with pytest.raises(d3d.TransportCodeNotCovered, match=r"within 0.01 s \(nearest: 2520 ms, 2600 ms\)"):
        d3d.transport_code_time(pulled, "TC", 2.56, 0.010)
    with pytest.raises(d3d.TransportCodeNotCovered):
        d3d.transport_code_time(pulled, "TC", 2.455, 0.010)              # attempted at 2460, failed: not a good time
    # a stored time whose SUCCESS flag is 0 (and so not in GOOD_TIMES) is never chosen
    failed, _ = _tc_pulled([2480.0, 2500.0, 2520.0], failed=[2500.0])
    with pytest.raises(d3d.TransportCodeNotCovered):                       # 2500 failed; 2480 / 2520 too far
        d3d.transport_code_time(failed, "TC", 2.500, 0.010, times=[2.48, 2.50, 2.52])
    assert d3d.transport_code_time(failed, "TC", 2.512, 0.010, times=[2.48, 2.50, 2.52])[0] == 2
    no_run = {k: v for k, v in pulled.items() if not k[1].endswith(":SUCCESS")}
    with pytest.raises(ValueError, match="SUCCESS not in the pulled data"):
        d3d.transport_code_time(no_run, "TC", 2.50, 0.010)
    bad_unit = {k: (dict(v, units="") if k[1].endswith(":GOOD_TIMES") else v) for k, v in pulled.items()}
    with pytest.raises(d3d.TransportCodeRefused, match="GOOD_TIMES: time units"):
        d3d.transport_code_time(bad_unit, "TC", 2.50, 0.010)


def test_transport_code_route():
    '''Stored values at the chosen stored time (never between two); units converted; the beam-driven or the total
    driven current; refusals: unknown units, no time unit, a missing point, a grid not exactly 0..1, a negative
    pressure or density.'''
    pulled, rho = _tc_pulled([2480.0, 2500.0, 2520.0])
    # 2510 ms: 2500 and 2520 are both 10 ms away, the earlier is taken: profile factor 1.1, not interpolated
    sp, rec = d3d.transport_code_sources(pulled, "TC", 2.51, rho=rho, **TC_OPTS)
    assert sp.coordinate == "rho_tor_norm" and sp.r0_cd == pytest.approx(1.7)
    assert np.allclose(sp.jtor_r0_cd, 5e4 * (1 - rho ** 2) * 1.1) and np.allclose(sp.p_fast, 1e4 * (1 - rho ** 2) * 1.1)
    assert rec["time"]["stored_time_s"] == pytest.approx(2.50)
    assert rec["driven_current"] == "NBI:J_NBCD x IPSIGN, taken as <J_phi R0/R>"
    assert np.allclose(rec["n_fast"]["values"], 2e18 * (1 - rho ** 2) * 1.1) and rec["n_fast_point"] == "NBI:ENBEAM"
    assert rec["run"] == {"TREE": "TC02", "EFITID": "EFIT02", "RUN_DATE": "01-Jan-2000", "TREE_VERSION": "1.0"}
    assert rec["run_date_rule"] == "the node as stored (one value)"
    # RUN_DATE with one value per time of the run (as stored: the text of a list, on the run's TIME): the value at
    # the stored time only; a list without a time dimension is not matched
    k = ("TC", "\\TC::TOP:RUN_DATE")
    dates = [f"Mon Jan  1 00:00:{s:02d} 2000  " for s in range(3)]
    per_time = {**pulled, k: {"data": str(dates), "units": "", "dim0": np.array([2480.0, 2500.0, 2520.0]),
                              "dim0_units": "ms"}}
    _, r = d3d.transport_code_sources(per_time, "TC", 2.51, rho=rho, **TC_OPTS)
    assert r["run"]["RUN_DATE"] == "Mon Jan  1 00:00:01 2000" and r["run_date_rule"].startswith("the value at the "
                                                                                                 "stored time 2.5 s")
    _, r = d3d.transport_code_sources({**pulled, k: {"data": np.array(dates), "units": ""}}, "TC", 2.51, rho=rho,
                                      **TC_OPTS)
    assert r["run"]["RUN_DATE"] is None and r["run_date_rule"].startswith("not determined: 3 values")
    assert rec["recorded"]["NBI:PNB_INJ"] == 2.9e6 and rec["recorded_missing"] == []
    assert rec["ec_current_not_taken"] == {"I_EC_A": 0.0, "nonzero": False, "taken": False}
    assert rec["coordinate_check"]["max_abs_diff"] == pytest.approx(0.0, abs=1e-12)
    sp2, _ = d3d.transport_code_sources(pulled, "TC", 2.51, rho=rho, **dict(TC_OPTS, driven_current="HCD:J_CD"))
    assert np.allclose(sp2.jtor_r0_cd, 1e5 * (1 - rho ** 2) * 1.1)
    with pytest.raises(ValueError, match="driven_current must be one of"):
        d3d.transport_code_sources(pulled, "TC", 2.51, rho=rho, **dict(TC_OPTS, driven_current="HCD:J_NI"))
    # stored units are used: times in s, pressure in kPa (x 1e3), current density in A/cm^2 (x 1e4)
    p_s, _ = _tc_pulled([2.48, 2.50, 2.52], time_units="s", units={"EQU:PRESS_BEAM": "kPa", "NBI:J_NBCD": "A/cm^2"})
    v, _ = d3d.transport_code_values(p_s, "TC", 2.50, 0.010, points=("EQU:PRESS_BEAM", "NBI:J_NBCD"))
    assert np.allclose(v["EQU:PRESS_BEAM"], 1e7 * (1 - rho ** 2) * 1.1)
    assert np.allclose(v["NBI:J_NBCD"], 5e8 * (1 - rho ** 2) * 1.1)
    for bad, match in (({"EQU:PRESS_BEAM": "keV"}, "units 'keV'"), ({"NBI:J_NBCD": ""}, "units ''"),
                       ({"NBI:ENBEAM": "keV"}, "ENBEAM: units 'keV'")):
        p_b, _ = _tc_pulled([2480.0, 2500.0, 2520.0], units=bad)
        with pytest.raises(d3d.TransportCodeRefused, match=match):
            d3d.transport_code_sources(p_b, "TC", 2.51, rho=rho, **TC_OPTS)
    p_t, _ = _tc_pulled([2480.0, 2500.0, 2520.0], time_units="")
    with pytest.raises(d3d.TransportCodeRefused, match="time units"):
        d3d.transport_code_values(p_t, "TC", 2.50, 0.010)
    with pytest.raises(d3d.TransportCodeNotCovered, match="does not cover"):
        d3d.transport_code_values(pulled, "TC", 3.0, 0.010)
    missing = dict(pulled)
    missing[("TC", "\\TC::TOP.NBI:ENBEAM")] = {"error": "TreeNNF"}
    with pytest.raises(ValueError, match="NBI:ENBEAM not in the pulled data"):
        d3d.transport_code_sources(missing, "TC", 2.51, rho=rho, **TC_OPTS)
    with pytest.raises(d3d.TransportCodeRefused, match="rho has 10 points"):
        d3d.transport_code_sources(pulled, "TC", 2.51, rho=np.linspace(0.0, 1.0, 10), **TC_OPTS)
    for grid in (np.linspace(0.1, 1.0, 11), np.linspace(0.0, 0.9, 11), 1.2 * rho):   # no padding, no rescaling
        with pytest.raises(d3d.TransportCodeRefused, match="exactly 0 to exactly 1"):
            d3d.transport_code_sources(pulled, "TC", 2.51, rho=grid, **TC_OPTS)
    for p in ("EQU:PRESS_BEAM", "NBI:ENBEAM"):
        neg = dict(pulled)
        neg[("TC", f"\\TC::TOP.{p}")] = dict(pulled[("TC", f"\\TC::TOP.{p}")], data=-np.ones((11, 3)))
        with pytest.raises(d3d.TransportCodeRefused, match=f"{p} < 0 .*no clipping"):
            d3d.transport_code_sources(neg, "TC", 2.51, rho=rho, **TC_OPTS)


@pytest.mark.parametrize("ip,bt", [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)])
def test_transport_code_current_sign_in_the_four_directions(ip, bt):
    '''The run stores its currents in the lab frame (its bootstrap and total currents carry the sign of its Ip): the
    driven current handed to the current model is the stored one times the run's IPSIGN, so a co-injected run gives
    a co-current (> 0) driven current and a counter-injected run a counter-current (< 0) one for every (Ip, B_T); B_T
    does not enter.  A run whose IPSIGN or BTSIGN differs from the measured sign is refused.'''
    opts = dict(TC_OPTS, ip_sign=ip, bt_sign=bt)
    for co in (1.0, -1.0):
        pulled, rho = _tc_pulled([2480.0, 2500.0, 2520.0], ip=ip, bt=bt, co=co, stored_rho=True)
        stored = pulled[("TC", "\\TC::TOP.NBI:J_NBCD")]["data"][:, 1]
        assert np.all(np.sign(stored[:-1]) == ip * co)                    # lab frame
        sp, rec = d3d.transport_code_sources(pulled, "TC", 2.50, rho="stored", **opts)
        assert np.all(np.sign(sp.jtor_r0_cd[:-1]) == co)                  # relative to Ip
        assert np.array_equal(sp.jtor_r0_cd, ip * stored)
        assert rec["signs"]["run_ipsign"] == ip and rec["signs"]["run_btsign"] == bt
        assert np.all(sp.p_fast >= 0) and np.all(rec["n_fast"]["values"] >= 0)   # sign-free
        for wrong in (dict(opts, ip_sign=-ip), dict(opts, bt_sign=-bt)):
            with pytest.raises(d3d.TransportCodeRefused, match="orientation mismatch"):
                d3d.transport_code_sources(pulled, "TC", 2.50, rho="stored", **wrong)
    odd, _ = _tc_pulled([2480.0, 2500.0, 2520.0], ip=ip, bt=bt)
    odd[("TC", "\\TC::TOP.EQU:IPSIGN")]["data"] = 0.5 * np.ones(3)
    with pytest.raises(d3d.TransportCodeRefused, match="IPSIGN = 0.5"):
        d3d.transport_code_sources(odd, "TC", 2.50, rho=np.linspace(0.0, 1.0, 11), **opts)


def test_transport_code_coordinate_check():
    '''The run's psi_N(rho) (POL_FLUX normalized at rho 0 and 1, either sign of the flux) against the anchor's: the
    largest difference is recorded; above the bound the slice is refused; a flux that is not monotonic is refused.'''
    pulled, rho = _tc_pulled([2480.0, 2500.0, 2520.0], stored_rho=True)
    shifted = dict(TC_OPTS, psi_n_of_rho=lambda r: np.asarray(r) ** 2 + 0.015 * np.sin(np.pi * np.asarray(r)))
    _, rec = d3d.transport_code_sources(pulled, "TC", 2.50, rho="stored", **shifted)
    c = rec["coordinate_check"]
    assert c["max_abs_diff"] == pytest.approx(0.015, rel=1e-3) and c["at_rho"] == pytest.approx(0.5)
    assert c["bound"] == 0.02
    for opts in (dict(TC_OPTS, psi_n_of_rho=lambda r: np.asarray(r)), dict(shifted, max_psi_n_diff=0.01)):
        with pytest.raises(d3d.TransportCodeRefused, match="coordinate mismatch"):
            d3d.transport_code_sources(pulled, "TC", 2.50, rho="stored", **opts)
    wavy = {k: dict(v) for k, v in pulled.items()}
    wavy[("TC", "\\TC::TOP.EQU:POL_FLUX")]["data"] = np.outer(np.sin(3 * rho), np.ones(3))
    with pytest.raises(d3d.TransportCodeRefused, match="not strictly increasing"):
        d3d.transport_code_sources(wavy, "TC", 2.50, rho="stored", **TC_OPTS)


def test_transport_code_energy_density_unit_and_stored_rho():
    '''J/m^3 is a pressure in Pa exactly; rho='stored' takes the profiles' own radial grid and gives the same sources
    as that grid passed in; a stored grid that is missing or differs between the points is refused; the fast-ion
    density goes onto a kinetic grid in rho, linearly (np.interp, bit for bit) or by PCHIP through the run's points
    (default: the run's own values at its points).'''
    pulled, rho = _tc_pulled([2480.0, 2500.0, 2520.0], stored_rho=True)
    ref, _ = d3d.transport_code_sources(pulled, "TC", 2.51, rho=rho, **TC_OPTS)
    jm3, _ = _tc_pulled([2480.0, 2500.0, 2520.0], units={"EQU:PRESS_BEAM": "J/m^3"}, stored_rho=True)
    sp, rec = d3d.transport_code_sources(jm3, "TC", 2.51, rho="stored", **TC_OPTS)
    assert np.array_equal(sp.p_fast, ref.p_fast) and np.array_equal(sp.jtor_r0_cd, ref.jtor_r0_cd)
    assert sp.coordinate == "rho_tor_norm" and np.array_equal(sp.psi_n, rho)     # the grid attribute of SourceProfiles
    assert rec["rho"]["rho"] == "stored" and rec["rho"]["label"] == "rho" and rec["rho"]["n"] == 11
    assert rec["rho"]["points"] == ["EQU:PRESS_BEAM", "NBI:ENBEAM", "NBI:J_NBCD", "EQU:POL_FLUX"]
    x = np.linspace(0.0, 1.0, 7)
    nf, src = d3d.transport_code_fast_ion_density(rec, x, coordinate="rho_tor_norm", method="linear")
    assert np.allclose(nf, np.interp(x, rho, 2e18 * (1 - rho ** 2) * 1.1)) and "NBI:ENBEAM" in src
    assert "linear in rho" in src
    from OpenFUSIONToolkit.TokaMaker.sources.conventions import psi_n_to_rho
    nf2, _ = d3d.transport_code_fast_ion_density(rec, x ** 2, coordinate="psi_n", psi_n_table=rho ** 2, rho_table=rho,
                                                 method="linear")
    assert np.array_equal(nf2, np.interp(psi_n_to_rho(x ** 2, rho ** 2, rho), rho, rec["n_fast"]["values"]))
    xr = np.unique(np.concatenate((x, rho)))
    pc, src_p = d3d.transport_code_fast_ion_density(rec, xr, coordinate="rho_tor_norm")
    vals = np.asarray(rec["n_fast"]["values"], float)
    assert np.array_equal(pc[np.isin(xr, rho)], vals) and "PCHIP in rho" in src_p
    with pytest.raises(ValueError, match="method must be one of"):
        d3d.transport_code_fast_ion_density(rec, x, coordinate="rho_tor_norm", method="spline")
    plain, _ = _tc_pulled([2480.0, 2500.0, 2520.0])
    with pytest.raises(d3d.TransportCodeRefused, match="stores no radial dimension"):
        d3d.transport_code_sources(plain, "TC", 2.51, rho="stored", **TC_OPTS)
    other = {k: dict(v) for k, v in pulled.items()}
    other[("TC", "\\TC::TOP.NBI:J_NBCD")]["dim1"] = rho ** 2
    with pytest.raises(d3d.TransportCodeRefused, match="different radial grids"):
        d3d.transport_code_sources(other, "TC", 2.51, rho="stored", **TC_OPTS)
    with pytest.raises(ValueError, match="a grid or 'stored'"):
        d3d.transport_code_sources(pulled, "TC", 2.51, rho="file", **TC_OPTS)
    with pytest.raises(d3d.TransportCodeNotCovered):
        d3d.transport_code_sources(pulled, "TC", 3.0, rho="stored", **TC_OPTS)


def _fit_profiles_off(rho):
    '''Fit profiles a known factor away from the run's of :func:`_tc_pulled` at 2500 ms (factor 1.1): n_e lower by
    1.25, T_e higher by 1.2, T_i higher by 1 + 0.1 rho, Z_eff 2.0 against the run's 2.2 (eV and m^-3)'''
    r = np.asarray(rho, float)
    th = {p: np.interp(r, _TC_RHO, f) * 1.1 for p, f in TC_THERMAL.items()}
    return {"ne": th["EQU:DENS_E"] / 1.25, "te": 1e3 * th["EQU:T_E"] * 1.2,
            "ti": 1e3 * th["EQU:T_I"] * (1.0 + 0.1 * r), "zeff": 2.0 + 0.0 * r, "n_fast": 0.0 * r}


def test_transport_code_profile_consistency_record():
    '''The run's own thermal profiles against the fit's on the run's rho at the fast ions' stored time: the relative
    difference (run - fit) / fit, its largest magnitude and where, its average; the classical scaling estimate
    (T_e,fit / T_e,run)^1.5 (n_e,run / n_e,fit) - 1, labeled an estimate.  Never raises: a profile not in the data
    is "not stored", one with unknown units "not compared", and without n_e or T_e the estimate is not run.'''
    pulled, rho = _tc_pulled([2480.0, 2500.0, 2520.0], stored_rho=True, thermal=True)
    sp, trec = d3d.transport_code_sources(pulled, "TC", 2.51, rho="stored", **TC_OPTS)
    kw = dict(max_offset_s=0.010, stored_time_s=trec["time"]["stored_time_s"], rho=rho, p_fast=sp.p_fast,
              fit_profiles_at=_fit_profiles_off)
    out = d3d.transport_code_profile_consistency(pulled, "TC", 2.51, **kw)
    assert out["used_for"].startswith("record only") and out["stored_time_s"] == pytest.approx(2.50)
    p = out["profiles"]
    assert {k: p[k]["status"] for k in p} == {"n_e": "compared", "T_e": "compared", "T_i": "compared",
                                              "Z_eff": "compared"}
    assert p["n_e"]["max_abs_relative_difference"] == pytest.approx(0.25)
    assert p["n_e"]["mean_relative_difference"] == pytest.approx(0.25) and p["n_e"]["fit_units"] == "m^-3"
    assert np.allclose(p["T_e"]["relative_difference"], 1 / 1.2 - 1) and p["T_e"]["units"] == "keV"
    assert p["T_i"]["at_rho"] == 1.0 and p["T_i"]["relative_difference_there"] == pytest.approx(1 / 1.1 - 1)
    assert p["T_i"]["relative_difference_on_axis"] == pytest.approx(0.0, abs=1e-15)
    assert 0 < p["T_i"]["mean_abs_relative_difference"] < 1 - 1 / 1.1
    assert p["Z_eff"]["max_abs_relative_difference"] == pytest.approx(0.1)
    est = out["classical_scaling_estimate"]
    assert est["label"] == "ESTIMATE" and "T_e^1.5 / n_e" in est["formula"] and est["limits"]
    expect = 1.2 ** 1.5 * 1.25 - 1.0
    assert np.allclose(est["implied_relative_change"], expect) and est["p_fast_weighted_mean"] == pytest.approx(expect)
    assert est["at_p_fast_peak"] == {"rho": 0.0, "change": pytest.approx(expect)}
    # volume weights: a constant difference has the same average with any weights
    vol = d3d.transport_code_profile_consistency(pulled, "TC", 2.51, dvol_drho_at=lambda r: 4.0 * r + 0.1, **kw)
    assert vol["weights"] == "the anchor's dV/drho" and out["weights"].startswith("rho")
    assert vol["profiles"]["n_e"]["mean_relative_difference"] == pytest.approx(0.25)
    assert vol["profiles"]["T_i"]["mean_abs_relative_difference"] != p["T_i"]["mean_abs_relative_difference"]
    # not stored: every profile, and no estimate; nothing raised
    plain, _ = _tc_pulled([2480.0, 2500.0, 2520.0], stored_rho=True)
    none = d3d.transport_code_profile_consistency(plain, "TC", 2.51, **kw)
    assert {k: v["status"] for k, v in none["profiles"].items()} == dict.fromkeys(("n_e", "T_e", "T_i", "Z_eff"),
                                                                                  "not stored")
    assert none["classical_scaling_estimate"]["not_run"] == "needs the run's n_e and T_e (n_e: not stored, T_e: not " \
                                                            "stored)"
    # unknown units, another radial grid: not compared, recorded with the reason
    odd = {k: dict(v) for k, v in pulled.items()}
    odd[("TC", "\\TC::TOP.EQU:T_E")]["units"] = "furlongs"
    odd[("TC", "\\TC::TOP.EQU:Z_EFF")]["dim1"] = rho ** 2
    r = d3d.transport_code_profile_consistency(odd, "TC", 2.51, **kw)
    assert r["profiles"]["T_e"]["status"].startswith("not compared: transport-code point EQU:T_E: units 'furlongs'")
    assert r["profiles"]["Z_eff"]["status"] == "not compared: stored on another radial grid than the fast-ion profiles"
    assert r["profiles"]["n_e"]["status"] == "compared" and "T_e: not compared" in r["classical_scaling_estimate"][
        "not_run"]
    assert d3d.FAST_ION_PRESSURE_SCALING.startswith("estimate only") and \
        d3d.TRANSPORT_CODE_THERMAL_POINTS == ("EQU:DENS_E", "EQU:T_E", "EQU:T_I", "EQU:Z_EFF")


def test_transport_code_slice_against_run_record():
    '''The stored time a slice uses against all good stored times of the same run: fast-ion energy (1.5 x the
    weighted integral of the stored fast-ion pressure), absorbed beam power and their ratio, each with the run's
    median, the value over the median and the fraction of good times below.  A stored time whose fast-ion content
    is half its neighbors' shows as 0.5 of the median; a failed time is not counted.  Never raises.'''
    times = [2400.0, 2420.0, 2440.0, 2460.0, 2480.0, 2500.0, 2520.0]
    pulled, rho = _tc_pulled(times, stored_rho=True, failed=(2400.0,))
    key = ("TC", "\\TC::TOP.EQU:PRESS_BEAM")
    shape = 1e4 * (1.0 - rho ** 2)
    pulled[key]["data"] = np.outer(shape, [9.0, 1.0, 1.0, 1.0, 1.0, 0.5, 1.0])       # 2500 ms holds half
    kw = dict(rho=rho, dvol_drho_at=lambda r: 4.0 * r + 0.1)
    w = 4.0 * rho + 0.1
    e1 = 1.5 * float(np.sum(0.5 * ((shape * w)[1:] + (shape * w)[:-1]) * np.diff(rho)))
    out = d3d.transport_code_slice_against_run(pulled, "TC", stored_time_s=2.50, **kw)
    assert out["used_for"].startswith("record only") and out["n_good"] == 6 and "not_run" not in out
    assert out["weights"] == "the anchor's dV/drho at the slice time"
    e = out["fast_ion_energy"]
    assert e["status"] == "compared" and e["units"] == "J" and e["n"] == 6
    assert e["at_stored_time"] == pytest.approx(0.5 * e1) and e["run_median"] == pytest.approx(e1)
    assert e["over_run_median"] == pytest.approx(0.5) and e["fraction_of_good_times_below"] == 0.0
    assert e["run_max"] == pytest.approx(e1)                  # the failed time (9 x) is not counted
    pa, per = out["absorbed_power"], out["energy_per_absorbed_power"]
    assert pa["at_stored_time"] == pytest.approx(2.5e6) and pa["over_run_median"] == pytest.approx(1.0)
    assert per["units"] == "s" and per["at_stored_time"] == pytest.approx(0.5 * e1 / 2.5e6)
    assert per["over_run_median"] == pytest.approx(0.5)
    assert np.allclose(out["series"]["time_s"], 1e-3 * np.array(times[1:]))
    assert np.allclose(out["series"]["fast_ion_energy"], e1 * np.array([1.0, 1.0, 1.0, 1.0, 0.5, 1.0]))
    # an ordinary stored time of the same run
    mid = d3d.transport_code_slice_against_run(pulled, "TC", stored_time_s=2.46, **kw)
    assert mid["fast_ion_energy"]["over_run_median"] == pytest.approx(1.0)
    assert mid["fast_ion_energy"]["fraction_of_good_times_below"] == pytest.approx(1 / 6)
    # no absorbed power in the slice: the energy still compared, the ratio has no value there
    off = {k: dict(v) for k, v in pulled.items()}
    off[("TC", "\\TC::TOP.NBI:PNB_ABS")]["data"] = 2.5e6 * np.array([1.0, 1.0, 1.0, 1.0, 1.0, 0.0, 1.0])
    r = d3d.transport_code_slice_against_run(off, "TC", stored_time_s=2.50, **kw)
    assert r["energy_per_absorbed_power"]["status"] == "no value at the stored time"
    assert r["absorbed_power"]["at_stored_time"] == 0.0
    assert r["fast_ion_energy"]["over_run_median"] == pytest.approx(0.5)
    # no volume given: rho weights, no unit; absorbed power not stored: recorded
    plain = {k: v for k, v in pulled.items() if not k[1].endswith("NBI:PNB_ABS")}
    r = d3d.transport_code_slice_against_run(plain, "TC", stored_time_s=2.50, rho=rho)
    assert r["fast_ion_energy"]["units"].startswith("no unit") and r["fast_ion_energy"]["over_run_median"] == \
        pytest.approx(0.5)
    assert r["absorbed_power"]["status"].startswith("not compared: transport-code point NBI:PNB_ABS not in")
    # what cannot be done is recorded, not raised: a failed time, another radial grid, unknown units
    assert "not one good stored time" in d3d.transport_code_slice_against_run(pulled, "TC", stored_time_s=2.40, **kw)[
        "not_run"]
    assert "another radial grid" in d3d.transport_code_slice_against_run(pulled, "TC", stored_time_s=2.50,
                                                                         rho=np.linspace(0.0, 1.0, 11) ** 2)["not_run"]
    odd = {k: dict(v) for k, v in pulled.items()}
    odd[key]["units"] = "furlongs"
    assert "units 'furlongs'" in d3d.transport_code_slice_against_run(odd, "TC", stored_time_s=2.50, **kw)["not_run"]
    # the good-time mask the time rule itself uses
    tg, ok = d3d.transport_code_good_times(pulled, "TC", 1e-3 * np.array(times))
    assert ok.tolist() == [False] + [True] * 6 and np.allclose(tg, 1e-3 * np.array(times))
