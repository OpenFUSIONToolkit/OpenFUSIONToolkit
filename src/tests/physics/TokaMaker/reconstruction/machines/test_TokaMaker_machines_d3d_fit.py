#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: machines.d3d end to end into the kinetic fit's measurement set (live solver).

A free-boundary equilibrium is solved on the DIII-D-like test mesh of the TokaMaker tests (``DIIID_mesh.h5``; the
in-code L-mode case of ``kinetic_fit_testing``, OFT default solver settings).  Its synthetic signals are written as
an EFIT machine description and k-file in EFIT's own units and storage forms (loop fluxes [Wb/rad] in EFIT's sign,
relative to the first loop with ``SIREF``; F-coil currents in ampere-turns; probe angles ``AMP2`` [deg]; MSE as
``TGAMMA`` with ``AA1GAM`` .. ``AA7GAM``).  The k-file is read back with ``kfile_tables`` and converted with
``to_measurement_set``; the set must pass the forward model's row set-up (``ForwardModel.reconfigure``) and score
against the same equilibrium with zero residuals (no noise was added), and the forward model's flux-loop targets must
be the absolute model flux.  A regression check of the conversion on the suite's public test mesh, not a physics
result.  ``OFT_env`` is a per-process singleton, so the live work runs in one child interpreter.
"""
import os

import pytest

from kinetic_fit_testing import run_child

pytestmark = pytest.mark.slow

_CHILD = r'''
import json, os, sys
import numpy as np
from kinetic_fit_testing import EC, HERE, IP, _jsonable, _sensors, _setup, lmode_boundary, lmode_kinetics
from d3d_testing import kfile_text, mhdin_text
from OpenFUSIONToolkit.machines import d3d
from OpenFUSIONToolkit.TokaMaker.kinetic import diagnostics as D
from OpenFUSIONToolkit.TokaMaker.kinetic import measurements as M
from OpenFUSIONToolkit.TokaMaker.kinetic.score import score

out = sys.argv[1]
fm, kin, src, cfg, init, ip = _setup()
gs = fm.gs
pn, ne, te, ni, ti, zeff = lmode_kinetics()
gs.set_targets(Ip=IP, pax=EC * (ne[0] * te[0] + ni[0] * ti[0]))
gs.set_isoflux_constraints(lmode_boundary()[::4].copy())
regs = [gs.coil_reg_term({n: 1.0}, target=0.0, weight=1.e-2) for n in gs.coil_sets]
regs.append(gs.coil_reg_term({"#VSC": 1.0}, target=0.0, weight=1.e-2))
gs.set_coil_reg(reg_terms=regs)
x = np.linspace(0.0, 1.0, 50)
gs.set_profiles(ffp_prof={"type": "linterp", "x": x, "y": (1.0 - x ** 1.5) ** 1.5},
                pp_prof={"type": "linterp", "x": x, "y": (1.0 - x ** 2) ** 1.2})
gs.solve()

geo = _sensors(gs)
# loops: EFIT stores Wb/rad in its sign (IMAS flux / -2 pi), relative to loop 1 with SIREF = loop 1's flux
fl = D.flux_loop(gs, geo["flux_loop"]).value
kl = np.isfinite(fl)
psi_abs = fl[kl] / (-2.0 * np.pi)
siref = float(psi_abs[0])
coils = psi_abs - siref
loops = ([f"L{i:02d}" for i in range(kl.sum())], geo["flux_loop"]["r"][kl], geo["flux_loop"]["z"][kl])
# probes: EFIT AMP2 [deg] counter-clockwise from +R, signal B_R cos AMP2 + B_Z sin AMP2, signed length SMP2
amp2 = np.degrees(np.arctan2(geo["bpol_probe"]["direction_z"], geo["bpol_probe"]["direction_r"]))
pgeo = {"r": geo["bpol_probe"]["r"], "z": geo["bpol_probe"]["z"], "length": geo["bpol_probe"]["length"],
        "direction_r": np.cos(np.radians(amp2)), "direction_z": np.sin(np.radians(amp2))}
bp = D.bpol_probe(gs, pgeo, n_avg=25).value
kp = np.isfinite(bp)
probes = ([f"P{i:02d}" for i in range(kp.sum())], pgeo["r"][kp], pgeo["z"][kp], amp2[kp], pgeo["length"][kp])
# coils: per-turn currents of the solved state; EFIT's BRSP is ampere-turns (TURNFC)
with open(os.path.join(HERE, "DIIID_geom.json")) as fh:
    geom = json.load(fh)
turns = [float(geom["coils"][n]["nturns"]) for n in d3d.F_COILS]
cur = D.pf_current(gs, {"coil_names": list(d3d.F_COILS) + ["ECOILA", "ECOILB"]}).value
brsp = cur[:18] * np.asarray(turns)
# MSE: EFIT coefficients from the IMAS ones of the sensor set
efc = M.imas_to_efit_coefficients(geo["mse"]["coefficients"])
tg = D.mse(gs, geo["mse"], quantity="tan_polarisation_angle").value
nm = tg.size
with open("mhdin.dat", "w") as fh:
    fh.write(mhdin_text(loops, probes, turns, [1, 1, 2, 2]))
in1 = dict(ITIME=[1000.0], IAVEM=[5.0], SERROR=[0.03], VBIT=[10.0], KERSIL=[3.0], NSLREF=[1.0], IECURR=[1.0],
           FITSIREF=[False], PLASMA=[D.ip(gs).value[0]], FWTCUR=[1.0], BITIP=[100.0],
           COILS=coils, SIREF=[siref], FWTSI=[1.0] * coils.size, PSIBIT=[1e-5] * coils.size,
           EXPMP2=bp[kp], FWTMP2=[1.0] * int(kp.sum()), BITMPI=[1e-5] * int(kp.sum()),
           BRSP=brsp, FWTFC=[1.0] * 17 + [0.0], BITFC=[1.0] * 18, ECURRT=cur[18:], FWTEC=[0.0, 0.0],
           BITEC=[1.0, 1.0], DFLUX=[1e3 * D.diamagnetic_flux(gs).value[0]], FWTDLC=[1.0], SIGDLC=[1e-2])
ins = dict(TGAMMA=tg, SGAMMA=[3.5e-3] * nm, FWTGAM=[1.0] * nm, RRRGAM=geo["mse"]["r"], ZZZGAM=geo["mse"]["z"],
           **{f"AA{i}GAM": efc[f"A{i}"] for i in range(1, 8)})
with open("k_synthetic", "w") as fh:
    fh.write(kfile_text(in1, ins))

dev = d3d.device_from_mhdin("mhdin.dat")
st = d3d.kfile_tables("k_synthetic", dev, er_corrected=True, efit_constants=d3d.EFIT_DEFAULTS)
ms = d3d.to_measurement_set(st, mesh_coil_turns=dict(zip(d3d.F_COILS, turns)))
fm.reconfigure(ms, lmode_boundary(), case_id="d3d")          # the forward model's own checks and rows
tab = score(gs, ms)
res = {g: float(np.max(np.abs(tab.residual(g)))) for g in ms.groups}
target = np.asarray(fm._fl["target"], float)
model_abs = -D.flux_loop(gs, {"r": loops[1], "z": loops[2]}).value[np.asarray(fm._fl["mask"], bool)]
rows = fm.rows_record
json.dump(_jsonable(dict(
    residual_max=res, n_used={g: tab.n_valid(g) for g in ms.groups}, chi2=tab.chi2(), notes=tab.notes,
    flux_target_max_rel=float(np.max(np.abs(target - model_abs)) / np.max(np.abs(model_abs))),
    n_loops=int(kl.sum()), n_probes=int(kp.sum()), n_mse=int(nm), form=st.tables["flux_loop"].meta["coils_form"],
    rows_fl=rows["flux_loops"]["n_rows"], rows_pr=rows["probes"]["n_rows"], coils=rows["coils"],
    ip_sign=rows["orientation"]["discharge"]["ip_sign"], ms_groups=sorted(ms.groups))), open(out, "w"))
'''


def test_kfile_to_measurement_set_end_to_end(tmp_path, monkeypatch):
    script = tmp_path / "child_d3d_fit.py"
    script.write_text(_CHILD)
    here = os.path.dirname(os.path.abspath(__file__))
    monkeypatch.setenv("PYTHONPATH", os.pathsep.join(p for p in (here, os.environ.get("PYTHONPATH", "")) if p))
    r = run_child(str(script), tmp_path)
    assert r["form"] == "relative"
    assert r["ms_groups"] == ["bpol_probe", "diamagnetic_flux", "flux_loop", "ip", "mse", "pf_current"]
    assert r["n_loops"] >= 30 and r["n_probes"] >= 40 and r["n_mse"] == 16
    # every channel is used in the score, and the solved equilibrium reproduces its own signals
    assert r["n_used"]["flux_loop"] == r["n_loops"] and r["n_used"]["bpol_probe"] == r["n_probes"]
    assert r["n_used"]["mse"] == 16 and r["n_used"]["pf_current"] == 20
    for g, v in r["residual_max"].items():
        assert v < 1e-6, (g, v)
    # the forward model's rows: every loop and probe, absolute flux targets, coil roles from the k-file
    assert r["rows_fl"] == r["n_loops"] and r["rows_pr"] == r["n_probes"] and r["ip_sign"] == 1.0
    assert r["flux_target_max_rel"] < 1e-12
    assert (r["coils"]["n_held"], r["coils"]["n_fitted"], r["coils"]["n_free"]) == (2, 17, 1)
    assert r["coils"]["per_coil"]["F9B"]["role"] == "free"
