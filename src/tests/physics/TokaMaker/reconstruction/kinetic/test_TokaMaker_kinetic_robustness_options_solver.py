#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Live-solver test of the NON-DEFAULT robustness options (``pytest -m slow``) on the public synthetic fixture.

Fixture as ``test_default_core_live.py`` (the truth of ``kinetic_fit_testing`` and its noisy synthetic measurements).
From the same starting state, the default consistent solve (q floor, default budget and acceleration) reaches
``"consistent"`` and records no robustness option.  One fit with the fit options ``noise_retries=1`` and
``stall_diagnostics=True`` stops by a stopping test and records the options.  No setting, tolerance or budget of the
package is changed by this test.

``OFT_env`` is a per-process singleton, so the live work runs in one child interpreter that writes JSON.

Its fixture (a synthetic g-file and profile file on a coarser mesh) is built in code (``kinetic_fit_testing``); the
live tests carry the slow marker and the child runs with ``kinetic_fit_testing.child_env(1)``.
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

import kinetic_fit_testing as B

pytestmark = pytest.mark.slow

ARMS = (("default", {}),)


def child(out):
    import dataclasses
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    rec = {}
    fm, kin, src, cfg_truth, init, ip = B._setup()
    tr = CM.consistent_solve(fm, kin, src, {}, cfg_truth, label="truth", initial_profiles=init)
    rec["truth"] = dict(status=tr.status)
    if not tr.converged:
        json.dump(B._jsonable(rec), open(out, "w"))
        return
    snap = fm.snapshot()
    gs = fm.gs
    roles = {n: ("held" if n.startswith("E") else ("free" if n in ("F8A", "F8B") else "fitted")) for n in gs.coil_sets}
    noisy = B._measurements(gs, B._sensors(gs), roles, ip, np.random.default_rng(B._SEED))
    fm.reconfigure(noisy, np.asarray(gs.trace_surf(0.999), float), roles, case_id="noisy")
    base = CM.CurrentModelSettings(r0=cfg_truth.r0)
    rec["criteria"] = dict(state_axis_m=base.state_axis_m, state_rel=base.state_rel, pass_tol=base.pass_tol,
                           max_passes=base.max_passes)
    pc0 = fm.probe_correction.copy()
    for name, kw in ARMS:
        fm.restore(snap)
        fm.probe_correction = pc0.copy()
        cfg = dataclasses.replace(base, **kw)
        r = CM.consistent_solve(fm, kin, src, {}, cfg, start=snap, label=f"loop_{name}")
        rec[name] = dict(status=r.status, passes=r.passes, robustness=r.record.get("robustness"),
                         relaxation=[p.get("relaxation") for p in r.record.get("passes", [])],
                         residual_cos=[p.get("residual_cos") for p in r.record.get("passes", [])],
                         stats=({k: r.solve.stats.get(k) for k in ("R_axis", "Z_axis", "l_i", "q_0", "Ip")}
                                if r.converged else None))
    fm.restore(snap)
    fm.probe_correction = pc0.copy()
    fs = FIT.FitSettings(anchor_follow=False, noise_retries=1, stall_diagnostics=True)
    fr = FIT.reconstruct(fm, kin, src, base, fs, start=snap, label="options_fit")
    rec["fit"] = dict(status=fr.status, stopping_summary=fr.record.get("stopping_summary"),
                      robustness=fr.record.get("robustness"), settings=fr.record.get("settings"),
                      model_settings=fr.record.get("model_settings"))
    with open(out, "w") as fh:
        json.dump(B._jsonable(rec), fh, indent=1)


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    d = tmp_path_factory.mktemp("kinetic_robustness")
    out = str(d / "result.json")
    env = B.child_env(1)
    proc = subprocess.run([sys.executable, os.path.abspath(__file__), out], cwd=str(d), env=env,
                          capture_output=True, text=True, timeout=5400)
    if proc.returncode != 0 or not os.path.isfile(out):
        pytest.fail(f"child failed ({proc.returncode}):\n{proc.stderr[-4000:]}")
    with open(out) as fh:
        return json.load(fh)


def test_default_loop_records_no_option(result):
    assert result["truth"]["status"] == "consistent", result["truth"]
    crit = result["criteria"]
    assert crit == dict(state_axis_m=5.0e-4, state_rel=1.0e-3, pass_tol=1.0e-5, max_passes=15)
    d = result["default"]
    assert d["status"] == "consistent", d
    assert d["robustness"] is None and not any(d["relaxation"])


def test_fit_with_options_stops_by_a_stopping_test(result):
    f = result["fit"]
    assert f["status"] in ("converged", "converged_within_noise"), f["status"]
    assert f["stopping_summary"]["test"] in ("a", "b", "c")
    rb = f["robustness"]
    assert rb["noise_retries"] == 1 and rb["stall_diagnostics"] is True and "pass_relaxation" not in rb
    assert f["settings"]["noise_retries"] == 1 and "pass_relaxation" not in f["model_settings"]


if __name__ == "__main__":
    child(sys.argv[1])
