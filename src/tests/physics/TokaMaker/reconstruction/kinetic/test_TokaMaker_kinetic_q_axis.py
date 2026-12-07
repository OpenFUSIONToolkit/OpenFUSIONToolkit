#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Tests of the on-axis safety factor record (``fit.q_axis_record``, ``coordinates.psi_hessian_patch``,
``coordinates.q_axis_closed_form``, ``coordinates.q_axis_linear_extrapolation``).  Regression and analytic checks,
not physics results.

(a) Numerics without the solver: the patch fit returns the exact second derivatives of a quadratic flux on scattered
    nodes; the closed form gives F0 / (R0 sqrt(det)) and NaN at a saddle; the straight-line extrapolation returns the
    intercept of linear data.
(b) Analytic equilibrium: the Solov'ev case of the TokaMaker Solov'ev test (R0 = 1, a = 1.2, c0 = 1.1, fixed
    boundary on a 0.12 m x 0.15 m rectangle, finite elements of order 2) with b = 0, so that FF' = 0 and F = F0
    everywhere.  Then psi_RR = (a - c0) R0^2, psi_ZZ = c0 R0^2, psi_RZ = 0 at the axis (R0, 0) and
    q0 = F0 / (R0^3 sqrt((a - c0) c0)) exactly.  Meshes: the ``gs_Domain`` rectangle at h = 0.015 m and 0.0075 m
    (not slow) and 0.00375 m (slow).  Mesh-convergence study (default patch of 48 nodes), relative error of the
    closed form: 4.2e-3, 1.1e-3, 1.1e-3 (:data:`SOLOVEV_ERR`).  The error falls by 4 from the first to the second
    mesh and then levels off: on this small domain (half-widths 60 and 75 mm) the patch radius (6 mm on the finest
    mesh) leaves a quartic bias of that size.  The bounds are the measured values times a margin of 2.
(c) The fit record on the kinetic fixture (``kinetic_fit_testing``; registered DIII-D-like test mesh
    ``DIIID_mesh.h5``, slow): a fit with no free parameter records ``q_axis``; its axis value is finite, the patch
    spread (measured 1.1e-3 over 24, 48 and 96 nodes) and the closed-form vs extrapolation difference (measured
    2.9e-3) stay within the measured values times 2 (:data:`FIXTURE_BOUNDS`); the profile starts at psi_N = 0 with the closed-form value; the ``q`` record's
    ``q_0`` is the closed-form value and its ``q_psin_0p02`` the solver's q at psi_N = 0.02; the flag
    ``q_axis_cross_check`` is not set (the difference is far below its 5 % level).
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import coordinates as CO

SOLOVEV = dict(R0=1.0, a=1.2, c0=1.1, F0=1.0)
#: measured relative error of the closed-form q0 against the analytic value per mesh size (mesh-convergence study);
#: the test bound is twice the measured value
SOLOVEV_ERR = {0.015: 4.15e-3, 0.0075: 1.10e-3, 0.00375: 1.12e-3}
#: measured on the fixture: largest relative patch spread, |closed form - extrapolation| / extrapolation
FIXTURE_BOUNDS = dict(patch=1.06e-3, cross=2.93e-3)
MARGIN = 2.0


# ------------------------------------------------------------------------------------------------ (a) numerics
def _nodes(seed=3, n=3000):
    rng = np.random.default_rng(seed)
    return 1.7 + rng.uniform(-0.3, 0.3, n), rng.uniform(-0.3, 0.3, n)


def test_patch_fit_is_exact_for_a_quadratic_flux():
    r, z = _nodes()
    x, y = r - 1.72, z - 0.01
    psi = 0.3 + 0.02 * x - 0.01 * y + 0.5 * (0.8 * x * x + 2.0 * 0.1 * x * y + 1.3 * y * y)
    for n in (12, 24, 48):
        h = CO.psi_hessian_patch(r, z, psi, 1.72, 0.01, n)
        assert h["n_nodes"] == n
        assert abs(h["psi_rr"] - 0.8) < 1e-9 and abs(h["psi_zz"] - 1.3) < 1e-9 and abs(h["psi_rz"] - 0.1) < 1e-9
        assert abs(h["grad"][0] - 0.02) < 1e-9 and abs(h["grad"][1] + 0.01) < 1e-9
    with pytest.raises(ValueError):
        CO.psi_hessian_patch(r, z, psi, 1.72, 0.01, 5)


def test_closed_form_and_saddle():
    h = dict(psi_rr=0.8, psi_zz=1.3, psi_rz=0.1)
    assert CO.q_axis_closed_form(-3.4, 1.7, h) == pytest.approx(-3.4 / (1.7 * np.sqrt(0.8 * 1.3 - 0.01)), rel=1e-14)
    assert np.isnan(CO.q_axis_closed_form(1.0, 1.7, dict(psi_rr=0.8, psi_zz=-1.3, psi_rz=0.0)))


def test_linear_extrapolation_intercept():
    x = np.array([0.02, 0.03, 0.04, 0.05, 0.06])
    e = CO.q_axis_linear_extrapolation(x, -(1.05 + 2.0 * x))
    assert e["q0"] == pytest.approx(1.05, rel=1e-12) and e["slope"] == pytest.approx(2.0, rel=1e-10)
    with pytest.raises(ValueError):
        CO.q_axis_linear_extrapolation(x[:2], x[:2])


# ------------------------------------------------------------------------------------------------ (b) Solov'ev
def solovev_q0():
    s = SOLOVEV
    return s["F0"] / (s["R0"] ** 3 * np.sqrt((s["a"] - s["c0"]) * s["c0"]))


def run_solovev_q_axis(mesh_resolution, mp_q):
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    from OpenFUSIONToolkit.TokaMaker.meshing import gs_Domain
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    s = SOLOVEV
    R, a, c0 = s["R0"], s["a"], s["c0"]
    dom = gs_Domain()
    dom.define_region('plasma', mesh_resolution, 'plasma')
    dom.add_rectangle(R, 0.0, 0.12, 0.15, 'plasma')
    pts, lc, _ = dom.build_mesh()
    gs = TokaMaker(OFT_env(nthreads=1))
    gs.settings.free_boundary = False
    gs.setup_model(pts, lc, order=2, F0=s["F0"], full_domain=True)
    gs.p_scale = a
    gs.ffp_scale = 0.0
    gs.set_profiles(ffp_prof={'type': 'flat'}, pp_prof={'type': 'flat'})
    gs.init_psi()
    zeta = (gs.r[:, 0] ** 2 - R ** 2) / (2.0 * R)
    zz = gs.r[:, 1]
    psi = c0 * R ** 2 * zz ** 2 / 2.0 + c0 * R * zeta * zz ** 2 + (a - c0) * R ** 2 * zeta ** 2 / 2.0
    gs.set_psi(-psi)
    gs.settings.nl_tol = 1.E-14
    gs.update_settings()
    try:
        gs.solve()
    except ValueError:
        mp_q.put(None)
        return
    rec = FIT.q_axis_record(gs)
    pat = {str(m): float(FIT.q_axis_record(gs, n_nodes=m)["q0"]) for m in (12, 24, 48, 96, 192)}
    mp_q.put(dict(q0=rec["q0"], signed=rec["q0_solver_signed"], spread=rec["patch_sensitivity"]["max_rel_deviation"],
                  radius=rec["hessian"]["radius_m"], cross=rec["cross_check"].get("q0"),
                  cross_err=rec["cross_check"].get("error"), profile0=float(rec["profile"]["q"][0]),
                  n_profile=len(rec["profile"]["psi_n"]), patches=pat, o_point=[float(v) for v in gs.o_point]))


def _solovev(h):
    from tokamaker_testing import mp_run
    res = mp_run(run_solovev_q_axis, (h,), timeout=600)
    assert res is not None, "Solov'ev solve failed"
    return res


def _check_solovev(h):
    res = _solovev(h)
    qa = solovev_q0()
    err = abs(res["q0"] - qa) / qa
    print(f"h = {h}: q0 = {res['q0']:.10g} (analytic {qa:.10g}), rel error {err:.3e}, patch spread "
          f"{res['spread']:.3e}, patches {res['patches']}, extrapolation {res['cross']}")
    assert res["q0"] == res["profile0"] and res["n_profile"] == 101
    assert err <= MARGIN * SOLOVEV_ERR[h], (err, SOLOVEV_ERR[h])


@pytest.mark.parametrize("h", (0.015, 0.0075))
def test_solovev_q0_closed_form(h):
    _check_solovev(h)


@pytest.mark.slow
def test_solovev_q0_closed_form_fine():
    _check_solovev(0.00375)


# ------------------------------------------------------------------------------------------------ (c) fit record
def child(out):
    import kinetic_fit_testing as base
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    fm, kin, src, cfg, init, ip = base._setup()
    truth_p = {}
    tr = CM.consistent_solve(fm, kin, src, truth_p, cfg, label="truth", initial_profiles=init)
    gs = fm.gs
    snap = fm.snapshot()
    geo = base._sensors(gs)
    roles = {n: ("held" if n.startswith("E") else ("free" if n in ("F8A", "F8B") else "fitted")) for n in gs.coil_sets}
    clean = base._measurements(gs, geo, roles, ip, None)
    fm.reconfigure(clean, np.asarray(gs.trace_surf(0.999), float), roles, case_id="q_axis")
    fr = FIT.reconstruct(fm, kin, src, cfg, FIT.FitSettings(free=(), ip_target="measured"), params0=truth_p,
                         start=snap, label="q_axis")
    R = fr.record
    st = (R.get("final_center") or {}).get("stats") or {}
    rec = dict(truth=tr.status, status=fr.status, q_axis=R.get("q_axis"), q=R.get("q"), stats_q0=st.get("q_0"),
               flag=(R.get("flags") or {}).get("q_axis_cross_check"),
               patches={str(m): FIT.q_axis_record(gs, n_nodes=m)["q0"] for m in (12, 24, 48, 96, 192)})
    with open(out, "w") as fh:
        json.dump(base._jsonable(rec), fh)


@pytest.fixture(scope="module")
def fit_result(tmp_path_factory):
    import kinetic_fit_testing as base
    d = tmp_path_factory.mktemp("kinetic_q_axis")
    out = str(d / "result.json")
    proc = subprocess.run([sys.executable, os.path.abspath(__file__), out], cwd=str(d), env=base.child_env(1),
                          capture_output=True, text=True, timeout=3600)
    if proc.returncode != 0 or not os.path.isfile(out):
        pytest.fail(f"child failed ({proc.returncode}):\n{proc.stderr[-4000:]}")
    with open(out) as fh:
        return json.load(fh)


@pytest.mark.slow
def test_fit_record_carries_the_axis_q(fit_result):
    r = fit_result
    assert r["truth"] == "consistent" and r["status"] == "no_free_parameters", (r["truth"], r["status"])
    qa = r["q_axis"]
    print(f"fixture: q0 = {qa['q0']:.6g}, patch spread {qa['patch_sensitivity']['max_rel_deviation']:.3e}, "
          f"extrapolation {qa['cross_check']['q0']:.6g} (rel diff {qa['cross_check']['rel_difference']:.3e}), "
          f"patches {r['patches']}, stats q_0 {r['stats_q0']}")
    assert np.isfinite(qa["q0"]) and qa["q0"] > 0.0 and abs(qa["q0_solver_signed"]) == qa["q0"]
    assert qa["n_nodes"] == CO.Q_AXIS_PATCH_NODES
    assert qa["patch_sensitivity"]["max_rel_deviation"] <= MARGIN * FIXTURE_BOUNDS["patch"]
    assert abs(qa["cross_check"]["rel_difference"]) <= MARGIN * FIXTURE_BOUNDS["cross"]
    prof = qa["profile"]
    assert prof["psi_n"][0] == 0.0 and prof["q"][0] == qa["q0"] and len(prof["psi_n"]) == 101
    assert prof["n_failed_traces"] == 0 and prof["outermost_finite_psi_n"] == pytest.approx(0.995)
    # the q record: q_0 is the closed-form axis value, q at psi_N = 0.02 (the solver's q_0) is kept beside it
    assert r["q"]["q_0"] == qa["q0"] and r["q"]["q_psin_0p02"] == abs(r["stats_q0"])
    fl = r["flag"]
    assert fl["flag"] is False and fl["threshold_rel"] == 0.05
    assert fl["rel_difference"] == qa["cross_check"]["rel_difference"]


if __name__ == "__main__":
    child(sys.argv[1])
