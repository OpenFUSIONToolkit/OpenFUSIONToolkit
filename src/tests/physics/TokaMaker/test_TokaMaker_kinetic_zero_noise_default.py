#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, the default current model on noiseless data of its own state.

Truth: the default current model (``current_model.CurrentModelSettings(r0)``: resistive q-floor core, bootstrap
multiplier 1) at known parameters ``_TRUTH`` (corrections of 1 to 2 percent of Ip, pressure factor 1.06), made
consistent in generation mode on the registered DIII-D-like test mesh (``DIIID_mesh.h5``) with the fixture of
``kinetic_fit_testing``.  Data: the fixture's synthetic measurement set evaluated on the truth WITHOUT noise (40
flux loops, 60 finite-length probes, every coil current, Ip, 16 MSE chords declared E_r-corrected).  The
reconstruction configuration: the anchored forward solve with the truth's psi_N = 0.999 surface as the anchor,
E-coils held, two F-coils free, the rest fitted, on the SAME mesh as the truth.

Checked:
(a) sigma = 0 identity: the consistent solve of the reconstruction configuration at the TRUE parameters, started
    from the truth state, reproduces the truth state: magnetic axis within 0.5 mm, q0, l_i (both normalizations)
    and Ip within 1e-3 relative (the forward model's verified-convergence criterion, ``forward.VERIFY_AXIS_M`` and
    ``forward.VERIFY_REL``), its own verification passes, and the data chi^2 of all groups is below 1e-2 (the data
    are those of the truth state; a nonzero chi^2 is the anchor and coil rows' disagreement with the truth's
    generation rows plus the solver tolerance);
(b) zero-noise recovery: a second truth at the prior means of the default free set (corrections zero, pressure
    factor 1), where the data and the priors are both at their minimum, so the fit's MAP point is the truth itself;
    the fit on the default free set (``FitSettings()`` with the moving anchor target off: the anchor is already the
    truth's boundary), started away from it (``_START``), recovers every free parameter to within 0.5 of its own
    Laplace sigma, with a data chi^2 below 0.1.  (At the truth of (a) the MAP point is not the truth: the priors of
    the corrections and the pressure factor pull it toward their means, by 0.64 sigma for the outer correction on
    this case, with a data chi^2 of 0.35.)

``OFT_env`` is a per-process singleton, so the live work runs in one child interpreter that writes JSON.  Solves use
the suite's public test mesh; the values are regression checks of a synthetic case, not physics results.
"""
import json
import os
import sys
import time

import numpy as np
import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import kinetic_fit_testing as B  # noqa: E402

pytestmark = pytest.mark.slow

#: Truth parameters of the default model (the same as the closure test's).
_TRUTH = dict(a_corr=(0.02, -0.015, 0.01), s_press=1.06)
#: Start of the zero-noise fit (b), away from its truth at the prior means.
_START = dict(a_corr=(0.015, -0.01, 0.008), s_press=1.05)
#: Bounds of the checks (those of the earlier live fit test, on the default model).
_IDENTITY_CHI2 = 1.0e-2
_ZERO_SIGMA = 0.5
_ZERO_CHI2 = 0.1


def child(out):
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    from OpenFUSIONToolkit.TokaMaker.kinetic.score import chi2_report, score
    rec = dict(verify=dict(axis_m=FW.VERIFY_AXIS_M, rel=FW.VERIFY_REL))
    fm, kin, src, cfg, init, ip = B._setup()
    t0 = time.perf_counter()
    tr = CM.consistent_solve(fm, kin, src, dict(_TRUTH), cfg, label="truth", initial_profiles=init)
    rec["truth"] = dict(status=tr.status, passes=tr.passes, wall_s=time.perf_counter() - t0,
                        stats=tr.solve.stats if tr.converged else None)
    if not tr.converged:
        with open(out, "w") as fh:
            json.dump(B._jsonable(rec), fh, indent=1)
        return
    gs = fm.gs
    truth_snap = fm.snapshot()
    psi_t = np.array(gs.get_psi(False))
    geo = B._sensors(gs)
    roles = {n: ("held" if n.startswith("E") else ("free" if n in ("F8A", "F8B") else "fitted")) for n in gs.coil_sets}
    clean = B._measurements(gs, geo, roles, ip, None)
    rec["ip_measured"] = float(clean.groups["ip"].measured[0])
    ref = np.asarray(gs.trace_surf(0.999), float)
    groups = ["flux_loop", "bpol_probe", "pf_current", "ip", "mse"]
    # (a) the reconstruction configuration at the true parameters
    fm.reconfigure(clean, ref, roles, case_id="identity")
    t0 = time.perf_counter()
    r = CM.consistent_solve(fm, kin, src, dict(_TRUTH), cfg, start=truth_snap, label="identity")
    psi_i = np.array(gs.get_psi(False))
    tab = score(gs, clean, groups=groups)
    rec["identity"] = dict(status=r.status, passes=r.passes, wall_s=time.perf_counter() - t0,
                           stats=r.solve.stats if r.converged else None,
                           verification=r.solve.record["policy"].get("verification") if r.converged else None,
                           chi2=float(chi2_report(tab)["total"]["chi2"]),
                           psi_max_rel=float(np.max(np.abs(psi_i - psi_t)) / np.ptp(psi_t)))
    # (b) a truth at the prior means (generation mode again, from the first truth's state); the default free set
    # from _START on its noiseless data
    fm.reconfigure(None, B.lmode_boundary(), case_id="truth_prior_means", ip=ip, generation_coil_reg=1e-2)
    fm.restore(truth_snap)
    t0 = time.perf_counter()
    tr0 = CM.consistent_solve(fm, kin, src, {}, cfg, start=truth_snap, label="truth_prior_means")
    rec["truth0"] = dict(status=tr0.status, passes=tr0.passes, wall_s=time.perf_counter() - t0)
    if not tr0.converged:
        with open(out, "w") as fh:
            json.dump(B._jsonable(rec), fh, indent=1)
        return
    snap0 = fm.snapshot()
    clean0 = B._measurements(gs, geo, roles, ip, None)
    rec["ip_measured0"] = float(clean0.groups["ip"].measured[0])
    fm.reconfigure(clean0, np.asarray(gs.trace_surf(0.999), float), roles, case_id="zero")
    t0 = time.perf_counter()
    fz = FIT.reconstruct(fm, kin, src, cfg, FIT.FitSettings(anchor_follow=False), params0=dict(_START), start=snap0,
                         label="zero")
    rec["zero"] = dict(status=fz.status, free=list(fz.free), theta=np.asarray(fz.theta).tolist(),
                       sigma=np.asarray(fz.sigma).tolist(), chi2=fz.chi2, n_solves=fz.record.get("n_solves"),
                       wall_s=time.perf_counter() - t0)
    with open(out, "w") as fh:
        json.dump(B._jsonable(rec), fh, indent=1)


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    try:
        return B.run_child(__file__, tmp_path_factory.mktemp("kinetic_zero_noise_default"), timeout=7200)
    except RuntimeError as exc:
        pytest.fail(str(exc))


def test_truth_is_consistent(result):
    assert result["truth"]["status"] == "consistent", result["truth"]


def test_sigma0_identity(result):
    idr, v = result["identity"], result["verify"]
    assert idr["status"] == "consistent", idr
    a, b = idr["stats"], result["truth"]["stats"]
    assert np.hypot(a["R_axis"] - b["R_axis"], a["Z_axis"] - b["Z_axis"]) <= v["axis_m"]
    for k in ("q_0", "l_i", "l_i_iter", "Ip"):
        assert abs(a[k] - b[k]) <= v["rel"] * abs(b[k]), (k, a[k], b[k])
    assert idr["verification"]["verdict"] == "PASS", idr["verification"]
    assert idr["chi2"] < _IDENTITY_CHI2, idr["chi2"]


def test_zero_noise_recovery(result):
    assert result["truth0"]["status"] == "consistent", result["truth0"]
    z = result["zero"]
    assert z["status"].startswith("converged"), z["status"]
    assert z["free"] == ["a_corr_0", "a_corr_1", "a_corr_2", "s_press", "ip_rel"], z["free"]
    truth = dict(a_corr_0=0.0, a_corr_1=0.0, a_corr_2=0.0, s_press=1.0, ip_rel=B.IP / abs(result["ip_measured0"]) - 1.0)
    for name, th, sg in zip(z["free"], z["theta"], z["sigma"]):
        assert np.isfinite(sg) and sg > 0, (name, sg)
        assert abs(th - truth[name]) < _ZERO_SIGMA * sg, (name, th, truth[name], sg)
    assert z["chi2"]["data"] < _ZERO_CHI2, z["chi2"]["data"]


if __name__ == "__main__":
    child(sys.argv[1])
