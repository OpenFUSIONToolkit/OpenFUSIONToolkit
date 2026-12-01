#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, parameter-recovery closure of the single-slice fit on its DEFAULT free
parameter set, with a truth that the fit cannot reproduce exactly.

Free parameters: those of ``kinetic.fit.FitSettings()`` unchanged, i.e. the three current-correction amplitudes
``a_corr_0..2`` (Gaussians at rho_tor,norm 0.2, 0.5, 0.8) and the pressure factor ``s_press``, plus the
plasma-current target ``ip_rel``, which the fit adds by default (``ip_target="fitted"``).  Every other setting is
the helper package's default (current model with the resistive q-floor core, bootstrap multiplier 1, moving anchor
target on), except the device data the case needs (vertical-stability coil gains, reference major radius).

Truth: the default current model (``current_model.CurrentModelSettings(r0)``) made consistent in generation mode
(isoflux on the fixture boundary of ``kinetic_fit_testing``, coils regularized toward zero) at known parameters
``_TRUTH`` (corrections of 1 to 2 percent of Ip, pressure factor 1.06), on a FINER mesh than the fit's: the
DIII-D-like geometry meshed in code (``kinetic_fit_testing.coarse_mesh``) at the resolutions ``_TRUTH_DX``.  The fit
runs on the registered DIII-D-like mesh of the TokaMaker tests (``DIIID_mesh.h5``, plasma resolution 2 cm), so the
truth state is not a state of the fit's discretization.

Data: the synthetic measurement set of ``kinetic_fit_testing`` evaluated on the truth (40 flux loops, 60
finite-length probes, every coil current, Ip, 16 MSE chords declared E_r-corrected) with seeded Gaussian noise at
the fixture's sigmas, here ALSO on the held coils (the E-coils are held at their noisy measured value).

Anchor and start: the anchor boundary is NOT the truth's boundary: the truth's psi_N = 0.999 surface resampled to
48 points, scaled about its centroid by ``_ANCHOR_SCALE`` and shifted by ``_ANCHOR_SHIFT``: about 5 mm rms and 8 mm
at most from the truth's boundary (it crosses it where the scaling and the shift cancel); the distance is recorded
and checked.  The starting state is the default model's consistent state at the
prior means (corrections zero, pressure factor 1) solved on the fit's mesh in generation mode with isoflux on that
perturbed anchor; the fit starts from the prior means.  The fit runs through the public entry point
``reconstruction.kinetic_reconstruction(...).run(..., mode="slice")``.

Checked:
(a) the truth and the starting state are consistent, the truth's mesh is finer than the fit's, and the anchor is at
    least 3 mm rms and 5 mm at most from the truth's boundary;
(b) the fit stops by a stopping test (``converged`` or ``converged_within_noise``) on the default free set;
(c) every free parameter is within ``_K_SIGMA`` = 3 of its own Laplace sigmas of its true value;
(d) the data chi^2 lies in the two-sided 1e-4 band of chi^2(N - n_params - inner_dof - dof_anchor_boundary);
(e) the fitted boundary is closer to the truth's (rms distance) than the anchor is;
(f) q0 and l_i of the fitted equilibrium against the truth's, within ``_Q0_REL`` = 8 % and ``_LI_REL`` = 3 %.  The
    fit gives no posterior sigma for q0 or l_i, so these two are regression bounds, not statistical ones; on this
    case the errors are about 5.8 % (q0, fitted q0 below the truth's) and 1.3 % (l_i).

On this case the default keep rule of the moving anchor target keeps no move: the first move lowers the data
chi^2 by about 7.4, below its threshold of about 8.0, so the returned fit is that of the supplied anchor, and the
fitted boundary is about 3.1 mm rms from the truth's (the anchor 5.2 mm): the anchor error is reduced, not removed.
The data chi^2 is then about 1.5 per degree of freedom (an upper-tail probability of about 2e-4), inside the band
near its upper edge, and the outer correction amplitude (rho 0.8) sits about 2 sigmas from its true value, the
pressure factor about 1.6 sigmas; the q0 error is about 6 % (low).  With the keep rule "any_decrease" the fit makes
all 8 moves (boundary 2.5 mm rms from the truth's, chi^2 about 1.3 per degree of freedom, q0 error about 5 %), and
with another noise seed its chi^2 excess and q0 error are the same while the parameter offsets change (all within
1.6 sigmas): the chi^2 excess and the q0 error are a bias of this setup (mesh difference and remaining anchor
error), the parameter offsets mostly noise.  What the test shows: with a truth on another discretization and an anchor wrong by
several mm, the default fit returns the default model's parameters within 3 of its stated sigmas, with a chi^2
compatible with noise at the 1e-4 level.  What it does not show: that the sigmas are calibrated (one noise draw),
recovery when the truth is not a state of the current model (model error), the opt-in parameters, measured data,
or the bias from a larger anchor error.

``OFT_env`` is a per-process singleton, so the live work runs in one child interpreter that writes JSON.  Solves use
the suite's public test mesh and an in-code mesh of the same device geometry; the values are regression checks of a
synthetic case, not physics results.
"""
import json
import os
import sys
import time

import numpy as np
import pytest

import kinetic_fit_testing as B

pytestmark = pytest.mark.slow

_SEED = 20261201
_VSC = {"F9A": 1.0, "F9B": -1.0}
#: Truth parameters of the default model (the bootstrap multiplier at 1, every other parameter at its default).
_TRUTH = dict(a_corr=(0.02, -0.015, 0.01), s_press=1.06, s_bs=1.0)
#: Resolutions [m] of the truth's in-code mesh (plasma, coils, vessel, vacuum); the fit's registered mesh uses
#: 0.02, 0.03, 0.04, 0.10.
_TRUTH_DX = (0.013, 0.02, 0.03, 0.08)
#: Anchor perturbation: scale about the centroid and shift (dR, dZ) [m] of the truth's resampled boundary.
_ANCHOR_SCALE = 1.006
_ANCHOR_SHIFT = (0.003, -0.002)
_ANCHOR_NPTS = 48
#: Bounds of the checks.
_K_SIGMA = 3.0
_Q0_REL = 0.08
_LI_REL = 0.03


def _distance_to_curve(pts, curve):
    """Distance [m] of each point of ``pts`` to the closed polyline ``curve`` (segments sampled 50 times)."""
    c = np.vstack([curve, curve[:1]])
    s = np.linspace(0.0, 1.0, 50, endpoint=False)
    dense = (c[:-1, None, :] + s[None, :, None] * (c[1:, None, :] - c[:-1, None, :])).reshape(-1, 2)
    return np.min(np.hypot(pts[:, None, 0] - dense[None, :, 0], pts[:, None, 1] - dense[None, :, 1]), axis=1)


def _closed_trace(gs, n):
    """``n`` points of the psi_N = 0.999 surface, uniform in arc length (the end point of the contour dropped)."""
    return np.asarray(gs.trace_surf(0.999, nresample=n + 1), float)[:-1]


def child(out):
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_reconstruction, kinetic_slice_data
    rec = {}
    t_all = time.perf_counter()
    env = OFT_env(nthreads=1)
    fine = B.coarse_mesh(os.path.join(os.getcwd(), "truth_fine_mesh.h5"), dx=_TRUTH_DX)
    rec["n_cells"] = dict(truth=int(load_gs_mesh(fine)[1].shape[0]), fit=int(load_gs_mesh(B.MESH)[1].shape[0]))
    pn, ne, te, ni, ti, zeff = B.lmode_kinetics()
    kin = CM.KineticProfiles(pn, ne, te, ni, ti, zeff, source="in-code synthetic L-mode (recipe profiles)")
    src = CM.SourceProfiles(pn, source="none (no driven current, no fast ions)")
    cfg = CM.CurrentModelSettings(r0=B.R0)
    rz = np.array([(B.R0 + dr, z) for dr, z in B.LCFS])
    a = 0.5 * (rz[:, 0].max() - rz[:, 0].min())
    guess = (0.5 * (rz[:, 0].max() + rz[:, 0].min()), 0.0, a, 0.5 * (rz[:, 1].max() - rz[:, 1].min()) / a, 0.3)
    xj = np.linspace(0.0, 1.0, 129)
    pk = B.EC * (np.interp(xj, pn, ne) * np.interp(xj, pn, te) + np.interp(xj, pn, ni) * np.interp(xj, pn, ti))
    init = (xj, 1e6 * B.prof(xj, B.JPHI), pk)
    # truth: the default model at known parameters, generation mode, finer mesh
    t0 = time.perf_counter()
    fm_t = FW.ForwardModel(load_gs_mesh(fine), B.R0 * B.B0, None, B.lmode_boundary(),
                           settings=FW.ForwardSettings(vsc=dict(_VSC)), oft_env=env, case_id="truth", ip=B.IP,
                           generation_coil_reg=1e-2)
    fm_t.gs.init_psi(*guess)
    tr = CM.consistent_solve(fm_t, kin, src, dict(_TRUTH), cfg, label="truth", initial_profiles=init)
    rec["truth"] = dict(status=tr.status, passes=tr.passes, n_solves=fm_t.n_solves, wall_s=time.perf_counter() - t0,
                        stats=tr.solve.stats if tr.converged else None,
                        core=(tr.assembly or {}).get("core") if tr.converged else None)
    if not tr.converged:
        with open(out, "w") as fh:
            json.dump(B._jsonable(rec), fh, indent=1)
        return
    gs_t = fm_t.gs
    geo = B._sensors(gs_t)
    # noise on every coil, the held ones included (the roles given here only decide which coils get no noise)
    ms = B._measurements(gs_t, geo, {n: "fitted" for n in gs_t.coil_sets}, B.IP, np.random.default_rng(_SEED))
    rec["ip_measured"] = float(ms.groups["ip"].measured[0])
    lcfs_t = np.asarray(gs_t.trace_surf(0.999), float)
    b48 = _closed_trace(gs_t, _ANCHOR_NPTS)
    c = b48.mean(axis=0)
    anchor = c + _ANCHOR_SCALE * (b48 - c) + np.asarray(_ANCHOR_SHIFT)
    d = _distance_to_curve(anchor, lcfs_t)
    rec["anchor"] = dict(n=int(anchor.shape[0]), dist_min_mm=1e3 * float(d.min()), dist_rms_mm=1e3 * float(np.sqrt(np.mean(d ** 2))),
                         dist_max_mm=1e3 * float(d.max()))
    # starting state: the default model at the prior means on the fit's mesh, isoflux on the perturbed anchor
    t0 = time.perf_counter()
    fm_s = FW.ForwardModel(load_gs_mesh(B.MESH), B.R0 * B.B0, None, anchor,
                           settings=FW.ForwardSettings(vsc=dict(_VSC)), oft_env=env, case_id="start", ip=B.IP,
                           generation_coil_reg=1e-2)
    fm_s.gs.init_psi(*guess)
    st = CM.consistent_solve(fm_s, kin, src, {}, cfg, label="start", initial_profiles=init)
    rec["start"] = dict(status=st.status, passes=st.passes, wall_s=time.perf_counter() - t0,
                        stats=st.solve.stats if st.converged else None)
    if not st.converged:
        with open(out, "w") as fh:
            json.dump(B._jsonable(rec), fh, indent=1)
        return
    psi0 = np.array(fm_s.gs.get_psi(False))
    rec["coil_sets_equal"] = sorted(fm_s.gs.coil_sets) == sorted(gs_t.coil_sets)
    roles = {n: ("held" if n.startswith("E") else ("free" if n in ("F8A", "F8B") else "fitted")) for n in gs_t.coil_sets}
    # the fit through the public entry point, default settings
    recon = kinetic_reconstruction(env, B.MESH, machine={"name": "DIII-D-like test case", "vsc": dict(_VSC),
                                                          "r0": B.R0})
    rec["fit_settings_default"] = recon.fit_settings.free == ("a_corr", "s_press") and \
        recon.fit_settings.ip_target == "fitted" and recon.fit_settings.anchor_follow is True
    data = kinetic_slice_data(ms, kin, src, anchor, B.R0 * B.B0, start=psi0, coil_roles=roles, initial_profiles=init)
    t0 = time.perf_counter()
    res = recon.run(data, ms.time, mode="slice", label="closure")
    wall = time.perf_counter() - t0
    rr = res.record
    center = rr.get("center") or {}
    fstats = center["res"].solve.stats if center.get("res") is not None else None
    lcfs_f = None
    if center.get("snap") is not None:
        recon.forward_model.restore(center["snap"])
        lcfs_f = np.asarray(recon.gs.trace_surf(0.999), float)
    df = _distance_to_curve(lcfs_f, lcfs_t) if lcfs_f is not None else np.array([np.nan])
    af = rr.get("anchor_follow") or {}
    rec["fit"] = dict(status=res.status, free=list(res.free), theta=np.asarray(res.theta).tolist(),
                      sigma=np.asarray(res.sigma).tolist(), chi2=res.chi2, n_solves=rr.get("n_solves"),
                      wall_s=wall, stats=fstats, stopping_summary=rr.get("stopping_summary"),
                      ip_fit=rr.get("ip_fit"), core=rr.get("core"),
                      anchor_follow=dict(n_moves_kept=af.get("n_moves_kept"), stop=af.get("stop"),
                                         n_solves_total=af.get("n_solves_total"), steps=af.get("steps")),
                      lcfs_dist_rms_mm=1e3 * float(np.sqrt(np.mean(df ** 2))), lcfs_dist_max_mm=1e3 * float(df.max()))
    rec["wall_total_s"] = time.perf_counter() - t_all
    with open(out, "w") as fh:
        json.dump(B._jsonable(rec), fh, indent=1)


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    try:
        return B.run_child(__file__, tmp_path_factory.mktemp("kinetic_closure_default"), timeout=7200)
    except RuntimeError as exc:
        pytest.fail(str(exc))


def _truth_values(result):
    return dict(a_corr_0=_TRUTH["a_corr"][0], a_corr_1=_TRUTH["a_corr"][1], a_corr_2=_TRUTH["a_corr"][2],
                s_press=_TRUTH["s_press"], ip_rel=B.IP / abs(result["ip_measured"]) - 1.0)


def test_truth_start_and_anchor(result):
    assert result["n_cells"]["truth"] > result["n_cells"]["fit"], result["n_cells"]
    assert result["truth"]["status"] == "consistent", result["truth"]
    assert result["start"]["status"] == "consistent", result["start"]
    assert result["coil_sets_equal"] is True
    assert result["fit_settings_default"] is True
    an = result["anchor"]
    assert an["n"] == _ANCHOR_NPTS
    assert an["dist_rms_mm"] >= 3.0 and an["dist_max_mm"] >= 5.0, an


def test_fit_stops_by_a_stopping_test(result):
    f = result["fit"]
    assert f["status"] in ("converged", "converged_within_noise"), f["status"]
    assert f["free"] == ["a_corr_0", "a_corr_1", "a_corr_2", "s_press", "ip_rel"], f["free"]


def test_parameters_within_laplace_sigmas(result):
    f = result["fit"]
    truth = _truth_values(result)
    for name, th, sg in zip(f["free"], f["theta"], f["sigma"]):
        assert np.isfinite(sg) and sg > 0, (name, sg)
        assert abs(th - truth[name]) <= _K_SIGMA * sg, (name, th, truth[name], sg)


def test_data_chi2_in_noise_band(result):
    from scipy.stats import chi2
    c = result["fit"]["chi2"]
    # the default keep rule of the moving anchor target counts the boundary freedom of its kept moves in dof
    dof = c["n_data"] - c["n_params"] - c["inner_dof"] - c["dof_anchor_boundary"]
    assert c["dof"] == pytest.approx(dof, rel=1e-12) and c["inner_dof"] > 0
    lo, hi = chi2.ppf(1e-4, dof), chi2.ppf(1 - 1e-4, dof)
    assert lo <= c["data"] <= hi, (c["data"], lo, hi)


def test_fitted_boundary_closer_to_truth_than_anchor(result):
    f, an = result["fit"], result["anchor"]
    assert np.isfinite(f["lcfs_dist_rms_mm"]) and f["lcfs_dist_rms_mm"] < an["dist_rms_mm"], (f["lcfs_dist_rms_mm"], an)


def test_q0_and_li_against_truth(result):
    a, b = result["fit"]["stats"], result["truth"]["stats"]
    assert abs(a["q_0"] - b["q_0"]) <= _Q0_REL * abs(b["q_0"]), (a["q_0"], b["q_0"])
    assert abs(a["l_i"] - b["l_i"]) <= _LI_REL * abs(b["l_i"]), (a["l_i"], b["l_i"])


if __name__ == "__main__":
    child(sys.argv[1])
