#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, a measurement set built by the IMAS adapter
(``kinetic.adapters.imas_json.measurements_from_imas``) is scored and fitted exactly as the same values built by
hand.

In one child interpreter (one thread):

* mesh: the coarse DIII-D-like mesh built in code (``kinetic_fit_testing.coarse_mesh``, plasma resolution 5 cm);
* truth: the in-code synthetic L-mode slice of ``kinetic_fit_testing`` solved to consistency with the default current
  model in generation mode;
* the fixture's measurement set on the truth (40 flux loops, 60 finite-length probes, every coil current, Ip, 16 MSE
  chords declared E_r-corrected) with seeded noise; the probe directions are those of the data dictionary's
  ``poloidal_angle`` (``measurements.probe_direction``), so both routes hold the same numbers;
* an IDS dict in the layout the adapter reads (data dictionary 3.41.0; ``magnetics`` with a homogeneous time base,
  ``pf_active`` and ``mse`` with per-signal times; one sample per signal; MSE as the polarisation angle with the
  linearized error ``sigma / (1 + tan^2)``), read back with ``coil_roles`` and ``mse_er_corrected``;
* the hand-built set: the fixture's set with the MSE values the IDS carries, converted to tan(gamma) as the data
  dictionary defines them.

Checked: the adapter's values, sigmas, validity and geometry equal the hand-built set's; ``score`` of the truth gives
the same chi^2 for both, group by group; a short fit through the public entry point
(``reconstruction.kinetic_reconstruction``; free ``s_bs`` with ``ip_rel``, at most 2 iterations, no moving anchor
target) on each set gives the same status, parameters, sigmas and chi^2, bit for bit.  The IMAS set takes its coil
roles from its own ``meta['coil_roles']`` (no roles passed to the slice data), the hand-built one from the call.

Solves use a coarse mesh built in code from the suite's public device geometry; regression checks, not physics
results.
"""
import hashlib
import json
import os
import sys

import numpy as np
import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import kinetic_fit_testing as B  # noqa: E402

pytestmark = pytest.mark.slow

_SEED = 20261201
_VSC = {"F9A": 1.0, "F9B": -1.0}


def _blk(v, s, t=None):
    return {"data": [float(v)], "data_error_upper": [float(s)], "time": [] if t is None else [float(t)]}


def imas_dict(ms, probe_angles):
    """The IDS dict of the set ``ms`` (module docstring); ``probe_angles``: the probes' ``poloidal_angle``."""
    t = ms.time
    props = lambda h: {"version_put": {"data_dictionary": "3.41.0"}, "homogeneous_time": h}  # noqa: E731
    fl, pr, ip, pf, mse = (ms.groups[n] for n in ("flux_loop", "bpol_probe", "ip", "pf_current", "mse"))
    val = lambda g, i: g.measured[i] if g.valid[i] else np.nan  # noqa: E731
    ang = np.asarray(probe_angles, float)
    tg = mse.measured
    return {
        "magnetics": {
            "ids_properties": props(1), "time": [t],
            "flux_loop": [{"name": lab, "type": {"index": 1},
                           "position": [{"r": float(fl.geometry["r"][i]), "z": float(fl.geometry["z"][i])}],
                           "flux": _blk(val(fl, i), fl.sigma[i])} for i, lab in enumerate(fl.labels)],
            "b_field_pol_probe": [{"name": lab, "position": {"r": float(pr.geometry["r"][i]),
                                                             "z": float(pr.geometry["z"][i])},
                                   "poloidal_angle": float(ang[i]), "length": float(pr.geometry["length"][i]),
                                   "field": _blk(val(pr, i), pr.sigma[i])} for i, lab in enumerate(pr.labels)],
            "ip": [_blk(val(ip, 0), ip.sigma[0])]},
        "pf_active": {"ids_properties": props(0),
                      "coil": [{"name": str(n), "current": _blk(val(pf, i), pf.sigma[i], t)}
                               for i, n in enumerate(pf.geometry["coil_names"])]},
        "mse": {"ids_properties": props(0),
                "channel": [{"name": lab,
                             "active_spatial_resolution": [{"centre": {"r": float(mse.geometry["r"][i]),
                                                                       "z": float(mse.geometry["z"][i])},
                                                            "geometric_coefficients":
                                                                [float(c) for c in mse.geometry["coefficients"][i]]}],
                             "polarisation_angle": _blk(np.arctan(val(mse, i)), mse.sigma[i] / (1.0 + tg[i] ** 2), t)}
                            for i, lab in enumerate(mse.labels)]}}


def child(out):
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    from OpenFUSIONToolkit.TokaMaker.kinetic.adapters.imas_json import measurements_from_imas
    from OpenFUSIONToolkit.TokaMaker.kinetic.measurements import probe_angle, probe_direction
    from OpenFUSIONToolkit.TokaMaker.kinetic.score import score
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_reconstruction, kinetic_slice_data
    rec = {}
    env = OFT_env(nthreads=1)
    mesh_file = B.coarse_mesh(os.path.join(os.getcwd(), "kinetic_coarse_mesh.h5"))
    pn, ne, te, ni, ti, zeff = B.lmode_kinetics()
    kin = CM.KineticProfiles(pn, ne, te, ni, ti, zeff, source="in-code synthetic L-mode (recipe profiles)")
    src = CM.SourceProfiles(pn, source="none (no driven current, no fast ions)")
    fm_t = FW.ForwardModel(load_gs_mesh(mesh_file), B.R0 * B.B0, None, B.lmode_boundary(),
                           settings=FW.ForwardSettings(vsc=dict(_VSC)), oft_env=env, case_id="truth", ip=B.IP,
                           generation_coil_reg=1e-2)
    rz = np.array([(B.R0 + dr, z) for dr, z in B.LCFS])
    a = 0.5 * (rz[:, 0].max() - rz[:, 0].min())
    fm_t.gs.init_psi(0.5 * (rz[:, 0].max() + rz[:, 0].min()), 0.0, a, 0.5 * (rz[:, 1].max() - rz[:, 1].min()) / a, 0.3)
    xj = np.linspace(0.0, 1.0, 129)
    pk = B.EC * (np.interp(xj, pn, ne) * np.interp(xj, pn, te) + np.interp(xj, pn, ni) * np.interp(xj, pn, ti))
    init = (xj, 1e6 * B.prof(xj, B.JPHI), pk)
    tr = CM.consistent_solve(fm_t, kin, src, {"s_bs": 1.0}, CM.CurrentModelSettings(r0=B.R0), label="truth",
                             initial_profiles=init)
    rec["truth"] = dict(status=tr.status)
    if not tr.converged:
        with open(out, "w") as fh:
            json.dump(rec, fh)
        return
    gs_t = fm_t.gs
    geo = B._sensors(gs_t)
    pg = geo["bpol_probe"]
    angles = probe_angle(pg["direction_r"], pg["direction_z"])
    pg["direction_r"], pg["direction_z"] = probe_direction(angles)
    roles = {n: ("held" if n.startswith("E") else ("free" if n in ("F8A", "F8B") else "fitted")) for n in gs_t.coil_sets}
    ms_fix = B._measurements(gs_t, geo, roles, B.IP, np.random.default_rng(_SEED))
    ids = imas_dict(ms_fix, angles)
    ms_imas = measurements_from_imas(ids, ms_fix.time, ms_fix.time_window, machine="synthetic",
                                     coil_roles=roles, mse_er_corrected=True)
    # the hand-built set: the fixture's, with the MSE values the IDS carries (as tan(gamma))
    ms_dir = ms_fix
    g = ms_dir.groups["mse"]
    ang = [b["polarisation_angle"] for b in ids["mse"]["channel"]]
    tg = np.tan(np.array([b["data"][0] for b in ang]))
    g.measured = np.where(g.valid, tg, g.measured)
    g.sigma = np.array([b["data_error_upper"][0] for b in ang]) * (1.0 + tg ** 2)
    same = {}
    for name, gd in ms_dir.groups.items():
        gi = ms_imas.groups[name]
        v = gd.valid
        geo_keys = sorted(k for k in gd.geometry if k != "coil_names")
        same[name] = dict(valid=bool(np.array_equal(gi.valid, v)),
                          measured=bool(np.array_equal(gi.measured[v], gd.measured[v])),
                          sigma=bool(np.array_equal(gi.sigma[v], gd.sigma[v])),
                          geometry={k: k in gi.geometry and bool(np.array_equal(np.asarray(gi.geometry[k], float),
                                                                                np.asarray(gd.geometry[k], float)))
                                    for k in geo_keys})
    same["coil_names"] = list(ms_imas.groups["pf_current"].geometry["coil_names"]) == \
        [str(n) for n in ms_dir.groups["pf_current"].geometry["coil_names"]]
    same["flux_gauge"] = {k: ms_imas.groups["flux_loop"].meta.get(k) for k in ("coils_form", "absolute_offset")}
    rec["same_inputs"] = same
    t_i, t_d = score(gs_t, ms_imas), score(gs_t, ms_dir)
    rec["score"] = dict(imas={n: t_i.chi2(n) for n in t_i.model}, direct={n: t_d.chi2(n) for n in t_d.model},
                        n_imas=t_i.n_valid(), n_direct=t_d.n_valid())
    bnd = np.asarray(gs_t.trace_surf(0.999), float)
    psi0 = np.array(gs_t.get_psi(False))
    fits = {}
    for key, ms, cr in (("imas", ms_imas, None), ("direct", ms_dir, roles)):
        recon = kinetic_reconstruction(env, mesh_file, machine={"name": "DIII-D-like test case", "vsc": dict(_VSC),
                                                                 "r0": B.R0},
                                       fit_settings=FIT.FitSettings(free=("s_bs",), max_iter=2, anchor_follow=False))
        data = kinetic_slice_data(ms, kin, src, bnd, B.R0 * B.B0, start=psi0, coil_roles=cr, initial_profiles=init,
                                  params0={"s_bs": 1.2})
        res = recon.run(data, ms.time, mode="slice", label="slice")
        fits[key] = dict(status=res.status, free=list(res.free), theta=[float(x).hex() for x in res.theta],
                         sigma=[float(x).hex() for x in res.sigma],
                         chi2={k: float(v).hex() for k, v in res.chi2.items() if isinstance(v, float)},
                         n_solves=res.record.get("n_solves"),
                         roles={n: v["role"] for n, v in recon.forward_model.rows_record["coils"]["per_coil"].items()},
                         psi_sha=hashlib.sha256(np.array(recon.gs.get_psi(False)).tobytes()).hexdigest())
    rec["fit"] = fits
    rec["roles"] = roles
    with open(out, "w") as fh:
        json.dump(B._jsonable(rec), fh, indent=1)


@pytest.fixture(scope="module")
def result(tmp_path_factory):
    try:
        return B.run_child(__file__, tmp_path_factory.mktemp("kinetic_imas_adapter"))
    except RuntimeError as exc:
        pytest.fail(str(exc))


def test_truth_consistent(result):
    assert result["truth"]["status"] == "consistent", result["truth"]


def test_adapter_reads_the_same_values_and_geometry(result):
    same = result["same_inputs"]
    for name in ("flux_loop", "bpol_probe", "ip", "pf_current", "mse"):
        s = same[name]
        assert s["valid"] and s["measured"] and s["sigma"] and all(s["geometry"].values()), (name, s)
    assert same["bpol_probe"]["geometry"].get("length") is True
    assert same["coil_names"] is True
    assert same["flux_gauge"] == {"coils_form": "absolute", "absolute_offset": 0.0}


def test_score_equal(result):
    sc = result["score"]
    assert sc["imas"] == sc["direct"] and sc["n_imas"] == sc["n_direct"] > 100, sc
    assert set(sc["imas"]) == {"flux_loop", "bpol_probe", "ip", "pf_current", "mse"}


def test_fit_equal(result):
    a, b = result["fit"]["imas"], result["fit"]["direct"]
    assert a["n_solves"] and a["n_solves"] > 0
    assert a["free"] == ["s_bs", "ip_rel"]
    assert a["roles"] == b["roles"] == result["roles"]
    for k in ("status", "theta", "sigma", "chi2", "n_solves", "psi_sha"):
        assert a[k] == b[k], (k, a[k], b[k])


if __name__ == "__main__":
    child(sys.argv[1])
