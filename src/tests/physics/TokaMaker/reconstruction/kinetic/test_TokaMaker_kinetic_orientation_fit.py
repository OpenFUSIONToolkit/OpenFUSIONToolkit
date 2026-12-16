#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction of one synthetic slice with each of the four combinations of the plasma
current and toroidal field directions.

The four slices are mirror images of one another.  The truth is the in-code synthetic L-mode slice of
``kinetic_fit_testing`` (Ip 1.3 MA, |B0| 2 T at R0 1.7 m), made consistent with the default current model in
generation mode with ``F0 = sign(B_T) R0 |B0|``.  Its measurements (40 flux loops, 60 finite-length probes, every coil
current, Ip, 16 MSE chords declared E_r-corrected) are evaluated on that truth and, for Ip < 0, mirrored as a reversed
current mirrors them: every poloidal field, flux and toroidal current times -1 (flux loops, probes, coil currents,
Ip), the toroidal field unchanged.  The MSE chords are evaluated from the field with ``B_R`` and ``B_Z`` times
sign(Ip); their geometric coefficients have no poloidal-field term in the denominator (``c4 = c5 = 0``), so that the
measured angle reverses exactly with either field (a chord with such terms does not see an exact mirror image, and
the fit would then differ in that group).  The seeded noise is mirrored with its channel.  Each slice is fitted
through ``reconstruction.kinetic_reconstruction`` (free: the bootstrap multiplier and the pressure factor, plus the
Ip target the default adds; every other setting the default), on a coarse DIII-D-like mesh built in code from the
public device geometry (``kinetic_fit_testing.coarse_mesh``, plasma resolution 5 cm), one thread.

Checked, against the slice with Ip > 0 and B_T > 0:

(a) the invariant quantities are the same, bit for bit: status, free set, fitted parameters and their sigmas, chi^2
    (objective, data, prior, per group), number of solves, |q| (axis, 0.95, 0.9; in the record's ``q`` and in the
    final solve's statistics), the pressure frames, the solved
    flux on the mesh nodes, and the pressure, flux, P', FF' and |q| of the written g-file.  A sign missing on any
    input row or in the score map makes the fit of the reversed slice another fit (or a refusal);
(b) the lab outputs carry the discharge's signs: the measured and fitted Ip (sign(Ip)), the modeled flux loops,
    probes, coil currents and the VSC current (times sign(Ip)), the modeled MSE (times sign(Ip) sign(B_T)), the
    helicity signs, and the solver's signed q kept beside |q| in the final solve's statistics (sign of B_T in the
    solver's frame); a sign error in the output maps shows here;
(c) the g-file read back with OFT's reader (``util.read_eqdsk``) has the facility convention: CURRENT of sign(Ip),
    BCENTR and every FPOL of sign(B_T), SIMAG < SIBRY, QPSI > 0; TokaMaker's own file (``convention='native'``) has
    CURRENT > 0, SIMAG > SIBRY and QPSI of sign(B_T).

The same slice repeated at three times (:data:`SERIES_TIMES`, same measured values) is also run as a time series
(``run(..., mode='series')``, series defaults: first-slice fit, a filter fit at every later slice, the steady-state
check at every slice) with each of the four sign combinations, measurements present at every slice.  Checked: (d) every
series completes, every slice is scored and its steady-state check scored the MSE chords; (e) per slice the status,
passes, solves, chi^2, |q| on axis, carried state, first-slice and filter fits and steady-state check are the same, bit
for bit, as with Ip > 0 and B_T > 0 (the steady-state check's q_0 as |q_0|); (f) the measured and fitted Ip and the
lab loop voltage carry sign(Ip), and the steady-state check's q_0, the solver's signed q, carries sign(B_T).  A series
that scores the solver's (positive-current) equilibrium without the forward model's orientation map ends after the
first slice for Ip < 0.

``OFT_env`` is a per-process singleton, so each slice (each series) runs in its own child interpreter that writes JSON.  The values
are regression and symmetry checks of a synthetic case on a coarse mesh, not physics results.
"""
import hashlib
import json
import os
import sys

import numpy as np
import pytest

import kinetic_fit_testing as B

pytestmark = pytest.mark.slow

_SEED = 20261201
_VSC = {"F9A": 1.0, "F9B": -1.0}
_TRUTH = dict(s_bs=1.0, s_press=1.06)
_P0 = dict(s_bs=1.15, s_press=1.0)
_FREE = ("s_bs", "s_press")
SIGNS = ((1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0))
#: Times [s] of the short series (the same slice repeated; the first one is the slice of the slice test).
SERIES_TIMES = (1.0, 1.02, 1.04)


def _hex(o):
    """Every float as its exact hex text (for bit-for-bit comparisons in JSON)."""
    if isinstance(o, dict):
        return {str(k): _hex(v) for k, v in o.items()}
    if isinstance(o, (list, tuple)):
        return [_hex(v) for v in o]
    if isinstance(o, np.ndarray):
        return _hex(o.tolist())
    if isinstance(o, (float, np.floating)):
        return float(o).hex()
    if isinstance(o, (np.integer, np.bool_)):
        return o.item()
    return o if isinstance(o, (str, int, bool)) or o is None else repr(o)


def _sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()).hexdigest()


def _mirror_slice(sip, sbt):
    """The truth and the measured slice of the module docstring for the signs ``(sip, sbt)``.  Returns ``(rec, inp)``:
    the record so far (signs, truth) and the slice's inputs (None when the truth did not converge)."""
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    from OpenFUSIONToolkit.TokaMaker.kinetic import diagnostics as D
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    sip, sbt = float(sip), float(sbt)
    rec = dict(signs=[sip, sbt])
    env = OFT_env(nthreads=1)
    mesh = B.coarse_mesh(os.path.join(os.getcwd(), "coarse_mesh.h5"))
    F0 = sbt * B.R0 * abs(B.B0)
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
    # truth: the default model at known parameters, generation mode, with the slice's own F0
    fm_t = FW.ForwardModel(load_gs_mesh(mesh), F0, None, B.lmode_boundary(), settings=FW.ForwardSettings(vsc=dict(_VSC)),
                           oft_env=env, case_id="truth", ip=B.IP, generation_coil_reg=1e-2)
    fm_t.gs.init_psi(*guess)
    tr = CM.consistent_solve(fm_t, kin, src, dict(_TRUTH), cfg, label="truth", initial_profiles=init)
    rec["truth"] = dict(status=tr.status, psi_sha=_sha(fm_t.gs.get_psi(False)))
    if not tr.converged:
        return rec, None
    gs = fm_t.gs
    geo = B._sensors(gs)
    n = len(geo["mse"]["r"])
    coef = np.zeros((n, 9))
    coef[:, 0], coef[:, 6] = np.linspace(0.70, 0.95, n), -np.linspace(0.6, 0.8, n)
    geo["mse"]["coefficients"] = coef
    # lab values of the slice: the solved (positive-current) values, poloidal-field quantities times sign(Ip)
    val = {"flux_loop": sip * D.flux_loop(gs, geo["flux_loop"]).value,
           "bpol_probe": sip * D.bpol_probe(gs, geo["bpol_probe"]).value,
           "pf_current": sip * D.pf_current(gs, geo["pf_current"]).value, "ip": sip * D.ip(gs).value}
    bf, _ = D.field_at(gs, np.column_stack((geo["mse"]["r"], geo["mse"]["z"])))
    bf = np.array(bf, float)
    bf[:, 0] *= sip
    bf[:, 2] *= sip
    val["mse"] = D.mse_from_field(bf, coef, np.zeros(n), np.zeros(n), quantity="tan_polarisation_angle")
    parity = {"flux_loop": sip, "bpol_probe": sip, "pf_current": sip, "ip": sip, "mse": sip * sbt}
    sig = {"flux_loop": np.maximum(0.01 * np.abs(val["flux_loop"]), 2e-3),
           "bpol_probe": np.maximum(0.02 * np.abs(val["bpol_probe"]), 2e-3),
           "pf_current": np.maximum(0.01 * np.abs(val["pf_current"]), 200.0),
           "ip": np.array([5e-3 * B.IP]), "mse": np.full(n, 3.5e-3)}
    roles = {c: ("held" if c.startswith("E") else ("free" if c in ("F8A", "F8B") else "fitted")) for c in gs.coil_sets}
    meta = {"flux_loop": dict(coils_form="absolute", absolute_offset=0.0),
            "mse": dict(er_corrected=True, quantity="tan_polarisation_angle")}
    rng = np.random.default_rng(_SEED)
    groups = {}
    for name in ("flux_loop", "bpol_probe", "pf_current", "ip", "mse"):
        v = np.asarray(val[name], float)
        m = v + parity[name] * rng.standard_normal(v.size) * sig[name]
        if name == "pf_current":          # held coils at their true value
            m = np.where([roles[c] == "held" for c in geo["pf_current"]["coil_names"]], v, m)
        groups[name] = ConstraintGroup(name=name, labels=[f"{name}_{i}" for i in range(v.size)], measured=m,
                                       sigma=sig[name], valid=np.isfinite(v), geometry=geo.get(name, {}),
                                       meta=dict(sigma_model="synthetic_test", **meta.get(name, {})))
    ms = MeasurementSet("synthetic", 1.0, 0.01, groups, meta={"discharge_orientation": {"ip_sign": sip, "bt_sign": sbt}})
    bnd = np.asarray(gs.trace_surf(0.999), float)
    psi0 = np.array(gs.get_psi(False))
    return rec, dict(env=env, mesh=mesh, F0=F0, kin=kin, src=src, init=init, ms=ms, roles=roles, bnd=bnd, psi0=psi0)


def child(out, sip, sbt):
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_reconstruction, kinetic_slice_data
    from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk
    rec, inp = _mirror_slice(sip, sbt)
    if inp is None:
        with open(out, "w") as fh:
            json.dump(rec, fh)
        return
    env, mesh, F0, kin, src, init, ms, roles, bnd, psi0 = (inp[k] for k in ("env", "mesh", "F0", "kin", "src", "init",
                                                                             "ms", "roles", "bnd", "psi0"))
    recon = kinetic_reconstruction(env, mesh, machine={"name": "DIII-D-like test case", "vsc": dict(_VSC), "r0": B.R0},
                                   fit_settings=FIT.FitSettings(free=_FREE))
    data = kinetic_slice_data(ms, kin, src, bnd, F0, start=psi0, coil_roles=roles, initial_profiles=init,
                              params0=dict(_P0))
    res = recon.run(data, ms.time, mode="slice", label="mirror")
    rr = res.record
    center = rr.get("center") or {}
    rec["fit"] = dict(status=res.status, free=list(res.free), theta=_hex(res.theta), sigma=_hex(res.sigma),
                      chi2=_hex(res.chi2), params=_hex(res.params), n_solves=rr.get("n_solves"),
                      q={k: _hex(rr["q"][k]) for k in ("q_0", "q_psin_0p02", "q_95", "q_90")},
                      helicity=rr["q"]["helicity"],
                      pressure_frames=_hex(rr.get("pressure_frames")),
                      stats_q={k: _hex((rr["final_center"]["stats"] or {}).get(k)) for k in ("q_0", "q_95", "q_90")},
                      stats_q_signed={k: _hex(v) for k, v in
                                      (rr["final_center"]["stats"] or {}).get("q_solver_signed", {}).items()})
    if center.get("snap") is None:
        with open(out, "w") as fh:
            json.dump(rec, fh)
        return
    recon.forward_model.restore(center["snap"])
    rec["fit"]["psi_sha"] = _sha(recon.gs.get_psi(False))
    cons = rr["constraints"]
    rec["lab"] = dict(ip=_hex(rr["ip_fit"]),
                      coils=_hex({k: rr["coil_currents"][k] for k in ("totals_A", "vsc_A")}),
                      reconstructed={g: _hex([row["reconstructed"] for row in cons[g]]) for g in cons},
                      measured={g: _hex([row["measured"] for row in cons[g]]) for g in cons},
                      chi_squared={g: _hex([row["chi_squared"] for row in cons[g]]) for g in cons})
    gf = {}
    for conv in ("facility", "native"):
        grec = res.save_geqdsk(f"g_{conv}", convention=conv)
        g = read_eqdsk(f"g_{conv}")
        gf[conv] = dict(ip=float(g["ip"]), bcentr=float(g["bcentr"]), psimag=float(g["psimag"]),
                        psibry=float(g["psibry"]), fpol_signs=sorted({float(v) for v in np.sign(g["fpol"])}),
                        qpsi_signs=sorted({float(v) for v in np.sign(g["qpsi"])}),
                        sha={k: _sha(g[k]) for k in ("psirz", "pprime", "ffprim", "pres", "qpsi", "fpol")},
                        abs_sha={k: _sha(np.abs(g[k])) for k in ("fpol", "qpsi")},
                        record_convention=grec.get("convention"),
                        sign_checks=({k: v["pass"] for k, v in grec["facility"]["sign_checks"].items()}
                                     if conv == "facility" else None))
    rec["gfile"] = gf
    with open(out, "w") as fh:
        json.dump(rec, fh, indent=1)


def _drop_wall(o):
    """``o`` without its wall-clock entries (keys containing ``wall``)."""
    if isinstance(o, dict):
        return {k: _drop_wall(v) for k, v in o.items() if "wall" not in str(k)}
    if isinstance(o, (list, tuple)):
        return [_drop_wall(v) for v in o]
    return o


def series_child(out, sip, sbt):
    """The series of :data:`SERIES_TIMES`: the slice of :func:`_mirror_slice` repeated at each time (same measured
    values), run through ``kinetic_reconstruction.run(..., mode='series')`` with the series defaults (first-slice fit
    with the free set of the slice test, a filter fit at every later slice, the steady-state check at every slice)."""
    import dataclasses
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_reconstruction, kinetic_slice_data
    rec, inp = _mirror_slice(sip, sbt)
    if inp is not None:
        recon = kinetic_reconstruction(inp["env"], inp["mesh"],
                                       machine={"name": "DIII-D-like test case", "vsc": dict(_VSC), "r0": B.R0},
                                       fit_settings=FIT.FitSettings(free=_FREE))
        data = [kinetic_slice_data(dataclasses.replace(inp["ms"], time=t), inp["kin"], inp["src"], inp["bnd"], inp["F0"],
                                   start=inp["psi0"], coil_roles=inp["roles"], initial_profiles=inp["init"])
                for t in SERIES_TIMES]
        res = recon.run(data, list(SERIES_TIMES), mode="series", label="mirror")
        slices = []
        for r in res.slices:
            fit = r.get("fit") or {}
            filt = r.get("filter") or {}
            ssc = dict(r.get("steady_state_check") or {})
            q0_ssc = ssc.get("q_0")          # the solver's signed q (sign of B_T in the solver's frame): lab part
            ssc["q_0"] = None if q0_ssc is None else abs(q0_ssc)
            slices.append(dict(
                invariant=_hex(_drop_wall(dict(
                    status=r.get("status"), passes=r.get("passes"), n_solves=r.get("n_solves"), chi2=r.get("chi2"),
                    q0_axis=r.get("q0_axis"), state_psi=r.get("state_psi"),
                    fit={k: fit.get(k) for k in ("status", "free", "theta", "sigma", "chi2")},
                    filter={k: filt.get(k) for k in ("status", "absorbed", "free", "theta", "sigma")},
                    steady_state_check={k: ssc.get(k) for k in ("computed", "reason", "status", "own", "steady_state",
                                                                "l_i", "q_0", "n_solves")}))),
                lab=_hex(dict(ip_measured_A=(r.get("ip_fit") or {}).get("measured_A"),
                              ip_fitted_A=(r.get("ip_fit") or {}).get("fitted_A"),
                              v_loop=r.get("v_loop"), v_loop_lab=r.get("v_loop_lab"),
                              steady_state_check_q_0=q0_ssc))))
        rec["series"] = dict(status=res.status, reason=res.record.get("reason"), slices=slices)
    with open(out, "w") as fh:
        json.dump(rec, fh, indent=1)


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    out = {}
    for sip, sbt in SIGNS:
        d = tmp_path_factory.mktemp(f"kinetic_orientation_{int(sip):+d}_{int(sbt):+d}")
        try:
            out[(sip, sbt)] = B.run_child(__file__, d, args=(sip, sbt), timeout=7200)
        except RuntimeError as exc:
            pytest.fail(str(exc))
    return out


def _base(results):
    return results[(1.0, 1.0)]


@pytest.mark.parametrize("signs", SIGNS[1:])
def test_invariant_quantities_identical(results, signs):
    r, b = results[signs], _base(results)
    assert r["truth"] == b["truth"], (signs, r["truth"], b["truth"])
    for k in ("status", "free", "theta", "sigma", "chi2", "params", "n_solves", "q", "pressure_frames", "psi_sha",
              "stats_q"):
        assert r["fit"][k] == b["fit"][k], (signs, k)
    for k in ("psirz", "pprime", "ffprim", "pres", "qpsi"):
        assert r["gfile"]["facility"]["sha"][k] == b["gfile"]["facility"]["sha"][k], (signs, k)
    assert r["gfile"]["facility"]["abs_sha"] == b["gfile"]["facility"]["abs_sha"]
    assert r["lab"]["chi_squared"] == b["lab"]["chi_squared"]


def _neg(hex_list, s):
    return [float.fromhex(v) * s for v in hex_list]


@pytest.mark.parametrize("signs", SIGNS)
def test_lab_outputs_carry_the_discharge_signs(results, signs):
    sip, sbt = signs
    r, b = results[signs], _base(results)
    assert r["fit"]["status"] in ("converged", "converged_within_noise"), r["fit"]["status"]
    ip, ipb = r["lab"]["ip"], b["lab"]["ip"]
    assert float.fromhex(ip["measured_A"]) == sip * float.fromhex(ipb["measured_A"])
    assert float.fromhex(ip["fitted_A"]) == sip * float.fromhex(ipb["fitted_A"]) and sip * float.fromhex(ip["fitted_A"]) > 0
    for g in ("flux_loop", "bpol_probe", "pf_current", "ip"):
        assert [float.fromhex(v) for v in r["lab"]["reconstructed"][g]] == _neg(b["lab"]["reconstructed"][g], sip), g
        assert [float.fromhex(v) for v in r["lab"]["measured"][g]] == _neg(b["lab"]["measured"][g], sip), g
    mse = "mse_polarisation_angle"
    assert [float.fromhex(v) for v in r["lab"]["reconstructed"][mse]] == _neg(b["lab"]["reconstructed"][mse], sip * sbt)
    tot, totb = r["lab"]["coils"]["totals_A"], b["lab"]["coils"]["totals_A"]
    assert {k: float.fromhex(v) for k, v in tot.items()} == {k: sip * float.fromhex(v) for k, v in totb.items()}
    assert float.fromhex(r["lab"]["coils"]["vsc_A"]) == sip * float.fromhex(b["lab"]["coils"]["vsc_A"])
    assert r["fit"]["helicity"] == {"sign_ip": sip, "sign_bt": sbt, "sign_q_lab": sip * sbt, "sign_q_solved": sbt}
    # the final solve's statistics state |q| (equal to the record's q; its q_0 is the record's q at psi_N = 0.02, the
    # record's own q_0 is the closed-form axis value) and keep the solver's signed q beside it
    q = r["fit"]["q"]
    assert r["fit"]["stats_q"] == {"q_0": q["q_psin_0p02"], "q_95": q["q_95"], "q_90": q["q_90"]}
    qs = {k: float.fromhex(v) for k, v in r["fit"]["stats_q_signed"].items()}
    assert set(qs) == {"q_0", "q_95", "q_90"}
    assert all(np.sign(v) == sbt and abs(v) == float.fromhex(r["fit"]["stats_q"][k]) for k, v in qs.items()), qs


@pytest.mark.parametrize("signs", SIGNS)
def test_gfile_read_back_in_the_facility_convention(results, signs):
    sip, sbt = signs
    f, n = results[signs]["gfile"]["facility"], results[signs]["gfile"]["native"]
    assert f["record_convention"] == "facility" and all(f["sign_checks"].values()), f["sign_checks"]
    assert np.sign(f["ip"]) == sip and np.sign(f["bcentr"]) == sbt and f["fpol_signs"] == [sbt]
    assert f["psimag"] < f["psibry"] and f["qpsi_signs"] == [1.0]
    assert (f["ip"], f["psimag"], f["psibry"]) == (sip * n["ip"], -n["psimag"], -n["psibry"])
    # TokaMaker's own file of the positive-current solve
    assert n["ip"] > 0 and n["psimag"] > n["psibry"] and n["qpsi_signs"] == [sbt] and n["fpol_signs"] == [sbt]


# ============================================================== the same slice as a short time series
@pytest.fixture(scope="module")
def series_results(tmp_path_factory):
    out = {}
    for sip, sbt in SIGNS:
        d = tmp_path_factory.mktemp(f"kinetic_orientation_series_{int(sip):+d}_{int(sbt):+d}")
        try:
            out[(sip, sbt)] = B.run_child(__file__, d, args=(sip, sbt, "series"), timeout=7200)
        except RuntimeError as exc:
            pytest.fail(str(exc))
    return out


@pytest.mark.parametrize("signs", SIGNS)
def test_series_completes_and_scores_every_slice(series_results, signs):
    """Every sign combination runs the whole series with measurements present: each slice is scored (headline
    chi^2) and its steady-state check scored the MSE chords (a refused score there would be recorded, not raised)."""
    r = series_results[signs]
    assert "series" in r, r["truth"]           # absent only when the truth did not converge
    sr = r["series"]
    assert sr["status"] == "completed", (signs, sr["status"], sr["reason"])
    assert len(sr["slices"]) == len(SERIES_TIMES)
    for k, sl in enumerate(sr["slices"]):
        inv = sl["invariant"]
        assert inv["chi2"] is not None and inv["state_psi"] is not None, (signs, k)
        ssc = inv["steady_state_check"]
        assert ssc["computed"] is True, (signs, k, ssc["reason"])
        assert ssc["own"]["all"]["n"] > 0, (signs, k)
    assert sr["slices"][0]["invariant"]["fit"]["status"] in ("converged", "converged_within_noise")


@pytest.mark.parametrize("signs", SIGNS[1:])
def test_series_invariant_quantities_identical(series_results, signs):
    """The mirror images give the same series, bit for bit: per slice the status, passes, solves, chi^2, |q| on axis,
    the carried state, the first-slice and filter fits and the steady-state check (its q_0 as |q_0|)."""
    r, b = series_results[signs], series_results[(1.0, 1.0)]
    assert r["truth"] == b["truth"], (signs, r["truth"], b["truth"])
    assert r["series"]["status"] == b["series"]["status"]
    for k, (x, y) in enumerate(zip(r["series"]["slices"], b["series"]["slices"])):
        for key in y["invariant"]:
            assert x["invariant"][key] == y["invariant"][key], (signs, k, key)


@pytest.mark.parametrize("signs", SIGNS)
def test_series_lab_outputs_carry_the_discharge_signs(series_results, signs):
    """The measured and fitted Ip and the lab loop voltage of every slice carry sign(Ip); the solved-frame loop
    voltage does not; the steady-state check's q_0 (the solver's signed q) carries sign(B_T)."""
    sip = signs[0]
    for x, y in zip(series_results[signs]["series"]["slices"], series_results[(1.0, 1.0)]["series"]["slices"]):
        lx, ly = ({k: float.fromhex(v) for k, v in d["lab"].items()} for d in (x, y))
        assert lx["ip_measured_A"] == sip * ly["ip_measured_A"] and sip * lx["ip_measured_A"] > 0
        assert lx["ip_fitted_A"] == sip * ly["ip_fitted_A"] and sip * lx["ip_fitted_A"] > 0
        assert lx["v_loop_lab"] == sip * ly["v_loop_lab"] and lx["v_loop"] == ly["v_loop"]
        # the steady-state check states the solver's signed q_0 (sign of B_T); its magnitude is compared above
        q0, q0b = lx["steady_state_check_q_0"], ly["steady_state_check_q_0"]
        assert q0 == signs[1] * q0b and np.sign(q0) == signs[1]


if __name__ == "__main__":
    (series_child if sys.argv[4:5] == ["series"] else child)(*sys.argv[1:4])
