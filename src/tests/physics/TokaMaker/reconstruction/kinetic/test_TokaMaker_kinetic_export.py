#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: the export solve of a kinetic fit's final state on a second mesh (``TokaMaker.kinetic.export``).

Without the solver: the export state written to a file and read back is the same bit for bit; a snapshot without
solve inputs, a state of another layout version and the summary differences.

With the solver (slow; one child interpreter per run, ``OFT_env`` being a per-process singleton): the in-code
synthetic L-mode slice of ``kinetic_fit_testing`` solved once by the forward model in generation mode on a coarse
DIII-D-like mesh built in code (``kinetic_fit_testing.coarse_mesh``, finite elements of order 2) stands for a fit's
final state.  Checked:

(a) the forward model's snapshot carries the inputs of that solve exactly as they were handed to TokaMaker (the
    ``<j_phi>`` table, the P' table, F0, Ip and pax);
(b) the export solve on the registered DIII-D-like test mesh (``DIIID_mesh.h5``) at order 3, in the same process on
    a second TokaMaker object, converges; Ip of the export equals the target to the solver's tolerance;
(c) the same export solve in a NEW process from the state file (``save_export_state`` / ``load_export_state``) gives
    the same solution bit for bit (flux on the nodes, iterations, final residual): running the export in the fit's
    process on a second TokaMaker object changes nothing;
(d) the export of the state on the coarse mesh itself at order 2 (the fit's own mesh and order) reproduces the
    state's Ip, axis pressure, W and l_i closely (bounds: the measured values times 2, :data:`SAME_MESH_BOUNDS`;
    the start differs from the state at the mesh's boundary nodes, where the interpolation gives no value and the
    nearest inside node's value is used).

Regression and consistency checks of a synthetic case, not physics results.
"""
import hashlib
import json
import os
import sys
from types import SimpleNamespace

import numpy as np
import pytest

import kinetic_fit_testing as B

_VSC = {"F9A": 1.0, "F9B": -1.0}
#: measured on this fixture (export on the fit's own coarse mesh and order): |relative difference| of Ip, axis
#: pressure and W and |difference| of l_i, export minus state (2.2e-10, 3.2e-16, 9.0e-8, 6.7e-8); the bounds are
#: twice the measured values
SAME_MESH_BOUNDS = dict(Ip=4.4e-10, P_ax=6.4e-16, W_MHD=1.8e-7)
SAME_MESH_LI_BOUND = 1.4e-7


def _sha(a):
    return hashlib.sha256(np.ascontiguousarray(np.asarray(a, dtype=float)).tobytes()).hexdigest()


# ------------------------------------------------------------------------------------------------ no solver
def _state(rng):
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    x = np.r_[0.0, np.sort(rng.uniform(0, 1, 40)), 1.0]
    return dict(jphi_x=x, jphi_y=rng.normal(size=x.size) * 1e6, pprime_x=x.copy(), pprime_y=rng.normal(size=x.size),
                separatrix=rng.uniform(1, 2, (X.N_SEPARATRIX_POINTS, 2)), psi_start=rng.normal(size=1000),
                meta=dict(version=X.EXPORT_STATE_VERSION, foffset=-3.4 + 1e-15 / 3, Ip=1.0e6 / 3.0, pax=1.0 / 7.0,
                          F0=-3.4, coil_currents={"F1A": 1.0 / 3.0, "F9B": -2.0 / 7.0},
                          coil_regs=[dict(coffs={"F1A": 1.0}, target=0.1, weight=1.0 / 3.0)], coil_bounds={},
                          vsc=dict(_VSC), isoflux_weight=1.0e3 / 7.0,
                          solver_settings=dict(nl_tol=1e-6, urf=0.2, maxits=40)))


def test_state_round_trip_is_exact(tmp_path):
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    s = _state(np.random.default_rng(406))
    p = str(tmp_path / "state.npz")
    X.save_export_state(s, p)
    r = X.load_export_state(p)
    for k in X.STATE_ARRAYS:
        assert r[k].dtype == np.float64 and r[k].shape == s[k].shape and _sha(r[k]) == _sha(s[k])
    assert r["meta"] == s["meta"]
    assert all(float(a).hex() == float(b).hex() for a, b in ((r["meta"]["foffset"], s["meta"]["foffset"]),
                                                             (r["meta"]["Ip"], s["meta"]["Ip"])))
    s["meta"]["version"] = X.EXPORT_STATE_VERSION + 1
    X.save_export_state(s, p)
    with pytest.raises(X.ExportSolveRefused, match="version"):
        X.load_export_state(p)


def test_snapshot_without_solve_inputs_is_refused():
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    with pytest.raises(X.ExportSolveRefused, match="carries no solve inputs"):
        X.capture_export_state(SimpleNamespace(), SimpleNamespace(), np.zeros((3, 2)))


def test_summary_differences():
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    a = dict(Ip=1.0e6, P_ax=1.0e5, W_MHD=1.0e6, l_i=1.0, q_95=4.0, q_0=None, R_sep_outboard_midplane=2.25)
    b = dict(a, Ip=1.0e6 + 1.0, q_0=1.1, R_sep_outboard_midplane=2.2501)
    d = X.summary_differences(a, b)
    assert d["Ip"] == 1.0 and d["q_0"] is None and d["P_ax"] == 0.0
    assert d["R_sep_outboard_midplane_mm"] == pytest.approx(0.1, rel=1e-9)
def test_score_state_scores_the_given_solver(monkeypatch):
    '''score_state (the export re-score's evaluation): the fit's residual_vector on the forward model's own solver
    (gs None) or on another solver, with the forward model's orientation map; chi^2 by group and in total as the fit
    forms them (the loop offset's prior row kept apart).'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as F
    seen = []

    class Tab:
        excluded, notes = {}, ["n"]

        def residual(self, g):
            return {"ip": np.array([2.0]), "mse": np.array([1.0, -1.0, 3.0])}[g]

        def used(self, g):
            return np.ones(1 if g == "ip" else 3, bool)

    def score(eq, ms, groups=None, orientation=None):
        seen.append((eq, tuple(groups), orientation))
        return Tab()
    monkeypatch.setattr(F, "score", score)
    monkeypatch.setattr(F, "flux_offset_record", lambda tab: None)
    grp = SimpleNamespace(labels=["a", "b", "c"])
    fm = SimpleNamespace(gs="fitgs", ms=SimpleNamespace(groups={"mse": grp, "ip": SimpleNamespace(labels=["ip"])}),
                         rows_record={"coils": {"per_coil": {}}}, score_map=lambda: {"sign_ip": -1.0})
    a = F.score_state(fm, F.FitSettings(), ["ip", "mse"])
    b = F.score_state(fm, F.FitSettings(), ["ip", "mse"], gs="exportgs")
    assert [s[0] for s in seen] == ["fitgs", "exportgs"] and all(s[2] == {"sign_ip": -1.0} for s in seen)
    assert a["by_group"] == {"ip": 4.0, "mse": 11.0} and a["data"] == 15.0 and a["n_data"] == 4
    assert a["index"] == [["ip", "ip"], ["mse", "a"], ["mse", "b"], ["mse", "c"]] and a == b


# ------------------------------------------------------------------------------------------------ live (child)
def _summary_json(s):
    return {k: (None if v is None else float(v)) for k, v in s.items()}


def child_fit(out):
    """A forward solve on the coarse mesh (the stand-in fit), its snapshot's inputs, the export in this process on
    the test mesh at order 3 (state file written) and on the coarse mesh at order 2."""
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    env = OFT_env(nthreads=1)
    coarse = B.coarse_mesh(os.path.join(os.getcwd(), "coarse_mesh.h5"))
    fm = FW.ForwardModel(load_gs_mesh(coarse), B.R0 * B.B0, None, B.lmode_boundary(),
                         settings=FW.ForwardSettings(vsc=dict(_VSC)), oft_env=env, case_id="export", ip=B.IP,
                         generation_coil_reg=1e-2)
    rz = np.array([(B.R0 + dr, z) for dr, z in B.LCFS])
    a = 0.5 * (rz[:, 0].max() - rz[:, 0].min())
    fm.gs.init_psi(0.5 * (rz[:, 0].max() + rz[:, 0].min()), 0.0, a, 0.5 * (rz[:, 1].max() - rz[:, 1].min()) / a, 0.3)
    pn, ne, te, ni, ti, zeff = B.lmode_kinetics()
    xj = np.linspace(0.0, 1.0, 129)
    pk = B.EC * (np.interp(xj, pn, ne) * np.interp(xj, pn, te) + np.interp(xj, pn, ni) * np.interp(xj, pn, ti))
    jj = 1e6 * B.prof(xj, B.JPHI)
    res = fm.solve((xj, jj), (xj, pk), label="stand-in fit")
    rec = dict(fit_converged=bool(res.converged))
    snap = fm.snapshot()
    inp = FW.solve_inputs(snap)
    from OpenFUSIONToolkit.TokaMaker.kinetic import pressure as P
    base = P.solver_inputs(xj, pk, pprime=P.pressure_gradient(xj, pk), separatrix_pressure=fm.settings.separatrix_pressure)
    rec["inputs_exact"] = bool(inp is not None and _sha(inp["jphi_x"]) == _sha(xj) and _sha(inp["jphi_y"]) == _sha(jj)
                               and _sha(inp["pprime_x"]) == _sha(xj) and _sha(inp["pprime_y"]) == _sha(base["pprime"])
                               and inp["Ip"] == abs(B.IP) and inp["pax"] == float(base["pax"])
                               and inp["foffset"] == B.R0 * B.B0)
    fit_sum = X.equilibrium_summary(fm.gs)
    rec["fit"] = _summary_json(fit_sum)
    runs = {}
    for tag, mesh, order in (("test_mesh_o3", B.MESH, 3), ("own_mesh_o2", coarse, 2)):
        gs_x, srec = X.setup_export_solver(env, load_gs_mesh(mesh), order, fm.F0, _VSC, fm.settings.lcfs_cut_cells,
                                           fm.settings.solver_maxits)
        state = X.capture_export_state(fm, snap, np.asarray(gs_x.r)[:, :2])
        if tag == "test_mesh_o3":
            X.save_export_state(state, os.path.join(os.getcwd(), "state.npz"))
        sol = X.run_export_solve(gs_x, state)
        r = dict(converged=sol["converged"], error=sol["error"], iterations=sol["iterations"],
                 final_residual=None if sol["final_residual"] is None else float(sol["final_residual"]).hex(),
                 n_nodes=srec["n_nodes"], outside=state["meta"]["psi_start"]["n_outside_fit_mesh"])
        if sol["converged"]:
            r["psi_sha"] = _sha(gs_x.get_psi(False))
            r["export"] = _summary_json(X.equilibrium_summary(gs_x))
        runs[tag] = r
    rec["runs"] = runs
    with open(out, "w") as fh:
        json.dump(rec, fh, indent=1)


def child_replay(out, state_file):
    """The export of the state file on the test mesh at order 3 in a new process."""
    from OpenFUSIONToolkit import OFT_env
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    env = OFT_env(nthreads=1)
    state = X.load_export_state(state_file)
    m = state["meta"]
    gs_x, srec = X.setup_export_solver(env, load_gs_mesh(B.MESH), 3, m["F0"], m["vsc"], m["lcfs_cut_cells"],
                                       m["solver_maxits"])
    sol = X.run_export_solve(gs_x, state)
    r = dict(converged=sol["converged"], error=sol["error"], iterations=sol["iterations"],
             final_residual=None if sol["final_residual"] is None else float(sol["final_residual"]).hex(),
             n_nodes=srec["n_nodes"])
    if sol["converged"]:
        r["psi_sha"] = _sha(gs_x.get_psi(False))
    with open(out, "w") as fh:
        json.dump(r, fh, indent=1)


@pytest.fixture(scope="module")
def live(tmp_path_factory):
    d = tmp_path_factory.mktemp("kinetic_export")
    try:
        fit = B.run_child(__file__, d, args=("fit",), timeout=3600)
        d2 = tmp_path_factory.mktemp("kinetic_export_replay")
        replay = B.run_child(__file__, d2, args=("replay", os.path.join(str(d), "state.npz")), timeout=3600)
    except RuntimeError as exc:
        pytest.fail(str(exc))
    return fit, replay


@pytest.mark.slow
def test_snapshot_carries_the_solve_inputs(live):
    fit, _ = live
    assert fit["fit_converged"] and fit["inputs_exact"]


@pytest.mark.slow
def test_export_on_another_mesh_converges(live):
    fit, _ = live
    r = fit["runs"]["test_mesh_o3"]
    assert r["converged"] and r["error"] is None and r["iterations"] >= 1
    assert abs(r["export"]["Ip"] - fit["fit"]["Ip"]) / fit["fit"]["Ip"] < 1e-4


@pytest.mark.slow
def test_export_in_a_new_process_is_the_same_bit_for_bit(live):
    fit, replay = live
    r = fit["runs"]["test_mesh_o3"]
    assert replay["converged"] and replay["n_nodes"] == r["n_nodes"]
    assert (replay["psi_sha"], replay["iterations"], replay["final_residual"]) == \
        (r["psi_sha"], r["iterations"], r["final_residual"])


@pytest.mark.slow
def test_export_on_the_fits_own_mesh_reproduces_it(live):
    fit, _ = live
    r = fit["runs"]["own_mesh_o2"]
    assert r["converged"]
    for k, bound in SAME_MESH_BOUNDS.items():
        assert abs(r["export"][k] - fit["fit"][k]) / abs(fit["fit"][k]) < bound, k
    assert abs(r["export"]["l_i"] - fit["fit"]["l_i"]) < SAME_MESH_LI_BOUND


if __name__ == "__main__":
    if sys.argv[2] == "fit":
        child_fit(sys.argv[1])
    else:
        child_replay(sys.argv[1], sys.argv[3])
