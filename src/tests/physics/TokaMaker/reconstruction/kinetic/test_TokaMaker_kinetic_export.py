#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: the export solve of a kinetic fit's final state on a second mesh (``TokaMaker.kinetic.export``).

Without the solver: the export state written to a file and read back is the same bit for bit; a snapshot without
solve inputs, a state of another layout version and the summary differences; the pin rows of the coils that have no
row and no bounds in the fit, as built and as handed to a stand-in export solver, and their record; the one retry
of the separatrix rays with the set rotated by half a spacing when a ray finds no crossing.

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


def _pin_meta():
    '''Coil metadata of an export state: E1 has a fitted row, H1 hard bounds, F1A and F9A (a coil of the
    vertical-stability coil) neither; plus the VSC gauge row.'''
    return dict(coil_currents={"E1": -1.8e4, "F1A": 2.5e5, "F9A": -1.0e5 / 3.0, "H1": 7.0},
                coil_regs=[dict(coffs={"E1": 1.0}, target=-1.79e4, weight=1.4e3),
                           dict(coffs={"#VSC": 1.0}, target=0.0, weight=1.0e2)],
                coil_bounds={"H1": [7.0 - 1e-3, 7.0 + 1e-3]}, vsc=dict(_VSC))


def test_export_pin_rows_hold_every_coil_without_row_or_bounds():
    '''export_pin_rows: one row per coil that has neither a single-coil row nor bounds, target = its fitted (total)
    current, weight 1/(mu0 EXPORT_PIN_SIGMA_A) (1 per ampere), the VSC gain as the #VSC coefficient of a coil of the
    vertical-stability coil; no row when every coil has a row or bounds.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    m = _pin_meta()
    rows = X.export_pin_rows(m)
    assert [r["coil"] for r in rows] == ["F1A", "F9A"]
    w = 1.0 / (4.0e-7 * np.pi * X.EXPORT_PIN_SIGMA_A)
    assert all(r["weight"] == pytest.approx(w, rel=1e-15) for r in rows)
    assert rows[0]["coffs"] == {"F1A": 1.0} and rows[0]["target"] == 2.5e5
    assert rows[1]["coffs"] == {"F9A": 1.0, "#VSC": 1.0} and rows[1]["target"] == -1.0e5 / 3.0
    assert rows[0]["weight"] * 4.0e-7 * np.pi * 1.0 == pytest.approx(1.0 / X.EXPORT_PIN_SIGMA_A, rel=1e-15)
    m["coil_regs"] = m["coil_regs"] + [dict(coffs={"F1A": 1.0}, target=0.0, weight=1.0),
                                       dict(coffs={"F9A": 1.0, "#VSC": 1.0}, target=0.0, weight=1.0)]
    assert X.export_pin_rows(m) == []


def test_held_export_solver_sets_up_once_and_puts_the_set_up_equilibrium_back():
    '''held_export_solver: the first export sets the solver up and keeps its equilibrium as set up; every later one
    gets the same solver with that equilibrium put back; a different set-up is refused.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    log = []

    class GS:
        def copy_eq(self):
            log.append("copy")
            return "eq0"

        def replace_eq(self, eq):
            log.append(("replace", eq))

    def setup():
        log.append("setup")
        return GS(), dict(order=3)

    held = {}
    got = [X.held_export_solver(held, ("m", "a"), setup) for _ in range(3)]
    assert log == ["setup", "copy", ("replace", "eq0"), ("replace", "eq0")]
    assert got[0][0] is got[1][0] is got[2][0]
    assert [g[1]["series_solver"]["built_at_this_export"] for g in got] == [True, False, False]
    assert [g[1]["series_solver"]["export_number"] for g in got] == [1, 2, 3] and got[0][1]["order"] == 3
    with pytest.raises(ValueError, match="set-up differs"):
        X.held_export_solver(held, ("m", "b"), setup)


def test_ray_angles_rotated_by_half_a_spacing():
    '''ray_angles: the unrotated set is the equal-angle set from 0 exactly as before; the rotated set is it plus pi/n.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    a = X.ray_angles(X.N_SEPARATRIX_POINTS)
    assert np.array_equal(a, np.linspace(0.0, 2.0 * np.pi, X.N_SEPARATRIX_POINTS, endpoint=False))
    b = X.ray_angles(X.N_SEPARATRIX_POINTS, rotated=True)
    assert np.allclose(b - a, np.pi / X.N_SEPARATRIX_POINTS, rtol=0, atol=1e-15)


def _large_device(a=2.5, wall=2.8, o=(6.2, 0.5)):
    '''A stand-in solver of a large device: psi = |x - o|^2 (O-point o, psi_N = 1 on a circle of radius a around it)
    inside a circular limiter of radius ``wall``; the toroidal current density is 1 - psi_N.'''
    o = np.asarray(o, float)

    class Eval:
        def __init__(self, f):
            self.f = f

        def eval(self, p):
            return self.f(np.asarray(p, float))[:, None]

    def field(kind, values=None):
        if values is psi:
            return Eval(lambda p: np.sum((p - o) ** 2, axis=1))
        return Eval(lambda p: 1.0 - np.sum((p - o) ** 2, axis=1) / a ** 2)
    t = np.linspace(0.0, 2.0 * np.pi, 400)
    psi = np.zeros(3)
    return SimpleNamespace(o_point=o, psi_bounds=(0.0, a ** 2), get_psi=lambda normalized=False: psi,
                           get_field_eval=field, calc_jtor_plasma=lambda: np.zeros(3),
                           lim_contours=[np.c_[o[0] + wall * np.cos(t), o[1] + wall * np.sin(t)]])


def test_rays_reach_the_separatrix_of_a_large_device():
    '''The separatrix rays and the outboard-midplane ray run to the limiter, not to a fixed length: on a device whose
    separatrix lies 2.5 m from the O-point every ray finds its crossing (to the bisection's precision), and the
    edge-current samples run up to it.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    gs = _large_device()
    sep, rec = X.separatrix_points(gs)
    assert rec["n_failed"] == 0
    assert np.allclose(np.hypot(sep[:, 0] - 6.2, sep[:, 1] - 0.5), 2.5, rtol=0, atol=1e-9)
    e = X.edge_current_peak(gs)
    assert e.get("error") is None and e["last_psi_n"] >= 1.0 - 1e-3 and e["R"] > 6.2 + 2.0


def _capture_mocks(monkeypatch, fail_first, fail_rotated):
    '''capture_export_state on stand-ins: separatrix_points returns NaN on the given rays of the first / rotated set;
    the calls (rotated or not) are collected.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    calls = []

    def sep(gs, n=X.N_SEPARATRIX_POINTS, rotated=False):
        calls.append(rotated)
        pts = np.ones((n, 2))
        for i in (fail_rotated if rotated else fail_first):
            pts[i] = np.nan
        nf = int(np.sum(~np.isfinite(pts[:, 0])))
        return pts, dict(n=n, n_failed=nf, rule="r", psi_axis=1.0, psi_lcfs=0.0)

    class Pint:
        def eval(self, p):
            return np.full((len(p), 1), 0.5)
    monkeypatch.setattr(X, "separatrix_points", sep)
    monkeypatch.setattr(X, "_psi_interpolator", lambda gs: (None, 1.0, 0.0, Pint()))
    monkeypatch.setattr(X._fw, "solve_inputs", lambda snap: dict(foffset=1.0, Ip=1.0, pax=1.0, jphi_x=[0, 1],
                                                                    jphi_y=[1, 0], pprime_x=[0, 1], pprime_y=[1, 0]))
    gs = SimpleNamespace(get_coil_currents=lambda: ({"F1A": 1.0}, None))
    fm = SimpleNamespace(restore=lambda s: None, gs=gs, _coils=dict(regs=[], bounds={}), F0=1.0,
                         settings=SimpleNamespace(vsc={}, lcfs_cut_cells="off", solver_maxits=None),
                         _iso=dict(weight=1.0), expected_settings=dict(nl_tol=1e-6), cut_cells={})
    return X, calls, (fm, object(), np.zeros((3, 2)))


def test_capture_retries_the_rotated_ray_set_once(monkeypatch):
    '''capture_export_state: all rays found -> one call, no retry entry (the path of before); a failed ray -> ONE
    retry with the rotated set, whose points are taken, and the record names the failed ray and its angle; a failed
    ray in the rotated set too -> refused as before.'''
    X, calls, args = _capture_mocks(monkeypatch, [], [])
    s = X.capture_export_state(*args)
    assert calls == [False] and "retry" not in s["meta"]["separatrix"]
    X, calls, args = _capture_mocks(monkeypatch, [90], [])
    s = X.capture_export_state(*args)
    assert calls == [False, True] and np.isfinite(s["separatrix"]).all()
    r = s["meta"]["separatrix"]["retry"]
    assert r["used_rotated_set"] and r["failed_rays_first_set"] == [dict(ray=90, angle_deg=253.125)]
    assert r["rotation_deg"] == pytest.approx(180.0 / X.N_SEPARATRIX_POINTS, rel=1e-12)
    X, calls, args = _capture_mocks(monkeypatch, [90], [17])
    with pytest.raises(X.ExportSolveRefused, match="1 of 128 rays from the O-point found no separatrix crossing"):
        X.capture_export_state(*args)
    assert calls == [False, True]


class _MockExportSolver:
    '''Stand-in for the export solver: records the coil rows handed to it; the solve leaves coil currents shifted
    by ``shift`` [A].'''

    def __init__(self, names, shift):
        self.settings = SimpleNamespace(nl_tol=1e-6, urf=0.2, maxits=40)
        self.coil_sets = {n: {} for n in names}
        self.shift, self.terms, self.calls = dict(shift), None, []

    def coil_reg_term(self, coffs, target=0.0, weight=1.0):
        return SimpleNamespace(coffs=dict(coffs), target=float(target), weight=float(weight))

    def set_coil_reg(self, reg_terms=None):
        self.terms = list(reg_terms)

    def set_coil_currents(self, cur):
        self.cur = dict(cur)

    def get_coil_currents(self):
        return {k: v + self.shift.get(k, 0.0) for k, v in self.cur.items()}, None

    def solve(self, return_its=False):
        return 0, 3

    def __getattr__(self, name):          # set_targets, set_profiles, set_isoflux_constraints, set_coil_bounds, set_psi
        if name.startswith("set_"):
            return lambda *a, **k: self.calls.append(name)
        raise AttributeError(name)


def test_run_export_solve_adds_the_pin_rows_and_records_them(monkeypatch):
    '''run_export_solve: the fit's rows first, unchanged except single-coil targets = fitted currents, then the pin
    rows of export_pin_rows; the record names the pinned coils, the rule and weight, every coil's export minus fitted
    current and the pinned coils' largest departure.  With every coil covered by a row or bounds, the rows handed to
    the solver are exactly the fit's rows (no pin row).'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    monkeypatch.setattr(X._fw, "parse_history",
                        lambda text: dict(ok=True, residuals=[1e-7], n=3, n_blocks=1))
    s = _state(np.random.default_rng(517))
    s["meta"].update(_pin_meta())
    gs = _MockExportSolver(s["meta"]["coil_currents"], shift={"F1A": 0.25, "E1": -3.0, "F9A": -0.5})
    rec = X.run_export_solve(gs, s)
    assert rec["converged"] and rec["iterations"] == 3
    t = gs.terms
    assert len(t) == 4 and t[0].coffs == {"E1": 1.0} and t[0].target == -1.8e4 and t[0].weight == 1.4e3
    assert t[1].coffs == {"#VSC": 1.0} and t[1].target == 0.0 and t[1].weight == 1.0e2
    pins = X.export_pin_rows(s["meta"])
    assert [(x.coffs, x.target, x.weight) for x in t[2:]] == [(p["coffs"], p["target"], p["weight"]) for p in pins]
    cp = rec["coil_pins"]
    assert cp["pinned"] == ["F1A", "F9A"] and cp["vsc_aware"] == ["F9A"] and cp["rule"] == X.EXPORT_PIN_RULE
    assert cp["equivalent_sigma_A"] == X.EXPORT_PIN_SIGMA_A and cp["weight"] == pins[0]["weight"]
    assert cp["max_abs_change_A"] == pytest.approx(0.5, abs=1e-9)
    ch = rec["coil_change_A"]
    assert ch["by_coil"]["E1"] == pytest.approx(-3.0, abs=1e-9) and ch["max_abs"] == pytest.approx(3.0, abs=1e-9)
    # every coil covered: the rows are the fit's rows, nothing added
    s["meta"]["coil_regs"] = s["meta"]["coil_regs"] + [dict(coffs={"F1A": 1.0}, target=0.0, weight=2.0),
                                                       dict(coffs={"F9A": 1.0, "#VSC": 1.0}, target=0.0, weight=3.0)]
    gs2 = _MockExportSolver(s["meta"]["coil_currents"], shift={})
    rec2 = X.run_export_solve(gs2, s)
    assert [(x.coffs, x.weight) for x in gs2.terms] == [(r["coffs"], r["weight"]) for r in s["meta"]["coil_regs"]]
    assert rec2["coil_pins"]["pinned"] == [] and rec2["coil_pins"]["max_abs_change_A"] is None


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
    # one export solver for several export solves (a time series, held_export_solver): the state, another state (Ip
    # target 0.2 % higher), the state again on the held solver; the other state also on a newly set-up solver
    def setup():
        return X.setup_export_solver(env, load_gs_mesh(B.MESH), 3, fm.F0, _VSC, fm.settings.lcfs_cut_cells,
                                     fm.settings.solver_maxits)

    def run(gs_h, st):
        sol = X.run_export_solve(gs_h, st)
        return dict(converged=sol["converged"], iterations=sol["iterations"],
                    final_residual=None if sol["final_residual"] is None else float(sol["final_residual"]).hex(),
                    psi_sha=_sha(gs_h.get_psi(False)) if sol["converged"] else None)

    held = {}
    gs_h, _ = X.held_export_solver(held, "test_mesh_o3", setup)
    state = X.capture_export_state(fm, snap, np.asarray(gs_h.r)[:, :2])
    other = dict(state, meta=dict(state["meta"], Ip=1.002 * state["meta"]["Ip"]))
    seq = [run(gs_h, state)]
    for st in (other, state):
        seq.append(run(X.held_export_solver(held, "test_mesh_o3", setup)[0], st))
    rec["held"] = dict(sequence=seq, other_new_solver=run(setup()[0], other))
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
def test_held_export_solver_is_the_newly_set_up_solver_bit_for_bit(live):
    '''One export solver for several export solves (held_export_solver): each solve is bit for bit the solve on a
    newly set-up solver -- the first (the fresh export above), another state after it, and the first state again.'''
    fit, _ = live
    h, r = fit["held"], fit["runs"]["test_mesh_o3"]
    keys = ("converged", "iterations", "final_residual", "psi_sha")
    first, other, again = h["sequence"]
    assert first["converged"] and other["converged"]
    assert [first[k] for k in keys[1:]] == [r[k] for k in keys[1:]]
    assert again == first
    assert other == h["other_new_solver"] and other["psi_sha"] != first["psi_sha"]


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
