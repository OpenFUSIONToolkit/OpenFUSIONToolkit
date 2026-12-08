#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Export solve: the final state of a kinetic fit solved once on a second (export) mesh

A kinetic fit iterates many solves on its own mesh.  The export solve takes the fit's FINAL solve state and solves
it ONCE on another mesh (usually finer at the pedestal), in the same profile form the fit's solves use, and the
equilibrium written for downstream codes is then that of the export mesh.  Nothing is fitted again: no consistency
passes, no bootstrap or fast-ion recomputation, no change of any solver setting.

The hand-off (:func:`capture_export_state`, all at full precision, never through g-file arrays):

* the inputs of the solve that set the final state (:func:`.forward.solve_inputs` of the fit's final snapshot): the
  ``<j_phi>`` table of the ``"jphi-linterp"`` current profile, the P' table, F0 and the targets Ip and pax;
* the fit's separatrix: :data:`N_SEPARATRIX_POINTS` points with psi_N = 1 found by bisection along rays from the
  O-point with the fit solver's own finite-element interpolation of psi; they are the isoflux points of the export
  solve, with the fit's own anchor weight;
* the fit's coil rows (coefficients, weights) with the target of every single-coil row set to that coil's fitted
  current (the vertical-stability-coil gauge row keeps its target), the coil bounds, the fitted coil currents and
  the vertical-stability-coil gains;
* psi of the fit's final state interpolated onto the export solver's nodes (the starting state of the solve only).

The export solve (:func:`setup_export_solver`, :func:`run_export_solve`): a new TokaMaker object on the export mesh
at the export finite-element order, the cut-cell option and the iteration limit of the fit's forward model, and its
nonlinear tolerance, relaxation and iteration limit checked equal to those of the fit's solves; then
``set_targets(Ip, pax)``, ``set_profiles(ffp jphi-linterp, pp linterp, foffset F0)``, the isoflux points, the coil
rows, bounds and currents, the starting psi, and ONE ``solve``.  Converged means converged as TokaMaker reports it;
a solve that is not converged is reported with the solver's message and is never repeated with other settings.

The export solve runs in the same process as the fit, on a second TokaMaker object: the TokaMaker objects are
independent instances (each holds its own mesh, finite-element space, settings and equilibrium); the one
process-wide solver setting is the print switch ``settings.pm``, which every TokaMaker object leaves on by default
(:func:`.forward.check_solver_output`).  The hand-off can also be written to and read from a file
(:func:`save_export_state`, :func:`load_export_state`; bit for bit).
'''
import json
import time

import numpy as np

from . import forward as _fw

#: Version of the export-state layout (:func:`save_export_state`).
EXPORT_STATE_VERSION = 1
#: Number of separatrix points handed to the export solve as isoflux points (rays from the O-point, equal angles;
#: the first ray points outward along the O-point's height: the outboard midplane).
N_SEPARATRIX_POINTS = 128
#: Bisection steps of the separatrix search (along a ray, after the first sampled crossing).
_N_BISECT = 40
#: Sampling of a ray from the O-point [m]: from, to, step.
_RAY_SAMPLES = (0.01, 1.6, 1e-3)
#: The array entries of an export state (the rest is JSON-ready metadata).
STATE_ARRAYS = ("jphi_x", "jphi_y", "pprime_x", "pprime_y", "separatrix", "psi_start")


class ExportSolveRefused(ValueError):
    '''The export solve cannot be set up from the given state and mesh (named reason).'''


def _psi_interpolator(gs):
    '''``(psi_n(points), psi_axis, psi_lcfs, interpolator)`` of the solver's present state: the solver's own
    finite-element interpolation of its nodal psi; the axis value is the ``psi_bounds`` entry closest to the
    interpolated psi at the O-point (no order of ``psi_bounds`` is assumed).'''
    psi_raw = np.ascontiguousarray(np.asarray(gs.get_psi(False), float))
    pint = gs.get_field_eval("eval", values=psi_raw)
    pa, pb = (float(v) for v in gs.psi_bounds)
    ro, zo = (float(v) for v in gs.o_point)
    p_o = float(pint.eval(np.array([[ro, zo]], float))[0, 0])
    p_axis, p_lcfs = (pa, pb) if abs(p_o - pa) < abs(p_o - pb) else (pb, pa)

    def psin(pts):
        return (pint.eval(np.asarray(pts, float))[:, 0] - p_axis) / (p_lcfs - p_axis)
    return psin, p_axis, p_lcfs, pint


def separatrix_points(gs, n=N_SEPARATRIX_POINTS):
    '''``(points (n, 2), record)``: psi_N = 1 on ``n`` rays from the solver's O-point at equal angles (the first
    along +R at the O-point's height), each located by sampling the ray and bisecting the first crossing with the
    solver's own interpolation of psi.  A ray without a crossing gives NaN (counted in the record).'''
    psin, p_axis, p_lcfs, _ = _psi_interpolator(gs)
    o = np.array([float(v) for v in gs.o_point])
    s = np.arange(*_RAY_SAMPLES)
    out = np.full((int(n), 2), np.nan)
    for i, a in enumerate(np.linspace(0.0, 2.0 * np.pi, int(n), endpoint=False)):
        d = np.array([np.cos(a), np.sin(a)])
        v = psin(o + s[:, None] * d)
        k = np.nonzero(v >= 1.0)[0]
        if k.size == 0 or k[0] == 0:
            continue
        lo, hi = s[k[0] - 1], s[k[0]]
        for _ in range(_N_BISECT):
            m = 0.5 * (lo + hi)
            if psin((o + m * d)[None, :])[0] >= 1.0:
                hi = m
            else:
                lo = m
        out[i] = o + 0.5 * (lo + hi) * d
    ok = np.isfinite(out[:, 0])
    rec = dict(n=int(n), n_failed=int(np.sum(~ok)), o_point=o.tolist(), psi_axis=p_axis, psi_lcfs=p_lcfs,
               psin_maxdev=(float(np.max(np.abs(psin(out[ok]) - 1.0))) if ok.any() else None),
               rule="psi_N = 1 by bisection along rays from the O-point at equal angles (the first along +R), the "
                    "solver's finite-element interpolation of psi")
    return out, rec


def _coil_rows(fm):
    '''The fit's coil rows ``[{"coffs", "target", "weight"}]`` and bounds, JSON-ready (forward model's rows).'''
    regs = [dict(coffs={str(k): float(v) for k, v in dict(r.coffs).items()}, target=float(r.target),
                 weight=float(r.weight)) for r in fm._coils["regs"]]
    bounds = {str(k): [float(x) for x in v] for k, v in dict(fm._coils["bounds"] or {}).items()}
    return regs, bounds


def capture_export_state(fm, snap, export_nodes):
    '''The hand-off of the fit's final state to the export solve (module docstring), at full precision.

    @param fm The fit's forward model (:class:`.forward.ForwardModel`); its solver is left at ``snap``
    @param snap The fit's final snapshot (:meth:`.forward.ForwardModel.snapshot`; it must carry the inputs of the
    solve that set it, :func:`.forward.solve_inputs`)
    @param export_nodes (n, 2) [m] node coordinates of the export solver (``TokaMaker.r[:, :2]`` after its set-up)
    @result dict: the arrays :data:`STATE_ARRAYS` (float64) and JSON-ready metadata
    '''
    inp = _fw.solve_inputs(snap)
    if inp is None:
        raise ExportSolveRefused("the fit's final snapshot carries no solve inputs (it was not taken by the forward "
                                 "model after a solve): no export state")
    fm.restore(snap)
    gs = fm.gs
    sep, sep_rec = separatrix_points(gs)
    if sep_rec["n_failed"]:
        raise ExportSolveRefused(f"{sep_rec['n_failed']} of {sep_rec['n']} rays from the O-point found no "
                                 "separatrix crossing: no isoflux points for the export solve")
    psin, _, _, pint = _psi_interpolator(gs)
    nodes = np.ascontiguousarray(np.asarray(export_nodes, float)[:, :2])
    psi0 = np.asarray(pint.eval(nodes)[:, 0], float).copy()
    bad = ~np.isfinite(psi0) | (np.abs(psi0) > 1e10) | (psi0 == 0.0)
    if bad.all():
        raise ExportSolveRefused("no node of the export mesh lies inside the fit's mesh: no starting psi")
    if bad.any():
        # export nodes outside the fit's mesh: the value of the nearest node inside it (starting state only)
        from scipy.spatial import cKDTree
        _, j = cKDTree(nodes[~bad]).query(nodes[bad])
        psi0[bad] = psi0[~bad][j]
    cur, _ = gs.get_coil_currents()
    regs, bounds = _coil_rows(fm)
    meta = dict(version=EXPORT_STATE_VERSION, foffset=float(inp["foffset"]), Ip=float(inp["Ip"]),
                pax=float(inp["pax"]), F0=float(fm.F0),
                coil_currents={str(k): float(v) for k, v in dict(cur).items()}, coil_regs=regs, coil_bounds=bounds,
                vsc={str(k): float(v) for k, v in dict(fm.settings.vsc).items()},
                isoflux_weight=float(fm._iso["weight"]), separatrix=sep_rec,
                solver_settings=dict(fm.expected_settings), lcfs_cut_cells=str(fm.settings.lcfs_cut_cells),
                cut_cells_in_effect=fm.cut_cells.get("in_effect"),
                solver_maxits=fm.settings.solver_maxits,
                psi_start=dict(n_nodes=int(nodes.shape[0]), n_outside_fit_mesh=int(np.sum(bad)),
                               rule="psi of the fit's final state at the export nodes (the fit solver's interpolation); "
                                    "nodes outside the fit's mesh take the nearest inside node's value"))
    return dict(jphi_x=np.array(inp["jphi_x"], float), jphi_y=np.array(inp["jphi_y"], float),
                pprime_x=np.array(inp["pprime_x"], float), pprime_y=np.array(inp["pprime_y"], float),
                separatrix=sep, psi_start=psi0, meta=meta)


def save_export_state(state, filename):
    '''Write an export state (:func:`capture_export_state`) to ``filename`` (numpy ``.npz``: the float64 arrays and
    the metadata as one JSON string; floats in JSON as their shortest exact representation): read back bit for bit
    by :func:`load_export_state`.'''
    arrays = {k: np.asarray(state[k], float) for k in STATE_ARRAYS}
    with open(filename, "wb") as fh:
        np.savez(fh, meta_json=np.array(json.dumps(state["meta"], sort_keys=True)), **arrays)


def load_export_state(filename):
    '''An export state written by :func:`save_export_state` (no pickled objects are read).'''
    with np.load(filename, allow_pickle=False) as z:
        state = {k: np.array(z[k], float) for k in STATE_ARRAYS}
        state["meta"] = json.loads(str(z["meta_json"]))
    if state["meta"].get("version") != EXPORT_STATE_VERSION:
        raise ExportSolveRefused(f"export state version {state['meta'].get('version')!r}, expected "
                                 f"{EXPORT_STATE_VERSION}")
    return state


def mesh_coil_names(mesh):
    '''The coil names of a mesh as ``load_gs_mesh`` returns them (sorted)'''
    from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
    return sorted(str(k) for k in dict(load_gs_mesh(mesh)[3]))


def setup_export_solver(env, mesh, fe_order, F0, vsc, lcfs_cut_cells, solver_maxits):
    '''A TokaMaker object on the export mesh ``mesh`` (``load_gs_mesh`` tuple) at ``fe_order``, with the fit's F0,
    vertical-stability-coil gains, cut-cell option and iteration limit (the forward model's own set-up calls).
    Returns ``(gs, record)``.'''
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    order = _fw.check_fe_order(fe_order)
    maxits = _fw.check_solver_maxits(solver_maxits)
    gs = TokaMaker(env)
    pts, lc, reg, coil_dict, cond_dict = mesh
    gs.setup_model(pts, lc, reg, cond_dict=cond_dict, coil_dict=coil_dict, order=order, F0=float(F0))
    gs.set_coil_vsc(dict(vsc))
    _fw.check_solver_output(gs)
    cut = _fw.configure_cut_cells(gs, lcfs_cut_cells, _fw.solver_build())
    if maxits is not None:
        gs.settings.maxits = int(maxits)
        gs.update_settings()
    return gs, dict(fe_order=order, n_nodes=int(gs.np), cut_cells=cut, solver_maxits=maxits)


def _settings(gs):
    g = gs.settings
    return dict(nl_tol=float(g.nl_tol), urf=float(g.urf), maxits=int(g.maxits))


def run_export_solve(gs, state):
    '''ONE solve of the export state on the export solver ``gs`` (:func:`setup_export_solver`), in the fit's profile
    form (module docstring).  Returns the record: ``converged`` (as TokaMaker reports it), ``error`` (the solver's
    message, None when converged), ``iterations``, ``final_residual`` and the residual history summary (from the
    solver's printed output), ``solver_settings`` (checked equal to the fit's), ``solve_wall_s``.'''
    meta = state["meta"]
    now = _settings(gs)
    want = {k: (int(v) if k == "maxits" else float(v)) for k, v in meta["solver_settings"].items()}
    if now != want:
        raise ExportSolveRefused(f"export solver settings {now} differ from the fit's {want}")
    names = sorted(str(k) for k in gs.coil_sets)
    if names != sorted(meta["coil_currents"]):
        raise ExportSolveRefused(f"the export mesh's coils {names} are not the fit mesh's "
                                 f"{sorted(meta['coil_currents'])}")
    gs.set_targets(Ip=float(meta["Ip"]), pax=float(meta["pax"]))
    gs.set_profiles(ffp_prof={"type": "jphi-linterp", "x": state["jphi_x"], "y": state["jphi_y"]},
                    foffset=float(meta["foffset"]),
                    pp_prof={"type": "linterp", "x": state["pprime_x"], "y": state["pprime_y"]})
    sep = np.ascontiguousarray(np.asarray(state["separatrix"], float))
    gs.set_isoflux_constraints(sep, weights=np.full(len(sep), float(meta["isoflux_weight"])))
    tot = meta["coil_currents"]
    regs = []
    for r in meta["coil_regs"]:
        nm = [k for k in r["coffs"] if k != "#VSC"]
        if len(nm) > 1:
            raise ExportSolveRefused(f"a coil row names more than one coil ({nm}): no fitted target for it")
        tgt = float(tot[nm[0]]) if nm else float(r["target"])
        regs.append(gs.coil_reg_term(dict(r["coffs"]), target=tgt, weight=float(r["weight"])))
    gs.set_coil_reg(reg_terms=regs)
    gs.set_coil_bounds(dict(meta["coil_bounds"]) or None)
    gs.set_coil_currents({k: float(v) for k, v in tot.items()})
    gs.set_psi(np.ascontiguousarray(state["psi_start"]), update_bounds=True)
    t0 = time.perf_counter()
    err, its = None, None
    with _fw.FortranStdout() as cap:
        try:
            res = gs.solve(return_its=True)
            its = int(res[1]) if isinstance(res, tuple) else None
        except Exception as exc:  # noqa: BLE001 -- the solver wrapper raises a plain Exception
            err = f"{type(exc).__name__}: {exc}"
    wall = time.perf_counter() - t0
    h = _fw.parse_history(cap.text)
    if err is None and not h["n_blocks"]:
        err = _fw.NO_SOLVER_HISTORY
    rec = dict(converged=err is None, error=err, iterations=its if its is not None else (h["n"] if h["ok"] else None),
               final_residual=(float(h["residuals"][-1]) if h["ok"] and h["residuals"] else None),
               history=_fw.summarize_history(h["residuals"] if h["ok"] else []), history_consistent=bool(h["ok"]),
               solver_settings=now, solve_wall_s=round(wall, 4),
               calls="set_targets(Ip, pax); set_profiles(ffp jphi-linterp, pp linterp, foffset); "
                     "set_isoflux_constraints(separatrix, fit's anchor weight); set_coil_reg(fit's rows, single-coil "
                     "targets = fitted currents); set_coil_bounds; set_coil_currents(fitted); set_psi(start); solve")
    if err is not None:
        rec["output_tail"] = cap.text[-3000:]
    return rec


def equilibrium_summary(gs):
    '''The quantities compared between the fit and the export: Ip, axis pressure, W, l_i ('iter' normalization),
    q_95 (TokaMaker's stats), q_0 (:func:`.fit.q_axis_record`) and the outboard-midplane separatrix radius (the first
    ray of :func:`separatrix_points`, at the O-point's height).'''
    from .fit import q_axis_record
    st = gs.get_stats(li_normalization="iter")
    q = q_axis_record(gs)
    sep, _ = separatrix_points(gs, n=4)
    return dict(Ip=float(st["Ip"]), P_ax=float(st["P_ax"]), W_MHD=float(st["W_MHD"]), l_i=float(st["l_i"]),
                q_95=float(st["q_95"]), q_0=(None if q.get("q0") is None else float(q["q0"])),
                R_sep_outboard_midplane=float(sep[0, 0]))


def summary_differences(fit, export):
    '''Export minus fit of every :func:`equilibrium_summary` entry (None where either is None); the separatrix
    radius in mm.'''
    out = {}
    for k in fit:
        a, b = fit[k], export.get(k)
        if a is None or b is None:
            out[k] = None
        elif k == "R_sep_outboard_midplane":
            out[k + "_mm"] = 1e3 * (b - a)
        else:
            out[k] = b - a
    return out


def write_kinetic_geqdsk(eq, filename, p_sep, orientation_record, pressure_factor=None, convention="facility",
                         **kwargs):
    '''! Write a kinetic equilibrium as a g-file (the writer of the fit's g-file and of the export's)

    The full pressure (``PRES`` = solver pressure + ``p_sep``, :func:`.pressure.save_full_pressure_eqdsk`) and, with
    ``convention='facility'``, the facility sign convention of the discharge's directions
    (:func:`.orientation.gfile_text_to_facility` with ``orientation_record``, the orientation record of the fit's
    forward rows, or a function without arguments that returns it: read only after the file is written, and only with
    the facility convention).  The file ends at the solver's surface psi_N = 1 - 1e-4 by default (``lcfs_pad`` and ``truncate_eq``
    of :func:`.pressure.save_full_pressure_eqdsk`, passed in ``kwargs``); the record's ``edge``
    (:func:`.pressure.gfile_edge_record`) states the two values and where the file ends.  Returns the record of the
    file.'''
    from . import orientation as _ori
    from . import pressure as _pressure
    rec = _pressure.save_full_pressure_eqdsk(eq, filename, p_sep, pressure_factor=pressure_factor, **kwargs)
    with open(filename, 'r', newline='') as fh:
        native = fh.read()
    rec = dict(rec, edge=_pressure.gfile_edge_record(native, eq.psi_bounds, rec['lcfs_pad'], rec['truncate_eq']))
    if convention == 'native':
        return dict(rec, convention='native')
    orient = _ori.Orientation.from_record(orientation_record() if callable(orientation_record) else orientation_record)
    text, frec = _ori.gfile_text_to_facility(native, orient)
    with open(filename, 'w', newline='') as fh:
        fh.write(text)
    return dict(rec, convention='facility', facility=frec)
