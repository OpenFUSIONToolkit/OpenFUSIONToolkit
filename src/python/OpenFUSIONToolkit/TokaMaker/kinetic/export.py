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
  solve, with the fit's own anchor weight.  When a ray finds no crossing (it runs through an X-point within solver
  precision and turns into the private-flux region without reaching psi_N = 1), the whole ray set is taken ONCE
  more rotated by half a ray spacing; if a ray of the rotated set fails too, the state is refused.  The record of
  the separatrix then names the failed rays and their angles (``retry``); a state whose rays all succeed takes
  exactly the path it took before (no retry, no ``retry`` entry);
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

Every coil is held at its fitted current in the export (nothing is fitted again): a coil with a single-coil row in
the fit keeps that row (target = its fitted current), a coil with hard bounds in the fit keeps them, and every other
coil (role ``"free"`` in the fit: no row, no bounds) gets a pin row at its fitted current (:func:`export_pin_rows`,
:data:`EXPORT_PIN_SIGMA_A`).  Without the pin rows the separatrix isoflux rows, which are flux differences, leave such
coils free along directions that add a nearly uniform flux; a small isoflux residual from the change of mesh then
moves them by kA and shifts the flux of the whole export.

The export solve runs in the same process as the fit, on a second TokaMaker object: the TokaMaker objects are
independent instances (each holds its own mesh, finite-element space, settings and equilibrium); the one
process-wide solver setting is the print switch ``settings.pm``, which every TokaMaker object leaves on by default
(:func:`.forward.check_solver_output`).  The hand-off can also be written to and read from a file
(:func:`save_export_state`, :func:`load_export_state`; bit for bit).

Records of the exported state (steer nothing): :func:`state_record` (l_i, q0, q_min, the edge-current peak of
:func:`edge_current_peak`, the outboard-midplane separatrix) for the fit-mesh and export states side by side; the
front end re-scores the export equilibrium against the fit's own data rows (:func:`.fit.score_state`).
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
#: Sampling of a ray from the O-point [m]: from and step; the ray ends one step beyond the farthest limiter point
#: from the O-point (:func:`_ray_end`), so a crossing anywhere inside the limiter is sampled on any device.
_RAY_SAMPLES = (0.01, 1e-3)
#: The array entries of an export state (the rest is JSON-ready metadata).
STATE_ARRAYS = ("jphi_x", "jphi_y", "pprime_x", "pprime_y", "separatrix", "psi_start")
#: Equivalent sigma [A] of the export's pin rows (:func:`export_pin_rows`): weight = 1 / (mu0 sigma), the form of the
#: fit's measurement rows of "fitted" coils (``lambda / (mu0 sigma)``), so a pin row contributes 1 per ampere of
#: departure from the fitted current.  Grounds: (1) stiff against the rest of the coil solve: the fit's E-coil rows
#: (sigma of several hundred A) contribute about 2e-3 per ampere and the largest singular value of the separatrix
#: isoflux rows was measured at about 1.4e-2 per ampere on a free-F-coil slice, so a pinned coil is about 70 times
#: stiffer than anything else in the solve and the isoflux residual of a mesh change is taken up by the coils with
#: measurement rows; (2) conditioning: a pin row at about this stiffness (1.26 per ampere) brought the condition
#: number of the coil solve on that slice from 5.1e4 (pinned coils free) to 2.3e3, while a pin as stiff as the 1 mA
#: bounds of "held" coils (sigma 1 mA) would raise it about a thousandfold in the unregularized normal equations of
#: the solve.  The departure of each coil from its fitted current is recorded after the solve.
EXPORT_PIN_SIGMA_A = 1.0
#: Rule of the pin rows (stated in the record).
EXPORT_PIN_RULE = ("every coil with no single-coil row and no bounds in the fit's coil solve gets a row at its fitted "
                   "(total) current, weight 1/(mu0 EXPORT_PIN_SIGMA_A); the row acts on the coil's total current "
                   "including its share of the vertical-stability coil (coefficient = its gain), as the fit's rows of "
                   "fitted coils do")


def export_pin_rows(meta):
    '''The pin rows of the export solve (module docstring): ``[{"coil", "coffs", "target", "weight"}]`` for every coil
    of ``meta["coil_currents"]`` that no single-coil row of ``meta["coil_regs"]`` names and ``meta["coil_bounds"]``
    does not bound, in sorted coil order; target = the coil's fitted current, weight = 1/(mu0
    :data:`EXPORT_PIN_SIGMA_A`), coefficients ``{coil: 1}`` plus ``{"#VSC": gain}`` for a coil of the
    vertical-stability coil (``meta["vsc"]``).'''
    named = set()
    for r in meta["coil_regs"]:
        named.update(k for k in r["coffs"] if k != "#VSC")
    held = set(meta.get("coil_bounds") or {})
    vsc = {str(k): float(v) for k, v in dict(meta.get("vsc") or {}).items()}
    w = 1.0 / (_fw.MU0 * EXPORT_PIN_SIGMA_A)
    rows = []
    for n in sorted(str(k) for k in meta["coil_currents"]):
        if n in named or n in held:
            continue
        coffs = {n: 1.0}
        if vsc.get(n, 0.0) != 0.0:
            coffs["#VSC"] = vsc[n]
        rows.append(dict(coil=n, coffs=coffs, target=float(meta["coil_currents"][n]), weight=w))
    return rows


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


def _ray_end(gs, o, step):
    '''End [m] of a ray from the point ``o``: one ``step`` beyond the farthest point of the solver's limiter
    contours (``lim_contours``; the mesh nodes when it has none).  psi_N = 1 lies inside the limiter, so every
    crossing a ray can have is sampled, whatever the size of the device.'''
    contours = [np.asarray(c, float)[:, :2] for c in (getattr(gs, "lim_contours", None) or []) if len(c)]
    pts = np.vstack(contours) if contours else np.asarray(gs.r, float)[:, :2]
    return float(np.max(np.hypot(pts[:, 0] - o[0], pts[:, 1] - o[1]))) + step


def ray_angles(n=N_SEPARATRIX_POINTS, rotated=False):
    '''The ray angles [rad] of :func:`separatrix_points`: ``n`` equal angles from 0 (along +R), or with
    ``rotated`` the same set turned by half a ray spacing (pi / n).'''
    a = np.linspace(0.0, 2.0 * np.pi, int(n), endpoint=False)
    return a + np.pi / int(n) if rotated else a


def separatrix_points(gs, n=N_SEPARATRIX_POINTS, rotated=False):
    '''``(points (n, 2), record)``: psi_N = 1 on ``n`` rays from the solver's O-point at equal angles (the first
    along +R at the O-point's height; with ``rotated`` the set is turned by half a ray spacing,
    :func:`ray_angles`), each located by sampling the ray and bisecting the first crossing with the solver's own
    interpolation of psi.  A ray without a crossing gives NaN (counted in the record).'''
    psin, p_axis, p_lcfs, _ = _psi_interpolator(gs)
    o = np.array([float(v) for v in gs.o_point])
    s = np.arange(_RAY_SAMPLES[0], _ray_end(gs, o, _RAY_SAMPLES[1]), _RAY_SAMPLES[1])
    out = np.full((int(n), 2), np.nan)
    for i, a in enumerate(ray_angles(n, rotated)):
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


def _failed_rays(sep, rotated):
    a = ray_angles(len(sep), rotated)
    return [dict(ray=int(i), angle_deg=float(np.degrees(a[i]))) for i in np.nonzero(~np.isfinite(sep[:, 0]))[0]]


def _rotated_separatrix(gs, sep, sep_rec):
    '''The ONE retry of the separatrix with the ray set rotated by half a ray spacing (module docstring); refuses
    when a ray of the rotated set fails too.  Returns the rotated points and their record with ``retry`` (the failed
    rays of the first set, with angles, and the rule).'''
    first = _failed_rays(sep, False)
    sep2, rec2 = separatrix_points(gs, n=sep_rec["n"], rotated=True)
    if rec2["n_failed"]:
        raise ExportSolveRefused(f"{sep_rec['n_failed']} of {sep_rec['n']} rays from the O-point found no "
                                 "separatrix crossing: no isoflux points for the export solve (the ray set rotated "
                                 f"by half a spacing failed too: {rec2['n_failed']} rays, "
                                 f"{_failed_rays(sep2, True)}; first set: {first})")
    rec2["retry"] = dict(used_rotated_set=True, rotation_deg=float(np.degrees(np.pi / sep_rec["n"])),
                         failed_rays_first_set=first,
                         rule="a ray of the first set found no crossing; the whole set was taken once more rotated "
                              "by half a ray spacing, and every ray of the rotated set found its crossing")
    return sep2, rec2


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
        sep, sep_rec = _rotated_separatrix(gs, sep, sep_rec)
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


def setup_export_solver(env, mesh, order, F0, vsc, lcfs_cut_cells, solver_maxits):
    '''A TokaMaker object on the export mesh ``mesh`` (``load_gs_mesh`` tuple) at ``order``, with the fit's F0,
    vertical-stability-coil gains, cut-cell option and iteration limit (the forward model's own set-up calls).
    Returns ``(gs, record)``.'''
    from OpenFUSIONToolkit.TokaMaker import TokaMaker
    order = _fw.check_fe_order(order)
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
    return gs, dict(order=order, n_nodes=int(gs.np), cut_cells=cut, solver_maxits=maxits)


#: How a time series holds its export solver (:func:`held_export_solver`; ``series_solver`` of the set-up record).
HELD_EXPORT_SOLVER_RULE = ("one export solver for the export solves of a time series: the TokaMaker object on the "
                           "export mesh is set up at the first export and its equilibrium as set up is kept; every "
                           "later export puts that equilibrium back (replace_eq) before its own calls, so each export "
                           "solve starts from the state of a newly set-up solver (F0 enters with each solve's "
                           "profiles, as in every export)")


def held_export_solver(held, key, setup):
    '''One export solver for several export solves (a time series, :data:`HELD_EXPORT_SOLVER_RULE`).

    @param held A dict kept by the caller over the exports (empty at the first)
    @param key The set-up's arguments (mesh, order, VSC gains, cut cells, iteration limit); a different key on a later
    export is refused (ValueError)
    @param setup Called once, at the first export: returns ``(gs, record)`` (:func:`setup_export_solver`)
    @result ``(gs, record)``: the solver, its equilibrium as set up (put back on every later export), and the set-up
    record with ``series_solver`` (built at this export or not, the export's number, the rule)
    '''
    built = "gs" not in held
    if built:
        gs, rec = setup()
        held.update(key=key, gs=gs, record=rec, eq0=gs.copy_eq(), n=0)
    elif held["key"] != key:
        raise ValueError("held export solver: the set-up differs from the one the solver was built with")
    else:
        held["gs"].replace_eq(held["eq0"])
    held["n"] += 1
    return held["gs"], dict(held["record"], series_solver=dict(built_at_this_export=built, export_number=held["n"],
                                                               rule=HELD_EXPORT_SOLVER_RULE))


def _settings(gs):
    g = gs.settings
    return dict(nl_tol=float(g.nl_tol), urf=float(g.urf), maxits=int(g.maxits))


def run_export_solve(gs, state):
    '''ONE solve of the export state on the export solver ``gs`` (:func:`setup_export_solver`), in the fit's profile
    form (module docstring).  Returns the record: ``converged`` (as TokaMaker reports it), ``error`` (the solver's
    message, None when converged), ``iterations``, ``final_residual`` and the residual history summary (from the
    solver's printed output), ``solver_settings`` (checked equal to the fit's), ``solve_wall_s``, ``coil_pins`` (the
    pin rows of :func:`export_pin_rows`: rule, weight, pinned coils, their largest departure from the fitted current
    after the solve) and ``coil_change_A`` (every coil's export minus fitted current; records only).'''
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
    pins = export_pin_rows(meta)
    for p in pins:
        regs.append(gs.coil_reg_term(dict(p["coffs"]), target=p["target"], weight=p["weight"]))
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
                     "targets = fitted currents; pin rows of the coils without row or bounds); set_coil_bounds; "
                     "set_coil_currents(fitted); set_psi(start); solve")
    rec["coil_pins"] = dict(rule=EXPORT_PIN_RULE, equivalent_sigma_A=EXPORT_PIN_SIGMA_A,
                            weight=(pins[0]["weight"] if pins else 1.0 / (_fw.MU0 * EXPORT_PIN_SIGMA_A)),
                            pinned=[p["coil"] for p in pins],
                            vsc_aware=[p["coil"] for p in pins if "#VSC" in p["coffs"]])
    rec["coil_change_A"] = _coil_change(gs, tot) if err is None else None
    if rec["coil_change_A"] is not None and "error" not in rec["coil_change_A"]:
        ch = rec["coil_change_A"]["by_coil"]
        rec["coil_pins"]["max_abs_change_A"] = (max(abs(ch[n]) for n in rec["coil_pins"]["pinned"])
                                                if pins else None)
    if err is not None:
        rec["output_tail"] = cap.text[-3000:]
    return rec


def _coil_change(gs, fitted):
    '''RECORD that steers nothing: each coil's (total) current after the export solve minus its fitted current [A],
    and the largest absolute change; a failure is stated, never raised.'''
    try:
        cur, _ = gs.get_coil_currents()
        d = {str(k): float(v) - float(fitted[str(k)]) for k, v in dict(cur).items() if str(k) in fitted}
        return dict(by_coil=d, max_abs=(max(abs(v) for v in d.values()) if d else None),
                    rule="export (total) coil current minus the fitted current, A")
    except Exception as exc:  # noqa: BLE001 -- a record
        return dict(error=f"{type(exc).__name__}: {str(exc)[:300]}")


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


#: The outboard-midplane ray of :func:`edge_current_peak`: from the O-point along +R at its height [m]: from and step
#: (the end as for the separatrix rays, :func:`_ray_end`).
_EDGE_RAY = (0.01, 1e-4)
#: psi_N window of the edge-current peak and psi_N window of the sign calibration (:func:`edge_current_peak`).
EDGE_PEAK_PSIN = (0.80, 1.0)
EDGE_SIGN_PSIN = (0.2, 0.8)
#: Rule of :func:`edge_current_peak` (stated in the record).
EDGE_PEAK_RULE = ("the solver's toroidal current density of its source terms on its nodes (calc_jtor_plasma), "
                  "interpolated with the solver's finite elements along the outboard-midplane ray from the O-point "
                  "(+R at the O-point's height, 0.1 mm steps) up to the first psi_N >= 1; signed so that its median "
                  "over psi_N 0.2-0.8 is positive; the peak is the maximum over psi_N 0.80-1.0: value [A/m^2], "
                  "psi_N and R [m] of the sample")


def edge_current_peak(gs):
    """RECORD that steers nothing: the edge-current peak of the solver's present state on the outboard midplane
    (:data:`EDGE_PEAK_RULE`).  Returns ``value`` [A/m^2], ``psi_n``, ``R`` [m] and the rule; a failure is stated
    (``error``), never raised."""
    try:
        psin, _, _, _ = _psi_interpolator(gs)
        jt = np.ascontiguousarray(np.asarray(gs.calc_jtor_plasma(), float))
        jint = gs.get_field_eval("eval", values=jt)
        o = np.array([float(v) for v in gs.o_point])
        s = np.arange(_EDGE_RAY[0], _ray_end(gs, o, _EDGE_RAY[1]), _EDGE_RAY[1])
        pts = o + s[:, None] * np.array([1.0, 0.0])
        x = psin(pts)
        k = np.nonzero(x >= 1.0)[0]
        n = int(k[0]) if k.size else x.size
        pts, x = pts[:n], x[:n]
        j = np.asarray(jint.eval(np.ascontiguousarray(pts))[:, 0], float)
        cal = (x > EDGE_SIGN_PSIN[0]) & (x < EDGE_SIGN_PSIN[1])
        sgn = float(np.sign(np.median(j[cal]))) if cal.any() else 1.0
        j = j * (sgn if sgn != 0.0 else 1.0)
        m = (x >= EDGE_PEAK_PSIN[0]) & (x <= EDGE_PEAK_PSIN[1])
        if not m.any():
            return dict(value=None, psi_n=None, R=None, rule=EDGE_PEAK_RULE, error="no sample in the psi_N window")
        i = int(np.argmax(np.where(m, j, -np.inf)))
        return dict(value=float(j[i]), psi_n=float(x[i]), R=float(pts[i, 0]), rule=EDGE_PEAK_RULE,
                    n_samples=int(x.size), last_psi_n=float(x[-1]))
    except Exception as exc:  # noqa: BLE001 -- a record: any failure is stated, never raised
        return dict(value=None, psi_n=None, R=None, rule=EDGE_PEAK_RULE, error=f"{type(exc).__name__}: {exc}"[:300])


def state_record(gs):
    """RECORD that steers nothing: the quantities of a solved state that the export re-score sets side by side for
    the fit-mesh and the export states: l_i ('iter' normalization), q0 (closed form, :func:`.fit.q_axis_record`),
    q_min and its psi_N over that record's profile (q0 at psi_N = 0 and the traced |q| to psi_N 0.995), the edge-
    current peak (:func:`edge_current_peak`) and the outboard-midplane separatrix radius."""
    from .fit import q_axis_record
    out = {}
    try:
        st = gs.get_stats(li_normalization="iter")
        out.update(l_i=float(st["l_i"]), W_MHD=float(st["W_MHD"]), q_95=float(abs(st["q_95"])))
    except Exception as exc:  # noqa: BLE001
        out["stats_error"] = f"{type(exc).__name__}: {exc}"[:300]
    q = q_axis_record(gs)
    out["q0"] = None if q.get("q0") is None or not np.isfinite(q.get("q0")) else float(q["q0"])
    prof = q.get("profile") or {}
    if "q" in prof:
        qq, xx = np.asarray(prof["q"], float), np.asarray(prof["psi_n"], float)
        ok = np.isfinite(qq)
        if ok.any():
            i = int(np.argmin(np.where(ok, qq, np.inf)))
            out.update(q_min=float(qq[i]), q_min_psi_n=float(xx[i]),
                       q_min_rule="minimum over psi_N = 0 (closed-form q0) and the traced |q| at psi_N 0.01-0.995")
    out["edge_current_peak"] = edge_current_peak(gs)
    try:
        sep, _ = separatrix_points(gs, n=4)
        out["R_sep_outboard_midplane"] = float(sep[0, 0])
    except Exception as exc:  # noqa: BLE001
        out["R_sep_error"] = f"{type(exc).__name__}: {exc}"[:300]
    return out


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
