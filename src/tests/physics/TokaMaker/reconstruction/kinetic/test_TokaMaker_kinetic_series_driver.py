#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the time-series driver :func:`series.run_series` with the equilibrium
solve replaced (no solver): analytic separatrix-like geometry (``test_TokaMaker_kinetic_coordinates.py``), a mocked
forward model whose "equilibrium" is one of a few known geometries, and a mocked fit.  Bounds and expected values are
those of the tests this file was ported from; each is stated beside its assertion.

* Filter mode carries the state of the ACCEPTED center: the mocked filter fit evaluates its states the way the fit
  does (``fit._scaled_state_fn``) and evaluates the state on several perturbed geometries (Jacobian columns, a trial)
  after reaching its center, so the last state the fit computed is not the center's.  The carried state must equal
  the prediction's evolved state (the state advanced from the previous slice on the prediction's own geometry with
  the standing amplitudes so far) plus the single-slice state of the center's parameters (amplitudes, Ip target) on
  the center's geometry minus the single-slice state of the prediction's parameters on the prediction's geometry
  (no core treatment: plain steady states with the corrections among the sources), computed here directly with the
  interval solver and the steady solver (exact to round-off: same operations, same inputs); it is the state the
  slice scored, and the fit's amplitudes are the standing source of the next interval.
* Filter mode absorbs only a converged fit: for every other status the slice keeps its evolved, unfitted
  equilibrium (the solver is restored to it) and state, and the record says ``absorbed: False``.
* Independent reference: the chain of intervals built by ``run_series`` (state carried between slices, Ip linear
  between the slices' values, lumped outer layer) against a separately coded vertex-centered finite-volume solution
  of the same diffusion problem, integrated EXACTLY in time (matrix exponential of the semi-discrete system with the
  Ip ramp as augmented states).  Bound: the gauge-free profile ``psi - psi_b`` within 1e-3 of its span and the
  boundary flux change within 1e-3 (relative) at every slice (100 cells, the default step); the test discriminates:
  the same series without the Ip ramp differs from the reference by more than 10x the bound.
* Every slice scores exactly the state it carries, also when the pass loop's last state-function call is on another
  equilibrium.
* Time-varying ``F0``: each slice's ``F0`` is set on the forward model before its solve.
* The first-slice fit uses the single-slice default free set (``s_press`` fitted there and held over the series);
  refusal of every removed option and of measured crash times.
"""
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import CubicSpline
from scipy.linalg import expm

import test_TokaMaker_kinetic_coordinates as GEO
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import orientation as OR
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState
from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import MU0

IP0 = GEO.IP
SIGMA = 2.0e6          # uniform conductivity [S/m]: skin depth over 20 ms ~ 0.09 m (resolved by the grids used)


def _cfg(**kw):
    """The current-model settings of these tests."""
    return CM.CurrentModelSettings(r0=GEO.R0, **kw)


def no_follow_series(**kw):
    """Series settings with the moving anchor target named off in the filter fit and no bound on a carried chain (the
    settings before the moving target became the default), for series tests about other machinery."""
    return SE.SeriesSettings(filter_fit=FIT.FitSettings(free=("a_corr",), anchor_follow=False),
                             anchor_follow_total=None, **kw)


# ============================================================== mocks
class FakeFM:
    """Forward-model stand-in: its "equilibrium" is a key into ``lags``; ``gs`` is itself."""

    def __init__(self, lags, F0=GEO.F0):
        self.lags = lags
        self.key = "pred"
        self.gs = self
        self.n_solves = 0
        self.probe_correction = np.zeros(0)
        self.case_id = "fake"
        self.F0 = F0
        self.F0_at_solve = []
        self.rows_record = {"coils": {"per_coil": {}}}
        # the forward model's orientation (positive current, the stand-in's F0): records carry its frame block
        self.orientation = OR.Orientation.from_values(1.0, F0, source="test stand-in")

    def snapshot(self):
        return dict(key=self.key)

    def restore(self, snap):
        self.key = snap["key"]

    def set_F0(self, F0):
        self.F0 = float(F0)

    def reconfigure(self, measurements, reference_boundary, coil_roles=None, case_id="case", ip=None,
                    generation_coil_reg=None):
        self.ip_measured = ip

    def boundary_distance(self):
        return {}

    def solver_record(self):
        return dict(build=None, lcfs_cut_cells=None, edge_taper=None)


def _assembly(lag, state):
    rho = np.asarray(lag["phys"]["rho"])
    return dict(state=state, fractions={}, currents_A={}, v_loop=0.0, sawtooth=dict(active=False),
                q_model=dict(rho=rho, q=np.asarray(lag["phys"]["q"])), profiles_rho=dict(rho=rho))


def _result(lag, state, ok=True):
    return CM.ConsistentResult(ok, "consistent" if ok else "solve_failed", 2, _assembly(lag, state), lag,
                               SimpleNamespace(stats={}), dict(passes=[], q_check=None), 0.0)


def _no_core_effect_record(monkeypatch):
    """The record of the corrections' core effect at an absorbed filter slice re-assembles the slice from its kinetic
    inputs; the mocked slices have none, and a record guards only numerical failures (``fit.RECORD_ERRORS``), so the
    record is replaced by a stand-in here (the tests this file was ported from recorded its failure; nothing reads
    it, and no assertion here concerns it)."""
    monkeypatch.setattr(SE, "_interval_correction_effect",
                        lambda *a, **k: dict(computed=False, reason="not computed on the mocked slices"))


def _install(monkeypatch, fm, state0, lag_of_slice):
    """Mocked consistent solve: slice 0 returns ``state0``; later slices evaluate the supplied state on
    the geometry ``lag_of_slice(fm)`` twice (two passes) and leave the solver at that equilibrium."""

    def consistent(fm_, kin, src, params, cfg, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        fm_.n_solves += 1
        fm_.F0_at_solve.append(fm_.F0)
        lag = lag_of_slice(fm_)
        if state_fn is None:
            return _result(lag, state0)
        state_fn(lag)
        st = state_fn(lag)
        return _result(lag, st)

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    _no_core_effect_record(monkeypatch)


def _src():
    return SimpleNamespace(jdotb_at=lambda ge, **kw: np.zeros_like(np.asarray(ge, float)))


def _slices(times, ips, F0s=None):
    bnd = np.zeros((8, 2))
    return [SE.SliceData(time=t, measurements=None, reference_boundary=bnd, kinetics=None, sources=_src(),
                         label=f"s{k}", meta=dict(ip=ip, generation_coil_reg=1.0),
                         F0=None if F0s is None else F0s[k])
            for k, (t, ip) in enumerate(zip(times, ips))]


def _lag(sigma_scale=1.0, q0=1.1, sigma_const=None):
    lag = GEO._lag(q0=q0, sigma_scale=sigma_scale)
    lag["jbs"] = np.zeros_like(lag["phys"]["psi_n"])
    if sigma_const is not None:
        lag["sigma"] = np.full_like(lag["phys"]["psi_n"], float(sigma_const))
    return lag


def _steady(lag, ip, n=100):
    rf = CurrentState.uniform_faces(n)
    st = CM.build_solver(lag, lag["jbs"], ip).steady_state(rf)
    return CurrentState(rf, st.psi, st.psi_boundary, 0.0)


# ============================================================== filter mode
CENTER_A = (0.01, -0.02, 0.015)


def _fake_reconstruct(status, lags, center_key="center", after=("col0", "col1", "trial"), extra_params=None):
    """A filter fit that reaches its center on ``lags[center_key]`` and then advances the state on the
    geometries ``after`` (as the fit's Jacobian columns / trials do), leaving the solver at the last one.
    States are evaluated as the fit evaluates them (``fit._scaled_state_fn`` with the parameters)."""
    calls = []

    def reconstruct(fm, kin, src, cfg, settings, params0=None, start=None, label="", state_fn=None, **kw):
        names = [f"a_corr_{k}" for k in range(3)] + sorted(extra_params or {})
        lag_c = lags[center_key]
        p = dict(a_corr=CENTER_A, **(extra_params or {}))
        asm_state = SE._fit._scaled_state_fn(state_fn, p, fm.ip_measured)(lag_c)
        center = dict(res=_result(lag_c, asm_state), snap=dict(key=center_key), probe_correction=np.zeros(0))
        for k in after:
            SE._fit._scaled_state_fn(state_fn, dict(a_corr=tuple(0.5 * a for a in CENTER_A)), fm.ip_measured)(lags[k])
            fm.key = k
        calls.append(label)
        return SimpleNamespace(status=status, theta=np.array(CENTER_A), sigma=np.full(3, 0.01), free=names,
                               params=dict(p), chi2={},
                               record=dict(center=None if status in ("failed_initial_consistency",) else center,
                                           specs={n: dict(prior=(0.0, 0.02)) for n in names}, n_solves=7,
                                           wall_s=0.0, final_stopping_tests=None,
                                           stopping_summary=dict(status=status)))

    reconstruct.calls = calls
    return reconstruct


def _filter_setup(monkeypatch, status, noninductive=False, center_q0=None, cfg=None):
    """``cfg``: the current-model settings (default :func:`_cfg`).  ``center_q0``: the center's geometry also differs in shape (q0, hence V' and the rho map), not only in
    conductivity, so that quantities taken on the start and on the end geometry of an interval differ."""
    mk = _lag_ni if noninductive else _lag
    lags = dict(pred=mk(), center=mk(sigma_scale=1.3) if center_q0 is None else mk(sigma_scale=1.3, q0=center_q0),
                col0=mk(sigma_scale=0.7), col1=mk(sigma_scale=1.6), trial=mk(sigma_scale=0.5))
    fm = FakeFM(lags)
    st0 = _steady(lags["pred"], IP0)
    _install(monkeypatch, fm, st0, lambda f: f.lags[f.key])
    rec = _fake_reconstruct(status, lags)
    monkeypatch.setattr(SE._fit, "reconstruct", rec)
    cfg = _cfg() if cfg is None else cfg
    seen = []
    out = SE.run_series(fm, _slices([0.0, 0.02, 0.04], [IP0, 1.01 * IP0, 1.02 * IP0]), cfg,
                        SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=True),
                        callback=lambda r: seen.append(fm.key))
    return out, lags, cfg, seen


def _lag_ni(sigma_scale=1.0, q0=1.1):
    """The analytic geometry WITH its non-inductive (edge bootstrap-like) current kept."""
    return GEO._lag(q0=q0, sigma_scale=sigma_scale)


def _advance(lag_prev, lag, carried, t0, t1, ip0, ip1, amps=None, cfg=None):
    """The interval advance (no core treatment), with the corrections ``amps`` as a source over it (the standing
    source of the interval, the dipole shapes on each end's geometry) when given."""
    j0, j1 = lag_prev["jbs"], lag["jbs"]
    if amps is not None and any(a != 0.0 for a in amps):
        g0 = CM.correction_shapes(lag_prev, cfg, ip0)
        g1 = CM.correction_shapes(lag, cfg, ip1)
        j0 = j0 + sum(a * g for a, g in zip(amps, g0))
        j1 = j1 + sum(a * g for a, g in zip(amps, g1))
    sol, _ = SE.interval_solver(lag_prev, lag, j0, j1, t0, t1, ip0, ip1)
    return sol.advance(carried, t1, dt=SE.SeriesSettings().dt_max, scheme="trbdf2")


def _plain_response(lag, cfg, amps, ip, rf):
    """The plain steady response of the correction source ``amps`` at ``ip`` (with minus without; zero for none)."""
    if amps is None or not any(a != 0.0 for a in amps):
        return np.zeros(rf.size - 1), 0.0
    src = lag["jbs"] + sum(a * g for a, g in zip(amps, CM.correction_shapes(lag, cfg, ip)))
    s1 = CM.build_solver(lag, src, ip).steady_state(rf)
    s0 = CM.build_solver(lag, lag["jbs"], ip).steady_state(rf)
    return np.asarray(s1.psi) - np.asarray(s0.psi), float(s1.psi_boundary - s0.psi_boundary)


def _refit(lag, e, cfg, amps_old, ip_old, amps_new, ip_new):
    """The EARLIER trial-state rule, kept for discrimination tests (``_trial`` is the rule in force): with no core
    treatment, the evolved state ``e`` plus the plain steady response of the new amplitudes at the new Ip minus the one
    of the old at the old, plus (Ip changed) the plain steady state of the model sources at the new Ip minus the one at
    the old."""
    rf = e.rho_faces
    rn, ro = _plain_response(lag, cfg, amps_new, ip_new, rf), _plain_response(lag, cfg, amps_old, ip_old, rf)
    d_psi, d_pb = rn[0] - ro[0], rn[1] - ro[1]
    if ip_new != ip_old:
        mn = CM.build_solver(lag, lag["jbs"], ip_new).steady_state(rf)
        mo = CM.build_solver(lag, lag["jbs"], ip_old).steady_state(rf)
        d_psi = d_psi + (np.asarray(mn.psi, float) - np.asarray(mo.psi, float))
        d_pb = d_pb + float(mn.psi_boundary - mo.psi_boundary)
    return CurrentState(rf, np.asarray(e.psi, float) + d_psi, float(e.psi_boundary) + d_pb, e.time)


def _single_slice(lag, cfg, amps, ip, rf):
    """The single-slice state with no core treatment: the plain steady state at ``ip`` with the correction source
    ``amps`` (None: none) among the sources, as ``(psi, psi_boundary)``."""
    src = lag["jbs"]
    if amps is not None and any(a != 0.0 for a in amps):
        src = src + sum(a * g for a, g in zip(amps, CM.correction_shapes(lag, cfg, ip)))
    st = CM.build_solver(lag, src, ip).steady_state(rf)
    return np.asarray(st.psi, float), float(st.psi_boundary)


def _trial(e, lag_t, amps_t, ip_t, lag_p, amps_p, ip_p, cfg):
    """A filter trial's state (the rule of the steady single-slice response): the prediction's evolved state ``e`` plus
    the single-slice state of the trial's parameters on the trial's geometry ``lag_t`` minus the single-slice state of
    the prediction's parameters on the prediction's geometry ``lag_p``."""
    rf = e.rho_faces
    st, sp = _single_slice(lag_t, cfg, amps_t, ip_t, rf), _single_slice(lag_p, cfg, amps_p, ip_p, rf)
    return CurrentState(rf, np.asarray(e.psi, float) + (st[0] - sp[0]), float(e.psi_boundary) + (st[1] - sp[1]),
                        e.time)


def _state(d):
    return CurrentState(np.asarray(d["rho_faces"]), np.asarray(d["psi"]), d["psi_boundary"], d["time"])


@pytest.mark.parametrize("noninductive", [False, True])
def test_filter_carries_the_accepted_centers_state(monkeypatch, noninductive):
    out, lags, cfg, seen = _filter_setup(monkeypatch, "converged", noninductive=noninductive)
    assert out["status"] == "completed"
    assert out["filter_correction"]["form"] == "standing_refit"
    s1 = out["slices"][1]
    f = s1["filter"]
    assert f["status"] == "converged" and f["absorbed"] is True
    # expected: the prediction's evolved state (carried state of slice 0 advanced over [0, 0.02] on the prediction's
    # geometry, no standing source: a relaxed start) plus the single-slice state of the fit's amplitudes on the
    # center's geometry minus the single-slice state of the prediction's parameters (no amplitudes) on its geometry
    c0 = _state(out["slices"][0]["carried_state"])
    ev = _advance(lags["pred"], lags["pred"], c0, 0.0, 0.02, IP0, 1.01 * IP0)
    e = _trial(ev, lags["center"], CENTER_A, 1.01 * IP0, lags["pred"], None, 1.01 * IP0, cfg)
    got = _state(s1["carried_state"])
    span = np.ptp(e.psi)
    assert np.max(np.abs(got.psi - e.psi)) <= 1e-12 * span
    assert abs(got.psi_boundary - e.psi_boundary) <= 1e-12 * span
    assert s1["interval"]["standing_correction_source"] is None
    assert s1["standing_correction_source"] == list(CENTER_A) and f["refit"]["amplitudes_to"] == list(CENTER_A)
    # the slice is self-consistent: the state it scored (the center's assembly state) is the carried state
    scored = _state(dict(s1["state_psi"], time=0.02))
    assert np.max(np.abs(scored.psi - got.psi)) <= 1e-12 * span and abs(scored.psi_boundary - got.psi_boundary) <= \
        1e-12 * span
    assert s1["scored_vs_carried_state"]["max_dpsi_rel"] <= 1e-12 and s1["scored_vs_carried_state"]["same_state"]
    # the state of the fit's last solve (the "trial" geometry) is measurably different: the check above
    # would fail if that state were carried
    last = _trial(ev, lags["trial"], tuple(0.5 * a for a in CENTER_A), 1.01 * IP0, lags["pred"], None, 1.01 * IP0,
                  cfg)
    assert np.max(np.abs((last.psi - last.psi[0]) - (e.psi - e.psi[0]))) > 1e-6 * span
    assert f["last_solve_state_vs_center"]["max_dpsi_rel"] > 1e-6
    assert f["center_state_check"]["max_dpsi_rel"] <= 1e-12
    # discrimination: the earlier in-window form (the amplitudes a source over this interval only) is a different state
    win = _advance(lags["pred"], lags["center"], c0, 0.0, 0.02, IP0, 1.01 * IP0, amps=CENTER_A, cfg=cfg)
    assert np.max(np.abs((win.psi - win.psi[0]) - (e.psi - e.psi[0]))) > 1e-6 * span
    # the solver holds the center's equilibrium when the slice is recorded, and the next interval starts from it
    assert seen[1] == "center"
    # slice 2: the fit's amplitudes are the interval's standing source; the second fit returns the same amplitudes, so
    # the refit adds nothing and the carried state is the advance with that standing source
    s2 = out["slices"][2]
    assert s2["filter"]["absorbed"] is True and s2["filter"]["refit"] is None
    assert s2["interval"]["standing_correction_source"] == list(CENTER_A)
    e2 = _advance(lags["center"], lags["center"], got, 0.02, 0.04, 1.01 * IP0, 1.02 * IP0, amps=CENTER_A, cfg=cfg)
    got2 = _state(s2["carried_state"])
    assert np.max(np.abs(got2.psi - e2.psi)) <= 1e-12 * np.ptp(e2.psi)
    # discrimination: without the standing source (the earlier rule) the state is measurably different
    nos = _advance(lags["center"], lags["center"], got, 0.02, 0.04, 1.01 * IP0, 1.02 * IP0)
    assert np.max(np.abs((nos.psi - nos.psi[0]) - (got2.psi - got2.psi[0]))) > 1e-6 * np.ptp(e2.psi)


def test_filter_refit_response_is_taken_on_the_centers_geometry(monkeypatch):
    """The single-slice state of the fit's parameters is taken on the trial's own geometry: with a center geometry
    that differs in shape, the carried state is the prediction's evolved state plus the single-slice state of the
    center's amplitudes on the center's geometry minus the prediction's on its own, and the single-slice state of the
    amplitudes on the start (prediction's) geometry gives a measurably different state."""
    out, lags, cfg, seen = _filter_setup(monkeypatch, "converged", center_q0=1.4)
    s1 = out["slices"][1]
    assert s1["filter"]["absorbed"] is True
    c0 = _state(out["slices"][0]["carried_state"])
    ev = _advance(lags["pred"], lags["pred"], c0, 0.0, 0.02, IP0, 1.01 * IP0)
    e = _trial(ev, lags["center"], CENTER_A, 1.01 * IP0, lags["pred"], None, 1.01 * IP0, cfg)
    got = _state(s1["carried_state"])
    span = np.ptp(e.psi)
    assert np.max(np.abs(got.psi - e.psi)) <= 1e-12 * span
    assert abs(got.psi_boundary - e.psi_boundary) <= 1e-12 * span
    other = _trial(ev, lags["pred"], CENTER_A, 1.01 * IP0, lags["pred"], None, 1.01 * IP0, cfg)
    assert np.max(np.abs((other.psi - other.psi[0]) - (e.psi - e.psi[0]))) > 1e-6 * span


def test_assemble_adds_nothing_to_a_state_that_holds_the_standing_corrections():
    """``current_model.assemble`` with a supplied state that holds the standing corrections' response
    (``meta["standing_correction_source"]``) uses that state as it is: the corrections are not added a second time.
    Without that meta a supplied state with nonzero corrections is refused."""
    lag = _lag()
    lag["phys"]["r_avg"] = np.full_like(lag["phys"]["psi_n"], GEO.R0)        # assemble's <R> and <1/R> (circular
    lag["phys"]["inv_r"] = np.full_like(lag["phys"]["psi_n"], 1.0 / GEO.R0)  # large-aspect values suffice here)
    lag["dpsi"] = GEO.DPSI
    cfg = _cfg()
    st = _steady(lag, IP0, n=cfg.n_cells)
    kin = SimpleNamespace(thermal_pressure_at=lambda psi_n, rho=None: 1.0e4 * (1.0 - np.asarray(psi_n, float)))
    src = SimpleNamespace(jdotb_at=lambda ge, **kw: np.zeros_like(np.asarray(ge, float)),
                          p_fast_at=lambda x, rho=None: np.zeros_like(np.asarray(x, float)))
    carried = CurrentState(st.rho_faces, st.psi.copy(), st.psi_boundary, 0.02,
                           dict(standing_correction_source=CENTER_A))
    asm = CM.assemble(lag, kin, src, dict(a_corr=CENTER_A), cfg, IP0, state=carried)
    assert np.array_equal(asm["state"].psi, st.psi) and asm["state"].psi_boundary == st.psi_boundary
    assert asm["correction_form"].startswith("steady response held in the supplied state")
    assert [c["amplitude_fraction_of_ip"] for c in asm["corrections"]] == list(CENTER_A)
    plain = CurrentState(st.rho_faces, st.psi.copy(), st.psi_boundary, 0.02)
    with pytest.raises(ValueError, match="standing_correction_source"):
        CM.assemble(lag, kin, src, dict(a_corr=CENTER_A), cfg, IP0, state=plain)


def test_series_slice_counts_the_parameters_of_the_fit_it_scores(monkeypatch):
    """The slice record's chi^2 report counts the free parameters of the fit whose center the slice scores: an
    absorbed filter fit's, the first-slice fit's, and none for a filter fit that was not absorbed or an evolved,
    unfitted slice.  The scorer is stubbed (the mocked forward model has no equilibrium to score); the count passed
    to ``chi2_report`` is what is checked."""
    seen = []
    monkeypatch.setattr(SE, "score", lambda gs, ms, groups=None, orientation=None:
                        SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(SE._fit, "headline_summary", lambda tab, ms, roles: {})
    monkeypatch.setattr(SE._fit, "ip_record", lambda *a, **k: None)
    monkeypatch.setattr(SE, "flux_offset_record", lambda tab: None)

    def report(tab, n_params=0, inner_dof=0.0, exclude=None):
        seen.append(n_params)
        return dict(total=dict(n_params=n_params))
    monkeypatch.setattr(SE, "chi2_report", report)
    lag = _lag()
    fm = FakeFM(dict(pred=lag))
    res = _result(lag, _steady(lag, IP0))
    sl = SE.SliceData(time=0.02, measurements=SimpleNamespace(groups={"flux_loop": None, "ip": None}),
                      reference_boundary=np.zeros((8, 2)), kinetics=None, sources=_src(), label="s1")
    free4 = ["a_corr_0", "a_corr_1", "a_corr_2", "ip_rel"]
    cases = [(dict(filter=dict(absorbed=True, free=free4)), 4),
             (dict(filter=dict(absorbed=False, free=free4)), 0),
             (dict(fit=dict(free=["a_corr_0", "a_corr_1"])), 2),
             ({}, 0)]
    for extra, n in cases:
        rec = SE._slice_record(fm, res, sl, "s1", extra)
        assert seen[-1] == n and rec["chi2_report"]["total"]["n_params"] == n, (extra, seen[-1])

def test_filter_times_fit_only_at_the_anchor_slices(monkeypatch):
    lags = dict(pred=_lag(), center=_lag(sigma_scale=1.3), col0=_lag(sigma_scale=0.7), col1=_lag(sigma_scale=1.6),
                trial=_lag(sigma_scale=0.5))
    fm = FakeFM(lags)
    _install(monkeypatch, fm, _steady(lags["pred"], IP0), lambda f: f.lags[f.key])
    rec = _fake_reconstruct("converged", lags)
    monkeypatch.setattr(SE._fit, "reconstruct", rec)
    cfg = _cfg()
    times = [0.0, 0.02, 0.04, 0.06]
    st = SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=True, filter_times=(0.04,))
    out = SE.run_series(fm, _slices(times, [IP0, 1.01 * IP0, 1.02 * IP0, 1.03 * IP0]), cfg, st)
    assert [s["filter"] is not None for s in out["slices"][1:]] == [False, True, False]
    assert out["slices"][2]["filter"]["absorbed"] is True and len(rec.calls) == 1
    assert st.filter_at(0.04) and not st.filter_at(0.02) and SE.SeriesSettings(filter=True).filter_at(0.02)
    assert out["settings"]["filter_times"] == (0.04,)
    with pytest.raises(ValueError, match="need filter=True"):
        SE.SeriesSettings(filter=False, filter_times=(0.04,))
    with pytest.raises(ValueError, match="empty"):
        SE.SeriesSettings(filter=True, filter_times=())


def test_supplied_initial_profile_can_be_scaled_to_a_domain_current_fraction():
    lag = _lag()
    cfg = _cfg()
    rho = np.linspace(0.0, 1.0, 51)
    prof = (rho, 1.0e6 * (1.0 - 0.8 * rho ** 2))
    raw = SE._given_state(lag, SE.SeriesSettings(initial="from_profile", initial_profile=prof), cfg, IP0)
    st = SE._given_state(lag, SE.SeriesSettings(initial="from_profile", initial_profile=prof,
                                                initial_profile_domain_fraction=0.99), cfg, IP0)
    assert "profile_scale" not in raw.meta
    assert st.meta["enclosed_current_domain_edge"] == pytest.approx(0.99 * IP0, rel=1e-12)
    assert st.meta["profile_scale"] == pytest.approx(0.99 * IP0 / raw.meta["enclosed_current_domain_edge"], rel=1e-12)
    np.testing.assert_allclose(st.psi, st.meta["profile_scale"] * raw.psi, rtol=1e-12, atol=1e-15)
    with pytest.raises(ValueError, match="initial_profile_domain_fraction"):
        SE.SeriesSettings(initial_profile_domain_fraction=1.5)
    # an enclosed fraction slightly above 1 only with an explicit tolerance; the excess is recorded
    with pytest.raises(ValueError, match="initial_profile_domain_fraction"):
        SE.SeriesSettings(initial_profile_domain_fraction=1.006)
    over = SE._given_state(lag, SE.SeriesSettings(initial="from_profile", initial_profile=prof,
                                                  initial_profile_domain_fraction=1.006,
                                                  initial_profile_domain_fraction_tolerance=0.01), cfg, IP0)
    assert over.meta["enclosed_current_domain_edge"] == pytest.approx(1.006 * IP0, rel=1e-12)
    assert over.meta["domain_fraction_excess"] == pytest.approx(0.006, rel=1e-12)
    assert st.meta["domain_fraction_excess"] == 0.0


@pytest.mark.parametrize("status", ["stalled_no_significant_descent", "max_iter", "failed_trials", "jacobian_failed",
                                    "converged_no_final_jacobian"])
def test_filter_absorbs_only_converged_fits(monkeypatch, status):
    out, lags, cfg, seen = _filter_setup(monkeypatch, status)
    c0 = _state(out["slices"][0]["carried_state"])
    e = _advance(lags["pred"], lags["pred"], c0, 0.0, 0.02, IP0, 1.01 * IP0)      # evolved, unfitted
    for k, s in enumerate(out["slices"][1:], start=1):
        f = s["filter"]
        assert f["status"] == status and f["status"] not in SE.ACCEPTED_FIT_STATUSES
        assert f["absorbed"] is False and "not absorbed" in f["note"]
        assert seen[k] == "pred"                        # the solver was restored to the evolved equilibrium
    got = _state(out["slices"][1]["carried_state"])
    assert np.max(np.abs(got.psi - e.psi)) <= 1e-12 * np.ptp(e.psi)
    assert got.psi_boundary == pytest.approx(e.psi_boundary, abs=1e-12 * np.ptp(e.psi))
    # no rescale happened on these slices: no current scale is recorded; the first carried state records its current
    assert all(s_["carried_state"]["current_scale"] is None for s_ in out["slices"][1:])
    assert out["slices"][0]["carried_state"]["ip_A"] == pytest.approx(IP0, rel=1e-12)


def test_filter_absorbs_a_within_noise_fit_with_its_label(monkeypatch):
    """A fit stopped at the optimum to within the measured noise is absorbed like a converged one and keeps its
    label in the slice record."""
    out, lags, cfg, seen = _filter_setup(monkeypatch, "converged_within_noise")
    ref, _, _, _ = _filter_setup(monkeypatch, "converged")
    for a, b in zip(out["slices"][1:], ref["slices"][1:]):
        assert a["filter"]["status"] == "converged_within_noise" and a["filter"]["absorbed"] is True
        assert np.array_equal(np.asarray(a["carried_state"]["psi"]), np.asarray(b["carried_state"]["psi"]))
    assert seen[1] == "center"


def test_filter_with_a_fitted_ip_carries_the_state_at_the_fitted_current(monkeypatch):
    """With the Ip target fitted (``ip_rel`` in the fit's parameters) the absorbed state is the prediction's evolved
    state plus the single-slice state of the fitted current and amplitudes on the center's geometry minus the
    single-slice state of the prediction's current (no amplitudes) on the prediction's geometry (no uniform rescale),
    and the next interval starts from that current."""
    lags = dict(pred=_lag(), center=_lag(sigma_scale=1.3), col0=_lag(sigma_scale=0.7), col1=_lag(sigma_scale=1.6),
                trial=_lag(sigma_scale=0.5))
    fm = FakeFM(lags)
    _install(monkeypatch, fm, _steady(lags["pred"], IP0), lambda f: f.lags[f.key])
    k_ip = 1.004
    monkeypatch.setattr(SE._fit, "reconstruct", _fake_reconstruct("converged", lags, extra_params=dict(ip_rel=k_ip - 1.0)))
    cfg = _cfg()
    out = SE.run_series(fm, _slices([0.0, 0.02, 0.04], [IP0, 1.01 * IP0, 1.02 * IP0]), cfg,
                        SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=True))
    s1 = out["slices"][1]
    c0 = _state(out["slices"][0]["carried_state"])
    ev = _advance(lags["pred"], lags["pred"], c0, 0.0, 0.02, IP0, 1.01 * IP0)
    e = _trial(ev, lags["center"], CENTER_A, 1.01 * IP0 * (1.0 + (k_ip - 1.0)), lags["pred"], None, 1.01 * IP0, cfg)
    got = _state(s1["carried_state"])
    assert np.max(np.abs(got.psi - e.psi)) <= 1e-12 * np.ptp(e.psi)
    assert s1["ip_carried_A"] == pytest.approx(1.01 * IP0 * k_ip, rel=1e-14)
    assert s1["filter"]["absorbed"] is True
    assert s1["carried_state"]["current_scale"] is None
    assert s1["carried_state"]["ip_A"] == pytest.approx(1.01 * IP0 * k_ip, rel=1e-14)
    # discrimination: the earlier form (the evolved state rescaled uniformly to the fitted current) is different
    sc = CM.scale_state(_trial(ev, lags["center"], CENTER_A, 1.01 * IP0, lags["pred"], None, 1.01 * IP0, cfg), k_ip)
    assert np.max(np.abs((sc.psi - sc.psi_boundary) - (got.psi - got.psi_boundary))) > 1e-6 * np.ptp(e.psi)
    scored = np.asarray(s1["state_psi"]["psi"])
    assert np.max(np.abs(scored - got.psi)) <= 1e-12 * np.ptp(e.psi)


def _ip_offset_series(monkeypatch, ip_rel, ip_meas, n, filt=True, sigma_scale=1.0):
    """Stand-in filter fit (after a review's toy): it returns ``ip_rel`` and no corrections, and evaluates the state the
    way the fit does (``fit._scaled_state_fn``: to the target from the state's own recorded current)."""
    lag = _lag(sigma_scale=sigma_scale)
    fm = FakeFM(dict(pred=lag))

    def consistent(fm_, kin, src, params, cfg, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        fm_.n_solves += 1
        fm_.F0_at_solve.append(fm_.F0)
        if state_fn is None:
            return _result(lag, _steady(lag, ip_meas))
        fn = SE._fit._scaled_state_fn(state_fn, params, fm_.ip_measured)
        fn(lag)
        return _result(lag, fn(lag))

    def reconstruct(fm_, kin, src, cfg, settings, params0=None, start=None, label="", state_fn=None, **kw):
        p = dict(a_corr=(0.0, 0.0, 0.0), ip_rel=ip_rel)
        st = SE._fit._scaled_state_fn(state_fn, p, fm_.ip_measured)(lag)
        center = dict(res=_result(lag, st), snap=dict(key="pred"), probe_correction=np.zeros(0))
        names = [f"a_corr_{k}" for k in range(3)] + ["ip_rel"]
        return SimpleNamespace(status="converged", theta=np.zeros(4), sigma=np.full(4, 0.01), free=names, params=p,
                               chi2={}, record=dict(center=center, specs={nm: dict(prior=(0.0, 0.02)) for nm in names},
                                                    n_solves=1, wall_s=0.0, final_stopping_tests=None,
                                                    stopping_summary=dict(status="converged")))

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    _no_core_effect_record(monkeypatch)
    cfg = _cfg()
    out = SE.run_series(fm, _slices(np.arange(n) * 0.02, np.full(n, ip_meas)), cfg,
                        SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=filt))
    assert out["status"] == "completed"
    return out, lag


@pytest.mark.parametrize("sigma_scale", [1.0, 10.0])
def test_a_constant_ip_offset_recovers_the_consistent_evolution(monkeypatch, sigma_scale):
    """Filter fits that find a constant fitted Ip 1 % below the measured one at every slice give the evolution of a
    series driven with that current all along (to round-off): the carried state is rescaled once, not at every
    slice, and the interval's Ip boundary follows the fitted current."""
    n, eps = 30, -0.01
    b, lag = _ip_offset_series(monkeypatch, eps, IP0, n, sigma_scale=sigma_scale)
    c, _ = _ip_offset_series(monkeypatch, 0.0, (1 + eps) * IP0, n, sigma_scale=sigma_scale)
    for sb, sc in zip(b["slices"][1:], c["slices"][1:]):
        pb, pc = _state(sb["carried_state"]), _state(sc["carried_state"])
        span = np.ptp(pc.psi)
        assert np.max(np.abs((pb.psi - pb.psi_boundary) - (pc.psi - pc.psi_boundary))) <= 1e-10 * span
        assert sb["ip_carried_A"] == pytest.approx((1 + eps) * IP0, rel=1e-12)
        assert sb["ip_offset_carried"] == pytest.approx(eps, rel=1e-12)
        assert sb["ip_convention"].startswith("carried fitted offset")
    s2 = b["slices"][2]["interval"]
    assert s2["ip_start_A"] == pytest.approx(s2["ip_end_A"], rel=1e-12)      # no ramp back to the measured Ip
    assert b["ip_convention"] == SE.IP_CONVENTION


def test_prediction_after_a_fitted_first_slice_has_no_ip_step(monkeypatch):
    """After a first slice whose fitted Ip is 3 % below the measured one, the next interval is driven at the carried
    offset (no ramp back to the measured Ip, which would put a loop-voltage step at the second slice)."""
    lag = _lag()
    fm = FakeFM(dict(pred=lag))
    st0 = _steady(lag, 0.97 * IP0)
    _install(monkeypatch, fm, st0, lambda f: f.lags["pred"])

    def reconstruct(fm_, kin, src, cfg, settings, params0=None, initial_profiles=None, label="", **kw):
        res = _result(lag, st0)
        res.assembly["ip"] = 0.97 * IP0
        center = dict(res=res, snap=dict(key="pred"), probe_correction=np.zeros(0))
        names = [f"a_corr_{k}" for k in range(3)] + ["ip_rel"]
        return SimpleNamespace(status="converged", theta=np.zeros(4), sigma=np.full(4, 0.1), free=names,
                               params=dict(a_corr=(0.0, 0.0, 0.0), ip_rel=-0.03), chi2={},
                               record=dict(center=center, specs={nm: dict(prior=(0.0, 1.0)) for nm in names},
                                           n_solves=5, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status="converged")))

    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    out = SE.run_series(fm, _slices(np.arange(4) * 0.02, np.full(4, IP0)), _cfg(),
                        SE.SeriesSettings(initial="mse_fit", sawtooth="off", filter=False))
    assert out["status"] == "completed"
    assert out["slices"][0]["ip_carried_A"] == pytest.approx(0.97 * IP0, rel=1e-12)
    for s_ in out["slices"][1:]:
        assert s_["interval"]["ip_start_A"] == pytest.approx(0.97 * IP0, rel=1e-12)
        assert s_["interval"]["ip_end_A"] == pytest.approx(0.97 * IP0, rel=1e-12)


def _series_with_check_cadence(monkeypatch, n, **skw):
    """A mocked series of ``n`` slices (first-slice fit mocked, no filter) with the steady-state check replaced by a
    spy that makes one solve-free record per call: the series record and the slices it was called at."""
    lag = _lag()
    fm = FakeFM(dict(pred=lag))
    st0 = _steady(lag, IP0)
    _install(monkeypatch, fm, st0, lambda f: f.lags["pred"])
    called = []

    def check(fm_, sl, cfg, s, params):
        called.append(sl.label)
        return dict(computed=True, value=sl.label)

    def reconstruct(fm_, kin, src, cfg, settings, params0=None, initial_profiles=None, label="", **kw):
        names = [f"a_corr_{k}" for k in range(3)]
        center = dict(res=_result(lag, st0), snap=dict(key="pred"), probe_correction=np.zeros(0))
        return SimpleNamespace(status="converged", theta=np.zeros(3), sigma=np.full(3, 0.1), free=names,
                               params=dict(a_corr=(0.0, 0.0, 0.0)), chi2={},
                               record=dict(center=center, specs={nm: dict(prior=(0.0, 1.0)) for nm in names},
                                           n_solves=5, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status="converged")))

    monkeypatch.setattr(SE, "_steady_state_check", check)
    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    sl = _slices(np.arange(n) * 0.02, np.full(n, IP0))
    for k, x in enumerate(sl):
        x.label = f"s{k}"
    out = SE.run_series(fm, sl, _cfg(), SE.SeriesSettings(initial="mse_fit", sawtooth="off", filter=False, **skw))
    return out, called


def _drop_timing(x):
    if isinstance(x, dict):
        return {k: _drop_timing(v) for k, v in x.items() if "wall" not in k and k != "steady_state_check"}
    if isinstance(x, list):
        return [_drop_timing(v) for v in x]
    return x


def test_steady_state_check_cadence_skips_slices_says_so_and_changes_nothing_else(monkeypatch):
    """steady_state_check_every (default 1: every slice; 5 here): the check is made at the first slice, every 5th
    slice and the last; a
    consistent slice it skips records that it was skipped (no value of another slice); every other entry of the
    series record is that of the check at every slice; the option is checked and recorded."""
    assert SE.SeriesSettings().steady_state_check_every == 1
    every, called_every = _series_with_check_cadence(monkeypatch, 8, steady_state_check_every=1)
    dflt, called = _series_with_check_cadence(monkeypatch, 8, steady_state_check_every=5)
    assert called_every == [f"s{k}" for k in range(8)]
    assert called == ["s0", "s5", "s7"]
    for k, r in enumerate(dflt["slices"]):
        c = r["steady_state_check"]
        if k in (0, 5, 7):
            assert c == dict(computed=True, value=f"s{k}")
        else:
            assert c["computed"] is False and c["skipped"] is True and c["every"] == 5 and "value" not in c
            assert "not made at this slice" in c["reason"] and SE.STEADY_STATE_CHECK_CADENCE_RULE in c["reason"]
    assert _drop_timing(every["slices"]) == _drop_timing(dflt["slices"])
    assert [s.steady_state_check_at(k, 4) for s in (SE.SeriesSettings(steady_state_check_every=2),)
            for k in range(4)] == [True, False, True, True]
    assert not any(SE.SeriesSettings(steady_state_check=False).steady_state_check_at(k, 3) for k in range(3))
    off, called_off = _series_with_check_cadence(monkeypatch, 3, steady_state_check=False)
    assert called_off == [] and all("steady_state_check" not in r for r in off["slices"])
    for bad in (0, -1, 2.0, True, None):
        with pytest.raises(ValueError, match="steady_state_check_every"):
            SE.SeriesSettings(steady_state_check_every=bad)
    assert SE.SeriesSettings(steady_state_check_every=3).as_dict()["steady_state_check_every"] == 3


def test_scale_state_scales_the_current_and_keeps_the_boundary_value():
    lag = _lag()
    st = _steady(lag, IP0)
    sc = CM.scale_state(st, 1.02)
    assert sc.psi_boundary == st.psi_boundary
    np.testing.assert_allclose(sc.psi - sc.psi_boundary, 1.02 * (st.psi - st.psi_boundary), rtol=1e-14)
    sol = CM.build_solver(lag, lag["jbs"], 1.02 * IP0)
    assert sol.profiles(sc)["ip_domain_edge"] == pytest.approx(
        1.02 * CM.build_solver(lag, lag["jbs"], IP0).profiles(st)["ip_domain_edge"], rel=1e-9)


# ============================================================== independent reference
def _reference_matrices(lag, n_nodes):
    """Vertex-centered finite volumes for a dpsi/dt = (k psi')' on rho in [0, 1] with
    k psi'(1) + A_layer dpsi_b/dt = Ip/F_lcfs (lumped layer at the last node).  Returns (M, K, e_last)."""
    geom = lag["geom"]
    x = np.linspace(0.0, 1.0, n_nodes)
    h = x[1] - x[0]

    def coef(r):
        g = geom.evaluate(np.atleast_1d(r), ["dvol_drho", "avg_grad_rho2_r2", "fpol", "avg_inv_r2"])
        vp = np.where(np.atleast_1d(r) == 0.0, 0.0, g["dvol_drho"])
        a = vp * g["avg_inv_r2"] * SIGMA / (2 * np.pi * g["fpol"])
        k = vp * g["avg_grad_rho2_r2"] / (2 * np.pi * MU0 * g["fpol"])
        return a, k

    mid = 0.5 * (x[1:] + x[:-1])
    _, kf = coef(mid)
    m = np.zeros(n_nodes)
    lo = np.concatenate(([0.0], mid))
    hi = np.concatenate((mid, [1.0]))
    for i in range(n_nodes):           # control-volume integral of a (Gauss-Legendre, 4 points)
        gp, gw = np.polynomial.legendre.leggauss(4)
        r = 0.5 * (hi[i] - lo[i]) * gp + 0.5 * (hi[i] + lo[i])
        m[i] = 0.5 * (hi[i] - lo[i]) * np.sum(gw * coef(r)[0])
    A_layer = SE._layer_integrals(lag, lag["sigma"], lag["jbs"])[0]
    m[-1] += A_layer
    K = np.zeros((n_nodes, n_nodes))
    for i in range(n_nodes - 1):
        c = kf[i] / h
        K[i, i] -= c
        K[i, i + 1] += c
        K[i + 1, i + 1] -= c
        K[i + 1, i] += c
    e = np.zeros(n_nodes)
    e[-1] = 1.0
    return x, m, K, e, A_layer


def _reference(lag, psi0_fn, times, ips, n_nodes=1201):
    """Exact-in-time solution of the semi-discrete reference with Ip linear between slices."""
    x, m, K, e, _ = _reference_matrices(lag, n_nodes)
    F_lcfs = float(lag["layer"].fpol_lcfs)
    y = psi0_fn(x)
    out = [y.copy()]
    for k in range(1, len(times)):
        dt = times[k] - times[k - 1]
        slope = (ips[k] - ips[k - 1]) / dt
        # augmented z = [psi, Ip, dIp/dt]:  psi' = M^-1 (K psi + e Ip / F),  Ip' = dIp/dt,  (dIp/dt)' = 0
        n = x.size
        G = np.zeros((n + 2, n + 2))
        G[:n, :n] = K / m[:, None]
        G[:n, n] = e / (m * F_lcfs)
        G[n, n + 1] = 1.0
        z = np.concatenate((y, [ips[k - 1], slope]))
        y = (expm(G * dt) @ z)[:n]
        out.append(y.copy())
    return x, out


def _psi0_fn(lag):
    """Analytic non-relaxed start: enclosed current I/F = (Ip0/F_lcfs) u(rho) with a peaked u, so that
    psi' = (I/F)/k; psi(0) = 0."""
    geom = lag["geom"]
    F_lcfs = float(lag["layer"].fpol_lcfs)

    def dpsi(r):
        g = geom.evaluate(np.atleast_1d(r), ["dvol_drho", "avg_grad_rho2_r2", "fpol"])
        k = g["dvol_drho"] * g["avg_grad_rho2_r2"] / (2 * np.pi * MU0 * g["fpol"])
        u = 1.0 - (1.0 - np.atleast_1d(r) ** 2) ** 3          # all of Ip inside the domain edge, no edge current
        return (IP0 / F_lcfs) * u / k

    gp, gw = np.polynomial.legendre.leggauss(8)

    def seg(a, b):                           # composite 8-point Gauss-Legendre on 1e-3-wide pieces
        n = max(1, int(np.ceil((b - a) / 1e-3)))
        e = np.linspace(a, b, n + 1)
        r = (0.5 * (e[1:] - e[:-1])[:, None] * gp + 0.5 * (e[1:] + e[:-1])[:, None]).ravel()
        return float(np.sum(np.tile(gw, n) * np.repeat(0.5 * np.diff(e), gp.size) * dpsi(r)))

    def psi(xs):
        xs = np.atleast_1d(np.asarray(xs, float))
        cum, out, last = 0.0, np.zeros_like(xs), 0.0
        for i, xv in enumerate(xs):          # xs increasing
            if xv > last:
                cum += seg(last, xv)
                last = xv
            out[i] = cum
        return out

    return psi


def _series_states(monkeypatch, lag, n_cells, times, ips, psi0_fn, dt_max=None):
    rf = CurrentState.uniform_faces(n_cells)
    rc = 0.5 * (rf[1:] + rf[:-1])
    vals = psi0_fn(np.concatenate((rc, [1.0])))
    st0 = CurrentState(rf, vals[:-1], float(vals[-1]), 0.0)
    fm = FakeFM(dict(pred=lag))
    _install(monkeypatch, fm, st0, lambda f: f.lags["pred"])
    st = SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=False)
    if dt_max is not None:
        st.dt_max = float(dt_max)
    out = SE.run_series(fm, _slices(times, ips), _cfg(n_cells=n_cells), st)
    assert out["status"] == "completed", out["status"]
    return rc, [_state(s["carried_state"]) for s in out["slices"]]


def _errors(rc, states, x, ref):
    prof, bnd = [], []
    for st, y in zip(states[1:], ref[1:]):
        yr = CubicSpline(x, y)(rc) - y[-1]
        yp = st.psi - st.psi_boundary
        prof.append(float(np.max(np.abs(yp - yr)) / np.ptp(yr)))
        db_ref = y[-1] - ref[0][-1]
        db = st.psi_boundary - states[0].psi_boundary
        bnd.append(float(abs(db - db_ref) / abs(db_ref)))
    return max(prof), max(bnd)


def test_series_chain_matches_an_independent_diffusion_reference(monkeypatch):
    lag = _lag(sigma_const=SIGMA)
    times = np.arange(6) * 0.02
    ips = IP0 * (1.0 + 0.05 * np.arange(6))
    psi0 = _psi0_fn(lag)
    x, ref = _reference(lag, psi0, times, ips)
    errs = {}
    for n in (100,):
        rc, states = _series_states(monkeypatch, lag, n, times, ips, psi0)
        errs[n] = _errors(rc, states, x, ref)
    assert errs[100][0] <= 1e-3 and errs[100][1] <= 1e-3, errs
    # discrimination: the same chain without the Ip ramp is far outside the bound
    rc, flat = _series_states(monkeypatch, lag, 100, times, np.full(6, IP0), psi0)
    e_flat = _errors(rc, flat, x, ref)
    assert max(e_flat) > 10 * 1e-3, e_flat


def test_series_chain_converges_in_space_against_the_reference(monkeypatch):
    """Grid convergence of the same chain against the same reference: at a quarter of the default time
    step (so the time error does not mask the spatial one), on 200, 400 and 800 cells, both errors (profile
    and boundary-flux change) fall by at least a factor 2 per doubling of the cells -- the first-order rate
    that the layer's coupling to the last cell guarantees (diffusion module)."""
    lag = _lag(sigma_const=SIGMA)
    times = np.arange(6) * 0.02
    ips = IP0 * (1.0 + 0.05 * np.arange(6))
    psi0 = _psi0_fn(lag)
    x, ref = _reference(lag, psi0, times, ips)
    dt = 0.25 * SE.SeriesSettings().dt_max
    errs = {}
    for n in (200, 400, 800):
        rc, states = _series_states(monkeypatch, lag, n, times, ips, psi0, dt_max=dt)
        errs[n] = _errors(rc, states, x, ref)
    for a, b in ((200, 400), (400, 800)):
        for i in (0, 1):
            assert errs[a][i] >= 2.0 * errs[b][i], (a, b, i, errs)


# ============================================================== sawteeth inside a series
def _assert_self_consistent(out):
    """Every evolved slice scored exactly the state it carried (identical arrays)."""
    for s_ in out["slices"][1:]:
        sc, ca = s_["state_psi"], s_["carried_state"]
        assert np.array_equal(np.asarray(sc["psi"]), np.asarray(ca["psi"])), s_["label"]
        assert sc["psi_boundary"] == ca["psi_boundary"], s_["label"]
        assert s_["scored_vs_carried_state"]["same_state"] is True
        assert s_["scored_vs_carried_state"]["max_dpsi_rel"] == 0.0



def _crash_filter_series(monkeypatch, last_call_elsewhere, sawtooth):
    """Filter series on q < 1 geometries (measured crash times are not in this build: ``sawtooth`` is ``"off"`` or
    the default ``"q_floor"``); the mocked pass loop either
    makes its last state-function call on the returned equilibrium or (as the real loop does) on the equilibrium of
    a further solve that is not returned."""
    lags = dict(pred=_lag(), center=_lag(sigma_scale=1.3), col0=_lag(sigma_scale=0.7), col1=_lag(sigma_scale=1.6),
                trial=_lag(sigma_scale=0.5), nxt=_lag(sigma_scale=1.1))
    fm = FakeFM(lags)
    ip = 1.8 * IP0
    st0 = _steady(lags["pred"], ip)

    def consistent(fm_, kin, src, params, cfg, ip=None, start=None, z0=None, label="", initial_profiles=None,
                   state_fn=None):
        fm_.n_solves += 1
        lag = fm_.lags[fm_.key]
        if state_fn is None:
            return _result(lag, st0)
        st = CM.call_state_fn(state_fn, lag, params)
        if last_call_elsewhere:
            CM.call_state_fn(state_fn, fm_.lags["nxt"], params)
        return _result(lag, st)

    monkeypatch.setattr(SE._cm, "consistent_solve", consistent)
    monkeypatch.setattr(SE._fit, "reconstruct", _fake_reconstruct("converged", lags))
    _no_core_effect_record(monkeypatch)
    out = SE.run_series(fm, _slices([0.0, 0.02, 0.04, 0.06], np.full(4, ip)), _cfg(),
                        SE.SeriesSettings(initial="relaxed", sawtooth=sawtooth, filter=True, filter_times=(0.02, 0.06)))
    assert out["status"] == "completed"
    return out


@pytest.mark.parametrize("sawtooth", ["off", "q_floor"])
@pytest.mark.parametrize("last_call_elsewhere", [False, True])
def test_every_slice_scores_the_state_it_carries(monkeypatch, last_call_elsewhere, sawtooth):
    """Absorbed filter slices and evolved-only slices (the crash-time part of the original test is not in this
    build: no crashes): the scored state is the carried state to the last bit."""
    out = _crash_filter_series(monkeypatch, last_call_elsewhere, sawtooth)
    assert all(s_["crashes"] == [] for s_ in out["slices"][1:])
    assert [s_["filter"] is not None and s_["filter"]["absorbed"] for s_ in out["slices"][1:]] == [True, False, True]
    _assert_self_consistent(out)


# ============================================================== time-varying F0
def test_each_slice_is_solved_with_its_own_F0(monkeypatch):
    lag = _lag()
    fm = FakeFM(dict(pred=lag))
    _install(monkeypatch, fm, _steady(lag, IP0), lambda f: f.lags["pred"])
    F0s = [GEO.F0, GEO.F0 * 1.004, None, GEO.F0 * 0.997]
    out = SE.run_series(fm, _slices(np.arange(4) * 0.02, np.full(4, IP0), F0s), _cfg(),
                        SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=False))
    assert fm.F0_at_solve == [GEO.F0, GEO.F0 * 1.004, GEO.F0 * 1.004, GEO.F0 * 0.997]
    assert [s["vacuum_F0"]["F0"] for s in out["slices"]] == fm.F0_at_solve
    assert out["slices"][2]["vacuum_F0"]["source"].startswith("not given")


# ============================================================== first slice: fit status, strength, measured crashes
def _initial_fit_series(monkeypatch, status, policy="refuse", sawtooth="off", initial_fit=None, s_press=None):
    """Series with ``initial="mse_fit"`` whose first-slice fit is mocked: it ends with ``status`` at the steady state
    of the slice's geometry (the periodic crash train of the original is not in this build: ``sawtooth="off"``).
    With ``s_press`` given and ``s_press`` in the fit's free set it returns that value as the fitted pressure
    factor."""
    lag = _lag()
    fm = FakeFM(dict(pred=lag))
    st0 = _steady(lag, IP0)
    _install(monkeypatch, fm, st0, lambda f: f.lags["pred"])
    seen = {}

    def reconstruct(fm_, kin, src, cfg, settings, params0=None, initial_profiles=None, label="", **kw):
        seen.update(free=tuple(settings.free), cfg=cfg, params0=dict(params0))
        names = [f"a_corr_{k}" for k in range(3)] + (["s_press"] if "s_press" in settings.free else [])
        center = dict(res=_result(lag, st0), snap=dict(key="pred"), probe_correction=np.zeros(0))
        params = dict(a_corr=(0.0, 0.0, 0.0))
        if "s_press" in names:
            params["s_press"] = 1.0 if s_press is None else float(s_press)
        theta = np.array([0.0, 0.0, 0.0] + ([params["s_press"]] if "s_press" in names else []))
        return SimpleNamespace(status=status, theta=theta, sigma=np.full(len(names), 0.1), free=names,
                               params=params, chi2={},
                               record=dict(center=center, specs={n: dict(prior=(0.0, 1.0)) for n in names},
                                           n_solves=5, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status=status)))

    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    s = SE.SeriesSettings(initial="mse_fit", sawtooth=sawtooth, initial_fit_nonconverged=policy, filter=False,
                          initial_fit=initial_fit)
    out = SE.run_series(fm, _slices(np.arange(3) * 0.02, np.full(3, IP0)), _cfg(), s)
    return out, seen


def _auto_start(monkeypatch, groups, initial="auto", status="converged"):
    """A series whose first slice declares ``groups`` (name -> meta) and whose first-slice fit is mocked:
    the chosen mode, what the fit was handed, and the series record."""
    lag = _lag()
    fm = FakeFM(dict(pred=lag))
    st0 = _steady(lag, IP0)
    _install(monkeypatch, fm, st0, lambda f: f.lags["pred"])
    monkeypatch.setattr(SE, "score", lambda gs, ms, groups=None, orientation=None:
                        SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(SE._fit, "headline_summary", lambda tab, ms, roles: {})
    monkeypatch.setattr(SE._fit, "ip_record", lambda *a, **k: None)
    monkeypatch.setattr(SE, "flux_offset_record", lambda tab: None)
    monkeypatch.setattr(SE, "chi2_report", lambda tab, n_params=0, inner_dof=0.0, exclude=None: {})
    seen = {}

    def reconstruct(fm_, kin, src, cfg, settings, params0=None, initial_profiles=None, label="", **kw):
        seen.update(fit_groups=tuple(settings.fit_groups), label=label)
        names = [f"a_corr_{k}" for k in range(3)]
        center = dict(res=_result(lag, st0), snap=dict(key="pred"), probe_correction=np.zeros(0))
        return SimpleNamespace(status=status, theta=np.zeros(3), sigma=np.full(3, 0.1), free=names,
                               params=dict(a_corr=(0.0, 0.0, 0.0)), chi2={},
                               record=dict(center=center, specs={n: dict(prior=(0.0, 1.0)) for n in names},
                                           n_solves=5, wall_s=0.0, iterations=[], final_stopping_tests=None,
                                           stopping_summary=dict(status=status)))

    monkeypatch.setattr(SE._fit, "reconstruct", reconstruct)
    sl = _slices(np.arange(2) * 0.02, np.full(2, IP0))
    if groups is not None:
        sl[0].measurements = SimpleNamespace(groups={g: SimpleNamespace(meta=m, measured=np.array([IP0])) for g, m in groups.items()})
    # steady_state_check off: in the original the first slice's check was made inside the (here mocked) fit, so it
    # was never made on these mocked groups
    out = SE.run_series(fm, sl, _cfg(), SE.SeriesSettings(initial=initial, sawtooth="off", steady_state_check=False, filter=False))
    return out, seen


def test_auto_start_is_a_magnetics_fit_without_usable_mse(monkeypatch):
    """``initial="auto"``: E_r-corrected MSE -> ``mse_fit``; magnetics without usable MSE -> ``magnetics_fit``
    with MSE out of the first-slice fit groups; no magnetics -> ``relaxed`` (no fit)."""
    mag = dict(flux_loop={}, bpol_probe={}, ip={})
    out, seen = _auto_start(monkeypatch, dict(mag, mse=dict(er_corrected=True)))
    assert out["initial_auto_choice"] == "mse_fit" and "mse" in seen["fit_groups"]
    assert "initial_fit_groups" not in out
    for groups in (mag, dict(mag, mse=dict(er_corrected=False)), dict(flux_loop={}, ip={})):
        out, seen = _auto_start(monkeypatch, groups)
        assert out["initial_auto_choice"] == "magnetics_fit"
        assert "mse" not in seen["fit_groups"] and "flux_loop" in seen["fit_groups"]
        assert out["initial_fit_groups"] == list(seen["fit_groups"]) and seen["label"].endswith(":magnetics_fit")
        assert out["slices"][0]["initial_mode"] == "magnetics_fit"
    for groups in (None, dict(ip={})):
        out, seen = _auto_start(monkeypatch, groups)
        assert out["initial_auto_choice"] == "relaxed" and not seen


def test_magnetics_fit_start_withholds_mse_and_keeps_the_acceptance_standard(monkeypatch):
    """Asked for explicitly with E_r-corrected MSE present, the first-slice fit still leaves MSE out; a fit
    that is not converged refuses the series as any first-slice fit does."""
    groups = dict(flux_loop={}, bpol_probe={}, ip={}, mse=dict(er_corrected=True))
    out, seen = _auto_start(monkeypatch, groups, initial="magnetics_fit")
    assert "initial_auto_choice" not in out and "mse" not in seen["fit_groups"]
    assert out["status"] == "completed"
    out, _ = _auto_start(monkeypatch, groups, initial="magnetics_fit", status="max_iter")
    assert out["status"] == "refused_initial_fit_not_converged"


@pytest.mark.parametrize("status", ["stalled_no_significant_descent", "max_iter", "jacobian_failed", "failed_trials"])
def test_series_refuses_to_start_from_a_nonconverged_first_slice_fit(monkeypatch, status):
    out, _ = _initial_fit_series(monkeypatch, status)
    assert out["status"] == "refused_initial_fit_not_converged" and status in out["reason"]
    assert len(out["slices"]) == 1 and out["slices"][0]["status"] == "initial_fit_not_converged"
    lab, _ = _initial_fit_series(monkeypatch, status, policy="proceed_labeled")
    assert lab["status"] == "completed" and len(lab["slices"]) == 3
    assert lab["initial_fit_nonconverged_start"]["status"] == status
    assert status in lab["slices"][0]["fit"]["start_label"]
    ok, _ = _initial_fit_series(monkeypatch, "converged")
    assert ok["status"] == "completed" and ok["slices"][0]["fit"]["start_label"] is None
    assert "initial_fit_nonconverged_start" not in ok
    with pytest.raises(ValueError):
        SE.SeriesSettings(initial_fit_nonconverged="maybe")


def test_series_starts_from_a_within_noise_first_slice_fit_with_its_label(monkeypatch):
    out, _ = _initial_fit_series(monkeypatch, "converged_within_noise")
    assert out["status"] == "completed" and len(out["slices"]) == 3
    assert out["slices"][0]["fit"]["status"] == "converged_within_noise"
    assert "converged_within_noise" in out["slices"][0]["fit"]["start_label"]
    assert "initial_fit_nonconverged_start" not in out


# ============================================================== outer layer |F| in time
def test_interval_layer_fpol_is_linear_in_time_and_matches_both_slices():
    lag0 = _lag()
    lag1 = _lag()
    f0 = float(lag0["layer"].fpol_lcfs)
    lag1["layer"] = SimpleNamespace(**{k: getattr(lag0["layer"], k) for k in dir(lag0["layer"]) if not k.startswith("_")})
    lag1["layer"].fpol_lcfs = 1.006 * f0
    lag1["layer"].integral = lag0["layer"].integral
    lag1["layer"].conductance_density = lag0["layer"].conductance_density
    lag1["layer"].source_density = lag0["layer"].source_density
    jni = lag0["jbs"]
    rf = CurrentState.uniform_faces(100)
    sol, info = SE.interval_solver(lag0, lag1, jni, jni, 0.0, 0.02, IP0, 1.01 * IP0)
    c0, c1 = sol.coefficients(0.0, rf), sol.coefficients(0.02, rf)
    assert c0.F_lcfs == f0 and c1.F_lcfs == 1.006 * f0          # each end has its slice's own |F|
    assert c0.bc_value / c0.F_lcfs == IP0 / f0 and c1.bc_value / c1.F_lcfs == pytest.approx(1.01 * IP0 / (1.006 * f0),
                                                                                             rel=1e-15)
    assert info["layer_fpol"] == "linear" and info["fpol_lcfs_change"] == pytest.approx(0.006 * f0, rel=1e-12)


# ============================================================== relaxed-start guard
def test_relaxed_start_guard_warns_outside_its_range(monkeypatch):
    lag = _lag(q0=1.1)
    fm = FakeFM(dict(pred=lag))
    _install(monkeypatch, fm, _steady(lag, IP0), lambda f: f.lags["pred"])
    sl = _slices(np.arange(2) * 0.02, np.full(2, IP0))
    out = SE.run_series(fm, sl, _cfg(), SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=False))
    g = out["relaxed_start_guard"]
    assert g["warned"] is False and g["q_min"] == pytest.approx(np.min(np.asarray(lag["phys"]["q"])[
        np.asarray(lag["phys"]["rho"]) <= 0.95]))
    sl = _slices(np.arange(2) * 0.02, np.full(2, IP0))
    sl[0].meta["reference_q_min"] = 1.5
    with pytest.warns(RuntimeWarning, match="q_min = 1.5 > 1.2"):
        out = SE.run_series(fm, sl, _cfg(),
                            SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=False))
    assert out["relaxed_start_guard"]["warned"] and out["status"] == "completed"

# ---------------------------------------------------------------- moving anchor target: the carried target is re-tested
class _AnchorFM:
    """Only what ``series._filter_carried`` touches: a state, a probe correction and an anchor target."""

    def __init__(self):
        self.reference_boundary = np.zeros((8, 2))
        self.target = self.reference_boundary + 0.01          # a carried (moved) target
        self.state = "evolved"
        self.probe_correction = np.zeros(1)

    def snapshot(self):
        return self.state

    def restore(self, snap):
        self.state = snap

    def anchor_target(self):
        return self.target.copy()

    def set_anchor_target(self, b):
        self.target = np.array(b, float)

    def anchor_offset(self):
        return None if np.array_equal(self.target, self.reference_boundary) else dict(theta=[0.0], dr=[0.01])


def _retest(monkeypatch, chi_ref, chi_car, absorbed_car=True, **skw):
    fm, calls = _AnchorFM(), []

    def filter_slice(fm_, sl, cfg, s, p_pred, state_fn, holder, res, ip1, speed=None, filter_fit=None, defer_box=None):
        on_ref = np.array_equal(fm_.target, fm_.reference_boundary)
        calls.append(dict(on_reference=on_ref, start=fm_.state, follow=filter_fit.anchor_follow,
                          cap=filter_fit.anchor_follow_max_steps))
        fm_.state = "fit_reference" if on_ref else "fit_carried"
        holder["end"] = fm_.state
        if on_ref:
            return dict(status="converged", absorbed=True, chi2=dict(data=chi_ref), n_solves=1), "res_reference"
        return dict(status="converged" if absorbed_car else "stalled", absorbed=absorbed_car, chi2=dict(data=chi_car),
                    n_solves=1, anchor_follow=dict(n_moves_kept=1)), "res_carried"

    monkeypatch.setattr(SE, "_filter_slice", filter_slice)
    skw.setdefault("anchor_carry_retest", True)              # the re-test is an option (off by default)
    s = SE.SeriesSettings(filter=True, filter_fit=FIT.FitSettings(free=("a_corr",), anchor_follow=True,
                                                                   anchor_follow_max_steps=2), **skw)
    holder, box = dict(end="evolved"), dict(moves=3, carried=True)
    filt, res = SE._filter_carried(fm, None, None, s, {}, None, holder, "res_pred", 1.0, box)
    return fm, calls, filt, res, holder, box


def test_carried_anchor_target_is_used_only_when_its_fit_is_better(monkeypatch):
    fm, calls, filt, res, holder, box = _retest(monkeypatch, chi_ref=100.0, chi_car=80.0)
    assert [c["on_reference"] for c in calls] == [True, False]
    assert all(c["start"] == "evolved" for c in calls)         # both fits start from the same evolved state
    assert calls[0]["follow"] is False and calls[1]["follow"] is True     # no moves on the reference fit
    assert res == "res_carried" and fm.state == "fit_carried" and holder["end"] == "fit_carried"
    assert filt["anchor_retest"]["kept"] == "carried" and box["moves"] == 4 and fm.anchor_offset() is not None


def test_carried_anchor_target_is_dropped_when_the_reference_fit_is_better(monkeypatch):
    for kw in (dict(chi_ref=80.0, chi_car=100.0), dict(chi_ref=100.0, chi_car=80.0, absorbed_car=False)):
        fm, calls, filt, res, holder, box = _retest(monkeypatch, **kw)
        assert res == "res_reference" and fm.state == "fit_reference" and holder["end"] == "fit_reference"
        assert filt["anchor_retest"]["kept"] == "reference" and box["moves"] == 0
        assert fm.anchor_offset() is None                      # the target is the reference again: nothing carried


def _retest_deferred(monkeypatch, chi_ref, chi_car, defer, absorbed_car=True, ref_final_fails=False):
    """:func:`_retest` with the reference fit's final Jacobian deferred (``defer``) or not: the stand-in fit on the
    reference boundary returns without its final Jacobian when given a box, and its completion ends converged, or
    ``converged_no_final_jacobian`` (not absorbed) with ``ref_final_fails``, as the fit without the box does."""
    fm, log = _AnchorFM(), []
    ref_status = "converged_no_final_jacobian" if ref_final_fails else "converged"

    def absorb(fm_, sl, cfg, s, state_fn, fr, pred, holder):
        log.append(("absorb", fr.status))
        if fr.status != "converged":
            fm_.state, holder["end"] = pred, pred
            return dict(status=fr.status, absorbed=False, chi2=fr.chi2, n_solves=2), "res_pred"
        fm_.state, holder["end"] = "fit_reference", "fit_reference"
        return dict(status=fr.status, absorbed=True, chi2=fr.chi2, n_solves=2), "res_reference"

    def filter_slice(fm_, sl, cfg, s, p_pred, state_fn, holder, res, ip1, speed=None, filter_fit=None, defer_box=None):
        on_ref = np.array_equal(fm_.target, fm_.reference_boundary)
        pred = fm_.state
        fm_.state = "fit_reference" if on_ref else "fit_carried"
        holder["end"] = fm_.state
        if on_ref:
            if defer_box is not None:
                def complete():
                    log.append(("complete", np.array_equal(fm_.target, fm_.reference_boundary)))
                    return SimpleNamespace(status=ref_status, chi2=dict(data=chi_ref))
                defer_box["complete"] = complete
                return None, dict(fr=SimpleNamespace(status="converged", chi2=dict(data=chi_ref)), pred=pred,
                                  n_solves=1)
            return absorb(fm_, sl, cfg, s, state_fn, SimpleNamespace(status=ref_status, chi2=dict(data=chi_ref)),
                          pred, holder)
        return dict(status="converged" if absorbed_car else "stalled", absorbed=absorbed_car, chi2=dict(data=chi_car),
                    n_solves=1, anchor_follow=dict(n_moves_kept=1)), "res_carried"

    monkeypatch.setattr(SE, "_filter_slice", filter_slice)
    monkeypatch.setattr(SE, "_filter_absorb", absorb)
    s = SE.SeriesSettings(filter=True, anchor_carry_retest=True, filter_fit=FIT.FitSettings(free=("a_corr",), anchor_follow=True,
                                                                   anchor_follow_max_steps=2,
                                                                   anchor_follow_defer_final_jacobian=defer))
    holder, box = dict(end="evolved"), dict(moves=3, carried=True)
    filt, res = SE._filter_carried(fm, None, None, s, {}, None, holder, "res_pred", 1.0, box)
    return dict(res=res, state=fm.state, end=holder["end"], kept=filt["anchor_retest"]["kept"], moves=box["moves"],
                carried_on=fm.anchor_offset() is not None, chi2_carried=filt["anchor_retest"]["chi2_carried"]), \
        filt["anchor_retest"], log


@pytest.mark.parametrize("chi_ref,chi_car,absorbed_car,fails", [(100.0, 80.0, True, False),     # carried better
                                                               (80.0, 100.0, True, False),     # reference better
                                                               (100.0, 80.0, False, False),    # carried not absorbed
                                                               (80.0, 100.0, True, True),      # reference's Jacobian fails
                                                               (100.0, 80.0, False, True)])    # both not absorbed
def test_retest_reference_fit_final_jacobian_only_when_it_can_be_the_answer(monkeypatch, chi_ref, chi_car,
                                                                            absorbed_car, fails):
    """With the deferral option on (the default) the re-test's reference fit makes its final Jacobian only when it can
    be the slice's answer; the slice's answer, solver state, carried state, target and comparison are those of the
    option off in every case, including a reference fit whose final Jacobian fails."""
    off, rec_off, log_off = _retest_deferred(monkeypatch, chi_ref, chi_car, False, absorbed_car, fails)
    on, rec_on, log_on = _retest_deferred(monkeypatch, chi_ref, chi_car, True, absorbed_car, fails)
    assert on == off
    assert "final_jacobian_reference" not in rec_off
    fj = rec_on["final_jacobian_reference"]
    assert fj["rule"] == SE.RETEST_DEFERRAL_RULE
    carried_wins_on_centers = absorbed_car and chi_car < chi_ref
    assert fj["computed"] is (not carried_wins_on_centers)
    assert [e for e in log_on if e[0] == "complete"] == ([] if carried_wins_on_centers else [("complete", True)])
    if not carried_wins_on_centers:
        assert rec_on["status_reference"] == rec_off["status_reference"]
        assert rec_on["chi2_reference"] == rec_off["chi2_reference"]
        assert rec_on["n_solves_reference"] == rec_off["n_solves_reference"]


def test_carried_anchor_target_without_the_retest_is_one_fit_on_the_carried_target(monkeypatch):
    """The default (``anchor_carry_retest`` off): one filter fit, on the carried target, and no fit on the slice's
    reference boundary."""
    assert SE.SeriesSettings().anchor_carry_retest is False
    fm, calls, filt, res, holder, box = _retest(monkeypatch, chi_ref=80.0, chi_car=100.0, anchor_carry_retest=False)
    assert [c["on_reference"] for c in calls] == [False] and res == "res_carried" and holder["end"] == "fit_carried"
    assert "anchor_retest" not in filt


def test_bound_on_kept_moves_along_a_carried_chain(monkeypatch):
    fm, calls, filt, res, holder, box = _retest(monkeypatch, chi_ref=100.0, chi_car=80.0, anchor_follow_total=4)
    assert calls[1]["follow"] is True and calls[1]["cap"] == 1          # 3 kept so far, bound 4: one move left
    fm, calls, filt, res, holder, box = _retest(monkeypatch, chi_ref=100.0, chi_car=80.0, anchor_follow_total=3)
    assert calls[1]["follow"] is False                                   # nothing left: the carried target, no moves


def test_series_defaults_are_the_capped_moving_anchor_target():
    """The default series: the filter fit follows with at most 2 moves per slice, at most 8 kept moves along a carried
    chain, and the first-slice fit follows with the single-slice cap of 8 moves (both kept core treatments); the old
    settings can still be named.  Two values differ from the tests this was ported from, both by decision or by the
    single-slice defaults of this package: the free set of both fits is the single-slice default (``s_press`` fitted
    per slice; the original series named ``("a_corr",)``), and the filter's move fraction is the single-slice
    default ``FitSettings().anchor_follow_fraction`` (the original's single-slice default was 0.5)."""
    s = SE.SeriesSettings()
    ff = s.filter_fit
    assert ff.anchor_follow is True and ff.anchor_follow_max_steps == 2
    assert ff.anchor_follow_fraction == FIT.FitSettings().anchor_follow_fraction
    assert tuple(ff.free) == tuple(FIT.FitSettings().free) and "s_press" in ff.free
    assert s.anchor_follow_total == 8 and s.anchor_carry_retest is False
    for saw in ("q_floor", "off"):
        init = SE.SeriesSettings(sawtooth=saw).initial_fit
        assert init.anchor_follow is True and init.anchor_follow_max_steps == 8, saw
        assert init == FIT.FitSettings(), saw
    assert SE.SeriesSettings().filter_fit is not SE.SeriesSettings().filter_fit      # a fresh settings object each
    assert s.pressure_factor_hold is False
    old = no_follow_series()
    assert old.filter_fit.anchor_follow is False and old.anchor_follow_total is None
    assert old.filter_fit == FIT.FitSettings(free=("a_corr",), anchor_follow=False)


# ---------------------------------------------------------------- removed options and measured crash times are refused
REMOVED_OPTIONS = dict(filter_correction="steady_response", carry_core_radius=0.3, carry_core_radius_scale=1.0,
                       carry_taper_width=0.05, sawtooth_f=0.37, sawtooth_log_strength=np.log(400.0),
                       sawtooth_first_crash_phase=0.25, layer_fpol="interval_mean",
                       crash_slice_state="window_average", vessel_eddy=True)


@pytest.mark.parametrize("name", sorted(REMOVED_OPTIONS))
def test_removed_series_options_are_refused(name):
    """Each option removed from this build (comparison forms and the periodic crash train) is not a setting: naming
    it is refused."""
    with pytest.raises(TypeError, match=name):
        SE.SeriesSettings(**{name: REMOVED_OPTIONS[name]})


def test_periodic_sawteeth_are_refused():
    assert "periodic" not in SE.SAWTOOTH_MODES
    with pytest.raises(ValueError, match="sawtooth must be one of"):
        SE.SeriesSettings(sawtooth="periodic")


@pytest.mark.parametrize("kw", [dict(sawtooth="crash_times"), dict(crash_times=[0.01, 0.03]),
                                dict(crash_table=object()), dict(crash_record_start=-1.0),
                                dict(sawtooth="crash_times", crash_times=[0.01])])
def test_measured_crash_times_are_refused(kw):
    with pytest.raises(NotImplementedError) as err:
        SE.SeriesSettings(**kw)
    assert str(err.value) == SE.CRASH_TIMES_REFUSAL
    with pytest.raises(ValueError, match="empty"):
        SE.SeriesSettings(crash_times=[])


# ---------------------------------------------------------------- the pressure factor: fitted per slice by default
def test_first_slice_fit_frees_the_pressure_factor_by_default(monkeypatch):
    """Default: the first-slice fit is handed the single-slice default free set (``s_press`` free), its fitted value
    and 1-sigma are recorded on the slice, and nothing is held: the prediction slices use the model default (no
    ``s_press`` stated), and the trace over the series reads the value per slice."""
    out, seen = _initial_fit_series(monkeypatch, "converged", s_press=1.07)
    assert out["status"] == "completed"
    assert seen["free"] == tuple(FIT.FitSettings().free) and "s_press" in seen["free"]
    r0 = out["slices"][0]["pressure_factor_fit"]
    assert r0["fitted"] is True and r0["fit_value"] == 1.07 and r0["sigma"] == 0.1 and r0["source"] == "first-slice fit"
    ps = out["pressure_factor_series"]
    assert ps["hold"] is False and ps["rule"] == SE.PRESSURE_FACTOR_SERIES_RULE and ps["held_value"] is None
    assert ps["free_in_first_slice_fit"] is True
    for r in out["slices"][1:]:
        assert r["pressure_factor_fit"]["fitted"] is False and r["pressure_factor_fit"]["sigma"] is None
    assert [t["fitted"] for t in out["pressure_factor_trace"]] == [True, False, False]
    assert [t["time"] for t in out["pressure_factor_trace"]] == [0.0, 0.02, 0.04]


# ---------------------------------------------------------------- scoring in the discharge's orientation
class _Scored(Exception):
    """Raised by the score stand-in once the orientation check has passed (nothing after the score is under test)."""


def _sign_measurements(ip_sign):
    """A measurement set whose only group is the measured plasma current, of sign ``ip_sign``."""
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet
    ipg = ConstraintGroup(name="ip", labels=["ip"], measured=np.array([ip_sign * IP0]), sigma=np.array([1e3]),
                          valid=np.array([True]), geometry={}, meta=dict(sigma_model="synthetic_test"))
    return MeasurementSet("synthetic", 0.0, 0.01, {"ip": ipg})


@pytest.mark.parametrize("ip_sign,f0_sign", [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)])
def test_series_scores_in_the_forward_models_orientation(monkeypatch, ip_sign, f0_sign):
    """The series scores the solver's equilibrium (solved with Ip > 0) with the forward model's orientation map, as
    the single-slice fit does: the slice record and the MSE-by-radius record of the steady-state check reach the
    score with the map, and the score's orientation check (the measured Ip's sign against the equilibrium's sign
    times the map) passes for all four sign combinations.  Without the map a slice with Ip < 0 is refused there.
    For Ip > 0 the map is None (the score's identity), so nothing changes for such a discharge."""
    from OpenFUSIONToolkit.TokaMaker.kinetic import score as SC
    fm = FakeFM({}, F0=f0_sign * GEO.F0)
    fm.orientation = OR.Orientation.from_values(ip_sign * IP0, fm.F0, source="test stand-in")
    fm.score_map = lambda: None if fm.orientation.is_identity else fm.orientation.score_map()
    fm.get_globals = lambda: (IP0,)          # the solved equilibrium: positive current
    seen = []

    def score(eq, ms, groups=None, orientation=None, **kw):
        seen.append(orientation)
        raise _Scored(SC.resolve_orientation(eq, ms, orientation))

    monkeypatch.setattr(SE, "score", score)
    ms = _sign_measurements(ip_sign)
    sl = SE.SliceData(time=0.0, measurements=ms, reference_boundary=np.zeros((8, 2)), kinetics=None, sources=_src(),
                      label="s0", meta=dict(ip=ip_sign * IP0))
    res = SimpleNamespace(converged=True)
    with pytest.raises(_Scored) as rec:
        SE._slice_record(fm, res, sl, "s0")
    with pytest.raises(_Scored) as mse:
        SE.mse_by_radius(fm, ms)
    want = None if ip_sign > 0 else {"sign_ip": -1.0, "sign_bt": 1.0}
    assert seen == [want, want]
    for frame in (rec.value.args[0], mse.value.args[0]):
        assert frame["sign_ip"] == ip_sign and frame["discharge_signs"]["ip"] == ip_sign
    # discrimination: the identity map is refused for Ip < 0 by the same check
    if ip_sign < 0:
        with pytest.raises(ValueError, match="orientation mismatch"):
            SC.resolve_orientation(fm, ms, None)


def _probe_fm(valid, correction=None):
    '''A stand-in forward model after ``reconfigure``: four probes P1..P4, of which ``valid`` are in the solve (the
    probe mask), and the probe correction of those probes.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet
    labels = ["P1", "P2", "P3", "P4"]
    mask = np.array([lab in valid for lab in labels])
    grp = ConstraintGroup("bpol_probe", labels, np.zeros(4), np.ones(4), np.ones(4, bool))
    fm = SimpleNamespace(ms=MeasurementSet("toy", 0.0, 0.0, {"bpol_probe": grp}), _probe=dict(mask=mask),
                         probe_correction=np.zeros(int(mask.sum())))
    if correction is not None:
        fm.probe_correction = np.asarray(correction, float)
    return fm


def test_probe_correction_is_carried_by_probe_name():
    '''The previous slice's probe correction follows the probes by name when the set of probes in the solve changes
    between slices (before, the previous array was copied as it was: a shape error when the count changed, and
    corrections on the wrong probes when only the members changed); a probe new to the slice starts at 0 (the value
    of a first pass), a probe left out is dropped; the same probes give the previous array unchanged.'''
    prev = _probe_fm(("P1", "P2", "P3"), [0.1, 0.2, 0.3])
    labels_prev = SE._probe_labels(prev)
    assert labels_prev == ["P1", "P2", "P3"]
    for valid, want in ((("P1", "P3", "P4"), [0.1, 0.3, 0.0]),        # same count, other members
                        (("P2", "P3"), [0.2, 0.3]),                    # fewer probes
                        (("P1", "P2", "P3", "P4"), [0.1, 0.2, 0.3, 0.0])):   # more probes
        fm = _probe_fm(valid)
        got = SE._carry_probe_correction(fm, prev.probe_correction, labels_prev)
        assert got.shape == fm.probe_correction.shape and np.array_equal(got, want), (valid, got)
    same = SE._carry_probe_correction(_probe_fm(("P1", "P2", "P3")), prev.probe_correction, labels_prev)
    assert np.array_equal(same, prev.probe_correction) and same is not prev.probe_correction
    # a stand-in without a probe mask keeps the previous array as it is
    bare = SimpleNamespace(ms=None, probe_correction=np.zeros(3))
    assert np.array_equal(SE._carry_probe_correction(bare, prev.probe_correction, labels_prev), [0.1, 0.2, 0.3])
