#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the opt-in minor-radius placement wired into the kinetic inputs, the pass loop and the fit (no solver).

Synthetic inputs and stub solvers only.  On the outboard midplane of the stub equilibria, with s = sqrt(psi_N):
the producer's table is R = R0P + AP sqrt(c) and the fit's ray is psi_N(R) = ((R - R0) / A)^2 ("linear", R linear
in s) or psi_N(R) = (Y (1 + e Y))^2 with Y = (R - R0) / A ("curved").

Checked:

* the default (``placement`` omitted or ``"psi_n"``) builds the same inputs and records as before, and nothing in the
  pass loop or the fit record changes for it;
* refusals: unknown placement, the option on rho_tor,norm inputs, evaluation of placed inputs without a map or with
  another producer's map, psi_N outside [0, 1];
* one map moves every array given on x (n_e, T_e, T_i, Z_eff, n_imp, n_i, n_fast); the thermal pressure follows it;
  the temperature-factor copy keeps it; the inputs' interpolators cache nothing placed;
* the pass geometry builds the map on every call, a ray failure is a model failure, the geometry hand-off keeps the
  map of its own snapshot, the per-pass label change is recorded in the pass loop, the memo of table functions holds
  one table per function;
* the two fallbacks (assembly, first center), their records and warnings, and the fit's placement record.

Tolerances (derived, none tuned): ``EPS`` = 2.22e-16; the fit's separatrix comes from 30 bisections of a 1 mm bracket
(error <= ``1e-3 / 2**30`` m); a cubic Hermite evaluation of R ~ 2 m carries at most ``16 EPS R`` of round-off; an
interpolant through data linear in s reproduces it to round-off.  In the identity case (the same analytic midplane on
both sides) x = s on both sides up to the bracket and round-off divided by the minor radius, so
|c - psi_N| <= 2 s dx + dx^2 with dx = (bracket + 32 EPS (R0 + A)) / A.
"""
import json
import warnings
from types import SimpleNamespace

import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import edge as EDGE
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import kinetics as KI
from OpenFUSIONToolkit.TokaMaker.kinetic import placement as PL
from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DIF
from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet

EPS = np.finfo(float).eps
BRACKET = PL.LCFS_SCAN_STEP_M / 2.0 ** PL.LCFS_BISECTIONS
R0P, AP = 1.70, 0.62          # producer midplane
R0, A, E = 1.75, 0.55, 0.30   # fit midplane (linear and curved)
TI_COV = dict(points=dict(value=[2.0e3, 1.0e3], psi_N=[0.1, 0.6]), core_psi_n_max=None)
NAMES = ("ne", "te", "ni", "ti", "zeff", "nimp", "n_fast")
PSI = np.concatenate((np.linspace(0.0, 1.0, 41), [0.95, 0.99, 0.999]))


def _arrays():
    x = np.linspace(0.0, 1.0, 51)
    ne = 5e19 * (1.1 - 0.6 * x ** 2)
    te = 3e3 * (1.05 - x ** 2) + 50
    ti = 2.5e3 * (1.05 - x ** 2) + 60
    nf = 4e18 * np.exp(-(x / 0.4) ** 2)
    zvb = 1.8 + 0.4 * x
    return x, ne, te, ti, nf, zvb


def _table(r0=R0P, a=AP, c_start=0.0):
    c = np.linspace(c_start, 1.05, 106)
    return c, r0 + a * np.sqrt(c)


def _kin(placement=None, midplane="default", **kw):
    x, ne, te, ti, nf, zvb = _arrays()
    if isinstance(midplane, str) and midplane == "default":
        c, r = _table()
        midplane = (c, r, "synthetic producer")
    args = dict(zeff_candidates={"vb": ("zeff", zvb)}, zeff_source="vb", z_imp=6.0, coordinate="psi_n", n_fast=nf,
                n_fast_source="provider", ti_coverage=TI_COV, midplane_radius=midplane)
    args.update(kw)
    if placement is not None:
        args["placement"] = placement
    return KI.assemble_kinetic_inputs(x, ne, te, ti, **args)


class _FE:
    def __init__(self, psi_fn):
        self.psi_fn = psi_fn

    def eval(self, pts):
        return 0.2 - 0.1 * self.psi_fn(np.asarray(pts)[:, 0])      # psi_axis 0.2, psi_bry 0.1


class _GS:
    """TokaMaker-like stub: the outboard midplane of an analytic equilibrium with its axis at ``r0``."""

    def __init__(self, r0=R0, a=A, e=None, reach=True):
        self.o_point = (r0, 0.0)
        self.r0, self.a, self.e, self.reach = r0, a, e, reach
        self.fe_made = 0

    def psi_n(self, r):
        y = (np.asarray(r, float) - self.r0) / self.a
        v = y ** 2 if self.e is None else (y * (1.0 + self.e * y)) ** 2
        return v if self.reach else 0.5 * np.tanh(v)              # reach=False: psi_N never reaches 1

    def get_field_eval(self, kind):
        assert kind == "PSI"
        self.fe_made += 1
        return _FE(self.psi_n)

    def abspsi_to_normalized(self, v):
        return (np.asarray(v) - 0.2) / (0.1 - 0.2)


def _dx_identity():
    return (BRACKET + 32.0 * EPS * (R0 + A)) / A


# ------------------------------------------------------------------------------------------- default unchanged
def test_default_is_psi_n_and_builds_the_same_inputs_and_records():
    a = _kin()
    b = _kin(placement="psi_n")
    for k in (a, b):
        assert k.placement is None and not k.placed_by_minor_radius()
        assert "placement" not in k.record
    assert json.dumps(a.record, sort_keys=True) == json.dumps(b.record, sort_keys=True)
    for n in ("x",) + NAMES:
        assert np.array_equal(getattr(a, n), getattr(b, n))
    pa, pb = a.profiles_at(psi_n=PSI), b.profiles_at(psi_n=PSI)
    for n in NAMES:
        assert np.array_equal(pa[n], pb[n])
    assert np.array_equal(a.thermal_pressure_at(psi_n=PSI), b.thermal_pressure_at(psi_n=PSI))
    # x_map="psi_n_kept" on default inputs is the same evaluation; a map is refused
    pk = a.profiles_at(psi_n=PSI, x_map=KI.PSI_N_KEPT)
    assert all(np.array_equal(pk[n], pa[n]) for n in NAMES)
    pl = CM.fit_placement(_GS(), _kin(placement="minor_radius"))
    with pytest.raises(ValueError, match="only to kinetic inputs placed"):
        a.profiles_at(psi_n=PSI, x_map=pl)


def test_default_pass_geometry_and_fit_record_carry_no_placement(monkeypatch):
    calls = _patch_geometry(monkeypatch)
    lag = CM.evaluate_geometry(_GS(), _kin(), CM.CurrentModelSettings(r0=1.0))
    assert "placement" not in lag and calls["fit_placement"] == 0
    out, _, _ = _fit(monkeypatch, kin=SimpleNamespace(source="toy"))
    assert "placement" not in out.record


# ------------------------------------------------------------------------------------------------- refusals
def test_refusals():
    with pytest.raises(ValueError, match="placement must be one of"):
        _kin(placement="geometric")
    x, ne, te, ti, nf, zvb = _arrays()
    with pytest.raises(ValueError, match="for profiles on psi_N"):
        KI.assemble_kinetic_inputs(x, ne, te, ti, zeff_candidates={"vb": ("zeff", zvb)}, zeff_source="vb", z_imp=6.0,
                                   coordinate="rho_tor_norm", n_fast=nf, ti_coverage=TI_COV, placement="minor_radius")
    k = _kin(placement="minor_radius")
    assert k.placed_by_minor_radius()
    with pytest.raises(ValueError, match="pass x_map"):
        k.profiles_at(psi_n=PSI)
    with pytest.raises(ValueError, match="pass x_map"):
        k.thermal_pressure_at(psi_n=PSI)
    with pytest.raises(ValueError, match="x_map must be"):
        k.profiles_at(psi_n=PSI, x_map="rho")
    other = _kin(placement="minor_radius", midplane=(*_table(r0=1.69), "another producer"))
    with pytest.raises(ValueError, match="another|not a placement"):
        k.profiles_at(psi_n=PSI, x_map=CM.fit_placement(_GS(), other))
    pl = CM.fit_placement(_GS(), k)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        k.profiles_at(psi_n=np.array([0.5, 1.0 + 1e-9]), x_map=pl)
    with pytest.raises(ValueError, match="pass psi_n"):
        k.profiles_at(rho=PSI, x_map=pl)


# ---------------------------------------------------------------------------------------- assembly record
def test_assembly_record_of_the_placement():
    k = _kin(placement="minor_radius")
    r = k.record["placement"]
    assert r["requested"] == "minor_radius" and r["used"] == "minor_radius" and r["fallback"] is None
    assert r["near_axis_rule"]["name"] == "axis_offset_1mm"
    assert r["producer"]["ok"] is True and r["producer"]["r_axis_how"] == "table at coordinate 0"
    assert r["producer"]["source"] == "synthetic producer" and len(r["producer"]["sha256"]) == 64
    assert "n_fast" in r["carried"] and any("fast-ion pressure" in s for s in r["not_carried"])
    assert k.record["mapping"].startswith("minor radius")
    json.dumps(k.record)
    assert k.placement["producer"].ok and k.placement["near_axis"] == "axis_offset_1mm"


@pytest.mark.parametrize("midplane, reason", [
    (None, "no producer midplane table"),
    ("late", "fewer than 3 table points"),
])
def test_assembly_fallback_is_explicit_and_recorded(midplane, reason):
    if midplane == "late":
        c, r = _table(c_start=0.1)
        midplane = (c, r, "synthetic producer, no points near the axis")
    with pytest.warns(KI.PlacementFallbackWarning, match="assembly"):
        k = _kin(placement="minor_radius", midplane=midplane)
    assert not k.placed_by_minor_radius()
    rec = k.record["placement"]
    assert rec["used"] == "psi_n" and rec["fallback"]["stage"] == "assembly" and reason in rec["fallback"]["reason"]
    assert "FALLBACK" in k.record["mapping"] and reason in k.record["mapping"]
    # psi_N kept: the same values as the default inputs, with or without the stated x_map
    d = _kin(midplane=midplane).profiles_at(psi_n=PSI)
    for p in (k.profiles_at(psi_n=PSI), k.profiles_at(psi_n=PSI, x_map=KI.PSI_N_KEPT)):
        assert all(np.array_equal(p[n], d[n]) for n in NAMES)


# ------------------------------------------------------------------------------------ evaluation on one map
def test_every_array_rides_the_same_map():
    k = _kin(placement="minor_radius")
    pl = CM.fit_placement(_GS(e=E), k)
    c = pl.c_of_psi(PSI)
    p = k.profiles_at(psi_n=PSI, x_map=pl)
    for n in NAMES:
        assert np.array_equal(p[n], PchipInterpolator(k.x, getattr(k, n), extrapolate=False)(c)), n
    pt = k.thermal_pressure_at(psi_n=PSI, x_map=pl)
    assert np.array_equal(pt, KI.EC * (p["ne"] * p["te"] + (p["ni"] + p["nimp"]) * p["ti"]))
    assert c[0] == 0.0 and c[-4] == 1.0 and np.all(np.diff(c[:41]) > 0)
    # the composition is not the identity here (shifted axis, other minor radius, curved fit midplane)
    assert np.max(np.abs(c - PSI)) > 1e-3
    # psi_N kept on request (a starting state)
    q = k.profiles_at(psi_n=PSI, x_map=KI.PSI_N_KEPT)
    assert np.array_equal(q["te"], PchipInterpolator(k.x, k.te, extrapolate=False)(PSI))


def test_identity_map_reproduces_psi_n_kept():
    """The producer's midplane is the fit's own (both R = R0 + A sqrt(.)): c = psi_N to the derived bound."""
    c_, r_ = np.linspace(0.0, 1.05, 106), R0 + A * np.sqrt(np.linspace(0.0, 1.05, 106))
    k = _kin(placement="minor_radius", midplane=(c_, r_, "own midplane"))
    pl = CM.fit_placement(_GS(), k)
    dx = _dx_identity()
    s = np.sqrt(PSI)
    c = pl.c_of_psi(PSI)
    assert np.all(np.abs(c - PSI) <= 2.0 * s * dx + dx ** 2 + 4.0 * EPS)
    kept = _kin(midplane=(c_, r_, "own midplane")).profiles_at(psi_n=PSI)
    placed = k.profiles_at(psi_n=PSI, x_map=pl)
    for n in NAMES:
        slope = np.max(np.abs(np.diff(getattr(k, n)) / np.diff(k.x)))
        bound = 2.0 * slope * (2.0 * dx + dx ** 2 + 4.0 * EPS) + 16.0 * EPS * np.max(np.abs(getattr(k, n)))
        assert np.max(np.abs(placed[n] - kept[n])) <= bound, n


def test_temperature_factor_copy_keeps_the_placement():
    k = _kin(placement="minor_radius")
    pl = CM.fit_placement(_GS(e=E), k)
    ks = k.with_temperature_factor(1.1)
    assert ks.placement is k.placement and ks.placed_by_minor_radius()
    c = pl.c_of_psi(PSI)
    p = ks.profiles_at(psi_n=PSI, x_map=pl)
    assert np.array_equal(p["te"], PchipInterpolator(k.x, k.te * 1.1, extrapolate=False)(c))
    assert np.array_equal(p["ne"], k.profiles_at(psi_n=PSI, x_map=pl)["ne"])
    with pytest.raises(ValueError, match="pass x_map"):
        ks.profiles_at(psi_n=PSI)


def test_no_placed_values_are_cached_between_maps():
    k = _kin(placement="minor_radius")
    pl1 = CM.fit_placement(_GS(r0=1.75, e=E), k)
    pl2 = CM.fit_placement(_GS(r0=1.77, e=0.1), k)
    a1 = k.profiles_at(psi_n=PSI, x_map=pl1)
    a2 = k.profiles_at(psi_n=PSI, x_map=pl2)
    b1 = k.profiles_at(psi_n=PSI, x_map=pl1)
    assert np.max(np.abs(a1["te"] - a2["te"])) > 1.0
    for n in NAMES:
        assert np.array_equal(a1[n], b1[n])
        assert np.array_equal(a2[n], PchipInterpolator(k.x, getattr(k, n), extrapolate=False)(pl2.c_of_psi(PSI)))
    # the inputs' interpolator cache holds functions of the producer coordinate only, one per name
    assert set(k.__dict__["_interp"]) <= set(NAMES)


# ------------------------------------------------------------------------------------------ the pass geometry
def _patch_geometry(monkeypatch):
    """evaluate_geometry with stub geometry, averages, bootstrap and conductivity: what is tested is which kinetic
    values it evaluates and whether it builds the map."""
    calls = dict(fit_placement=0)
    real = CM.fit_placement

    def counted(gs, kin):
        calls["fit_placement"] += 1
        return real(gs, kin)

    layer = SimpleNamespace(psi_n=np.linspace(0.99, 1.0, 5))
    geom = SimpleNamespace(meta=dict(outer_layer_geometry=layer, psi_n_edge=0.99,
                                     psi_n_samples=np.linspace(0.01, 0.99, 50),
                                     rho_samples=np.sqrt(np.linspace(0.01, 0.99, 50))))
    rmap = SimpleNamespace(psin_of_rho=lambda r: np.asarray(r, float) ** 2,
                           rho_of_psin=lambda p: np.sqrt(np.asarray(p, float)))
    monkeypatch.setattr(CM, "fit_placement", counted)
    monkeypatch.setattr(CM, "from_tokamaker", lambda gs, r0, **kw: geom)
    monkeypatch.setattr(CM, "rho_map_from_geometry", lambda g, l: rmap)
    monkeypatch.setattr(CM, "solver_jdotb", lambda gs, ge, te, ti, ne, ni, zeff, F, **kw: (
        np.asarray(te, float) * 0.0 + 1.0, {}, dict(f_t=np.full(len(ge), 0.3), eps=np.full(len(ge), 0.2))))
    monkeypatch.setattr(CM, "neoclassical_conductivity", lambda ne, te, *a, **kw: (np.asarray(te, float) * 1e3, {}))

    def fsa(self, psi):
        n = len(psi)
        one = np.ones(n)
        return {"F": one, "<1/R^2>": one, "<Bp^2>": one, "q": one, "<1/R>": one, "<R>": one, "R_min": one,
                "R_max": one, "psi_axis": 0.2, "psi_boundary": 0.1}

    monkeypatch.setattr(_GS, "get_fsa", fsa, raising=False)
    monkeypatch.setattr(_GS, "get_q", lambda self, psi: (None, np.ones(len(psi))), raising=False)
    return calls


def test_pass_geometry_builds_the_map_on_every_call(monkeypatch):
    calls = _patch_geometry(monkeypatch)
    cfg = CM.CurrentModelSettings(r0=1.0)
    k = _kin(placement="minor_radius")
    gs1, gs2 = _GS(e=E), _GS(r0=1.77, e=0.1)
    lag1 = CM.evaluate_geometry(gs1, k, cfg)
    lag2 = CM.evaluate_geometry(gs2, k, cfg)
    assert calls["fit_placement"] == 2 and gs1.fe_made == 1 and gs2.fe_made == 1
    for lag in (lag1, lag2):
        ge = lag["phys"]["psi_n"]
        want = k.profiles_at(psi_n=ge, x_map=lag["placement"])
        assert all(np.array_equal(lag["kin"][n], want[n]) for n in NAMES)
    assert np.max(np.abs(lag1["kin"]["te"] - lag2["kin"]["te"])) > 1.0
    # the temperature-factor copy rides the same map (the pass evaluates kinetics_at(kin, params))
    lag3 = CM.evaluate_geometry(gs1, CM.kinetics_at(k, dict(s_temp=1.1)), cfg)
    np.testing.assert_array_equal(lag3["kin"]["te"], PchipInterpolator(k.x, k.te * 1.1, extrapolate=False)(
        lag3["placement"].c_of_psi(lag3["phys"]["psi_n"])))
    # after an assembly fallback: psi_N kept, no map built
    with pytest.warns(KI.PlacementFallbackWarning):
        kf = _kin(placement="minor_radius", midplane=None)
    lagf = CM.evaluate_geometry(gs1, kf, cfg)
    assert "placement" not in lagf and calls["fit_placement"] == 3


def test_ray_failure_is_a_model_failure_never_a_switch():
    k = _kin(placement="minor_radius")
    with pytest.raises(CM.ModelFailure, match="no fallback in a pass"):
        CM.fit_placement(_GS(reach=False), k)


def test_geometry_hand_off_keeps_its_own_map():
    k = _kin(placement="minor_radius")
    cfg = CM.CurrentModelSettings(r0=1.0)
    pl = CM.fit_placement(_GS(e=E), k)
    snap = object()
    g = dict(lag=dict(placement=pl, wall_s=0.0), kin=k, cfg=cfg, cfg_values=CM._settings_values(cfg), snap=snap)
    prev = DIF.set_speed_memo(True)
    try:
        handed = CM._handed_geometry(snap, g, k, cfg)
        assert handed is not None and handed["placement"] is not pl
        a = k.profiles_at(psi_n=PSI, x_map=handed["placement"])
        b = k.profiles_at(psi_n=PSI, x_map=pl)
        assert all(np.array_equal(a[n], b[n]) for n in NAMES)
        assert CM._handed_geometry(object(), g, k, cfg) is None                         # another snapshot
        assert CM._handed_geometry(snap, g, k.with_temperature_factor(1.1), cfg) is None  # other inputs
    finally:
        DIF.set_speed_memo(prev)


def test_table_function_memo_holds_one_table_per_function():
    rho = np.linspace(0.0, 1.0, 21)
    prev = DIF.set_speed_memo(True)
    try:
        f1 = DIF.as_profile_function((rho, 1.0 + rho))
        f2 = DIF.as_profile_function((rho, 2.0 + rho))
        q = np.linspace(0.05, 0.95, 7)
        a, b, a2 = f1(0.0, q), f2(0.0, q), f1(0.0, q)
        assert np.array_equal(a, a2) and not np.allclose(a, b)
        np.testing.assert_allclose(b - a, 1.0, rtol=0, atol=1e-14)
    finally:
        DIF.set_speed_memo(prev)


# ----------------------------------------------------------------------------- per-pass label change (loop)
def test_pass_loop_records_the_label_change_per_pass(monkeypatch):
    n = 24
    rho = np.linspace(0.0, 1.0, n)
    xstar = 1.0 + np.cos(2.0 * rho)
    k = _kin(placement="minor_radius")
    axes = iter(1.75 + 2e-3 * 0.5 ** np.arange(200))
    made = []

    class FM:
        state = xstar + 0.1 * np.sin(5.0 * rho)
        gs = None

        def solve(self, j, p, ip, init="keep", label="", lock_case=True):
            self.state = np.asarray(j[1], float).copy()
            return SimpleNamespace(converged=True, status="converged", record={"attempts": [{"its": 1}]}, wall_s=0.0,
                                   stats=dict(R_axis=1.7, Z_axis=0.0, l_i=1.0, q_0=1.0, Ip=1.0))

        def snapshot(self):
            return self.state.copy()

        def restore(self, s):
            self.state = s.copy()

        def update_probe_correction(self):
            return 0.0

    fm = FM()

    def geom(gs, kin, cfg):
        pl = CM.fit_placement(_GS(r0=next(axes), e=E), kin)
        made.append(pl)
        return dict(wall_s=0.0, placement=pl)

    def assemble(lag, kin, src, params, cfg, ip, z0=None, state=None):
        out = xstar + 0.5 * (fm.state - xstar)
        return dict(orbit_z=None, wall_s=0.0, fractions={}, sawtooth={}, knots={"n": n}, jphi_cmp=out, jphi=out,
                    x=rho, rho_knots=rho, rho_cmp=rho, p=np.zeros(n))

    monkeypatch.setattr(CM, "evaluate_geometry", geom)
    monkeypatch.setattr(CM, "assemble", assemble)
    monkeypatch.setattr(CM, "q_check", lambda lag, asm, stats, cfg: dict(passed=True, max_rel=0.0))
    res = CM.consistent_solve(fm, k, None, {}, CM.CurrentModelSettings(r0=1.0, max_passes=60), ip=1.0)
    assert res.converged
    recs = res.record["passes"]
    assert "placement_label_change" not in recs[0]
    hist = [r["placement_label_change"] for r in recs[1:]]
    assert len(hist) == len(recs) - 1 and len(made) == len(recs)
    for i, h in enumerate(hist):
        want = CM.placement_label_change(made[i], made[i + 1])
        assert h == want and np.isfinite(h["max_abs_mm"]) and h["edge_max_abs_mm"] <= h["max_abs_mm"]
    assert hist[-1]["max_abs_mm"] < hist[0]["max_abs_mm"]


# ------------------------------------------------------------------------------------------------- the fit
A_ = np.array([[2.0], [-1.0], [0.5], [3.0]])
B_ = np.array([0.3, -0.2, 0.1, 0.05])
X0 = np.linspace(0.0, 1.0, 11)
INIT = (X0, 1.0e6 * (1.0 - X0 ** 2), 4.0e4 * (1.0 - X0 ** 2) ** 2)


class FakeFM:
    def __init__(self):
        self.theta_state = None
        self.n_solves = 0
        self.probe_correction = np.zeros(2)
        self.gs = None
        self.ms = MeasurementSet("toy", 0.0, 0.0, {"flux_loop": ConstraintGroup(
            "flux_loop", ["a", "b", "c", "d"], np.zeros(4), np.ones(4), np.ones(4, bool))})
        self.rows_record = {"coils": {"per_coil": {}}}
        self.restores = []
        self.target = "reference"

    def snapshot(self):
        return dict(theta=self.theta_state, tag=f"snap{self.n_solves}")

    def restore(self, snap):
        self.restores.append(snap["tag"])
        self.theta_state = snap["theta"]

    def anchor_target(self):
        return self.target

    def set_anchor_target(self, t):
        self.target = t

    def settings_record(self):
        return {"settings": {"mock": True}, "n_solves": self.n_solves}

    def boundary_distance(self):
        return {"rms_m": 0.0}


class BookFM(FakeFM):
    """A stub forward model with the cumulative bookkeeping of :class:`.forward.ForwardModel` (solve counter,
    iteration log, solve history, taper restarts, edge-taper case), already holding the entries of earlier fits."""

    def __init__(self):
        super().__init__()
        self.n_solves = 5
        self.iteration_log = [dict(label="earlier:a", its=7, kind="solve", stopped_at_limit=False),
                              dict(label="earlier:a:verify", its=1, kind="verify", stopped_at_limit=False)]
        self.history = [dict(label="earlier:a", residuals=[1.0, 1e-9])]
        self.taper_restarts = []
        self.case = EDGE.EdgeTaperCase(case_id="toy", setting=EDGE.EdgeTaperSetting(mode=EDGE.EdgeTaperMode.AUTO))
        self.case.locked, self.case.decided_by = False, "toy:earlier:a"
        self.case.history.append(dict(label="toy:earlier:a", status="converged", taper_applied=False))

    def book(self, label, placed):
        tag = ("placed:" if placed else "kept:") + label
        for i in range(3):
            self.iteration_log.append(dict(label=f"{tag}:{i}", its=10 + i, kind="solve", stopped_at_limit=False))
            self.history.append(dict(label=f"{tag}:{i}", residuals=[1.0]))
            self.case.history.append(dict(label=f"toy:{tag}:{i}", status="failed" if placed else "converged",
                                          taper_applied=placed))
        if placed and self.case.locked is not True:
            self.case.locked, self.case.spec, self.case.decided_by = True, self.case.setting.spec, f"toy:{tag}"
            self.taper_restarts.append(f"limit cycle at {tag}")

    def iteration_record(self, start=0):
        log = self.iteration_log[int(start):]
        return dict(n_solves=len(log), its=[e["its"] for e in log], kind=[e["kind"] for e in log])

    def state(self):
        return dict(n_solves=self.n_solves, log=[e["label"] for e in self.iteration_log],
                    history=[e["label"] for e in self.history], restarts=list(self.taper_restarts),
                    case=json.dumps(self.case.as_dict(), sort_keys=True, default=str))


def _fit(monkeypatch, kin, fail=lambda kin, label: False, start_retry=False, lag_of=None, fm=None):
    """The consistent solve replaced by a stand-in: it fails when ``fail(kin, label)``; ``lag_of(kin)`` gives the
    (lag, final_geometry) pair of a converged solve.  On a forward model with bookkeeping (:class:`BookFM`) every
    stand-in call also logs its three solves, and a call under the minor-radius placement locks the edge-taper case
    tapered."""
    seen = []

    def consistent(fm_, kin_, src, params, cfg, start, z0, label, initial_profiles=None, state_fn=None, **kw):
        fm_.n_solves += 3
        placed_now = bool(getattr(kin_, "placed_by_minor_radius", lambda: False)())
        if isinstance(fm_, BookFM):
            fm_.book(label, placed_now)
        ok = not fail(kin_, label)
        seen.append(dict(label=label, placed=bool(getattr(kin_, "placed_by_minor_radius", lambda: False)()),
                         kin=kin_))
        if ok:
            fm_.theta_state = params["log_strength"]
        solve = SimpleNamespace(stats={"q_0": 1.0}, status="converged" if ok else "failed",
                                record={"policy": {"verification": {"verdict": "PASS"}}})
        lag, fin, passes = ({"lag": True}, None, [])
        if ok and lag_of is not None:
            lag, fin, passes = lag_of(kin_)
        return CM.ConsistentResult(ok, "consistent" if ok else "solve_failed", 3,
                                   {"orbit_z": None, "fractions": {}} if ok else None, lag, solve,
                                   {"passes": passes, "reason": None if ok else "injected"}, 0.01,
                                   final_geometry=fin)

    def lagged(fm_, lag, kin_, src, params, cfg, ip=None, start=None, z0=None, label=""):
        fm_.n_solves += 1
        fm_.theta_state = params["log_strength"]
        return SimpleNamespace(converged=True, status="converged"), {}, "converged"

    def residual_vector(fm_, ms, groups, settings, roles):
        r = A_[:, 0] * (fm_.theta_state - 2.0) + B_
        return r, [("flux_loop", s) for s in "abcd"], SimpleNamespace(model={}, excluded={}, notes=[])

    monkeypatch.setattr(FIT, "_consistent", consistent)
    monkeypatch.setattr(FIT._cm, "lagged_solve", lagged)
    monkeypatch.setattr(FIT, "residual_vector", residual_vector)
    monkeypatch.setattr(FIT, "score", lambda *a, **k: SimpleNamespace(model={}, excluded={}, notes=[]))
    monkeypatch.setattr(FIT, "chi2_summary", lambda tab: {"total": (0.0, 0, 0.0)})
    monkeypatch.setattr(FIT, "constraints_table", lambda *a, **k: {})
    fm = FakeFM() if fm is None else fm
    src = SimpleNamespace(source="toy", convention={})
    cfg = CM.CurrentModelSettings(r0=1.0, core_relaxation="periodic_orbit")
    fs = FIT.FitSettings(anchor_follow=False, free=("log_strength", "a_corr"), start_retry=start_retry)
    out = FIT.reconstruct(fm, kin, src, cfg, fs, params0=dict(log_strength=0.5, f=0.37), initial_profiles=INIT,
                          steady_state_check=False)
    return out, seen, fm


def _lags(kin):
    """A converged solve's lag (the map its last solve used) and final geometry (the map on the converged state)."""
    pu = CM.fit_placement(_GS(r0=1.7502, e=E), kin)
    pn = CM.fit_placement(_GS(r0=1.7500, e=E), kin)
    passes = [dict(k=0), dict(k=1, placement_label_change=CM.placement_label_change(pu, pn))]
    return dict(placement=pu), dict(lag=dict(placement=pn)), passes


def test_fit_record_with_the_placement_in_use(monkeypatch):
    k = _kin(placement="minor_radius")
    out, seen, fm = _fit(monkeypatch, k, lag_of=_lags)
    assert out.status == "converged" and all(s["placed"] for s in seen)
    r = out.record["placement"]
    assert r["requested"] == "minor_radius" and r["used"] == "minor_radius" and r["fallback"] is None
    assert r["near_axis_rule"]["name"] == "axis_offset_1mm" and r["producer"]["ok"] and r["stages"] == 1
    assert r["final_map"]["computed"] is True and len(r["final_map"]["fit"]["x"]) == 101
    lr = r["label_residual"]
    assert set(lr) >= {"all", "edge", "sign", "edge_psi_n_min"} and lr["all"]["max_abs_mm"] >= lr["edge"]["max_abs_mm"]
    # an axis 0.2 mm apart moves the labels by at most that much (both maps on the same producer table)
    assert 0.0 < lr["all"]["max_abs_mm"] <= 0.2 + 1e-6
    assert r["label_change_history"]["passes"][0]["k"] == 1
    assert len(r["displacement"]["dR_mm"]) == 101 and len(r["final_map"]["dpsi_at"]) == len(PL.DPSI_RECORD_AT)
    assert out.record["kinetics_record"]["placement"]["used"] == "minor_radius"
    json.dumps(r)
    assert fm.restores.count("snap0") == 0                        # no fallback, nothing put back


def test_fit_record_without_a_consistent_center(monkeypatch):
    k = _kin(placement="minor_radius")
    out, _, _ = _fit(monkeypatch, k)                              # the stand-in carries no maps
    r = out.record["placement"]
    assert r["used"] == "minor_radius" and r["final_map"]["computed"] is False and r["label_residual"] is None


def test_first_center_fallback_reruns_the_whole_fit_with_psi_n_kept(monkeypatch):
    k = _kin(placement="minor_radius")
    with pytest.warns(KI.PlacementFallbackWarning, match="first center"):
        out, seen, fm = _fit(monkeypatch, k, fail=lambda kin, label: kin.placed_by_minor_radius(), start_retry=True)
    assert out.status == "converged"
    assert [s["label"] for s in seen][:1] == ["fit:center0"] and seen[0]["placed"]
    assert not any(s["placed"] for s in seen[1:]) and seen[1]["label"] == "fit:center0"
    assert fm.restores[0] == "snap0"                              # the starting state was put back first
    r = out.record["placement"]
    assert r["requested"] == "minor_radius" and r["used"] == "psi_n"
    fb = r["fallback"]
    assert fb["stage"] == "first_center" and "did not start" in fb["reason"]
    assert fb["first_attempt"]["status"] == "failed_initial_consistency"
    assert fb["first_attempt"]["center0_status"] == "solve_failed"
    assert r["final_map"] is None and r["label_residual"] is None
    kr = out.record["kinetics_record"]
    assert kr["placement"]["used"] == "psi_n" and "FALLBACK" in kr["mapping"]
    # the inputs the rerun used are the same arrays, psi_N kept
    k2 = seen[-1]["kin"]
    assert k2 is not k and all(np.array_equal(getattr(k2, n), getattr(k, n)) for n in NAMES)
    assert k2.profiles_at(psi_n=PSI)["te"].shape == PSI.shape
    assert k.placed_by_minor_radius()                             # the caller's object is not changed
    json.dumps(r)


def test_first_center_fallback_happens_once_and_only_for_a_failed_start(monkeypatch):
    k = _kin(placement="minor_radius")
    with pytest.warns(KI.PlacementFallbackWarning):
        out, seen, _ = _fit(monkeypatch, k, fail=lambda kin, label: True)
    assert out.status == "failed_initial_consistency"
    assert [s["placed"] for s in seen] == [True, False]           # one rerun, no loop
    assert out.record["placement"]["fallback"]["stage"] == "first_center"
    # a fit that starts is never re-run, whatever happens later
    with warnings.catch_warnings():
        warnings.simplefilter("error", KI.PlacementFallbackWarning)
        ok, seen2, _ = _fit(monkeypatch, k, fail=lambda kin, label: ":center0" not in label, lag_of=_lags)
    assert all(s["placed"] for s in seen2) and ok.record["placement"]["fallback"] is None


def test_assembly_fallback_reaches_the_fit_record_without_a_rerun(monkeypatch):
    with pytest.warns(KI.PlacementFallbackWarning):
        k = _kin(placement="minor_radius", midplane=None)
    out, seen, fm = _fit(monkeypatch, k)
    assert len(seen) >= 1 and not any(s["placed"] for s in seen) and "snap0" not in fm.restores
    r = out.record["placement"]
    assert r["used"] == "psi_n" and r["fallback"]["stage"] == "assembly"


def test_separatrix_te_record_names_the_applied_label():
    k = _kin(placement="minor_radius")
    radial = dict(computed=True, edge_r_ours_m=R0P + AP * 1.0 - 0.002)
    rec = FIT.separatrix_te_record(radial, k)
    assert rec["placement"] == "minor_radius" and rec["producer_coordinate_applied_at_our_separatrix"] == 1.0
    assert rec["te_applied_at_our_separatrix_eV"] == pytest.approx(float(k.te[-1]), rel=0, abs=1e-9)
    d = FIT.separatrix_te_record(radial, _kin())
    assert "placement" not in d and d["te_eV"] == rec["te_eV"]


def test_first_center_fallback_rerun_starts_from_the_counts_before_the_first_attempt(monkeypatch):
    """O271-2: the failed first attempt's solves leave the forward model's cumulative counters, iteration log, solve
    history, taper restarts and edge-taper case (lock and solve list); they are kept in the fallback record.  The
    bookkeeping after the fallback equals that of a fit made directly with the same psi_N-kept inputs."""
    k = _kin(placement="minor_radius")
    before = BookFM().state()
    with pytest.warns(KI.PlacementFallbackWarning, match="first center"):
        out, seen, fm = _fit(monkeypatch, k, fail=lambda kin, label: kin.placed_by_minor_radius(), start_retry=True,
                             fm=BookFM())
    assert out.status == "converged" and seen[0]["placed"] and not seen[-1]["placed"]
    n_placed = sum(1 for s in seen if s["placed"])
    fa = out.record["placement"]["fallback"]["first_attempt"]["forward"]
    assert fa["n_solves"] == 3 * n_placed and fa["iteration_log"]["n_entries"] == 3 * n_placed
    assert fa["iteration_log"]["record"]["n_solves"] == 3 * n_placed
    assert fa["history"]["n_entries"] == 3 * n_placed and all(x.startswith("placed:") for x in fa["history"]["labels"])
    ec = fa["edge_taper_case"]
    assert ec["locked_before"] is False and ec["locked_after"] is True and ec["same_case_object"] is True
    assert len(ec["solves"]) == 3 * n_placed and all(x["taper_applied"] for x in ec["solves"])
    assert fa["taper_restarts"] == ["limit cycle at placed:fit:center0"]
    json.dumps(out.record["placement"])
    # nothing of the first attempt is left in the forward model's bookkeeping
    st = fm.state()
    assert not any("placed:" in x for x in st["log"] + st["history"] + st["restarts"]) and "placed:" not in st["case"]
    assert fm.case.locked is False and fm.case.decided_by == "toy:earlier:a" and fm.case.spec is None
    assert st["log"][:2] == before["log"] and st["history"][:1] == before["history"]
    assert fm.n_solves == before["n_solves"] + out.record["n_solves"]
    # the same as a fit made directly with the psi_N-kept inputs on a forward model in the state before the attempt
    k_kept = k.psi_n_kept(stage="first_center", reason="direct")
    direct, seen_d, fm_d = _fit(monkeypatch, k_kept, fm=BookFM())
    assert [s["label"] for s in seen_d] == [s["label"] for s in seen if not s["placed"]]
    assert fm_d.state() == st and direct.record["n_solves"] == out.record["n_solves"]


def test_covariance_note_is_stated_only_when_the_placement_is_used(monkeypatch):
    """O271-3: the fit's placement record states that the covariance omits d(placement)/d(parameters), with the
    placement in use; with psi_N kept (a fallback) the field is None."""
    out, _, _ = _fit(monkeypatch, _kin(placement="minor_radius"), lag_of=_lags)
    r = out.record["placement"]
    assert r["used"] == "minor_radius" and r["covariance_note"] == FIT.PLACEMENT_COVARIANCE_NOTE
    assert "d(placement)/d(parameters)" in r["covariance_note"]
    out2, _, _ = _fit(monkeypatch, _kin(placement="minor_radius"))      # no consistent center: still in use
    assert out2.record["placement"]["covariance_note"] == FIT.PLACEMENT_COVARIANCE_NOTE
    with pytest.warns(KI.PlacementFallbackWarning):
        k = _kin(placement="minor_radius", midplane=None)
    out3, _, _ = _fit(monkeypatch, k)
    assert out3.record["placement"]["used"] == "psi_n" and out3.record["placement"]["covariance_note"] is None
