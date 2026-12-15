#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the time-averaged q floor, the default core treatment of the current
model: the RESISTIVE floor (``sawtooth.resistive_floor_steady`` and ``ResistiveFloor``, the stationary-sawtooth rule
of FUSE's current-diffusion actor).

Synthetic geometry (analytic separatrix-like surfaces, defined below; no solver).  The model's steady state at the
fixture's Ip keeps q > 1.6 everywhere; at 2.2 times that Ip it has q < 1 inside rho ~0.56 with q ~2.7 at the domain
edge, so the floor q = 1 acts there.

Checked (the tests that pin the radius to a face select FUSE's grid rule,
``rule="grid"``, kept for comparison -- the default continuous rule is tested in
``test_TokaMaker_kinetic_q_floor_continuous.py``): Ip conserved, the resistivity inside the flattening radius equal
to its value there and unchanged outside, q raised, FUSE's steady-state rule (the first face from the axis whose
steady state has q >= floor everywhere, else the outermost face below the floor, recorded), no current jump at the
flattening radius in the grid limit, the identity where q >= floor, refusal at the domain edge, the inner and outer
crossings of a reversed-shear profile.  The default treatment of a single slice (the floor on the MODEL state, the
corrections added after it, bit-identical to the plain steady state where the floor does not act).
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import coordinates as CO
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import sawtooth as SAW
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState
from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import MU0, FluxSurfaceGeometry, OuterLayerGeometry


# ---------------------------------------------------------------- the analytic separatrix-like geometry
# (shared helpers, collected in the namespace GEO)
R0, B0, F0, DPSI, IP, C = 1.7, 2.0, 3.4, 0.18, 1.2e6, 0.995


def F(x):
    return F0 * (1.0 - 0.02 * x)


def g1(x):
    return (1.0 + 0.08 * x) / R0 ** 2


def q_ref(x, q0=1.1):
    return q0 + 2.2 * x ** 2 - 0.5 * np.log(np.maximum(1.0 - x, 1e-300))


def _lag(q0=1.1, sigma_scale=1.0):
    """A lagged-input dict like ``current_model.evaluate_geometry`` returns, on analytic surfaces."""
    xs = np.linspace(np.sqrt(1e-3), np.sqrt(C), 200) ** 2
    xs[-1] = C
    q = q_ref(xs, q0)
    vps = 4 * np.pi ** 2 * q / (F(xs) * g1(xs))
    iref = IP * (1.6 * xs - 0.6 * xs ** 2)
    bp2 = 2 * np.pi * MU0 * iref / vps
    geom = FluxSurfaceGeometry.from_psi_coordinates(xs, 0.0, DPSI, vps, bp2, g1(xs), F(xs), B0=B0, R0=R0, nrho=201,
                                                    psi_n_edge=C)
    xl = 1.0 - (1.0 - C) * np.geomspace(1.0, 1e-2, 40)
    xl[0] = C
    ql = q_ref(xl, q0)
    vl = 4 * np.pi ** 2 * ql / (F(xl) * g1(xl))
    layer = OuterLayerGeometry.from_psi_coordinates(xl, 0.0, DPSI, vl, g1(xl), F(xl),
                                                    avg_grad_psi2_r2=2 * np.pi * MU0 * IP * (1.6 * xl - 0.6 * xl ** 2) / vl,
                                                    fpol_lcfs=F(1.0))
    ge = np.unique(np.concatenate((np.linspace(1e-3, C, 300), xl)))
    sig = sigma_scale * 1.0e8 * (0.02 + 0.98 * np.clip(1.0 - ge ** 2, 0.0, None) ** 1.5)
    to_rho, to_psin = CM._psin_to_rho(np.asarray(geom.meta["psi_n_samples"]), np.asarray(geom.meta["rho_samples"]))
    rmap = CO.rho_map_from_geometry(geom, layer)
    phys = dict(psi_n=ge, rho=rmap.rho_of_psin(ge), q=q_ref(ge, q0), F=F(ge), inv_r2=g1(ge), b2=F(ge) ** 2 * g1(ge))
    return dict(geom=geom, layer=layer, psi_n_edge=C, to_rho=to_rho, to_psin=to_psin, rho_map=rmap, phys=phys,
                sigma=sig, jbs=B0 * 4.0e5 * np.exp(-((ge - 0.975) / 0.02) ** 2))


GEO = SimpleNamespace(IP=IP, R0=R0, DPSI=DPSI, _lag=_lag)


# (shared helpers, collected in the namespace LR)
def _fixture_inputs():
    lag = GEO._lag()
    ph = lag["phys"]
    ph["inv_r"] = np.sqrt(ph["inv_r2"])
    ph["r_avg"] = np.full_like(ph["psi_n"], GEO.R0)
    lag["dpsi"] = GEO.DPSI
    kin = SimpleNamespace(thermal_pressure_at=lambda psi_n=None, rho=None: 2.0e4 * (1.0 - np.asarray(psi_n, float)),
                          coordinate="psi_n")
    src = SimpleNamespace(jdotb_at=lambda ge, **kw: np.zeros_like(np.asarray(ge, float)),
                          p_fast_at=lambda x, rho=None: np.zeros_like(np.asarray(x, float)))
    return lag, kin, src


LR = SimpleNamespace(_fixture_inputs=_fixture_inputs)


IP_LOW_Q = 2.2 * GEO.IP           # q < 1 in the core of the model's steady state on the fixture geometry
ULP2 =4.5e-16                    # relative: two ulps, the diffusion's 1/(1/sigma) round trip through its resistivity hook


def _steady(ip, n=100):
    lag = GEO._lag()
    sol = CM.build_solver(lag, lag["jbs"], ip)
    return sol, sol.steady_state(CurrentState.uniform_faces(n))


def _face_q(sol, st):
    return SAW.face_q(st, sol.geometry_at(st.time).phi_b)


def test_resistive_floor_conserves_ip_flattens_the_resistivity_and_raises_q():
    # FUSE's grid rule (rule="grid", kept for comparison; the default continuous rule: test_q_floor_continuous.py)
    sol, st0 = _steady(IP_LOW_Q)
    rf = st0.rho_faces
    st, rec, s2 = SAW.resistive_floor_steady(sol, rf, 1.0, rule="grid")
    p0, p1 = sol.profiles(st0), s2.profiles(st)
    assert rec["acted"] and rec["q_min_before"] < 1.0
    k = rec["n_cells_flattened"]
    assert k >= 1 and rec["rho_floor"] == rf[k]
    # Ip is the steady state's own Ip condition; the boundary gauge is kept
    assert p1["ip"] == p0["ip"] == pytest.approx(IP_LOW_Q, rel=1e-12) and st.psi_boundary == st0.psi_boundary
    # the resistivity on every cell inside the flattening radius is the plain profile's value AT that radius
    # (eq. F1); outside it is unchanged (to the hook's 1/(1/sigma) round trip)
    rc = st.rho_cells
    sig_inv = float(sol.sigma_fn(0.0, np.array([rf[k]]))[0])
    np.testing.assert_allclose(p1["conductivity"][rc < rf[k]], sig_inv, rtol=ULP2, atol=0)
    np.testing.assert_allclose(p1["conductivity"][rc > rf[k]], p0["conductivity"][rc > rf[k]], rtol=ULP2, atol=0)
    # the core current is flatter (less on the axis) and q is raised; the face q of the operator is the profiles' q
    assert p1["jdotb"][0] < p0["jdotb"][0] and rec["q_min_after"] > rec["q_min_before"]
    np.testing.assert_allclose(_face_q(s2, st), p1["q"], rtol=1e-12)
    assert st.meta["q_floor"]["rho_floor"] == rec["rho_floor"] and st.meta["q_floor"]["form"] == "resistive"
    # the modifier is attached to a copy of the solver, never to the solver itself, and only once
    assert sol.resistivity_modifier is None and isinstance(s2.resistivity_modifier, SAW.ResistiveFloor)
    with pytest.raises(ValueError, match="already has"):
        SAW.ResistiveFloor(s2, 1.0, rho_inv=rf[k], rho_faces=rf).with_solver()


@pytest.mark.parametrize("fac", [1.74, 1.86, 2.2])
def test_resistive_floor_takes_the_flattening_radius_by_the_fuse_steady_state_rule(fac):
    """FUSE's grid rule (rule="grid", kept for comparison): the first face from the axis whose steady state has
    q >= floor on every face; when none up to the outermost face where the plain state's q is below the floor does,
    that outermost face, recorded as not meeting the floor."""
    sol, st0 = _steady(fac * GEO.IP)
    rf = st0.rho_faces
    q0 = _face_q(sol, st0)
    k_max = int(np.flatnonzero(q0 < 1.0)[-1])
    st, rec, s2 = SAW.resistive_floor_steady(sol, rf, 1.0, rule="grid")
    k = rec["n_cells_flattened"]

    def meets(j):
        f = SAW.ResistiveFloor(sol, 1.0, rho_inv=rf[j], rho_faces=rf).with_solver()
        return bool(np.all(_face_q(f, f.steady_state(rf)) >= 1.0))

    assert 1 <= k <= k_max and rec["n_steady_states"] == k + 1
    assert not any(meets(j) for j in range(1, k))
    if rec["q_floor_met"]:
        assert meets(k) and rec["q_min_after"] >= 1.0
    else:
        assert k == k_max and not meets(k) and rec["q_min_after"] < 1.0
    assert rec["q_floor_met"] is (fac < 2.0)           # the fixture: met below about 2.0 Ip, not met at 2.2 Ip


def test_resistive_floor_has_no_current_jump_at_the_flattening_radius_in_the_grid_limit():
    """The step of <J.B> between the two cells around the flattening radius shrinks with the cell size (only the
    half-cell discretization of the resistivity at the radius is left)."""
    lag = GEO._lag()
    sol = CM.build_solver(lag, lag["jbs"], IP_LOW_Q)
    step_res = {}
    for n in (100, 400):
        rf = CurrentState.uniform_faces(n)
        st, rec, s2 = SAW.resistive_floor_steady(sol, rf, 1.0)
        j = s2.profiles(st)["jdotb"]
        k = rec["n_cells_flattened"]
        step_res[n] = abs(j[k] - j[k - 1]) / abs(j[k - 1])
    assert step_res[400] <= 0.3 * step_res[100]                  # first order in the cell size (ratio 0.25)


def test_resistive_floor_is_the_identity_where_q_is_above_the_floor_and_refuses_the_edge():
    sol, st0 = _steady(GEO.IP)
    st, rec, s2 = SAW.resistive_floor_steady(sol, st0.rho_faces, 1.0)
    assert s2 is sol and rec["acted"] is False and rec["n_cells_flattened"] == 0 and rec["rho_floor"] is None
    np.testing.assert_array_equal(st.psi, st0.psi)
    q = _face_q(sol, st0)
    with pytest.raises(SAW.QFloorRefused, match="domain edge"):
        SAW.resistive_floor_steady(sol, st0.rho_faces, 1.01 * q[-1])
    for bad in (0.0, -1.0, np.nan):
        with pytest.raises(ValueError, match="q_floor"):
            SAW.resistive_floor_steady(sol, st0.rho_faces, bad)
    with pytest.raises(ValueError, match="q_floor"):
        CM.CurrentModelSettings(r0=GEO.R0, q_floor=0.0)


def test_reversed_shear_records_the_inner_and_the_outer_crossing():
    """An off-axis region below the floor (q0 > floor): both crossings are recorded, the inner one falling through
    the floor ('down') and the outer one rising ('up'); FUSE's grid rule (rule="grid", kept for comparison) flattens
    out to the outermost face below the floor.  (The default continuous rule does not act on this state:
    test_q_floor_continuous.py.)"""
    lag = GEO._lag()
    rho = lag["phys"]["rho"]
    jni = lag["jbs"] + 8.0 * np.max(np.abs(lag["jbs"])) * np.exp(-0.5 * ((rho - 0.5) / 0.08) ** 2)
    sol = CM.build_solver(lag, jni, 2.3 * GEO.IP)
    rf = CurrentState.uniform_faces(100)
    st0 = sol.steady_state(rf)
    q = _face_q(sol, st0)
    assert q[0] > 1.0 and q.min() < 1.0 < q[-1]
    cr = SAW.floor_crossings(rf, q, 1.0)
    assert [c["direction"] for c in cr] == ["down", "up"] and cr[0]["rho"] < rf[np.argmin(q)] < cr[1]["rho"]
    st, rec, _ = SAW.resistive_floor_steady(sol, rf, 1.0, rule="grid")
    assert [c["direction"] for c in rec["rho_floor_crossings"]] == ["down", "up"] and rec["acted"]
    k = rec["n_cells_flattened"]
    assert rec["rho_floor"] == rf[k] and cr[1]["rho"] > rec["rho_floor"]


def test_single_slice_default_floors_the_model_state_then_adds_the_corrections():
    lag, kin, src = LR._fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    assert cfg.core_relaxation == "q_floor" and cfg.q_floor == 1.0
    rf =CurrentState.uniform_faces(cfg.n_cells)
    # (1) the floor acts: the uncorrected state is the resistive floor of the model's steady state
    a0 = CM.assemble(lag, kin, src, {}, cfg, IP_LOW_Q)
    sol = CM.build_solver(lag, lag["jbs"], IP_LOW_Q)
    want, frec, _ = SAW.resistive_floor_steady(sol, rf, 1.0)
    np.testing.assert_array_equal(a0["state"].psi, want.psi)
    core = a0["core"]
    assert core["core_relaxation"] == "q_floor" and core["q_floor"] == 1.0 and core["acted"]
    assert core["n_cells_flattened"] == frec["n_cells_flattened"]
    assert core["rho_floor"] == pytest.approx(frec["rho_floor"] * lag["rho_map"].rho_edge, rel=1e-15)
    assert core["rho_floor_domain"] == frec["rho_floor"]
    assert core["q_min_model"] == pytest.approx(frec["q_min_after"], rel=1e-12)
    assert core["q_axis_model_minus_floor"] == pytest.approx(core["q_axis_model"] - 1.0, rel=1e-15)
    # derived cell profiles use the flattened core conductivity consistently (uniform steady loop voltage)
    np.testing.assert_allclose(a0["profiles_rho"]["v_loop"], a0["v_loop"], rtol=1e-11, atol=0.0)
    # (2) the corrections are added AFTER the floor: their steady response is not floored away
    amps = (0.03, 0.0, 0.0)              # an inward core-dipole transfer that pulls q below the floor
    a1 = CM.assemble(lag, kin, src, dict(a_corr=amps), cfg, IP_LOW_Q)
    shapes = CM.correction_shapes(lag, cfg, IP_LOW_Q)
    sol_c = CM.build_solver(lag, lag["jbs"] + sum(a * g for a, g in zip(amps, shapes)), IP_LOW_Q)
    resp = sol_c.steady_state(rf).psi - sol.steady_state(rf).psi
    np.testing.assert_allclose(a1["state"].psi - a0["state"].psi, resp, rtol=1e-12, atol=1e-12 * np.ptp(resp))
    assert a1["core"]["q_min_model"] != pytest.approx(a0["core"]["q_min_model"], rel=1e-6)
    assert a1["core"]["q_min_model"] < a0["core"]["q_min_model"]
    # (3) where the floor does not act the default is the plain steady state with the corrections, to the bit
    amps = (0.03, 0.02, 0.01)
    none = CM.CurrentModelSettings(r0=GEO.R0, core_relaxation="none")
    for a in ((0.0, 0.0, 0.0), amps):
        d = CM.assemble(lag, kin, src, dict(a_corr=a), cfg, GEO.IP)
        n = CM.assemble(lag, kin, src, dict(a_corr=a), none, GEO.IP)
        assert not d["core"]["acted"]
        np.testing.assert_array_equal(d["state"].psi, n["state"].psi)
        np.testing.assert_array_equal(d["jphi"], n["jphi"])


def test_the_q_floor_setting_moves_the_floor():
    lag, kin, src = LR._fixture_inputs()
    out = {}
    for qf in (0.95, 1.0, 1.05):
        a = CM.assemble(lag, kin, src, {}, CM.CurrentModelSettings(r0=GEO.R0, q_floor=qf), IP_LOW_Q)
        out[qf] = a["core"]
        assert a["core"]["q_floor"] == qf
    assert out[0.95]["rho_floor"] < out[1.0]["rho_floor"] < out[1.05]["rho_floor"]
    assert out[0.95]["q_min_model"] < out[1.0]["q_min_model"] < out[1.05]["q_min_model"]


def test_core_relaxation_is_checked():
    with pytest.raises(ValueError, match="core_relaxation must be one of"):
        CM.CurrentModelSettings(r0=GEO.R0, core_relaxation="sawtooth")
