#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, degree-4 Bernstein-in-rho^2 zero-net-current zone-transfer dipoles and
the record of what the corrections do to the core (no solver; an analytic separatrix-like geometry, defined below,
with its edge non-inductive current and the package's steady diffusion solver).

* Each basis function ``g_k`` (``k = 0, 1, 2``) is the difference of two unit-current adjacent degree-4 Bernstein
  lobes ``B_{k,4}(rho^2)`` and ``B_{k+1,4}(rho^2)`` (``m = 0..3``, all vanishing at ``rho = 1``), normalized to unit
  moved current ``0.5 I[|g_k|] = |Ip|`` on the diffusion solver's cell-midpoint + outer-layer quadrature.
* Every dipole carries zero net current to round-off on the quadrature that normalizes it (a construction check of
  the formula).  The solver receives the shapes on the physics grid and interpolates them (PCHIP) onto its own cells
  and outer-layer samples; integrated there, from the solver's own source coefficients, the net current is at most
  1e-4 of the moved current and the moved current is ``|Ip|`` to 1e-4 (measured on this geometry: |net| 1.1e-5,
  1.0e-5, 2.8e-5 of the moved current and moved current / |Ip| 1 - 6e-6, 1 + 2e-6, 1 - 1.4e-5 for dipoles 0, 1,
  2).  The steady loop voltage then moves by at most 1e-3 of a unit-current lobe's shift.  The model is linear in
  ``a_corr`` (symmetric in sign).
* Every dipole is a polynomial in ``rho^2`` (~ ``psi_N`` near the axis), so ``dg_k/drho = 0`` on the axis and
  ``dg_k/dpsi_N`` is finite there (smooth ``C^inf`` across the magnetic axis for both signs of ``a_k``); mid and outer
  dipoles ``k = 1, 2`` vanish identically at ``rho = 0`` and leave axis ``<J.B>`` untouched, while dipole ``k = 0``
  monotonically peaks or hollows the core without creating an off-axis current ring.
* Under ``core_relaxation="q_floor"``, ``assemble`` evaluates derived profiles using the flattened core resistivity
  from ``resistive_floor_steady`` so cell-level ``conductivity`` and uniform steady ``v_loop`` are consistent inside
  the flattening radius, while post-floor dipole responses remain unfloored.
* The record (:func:`current_model.correction_core_effect`) and diagnostic prior flag match direct steady states.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import coordinates as CO
from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic.diffusion import CurrentState
from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import MU0, FluxSurfaceGeometry, OuterLayerGeometry


# ---------------------------------------------------------------- the analytic separatrix-like geometry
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
    layer = OuterLayerGeometry.from_psi_coordinates(
        xl, 0.0, DPSI, vl, g1(xl), F(xl),
        avg_grad_psi2_r2=2 * np.pi * MU0 * IP * (1.6 * xl - 0.6 * xl ** 2) / vl,
        fpol_lcfs=F(1.0),
    )
    ge = np.unique(np.concatenate((np.linspace(1e-3, C, 300), xl)))
    sig = sigma_scale * 1.0e8 * (0.02 + 0.98 * np.clip(1.0 - ge ** 2, 0.0, None) ** 1.5)
    to_rho, to_psin = CM._psin_to_rho(np.asarray(geom.meta["psi_n_samples"]), np.asarray(geom.meta["rho_samples"]))
    rmap = CO.rho_map_from_geometry(geom, layer)
    phys = dict(psi_n=ge, rho=rmap.rho_of_psin(ge), q=q_ref(ge, q0), F=F(ge), inv_r2=g1(ge), b2=F(ge) ** 2 * g1(ge))
    return dict(geom=geom, layer=layer, psi_n_edge=C, to_rho=to_rho, to_psin=to_psin, rho_map=rmap, phys=phys,
                sigma=sig, jbs=B0 * 4.0e5 * np.exp(-((ge - 0.975) / 0.02) ** 2))


GEO = SimpleNamespace(IP=IP, R0=R0, DPSI=DPSI, _lag=_lag)
IP0 = GEO.IP
AMP = 0.02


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


def _quadrature_weights(lag, cfg):
    geom, layer, rmap = lag["geom"], lag["layer"], lag["rho_map"]
    rf = CurrentState.uniform_faces(cfg.n_cells)
    rc = 0.5 * (rf[1:] + rf[:-1])
    h = np.diff(rf)
    gc = geom.evaluate(rc, ["dvol_drho", "fpol"])
    w_dom = gc["dvol_drho"] / (2.0 * np.pi * gc["fpol"] ** 2) * h
    return rc * rmap.rho_edge, rmap.rho_of_psin(layer.psi_n), w_dom, layer


def _axis(lag, jni, rf):
    sol = CM.build_solver(lag, jni, IP0)
    prof = sol.profiles(sol.steady_state(rf))
    return float(prof["jdotb"][0]), float(prof["rho_cells"][0]) * lag["rho_map"].rho_edge


def test_bernstein_lobes_and_dipole_formula():
    rho = np.linspace(0.0, 1.0, 401)
    u = rho ** 2
    expected = [
        (1.0 - u) ** 4,
        4.0 * u * (1.0 - u) ** 3,
        6.0 * (u ** 2) * (1.0 - u) ** 2,
        4.0 * (u ** 3) * (1.0 - u),
    ]
    for m, exp_lobe in enumerate(expected):
        got = CM.bernstein_lobe(rho, m)
        np.testing.assert_allclose(got, exp_lobe, rtol=1e-15, atol=0.0)
        assert got[-1] == 0.0
        peak_rho = CM.BERNSTEIN_LOBE_PEAKS_RHO[m]
        assert CM.bernstein_lobe(peak_rho, m) >= np.max(got) - 1e-15
    for bad in (-1, 4, 1.5, True):
        with pytest.raises(ValueError, match="Bernstein lobe index"):
            CM.bernstein_lobe(rho, bad)

    lag = GEO._lag()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    shapes = CM.correction_shapes(lag, cfg, IP0)
    assert len(shapes) == CM.N_CORRECTIONS == 3


def test_dipoles_have_zero_net_current_and_unit_moved_current():
    lag = GEO._lag()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    rho_c, rho_l, w_dom, layer = _quadrature_weights(lag, cfg)
    f_lcfs = float(layer.fpol_lcfs)

    # (1) construction check: net current = 0 and moved current = |Ip| on the normalization's own quadrature (the
    # dipoles rebuilt there from the formula; this cannot see the grid transfer to the solver, see (2)); (2) the
    # shapes as the solver receives them; (3) the steady loop-voltage shift against a non-zero-net lobe source.
    rf = CurrentState.uniform_faces(cfg.n_cells)
    sol0 = CM.build_solver(lag, lag["jbs"], IP0)
    v0 = sol0.profiles(sol0.steady_state(rf))["v_loop_boundary"]

    lobe0_c = CM.bernstein_lobe(rho_c, 0)
    lobe0_l = CM.bernstein_lobe(rho_l, 0)
    i_lobe0 = f_lcfs * (float(np.sum(w_dom * lobe0_c)) + float(layer.integral(layer.source_density(lobe0_l))))
    unit_lobe0_ge = CM.bernstein_lobe(lag["phys"]["rho"], 0) * (IP0 / i_lobe0)
    sol_unit = CM.build_solver(lag, lag["jbs"] + AMP * unit_lobe0_ge, IP0)
    dv_unit = abs(sol_unit.profiles(sol_unit.steady_state(rf))["v_loop_boundary"] - v0)
    assert dv_unit > 0.0

    # Reconstruct each dipole on (rho_c, rho_l) and check integrals + steady v_loop invariance
    lobe_curr = [
        f_lcfs * (
            float(np.sum(w_dom * CM.bernstein_lobe(rho_c, m)))
            + float(layer.integral(layer.source_density(CM.bernstein_lobe(rho_l, m))))
        )
        for m in range(4)
    ]
    shapes = CM.correction_shapes(lag, cfg, IP0)
    for (m_pos, m_neg), g_ge in zip(CM.CORRECTION_ZONES, shapes):
        dc = CM.bernstein_lobe(rho_c, m_pos) / lobe_curr[m_pos] - CM.bernstein_lobe(rho_c, m_neg) / lobe_curr[m_neg]
        dl = CM.bernstein_lobe(rho_l, m_pos) / lobe_curr[m_pos] - CM.bernstein_lobe(rho_l, m_neg) / lobe_curr[m_neg]
        i_moved = 0.5 * f_lcfs * (
            float(np.sum(w_dom * np.abs(dc))) + float(layer.integral(layer.source_density(np.abs(dl))))
        )
        scale = IP0 / i_moved
        gc_dip, gl_dip = dc * scale, dl * scale
        net_i = f_lcfs * (float(np.sum(w_dom * gc_dip)) + float(layer.integral(layer.source_density(gl_dip))))
        moved_i = 0.5 * f_lcfs * (
            float(np.sum(w_dom * np.abs(gc_dip))) + float(layer.integral(layer.source_density(np.abs(gl_dip))))
        )
        assert abs(net_i) <= 1e-13 * IP0
        assert moved_i == pytest.approx(IP0, rel=1e-13)

        # (2) what the solver integrates: the dipole alone as the solver's non-inductive source, PCHIP-transferred to
        # its cells (source coefficients s_c) and to the outer layer (layer_B; the layer samples carry the
        # transferred values themselves)
        sol_g = CM.build_solver(lag, g_ge, IP0)
        co = sol_g.coefficients(0.0, rf)
        _, g_layer = CM._domain_arrays(lag, g_ge)
        assert co.layer_B == pytest.approx(float(layer.integral(layer.source_density(g_layer))), rel=1e-12)
        net_solver = co.F_lcfs * (float(np.sum(co.s_c)) + co.layer_B)
        moved_solver = 0.5 * co.F_lcfs * (float(np.sum(np.abs(co.s_c)))
                                          + float(layer.integral(layer.source_density(np.abs(g_layer)))))
        assert abs(net_solver) <= 1e-4 * moved_solver
        assert moved_solver == pytest.approx(IP0, rel=1e-4)

        sol_d = CM.build_solver(lag, lag["jbs"] + AMP * g_ge, IP0)
        dv_dip = abs(sol_d.profiles(sol_d.steady_state(rf))["v_loop_boundary"] - v0)
        assert dv_dip <= 1e-3 * dv_unit


def test_axis_parity_smoothness_and_radial_locality():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0, core_relaxation="none")
    rf = CurrentState.uniform_faces(cfg.n_cells)
    base_axis, _ = _axis(lag, lag["jbs"], rf)
    shapes = CM.correction_shapes(lag, cfg, IP0)

    # Direct basis parity on the physics grid: dg_k/dpsi_N is finite right to the axis (polynomial in rho^2 ~ psi_N)
    ge = lag["phys"]["psi_n"]
    dg0_dpsin = np.gradient(shapes[0], ge)
    assert np.all(np.isfinite(dg0_dpsin))
    assert abs(dg0_dpsin[0] - dg0_dpsin[1]) <= 0.1 * abs(dg0_dpsin[1])

    # Mid and outer dipoles (k = 1, 2) behave as O(rho^2) and O(rho^4) near the axis: negligible axis effect
    for k in (1, 2):
        assert CM.bernstein_lobe(0.0, k) == 0.0
        d_axis = abs(_axis(lag, lag["jbs"] + AMP * shapes[k], rf)[0] - base_axis)
        assert d_axis <= 1e-3 * abs(base_axis)

    # Core dipole (k = 0) peaks on the core (a_0 > 0) or hollows it (a_0 < 0) symmetrically (up to PCHIP transfer)
    # without creating an off-axis rho=0.2 current ring
    asm_base = CM.assemble(lag, kin, src, {}, cfg, IP0)
    asm_pos = CM.assemble(lag, kin, src, dict(a_corr=(0.04, 0.0, 0.0)), cfg, IP0)
    asm_neg = CM.assemble(lag, kin, src, dict(a_corr=(-0.04, 0.0, 0.0)), cfg, IP0)

    dj_pos = asm_pos["jphi"] - asm_base["jphi"]
    dj_neg = asm_neg["jphi"] - asm_base["jphi"]
    np.testing.assert_allclose(dj_neg, -dj_pos, rtol=1e-3, atol=1e-3 * np.max(np.abs(dj_pos)))
    rho_k = asm_pos["rho_knots"]
    assert dj_pos[0] > 0.0 and abs(dj_pos[1] - dj_pos[0]) <= 1e-3 * dj_pos[0]
    interior_core = (rho_k >= 0.02) & (rho_k <= 0.45)
    assert np.all(np.diff(dj_pos[interior_core]) < 0.0)


def test_q_floor_assembly_uses_flattened_conductivity_for_derived_profiles():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    ip_low_q = 2.2 * IP0
    asm0 = CM.assemble(lag, kin, src, {}, cfg, ip_low_q)
    assert asm0["core"]["acted"]
    r_fl = asm0["core"]["rho_floor"]
    rho_cells = asm0["profiles_rho"]["rho"]
    sig_cells = asm0["profiles_rho"]["conductivity"]
    # Inside the flattening radius, effective conductivity is constant; steady v_loop is uniform everywhere
    inside = rho_cells < r_fl - 0.02
    assert np.sum(inside) >= 5
    np.testing.assert_allclose(sig_cells[inside], sig_cells[0], rtol=1e-14, atol=0.0)
    np.testing.assert_allclose(asm0["profiles_rho"]["v_loop"], asm0["v_loop"], rtol=1e-11, atol=0.0)

    # Post-floor core dipole moves q0 in both directions around the floor
    asm_below = CM.assemble(lag, kin, src, dict(a_corr=(0.03, 0.0, 0.0)), cfg, ip_low_q)
    asm_above = CM.assemble(lag, kin, src, dict(a_corr=(-0.03, 0.0, 0.0)), cfg, ip_low_q)
    assert asm_below["core"]["q_axis_model"] < asm0["core"]["q_axis_model"] < asm_above["core"]["q_axis_model"]


def test_core_effect_record_against_direct_steady_states():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    amps = (0.03, 0.02, 0.01)
    asm = CM.assemble(lag, kin, src, dict(a_corr=amps), cfg, IP0)
    rec = CM.steady_correction_effect(lag, asm, kin, src, cfg, [0.02, 0.02, 0.02])
    assert rec["computed"] and rec["basis"]["form"] == "bernstein_dipoles"
    assert rec["basis"]["zero_net_current"] is True

    rf = CurrentState.uniform_faces(cfg.n_cells)
    shapes = CM.correction_shapes(lag, cfg, IP0)
    p1 = CM.build_solver(lag, lag["jbs"] + sum(a * g for a, g in zip(amps, shapes)), IP0)
    p0 = CM.build_solver(lag, lag["jbs"], IP0)
    pr1, pr0 = p1.profiles(p1.steady_state(rf)), p0.profiles(p0.steady_state(rf))
    d_axis = (pr1["jdotb"][0] - pr0["jdotb"][0]) / pr0["jdotb"][0]
    assert rec["d_axis_jdotb_rel"] == pytest.approx(d_axis, rel=1e-9)
    assert rec["d_q_axis_model"] == pytest.approx(pr1["q"][0] - pr0["q"][0], rel=1e-9)
    assert [c["ratio_to_prior_sigma"] for c in rec["corrections"]] == pytest.approx([1.5, 1.0, 0.5], rel=1e-12)
    fl = " | ".join(rec["flags"])
    assert "dipole 0" in fl and "dipole 1" not in fl and "dipole 2" not in fl
    assert ("axis <J.B>" in fl) == bool(abs(d_axis) > CM.CORRECTION_AXIS_REPORT_LEVEL) and rec["flagged"]
    assert rec["d_current_inside_core_over_ip"] == pytest.approx(
        (rec["current_inside_core_A"]["corrected"] - rec["current_inside_core_A"]["uncorrected"]) / IP0, rel=1e-12
    )


def test_core_effect_zero_amplitudes_record_zero_and_no_flag():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    asm = CM.assemble(lag, kin, src, {}, cfg, IP0)
    rec = CM.steady_correction_effect(lag, asm, kin, src, cfg, [0.02, 0.02, 0.02])
    assert rec["computed"] and rec["d_axis_jdotb_rel"] == 0.0 and rec["d_q_axis_model"] == 0.0
    assert rec["d_current_inside_core_over_ip"] == 0.0 and rec["flags"] == [] and rec["flagged"] is False


def test_mid_and_outer_dipoles_do_not_trigger_axis_flag():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    asm = CM.assemble(lag, kin, src, dict(a_corr=(0.0, 0.04, 0.04)), cfg, IP0)
    rec = CM.steady_correction_effect(lag, asm, kin, src, cfg, [0.02] * 3)
    assert not any("axis <J.B>" in f for f in rec["flags"]), rec["flags"]
    assert sum("prior sigmas" in f for f in rec["flags"]) == 2


def test_prior_flag_records_the_amplitudes_prior_chi2_and_steers_nothing():
    lag, kin, src = _fixture_inputs()
    rec = {}
    for lv in (CM.CORRECTION_PRIOR_FLAG_LEVEL, 3.0):
        cfg = CM.CurrentModelSettings(r0=GEO.R0, corr_prior_flag_level=lv)
        asm = CM.assemble(lag, kin, src, dict(a_corr=(0.03, 0.02, 0.01)), cfg, IP0)
        rec[lv] = CM.steady_correction_effect(lag, asm, kin, src, cfg, [0.02, 0.02, 0.02])
        pf = rec[lv]["prior_flag"]
        assert pf["prior_chi2"] == pytest.approx(3.5, rel=1e-12) and pf["max_ratio"] == pytest.approx(1.5, rel=1e-12)
        assert pf["n_with_prior"] == 3 and pf["level"] == lv
    assert rec[CM.CORRECTION_PRIOR_FLAG_LEVEL]["prior_flag"]["far_from_prior"] is False
    assert rec[3.0]["prior_flag"]["far_from_prior"] is True
    a, b = rec[CM.CORRECTION_PRIOR_FLAG_LEVEL], rec[3.0]
    assert {k: v for k, v in a.items() if k != "prior_flag"} == {k: v for k, v in b.items() if k != "prior_flag"}
    r = CM.correction_prior_record([0.1, -0.2, 0.05], [0.02, 0.02, None], level=50.0)
    assert r["prior_chi2"] == pytest.approx(125.0, rel=1e-12) and r["n_with_prior"] == 2 and r["far_from_prior"]
    e = CM.correction_prior_record([0.1], [None])
    assert e["prior_chi2"] is None and e["far_from_prior"] is None and e["n_with_prior"] == 0
    for bad in (0.0, -1.0, float("nan"), True):
        with pytest.raises(ValueError, match="corr_prior_flag_level"):
            CM.CurrentModelSettings(r0=GEO.R0, corr_prior_flag_level=bad)


def test_invalid_a_corr_length_is_refused():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0)
    with pytest.raises(ValueError, match="a_corr needs 3 amplitudes"):
        CM.assemble(lag, kin, src, dict(a_corr=(0.01, 0.02)), cfg, IP0)


def test_bootstrap_multiplier_scales_the_bootstrap_source():
    """Catches a bug that ignores ``s_bs``: with
    the core treatment off, the state and <J_phi> assembled with ``s_bs = s`` are, bit for bit, those assembled from
    the fixture with its bootstrap current multiplied by ``s`` beforehand, and differ from the ``s_bs = 1`` ones."""
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0, core_relaxation="none")
    base = CM.assemble(lag, kin, src, {}, cfg, GEO.IP)
    for s in (0.0, 0.5, 2.0):
        a = CM.assemble(lag, kin, src, dict(s_bs=s), cfg, GEO.IP)
        lag_s, _, _ = _fixture_inputs()
        lag_s["jbs"] = s * lag_s["jbs"]
        ref = CM.assemble(lag_s, kin, src, {}, cfg, GEO.IP)
        np.testing.assert_array_equal(a["state"].psi, ref["state"].psi)
        np.testing.assert_array_equal(a["jphi"], ref["jphi"])
        assert np.max(np.abs(a["state"].psi - base["state"].psi)) > 0.0


# ---------------------------------------------------------------- the supplied-state path (time-dependent)
def _copy_state(st, meta):
    return CurrentState(st.rho_faces, np.array(st.psi, float), float(st.psi_boundary), 0.0, meta)


@pytest.mark.parametrize("core", ["q_floor", "none"])
def test_supplied_steady_state_reproduces_the_assembly(core):
    """A supplied state equal to the state the default assembly made gives the same profiles, bit for bit: the
    supplied-state path changes which state is used, nothing else."""
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0, core_relaxation=core)
    ref = CM.assemble(lag, kin, src, {}, cfg, IP0)
    st = _copy_state(ref["state"], {})
    a = CM.assemble(lag, kin, src, {}, cfg, IP0, state=st)
    assert a["state"] is st and a["sawtooth"]["mode"] == "supplied state (time-dependent path)"
    assert a["correction_form"] is None and a["corrections"] == []
    for k in ("jphi", "p", "jdotb", "jdotb_ni", "jphi_cmp"):
        assert np.array_equal(a[k], ref[k]), k
    assert a["fractions"] == ref["fractions"] and a["v_loop"] == ref["v_loop"]


def test_supplied_state_books_the_amplitudes_it_records():
    """A state that holds the corrections' response itself (``meta["standing_correction_source"]``, the time series):
    nothing is added to the state, the non-inductive profile books the state's amplitudes on the dipole shapes, and
    parameters with the same amplitudes or with zero amplitudes give the same profiles."""
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0, core_relaxation="none")
    ref = CM.assemble(lag, kin, src, {}, cfg, IP0)
    amps = (0.03, -0.02, 0.01)
    st = _copy_state(ref["state"], dict(standing_correction_source=amps))
    a = CM.assemble(lag, kin, src, dict(a_corr=amps), cfg, IP0, state=st)
    b = CM.assemble(lag, kin, src, dict(a_corr=(0.0, 0.0, 0.0)), cfg, IP0, state=st)
    assert a["state"] is st and np.array_equal(st.psi, ref["state"].psi)
    assert a["correction_form"].startswith("steady response held in the supplied state")
    assert [c["amplitude_fraction_of_ip"] for c in a["corrections"]] == list(amps)
    assert [c["kind"] for c in a["corrections"]] == ["standing"] * 3
    for k in ("jphi", "jdotb_ni", "jphi_cmp"):
        assert np.array_equal(a[k], b[k]), k
    assert not np.array_equal(a["jdotb_ni"], ref["jdotb_ni"])
    # the correction part is the state's amplitudes on the dipole shapes
    g = CM.correction_shapes(lag, cfg, IP0)
    z = CM.assemble(lag, kin, src, {}, cfg, IP0,
                    state=_copy_state(ref["state"], dict(standing_correction_source=(0.0,) * 3)))
    assert z["correction_form"] is None and z["corrections"] == []
    lag2, _, _ = _fixture_inputs()
    lag2["jbs"] = lag2["jbs"] + sum(sa * gk for sa, gk in zip(amps, g))
    c = CM.assemble(lag2, kin, src, {}, cfg, IP0, state=_copy_state(ref["state"], {}))
    assert np.array_equal(a["jdotb_ni"], c["jdotb_ni"])


def test_supplied_state_refusals():
    lag, kin, src = _fixture_inputs()
    cfg = CM.CurrentModelSettings(r0=GEO.R0, core_relaxation="none")
    ref = CM.assemble(lag, kin, src, {}, cfg, IP0)
    with pytest.raises(ValueError, match="standing_correction_source"):
        CM.assemble(lag, kin, src, dict(a_corr=(0.01, 0.0, 0.0)), cfg, IP0, state=_copy_state(ref["state"], {}))
    with pytest.raises(ValueError, match="standing_correction_source"):
        CM.assemble(lag, kin, src, dict(a_corr=(0.01, 0.0, 0.0)), cfg, IP0,
                    state=_copy_state(ref["state"], dict(standing_correction_source=(0.02, 0.0, 0.0))))
    short = CurrentState(CurrentState.uniform_faces(cfg.n_cells - 1), np.zeros(cfg.n_cells - 1), 0.0, 0.0, {})
    with pytest.raises(ValueError, match="n_cells"):
        CM.assemble(lag, kin, src, {}, cfg, IP0, state=short)


def test_scale_state_and_call_state_fn():
    rf = CurrentState.uniform_faces(8)
    psi = np.linspace(1.0, 2.0, 8)
    st = CurrentState(rf, psi, 2.5, 0.1, dict(ip_A=1.0e6))
    s2 = CM.scale_state(st, 1.5)
    assert s2.psi_boundary == 2.5 and np.array_equal(s2.psi, 2.5 + 1.5 * (psi - 2.5)) and s2.time == 0.1
    assert s2.meta["ip_A"] == 1.5e6 and s2.meta["current_scale"] == 1.5 and st.meta == dict(ip_A=1.0e6)
    assert CM.scale_state(st, 1.5, ip_A=7.0).meta["ip_A"] == 7.0
    seen = []

    def plain(lag):
        seen.append(("plain", lag))
        return st

    def marked(lag, params):
        seen.append(("marked", lag, params))
        return st

    marked.takes_parameters = True
    assert CM.call_state_fn(plain, "L", dict(a=1)) is st and CM.call_state_fn(marked, "L", dict(a=1)) is st
    assert seen == [("plain", "L"), ("marked", "L", dict(a=1))]


def test_state_from_jdotb_is_linear_in_the_current():
    lag, _, _ = _fixture_inputs()
    j = lag["jbs"] + 1.0e5
    a = CM.state_from_jdotb(lag, j, IP0, 16)
    b = CM.state_from_jdotb(lag, 2.0 * j, IP0, 16)
    assert a.psi.size == 16 and a.psi[0] == 0.0 and a.meta["from_jdotb"]
    np.testing.assert_allclose(b.psi, 2.0 * a.psi, rtol=1e-12, atol=0.0)
    assert b.meta["enclosed_current_domain_edge"] == pytest.approx(2.0 * a.meta["enclosed_current_domain_edge"],
                                                                   rel=1e-12)
