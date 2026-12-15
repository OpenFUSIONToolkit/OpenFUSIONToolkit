#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Directions of the plasma current and the toroidal field (``kinetic.orientation``), without the solver.

Hand-computed sign cases for every combination of sign(Ip) and sign(B_T): the maps of the inputs into the
positive-current frame and of the outputs back to the lab, the helicity signs, the forward model's rows of a discharge
and of its current-reversed mirror image, the refusal of inputs that contradict each other, and the g-file text in the
facility convention (read back with OFT's own reader).  Every comparison is exact: each map is a sign flip or a copy.
"""
import numpy as np
import pytest
from types import SimpleNamespace

from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk
from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
from OpenFUSIONToolkit.TokaMaker.kinetic import orientation as OR
from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet

SIGNS = [(1.0, 1.0), (1.0, -1.0), (-1.0, 1.0), (-1.0, -1.0)]


def _same(a, b):
    a, b = np.asarray(a, float), np.asarray(b, float)
    return a.shape == b.shape and a.tobytes() == b.tobytes()


# ------------------------------------------------------------------ the orientation and its hand table
@pytest.mark.parametrize("sip,sbt", SIGNS)
def test_signs_helicity_and_maps_by_hand(sip, sbt):
    """A wrong factor anywhere in this table would solve a reversed discharge with the wrong poloidal field, score it
    against the wrong sign, or record the wrong winding direction."""
    o = OR.Orientation.from_values(sip * 1.3e6, sbt * 3.4)
    assert (o.sign_ip, o.sign_bt) == (sip, sbt) and o.is_identity == (sip == 1.0)
    # hand table: score map (poloidal quantities times sign(Ip); F0 solved with its own sign), MSE, helicity
    assert o.score_map() == {"sign_ip": sip, "sign_bt": 1.0}
    assert o.mse_field_orientation() == (sip, 1.0)
    expected_q_lab = {(1.0, 1.0): 1.0, (1.0, -1.0): -1.0, (-1.0, 1.0): -1.0, (-1.0, -1.0): 1.0}[(sip, sbt)]
    assert o.helicity() == {"sign_ip": sip, "sign_bt": sbt, "sign_q_lab": expected_q_lab, "sign_q_solved": sbt}
    # inputs: flux, offset, probe, coil currents times sign(Ip); outputs back with the same factor
    lab = np.array([0.25, -1.5, 0.0, -0.0, 3.0e-310, np.inf, np.nan])
    solved = OR.to_solve_frame(lab, o)
    assert _same(solved, lab if sip == 1.0 else -lab)
    assert _same(OR.to_lab(solved, o), lab) and solved is not lab
    assert OR.to_solve_frame(-0.0371, o) == (-0.0371 if sip == 1.0 else 0.0371)
    assert OR.ip_to_solve_frame(sip * 1.3e6, o) == 1.3e6
    assert OR.coil_bounds_to_solve_frame(1.0, 3.0, o) == ((1.0, 3.0) if sip == 1.0 else (-3.0, -1.0))
    assert OR.q_magnitude(-2.5) == 2.5 and _same(OR.q_magnitude([-1.0, 2.0]), [1.0, 2.0])
    rec = o.record()
    assert rec["discharge"] == {"ip_sign": sip, "bt_sign": sbt, "source": "values"}
    assert OR.Orientation.from_record(rec) == OR.Orientation(sip, sbt, "values")


@pytest.mark.parametrize("sip,sbt", SIGNS)
def test_loop_voltage_to_the_lab(sip, sbt):
    """The loop voltage of the positive-current solve in the lab: times sign(Ip) (the toroidal field plays no part),
    an exact copy for Ip > 0 (a new array), an exact negation otherwise, and its own inverse."""
    o = OR.Orientation(sip, sbt)
    x = np.array([0.25, -1.5, 0.0, -0.0, 3.0e-310, np.inf, np.nan])
    y = OR.loop_voltage_to_lab(x, o)
    assert _same(y, x if sip == 1.0 else -x) and not np.shares_memory(x, y)
    assert _same(OR.loop_voltage_to_lab(y, o), x)
    assert OR.loop_voltage_to_lab(-0.731, o) == -0.731 * sip


def test_identity_is_an_exact_copy():
    """For Ip > 0 every map returns the input's bytes (new arrays): the default path cannot change by a bit."""
    o = OR.Orientation(1.0, -1.0)
    x = np.array([1.0, -2.0, -0.0, 5e-324])
    y = OR.to_solve_frame(x, o)
    assert _same(y, x) and not np.shares_memory(x, y)
    assert np.signbit(y[2])


def test_held_bounds_equal_bounds_around_the_mapped_measurement():
    """The forward model builds a held coil's bounds around its mapped measurement; that equals the lab bounds mapped
    with their ends traded, bit for bit (a wrong trade would give lo > hi or bounds around -I)."""
    rng = np.random.default_rng(3)
    o = OR.Orientation(-1.0, 1.0)
    for m in rng.normal(0.0, 1.0e4, 200):
        hw = 1.0e-3
        lab = OR.coil_bounds_to_solve_frame(m - hw, m + hw, o)
        mm = OR.to_solve_frame(m, o)
        assert lab == (mm - hw, mm + hw)


@pytest.mark.parametrize("bad", [0.0, -0.0, np.nan, np.inf, None, "x"])
def test_undefined_directions_are_refused(bad):
    with pytest.raises(ValueError):
        OR.Orientation.from_values(bad, 1.0)
    with pytest.raises(ValueError):
        OR.Orientation.from_values(1.0, bad)
    with pytest.raises(ValueError):
        OR.Orientation(0.5, 1.0)


# ------------------------------------------------------------------ reading the orientation of a measurement set
def _ip_set(values, valid=None, declare=None):
    v = np.asarray(values, float)
    g = ConstraintGroup("ip", [f"ip{i}" for i in range(v.size)], v, np.full(v.size, 1e4),
                        np.ones(v.size, bool) if valid is None else np.asarray(valid, bool))
    return MeasurementSet("t", 0.0, 0.0, {"ip": g}, meta={"discharge_orientation": declare} if declare else {})


def test_orientation_read_from_the_first_valid_sample_and_refusals():
    o = OR.Orientation.from_measurements(_ip_set([-1.2e6]), -3.4)
    assert (o.sign_ip, o.sign_bt) == (-1.0, -1.0)
    o = OR.Orientation.from_measurements(_ip_set([1.0e6, -1.2e6], valid=[False, True]), 3.4)
    assert o.sign_ip == -1.0
    with pytest.raises(ValueError, match="no valid, finite Ip"):
        OR.Orientation.from_measurements(_ip_set([1.0e6], valid=[False]), 3.4)
    with pytest.raises(ValueError, match="no 'ip' group"):
        OR.Orientation.from_measurements(MeasurementSet("t", 0.0, 0.0, {}), 3.4)
    # a measured Ip whose sign contradicts the stated direction, and an F0 that contradicts the stated B_T sign
    with pytest.raises(ValueError, match="declared Ip sign"):
        OR.Orientation.from_measurements(_ip_set([-1.2e6], declare={"ip_sign": 1}), 3.4)
    with pytest.raises(ValueError, match="declared B_T sign"):
        OR.Orientation.from_measurements(_ip_set([1.2e6], declare={"bt_sign": -1}), 3.4)
    with pytest.raises(ValueError, match="opposite direction"):
        OR.ip_to_solve_frame(np.array([-1.2e6, 1.0e3]), OR.Orientation(-1.0, 1.0))


# ------------------------------------------------------------------ the forward model's rows of a mirrored set
_HW = 1.0e-3


def _magnetics(s_ip, prior=False):
    """A small lab-frame set of a discharge with current direction ``s_ip`` (its mirror image: every poloidal-field
    value times s_ip, geometry unchanged)."""
    one = lambda n: (np.ones(n), np.ones(n, bool))
    fl = ConstraintGroup("flux_loop", ["L0", "L1"], s_ip * np.array([0.31, -0.07]), *one(2),
                         geometry=dict(r=np.array([2.0, 1.2]), z=np.array([0.0, 0.4])),
                         meta=dict(absolute_offset=s_ip * 0.0371, coils_form="absolute"))
    bp = ConstraintGroup("bpol_probe", ["P0", "P1"], s_ip * np.array([0.12, -0.33]), *one(2), geometry=dict(
        r=np.array([2.0, 1.1]), z=np.array([0.0, 0.5]), direction_r=np.array([0.0, 0.6]),
        direction_z=np.array([1.0, 0.8])))
    ip = ConstraintGroup("ip", ["ip"], np.array([s_ip * 1.0e6]), np.array([1.0e4]), np.ones(1, bool))
    pf = ConstraintGroup("pf_current", ["C0", "C1"], s_ip * np.array([1.0e3, -2.5e3]), np.array([10.0, 10.0]),
                         np.ones(2, bool), geometry=dict(coil_names=["C0", "C1"]))
    return MeasurementSet("toy", 1.0, 0.01, {"flux_loop": fl, "bpol_probe": bp, "ip": ip, "pf_current": pf})


def _rows(ms, F0, monkeypatch):
    monkeypatch.setattr(FW._diag, "on_mesh", lambda gs, pts: np.ones(len(pts), bool))
    fm = object.__new__(FW.ForwardModel)
    fm.ms, fm.settings, fm.F0 = ms, FW.ForwardSettings(vsc={"C0": 1.0}, held_halfwidth_A=_HW), F0
    fm.gs = SimpleNamespace(coil_sets=["C0", "C1"], coil_reg_term=lambda coffs, target, weight: (coffs, target, weight))
    bnd = np.column_stack((2.0 + 0.5 * np.cos(np.linspace(0, 2 * np.pi, 16)), 0.5 * np.sin(np.linspace(0, 2 * np.pi, 16))))
    fm._setup_rows(bnd, {"C0": "fitted", "C1": "held"})
    return fm


@pytest.mark.parametrize("F0", [3.4, -3.4])
def test_rows_of_a_current_reversed_set_equal_the_original(F0, monkeypatch):
    """The solve of the mirror image must be the solve of the original: identical rows, bit for bit.  A missing sign
    on the loops, the absolute offset, the probes, a coil target or a held bound would show here as a row that
    differs (in a fit: the wrong equilibrium or a solve that cannot meet both the data and the anchor)."""
    a, b = _rows(_magnetics(1.0), F0, monkeypatch), _rows(_magnetics(-1.0), F0, monkeypatch)
    assert _same(a._fl["target"], b._fl["target"]) and _same(a._fl["weight"], b._fl["weight"])
    assert _same(a._probe["measured"], b._probe["measured"])
    assert a._coils["regs"] == b._coils["regs"] and a._coils["bounds"] == b._coils["bounds"]
    assert a._coils["bounds"]["C1"] == [-2.5e3 - _HW, -2.5e3 + _HW]
    # the absolute IMAS flux enters as -(measured + offset) of the positive-current frame
    assert _same(a._fl["target"], -(np.array([0.31, -0.07]) + 0.0371))
    assert a.ip_measured == 1.0e6 and b.ip_measured == -1.0e6
    assert (a.orientation.sign_ip, b.orientation.sign_ip) == (1.0, -1.0)
    assert a.score_map() is None and b.score_map() == {"sign_ip": -1.0, "sign_bt": 1.0}
    assert b.rows_record["orientation"]["discharge"]["ip_sign"] == -1.0


def _imas(s_ip):
    """A made-up IMAS dict (data dictionary 3, COCOS 11) of a discharge with current direction ``s_ip``: the flux
    loops, probe fields, coil currents and Ip times s_ip, geometry unchanged."""
    t = [0.0, 0.01, 0.02]

    def sig(v, e):
        return {"time": t, "data": [s_ip * v] * 3, "data_error_upper": [e] * 3}
    props = {"ids_properties": {"version_put": {"data_dictionary": "3.41.0"}, "homogeneous_time": 0}}
    loops = [{"name": "L0", "position": [{"r": 2.0, "z": 0.0}], "flux": sig(0.31, 1.0)},
             {"name": "L1", "position": [{"r": 1.2, "z": 0.4}], "flux": sig(-0.07, 1.0)}]
    probes = [{"name": "P0", "position": {"r": 2.0, "z": 0.0}, "poloidal_angle": -np.pi / 2, "field": sig(0.12, 1.0)},
              {"name": "P1", "position": {"r": 1.1, "z": 0.5}, "poloidal_angle": -0.9, "field": sig(-0.33, 1.0)}]
    coils = [{"name": "C0", "current": sig(1.0e3, 10.0)}, {"name": "C1", "current": sig(-2.5e3, 10.0)}]
    return {"magnetics": dict(props, flux_loop=loops, b_field_pol_probe=probes, ip=[sig(1.0e6, 1.0e4)]),
            "pf_active": dict(props, coil=coils)}


@pytest.mark.parametrize("F0", [3.4, -3.4])
def test_imas_input_of_a_current_reversed_discharge(F0, monkeypatch):
    """The IMAS reader keeps the lab signs (no magnitude is taken anywhere), and the forward rows of the reversed
    discharge read through it equal the original's bit for bit."""
    from OpenFUSIONToolkit.TokaMaker.kinetic.adapters.imas_json import measurements_from_imas
    roles = {"C0": "fitted", "C1": "held"}
    ms = {s: measurements_from_imas(_imas(s), 0.01, 0.02, groups=["flux_loop", "bpol_probe", "pf_current", "ip"],
                                    coil_roles=roles) for s in (1.0, -1.0)}
    for g in ("flux_loop", "bpol_probe", "pf_current", "ip"):
        assert _same(ms[-1.0].groups[g].measured, -ms[1.0].groups[g].measured), g
    a, b = _rows(ms[1.0], F0, monkeypatch), _rows(ms[-1.0], F0, monkeypatch)
    assert _same(a._fl["target"], b._fl["target"]) and _same(a._probe["measured"], b._probe["measured"])
    assert a._coils == b._coils and (a.orientation.sign_ip, b.orientation.sign_ip) == (1.0, -1.0)


def test_coil_record_in_the_lab_frame(monkeypatch):
    """The solver's coil currents are those of the positive-current frame; the record returns them to the lab.  A
    missing sign would report every coil and the VSC current with the wrong direction for Ip < 0."""
    fm = _rows(_magnetics(-1.0), 3.4, monkeypatch)
    fm.gs.get_coil_currents = lambda: ({"C0": 1.5e3, "C1": -2.5e3}, None)
    rec = fm.coil_current_record(SimpleNamespace(record={"vsc_A": 200.0}))
    assert rec["computed"] and rec["totals_A"] == {"C0": -1.5e3, "C1": 2.5e3} and rec["vsc_A"] == -200.0
    assert rec["vsc_coils"]["C0"]["own_A"] == -1.5e3 + 200.0
    assert rec["solved_frame"] == {"totals_A": {"C0": 1.5e3, "C1": -2.5e3}, "vsc_A": 200.0}
    assert rec["frame"]["sign_ip"] == -1.0


def test_inconsistent_inputs_are_refused(monkeypatch):
    """Inputs whose stated direction contradicts the data are refused with a message, not solved."""
    ms = _magnetics(-1.0)
    ms.meta["discharge_orientation"] = {"ip_sign": 1}
    with pytest.raises(ValueError, match="declared Ip sign"):
        _rows(ms, 3.4, monkeypatch)
    ms = _magnetics(1.0)
    ms.meta["discharge_orientation"] = {"bt_sign": 1}
    with pytest.raises(ValueError, match="declared B_T sign"):
        _rows(ms, -3.4, monkeypatch)
    ms = _magnetics(-1.0)
    ms.meta["orientation_map"] = {"sign_ip": 1, "sign_bt": 1}
    with pytest.raises(ValueError, match="orientation_map"):
        _rows(ms, 3.4, monkeypatch)
    ms = _magnetics(-1.0)
    ms.groups["ip"] = ConstraintGroup("ip", ["a", "b"], np.array([-1.0e6, 1.0e6]), np.array([1e4, 1e4]),
                                      np.ones(2, bool))
    with pytest.raises(ValueError, match="opposite direction"):
        _rows(ms, 3.4, monkeypatch)
    ms = _magnetics(-1.0)
    ms.groups["mse"] = ConstraintGroup("mse", ["m"], np.zeros(1), np.ones(1), np.ones(1, bool),
                                       meta=dict(field_orientation=(1.0, 1.0)))
    with pytest.raises(ValueError, match="field_orientation"):
        _rows(ms, 3.4, monkeypatch)


# ------------------------------------------------------------------ g-file text
def _fmt(v):
    return "%16.9e" % v


def _block(vals):
    vals = list(np.ravel(vals))
    return "".join("".join(_fmt(v) for v in vals[i:i + 5]) + "\n" for i in range(0, len(vals), 5))


def _native_text(sbt, nr=7, nz=6):
    """A g-file text in the pattern TokaMaker writes for a positive-current solve (CURRENT > 0, psi falling outward,
    BCENTR, FPOL and QPSI of the toroidal field's sign), in the 5e16.9 format."""
    simag, sibry = 0.2346, -0.0518
    x = np.linspace(0.0, 1.0, nr)
    fpol = sbt * (3.40 - 0.05 * x)
    pres = 6.0e4 * (1.0 - x) + 125.0
    ffp, pp = -0.31 * (1.0 - x) + 0.002, -1.7e5 * (1.0 - x ** 2) - 3.0
    psirz = simag - (simag - sibry) * np.linspace(0.0, 1.3, nr * nz).reshape(nz, nr)
    q = sbt * (1.05 + 3.0 * x ** 2)
    rz = np.array([[1.2, 0.0], [1.7, 0.8], [2.2, 0.0], [1.7, -0.8]])
    head = "%-48s%4d%4d%4d\n" % ("  test file", 0, nr, nz)
    head += _block([1.5, 2.6, 1.7, 0.95, 0.0]) + _block([1.71, 0.02, simag, sibry, sbt * 2.0])
    head += _block([1.3e6, simag, 0.0, 1.71, 0.0]) + _block([0.02, 0.0, sibry, 0.0, 0.0])
    body = _block(fpol) + _block(pres) + _block(ffp) + _block(pp) + _block(psirz) + _block(q)
    tail = "%5d%5d\n" % (len(rz), len(rz)) + _block(rz) + _block(rz * 1.1)
    return head + body + tail


@pytest.mark.parametrize("sip,sbt", SIGNS)
def test_gfile_text_in_the_facility_convention(sip, sbt, tmp_path):
    """Read back with OFT's reader, the facility file has CURRENT of sign(Ip), BCENTR and FPOL of sign(B_T), psi
    rising outward, PPRIME and FFPRIM negated (derivatives with respect to the negated psi), QPSI > 0, and every other
    value as written.  A sign error in any field fails one of these; only sign characters may differ."""
    o = OR.Orientation(sip, sbt)
    native = _native_text(sbt)
    text, rec = OR.gfile_text_to_facility(native, o)
    assert len(text) == len(native)
    diff = [(a, b) for a, b in zip(native, text) if a != b]
    assert diff and all({a, b} == {" ", "-"} for a, b in diff)
    (tmp_path / "n").write_text(native)
    (tmp_path / "f").write_text(text)
    n, f = read_eqdsk(str(tmp_path / "n")), read_eqdsk(str(tmp_path / "f"))
    assert f["ip"] == sip * 1.3e6 and f["bcentr"] == sbt * 2.0 and np.all(np.sign(f["fpol"]) == sbt)
    assert f["psimag"] == -n["psimag"] and f["psibry"] == -n["psibry"] and f["psimag"] < f["psibry"]
    for k in ("psirz", "pprime", "ffprim"):
        assert _same(f[k], -n[k]), k
    for k in ("pres", "fpol", "rzout", "rzlim"):
        assert _same(f[k], n[k]), k
    assert np.all(f["qpsi"] > 0) and _same(f["qpsi"], np.abs(n["qpsi"]))
    assert all(c["pass"] for c in OR.facility_gfile_sign_checks(f, o).values())
    assert all(c["pass"] for c in rec["sign_checks"].values())
    assert ("CURRENT" in rec["fields_negated"]) == (sip == -1.0) and ("QPSI" in rec["fields_negated"]) == (sbt == -1.0)
    # applied twice, or to the file of the other field direction: refused
    with pytest.raises(ValueError, match="not a TokaMaker g-file"):
        OR.gfile_text_to_facility(text, o)
    with pytest.raises(ValueError, match="not a TokaMaker g-file"):
        OR.gfile_text_to_facility(native, OR.Orientation(sip, -sbt))

