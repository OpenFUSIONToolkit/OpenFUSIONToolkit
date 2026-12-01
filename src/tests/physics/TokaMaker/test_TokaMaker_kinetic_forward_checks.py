#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, two pure functions of the forward model without the solver (they
catch one-line bugs that the other tests without the solver do not catch):

(a) ``verify_states``: the verified-convergence check needs BOTH the axis position and every compared scalar within
    their criteria (an axis-only or scalars-only agreement is a FAIL);
(b) ``parse_history``: the residual history is column 4 of the solver's iteration lines (the norm compared with
    ``nl_tol``) and the vertical-stability coil current is column 7 of the last line, on text written in the
    solver's own format ``(A,I4,6ES12.4)``;
(c) the coil rows: a coil with a measurement and no stated role is refused (it would otherwise be left free without
    a word); a coil of the mesh without a measurement or a role is free.
"""
from types import SimpleNamespace

import numpy as np
import pytest
from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet


def test_verify_states_needs_axis_and_scalars():
    a = dict(R_axis=1.7, Z_axis=0.01, **{k: 1.0 + 0.1 * i for i, k in enumerate(FW.VERIFY_KEYS)})
    assert FW.verify_states(a, dict(a))["verdict"] == "PASS"
    assert FW.verify_states(a, dict(a, R_axis=a["R_axis"] + 10.0 * FW.VERIFY_AXIS_M))["verdict"] == "FAIL"
    k0 = FW.VERIFY_KEYS[0]
    assert FW.verify_states(a, dict(a, **{k0: a[k0] * (1.0 + 10.0 * FW.VERIFY_REL)}))["verdict"] == "FAIL"


def _line(i, vals):
    return "  " + f"{i:4d}" + "".join(f"{v:12.4E}" for v in vals)


def test_parse_history_reads_the_residual_and_vsc_columns():
    rows = [(1.0, 2.0, 3.0e-2, 1.70, 0.01, 1.5e3), (1.1, 2.1, 4.0e-4, 1.71, 0.02, 1.6e3),
            (1.2, 2.2, 5.0e-7, 1.72, 0.03, 1.7e3)]
    text = "  Starting non-linear GS solver\n" + "\n".join(_line(i + 1, r) for i, r in enumerate(rows)) + "\n"
    h = FW.parse_history(text)
    assert h["ok"] and h["n"] == 3
    assert h["residuals"] == [3.0e-2, 4.0e-4, 5.0e-7]
    assert h["vsc_A"] == 1.7e3


def _coil_set():
    ones = lambda n: (np.ones(n), np.ones(n, bool))
    fl = ConstraintGroup("flux_loop", ["L0"], np.array([0.1]), *ones(1), geometry=dict(r=np.array([2.0]),
                         z=np.array([0.0])), meta=dict(absolute_offset=0.0, coils_form="absolute"))
    bp = ConstraintGroup("bpol_probe", ["P0"], np.array([0.1]), *ones(1), geometry=dict(
        r=np.array([2.0]), z=np.array([0.0]), direction_r=np.array([0.0]), direction_z=np.array([1.0])))
    ip = ConstraintGroup("ip", ["ip"], np.array([1.0e6]), np.array([1.0e4]), np.ones(1, bool))
    pf = ConstraintGroup("pf_current", ["C0", "C1"], np.array([1.0e3, 2.0e3]), np.array([10.0, 10.0]),
                         np.ones(2, bool), geometry=dict(coil_names=["C0", "C1"]))
    return MeasurementSet("toy", 1.0, 0.01, {"flux_loop": fl, "bpol_probe": bp, "ip": ip, "pf_current": pf})


def test_a_measured_coil_without_a_role_is_refused(monkeypatch):
    monkeypatch.setattr(FW._diag, "on_mesh", lambda gs, pts: np.ones(len(pts), bool))
    fm = object.__new__(FW.ForwardModel)
    fm.ms, fm.settings, fm.F0 = _coil_set(), FW.ForwardSettings(vsc={"C0": 1.0}), 1.0
    fm.gs = SimpleNamespace(coil_sets=["C0", "C1", "C2"], coil_reg_term=lambda coffs, target, weight: (coffs, target))
    bnd = np.column_stack((2.0 + 0.5 * np.cos(np.linspace(0, 2 * np.pi, 16)), 0.5 * np.sin(np.linspace(0, 2 * np.pi, 16))))
    with pytest.raises(ValueError, match=r"\['C1'\] have a measurement but no stated role"):
        fm._setup_rows(bnd, {"C0": "fitted"})
    fm._setup_rows(bnd, {"C0": "fitted", "C1": "held"})
    per = fm.rows_record["coils"]["per_coil"]
    assert [per[n]["role"] for n in ("C0", "C1", "C2")] == ["fitted", "held", "free"]
    assert per["C2"]["has_measurement"] is False
