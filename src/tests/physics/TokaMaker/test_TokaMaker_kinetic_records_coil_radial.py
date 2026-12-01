#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Fast tests (no solver) of two records that steer nothing:

* the producing equilibrium's midplane table on the kinetic inputs (``assemble_kinetic_inputs(...,
  midplane_radius=...)``): kept on the result, stated in its record ("not supplied" without it), refused when it is
  not two strictly increasing finite arrays, and without any effect on the profiles (compared bit for bit);
* the vertical-stability coil current read from the solver's iteration lines (``forward.parse_history``: column 7
  of the last line of the last solver block), checked on constructed solver output;
* a forward solve (on a stub solver) whose solver output is not captured (buffered Fortran output): a recorded
  failure of that solve with the reason stated, and the same solve with its output captured accepted;
* the fit's two record helpers when the forward model or the kinetic inputs do not provide what they read.
"""
import os
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
from OpenFUSIONToolkit.TokaMaker.kinetic import kinetics as KI


def _inputs():
    x = np.linspace(0.0, 1.0, 51)
    ne = 4e19 * (1.0 - 0.8 * x ** 2)
    te = 2e3 * (1.0 - 0.9 * x ** 2)
    return x, ne, te, 0.8 * te, dict(zeff_candidates={"vb": ("zeff", np.full_like(x, 1.8))}, zeff_source="vb",
                                     z_imp=6.0, coordinate="rho_tor_norm", n_fast="none",
                                     ti_coverage=dict(points=dict(value=[1.5e3], psi_N=[0.2]), core_psi_n_max=None))


def test_midplane_table_is_kept_and_stated_and_changes_no_profile():
    x, ne, te, ti, kw = _inputs()
    mp = np.linspace(0.0, 1.02, 30)
    mr = 1.7 + 0.6 * np.sqrt(mp)
    a = KI.assemble_kinetic_inputs(x, ne, te, ti, **kw)
    b = KI.assemble_kinetic_inputs(x, ne, te, ti, midplane_radius=(mp, mr, "producer"), **kw)
    assert a.midplane_radius is None and a.record["midplane_radius"] == "not supplied"
    assert b.midplane_radius["source"] == "producer"
    assert np.array_equal(b.midplane_radius["psi_n"], mp) and np.array_equal(b.midplane_radius["r_m"], mr)
    assert b.record["midplane_radius"].startswith("supplied: producer, 30 points")
    for k in ("x", "ne", "te", "ti", "zeff", "ni", "nimp", "n_fast"):
        assert np.array_equal(getattr(a, k), getattr(b, k)), k
    assert np.array_equal(a.thermal_pressure_at(rho=x), b.thermal_pressure_at(rho=x))
    c = KI.assemble_kinetic_inputs(x, ne, te, ti, midplane_radius=(mp, mr), **kw)
    assert c.midplane_radius["source"] == "the producing equilibrium"


@pytest.mark.parametrize("bad", ["psi_flat", "r_down", "nan", "length"])
def test_midplane_table_refused_unless_strictly_increasing_and_finite(bad):
    x, ne, te, ti, kw = _inputs()
    mp = np.linspace(0.0, 1.0, 10)
    mr = 1.7 + 0.5 * mp
    if bad == "psi_flat":
        mp[3] = mp[2]
    elif bad == "r_down":
        mr[-1] = mr[-3]
    elif bad == "nan":
        mr[4] = np.nan
    else:
        mr = mr[:-1]
    with pytest.raises(ValueError, match="midplane_radius"):
        KI.assemble_kinetic_inputs(x, ne, te, ti, midplane_radius=(mp, mr), **kw)


def _line(i, vsc):
    return f"  {i:4d}" + "".join(f"{v:12.4E}" for v in (1.0, 2.0, 1e-3 / i, 1.7, 0.01, vsc))


def test_vsc_current_is_column_7_of_the_last_line_of_the_last_block():
    text = "\n".join(["Starting non-linear GS solver", _line(1, 9.0), _line(2, 8.0), " Timing: 1",
                      "Starting non-linear GS solver", _line(1, -12.5), _line(2, -12.34), _line(3, -1.2346E+03),
                      " Timing: 2"])
    h = FW.parse_history(text)
    assert h["ok"] and h["n"] == 3 and h["vsc_A"] == -1234.6
    bad = "\n".join(["Starting non-linear GS solver", _line(1, 1.0), _line(3, 2.0)])
    assert FW.parse_history(bad)["vsc_A"] is None
    assert FW.parse_history("no solver output")["n"] == 0


class _StubGS:
    """A stand-in for the solver object: ``solve`` writes ``text`` to file descriptor 1 (where the Fortran solver
    writes; nothing when its output is buffered) and returns without an error."""

    def __init__(self, text):
        self.text = text
        self.settings = SimpleNamespace(nl_tol=1e-6, urf=0.2, maxits=40)
        self.ffp_scale = 1.0

    def set_targets(self, **kw):
        pass

    def set_profiles(self, **kw):
        pass

    def solve(self, return_its=False):
        if self.text:
            os.write(1, self.text.encode())
        return (0, 3) if return_its else 0

    def get_stats(self):
        return {"Ip": 1.0e6, "l_i": 0.9, "q_0": 1.1}

    def copy_eq(self):
        return None

    def replace_eq(self, snap):
        pass


def _stub_forward_model(text):
    fm = object.__new__(FW.ForwardModel)
    fm.settings = FW.ForwardSettings(verify=False)
    fm.gs = _StubGS(text)
    fm._apply_rows = lambda: None
    fm.defaults = dict(nl_tol=1e-6, urf=0.2, maxits=40)
    fm.expected_settings = dict(fm.defaults)
    fm.cut_cells = dict(in_effect=None, provided=False)
    fm.n_solves, fm.iteration_log, fm.history = 0, [], []
    fm.case_id = "stub"
    fm.ip_measured, fm.F0 = 1.0e6, 1.0
    fm.solver_build = dict(liboftpy_sha256="stub")
    return fm


def _solve(fm):
    x = np.linspace(0.0, 1.0, 11)
    return fm.solve((x, 1.0e6 * (1.0 - x ** 2)), (x, 1.0e4 * (1.0 - 0.9 * x ** 2)))


def test_solve_without_solver_output_is_a_recorded_failure_not_a_key_error():
    """Buffered Fortran output: the solver returns without an error but nothing of its output is captured.  The solve
    is a failure with the reason stated (status ``failed``, the attempt's ``error``); no VSC current is guessed."""
    res = _solve(_stub_forward_model(""))
    assert res.status == "failed" and res.converged is False and res.verified is None
    att = res.record["attempts"]
    assert len(att) == 1 and att[0]["error"] == FW.NO_SOLVER_HISTORY and att[0]["vsc_A"] is None
    assert att[0]["history_consistent"] is False and res.record["vsc_A"] is None
    pol = res.record["policy"]
    assert pol["status"] == "failed" and pol["attempts"][0]["info"]["error"] == FW.NO_SOLVER_HISTORY
    assert pol["attempts"][0]["converged"] is False and pol["attempts"][0]["history"] == dict(n=0)
    assert "vsc_A" in FW.NO_SOLVER_HISTORY and "GFORTRAN_UNBUFFERED_PRECONNECTED" in FW.NO_SOLVER_HISTORY
    h = FW.parse_history("")
    assert h["n_blocks"] == 0 and h["vsc_A"] is None and h["o_point_tail"] == []


def test_solve_with_its_solver_output_is_accepted_with_the_vsc_current():
    """The same stub with the output captured (the control of the test above): accepted, the VSC current read."""
    text = "\n".join(["Starting non-linear GS solver", _line(1, -10.0), _line(2, -11.0), _line(3, -12.34), ""])
    res = _solve(_stub_forward_model(text))
    assert res.status == "converged" and res.converged is True
    att = res.record["attempts"]
    assert att[0]["error"] is None and att[0]["history_consistent"] is True
    assert res.record["vsc_A"] == -12.34


def test_fit_record_helpers_without_the_methods_or_the_table():
    class Bare:
        pass
    assert FIT._coil_currents(Bare(), None)["computed"] is False
    assert FIT._radial_coordinate(Bare(), Bare())["computed"] is False

    class WithMethod:
        def midplane_radius_record(self, table):
            return dict(table=table)
    assert FIT._radial_coordinate(WithMethod(), Bare()) == dict(table=None)


class _TwoCallGS(_StubGS):
    """The stub whose warm re-solve (the second call) prints ``text2`` and reports ``its2`` iterations."""

    def __init__(self, text, text2, its2):
        super().__init__(text)
        self.text2, self.its2, self.calls = text2, its2, 0

    def solve(self, return_its=False):
        self.calls += 1
        text, its = (self.text, 3) if self.calls == 1 else (self.text2, self.its2)
        if text:
            os.write(1, text.encode())
        return (0, its) if return_its else 0


def test_verification_history_is_checked_against_its_iteration_count():
    """The warm re-solve's printed history is checked against the re-solve's own iteration count, as the solve's is:
    a block whose count disagrees (for example output of an earlier solve) gives no VSC current."""
    first = "\n".join(["Starting non-linear GS solver", _line(1, -10.0), _line(2, -11.0), _line(3, -12.34), ""])
    warm = "\n".join(["Starting non-linear GS solver", _line(1, -12.30), _line(2, -12.33), ""])
    for its2, ok in ((2, True), (5, False)):
        fm = _stub_forward_model(first)
        fm.settings = FW.ForwardSettings(verify=True)
        fm.gs = _TwoCallGS(first, warm, its2)
        res = _solve(fm)
        v = res.record["policy"]["verification"]
        assert v["history_consistent"] is ok and v["warm_its"] == 2
        assert v["vsc_A"] == (-12.33 if ok else None) and res.record["vsc_A"] == v["vsc_A"]


def test_a_solver_with_its_print_setting_off_is_refused_by_name():
    """The solver prints its iteration lines only with ``settings.pm`` on; with it off the forward model refuses up
    front with a named error instead of failing every solve."""
    text = "\n".join(["Starting non-linear GS solver", _line(1, -10.0), _line(2, -11.0), _line(3, -12.34), ""])
    fm = _stub_forward_model(text)
    fm.gs.settings.pm = False
    with pytest.raises(FW.SolverOutputDisabled, match="settings.pm"):
        _solve(fm)
    assert fm.n_solves == 0
    fm.gs.settings.pm = True
    assert _solve(fm).status == "converged"
    assert "settings.pm" in FW.NO_SOLVER_HISTORY

