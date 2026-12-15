#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: the four Ip / B_T sign combinations of ``test_TokaMaker_kinetic_orientation_fit`` with the
OPTIONAL ramp-up term on, its rate held at the measured value (``FitSettings.ramp_rule = "held"``; the measured
d|Ip|/dt given directly, 1e5 A/s, the same in every class since it is the rate of |Ip|).  The same checks (a)-(c) of
that module are made on these fits (the invariant quantities bit for bit, the parameters with the term's rate and its
measured value among them; the lab outputs' signs; the g-file conventions), and the term's rate is the measured one,
positive, in every class.

The synthetic truth carries the same held term, formed by the same rule as the fit's: the truth is solved without the
term, s = d|Ip|/dt / I_ind of that state (ohmic + correction current), and the truth is solved again from that state
with the term at s.  The fit then checks a consistent model (the slice's data contain the term the fit holds)."""
import dataclasses
import json
import sys

import pytest

import kinetic_fit_testing as B
import test_TokaMaker_kinetic_orientation_fit as O
from test_TokaMaker_kinetic_orientation_fit import (SIGNS, test_gfile_read_back_in_the_facility_convention,  # noqa: F401
                                                     test_invariant_quantities_identical,
                                                     test_lab_outputs_carry_the_discharge_signs)

pytestmark = pytest.mark.slow

RULE = "held"
DIP_DT = 1.0e5          # A/s


def child(out, sip, sbt):
    from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT

    @dataclasses.dataclass
    class _RampOn(FIT.FitSettings):
        ramp_rule: str = RULE
        ramp_measure: object = dataclasses.field(default_factory=lambda: dict(dip_dt_A_per_s=DIP_DT))

    FIT.FitSettings = _RampOn                 # this child interpreter only
    _truth_with_held_term()
    O.child(out, sip, sbt)
    if _TRUTH_TERM:
        with open(out) as fh:
            rec = json.load(fh)
        rec["truth"]["ramp"] = {k: float(v).hex() for k, v in _TRUTH_TERM.items()}
        with open(out, "w") as fh:
            json.dump(rec, fh, indent=1)


_TRUTH_TERM = {}


def _truth_with_held_term():
    """The truth solve of :func:`O.child` (label "truth") with the held term, by the fit's rule (module docstring):
    solved without the term, s = DIP_DT / I_ind of that state, then solved again from that state with the term on.
    Every other consistent solve is passed through unchanged."""
    from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
    plain = CM.consistent_solve

    def solve(fm, kin, src, params, cfg, *args, label="consistent", **kw):
        if label != "truth":
            return plain(fm, kin, src, params, cfg, *args, label=label, **kw)
        r0 = plain(fm, kin, src, params, cfg, *args, label=label, **kw)
        if not r0.converged:
            return r0
        cur = r0.assembly["currents_A"]
        i_ind = float(cur["ohmic"]) + float(cur["correction"])
        s = DIP_DT / i_ind
        _TRUTH_TERM.update(i_ind_A=i_ind, s_ramp=s)
        kw.pop("initial_profiles", None)      # from the term-off truth's state, as the fit's first center
        return plain(fm, kin, src, dict(params, s_ramp=s), cfg, *args, label=label, **kw)

    CM.consistent_solve = solve               # this child interpreter only


@pytest.fixture(scope="module")
def results(tmp_path_factory):
    out = {}
    for sip, sbt in SIGNS:
        d = tmp_path_factory.mktemp(f"kinetic_orientation_ramp_{RULE}_{int(sip):+d}_{int(sbt):+d}")
        try:
            out[(sip, sbt)] = B.run_child(__file__, d, args=(sip, sbt), timeout=7200)
        except RuntimeError as exc:
            pytest.fail(str(exc))
    return out


def test_ramp_term_rate_is_the_measured_one(results):
    for signs, r in results.items():
        p = {k: float.fromhex(v) if isinstance(v, str) else v for k, v in r["fit"]["params"].items()}
        assert p["ramp_s_meas"] > 0.0 and p["ramp_i_ind_A"] > 0.0, (signs, p)
        assert p["ramp_s_meas"] == DIP_DT / p["ramp_i_ind_A"]
        assert p["s_ramp"] == p["ramp_s_meas"]


if __name__ == "__main__":
    child(*sys.argv[1:])
