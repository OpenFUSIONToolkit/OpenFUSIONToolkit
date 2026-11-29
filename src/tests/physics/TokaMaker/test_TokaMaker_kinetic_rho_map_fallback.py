#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, the flagged psi_N placement of kinetic inputs whose
psi_N -> rho_tor,norm table does not increase (``assemble_kinetic_inputs(..., rho_map_fallback="psi_n")``, the
default; None refuses such a table) (no solver).

The profile values are not changed; the record states the setting, why it acted and how the points were placed.

Ported from the reconstruction's own tests (bodies, bounds and references unchanged; imports re-pointed to this
package).  The tests of the starting-solve retry ladder and of the solver's under-relaxation factor from the same
original file are in test_TokaMaker_kinetic_start_retry_urf.py.
"""
import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import kinetics as KI

TI_COV = dict(points=dict(value=[2.0e3, 1.0e3], psi_N=[0.1, 0.6]), core_psi_n_max=None)
XK = np.linspace(0.0, 1.0, 51)
NE = 5e19 * (1.1 - 0.6 * XK ** 2)
TE = 3e3 * (1.05 - XK ** 2) + 50
TI = 2.5e3 * (1.05 - XK ** 2) + 60
TP = np.linspace(0.0, 1.0, 101)
TR_PLATEAU = np.sqrt(TP)
TR_PLATEAU[95:100] = TR_PLATEAU[95]          # rho constant over psi_N 0.95 .. 0.99, then the endpoint (1, 1)


def _kin(tab, **kw):
    return KI.assemble_kinetic_inputs(XK, NE, TE, TI, zeff_candidates={"z": ("zeff", np.full_like(XK, 1.5))},
                                      zeff_source="z", z_imp=6.0, coordinate="psi_n", psi_n_to_rho=tab,
                                      mapping_source="the profile fit's equilibrium", n_fast="none",
                                      ti_coverage=TI_COV, **kw)


def test_rho_plateau_is_placed_by_own_psi_n_by_default_and_refused_with_none():
    k = _kin((TP, TR_PLATEAU))
    assert k.coordinate == "psi_n" and k.record["mapping_fallback"]["setting"] == "psi_n"
    with pytest.raises(ValueError, match="increase strictly"):
        _kin((TP, TR_PLATEAU), rho_map_fallback=None)


def test_rho_map_fallback_places_by_own_psi_n_and_records_the_points():
    k = _kin((TP, TR_PLATEAU), rho_map_fallback="psi_n")
    assert k.coordinate == "psi_n" and np.array_equal(k.x, XK)
    assert np.array_equal(k.ne, NE) and np.array_equal(k.te, TE)          # the data are not changed
    assert "FLAGGED FALLBACK" in k.record["mapping"]
    mf = k.record["mapping_fallback"]
    assert mf["applied"] and mf["flagged"] and mf["setting"] == "psi_n"
    assert mf["non_increasing_intervals"]["index"] == [95, 96, 97, 98]
    assert mf["first_non_increasing_psi_n"] == pytest.approx(0.95)
    pl = mf["placement"]
    assert pl["by_reconstruction_psi_n"] == 51 and pl["by_table_rho"] == 0
    assert pl["n_would_be_by_table_rho"] == int(np.sum(XK < 0.95))
    assert pl["n_would_be_by_table_rho"] + pl["n_in_or_beyond_non_increasing"] == 51
    np.testing.assert_allclose(k.profiles_at(psi_n=0.36)["ne"], np.interp(0.36, XK, NE), rtol=2e-3)


def test_rho_map_fallback_leaves_an_increasing_table_alone():
    tab = (TP, np.sqrt(TP))
    a, b = _kin(tab), _kin(tab, rho_map_fallback="psi_n")
    assert a.coordinate == b.coordinate == "rho_tor_norm" and np.array_equal(a.x, b.x)
    assert "mapping_fallback" not in a.record and "mapping_fallback" not in b.record


def test_rho_map_fallback_is_checked():
    with pytest.raises(ValueError, match="rho_map_fallback must be one of"):
        _kin((TP, TR_PLATEAU), rho_map_fallback="rho")
    tp_bad = TP.copy()
    tp_bad[50] = tp_bad[49]
    with pytest.raises(ValueError, match="increase strictly"):           # psi_N not increasing: refused anyway
        _kin((tp_bad, np.sqrt(TP)), rho_map_fallback="psi_n")
    # without a psi_N table the fallback has nothing to act on: no effect, no record
    k = KI.assemble_kinetic_inputs(XK, NE, TE, TI, zeff_candidates={"z": ("zeff", np.full_like(XK, 1.5))},
                                   zeff_source="z", z_imp=6.0, coordinate="rho_tor_norm", n_fast="none",
                                   ti_coverage=TI_COV, rho_map_fallback="psi_n")
    assert "mapping_fallback" not in k.record
