#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the series core treatment -- the q floor by default (no sawtooth train,
no crash table), the explicit option ``sawtooth="off"`` with its recorded warning when the evolved q falls below 1 --
and one Z_eff source per series.  Mocked forward model and synthetic geometry as in
``test_TokaMaker_kinetic_series_driver.py`` (no solver).  Ported with the original expected values; the parts on
measured crash tables, the periodic train and the crash-table reader belong to the measured-crash stage, not to this
build (refused here, ``test_TokaMaker_kinetic_series_driver.py``).
"""
import warnings
from types import SimpleNamespace

import numpy as np
import pytest

import test_TokaMaker_kinetic_series_driver as SD
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as FIT
from OpenFUSIONToolkit.TokaMaker.kinetic import series as SE
from OpenFUSIONToolkit.TokaMaker.kinetic import zeff_sources as ZR


def test_default_core_treatment_is_the_q_floor():
    """The default core treatment and the first-slice fit's free set (the single-slice default; the original
    series default named ``("a_corr",)``)."""
    s = SE.SeriesSettings()
    assert s.sawtooth == "q_floor" and tuple(s.initial_fit.free) == tuple(FIT.FitSettings().free)
    d = s.as_dict()
    assert d["sawtooth"] == "q_floor" and "time-averaged" in d["sawtooth_rule"]
    assert d["first_slice_core_relaxation"] == "q_floor"
    with pytest.raises(ValueError, match="sawtooth must be one of"):
        SE.SeriesSettings(sawtooth="auto")
    off = SE.SeriesSettings(sawtooth="off").as_dict()
    assert off["first_slice_core_relaxation"] == "none" and "EXPLICIT OPTION" in off["sawtooth_rule"]


def test_q_below_one_without_crashes_is_recorded_only_with_the_floor_off(monkeypatch):
    ip = SD.IP0
    lag = SD._lag(q0=0.9)                                    # the solved equilibrium's q < 1 on axis
    fm = SD.FakeFM(dict(pred=lag))
    SD._install(monkeypatch, fm, SD._steady(lag, ip), lambda f: f.lags["pred"])
    with warnings.catch_warnings(record=True) as w:
        warnings.simplefilter("always")
        out = SE.run_series(fm, SD._slices(np.arange(3) * 0.02, np.full(3, ip)), SD._cfg(),
                            SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=False))
    assert out["status"] == "completed" and out["settings"]["sawtooth"] == "off"
    assert len(out["warnings"]) == 3 and all("no crash record" in x["sawtooth"] for x in out["warnings"])
    assert all("sawtooth_warning" in s for s in out["slices"])
    assert any("q_min" in str(x.message) for x in w)
    # the default (q floor): no crash-coverage classification and no warning; every slice records its core treatment
    fm1 = SD.FakeFM(dict(pred=lag))
    SD._install(monkeypatch, fm1, SD._steady(lag, ip), lambda f: f.lags["pred"])
    out1 = SE.run_series(fm1, SD._slices(np.arange(3) * 0.02, np.full(3, ip)), SD._cfg(),
                         SE.SeriesSettings(initial="relaxed", filter=False))
    assert out1["status"] == "completed" and "warnings" not in out1
    assert not any("q_below_one" in s_ or "sawtooth_warning" in s_ for s_ in out1["slices"])
    assert out1["first_slice_core_relaxation"] == "q_floor"
    # no warning when q >= 1
    lag1 = SD._lag(q0=1.1)
    fm2 = SD.FakeFM(dict(pred=lag1))
    SD._install(monkeypatch, fm2, SD._steady(lag1, SD.IP0), lambda f: f.lags["pred"])
    out2 = SE.run_series(fm2, SD._slices(np.arange(3) * 0.02, np.full(3, SD.IP0)),
                         SD._cfg(), SE.SeriesSettings(initial="relaxed", sawtooth="off", filter=False))
    assert "warnings" not in out2


def _zrec(source, imp_state="qualified", line_state="qualified"):
    return dict(zeff_source="checked_candidate",
                zeff_rule=dict(candidates={ZR.IMPURITY: dict(state=imp_state, failed=[]),
                                           ZR.LINE: dict(state=line_state, failed=[])},
                               decision=dict(rule_source=source, source=source)))


def _zslices(recs):
    return [SimpleNamespace(time=0.02 * k, kinetics=SimpleNamespace(record=r)) for k, r in enumerate(recs)]


def test_one_zeff_source_per_series():
    assert SE.check_zeff_series(_zslices([{}, {}]))["applied"] is False
    named = SE.check_zeff_series(_zslices([dict(zeff_source="carbon")] * 3))
    assert named["applied"] and named["candidate"] == "carbon"
    with pytest.raises(ValueError, match="switches"):
        SE.check_zeff_series(_zslices([dict(zeff_source="carbon"), dict(zeff_source="file")]))
    # declared intervals: the switch is allowed only where declared, and the per-slice checks stay active inside
    sched = [dict(start=-1.0, end=0.01, candidate="const"), dict(start=0.01, end=1.0, candidate="checked_candidate",
                                                                 source=ZR.IMPURITY)]
    mixed = [dict(zeff_source="const"), _zrec(ZR.IMPURITY, imp_state=ZR.FAILED), _zrec(ZR.IMPURITY)]
    out = SE.check_zeff_series(_zslices(mixed), schedule=sched)
    assert out["failing_slices"] == [0.02] and out["schedule"][1]["source"] == ZR.IMPURITY
    assert [iv["n_slices"] for iv in out["intervals"]] == [1, 2]
    with pytest.raises(ValueError, match="used another source"):           # a candidate switch inside an interval
        SE.check_zeff_series(_zslices([dict(zeff_source="const"), _zrec(ZR.IMPURITY), _zrec(ZR.LINE)]),
                             schedule=sched)
    with pytest.raises(ValueError, match="declared"):                        # an undeclared switch
        SE.check_zeff_series(_zslices([dict(zeff_source="const"), dict(zeff_source="const"), _zrec(ZR.IMPURITY)]),
                             schedule=sched)
    with pytest.raises(ValueError, match="no declared interval"):
        SE.check_zeff_series(_zslices(mixed), schedule=sched[1:])
    recs = [_zrec(ZR.IMPURITY), _zrec(ZR.IMPURITY, imp_state=ZR.FAILED), _zrec(ZR.IMPURITY, imp_state=ZR.UNVERIFIED)]
    with pytest.raises(ZR.ZeffSourceRefused, match="needs one Z_eff source named"):
        SE.check_zeff_series(_zslices(recs))
    out = SE.check_zeff_series(_zslices(recs), ZR.IMPURITY)
    assert out["failing_slices"] == [0.02] and out["unverified_slices"] == [0.04]
    with pytest.raises(ValueError, match="used another source"):
        SE.check_zeff_series(_zslices([_zrec(ZR.IMPURITY), _zrec(ZR.LINE)]), ZR.IMPURITY)


def test_one_zeff_source_per_series():
    assert SE.check_zeff_series(_zslices([{}, {}]))["applied"] is False
    named = SE.check_zeff_series(_zslices([dict(zeff_source="carbon")] * 3))
    assert named["applied"] and named["candidate"] == "carbon"
    with pytest.raises(ValueError, match="switches"):
        SE.check_zeff_series(_zslices([dict(zeff_source="carbon"), dict(zeff_source="file")]))
    # declared intervals: the switch is allowed only where declared, and the per-slice checks stay active inside
    sched = [dict(start=-1.0, end=0.01, candidate="const"), dict(start=0.01, end=1.0, candidate="checked_candidate",
                                                                 source=ZR.IMPURITY)]
    mixed = [dict(zeff_source="const"), _zrec(ZR.IMPURITY, imp_state=ZR.FAILED), _zrec(ZR.IMPURITY)]
    out = SE.check_zeff_series(_zslices(mixed), schedule=sched)
    assert out["failing_slices"] == [0.02] and out["schedule"][1]["source"] == ZR.IMPURITY
    assert [iv["n_slices"] for iv in out["intervals"]] == [1, 2]
    with pytest.raises(ValueError, match="used another source"):           # a candidate switch inside an interval
        SE.check_zeff_series(_zslices([dict(zeff_source="const"), _zrec(ZR.IMPURITY), _zrec(ZR.LINE)]),
                             schedule=sched)
    with pytest.raises(ValueError, match="declared"):                        # an undeclared switch
        SE.check_zeff_series(_zslices([dict(zeff_source="const"), dict(zeff_source="const"), _zrec(ZR.IMPURITY)]),
                             schedule=sched)
    with pytest.raises(ValueError, match="no declared interval"):
        SE.check_zeff_series(_zslices(mixed), schedule=sched[1:])
    recs = [_zrec(ZR.IMPURITY), _zrec(ZR.IMPURITY, imp_state=ZR.FAILED), _zrec(ZR.IMPURITY, imp_state=ZR.UNVERIFIED)]
    with pytest.raises(ZR.ZeffSourceRefused, match="needs one Z_eff source named"):
        SE.check_zeff_series(_zslices(recs))
    out = SE.check_zeff_series(_zslices(recs), ZR.IMPURITY)
    assert out["failing_slices"] == [0.02] and out["unverified_slices"] == [0.04]
    with pytest.raises(ValueError, match="used another source"):
        SE.check_zeff_series(_zslices([_zrec(ZR.IMPURITY), _zrec(ZR.LINE)]), ZR.IMPURITY)


def test_overlapping_zeff_intervals_are_refused():
    sched = [dict(start=-1.0, end=0.03, candidate="const"), dict(start=0.01, end=1.0, candidate="const")]
    with pytest.raises(ValueError, match="overlap"):
        SE.check_zeff_series(_zslices([dict(zeff_source="const")] * 3), schedule=sched)
    touching = [dict(start=-1.0, end=0.01, candidate="const"), dict(start=0.01, end=1.0, candidate="const")]
    assert SE.check_zeff_series(_zslices([dict(zeff_source="const")] * 3), schedule=touching)["applied"]

