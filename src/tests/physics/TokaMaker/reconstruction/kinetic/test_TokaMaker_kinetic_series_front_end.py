#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: the series mode of the kinetic reconstruction front end (kinetic_reconstruction.run(...,
# mode='series')) and the series driver's slice hook.  No solver: the forward model and run_series are stand-ins
# that record what they are handed.
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker import reconstruction as R
from OpenFUSIONToolkit.TokaMaker.kinetic import fit as kfit
from OpenFUSIONToolkit.TokaMaker.kinetic import series as S


class _FakeGS:
    r = np.array([[1.0, 0.0, 0.0], [2.0, 0.5, 0.0], [1.5, -0.5, 0.0]])


class _FakeFM:
    def __init__(self):
        self.gs = _FakeGS()
        self.restored = []

    def restore(self, snap):
        self.restored.append(snap)


def _recon(monkeypatch, captured):
    '''A kinetic_reconstruction without a mesh or solver: its forward model is a stand-in and run_series records its
    arguments'''
    rc = object.__new__(R.kinetic_reconstruction)
    rc.fit_settings = kfit.FitSettings(max_iter=7)
    rc.model_settings = SimpleNamespace(name="model settings")
    rc.speed = SimpleNamespace(name="speed")
    rc._fm = None
    fm = _FakeFM()

    def fwd(data, label):
        captured["forward_for"] = (data, label)
        rc._fm = fm
        return fm

    def run_series(fm_, slices, cfg, settings=None, start_psi=None, initial_profiles=None, callback=None, speed=None,
                   slice_hook=None):
        captured.update(fm=fm_, slices=slices, cfg=cfg, settings=settings, start_psi=start_psi,
                        initial_profiles=initial_profiles, callback=callback, speed=speed, slice_hook=slice_hook)
        return dict(status="completed", slices=[dict(time=s.time) for s in slices])

    monkeypatch.setattr(rc, "_forward_model_for", fwd)
    monkeypatch.setattr(S, "run_series", run_series)
    return rc, fm


def _data(t, start=None, **kw):
    ms = SimpleNamespace(time=t)
    bnd = [[1.2 + t, 0.1], [2.2, -0.1 * t], [1.7, 0.8]]
    return R.kinetic_slice_data(ms, SimpleNamespace(k=t), SimpleNamespace(s=t), bnd, -2.0 - t,
                                start=start, initial_profiles=("x", t), **kw)


def test_series_mode_hands_every_slice_to_run_series(monkeypatch):
    '''Each slice's inputs reach run_series unchanged in a SliceData (time, measurements, the boundary as a float64
    array of the same values, kinetics, sources, F0 as a float, coil roles and reference points in meta, label
    "<label>@<t>"); the first slice sets up the forward model; a callable start is evaluated once on the solver's
    node coordinates and handed as start_psi with the first slice's initial profiles; the model settings and speed of
    the reconstruction are passed; by default the series settings are SeriesSettings() with this reconstruction's
    fit settings as the first-slice fit's settings.'''
    cap = {}
    rc, fm = _recon(monkeypatch, cap)
    calls = []

    def start(nodes):
        calls.append(np.array(nodes))
        return nodes[:, 0] * 2.0

    roles = {"F1A": "fitted"}
    rp = {"x_points": [(1.4, -1.1)]}
    ds = [_data(2.0, start=start, coil_roles=roles, reference_points=rp), _data(2.02), _data(2.05)]
    cb = object()
    out = rc.run({d.time: d for d in ds}, [2.0, 2.02, 2.05], mode="series", label="L", callback=cb)
    assert isinstance(out, R.kinetic_series_result)
    assert out.status == "completed" and out.times == [2.0, 2.02, 2.05] and [s["time"] for s in out.slices] == out.times
    assert cap["forward_for"] == (ds[0], "L")
    assert len(calls) == 1 and np.array_equal(calls[0], _FakeGS.r[:, :2])
    assert np.array_equal(cap["start_psi"], np.array([2.0, 4.0, 3.0])) and cap["initial_profiles"] == ("x", 2.0)
    assert cap["fm"] is fm and cap["cfg"] is rc.model_settings and cap["speed"] is rc.speed
    assert cap["callback"] is cb and cap["slice_hook"] is None
    st = cap["settings"]
    assert isinstance(st, S.SeriesSettings) and st.initial_fit is rc.fit_settings
    assert st.as_dict() == S.SeriesSettings(initial_fit=rc.fit_settings).as_dict()
    for sl, d in zip(cap["slices"], ds):
        assert isinstance(sl, S.SliceData)
        assert sl.time == d.time and sl.measurements is d.measurements
        assert sl.kinetics is d.kinetics and sl.sources is d.sources
        assert sl.reference_boundary.dtype == np.float64 and np.array_equal(sl.reference_boundary, np.asarray(d.boundary))
        assert type(sl.F0) is float and sl.F0 == d.F0
        assert sl.label == f"L@{d.time}"
    assert cap["slices"][0].meta == dict(coil_roles=roles, reference_points=rp)
    assert cap["slices"][1].meta == {} and cap["slices"][2].meta == {}


def test_series_inputs_as_a_list_given_settings_and_an_equilibrium_start(monkeypatch):
    '''A list of inputs in the order of the times is taken as the dict keyed by time; given series settings are
    passed as they are; a start that is an equilibrium copy is restored on the solver (no start_psi); a slice hook is
    passed through.'''
    cap = {}
    rc, fm = _recon(monkeypatch, cap)
    snap = object()
    ds = [_data(1.0, start=snap), _data(1.5)]
    st = S.SeriesSettings(filter=True)
    hook = object()
    rc.run(ds, (1.0, 1.5), mode="series", series_settings=st, slice_hook=hook)
    assert cap["settings"] is st and cap["start_psi"] is None and fm.restored == [snap]
    assert cap["slice_hook"] is hook and [s.time for s in cap["slices"]] == [1.0, 1.5]


def test_series_mode_refusals(monkeypatch):
    '''Refused: fewer than two times or a scalar time; times not strictly increasing; a list of inputs of another
    length; an input whose measurement time is not its slice time; params0 on the first slice; series settings of
    another type; series_settings, callback or slice_hook with mode='slice'; an unknown mode.'''
    cap = {}
    rc, _ = _recon(monkeypatch, cap)
    ds = [_data(1.0), _data(1.5)]
    with pytest.raises(ValueError, match="two or more"):
        rc.run(ds[:1], [1.0], mode="series")
    with pytest.raises(ValueError, match="two or more"):
        rc.run(ds[0], 1.0, mode="series")
    with pytest.raises(ValueError, match="increase strictly"):
        rc.run(ds[::-1], [1.5, 1.0], mode="series")
    with pytest.raises(ValueError, match="increase strictly"):
        rc.run(ds, [1.0, 1.0], mode="series")
    with pytest.raises(ValueError, match="3 times"):
        rc.run(ds, [1.0, 1.5, 2.0], mode="series")
    with pytest.raises(ValueError, match="differs from the measurement time"):
        rc.run(ds, [1.0, 1.6], mode="series")
    with pytest.raises(ValueError, match="params0"):
        rc.run([_data(1.0, params0={"s_bs": 1.0}), _data(1.5)], [1.0, 1.5], mode="series")
    with pytest.raises(TypeError, match="SeriesSettings"):
        rc.run(ds, [1.0, 1.5], mode="series", series_settings=dict(filter=True))
    for kw in (dict(series_settings=S.SeriesSettings()), dict(callback=print), dict(slice_hook=print)):
        with pytest.raises(ValueError, match="only with mode='series'"):
            rc.run(ds[0], 1.0, mode="slice", **kw)
    with pytest.raises(ValueError, match="mode must be one of"):
        rc.run(ds, [1.0, 1.5], mode="slices")
    assert "slices" not in cap
    assert R.KINETIC_MODES == ("slice", "series")


class _StateFM:
    '''A forward model whose "state" is a number: snapshot copies it, restore sets it'''
    def __init__(self):
        self.state = 1.0
        self.probe_correction = np.array([0.5, -0.5])

    def snapshot(self):
        return ("snap", self.state)

    def restore(self, snap):
        self.state = snap[1]


def test_slice_hook_sees_the_slice_and_leaves_the_solver_as_found(monkeypatch):
    '''_call_slice_hook: the hook gets (index, record, result, slice); whatever it does to the solver's state and
    probe correction is undone after it, also when it raises; its return value is the record's slice_output (none
    when it returns None); no hook: nothing is called and the record is unchanged.'''
    released = []
    monkeypatch.setattr(S._rows, "release_all", lambda: released.append(1))
    fm = _StateFM()
    seen = []

    def hook(k, rec, res, sl):
        seen.append((k, rec, res, sl, fm.state))
        fm.state = 9.0
        fm.probe_correction[:] = 3.0
        return dict(written="fit.geqdsk")

    rec, res, sl = dict(time=1.0), object(), object()
    S._call_slice_hook(hook, fm, 3, rec, res, sl)
    assert seen == [(3, rec, res, sl, 1.0)] and released == [1]
    assert fm.state == 1.0 and np.array_equal(fm.probe_correction, [0.5, -0.5])
    assert rec["slice_output"] == dict(written="fit.geqdsk")
    rec2 = dict(time=2.0)
    S._call_slice_hook(lambda *a: None, fm, 0, rec2, res, sl)
    assert rec2 == dict(time=2.0)

    def bad(*a):
        fm.state = -1.0
        raise RuntimeError("hook failed")

    with pytest.raises(RuntimeError, match="hook failed"):
        S._call_slice_hook(bad, fm, 1, dict(), res, sl)
    assert fm.state == 1.0
    S._call_slice_hook(None, fm, 1, rec2, res, sl)
    assert rec2 == dict(time=2.0) and released == [1, 1, 1]
