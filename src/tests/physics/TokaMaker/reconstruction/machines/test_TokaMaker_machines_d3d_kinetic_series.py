#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d fit_kinetic_series -- the per-slice inputs of a time series assembled exactly as
# fit_kinetic_slice assembles them (setup_only, no solve), the Z_eff source of the series, the repeated-input
# (standing-still) form, the refusals, and what the series hands to the front end (a stand-in reconstruction, no
# solver).  Synthetic data only; any attempt to start a process fails the test.
import json
import dataclasses
import os
from types import SimpleNamespace

import numpy as np
import pytest

import test_TokaMaker_machines_d3d_kinetic_fit as kf
from test_TokaMaker_machines_d3d_kinetic_fit import device, fake_export, no_process  # noqa: F401 (fixtures)
from OpenFUSIONToolkit.machines import d3d
from OpenFUSIONToolkit.TokaMaker.kinetic import series as S
from OpenFUSIONToolkit.TokaMaker.kinetic.fit import FitSettings

TIMES = (2.50, 2.51)                       # two stored EFIT times of the synthetic discharge [s]


def _fetch(tmp_path, device):
    return kf.fetch(tmp_path, device, times=list(TIMES))[0]


def _same_inputs(a, b):
    '''Two kinetic_slice_data with the same inputs bit for bit (start on nodes, starting profiles, boundary, F0,
    kinetic profiles, sources, measurement values)'''
    rr, zz = np.meshgrid(np.linspace(1.3, 2.1, 9), np.linspace(-0.6, 0.6, 7))
    nodes = np.column_stack([rr.ravel(), zz.ravel()])
    assert kf._same_bits(a.start(nodes), b.start(nodes))
    for x, y in zip(a.initial_profiles, b.initial_profiles):
        assert kf._same_bits(x, y)
    assert kf._same_bits(a.boundary, b.boundary) and a.F0 == b.F0
    xs = np.linspace(0.0, 1.0, 41)
    ka, kb = a.kinetics.profiles_at(psi_n=xs), b.kinetics.profiles_at(psi_n=xs)
    assert set(ka) == set(kb) and all(kf._same_bits(ka[k], kb[k]) for k in ka)
    for f in ("psi_n", "p_fast", "jdotb_cd", "jtor_r0_cd"):
        assert kf._same_bits(getattr(a.sources, f), getattr(b.sources, f)), f
    ga, gb = a.measurements.groups, b.measurements.groups
    assert set(ga) == set(gb)
    for g in ga:
        for f in ("measured", "sigma", "valid"):
            assert kf._same_bits(getattr(ga[g], f), getattr(gb[g], f)), (g, f)


def test_series_inputs_are_the_single_slice_inputs(tmp_path, device):
    '''setup_only: every slice's inputs are those fit_kinetic_slice assembles at that time, bit for bit; one
    directory per slice t<ms> with the anchor g-file; the Z_eff source of the series is the source the checked rule
    chose on both slices (recorded with the per-slice table); the series record lists the times, the input times and
    the settings with that source; status "setup_only".'''
    path = _fetch(tmp_path, device)
    ins = kf.inputs(tmp_path)
    out = tmp_path / "series"
    fs = d3d.fit_kinetic_series(path, TIMES, out_dir=str(out), setup_only=True, **ins)
    assert fs.status == "setup_only" and fs.result is None and len(fs.slices) == 2
    assert fs.record["times_s"] == list(TIMES) and fs.record["input_times_s"] == list(TIMES)
    for k, (t, e) in enumerate(zip(TIMES, fs.slices)):
        ref = d3d.fit_kinetic_slice(path, t, setup_only=True, **ins)
        assert e["index"] == k and e["time_s"] == t and e["input_time_s"] == t
        assert e["dir"] == os.path.join(str(out), f"t{int(round(t * 1e3)):05d}")
        assert os.path.isfile(os.path.join(e["dir"], "efit.geqdsk"))
        assert e["setup"].status == "setup_only"
        _same_inputs(e["setup"].inputs["slice_data"], ref.inputs["slice_data"])
        assert e["setup"].inputs["machine"] == ref.inputs["machine"]
    zc = fs.record["zeff_series_choice"]
    srcs = [e["setup"].inputs["kinetics"].record["zeff_rule"]["decision"]["source"] for e in fs.slices]
    assert len(set(srcs)) == 1 and zc["source"] == srcs[0] and zc["rule"] == d3d.kinetic_fit.ZEFF_SERIES_RULE
    assert zc["per_slice"] == {f"{t:.6g}": srcs[0] for t in TIMES}
    assert fs.record["series_settings"]["zeff_series_source"] == srcs[0]
    rec = json.load(open(fs.paths["series_record"]))
    assert rec["status"] == "setup_only" and rec["times_s"] == list(TIMES)


def test_repeated_inputs_at_several_series_times(tmp_path, device, monkeypatch):
    '''input_times: the inputs of one stored time at several series times (a series that should stand still): every
    slice takes the inputs of that time; the slice handed to the front end carries the series time as its measurement
    time (the measurements otherwise the same objects' values), both times are recorded per slice.'''
    path = _fetch(tmp_path, device)
    ins = kf.inputs(tmp_path)
    cap = _fake_series(monkeypatch)
    times = (2.50, 2.52, 2.54)
    fs = d3d.fit_kinetic_series(path, times, input_times=(2.50,) * 3, out_dir=str(tmp_path / "s"), label="L", **ins)
    assert [(e["time_s"], e["input_time_s"]) for e in fs.slices] == [(t, 2.50) for t in times]
    data = cap["data"]
    assert [d.time for d in data] == list(times) and cap["times"] == list(times)
    for d in data:
        _same_inputs(d, data[0])
        assert d.measurements.time_window == data[0].measurements.time_window
    ref = d3d.fit_kinetic_slice(path, 2.50, setup_only=True, **ins).inputs["slice_data"]
    _same_inputs(data[0], ref)


class _FakeSeriesRecon:
    '''kinetic_reconstruction stand-in: records how it is made and what run() is handed'''
    cap = {}

    def __init__(self, env, mesh, machine, forward_settings=None, fit_settings=None, model_settings=None, speed=None):
        self.cap.update(env=env, mesh=mesh, machine=machine, forward_settings=forward_settings,
                        fit_settings=fit_settings, model_settings=model_settings)
        self.fit_settings = fit_settings
        self.model_settings = model_settings
        self.forward_settings = forward_settings

    def run(self, data, times, *, mode, label="fit", series_settings=None, callback=None, slice_hook=None):
        self.cap.update(data=data, times=list(times), mode=mode, label=label, settings=series_settings,
                        callback=callback, slice_hook=slice_hook)
        return SimpleNamespace(status="completed", record=dict(status="completed", slices=[]))


def _fake_series(monkeypatch):
    import OpenFUSIONToolkit
    from OpenFUSIONToolkit.TokaMaker import reconstruction
    _FakeSeriesRecon.cap = {}
    real = reconstruction.kinetic_reconstruction

    def make(env, mesh, machine, **kw):     # the set-up's own reconstructions (env None) stay real
        if env is None:
            return real(env, mesh, machine, **kw)
        return _FakeSeriesRecon(env, mesh, machine, **kw)

    monkeypatch.setattr(reconstruction, "kinetic_reconstruction", make)
    monkeypatch.setattr(OpenFUSIONToolkit, "OFT_env", lambda nthreads=1: SimpleNamespace(nthreads=nthreads))
    monkeypatch.setattr(d3d.kinetic_fit, "_OFT_ENV", None)
    monkeypatch.setenv("GFORTRAN_UNBUFFERED_PRECONNECTED", "y")
    return _FakeSeriesRecon.cap


def test_series_run_hands_the_slices_to_the_front_end(tmp_path, device, monkeypatch):
    '''Without setup_only: one OFT environment (nthreads of the settings), one reconstruction on the fit mesh with
    the first slice's machine, forward settings, fit settings and model settings; run(mode="series") with the slices'
    inputs in time order, the series settings (default SeriesSettings with the first-slice fit's settings, the Z_eff
    source filled in), the callback and a slice hook; label "<label>@<ms first>-<ms last>"; the series record holds
    the front end's record.'''
    path = _fetch(tmp_path, device)
    ins = kf.inputs(tmp_path)
    cap = _fake_series(monkeypatch)
    cb = object()
    fs = d3d.fit_kinetic_series(path, TIMES, out_dir=str(tmp_path / "s"), label="L", callback=cb, **ins)
    assert fs.status == "completed" and fs.record["series"] == dict(status="completed", slices=[])
    assert cap["env"].nthreads == 1 and cap["mesh"] == str(ins["mesh"]) and cap["mode"] == "series"
    assert cap["label"] == "L@2500-2510" and cap["times"] == list(TIMES) and cap["callback"] is cb
    assert callable(cap["slice_hook"])
    st = cap["settings"]
    assert isinstance(st, S.SeriesSettings) and st.filter          # the series default: a filter fit at every slice
    assert st.zeff_series_source == fs.record["zeff_series_choice"]["source"] is not None
    first = fs.slices[0]["setup"].inputs
    # the first-slice fit: the single-slice defaults with the first slice's measured d|Ip|/dt (the ramp-up rule)
    m0 = first["reconstruction"].fit_settings.ramp_measure
    assert m0 is not None and st.initial_fit == dataclasses.replace(FitSettings(), ramp_measure=m0)
    assert cap["machine"] == first["machine"]
    assert cap["forward_settings"].as_dict() == first["forward_settings"].as_dict()
    assert cap["model_settings"].as_dict() == first["reconstruction"].model_settings.as_dict()
    for d, e in zip(cap["data"], fs.slices):
        _same_inputs(d, e["setup"].inputs["slice_data"])
    given = S.SeriesSettings(filter=True, zeff_series_source="impurity_density")
    fs2 = d3d.fit_kinetic_series(path, TIMES, out_dir=str(tmp_path / "s2"), label="L", series_settings=given, **ins)
    # the given settings, with the first slice's measured d|Ip|/dt handed to the first-slice fit (the ramp-up rule)
    assert cap["settings"] == dataclasses.replace(given, initial_fit=dataclasses.replace(given.initial_fit,
                                                                                         ramp_measure=m0))
    assert given.initial_fit.ramp_measure is None and fs2.record["zeff_series_choice"]["rule"] == "given in series_settings"


def test_series_refusals(tmp_path, device, monkeypatch):
    '''Refused before any slice is assembled: fewer than two times, times not increasing, input_times of another
    length, an unknown write_gfile, series settings of another type, a run without the unbuffered solver output.  A
    slice whose inputs are refused (a time outside the stored IDA-lite coverage) refuses the series with that slice's
    reason (status "refused_inputs", nothing solved).  Slices whose checked Z_eff rule chose different sources refuse
    the series with the per-slice table.  A slice directory that already holds g-files is refused.'''
    path = _fetch(tmp_path, device)
    ins = kf.inputs(tmp_path)
    for kw, msg in ((dict(times=(2.50,)), "two or more"), (dict(times=(2.51, 2.50)), "strictly increasing"),
                    (dict(times=TIMES, input_times=(2.50,)), "input_times"),
                    (dict(times=TIMES, write_gfile="never"), "write_gfile"),
                    (dict(times=TIMES, series_settings=dict(filter=True)), "SeriesSettings")):
        t = kw.pop("times")
        with pytest.raises(d3d.KineticOverrideRefused, match=msg):
            d3d.fit_kinetic_series(path, t, setup_only=True, **kw, **ins)
    monkeypatch.delenv("GFORTRAN_UNBUFFERED_PRECONNECTED", raising=False)
    with pytest.raises(d3d.SolverOutputBuffered):
        d3d.fit_kinetic_series(path, TIMES, **ins)
    fs = d3d.fit_kinetic_series(path, TIMES, input_times=(2.50, 2.60), setup_only=True,
                                out_dir=str(tmp_path / "r"), **ins)
    assert fs.status == "refused_inputs" and fs.result is None
    bad = [e for e in fs.record["refusal"]["slices"]]
    assert [e["index"] for e in bad] == [1] and bad[0]["status"] == "refused_inputs" and bad[0]["refusal"]["message"]
    s0 = S.SeriesSettings()
    kins = [SimpleNamespace(record=dict(zeff_rule=dict(decision=dict(source=src))))
            for src in ("impurity_density", "line_integrated")]
    with pytest.raises(d3d.KineticFitRefused, match="different sources"):
        d3d.kinetic_fit._zeff_series_choice(kins, s0, TIMES)
    same = [SimpleNamespace(record=dict(zeff_rule=dict(decision=dict(source="line_integrated"))))] * 2
    s1, r1 = d3d.kinetic_fit._zeff_series_choice(same, s0, TIMES)
    assert s1.zeff_series_source == "line_integrated" and s0.zeff_series_source is None
    assert r1["per_slice"] == {"2.5": "line_integrated", "2.51": "line_integrated"}
    s2, r2 = d3d.kinetic_fit._zeff_series_choice([SimpleNamespace(record={})] * 2, s0, TIMES)
    assert s2 is s0 and r2["source"] is None
    os.makedirs(tmp_path / "g" / "t02500")
    open(tmp_path / "g" / "t02500" / "fit.geqdsk", "w").close()
    with pytest.raises(d3d.KineticOverrideRefused, match="already holds g-files"):
        d3d.fit_kinetic_series(path, TIMES, setup_only=True, out_dir=str(tmp_path / "g"), **ins)


def test_series_refuses_fit_settings_with_series_settings_and_records_the_initial_fit(tmp_path, device, monkeypatch):
    '''fit_settings given together with series_settings is refused before any slice is assembled (the first-slice
    fit's settings are series_settings.initial_fit).  With series_settings given, the reconstruction and the record
    state series_settings.initial_fit (with the first slice's measured d|Ip|/dt), the settings the first-slice fit
    uses.'''
    path = _fetch(tmp_path, device)
    ins = kf.inputs(tmp_path)
    cap = _fake_series(monkeypatch)
    given = S.SeriesSettings(zeff_series_source="impurity_density", initial_fit=FitSettings(anchor_follow=False))
    with pytest.raises(d3d.KineticOverrideRefused, match="fit_settings and series_settings.*initial_fit"):
        d3d.fit_kinetic_series(path, TIMES, out_dir=str(tmp_path / "a"), label="L", series_settings=given,
                               fit_settings=FitSettings(ramp_rule="off"), **ins)
    assert not os.path.exists(tmp_path / "a") and cap == {}
    fs = d3d.fit_kinetic_series(path, TIMES, out_dir=str(tmp_path / "b"), label="L", series_settings=given, **ins)
    st = cap["settings"]
    assert st.initial_fit.anchor_follow is False and st.initial_fit.ramp_rule == "auto"
    assert st.initial_fit.ramp_measure is not None
    assert cap["fit_settings"] == st.initial_fit
    assert fs.record["settings_in"]["fit"] == st.initial_fit.as_dict()


def test_series_slice_export_records_the_rescore_as_not_made(tmp_path, fake_export, monkeypatch):
    '''A series slice's export (fake export solver) does not make the record-only re-score on the slice's stand-in
    result (which has no fit groups or chi^2 of its own): record["export"]["rescore"] states why, with no error.'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_slice_result
    KF = d3d.kinetic_fit
    mesh = kf.mesh_file(tmp_path / "mesh.h5")
    K = dict(KF.resolve_settings({})[0], write_pfile=False)
    gs = SimpleNamespace(trace_surf=lambda psi: np.zeros((4, 2)), get_stats=lambda li_normalization=None: {})
    fm = SimpleNamespace(snapshot=lambda: {}, rows_record=dict(orientation={}), F0=1.0, gs=gs,
                         settings=SimpleNamespace(vsc={}, lcfs_cut_cells=False, solver_maxits=40))
    recon = SimpleNamespace(forward_model=fm, gs=gs)
    monkeypatch.setattr(KF, "q_profile_record", lambda *a, **k: {})
    xrecs, real = [], KF._export

    def spy(*a, **k):
        xrecs.append(a[6])
        return real(*a, **k)
    monkeypatch.setattr(KF, "_export", spy)
    o = dict(dir=None, time_s=2.5, input_time_s=2.5, setup=SimpleNamespace(record=dict(export={})))
    out = KF._series_slice_outputs(1, dict(status="consistent"), SimpleNamespace(converged=True, solve=object()),
                                   recon, None, o, {}, K, dict(export_mesh=mesh, mesh=mesh), "converged", False,
                                   lambda g: {}, kinetic_slice_result)
    assert out["export"] == "converged" and len(xrecs) == 1
    r = xrecs[0]["rescore"]
    assert "error" not in r and r["on"] is False
    assert r == dict(on=False, note=KF.SERIES_EXPORT_RESCORE_NOTE)


def test_series_exports_on_one_export_solver_put_back_as_set_up(tmp_path, fake_export, monkeypatch):
    '''The slices of a series export on ONE export solver (set up at the first export; held by the series): every
    later export first puts back the solver's equilibrium as set up, so it starts as a newly set-up solver would; the
    set-up record says which.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_slice_result
    KF = d3d.kinetic_fit
    mesh = kf.mesh_file(tmp_path / "mesh.h5")
    K = dict(KF.resolve_settings({})[0], write_pfile=False)
    log = []

    class GS:
        r = np.zeros((5, 3))
        tag = "export"

        def copy_eq(self):
            log.append("copy_eq")
            return "eq as set up"

        def replace_eq(self, eq):
            log.append(("replace_eq", eq))

    def setup(env, mesh_, order, F0, vsc, cut, maxits):
        log.append(("setup", F0))
        return GS(), dict(order=int(order), n_nodes=5)

    monkeypatch.setattr(X, "setup_export_solver", setup)
    gs = SimpleNamespace(trace_surf=lambda psi: np.zeros((4, 2)), get_stats=lambda li_normalization=None: {})
    monkeypatch.setattr(KF, "q_profile_record", lambda *a, **k: {})
    held, xrecs, real = {}, [], KF._export

    def spy(*a, **k):
        xrecs.append(a[6])
        return real(*a, **k)
    monkeypatch.setattr(KF, "_export", spy)
    for k, F0 in enumerate((1.0, 1.01, 1.02)):
        fm = SimpleNamespace(snapshot=lambda: {}, rows_record=dict(orientation={}), F0=F0, gs=gs,
                             settings=SimpleNamespace(vsc={}, lcfs_cut_cells=False, solver_maxits=40))
        o = dict(dir=None, time_s=2.5 + k, input_time_s=2.5 + k, setup=SimpleNamespace(record=dict(export={})))
        out = KF._series_slice_outputs(k, dict(status="consistent"), SimpleNamespace(converged=True, solve=object()),
                                       SimpleNamespace(forward_model=fm, gs=gs), None, o, {}, K,
                                       dict(export_mesh=mesh, mesh=mesh), "converged", False, lambda g: {},
                                       kinetic_slice_result, export_solver=held)
        assert out["export"] == "converged"
    assert log == [("setup", 1.0), "copy_eq", ("replace_eq", "eq as set up"), ("replace_eq", "eq as set up")]
    ss = [x["solver_setup"]["series_solver"] for x in xrecs]
    assert [x["built_at_this_export"] for x in ss] == [True, False, False]
    assert [x["export_number"] for x in ss] == [1, 2, 3] and ss[0]["rule"] == X.HELD_EXPORT_SOLVER_RULE
    assert all({k: v for k, v in x["solver_setup"].items() if k != "series_solver"} == dict(order=3, n_nodes=5)
               for x in xrecs)


def test_series_slice_record_states_the_settings_of_the_fit_made_at_the_slice(tmp_path):
    '''A series slice's record.json states in settings_in the settings of the fit made at that slice (the first-slice
    fit's, a filter fit's, as the slice's series record states them) with what that fit is, and none at a slice with
    no fit -- not the single-slice set-up's settings for all.'''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_slice_result
    KF = d3d.kinetic_fit
    K = dict(KF.resolve_settings({})[0], write_pfile=False)
    gs = SimpleNamespace(trace_surf=lambda psi: np.zeros((4, 2)), get_stats=lambda li_normalization=None: {})
    fm = SimpleNamespace(snapshot=lambda: {}, rows_record=dict(orientation={}), F0=1.0, gs=gs)
    recon = SimpleNamespace(forward_model=fm, gs=gs)
    setup = dict(export={}, settings_in=dict(forward=dict(f=1), fit=FitSettings().as_dict(), model=dict(m=1)))
    first, filt = dict(FitSettings(max_iter=7).as_dict()), dict(FitSettings(max_iter=5).as_dict(), ramp_rule="off")
    cases = ((0, dict(status="consistent", fit=dict(settings=first)), first, "first-slice fit"),
             (1, dict(status="consistent", filter=dict(settings=filt, absorbed=True)), filt, "filter fit"),
             (2, dict(status="consistent", filter=None), None, "no fit"))
    for k, srec, want, role in cases:
        d = tmp_path / f"t{k}"
        d.mkdir()
        o = dict(dir=str(d), time_s=2.5 + k, input_time_s=2.5 + k, setup=SimpleNamespace(record=setup))
        KF._series_slice_outputs(k, srec, SimpleNamespace(converged=False, solve=None), recon, None, o, {}, K,
                                 dict(export_mesh=None, mesh=None), "converged", True, lambda g: {},
                                 kinetic_slice_result)
        rec = json.load(open(d / "record.json"))
        assert rec["settings_in"]["fit"] == KF.jsonable(want) and rec["settings_in"]["fit_role"].startswith(role)
        assert rec["settings_in"]["forward"] == dict(f=1) and rec["settings_in"]["model"] == dict(m=1)
    assert setup["settings_in"]["fit"] == FitSettings().as_dict()        # the set-up's record is left as it was


def test_series_refused_at_the_first_slice_writes_the_series_record_then_raises(tmp_path, device, monkeypatch):
    '''The first slice's "held" refusal (raised by the series after the first-slice fit, carrying the series record up
    to it) is written to series_record.json -- status, the refusal text, the series record with the first-slice fit's
    own record, and the first slice's files that exist with their sha256 -- and then raised unchanged.  A
    NotImplementedError without a series record is raised with nothing written.'''
    path = _fetch(tmp_path, device)
    ins = kf.inputs(tmp_path)
    _fake_series(monkeypatch)
    msg = "first slice L@2500: the ramp-up rule chose 'held' (s_meas 1.2/s): " + S.RAMP_FIRST_SLICE_REFUSAL
    part = dict(status=S.REFUSED_FIRST_SLICE_RAMP_HELD, reason=msg,
                slices=[dict(status=S.REFUSED_FIRST_SLICE_RAMP_HELD, fit=dict(status="converged", n_solves=5))])

    def refuse(self, *a, **k):
        err = NotImplementedError(msg)
        err.series_record = part
        raise err
    monkeypatch.setattr(_FakeSeriesRecon, "run", refuse)
    out = tmp_path / "s"
    with pytest.raises(NotImplementedError) as e:
        d3d.fit_kinetic_series(path, TIMES, out_dir=str(out), label="L", **ins)
    assert str(e.value) == msg and e.value.series_record is part
    rec = json.load(open(out / "series_record.json"))
    assert rec["status"] == S.REFUSED_FIRST_SLICE_RAMP_HELD
    assert rec["refusal"] == dict(message=msg, exception="NotImplementedError", slice=0)
    assert rec["series"] == part and rec["settings_in"]["fit"]["ramp_rule"] == "auto"
    files = rec["slices"][0]["files"]
    d0 = out / "t02500"
    assert "efit.geqdsk" in files and set(files) == {f.name for f in d0.iterdir() if f.is_file()}
    assert files["efit.geqdsk"] == d3d.kinetic_fit._sha256(d0 / "efit.geqdsk")
    assert [e_["time_s"] for e_ in rec["slices"]] == list(TIMES)

    def other(self, *a, **k):
        raise NotImplementedError("another refusal")
    monkeypatch.setattr(_FakeSeriesRecon, "run", other)
    with pytest.raises(NotImplementedError, match="another refusal"):
        d3d.fit_kinetic_series(path, TIMES, out_dir=str(tmp_path / "s2"), label="L", **ins)
    assert not (tmp_path / "s2" / "series_record.json").exists()
