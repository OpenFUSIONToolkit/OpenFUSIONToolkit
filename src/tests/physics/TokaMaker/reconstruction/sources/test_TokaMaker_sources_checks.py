#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, input checks (synthetic inputs only; pure Python):
# * IMAS window means: a slice of the window without the quantity is refused, not averaged in as zero;
# * the Ip sign is read at the requested time (or refused), never from an arbitrary time slice;
# * frame conversions refuse rho outside the geometry's grid (no silent extrapolation);
# * the numpy-version helper picks numpy's own trapezoid integrator under either name.
import copy
import dataclasses
import types

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import FluxSurfaceGeometry
from OpenFUSIONToolkit.TokaMaker.sources import (AmbiguousConventionError, NonInductiveSources, Provenance,
                                                 from_imas, to_imas)
from OpenFUSIONToolkit.TokaMaker.sources import conventions as cv

_trapezoid = getattr(np, "trapezoid", None) or np.trapz      # numpy 2 / numpy 1 name of the same integrator

RHO = np.linspace(0.0, 1.0, 41)


def _sources():
    prov = Provenance(provider="test", source_code="synthetic", source_version="0", inputs={}, conventions={},
                      settings={}, assumptions=["a"], limitations=["l"])
    return NonInductiveSources(rho=RHO, time=2.5, time_window=0.0, B0=1.8, R0=1.7,
                               jdotb={"nbi_a": 3e5 * np.exp(-(RHO / 0.3) ** 2)},
                               p_fast={"D": 1e4 * (1 - RHO ** 2)}, n_fast={"D": 2e18 * (1 - RHO ** 2)},
                               provenance=prov)


def test_window_mean_refuses_missing_slices():
    dd = to_imas(_sources(), ip_sign=1, bt_sign=1)
    src0 = dd["core_sources"]["source"][0]
    blk = dict(src0["profiles_1d"][0], time=2.6)
    del blk["j_parallel"]
    src0["profiles_1d"].append(blk)                 # a slice in the window without j_parallel
    with pytest.raises(ValueError, match="missing"):
        from_imas(dd, 2.55, RHO, fast_pressure_components="imas_one_third", time_window=0.2)


def test_ip_sign_read_at_the_requested_time():
    dd = to_imas(_sources(), ip_sign=1, bt_sign=1)
    d2 = copy.deepcopy(dd)
    del d2["core_profiles"]["global_quantities"]
    d2["equilibrium"] = {"time": [1.0, 2.5], "time_slice": [{"global_quantities": {"ip": -1e6}},
                                                            {"global_quantities": {"ip": 1e6}}]}
    r = from_imas(d2, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)
    assert "time_slice[1]" in str(r.provenance.inputs) or "time_slice[1]" in str(r.provenance.conventions)
    d3 = copy.deepcopy(d2)
    del d3["equilibrium"]["time"]
    with pytest.raises(AmbiguousConventionError):
        from_imas(d3, 2.5, RHO, fast_pressure_components="imas_one_third", max_time_offset=1e-6)


def test_frame_conversion_refuses_extrapolation():
    g = FluxSurfaceGeometry.circular(0.6, 1.7, 2.0, n=51)
    g = dataclasses.replace(g, avg_b2=g.fpol ** 2 * g.avg_inv_r2)
    cv.jphi_over_r_from_jdotb(np.ones(5), np.linspace(0, 1, 5), g)
    with pytest.raises(ValueError, match="outside the geometry"):
        cv.jphi_over_r_from_jdotb(np.ones(2), np.array([0.5, 1.05]), g)


def test_numpy_version_helper_picks_the_installed_integrator():
    '''numpy 2 names the integrator trapezoid, numpy 1 only trapz; both branches with stand-in modules'''
    def f1(*a, **k):
        return 1

    def f2(*a, **k):
        return 2
    assert cv._pick_trapezoid(types.SimpleNamespace(trapezoid=f2, trapz=f1)) is f2
    assert cv._pick_trapezoid(types.SimpleNamespace(trapz=f1)) is f1
    assert cv._trapezoid is (getattr(np, "trapezoid", None) or np.trapz)
    assert cv._trapezoid([1.0, 3.0], [0.0, 2.0]) == 4.0
