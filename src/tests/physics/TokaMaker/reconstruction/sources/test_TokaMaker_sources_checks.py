#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: sources module, input checks (synthetic inputs only; pure Python):
# * frame conversions refuse rho outside the geometry's grid (no silent extrapolation);
# * the numpy-version helper picks numpy's own trapezoid integrator under either name.
import dataclasses
import types

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import FluxSurfaceGeometry
from OpenFUSIONToolkit.TokaMaker.sources import conventions as cv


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
