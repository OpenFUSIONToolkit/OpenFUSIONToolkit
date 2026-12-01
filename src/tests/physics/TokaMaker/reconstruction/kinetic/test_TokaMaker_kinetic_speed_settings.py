#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""The speed settings (``OpenFUSIONToolkit.TokaMaker.kinetic.speed``): validation and the process switches of a scope,
without the solver.
"""
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import speed as SP


def test_wrong_type_is_refused():
    with pytest.raises(TypeError):
        SP.check_speed(dict(memo=True), SimpleNamespace(settings=SimpleNamespace(nthreads=1)))


def test_options_validation():
    fm = SimpleNamespace(settings=SimpleNamespace(nthreads=2))
    sp = SP.SpeedSettings(memo=True)
    assert sp.active
    assert SP.check_speed(sp, fm) is sp
    assert SP.check_speed(SP.SpeedSettings.all_off(), fm) is None
    with pytest.raises(ValueError):
        SP.SpeedSettings(memo=1)


def test_scope_sets_and_restores_the_process_options():
    from OpenFUSIONToolkit.TokaMaker.kinetic import diagnostics as D
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DF
    before = (DF._SPEED_MEMO["on"], D.MESH_INDEX["on"], FW.SPEED_OPTIONS["reuse_stats"])
    assert before == (False, False, False)
    with SP.speed_scope(SP.SpeedSettings()):
        assert (DF._SPEED_MEMO["on"], D.MESH_INDEX["on"], FW.SPEED_OPTIONS["reuse_stats"]) == (True, True, True)
        with SP.speed_scope(SP.SpeedSettings(memo=True, mesh_index=False)):
            assert (DF._SPEED_MEMO["on"], D.MESH_INDEX["on"]) == (True, False)
        assert D.MESH_INDEX["on"]
    with pytest.raises(RuntimeError):
        with SP.speed_scope(SP.SpeedSettings(memo=True)):
            raise RuntimeError("leaves the scope")
    assert (DF._SPEED_MEMO["on"], D.MESH_INDEX["on"], FW.SPEED_OPTIONS["reuse_stats"]) == before


def test_profile_memo_returns_the_same_values_and_fresh_arrays():
    from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DF
    rho = np.linspace(0.0, 1.0, 11)
    vals = np.exp(-3 * rho) + 0.1
    f = DF.as_profile_function((rho, vals), log=True)
    pts = np.linspace(0.05, 0.95, 37)
    times = [0.0, 0.007, 0.013, 0.02]
    off = [f(t, pts) for t in times]
    with SP.speed_scope(SP.SpeedSettings(memo=True)):
        on1 = [f(t, pts) for t in times]
        on1[0][:] = -1.0                                 # a caller's change must not reach the stored value
        on2 = [f(t, pts) for t in times]
        with pytest.raises(ValueError):
            f(0.01, np.array([1.5]))                    # the range check still applies
    assert all(np.array_equal(a, b) for a, b in zip(off, on2))
    assert all(np.array_equal(a, b) for a, b in zip(off[1:], on1[1:]))
