#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Robustness of the speed settings (``OpenFUSIONToolkit.TokaMaker.kinetic.speed``) without the solver: the mesh caches
keyed on the mesh itself and the memo's cached values (a mutated hit, a time-dependent Ip boundary on a static
geometry, a solver copy with other inputs).
"""
import copy

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import diagnostics as D
from OpenFUSIONToolkit.TokaMaker.kinetic import speed as SP


# ---------------------------------------------------------------------------------------------------- mesh caches
class _Mesh:
    def __init__(self, xy, tri):
        self.r = np.column_stack((xy, np.zeros(len(xy))))
        self.lc = tri
        self.lim_contour = None


def _mirror_meshes():
    """Two different meshes with equal coordinate sums, equal x-weighted sums and equal shapes: a grid symmetric in z
    with a notch cut from its upper half, and its mirror image."""
    xs, zs = np.arange(0, 9), np.arange(-4, 5)
    X, Z = np.meshgrid(xs, zs, indexing="ij")
    xy = np.column_stack((X.ravel(), Z.ravel())).astype(float)
    tri = []
    for i in range(xs.size - 1):
        for j in range(zs.size - 1):
            if 3 <= i <= 4 and zs[j] >= 1:
                continue
            a, b, c, d = i * zs.size + j, (i + 1) * zs.size + j, (i + 1) * zs.size + j + 1, i * zs.size + j + 1
            tri += [(a, b, c), (a, c, d)]
    tri = np.array(tri, dtype=np.int64)
    xy2 = xy.copy()
    xy2[:, 1] *= -1.0
    return _Mesh(xy, tri), _Mesh(xy2, tri), xy2, tri


@pytest.mark.parametrize("index", [False, True])
def test_mesh_caches_tell_two_meshes_with_equal_sums_apart(index, monkeypatch):
    m1, m2, xy2, tri = _mirror_meshes()
    pA = np.array([[1.5, 0.5], [6.5, -2.5]])
    pB = np.array([[4.0, 2.0], [4.0, -2.0]])                    # in the notch of m1 / in the notch of m2
    ref = D._on_mesh_compute_scan(xy2, tri, pB)
    assert ref.tolist() == [True, False]
    monkeypatch.setitem(D.MESH_INDEX, "on", index)
    for first in (pA, pB):                                      # the index cache (pA), the point-set cache (pB)
        D._ON_MESH_CACHE.clear()
        D._MESH_INDEX.clear()
        D.on_mesh(m1, first)
        assert D.on_mesh(m2, pB).tolist() == ref.tolist()
    D._ON_MESH_CACHE.clear()
    D._MESH_INDEX.clear()


# ---------------------------------------------------------------------------------------------------- the memo
def test_profile_memo_hit_is_a_fresh_array():
    from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DF
    rho = np.linspace(0.0, 1.0, 11)
    vals = np.exp(-3 * rho) + 0.1
    f = DF.as_profile_function((rho, vals), log=True)
    pts = np.linspace(0.05, 0.95, 37)
    off = f(0.007, pts)
    with SP.speed_scope(SP.SpeedSettings(memo=True)):
        f(0.007, pts)                                           # stored
        hit = f(0.007, pts)                                     # a hit
        hit[:] = -1.0                                           # a caller's change of a hit must not reach the memo
        again = f(0.007, pts)
    assert np.array_equal(again, off)
    assert not np.shares_memory(hit, again)


def _static_solver():
    """A static geometry with a time-dependent Ip boundary (a time table): the geometry object is the same at every
    time, so only the time tells the coefficients of two times apart."""
    from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DF
    from OpenFUSIONToolkit.TokaMaker.kinetic.geometry import FluxSurfaceGeometry
    g = FluxSurfaceGeometry.cylinder(0.6, 1.7, 2.0, n=41)
    rho = g.rho
    sig = 3e7 * (1.0 - 0.95 * rho ** 2) ** 3 + 1e5
    jni = 2e5 * rho * np.exp(-4 * (rho - 0.7) ** 2)
    return DF.CurrentDiffusion(g, (rho, sig), DF.IpBoundary(((0.0, 0.02), (1.5e6, 1.62e6))), j_ni=(rho, jni)), rho


def _coeff_values(sol, rf, times):
    out = []
    for t in times:
        c = sol.coefficients(t, rf)
        out += [c.jni_c.copy(), c.s_c.copy(), c.m_c.copy(), c.k_f.copy(), np.array([float(c.bc_value)])]
    return out


def test_memo_on_a_static_geometry_keeps_time_dependent_inputs_apart():
    from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DF
    times = [0.0, 0.007, 0.013, 0.02, 0.007, 0.0]
    sol, _ = _static_solver()
    rf = DF.CurrentState.uniform_faces(24)
    off = _coeff_values(sol, rf, times)
    end_off = [sol.steady_state(rf, t=t) for t in times]
    sol_on, _ = _static_solver()
    with SP.speed_scope(SP.SpeedSettings(memo=True)):
        on = _coeff_values(sol_on, rf, times)
        end_on = [sol_on.steady_state(rf, t=t) for t in times]
        end_on2 = [sol_on.steady_state(rf, t=t) for t in times]        # the second pass hits
    assert not np.array_equal(off[4], off[9])                   # the Ip boundary does depend on time
    assert len(off) == len(on) and all(np.array_equal(a, b) for a, b in zip(off, on))
    for end in (end_on, end_on2):
        for a, b in zip(end_off, end):
            assert np.array_equal(a.psi, b.psi) and a.psi_boundary == b.psi_boundary


def test_memo_on_a_solver_copy_with_other_inputs_uses_those_inputs():
    from OpenFUSIONToolkit.TokaMaker.kinetic import diffusion as DF
    sol, rho = _static_solver()
    rf = DF.CurrentState.uniform_faces(24)
    other_jni = DF.as_profile_function((rho, 1e5 * rho))
    other_bnd = DF.IpBoundary(((0.0, 0.02), (1.1e6, 1.2e6)))

    def copies(s):
        a = copy.copy(s)                                        # a copy shares the solver's caches
        a.jni_fn = other_jni
        b = copy.copy(s)
        b.boundary = other_bnd
        return a, b

    ref_a, ref_b = copies(sol)
    ref = (_coeff_values(ref_a, rf, [0.007]), _coeff_values(ref_b, rf, [0.007]))
    sol_on, _ = _static_solver()
    with SP.speed_scope(SP.SpeedSettings(memo=True)):
        base = _coeff_values(sol_on, rf, [0.007])               # stored for the original inputs
        a, b = copies(sol_on)
        got = (_coeff_values(a, rf, [0.007]), _coeff_values(b, rf, [0.007]))
    assert not np.array_equal(base[0], ref[0][0])               # the copy's <J_NI.B> differs from the original's
    assert not np.array_equal(base[4], ref[1][4])               # the copy's Ip boundary value differs too
    for r, g in zip(ref, got):
        assert len(r) == len(g) and all(np.array_equal(x, y) for x, y in zip(r, g))
