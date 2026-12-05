#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, geometry and starting current of a g-file (``kinetic.gfile_geometry``)
against the solver's own flux-surface quantities.

Case: the ITER reference equilibrium of the other TokaMaker tests (``tokamaker_testing`` mesh, inputs and solver
defaults, FE order 2; a regression case of the suite, not a physics result), written by TokaMaker's g-file writer
(129 x 129, COCOS 7, the writer's default boundary padding) and read back by ``gfile_geometry``.  Surfaces are
matched by their absolute flux (the file's ``SIMAG``/``SIBRY`` against the solver's axis and boundary flux), so the
writer's boundary padding does not enter.  Compared at psi_N = 0.1 ... 0.9 of the solver:

* ``dV/dpsi``, ``<R>``, ``<1/R>``: ``get_fsa``;
* the trapped fraction: ``1 - f_c`` of ``sauter_fc`` (same definition, independent implementation);
* the plasma current of the file's ``p'`` and ``FF'`` in the fit's frame on the helper's geometry,
  ``|Delta psi| int (p' + FF' <1/R^2> / mu0) dV/dpsi / (2 pi) dpsi_N``, against the solver's ``Ip``
  (checks the frame and units of :meth:`GfileGeometry.jphi`'s inputs);
* the plain ``<j_phi>`` against the reader's own direct Grad-Shafranov average
  (``GEQDSKEquilibrium.j_tor_averaged_direct``, an independent trace and field evaluation), in magnitude.

The differences are those of the g-file's resampling of the finite-element solution (and, for the reader's average,
of its finite-difference fields); the bounds and where they come from are stated at each assertion.
"""
import numpy as np
import pytest
from tokamaker_testing import mp_run, create_ITER_mesh, setup_ITER_gs, set_ITER_constraints, solve_ITER_eq
from OpenFUSIONToolkit import OFT_env

# numpy's trapezoid-rule integrator: numpy.trapezoid (numpy 2) or numpy.trapz (numpy 1), the same function
_trapezoid = getattr(np, "trapezoid", None) or np.trapz

MU0 = 4.0e-7 * np.pi
# Bounds: about 3 to 5 times the largest difference measured on this case (Linux, gfortran 13.3 build, 2 threads):
# dV/dpsi 9.8e-5, <R> 5.6e-6, <1/R> 5.6e-6 (relative); trapped fraction 5.3e-4 (absolute; a systematic offset of
# 3e-4 to 5e-4 at every surface, against 1.4e-5 for this helper's own convergence on the analytic case: the
# difference is mostly the solver's own quadrature); Ip -1.15e-3 (relative; the strip outside psi_N = 0.999);
# <j_phi> against the reader's average 3.2e-4 (relative, largest at psi_N 0.9, finite-difference fields there)
TOL = dict(vp=5e-4, avg_r=3e-5, avg_inv_r=3e-5, ft=2e-3, ip=3e-3, jphi=1e-3)
X_CMP = np.linspace(0.1, 0.9, 9)


def run_ITER_gfile_geometry(fe_order, mp_q):
    from scipy.interpolate import PchipInterpolator
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    from OpenFUSIONToolkit.TokaMaker.kinetic.gfile_geometry import gfile_geometry
    rec = None
    try:
        create_ITER_mesh()
        gs = setup_ITER_gs(OFT_env(nthreads=-1), fe_order)
        set_ITER_constraints(gs)
        solve_ITER_eq(gs)
        gs.save_eqdsk("ITER_gfile_geometry.geqdsk", nr=129, nz=129)
        eq = GEQDSKEquilibrium("ITER_gfile_geometry.geqdsk", cocos=7)
        g = gfile_geometry(eq)
        fsa = gs.get_fsa(psi=X_CMP)
        _, fc, _, _ = gs.sauter_fc(psi=X_CMP)
        ip_tm = gs.get_globals()[0]
        # the solver's surfaces in the file's psi_N, by absolute flux
        sig = float(np.sign(eq.psi_axis) * np.sign(fsa["psi_axis"]))
        psi_s = fsa["psi_axis"] + X_CMP * (fsa["psi_boundary"] - fsa["psi_axis"])
        xf = (sig * psi_s - eq.psi_axis) / (eq.psi_boundary - eq.psi_axis)
        xs = np.concatenate(([0.0], g.psi_n))
        vp_h = np.array([2.0 * np.pi * w.sum() for w in g.surface_w])
        at = lambda arr, ax: PchipInterpolator(xs, np.concatenate(([ax], arr)))(xf)  # noqa: E731
        G = g.geometry
        ft_h = np.interp(g.rho_of_psi_n(xf), G.rho, G.trapped_fraction)
        # plasma current from the file's p', FF' (fit frame) on the helper's geometry, over the traced surfaces
        grid = np.linspace(0.0, 1.0, len(eq.pprime))
        fr = -float(np.sign(eq.psi_boundary - eq.psi_axis))     # the fit's frame (COCOS 7: flux per radian)
        pp = fr * np.interp(g.psi_n, grid, eq.pprime)
        ffp = fr * np.interp(g.psi_n, grid, eq.ffprim)
        rho_g = np.interp(g.psi_n, np.asarray(G.meta["psi_n_samples"]), np.asarray(G.meta["rho_samples"]))
        inv_r2 = np.interp(rho_g, G.rho, G.avg_inv_r2)
        dpsi = abs(eq.psi_boundary - eq.psi_axis)
        ip_h = dpsi * float(_trapezoid(np.concatenate(([0.0], (pp + ffp * inv_r2 / MU0) * vp_h / (2 * np.pi))), xs))
        jt_reader = np.interp(xf, eq.psi_N_levels, np.abs(eq.j_tor_averaged_direct))
        rec = dict(xf=xf.tolist(), record=g.record,
                   vp=at(vp_h, 0.0).tolist(), vp_tm=np.abs(fsa["dV/dPsi"]).tolist(),
                   avg_r=at(g.avg_r, eq.R_mag).tolist(), avg_r_tm=fsa["<R>"].tolist(),
                   avg_inv_r=at(g.avg_inv_r, 1.0 / eq.R_mag).tolist(), avg_inv_r_tm=fsa["<1/R>"].tolist(),
                   ft=ft_h.tolist(), ft_tm=(1.0 - np.asarray(fc)).tolist(),
                   ip=ip_h, ip_last_surface_psi_n=float(g.psi_n[-1]), ip_tm=float(abs(ip_tm)), ip_file=float(eq.Ip),
                   jphi=g.jphi(xf).tolist(), jphi_reader=jt_reader.tolist())
    finally:
        mp_q.put(rec)


@pytest.fixture(scope="module")
def result():
    out = mp_run(run_ITER_gfile_geometry, (2,), timeout=300)
    assert out is not None
    return out


def _rel(a, b):
    return float(np.max(np.abs(np.asarray(a) / np.asarray(b) - 1.0)))


@pytest.mark.slow
def test_volume_derivative_and_radius_averages(result):
    r = result
    assert _rel(r["vp"], r["vp_tm"]) < TOL["vp"], r
    assert _rel(r["avg_r"], r["avg_r_tm"]) < TOL["avg_r"], r
    assert _rel(r["avg_inv_r"], r["avg_inv_r_tm"]) < TOL["avg_inv_r"], r


@pytest.mark.slow
def test_trapped_fraction(result):
    assert float(np.max(np.abs(np.asarray(result["ft"]) - result["ft_tm"]))) < TOL["ft"], result


@pytest.mark.slow
def test_plasma_current_of_the_file_profiles(result):
    # the traced surfaces end at psi_N = 1 - 1e-3: the current of the outermost strip is missing (about 1e-3 here)
    assert abs(result["ip"] / result["ip_tm"] - 1.0) < TOL["ip"], result


@pytest.mark.slow
def test_jphi_against_the_readers_own_average(result):
    assert _rel(np.abs(result["jphi"]), result["jphi_reader"]) < TOL["jphi"], result
    assert np.all(np.asarray(result["jphi"]) > 0)
