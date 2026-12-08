#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: where the kinetic g-file ends (``kinetic.pressure.GFILE_LCFS_PAD``, ``GFILE_TRUNCATE_EQ``).

The kinetic writer (``kinetic.pressure.save_full_pressure_eqdsk``, ``kinetic.export.write_kinetic_geqdsk``, used by
``kinetic_slice_result.save_geqdsk`` and the DIII-D fit) passes ``truncate_eq=True`` and ``lcfs_pad=1e-4`` to
TokaMaker's ``save_eqdsk``: the file's ``SIBRY`` and boundary are the solver's surface psi_N = 1 - 1e-4 (with
``truncate_eq=False`` they are the separatrix itself).  Not slow: the defaults, the checks of the two settings, that they reach ``save_eqdsk``, the edge record
of a g-file text, and the DIII-D settings.  Slow (live solver, child interpreter): the public synthetic equilibrium of
``kinetic_fit_testing._build_equilibrium`` written with the defaults, with TokaMaker's own pair (0.01, True) and with
(1e-4, True); file-edge ratio, boundary on the separatrix, PRES at the edge, the old pair reproduced byte for byte,
the facility sign checks for both current directions, and the DIII-D fit's record q profile against the file's QPSI.
"""
import hashlib
import json
import os
import sys

import numpy as np
import pytest

import kinetic_fit_testing as B
from OpenFUSIONToolkit.TokaMaker.kinetic import pressure as P


# ------------------------------------------------------------------------------------------------ not slow
def test_defaults():
    assert P.GFILE_LCFS_PAD == 1e-4 and P.GFILE_TRUNCATE_EQ is True


class _Eq:
    def save_eqdsk(self, filename, **kw):
        self.kw = kw


def test_settings_reach_save_eqdsk_and_the_record():
    eq = _Eq()
    rec = P.save_full_pressure_eqdsk(eq, "unused.geqdsk", 500.0, nr=33, nz=35)
    assert eq.kw == dict(lcfs_pad=1e-4, truncate_eq=True, nr=33, nz=35, lcfs_pressure=500.0)
    assert (rec["lcfs_pad"], rec["truncate_eq"]) == (1e-4, True)
    rec = P.save_full_pressure_eqdsk(eq, "unused.geqdsk", 0.0, lcfs_pad=0.01, truncate_eq=True)
    assert eq.kw == dict(lcfs_pad=0.01, truncate_eq=True)
    assert (rec["lcfs_pad"], rec["truncate_eq"]) == (0.01, True)


@pytest.mark.parametrize("pad, trunc", [(-1e-4, False), (1.0, False), (float("nan"), False), (True, False),
                                        ("0.01", True), (1e-4, 0), (1e-4, None)])
def test_bad_settings_are_refused(pad, trunc):
    with pytest.raises(ValueError):
        P.save_full_pressure_eqdsk(_Eq(), "unused.geqdsk", 0.0, lcfs_pad=pad, truncate_eq=trunc)


def _header_text(simag, sibry):
    v = [1.0, 2.0, 1.7, 1.0, 0.0, 1.7, 0.0, simag, sibry, -2.0]
    line = lambda xs: "".join("{0:16.9e}".format(x) for x in xs)
    return "  TokaMaker test                                    0   5   5\n" + line(v[:5]) + "\n" + line(v[5:]) + "\n"


def test_edge_record_of_a_text():
    # TokaMaker's native file: psi decreasing outward (SIMAG > SIBRY); psi_bounds = (separatrix, axis)
    r = P.gfile_edge_record(_header_text(0.25, -0.5), (-0.5, 0.25), 1e-4, False)
    assert r["file_edge_ratio"] == 1.0 and (r["lcfs_pad"], r["truncate_eq"]) == (1e-4, False)
    r = P.gfile_edge_record(_header_text(0.25, -0.4925), (-0.5, 0.25), 0.01, True)
    assert r["file_edge_ratio"] == pytest.approx(0.99, rel=1e-15)
    assert P.gfile_header_fluxes(_header_text(0.25, -0.5)) == (0.25, -0.5)


def test_d3d_settings_and_refusals():
    from OpenFUSIONToolkit.machines import d3d
    from OpenFUSIONToolkit.machines.d3d import kinetic_fit as KF
    K, _ = KF.resolve_settings({})
    assert KF._output_edge(K) == dict(lcfs_pad=1e-4, truncate_eq=True)
    K, rec = KF.resolve_settings(dict(output_lcfs_pad=0.01, output_truncate_eq=True))
    assert KF._output_edge(K) == dict(lcfs_pad=0.01, truncate_eq=True) and rec["defaults_version"] == 13
    for bad in (dict(output_lcfs_pad=1.5), dict(output_truncate_eq="no")):
        K, _ = KF.resolve_settings(bad)
        with pytest.raises(d3d.KineticOverrideRefused):
            KF._output_edge(K)


# ------------------------------------------------------------------------------------------------ slow (live solver)
def _sha(path):
    with open(path, "rb") as fh:
        return hashlib.sha256(fh.read()).hexdigest()


def child(out):
    """Solve the public synthetic equilibrium and write it with each pair of settings."""
    from OpenFUSIONToolkit.TokaMaker.util import read_eqdsk
    from OpenFUSIONToolkit.TokaMaker.kinetic import export as X
    from OpenFUSIONToolkit.TokaMaker.kinetic.orientation import Orientation
    gs, _ = B._build_equilibrium()
    p_sep = 0.05 * float(gs.get_stats()["P_ax"])
    psin = X._psi_interpolator(gs)[0]
    res = dict(p_sep=p_sep, psi_bounds=[float(v) for v in gs.psi_bounds])
    cases = {"default": {}, "old": dict(lcfs_pad=0.01, truncate_eq=True), "notrunc_1e-4": dict(lcfs_pad=1e-4,
                                                                                            truncate_eq=False)}
    for name, kw in cases.items():
        f = f"{name}.geqdsk"
        rec = X.write_kinetic_geqdsk(gs, f, p_sep, None, convention="native", nr=65, nz=65, **kw)
        g = read_eqdsk(f)
        bnd = np.asarray(g["rzout"], float)
        res[name] = dict(edge=rec["edge"], sha=_sha(f), psimag=float(g["psimag"]), psibry=float(g["psibry"]),
                         pres_last=float(g["pres"][-1]), pres_first=float(g["pres"][0]),
                         q_last=[float(v) for v in g["qpsi"][-3:]],
                         finite=bool(all(np.all(np.isfinite(np.asarray(g[k], float)))
                                         for k in ("fpol", "pres", "ffprim", "pprime", "qpsi", "psirz"))),
                         boundary_psi_n=psin(bnd).tolist())
    # TokaMaker's own writer with the old pair and the same separatrix pressure: the reference bytes
    gs.save_eqdsk("ref_old.geqdsk", nr=65, nz=65, lcfs_pad=0.01, truncate_eq=True, lcfs_pressure=p_sep)
    res["ref_old_sha"] = _sha("ref_old.geqdsk")
    # facility convention, both current directions (the text conversion with its read-back sign checks)
    res["facility"] = {}
    sbt = float(np.sign(read_eqdsk("default.geqdsk")["bcentr"]))
    for sip in (1.0, -1.0):
        o = Orientation(sip, sbt).record()
        rec = X.write_kinetic_geqdsk(gs, f"fac_{int(sip):+d}.geqdsk", p_sep, o, convention="facility", nr=65, nz=65)
        g = read_eqdsk(f"fac_{int(sip):+d}.geqdsk")
        res["facility"][str(sip)] = dict(checks={k: v["pass"] for k, v in rec["facility"]["sign_checks"].items()},
                                         ratio=rec["edge"]["file_edge_ratio"], ip=float(g["ip"]),
                                         psimag=float(g["psimag"]), psibry=float(g["psibry"]))
    # the DIII-D fit's record["q_profile"] on the same state: on the default file's grid (65 points) and on the
    # default grid (257 points), timed against the earlier 49 traces on 0.02 .. 0.98
    import time
    from OpenFUSIONToolkit.machines.d3d import kinetic_fit as KF
    from OpenFUSIONToolkit.TokaMaker.kinetic.fit import q_axis_record
    qa = q_axis_record(gs)
    t0 = time.perf_counter()
    gs.get_q(psi=np.linspace(0.02, 0.98, 49))
    t49 = time.perf_counter() - t0
    t0 = time.perf_counter()
    q257 = KF.q_profile_record(gs, qa, 257, 1e-4)
    t257 = time.perf_counter() - t0
    q65 = KF.q_profile_record(gs, qa, 65, 1e-4)
    res["q_profile"] = dict(q0=float(qa["q0"]), t49_s=t49, t257_s=t257,
                            r65={k: (np.asarray(v).tolist() if k in ("psi_n", "q") else v) for k, v in q65.items()},
                            n257=q257["n"], n_failed257=q257["n_failed"], edge257=q257["edge_psi_n"],
                            file_qpsi=np.abs(np.asarray(read_eqdsk("default.geqdsk")["qpsi"], float)).tolist())
    with open(out, "w") as fh:
        json.dump(res, fh, indent=1)


@pytest.fixture(scope="module")
def live(tmp_path_factory):
    d = tmp_path_factory.mktemp("kinetic_gfile_edge")
    try:
        return B.run_child(__file__, d, timeout=1800)
    except RuntimeError as exc:
        pytest.fail(str(exc))


def _half_unit_9(v):
    '''Half a unit of the 9th significant digit of v (the g-file's 5e16.9 storage)'''
    return 0.0 if v == 0.0 else 0.5 * 10.0 ** (np.floor(np.log10(abs(v))) + 1 - 9)


def _ratio_bound(d, r):
    '''Bound on |file ratio - r| from the 9-digit storage of SIMAG and SIBRY (the solver's bounds are exact)'''
    a, s = d["psi_bounds"][1], d["psi_bounds"][0]
    return (_half_unit_9(a) + _half_unit_9(s + (1.0 - r) * (a - s))) / abs(s - a) + 4 * np.finfo(float).eps


@pytest.mark.slow
@pytest.mark.parametrize("name, ratio", [("default", 1.0 - 1e-4), ("old", 0.99), ("notrunc_1e-4", 1.0)])
def test_file_edge_ratio(live, name, ratio):
    e = live[name]["edge"]
    assert abs(e["file_edge_ratio"] - ratio) <= _ratio_bound(live, ratio), (e["file_edge_ratio"], ratio)
    assert live[name]["finite"]


@pytest.mark.slow
def test_default_ends_at_the_padded_surface_and_untruncated_on_the_separatrix(live):
    s, a = live["psi_bounds"][0], live["psi_bounds"][1]
    # default (truncate_eq True, pad 1e-4): SIBRY is the solver's flux on psi_N = 1 - 1e-4 (native file)
    d = live["default"]
    edge = s + 1e-4 * (a - s)
    assert abs(d["psibry"] - edge) <= _half_unit_9(edge) + 4 * np.finfo(float).eps * abs(edge)
    # every boundary point on that surface: closer than a hundredth of the pad
    bp = np.asarray(d["boundary_psi_n"], float)
    assert np.max(np.abs(bp - (1.0 - 1e-4))) < 1e-6, np.max(np.abs(bp - (1.0 - 1e-4)))
    # truncate_eq False at the same pad: SIBRY is the separatrix flux and the boundary lies on psi_N = 1
    n = live["notrunc_1e-4"]
    assert abs(n["psibry"] - s) <= _half_unit_9(s)
    bp = np.asarray(n["boundary_psi_n"], float)
    assert np.max(np.abs(bp - 1.0)) < 1e-6, np.max(np.abs(bp - 1.0))
    # the old pair's boundary is the 0.99 surface
    assert np.max(np.abs(np.asarray(live["old"]["boundary_psi_n"], float) - 0.99)) < 1e-6


@pytest.mark.slow
def test_edge_pressure(live):
    # the solver's pressure is zero at the separatrix: untruncated, the last PRES is p_sep to the file's precision;
    # truncated at 1 - 1e-4 it is p_sep plus the pressure of that surface: above p_sep and below the old file's
    p_sep = live["p_sep"]
    n = live["notrunc_1e-4"]
    assert abs(n["pres_last"] - p_sep) <= _half_unit_9(p_sep) + 1e-12 * n["pres_first"]
    assert p_sep <= live["default"]["pres_last"] < live["old"]["pres_last"]


@pytest.mark.slow
def test_old_pair_reproduces_tokamakers_file(live):
    assert live["old"]["sha"] == live["ref_old_sha"]
    assert live["default"]["sha"] != live["ref_old_sha"]


@pytest.mark.slow
def test_record_q_profile_matches_the_file(live):
    '''The DIII-D fit's record["q_profile"] (machines.d3d.kinetic_fit.q_profile_record) on the live state: every
    trace succeeds up to psi_N = 1 - 1e-4 on 65 and 257 points, the axis point is q_axis.q0, and the traced points
    are the written file's |QPSI| on the same psi_N grid (both from the solver's contour quadrature).'''
    d = live["q_profile"]
    r = d["r65"]
    x, q, qf = np.asarray(r["psi_n"]), np.asarray(r["q"]), np.asarray(d["file_qpsi"])
    assert r["n"] == x.size == qf.size == 65 and r["n_failed"] == 0 and np.all(np.isfinite(q))
    assert x[0] == 0.0 and x[-1] == r["edge_psi_n"] == 1.0 - 1e-4 and q[0] == d["q0"]
    assert d["n257"] == 257 and d["n_failed257"] == 0 and d["edge257"] == 1.0 - 1e-4
    rel = np.abs(q[1:] - qf[1:]) / qf[1:]
    print(f"record q vs file |QPSI|: max rel {rel.max():.3e}; axis q0 {q[0]:.6f}, file axis {qf[0]:.6f}; "
          f"get_q 49 points {d['t49_s']:.3f} s, 256 points {d['t257_s']:.3f} s")
    assert rel.max() < 1e-3, rel.max()


@pytest.mark.slow
def test_facility_convention_at_the_new_edge(live):
    for sip, f in live["facility"].items():
        assert all(f["checks"].values()), f["checks"]
        assert np.sign(f["ip"]) == float(sip) and f["psimag"] < f["psibry"]
        assert abs(f["ratio"] - (1.0 - 1e-4)) <= _ratio_bound(live, 1.0 - 1e-4)


if __name__ == "__main__":
    child(*sys.argv[1:])
