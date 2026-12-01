#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""Live-solver checks of the cut-cell setting (``pytest -m solver``), on whichever solver build is loaded (with or
without the setting).

Public synthetic fixture only (``kinetic_fit_testing``), generation-mode forward solves with the g-file current
and a pressure whose gradient is finite at the boundary: ``p = p_gfile + c p_gfile(0) (1 - psi_N)`` with
``c = 0.2``, the g-file's own pressure (``c = 0``) as a control.  Checked:

(a) the setting is detected and recorded: on a build that provides it the forward model turns it on by default
    (value in effect True, read back before every solve); without it the value is None and nothing is set;
(b) with the default forward settings, the edge gradient case converges on a build with the setting (status
    ``converged``); on a build without it the outcome is recorded, not asserted;
(c) the off-switch ``lcfs_cut_cells="off"``: the value in effect is False on a build with the setting (None
    without), recorded in the settings record and in each solve record, and the control case still converges;
(d) ``q_90`` is q on the psi_N = 0.9 surface: on the converged control state it equals the package's q routine
    (TokaMaker ``get_q``) at psi_N 0.9 to round-off, differs from q at psi_N 0.1 and 0.95, lies between ``q_0``
    and ``q_95``, and ``get_q`` at psi_N 0.95 reproduces ``q_95`` to 1e-3 (relative; same trace, sign and
    convention);
(e) the setting reaches the solver: the control case solved from the same state with the setting on (default) and
    off both converge with a passed verification, and on a build with the setting the two converged states differ
    measurably: for at least one of the verified quantities (``forward.VERIFY_KEYS``) the difference between the
    two states is more than ``_SEPARATION`` = 10 times the largest change a warm re-solve made to it in either state
    (the verification's own measurement of how far a converged state of each setting moves); on a build without
    the setting both runs use the point test and give the same state.  The solver offers no getter for the
    setting, so this behavior is the check that the value sent arrived.

Its fixture (a synthetic g-file and profile file on a coarser mesh) is built in code (``kinetic_fit_testing``); the
solver marker is the slow marker and the child runs with ``kinetic_fit_testing.child_env(1)``.
"""
import json
import os
import subprocess
import sys

import numpy as np
import pytest

_HERE = os.path.dirname(os.path.abspath(__file__))
if _HERE not in sys.path:
    sys.path.insert(0, _HERE)

import kinetic_fit_testing as _base  # noqa: E402

EDGE_C = 0.2
#: Least ratio of the on/off difference to the re-solve change (check (e)).  Measured on this fixture: l_i_iter 39,
#: Ip 30, q_0 2.2 (relative differences 2.9e-5, 8.3e-6, 1.3e-6; the re-solve changes are 1e-11 to 7e-7).
_SEPARATION = 10.0

pytestmark = pytest.mark.slow


def _solve(fm, init, ip, c, label):
    xj, jj, pg = init
    r = fm.solve((xj, jj), (xj, pg + c * pg[0] * (1.0 - xj)), ip=ip, init=fm._snap0, label=label)
    att = r.record["policy"]["attempts"]
    ver = r.record["policy"].get("verification") or {}
    return dict(status=r.status, converged=r.converged, stats=r.stats, verdict=ver.get("verdict"),
                resolve_rel=ver.get("rel"),
                solver=r.record["solver"], cut_at_solve=[a["info"].get("lcfs_cut_cells_at_solve") for a in att],
                cut_check=[a["info"].get("lcfs_cut_cells_check") for a in att],
                q_90=r.stats.get("q_90"), q_95=r.stats.get("q_95"), q_0=r.stats.get("q_0"))


def child(out, kind):
    from OpenFUSIONToolkit.TokaMaker.kinetic import forward as FW
    rec = dict(kind=kind, build=FW.solver_build())
    if kind == "default":
        kw = {}
    else:
        kw = dict(lcfs_cut_cells="off")
    fm, kin, src, cfg, init, ip = _base._setup(**kw)
    fm._snap0 = fm.snapshot()
    rec["forward_solver"] = fm.settings_record()["solver"]
    rec["forward_settings"] = fm.settings.as_dict()
    if kind == "off":
        rec["control"] = _solve(fm, init, ip, 0.0, "control")
        if rec["control"]["converged"]:
            # the package's q routine on the converged control state, at q_90's label and at two other labels
            qs = np.asarray(fm.gs.get_q(psi=np.array([0.1, FW.Q_90_PSIN, 0.95]))[1], float)
            rec["q_labels"] = dict(q_at_0p1=float(qs[0]), q_at_0p9=float(qs[1]), q_at_0p95=float(qs[2]),
                                   q_0=rec["control"].get("q_0"))
    else:
        rec["edge"] = _solve(fm, init, ip, EDGE_C, "edge")
        rec["control"] = _solve(fm, init, ip, 0.0, "control")
    rec["verify"] = dict(axis_m=FW.VERIFY_AXIS_M, rel=FW.VERIFY_REL, keys=list(FW.VERIFY_KEYS))
    with open(out, "w") as fh:
        json.dump(_base._jsonable(rec), fh, indent=1)


def _run(tmp_path_factory, kind):
    d = tmp_path_factory.mktemp(f"kinetic_cut_{kind}")
    out = str(d / "result.json")
    env = _base.child_env(1)
    proc = subprocess.run([sys.executable, os.path.abspath(__file__), out, kind], cwd=str(d), env=env,
                          capture_output=True, text=True, timeout=1800)
    if proc.returncode != 0 or not os.path.isfile(out):
        pytest.fail(f"child failed ({proc.returncode}):\n{proc.stderr[-4000:]}")
    with open(out) as fh:
        return json.load(fh)


@pytest.fixture(scope="module")
def default(tmp_path_factory):
    return _run(tmp_path_factory, "default")


@pytest.fixture(scope="module")
def off(tmp_path_factory):
    return _run(tmp_path_factory, "off")


def test_setting_detected_and_recorded(default):
    provided = default["build"]["provides_lcfs_cut_cells"]
    c = default["forward_solver"]["lcfs_cut_cells"]
    assert c["provided"] is provided and c["option"] == "if_available"
    assert c["in_effect"] is (True if provided else None) and c["now"] is c["in_effect"]
    assert default["forward_solver"]["build"]["liboftpy_sha256"] == default["build"]["liboftpy_sha256"]
    e = default["edge"]
    assert e["solver"]["lcfs_cut_cells"] is c["in_effect"] and e["solver"]["provides_lcfs_cut_cells"] is provided
    assert all(v is c["in_effect"] for v in e["cut_at_solve"]) and set(e["cut_check"]) == {"PASS"}
    assert np.isfinite(e["q_90"]) if e["converged"] else True


def test_edge_gradient_case_with_the_default_settings(default):
    if default["build"]["provides_lcfs_cut_cells"]:
        # a build with the setting solves this case with the default forward settings
        assert default["edge"]["status"] == "converged", default["edge"]
        assert np.isfinite(default["edge"]["q_90"]) and np.isfinite(default["edge"]["q_95"])


def test_off_switch(off):
    provided = off["build"]["provides_lcfs_cut_cells"]
    c = off["forward_solver"]["lcfs_cut_cells"]
    assert off["forward_settings"]["lcfs_cut_cells"] == "off" and c["option"] == "off"
    assert c["in_effect"] is (False if provided else None) and c["requested"] is (False if provided else None)
    k = off["control"]
    assert k["status"] == "converged", k
    assert k["solver"]["lcfs_cut_cells"] is c["in_effect"] and k["solver"]["lcfs_cut_cells_option"] == "off"
    assert all(v is c["in_effect"] for v in k["cut_at_solve"])


def test_q_90_is_q_at_psin_0p9(off):
    k, q = off["control"], off.get("q_labels")
    assert k["converged"] and q is not None, k
    assert k["q_90"] == pytest.approx(q["q_at_0p9"], rel=1e-12, abs=0.0)
    assert abs(k["q_90"] - q["q_at_0p1"]) > 1e-3 * abs(k["q_90"])
    assert abs(k["q_90"] - q["q_at_0p95"]) > 1e-3 * abs(k["q_90"])
    lo, hi = sorted((abs(k["q_0"]), abs(k["q_95"])))
    assert lo < abs(k["q_90"]) < hi
    assert q["q_at_0p95"] == pytest.approx(k["q_95"], rel=1e-3)


def test_the_setting_changes_the_converged_state(default, off):
    on_c, off_c, v = default["control"], off["control"], default["verify"]
    for k in (on_c, off_c):
        assert k["status"] == "converged" and k["verdict"] == "PASS", k
    a, b = on_c["stats"], off_c["stats"]
    diff = {k: abs(a[k] - b[k]) / abs(b[k]) for k in v["keys"]}
    scatter = {k: max(on_c["resolve_rel"][k], off_c["resolve_rel"][k]) for k in v["keys"]}
    if default["build"]["provides_lcfs_cut_cells"]:
        assert any(diff[k] > _SEPARATION * scatter[k] for k in v["keys"]), (diff, scatter)
    else:
        assert all(diff[k] == 0.0 for k in v["keys"]), diff


if __name__ == "__main__":
    child(sys.argv[1], sys.argv[2])
