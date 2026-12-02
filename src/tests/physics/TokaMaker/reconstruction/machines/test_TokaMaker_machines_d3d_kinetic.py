#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
# TokaMaker tests: machines.d3d kinetic inputs from the discharge file -- the machine description in the public OMAS
# form, the EFIT run's g-file, profile units, neutral beams, the E_r of the MSE chords and the one call to the
# inputs of a kinetic fit.  Synthetic data only, served by the fake login host of the discharge-file tests; any
# attempt to start a process fails the test.  Expected values are computed by hand in the comments.
import json
import subprocess

import h5py  # noqa: F401  (imported before the process guard below: its first import queries the platform)
import numpy as np
import pytest

import test_TokaMaker_machines_d3d as base
import test_TokaMaker_machines_d3d_shot_file as sfile
from OpenFUSIONToolkit.machines import d3d

TREE, ARR = sfile.TREE, sfile.ARR
MEAS = dict(ARR, mesh_coil_turns=base.MESH_TURNS)


@pytest.fixture(autouse=True)
def no_process(monkeypatch):
    def refuse(*a, **k):
        raise AssertionError("a test tried to start a process")
    monkeypatch.setattr(subprocess, "run", refuse)
    monkeypatch.setattr(subprocess, "Popen", refuse)


@pytest.fixture
def device(tmp_path):
    p = tmp_path / "mhdin.dat"
    from d3d_testing import mhdin_text
    p.write_text(mhdin_text(base.LOOPS, base.PROBES, base.TURNS, base.ECID))
    return d3d.device_from_mhdin(str(p))


def fetched(tmp_path, device, nodes=None, **options):
    path = str(tmp_path / "d.h5")
    d3d.fetch_discharge(5, path, sfile.conn(tmp_path), efit_tree=TREE, device=device,
                        execute=sfile.host(nodes=nodes or {}), **options)
    return path


# ------------------------------------------------------------------------------------------------ description
def _omas(path, outline=False, drop=None):
    coils = [{"name": e, "element": [{"geometry": {"rectangle": {"r": 0.8, "z": 0.0, "width": 0.01, "height": 0.1}},
                                      "turns_with_sign": 1.0}]} for e in d3d.E_COILS]
    for i, f in enumerate(d3d.F_COILS):
        geo = {"rectangle": {"r": 1.0 + 0.05 * i, "z": 0.1 * i - 0.9, "width": 0.05, "height": 0.2}}
        if outline and f == "F6A":
            geo = {"outline": {"r": [2.0, 2.2, 2.2, 2.0], "z": [0.0, 0.1, 0.5, 0.4]}}
        coils.append({"name": f, "element": [{"geometry": geo, "turns_with_sign": -29.0 if i < 9 else 27.5},
                                             {"geometry": geo, "turns_with_sign": 29.0 if i < 9 else 27.5}]})
    d = {"magnetics": {
        "flux_loop": [{"identifier": n, "position": [{"r": r, "z": z}]} for n, r, z in zip(*base.LOOPS)],
        "b_field_pol_probe": [{"identifier": n, "position": {"r": r, "z": z}, "poloidal_angle": -np.radians(a),
                               "length": ln} for n, r, z, a, ln in zip(*base.PROBES)]},
        "pf_active": {"coil": [c for c in coils if c["name"] != drop]}}
    path.write_text(json.dumps(d))
    return str(path)


def test_device_from_the_public_omas_description(tmp_path, device):
    '''The OMAS description gives the tables of the equivalent mhdin.dat: AMP2 = -poloidal_angle, TURNFC = the sum of
    the element turns (58 = 29 + 29, 55 = 27.5 + 27.5); no probe averaging count unless stated; stored and read back
    from the discharge file; an outline coil is recorded; a missing coil is refused.'''
    dev = d3d.device_from_omas(_omas(tmp_path / "d.json"), probe_n_avg=25)
    for part in ("flux_loops", "e_coils"):
        assert getattr(dev, part) == getattr(device, part), part
    for k in ("labels", "r", "z", "length"):
        assert dev.probes[k] == device.probes[k], k
    assert dev.probes["angle_deg"] == pytest.approx(device.probes["angle_deg"], abs=1e-12)
    assert dev.f_coils["turns"] == device.f_coils["turns"] and dev.f_coils["r"] == pytest.approx(device.f_coils["r"])
    assert dev.probe_n_avg == 25 and d3d.device_from_omas(_omas(tmp_path / "e.json")).probe_n_avg is None
    path = str(tmp_path / "f.h5")
    d3d.store_device(path, dev, 5)
    back = d3d.load_device(path)
    assert back.f_coils == dev.f_coils and back.source["format"] == "OMAS JSON"
    out = d3d.device_from_omas(_omas(tmp_path / "o.json", outline=True))
    i = d3d.F_COILS.index("F6A")
    assert (out.f_coils["r"][i], out.f_coils["w"][i], out.f_coils["h"][i]) == pytest.approx((2.1, 0.2, 0.5))
    assert "F6A" in out.source["coil_shapes"]
    with pytest.raises(ValueError, match=r"coils \['F9B'\] not in pf_active"):
        d3d.device_from_omas(_omas(tmp_path / "m.json", drop="F9B"))


# ------------------------------------------------------------------------------------------------ g-file
def test_gfile_from_the_fetched_equilibrium(tmp_path, device):
    '''The g-file of a stored time, written with TokaMaker's writer, reads back with TokaMaker's reader as stored;
    other times and an incomplete block are refused.'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    path = fetched(tmp_path, device, equilibrium=True)
    rec = d3d.write_gfile(path, 2.51, str(tmp_path / "g.eqdsk"))
    g = _read_geqdsk(str(tmp_path / "g.eqdsk"))
    assert (g["NW"], g["NH"]) == (9, 11) and rec["time_s"] == pytest.approx(2.51) and rec["limiter"] == "stored"
    assert np.allclose(g["PSIRZ"], sfile.gfile_psi(3), rtol=1e-9, atol=1e-12)     # time index 3: 2510 ms
    assert g["SIMAG"] == pytest.approx(0.5 * 1.03) and g["BCENTR"] == -2.0 and g["RCENTR"] == pytest.approx(1.6955)
    assert g["RLEFT"] == 1.0 and g["RDIM"] == pytest.approx(1.4) and g["ZDIM"] == pytest.approx(2.0)
    assert np.allclose(g["FPOL"], np.linspace(1.0, 2.0, 9) * 1.03) and g["NBBBS"] == 18
    assert rec["boundary"].shape == (18, 2) and rec["boundary"][0] == pytest.approx([2.2, 0.0])
    with pytest.raises(ValueError, match=r"t = 2.505 s is not a stored g-file \(GTIME\) time"):
        d3d.write_gfile(path, 2.505, str(tmp_path / "h.eqdsk"))
    p2 = str(tmp_path / "e.h5")
    d3d.fetch_discharge(5, p2, sfile.conn(tmp_path), efit_tree=TREE, device=device, execute=sfile.host())
    with pytest.raises(ValueError, match=r"lacks g-file nodes \['R', 'Z', 'PSIRZ'.*equilibrium=True"):
        d3d.gfile_arrays(p2, 2.5)
    bad = sfile.equilibrium_nodes()
    key = f"\\{TREE}::TOP.RESULTS.GEQDSK.PSIRZ"
    bad[key] = {"data": np.transpose(bad[key]["data"], (0, 2, 1))}
    p3 = str(tmp_path / "b.h5")
    d3d.fetch_discharge(5, p3, sfile.conn(tmp_path), efit_tree=TREE, device=device, equilibrium=True,
                        execute=sfile.host(nodes=bad))
    with pytest.raises(ValueError, match=r"PSIRZ of shape \(9, 11\) at one time is not \(Z, R\) = \(11, 9\)"):
        d3d.gfile_arrays(p3, 2.5)
