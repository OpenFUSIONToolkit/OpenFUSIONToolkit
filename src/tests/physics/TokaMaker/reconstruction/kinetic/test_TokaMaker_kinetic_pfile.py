#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic reconstruction, the Osborne p-file (``kinetic.pfile``; no solver).

The format (header ``<n> psinorm <key>(<units>) d<key>/dpsiN``, rows of three ``%f`` numbers, the species block
``<n> N Z A of ION SPECIES`` last), a write -> read round trip to the format's precision, the refusals, and the
evaluation of the profiles a fit used (temperature factor, fast-ion factor, rho map; the pressure factor not applied)
on synthetic inputs.
"""
import dataclasses
from types import SimpleNamespace

import numpy as np
import pytest

from OpenFUSIONToolkit.TokaMaker.kinetic import current_model as CM
from OpenFUSIONToolkit.TokaMaker.kinetic import pfile as PF
from OpenFUSIONToolkit.TokaMaker.kinetic.kinetics import EC


def _blocks(n=11):
    x = np.linspace(0.0, 1.0, n)
    prof = dict(ne=4e19 * (1.0 - 0.8 * x ** 2), te=2e3 * (1.0 - 0.9 * x ** 2), ni=3.5e19 * (1.0 - 0.8 * x ** 2),
                ti=1.8e3 * (1.0 - 0.9 * x ** 2), nb=2e18 * (1.0 - x ** 2), nz1=4e17 * (1.0 - 0.5 * x),
                pb=1.5e4 * (1.0 - x) ** 2)
    prof["ptot"] = EC * (prof["ne"] * prof["te"] + (prof["ni"] + prof["nz1"]) * prof["ti"]) + prof["pb"]
    return x, prof, PF.pfile_blocks(prof, x)


def test_layout_line_for_line(tmp_path):
    '''The exact text of a small file: header, rows " %f   %f   %f", species block last, nothing else'''
    x = np.array([0.0, 0.5, 1.0])
    f = tmp_path / "p.peqdsk"
    PF.write_pfile(f, [("te", x, np.array([2.0, 1.0, 0.1]), np.array([-1.0, -1.9, -1.8]))], [(6, 6, 12), (1, 1, 2)])
    def row(*v):     # numbers as written by hand, padded to six decimals
        return " " + "   ".join(t + "0" * (6 - len(t.split(".")[1])) for t in v) + "\n"
    assert f.read_text() == ("3 psinorm te(KeV) dte/dpsiN\n" + row("0.0", "2.0", "-1.0") + row("0.5", "1.0", "-1.9")
                             + row("1.0", "0.1", "-1.8") + "2 N Z A of ION SPECIES\n" + row("6.0", "6.0", "12.0")
                             + row("1.0", "1.0", "2.0"))
    assert row("0.5", "1.0", "-1.9") == " 0.5" + "0" * 5 + "   1.0" + "0" * 5 + "   -1.9" + "0" * 5 + "\n"


def test_round_trip(tmp_path):
    '''write -> read: every block in the written order with its units and derivative label, values to the six
    decimals of the format, the species block last'''
    x, prof, blocks = _blocks()
    f = tmp_path / "fit.peqdsk"
    w = PF.write_pfile(f, blocks, [(6.0, 6.0, 12.0), (1.0, 1.0, 2.0), (1.0, 1.0, 2.0)])
    assert w == {"blocks": list(PF.PFILE_UNITS), "n": [11] * 8, "species_rows": 3}
    r = PF.read_pfile(f)
    assert r["order"] == list(PF.PFILE_UNITS) + ["N Z A"]
    assert list(PF.PFILE_UNITS) == ["ne", "te", "ni", "ti", "nb", "pb", "ptot", "nz1"]
    for key, xb, v, d in blocks:
        b = r["blocks"][key]
        assert b["units"] == PF.PFILE_UNITS[key] and b["derivative_label"] == f"d{key}/dpsiN"
        assert np.max(np.abs(b["psinorm"] - xb)) <= PF.FORMAT_ROUNDING
        assert np.max(np.abs(b["value"] - v)) <= PF.FORMAT_ROUNDING
        assert np.max(np.abs(b["derivative"] - d)) <= PF.FORMAT_ROUNDING
    assert np.array_equal(r["species"], [[6, 6, 12], [1, 1, 2], [1, 1, 2]])
    # units: SI -> file units
    assert r["blocks"]["ne"]["value"][0] == pytest.approx(0.4, abs=PF.FORMAT_ROUNDING)
    assert r["blocks"]["te"]["value"][0] == pytest.approx(2.0, abs=PF.FORMAT_ROUNDING)
    assert r["blocks"]["pb"]["value"][0] == pytest.approx(15.0, abs=PF.FORMAT_ROUNDING)
    # the derivative column is numpy.gradient of the written value on the file's column
    assert np.array_equal(blocks[1][3], np.gradient(prof["te"] * 1e-3, x))


def test_without_species_and_refusals(tmp_path):
    x = np.linspace(0.0, 1.0, 5)
    f = tmp_path / "p"
    PF.write_pfile(f, [("ne", x, x, x)])
    assert PF.read_pfile(f)["species"] is None and PF.read_pfile(f)["order"] == ["ne"]
    bad = [[("zeff", x, x, x)], [("ne", x, x, x), ("ne", x, x, x)], [("ne", x, x[:4], x)],
           [("ne", x, np.where(x > 0.5, np.nan, x), x)], [("ne", x[::-1], x, x)], [("ne", x[:1], x[:1], x[:1])]]
    for blocks in bad:
        with pytest.raises(ValueError):
            PF.write_pfile(f, blocks)
    with pytest.raises(ValueError, match="species"):
        PF.write_pfile(f, [("ne", x, x, x)], [(6.0, 6.0)])


def test_precision_record():
    x, _, blocks = _blocks()
    rec = PF.precision_record(blocks)
    assert set(rec) == set(PF.PFILE_UNITS)
    for r in rec.values():
        assert r["value"]["max_abs_rounding"] <= PF.FORMAT_ROUNDING
        assert r["derivative"]["max_abs_rounding"] <= PF.FORMAT_ROUNDING
    # nb vanishes at the edge: the edge point is a true zero, not a rounding
    assert rec["nb"]["value"]["n_written_as_zero"] == 0


class _Scalable(CM.KineticProfiles):
    """KineticProfiles with the temperature factor of kinetics.KineticInputs (both temperatures scaled)"""

    def with_temperature_factor(self, s):
        return dataclasses.replace(self, te=self.te * s, ti=self.ti * s)


def test_fit_profile_blocks_follow_the_fits_factors():
    '''s_temp scales both temperatures, s_pfast the fast-ion pressure; s_press is not applied; the fast-ion pressure
    on rho_tor_norm is placed with the fit's rho map; inputs without fast-ion or impurity density give no such block'''
    x = np.linspace(0.0, 1.0, 41)
    kin = _Scalable(x, 4e19 * (1 - 0.8 * x ** 2), 2e3 * (1 - 0.9 * x ** 2), 3.5e19 * (1 - 0.8 * x ** 2),
                             1.8e3 * (1 - 0.9 * x ** 2), np.full_like(x, 1.8))
    rho = np.linspace(0.0, 1.0, 41)
    src = CM.SourceProfiles(rho, p_fast=1e4 * (1 - rho), coordinate="rho_tor_norm")   # linear: PCHIP exact
    lag = {"rho_map": SimpleNamespace(rho_of_psin=lambda p: np.sqrt(np.asarray(p, float)))}
    q = np.array([0.0, 0.25, 0.81])
    base = PF.fit_profile_blocks(kin, src, lag, {}, q)
    assert "nb" not in base and "nz1" not in base
    assert np.allclose(base["pb"], 1e4 * (1 - np.sqrt(q)), rtol=1e-12, atol=1e-9)
    assert np.allclose(base["rho"], np.sqrt(q))
    p = PF.fit_profile_blocks(kin, src, lag, {"s_temp": 1.1, "s_pfast": 0.5, "s_press": 1.3}, q)
    assert np.allclose(p["te"], 1.1 * base["te"], rtol=1e-14) and np.allclose(p["ti"], 1.1 * base["ti"], rtol=1e-14)
    assert np.array_equal(p["ne"], base["ne"]) and np.allclose(p["pb"], 0.5 * base["pb"], rtol=1e-14)
    pth = EC * (p["ne"] * p["te"] + p["ni"] * p["ti"])
    assert np.allclose(p["ptot"], pth + p["pb"], rtol=1e-14)           # no s_press
    assert [b[0] for b in PF.pfile_blocks(p, q)] == ["ne", "te", "ni", "ti", "pb", "ptot"]
