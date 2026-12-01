#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
"""TokaMaker tests: kinetic helper package, the opt-in minor-radius placement on the kinetic-input side (no solver).

Synthetic inputs and stub equilibria only.  On the outboard midplane of the stub equilibria, with s = sqrt(psi_N):
the producer's table is R = R0P + AP sqrt(c) and the fit's ray is psi_N(R) = ((R - R0) / A)^2 ("linear", R linear
in s) or psi_N(R) = (Y (1 + e Y))^2 with Y = (R - R0) / A ("curved").  The map on a stub equilibrium is built with
the placement module alone (:func:`_placement`: the fit's ray at the axis height with the inputs' near-axis rule,
composed with the producer's map).

Checked:

* the default (``placement`` omitted or ``"psi_n"``) builds the same inputs and records as before;
* refusals: unknown placement, the option on rho_tor,norm inputs, evaluation of placed inputs without a map or with
  another producer's map, psi_N outside [0, 1];
* the assembly record of the placement, and the assembly fallback (explicit, warned, recorded, psi_N kept);
* one map moves every array given on x (n_e, T_e, T_i, Z_eff, n_imp, n_i, n_fast); the thermal pressure follows it;
  the identity map reproduces psi_N kept; the temperature-factor copy keeps it; the inputs' interpolators cache
  nothing placed.

Tolerances (derived, none tuned): ``EPS`` = 2.22e-16; the fit's separatrix comes from 30 bisections of a 1 mm bracket
(error <= ``1e-3 / 2**30`` m); a cubic Hermite evaluation of R ~ 2 m carries at most ``16 EPS R`` of round-off; an
interpolant through data linear in s reproduces it to round-off.  In the identity case (the same analytic midplane on
both sides) x = s on both sides up to the bracket and round-off divided by the minor radius, so
|c - psi_N| <= 2 s dx + dx^2 with dx = (bracket + 32 EPS (R0 + A)) / A.
"""
import json

import numpy as np
import pytest
from scipy.interpolate import PchipInterpolator

from OpenFUSIONToolkit.TokaMaker.kinetic import kinetics as KI
from OpenFUSIONToolkit.TokaMaker.kinetic import placement as PL

EPS = np.finfo(float).eps
BRACKET = PL.LCFS_SCAN_STEP_M / 2.0 ** PL.LCFS_BISECTIONS
R0P, AP = 1.70, 0.62          # producer midplane
R0, A, E = 1.75, 0.55, 0.30   # fit midplane (linear and curved)
TI_COV = dict(points=dict(value=[2.0e3, 1.0e3], psi_N=[0.1, 0.6]), core_psi_n_max=None)
NAMES = ("ne", "te", "ni", "ti", "zeff", "nimp", "n_fast")
PSI = np.concatenate((np.linspace(0.0, 1.0, 41), [0.95, 0.99, 0.999]))


def _arrays():
    x = np.linspace(0.0, 1.0, 51)
    ne = 5e19 * (1.1 - 0.6 * x ** 2)
    te = 3e3 * (1.05 - x ** 2) + 50
    ti = 2.5e3 * (1.05 - x ** 2) + 60
    nf = 4e18 * np.exp(-(x / 0.4) ** 2)
    zvb = 1.8 + 0.4 * x
    return x, ne, te, ti, nf, zvb


def _table(r0=R0P, a=AP, c_start=0.0):
    c = np.linspace(c_start, 1.05, 106)
    return c, r0 + a * np.sqrt(c)


def _kin(placement=None, midplane="default", **kw):
    x, ne, te, ti, nf, zvb = _arrays()
    if isinstance(midplane, str) and midplane == "default":
        c, r = _table()
        midplane = (c, r, "synthetic producer")
    args = dict(zeff_candidates={"vb": ("zeff", zvb)}, zeff_source="vb", z_imp=6.0, coordinate="psi_n", n_fast=nf,
                n_fast_source="provider", ti_coverage=TI_COV, midplane_radius=midplane)
    args.update(kw)
    if placement is not None:
        args["placement"] = placement
    return KI.assemble_kinetic_inputs(x, ne, te, ti, **args)


class _FE:
    def __init__(self, psi_fn):
        self.psi_fn = psi_fn

    def eval(self, pts):
        return 0.2 - 0.1 * self.psi_fn(np.asarray(pts)[:, 0])      # psi_axis 0.2, psi_bry 0.1


class _GS:
    """TokaMaker-like stub: the outboard midplane of an analytic equilibrium with its axis at ``r0``."""

    def __init__(self, r0=R0, a=A, e=None, reach=True):
        self.o_point = (r0, 0.0)
        self.r0, self.a, self.e, self.reach = r0, a, e, reach
        self.fe_made = 0

    def psi_n(self, r):
        y = (np.asarray(r, float) - self.r0) / self.a
        v = y ** 2 if self.e is None else (y * (1.0 + self.e * y)) ** 2
        return v if self.reach else 0.5 * np.tanh(v)              # reach=False: psi_N never reaches 1

    def get_field_eval(self, kind):
        assert kind == "PSI"
        self.fe_made += 1
        return _FE(self.psi_n)

    def abspsi_to_normalized(self, v):
        return (np.asarray(v) - 0.2) / (0.1 - 0.2)


def _dx_identity():
    return (BRACKET + 32.0 * EPS * (R0 + A)) / A


def _placement(gs, k):
    """The minor-radius map of the inputs ``k`` on the stub equilibrium ``gs``: the fit's outboard-midplane ray at the
    axis height (near-axis rule of the inputs; LCFS search out to 1.5 times the axis-to-table-end distance of the
    producer's table plus 0.1 m) composed with the producer's map."""
    psi_fn, ra, za, release = PL.ray_from_solver(gs)
    try:
        r_ref = max(float(np.asarray(k.midplane_radius["r_m"], float)[-1]), ra + 0.01)
        fit = PL.fit_side_map(psi_fn, ra, za, r_max=ra + 1.5 * abs(r_ref - ra) + 0.1,
                              near_axis=k.placement["near_axis"])
        return PL.build_placement(k.placement["producer"], fit)
    finally:
        release()


# ------------------------------------------------------------------------------------------- default unchanged
def test_default_is_psi_n_and_builds_the_same_inputs_and_records():
    a = _kin()
    b = _kin(placement="psi_n")
    for k in (a, b):
        assert k.placement is None and not k.placed_by_minor_radius()
        assert "placement" not in k.record
    assert json.dumps(a.record, sort_keys=True) == json.dumps(b.record, sort_keys=True)
    for n in ("x",) + NAMES:
        assert np.array_equal(getattr(a, n), getattr(b, n))
    pa, pb = a.profiles_at(psi_n=PSI), b.profiles_at(psi_n=PSI)
    for n in NAMES:
        assert np.array_equal(pa[n], pb[n])
    assert np.array_equal(a.thermal_pressure_at(psi_n=PSI), b.thermal_pressure_at(psi_n=PSI))
    # x_map="psi_n_kept" on default inputs is the same evaluation; a map is refused
    pk = a.profiles_at(psi_n=PSI, x_map=KI.PSI_N_KEPT)
    assert all(np.array_equal(pk[n], pa[n]) for n in NAMES)
    pl = _placement(_GS(), _kin(placement="minor_radius"))
    with pytest.raises(ValueError, match="only to kinetic inputs placed"):
        a.profiles_at(psi_n=PSI, x_map=pl)


# ------------------------------------------------------------------------------------------------- refusals
def test_refusals():
    with pytest.raises(ValueError, match="placement must be one of"):
        _kin(placement="geometric")
    x, ne, te, ti, nf, zvb = _arrays()
    with pytest.raises(ValueError, match="for profiles on psi_N"):
        KI.assemble_kinetic_inputs(x, ne, te, ti, zeff_candidates={"vb": ("zeff", zvb)}, zeff_source="vb", z_imp=6.0,
                                   coordinate="rho_tor_norm", n_fast=nf, ti_coverage=TI_COV, placement="minor_radius")
    k = _kin(placement="minor_radius")
    assert k.placed_by_minor_radius()
    with pytest.raises(ValueError, match="pass x_map"):
        k.profiles_at(psi_n=PSI)
    with pytest.raises(ValueError, match="pass x_map"):
        k.thermal_pressure_at(psi_n=PSI)
    with pytest.raises(ValueError, match="x_map must be"):
        k.profiles_at(psi_n=PSI, x_map="rho")
    other = _kin(placement="minor_radius", midplane=(*_table(r0=1.69), "another producer"))
    with pytest.raises(ValueError, match="another|not a placement"):
        k.profiles_at(psi_n=PSI, x_map=_placement(_GS(), other))
    pl = _placement(_GS(), k)
    with pytest.raises(ValueError, match=r"\[0, 1\]"):
        k.profiles_at(psi_n=np.array([0.5, 1.0 + 1e-9]), x_map=pl)
    with pytest.raises(ValueError, match="pass psi_n"):
        k.profiles_at(rho=PSI, x_map=pl)


# ---------------------------------------------------------------------------------------- assembly record
def test_assembly_record_of_the_placement():
    k = _kin(placement="minor_radius")
    r = k.record["placement"]
    assert r["requested"] == "minor_radius" and r["used"] == "minor_radius" and r["fallback"] is None
    assert r["near_axis_rule"]["name"] == "axis_offset_1mm"
    assert r["producer"]["ok"] is True and r["producer"]["r_axis_how"] == "table at coordinate 0"
    assert r["producer"]["source"] == "synthetic producer" and len(r["producer"]["sha256"]) == 64
    assert "n_fast" in r["carried"] and any("fast-ion pressure" in s for s in r["not_carried"])
    assert k.record["mapping"].startswith("minor radius")
    json.dumps(k.record)
    assert k.placement["producer"].ok and k.placement["near_axis"] == "axis_offset_1mm"


@pytest.mark.parametrize("midplane, reason", [
    (None, "no producer midplane table"),
    ("late", "fewer than 3 table points"),
])
def test_assembly_fallback_is_explicit_and_recorded(midplane, reason):
    if midplane == "late":
        c, r = _table(c_start=0.1)
        midplane = (c, r, "synthetic producer, no points near the axis")
    with pytest.warns(KI.PlacementFallbackWarning, match="assembly"):
        k = _kin(placement="minor_radius", midplane=midplane)
    assert not k.placed_by_minor_radius()
    rec = k.record["placement"]
    assert rec["used"] == "psi_n" and rec["fallback"]["stage"] == "assembly" and reason in rec["fallback"]["reason"]
    assert "FALLBACK" in k.record["mapping"] and reason in k.record["mapping"]
    # psi_N kept: the same values as the default inputs, with or without the stated x_map
    d = _kin(midplane=midplane).profiles_at(psi_n=PSI)
    for p in (k.profiles_at(psi_n=PSI), k.profiles_at(psi_n=PSI, x_map=KI.PSI_N_KEPT)):
        assert all(np.array_equal(p[n], d[n]) for n in NAMES)


# ------------------------------------------------------------------------------------ evaluation on one map
def test_every_array_rides_the_same_map():
    k = _kin(placement="minor_radius")
    pl = _placement(_GS(e=E), k)
    c = pl.c_of_psi(PSI)
    p = k.profiles_at(psi_n=PSI, x_map=pl)
    for n in NAMES:
        assert np.array_equal(p[n], PchipInterpolator(k.x, getattr(k, n), extrapolate=False)(c)), n
    pt = k.thermal_pressure_at(psi_n=PSI, x_map=pl)
    assert np.array_equal(pt, KI.EC * (p["ne"] * p["te"] + (p["ni"] + p["nimp"]) * p["ti"]))
    assert c[0] == 0.0 and c[-4] == 1.0 and np.all(np.diff(c[:41]) > 0)
    # the composition is not the identity here (shifted axis, other minor radius, curved fit midplane)
    assert np.max(np.abs(c - PSI)) > 1e-3
    # psi_N kept on request (a starting state)
    q = k.profiles_at(psi_n=PSI, x_map=KI.PSI_N_KEPT)
    assert np.array_equal(q["te"], PchipInterpolator(k.x, k.te, extrapolate=False)(PSI))


def test_identity_map_reproduces_psi_n_kept():
    """The producer's midplane is the fit's own (both R = R0 + A sqrt(.)): c = psi_N to the derived bound."""
    c_, r_ = np.linspace(0.0, 1.05, 106), R0 + A * np.sqrt(np.linspace(0.0, 1.05, 106))
    k = _kin(placement="minor_radius", midplane=(c_, r_, "own midplane"))
    pl = _placement(_GS(), k)
    dx = _dx_identity()
    s = np.sqrt(PSI)
    c = pl.c_of_psi(PSI)
    assert np.all(np.abs(c - PSI) <= 2.0 * s * dx + dx ** 2 + 4.0 * EPS)
    kept = _kin(midplane=(c_, r_, "own midplane")).profiles_at(psi_n=PSI)
    placed = k.profiles_at(psi_n=PSI, x_map=pl)
    for n in NAMES:
        slope = np.max(np.abs(np.diff(getattr(k, n)) / np.diff(k.x)))
        bound = 2.0 * slope * (2.0 * dx + dx ** 2 + 4.0 * EPS) + 16.0 * EPS * np.max(np.abs(getattr(k, n)))
        assert np.max(np.abs(placed[n] - kept[n])) <= bound, n


def test_temperature_factor_copy_keeps_the_placement():
    k = _kin(placement="minor_radius")
    pl = _placement(_GS(e=E), k)
    ks = k.with_temperature_factor(1.1)
    assert ks.placement is k.placement and ks.placed_by_minor_radius()
    c = pl.c_of_psi(PSI)
    p = ks.profiles_at(psi_n=PSI, x_map=pl)
    assert np.array_equal(p["te"], PchipInterpolator(k.x, k.te * 1.1, extrapolate=False)(c))
    assert np.array_equal(p["ne"], k.profiles_at(psi_n=PSI, x_map=pl)["ne"])
    with pytest.raises(ValueError, match="pass x_map"):
        ks.profiles_at(psi_n=PSI)


def test_no_placed_values_are_cached_between_maps():
    k = _kin(placement="minor_radius")
    pl1 = _placement(_GS(r0=1.75, e=E), k)
    pl2 = _placement(_GS(r0=1.77, e=0.1), k)
    a1 = k.profiles_at(psi_n=PSI, x_map=pl1)
    a2 = k.profiles_at(psi_n=PSI, x_map=pl2)
    b1 = k.profiles_at(psi_n=PSI, x_map=pl1)
    assert np.max(np.abs(a1["te"] - a2["te"])) > 1.0
    for n in NAMES:
        assert np.array_equal(a1[n], b1[n])
        assert np.array_equal(a2[n], PchipInterpolator(k.x, getattr(k, n), extrapolate=False)(pl2.c_of_psi(PSI)))
    # the inputs' interpolator cache holds functions of the producer coordinate only, one per name
    assert set(k.__dict__["_interp"]) <= set(NAMES)
