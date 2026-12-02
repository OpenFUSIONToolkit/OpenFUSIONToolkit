#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Optional quality checks on a discharge file.  Each returns a report and steers nothing: no fit input is
changed, selected or weighted by a check, and no fetch or fit needs one.

* :func:`.shot_file.time_coverage` -- whether each fetched item covers a slice time;
* :func:`thomson_check` -- Thomson scattering near a slice time, and, when the caller maps (R, Z) onto the profile
  fit's coordinate, the Thomson points against the fitted profiles.
'''
import numpy as np

from . import shot_file as sf
from .fit_inputs import _at_time

#: Density and temperature units read by :func:`thomson_check` (factor to m^-3 and eV; spaces ignored, case-blind);
#: anything else is not compared (reported).
DENSITY_UNITS = {"m^-3": 1.0, "m**-3": 1.0, "m-3": 1.0, "/m^3": 1.0, "1/m^3": 1.0, "/m**3": 1.0, "cm^-3": 1e6,
                 "cm**-3": 1e6, "/cm^3": 1e6, "1e19m^-3": 1e19, "1e19/m^3": 1e19, "10^19/m^3": 1e19,
                 "10**19/m**3": 1e19, "10^19m^-3": 1e19}
TEMPERATURE_UNITS = {"ev": 1.0, "kev": 1e3}
#: Thomson quantity -> (profile-fit node, units table)
_PAIRS = {"DENSITY": ("EDENSFIT", DENSITY_UNITS), "TEMP": ("ETEMPFIT", TEMPERATURE_UNITS)}


def _factor(units, table):
    return table.get(str(units or "").replace(" ", "").lower())


def _frames(a, nt):
    '''``a`` as (channel, frame) given ``nt`` frames, or None when the frame axis cannot be decided'''
    a = np.asarray(a, float)
    if a.ndim != 2:
        return None
    axes = [ax for ax in (0, 1) if a.shape[ax] == nt]
    if len(axes) != 1:
        return None
    return a if axes[0] == 1 else a.T


def thomson_check(data, t, *, window_s, coordinate_of=None, max_gap_s=None, source=None, profile_source=None):
    '''Thomson scattering of a discharge file around ``t`` [s]; a report that steers nothing.

    @param window_s Full window [s]: frames with ``|time - t| <= window_s / 2`` are used
    @param coordinate_of ``coordinate_of(R, Z)`` [m] -> the profile fit's radial coordinate at each Thomson point
    (the caller's map, e.g. from an equilibrium); without it the profiles are not compared
    @param max_gap_s Largest spacing [s] of the stored profile times around ``t`` (required for the comparison)
    @result ``{"systems": {system: {"n_channels", "frames_s", "n_valid": {quantity: n}, "compare": {quantity:
    {"n", "median_z", "max_abs_z", "units"}} or reasons}}, "source", "not_checked": {...}}``; ``z`` is
    ``(Thomson - fit) / Thomson error``
    '''
    data = sf._as_data(data)
    trees = sorted((data.get("thomson") or {}).keys())
    if not trees:
        return {"systems": {}, "not_checked": {"thomson": "no Thomson data in the discharge file "
                                                          "(fetch_discharge(..., thomson_tree=...))"}}
    tree = source or (trees[0] if len(trees) == 1 else None)
    if tree not in trees:
        raise ValueError(f"name the Thomson source: the file has {trees}")
    profiles = None
    if coordinate_of is not None:
        ptrees = sorted((data.get("profiles") or {}).keys())
        ptree = profile_source or (ptrees[0] if len(ptrees) == 1 else None)
        profiles = data["profiles"][ptree] if ptree in ptrees else None
    out = {"source": tree, "t": float(t), "window_s": float(window_s), "systems": {}, "not_checked": {}}
    for system, q in sorted(data["thomson"][tree].items()):
        if not isinstance(q, dict):
            continue
        time = q.get("TIME")
        tb, how = (None, "TIME not in the file") if not time else sf.time_base(time, data)
        if tb is None:
            out["not_checked"][system] = f"no time base: {how}"
            continue
        sel = np.abs(tb - t) <= 0.5 * window_s
        rep = {"frames_s": [float(x) for x in tb[sel]], "n_valid": {}, "compare": {}}
        for name, (fit_name, table) in _PAIRS.items():
            node, enode = q.get(name), q.get(f"{name}_E")
            if not node or node.get("status") != "fetched":
                rep["n_valid"][name] = None
                continue
            v = _frames(node["data"], tb.size)
            e = None if not enode or enode.get("status") != "fetched" else _frames(enode["data"], tb.size)
            if v is None or (enode and e is None and enode.get("status") == "fetched"):
                rep["n_valid"][name] = None
                rep["compare"][name] = "the frame axis of the Thomson array cannot be decided"
                continue
            rep["n_channels"] = v.shape[0]
            v = v[:, sel]
            e = None if e is None else e[:, sel]
            ok = np.isfinite(v) & (v > 0) & (np.ones_like(v, bool) if e is None else (np.isfinite(e) & (e > 0)))
            rep["n_valid"][name] = int(ok.sum())
            if profiles is None:
                rep["compare"][name] = "not compared: no coordinate_of or no profile fit in the file"
                continue
            if max_gap_s is None or e is None:
                rep["compare"][name] = "not compared: needs max_gap_s and the Thomson errors"
                continue
            fnode = profiles.get(fit_name)
            r, z = q.get("R"), q.get("Z")
            if not fnode or fnode.get("status") != "fetched" or not r or not z:
                rep["compare"][name] = f"not compared: {fit_name}, R or Z not in the file"
                continue
            ft, tt = _factor(fnode.get("units"), table), _factor(node.get("units"), table)
            if ft is None or tt is None:
                rep["compare"][name] = (f"not compared: units {node.get('units')!r} (Thomson) / "
                                        f"{fnode.get('units')!r} (fit) not read here")
                continue
            try:
                prof = _at_time(fnode, data, t, max_gap_s, fit_name)
            except ValueError as err:
                rep["compare"][name] = f"not compared: {err}"
                continue
            if prof["coordinate"] is None:
                rep["compare"][name] = f"not compared: {fit_name} has no radial coordinate"
                continue
            x = np.asarray(coordinate_of(np.asarray(r["data"], float), np.asarray(z["data"], float)), float)
            xs, ys = prof["coordinate"], prof["values"] * ft
            inside = np.isfinite(x) & (x >= xs.min()) & (x <= xs.max())
            fit_at = np.interp(x, xs, ys)[:, None] * np.ones((1, v.shape[1]))
            use = ok & inside[:, None]
            zz = (v[use] * tt - fit_at[use]) / (e[use] * tt)
            rep["compare"][name] = {"n": int(use.sum()), "median_z": float(np.median(zz)) if zz.size else None,
                                    "max_abs_z": float(np.max(np.abs(zz))) if zz.size else None,
                                    "units": "m^-3" if table is DENSITY_UNITS else "eV",
                                    "profile_coverage": prof["coverage"]}
        out["systems"][system] = rep
    return out
