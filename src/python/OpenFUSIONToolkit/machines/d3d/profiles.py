#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Kinetic inputs of one slice from the discharge file: fitted profiles in SI units (:func:`profiles_at`, or
from an IDA-lite profile file, :func:`ida_lite_profiles`), the neutral beams as the sources module's beam objects
(:func:`neutral_beams`), and the radial electric field on the MSE chords with the E_r correction of the MSE angles
(:func:`mse_er_on_chords`, :func:`er_correct_mse`)

Units: a stored unit is read through the tables below (spaces ignored, case-blind); an empty or unknown unit is
refused unless the caller states it (``units={node: unit}``; for the time dimension of the profile fits,
``time_axis=(dimension, unit)``), and a stated unit that contradicts a known stored one is refused.  Every conversion
is recorded.
'''
import ast
import copy

import numpy as np

from . import shot_file as sf

#: Density units (factor to m^-3).
DENSITY_UNITS = {"m^-3": 1.0, "m**-3": 1.0, "m-3": 1.0, "/m^3": 1.0, "1/m^3": 1.0, "/m**3": 1.0, "cm^-3": 1e6,
                 "cm**-3": 1e6, "/cm^3": 1e6, "1e19m^-3": 1e19, "1e19/m^3": 1e19, "10^19/m^3": 1e19,
                 "10**19/m**3": 1e19, "10^19m^-3": 1e19}
#: Temperature units (factor to eV).
TEMPERATURE_UNITS = {"ev": 1.0, "kev": 1e3}
#: Angular-velocity units (factor to rad/s).
ANGULAR_VELOCITY_UNITS = {"rad/s": 1.0, "1/s": 1.0, "krad/s": 1e3}
#: Power units (factor to W) and voltage units (factor to V).
POWER_UNITS = {"w": 1.0, "kw": 1e3, "mw": 1e6}
VOLTAGE_UNITS = {"v": 1.0, "kv": 1e3}
#: Profile-fit nodes (:data:`.fetch.PROFILE_FIT_NODES`): (quantity, unit table, SI unit).
PROFILE_QUANTITIES = {"EDENSFIT": ("electron density", DENSITY_UNITS, "m^-3"),
                      "ETEMPFIT": ("electron temperature", TEMPERATURE_UNITS, "eV"),
                      "ITEMPFIT": ("ion temperature", TEMPERATURE_UNITS, "eV"),
                      "ZDENSFIT": ("impurity density", DENSITY_UNITS, "m^-3"),
                      "TROTFIT": ("toroidal angular velocity", ANGULAR_VELOCITY_UNITS, "rad/s")}


def unit_factor(stored, table, stated=None, what="value"):
    '''Factor from the stored unit to the SI unit of ``table``; ``stated``: the caller's unit when the stored one is
    empty or unknown.  Returns ``(factor, record)``; refuses an empty or unknown unit nobody stated and a stated unit
    that disagrees with a known stored one.'''
    key = str(stored or "").replace(" ", "").lower()
    known = {k.lower(): v for k, v in table.items()}
    if stated is not None:
        skey = str(stated).replace(" ", "").lower()
        if skey not in known:
            raise ValueError(f"{what}: stated unit {stated!r} is not one of {sorted(table)}")
        if key in known and known[key] != known[skey]:
            raise ValueError(f"{what}: stated unit {stated!r} contradicts the stored unit {stored!r}; refused")
        return known[skey], {"stored": str(stored or ""), "used": str(stated), "source": "caller",
                             "factor": known[skey]}
    if key not in known:
        raise ValueError(f"{what}: stored unit {stored!r} is " + ("empty" if not key else "not known here")
                         + f" (known: {sorted(table)}): state it with units={{...}}; refused")
    return known[key], {"stored": str(stored), "used": str(stored), "source": "server", "factor": known[key]}


def _stated_time_axis(node, name, time_axis, what="profile fit"):
    '''``(node, record)``: the node (a profile fit, or a beam node with ``what="beam"``) with the caller's time unit
    ``time_axis = (dimension, unit)`` on that stored dimension when its stored unit is empty; a stated unit that
    contradicts a stored one is refused'''
    if time_axis is None:
        return node, None
    if not (isinstance(time_axis, (tuple, list)) and len(time_axis) == 2):
        raise ValueError("time_axis must be (dimension, unit), e.g. (1, 'ms')")
    dim, unit = time_axis
    if dim not in (0, 1) or f"dim{dim}" not in node:
        raise ValueError(f"{what} {name}: time_axis names dimension {dim!r}, which the stored node does not have")
    key = str(unit).replace(" ", "").lower()
    if key not in sf.TIME_UNITS:
        raise ValueError(f"{what} {name}: stated time unit {unit!r} is not one of {sorted(sf.TIME_UNITS)}")
    stored = str(node.get(f"dim{dim}_units", "")).replace(" ", "").lower()
    rec = {"dimension": dim, "stored": str(node.get(f"dim{dim}_units", "")), "used": str(unit), "source": "caller"}
    if stored:
        if sf.TIME_UNITS.get(stored) != sf.TIME_UNITS[key]:
            raise ValueError(f"{what} {name}: stated time unit {unit!r} contradicts the stored unit "
                             f"{node.get(f'dim{dim}_units')!r} of dimension {dim}; refused")
        return node, dict(rec, source="server")
    out = dict(node)
    out[f"dim{dim}_units"] = str(unit)
    return out, rec


def _profile_source(data, source):
    trees = sorted((data.get("profiles") or {}).keys())
    if not trees:
        raise ValueError("the discharge file holds no profile fits: fetch them with fetch_discharge(..., "
                         "profile_tree=...)")
    if source is None and len(trees) > 1:
        raise ValueError(f"the discharge file has profile fits from {trees}: name one with source=...")
    tree = source or trees[0]
    if tree not in trees:
        raise ValueError(f"the discharge file has no profile fits from {tree!r} (it has {trees})")
    return tree


def profiles_at(data, t, *, max_gap_s, nodes=("EDENSFIT", "ETEMPFIT", "ITEMPFIT"), units=None, time_axis=None,
                source=None):
    '''Fitted profiles at ``t`` [s] in SI units, on their stored radial coordinate.

    @param max_gap_s Largest spacing [s] of the two stored times around ``t`` (linear in time between them; no
    extrapolation, :func:`.fit_inputs.linear_time_coverage`)
    @param nodes Profile-fit nodes to read (:data:`PROFILE_QUANTITIES`); each must be in the file and cover ``t``
    @param units ``{node: unit}`` for nodes whose stored unit is empty or unknown (the values only)
    @param time_axis ``(dimension, unit)``, e.g. ``(1, "ms")``: the unit of the nodes' stored time dimension when the
    file states none for it (no time unit is assumed); recorded in ``coverage[node]["time_axis"]``
    @result ``{"x", "x_units", "values": {node: array}, "units": {node: record}, "coverage", "source"}``.  All nodes
    must share one radial grid ``x`` (as stored; what coordinate it is, the caller states where it is used).
    '''
    from .fit_inputs import _at_time
    data = sf._as_data(data)
    tree = _profile_source(data, source)
    units = dict(units or {})
    out = {"values": {}, "units": {}, "coverage": {}, "source": tree}
    for name in nodes:
        if name not in PROFILE_QUANTITIES:
            raise ValueError(f"unknown profile node {name!r}; known: {sorted(PROFILE_QUANTITIES)}")
        node = data["profiles"][tree].get(name)
        if not node or node.get("status") != "fetched":
            why = "not in the file" if not node else node.get("reason", "not available")
            raise ValueError(f"profile fit {name} of {tree!r}: {why}")
        node, trec = _stated_time_axis(node, name, time_axis)
        tb, how = sf.time_base(node, data)
        if tb is None:
            raise ValueError(f"profile fit {name}: no time base ({how}): state the unit of its time dimension with "
                             "time_axis=(dimension, unit), e.g. (1, 'ms'); units={...} states the values' units "
                             "only; refused")
        prof = _at_time(node, data, t, max_gap_s, name)
        if prof["coordinate"] is None:
            raise ValueError(f"profile fit {name}: no radial coordinate stored")
        quantity, table, si = PROFILE_QUANTITIES[name]
        fac, rec = unit_factor(node.get("units", ""), table, units.get(name), f"profile fit {name}")
        x = np.asarray(prof["coordinate"], float)
        if "x" in out and (x.shape != out["x"].shape or not np.array_equal(x, out["x"])):
            raise ValueError(f"profile fit {name} is on another radial grid than {nodes[0]}")
        out["x"], out["x_units"] = x, prof["coordinate_units"]
        out["values"][name] = np.asarray(prof["values"], float) * fac
        out["units"][name] = dict(rec, quantity=quantity, si=si)
        out["coverage"][name] = dict(prof["coverage"], time_axis=trec or "as stored")
    return out


def _stored_names(node):
    '''A stored array of names: as stored, or the pull's text of a nested list (:data:`.fetch._REMOTE_PULL` stores a
    non-numeric array as the text of its list), read back as an array; None when it is neither'''
    names = np.asarray(node["data"])
    if names.ndim == 0:
        try:
            names = np.asarray(ast.literal_eval(str(names)))
        except (ValueError, SyntaxError):
            return None
    return names.astype(str) if names.dtype.kind in "USO" else None


def profile_fit_points_at(data, t, *, max_gap_s, node="ITEMPFIT", units=None, time_axis=None, source=None):
    '''The input points of a profile fit at ``t`` [s] (the ``profile_fit_points`` item,
    :data:`.fetch.PROFILE_FIT_POINT_PARTS`), values in SI units, on the fit's own radial coordinate, selected by the
    time rule of :func:`profiles_at`: the stored row at ``t``, or the two rows around ``t`` at most ``max_gap_s``
    apart (the rows the fit at ``t`` is interpolated from; both are kept).  Points are not interpolated in time and
    nothing is removed: padding (non-finite entries) stays in the arrays for the caller's check to drop.

    @param max_gap_s Largest spacing [s] of the two stored times around ``t`` (as :func:`profiles_at`)
    @param node The fit whose points are read (:data:`.fetch.PROFILE_FIT_POINT_FITS`)
    @param units ``{node: unit}`` when the stored unit of the values is empty or unknown
    @param time_axis ``(dimension, unit)`` of the stored time dimension when the file states none (as
    :func:`profiles_at`)
    @param source The profile-fit tree (None: the only one)
    @result ``{"value", "sigma" (None when no uncertainty is stored), "x" (the fit's radial coordinate of each
    point), "channel" (None when no names are stored), "rows", "row_times_s", "coverage", "units", "sigma_source",
    "source", "expression", "n_stored"}``
    '''
    from .fit_inputs import linear_time_coverage
    data = sf._as_data(data)
    trees = sorted((data.get("profile_fit_points") or {}).keys())
    fetch = "fetch them with fetch_kinetic(..., profile_tree=...) or fetch_discharge(..., profile_tree=...)"
    if not trees:
        raise ValueError(f"the discharge file holds no input points of the profile fits (profile_fit_points): {fetch}")
    if source is None and len(trees) > 1:
        raise ValueError(f"the discharge file has profile-fit points from {trees}: name one with source=...")
    tree = source or trees[0]
    if tree not in trees:
        raise ValueError(f"the discharge file has no profile-fit points from {tree!r} (it has {trees}): {fetch}")
    if node not in PROFILE_QUANTITIES:
        raise ValueError(f"unknown profile node {node!r}; known: {sorted(PROFILE_QUANTITIES)}")
    parts = data["profile_fit_points"][tree].get(node) or {}
    raw = parts.get("RAWDATA")
    if not raw or raw.get("status") != "fetched":
        why = "not in the file" if not raw else raw.get("reason", "not available")
        raise ValueError(f"input points of profile fit {node} of {tree!r}: {why}; {fetch}")
    raw, trec = _stated_time_axis(raw, f"{node} input points", time_axis)
    tb, how = sf.time_base(raw, data)
    if tb is None:
        raise ValueError(f"input points of profile fit {node}: no time base ({how}): state the unit of its time "
                         "dimension with time_axis=(dimension, unit), e.g. (1, 'ms'); refused")
    v = np.asarray(raw["data"], float)
    tdim = next(ax for ax in (0, 1) if str(raw.get(f"dim{ax}_units", "")).strip().lower() in sf.TIME_UNITS)
    xdim = 1 - tdim
    if v.ndim != 2 or v.shape[0] != tb.size or f"dim{xdim}" not in raw:
        raise ValueError(f"input points of profile fit {node}: values {v.shape} are not (time {tb.size}, point) with "
                         "a stored position of each point; refused")
    x = np.asarray(raw[f"dim{xdim}"], float)
    if x.shape != v.shape:
        raise ValueError(f"input points of profile fit {node}: positions {x.shape} do not match the values "
                         f"{v.shape}; refused")
    cov = linear_time_coverage(tb, t, max_gap_s)
    if not cov["covered"]:
        raise ValueError(f"input points of profile fit {node}: do not cover t = {t} s: {cov['reason']}")
    k0, k1 = cov["bracket"]
    rows = [k0] if k0 == k1 else [k for k, w in ((k0, 1.0 - cov["weight"]), (k1, cov["weight"])) if w > 0]
    quantity, table, si = PROFILE_QUANTITIES[node]
    fac, urec = unit_factor(raw.get("units", ""), table, dict(units or {}).get(node), f"input points of {node}")
    sigma, srec = None, "no stored uncertainty"
    err = parts.get("ERROR")
    if err and err.get("status") == "fetched":
        e = np.asarray(err["data"], float)
        if e.shape != v.shape:
            raise ValueError(f"input points of profile fit {node}: stored uncertainty {e.shape} does not match the "
                             f"values {v.shape}; refused")
        sigma, srec = np.concatenate([e[k] for k in rows]) * fac, f"stored ({err.get('expression')})"
    channel = None
    ch = parts.get("CHORD")
    if ch and ch.get("status") == "fetched":
        names = _stored_names(ch)
        if names is not None and names.shape == v.shape:
            channel = np.char.strip(np.concatenate([names[k] for k in rows]))
    return {"value": np.concatenate([v[k] for k in rows]) * fac, "sigma": sigma,
            "x": np.concatenate([x[k] for k in rows]), "channel": channel, "rows": rows,
            "row_times_s": [float(tb[k]) for k in rows],
            "coverage": dict(cov, time_base=how, time_axis=trec or "as stored"),
            "units": dict(urec, quantity=quantity, si=si), "sigma_source": srec, "source": tree,
            "expression": raw.get("expression"), "n_stored": int(sum(v[k].size for k in rows))}


# =====================================================================================================
# Neutral beams
# =====================================================================================================
#: Beam gases read from the ``GAS`` node and the mass number they give.
BEAM_GASES = {"D": 2.0, "D2": 2.0, "H": 1.0, "H2": 1.0}


def _fetched(node):
    '''True when a beam node was fetched and holds at least one value'''
    return bool(node) and node.get("status") == "fetched" and np.asarray(node.get("data", [])).size > 0


def _beam_power_node(name, fields):
    '''``(node, record)``: the injected-power node of one beam, by tag (``PINJ``) or, when the tag gave nothing, by the
    source's node path (``PINJ_PATH``); when both hold data they must be the same signal (values and time axis).'''
    tag, path = fields.get("PINJ"), fields.get("PINJ_PATH")
    if _fetched(tag) and _fetched(path):
        same = (np.shape(tag["data"]) == np.shape(path["data"])
                and np.array_equal(np.asarray(tag["data"], float), np.asarray(path["data"], float))
                and np.array_equal(np.asarray(tag.get("dim0", []), float), np.asarray(path.get("dim0", []), float))
                and str(tag.get("units", "")) == str(path.get("units", ""))
                and str(tag.get("dim0_units", "")) == str(path.get("dim0_units", "")))
        if not same:
            raise ValueError(f"beam {name}: the power by tag ({tag.get('expression')}) and by node path "
                             f"({path.get('expression')}) differ; refused (state which is right by removing the other)")
        return tag, {"node": "PINJ", "expression": tag.get("expression"), "rule": "tag; node path identical"}
    if _fetched(tag):
        return tag, {"node": "PINJ", "expression": tag.get("expression"), "rule": "tag"}
    if _fetched(path):
        return path, {"node": "PINJ_PATH", "expression": path.get("expression"),
                      "rule": "node path (the tag gave no data" + ("" if tag else ": not in the file") + ")"}
    return None, None


def _beam_window(node, t, time_window, label):
    '''``(mask, record)``: the samples of a beam node within ``|time - t| <= time_window / 2``, tested in the unit
    the node's time dimension is stored in (that dimension is not converted; ``t`` and the half-window [s] are
    expressed in its unit).  Both edge samples are kept; no allowance is added.'''
    found = [(ax, str(node.get(f"dim{ax}_units", "")).strip().lower()) for ax in (0, 1) if f"dim{ax}" in node]
    times = [(ax, u) for ax, u in found if u in sf.TIME_UNITS]
    if len(times) != 1:
        raise ValueError(f"{label}: " + ("no dimension with a time unit" if not times else
                                         "two dimensions with time units") + f" (dimension units "
                         f"{[u for _, u in found]})")
    ax, u = times[0]
    ts = np.asarray(node[f"dim{ax}"], float).ravel()
    tu, hu = float(t) / sf.TIME_UNITS[u], 0.5 * float(time_window) / sf.TIME_UNITS[u]
    return np.abs(ts - tu) <= hu, {"unit": u, "t": tu, "half_width": hu}


def _beam_time_axis(node, label, t, time_axis):
    '''``(node, record)``: the unit of a beam node's time dimension (``dim0``).  ``time_axis`` stated by the caller:
    as :func:`_stated_time_axis` (``source = "caller"``; a contradicted stored unit refused).  Not stated and a unit
    stored: the node unchanged, record None (the stored unit is read; an unknown one is refused by the readers).  Not
    stated and none stored: the module's :data:`.fetch.BEAM_TIME_UNIT` (``source = "module"``), only when the slice
    time ``t`` [s] expressed in that unit lies inside the node's stored time range, ``min(dim0) <= t <= max(dim0)``
    over its finite values, edges included, no allowance; refused otherwise.'''
    from .fetch import BEAM_TIME_UNIT
    if "dim0" not in node:
        return node, None
    if time_axis is not None:
        return _stated_time_axis(node, label, (0, time_axis), what="beam")
    if str(node.get("dim0_units", "")).replace(" ", "").lower():
        return node, None
    ts = np.asarray(node["dim0"], float).ravel()
    ts = ts[np.isfinite(ts)]
    tu = float(t) / sf.TIME_UNITS[BEAM_TIME_UNIT]
    rule = "min(dim0) <= t <= max(dim0), t in the stated unit, edges included, no allowance"
    if ts.size == 0 or not (ts.min() <= tu <= ts.max()):
        raise ValueError(f"beam {label}: the file states no unit for the time dimension; in the module's unit "
                         f"{BEAM_TIME_UNIT!r} (BEAM_TIME_UNIT) the slice time {tu:.6g} lies outside the stored range "
                         + (f"[{ts.min():.6g}, {ts.max():.6g}]" if ts.size else "(no finite time)")
                         + "; refused, not guessed (state the unit with time_axis= when it is known)")
    out = dict(node)
    out["dim0_units"] = BEAM_TIME_UNIT
    return out, {"dimension": 0, "stored": "", "used": BEAM_TIME_UNIT, "source": "module",
                 "statement": "BEAM_TIME_UNIT of this module (the facility's convention for the beam tree), not "
                              "read from the file",
                 "check": {"rule": rule, "t": tu, "range": [float(ts.min()), float(ts.max())]}}


def _beam_time_axis_summary(time_axis, records):
    '''The reader's top-level ``time_axis`` entry: the caller's unit, else ``"as stored"`` when the module stated
    no unit, else what the module stated and where'''
    from .fetch import BEAM_TIME_UNIT
    if time_axis is not None:
        return time_axis
    stated = sorted(k for k, r in records.items() if isinstance(r, dict) and r.get("source") == "module")
    if not stated:
        return "as stored"
    return {"used": BEAM_TIME_UNIT, "source": "module", "where_no_unit_stored": stated,
            "statement": "BEAM_TIME_UNIT of this module, not read from the file; as stored elsewhere"}


def neutral_beams(data, t, *, time_window, geometry, min_power_w, ip_sign, units=None, source=None, time_axis=None):
    '''The beams injecting around ``t`` [s] as ``TokaMaker.sources.NeutralBeam`` objects, from the beam nodes of the
    discharge file and the caller's beam geometry.

    Power: the ``PINJ`` node fetched by its tag; when the tag holds no data, the ``PINJ_PATH`` node of the source's
    node path (files fetched before the tag was asked for hold only this one, stored as ``PINJ``); when both hold data
    they must be identical, else the beam is refused.  Full energy: the time-dependent ``VBEAM``; when ``VBEAM`` is
    not in the file or holds no values, the source's stored scalar ``NBVAC_SCALAR``.  The node and the rule used are
    recorded per beam.

    @param time_window Full window [s]: the injected power is the mean of the power samples within
    ``|time - t| <= time_window / 2``, the full energy the mean ``VBEAM`` [V -> eV for singly charged ions] over the
    samples of that window where the power exceeds ``min_power_w`` (or the stored value when ``VBEAM`` has no time
    axis; or ``NBVAC_SCALAR`` as above).  The window is tested in the unit each node's time dimension is stored in
    (``t`` and the half-window expressed in that unit, the stored axis not converted); a sample exactly on either
    edge is kept
    @param geometry ``{beam name: {"tangency_radius", "source_r", "source_z" [m], "vertical_angle" [rad],
    "direction_phi" (+1: injection along +phi of the right-handed (R, phi, Z) frame, -1 along -phi), and
    "current_fractions" or "power_fractions" (three, summing to 1)}}``: the beam lines' data (not in the beam
    nodes); every beam that injects must be described
    @param min_power_w A beam whose mean power does not exceed this [W] is taken as off (stated: no default)
    @param ip_sign Sign of the plasma current (+1 along +phi): the beam's ``direction`` (+1 co-Ip) is
    ``direction_phi x ip_sign``
    @param units ``{"PINJ": unit, "VBEAM": unit, "NBVAC_SCALAR": unit}`` when the stored units are empty or unknown
    (``"PINJ"`` applies to the power node used, tag or path)
    @param time_axis Unit of the power and voltage nodes' time dimension (e.g. ``"ms"``); it wins over the module's
    :data:`.fetch.BEAM_TIME_UNIT`, which is taken only when the file states none and the slice time lies inside the
    node's time range (:func:`_beam_time_axis`); a unit that contradicts a stored one is refused; recorded per beam
    @result ``(beams, record)``; the record lists every beam with its mean power, the samples used, the power node,
    the voltage rule and the reason a beam was left out
    '''
    from OpenFUSIONToolkit.TokaMaker.sources import NeutralBeam
    data = sf._as_data(data)
    trees = sorted((data.get("beams") or {}).keys())
    if not trees:
        raise ValueError("the discharge file holds no beam nodes: fetch them with fetch_discharge(..., beam_tree=...)")
    tree = source or (trees[0] if len(trees) == 1 else None)
    if tree not in trees:
        raise ValueError(f"name the beam source: the file has {trees}")
    if ip_sign not in (1, -1, 1.0, -1.0):
        raise ValueError("ip_sign must be +1 or -1")
    if not (np.isfinite(min_power_w) and min_power_w >= 0):
        raise ValueError("min_power_w must be a finite power >= 0 [W]")
    units = dict(units or {})
    beams, rec = [], {"source": tree, "time_s": float(t), "window_s": float(time_window),
                      "min_power_w": float(min_power_w), "time_axis": None, "beams": {}}
    taxes = {}

    def timed(node, field):
        '''the node with the unit of its time dimension (dim0): the caller's, the stored one, or the module's'''
        node, trec = _beam_time_axis(node, f"{name} {field}", t, time_axis)
        taxes[f"{name} {field}"] = trec
        return node, trec

    for name, fields in sorted(data["beams"][tree].items()):
        if not isinstance(fields, dict):
            continue
        node, pnode = _beam_power_node(name, fields)
        if node is None:
            rec["beams"][name] = {"used": False, "reason": "no power node with data in the file (PINJ by tag or "
                                                           "PINJ_PATH)"}
            continue
        node, ptrec = timed(node, "PINJ")
        tb, how = sf.time_base(node, data)
        p = np.asarray(node["data"], float).ravel()
        if tb is None or tb.size != p.size:
            raise ValueError(f"beam {name}: power node {pnode['node']} has no usable time base ({how})")
        fp, prec = unit_factor(node.get("units", ""), POWER_UNITS, units.get("PINJ"), f"beam {name} PINJ")
        sel, wrec = _beam_window(node, t, time_window, f"beam {name} PINJ")
        if not np.any(sel):
            raise ValueError(f"beam {name}: no power sample within {time_window} s around {t} s")
        p = p * fp
        power = float(np.mean(p[sel]))
        r = {"power_mean_w": power, "n_samples": int(sel.sum()), "power_units": prec, "time_base": how,
             "power_node": pnode, "time_axis": ptrec or "as stored", "window_stored_unit": wrec}
        if power <= min_power_w:
            rec["beams"][name] = dict(r, used=False, reason=f"mean power {power:.4g} W <= min_power_w")
            continue
        if name not in geometry:
            raise ValueError(f"beam {name} injects ({power:.4g} W) but geometry has no entry for it")
        geo = dict(geometry[name])
        vb, vs, gas = fields.get("VBEAM"), fields.get("NBVAC_SCALAR"), fields.get("GAS")
        if _fetched(vb):
            fv, vrec = unit_factor(vb.get("units", ""), VOLTAGE_UNITS, units.get("VBEAM"), f"beam {name} VBEAM")
            v = np.asarray(vb["data"], float).ravel() * fv
            if v.size == 1:
                energy, erule = float(v[0]), "VBEAM: stored value"
            else:
                vb, _ = timed(vb, "VBEAM")
                vt, vhow = sf.time_base(vb, data)
                if vt is None or vt.size != v.size:
                    raise ValueError(f"beam {name}: VBEAM has no usable time base ({vhow})")
                on = _beam_window(vb, t, time_window, f"beam {name} VBEAM")[0] & (np.interp(vt, tb, p) > min_power_w)
                if not np.any(on):
                    raise ValueError(f"beam {name}: no VBEAM sample within the window while the beam injects")
                energy, erule = float(np.mean(v[on])), f"VBEAM: mean of {int(on.sum())} samples while injecting"
        elif _fetched(vs):
            fv, vrec = unit_factor(vs.get("units", ""), VOLTAGE_UNITS, units.get("NBVAC_SCALAR"),
                                   f"beam {name} NBVAC_SCALAR")
            v = np.asarray(vs["data"], float).ravel() * fv
            if v.size != 1:
                raise ValueError(f"beam {name}: NBVAC_SCALAR holds {v.size} values, not one")
            why = "not in the file" if not vb else ("holds no data" if vb.get("status") == "fetched" else
                                                    vb.get("reason", "not available"))
            energy, erule = float(v[0]), f"NBVAC_SCALAR: stored scalar voltage (VBEAM {why})"
        else:
            raise ValueError(f"beam {name}: neither VBEAM nor NBVAC_SCALAR holds data (the full energy is needed)")
        if not (np.isfinite(energy) and energy > 0):
            raise ValueError(f"beam {name}: full energy {energy!r} eV is not a positive number ({erule})")
        if not gas or gas.get("status") != "fetched":
            raise ValueError(f"beam {name}: GAS not in the file (the beam species is needed)")
        gname = str(np.asarray(gas["data"]).ravel()[0]).strip().strip("'\"").upper()
        if gname not in BEAM_GASES:
            raise ValueError(f"beam {name}: gas {gname!r} is not one of {sorted(BEAM_GASES)}")
        dphi = geo.pop("direction_phi", None)
        if dphi not in (1, -1):
            raise ValueError(f"beam {name}: geometry needs direction_phi = +1 or -1")
        beams.append(NeutralBeam(name=name, power=power, energy=energy, A=BEAM_GASES[gname], Z=1.0,
                                 direction=int(dphi * ip_sign), **geo))
        rec["beams"][name] = dict(r, used=True, energy_ev=energy, energy_rule=erule, voltage_units=vrec, gas=gname,
                                  direction_phi=int(dphi))
    rec["time_axis"] = _beam_time_axis_summary(time_axis, taxes)
    return beams, rec


# =====================================================================================================
# Neutral beams with the beam lines of an IMAS nbi description
# =====================================================================================================
class BeamSplitOutsideWindow(ValueError):
    '''A beam source injects in the window but its unit groups in the beam description hold no power there: the
    split of its power over the groups would need power from outside the window (:func:`beams_from_nbi_ids`).'''


def _nbi_units(path):
    '''The unit groups of an IMAS ``nbi`` description stored as HDF5 (OMAS layout ``nbi/unit/<i>/...``), in the
    order of their indices, and the description's own provenance.'''
    h5py = sf._h5py()

    def text(v):
        return v.decode("ascii", "replace") if isinstance(v, bytes) else str(v)
    units = []
    with h5py.File(path, "r") as f:
        if "nbi/time" not in f or "nbi/unit" not in f:
            raise ValueError("beam description: no nbi/time or nbi/unit (an IMAS nbi description stored as HDF5 is "
                             "read)")
        t = np.asarray(f["nbi/time"][()], float).ravel()
        for u in sorted(f["nbi/unit"].keys(), key=int):
            U = f[f"nbi/unit/{u}"]
            G = U["beamlets_group/0"]
            units.append(dict(index=int(u), name=text(U["name"][()]), Rtan=float(G["tangency_radius"][()]),
                              angle=float(G["angle"][()]), direction=int(G["direction"][()]),
                              r=float(G["position/r"][()]), z=float(G["position/z"][()]),
                              A=float(U["species/a"][()]), Z=float(U["species/z_n"][()]),
                              P=np.asarray(U["power_launched/data"][()], float),
                              E=np.asarray(U["energy/data"][()], float),
                              cf=np.asarray(U["beam_current_fraction/data"][()], float)))
        prov = {}
        for key in ("code/name", "code/version", "code/commit", "ids_properties/source", "ids_properties/comment",
                    "ids_properties/creation_date"):
            if "nbi/" + key in f:
                v = f["nbi/" + key][()]
                prov[key] = text(np.asarray(v).ravel()[0] if np.ndim(v) else v)
    return t, units, prov


def beams_from_nbi_ids(path, data, t, *, ip_sign, time_window, min_power_w, on_fraction, source=None, units=None,
                       time_axis=None):
    '''The beams injecting around ``t`` [s] as ``TokaMaker.sources.NeutralBeam`` objects: the injected power of each
    source from the discharge file's beam nodes, everything else from an IMAS ``nbi`` description of the discharge
    (``path``, HDF5 in the OMAS layout).

    Power of a source: the mean of its power node's samples within ``|time - t| <= time_window / 2`` (the power
    node by tag, else by the source's node path, both identical when both hold data, as :func:`neutral_beams`; its
    stored unit through :data:`POWER_UNITS`).  A source whose mean power does not exceed ``min_power_w`` is off.
    Unit groups of a source: the description's units named ``<source>`` or ``<source>_<suffix>``; an injecting
    source with none is refused.  The source's power is split over its groups by the ratio of the groups' mean
    ``power_launched`` within the window.  When no group of the source holds power within the window the split is
    refused (:class:`BeamSplitOutsideWindow`): power from outside the window is never used.  A group with no power
    within the window gets no beam (named in the source's ``groups_without_power``).  Per group: full energy [eV]
    and current fractions are the medians of ``energy`` and ``beam_current_fraction`` over the window's samples
    where the group's ``power_launched`` exceeds ``on_fraction`` times its largest value in the window (fractions
    normalized to sum 1); species ``a``, ``z_n``; tangency radius, source position and vertical angle of
    ``beamlets_group[0]``.

    @param ip_sign Sign of the plasma current along +phi.  Sign-dependent: a beam's ``direction`` (+1 co-Ip) is
    ``sign(beamlets_group.direction x ip_sign)``, the IMAS direction being +1 for injection counter-clockwise seen
    from above (+phi of the right-handed (R, phi, Z) frame); the toroidal field direction does not enter
    @param time_window Full window [s] (stated, no default).  The power samples are tested in the unit their time
    dimension is stored in (``t`` and the half-window expressed in that unit, the stored axis not converted); a
    sample exactly on either edge is kept
    @param min_power_w A source whose mean power does not exceed this [W] is off (stated, no default)
    @param on_fraction Fraction of a group's largest in-window power above which its samples give the energy and
    fractions (stated, no default)
    @param units ``{"PINJ": unit}`` when the power node's stored unit is empty or unknown
    @param time_axis Unit of the power node's time dimension (e.g. ``"ms"``); it wins over the module's
    :data:`.fetch.BEAM_TIME_UNIT`, which is taken only when the file states none and the slice time lies inside the
    node's time range (:func:`_beam_time_axis`); recorded per source
    @result ``(beams, record)``: per source the mean power, samples, power node, groups and their weights; the
    description's path, SHA-256 and own provenance (``code``, ``ids_properties``)
    '''
    import hashlib
    from OpenFUSIONToolkit.TokaMaker.sources import NeutralBeam
    from .fetch import BEAM_NAMES
    data = sf._as_data(data)
    trees = sorted((data.get("beams") or {}).keys())
    if not trees:
        raise ValueError("the discharge file holds no beam nodes: fetch them with fetch_discharge(..., beam_tree=...)")
    tree = source or (trees[0] if len(trees) == 1 else None)
    if tree not in trees:
        raise ValueError(f"name the beam source: the file has {trees}")
    if ip_sign not in (1, -1, 1.0, -1.0):
        raise ValueError("ip_sign must be +1 or -1")
    for nm, v in (("time_window", time_window), ("min_power_w", min_power_w), ("on_fraction", on_fraction)):
        if v is None or not (np.isfinite(v) and v >= 0):
            raise ValueError(f"{nm} must be a finite number >= 0 (stated, no default)")
    units = dict(units or {})
    with open(path, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    ti, groups, prov = _nbi_units(path)
    win = np.abs(ti - t) <= 0.5 * time_window
    beams, rec = [], {"description": {"path": str(path), "sha256": sha, "provenance": prov}, "source": tree,
                      "time_s": float(t), "window_s": float(time_window), "min_power_w": float(min_power_w),
                      "on_fraction": float(on_fraction), "time_axis": None, "sources": {},
                      "ip_sign": int(ip_sign)}
    for src in BEAM_NAMES:
        fields = data["beams"][tree].get(src) or {}
        node, pnode = _beam_power_node(src, fields)
        if node is None:
            raise ValueError(f"beam {src}: no power node with data in the file (PINJ by tag or PINJ_PATH); refused, "
                             "not taken as zero")
        node, ptrec = _beam_time_axis(node, f"{src} PINJ", t, time_axis)
        tb, how = sf.time_base(node, data)
        p = np.asarray(node["data"], float).ravel()
        if tb is None or tb.size != p.size:
            raise ValueError(f"beam {src}: power node {pnode['node']} has no usable time base ({how})")
        fp, prec = unit_factor(node.get("units", ""), POWER_UNITS, units.get("PINJ"), f"beam {src} PINJ")
        sel, wrec = _beam_window(node, t, time_window, f"beam {src} PINJ")
        if not np.any(sel):
            raise ValueError(f"beam {src}: no power sample within {time_window} s around {t} s")
        pm = float(np.mean((p * fp)[sel]))
        grp = [u for u in groups if u["name"] == src or u["name"].startswith(src + "_")]
        r = {"power_mean_w": pm, "n_samples": int(sel.sum()), "power_node": pnode, "power_units": prec,
             "time_base": how, "time_axis": ptrec or "as stored", "window_stored_unit": wrec,
             "groups": [u["name"] for u in grp]}
        rec["sources"][src] = r
        if pm <= min_power_w:
            r.update(used=False, reason=f"mean power {pm:.4g} W <= min_power_w")
            continue
        if not grp:
            raise ValueError(f"beam {src}: on ({pm:.3g} W) but absent from the beam description")
        pw = np.array([np.mean(u["P"][win]) for u in grp]) if np.any(win) else np.zeros(len(grp))
        if not pw.sum() > 0:
            raise BeamSplitOutsideWindow(
                f"beam {src}: injects {pm:.4g} W in the window, but none of its unit groups {r['groups']} in the beam "
                f"description holds power within {time_window} s around {t} s; splitting its power would need power "
                "from outside the window: refused")
        r.update(used=True, weights={})
        for u, wgt in zip(grp, pw / pw.sum()):
            r["weights"][u["name"]] = float(wgt)
            if not np.any(u["P"][win] > 0):
                r.setdefault("groups_without_power", []).append(u["name"])
                continue
            on = win & (u["P"] > on_fraction * np.max(u["P"][win]))
            E = float(np.median(u["E"][on]))
            cf = np.median(u["cf"][:, on], axis=1)
            if not (E > 1e3 and np.all(np.isfinite(cf)) and cf.sum() > 0):
                raise ValueError(f"beam group {u['name']}: no usable energy / fractions in the window")
            beams.append(NeutralBeam(name=u["name"], power=pm * wgt, energy=E, A=u["A"], Z=u["Z"],
                                     direction=int(np.sign(u["direction"] * ip_sign)),
                                     current_fractions=tuple(cf / cf.sum()), tangency_radius=u["Rtan"],
                                     source_r=u["r"], source_z=u["z"], vertical_angle=u["angle"]))
    rec["time_axis"] = _beam_time_axis_summary(time_axis, {f"{k} PINJ": r.get("time_axis") for k, r in
                                                            rec["sources"].items()})
    rec["P_total_W"] = float(sum(b.power for b in beams))
    return beams, rec


def beam_optics_from_nbi_ids(path, beams):
    '''Each beam's optics (``TokaMaker.sources.optics_from_ids``: widths, focal lengths, divergence components and
    apertures) from its unit group in the IMAS ``nbi`` description ``path`` (HDF5, OMAS layout), on the beam's own
    pencil geometry.  ``beams``: from :func:`beams_from_nbi_ids`.  ``(optics {name: BeamOptics}, record)``.'''
    from OpenFUSIONToolkit.TokaMaker.sources import optics_from_ids
    h5py = sf._h5py()

    def walk(g):
        return {k: (walk(g[k]) if hasattr(g[k], "keys") else g[k][()]) for k in g}
    out, rec = {}, {}
    with h5py.File(path, "r") as f:
        named = {}
        for u in f["nbi/unit"]:
            nm = f[f"nbi/unit/{u}"]["name"][()]
            named[nm.decode("ascii", "replace") if isinstance(nm, bytes) else str(nm)] = f[f"nbi/unit/{u}"]
        for b in beams:
            if b.name not in named:
                raise ValueError(f"beam {b.name}: no unit of that name in the beam description")
            U = named[b.name]
            G = walk(U["beamlets_group/0"])
            G["divergence_component"] = [G["divergence_component"][k]
                                         for k in sorted(G.get("divergence_component", {}), key=int)]
            aps = [walk(U[f"aperture/{a}"]) for a in sorted(U["aperture"].keys(), key=int)] if "aperture" in U else []
            out[b.name] = optics_from_ids(G, aps, source_r=b.source_r, source_z=b.source_z,
                                          tangency_radius=b.tangency_radius, vertical_angle=b.vertical_angle)
            rec[b.name] = out[b.name].record()
    return out, dict(path=str(path), units=rec)


# =====================================================================================================
# IDA-lite profile files
# =====================================================================================================
#: Profile-fit node names (:data:`PROFILE_QUANTITIES`) and the IDA-lite variables that give them: electron density
#: and temperature, the carbon (CER) temperature taken as the ion temperature, the carbon density as the impurity
#: density, the carbon toroidal angular velocity.  Each variable's uncertainty is ``<variable>_err``.
IDA_LITE_VARIABLES = {"EDENSFIT": "n_e", "ETEMPFIT": "T_e", "ITEMPFIT": "T_12C6", "ZDENSFIT": "n_12C6",
                      "TROTFIT": "omega_tor_12C6"}
#: Dimensionless, length, electric-field and inverse-length units (factor to the SI unit).
DIMENSIONLESS_UNITS = {"-": 1.0, "1": 1.0}
LENGTH_UNITS = {"m": 1.0, "cm": 1e-2}
EFIELD_UNITS = {"v/m": 1.0, "kv/m": 1e3}
INVERSE_LENGTH_UNITS = {"1/m": 1.0, "m^-1": 1.0, "/m": 1.0}
#: Further IDA-lite quantities (:func:`ida_lite_profiles` ``quantities=``): name -> (variable, unit table, SI unit,
#: whether a grid point without a value is refused).  The effective charge is a profile like n_e (no missing point
#: is accepted); the producing equilibrium's q and midplane major radius and the midplane E_r and d psi_N/dR are
#: returned as stored, a point without a value (the file's fill value) kept as NaN and counted.
IDA_LITE_QUANTITIES = {"zeff": ("Zeff", DIMENSIONLESS_UNITS, "-", True),
                       "q": ("q", DIMENSIONLESS_UNITS, "-", False),
                       "midplane_radius": ("Rmaj_midplane", LENGTH_UNITS, "m", False),
                       "e_r": ("E_r", EFIELD_UNITS, "V/m", False),
                       "dpsin_dr": ("dPsiN_dR_midplane", INVERSE_LENGTH_UNITS, "1/m", False)}
#: Raw measurement points of an IDA-lite file (:func:`ida_lite_profiles` ``raw_points=``): profile-fit name ->
#: (value variable, its uncertainty, its psi_N positions): the charge-exchange (CER) carbon density and temperature
#: points the file's fits were made to, one row per stored time, padded with fill values.
IDA_LITE_RAW_POINTS = {"ZDENSFIT": ("raw_n_12C6", "raw_n_12C6_err", "psin_n_12C6"),
                       "ITEMPFIT": ("raw_T_12C6", "raw_T_12C6_err", "psin_T_12C6")}
#: Magnitude above which a stored value is a netCDF fill marker, not data (a file convention).
FILL_ABS_MIN = 1e30


def _ida_attr(ds, key):
    v = ds.attrs.get(key)
    if v is None:
        return ""
    if isinstance(v, bytes):
        return v.decode("ascii", "replace")
    v = np.asarray(v)
    return str(v.ravel()[0].decode("ascii", "replace") if v.dtype.kind == "S" else v.ravel()[0]) if v.size else ""


def ida_lite_profiles(path, t, *, time_unit, max_gap_s=None, max_offset_s=None,
                      nodes=("EDENSFIT", "ETEMPFIT", "ITEMPFIT"), units=None, quantities=(), raw_points=()):
    '''Fitted profiles at ``t`` [s] in SI units from an IDA-lite profile file (netCDF-4, read as HDF5), on its
    ``psi_n`` grid, in the form of :func:`profiles_at`.

    The file's direct layout is read: one ``psi_n`` grid, ``time`` (one or more times) and per variable an array
    (time, psi_n) with a ``unit`` attribute and its ``<variable>_err``; a 3-D (posterior-sample) layout is refused.
    Variables are those of :data:`IDA_LITE_VARIABLES`; their units go through this module's unit tables (an empty or
    unknown unit is refused unless stated in ``units``).  Grid points the file holds as NaN (its fill value) are
    refused, not filled.

    @param time_unit Unit of the file's ``time`` variable (``"ms"`` or ``"s"``; stated, the file stores none)
    @param max_gap_s Linear in time between the two stored times around ``t`` at most this far apart
    (:func:`.fit_inputs.linear_time_coverage`)
    @param max_offset_s Otherwise the stored time nearest ``t`` when it is at most this far from ``t`` (a file of one
    window holds one time, its window center), a tie to the earlier time (:func:`.fit_inputs.nearest_stored_time`);
    at least one of the two is required, neither has a default
    @param nodes Profile-fit names to read (:data:`IDA_LITE_VARIABLES`)
    @param units ``{node: unit}`` for variables whose stored unit is empty or unknown (also ``{quantity: unit}`` for
    ``quantities``)
    @param quantities Further quantities to read (:data:`IDA_LITE_QUANTITIES`): ``"zeff"`` (the file's effective
    charge, a profile: a missing point is refused), ``"q"``, ``"midplane_radius"``, ``"e_r"``, ``"dpsin_dr"`` (as
    stored; a missing point stays NaN and is counted in ``quantity_units[name]["n_missing"]``)
    @param raw_points Raw measurement points to read (:data:`IDA_LITE_RAW_POINTS`: ``"ZDENSFIT"``, ``"ITEMPFIT"``),
    at the one stored time the slice uses (a slice between two stored times is refused for them: points are not
    interpolated in time); padding removed (non-finite values or positions and fill values); an uncertainty that is
    non-finite or a fill value is NaN; a file without the three variables gives None, with the reason recorded
    @result ``{"x", "x_units", "coordinate": "psi_n", "values": {node: array}, "errors": {node: array},
    "units": {node: record}, "coverage", "source", "variables": {node: variable}, "sha256", "time_window"}``
    (``time_window``: the file's averaging windows as stored, when it has them), and with ``quantities``:
    ``"quantities": {name: array}``, ``"quantity_errors"``, ``"quantity_units"``; with ``raw_points``:
    ``"raw_points": {node: {"value", "sigma", "psi_N", "units"} or None}``.  When the slice uses one stored time
    (index ``"time_index"``), ``"slice_window"`` is that time's averaging window ``(start, end)`` as stored (the file
    states no unit for it).  When the nearest stored time is taken (``max_offset_s``), ``"time_choice"`` records it:
    ``{"stored_time_s", "offset_s", "tie", "rule", "max_offset_s", "neighbors_s"}``.
    '''
    import hashlib
    from .fit_inputs import TIE_ROUNDOFF_S, linear_time_coverage, nearest_stored_time
    h5py = sf._h5py()
    if max_gap_s is None and max_offset_s is None:
        raise ValueError("ida_lite_profiles: state max_gap_s and/or max_offset_s (no default)")
    tkey = str(time_unit).replace(" ", "").lower()
    if tkey not in sf.TIME_UNITS:
        raise ValueError(f"ida_lite_profiles: time_unit {time_unit!r} is not one of {sorted(sf.TIME_UNITS)}")
    units = dict(units or {})
    with open(path, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    out = {"values": {}, "errors": {}, "units": {}, "coverage": {}, "variables": {}, "coordinate": "psi_n",
           "x_units": "", "sha256": sha, "source": "IDA-lite profile file"}
    with h5py.File(path, "r") as f:
        for need in ("psi_n", "time"):
            if need not in f:
                raise ValueError(f"IDA-lite file: no '{need}' variable")
        x = np.asarray(f["psi_n"][...], float)
        times = np.asarray(f["time"][...], float).ravel() * sf.TIME_UNITS[tkey]
        if x.ndim != 1:
            raise ValueError(f"IDA-lite file: psi_n has shape {x.shape}; only the direct layout (one psi_n grid) "
                             "is read")
        if times.size == 0 or np.any(np.diff(times) <= 0):
            raise ValueError("IDA-lite file: time is empty or not strictly increasing")
        cov = None
        if max_gap_s is not None:
            cov = linear_time_coverage(times, t, max_gap_s)
        if (cov is None or not cov["covered"]) and max_offset_s is not None:
            k, best, tie = nearest_stored_time(times, t)
            off = float(times[k] - t)
            rule = (f"nearest stored time, {abs(off):.4g} s from t (at most {max_offset_s:g} s); a tie (distances "
                    f"equal within {TIE_ROUNDOFF_S:g} s) to the earlier time")
            cov = ({"covered": True, "bracket": [k, k], "weight": 0.0, "offset_s": off, "rule": rule}
                   if best <= max_offset_s + 1e-12 else
                   {"covered": False, "reason": f"nearest stored time {best:.4g} s from t > {max_offset_s:g} s"
                    + ("" if cov is None else f"; {cov['reason']}")})
            if cov["covered"]:
                out["time_choice"] = {"stored_time_s": float(times[k]), "offset_s": off, "tie": tie, "rule": rule,
                                      "max_offset_s": float(max_offset_s),
                                      "neighbors_s": [float(times[k - 1]) if k > 0 else None,
                                                      float(times[k + 1]) if k + 1 < times.size else None]}
        if not cov["covered"]:
            raise IdaLiteNotCovered(f"IDA-lite file does not cover t = {t} s: {cov['reason']}")
        k0, k1 = cov["bracket"]
        w = cov["weight"]
        if "time_win_start" in f and "time_win_end" in f:
            out["time_window"] = {"start": np.asarray(f["time_win_start"][...], float).ravel().tolist(),
                                  "end": np.asarray(f["time_win_end"][...], float).ravel().tolist(),
                                  "units": "as stored (the file states none; recorded only, not used)"}
        for name in nodes:
            if name not in IDA_LITE_VARIABLES:
                raise ValueError(f"no IDA-lite variable for {name!r}; known: {sorted(IDA_LITE_VARIABLES)}")
            var = IDA_LITE_VARIABLES[name]
            if var not in f:
                raise ValueError(f"IDA-lite file: no variable {var!r} (for {name})")
            quantity, table, si = PROFILE_QUANTITIES[name]
            fac, rec = unit_factor(_ida_attr(f[var], "unit"), table, units.get(name), f"IDA-lite {var}")
            vals = {}
            for key in (var, var + "_err"):
                if key not in f:
                    if key == var:
                        raise ValueError(f"IDA-lite file: no variable {key!r}")
                    continue
                a = np.asarray(f[key][...], float)
                if a.ndim != 2 or a.shape != (times.size, x.size):
                    raise ValueError(f"IDA-lite {key}: shape {a.shape}, expected (time, psi_n) = "
                                     f"{(times.size, x.size)} (a 3-D sample layout is not read)")
                v = (1.0 - w) * a[k0] + w * a[k1]
                if not np.all(np.isfinite(v)):
                    raise ValueError(f"IDA-lite {key}: {int(np.sum(~np.isfinite(v)))} grid points hold no value "
                                     "(fill value) at the slice; refused (not filled)")
                vals[key] = v * fac
            if var + "_err" in f and _ida_attr(f[var + "_err"], "unit") not in ("", _ida_attr(f[var], "unit")):
                raise ValueError(f"IDA-lite {var}_err: unit differs from {var}'s")
            out["values"][name] = vals[var]
            if var + "_err" in vals:
                out["errors"][name] = vals[var + "_err"]
            out["units"][name] = dict(rec, quantity=quantity, si=si)
            out["variables"][name] = var
            out["coverage"][name] = dict(cov, time_axis={"used": str(time_unit), "source": "caller"})
        k_one = k0 if w == 0.0 else (k1 if w == 1.0 else None)    # the one stored time the slice uses, if any
        if k_one is not None:
            out["time_index"] = int(k_one)
            if "time_window" in out:
                out["slice_window"] = (out["time_window"]["start"][k_one], out["time_window"]["end"][k_one])
        if quantities:
            out.update(quantities={}, quantity_errors={}, quantity_units={})
        for name in quantities:
            if name not in IDA_LITE_QUANTITIES:
                raise ValueError(f"no IDA-lite quantity {name!r}; known: {sorted(IDA_LITE_QUANTITIES)}")
            var, table, si, refuse_missing = IDA_LITE_QUANTITIES[name]
            if var not in f:
                raise ValueError(f"IDA-lite file: no variable {var!r} (for {name})")
            fac, rec = unit_factor(_ida_attr(f[var], "unit"), table, units.get(name), f"IDA-lite {var}")
            vals = {}
            for key in (var, var + "_err"):
                if key not in f:
                    continue
                a = np.asarray(f[key][...], float)
                if a.ndim != 2 or a.shape != (times.size, x.size):
                    raise ValueError(f"IDA-lite {key}: shape {a.shape}, expected (time, psi_n) = "
                                     f"{(times.size, x.size)} (a 3-D sample layout is not read)")
                v = (1.0 - w) * a[k0] + w * a[k1]
                if refuse_missing and not np.all(np.isfinite(v)):
                    raise ValueError(f"IDA-lite {key}: {int(np.sum(~np.isfinite(v)))} grid points hold no value "
                                     "(fill value) at the slice; refused (not filled)")
                vals[key] = v * fac
            if var + "_err" in f and _ida_attr(f[var + "_err"], "unit") not in ("", _ida_attr(f[var], "unit")):
                raise ValueError(f"IDA-lite {var}_err: unit differs from {var}'s")
            out["quantities"][name] = vals[var]
            if var + "_err" in vals:
                out["quantity_errors"][name] = vals[var + "_err"]
            out["quantity_units"][name] = dict(rec, variable=var, si=si,
                                               n_missing=int(np.sum(~np.isfinite(vals[var]))))
        if raw_points:
            out["raw_points"] = {}
            if k_one is None:
                raise ValueError("IDA-lite raw points belong to one stored time; the slice lies between two "
                                 f"(weight {w:.4g}): use max_offset_s (the nearest stored time) to read them; refused")
        for name in raw_points:
            if name not in IDA_LITE_RAW_POINTS:
                raise ValueError(f"no IDA-lite raw points for {name!r}; known: {sorted(IDA_LITE_RAW_POINTS)}")
            val, err, pos = IDA_LITE_RAW_POINTS[name]
            absent = [n for n in (val, err, pos) if n not in f]
            if absent:
                out["raw_points"][name] = None
                out.setdefault("raw_points_absent", {})[name] = f"the file has no {absent}"
                continue
            fac, rec = unit_factor(_ida_attr(f[val], "unit"), PROFILE_QUANTITIES[name][1], units.get(name),
                                   f"IDA-lite {val}")
            if _ida_attr(f[err], "unit") not in ("", _ida_attr(f[val], "unit")):
                raise ValueError(f"IDA-lite {err}: unit differs from {val}'s")
            v, e, p = (np.asarray(f[n][k_one], float).ravel() for n in (val, err, pos))
            with np.errstate(invalid="ignore"):
                ok = np.isfinite(v) & np.isfinite(p) & (np.abs(v) < FILL_ABS_MIN) & (np.abs(p) < FILL_ABS_MIN)
                e = np.where(np.isfinite(e) & (np.abs(e) < FILL_ABS_MIN), e, np.nan)
            out["raw_points"][name] = {"value": v[ok] * fac, "sigma": e[ok] * fac, "psi_N": p[ok],
                                       "units": dict(rec, si=PROFILE_QUANTITIES[name][2]),
                                       "variables": (val, err, pos), "n_stored": int(v.size)}
    out["x"] = x
    return out


#: Methods of :func:`profile_on_grid`: ``"pchip"`` (the default) and ``"linear"`` (the earlier resample, kept for
#: one arm of the resolution study).
PROFILE_RESAMPLE_METHODS = ("pchip", "linear")


def profile_on_grid(x, grid, values, what, method="pchip"):
    '''Values given on ``grid`` (e.g. an IDA-lite file's psi_N) at ``x``; ``x`` outside ``grid`` (beyond 1e-9) is
    refused: no extrapolation.

    ``method="pchip"`` (default): the shape-preserving piecewise cubic Hermite interpolant (scipy
    ``PchipInterpolator``) through the file's own finite points; between two points it stays between their values
    (no overshoot: a non-negative profile or uncertainty stays non-negative), and at a point of the file it returns
    that point's value exactly.  Where the file holds no value (not finite), the result holds none either, at the
    same ``x`` as the linear resample (no gap is bridged).  ``method="linear"``: linear interpolation
    (``np.interp``), the earlier resample.'''
    x = np.asarray(x, float)
    grid = np.asarray(grid, float)
    if method not in PROFILE_RESAMPLE_METHODS:
        raise ValueError(f"{what}: method must be one of {PROFILE_RESAMPLE_METHODS}, not {method!r}")
    if np.any(x < grid[0] - 1e-9) or np.any(x > grid[-1] + 1e-9):
        raise ValueError(f"{what}: outside the file's grid: refused")
    lin = np.interp(x, grid, values)
    if method == "linear":
        return lin
    from scipy.interpolate import PchipInterpolator
    values = np.asarray(values, float)
    if grid.ndim != 1 or values.shape != grid.shape or np.any(np.diff(grid) <= 0):
        raise ValueError(f"{what}: the file's grid is not strictly increasing with one value per point: refused")
    ok = np.isfinite(values)
    if np.sum(ok) < 2:
        raise ValueError(f"{what}: fewer than two finite points in the file: refused")
    out = PchipInterpolator(grid[ok], values[ok], extrapolate=False)(np.clip(x, grid[0], grid[-1]))
    k = np.clip(np.searchsorted(grid, x), 0, grid.size - 1)
    at = grid[k] == x                                    # the file's own points: their values exactly
    out[at] = values[k[at]]
    out[np.isnan(lin)] = np.nan
    return out


def ida_lite_zeff_inputs(profiles, x, *, slice_time, thresholds, label=None, method="pchip"):
    '''The effective-charge candidates and rule of the checked-source Z_eff rule
    (``TokaMaker.kinetic.zeff_sources``, ``zeff_source="checked"``) from an IDA-lite read
    (:func:`ida_lite_profiles` with ``nodes`` holding ``"ZDENSFIT"``, ``quantities`` holding ``"zeff"`` and
    ``"q"``, and ``raw_points`` holding ``"ZDENSFIT"`` when the file has them), on the fit's psi_N grid ``x``
    (:func:`profile_on_grid` with ``method``, the values and their uncertainties alike).

    Candidates: ``"cer_carbon"`` (kind ``"impurity_density"``: the carbon density with its uncertainty and the raw
    carbon-density points as ``fit_points``) and ``"vb_zeff"`` (kind ``"zeff"``: the file's effective charge with its
    uncertainty).  The rule carries ``slice_time`` [s], the caller's ``thresholds`` (e.g.
    ``KINETIC_DEFAULTS["zeff_thresholds"]["value"]``), ``|q|`` on ``x`` and, when the file states one, the slice's
    averaging window as stored.

    @result ``(candidates, rule)``: the ``zeff_candidates`` and ``zeff_rule`` of ``assemble_kinetic_inputs``
    '''
    g = profiles["x"]
    lab = label or "IDA-lite file"
    for need, where in (("ZDENSFIT", "values"), ("zeff", "quantities"), ("q", "quantities")):
        if need not in (profiles.get(where) or {}):
            raise ValueError(f"ida_lite_zeff_inputs: the read has no {need!r} in {where!r}")
    cands = {"cer_carbon": dict(kind="impurity_density",
                                value=profile_on_grid(x, g, profiles["values"]["ZDENSFIT"], "n_12C6", method),
                                provenance=f"{lab} n_12C6"),
             "vb_zeff": dict(kind="zeff", value=profile_on_grid(x, g, profiles["quantities"]["zeff"], "Zeff", method),
                             provenance=f"{lab} Zeff")}
    if "ZDENSFIT" in profiles.get("errors", {}):
        cands["cer_carbon"]["sigma"] = profile_on_grid(x, g, profiles["errors"]["ZDENSFIT"], "n_12C6 sigma", method)
    if "zeff" in profiles.get("quantity_errors", {}):
        cands["vb_zeff"]["sigma"] = profile_on_grid(x, g, profiles["quantity_errors"]["zeff"], "Zeff sigma", method)
    raw = (profiles.get("raw_points") or {}).get("ZDENSFIT")
    if raw is not None:
        cands["cer_carbon"]["fit_points"] = dict(value=raw["value"], sigma=raw["sigma"], psi_N=raw["psi_N"],
                                                 label=f"{lab} raw impurity-density points")
    rule = dict(slice_time=slice_time, thresholds=dict(thresholds),
                q=np.abs(profile_on_grid(x, g, profiles["quantities"]["q"], "q", method)))
    if profiles.get("slice_window") is not None:
        rule["slice_window"] = tuple(profiles["slice_window"])
    return cands, rule


def ida_lite_mse_er(profiles, label=None):
    '''The E_r table of the MSE correction (``mse_er=dict(er=...)`` of :func:`.fit_inputs.kinetic_inputs`) from an
    IDA-lite read with ``quantities`` holding ``"e_r"`` and ``"dpsin_dr"``: the file's psi_N, E_r and d psi_N/dR at
    the outboard midplane at the points where all three hold a value.'''
    q = profiles.get("quantities") or {}
    if "e_r" not in q or "dpsin_dr" not in q:
        raise ValueError("ida_lite_mse_er: read the file with quantities=('e_r', 'dpsin_dr', ...)")
    g = np.asarray(profiles["x"], float)
    m = np.isfinite(g) & np.isfinite(q["e_r"]) & np.isfinite(q["dpsin_dr"])
    return dict(psi_n=g[m], e_r=q["e_r"][m], dpsin_dr=q["dpsin_dr"][m],
                source=(label or "IDA-lite file") + " E_r and dpsi_N/dR at the outboard midplane")


def ida_lite_midplane_radius(profiles, label=None):
    '''``(psi_N, R, label)`` of the producing equilibrium's outboard-midplane major radius from an IDA-lite read with
    ``quantities`` holding ``"midplane_radius"``: the file's grid up to and including the first point beyond
    psi_N = 1 (the ``midplane_radius`` argument of ``assemble_kinetic_inputs``).'''
    q = profiles.get("quantities") or {}
    if "midplane_radius" not in q:
        raise ValueError("ida_lite_midplane_radius: read the file with quantities=('midplane_radius', ...)")
    g = np.asarray(profiles["x"], float)
    n_in = int(np.searchsorted(g, 1.0, side="right")) + 1
    return g[:n_in], q["midplane_radius"][:n_in], (label or "IDA-lite file") + " Rmaj_midplane"


class IdaLiteNotCovered(ValueError):
    '''The IDA-lite file does not cover the slice time (:func:`ida_lite_profiles`).'''


# =====================================================================================================
# Radial electric field and the E_r correction of the MSE angles
# =====================================================================================================
#: A table's first node lies at the magnetic axis when its psi_N is below this (the files put the axis at 0 or at a
#: float32 near-zero).
ER_AXIS_PSI_N = 1.0e-6
#: The rule of :func:`er_ratio_table` for the axis node (recorded with every E_r correction).
ER_AXIS_RULE = ("axis node (psi_N[0] < 1e-6): the ratio E_r,mid / (dpsi_N/dR)_mid = -dPhi/dpsi_N is not formed from "
                "its own values (both vanish at the magnetic axis, where grad psi = 0); it takes the ratio of the "
                "next node (constant over the first interval); the table values are not changed")


def er_ratio_table(er):
    r'''The flux function ``-dPhi/dpsi_N = E_r,mid / (d psi_N/dR)_mid`` on the nodes of an ``E_r`` table, and the
    record of the axis-node rule.

    ``E_r`` and ``(d psi_N/dR)_mid`` both vanish at the magnetic axis, so their ratio is smooth but neither factor
    alone is: interpolating the two factors separately and dividing puts a pole wherever the interpolated denominator
    crosses zero (inside the first interval when the axis node holds a small negative ``d psi_N/dR``).  The ratio is
    therefore formed at the nodes and interpolated itself.  At the axis node (the first node, when its ``psi_N`` is
    below :data:`ER_AXIS_PSI_N`) the ratio is the limit of a 0/0 and the node's own values do not give it: it takes
    the ratio of the next node (:data:`ER_AXIS_RULE`).  Every other node needs ``d psi_N/dR > 0`` (``psi_N``
    increases outward along the outboard midplane); a node without it is refused, not repaired.

    @param er ``{"psi_n", "e_r", "dpsin_dr"}`` on strictly increasing ``psi_n`` (at least two nodes)
    @result ``(psi_n, ratio, record)``: the ratio [V] on the table's nodes and ``{"rule", "n_axis_nodes",
    "axis_node": {"psi_n", "e_r", "dpsin_dr", "ratio_used"} or None}``
    '''
    x, e, d = (np.asarray(er[k], float) for k in ("psi_n", "e_r", "dpsin_dr"))
    if x.ndim != 1 or x.size < 2 or np.any(np.diff(x) <= 0) or e.shape != x.shape or d.shape != x.shape:
        raise ValueError("er: psi_n strictly increasing, e_r and dpsin_dr on it")
    if not (np.all(np.isfinite(x)) and np.all(np.isfinite(e)) and np.all(np.isfinite(d))):
        raise ValueError("er: psi_n, e_r and dpsin_dr must be finite")
    axis = bool(x[0] < ER_AXIS_PSI_N)
    k0 = 1 if axis else 0
    bad = np.flatnonzero(d[k0:] <= 0.0) + k0
    if bad.size:
        raise ValueError(f"er: d psi_N/dR at the outboard midplane must be > 0 off the magnetic axis; "
                         f"{bad.size} node(s) are not (psi_N {[round(float(v), 6) for v in x[bad]]}, "
                         f"d psi_N/dR {[float(v) for v in d[bad]]}): no E_r ratio there; refused")
    ratio = np.empty_like(x)
    ratio[k0:] = e[k0:] / d[k0:]
    node = None
    if axis:
        ratio[0] = ratio[1]
        node = {"psi_n": float(x[0]), "e_r": float(e[0]), "dpsin_dr": float(d[0]), "ratio_used": float(ratio[1])}
    return x, ratio, {"rule": ER_AXIS_RULE, "n_axis_nodes": int(axis), "axis_node": node,
                      "interpolated": "the ratio E_r,mid / (dpsi_N/dR)_mid, linear in psi_N"}


def mse_er_on_chords(r, z, active, er, *, psi_n_of_rz, field_of_rz, max_dropped, dr=1.0e-4):
    r'''The electric field ``(E_R, E_Z)`` and the magnetic field at the MSE chords.

    The electric field is a flux function times ``grad psi`` (``E = -dPhi/dpsi grad psi``), so its R and Z components
    at a chord at flux ``psi_N`` are the outboard-midplane value ``E_r,mid`` at the same flux scaled by the
    derivatives of ``psi_N``::

        E_R(chord) = E_r,mid(psi_N) (d psi_N/dR)(chord) / (d psi_N/dR)_mid(psi_N)
        E_Z(chord) = E_r,mid(psi_N) (d psi_N/dZ)(chord) / (d psi_N/dR)_mid(psi_N)

    ``psi_N`` increases outward whatever the sign of the flux, and ``E_r,mid`` is the lab field at the outboard
    midplane, so neither component depends on the directions of the current and the toroidal field.  ``E_R`` is
    positive outward along R and ``E_Z`` positive upward (the frame of the MSE coefficients).

    (B. W. Rice et al., Phys. Rev. Lett. 79, 2694 (1997)).  The flux function ``E_r,mid / (d psi_N/dR)_mid`` is
    interpolated linearly in ``psi_N`` from its values at the table's nodes, with the axis-node rule of
    :func:`er_ratio_table` (recorded as ``"ratio"``).  ``(d psi_N / dR)`` and ``(d psi_N / dZ)`` at the chord are
    central differences of ``psi_n_of_rz`` with step ``dr`` [m].

    @param r, z Chord positions [m]; ``active``: the chords to evaluate (valid and weighted)
    @param er ``{"psi_n", "e_r", "dpsin_dr"}``: ``E_r`` [V/m] at the outboard midplane and ``d psi_N / dR`` [1/m]
    there, on increasing ``psi_n`` (e.g. :func:`ida_lite_mse_er`)
    @param psi_n_of_rz, field_of_rz The equilibrium's ``psi_N(R, Z)`` and field ``(B_R, B_phi, B_Z)(R, Z)`` [T],
    shape (n, 3), signed in the right-handed (R, phi, Z) frame of the MSE coefficients (e.g. a g-file geometry's
    ``psi_n_of_rz`` and ``field``, ``TokaMaker.kinetic.gfile_geometry``)
    @param max_dropped Most active chords that may lie outside the ``E_r`` table or the plasma (``psi_N`` outside
    ``[psi_n[0], min(psi_n[-1], 1)]``): those are dropped, and more than this refuses (stated: no default)
    @result ``{"E_R", "E_Z", "B": (n, 3), "psi_n", "dropped": [indices], "evaluated": [indices], "ratio": record of
    :func:`er_ratio_table`}``
    '''
    r, z = np.asarray(r, float), np.asarray(z, float)
    active = np.asarray(active, bool)
    x, ratio, rrec = er_ratio_table(er)
    if int(max_dropped) != max_dropped or max_dropped < 0:
        raise ValueError("max_dropped must be a whole number >= 0")
    pn = np.full(r.shape, np.nan)
    dpdr = np.full(r.shape, np.nan)
    dpdz = np.full(r.shape, np.nan)
    if np.any(active):
        ra, za = r[active], z[active]
        pn[active] = np.asarray(psi_n_of_rz(ra, za), float)
        dpdr[active] = (np.asarray(psi_n_of_rz(ra + dr, za), float)
                        - np.asarray(psi_n_of_rz(ra - dr, za), float)) / (2.0 * dr)
        dpdz[active] = (np.asarray(psi_n_of_rz(ra, za + dr), float)
                        - np.asarray(psi_n_of_rz(ra, za - dr), float)) / (2.0 * dr)
    inside = (active & np.isfinite(pn) & np.isfinite(dpdr) & np.isfinite(dpdz) & (pn >= x[0])
              & (pn <= min(x[-1], 1.0)))
    dropped = np.flatnonzero(active & ~inside)
    if dropped.size > max_dropped:
        raise ValueError(f"MSE E_r correction: {dropped.size} active chords lie outside the E_r table or the plasma "
                         f"(psi_N {[None if not np.isfinite(v) else round(float(v), 4) for v in pn[dropped]]}; table "
                         f"{x[0]:.4g}..{min(x[-1], 1.0):.4g}), more than max_dropped = {max_dropped}; refused")
    E, EZ = np.full(r.shape, np.nan), np.full(r.shape, np.nan)
    B = np.full(r.shape + (3,), np.nan)
    f = np.interp(pn[inside], x, ratio)
    E[inside], EZ[inside] = f * dpdr[inside], f * dpdz[inside]
    if np.any(inside):
        B[inside] = np.asarray(field_of_rz(r[inside], z[inside]), float).reshape(-1, 3)
    return {"E_R": E, "E_Z": EZ, "B": B, "psi_n": pn, "dropped": [int(i) for i in dropped],
            "evaluated": [int(i) for i in np.flatnonzero(inside)], "ratio": rrec}


def er_correct_mse(slice_tables, er, *, psi_n_of_rz, field_of_rz, max_dropped, dr=1.0e-4, er_source=""):
    '''The slice's MSE angles with the electric-field effect removed, as a new :class:`.tables.SliceTables` whose
    MSE table states ``er_corrected=True`` (the input is not changed).

    ``E_R``, ``E_Z`` and the field at the active chords come from :func:`mse_er_on_chords`; the correction itself is
    the kinetic package's ``kinetic.diagnostics.mse_er_correction`` with both components (``E_R`` through ``c3`` and
    ``c7``, ``E_Z`` through ``c8``, the EFIT ``A6``) on the chords' ``tan(gamma)`` and IMAS coefficients.  The
    correction is evaluated once, on the geometry and field given here (the anchor g-file in
    :func:`.fit_inputs.kinetic_inputs`), and stored: a fit scores these corrected angles and does not evaluate the
    correction again on its own equilibrium.  Chords dropped by the ``max_dropped`` rule get weight 0 (named in the
    record).  The table must state ``er_corrected=False``: data already corrected are refused.

    @param er_source Where ``er`` came from (recorded)
    @result :class:`.tables.SliceTables`; ``tables["mse"].meta["er_correction"]`` is the record
    '''
    st = copy.deepcopy(slice_tables)
    t = st.tables.get("mse")
    if t is None:
        raise ValueError("the slice tables have no MSE group")
    if t.meta.get("er_corrected") is not False:
        raise ValueError("the MSE table does not state er_corrected=False: correcting it would count E_r twice "
                         "(build the tables with er_corrected=False for uncorrected angles)")
    active = np.asarray(t.valid, bool) & (np.asarray(t.weight, float) > 0)
    if t.meta.get("quantity") != "tan":
        raise ValueError("the MSE table does not hold tan(gamma) (meta['quantity'] = 'tan')")
    ch = mse_er_on_chords(t.geometry["r"], t.geometry["z"], active, er, psi_n_of_rz=psi_n_of_rz,
                          field_of_rz=field_of_rz, max_dropped=max_dropped, dr=dr)
    ev = np.asarray(ch["evaluated"], int)
    tan_raw = np.asarray(t.measured, float).copy()
    meas = tan_raw.copy()
    coef = np.asarray(t.geometry["coefficients"], float)
    from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import mse_er_correction
    nofield = ev[~(np.isfinite(ch["E_R"][ev]) & np.isfinite(ch["E_Z"][ev]) & np.all(np.isfinite(ch["B"][ev]), axis=1))]
    if nofield.size:
        raise ValueError(f"MSE E_r correction: non-finite E_R, E_Z or field at chords "
                         f"{[t.labels[i] for i in nofield]}")
    meas[ev] = mse_er_correction(tan_raw[ev], coef[ev], ch["B"][ev], ch["E_R"][ev], ch["E_Z"][ev],
                                 quantity="tan_polarisation_angle")
    if np.any(~np.isfinite(meas[ev])):
        bad = [t.labels[i] for i in ev[~np.isfinite(meas[ev])]]
        raise ValueError(f"MSE E_r correction: no corrected angle for chords {bad} (a zero denominator of the "
                         "correction, c0 - c4 tan(gamma) or the corrected one)")
    valid, weight = np.asarray(t.valid, bool).copy(), np.asarray(t.weight, float).copy()
    valid[ch["dropped"]], weight[ch["dropped"]] = False, 0.0
    t.measured, t.valid, t.weight = meas, valid, weight
    t.meta.update(er_corrected=True, tan_gamma_uncorrected=tan_raw, er_correction={
        "applied_to": [t.labels[i] for i in ev], "dropped": [t.labels[i] for i in ch["dropped"]],
        "max_dropped": int(max_dropped), "E_R": ch["E_R"], "E_Z": ch["E_Z"], "B": ch["B"], "psi_n": ch["psi_n"],
        "er_source": er_source, "correction": "kinetic.diagnostics.mse_er_correction (E_R and E_Z)",
        "rule": ("E_R(chord) = E_r,mid(psi_N) (dpsi_N/dR)(chord) / (dpsi_N/dR)_mid(psi_N), "
                 "E_Z(chord) = E_r,mid(psi_N) (dpsi_N/dZ)(chord) / (dpsi_N/dR)_mid(psi_N)"),
        "ratio": ch["ratio"],
        "evaluated_once": ("on the geometry and field given to er_correct_mse (psi_n_of_rz, field_of_rz), before "
                           "the fit; the fit scores the stored corrected angles and does not re-evaluate the "
                           "correction on its own equilibrium")})
    return st
