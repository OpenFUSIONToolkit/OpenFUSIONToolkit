#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
'''! Measurement sets from an IMAS-style JSON dict, reduced to one time window

Reads the dense IDS JSON that OMAS and FUSE (IMASdd.jl) write, already loaded
into a Python dict (``json.load``), and averages each channel over the window
``[time - time_window / 2, time + time_window / 2]`` (seconds, inclusive).
Machine-agnostic: only IMAS data-dictionary paths are used.

**Data-dictionary version, COCOS and time base.**  The reader follows the
data dictionary of major version 3 (paths and definitions of DD 3.41.0):
COCOS 11, fixed by that dictionary, and the probe ``poloidal_angle`` measured
clockwise (:func:`..measurements.probe_direction`).  Each IDS read must state
its version in ``ids_properties.version_put.data_dictionary``, or the caller
states it (``data_dictionary="3.41.0"``); any other major version, an IDS whose
``ids_properties`` names a COCOS other than 11, and an IDS without a stated
version are refused (:class:`ImasLayoutError`).  The versions are recorded in
``meta["data_dictionary"]`` and the convention in ``meta["cocos"]``.
``ids_properties.homogeneous_time``: 0 (or absent): every signal carries its
own ``time``; 1: the IDS-level ``time`` is the time base of every signal (a
signal with a time base of its own that differs from it is refused); 2 (no
time dependence) is refused.  The value of each IDS is recorded in
``meta["homogeneous_time"]``.

Groups and their sources (IMAS DD 3.41.0 paths; units from the DD):

=================  ==============================================================
``flux_loop``      ``magnetics.flux_loop[:].flux`` [Wb], ``position[0].{r,z}``;
                   absolute fluxes (``meta``: ``coils_form = "absolute"``,
                   ``absolute_offset = 0``)
``vloop``          ``magnetics.flux_loop[:].voltage`` [V]
``bpol_probe``     ``magnetics.b_field_pol_probe[:].field`` [T] (DD3 legacy
                   ``bpol_probe`` also accepted), ``position.{r,z}``,
                   ``poloidal_angle`` -> direction (``measurements.probe_direction``),
                   ``length`` [m] -> the signed ``length`` of the probe model
``ip``             ``magnetics.ip[0]`` [A]
``diamagnetic_flux`` ``magnetics.diamagnetic_flux[0]`` [Wb]
``pf_current``     ``pf_active.coil[:].current`` [A]; ``coil_names`` = the
                   channel labels; ``meta["coil_roles"]`` from the caller
``thomson_ne/te``  ``thomson_scattering.channel[:].n_e`` [m^-3] / ``.t_e`` [eV],
                   ``position.{r,z}``
``mse``            ``mse.channel[:].polarisation_angle`` [rad],
                   ``active_spatial_resolution[:].{centre,geometric_coefficients}``
=================  ==============================================================

**Sample selection.**  A sample counts when it lies in the window, its value
and ``data_error_upper`` are finite, ``0 < data_error_upper < 1e29`` (OMAS
marks excluded channels with sigma = 1e30) and ``validity_timed`` (when
present) is >= 0.  A channel is valid when its ``validity`` (when present) is
>= 0 (DD: negative = problem / invalid) and at least ``min_samples`` samples
count.  The DD has no validity field for Thomson, coil currents, Ip or the
diamagnetic flux; for those only the per-sample rules apply.  Invalid
channels carry NaN value and sigma.

**Window reduction** (the name is recorded in ``meta["sigma_model"]`` as
``"data_error_upper+<reduction>"``):

``window_mean``      value = mean of samples; sigma = mean of their
                     ``data_error_upper``.  Not divided by sqrt(N): the
                     source sigma is treated as systematic (calibration /
                     convention), not as independent per-sample noise.
``window_sem``       sigma = sqrt(mean(err^2) / N): independent samples.
``window_spread``    sigma = sqrt(mean(err)^2 + var(values)): adds the
                     in-window variation (population variance) in quadrature.

**Flux loops.**  Only a toroidal loop at one point is modeled: a loop with
more than one ``position`` (a saddle loop) or whose ``type.index`` is given
and is not 1 (toroidal) is invalid, with NaN geometry and the reason in
``meta["invalid_reason"]``; its points are never reduced to one.

**Probe lengths.**  A probe ``length`` that is absent, non-finite or an IMAS
empty value (|length| >= 1e29) is read as 0 (a point probe) and the probe is
listed in ``meta["probe_length_absent"]``; when no probe has a length the
geometry carries none (point probes).  The length is used with the signed
convention :data:`..diagnostics.PROBE_LENGTH_CONVENTION` (recorded in
``meta["probe_length_convention"]``): a positive length lies along the probe
direction, as the data dictionary defines it.

**Coil roles.**  Building ``pf_current`` needs ``coil_roles``, a role
(:data:`..interfaces.COIL_ROLES`) for every coil channel, recorded in
``meta["coil_roles"]``: the data dictionary does not say which coils a fit
holds, fits or leaves free, and the forward solve treats a coil without a role
as free.  The labels (and ``coil_names``) must be the coil-set names of the
TokaMaker mesh.

**Channel labels.**  ``name``, else ``identifier``, else ``<group>_<index>``
(three digits), the same rule in :func:`measurements_from_imas` and
:func:`machine_from_imas`.

**MSE.**  Per sample, tan(gamma) = tan(angle) and sigma_tan =
sigma_angle (1 + tan^2) (first order); the reduction is applied to those.  The
DD has no flag for "already E_r-corrected", so ``mse_er_corrected`` must be
stated by the caller; building MSE without it is refused.  Coefficients come
from the ``active_spatial_resolution`` entry nearest the window center when
those entries carry a ``time``, else from entry 0.

**Conventions** (documented defaults; the shared list is in :mod:`..adapters`):

* sentinels: samples with ``data_error_upper >= 1e29`` (OMAS writes 1e30 for
  an excluded channel), a non-finite value or sigma, or ``validity_timed`` < 0
  are not used; a channel with no usable sample, or with ``validity`` < 0, stays
  in the group, invalid, with NaN value and sigma (the reason is in
  ``meta["invalid_reason"]`` when no sample was usable; a negative channel
  ``validity`` is not given a reason there);
* exclusions: channels named in ``exclude`` are made invalid and recorded in
  the group's ``meta["excluded"]``;
* window reduction: ``window_mean`` is the default (per-sample sigma kept,
  not divided by sqrt(N)); ``window_sem`` and ``window_spread`` are named
  alternatives; the name is recorded in ``meta["sigma_model"]``.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import numpy as np

from ..diagnostics import PROBE_LENGTH_CONVENTION
from ..interfaces import COIL_ROLES, ConstraintGroup, MeasurementSet
from ..measurements import MachineBundle, probe_direction
from . import apply_exclusions

REDUCTIONS = ("window_mean", "window_sem", "window_spread")

#: OMAS's sigma for a channel it excludes; anything at or above is "no data".
_SIGMA_EXCLUDED = 1e29
#: Magnitude at or above which a float is an IMAS empty value (the dictionary's empty float is -9e40).
_EMPTY_FLOAT = 1e29
#: Data-dictionary major versions this reader follows, and their COCOS.
DD_MAJOR_SUPPORTED = (3,)
COCOS = 11
#: The IDS each group is read from.
GROUP_IDS = {"flux_loop": "magnetics", "vloop": "magnetics", "bpol_probe": "magnetics", "ip": "magnetics",
             "diamagnetic_flux": "magnetics", "pf_current": "pf_active", "thomson_ne": "thomson_scattering",
             "thomson_te": "thomson_scattering", "mse": "mse"}
#: Reasons recorded for loops that are not modeled.
REASON_MULTI_POINT_LOOP = "flux loop with more than one position (saddle loop): not modeled"
REASON_NON_TOROIDAL_LOOP = "flux loop whose type is not toroidal (type.index != 1): not modeled"


class ImasLayoutError(ValueError):
    """An IDS dict this reader does not follow: data-dictionary version, COCOS or time base."""


def _arr(blk, key):
    v = blk.get(key)
    return None if v is None else np.asarray(v, dtype=float)


def _select(blk, t0, t1, transform=None, label="?", time_base=None):
    """(values, errors, note) of the usable samples of one quantity block.

    Arrays of one block must agree in length: ``time``, ``data``, ``data_error_upper`` (a scalar is broadcast
    to every sample) and ``validity_timed`` -- a mismatch raises.  ``time_base``: the IDS-level time of a
    homogeneous-time IDS (then the block's own ``time`` must be empty or equal to it).  ``note`` says why a block
    contributes no sample, if so.
    """
    t = _arr(blk, "time")
    if time_base is not None:
        if t is not None and t.size and not (t.shape == time_base.shape and np.array_equal(t, time_base)):
            raise ImasLayoutError(f"channel {label!r}: homogeneous_time = 1 but the signal has a time base of its own "
                                  "that differs from the IDS time")
        t = time_base
    data = _arr(blk, "data")
    err = _arr(blk, "data_error_upper")
    if data is None or t is None or data.size == 0 or t.size == 0:
        return np.empty(0), np.empty(0), "no data or no time base"
    if t.size != data.size:
        raise ValueError(f"channel {label!r}: time ({t.size}) and data ({data.size}) differ in length")
    n = data.size
    if err is None:
        return np.empty(0), np.empty(0), "no data_error_upper: channel invalid"
    if err.ndim == 0:
        err = np.full(n, float(err))
    elif err.size != n:
        raise ValueError(f"channel {label!r}: data_error_upper ({err.size}) and data ({n}) differ in length")
    ok = (t >= t0) & (t <= t1) & np.isfinite(data) & np.isfinite(err)
    ok &= (err > 0.0) & (err < _SIGMA_EXCLUDED)
    vt = _arr(blk, "validity_timed")
    if vt is not None:
        if vt.size != n:
            raise ValueError(f"channel {label!r}: validity_timed ({vt.size}) and data ({n}) differ in length")
        ok &= vt >= 0
    data, err = data[ok], err[ok]
    if transform is not None:
        data, err = transform(data, err)
    return data, err, "" if data.size else "no usable sample in the window"


def _reduce(vals, errs, reduction):
    if reduction == "window_mean":
        return vals.mean(), errs.mean()
    if reduction == "window_sem":
        return vals.mean(), np.sqrt(np.mean(errs ** 2) / vals.size)
    if reduction == "window_spread":
        return vals.mean(), np.sqrt(errs.mean() ** 2 + vals.var())
    raise ValueError(f"unknown window reduction {reduction!r}; known: {REDUCTIONS}")


def _tan_transform(angle, err):
    tg = np.tan(angle)
    return tg, err * (1.0 + tg ** 2)


def _label(name, i, e):
    """Channel label: ``name``, else ``identifier``, else ``<group>_<index>``."""
    return str(e.get("name") or e.get("identifier") or f"{name}_{i:03d}")


def _ids_conventions(ids, ids_names, data_dictionary):
    """Data-dictionary version and time base of each IDS read (module docstring); raises :class:`ImasLayoutError`."""
    versions, homog = {}, {}
    for ids_name in ids_names:
        props = ids.get(ids_name, {}).get("ids_properties") or {}
        v = (props.get("version_put") or {}).get("data_dictionary") or None
        if v is not None and data_dictionary is not None and str(v) != str(data_dictionary):
            raise ImasLayoutError(f"{ids_name}: the IDS states data dictionary {v}, the caller {data_dictionary}")
        v = v if v is not None else data_dictionary
        if v is None:
            raise ImasLayoutError(f"{ids_name}: no data-dictionary version (ids_properties.version_put."
                                  "data_dictionary); state it with data_dictionary='3.x.y'")
        try:
            major = int(str(v).strip().lstrip("v").split(".")[0])
        except ValueError:
            raise ImasLayoutError(f"{ids_name}: unreadable data-dictionary version {v!r}") from None
        if major not in DD_MAJOR_SUPPORTED:
            raise ImasLayoutError(f"{ids_name}: data dictionary {v}: this reader follows major version(s) "
                                  f"{DD_MAJOR_SUPPORTED} (COCOS {COCOS}, clockwise probe angle) only")
        cocos = props.get("cocos")
        if cocos is not None and int(cocos) != COCOS:
            raise ImasLayoutError(f"{ids_name}: ids_properties.cocos = {cocos}; this reader takes COCOS {COCOS} only")
        h = props.get("homogeneous_time")
        h = 0 if h is None else int(h)
        if h not in (0, 1):
            raise ImasLayoutError(f"{ids_name}: homogeneous_time = {h} (no time dependence) cannot be reduced to a "
                                  "time window")
        versions[ids_name], homog[ids_name] = str(v), h
    return versions, homog


def _time_base(ids, ids_name, homog):
    if homog.get(ids_name) != 1:
        return None
    t = _arr(ids.get(ids_name, {}), "time")
    if t is None or t.size == 0:
        raise ImasLayoutError(f"{ids_name}: homogeneous_time = 1 but the IDS has no time")
    return t


def _build(name, entries, qty, t0, t1, reduction, min_samples, geom_fn,
           transform=None, extra_meta=None, refuse_fn=None, time_base=None):
    labels, value, sigma, valid, nsamp = [], [], [], [], []
    reasons = {}
    geometry = {}
    for i, e in enumerate(entries):
        blk = e if qty is None else e.get(qty)
        if blk is None:
            continue
        labels.append(_label(name, i, e))
        refused = refuse_fn(e) if refuse_fn is not None else ""
        vals, errs, why = _select(blk, t0, t1, transform, labels[-1], time_base)
        if refused:
            why = refused
        if why:
            reasons[labels[-1]] = why
        ok = vals.size >= max(1, min_samples) and not refused
        v_ent = blk.get("validity") if isinstance(blk, dict) else None
        if v_ent is not None and np.ndim(v_ent) == 0 and v_ent < 0:
            ok = False
        if ok:
            v, s = _reduce(vals, errs, reduction)
        else:
            v, s = np.nan, np.nan
        value.append(v)
        sigma.append(s)
        valid.append(ok)
        nsamp.append(int(vals.size))
        for k, g in geom_fn(e).items():
            geometry.setdefault(k, []).append(g)
    if not labels:
        return None
    if len(set(labels)) != len(labels):
        raise ValueError(f"group '{name}': channel names are not unique")
    meta = {"sigma_model": f"data_error_upper+{reduction}",
            "sigma_params": {"min_samples": int(min_samples)},
            "n_samples": np.array(nsamp), "source": "imas_json"}
    if reasons:
        meta["invalid_reason"] = reasons
    meta.update(extra_meta or {})
    geometry = {k: np.array(v, dtype=float) for k, v in geometry.items()}
    return ConstraintGroup(name=name, labels=labels, measured=np.array(value),
                           sigma=np.array(sigma), valid=np.array(valid, bool),
                           geometry=geometry, meta=meta)


def _loop_refusal(e):
    """Why a flux loop is not modeled (module docstring, "Flux loops"), or ``""``."""
    pos = e.get("position", [])
    if isinstance(pos, list) and len(pos) > 1:
        return REASON_MULTI_POINT_LOOP
    typ = e.get("type")
    idx = typ.get("index") if isinstance(typ, dict) else None
    if idx is not None and int(idx) != 1:
        return REASON_NON_TOROIDAL_LOOP
    return ""


def _rz(pos):
    if isinstance(pos, list):
        pos = pos[0] if pos else {}
    return {"r": float(pos.get("r", np.nan)), "z": float(pos.get("z", np.nan))}


def _loop_geom(e):
    if _loop_refusal(e):
        return {"r": np.nan, "z": np.nan}
    return _rz(e.get("position", {}))


def _probe_length(e):
    v = e.get("length")
    try:
        v = float(v)
    except (TypeError, ValueError):
        return None
    return v if np.isfinite(v) and abs(v) < _EMPTY_FLOAT else None


def _probe_geom(e):
    g = _rz(e.get("position", {}))
    dr, dz = probe_direction(e.get("poloidal_angle", np.nan))
    g.update(direction_r=float(dr), direction_z=float(dz))
    return g


def _add_probe_lengths(geometry, meta, labels, entries):
    """The signed probe lengths (module docstring, "Probe lengths") into ``geometry`` and ``meta``."""
    lengths = [_probe_length(e) for e in entries]
    if all(v is None for v in lengths):
        meta["probe_length_absent"] = "no probe length in the source: point probes"
        return
    absent = [labels[i] for i, v in enumerate(lengths) if v is None]
    geometry["length"] = np.array([0.0 if v is None else v for v in lengths], dtype=float)
    meta["probe_length_convention"] = PROBE_LENGTH_CONVENTION
    if absent:
        meta["probe_length_absent"] = absent


def _check_roles(coil_roles, labels):
    if coil_roles is None:
        raise ValueError("pf_current: state coil_roles (coil name -> one of "
                         f"{COIL_ROLES}) for every coil channel; the data dictionary does not say which coils a fit "
                         "holds, fits or leaves free")
    roles = {str(k): str(v) for k, v in dict(coil_roles).items()}
    missing = [c for c in labels if c not in roles]
    bad = {c: r for c, r in roles.items() if r not in COIL_ROLES}
    if missing or bad:
        raise ValueError(f"pf_current: coil_roles must give one of {COIL_ROLES} for every coil channel; missing "
                         f"{missing[:5]}, unknown roles {bad}")
    return roles


def _mse_geom(time):
    def fn(e):
        res = e.get("active_spatial_resolution", [])
        if not res:
            return {"r": np.nan, "z": np.nan, "coefficients": [np.nan] * 9}
        times = [r.get("time") for r in res]
        k = 0
        if len(res) > 1 and all(t is not None for t in times):
            if time is None:
                raise ValueError("mse: the channels' active_spatial_resolution has entries at several times: state "
                                 "the time whose coefficients are wanted")
            k = int(np.argmin(np.abs(np.asarray(times, float) - time)))
        r = res[k]
        c = r.get("centre", {})
        return {"r": float(c.get("r", np.nan)), "z": float(c.get("z", np.nan)),
                "coefficients": [float(x) for x in r.get("geometric_coefficients",
                                                          [np.nan] * 9)]}
    return fn


ALL_GROUPS = ("flux_loop", "bpol_probe", "ip", "diamagnetic_flux", "pf_current",
              "thomson_ne", "thomson_te", "mse", "vloop")


def _sources(ids, time):
    mag = ids.get("magnetics", {})
    probes = mag.get("b_field_pol_probe") or mag.get("bpol_probe") or []
    return {
        "flux_loop": (mag.get("flux_loop", []), "flux", _loop_geom),
        "vloop": ([e for e in mag.get("flux_loop", []) if e.get("voltage")], "voltage", _loop_geom),
        "bpol_probe": (probes, "field", _probe_geom),
        "ip": (mag.get("ip", [])[:1], None, lambda e: {}),
        "diamagnetic_flux": (mag.get("diamagnetic_flux", [])[:1], None, lambda e: {}),
        "pf_current": (ids.get("pf_active", {}).get("coil", []), "current", lambda e: {}),
        "thomson_ne": (ids.get("thomson_scattering", {}).get("channel", []), "n_e",
                       lambda e: _rz(e.get("position", {}))),
        "thomson_te": (ids.get("thomson_scattering", {}).get("channel", []), "t_e",
                       lambda e: _rz(e.get("position", {}))),
        "mse": (ids.get("mse", {}).get("channel", []), "polarisation_angle", _mse_geom(time)),
    }


def measurements_from_imas(ids, time, time_window, machine="", groups=None,
                           reduction="window_mean", min_samples=1,
                           mse_er_corrected=None, meta=None, exclude=None,
                           coil_roles=None, data_dictionary=None):
    """Build a :class:`MeasurementSet` from an IMAS-style dict.

    Parameters
    ----------
    ids : dict
        Top-level dict keyed by IDS name (``magnetics``, ``pf_active``, ...).
    time, time_window : float
        Window center and full width [s].
    groups : sequence, optional
        Groups to build (default: every group in :data:`ALL_GROUPS` whose
        source is present).  A requested group whose source is absent raises.
    reduction : str
        Window reduction, one of :data:`REDUCTIONS` (recorded by name).
    mse_er_corrected : bool, optional
        Whether the MSE angles are already E_r-corrected.  Required when MSE
        is built.
    exclude : dict, optional
        ``{group: {label: reason}}``: channels excluded by default (e.g. the
        channels a device's own reconstruction gives fit weight 0), applied
        as recorded exclusions (:func:`.apply_exclusions`; listed in
        ``meta["channel_exclusions_applied"]``).
    coil_roles : dict, optional
        Coil name -> role (:data:`..interfaces.COIL_ROLES`) for every coil
        channel; required when ``pf_current`` is built (module docstring).
    data_dictionary : str, optional
        Data-dictionary version of IDSs that do not state their own (module
        docstring); an IDS that states another version is refused.
    """
    t0, t1 = time - 0.5 * time_window, time + 0.5 * time_window
    sources = _sources(ids, time)
    requested = groups is not None
    groups = list(groups) if requested else list(ALL_GROUPS)
    for name in groups:
        if name not in sources:
            raise ValueError(f"unknown group {name!r}")
    used_ids = sorted({GROUP_IDS[n] for n in groups if sources[n][0]})
    versions, homog = _ids_conventions(ids, used_ids, data_dictionary)
    ms = MeasurementSet(machine=machine, time=float(time), time_window=float(time_window),
                        meta=dict(meta or {}))
    ms.meta.setdefault("source", "imas_json")
    ms.meta["time_window_s"] = [t0, t1]
    ms.meta["window_reduction"] = reduction
    ms.meta["data_dictionary"] = versions
    ms.meta["cocos"] = COCOS
    ms.meta["homogeneous_time"] = homog
    absent = []
    for name in groups:
        entries, qty, geom_fn = sources[name]
        if not entries:
            if requested:
                raise ValueError(f"group '{name}' requested but absent from the IDS dict")
            absent.append(name)
            continue
        transform, extra, refuse = None, None, None
        if name == "mse":
            if mse_er_corrected is None:
                # never skipped silently: the status is stated, or MSE is left out of ``groups`` explicitly
                raise ValueError("MSE present: state mse_er_corrected=True/False (the data dictionary does not "
                                 "record it), or leave 'mse' out of groups to build the set without MSE")
            transform = _tan_transform
            extra = {"quantity": "tan_polarisation_angle", "er_corrected": bool(mse_er_corrected)}
        elif name == "flux_loop":
            # IMAS loop fluxes are absolute (no reference loop): the forward solve's gauge
            extra = {"coils_form": "absolute", "absolute_offset": 0.0}
            refuse = _loop_refusal
        elif name == "vloop":
            refuse = _loop_refusal
        g = _build(name, entries, qty, t0, t1, reduction, min_samples, geom_fn,
                   transform=transform, extra_meta=extra, refuse_fn=refuse,
                   time_base=_time_base(ids, GROUP_IDS[name], homog))
        if g is None:
            if requested:
                raise ValueError(f"group '{name}' requested but no entry carries its quantity")
            absent.append(name)
            continue
        if name == "bpol_probe":
            _add_probe_lengths(g.geometry, g.meta, g.labels, [e for e in entries if e.get(qty) is not None])
        elif name == "pf_current":
            g.geometry["coil_names"] = list(g.labels)
            g.meta["coil_roles"] = _check_roles(coil_roles, g.labels)
        ms.groups[name] = g
    ms.meta["groups_absent_from_source"] = absent
    if exclude:
        ms.meta["channel_exclusions_applied"] = apply_exclusions(ms, exclude)
    return ms


def machine_from_imas(ids, machine, mesh_file=None, mesh_sha256=None, time=None, data_dictionary=None):
    """A :class:`~..measurements.MachineBundle` holding the sensor geometry found in an IMAS-style dict
    (time-independent parts), with the labels, loop and probe-length rules of :func:`measurements_from_imas`.

    ``time`` [s] selects the MSE coefficient entry when a channel has entries at several times (required then).
    Loops that are not modeled keep NaN positions and are listed in ``meta["not_modeled"]``.
    """
    mag = ids.get("magnetics", {})
    probes = mag.get("b_field_pol_probe") or mag.get("bpol_probe") or []
    present = {"magnetics": bool(mag.get("flux_loop") or probes), "pf_active": bool(ids.get("pf_active", {}).get("coil")),
               "thomson_scattering": bool(ids.get("thomson_scattering", {}).get("channel")),
               "mse": bool(ids.get("mse", {}).get("channel"))}
    versions, _ = _ids_conventions(ids, sorted(k for k, v in present.items() if v), data_dictionary)
    sensors, meta = {}, {"source": "imas_json geometry", "data_dictionary": versions, "cocos": COCOS}

    def add(name, entries, fn):
        if not entries:
            return None
        rows = [fn(e) for e in entries]
        s = {"labels": [_label(name, i, e) for i, e in enumerate(entries)]}
        for k in rows[0]:
            s[k] = np.array([r[k] for r in rows], dtype=float)
        sensors[name] = s
        return s

    loops = mag.get("flux_loop", [])
    s = add("flux_loop", loops, _loop_geom)
    if s is not None:
        off = {lab: _loop_refusal(e) for lab, e in zip(s["labels"], loops) if _loop_refusal(e)}
        if off:
            meta.setdefault("not_modeled", {})["flux_loop"] = off
    s = add("bpol_probe", probes, _probe_geom)
    if s is not None:
        pmeta = {}
        _add_probe_lengths(s, pmeta, s["labels"], probes)
        if "probe_length_convention" in pmeta:
            meta["probe_length_convention"] = pmeta["probe_length_convention"]
        if "probe_length_absent" in pmeta:
            meta["probe_length_absent"] = pmeta["probe_length_absent"]
    coils = ids.get("pf_active", {}).get("coil", [])
    if coils:
        labels = [_label("pf_current", i, e) for i, e in enumerate(coils)]
        sensors["pf_current"] = {"labels": labels, "coil_names": np.array(labels)}
    ts = ids.get("thomson_scattering", {}).get("channel", [])
    add("thomson_ne", ts, lambda e: _rz(e.get("position", {})))
    add("thomson_te", ts, lambda e: _rz(e.get("position", {})))
    add("mse", ids.get("mse", {}).get("channel", []), _mse_geom(time))
    return MachineBundle(machine=machine, sensors=sensors, mesh_file=mesh_file,
                         mesh_sha256=mesh_sha256, meta=meta)
