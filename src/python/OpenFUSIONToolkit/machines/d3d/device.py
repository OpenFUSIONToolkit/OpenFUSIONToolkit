#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! DIII-D device description: coil names and the sensor and coil tables of the user's EFIT ``mhdin.dat``
'''
import hashlib
import os
from dataclasses import dataclass, field
from typing import Dict, Optional

import numpy as np

# =====================================================================================================
# Device description
# =====================================================================================================
#: F-coil names in the order of the EFIT coil tables (``BRSP``); OMAS ``d3d.py``, ``pf_active_hardware``.
F_COILS = ("F1A", "F2A", "F3A", "F4A", "F5A", "F6A", "F7A", "F8A", "F9A",
           "F1B", "F2B", "F3B", "F4B", "F5B", "F6B", "F7B", "F8B", "F9B")
#: E-coil group names in the order of ``ECURRT`` (group number ``ECID`` = position + 1); OMAS ``d3d.py``.
E_COILS = ("ECOILA", "ECOILB", "E567UP", "E567DN", "E89DN", "E89UP")
#: The parts of a :class:`Device` that hold channel labels.
LABEL_PARTS = ("flux_loops", "probes", "f_coils", "e_coils")


def normalize_label(label):
    '''A channel label in the one form every match uses: the text without its blank padding (an EFIT machine
    description writes its names as fixed-width quoted text, ``'PSF1A     '``).  Case and inner text are kept.  The
    same rule is applied to the labels of a :class:`Device` (when it is built) and to every label a caller names
    (``flux_reference``), so a padded and an unpadded spelling name the same channel.'''
    return str(label).strip()


@dataclass
class Device:
    '''Sensor and coil tables of one EFIT machine description, in the order of the EFIT green tables.

    ``flux_loops``: ``labels``, ``r``, ``z`` [m]; ``probes``: ``labels``, ``r``, ``z`` [m], ``angle_deg`` (EFIT
    ``AMP2``), ``length`` [m] (EFIT ``SMP2``, signed); ``f_coils``: ``labels``, ``r``, ``z``, ``w``, ``h`` [m],
    ``turns`` (``TURNFC``); ``e_coils``: ``labels`` (one per ``ECURRT`` entry).  ``probe_n_avg``: EFIT's probe
    averaging count ``NSMP2`` when the file states it, else None.  ``source``: file name and SHA-256.

    Labels are normalized here, once, for every way a description is read (:func:`normalize_label`: blank padding
    removed); ``label_normalization`` records each label this changed, ``{part: {normalized: as read}}`` (empty when
    none).  Two labels of one part that become the same text are refused.
    '''
    flux_loops: Dict[str, list]
    probes: Dict[str, list]
    f_coils: Dict[str, list]
    e_coils: Dict[str, list]
    probe_n_avg: Optional[int] = None
    source: Dict[str, str] = field(default_factory=dict)
    label_normalization: Dict[str, Dict[str, str]] = field(default_factory=dict)

    def __post_init__(self):
        record = {part: dict(v) for part, v in (self.label_normalization or {}).items()}
        for part in LABEL_PARTS:
            tab = getattr(self, part)
            if "labels" not in tab:
                continue
            read = [str(x) for x in tab["labels"]]
            norm = [normalize_label(x) for x in read]
            changed = {n: r for n, r in zip(norm, read) if n != r}
            if not changed:
                continue
            clash = sorted({n for n in changed if norm.count(n) > read.count(n) and norm.count(n) > 1})
            if clash:
                raise ValueError(f"machine description: {part} labels {clash} occur more than once once their "
                                 "blank padding is removed; the channels cannot be told apart by name")
            tab["labels"] = norm
            record.setdefault(part, {}).update(changed)
        self.label_normalization = record

    def labels(self, group):
        '''Channel labels of a group (``flux_loop``, ``bpol_probe``, ``pf_current``)'''
        if group == "flux_loop":
            return list(self.flux_loops["labels"])
        if group == "bpol_probe":
            return list(self.probes["labels"])
        if group == "pf_current":
            return list(self.f_coils["labels"]) + list(self.e_coils["labels"])
        raise ValueError(f"unknown group {group!r}")


# =====================================================================================================
# Fortran namelists: the repository's reader (OpenFUSIONToolkit.util.read_fortran_namelist)
# =====================================================================================================
_TRUE = (".TRUE.", ".T.", "T", "TRUE")
_FALSE = (".FALSE.", ".F.", "F", "FALSE")


def _read_namelist(path):
    '''A namelist file as ``{NAME: value}`` with upper-cased names, read by ``read_fortran_namelist``.

    That reader merges all groups (a name assigned again takes the later value), applies a numeric element
    assignment ``A(3) = ...`` to the array ``A`` (creating or extending it, with NaN at the elements the file does
    not set), returns one it cannot apply (text) under the literal key ``A(3)``, gives NaN for a null value and the
    text for logicals.  A subscripted key left by the reader, or two spellings of one name, is refused here.
    '''
    from OpenFUSIONToolkit.util import read_fortran_namelist
    raw = read_fortran_namelist(str(path))
    out = {}
    for k, v in raw.items():
        key = str(k).strip()
        if "(" in key:
            raise ValueError(f"namelist file {os.path.basename(str(path))}: subscripted assignment {key!r} is "
                             "not read here: write the whole array")
        up = key.upper()
        if up in out:
            raise ValueError(f"namelist file {os.path.basename(str(path))}: {up} is written twice in different case")
        out[up] = v
    return out


def _entries(v, key):
    '''Namelist value as a list of floats (null -> NaN) or booleans (logicals)'''
    if isinstance(v, (bool, np.bool_)):
        return [bool(v)]
    if isinstance(v, str):
        out = []
        for tok in v.split():
            u = tok.strip("'\"").upper()
            if u in _TRUE or u in _FALSE:
                out.append(u in _TRUE)
            else:
                raise ValueError(f"namelist value of {key} is not a number or logical: {v[:40]!r}")
        return out
    if v is None:
        return [np.nan]
    return [np.nan if x is None else float(x) for x in np.atleast_1d(np.asarray(v, dtype=object)).ravel()]


def _num(nl, key, n=None):
    '''Array ``key`` as floats.  With ``n``: entries beyond ``n`` are dropped only when all are zero or null (EFIT
    pads arrays to the namelist dimension); fewer than ``n`` entries are refused (never padded).'''
    if key not in nl:
        return None
    a = np.array([np.nan if isinstance(x, bool) else float(x) for x in _entries(nl[key], key)], dtype=float)
    if n is not None:
        if a.size < n:
            raise ValueError(f"k-file array {key} has {a.size} entries for {n} channels: a short array is refused "
                             "(not padded)")
        if a.size > n:
            extra = a[n:]
            if np.any(np.isfinite(extra) & (extra != 0.0)):
                raise ValueError(f"k-file array {key} has {a.size} entries with nonzero values beyond the {n} "
                                 "channels of the machine description: the description does not match the file")
            a = a[:n]
    return a


def _scalar(nl, key):
    a = _num(nl, key)
    return None if a is None or a.size == 0 or not np.isfinite(a[0]) else float(a[0])


def _flag_bool(nl, key):
    if key not in nl:
        return None
    v = _entries(nl[key], key)
    if not v:
        return None
    if isinstance(v[0], bool):
        return v[0]
    return None if not np.isfinite(v[0]) else bool(v[0])


def device_from_mhdin(path, f_coil_names=F_COILS, e_coil_names=E_COILS):
    '''Read the sensor and coil tables of an EFIT ``mhdin.dat`` (the user's file).

    Names, probe angles and F-coil tables come from the solver's ``TokaMaker.util.read_mhdin`` (loop names
    ``LPNAME``, probe names ``MPNAM2``, angles ``AMP2``, F-coils ``RF ZF WF HF TURNFC`` by ``FCID``, E-coil groups by
    ``ECID``); loop positions ``RSI``/``ZSI``, probe positions ``XMP2``/``YMP2``, lengths ``SMP2`` and ``NSMP2`` from
    the same reader's raw dictionary.  The ``ECID`` group numbers must be 1 .. n without gaps: ``ECURRT`` is indexed
    by group number, and ``e_coil_names[i]`` names group ``i + 1``.
    '''
    from OpenFUSIONToolkit.TokaMaker.util import read_mhdin
    raw = _read_namelist(path)
    for key in ("FCID", "ECID", "LPNAME", "MPNAM2"):
        if key not in raw:
            raise ValueError(f"machine description has no {key}")
    nf = _num(raw, "FCID").size
    if nf != len(f_coil_names):
        raise ValueError(f"machine description has {nf} F-coils, {len(f_coil_names)} names given")
    ecid = sorted({int(x) for x in _num(raw, "ECID") if np.isfinite(x)})
    if ecid != list(range(1, len(ecid) + 1)) or len(ecid) > len(e_coil_names):
        raise ValueError(f"ECID group numbers {ecid} are not 1..n with n <= {len(e_coil_names)} names given")
    mdict, _ = read_mhdin(str(path), e_coil_names=list(e_coil_names), f_coil_names=list(f_coil_names))
    loops, probes = list(mdict["LPNAME"]), list(mdict["MPNAM2"])

    def floats(key, n):
        a = _num(raw, key)
        if a is None:
            raise ValueError(f"machine description has no {key}")
        if a.size != n or not np.all(np.isfinite(a)):
            raise ValueError(f"machine description: {key} has {a.size} entries (or nulls) for {n} channels")
        return a.tolist()

    fc = [mdict["FCOIL"][name] for name in f_coil_names]
    nsmp2 = _scalar(raw, "NSMP2")
    with open(path, "rb") as fh:
        sha = hashlib.sha256(fh.read()).hexdigest()
    return Device(
        flux_loops={"labels": loops, "r": floats("RSI", len(loops)), "z": floats("ZSI", len(loops))},
        probes={"labels": probes, "r": floats("XMP2", len(probes)), "z": floats("YMP2", len(probes)),
                "angle_deg": [float(mdict["AMP2"][p]) for p in probes], "length": floats("SMP2", len(probes))},
        f_coils={"labels": list(f_coil_names), "r": [c[0] for c in fc], "z": [c[1] for c in fc],
                 "w": [c[2] for c in fc], "h": [c[3] for c in fc], "turns": [c[4] for c in fc]},
        e_coils={"labels": [e_coil_names[i - 1] for i in ecid]},
        probe_n_avg=None if nsmp2 is None else int(nsmp2),
        source={"file": os.path.basename(str(path)), "sha256": sha})



def device_from_omas(path, probe_n_avg=None, f_coil_names=F_COILS, e_coil_names=E_COILS):
    '''Read the sensor and coil tables of a machine description in the JSON form of the public data-mapping package
    OMAS (``omas/machine_mappings/support_files/d3d/<first discharge of the period>/mhdin_ods.json``: IMAS
    ``magnetics`` and ``pf_active``), for users who have no EFIT ``mhdin.dat``.  Needs only ``json`` and ``numpy``.

    Flux loops: ``identifier`` and the first ``position``; probes: ``identifier``, ``position``, ``length`` and
    ``AMP2 = -poloidal_angle`` [deg] (the IMAS probe angle is ``-AMP2``); F-coils by name in ``f_coil_names`` order:
    the first element's ``rectangle`` (an ``outline`` gives its center and bounding box, recorded) and ``turns`` =
    the sum of ``|turns_with_sign|`` over the coil's elements (``TURNFC``); E-coil groups by name (``e_coil_names``,
    all required).  Channels are taken in the file's order, which must be the EFIT run's channel order.  The JSON
    states no probe averaging count: ``probe_n_avg`` is the caller's (``None``: finite-length probes then need it
    stated where the measurement set is built).
    '''
    import json
    with open(path, "rb") as fh:
        raw = fh.read()
    d = json.loads(raw.decode())
    try:
        mag, pf = d["magnetics"], d["pf_active"]["coil"]
        loops, probes = mag["flux_loop"], mag["b_field_pol_probe"]
    except (KeyError, TypeError) as e:
        raise ValueError(f"{os.path.basename(str(path))}: not an OMAS machine description (missing {e})") from None
    coils = {normalize_label(c["name"]): c for c in pf}
    missing = [n for n in tuple(f_coil_names) + tuple(e_coil_names) if n not in coils]
    if missing:
        raise ValueError(f"{os.path.basename(str(path))}: coils {missing} not in pf_active")
    fc, shapes = [], {}
    for name in f_coil_names:
        els = coils[name]["element"]
        geo = els[0]["geometry"]
        if "rectangle" in geo:
            q = geo["rectangle"]
            r, z, w, h = (float(q[k]) for k in ("r", "z", "width", "height"))
        elif "outline" in geo:
            o = geo["outline"]
            r, z = float(np.mean(o["r"])), float(np.mean(o["z"]))
            w, h = float(np.ptp(o["r"])), float(np.ptp(o["z"]))
            shapes[name] = "outline: center and bounding box"
        else:
            raise ValueError(f"coil {name}: no rectangle or outline geometry")
        fc.append((r, z, w, h, float(sum(abs(float(e.get("turns_with_sign", 1.0))) for e in els))))
    loop = [(str(f["identifier"]), float(f["position"][0]["r"]), float(f["position"][0]["z"])) for f in loops]
    prb = [(str(p["identifier"]), float(p["position"]["r"]), float(p["position"]["z"]),
            float(-np.degrees(p["poloidal_angle"])), float(p.get("length", np.nan))) for p in probes]
    if any(not np.isfinite(p[4]) for p in prb):
        raise ValueError("probe without a length in the OMAS description")
    src = {"file": os.path.basename(str(path)), "sha256": hashlib.sha256(raw).hexdigest(), "format": "OMAS JSON"}
    if shapes:
        src["coil_shapes"] = json.dumps(shapes, sort_keys=True)
    return Device(
        flux_loops={"labels": [x[0] for x in loop], "r": [x[1] for x in loop], "z": [x[2] for x in loop]},
        probes={"labels": [x[0] for x in prb], "r": [x[1] for x in prb], "z": [x[2] for x in prb],
                "angle_deg": [x[3] for x in prb], "length": [x[4] for x in prb]},
        f_coils={"labels": list(f_coil_names), "r": [c[0] for c in fc], "z": [c[1] for c in fc],
                 "w": [c[2] for c in fc], "h": [c[3] for c in fc], "turns": [c[4] for c in fc]},
        e_coils={"labels": list(e_coil_names)}, probe_n_avg=None if probe_n_avg is None else int(probe_n_avg),
        source=src)
