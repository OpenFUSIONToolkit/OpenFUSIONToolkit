#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! One HDF5 file per discharge: everything fetched for it, with its source node, units and status

Layout (every group and dataset name below is fixed; ``<tree>`` is the tree name the user passed):

| Path | Holds |
|------|-------|
| ``/meta`` | attributes ``format``, ``format_version``, ``discharge``, ``created_utc``, ``oft_version``, ``conventions``, ``units_policy``; ``status_json``: per item and source, the status (:data:`STATUSES`) with the reason, the missing nodes and the request that set it |
| ``/meta/requests/<NNN>`` | ``request_json``: the exact request of one fetch call (options, node lists, commands, outcome) |
| ``/device`` | the machine description used: sensor and coil tables (:func:`store_device`), or the user's ``mhdin.dat`` as stored bytes (:func:`store_device_file`); source file name and SHA-256 |
| ``/efit/<tree>/measurements/<NODE>`` | the EFIT run's measurement block: magnetics, coil currents, Ip, diamagnetic flux, ``MTIME`` |
| ``/efit/<tree>/geqdsk/<NODE>`` | ``BCENTR``, ``RZERO``, ``GTIME`` of the same run (the signed vacuum field for ``F0``); the rest of its g-file block (opt-in) |
| ``/efit/<tree>/aeqdsk/<NODE>`` | ``PSIREF`` of the same run, the reference flux of relative loop storage, with its a-file time base ``ATIME`` |
| ``/efit/<tree>/mse/<NODE>`` | the EFIT run's MSE arrays and chord geometry (opt-in) |
| ``/efit/<source>/kfiles/<name>`` | k-file text (opt-in), with its origin, SHA-256 and slice time |
| ``/efit/<source>/kfiles_mse_er/<name>`` | k-file text of a run of EFIT with its own MSE E_r correction switched on (``MSE_USECER = 1``; opt-in, kept apart from ``kfiles``) |
| ``/thomson/<tree>/<SYSTEM>/<QUANTITY>`` | Thomson scattering (opt-in) |
| ``/profiles/<tree>/<NODE>`` | fitted kinetic profiles (opt-in) |
| ``/profile_fit_points/<tree>/<NODE>/<PART>`` | the input points of a profile fit (``RAWDATA``, ``ERROR``, ``CHORD``; opt-in, with the profile fits) |
| ``/beams/<tree>/<BEAM>/<FIELD>`` | neutral-beam power, voltage and gas (opt-in) |
| ``/transport_code/<tree>/<POINT>`` | stored transport-code points (opt-in) |
| ``/transport_code/<tree>/run/<NODE>`` | the transport-code run's own nodes: times, success flags, good times, label (opt-in, with the points) |
| ``/extra/<tree>/<nNNN>`` | further nodes the user named (opt-in) |

The beam description (the IMAS ``nbi`` description of the beam lines, tens of MB) is not stored in the file: it is
the file ``beam_description.h5`` beside it, and the file holds only its record, the status of the item
``beam_description`` (file name, SHA-256, time range of ``nbi/time``, trim window and the request that made it).

A node is a group with datasets ``data`` and, when the server gave them, ``dim0`` and ``dim1``, and the attributes
``tree``, ``expression`` (the exact node expression), ``item``, ``status`` (``fetched`` or ``not available``),
``reason`` (the server's error when not available), ``units``, ``dim0_units``, ``dim1_units`` (as the server
states them; empty when it states none), ``reader_units`` (what this module's readers take the values to be, for
the nodes they read), ``request``, ``fetched_utc`` and ``data_sha256`` (a checksum of the node's arrays, checked
on every read: a node changed after it was written is refused).  Values are stored exactly as the server returned
them: no unit conversion, sign change or time selection happens when a file is written.  Every change to a file is
made on a copy that replaces it only when complete (:func:`writing`), so a fetch that stops part-way never leaves a
damaged file.

:func:`read_shot_file` returns the file as a plain nested dictionary (a node becomes ``{"data": ..., "dim0": ...,
"units": ..., ...}``; JSON attributes are decoded); :func:`describe_shot_file` lists what a file holds.
'''
import contextlib
import datetime
import hashlib
import json
import os
import re
import shutil

import numpy as np

#: Format name and version written to ``/meta``.
FILE_FORMAT = "OpenFUSIONToolkit DIII-D discharge file"
FORMAT_VERSION = 2
#: What can be fetched; ``magnetics`` is required, the others are opt-in.
ITEMS = ("magnetics", "mse", "equilibrium", "kfiles", "kfiles_mse_er", "thomson", "profiles", "profile_fit_points",
         "beams", "transport_code", "extra", "beam_description")
#: The k-file items (text nodes, :func:`add_kfile`): ``kfiles`` (any k-file of the run; the bit rules take their
#: constants from it) and ``kfiles_mse_er`` (only k-files whose text switches EFIT's own MSE E_r correction on,
#: ``MSE_USECER = 1``: their ``TGAMMA`` is EFIT's corrected angle).  The two are stored apart, so a k-file of one
#: kind is never found where the other is looked for.
KFILE_ITEMS = ("kfiles", "kfiles_mse_er")
#: Status of an item: ``fetched`` (every node the item needs is stored), ``not available`` (fetched, but the
#: server lacks a node the item needs), ``failed`` (a fetch step failed), ``not fetched`` (the fetch stopped
#: before the item), ``not requested``.
STATUSES = ("fetched", "not available", "failed", "not fetched", "not requested")
#: Time units read here (factor to s); a time base in other units, or with none, is refused where a time is needed.
TIME_UNITS = {"ms": 1e-3, "msec": 1e-3, "s": 1.0, "sec": 1.0}
UNITS_POLICY = ("values as the data server returned them; 'units' is the server's statement (empty when it gives "
                "none), 'reader_units' what this module's readers take the values to be")


def _h5py():
    import h5py
    return h5py


def _now():
    return datetime.datetime.now(datetime.timezone.utc).strftime("%Y-%m-%dT%H:%M:%SZ")


def _oft_version():
    try:
        from OpenFUSIONToolkit import __version__
        return str(__version__)
    except Exception:
        return "unknown"


def _name(s, what):
    '''A tree or source name usable as one HDF5 path component'''
    s = str(s)
    if not s or "/" in s or s in (".", "..") or re.search(r"[\x00-\x1f]", s):
        raise ValueError(f"{what} {s!r}: must be a non-empty name without '/' or control characters")
    return s


def _jdump(obj):
    return json.dumps(obj, sort_keys=True, default=lambda o: o.tolist() if isinstance(o, np.ndarray) else str(o))


def _open(target, discharge, conventions, shown):
    h5py = _h5py()
    discharge = int(discharge)
    exists = os.path.isfile(target)
    h5 = h5py.File(target, "a")
    try:
        if exists:
            check_meta(h5, shown, discharge)
        else:
            meta = h5.create_group("meta")
            meta.attrs.update(format=FILE_FORMAT, format_version=FORMAT_VERSION, discharge=discharge,
                              created_utc=_now(), oft_version=_oft_version(), units_policy=UNITS_POLICY,
                              conventions=conventions or "", status_json=_jdump({}))
            meta.create_group("requests")
    except Exception:
        h5.close()
        raise
    return h5


@contextlib.contextmanager
def writing(path, discharge, conventions=None):
    '''Open the discharge file ``path`` for changes (create it when absent); refuse a file of another discharge or
    format.  Crash-safe: the changes are made on a copy beside the file (``<path>.writing-<process id>``), which
    replaces the file (``os.replace``) only after it was written, flushed and closed; when anything fails or the
    process stops before that, the file stays as it was (a copy left by a stopped process can be deleted).'''
    path = str(path)
    tmp = f"{path}.writing-{os.getpid()}"
    if os.path.isfile(path):
        shutil.copyfile(path, tmp)
    elif os.path.exists(tmp):
        os.remove(tmp)
    try:
        h5 = _open(tmp, discharge, conventions, path)
    except Exception:
        if os.path.exists(tmp):
            os.remove(tmp)
        raise
    try:
        yield h5
        h5.flush()
    except BaseException:
        h5.close()
        os.remove(tmp)
        raise
    h5.close()
    with open(tmp, "rb") as fh:
        os.fsync(fh.fileno())
    os.replace(tmp, path)


def check_meta(h5, path, discharge):
    '''Refuse an open file that is not a discharge file of ``discharge`` in this format version'''
    meta = h5.get("meta")
    if meta is None or meta.attrs.get("format") != FILE_FORMAT:
        raise ValueError(f"{path} is not a {FILE_FORMAT}: refused (choose another path)")
    if int(meta.attrs["discharge"]) != int(discharge):
        raise ValueError(f"{path} holds discharge {int(meta.attrs['discharge'])}, not {int(discharge)}: refused")
    if int(meta.attrs["format_version"]) != FORMAT_VERSION:
        raise ValueError(f"{path} has format version {int(meta.attrs['format_version'])}; this module reads "
                         f"version {FORMAT_VERSION}")


def append_request(h5, record):
    '''Add one request record under ``/meta/requests``; returns its name (``NNN``).'''
    req = h5["meta/requests"]
    name = f"{len(req):03d}"
    req.create_group(name).attrs["request_json"] = _jdump(record)
    return name


def update_request(h5, name, **fields):
    '''Merge ``fields`` into a stored request record (its outcome)'''
    g = h5["meta/requests"][name]
    rec = json.loads(g.attrs["request_json"])
    rec.update(fields)
    g.attrs["request_json"] = _jdump(rec)


def status(h5_or_data):
    '''The per-item status dictionary ``{item: {source: record}}`` of an open file or a loaded dictionary'''
    if isinstance(h5_or_data, dict):
        return h5_or_data["meta"]["status"]
    return json.loads(h5_or_data["meta"].attrs["status_json"])


def set_status(h5, item, source, **record):
    '''Set the status record of one item and source (``record["status"]`` one of :data:`STATUSES`)'''
    if item not in ITEMS:
        raise ValueError(f"unknown item {item!r}; items: {ITEMS}")
    if record.get("status") not in STATUSES:
        raise ValueError(f"status must be one of {STATUSES}")
    st = status(h5)
    st.setdefault(item, {})[str(source)] = dict(record, updated_utc=_now())
    h5["meta"].attrs["status_json"] = _jdump(st)


def has_node(h5, path):
    '''Whether ``path`` holds a fetched node (with data)'''
    g = h5.get(path)
    return g is not None and g.attrs.get("status") == "fetched" and "data" in g


def write_node(h5, path, rec, *, tree, expression, item, request, reader_units=None):
    '''Write one pulled node (a record of :func:`.fetch.load_pull`) at ``path``, replacing what is there.  A record
    with ``"error"`` is written as ``status = "not available"`` with the error as ``reason`` and no data.'''
    if path in h5:
        del h5[path]
    g = h5.require_group(path)
    g.attrs.update(kind="node", tree=str(tree), expression=str(expression), item=str(item), request=str(request),
                   fetched_utc=_now(), reader_units="" if reader_units is None else str(reader_units))
    if "error" in rec:
        g.attrs.update(status="not available", reason=str(rec["error"]), units="", dim0_units="", dim1_units="")
        return g
    if "data" not in rec:
        g.attrs.update(status="not available", reason="the server returned no data", units="", dim0_units="",
                       dim1_units="")
        return g
    g.attrs.update(status="fetched", reason="")
    values = {k: np.asarray(rec[k]) for k in ("data", "dim0", "dim1") if k in rec}
    for k, v in values.items():
        g.create_dataset(k, data=v.astype(object) if v.dtype.kind == "U" else v,
                         dtype=_h5py().string_dtype() if v.dtype.kind == "U" else None)
    g.attrs["data_sha256"] = _digest(values)
    for k in ("units", "dim0_units", "dim1_units"):
        g.attrs[k] = str(rec.get(k, "")).strip()
    return g


def store_device(path, device, discharge):
    '''Write the machine description ``device`` (:class:`.device.Device`) to ``/device`` of the discharge file
    (replacing one stored before).'''
    with writing(path, discharge) as h5:
        if "device" in h5:
            del h5["device"]
        g = h5.create_group("device")
        g.attrs.update(source_json=_jdump(device.source), probe_n_avg=-1 if device.probe_n_avg is None else
                       int(device.probe_n_avg))
        for part in ("flux_loops", "probes", "f_coils", "e_coils"):
            sub = g.create_group(part)
            for k, v in getattr(device, part).items():
                if k == "labels":
                    sub.create_dataset(k, data=np.asarray(v, dtype=object), dtype=_h5py().string_dtype())
                else:
                    sub.create_dataset(k, data=np.asarray(v, dtype=float))


def store_device_file(path, mhdin, discharge):
    '''Write the user's EFIT machine description file ``mhdin`` to ``/device`` of the discharge file as it is (its
    bytes, name and SHA-256), replacing one stored before.  It is read when the tables are built
    (:func:`load_device`, with :func:`.device.device_from_mhdin` and its default coil names), so storing it needs
    nothing but ``h5py``.'''
    with open(mhdin, "rb") as fh:
        raw = fh.read()
    with writing(path, discharge) as h5:
        if "device" in h5:
            del h5["device"]
        g = h5.create_group("device")
        g.create_dataset("mhdin", data=np.frombuffer(raw, dtype=np.uint8))
        g.attrs.update(source_json=_jdump({"file": os.path.basename(str(mhdin)),
                                           "sha256": hashlib.sha256(raw).hexdigest()}))


def load_device(data):
    '''The :class:`.device.Device` stored in a discharge file (path or :func:`read_shot_file` dictionary): its
    tables, or its stored machine description file read with :func:`.device.device_from_mhdin`'''
    from .device import Device, device_from_mhdin
    data = read_shot_file(data) if isinstance(data, (str, os.PathLike)) else data
    if "device" not in data:
        raise ValueError("the discharge file holds no machine description: pass device=... (device_from_mhdin) or "
                         "store one with store_device")
    d = data["device"]
    if "mhdin" in d:
        import tempfile
        raw = np.asarray(d["mhdin"], dtype=np.uint8).tobytes()
        if hashlib.sha256(raw).hexdigest() != d["source"]["sha256"]:
            raise ValueError("the stored machine description does not match its SHA-256: the file was changed after "
                             "it was written; store the description again (store_device_file)")
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, _name(d["source"]["file"], "machine description file name"))
            with open(p, "wb") as fh:
                fh.write(raw)
            return device_from_mhdin(p)
    parts = {}
    for part in ("flux_loops", "probes", "f_coils", "e_coils"):
        parts[part] = {k: ([str(x) for x in v] if k == "labels" else [float(x) for x in v])
                       for k, v in d[part].items()}
    n_avg = int(d["probe_n_avg"])
    return Device(probe_n_avg=None if n_avg < 0 else n_avg, source=dict(d["source"]), **parts)


def kfile_mse_usecer(text):
    '''EFIT's own MSE E_r switch ``MSE_USECER`` as a k-file's text sets it: the value (0 or 1) of every assignment
    of it in the text (EFIT writes it in its ``INS`` group and again in the snap namelist it appends), None when the
    text sets it nowhere.  Assignments that disagree, or a value other than an integer, are refused.'''
    vals = re.findall(r"(?i)(?:^|[\s,])mse_usecer\s*=\s*([^\s,/]*)", str(text))
    if not vals:
        return None
    try:
        ints = {int(v) for v in vals}
    except ValueError:
        raise ValueError(f"k-file: MSE_USECER is not an integer ({vals})") from None
    if len(ints) != 1:
        raise ValueError(f"k-file: MSE_USECER is set to different values in one file ({vals}); refused")
    return ints.pop()


def add_kfile(path, discharge, kfile, *, source, name=None, origin=None, request="local", item="kfiles"):
    '''Store one k-file in the discharge file at ``/efit/<source>/<item>/<name>`` (text, SHA-256, origin, and its
    slice time ``ITIME`` [ms] read with the repository's namelist reader).

    @param kfile Local path of the k-file
    @param source Name of the EFIT run the k-file belongs to (a tree name, or any label)
    @param name Stored name (default: the file's base name)
    @param origin Where it came from (default: the local path)
    @param item One of :data:`KFILE_ITEMS`: ``"kfiles"`` (default) or ``"kfiles_mse_er"``, which takes only a k-file
    whose text switches EFIT's own MSE E_r correction on (:func:`kfile_mse_usecer` is 1; anything else is refused)
    '''
    if item not in KFILE_ITEMS:
        raise ValueError(f"item must be one of {KFILE_ITEMS}, not {item!r}")
    with open(kfile, "rb") as fh:
        raw = fh.read()
    text = raw.decode("ascii", errors="strict")
    name = _name(name or os.path.basename(str(kfile)), "k-file name")
    if item == "kfiles_mse_er":
        usecer = kfile_mse_usecer(text)
        if usecer != 1:
            raise ValueError(f"k-file {name}: MSE_USECER is {usecer} ({'not set' if usecer is None else 'off'}), so "
                             "its TGAMMA is not EFIT's E_r-corrected angle: it is not stored as a k-file with EFIT's "
                             "MSE E_r switch on (store it with item='kfiles')")
    time_s, reason = _kfile_time(kfile)
    with writing(path, discharge) as h5:
        p = f"efit/{_name(source, 'k-file source')}/{item}/{name}"
        if p in h5:
            del h5[p]
        g = h5.require_group(p)
        g.create_dataset("data", data=text, dtype=_h5py().string_dtype())
        g.attrs.update(kind="node", item=item, status="fetched", reason=reason or "", tree=str(source),
                       expression=str(origin or os.path.abspath(str(kfile))), units="", dim0_units="", dim1_units="",
                       reader_units="k-file namelist text", sha256=hashlib.sha256(raw).hexdigest(),
                       time_s=np.nan if time_s is None else float(time_s), request=str(request), fetched_utc=_now())
    return p


def _kfile_time(path):
    from .device import _read_namelist, _scalar
    try:
        itime = _scalar(_read_namelist(path), "ITIME")
    except Exception as e:
        return None, f"ITIME not read: {type(e).__name__}: {e}"
    if itime is None:
        return None, "the k-file has no ITIME"
    return itime * 1e-3, None


# =====================================================================================================
# Reading
# =====================================================================================================
def _attrs(obj):
    out = {}
    for k, v in obj.attrs.items():
        if isinstance(v, bytes):
            v = v.decode()
        if isinstance(v, np.generic):
            v = v.item()
        if k.endswith("_json"):
            out[k[:-5]] = json.loads(v)
        else:
            out[k] = v
    return out


def _value(ds):
    v = ds[()]
    if isinstance(v, bytes):
        return v.decode()
    if isinstance(v, np.ndarray) and v.dtype.kind == "O":
        return np.array([x.decode() if isinstance(x, bytes) else x for x in v.ravel()]).reshape(v.shape)
    return v


def _digest(values):
    '''SHA-256 of a node's arrays (``data``, ``dim0``, ``dim1``): names, shapes and values (numbers as
    little-endian float64, text as JSON)'''
    h = hashlib.sha256()
    for k in sorted(values):
        v = np.asarray(values[k])
        h.update(f"{k}{v.shape}".encode())
        if v.dtype.kind in "OUS":
            h.update(json.dumps([x.decode() if isinstance(x, bytes) else str(x) for x in v.ravel()]).encode())
        else:
            h.update(np.ascontiguousarray(v, dtype="<f8").tobytes())
    return h.hexdigest()


def _verify(node, where):
    '''Refuse a fetched node whose values do not match the checksum stored when it was written'''
    if node.get("status") != "fetched":
        return
    if node.get("item") in KFILE_ITEMS:
        ok = hashlib.sha256(str(node.get("data", "")).encode("ascii", errors="replace")).hexdigest() == node.get(
            "sha256")
    else:
        ok = "data_sha256" in node and _digest({k: node[k] for k in ("data", "dim0", "dim1") if k in node}) == \
            node["data_sha256"]
    if not ok:
        raise ValueError(f"{where}: the stored values do not match the checksum written with them: the file was "
                         "changed after it was written; refused (fetch the node again with refetch=True, or restore "
                         "the file)")


def _group(g):
    h5py = _h5py()
    out = _attrs(g)
    for k, v in g.items():
        out[k] = _group(v) if isinstance(v, h5py.Group) else _value(v)
    if out.get("kind") == "node":
        _verify(out, f"{g.file.filename}: node {g.name}")
    return out


def read_shot_file(path):
    '''The discharge file as a plain nested dictionary: groups are dictionaries (their attributes are entries),
    a node is ``{"data", "dim0", "dim1", "units", ..., "status", "reason"}``, JSON attributes are decoded
    (``meta["status"]``, ``meta["requests"][NNN]["request"]``).'''
    h5py = _h5py()
    with h5py.File(path, "r") as h5:
        meta = h5.get("meta")
        if meta is None or meta.attrs.get("format") != FILE_FORMAT:
            raise ValueError(f"{path} is not a {FILE_FORMAT}")
        if int(meta.attrs["format_version"]) != FORMAT_VERSION:
            raise ValueError(f"{path} has format version {int(meta.attrs['format_version'])}; this module reads "
                             f"version {FORMAT_VERSION}: fetch it again into a new file")
        out = _group(h5)
    out["path"] = os.path.abspath(str(path))
    return out


def _as_data(data):
    return read_shot_file(data) if isinstance(data, (str, os.PathLike)) else data


def iter_nodes(data, prefix=""):
    '''``(path, node)`` of every node in a loaded file (fetched or not)'''
    for k, v in data.items():
        if not isinstance(v, dict) or k == "meta":
            continue
        p = f"{prefix}/{k}" if prefix else k
        if v.get("kind") == "node":
            yield p, v
        else:
            yield from iter_nodes(v, p)


def get_node(data, path):
    '''The node at ``path`` of a loaded file, or None'''
    cur = data
    for part in path.split("/"):
        if not isinstance(cur, dict) or part not in cur:
            return None
        cur = cur[part]
    return cur if isinstance(cur, dict) and cur.get("kind") == "node" else None


def node_records(data):
    '''Fetched nodes of a loaded file keyed by ``(tree, expression)``, in the form of :func:`.fetch.load_pull`
    (``{"data", "dim0", "dim1", "units", "dim0_units", "dim1_units"}``), for helpers that take pulled data
    (:func:`.fit_inputs.transport_code_sources`).'''
    out = {}
    for _, n in iter_nodes(_as_data(data)):
        if n.get("status") != "fetched" or n.get("item") in KFILE_ITEMS:
            continue
        out[(n["tree"], n["expression"])] = {k: n[k] for k in ("data", "dim0", "dim1", "units", "dim0_units",
                                                                 "dim1_units") if k in n}
    return out


def time_base(node, data=None):
    '''Time base [s] of a node and how it was found, or ``(None, reason)``.

    EFIT measurement and MSE nodes use their run's ``MTIME``, the run's ``geqdsk`` nodes its ``GTIME``, its
    ``aeqdsk`` nodes its ``ATIME``, a Thomson quantity its system's ``TIME`` node; any other node the one
    dimension whose units are a time unit
    (:data:`TIME_UNITS`).  No time base is guessed: a node whose time base is not stated this way gets None.
    Where the server states no unit, three stated reader rules supply it, each named in the returned description
    (``[<unit>, the reader's unit ...; server silent]``): EFIT's ``MTIME`` / ``GTIME`` / ``ATIME`` in ms (OMAS
    ``_common.py``), a Thomson ``TIME`` node in :data:`.fetch.THOMSON_TIME_UNIT` and the time dimension (``dim0``)
    of a beam power or voltage node (``PINJ_<beam>``, ``VBEAM``) in :data:`.fetch.BEAM_TIME_UNIT` (both OMAS
    ``d3d.py``).  They are read rules: the file is not changed.
    '''
    from .fetch import BEAM_TIME_UNIT, THOMSON_TIME_UNIT

    def from_node(n, what, silent_unit=None, rule=None):
        if n is None or n.get("status") != "fetched":
            return None, f"{what} not in the file"
        if silent_unit is not None and not str(n.get("units", "")).strip():
            return (np.atleast_1d(np.asarray(n["data"], float)) * TIME_UNITS[silent_unit],
                    f"{what} [{silent_unit}, the reader's unit ({rule}); server silent]")
        u = str(n.get("units", "")).strip().lower()
        if u not in TIME_UNITS:
            return None, f"{what} has units {n.get('units')!r}, not a time unit of {sorted(TIME_UNITS)}"
        return np.atleast_1d(np.asarray(n["data"], float)) * TIME_UNITS[u], f"{what} [{u}]"

    tree, item, expr = node.get("tree"), node.get("item"), str(node.get("expression", ""))
    if data is not None and item in ("magnetics", "mse", "equilibrium"):
        sub = "geqdsk" if ".RESULTS.GEQDSK." in expr else "aeqdsk" if ".RESULTS.AEQDSK." in expr else "measurements"
        key = {"geqdsk": "GTIME", "aeqdsk": "ATIME"}.get(sub, "MTIME")
        n = get_node(data, f"efit/{tree}/{sub}/{key}")
        if n is not None and n.get("status") == "fetched" and not str(n.get("units", "")).strip():
            # EFIT's MTIME / GTIME / ATIME are in ms (OMAS _common.py); stated in reader_units, used when the server
            # is silent
            return np.atleast_1d(np.asarray(n["data"], float)) * 1e-3, f"{key} [ms, the reader's unit; server silent]"
        return from_node(n, key)
    if data is not None and item == "thomson":
        m = re.search(r"\.TS\.[^.]+\.([^.:]+):", expr)
        if m:
            return from_node(get_node(data, f"thomson/{tree}/{m.group(1)}/TIME"), f"Thomson {m.group(1)} TIME",
                             THOMSON_TIME_UNIT, "THOMSON_TIME_UNIT")
    if item == "beams" and "dim0" in node and not str(node.get("dim0_units", "")).strip() \
            and re.search(r"(::|\.)(PINJ_[^.:]+|VBEAM)$", expr):
        return (np.atleast_1d(np.asarray(node["dim0"], float)) * TIME_UNITS[BEAM_TIME_UNIT],
                f"dim0 [{BEAM_TIME_UNIT}, the reader's unit (BEAM_TIME_UNIT); server silent]")
    found = [(ax, str(node.get(f"dim{ax}_units", "")).strip().lower()) for ax in (0, 1) if f"dim{ax}" in node]
    times = [(ax, u) for ax, u in found if u in TIME_UNITS]
    if len(times) != 1:
        return None, ("no dimension with a time unit" if not times else "two dimensions with time units") + \
            f" (dimension units {[u for _, u in found]})"
    ax, u = times[0]
    return np.atleast_1d(np.asarray(node[f"dim{ax}"], float)) * TIME_UNITS[u], f"dim{ax} [{u}]"


def time_coverage(data, t, items=None):
    '''Whether each fetched item covers the slice time ``t`` [s]: per item and source, the time range of its first
    timed node and whether ``t`` lies inside it (EFIT items: whether ``t`` is a stored EFIT time within 1e-6 s, with
    the nearest stored times; the beam description: whether ``t`` lies inside the time range of its ``nbi/time`` as
    recorded when it was stored).  A report; it steers nothing.'''
    data = _as_data(data)
    out = {}
    for item, by_src in status(data).items():
        if items is not None and item not in items:
            continue
        for src, rec in by_src.items():
            if rec.get("status") != "fetched" or item in KFILE_ITEMS:
                continue
            if item == "beam_description":
                lo, hi = (float(x) for x in rec["time_range_s"])
                out.setdefault(item, {})[src] = {"covered": bool(lo - 1e-9 <= t <= hi + 1e-9), "range_s": [lo, hi],
                                                 "rule": "inside the time range of the description's nbi/time",
                                                 "file": rec.get("file"), "sha256": rec.get("sha256"),
                                                 "trim_window_s": rec.get("trim_window_s")}
                continue
            r = {"covered": None, "reason": "no timed node"}
            for _, n in iter_nodes(data):
                if n.get("item") != item or n.get("tree") != src or n.get("status") != "fetched":
                    continue
                expr = str(n.get("expression", ""))
                if expr.endswith(("MTIME", "GTIME", ":TIME")) or (item == "magnetics" and ".RESULTS." in expr):
                    continue
                tb, how = time_base(n, data)
                if tb is None or tb.size == 0:
                    r = {"covered": None, "reason": how}
                    continue
                if item in ("magnetics", "mse", "equilibrium"):
                    i = int(np.argmin(np.abs(tb - t)))
                    near = sorted(set(float(x) for x in tb[max(i - 1, 0):i + 2]))
                    r = {"covered": bool(abs(tb[i] - t) <= 1e-6), "rule": "a stored EFIT time within 1e-6 s",
                         "nearest_s": near, "time_base": how}
                else:
                    r = {"covered": bool(tb.min() - 1e-9 <= t <= tb.max() + 1e-9), "range_s": [float(tb.min()),
                                                                                             float(tb.max())],
                         "rule": "inside the stored time range", "time_base": how}
                break
            out.setdefault(item, {})[src] = r
    return out


def describe_shot_file(data):
    '''What a discharge file holds, as text: discharge, per item and source the status and reason, the number of
    fetched and missing nodes, and the requests made.'''
    data = _as_data(data)
    meta = data["meta"]
    lines = [f"discharge {meta['discharge']} ({meta['format']} v{meta['format_version']}, created "
             f"{meta['created_utc']})"]
    nodes = list(iter_nodes(data))
    st = status(data)
    for item in ITEMS:
        if item not in st:
            lines.append(f"  {item:15s} not requested")
            continue
        for src, rec in sorted(st[item].items()):
            n_ok = sum(1 for _, n in nodes if n.get("item") == item and n.get("tree") == src
                       and n.get("status") == "fetched")
            n_na = sum(1 for _, n in nodes if n.get("item") == item and n.get("tree") == src
                       and n.get("status") != "fetched")
            line = f"  {item:15s} {src}: {rec['status']} ({n_ok} nodes stored, {n_na} not available)"
            if item == "beam_description" and rec.get("status") == "fetched":
                line = (f"  {item:15s} {src}: {rec['status']} (file {rec.get('file')} beside this file, time "
                        f"{rec['time_range_s'][0]:g} .. {rec['time_range_s'][1]:g} s, trim window "
                        f"{rec.get('trim_window_s')} s, sha256 {str(rec.get('sha256'))[:12]})")
            if rec.get("reason"):
                line += f" -- {rec['reason']}"
            lines.append(line)
    lines.append(f"  device          {'stored: ' + str(data['device']['source']) if 'device' in data else 'none'}")
    lines.append(f"  requests        {len(meta.get('requests', {}))}")
    return "\n".join(lines)
