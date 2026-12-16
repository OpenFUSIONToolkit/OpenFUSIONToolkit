#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! The EFIT run's equilibrium of one slice from the discharge file: a g-file written with TokaMaker's own writer
(:func:`write_gfile`) and the boundary points (:func:`gfile_arrays`)

The ``equilibrium`` item of :func:`.fetch.fetch_discharge` stores the run's g-file block (OMAS ``_efit.json``:
``RESULTS.GEQDSK``); ``BCENTR``, ``RZERO`` and ``GTIME`` come with the ``magnetics`` item.  Values are written as
stored (EFIT's g-file units and signs); nothing is converted.
'''
import hashlib

import numpy as np

from . import shot_file as sf

#: Nodes of the g-file block that :func:`gfile_arrays` reads (the limiter ``XLIM``, ``YLIM`` is optional).
GFILE_NODES = ("R", "Z", "PSIRZ", "RMAXIS", "ZMAXIS", "SSIMAG", "SSIBRY", "CPASMA", "FPOL", "PRES", "FFPRIM",
               "PPRIME", "QPSI", "NBBBS", "RBBBS", "ZBBBS", "BCENTR", "RZERO", "GTIME")


def _source(data, source):
    have = sorted((data.get("efit") or {}).keys())
    if source is None:
        if len(have) != 1:
            raise ValueError(f"the discharge file has EFIT sources {have}: name one with source=...")
        return have[0]
    if source not in have:
        raise ValueError(f"the discharge file has no EFIT source {source!r} (it has {have})")
    return source


def _at(node, name, nt, i):
    '''A g-file node at time index ``i``: a one-dimensional grid or limiter is returned whole; a node with exactly
    one axis of the time base's length is taken along it; a single value is returned as it is; any other shape is
    refused.'''
    a = np.asarray(node["data"], float)
    if name in ("R", "Z", "XLIM", "YLIM") and a.ndim == 1:      # one grid or limiter for every time
        return a
    axes = [ax for ax in range(a.ndim) if a.shape[ax] == nt]
    if len(axes) == 1:
        return np.take(a, i, axis=axes[0])
    if a.ndim == 0 or (a.ndim == 1 and a.size == 1):
        return a.reshape(-1)
    raise ValueError(f"g-file node {name}: array of shape {a.shape} with a time base of {nt}: the time axis cannot be "
                     "decided; refused")


def gfile_arrays(data, t, *, source=None, time_tol_s=1e-6):
    '''The EFIT run's g-file of the slice at ``t`` [s] as a raw g-file dictionary (the keys of TokaMaker's
    ``eqdsk`` reader and writer), from the discharge file.

    @param data The discharge file (path) or its :func:`.shot_file.read_shot_file` dictionary
    @param t A stored g-file time (``GTIME``) within ``time_tol_s``; any other time is refused with the nearest ones
    @result ``(g, record)``.  ``PSIRZ`` must be stored as (time,) x (``Z``, ``R``); the boundary is the first
    ``NBBBS`` points of ``RBBBS``, ``ZBBBS``; the limiter is included when stored.
    '''
    data = sf._as_data(data)
    src = _source(data, source)
    geq = data["efit"][src].get("geqdsk") or {}
    ok = {k: n for k, n in geq.items() if isinstance(n, dict) and n.get("status") == "fetched"}
    missing = [k for k in GFILE_NODES if k not in ok]
    if missing:
        raise ValueError(f"EFIT run {src!r}: the discharge file lacks g-file nodes {missing}: fetch them with "
                         "fetch_discharge(..., equilibrium=True)")
    tb, how = sf.time_base(ok["PSIRZ"], data)
    if tb is None:
        raise ValueError(f"g-file block of {src!r}: no time base ({how})")
    i = int(np.argmin(np.abs(tb - t)))
    if abs(tb[i] - t) > time_tol_s:
        near = sorted(set(float(x) for x in tb[max(i - 1, 0):i + 2]))
        raise ValueError(f"t = {t} s is not a stored g-file (GTIME) time (tolerance {time_tol_s:g} s); nearest stored "
                         f"times {near} s")
    v = {k: _at(n, k, tb.size, i) for k, n in ok.items() if k in GFILE_NODES + ("XLIM", "YLIM")}
    R, Z, psi = v["R"].ravel(), v["Z"].ravel(), np.asarray(v["PSIRZ"], float)
    if psi.shape != (Z.size, R.size):
        raise ValueError(f"g-file block of {src!r}: PSIRZ of shape {psi.shape} at one time is not (Z, R) = "
                         f"({Z.size}, {R.size}); refused")
    nb = int(round(float(np.ravel(v["NBBBS"])[0])))
    if not 3 <= nb <= min(v["RBBBS"].size, v["ZBBBS"].size):
        raise ValueError(f"g-file block of {src!r}: NBBBS = {nb} boundary points not stored")
    scal = {k: float(np.ravel(v[k])[0]) for k in ("RMAXIS", "ZMAXIS", "SSIMAG", "SSIBRY", "CPASMA", "BCENTR", "RZERO")}
    g = {"CASE": np.array(["  EFIT  ", f"{src[:8]:>8s}", f"{tb[i] * 1e3:7.1f}m"[:8], "        ", "        ",
                           "        "]),
         "NW": R.size, "NH": Z.size, "RDIM": float(R[-1] - R[0]), "ZDIM": float(Z[-1] - Z[0]),
         "RCENTR": scal["RZERO"], "RLEFT": float(R[0]), "ZMID": float(0.5 * (Z[0] + Z[-1])),
         "RMAXIS": scal["RMAXIS"], "ZMAXIS": scal["ZMAXIS"], "SIMAG": scal["SSIMAG"], "SIBRY": scal["SSIBRY"],
         "BCENTR": scal["BCENTR"], "CURRENT": scal["CPASMA"], "PSIRZ": psi,
         "NBBBS": nb, "RBBBS": v["RBBBS"].ravel()[:nb], "ZBBBS": v["ZBBBS"].ravel()[:nb]}
    for k in ("FPOL", "PRES", "FFPRIM", "PPRIME", "QPSI"):
        g[k] = np.asarray(v[k], float).ravel()
        if g[k].size != R.size:
            raise ValueError(f"g-file block of {src!r}: {k} has {g[k].size} values for {R.size} grid points")
    lim = "XLIM" in v and "YLIM" in v and v["XLIM"].size == v["YLIM"].size and v["XLIM"].size > 0
    g["LIMITR"] = int(v["XLIM"].size) if lim else 0
    if lim:
        g["RLIM"], g["ZLIM"] = v["XLIM"].ravel(), v["YLIM"].ravel()
    rec = {"source": src, "time_s": float(tb[i]), "time_base": how, "limiter": "stored" if lim else "not stored",
           "units": "as stored by the EFIT run (g-file units and signs)"}
    return g, rec


def write_gfile(data, t, path, *, source=None, time_tol_s=1e-6):
    '''Write the EFIT run's g-file of the slice at ``t`` [s] to ``path`` with TokaMaker's own writer
    (``TokaMaker.eqdsk.write_geqdsk``), from the discharge file (:func:`gfile_arrays`).

    @result Record: the path, its SHA-256, the source and time, and the boundary points ``(n, 2)`` [m] (the anchor
    of a kinetic fit, ``kinetic_slice_data(boundary=...)``)
    '''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import write_geqdsk
    g, rec = gfile_arrays(data, t, source=source, time_tol_s=time_tol_s)
    write_geqdsk(g, str(path))
    with open(path, "rb") as fh:
        rec.update(path=str(path), sha256=hashlib.sha256(fh.read()).hexdigest(),
                   writer="OpenFUSIONToolkit.TokaMaker.eqdsk.write_geqdsk")
    rec["boundary"] = np.column_stack((g["RBBBS"], g["ZBBBS"]))
    return rec
