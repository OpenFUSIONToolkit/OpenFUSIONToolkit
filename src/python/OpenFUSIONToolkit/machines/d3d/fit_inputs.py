#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! From the discharge file to fit inputs: the tables of one slice with the groups of one kind of fit
(:func:`slice_tables`, :data:`FIT_KINDS`) and the kinetic fit's other inputs (:func:`kinetic_inputs`); the tables to
the kinetic fit's measurement set (:func:`to_measurement_set`) or to the solver's reconstruction constraints
(:func:`to_constraints`); a stored transport-code run to current-model sources (:func:`transport_code_sources`)
'''
import ast
import os
import re

import numpy as np

from . import shot_file as sf
from .shot_file import TIME_UNITS
from .tables import EFIT_GROUP_NODES, KFILE_SIGMA_MODELS, TWO_PI

# =====================================================================================================
# From the discharge file to the tables of one slice
# =====================================================================================================
#: Kinds of fit and the measurement groups each takes from the discharge file.  ``magnetics``: the magnetic groups
#: present (the diamagnetic flux only when it was fetched); ``magnetics_mse``: the same plus MSE (required);
#: ``kinetic``: the magnetic groups, plus MSE only with ``mse=True`` (the kinetic fit then decides which groups it
#: fits, ``kinetic.fit.FitSettings.fit_groups``), and :func:`kinetic_inputs` for the profiles and beams.
FIT_KINDS = ("magnetics", "magnetics_mse", "kinetic")
MAGNETIC_GROUPS = ("flux_loop", "bpol_probe", "pf_current", "ip", "diamagnetic_flux")
#: Arrays of a k-file that make a group present (as :func:`.tables.kfile_tables` reads them).
_KFILE_GROUP_KEYS = {"flux_loop": ("COILS",), "bpol_probe": ("EXPMP2",), "ip": ("PLASMA",),
                     "pf_current": ("BRSP", "ECURRT"), "diamagnetic_flux": ("DFLUX",), "mse": ("TGAMMA",)}


def _efit_source(data, source):
    have = sorted((data.get("efit") or {}).keys())
    if source is not None:
        if source not in have:
            raise ValueError(f"the discharge file has no EFIT source {source!r} (it has {have})")
        return source
    if len(have) != 1:
        raise ValueError(f"the discharge file has EFIT sources {have}: name one with source=...")
    return have[0]


def _groups_for(fit, mse, present):
    if fit not in FIT_KINDS:
        raise ValueError(f"fit must be one of {FIT_KINDS}, got {fit!r}")
    if mse and fit != "kinetic":
        raise ValueError("mse=True is the kinetic fit's option; for a magnetics fit with MSE use fit='magnetics_mse'")
    groups = [g for g in MAGNETIC_GROUPS if g in present]
    for g in ("flux_loop", "bpol_probe", "pf_current", "ip"):
        if g not in present:
            raise ValueError(f"group '{g}' is not in the discharge file's EFIT input: a {fit} fit needs it")
    if fit == "magnetics_mse" or mse:
        if "mse" not in present:
            raise ValueError("MSE is not in the discharge file: fetch it with fetch_discharge(..., mse=True)")
        groups.append("mse")
    return groups


def _row(node, name, tb, i):
    '''The values of one EFIT node at time index ``i`` of its run's time base ``tb``'''
    a = np.asarray(node["data"], float)
    nt = tb.size
    if a.ndim == 1 and a.size == nt:
        return a[i:i + 1]
    if a.ndim == 2:
        axes = [ax for ax in (0, 1) if a.shape[ax] == nt]
        if len(axes) == 1:
            return np.take(a, i, axis=axes[0])
        if len(axes) == 2:
            raise ValueError(f"EFIT node {name}: both axes of its {a.shape} array have the length of the time base "
                             f"({nt}): the time axis cannot be decided; refused")
    raise ValueError(f"EFIT node {name}: array of shape {a.shape} is not on its run's time base of {nt} times")


#: Equality of two stored EFIT times [s] (the a-file time ``ATIME`` of ``PSIREF`` against the slice's ``MTIME``):
#: equal within 4 machine epsilons of the time, the round-off of converting either to seconds.  An EFIT run writes
#: both from the same slice times, so a time it holds in both is the same stored value; the tolerance admits only
#: that conversion (when the two nodes state different time units) and is far below any spacing of EFIT times.  No
#: interpolation and no nearest time.
EFIT_TIME_MATCH_RTOL = 4.0 * np.finfo(float).eps


def _psiref_at(node, data, t_slice):
    '''``(PSIREF at the slice, record)`` from the run's a-file block, on its own time base ``ATIME``, at the slice time
    ``t_slice`` [s] (the slice's ``MTIME``) by exact time match (:data:`EFIT_TIME_MATCH_RTOL`)'''
    tb, how = sf.time_base(node, data)
    if tb is None:
        raise ValueError(f"PSIREF of the EFIT run: its time base is not usable: {how}")
    hit = np.flatnonzero(np.abs(tb - t_slice) <= EFIT_TIME_MATCH_RTOL * abs(t_slice))
    if hit.size == 0:
        raise ValueError(f"t = {t_slice:.9g} s: the EFIT run stores no reference flux PSIREF at this time (its a-file "
                         f"time base ATIME holds {tb.size} times from {tb.min():.9g} to {tb.max():.9g} s, not this "
                         "one: the run wrote no a-file result here), so flux_storage='relative' cannot be used at "
                         "this time; use another stored time or the k-file route")
    if hit.size > 1:
        raise ValueError(f"t = {t_slice:.9g} s: the EFIT run's a-file time base ATIME holds this time "
                         f"{hit.size} times; refused")
    k = int(hit[0])
    return _row(node, "PSIREF", tb, k), {"node": node.get("expression"), "time_base": how, "index": k,
                                         "n_times": int(tb.size), "match": "exact time"}


def efit_averaging_window(data, t, *, source=None, units=None):
    '''The EFIT run's averaging window of the measurements at the slice ``t`` [s]: ``2 x TAVEM`` (EFIT input
    documentation: ``TAVEM`` is the half-width of the window over which the run averaged its measurements), from the
    run's a-file block (fetched with the ``magnetics`` item, :data:`.fetch.AEQDSK_NODES`) on its own time base
    ``ATIME`` by exact time match (:data:`EFIT_TIME_MATCH_RTOL`; no interpolation, no nearest time).  The stored
    time unit of ``TAVEM`` is used (:data:`.shot_file.TIME_UNITS`); an empty or unknown one is refused unless stated
    (``units="s"`` or ``"ms"``).  The result is what ``slice_tables(..., time_window=...)`` takes.

    @result ``(time_window_s, record)``; the record holds ``tavem_s``, the node, its stored unit and the time match
    '''
    data = sf._as_data(data)
    src = _efit_source(data, source)
    node = (data["efit"][src].get("aeqdsk") or {}).get("TAVEM")
    if not node or node.get("status") != "fetched":
        where = f"/efit/{src}/aeqdsk/TAVEM"
        if not node:
            why = (f"the discharge file holds no node {where}, the only place it is looked for (a file whose "
                   "magnetics item was fetched before TAVEM was requested does not hold it)")
            remedy = ("call fetch_discharge on this file again with the current version (it fetches only the nodes "
                      "the file does not hold yet)")
        else:
            why = f"{where} is recorded as not available by the fetch: {node.get('reason', '')}"
            remedy = "fetch it again with refetch=True if the server now holds it"
        own = [n.get("expression") for p, n in sf.iter_nodes(data) if p.startswith("extra/")
               and str(n.get("expression", "")).upper().endswith("AEQDSK.TAVEM")]
        seen = (f"; the file's user-named extra nodes hold {own}, which are not read (extra nodes are the user's "
                "own, outside the readers)") if own else ""
        raise ValueError(f"EFIT run {src!r}: TAVEM not readable: {why}{seen}.  Remedy: {remedy}, or state the "
                         "averaging window yourself")
    tb, how = sf.time_base(node, data)
    if tb is None:
        raise ValueError(f"TAVEM of the EFIT run: its time base is not usable: {how}")
    hit = np.flatnonzero(np.abs(tb - t) <= EFIT_TIME_MATCH_RTOL * abs(t))
    if hit.size != 1:
        raise ValueError(f"t = {t:.9g} s: the EFIT run's a-file time base ATIME holds this time {hit.size} times "
                         "(exactly one is needed: no interpolation, no nearest time); refused")
    stored = str(node.get("units", "") or "")
    key = str(units if units is not None else stored).replace(" ", "").lower()
    if key not in TIME_UNITS:
        raise ValueError(f"TAVEM: {'stated' if units is not None else 'stored'} unit {key!r} is not a time unit of "
                         f"{sorted(TIME_UNITS)}; state it with units='s' or 'ms'")
    skey = stored.replace(" ", "").lower()
    if units is not None and skey in TIME_UNITS and TIME_UNITS[skey] != TIME_UNITS[key]:
        raise ValueError(f"TAVEM: stated unit {units!r} contradicts the stored unit {stored!r}; refused")
    k = int(hit[0])
    tavem = float(_row(node, "TAVEM", tb, k)[0]) * TIME_UNITS[key]
    if not (np.isfinite(tavem) and tavem > 0):
        raise ValueError(f"TAVEM at t = {t:.9g} s is {tavem!r}: not a positive half-width; refused")
    return 2.0 * tavem, {"tavem_s": tavem, "node": node.get("expression"), "units": stored,
                         "unit_source": "caller" if units is not None else "server", "time_base": how, "index": k,
                         "match": "exact time", "rule": "time_window = 2 x TAVEM (TAVEM: half-width)"}


def _nearest(tb, t, tol, what):
    i = int(np.argmin(np.abs(tb - t)))
    if abs(tb[i] - t) > tol:
        near = sorted(set(float(x) for x in tb[max(i - 1, 0):i + 2]))
        raise ValueError(f"t = {t} s is not a stored {what} time (tolerance {tol:g} s); nearest stored times "
                         f"{near} s")
    return i


#: How the measured plasma current's rate of change at a slice is formed for the OPTIONAL ramp-up term of the kinetic
#: fit (:func:`ip_ramp_measure`; ``kinetic.fit.FitSettings.ramp_rule``).
IP_RAMP_RULE = ("d|Ip|/dt at the slice = the central difference of |PLASMA| (the EFIT run's measured plasma current, "
                "its measurement block) over the stored times just before and just after the slice's stored time "
                "(MTIME); the window is those two times.  |Ip|: a ramp-up has d|Ip|/dt > 0 in every Ip / B_T sign "
                "combination.  The history (every stored time up to the slice) is kept for the lagged rate's record")


def ip_ramp_measure(data, t, *, source, time_tol_s=1e-6):
    '''! The measured d|Ip|/dt at a slice for the OPTIONAL ramp-up term (:data:`IP_RAMP_RULE`)

    @param data Loaded discharge file (:func:`.shot_file.read_shot_file`)
    @param t Slice time [s] (a stored time of the run, within ``time_tol_s``)
    @param source EFIT run (tree) whose measurement block holds PLASMA
    @result dict for ``kinetic.fit.FitSettings.ramp_measure``: ``dip_dt_A_per_s``, ``t_s``, ``history``
            (``t_s``, ``ip_abs_A`` at the stored times up to the slice) and ``record`` (rule, window, samples, trace)
    '''
    run = (data.get("efit") or {}).get(source) or {}
    node = (run.get("measurements") or {}).get("PLASMA")
    if not isinstance(node, dict) or node.get("status") != "fetched":
        raise ValueError(f"the discharge file holds no measured plasma current (PLASMA) of the EFIT run {source!r}")
    tb, how = sf.time_base(node, data)
    if tb is None:
        raise ValueError(f"the measured plasma current's time base is not usable: {how}")
    ip = np.abs(np.ravel(np.asarray(node["data"], float)))
    if ip.size != tb.size:
        raise ValueError(f"PLASMA has {ip.size} values on a time base of {tb.size} times; refused")
    order = np.argsort(tb)
    tb, ip = tb[order], ip[order]
    i = _nearest(tb, t, time_tol_s, "EFIT (MTIME)")
    if i == 0 or i == tb.size - 1 or not np.all(np.isfinite(ip[i - 1:i + 2])):
        raise ValueError(f"d|Ip|/dt at t = {t} s needs finite stored plasma-current samples on both sides of the slice "
                         f"(index {i} of {tb.size}); refused")
    dip = float((ip[i + 1] - ip[i - 1]) / (tb[i + 1] - tb[i - 1]))
    hk = np.isfinite(ip[:i + 1])
    return dict(dip_dt_A_per_s=dip, t_s=float(tb[i]),
                history=dict(t_s=[float(x) for x in tb[:i + 1][hk]], ip_abs_A=[float(x) for x in ip[:i + 1][hk]]),
                record=dict(rule=IP_RAMP_RULE, source=f"EFIT run {source}: measurement block PLASMA (|Ip|)",
                            time_base=how, window_s=[float(tb[i - 1]), float(tb[i + 1])],
                            samples_A=[float(x) for x in ip[i - 1:i + 2]], ip_abs_A=float(ip[i]),
                            trace_data_sha256=node.get("data_sha256"), expression=node.get("expression")))


def _f0_at(run, data, t, tol):
    '''``(F0 = BCENTR x RZERO at t, source)`` from the run's g-file block, or ``(None, reason)``'''
    geq = run.get("geqdsk", {})
    b, r = geq.get("BCENTR"), geq.get("RZERO")
    if not (b and r and b.get("status") == "fetched" and r.get("status") == "fetched"):
        return None, "BCENTR / RZERO not in the discharge file"
    tb, how = sf.time_base(b, data)
    if tb is None:
        return None, f"BCENTR has no time base: {how}"
    try:
        i = _nearest(tb, t, tol, "g-file (GTIME)")
        bv = float(_row(b, "BCENTR", tb, i)[0])
        rv = np.asarray(r["data"], float)
        rv = float(rv.ravel()[0]) if rv.size == 1 else float(_row(r, "RZERO", tb, i)[0])
    except ValueError as e:
        return None, str(e)
    return bv * rv, f"EFIT run BCENTR x RZERO at {tb[i]:.6g} s ({how})"


_GROUP_PARTS = {"pf_current": ("f_coil", "e_coil")}
#: The ways to give the plasma-current uncertainty when the EFIT run stores no Ip fit weight (``FWTPASMA``).
IP_SIGMA_SOURCES = ("kfile",)


def _uncertainty_record(arrays, groups, src):
    '''Where each group's uncertainty comes from on the stored-array route (recorded in ``meta``)'''
    nodes = {}
    for g in groups:
        parts = _GROUP_PARTS.get(g, (g,))
        sig, wt = [EFIT_GROUP_NODES[p][1] for p in parts], [EFIT_GROUP_NODES[p][2] for p in parts]
        if all(k in arrays for k in wt):
            nodes[g] = {"weights": wt, "stored_uncertainty_checked": [k for k in sig if k in arrays]}
    return {"route": "stored", "weight_convention": "folded", "nodes": nodes,
            "text": f"EFIT run {src}: 1 / stored fit weight (weights stored folded with the uncertainty)"}


def _constants_kfile(run, t, kfile_name, src, time_tol_s, what):
    '''``(name, namelist)`` of the stored k-file whose constants a bit rule takes: ``kfile_name`` when given, else
    the one at ``t``, else the only one.'''
    ks = {name: n for name, n in (run.get("kfiles") or {}).items() if isinstance(n, dict) and n.get("kind") == "node"}
    if kfile_name is not None:
        if kfile_name not in ks:
            raise ValueError(f"ip_kfile {kfile_name!r} is not a stored k-file of source {src!r} ({sorted(ks)})")
        name = kfile_name
    else:
        at_t = [k for k, n in ks.items() if abs(float(n.get("time_s", np.nan)) - t) <= time_tol_s]
        cands = at_t or list(ks)
        if len(cands) != 1:
            raise ValueError(f"{what}: {'no' if not cands else 'more than one'} stored k-file to take the constants "
                             f"from ({sorted(ks)}): name one with ip_kfile=...")
        name = cands[0]
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, name)
        with open(p, "w") as fh:
            fh.write(str(ks[name]["data"]))
        from .device import _read_namelist
        return name, _read_namelist(p)


def _mse_kfile_mse_er(run, t, src, time_tol_s, er_corrected):
    '''The MSE table of the stored k-file at ``t`` of the run's switch-on store (``/efit/<run>/kfiles_mse_er``, EFIT's
    own MSE E_r correction on): the k-file's own MSE block (``TGAMMA`` -- EFIT's corrected angle --, ``SGAMMA``,
    ``FWTGAM`` and the chord geometry) read by the k-file reader, with the checks that the text switches the
    correction on and that EFIT applied it (``TGAMMA`` differs from ``TGAMMAUNCOR`` on every active chord).
    ``(table, record)``.'''
    from .device import _read_namelist
    from .tables import _mse_table
    if er_corrected is not True:
        raise ValueError("mse_from_kfile=True: the k-file's TGAMMA is EFIT's E_r-corrected angle: state "
                         "er_corrected=True")
    store = {k: n for k, n in (run.get("kfiles_mse_er") or {}).items() if isinstance(n, dict)
             and n.get("kind") == "node" and n.get("status") == "fetched"}
    at_t = [k for k, n in store.items() if abs(float(n.get("time_s", np.nan)) - t) <= time_tol_s]
    if len(at_t) != 1:
        off = sorted(k for k, n in (run.get("kfiles") or {}).items() if isinstance(n, dict)
                     and n.get("kind") == "node" and abs(float(n.get("time_s", np.nan)) - t) <= time_tol_s)
        held = sorted((k, float(n.get("time_s", np.nan))) for k, n in store.items())
        raise ValueError(
            f"mse_from_kfile=True: {'no' if not at_t else 'more than one'} k-file of EFIT run {src!r} with EFIT's MSE "
            f"E_r switch on (MSE_USECER = 1) at t = {t} s in the discharge file (switch-on k-files held: {held})"
            + (f"; the k-file(s) {off} at this time are of the other kind (the bit rules' store, not used for the "
               "corrected MSE)" if off else "")
            + ": fetch it with fetch_kinetic(..., profile_tree=...), which generates it with the switch on, or store "
            "one with add_kfile(..., item='kfiles_mse_er')")
    name = at_t[0]
    node = store[name]
    text = str(node["data"])
    usecer = sf.kfile_mse_usecer(text)
    if usecer != 1:
        raise ValueError(f"k-file {name} of the switch-on store sets MSE_USECER = {usecer}: not EFIT's E_r-corrected "
                         "MSE; refused")
    import tempfile
    with tempfile.TemporaryDirectory() as tmp:
        p = os.path.join(tmp, name)
        with open(p, "w") as fh:
            fh.write(text)
        nl = _read_namelist(p)
    if "TGAMMAUNCOR" not in nl:
        raise ValueError(f"k-file {name}: no TGAMMAUNCOR, so whether EFIT applied its E_r correction cannot be "
                         "checked; refused")
    tab = _mse_table(nl, True, None, False, "efit_sgamma")
    n_act, n_diff = tab.meta["n_active"], tab.meta["n_tgamma_differs_from_uncorrected"]
    if n_act == 0:
        raise ValueError(f"k-file {name}: no active MSE chord; refused")
    if n_diff != n_act:
        raise ValueError(f"k-file {name}: EFIT's E_r correction was not applied (TGAMMA equals TGAMMAUNCOR on "
                         f"{n_act - n_diff} of {n_act} active chords; EFIT does this when it finds no CER data for "
                         "the time, and then also sets the chords' SGAMMA to 100); refused")
    certree = re.findall(r"(?i)(?:^|[\s,])mse_certree\s*=\s*([^\s,/]*)", text)
    tab.meta.update(input=f"k-file {name} ({node.get('expression')}, sha256 {node.get('sha256')})",
                    er_correction="EFIT's own (k-file with MSE_USECER = 1; TGAMMA is the corrected angle, TGAMMAUNCOR "
                                  "the uncorrected)",
                    MSE_USECER=usecer, MSE_CERTREE=certree[0] if certree else None)
    return tab, {"route": "k-file with EFIT's MSE E_r switch on", "kfile": name, "sha256": node.get("sha256"),
                 "text": f"k-file {name}: SGAMMA (sigma), FWTGAM (weights), TGAMMA (EFIT's corrected angle)"}


#: The MSE sigmas a fitted state can be rescored with, a record only (:func:`mse_sigma_of`,
#: :func:`mse_sigma_rescore`): ``"efit_tree"``, the EFIT run's stored ``1 / FWTGAM`` (the default route's MSE sigma),
#: and ``"kfile"``, ``SGAMMA / FWTGAM`` of the run's k-file at the slice (EFIT's own; the profile-fit route's).
MSE_SIGMA_SOURCES = ("efit_tree", "kfile")


def mse_sigma_of(data, t, sigma_source, *, source=None, kfile_item="kfiles", time_tol_s=1e-6):
    '''The per-chord MSE sigma of one of :data:`MSE_SIGMA_SOURCES` at the slice ``t`` [s] as a fit uses it (sigma
    over weight: the uncertainty of the angle a chord is scored with), NaN on a chord without a positive weight and
    sigma, for a rescore (:func:`mse_sigma_rescore`).  Reads only; nothing of a fit's inputs depends on it.

    ``"efit_tree"``: ``1 / FWTGAM`` of the EFIT run's stored MSE arrays at the stored time ``t`` (weight 1, as
    :func:`.tables.efit_array_tables` builds the default route's MSE group).  ``"kfile"``: ``SGAMMA / FWTGAM`` (or
    ``SIGGAM``) of the run's stored k-file at ``t`` in the store ``kfile_item`` (``"kfiles"``, the bit rules'
    k-files, or ``"kfiles_mse_er"``, the switch-on ones, whose MSE block the profile-fit route scores with).  A
    ``ValueError`` says what the file does not hold.

    @result ``{"labels": ["mse_000", ...], "sigma": array, "rule", "input"}`` (labels by chord index, as the MSE
    tables name the chords)
    '''
    if sigma_source not in MSE_SIGMA_SOURCES:
        raise ValueError(f"sigma_source must be one of {MSE_SIGMA_SOURCES}, not {sigma_source!r}")
    data = sf._as_data(data)
    src = _efit_source(data, source)
    run = data["efit"][src]
    if sigma_source == "efit_tree":
        node = (run.get("mse") or {}).get("FWTGAM")
        sil = (run.get("measurements") or {}).get("SILOPT")
        if not (isinstance(node, dict) and node.get("status") == "fetched"):
            raise ValueError(f"the discharge file holds no FWTGAM of EFIT run {src!r} (not stored)")
        if not (isinstance(sil, dict) and sil.get("status") == "fetched"):
            raise ValueError(f"the discharge file holds no SILOPT of EFIT run {src!r} (the runs' time base)")
        tb, how = sf.time_base(sil, data)
        if tb is None:
            raise ValueError(f"the EFIT run's time base is not usable: {how}")
        i = _nearest(tb, t, time_tol_s, "EFIT (MTIME)")
        fw = np.asarray(_row(node, "FWTGAM", tb, i), float).ravel()
        pos = np.isfinite(fw) & (fw > 0)
        sig = np.where(pos, 1.0 / np.where(pos, fw, 1.0), np.nan)
        rule = "1 / FWTGAM of the EFIT run's stored MSE arrays (weight 1): the default route's MSE sigma"
        inp = f"EFIT run {src}: stored arrays at {tb[i]:.6g} s ({how})"
    else:
        from .device import _num, _read_namelist
        store = {k: n for k, n in (run.get(kfile_item) or {}).items() if isinstance(n, dict)
                 and n.get("kind") == "node" and n.get("status") == "fetched"}
        at_t = [k for k, n in store.items() if abs(float(n.get("time_s", np.nan)) - t) <= time_tol_s]
        if len(at_t) != 1:
            raise ValueError(f"{'no' if not at_t else 'more than one'} k-file of EFIT run {src!r} at t = {t} s in "
                             f"/efit/{src}/{kfile_item} (not stored)")
        name = at_t[0]
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, name)
            with open(p, "w") as fh:
                fh.write(str(store[name]["data"]))
            nl = _read_namelist(p)
        key = "SGAMMA" if "SGAMMA" in nl else "SIGGAM"
        if any(k not in nl for k in ("TGAMMA", key, "FWTGAM")):
            raise ValueError(f"k-file {name}: no MSE block (TGAMMA, {key}, FWTGAM)")
        n = _num(nl, "TGAMMA").size
        sg, fw = _num(nl, key, n), _num(nl, "FWTGAM", n)
        pos = np.isfinite(sg) & (sg > 0) & np.isfinite(fw) & (fw > 0)
        sig = np.where(pos, sg / np.where(pos, fw, 1.0), np.nan)
        rule = f"{key} / FWTGAM of the k-file {name} (EFIT's own MSE sigma): the profile-fit route's MSE sigma"
        inp = f"k-file {name} of /efit/{src}/{kfile_item} (sha256 {store[name].get('sha256')})"
    return {"labels": [f"mse_{k:03d}" for k in range(sig.size)], "sigma": sig, "rule": rule, "input": inp}


def mse_sigma_rescore(rows, other, *, fit_rule):
    '''The MSE chi^2 of a fitted state rescored with another sigma, a record only: it reads the fit's own MSE rows
    and changes nothing.

    @param rows The fit's MSE constraint rows (``record["constraints"]["mse_polarisation_angle"]`` of a kinetic fit:
    ``source`` (chord label), ``measured``, ``measured_error_upper`` (sigma), ``reconstructed``, ``weight``)
    @param other :func:`mse_sigma_of` of the other sigma; chords are matched by label (the chord index)
    @param fit_rule What the fit's own sigma is (text)
    @result ``{"chi2_other", "chi2_fit", "n_chords", "per_chord": [...], "not_scored", ...}``: per chord the label,
    the fit's sigma (sigma / weight), the other sigma, their ratio and both chi^2; ``chi2_fit`` is the fit's own
    MSE chi^2 over the same chords; a chord of the fit without a usable other sigma is listed in ``not_scored`` and
    left out of both sums
    '''
    sig_o = dict(zip(other["labels"], np.asarray(other["sigma"], float)))
    per, miss = [], []
    for r in rows:
        lab = str(r["source"])
        so = sig_o.get(lab, np.nan)
        if not (np.isfinite(so) and so > 0):
            miss.append(lab)
            continue
        d = float(r["reconstructed"]) - float(r["measured"])
        sf_ = float(r["measured_error_upper"]) / float(r["weight"])
        per.append(dict(label=lab, sigma_fit=sf_, sigma_other=float(so), ratio_other_over_fit=float(so) / sf_,
                        chi2_fit=(d / sf_) ** 2, chi2_other=(d / float(so)) ** 2))
    return dict(record_only="steers nothing: the fitted state's MSE chi2 recomputed with the other sigma; the fit "
                            "and its weights are unchanged",
                fit_sigma=fit_rule, other_sigma=other["rule"], other_input=other["input"],
                chord_match="by chord index (mse_NNN)", n_chords=len(per),
                chi2_fit=float(sum(c["chi2_fit"] for c in per)), chi2_other=float(sum(c["chi2_other"] for c in per)),
                per_chord=per, not_scored=miss)


def _e_coil_sigma_kfile(arrays, run, t, time_window, device, ip_kfile, src, time_tol_s):
    '''E-coil uncertainties [A] by EFIT's bit rule ``max(SERROR |I|, VBIT BITEC)`` of :func:`.tables.kfile_tables`
    with the constants of a stored k-file (the one ``ip_sigma="kfile"`` uses) and the measured E-coil currents of the
    stored arrays.  Returns ``(sigma, record)``.'''
    from .tables import kfile_tables
    name, nl = _constants_kfile(run, t, ip_kfile, src, time_tol_s, "e_coil_sigma='kfile'")
    need = [k for k in ("SERROR", "VBIT", "BITEC") if k not in nl]
    if need:
        raise ValueError(f"e_coil_sigma='kfile': k-file {name} lacks {need}")
    ne = len(device.e_coils["labels"])
    cur = np.ravel(np.asarray(arrays["ECCURT"], float))[:ne]
    sub = {k: nl[k] for k in ("SERROR", "VBIT", "BITEC")}
    sub.update(ECURRT=list(cur), FWTEC=[0.0] * ne, IECURR=1)
    tab = kfile_tables(sub, device, groups=["pf_current"], sigma_model="default", time=t,
                       time_window=time_window).tables["pf_current"]
    return np.asarray(tab.sigma, float), {"route": "k-file bit rule", "kfile": name, "rule": tab.meta["sigma_rule"],
                                          "kfile_sha256": run["kfiles"][name].get("sha256")}


def _ip_table(arrays, run, t, time_window, device, ip_sigma, ip_kfile, src, time_tol_s):
    '''The ``ip`` table of the stored-array route when the run stores no Ip fit weight: EFIT's bit rule
    ``max(SERROR |Ip|, VBIT BITIP)`` with the constants of a k-file of the discharge (``ip_sigma="kfile"``, the rule
    of :func:`.tables.kfile_tables`), or the caller's value [A].  Returns ``(table, record)``.'''
    from .tables import ChannelTable, kfile_tables
    ip = float(np.ravel(np.asarray(arrays["PLASMA"], float))[0])
    ks = {name: n for name, n in (run.get("kfiles") or {}).items() if isinstance(n, dict) and n.get("kind") == "node"}
    if ip_sigma is None:
        have = (f"the discharge file holds k-file(s) {sorted(ks)} of source {src!r}: pass ip_sigma='kfile' for "
                "EFIT's bit rule max(SERROR |Ip|, VBIT BITIP) with that k-file's constants, or ip_sigma=<value in A>"
                if ks else "the discharge file holds no k-file of this source (fetch_discharge(..., kfiles=[...]) or "
                "add_kfile) for EFIT's bit rule: pass ip_sigma=<value in A>")
        raise ValueError(f"EFIT run {src!r} stores no plasma-current fit weight or uncertainty (FWTPASMA, SIGPASMA): "
                         f"{have}.  No uncertainty is assumed.")
    if isinstance(ip_sigma, str):
        if ip_sigma not in IP_SIGMA_SOURCES:
            raise ValueError(f"ip_sigma must be one of {IP_SIGMA_SOURCES} or a value [A]")
        name, nl = _constants_kfile(run, t, ip_kfile, src, time_tol_s, "ip_sigma='kfile'")
        need = [k for k in ("SERROR", "VBIT", "BITIP", "FWTCUR") if k not in nl]
        if need:
            raise ValueError(f"ip_sigma='kfile': k-file {name} lacks {need}")
        sub = {k: nl[k] for k in ("SERROR", "VBIT", "BITIP", "FWTCUR")}
        sub["PLASMA"] = [ip]
        table = kfile_tables(sub, device, groups=["ip"], sigma_model="default", time=t,
                             time_window=time_window).tables["ip"]
        table.meta.update(sigma_source=f"EFIT's bit rule with the constants of k-file {name} "
                                       f"(sha256 {ks[name].get('sha256')}); measured Ip from the stored arrays")
        return table, {"route": "k-file bit rule", "kfile": name, "rule": table.meta["sigma_rule"]}
    s = float(ip_sigma)
    if not np.isfinite(s) or s <= 0:
        raise ValueError("ip_sigma must be a finite value > 0 [A]")
    table = ChannelTable(group="ip", labels=["ip"], measured=np.array([ip]), sigma=np.array([s]),
                         weight=np.array([1.0]), valid=np.array([bool(np.isfinite(ip))]), geometry={},
                         meta={"sigma_rule": "stated by the caller", "sigma_model_id": "caller",
                               "sigma_source": "caller (ip_sigma)"})
    return table, {"route": "caller", "value_A": s}


def _unit_assumptions(ok, arrays, how):
    '''What the stored-array route assumed about units the server did not state'''
    out = []
    if not str(ok["MTIME"].get("units", "")).strip():
        out.append(f"MTIME carries no units from the server: read in ms, the reader's unit ({how})")
    silent = sorted(k for k in arrays if k in ok and k != "MTIME" and not str(ok[k].get("units", "")).strip())
    if silent:
        out.append(f"{len(silent)} node(s) carry no units from the server, read in their reader_units: "
                   + ", ".join(silent))
    return out


def slice_tables(data, t, fit="magnetics", *, mse=False, source=None, kfile=False, device=None, time_window=None,
                 flux_storage=None, flux_reference=None, er_corrected=None, ip_sigma=None, ip_kfile=None,
                 mse_from_kfile=False, time_tol_s=1e-6, **reader_options):
    ''':class:`.tables.SliceTables` of one time of a discharge file, with the measurement groups of one kind of fit.

    @param data The discharge file (path) or its :func:`.shot_file.read_shot_file` dictionary
    @param t Slice time [s]: a stored EFIT time (EFIT arrays) or the ``ITIME`` of a stored k-file, within
    ``time_tol_s``; any other time is refused with the nearest stored times
    @param fit ``"magnetics"``, ``"magnetics_mse"`` or ``"kinetic"`` (:data:`FIT_KINDS`)
    @param mse With ``fit="kinetic"``: add the MSE group (never added otherwise)
    @param source EFIT source in the file (default: the only one)
    @param kfile Build from the stored k-file at ``t`` (:func:`.tables.kfile_tables`) instead of the EFIT run's
    stored arrays (:func:`.tables.efit_array_tables`)
    @param device :class:`.device.Device` (default: the one stored in the file)
    @param time_window Full averaging window [s]; required for the EFIT arrays (they do not state it)
    @param flux_storage ``"relative"`` / ``"absolute"``; required for the EFIT arrays (they do not state it)
    @param flux_reference Reference loop of relative storage; its measured flux ``PSIREF`` is the run's a-file value,
    taken on that block's own time base ``ATIME`` at the slice's time by exact time match (no interpolation, no
    nearest time): a time with no a-file result is refused for relative storage (a file that holds ``PSIREF`` with
    the measurements, on ``MTIME``, is read as before)
    @param er_corrected Whether the MSE angles are E_r-corrected (required when the MSE group is built)
    @param ip_sigma Plasma-current uncertainty when the EFIT run stores no Ip fit weight (``FWTPASMA``): ``"kfile"``
    (EFIT's bit rule ``max(SERROR |Ip|, VBIT BITIP)`` of :func:`.tables.kfile_tables` with the constants and the
    Ip weight ``FWTCUR`` of a k-file of the discharge in the file: the one at ``t``, else the only one, else
    ``ip_kfile``) or a value [A]; refused when the run stores its Ip weight
    @param ip_kfile Name of the stored k-file whose constants ``ip_sigma="kfile"`` (and ``e_coil_sigma="kfile"``) use
    @param mse_from_kfile With the EFIT run's stored arrays: build the MSE group from the run's stored k-file at ``t``
    with EFIT's own MSE E_r correction switched on (``/efit/<run>/kfiles_mse_er``, :func:`.shot_file.add_kfile`):
    its own MSE block, ``TGAMMA`` (EFIT's corrected angle) with ``SGAMMA`` and ``FWTGAM`` and its chord geometry,
    instead of the run's MSE arrays; ``er_corrected=True`` must be stated.  Refused when that store holds no k-file
    at ``t`` (also when only a k-file of the other store is there), when its text does not set ``MSE_USECER = 1``,
    or when EFIT did not apply the correction (``TGAMMA`` equal to ``TGAMMAUNCOR`` on an active chord)
    @param reader_options Further options of the reader (e.g. ``efit_constants``, ``unfitted_coils``, and on the
    stored-array route ``flux_offset`` (the loops' offset model, :data:`.tables.FLUX_OFFSET_MODELS`),
    ``e_coil_role`` (default ``"fitted"``, :data:`.tables.E_COIL_ROLE_DEFAULT`: the E-coil currents are scored
    measurement rows) and ``e_coil_sigma``: a value [A] or ``"kfile"``, EFIT's bit rule
    ``max(SERROR |I|, VBIT BITEC)`` with the constants of the k-file ``ip_sigma="kfile"`` uses; a fitted or free
    E-coil with no stored uncertainty needs it, else the call is refused); with
    ``kfile=True`` the uncertainty model ``sigma_model`` must be named (:data:`.tables.KFILE_SIGMA_MODELS`)
    @result :class:`.tables.SliceTables`; ``meta`` adds ``fit_kind``, ``discharge``, ``efit_source``, ``input``,
    ``uncertainty_source`` and, for the EFIT arrays, ``time_base``, ``psiref`` (where the reference flux of relative
    storage was read, when from the a-file block), ``assumptions`` (units the server did not state)
    and ``F0`` (``BCENTR x RZERO`` at ``t``) when the file holds them, with ``F0_source``

    Where the uncertainties come from: with the EFIT arrays, the run's stored fit weights, which EFIT writes folded
    with the uncertainty (``FWT = w / SIG``): the uncertainty is ``1 / FWT`` (:func:`.tables.efit_array_tables`; a
    stored ``SIG*`` is checked against it).  The plasma current has no stored weight in many runs: then ``ip_sigma``
    is required (the k-file bit rule, or the caller's value).  With ``kfile=True``, the rule-based model the caller
    names.  ``meta["uncertainty_source"]`` records the source of every group.  Nothing is assumed.

    Pass the result to :func:`to_measurement_set` (the kinetic fit) or :func:`to_constraints` (the solver's
    reconstruction).  The readers and their uncertainty rules are used unchanged.
    '''
    from .tables import efit_array_tables, kfile_tables
    data = sf._as_data(data)
    src = _efit_source(data, source)
    run = data["efit"][src]
    if device is None:
        device = sf.load_device(data)
    meta = {"fit_kind": fit, "discharge": int(data["meta"]["discharge"]), "efit_source": src}
    if kfile:
        if mse_from_kfile:
            raise ValueError("mse_from_kfile belongs to the stored-array route (kfile=True reads the k-file's own MSE)")
        if ip_sigma is not None or ip_kfile is not None:
            raise ValueError("ip_sigma / ip_kfile belong to the stored-array route; the k-file has its own Ip rule")
        if "sigma_model" not in reader_options:
            raise ValueError(f"kfile=True: name the uncertainty model with sigma_model=... (one of "
                             f"{KFILE_SIGMA_MODELS}: 'efit_kersil' with kersil_reference='source' or 'siref', "
                             "'efit_vbit', 'efit_stored' with stored_sigma, or 'default' for the reader's documented "
                             "choice); no uncertainty model is chosen for you")
        ks = [(name, n) for name, n in (run.get("kfiles") or {}).items() if isinstance(n, dict)
              and n.get("kind") == "node" and np.isfinite(float(n.get("time_s", np.nan)))
              and abs(float(n["time_s"]) - t) <= time_tol_s]
        if len(ks) != 1:
            times = sorted(float(n.get("time_s", np.nan)) for n in (run.get("kfiles") or {}).values()
                           if isinstance(n, dict) and n.get("kind") == "node")
            raise ValueError(f"{'no' if not ks else 'more than one'} stored k-file of source {src!r} at t = {t} s "
                             f"(stored k-file times {times} s)")
        name, node = ks[0]
        import tempfile
        with tempfile.TemporaryDirectory() as tmp:
            p = os.path.join(tmp, name)
            with open(p, "w") as fh:
                fh.write(str(node["data"]))
            from .device import _read_namelist
            keys = set(_read_namelist(p))
            present = {g for g, k in _KFILE_GROUP_KEYS.items() if any(x in keys for x in k)}
            groups = _groups_for(fit, mse, present)
            out = kfile_tables(p, device, groups=groups, er_corrected=er_corrected, time_window=time_window,
                               flux_storage=flux_storage, flux_reference=flux_reference, **reader_options)
        meta["input"] = f"k-file {name} ({node.get('expression')}, sha256 {node.get('sha256')})"
        meta["uncertainty_source"] = {"route": "k-file", "model": out.meta["sigma_model_id"],
                                      "selection": out.meta["sigma_model_selection"],
                                      "text": f"rule-based model {out.meta['sigma_model_id']} on k-file {name}"}
    else:
        if time_window is None or flux_storage is None:
            raise ValueError("the EFIT run's stored arrays do not state the averaging window or the loops' storage "
                             "form: pass time_window=... [s] and flux_storage='relative' or 'absolute' (with "
                             "flux_reference for relative)")
        meas, mse_nodes = run.get("measurements", {}), run.get("mse", {})
        ok = {k: n for part in (meas, mse_nodes) for k, n in part.items()
              if isinstance(n, dict) and n.get("status") == "fetched"}
        from .tables import EFIT_REQUIRED_NODES, MSE_GEOMETRY_NODES
        present = {g for g in ("flux_loop", "bpol_probe", "ip", "diamagnetic_flux")
                   if all(k in ok for k in EFIT_REQUIRED_NODES[g])}
        if all(k in ok for g in ("f_coil", "e_coil") for k in EFIT_REQUIRED_NODES[g]):
            present.add("pf_current")
        if mse_from_kfile or all(k in ok for k in EFIT_REQUIRED_NODES["mse"] + MSE_GEOMETRY_NODES[:6]):
            present.add("mse")
        groups = _groups_for(fit, mse, present)
        mse_k = None
        if mse_from_kfile and "mse" in groups:
            mse_k = _mse_kfile_mse_er(run, t, src, time_tol_s, er_corrected)
        if "SILOPT" not in ok:
            raise ValueError("the discharge file has no SILOPT for this EFIT source")
        tb, how = sf.time_base(ok["SILOPT"], data)
        if tb is None:
            raise ValueError(f"the EFIT run's time base is not usable: {how}")
        i = _nearest(tb, t, time_tol_s, "EFIT (MTIME)")
        arrays = {k: _row(n, k, tb, i) for k, n in ok.items() if k != "MTIME"}
        meta["uncertainty_source"] = _uncertainty_record(arrays, groups, src)
        raw = float(np.atleast_1d(np.asarray(ok["MTIME"]["data"], float))[i])
        fac = TIME_UNITS.get(str(ok["MTIME"].get("units", "")).strip().lower(), 1e-3)   # checked by time_base
        arrays["MTIME"] = np.array([raw if fac == 1e-3 else tb[i] * 1e3])        # the reader's unit, ms
        units_ok = ok
        aeq = run.get("aeqdsk") or {}
        if (flux_storage == "relative" and "flux_loop" in groups and isinstance(aeq.get("PSIREF"), dict)
                and aeq["PSIREF"].get("status") == "fetched"):
            if "PSIREF" in arrays:
                raise ValueError("the discharge file holds PSIREF of this EFIT source twice (with the measurements "
                                 "and with the a-file results); refused")
            arrays["PSIREF"], meta["psiref"] = _psiref_at(aeq["PSIREF"], data, tb[i])
            units_ok = dict(ok, PSIREF=aeq["PSIREF"])
        ip_from_run = "ip" not in groups or EFIT_GROUP_NODES["ip"][2] in arrays
        if ip_from_run and ip_sigma is not None:
            raise ValueError("ip_sigma is given but the EFIT run stores its plasma-current fit weight (FWTPASMA): "
                             "remove ip_sigma")
        if isinstance(reader_options.get("e_coil_sigma"), str):
            if reader_options["e_coil_sigma"] != "kfile":
                raise ValueError("e_coil_sigma must be 'kfile' or a value [A]")
            reader_options = dict(reader_options)
            reader_options["e_coil_sigma"], meta["uncertainty_source"]["nodes"]["e_coil"] = _e_coil_sigma_kfile(
                arrays, run, t, time_window, device, ip_kfile, src, time_tol_s)
        out = efit_array_tables(arrays, device, time_window=time_window, flux_storage=flux_storage,
                                flux_reference=flux_reference,
                                groups=[g for g in groups if (ip_from_run or g != "ip") and (mse_k is None or g != "mse")],
                                er_corrected=er_corrected, **reader_options)
        if mse_k is not None:
            out.tables["mse"], meta["uncertainty_source"]["nodes"]["mse"] = mse_k
        if not ip_from_run:
            out.tables["ip"], meta["uncertainty_source"]["nodes"]["ip"] = _ip_table(
                arrays, run, t, time_window, device, ip_sigma, ip_kfile, src, time_tol_s)
        meta["input"] = f"EFIT run {src}: stored arrays at {tb[i]:.6g} s ({how})"
        meta["time_base"] = how
        meta["assumptions"] = _unit_assumptions(units_ok, arrays, how)
        f0, why = _f0_at(run, data, t, time_tol_s)
        meta.update(F0=f0, F0_source=why)
    out.meta.update({k: v for k, v in meta.items() if not (k == "F0" and v is None)})
    return out


def _at_time(node, data, t, max_gap_s, what):
    '''Values of a timed node at ``t``: the stored time, or linear between the two stored times around ``t`` at
    most ``max_gap_s`` apart (:func:`linear_time_coverage`); the other dimension is returned as the coordinate.'''
    tb, how = sf.time_base(node, data)
    if tb is None:
        raise ValueError(f"{what}: no time base ({how})")
    a = np.asarray(node["data"], float)
    axes = [ax for ax in range(a.ndim) if a.shape[ax] == tb.size]
    if len(axes) != 1:
        raise ValueError(f"{what}: array {a.shape} with a time base of {tb.size}: the time axis cannot be decided")
    cov = linear_time_coverage(tb, t, max_gap_s)
    if not cov["covered"]:
        raise ValueError(f"{what}: does not cover t = {t} s: {cov['reason']}")
    k0, k1 = cov["bracket"]
    w = cov["weight"]
    v = (1 - w) * np.take(a, k0, axis=axes[0]) + w * np.take(a, k1, axis=axes[0])
    tdim = next((ax for ax in (0, 1) if f"dim{ax}" in node and str(node.get(f"dim{ax}_units", "")).strip().lower()
                 in TIME_UNITS), None)
    other = [ax for ax in (0, 1) if f"dim{ax}" in node and ax != tdim]
    coord = None if not other else np.asarray(node[f"dim{other[0]}"], float)
    return {"values": v, "units": node.get("units", ""), "coordinate": coord,
            "coordinate_units": None if not other else node.get(f"dim{other[0]}_units", ""),
            "coverage": dict(cov, time_base=how), "expression": node.get("expression")}


#: Fallbacks of the IDA-lite profile route (:func:`kinetic_inputs`): None (refuse when the file is absent or does not
#: cover the slice) or ``"profile_fits"`` (the discharge file's profile fits, :func:`.profiles.profiles_at`).
PROFILE_FALLBACKS = (None, "profile_fits")
#: Sources of the fast ions of a kinetic slice -- fast-ion pressure, fast-ion density and driven current, always
#: together (:func:`kinetic_inputs`, ``fit_kinetic_slice``): ``"classical_slowing_down"`` (the built-in model: the
#: beams deposited and slowed down classically by the sources module, no orbit or transport effects) or
#: ``"transport_code"`` (a stored transport-code run, only when named; never chosen automatically).
FAST_ION_SOURCES = ("classical_slowing_down", "transport_code")
#: The parts :func:`kinetic_inputs` returns, in order.
KINETIC_PARTS = ("measurements", "mse_er_correction", "profiles", "kinetics", "beams", "transport_code",
                 "equilibrium", "orientation")
#: The COCOS label the EFIT run's g-file is read with, by the sign of the measured plasma current (``"cocos":
#: "by_ip_sign"`` of :func:`kinetic_inputs`): 1 for Ip > 0, 7 for Ip < 0.  For either toroidal-field direction these
#: give the g-file's flux, ``F`` and all three field components their lab signs (the two labels differ only in
#: sigma_Bp; 1 and 7 have the same sign entries in every COCOS table of this package).  The (+, -) and (-, +) field
#: classes would be labeled 1 -> 5 and 7 -> 3 by their sigma_rhotp, which changes no field and no flux, only the sign
#: of a traced q and the orientation of contours.
GFILE_COCOS_BY_IP_SIGN = {1.0: 1, -1.0: 7}
#: The sign checks of the g-file against the measured directions that refuse the slice (the others are recorded).
GFILE_REFUSING_CHECKS = ("ip_sign", "bcentr_sign")


class AnchorDirectionRefused(ValueError):
    '''The EFIT run's g-file of the slice has a plasma current (``CURRENT``) or a toroidal field (``BCENTR``) of the
    other sign than the measured plasma current or ``F0``: the label rule (:data:`GFILE_COCOS_BY_IP_SIGN`) would read
    it with wrong field signs, so the slice is refused.'''


#: Measurement-part options that belong to :func:`to_measurement_set` (the rest go to :func:`slice_tables`).
_SET_OPTIONS = ("mesh_coil_turns", "coil_turn_conversion", "probe_n_avg", "point_probes", "groups")


def _ip_sign(st):
    t = st.tables.get("ip")
    if t is None:
        return None
    meas = np.asarray(t.measured, float).reshape(-1)
    ok = np.nonzero(np.asarray(t.valid, bool).reshape(-1) & np.isfinite(meas) & (meas != 0))[0]
    return None if ok.size == 0 else float(np.sign(meas[ok[0]]))


def kinetic_inputs(data, t, *, measurements, mse_er=None, profiles=None, beams=None, transport_code=None,
                   equilibrium=None, f0=None, fast_ion_source="classical_slowing_down"):
    '''Everything a kinetic reconstruction of one slice takes from the discharge file, in one call: each part is
    built only when its options are given, and ``parts`` records for every part of :data:`KINETIC_PARTS` whether it
    is present and why not.  A part that is asked for and cannot be built raises (nothing is skipped silently).

    @param data The discharge file (path) or its :func:`.shot_file.read_shot_file` dictionary
    @param t Slice time [s] (a stored EFIT time)
    @param measurements Options of :func:`slice_tables` (``fit="kinetic"``; ``time_window``, ``flux_storage``,
    ``ip_sigma``, ``mse``, ``er_corrected``, ...) and of :func:`to_measurement_set` (``mesh_coil_turns``,
    ``coil_turn_conversion``, ``probe_n_avg``, ``point_probes``, ``groups``); required
    @param mse_er The E_r correction of the MSE angles (:func:`.profiles.er_correct_mse`; the MSE table must state
    ``er_corrected=False``): ``{"max_dropped"}``, optional ``"psi_n_of_rz"`` and ``"field_of_rz"`` (default: the
    g-file geometry of ``equilibrium``), and ``"er"`` (``{"psi_n", "e_r", "dpsin_dr"}``, the caller's ``E_r``,
    e.g. :func:`.profiles.ida_lite_mse_er`, with ``"er_source"``)
    @param profiles ``{"max_gap_s", "coordinate"}`` (``"psi_n"`` or ``"rho_tor_norm"``: what the profile fits'
    radial coordinate is, stated), optional ``"ida_lite"``: ``{"path", "time_unit", "max_gap_s" and/or
    "max_offset_s", "units"}`` (:func:`.profiles.ida_lite_profiles`; preferred when given; its coordinate is the
    file's psi_N) with ``"fallback"`` (:data:`PROFILE_FALLBACKS`: ``"profile_fits"`` uses the discharge file's
    profile fits when the IDA-lite file is absent or does not cover ``t``; None refuses; the route used is recorded
    in ``profiles["route"]``; the profile-fit options are needed only for the fallback), ``"units"``, ``"source"``,
    ``"nodes"`` (default ``EDENSFIT``,
    ``ETEMPFIT``, ``ITEMPFIT``) and ``"assemble"``: the further options of ``kinetic.kinetics.assemble_kinetic_inputs``
    (``zeff_candidates`` -- or ``"profile_fits"`` for the impurity-density fit ``ZDENSFIT`` --, ``zeff_source``,
    ``zeff_rule`` with the rule's ``thresholds``, which have no default, ``z_imp``, ``ti_coverage``, ``n_fast``, ...)
    @param beams Options of :func:`.profiles.neutral_beams` (``time_window``, ``geometry``, ``min_power_w``, ...);
    the current direction is the measured Ip's
    @param transport_code ``{"source", "rho", "max_offset_s", "driven_current", "max_psi_n_diff"}`` and optional
    ``"psi_n_of_rho"`` (:func:`transport_code_sources` on the file's stored transport-code run of the tree
    ``"source"``; ``"rho"`` a grid or ``"stored"``; the measured Ip and B_T signs from the measurements; the anchor's
    psi_N(rho) of the coordinate check from the ``equilibrium`` part's geometry unless ``"psi_n_of_rho"`` is given;
    refused when the run does not cover ``t``)
    @param fast_ion_source Which source of the fast ions -- pressure, density and driven current together -- the
    slice uses (:data:`FAST_ION_SOURCES`): ``"classical_slowing_down"`` (default): the beams through the sources
    module's beam model (built by the caller from the ``beams`` part); a transport-code part, when asked for, is
    built and kept for comparison only.  ``"transport_code"``: the stored transport-code run (``transport_code``
    options required; refused when it does not cover ``t``); the ``kinetics`` part then takes its fast-ion density
    (``NBI:ENBEAM``, :func:`transport_code_fast_ion_density`; an ``n_fast`` in the assemble options is refused).
    Recorded in ``"fast_ion_source"`` with whether the file holds a transport-code run; ``"sources"`` is the
    transport-code ``SourceProfiles`` when that route is used, else None.
    @param equilibrium ``{"gfile": path, "cocos": index or "by_ip_sign"}``: the EFIT run's g-file of the slice
    written there (:func:`.equilibrium.write_gfile`, needs ``fetch_discharge(..., equilibrium=True)``), read back with
    TokaMaker's reader with the COCOS index of the run's g-files (``"cocos"``, required): a stated index, or
    ``"by_ip_sign"`` for the label of :data:`GFILE_COCOS_BY_IP_SIGN` by the sign of the slice's first valid Ip
    sample.  With ``"by_ip_sign"`` the file's signs are checked against the measured directions
    (``orientation.facility_gfile_sign_checks``; ``"sign_checks"`` of the record): a ``CURRENT`` or ``BCENTR`` of the
    other sign than the measured Ip or ``F0`` is refused (:class:`AnchorDirectionRefused`), the other checks are
    recorded.  Optional ``"geometry"``
    (options of ``gfile_geometry``: resolution and padding; its defaults otherwise); the record adds its boundary
    points, ``"geometry"`` (``TokaMaker.kinetic.gfile_geometry.gfile_geometry`` of the file: the beam model's
    geometry, ``rho(R, Z)`` and field), ``"start"`` (the file's flux on the solver's nodes as a callable of the node
    coordinates, ``kinetic.forward.psi_on_nodes`` with the sign ``-sign(SIBRY - SIMAG)``: the ``start`` of
    ``kinetic_slice_data``) and ``"jphi"`` (``(psi_N, <j_phi>)`` of the file on 129 points, or on ``"start_points"``
    points when stated: the starting current)
    @param f0 Signed ``F0`` [T m] when the file has no ``BCENTR`` / ``RZERO``
    @result ``{"measurements": MeasurementSet, "slice_tables", "mse_er_correction", "profiles": {"x", "coordinate",
    "values": {node: SI array}, "units": {node: record}}, "kinetics": KineticInputs, "beams": [NeutralBeam],
    "beam_record", "transport_code": SourceProfiles, "transport_code_record", "equilibrium": record with "boundary", "orientation":
    {"ip_sign", "bt_sign"}, "F0", "fast_ion_source": record, "sources": SourceProfiles or None, "parts": {part:
    {"present", "reason"}}}``; the profile values are in m^-3, eV and
    rad/s.  With ``kinetics``, ``sources`` (``transport_code``, or the beams through the sources module), the
    boundary, ``F0`` and a starting flux this is a ``kinetic_slice_data`` of the reconstruction class.
    '''
    from . import profiles as pr
    data = sf._as_data(data)
    out = {"parts": {}}
    if fast_ion_source not in FAST_ION_SOURCES:
        raise ValueError(f"fast_ion_source must be one of {FAST_ION_SOURCES}, not {fast_ion_source!r}")
    if fast_ion_source == "transport_code" and transport_code is None:
        raise ValueError("fast_ion_source='transport_code' needs the transport_code options ({'source', 'rho', "
                         "'max_offset_s', 'driven_current', 'max_psi_n_diff'})")

    def absent(part, reason):
        out[part] = None
        out["parts"][part] = {"present": False, "reason": reason}

    def present(part, value, note=""):
        out[part] = value
        out["parts"][part] = {"present": True, "reason": note}

    m = dict(measurements)
    set_opts = {k: m.pop(k) for k in _SET_OPTIONS if k in m}
    if m.pop("fit", "kinetic") != "kinetic":
        raise ValueError("kinetic_inputs builds the measurements of a kinetic fit (fit='kinetic')")
    st = slice_tables(data, t, "kinetic", **m)
    geo = None
    if equilibrium is None:
        absent("equilibrium", "not requested")
    else:
        eopt = dict(equilibrium)
        if "cocos" not in eopt:
            raise ValueError("equilibrium: state the COCOS index of the EFIT run's g-files (cocos=<index> or "
                             "'by_ip_sign')")
        by_ip = isinstance(eopt["cocos"], str)
        if by_ip and eopt["cocos"] != "by_ip_sign":
            raise ValueError(f"equilibrium: cocos is an index or 'by_ip_sign', not {eopt['cocos']!r}")
        if by_ip:
            ip_sign = _ip_sign(st)
            if ip_sign is None:
                raise ValueError("equilibrium: cocos='by_ip_sign' takes the sign of the slice's plasma current, and "
                                 "the slice has no valid Ip sample")
            cocos = GFILE_COCOS_BY_IP_SIGN[ip_sign]
        else:
            cocos = int(eopt["cocos"])
        present("equilibrium", _gfile_start(data, t, eopt["gfile"], cocos, st.meta.get("efit_source"),
                                            eopt.get("geometry") or {}, eopt.get("start_points")))
        geo = out["equilibrium"]["geometry"]
        if by_ip:
            out["equilibrium"]["cocos_rule"] = (f"by the sign of the measured plasma current ({ip_sign:+.0f}): "
                                                "1 for Ip > 0, 7 for Ip < 0")
    if mse_er is not None:
        e = dict(mse_er)
        if "er" not in e:
            raise ValueError("mse_er: give 'er' ({'psi_n', 'e_r', 'dpsin_dr'}, with 'er_source')")
        if geo is None and not ("psi_n_of_rz" in e and "field_of_rz" in e):
            raise ValueError("mse_er: give psi_n_of_rz and field_of_rz, or the equilibrium part for its geometry")
        own = "psi_n_of_rz" in e and "field_of_rz" in e
        e.setdefault("psi_n_of_rz", None if geo is None else geo.psi_n_of_rz)
        e.setdefault("field_of_rz", None if geo is None else geo.field)
        er, src = e.pop("er"), e.pop("er_source", "the caller")
        st = pr.er_correct_mse(st, er, er_source=src, **e)
        st.tables["mse"].meta["er_correction"]["geometry"] = (
            "the caller's psi_n_of_rz and field_of_rz" if own else
            "the anchor: the g-file geometry of the equilibrium part (the EFIT run's g-file at the slice), evaluated "
            "once before the fit")
        present("mse_er_correction", st.tables["mse"].meta["er_correction"])
    else:
        absent("mse_er_correction", "not requested" + (" (MSE stated E_r-corrected)" if st.tables.get("mse") is not
                                                        None and st.tables["mse"].meta.get("er_corrected") else ""))
    out["slice_tables"] = st
    present("measurements", to_measurement_set(st, f0=f0, **set_opts))
    ms = out["measurements"]
    if "discharge_orientation" in ms.meta:
        present("orientation", dict(ms.meta["discharge_orientation"]))
        out["F0"] = ms.meta["F0"]
        if equilibrium is not None and "cocos_rule" in out["equilibrium"]:
            _gfile_sign_class(out["equilibrium"], out["orientation"], eopt["gfile"])
    else:
        absent("orientation", "no valid Ip sample or no F0 (BCENTR x RZERO not in the file and no f0 given)")
        out["F0"] = None
    tc_trees = sorted((data.get("transport_code") or {}).keys())
    route = {"requested": fast_ion_source, "transport_code_in_file": tc_trees}
    out["transport_code_record"] = None
    if transport_code is None:
        absent("transport_code", "not requested")
        route.update(used="classical_slowing_down",
                     reason="no transport-code run in the file" if not tc_trees else
                     "a transport-code run is in the file; not requested")
    else:
        tc = dict(transport_code)
        if out["parts"]["orientation"]["present"] is False:
            raise ValueError("transport_code: the measured Ip and B_T signs are needed (orientation part absent)")
        pr_of = tc.pop("psi_n_of_rho", None)
        if pr_of is None:
            if geo is None:
                raise ValueError("transport_code: give psi_n_of_rho, or the equilibrium part for its geometry (the "
                                 "anchor's psi_N(rho) of the coordinate check)")
            pr_of = geo.psi_n_of_rho
        o = out["orientation"]
        sp, trec = transport_code_sources(sf.node_records(data), tc.pop("source"), t, rho=tc.pop("rho"),
                                          max_offset_s=tc.pop("max_offset_s"),
                                          driven_current=tc.pop("driven_current"), ip_sign=float(o["ip_sign"]),
                                          bt_sign=float(o["bt_sign"]), psi_n_of_rho=pr_of,
                                          max_psi_n_diff=tc.pop("max_psi_n_diff"), **tc)
        present("transport_code", sp, trec["time"]["rule"])
        out["transport_code_record"] = trec
        if fast_ion_source == "classical_slowing_down":
            route.update(used="classical_slowing_down",
                         reason="a transport-code run covers the slice and was not used (fast_ion_source="
                                "'classical_slowing_down'); its sources are in the 'transport_code' part for comparison")
        else:
            route.update(used="transport_code",
                         reason=f"transport-code run {trec['tree']} at the stored time {trec['time']['stored_time_s']:g}"
                                f" s ({trec['time']['rule']}; rho: {trec['rho']['rho']})")
    if profiles is None:
        absent("profiles", "not requested")
        absent("kinetics", "not requested")
    else:
        p = dict(profiles)
        ida = p.pop("ida_lite", None)
        fallback = p.pop("fallback", None)
        if fallback not in PROFILE_FALLBACKS:
            raise ValueError(f"profiles: fallback must be one of {PROFILE_FALLBACKS}, not {fallback!r}")
        coord = p.pop("coordinate", None)
        if (ida is None or fallback == "profile_fits") and coord not in ("psi_n", "rho_tor_norm"):
            raise ValueError("profiles: state coordinate='psi_n' or 'rho_tor_norm' (what the profile fits' radial "
                             "coordinate is; the file does not say)")
        asm = p.pop("assemble", None)
        nodes = tuple(p.pop("nodes", ("EDENSFIT", "ETEMPFIT", "ITEMPFIT")))
        zc = None if asm is None else asm.get("zeff_candidates")
        if zc == "profile_fits" and "ZDENSFIT" not in nodes:
            nodes += ("ZDENSFIT",)
        prof, why = None, "no IDA-lite file given"
        if ida is not None:
            io = dict(ida)
            ipath = io.pop("path", None)
            if ipath and os.path.isfile(ipath):
                try:
                    prof = pr.ida_lite_profiles(ipath, t, nodes=nodes, **io)
                except pr.IdaLiteNotCovered as exc:
                    if fallback is None:
                        raise
                    why = str(exc)
                else:
                    prof["route"] = {"used": "ida_lite", "file": os.path.basename(ipath), "sha256": prof["sha256"],
                                     "reason": "IDA-lite file covers the slice (preferred)"}
            elif fallback is None:
                raise ValueError(f"profiles: IDA-lite file {ipath!r} not found and no fallback stated")
            else:
                why = f"IDA-lite file {ipath!r} not found"
        if prof is None:
            prof = pr.profiles_at(data, t, nodes=nodes, **p)
            prof["coordinate"] = coord
            prof["route"] = {"used": "profile_fits", "reason": why if ida is None else f"fallback: {why}"}
        coord = prof["coordinate"]
        present("profiles", prof, prof["route"]["used"])
        if asm is None:
            absent("kinetics", "no assemble options given")
        else:
            from OpenFUSIONToolkit.TokaMaker.kinetic.kinetics import assemble_kinetic_inputs
            a = dict(asm)
            if a.get("zeff_candidates") == "profile_fits":
                a["zeff_candidates"] = {"profile_fit_impurity_density": {
                    "kind": "impurity_density", "value": prof["values"]["ZDENSFIT"],
                    "provenance": f"profile fit ZDENSFIT of {prof['source']}"}}
            v = prof["values"]
            a.setdefault("source", f"profile fits of {prof['source']} at {t} s")
            if route["used"] == "transport_code":
                if "n_fast" in a or "n_fast_source" in a:
                    raise ValueError("fast_ion_source='transport_code': the fast-ion density is the run's NBI:ENBEAM; "
                                     "give no n_fast in the assemble options")
                tabs = (dict(psi_n_table=geo.psi_rho_tables()[0], rho_table=geo.psi_rho_tables()[1])
                        if coord == "psi_n" and geo is not None else {})
                if coord == "psi_n" and geo is None:
                    raise ValueError("fast_ion_source='transport_code' with psi_N profiles: the equilibrium part is "
                                     "needed to place the run's fast-ion density by rho")
                a["n_fast"], a["n_fast_source"] = transport_code_fast_ion_density(
                    out["transport_code_record"], prof["x"], coordinate=coord, method="linear", **tabs)
            present("kinetics", assemble_kinetic_inputs(prof["x"], v["EDENSFIT"], v["ETEMPFIT"], v["ITEMPFIT"],
                                                        coordinate=coord, **a))
    if beams is None:
        absent("beams", "not requested")
    else:
        sign = _ip_sign(st)
        if sign is None:
            raise ValueError("beams: the slice has no valid Ip sample, so the beams' direction is not known")
        b, brec = pr.neutral_beams(data, t, ip_sign=sign, **beams)
        out["beam_record"] = brec
        present("beams", b, f"{len(b)} beam(s) injecting")
    out["fast_ion_source"] = route
    out["sources"] = out["transport_code"] if route["used"] == "transport_code" else None
    return out


def _gfile_sign_class(eq, orientation, path):
    '''The g-file's signs against the measured directions (``eq["sign_checks"]``); a ``CURRENT`` or ``BCENTR`` of
    the other sign (:data:`GFILE_REFUSING_CHECKS`) is refused, the other checks are recorded.'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import _read_geqdsk
    from OpenFUSIONToolkit.TokaMaker.kinetic.orientation import Orientation, facility_gfile_sign_checks
    g = _read_geqdsk(str(path))
    o = Orientation(orientation["ip_sign"], orientation["bt_sign"], source="measured Ip and F0")
    checks = facility_gfile_sign_checks(dict(ip=g["CURRENT"], bcentr=g["BCENTR"], fpol=g["FPOL"], qpsi=g["QPSI"],
                                             psimag=g["SIMAG"], psibry=g["SIBRY"]), o)
    eq["sign_checks"] = dict(checks, refusing=list(GFILE_REFUSING_CHECKS))
    bad = [k for k in GFILE_REFUSING_CHECKS if not checks[k]["pass"]]
    if bad:
        raise AnchorDirectionRefused(
            "the EFIT run's g-file of the slice contradicts the measured directions ("
            + "; ".join(f"{k}: file {checks[k]['read']:+g}, measured {checks[k]['expected']:+g}" for k in bad)
            + f"): read with COCOS {eq['cocos']} by the sign of the measured plasma current, its fields would have "
            "wrong signs. Nothing was fitted.")


#: psi_N points of the starting current ``<j_phi>`` of the anchor g-file (:func:`kinetic_inputs`, ``"jphi"`` of
#: the equilibrium part) unless the caller states another count (``equilibrium={"start_points": N}``).
START_POINTS_DEFAULT = 129


def _gfile_start(data, t, path, cocos, source, geometry_options, start_points=None):
    '''The equilibrium part of :func:`kinetic_inputs`: the run's g-file written to ``path``, its g-file geometry,
    the starting flux as a callable of the solver's nodes and the starting current (on ``start_points`` psi_N points,
    None: :data:`START_POINTS_DEFAULT`; a stated count is recorded as ``"start_points"``).'''
    from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
    from OpenFUSIONToolkit.TokaMaker.kinetic.forward import psi_on_nodes
    from OpenFUSIONToolkit.TokaMaker.kinetic.gfile_geometry import gfile_geometry
    from .equilibrium import write_gfile
    rec = write_gfile(data, t, path, source=source)
    eq = GEQDSKEquilibrium(str(path), cocos=cocos)
    geo = gfile_geometry(eq, **geometry_options)
    sign = -float(np.sign(eq.psi_boundary - eq.psi_axis))
    R, Z, psi = (np.asarray(a, float) for a in (eq.R_grid, eq.Z_grid, eq.psi_RZ))

    def start(nodes):
        return psi_on_nodes(nodes, R, Z, psi, sign)
    n = START_POINTS_DEFAULT if start_points is None else int(start_points)
    if start_points is not None:
        if isinstance(start_points, (bool, np.bool_)) or n != start_points or n < 2:
            raise ValueError(f"equilibrium: start_points must be a whole number >= 2, got {start_points!r}")
        rec["start_points"] = n
    x = np.linspace(0.0, 1.0, n)
    rec.update(cocos=cocos, geometry=geo, geometry_options=dict(geometry_options), start=start, jphi=(x, geo.jphi(x)), F0=float(eq.R_center * eq.B_center),
               start_rule=f"psi_on_nodes of the g-file, sign -sign(SIBRY - SIMAG) = {sign:+.0f}")
    return rec


# =====================================================================================================
# Channel tables -> the kinetic fit's measurement set
# =====================================================================================================
_COPY_META = ("sigma_rule", "sigma_model_id", "weight_convention", "sigma_source", "coils_form", "coils_form_rule",
              "coils_form_evidence", "FITSIREF", "reference_convention", "siref", "NSLREF", "kersil", "bit_source",
              "coil_roles", "e_coil_role", "not_scored", "IECURR", "units", "current_convention", "not_fitted_by_efit", "unfitted_coils",
              "er_corrected", "KEECUR", "n_active", "no_data_sentinel")


def _weighted(t, ok):
    '''EFIT's fit weight folded into sigma (``sigma / FWT``, as EFIT folds ``FWT`` into ``1/sigma``) on the
    channels that are valid with a positive weight; weight 1 there, 0 elsewhere.'''
    w = np.asarray(t.weight, float)
    sig = np.where(ok, np.asarray(t.sigma, float) / np.where(ok, w, 1.0), np.asarray(t.sigma, float))
    return sig, np.where(ok, 1.0, 0.0)


def discharge_orientation(slice_tables, f0=None):
    '''Directions of the slice's plasma current and toroidal field, and its signed ``F0`` [T m].

    ``F0`` is ``f0`` when given, else the slice's ``meta["F0"]`` (``BTOR x RCENTR`` of a k-file), else ``None``.  The
    current direction is the sign of the first valid, finite sample of the ``ip`` table.  Both signs are read by the
    kinetic fit's ``kinetic.orientation.Orientation.from_values`` (zero and non-finite values are refused there).
    @result ``(orientation, F0)``; ``orientation`` is ``None`` when the slice has no valid Ip sample or no ``F0``
    '''
    from OpenFUSIONToolkit.TokaMaker.kinetic.orientation import Orientation
    f0 = slice_tables.meta.get("F0") if f0 is None else f0
    f0 = None if f0 is None else float(f0)
    t = slice_tables.tables.get("ip")
    if t is None or f0 is None:
        return None, f0
    meas = np.asarray(t.measured, float).reshape(-1)
    ok = np.nonzero(np.asarray(t.valid, bool).reshape(-1) & np.isfinite(meas))[0]
    if ok.size == 0:
        return None, f0
    return Orientation.from_values(meas[ok[0]], f0, source="measured Ip (first valid sample) and F0"), f0


#: Conversions of the coil currents a caller may state when the description's turns differ from the mesh's.
COIL_TURN_CONVERSIONS = ("per_mesh_turn",)


def coil_turns_check(slice_tables, mesh_coil_turns, conversion=None, rtol=1e-9):
    '''Compare the F-coil turns of the description (``TURNFC``) with the turns of the solver mesh's coils.

    The tables give F-coil currents in amperes per turn of the description (ampere-turns / ``TURNFC``); the solver's
    coil current (``coil_current_con``, the kinetic fit's ``pf_current``) is per turn of the mesh's coil region.  When
    the two turn counts differ, the measured currents would be wrong by their ratio.  Nothing is converted unless
    the caller states it.

    @param mesh_coil_turns ``{coil name: turns}``, or the coil dictionary of the mesh file
    (``TokaMaker.meshing.load_gs_mesh(...)[3]``, whose entries carry ``"nturns"``)
    @param conversion ``None`` (a mismatch is refused) or ``"per_mesh_turn"`` (currents and uncertainties of the
    differing coils times ``TURNFC / mesh turns``: ampere-turns per mesh turn)
    @param rtol Relative tolerance of "equal turns"
    @result ``(factors, record)``: ``factors`` per channel of the ``pf_current`` table (1 where unchanged)
    '''
    t = slice_tables.tables.get("pf_current")
    if t is None:
        return None, {"checked": False, "reason": "no pf_current group"}
    if conversion not in (None,) + COIL_TURN_CONVERSIONS:
        raise ValueError(f"conversion must be None or one of {COIL_TURN_CONVERSIONS}")
    mesh = {str(k): float(v["nturns"] if isinstance(v, dict) else v) for k, v in dict(mesh_coil_turns).items()}
    dev = t.meta.get("device_turns")
    if not isinstance(dev, dict):
        raise ValueError("the pf_current table does not state the description's coil turns (device_turns)")
    factors = np.ones(len(t.labels))
    differ, absent = {}, []
    for i, lab in enumerate(t.labels):
        if lab not in dev:
            continue
        if lab not in mesh:
            absent.append(lab)
            continue
        d, m = float(dev[lab]), mesh[lab]
        if not (np.isfinite(m) and m > 0):
            raise ValueError(f"mesh coil {lab}: turns {m!r} are not a positive number")
        if not np.isclose(d, m, rtol=rtol, atol=0.0):
            differ[lab] = {"description": d, "mesh": m, "ratio": d / m}
            factors[i] = d / m
    rec = {"checked": True, "convention": t.meta.get("current_convention"), "conversion": conversion,
           "differ": differ, "not_in_mesh": absent,
           "e_coils": "as stored (the description has no E-coil turns): not checked"}
    if differ and conversion is None:
        show = ", ".join(f"{k} ({v['description']:g} vs {v['mesh']:g})" for k, v in list(differ.items())[:6])
        raise ValueError(f"coil turns of the description and of the mesh differ for {len(differ)} F-coil(s): {show}. "
                         "The measured coil currents are amperes per turn of the description; the solver's are per "
                         "turn of the mesh coil, so they would be wrong by that ratio.  Use a description whose "
                         "turns are the mesh's, or state coil_turn_conversion='per_mesh_turn' (ampere-turns per mesh "
                         "turn); refused")
    if not differ:
        factors = None
    return factors, rec


def _pf_turns(st, groups, mesh_coil_turns, conversion):
    '''The coil-turns check on the path to the fit inputs: per-channel factors of the pf_current group, record'''
    if "pf_current" not in groups:
        return None, {"checked": False, "reason": "no pf_current group"}
    if mesh_coil_turns is None:
        raise ValueError("pf_current: the coil currents are amperes per turn of the description; pass "
                         "mesh_coil_turns=... (the solver mesh's coil turns, e.g. load_gs_mesh(<mesh>)[3]) so that "
                         "they are checked against the mesh's (coil_turns_check), or leave pf_current out of groups")
    return coil_turns_check(st, mesh_coil_turns, conversion)


def to_measurement_set(slice_tables, machine="DIII-D", *, probe_n_avg=None, point_probes=False, groups=None,
                       f0=None, mesh_coil_turns=None, coil_turn_conversion=None):
    '''The kinetic fit's ``kinetic.interfaces.MeasurementSet`` from :class:`SliceTables`.

    Per group (units and signs of the fit's ``kinetic.diagnostics``):

    * ``flux_loop`` [Wb, IMAS sign]: ``measured`` in the storage form of the table (``(-2 pi / flux_scale)`` times
      the table's value), with ``meta`` ``coils_form``, ``absolute_offset`` (the absolute flux is ``measured +
      absolute_offset``; the forward model's rows use it) and ``flux_reference`` (the reference loop of relative
      storage with a measured reference: the score then models ``psi_m - psi_ref``); EFIT-fitted reference fluxes
      (``FITSIREF``) carry ``reference_convention = "fitted"`` and ``flux_offset = "fitted"``; a table built with
      ``flux_offset="fitted"`` (:func:`.tables.efit_array_tables`) carries ``flux_offset = "fitted"``,
      ``flux_offset_reference`` and ``flux_offset_prior`` ``(-absolute_offset, sigma of the reference loop)`` in the
      set's units, and no ``flux_reference`` (the score fits the offset); an undetermined form is refused;
    * ``bpol_probe`` [T]: ``direction = (cos AMP2, sin AMP2)``, ``length = SMP2``; finite-length probes with
      ``probe_n_avg`` (default: the description's ``NSMP2``; refused when neither states it) unless
      ``point_probes``;
    * ``ip`` [A], ``diamagnetic_flux`` [Wb]: as in the tables;
    * ``pf_current`` [A per turn of the mesh coil]: ``geometry["coil_names"]`` and ``meta["coil_roles"]``
      (``fitted`` / ``held`` / ``free``); coils EFIT did not fit keep weight 1 and are scored, not fitted (the fit
      fits only ``fitted`` coils).  The table's currents are per turn of the description: ``mesh_coil_turns`` (the
      mesh's coil turns) is required and checked against the description's turns by :func:`coil_turns_check`
      (``coil_turn_conversion`` as there; the record is ``meta["coil_turns"]``);
    * ``mse``: ``quantity = "tan_polarisation_angle"``, IMAS coefficients, ``er_corrected`` as stated.  The fit uses
      MSE as a fit constraint only when it is declared E_r-corrected; the score refuses an E_r supplied with
      E_r-corrected data.  No ``field_orientation`` is set (the fit's default).

    With a known ``F0`` (``f0``, or ``BTOR x RCENTR`` of the k-file; :func:`discharge_orientation`) the set's ``meta``
    carries ``discharge_orientation`` (``ip_sign``, ``bt_sign``) and the signed ``F0``: pass that ``F0`` to the fit,
    which refuses one whose sign disagrees with the declared field direction.  Values keep the file's signs (the fit
    maps a negative current itself).

    Every group's fit weight is folded into sigma (``sigma / FWT``) on its valid, weighted channels, because the
    forward model's in-solve rows use ``1/sigma`` only; channels that are not both get weight 0 and stay invalid.
    '''
    from OpenFUSIONToolkit.TokaMaker.kinetic.interfaces import ConstraintGroup, MeasurementSet
    st = slice_tables
    if not np.isfinite(st.time_window):
        raise ValueError("the slice's time_window is not finite: state it when building the tables")
    names = list(groups) if groups is not None else list(st.tables)
    turns, turns_rec = _pf_turns(st, names, mesh_coil_turns, coil_turn_conversion)
    out = {}
    for g in names:
        if g not in st.tables:
            raise ValueError(f"group {g!r} is not in the slice tables")
        t = st.tables[g]
        ok = np.asarray(t.valid, bool) & (np.asarray(t.weight, float) > 0)
        sig, wt = _weighted(t, ok)
        meas = np.asarray(t.measured, float).copy()
        if g == "pf_current" and turns is not None:
            meas, sig = meas * turns, sig * turns
        geo, meta = {}, {k: t.meta[k] for k in _COPY_META if k in t.meta}
        meta["sigma_model"] = t.meta.get("sigma_model_id", "unstated")
        meta["sigma"] = "table sigma / EFIT fit weight"
        if g == "flux_loop":
            form = t.meta.get("coils_form")
            if form not in ("relative", "absolute"):
                raise ValueError(f"flux loops: storage form {form!r}: the absolute flux is not defined (state "
                                 "flux_storage)")
            k = -TWO_PI / float(t.meta["flux_scale"])
            meas, sig = meas * k, sig * abs(k)
            meta["absolute_offset"] = float(t.meta["absolute_offset"]) * k
            if t.meta.get("reference_convention") == "fitted":
                meta["flux_offset"] = "fitted"
            elif t.meta.get("flux_offset") == "fitted":
                # stated fitted offset (tables.efit_array_tables): loops absolute plus one fitted offset, with the
                # measured reference flux as its prior row; c0 and s0 in the set's units
                ref = t.meta["flux_offset_reference"]
                meta.update(flux_offset="fitted", flux_offset_reference=ref,
                            flux_offset_prior=[-meta["absolute_offset"], float(sig[t.labels.index(ref)])])
            elif form == "relative":
                if not t.meta.get("flux_reference"):
                    raise ValueError("flux loops: relative storage without a named reference loop")
                meta["flux_reference"] = t.meta["flux_reference"]
            geo = {"r": np.asarray(t.geometry["r"], float), "z": np.asarray(t.geometry["z"], float)}
        elif g == "bpol_probe":
            a = np.deg2rad(np.asarray(t.geometry["angle_deg"], float))
            geo = {"r": np.asarray(t.geometry["r"], float), "z": np.asarray(t.geometry["z"], float),
                   "direction_r": np.cos(a), "direction_z": np.sin(a)}
            if point_probes:
                meta["probe_model"] = "point"
            else:
                n_avg = probe_n_avg if probe_n_avg is not None else t.meta.get("probe_n_avg")
                if n_avg is None:
                    raise ValueError("finite-length probes need probe_n_avg: the description states no NSMP2 "
                                     "(pass probe_n_avg=... or point_probes=True)")
                geo["length"] = np.asarray(t.geometry["length"], float)
                meta.update(probe_model="finite_length", probe_n_avg=int(n_avg))
        elif g == "pf_current":
            geo = {"coil_names": list(t.geometry.get("coil_names", t.labels))}
            meta["coil_turns"] = turns_rec
        elif g == "mse":
            if t.meta.get("quantity") != "tan":
                raise ValueError("MSE: the table does not hold tan(gamma)")
            geo = {"r": np.asarray(t.geometry["r"], float), "z": np.asarray(t.geometry["z"], float),
                   "coefficients": np.asarray(t.geometry["coefficients"], float)}
            meta["quantity"] = "tan_polarisation_angle"
            if "tan_gamma_uncorrected" in t.meta:
                meta["tan_gamma_uncorrected"] = np.asarray(t.meta["tan_gamma_uncorrected"], float)
        elif g not in ("ip", "diamagnetic_flux"):
            raise ValueError(f"no measurement-set group for {g!r}")
        out[g] = ConstraintGroup(name=g, labels=list(t.labels), measured=meas, sigma=sig, valid=ok, weight=wt,
                                 geometry=geo, meta=meta)
    meta = {k: v for k, v in st.meta.items() if k in ("source", "file", "SERROR", "VBIT", "sigma_model_id",
                                                        "sigma_model_selection", "device_source")}
    o, F0 = discharge_orientation(st, f0)
    if o is not None:
        meta.update(discharge_orientation={"ip_sign": o.sign_ip, "bt_sign": o.sign_bt}, F0=F0)
    return MeasurementSet(machine=str(machine), time=float(st.time), time_window=float(st.time_window), groups=out,
                          meta=meta)


# =====================================================================================================
# Channel tables -> the solver's reconstruction constraints
# =====================================================================================================
def to_constraints(slice_tables, coil_index=None, *, probe_n_avg=None, point_probes=False, mse_E_R=None,
                   unused="skip", missing_coils="refuse", fit_unfitted_coils=False, fitted_reference=False, f0=None,
                   mesh_coil_turns=None, coil_turn_conversion=None):
    '''Constraint objects of ``TokaMaker.reconstruction`` from :class:`SliceTables`.

    The fit weight is folded into the error (``err = sigma / weight``).  Flux loops become ``fluxLoop_con`` on the
    solver's ``2 pi psi`` [Wb]: the ABSOLUTE flux ``(2 pi / flux_scale) (measured + absolute_offset)``; an
    undetermined storage form is refused, and so is a reference flux that EFIT fitted (``FITSIREF``) unless
    ``fitted_reference=True``.  Probes are ``Mirnov_con`` with normal ``(cos AMP2, 0, sin AMP2)``, finite length
    (``SMP2``, ``n_avg`` = ``probe_n_avg`` or the description's ``NSMP2``) unless ``point_probes``.  Coil currents
    are ``coil_current_con`` [A per turn] on ``coil_index[name]`` (e.g. ``{k: v['id'] for k, v in
    mygs.coil_sets.items()}``); only coils whose role is ``"fitted"`` are active (``use=True``): ``"held"`` and
    ``"free"`` coils are added with ``use=False`` unless ``fit_unfitted_coils=True``; a coil the mesh does not have
    raises unless ``missing_coils="skip"``.  The currents are checked against the mesh's coil turns
    (``mesh_coil_turns``, required with coil currents; :func:`coil_turns_check` with ``coil_turn_conversion``).
    MSE chords are ``MSE_con`` (``quantity='tan'``): E_r-corrected data take ``E_R = 0`` and refuse a supplied
    ``mse_E_R``; uncorrected data need ``mse_E_R`` (one value per chord [V/m], zeros allowed and recorded).

    The solver reconstructs with a positive plasma current.  A discharge with ``Ip < 0`` (the sign of the first valid
    Ip sample) is given as its mirror image, with the kinetic fit's maps (``kinetic.orientation``): the plasma current
    as ``|Ip|`` (a sample of the other direction is refused), flux-loop fluxes, probe fields and coil currents times
    ``sign(Ip)``; the diamagnetic flux is signed with the toroidal field and is not changed.  For ``Ip > 0`` every
    value is copied exactly.  MSE constraints of a discharge with ``Ip < 0`` are refused: the solver's MSE constraint
    has no orientation setting, and the mirror of a chord whose coefficients mix poloidal and toroidal field is not a
    sign change of the angle.  The record holds the orientation and the signed ``F0`` (``f0``, or ``BTOR x RCENTR``
    of the k-file) to set the toroidal field of the solve with.

    @param unused ``"skip"`` (default) drops invalid channels; ``"keep"`` adds those with a finite value and
    uncertainty as ``use=False`` constraints
    @result ``{"constraints": {group: [objects]}, "labels": {group: [labels]}, "skipped": {group: [labels]},
    "record": {...}}``
    '''
    from OpenFUSIONToolkit.TokaMaker.reconstruction import (Ip_con, MSE_con, Mirnov_con, coil_current_con,
                                                           dFlux_con, fluxLoop_con)
    if unused not in ("skip", "keep"):
        raise ValueError("unused must be 'skip' or 'keep'")
    if missing_coils not in ("refuse", "skip"):
        raise ValueError("missing_coils must be 'refuse' or 'skip'")
    from OpenFUSIONToolkit.TokaMaker.kinetic import orientation as ori
    turns, turns_rec = _pf_turns(slice_tables, list(slice_tables.tables), mesh_coil_turns, coil_turn_conversion)
    cons, labs, skipped = {}, {}, {}
    rec = {"error": "sigma / EFIT fit weight", "probe_model": None, "probe_n_avg": None, "mse_E_R": None,
           "coils_active": "fitted" + (", held and free (fit_unfitted_coils)" if fit_unfitted_coils else " only"),
           "coil_turns": turns_rec}
    o, F0 = discharge_orientation(slice_tables, f0)
    if o is None and "ip" in slice_tables.tables:
        # no F0: the current direction alone sets every map here (the toroidal field's sign is not used)
        t = slice_tables.tables["ip"]
        meas = np.asarray(t.measured, float).reshape(-1)
        ok = np.nonzero(np.asarray(t.valid, bool).reshape(-1) & np.isfinite(meas))[0]
        if ok.size:
            o = ori.Orientation.from_values(meas[ok[0]], 1.0, source="measured Ip (first valid sample); F0 not "
                                                                        "stated: the field direction is not recorded")
    if o is None:
        o = ori.Orientation(1.0, 1.0, source="no valid Ip sample: values as in the file")
    rec["orientation"] = dict(o.record(), F0=F0)
    if F0 is None:
        rec["orientation"]["discharge"]["bt_sign"] = None
        rec["orientation"]["helicity"] = None
    if not o.is_identity and "mse" in slice_tables.tables:
        raise ValueError("MSE constraints of a discharge with Ip < 0: the solver's MSE constraint has no orientation "
                         "setting (build the tables without the 'mse' group, or use the kinetic fit)")
    er = None
    if "mse" in slice_tables.tables:
        t = slice_tables.tables["mse"]
        corrected = t.meta.get("er_corrected")
        if corrected is None:
            raise ValueError("MSE table does not state er_corrected")
        if corrected and mse_E_R is not None:
            raise ValueError("MSE data are E_r-corrected and mse_E_R was supplied: E_r would be counted twice")
        if not corrected:
            if mse_E_R is None:
                raise ValueError("MSE data are not E_r-corrected: supply mse_E_R (one value per chord [V/m]; "
                                 "zeros state E_R = 0)")
            er = np.asarray(mse_E_R, float).ravel()
            if er.size != len(t.labels) or not np.all(np.isfinite(er)):
                raise ValueError(f"mse_E_R needs {len(t.labels)} finite values")
            rec["mse_E_R"] = "caller (data not E_r-corrected)"
        else:
            er = np.zeros(len(t.labels))
            rec["mse_E_R"] = "0 (data E_r-corrected)"
    for g, t in slice_tables.tables.items():
        cons[g], labs[g], skipped[g] = [], [], []
        if g == "flux_loop":
            if t.meta.get("coils_form") not in ("relative", "absolute"):
                raise ValueError(f"flux loops: storage form {t.meta.get('coils_form')!r}: the absolute flux is "
                                 "not defined (state flux_storage)")
            if t.meta.get("reference_convention") == "fitted" and not fitted_reference:
                raise ValueError("flux loops: the reference flux is EFIT's fitted value (FITSIREF); pass "
                                 "fitted_reference=True to use it as measured")
            if t.meta.get("flux_offset") == "fitted":
                raise ValueError("flux loops: the tables state a fitted common offset (flux_offset='fitted'), which "
                                 "the solver's constraints cannot fit; build them with flux_offset='reference'")
            f = TWO_PI / float(t.meta["flux_scale"])
            val = ori.to_solve_frame(f * (t.measured + float(t.meta["absolute_offset"])), o)
        if g == "bpol_probe":
            if point_probes:
                n_avg = None
            else:
                n_avg = probe_n_avg if probe_n_avg is not None else t.meta.get("probe_n_avg")
                if n_avg is None:
                    raise ValueError("finite-length probes need probe_n_avg: the description states no NSMP2 "
                                     "(pass probe_n_avg=... or point_probes=True)")
            rec.update(probe_model="point" if n_avg is None else "finite length", probe_n_avg=n_avg)
        roles = t.meta.get("coil_roles", {}) if g == "pf_current" else {}
        for i, lab in enumerate(t.labels):
            ok = bool(t.valid[i]) and t.weight[i] > 0
            if g == "pf_current" and roles.get(lab) != "fitted" and not fit_unfitted_coils:
                ok = False
            if not ok and not (np.isfinite(t.measured[i]) and np.isfinite(t.sigma[i]) and t.sigma[i] > 0
                               and (unused == "keep" or (g == "pf_current" and bool(t.valid[i])))):
                skipped[g].append(lab)
                continue
            err = float(t.sigma[i] / t.weight[i]) if t.weight[i] > 0 else float(t.sigma[i])
            fac = float(turns[i]) if g == "pf_current" and turns is not None else 1.0
            if g == "flux_loop":
                c = fluxLoop_con(loc=[t.geometry["r"][i], t.geometry["z"][i]], val=float(val[i]), err=abs(f) * err,
                                 use=ok)
            elif g == "bpol_probe":
                a = np.deg2rad(t.geometry["angle_deg"][i])
                kw = {} if n_avg is None else {"length": float(t.geometry["length"][i]), "n_avg": int(n_avg)}
                c = Mirnov_con(loc=[t.geometry["r"][i], t.geometry["z"][i]], norm=[np.cos(a), 0.0, np.sin(a)],
                               val=ori.to_solve_frame(float(t.measured[i]), o), err=err, use=ok, **kw)
            elif g == "ip":
                c = Ip_con(val=ori.ip_to_solve_frame(float(t.measured[i]), o), err=err, use=ok)
            elif g == "diamagnetic_flux":
                c = dFlux_con(val=float(t.measured[i]), err=err, use=ok)
            elif g == "pf_current":
                if coil_index is None or lab not in coil_index:
                    if missing_coils == "skip":
                        skipped[g].append(lab)
                        continue
                    raise ValueError(f"coil {lab!r} has no index in coil_index (pass missing_coils='skip' to drop it)")
                c = coil_current_con(ind=int(coil_index[lab]), val=ori.to_solve_frame(fac * float(t.measured[i]), o),
                                     err=fac * err, use=ok)
            elif g == "mse":
                c = MSE_con(loc=[float(t.geometry["r"][i]), float(t.geometry["z"][i])],
                            coefs=t.geometry["coefficients"][i], val=float(t.measured[i]), err=err, quantity="tan",
                            E_R=float(er[i]), use=ok)
            else:
                raise ValueError(f"no solver constraint for group {g!r}")
            cons[g].append(c)
            labs[g].append(lab)
    return {"constraints": cons, "labels": labs, "skipped": skipped, "record": rec}


# =====================================================================================================
# Stored time grids: the stored time, or linear between two stored times (profile fits, IDA-lite files)
# =====================================================================================================
def linear_time_coverage(times, t, max_gap_s):
    '''Whether a stored time grid ``times`` [s] covers the slice time ``t`` [s]: a stored time, or the two stored
    times around ``t`` at most ``max_gap_s`` apart (linear in time between them).  No extrapolation.  The rule of the
    profile fits and of an IDA-lite file read with ``max_gap_s``; the transport-code run has its own rule
    (:func:`transport_code_time`).'''
    times = np.asarray(times, float)
    if t < times[0] - 1e-9 or t > times[-1] + 1e-9:
        return {"covered": False, "reason": f"t outside {times[0]:.4f}-{times[-1]:.4f} s"}
    j = np.flatnonzero(np.abs(times - t) < 1e-9)
    if j.size:
        return {"covered": True, "bracket": [int(j[0])] * 2, "weight": 0.0, "gap_s": 0.0, "rule": "stored time"}
    k = int(np.clip(np.searchsorted(times, t) - 1, 0, times.size - 2))
    gap = float(times[k + 1] - times[k])
    if gap > max_gap_s + 1e-12:
        return {"covered": False, "reason": f"stored times {gap:.4f} s apart > {max_gap_s:g} s"}
    return {"covered": True, "bracket": [k, k + 1], "weight": float((t - times[k]) / gap), "gap_s": gap,
            "rule": f"linear between stored times at most {max_gap_s:g} s apart"}


#: Round-off allowance [s] of the nearest-stored-time rule (:func:`nearest_stored_time`): two stored times whose
#: distances from the slice differ by at most this much are equally near (a tie).
TIE_ROUNDOFF_S = 1e-9


def nearest_stored_time(times, t):
    '''The stored time nearest ``t`` [s] among ``times`` [s], a tie to the earlier time: stored times whose distance
    from ``t`` exceeds the smallest distance by at most :data:`TIE_ROUNDOFF_S` are equally near, and the earliest of
    them is taken (the float round-off of ``t_k - t`` never decides).  The rule of the IDA-lite file read with
    ``max_offset_s`` and of the transport-code run (:func:`transport_code_time`).  ``(index, smallest distance [s],
    tie)``; no limit on the distance is applied here.'''
    times = np.asarray(times, float)
    d = np.abs(times - t)
    best = float(d.min())
    cand = np.flatnonzero(np.abs(d - best) <= TIE_ROUNDOFF_S)
    return int(cand[np.argmin(times[cand])]), best, bool(cand.size > 1)


# =====================================================================================================
# Stored transport-code run -> current-model sources
# =====================================================================================================
#: Units accepted per stored point (factor to Pa, m^-3, A/m^2, Wb/rad, m, W, A; an energy density J/m^3 is a
#: pressure in Pa exactly; the signs are pure numbers, stored without units); anything else, or no units where
#: units are listed, is refused.
_PER_M3 = {"/m^3": 1.0, "/m**3": 1.0, "m^-3": 1.0, "m**-3": 1.0, "1/m^3": 1.0, "#/m^3": 1.0, "/cm^3": 1e6,
           "cm^-3": 1e6}
_A_PER_M2 = {"a/m^2": 1.0, "a/m**2": 1.0, "a/cm^2": 1e4, "a/cm**2": 1e4, "ma/m^2": 1e6, "ma/m**2": 1e6}
TC_DATA_UNITS = {
    "EQU:PRESS_BEAM": {"pa": 1.0, "n/m^2": 1.0, "n/m**2": 1.0, "j/m^3": 1.0, "j/m**3": 1.0, "kpa": 1e3},
    "NBI:ENBEAM": _PER_M3,
    "EQU:ENN_D": _PER_M3,
    "HCD:J_CD": _A_PER_M2,
    "NBI:J_NBCD": _A_PER_M2,
    "EQU:POL_FLUX": {"v-s/radian": 1.0, "v-s/rad": 1.0, "wb/rad": 1.0, "wb/radian": 1.0, "v*s/rad": 1.0},
    "EQU:RMAJ0": {"m": 1.0, "cm": 1e-2},
    "EQU:IPSIGN": {"": 1.0},
    "EQU:BTSIGN": {"": 1.0},
    "NBI:PINJ": {"w": 1.0, "mw": 1e6},
    "NBI:PNB_INJ": {"w": 1.0, "mw": 1e6},
    "NBI:PNB_ABS": {"w": 1.0, "mw": 1e6},
    "HCD:PFLOSS": {"w": 1.0, "mw": 1e6},
    "NBI:I_NBCD": {"a": 1.0, "ka": 1e3, "ma": 1e6},
    "HCD:I_EC": {"a": 1.0, "ka": 1e3, "ma": 1e6},
    "EQU:DENS_E": _PER_M3,
    "EQU:T_E": {"ev": 1.0, "kev": 1e3},
    "EQU:T_I": {"ev": 1.0, "kev": 1e3},
    "EQU:Z_EFF": {"": 1.0, "-": 1.0},
}
#: The driven-current points a transport-code route can take (``transport_code_sources(driven_current=...)``): the
#: beam-driven current only (``NBI:J_NBCD``) or the total driven current (``HCD:J_CD``, which adds the
#: electron-cyclotron current).
TRANSPORT_DRIVEN_CURRENTS = ("NBI:J_NBCD", "HCD:J_CD")
#: Points recorded at the chosen time (not used by the sources): powers, the driven currents and the EC current.
_TC_RECORD_POINTS = ("NBI:PINJ", "NBI:PNB_INJ", "NBI:PNB_ABS", "HCD:PFLOSS", "NBI:I_NBCD", "HCD:I_EC")
#: The run's own text nodes, recorded as stored.
_TC_RUN_TEXT = ("TREE", "EFITID", "RUN_DATE", "TREE_VERSION")


class TransportCodeNotCovered(ValueError):
    '''The stored transport-code run has no good stored time within the allowed offset of the slice time
    (:func:`transport_code_time`).'''


class TransportCodeRefused(ValueError):
    '''The stored transport-code run cannot be used for the slice as stored: units, time unit, radial grid, a
    negative pressure or density, the run's current or field direction against the measured one, or its psi_N(rho)
    against the anchor's (:func:`transport_code_sources`).  Nothing is clipped, padded or rescaled.'''


def _tc_node(pulled, tree, name, run=False):
    return pulled.get((tree, f"\\{tree}::TOP:{name}" if run else f"\\{tree}::TOP.{name}"))


def transport_code_good_times(pulled, tree, times=None):
    '''Which stored times of a transport-code run are good: ``(times [s], mask)``.

    A stored time is good when it is one of the run's ``GOOD_TIMES`` and the run's ``SUCCESS`` flag at that time of
    its ``TIME`` grid is 1 (both run nodes required, :data:`.fetch.TRANSPORT_CODE_RUN_NODES`, with a time unit of
    :data:`.shot_file.TIME_UNITS`).  ``times``: the stored profiles' own time grid [s] (default: ``GOOD_TIMES``);
    a time on it is matched to ``GOOD_TIMES`` / ``TIME`` within 1e-9 s (round-off of the unit conversion).'''
    def run_times(name):
        rec = _tc_node(pulled, tree, name, run=True)
        if rec is None or "error" in rec or "data" not in rec:
            raise ValueError(f"transport-code run node {name} not in the pulled data"
                             + (f" ({rec['error']})" if rec and "error" in rec else "") + ": the time rule needs it")
        u = str(rec.get("units", "")).strip().lower()
        if u not in TIME_UNITS:
            raise TransportCodeRefused(f"transport-code run node {name}: time units {rec.get('units')!r} not one of "
                                       f"{sorted(TIME_UNITS)}: refused")
        return np.atleast_1d(np.asarray(rec["data"], float)) * TIME_UNITS[u]
    good, tall = run_times("GOOD_TIMES"), run_times("TIME")
    srec = _tc_node(pulled, tree, "SUCCESS", run=True)
    if srec is None or "error" in srec or "data" not in srec:
        raise ValueError("transport-code run node SUCCESS not in the pulled data: the time rule needs it")
    success = np.atleast_1d(np.asarray(srec["data"], float))
    if success.shape != tall.shape:
        raise TransportCodeRefused(f"transport-code run: SUCCESS {success.shape} and TIME {tall.shape} differ in "
                                   "length: refused")
    times = good if times is None else np.atleast_1d(np.asarray(times, float))
    ok = np.zeros(times.size, bool)
    for k, ts in enumerate(times):
        j = np.flatnonzero(np.abs(tall - ts) <= 1e-9)
        ok[k] = bool(np.any(np.abs(good - ts) <= 1e-9)) and j.size == 1 and success[j[0]] == 1
    return times, ok


def transport_code_time(pulled, tree, t, max_offset_s, times=None):
    '''The stored time of a transport-code run a slice at ``t`` [s] uses: the nearest good stored time with
    ``|t_stored - t| <= max_offset_s`` [s] (a tie goes to the earlier time), else :class:`TransportCodeNotCovered`.
    No interpolation in time, no extrapolation.

    A stored time is good by :func:`transport_code_good_times` (in the run's ``GOOD_TIMES`` with ``SUCCESS`` 1).
    ``times``: the stored profiles' own time grid [s] (default: ``GOOD_TIMES``).  Returns the index into ``times``
    and a record (stored time, offset, the good stored times on either side of ``t``, the rule).'''
    times, ok = transport_code_good_times(pulled, tree, times)
    rule = (f"nearest good stored time (in GOOD_TIMES, SUCCESS = 1) within {max_offset_s:g} s, a tie to the earlier "
            "time; no interpolation in time")
    idx = np.flatnonzero(ok)
    if idx.size == 0:
        raise TransportCodeNotCovered(f"transport-code run {tree}: no good stored time")
    kk, best, tie = nearest_stored_time(times[idx], t)
    if best > max_offset_s + 1e-9:
        before, after = times[idx][times[idx] < t], times[idx][times[idx] > t]
        near = ", ".join(f"{1e3 * float(x):g} ms" for x in (before[-1:].tolist() + after[:1].tolist()))
        raise TransportCodeNotCovered(f"transport-code run {tree} does not cover t = {t} s: no good stored time "
                                      f"within {max_offset_s:g} s (nearest: {near or 'none'})")
    k = int(idx[kk])
    before, after = times[idx][times[idx] < times[k]], times[idx][times[idx] > times[k]]
    return k, {"stored_time_s": float(times[k]), "offset_s": float(times[k] - t), "rule": rule,
               "max_offset_s": float(max_offset_s), "tie": tie,
               "neighbors_s": [float(before[-1]) if before.size else None, float(after[0]) if after.size else None],
               "n_good": int(idx.size)}


def _tc_series(pulled, tree, p):
    '''A stored transport-code point at all its stored times: ``(data in SI, times [s])``, time on the last data
    axis; units and time units checked as :func:`transport_code_values` states.'''
    rec = _tc_node(pulled, tree, p)
    if rec is None or "error" in rec or "data" not in rec or "dim0" not in rec:
        raise ValueError(f"transport-code point {p} not in the pulled data"
                         + (f" ({rec['error']})" if rec and "error" in rec else ""))
    tu = str(rec.get("dim0_units", "")).strip().lower()
    if tu not in TIME_UNITS:
        raise TransportCodeRefused(f"transport-code point {p}: time units {rec.get('dim0_units')!r} not one of "
                                   f"{sorted(TIME_UNITS)}: refused")
    du = str(rec.get("units", "")).strip().lower().replace(" ", "")
    table = TC_DATA_UNITS.get(p)
    if table is None or du not in table:
        raise TransportCodeRefused(f"transport-code point {p}: units {rec.get('units')!r} not known here: refused")
    d, tp = np.asarray(rec["data"], float) * table[du], np.asarray(rec["dim0"], float) * TIME_UNITS[tu]
    if d.shape[-1] != tp.size:
        raise TransportCodeRefused(f"transport-code point {p}: last data axis {d.shape} does not match its time "
                                   "axis")
    return d, tp


def transport_code_values(pulled, tree, t, max_offset_s, points=("EQU:PRESS_BEAM", "NBI:J_NBCD", "EQU:RMAJ0")):
    '''Values of stored transport-code points at the run's stored time for ``t`` [s] (:func:`transport_code_time`)
    from a :func:`load_pull` dict, in Pa, m^-3, A/m^2, Wb/rad, m, W and A.

    Time is the node's ``dim0`` in its stored units (:data:`TIME_UNITS`) on the LAST axis of its data; the data
    are converted from their stored units (:data:`TC_DATA_UNITS`); missing or unknown units or time units are
    refused (:class:`TransportCodeRefused`), a missing point raises ``ValueError``.  Every point must share the first
    point's time grid.  ``(values, time record)``.'''
    def node(p):
        return _tc_series(pulled, tree, p)
    d0, t0 = node(points[0])
    k, trec = transport_code_time(pulled, tree, t, max_offset_s, times=t0)
    out = {}
    for p in points:
        d, tp = node(p)
        if tp.shape != t0.shape or not np.allclose(tp, t0, rtol=0.0, atol=1e-9):
            raise TransportCodeRefused(f"transport-code point {p} is on another time grid than {points[0]}")
        out[p] = d[..., k]
    return out, trec


def _stored_rho(pulled, tree, points):
    '''The radial grid the stored transport-code profiles carry (``dim1`` of each point), checked: present, one
    dimension, the same on every point.  Returns ``(rho, record)``.'''
    grids = []
    for p in points:
        rec = _tc_node(pulled, tree, p) or {}
        if "dim1" not in rec:
            raise TransportCodeRefused(f"rho='stored': transport-code point {p} stores no radial dimension (dim1)")
        grids.append((p, np.asarray(rec["dim1"], float), str(rec.get("dim1_units", ""))))
    p0, rho, label = grids[0]
    for p, g, lab in grids[1:]:
        if g.shape != rho.shape or not np.array_equal(g, rho) or lab != label:
            raise TransportCodeRefused(f"rho='stored': {p} and {p0} are stored on different radial grids")
    return rho, {"rho": "stored", "points": [g[0] for g in grids], "label": label, "n": int(rho.size),
                 "range": [float(rho[0]), float(rho[-1])] if rho.size else None,
                 "taken_as": "rho_tor_norm (the caller's statement by rho='stored'; the file's label does not say)"}


def _check_rho_grid(rho):
    '''The transport-code profiles' radial grid must run strictly increasing from exactly 0 to exactly 1: it is not
    padded, extrapolated or rescaled.'''
    if rho.ndim != 1 or rho.size < 2 or not np.all(np.isfinite(rho)) or np.any(np.diff(rho) <= 0) \
            or rho[0] != 0.0 or rho[-1] != 1.0:
        raise TransportCodeRefused("the transport-code profiles' radial grid is not strictly increasing from exactly "
                                   "0 to exactly 1: refused (no padding, extrapolation or rescaling)")


def _sign_of(v, name):
    s = float(np.ravel(v)[0])
    if s not in (1.0, -1.0):
        raise TransportCodeRefused(f"transport-code run: {name} = {s:g} at the stored time, not +1 or -1: refused")
    return s


def _tc_run_date(rec, stored_time_s):
    '''``(RUN_DATE, rule)`` of a transport-code run for its stored time ``stored_time_s`` [s]: the node as stored
    when it holds one value; when it holds one value per time (a list of strings, stored as such or as the text of a
    list), the value at the stored time on the node's own time dimension (``dim0`` with a time unit, matched within
    1e-9 s), surrounding blanks removed; None with the reason when the node is absent or the time cannot be
    matched.  A record only.'''
    if rec is None or "error" in rec or "data" not in rec:
        return None, "not stored"
    v = np.asarray(rec["data"]).tolist()
    if isinstance(v, bytes):
        v = v.decode()
    if not isinstance(v, list):
        text = str(v)
        lit = None
        if text.lstrip().startswith("["):
            try:
                lit = ast.literal_eval(text)
            except (ValueError, SyntaxError):
                lit = None
        if not (isinstance(lit, list) and all(isinstance(x, str) for x in lit)):
            return text, "the node as stored (one value)"
        v = lit
    vals = [x.decode() if isinstance(x, bytes) else str(x) for x in v]
    if len(vals) == 1:
        return vals[0].strip(), "the node's one value"
    unit = str(rec.get("dim0_units", "")).strip().lower()
    dim = None if "dim0" not in rec else np.atleast_1d(np.asarray(rec["dim0"], float))
    if dim is None or unit not in TIME_UNITS or dim.size != len(vals):
        return None, (f"not determined: {len(vals)} values and no time dimension of the same length with a time "
                      "unit")
    j = np.flatnonzero(np.abs(dim * TIME_UNITS[unit] - stored_time_s) <= 1e-9)
    if j.size != 1:
        return None, f"not determined: the stored time {stored_time_s:g} s is not one of the node's {len(vals)} times"
    return vals[j[0]].strip(), f"the value at the stored time {stored_time_s:g} s (the node's time dimension)"


def transport_code_sources(pulled, tree, t, *, rho, max_offset_s, driven_current, ip_sign, bt_sign, psi_n_of_rho,
                           max_psi_n_diff):
    '''``kinetic.current_model.SourceProfiles`` and the fast-ion density from a stored transport-code run
    (autoONETWO) at its stored time for ``t`` [s] (:func:`transport_code_time`: the nearest good stored time within
    ``max_offset_s``, never interpolated).

    What is taken: the fast-ion pressure ``EQU:PRESS_BEAM`` (the isotropic equivalent), the fast-ion density
    ``NBI:ENBEAM`` and the driven current ``driven_current`` (:data:`TRANSPORT_DRIVEN_CURRENTS`: ``NBI:J_NBCD``, the
    beam-driven current, or ``HCD:J_CD``, the total), with ``EQU:RMAJ0`` as its reference radius.  The run stores its
    currents in the lab frame (signed as the toroidal direction, its own ``EQU:IPSIGN`` the sign of its plasma
    current) in the form ``<J_phi R0/R>`` (``I = int J dV / (2 pi R0)``); ``SourceProfiles`` takes the driven current
    signed relative to Ip, so the stored values are multiplied by the run's ``EQU:IPSIGN`` at the stored time.  The
    toroidal field's direction does not enter this conversion.

    Refused (:class:`TransportCodeRefused`): units or time units not known; a radial grid that does not run strictly
    increasing from exactly 0 to exactly 1 (``rho``: ``"stored"``, the profiles' own ``dim1``, taken as
    rho_tor_norm by this statement, or the caller's rho_tor_norm grid); a negative pressure or density (no
    clipping); the run's ``EQU:IPSIGN`` or ``EQU:BTSIGN`` at the stored time other than the measured ``ip_sign`` /
    ``bt_sign`` (an orientation mismatch); the run's psi_N(rho) (``EQU:POL_FLUX`` normalized by its values at rho 0
    and 1) farther than ``max_psi_n_diff`` anywhere on the grid from the anchor's ``psi_n_of_rho(rho)`` (a
    coordinate mismatch), or not strictly increasing.  A missing point raises ``ValueError``; no good stored time
    within ``max_offset_s`` raises :class:`TransportCodeNotCovered`.

    The profiles stay on the transport code's own rho_tor,norm and are placed by the fit's rho_tor,norm in every
    pass.  ``(SourceProfiles, record)``; the record holds the stored time, the points with their units and
    conversions, the sign conversion, the coordinate check, the run's own label nodes, the recorded powers and
    currents, and ``"n_fast"`` (``{"rho", "values"}``, m^-3, the fast-ion density on the stored grid, for
    :func:`transport_code_fast_ion_density`).'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import SourceProfiles
    if driven_current not in TRANSPORT_DRIVEN_CURRENTS:
        raise ValueError(f"driven_current must be one of {TRANSPORT_DRIVEN_CURRENTS}, not {driven_current!r}")
    prof = ("EQU:PRESS_BEAM", "NBI:ENBEAM", driven_current, "EQU:POL_FLUX")
    v, trec = transport_code_values(pulled, tree, t, max_offset_s,
                                    points=prof + ("EQU:RMAJ0", "EQU:IPSIGN", "EQU:BTSIGN"))
    if isinstance(rho, str):
        if rho != "stored":
            raise ValueError(f"rho must be a grid or 'stored', not {rho!r}")
        rho, rrec = _stored_rho(pulled, tree, prof)
    else:
        rrec = {"rho": "caller's grid", "taken_as": "rho_tor_norm (the caller's statement)"}
    rho = np.asarray(rho, float)
    _check_rho_grid(rho)
    for p in prof:
        if np.asarray(v[p]).shape != rho.shape:
            raise TransportCodeRefused(f"rho has {rho.size} points; the stored profile {p} has "
                                       f"{np.asarray(v[p]).size}")
    pb, nb = np.asarray(v["EQU:PRESS_BEAM"], float), np.asarray(v["NBI:ENBEAM"], float)
    for name, a in (("EQU:PRESS_BEAM", pb), ("NBI:ENBEAM", nb)):
        if not np.all(np.isfinite(a)) or np.any(a < 0):
            raise TransportCodeRefused(f"{name} < 0 or not finite at the stored time: refused (no clipping)")
    run_ip, run_bt = _sign_of(v["EQU:IPSIGN"], "EQU:IPSIGN"), _sign_of(v["EQU:BTSIGN"], "EQU:BTSIGN")
    if ip_sign not in (1.0, -1.0) or bt_sign not in (1.0, -1.0):
        raise ValueError("ip_sign and bt_sign: the measured signs, +1 or -1")
    if run_ip != float(ip_sign) or run_bt != float(bt_sign):
        raise TransportCodeRefused(
            f"transport-code run {tree}: its plasma current / toroidal field signs at the stored time "
            f"(EQU:IPSIGN {run_ip:+g}, EQU:BTSIGN {run_bt:+g}) differ from the measured ones (Ip {float(ip_sign):+g}, "
            f"B_T {float(bt_sign):+g}): an orientation mismatch; refused")
    pf = np.asarray(v["EQU:POL_FLUX"], float)
    if not np.all(np.isfinite(pf)) or pf[-1] == pf[0]:
        raise TransportCodeRefused("EQU:POL_FLUX at the stored time is not finite or equal at rho 0 and 1: refused")
    psin_run = (pf - pf[0]) / (pf[-1] - pf[0])
    if np.any(np.diff(psin_run) <= 0):
        raise TransportCodeRefused("the run's psi_N(rho) from EQU:POL_FLUX is not strictly increasing: refused")
    psin_anchor = np.asarray(psi_n_of_rho(rho), float)
    diff = psin_run - psin_anchor
    j = int(np.argmax(np.abs(diff)))
    crec = {"max_abs_diff": float(abs(diff[j])), "at_rho": float(rho[j]), "bound": float(max_psi_n_diff),
            "rule": "the run's psi_N(rho) (EQU:POL_FLUX normalized by its values at rho 0 and 1) against the "
                    "anchor's psi_N at the same rho, largest difference over the grid"}
    if not abs(diff[j]) <= max_psi_n_diff:
        raise TransportCodeRefused(f"transport-code run {tree}: its psi_N(rho) differs from the anchor's by "
                                   f"{abs(diff[j]):.4f} at rho {rho[j]:.3f} > {max_psi_n_diff:g}: a coordinate mismatch; "
                                   "refused")
    jl = np.asarray(v[driven_current], float)
    if not np.all(np.isfinite(jl)):
        raise TransportCodeRefused(f"{driven_current} not finite at the stored time: refused")
    r0 = float(np.ravel(v["EQU:RMAJ0"])[0])
    st = trec["stored_time_s"]
    sp = SourceProfiles(rho, p_fast=pb, jtor_r0_cd=run_ip * jl, r0_cd=r0, coordinate="rho_tor_norm",
                        convention={"jtor_r0_cd": f"stored transport-code {driven_current} (lab frame) x EQU:IPSIGN "
                                                  f"({run_ip:+g}): signed relative to Ip, taken as <J_phi R0/R>",
                                    "p_fast": "stored transport-code EQU:PRESS_BEAM (isotropic equivalent)"},
                        source=f"stored transport-code run {tree} at the stored time {st:g} s for t = {t} s")
    extra, missing = {}, []
    for p in _TC_RECORD_POINTS:
        try:
            ev, _ = transport_code_values(pulled, tree, t, max_offset_s, points=(p,))
            extra[p] = float(np.ravel(ev[p])[0])
        except ValueError as e:
            missing.append(f"{p}: {e}")
    run = {}
    for n in _TC_RUN_TEXT:
        r = _tc_node(pulled, tree, n, run=True)
        run[n] = None if r is None or "error" in r or "data" not in r else str(np.asarray(r["data"]).tolist())
    run["RUN_DATE"], run_date_rule = _tc_run_date(_tc_node(pulled, tree, "RUN_DATE", run=True), trec["stored_time_s"])
    units = {p: str((_tc_node(pulled, tree, p) or {}).get("units", "")) for p in prof + ("EQU:RMAJ0",)}
    rec = dict(tree=tree, time=trec, rho=rrec, run=run, run_date_rule=run_date_rule, units=units,
               points={"p_fast": "EQU:PRESS_BEAM", "n_fast": "NBI:ENBEAM", "driven_current": driven_current,
                       "r0": "EQU:RMAJ0", "coordinate_check": "EQU:POL_FLUX"},
               driven_current=f"{driven_current} x IPSIGN, taken as <J_phi R0/R>", n_fast_point="NBI:ENBEAM",
               signs={"run_ipsign": run_ip, "run_btsign": run_bt, "measured_ip": float(ip_sign),
                      "measured_bt": float(bt_sign), "conversion": "driven current x run's EQU:IPSIGN (lab frame -> "
                                                                   "relative to Ip); B_T does not enter"},
               r0_m=r0, coordinate_check=crec, recorded=extra, recorded_missing=missing,
               ec_current_not_taken=(None if "HCD:I_EC" not in extra else
                                     {"I_EC_A": extra["HCD:I_EC"], "nonzero": extra["HCD:I_EC"] != 0.0,
                                      "taken": driven_current == "HCD:J_CD"}),
               n_fast={"rho": rho.copy(), "values": nb.copy(), "units": "m^-3"})
    return sp, rec


def transport_code_fast_ion_density(record, x, *, coordinate, psi_n_table=None, rho_table=None, method="pchip"):
    '''The transport-code run's fast-ion density (``record["n_fast"]`` of :func:`transport_code_sources`) on the
    kinetic inputs' grid ``x``, as ``TokaMaker.sources.fast_ion_density`` places the beam model's: ``coordinate``
    ``"rho_tor_norm"`` (``x`` is rho) or ``"psi_n"`` with the caller's equilibrium tables; in rho by ``method``
    (``"pchip"`` through the run's own points, or ``"linear"``; ``TokaMaker.sources.fit_inputs.RESAMPLE_METHODS``);
    refused outside the stored grid (no extrapolation).  ``(n_fast, source string)``.'''
    from OpenFUSIONToolkit.TokaMaker.sources.conventions import psi_n_to_rho
    from OpenFUSIONToolkit.TokaMaker.sources.fit_inputs import RESAMPLE_METHODS, resample_on_rho
    if method not in RESAMPLE_METHODS:
        raise ValueError(f"method must be one of {RESAMPLE_METHODS}, not {method!r}")
    x = np.asarray(x, float)
    if coordinate == "rho_tor_norm":
        r = x
    elif coordinate == "psi_n":
        if psi_n_table is None or rho_table is None:
            raise ValueError("coordinate='psi_n' needs psi_n_table and rho_table from the caller's equilibrium")
        r = psi_n_to_rho(x, psi_n_table, rho_table)
    else:
        raise ValueError(f"coordinate must be 'rho_tor_norm' or 'psi_n' (got {coordinate!r})")
    grid, vals = np.asarray(record["n_fast"]["rho"], float), np.asarray(record["n_fast"]["values"], float)
    if not np.all(np.isfinite(r)) or r.min() < grid[0] - 1e-12 or r.max() > grid[-1] + 1e-12:
        raise ValueError(f"the grid reaches rho outside the transport-code grid [{grid[0]:g}, {grid[-1]:g}]: not "
                         "extrapolated")
    st = record["time"]["stored_time_s"]
    if method == "linear":
        return (np.interp(np.clip(r, grid[0], grid[-1]), grid, vals),
                f"transport-code run {record['tree']} NBI:ENBEAM at the stored time {st:g} s (linear in rho)")
    return (resample_on_rho(r, grid, vals, "pchip"),
            f"transport-code run {record['tree']} NBI:ENBEAM at the stored time {st:g} s (PCHIP in rho through the "
            "run's points)")


#: The run's own thermal profiles compared by :func:`transport_code_profile_consistency` (name in the record, point,
#: name of the fit's profile in ``kinetic.kinetics.KineticInputs.profiles_at``).
_TC_THERMAL = (("n_e", "EQU:DENS_E", "ne"), ("T_e", "EQU:T_E", "te"), ("T_i", "EQU:T_I", "ti"),
               ("Z_eff", "EQU:Z_EFF", "zeff"))
#: The classical scaling estimate of the record of :func:`transport_code_profile_consistency`.
FAST_ION_PRESSURE_SCALING = (
    "estimate only: p_fast proportional to the classical slowing-down time on electrons, tau_s ~ T_e^1.5 / n_e, at "
    "a fixed fast-ion source; implied relative change = (T_e,fit / T_e,run)^1.5 x (n_e,run / n_e,fit) - 1")
_FAST_ION_SCALING_LIMITS = (
    "ignores the change of the beam deposition with n_e, the critical energy (slowing down on ions), the Coulomb "
    "logarithm, Z_eff, orbit widths and fast-ion losses; local in rho (no transport of fast ions)")


def transport_code_profile_consistency(pulled, tree, t, *, max_offset_s, stored_time_s, rho, p_fast, fit_profiles_at,
                                       dvol_drho_at=None):
    '''How far the fit's own thermal profiles are from the ones a transport-code run computed its fast ions with: a
    RECORD, never a refusal.  It steers nothing; no threshold or warning level is applied.

    The run's ``EQU:DENS_E``, ``EQU:T_E``, ``EQU:T_I`` and ``EQU:Z_EFF`` (:data:`.fetch.TRANSPORT_CODE_THERMAL_POINTS`,
    optional at fetch) at the stored time ``stored_time_s`` [s] of the run's fast ions (the same time rule,
    :func:`transport_code_time`) on its own radial grid ``rho`` (rho_tor_norm, the fast-ion profiles' grid) against
    ``fit_profiles_at(rho)`` (a dict with ``ne`` [m^-3], ``te``, ``ti`` [eV] and ``zeff``, the fit's kinetic inputs
    at those rho).  Per profile: the relative difference (run - fit) / fit at every grid point, its largest magnitude
    and where it is, the value on axis and its average over the grid (weights ``dvol_drho_at(rho)``, the anchor's
    dV/drho, else rho; trapezoid rule).  A profile the file does not hold is ``"not stored"``; one whose units,
    time or grid cannot be read is ``"not compared"`` with the reason.

    With n_e and T_e compared, the classical scaling estimate (:data:`FAST_ION_PRESSURE_SCALING`, labeled an
    estimate, with its limits): the implied relative change of p_fast at every grid point, its value where the run's
    ``p_fast`` peaks, and its average weighted by the run's ``p_fast`` and the same volume weights (the implied
    relative change of the fast-ion stored energy).'''
    rho = np.asarray(rho, float)
    if dvol_drho_at is None:
        w, wrule = rho.copy(), "rho (no volume given)"
    else:
        w, wrule = np.asarray(dvol_drho_at(rho), float), "the anchor's dV/drho"

    def average(f, weights):
        ok = np.isfinite(f) & np.isfinite(weights)
        x, g, v = rho[ok], f[ok] * weights[ok], weights[ok]
        if x.size < 2:
            return None
        den = float(np.sum(0.5 * (v[1:] + v[:-1]) * np.diff(x)))
        return None if den == 0.0 else float(np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(x))) / den

    out = dict(used_for="record only: steers nothing, refuses nothing; no threshold",
               compared="the transport-code run's own thermal profiles against the fit's kinetic inputs on the "
                        "run's rho grid at the run's stored time",
               difference="(run - fit) / fit", stored_time_s=float(stored_time_s),
               grid=dict(n=int(rho.size), coordinate="rho_tor_norm (the run's own grid)"), weights=wrule, profiles={})
    fit, run = None, {}
    for key, p, fk in _TC_THERMAL:
        node = _tc_node(pulled, tree, p)
        if node is None or "error" in node or "data" not in node:
            out["profiles"][key] = {"point": p, "status": "not stored"}
            continue
        try:
            vals, trec = transport_code_values(pulled, tree, t, max_offset_s, points=(p,))
        except ValueError as e:
            out["profiles"][key] = {"point": p, "status": f"not compared: {e}"}
            continue
        v = np.asarray(vals[p], float)
        if abs(trec["stored_time_s"] - stored_time_s) > 1e-9:
            reason = f"stored time {trec['stored_time_s']:g} s, not the fast ions' {stored_time_s:g} s"
        elif "dim1" in node and not np.array_equal(np.asarray(node["dim1"], float), rho):
            reason = "stored on another radial grid than the fast-ion profiles"
        elif v.shape != rho.shape:
            reason = f"{v.size} values on a grid of {rho.size}"
        else:
            reason = None
        if reason is not None:
            out["profiles"][key] = {"point": p, "status": f"not compared: {reason}"}
            continue
        if fit is None:
            fit = {k: np.asarray(a, float) for k, a in fit_profiles_at(rho).items()}
        f = fit[fk]
        with np.errstate(divide="ignore", invalid="ignore"):
            rel = (v - f) / f
        ok = np.isfinite(rel)
        j = int(np.flatnonzero(ok)[np.argmax(np.abs(rel[ok]))]) if ok.any() else None
        run[key] = v
        out["profiles"][key] = dict(
            point=p, status="compared", units=str(node.get("units", "")),
            fit_units={"ne": "m^-3", "te": "eV", "ti": "eV", "zeff": "-"}[fk],
            max_abs_relative_difference=None if j is None else float(abs(rel[j])),
            at_rho=None if j is None else float(rho[j]), relative_difference_there=None if j is None else float(rel[j]),
            relative_difference_on_axis=float(rel[0]), mean_relative_difference=average(rel, w),
            mean_abs_relative_difference=average(np.abs(rel), w), n_points_not_finite=int(np.sum(~ok)),
            run=v.copy(), fit=f.copy(), relative_difference=rel)
    est = dict(label="ESTIMATE", formula=FAST_ION_PRESSURE_SCALING, limits=_FAST_ION_SCALING_LIMITS)
    if "n_e" in run and "T_e" in run:
        with np.errstate(divide="ignore", invalid="ignore"):
            change = (fit["te"] / run["T_e"]) ** 1.5 * (run["n_e"] / fit["ne"]) - 1.0
        pf = np.asarray(p_fast, float)
        k = int(np.argmax(pf))
        est.update(implied_relative_change=change, at_p_fast_peak=dict(rho=float(rho[k]), change=float(change[k])),
                   on_axis=float(change[0]), p_fast_weighted_mean=average(change, w * pf),
                   p_fast_weighted_mean_is="the implied relative change of the fast-ion stored energy")
    else:
        est["not_run"] = "needs the run's n_e and T_e (" + ", ".join(
            f"{k}: {out['profiles'][k]['status']}" for k in ("n_e", "T_e") if k not in run) + ")"
    out["classical_scaling_estimate"] = est
    return out


def transport_code_slice_against_run(pulled, tree, *, stored_time_s, rho, dvol_drho_at=None):
    '''How the stored time a slice uses compares with the rest of the same transport-code run: a RECORD, never a
    refusal.  It steers nothing; no threshold or warning level is applied.

    A run can hold good stored times (in ``GOOD_TIMES``, ``SUCCESS`` 1) whose fast-ion content is far from that of
    its neighbors; nothing in the run marks them.  At every good stored time: the fast-ion energy, 1.5 x the
    integral over the run's radial grid ``rho`` (rho_tor_norm, the fast-ion profiles' grid) of ``EQU:PRESS_BEAM``
    with the weights ``dvol_drho_at(rho)`` (ONE dV/drho, the anchor's at the slice time, for all stored times: a
    relative measure across the run, in J only as far as the volume does not change; with no volume given the
    weights are rho and the number has no unit), the absorbed beam power ``NBI:PNB_ABS`` where stored, and the
    energy per absorbed power [s] where the power is positive.  For each of the three: the value at
    ``stored_time_s`` [s], the median, smallest and largest over the good stored times, the value over the median,
    and the fraction of good stored times with a smaller value.  The series are kept.'''
    rho = np.asarray(rho, float)
    out = dict(used_for="record only: steers nothing, refuses nothing; no threshold",
               compared="the stored time the slice uses against all good stored times of the same run",
               stored_time_s=float(stored_time_s))
    try:
        pb, tp = _tc_series(pulled, tree, "EQU:PRESS_BEAM")
        times, ok = transport_code_good_times(pulled, tree, tp)
    except ValueError as e:
        return dict(out, not_run=str(e))
    node = _tc_node(pulled, tree, "EQU:PRESS_BEAM")
    if pb.ndim != 2 or pb.shape[0] != rho.size:
        return dict(out, not_run=f"EQU:PRESS_BEAM {pb.shape} is not (rho, time) on a grid of {rho.size}")
    if "dim1" in node and not np.array_equal(np.asarray(node["dim1"], float), rho):
        return dict(out, not_run="EQU:PRESS_BEAM is stored on another radial grid than the one given")
    k = np.flatnonzero(ok & (np.abs(times - stored_time_s) <= 1e-9))
    if k.size != 1:
        return dict(out, not_run=f"{stored_time_s:g} s is not one good stored time of the run")
    k = int(k[0])
    if dvol_drho_at is None:
        w, wrule, unit = rho.copy(), "rho (no volume given)", "no unit (rho weights)"
    else:
        w, wrule, unit = np.asarray(dvol_drho_at(rho), float), "the anchor's dV/drho at the slice time", "J"
    g = pb * w[:, None]
    energy = 1.5 * np.sum(0.5 * (g[1:] + g[:-1]) * np.diff(rho)[:, None], axis=0)

    def against(v, use):
        use = use & np.isfinite(v)
        if not use[k]:
            return {"status": "no value at the stored time"}
        a = v[use]
        med = float(np.median(a))
        return dict(status="compared", at_stored_time=float(v[k]), run_median=med, run_min=float(a.min()),
                    run_max=float(a.max()), over_run_median=(None if med == 0.0 else float(v[k]) / med),
                    fraction_of_good_times_below=float(np.mean(a < v[k])), n=int(a.size))
    out.update(n_good=int(ok.sum()), weights=wrule,
               energy_rule="1.5 x the integral of EQU:PRESS_BEAM x weights over rho (trapezoid rule), the same "
                           "weights at every stored time",
               fast_ion_energy=dict(against(energy, ok), units=unit),
               series=dict(time_s=times[ok].copy(), fast_ion_energy=energy[ok].copy()))
    try:
        pabs, tpa = _tc_series(pulled, tree, "NBI:PNB_ABS")
        if pabs.shape != tp.shape or not np.allclose(tpa, tp, rtol=0.0, atol=1e-9):
            raise TransportCodeRefused("NBI:PNB_ABS is on another time grid than EQU:PRESS_BEAM")
    except ValueError as e:
        out["absorbed_power"] = out["energy_per_absorbed_power"] = {"status": f"not compared: {e}"}
        return out
    with np.errstate(divide="ignore", invalid="ignore"):
        per = np.where(pabs > 0.0, energy / pabs, np.nan)
    out["absorbed_power"] = dict(against(pabs, ok), point="NBI:PNB_ABS", units="W")
    out["energy_per_absorbed_power"] = dict(against(per, ok), units="s" if unit == "J" else unit + " / W",
                                            defined_where="NBI:PNB_ABS > 0")
    out["series"].update(absorbed_power_W=pabs[ok].copy(), energy_per_absorbed_power=per[ok].copy())
    return out
