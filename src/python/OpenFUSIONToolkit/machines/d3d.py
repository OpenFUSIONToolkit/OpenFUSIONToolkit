#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Device layer of kinetic equilibrium reconstruction for DIII-D

What is specific to the device, kept out of the solver and the kinetic helper packages:

* **device description** -- F-coil and E-coil names and :func:`device_from_mhdin`, which reads the sensor and coil
  tables of the user's EFIT ``mhdin.dat`` with the solver's reader
  (:func:`OpenFUSIONToolkit.TokaMaker.util.read_mhdin`);
* **file adapters** -- an EFIT k-file (:func:`kfile_tables`) or an EFIT run's stored measurement arrays at one time
  (:func:`efit_array_tables`) to per-channel tables of value, uncertainty, weight and validity
  (:class:`SliceTables`); the tables to the kinetic fit's measurement set (:func:`to_measurement_set`, a
  ``kinetic.interfaces.MeasurementSet``) or to the solver's reconstruction constraints (:func:`to_constraints`);
  a stored transport-code run to the driven-current and fast-ion pressure profiles of the current model
  (:func:`transport_code_sources`);
* **fetch and cache** -- :func:`compose_fetch` writes down the commands that pull a node list for one discharge on a
  login host the user names, through the user's own ssh configuration, and :func:`run_fetch` runs them only with a
  function the caller passes in (:func:`run_command` is one).  :class:`FetchCache` keeps the pulled files by discharge
  and node list.

Names.  Host names, user names, paths, discharge numbers and tree names are always arguments: none is written here.
The coil and beam names and the EFIT measurement node names are those of the public data-mapping package OMAS
(``gafusion/omas``, ``omas/machine_mappings``: ``d3d.py``, ``_efit.json``).

Fetch: what it does to the network.  By default every remote command is an ordinary ``ssh`` call with the user's
ssh configuration, so it MAY open a new connection and authenticate (keys or agent; ``BatchMode=yes`` forbids
password prompts, not authentication).  With ``require_existing_connection=True`` every remote command is preceded
by ``ssh -O check`` on the user's control socket and carries ``ControlMaster=no`` with ``ProxyCommand=false``:
when the socket is gone, ssh runs ``false`` instead of connecting and the step fails locally (OpenSSH
``ssh_config(5)``: a client with ``ControlMaster=no`` falls back to connecting normally, and the connection is
made through ``ProxyCommand``).  Commands are argument vectors; the one remote command string is built from
``shlex.quote``-d words and needs a POSIX shell on the login host.  A fetch stops at the first failed step and
never retries.  The only remote file written is the pulled file, inside the user-named scratch directory, and it
is removed after it is copied back.

Sign conventions assumed here (each is stated where it is used):

* flux loops: k-file ``COILS``, ``SIREF`` and stored ``SILOPT``/``PSIREF`` are [Wb/rad] in EFIT's sign, which OMAS
  reads as COCOS 7 (``d3d.py``, the magnetics mapping); the IMAS (COCOS 11) loop flux is ``-2 pi`` times it
  (``flux_scale``, default ``-2 pi``), the sign of the kinetic fit's ``flux_loop`` group;
* poloidal-field probes: EFIT ``AMP2`` [deg] counter-clockwise from +R in the (R, Z) plane, measured field
  ``B_R cos AMP2 + B_Z sin AMP2`` (EFIT input documentation, ``in3``); the probe direction is
  ``(cos AMP2, sin AMP2)`` (IMAS ``poloidal_angle = -AMP2``);
* plasma current ``PLASMA``, coil currents ``BRSP``/``ECURRT`` and diamagnetic flux ``DFLUX`` keep the signs of the
  file (physical, in the right-handed (R, phi, Z) frame);
* MSE: EFIT's coefficients ``AA1GAM`` .. ``AA7GAM`` are passed unchanged in the IMAS order; EFIT evaluates them with
  the signed fields (``B_phi = F/R`` with the sign of F), so no orientation is folded in here; whether a delivered
  set of coefficients already absorbs a field direction is the provider's convention and is not checked here;
* beams: only beam names (fetch node lists); no beam geometry or direction is assumed here.

Current and field directions: the tables keep the file's signs.  :func:`discharge_orientation` reads the
discharge's directions from the sign of the plasma current and of ``F0 = BTOR x RCENTR`` (the k-file's vacuum field
at its reference radius, or a caller's value) with the kinetic fit's own ``kinetic.orientation`` module;
:func:`to_measurement_set` declares them (``meta["discharge_orientation"]``, signed ``meta["F0"]``) so the fit
checks its ``F0`` against them, and :func:`to_constraints` maps the constraints into the solver's positive-current
frame with the same module.
'''
import hashlib
import json
import os
import posixpath
import re
import shlex
import shutil
import subprocess
from dataclasses import dataclass, field
from typing import Dict, List, Optional

import numpy as np

__all__ = [
    "F_COILS", "E_COILS", "Device", "device_from_mhdin", "EFIT_DEFAULTS", "ChannelTable", "SliceTables",
    "flux_gauge", "kersil_loop_sigma", "kfile_tables", "efit_array_tables", "to_measurement_set",
    "to_constraints", "discharge_orientation", "EFIT_MEASUREMENT_NODES", "PROFILE_FIT_NODES", "BEAM_NAMES", "TRANSPORT_CODE_POINTS",
    "node_spec", "FetchPlan", "FetchError", "compose_fetch", "run_fetch", "run_command", "load_pull", "FetchCache",
    "transport_code_coverage", "transport_code_values", "transport_code_sources",
]

TWO_PI = 2.0 * np.pi

# =====================================================================================================
# Device description
# =====================================================================================================
#: F-coil names in the order of the EFIT coil tables (``BRSP``); OMAS ``d3d.py``, ``pf_active_hardware``.
F_COILS = ("F1A", "F2A", "F3A", "F4A", "F5A", "F6A", "F7A", "F8A", "F9A",
           "F1B", "F2B", "F3B", "F4B", "F5B", "F6B", "F7B", "F8B", "F9B")
#: E-coil group names in the order of ``ECURRT`` (group number ``ECID`` = position + 1); OMAS ``d3d.py``.
E_COILS = ("ECOILA", "ECOILB", "E567UP", "E567DN", "E89DN", "E89UP")


@dataclass
class Device:
    '''Sensor and coil tables of one EFIT machine description, in the order of the EFIT green tables.

    ``flux_loops``: ``labels``, ``r``, ``z`` [m]; ``probes``: ``labels``, ``r``, ``z`` [m], ``angle_deg`` (EFIT
    ``AMP2``), ``length`` [m] (EFIT ``SMP2``, signed); ``f_coils``: ``labels``, ``r``, ``z``, ``w``, ``h`` [m],
    ``turns`` (``TURNFC``); ``e_coils``: ``labels`` (one per ``ECURRT`` entry).  ``probe_n_avg``: EFIT's probe
    averaging count ``NSMP2`` when the file states it, else None.  ``source``: file name and SHA-256.
    '''
    flux_loops: Dict[str, list]
    probes: Dict[str, list]
    f_coils: Dict[str, list]
    e_coils: Dict[str, list]
    probe_n_avg: Optional[int] = None
    source: Dict[str, str] = field(default_factory=dict)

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

    That reader merges all groups (a name set in an earlier group keeps that value), returns a subscripted
    assignment ``A(3) = ...`` under the literal key ``A(3)``, gives NaN for a null value and the text for
    logicals.  A subscripted assignment, or two spellings of one name, is refused here.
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


# =====================================================================================================
# EFIT's defaults (public EFIT source)
# =====================================================================================================
#: EFIT's own values of the flux-loop uncertainty inputs for k-files that do not carry them, from the public EFIT
#: source (``gafusion/efit_old_incomplete``, the public copy of EFIT-AI): ``ERRSIL = 0.03`` and ``NSLREF = 1``
#: (``efit/set_defaults.f90``), ``SICONT = tmu drslop / aaslop = 2e-7 x 0.003 / 0.6`` (``efit/data_input.F90``,
#: computed before ``&IN1`` is read), ``ERSIL8 = 1e-3`` [Wb/rad] (a fixed parameter there).  Pass as
#: ``efit_constants=``; nothing here applies them unasked.
EFIT_DEFAULTS = {"ERRSIL": 0.03, "SICONT": 2.0e-7 * 0.003 / 0.6, "ERSIL8": 1.0e-3, "NSLREF": 1}


# =====================================================================================================
# k-file -> channel tables
# =====================================================================================================
@dataclass
class ChannelTable:
    '''One measurement group: per-channel value, 1-sigma uncertainty, EFIT fit weight and validity.

    ``geometry`` holds positions and MSE coefficients; ``meta`` the rule used and its inputs.  The fit weight
    multiplies the normalized residual (EFIT's ``FWT*``).
    '''
    group: str
    labels: List[str]
    measured: np.ndarray
    sigma: np.ndarray
    weight: np.ndarray
    valid: np.ndarray
    geometry: Dict[str, object] = field(default_factory=dict)
    meta: Dict[str, object] = field(default_factory=dict)


@dataclass
class SliceTables:
    '''The groups of one time slice: ``time`` [s], full averaging window ``time_window`` [s]'''
    time: float
    time_window: float
    tables: Dict[str, ChannelTable]
    meta: Dict[str, object] = field(default_factory=dict)


ALL_GROUPS = ("flux_loop", "bpol_probe", "ip", "diamagnetic_flux", "pf_current", "mse")
#: Uncertainty models of :func:`kfile_tables`; ``"default"`` selects one.
KFILE_SIGMA_MODELS = ("default", "efit_stored", "efit_kersil", "efit_vbit")
#: Readings of the reference flux in the ``efit_kersil`` flux-loop rule.
KERSIL_REFERENCE_READINGS = ("source", "siref")
#: A stored uncertainty that does not exceed this (file units) is taken as no uncertainty: the channel is invalid.
#: The same number EFIT's data input uses (``efit/data_input.F90``): a channel whose uncertainty does not exceed
#: ``1.0e-10`` gets zero weight there.  Here it separates a zero (or round-off) stored uncertainty from a real one.
EFIT_SIGMA_FLOOR = 1.0e-10
#: Names of the EFIT constants of the KERSIL flux-loop rule.
KERSIL_CONSTANTS = ("ERRSIL", "SICONT", "ERSIL8")
#: Treatments of coils EFIT gave fit weight 0 (:func:`kfile_tables`, :func:`efit_array_tables`).
UNFITTED_COIL_RULES = ("score", "drop")


def flux_gauge(in1, coils, ref_index, flux_scale, stated=None):
    '''Storage form of the loop fluxes (``"relative"``, ``"absolute"`` or ``"undetermined"``) and its gauge.

    The first rule that applies: ``FITSIREF = T`` (relative to a reference flux that EFIT FITS; the stored
    ``SIREF`` is that fit's value); ``SIREF = 0`` or absent (both forms give the same flux: absolute, offset 0);
    the reference loop's entry exactly 0 with ``SIREF != 0`` (relative: EFIT stores ``COILS_m = psi_m - psi_ref``
    with ``SIREF = psi_ref``, the reference loop's entry set to 0); then ``stated`` (``"relative"`` or
    ``"absolute"``, the caller's statement).  The absolute flux in the group's units is ``measured +
    absolute_offset``: ``absolute_offset = flux_scale * SIREF`` for the relative form, ``0`` for the absolute form,
    None when undetermined.
    '''
    siref = _scalar(in1, "SIREF")
    s = 0.0 if siref is None else float(siref)
    fitsiref = _flag_bool(in1, "FITSIREF")
    r = None if ref_index is None else float(coils[ref_index])
    if stated not in (None, "relative", "absolute"):
        raise ValueError("flux_storage must be 'relative', 'absolute' or None")
    form, rule, conv = "undetermined", None, None
    if fitsiref:
        form, rule, conv = "relative", "fitsiref", "fitted"
        ev = "FITSIREF = T: loops relative to a reference flux that EFIT fits (SIREF is that fit's value)"
    elif s == 0.0:
        form, rule = "absolute", "siref_zero"
        ev = "SIREF = 0" + (" (absent, taken as 0)" if siref is None else "") + ": both forms give the same flux"
    elif r is not None and r == 0.0:
        form, rule, conv = "relative", "reference_entry_zero", "measured"
        ev = "SIREF != 0 and the reference loop's entry exactly 0: relative to the measured reference flux SIREF"
    else:
        ev = ("SIREF != 0, FITSIREF not true, reference loop entry nonzero" if r is not None else
              "SIREF != 0, FITSIREF not true, no reference loop known") + ": one slice cannot decide"
        if stated is not None:
            form, rule, conv = stated, "caller", ("measured" if stated == "relative" else None)
            ev += f"; stated by the caller: {stated}"
    offset = {"relative": float(flux_scale) * s, "absolute": 0.0}.get(form)
    return {"siref": s, "siref_source": "k-file SIREF" if siref is not None else "absent (taken as 0)",
            "coils_form": form, "coils_form_rule": rule, "coils_form_evidence": ev, "FITSIREF": fitsiref,
            "reference_convention": conv, "absolute_offset": offset}


def kersil_loop_sigma(in1, coils, psibit, r_loop, plasma, vbit, consts, reading, iref, form):
    '''EFIT's flux-loop uncertainty under ``KERSIL`` 2 or 3, in file units (Wb/rad), and a record::

        sigma_m   = max(ERRSIL |psi_m - psi_ref|, SICONT R_m |Ip|, VBIT PSIBIT_m)
        sigma_ref = max(ERRSIL |psi_ref|, SICONT R_ref |Ip|, VBIT PSIBIT_ref)    (KERSIL = 3)
        sigma_ref = ERSIL8                                                        (KERSIL = 2)

    (public EFIT source, ``efit/data_input.F90``); any other ``KERSIL`` is refused.  ``iref``: index of the
    reference loop (``|NSLREF| - 1``).  ``reading`` names what ``psi`` is:

    * ``"source"`` -- EFIT's code: ``psi = COILS``, plus ``SIREF`` on every loop when ``FITSIREF`` is false and
      (``IECURR > 0`` or ``NSLREF < 0``); ``psi_ref = psi[iref]``;
    * ``"siref"`` -- the storage form ``form`` of :func:`flux_gauge`: relative (or undetermined with ``SIREF !=
      0``, recorded as an assumption): ``psi_m - psi_ref = COILS_m``, ``psi_ref = SIREF``; absolute:
      ``psi = COILS``, ``psi_ref = COILS[iref]``.  It differs from ``"source"`` only in the reference loop's
      ``sigma`` when EFIT does not add ``SIREF``.
    '''
    kersil = _scalar(in1, "KERSIL")
    if kersil is None:
        raise ValueError("efit_kersil needs KERSIL in the k-file")
    if kersil not in (2.0, 3.0):
        raise ValueError(f"KERSIL = {kersil:g}: only the rules of KERSIL 2 and 3 are implemented; choose another "
                         "uncertainty model explicitly")
    for k in ("ERRSIL", "SICONT") + (("ERSIL8",) if kersil == 2.0 else ()):
        if k not in consts:
            raise ValueError(f"efit_kersil with KERSIL = {kersil:g} needs {k}: not in the k-file nor efit_constants")
    n = coils.size
    fitsiref, iecurr, siref = _flag_bool(in1, "FITSIREF"), _scalar(in1, "IECURR"), _scalar(in1, "SIREF")
    nsl = _scalar(in1, "NSLREF")
    ip, bit = abs(float(plasma)), vbit * np.abs(psibit)
    r_loop = np.asarray(r_loop, dtype=float)[:n]
    assumed = None
    if reading == "source":
        if fitsiref is None or iecurr is None:
            raise ValueError("the 'source' reading needs FITSIREF and IECURR in the k-file")
        add = (not fitsiref) and (iecurr > 0 or (nsl is not None and nsl < 0))
        psi = coils + ((siref or 0.0) if add else 0.0)
        rel, ref_mag = np.abs(psi - psi[iref]), abs(psi[iref])
    elif reading == "siref":
        s = siref or 0.0
        if form == "relative" or (form == "undetermined" and s != 0.0):
            if form == "undetermined":
                assumed = "storage form undetermined: COILS read as relative to SIREF"
            rel, ref_mag = np.abs(coils), abs(s)
        else:
            rel, ref_mag = np.abs(coils - coils[iref]), abs(coils[iref])
    else:
        raise ValueError(f"kersil reading must be one of {KERSIL_REFERENCE_READINGS}")
    sig = np.maximum.reduce([consts["ERRSIL"] * rel, consts["SICONT"] * r_loop * ip, bit])
    if kersil == 3.0:
        sig[iref] = max(consts["ERRSIL"] * ref_mag, consts["SICONT"] * r_loop[iref] * ip, bit[iref])
    else:
        sig[iref] = consts["ERSIL8"]
    rec = {"KERSIL": kersil, "reading": reading, "FITSIREF": fitsiref, "IECURR": iecurr, "SIREF": siref,
           "reference_index": int(iref), "assumption": assumed,
           "constants": {k: v for k, v in consts.items() if k != "_source"}, "constants_source": consts.get("_source")}
    return sig, rec


def _efit_constants(in1, given):
    out, src = {}, {}
    for k in KERSIL_CONSTANTS:
        v = _scalar(in1, k)
        if v is not None:
            out[k], src[k] = v, "k-file"
        elif given and k in given:
            out[k], src[k] = float(given[k]), "caller (efit_constants)"
    out["_source"] = src
    return out


def _stored(stored, group, n):
    if group not in stored:
        raise ValueError(f"sigma_model 'efit_stored': stored_sigma has no entry for group '{group}'")
    a = np.asarray(stored[group], dtype=float).ravel()
    if n is not None and a.size != n:
        raise ValueError(f"stored_sigma['{group}'] has {a.size} entries for {n} channels")
    return a


def _coil_validity(fwt, good, unfitted_coils):
    unfitted = fwt <= 0
    if unfitted_coils == "score":
        return good, np.where(unfitted, 1.0, fwt)
    return good & ~unfitted, fwt


def kfile_tables(kfile, device, groups=None, *, er_corrected=None, flux_scale=-TWO_PI, flux_reference=None,
                 flux_storage=None, sigma_model="default", unfitted_coils="score", serror=None, time=None,
                 time_window=None, allow_missing_bits=False, efit_constants=None, kersil_reference=None,
                 nslref=None, stored_sigma=None, vbit=None, allow_calibration_sigma_option=False):
    '''Channel tables of one EFIT k-file (all namelist groups read as one by the repository's reader).

    @param kfile Path, or a ``{NAME: value}`` dict as the reader returns it
    @param device :class:`Device` whose channels are in the file's order
    @param groups Groups to build (default: those present; a requested group absent from the file raises)
    @param er_corrected Whether ``TGAMMA`` is E_r-corrected (stated; required when the MSE group is built)
    @param flux_scale Multiplies ``COILS``, ``PSIBIT`` and ``SIREF`` (default ``-2 pi``: IMAS flux-loop sign)
    @param flux_reference Label of the reference loop; must agree with ``|NSLREF|`` when both are known
    @param flux_storage ``"relative"`` / ``"absolute"``: the caller's statement for a slice one file cannot decide
    @param sigma_model ``"default"`` (EFIT's stored sigma when ``stored_sigma`` is given, else ``"efit_kersil"`` with
    the ``"source"`` reading, which is what EFIT's code does), ``"efit_stored"``, ``"efit_kersil"``
    (``kersil_reference`` required) or ``"efit_vbit"``
    (``max(SERROR |x|, VBIT bit)``; reference loop ``VBIT bit``; ``SERROR |PLASMA|`` for Ip)
    @param unfitted_coils Coils with EFIT fit weight 0: ``"score"`` (valid, weight 1, role ``"free"``: scored, not
    fitted, by the kinetic fit; not emitted as active constraints by :func:`to_constraints`) or ``"drop"`` (invalid)
    @param serror, time, vbit Used only when the file lacks ``SERROR``, ``ITIME`` [s], ``VBIT`` (else refused)
    @param time_window Full averaging window [s] (default ``2 IAVEM`` [ms] x 1e-3)
    @param allow_missing_bits Take a wholly absent digitizer-bit array as 0 (recorded) instead of refusing
    @param efit_constants ``ERRSIL``, ``SICONT``, ``ERSIL8`` (and ``NSLREF``) for files without them, e.g.
    :data:`EFIT_DEFAULTS` (opt-in: EFIT's defaults are used only when passed here)
    @param kersil_reference ``"siref"`` or ``"source"`` (:func:`kersil_loop_sigma`)
    @param nslref Reference-loop number (1-based) when the file has no ``NSLREF`` (else ``efit_constants``)
    @param stored_sigma EFIT's own sigma per group in EFIT units (``efit_stored``)
    @param allow_calibration_sigma_option Accept a file with ``IMAGSIGMA > 0`` under a rule-based model
    @result :class:`SliceTables`

    Coil currents are per turn [A]: ``BRSP / TURNFC`` (EFIT input documentation, ``in1``: ``BRSP`` is in ampere-turns
    with ``TURNFC`` only) and ``ECURRT`` as written (amperes, per turn of the group).  Array lengths: an array with
    fewer entries than the description's channels is refused; entries beyond them must be zero or null.
    '''
    if sigma_model not in KFILE_SIGMA_MODELS:
        raise ValueError(f"sigma_model must be one of {KFILE_SIGMA_MODELS}, got {sigma_model!r}")
    if unfitted_coils not in UNFITTED_COIL_RULES:
        raise ValueError(f"unfitted_coils must be one of {UNFITTED_COIL_RULES}")
    requested_model = sigma_model
    if sigma_model == "default":
        if stored_sigma is not None:
            sigma_model, selection = "efit_stored", "default: EFIT's stored sigma supplied"
        else:
            if kersil_reference not in (None, "source"):
                raise ValueError("the default model uses the 'source' reading; name sigma_model='efit_kersil'")
            sigma_model, kersil_reference = "efit_kersil", "source"
            selection = "default: no stored sigma; EFIT's KERSIL flux-loop rule (reading 'source') and EFIT's rule"
    else:
        selection = "named by the caller"
    if sigma_model == "efit_kersil" and kersil_reference not in KERSIL_REFERENCE_READINGS:
        raise ValueError(f"sigma_model 'efit_kersil' needs kersil_reference in {KERSIL_REFERENCE_READINGS}")
    if sigma_model == "efit_stored" and not isinstance(stored_sigma, dict):
        raise ValueError("sigma_model 'efit_stored' needs stored_sigma={group: EFIT sigma array}")
    nl = _read_namelist(kfile) if isinstance(kfile, (str, os.PathLike)) else \
        {str(k).upper(): v for k, v in dict(kfile).items()}
    imag = _scalar(nl, "IMAGSIGMA")
    if imag is not None and imag > 0 and sigma_model != "efit_stored" and not allow_calibration_sigma_option:
        raise ValueError(f"the k-file turns on EFIT's calibration-error uncertainty model (IMAGSIGMA = {imag:g}): no "
                         "rule-based model reproduces it; use EFIT's stored sigma or allow_calibration_sigma_option")
    serror_file = _scalar(nl, "SERROR")
    if serror_file is not None:
        if serror is not None:
            raise ValueError("serror given by the caller but the k-file sets SERROR: remove one")
        serror, serror_src = serror_file, "k-file"
    else:
        serror_src = "caller" if serror is not None else None
    vbit_file = _scalar(nl, "VBIT")
    if vbit_file is not None:
        if vbit is not None:
            raise ValueError("vbit given by the caller but the k-file sets VBIT: remove one")
        vbit, vbit_src = vbit_file, "k-file"
    else:
        vbit_src = "caller" if vbit is not None else None
    itime, iavem = _scalar(nl, "ITIME"), _scalar(nl, "IAVEM")
    if itime is not None:
        if time is not None:
            raise ValueError("time given by the caller but the k-file sets ITIME: remove one")
        t_mid = itime * 1e-3
    elif time is not None:
        t_mid = float(time)
    else:
        raise ValueError("ITIME is absent from the k-file: state the slice time with time=... [s]")
    if time_window is None:
        if iavem is None:
            raise ValueError("IAVEM is absent from the k-file: state time_window=... [s] (full width)")
        time_window = 2.0 * iavem * 1e-3
    model_id = f"efit_kersil:{kersil_reference}" if sigma_model == "efit_kersil" else sigma_model
    out = SliceTables(time=t_mid, time_window=float(time_window), tables={},
                      meta={"source": "efit_kfile", "SERROR": serror, "SERROR_source": serror_src, "VBIT": vbit,
                            "VBIT_source": vbit_src, "sigma_model": sigma_model, "sigma_model_id": model_id,
                            "sigma_model_requested": requested_model, "sigma_model_selection": selection,
                            "IMAGSIGMA": imag, "device_source": dict(device.source)})
    btor, rcentr = _scalar(nl, "BTOR"), _scalar(nl, "RCENTR")
    out.meta.update(BTOR=btor, RCENTR=rcentr,
                    F0=(float(btor) * float(rcentr) if btor is not None and rcentr is not None else None))
    if isinstance(kfile, (str, os.PathLike)):
        out.meta["file"] = os.path.basename(str(kfile))
    requested = groups is not None
    groups = list(groups) if requested else list(ALL_GROUPS)
    unknown = [g for g in groups if g not in ALL_GROUPS]
    if unknown:
        raise ValueError(f"unknown groups {unknown}; known: {ALL_GROUPS}")

    def need(name, present):
        if not present and requested:
            raise ValueError(f"group '{name}' requested but absent from the k-file")
        return present

    def arrays(name, vkey, fkey, bkey, n, bit_needed=True):
        if serror is None:
            raise ValueError(f"group '{name}': SERROR is absent from the k-file; state it with serror=...")
        if vbit is None and sigma_model in ("efit_vbit", "efit_kersil"):
            raise ValueError(f"group '{name}': VBIT is absent from the k-file; state it with vbit=...")
        value = _num(nl, vkey, n)
        if np.count_nonzero(np.isfinite(value)) < n:
            raise ValueError(f"group '{name}': {vkey} has null or non-finite entries")
        if fkey not in nl:
            raise ValueError(f"group '{name}': {vkey} present but {fkey} (fit weights) absent")
        fwt = _num(nl, fkey, n)
        if np.any(~np.isfinite(fwt)):
            raise ValueError(f"group '{name}': {fkey} has null or non-finite entries")
        if bkey in nl:
            bit, bsrc = _num(nl, bkey, n), f"k-file {bkey}"
            if np.any(~np.isfinite(bit)):
                raise ValueError(f"group '{name}': {bkey} has null or non-finite entries")
        elif not bit_needed:
            bit, bsrc = np.zeros(n), f"{bkey} absent (not used by this rule)"
        elif allow_missing_bits:
            bit, bsrc = np.zeros(n), f"{bkey} absent: floor taken as 0 (allow_missing_bits=True)"
        else:
            raise ValueError(f"group '{name}': digitizer-bit array {bkey} absent; pass allow_missing_bits=True to "
                             "accept a zero floor explicitly")
        return value, fwt, bit, bsrc

    def table(name, value, fwt, bit, labels, geometry, scale=1.0, extra=None, rule="bit", floor_only=None,
              coil_rule=None, sigma_override=None, override_text=None):
        value, bit = value * scale, bit * np.abs(scale)
        if sigma_override is not None:
            sigma = np.asarray(sigma_override, dtype=float) * np.abs(scale)
            sigma = np.where(sigma > EFIT_SIGMA_FLOOR * np.abs(scale), sigma, np.nan)
            text = override_text
        elif rule == "relative" and sigma_model == "efit_vbit":
            sigma, text = serror * np.abs(value), "SERROR |x|"
        else:
            sigma, text = np.maximum(serror * np.abs(value), vbit * bit), "max(SERROR |x|, VBIT bit)"
            if floor_only is not None and np.any(floor_only):
                sigma = np.where(floor_only, vbit * bit, sigma)
                text += "; reference loop: VBIT bit"
        good = np.isfinite(value) & np.isfinite(sigma) & (sigma > 0)
        meta = {"sigma_model_id": model_id, "sigma_rule": text}
        if coil_rule is not None:
            valid, weight = _coil_validity(fwt, good, coil_rule)
            meta["efit_fit_weight"] = fwt.copy()
            meta["not_fitted_by_efit"] = [labels[i] for i in np.nonzero(fwt <= 0)[0]]
            meta["unfitted_coils"] = coil_rule
        else:
            valid, weight = good & (fwt > 0), fwt
        meta.update(extra or {})
        return ChannelTable(group=name, labels=list(labels), measured=value, sigma=sigma, weight=weight,
                            valid=valid, geometry=geometry, meta=meta)

    if "flux_loop" in groups and need("flux_loop", "COILS" in nl):
        labels = device.labels("flux_loop")
        n = len(labels)
        if flux_reference is not None and flux_reference not in labels:
            raise ValueError(f"flux_reference {flux_reference!r} is not a flux-loop label")
        nsl = _scalar(nl, "NSLREF")
        nsl_src = "k-file"
        if nsl is None and nslref is not None:
            nsl, nsl_src = float(nslref), "caller (nslref)"
        elif nsl is None and efit_constants is not None and "NSLREF" in efit_constants:
            nsl, nsl_src = float(efit_constants["NSLREF"]), "caller (efit_constants)"
        iref = None
        if nsl is not None:
            iref = int(abs(nsl)) - 1
            if not 0 <= iref < n:
                raise ValueError(f"reference loop |NSLREF| = {abs(nsl):g} outside the {n} loops")
            if flux_reference is not None and labels[iref] != flux_reference:
                raise ValueError(f"flux_reference {flux_reference!r} disagrees with NSLREF = {nsl:g} "
                                 f"({labels[iref]!r}, {nsl_src}): name one reference loop")
        elif flux_reference is not None:
            iref = labels.index(flux_reference)
        coils, fwt_l, bit_l, bsrc = arrays("flux_loop", "COILS", "FWTSI", "PSIBIT", n)
        gauge = flux_gauge(nl, coils, iref, flux_scale, stated=flux_storage)
        if flux_reference is not None and gauge["coils_form"] != "relative":
            raise ValueError(f"flux_reference {flux_reference!r} given, but this slice's loop fluxes are not in "
                             f"relative form ({gauge['coils_form']}: {gauge['coils_form_evidence']})")
        ref_label = labels[iref] if iref is not None else None
        extra = dict(gauge, flux_scale=flux_scale, bit_source=bsrc, NSLREF=nsl, NSLREF_source=nsl_src if nsl
                     is not None else None, flux_reference=(ref_label if gauge["reference_convention"] == "measured"
                                                             else None))
        ref = np.zeros(n, dtype=bool)
        if sigma_model == "efit_vbit" and ref_label is not None and gauge["coils_form"] == "relative":
            ref[iref] = True
        override, otext = None, None
        if sigma_model == "efit_kersil":
            plasma = _scalar(nl, "PLASMA")
            if plasma is None:
                raise ValueError("efit_kersil flux-loop sigma needs PLASMA (Ip)")
            if iref is None:
                raise ValueError("efit_kersil: NSLREF is absent from the k-file: state the reference loop with "
                                 "nslref=... or efit_constants['NSLREF']")
            override, krec = kersil_loop_sigma(nl, coils, bit_l, device.flux_loops["r"], plasma, vbit,
                                               _efit_constants(nl, efit_constants), kersil_reference, iref,
                                               gauge["coils_form"])
            otext = f"EFIT KERSIL = {krec['KERSIL']:g} rule, reading '{kersil_reference}'"
            extra["kersil"] = krec
        elif sigma_model == "efit_stored":
            override, otext = _stored(stored_sigma, "flux_loop", n), "EFIT's stored sigma x |flux_scale|"
        out.tables["flux_loop"] = table(
            "flux_loop", coils, fwt_l, bit_l, labels,
            {"r": list(device.flux_loops["r"]), "z": list(device.flux_loops["z"])}, scale=flux_scale,
            floor_only=ref, sigma_override=override, override_text=otext, extra=extra)
    if "bpol_probe" in groups and need("bpol_probe", "EXPMP2" in nl):
        labels = device.labels("bpol_probe")
        n = len(labels)
        v, w, b, bsrc = arrays("bpol_probe", "EXPMP2", "FWTMP2", "BITMPI", n)
        geo = {k: list(device.probes[k]) for k in ("r", "z", "angle_deg", "length")}
        out.tables["bpol_probe"] = table(
            "bpol_probe", v, w, b, labels, geo, extra={"bit_source": bsrc, "probe_n_avg": device.probe_n_avg},
            sigma_override=_stored(stored_sigma, "bpol_probe", n) if sigma_model == "efit_stored" else None,
            override_text="EFIT's stored sigma")
    if "ip" in groups and need("ip", "PLASMA" in nl):
        v, w, b, bsrc = arrays("ip", "PLASMA", "FWTCUR", "BITIP", 1, bit_needed=sigma_model != "efit_vbit")
        out.tables["ip"] = table(
            "ip", v, w, b, ["ip"], {}, rule="relative", extra={"bit_source": bsrc},
            sigma_override=_stored(stored_sigma, "ip", 1) if sigma_model == "efit_stored" else None,
            override_text="EFIT's stored sigma")
    if "pf_current" in groups and need("pf_current", "BRSP" in nl or "ECURRT" in nl):
        out.tables["pf_current"] = _coil_table(nl, device, table, arrays, unfitted_coils,
                                               stored_sigma if sigma_model == "efit_stored" else None)
    if "diamagnetic_flux" in groups and need("diamagnetic_flux", "DFLUX" in nl):
        v = _num(nl, "DFLUX", 1) * 1e-3
        if "FWTDLC" not in nl:
            raise ValueError("group 'diamagnetic_flux': DFLUX present but FWTDLC absent")
        w = _num(nl, "FWTDLC", 1)
        if sigma_model == "efit_stored":
            s, text = _stored(stored_sigma, "diamagnetic_flux", 1), "EFIT's stored sigma [Wb]"
        else:
            if "SIGDLC" not in nl:
                raise ValueError("group 'diamagnetic_flux': DFLUX present but SIGDLC absent")
            s, text = _num(nl, "SIGDLC", 1) * 1e-3, "SIGDLC x 1e-3"
        out.tables["diamagnetic_flux"] = ChannelTable(
            group="diamagnetic_flux", labels=["diamagnetic_flux"], measured=v, sigma=s, weight=w,
            valid=(w > 0) & np.isfinite(s) & (s > 0) & np.isfinite(v),
            meta={"sigma_rule": text, "units": "Wb (file mV s x 1e-3)", "sigma_model_id": model_id})
    if "mse" in groups and need("mse", "TGAMMA" in nl):
        out.tables["mse"] = _mse_table(nl, er_corrected,
                                       stored_sigma.get("mse") if sigma_model == "efit_stored" else None,
                                       sigma_model == "efit_stored", model_id)
    return out


def _coil_table(nl, device, table, arrays, unfitted_coils, stored):
    parts = [p for p in (("BRSP", "FWTFC", "BITFC"), ("ECURRT", "FWTEC", "BITEC")) if p[0] in nl]
    names = {"BRSP": list(device.f_coils["labels"]), "ECURRT": list(device.e_coils["labels"])}
    labels, val, fwt, bit, scale, src = [], [], [], [], [], []
    for k, fk, bk in parts:
        n = len(names[k])
        v, w, b, s = arrays("pf_current", k, fk, bk, n)
        labels += names[k]
        val.append(v)
        fwt.append(w)
        bit.append(b)
        src.append(s)
        scale.append(1.0 / np.asarray(device.f_coils["turns"], float) if k == "BRSP" else np.ones(n))
    val, fwt, bit, scale = (np.concatenate(x) for x in (val, fwt, bit, scale))
    iecurr = _scalar(nl, "IECURR")
    roles = {}
    for k, _, _ in parts:
        for lab in names[k]:
            w = float(fwt[labels.index(lab)])
            if k == "BRSP" or iecurr == 2.0:
                roles[lab] = "fitted" if w > 0 else "free"
            else:
                roles[lab] = "held" if iecurr == 1.0 else "undetermined"
    extra = {"coil_roles": roles, "IECURR": iecurr, "bit_source": "; ".join(src), "units": "A per turn",
             "current_convention": {"BRSP": "k-file ampere-turns / TURNFC", "ECURRT": "as written (A)"},
             "coil_arrays": {k: names[k] for k, _, _ in parts}}
    sig = None if stored is None else _stored(stored, "pf_current", len(labels))
    return table("pf_current", val, fwt, bit, labels, {"coil_names": list(labels)}, scale=scale, extra=extra,
                 coil_rule=unfitted_coils, sigma_override=sig, override_text="EFIT's stored sigma")


def _mse_table(nl, er_corrected, stored, use_stored, model_id):
    sig_key = "SGAMMA" if "SGAMMA" in nl else "SIGGAM"
    core = ["TGAMMA", sig_key, "FWTGAM", "RRRGAM", "ZZZGAM", "AA1GAM", "AA2GAM", "AA3GAM", "AA4GAM"]
    missing = [k for k in core if k not in nl]
    if missing:
        raise ValueError(f"k-file MSE block lacks {missing}")
    if er_corrected is None or not isinstance(er_corrected, (bool, np.bool_)):
        raise ValueError("MSE in the k-file: state er_corrected=True or False (whether TGAMMA is E_r-corrected); "
                         "leave 'mse' out of groups to build the slice without MSE")
    n = _num(nl, "TGAMMA").size
    tg = _num(nl, "TGAMMA", n)
    sg = _num(nl, sig_key, n) if not use_stored else _stored({"mse": stored}, "mse", n)
    fw = _num(nl, "FWTGAM", n)
    absent = [f"AA{i}GAM" for i in (5, 6, 7) if f"AA{i}GAM" not in nl]
    a = {i: (np.zeros(n) if f"AA{i}GAM" in absent else _num(nl, f"AA{i}GAM", n)) for i in range(1, 8)}
    r, z = _num(nl, "RRRGAM", n), _num(nl, "ZZZGAM", n)
    sentinel = np.isfinite(tg) & (np.abs(tg) <= 1e-8)
    valid = (fw > 0) & np.isfinite(sg) & (sg > 0) & np.isfinite(tg) & ~sentinel
    unc = _num(nl, "TGAMMAUNCOR", n) if "TGAMMAUNCOR" in nl else None
    keecur = _scalar(nl, "KEECUR")
    n_act = int(valid.sum())
    n_diff = None if unc is None else int(np.count_nonzero(tg[valid] != unc[valid]))
    if n_diff is not None and 0 < n_diff < n_act:
        raise ValueError(f"MSE in the k-file: TGAMMA differs from TGAMMAUNCOR on {n_diff} of {n_act} active chords "
                         "(an E_r correction on only some chords): refused")
    if n_diff is not None and n_diff > 0 and not er_corrected:
        raise ValueError("MSE in the k-file: TGAMMA differs from TGAMMAUNCOR on the active chords but "
                         "er_corrected=False was stated: refused")
    if keecur is not None and keecur > 0 and (er_corrected or (n_diff or 0) > 0):
        raise ValueError(f"MSE in the k-file: KEECUR = {keecur:g} (E_r fitted inside EFIT on the raw TGAMMA) with an "
                         "already E_r-corrected TGAMMA: the E_r effect would be counted twice; refused")
    from OpenFUSIONToolkit.TokaMaker.kinetic.measurements import efit_to_imas_coefficients
    meta = {"sigma_rule": sig_key if not use_stored else "EFIT's stored sigma", "sigma_model_id": model_id,
            "quantity": "tan", "er_corrected": bool(er_corrected), "KEECUR": keecur,
            "n_active": n_act, "n_tgamma_differs_from_uncorrected": n_diff, "coefficients_absent_taken_as_0": absent,
            "no_data_sentinel": [f"mse_{i:03d}" for i in np.nonzero(sentinel & (fw > 0))[0]]}
    if unc is not None:
        meta["tan_gamma_uncorrected"] = unc
    geo = {"r": r, "z": z, "coefficients": efit_to_imas_coefficients(a[1], a[2], a[3], a[4], a[5], a[6], a[7])}
    return ChannelTable(group="mse", labels=[f"mse_{i:03d}" for i in range(n)], measured=tg, sigma=sg, weight=fw,
                        valid=valid, geometry=geo, meta=meta)


# =====================================================================================================
# EFIT stored measurement arrays (one time) -> channel tables
# =====================================================================================================
#: Measurement-node names of an EFIT run per group: (measured, stored sigma, weight, fitted, chi^2).
#: OMAS ``_efit.json`` (``scalar_constraint_data`` / ``vector_constraint_data`` / ``concat_constraint_data``).
EFIT_GROUP_NODES = {
    "flux_loop": ("SILOPT", "SIGSIL", "FWTSI", "CSILOP", "SAISIL"),
    "bpol_probe": ("EXPMPI", "SIGMPI", "FWTMP2", "CMPR2", "SAIMPI"),
    "f_coil": ("FCCURT", "SIGFCC", "FWTFC", "CCBRSP", "CHIFCC"),
    "e_coil": ("ECCURT", "SIGECC", "FWTEC", "CECURR", "CHIECC"),
    "ip": ("PLASMA", "SIGPASMA", "FWTPASMA", "CPASMA", "CHIPASMA"),
    "diamagnetic_flux": ("DIAMAG", "SIGDIA", "FWTDIA", "CDFLUX", "CHIDFLUX"),
    "mse": ("TANGAM", "SIGGAM", "FWTGAM", "CMGAM", "CHIGAM"),
}
#: MSE geometry nodes of an EFIT run.
MSE_GEOMETRY_NODES = ("RRGAM", "ZZGAM", "A1GAM", "A2GAM", "A3GAM", "A4GAM", "A5GAM", "A6GAM", "A7GAM")
#: Every measurement node pulled for :func:`efit_array_tables` (``MTIME``: OMAS ``_common.py``; ``PSIREF`` the
#: reference flux of relative storage).
EFIT_MEASUREMENT_NODES = (("MTIME", "PSIREF") + tuple(n for v in EFIT_GROUP_NODES.values() for n in v)
                          + MSE_GEOMETRY_NODES)


def efit_array_tables(arrays, device, *, time_window, flux_storage, flux_reference=None, groups=None,
                      flux_scale=-TWO_PI, er_corrected=None, unfitted_coils="score"):
    '''Channel tables from the stored measurement arrays of one EFIT time (EFIT's own sigma).

    @param arrays ``{node name: array at this time}`` (names of :data:`EFIT_MEASUREMENT_NODES`, case-blind;
    ``MTIME`` [ms] gives the time)
    @param device :class:`Device` in the arrays' channel order
    @param time_window Full averaging window [s] of the EFIT run (the arrays do not state it)
    @param flux_storage Storage form of ``SILOPT``, stated by the caller: ``"absolute"`` (offset 0) or
    ``"relative"`` (to the measured reference flux ``PSIREF`` of loop ``flux_reference``)
    @param flux_scale Multiplies ``SILOPT``, ``SIGSIL`` and ``PSIREF`` [Wb/rad] (default ``-2 pi``)
    @param er_corrected Whether ``TANGAM`` is E_r-corrected (stated; required for the MSE group)
    @param unfitted_coils As in :func:`kfile_tables`; every coil's role is ``"fitted"`` (weight > 0) or ``"free"``
    (the arrays carry no ``IECURR``, so no coil is ``"held"``)
    A channel is valid when its weight is positive and its sigma finite and above :data:`EFIT_SIGMA_FLOOR` (EFIT's
    zero-weight threshold).  Coil currents are
    ``FCCURT / TURNFC`` (ampere-turns to per turn, as ``BRSP``) and ``ECCURT`` as stored.
    '''
    A = {str(k).upper(): np.asarray(v, dtype=float) for k, v in arrays.items()}
    if "MTIME" not in A:
        raise ValueError("the EFIT arrays have no MTIME: the time of the slice is not stated")
    if flux_storage not in ("relative", "absolute"):
        raise ValueError("flux_storage must be 'relative' or 'absolute' (stated; the arrays do not say)")
    if unfitted_coils not in UNFITTED_COIL_RULES:
        raise ValueError(f"unfitted_coils must be one of {UNFITTED_COIL_RULES}")
    groups = list(groups or [g for g in ("flux_loop", "bpol_probe", "pf_current", "ip", "diamagnetic_flux", "mse")
                             if EFIT_GROUP_NODES["f_coil" if g == "pf_current" else g][0] in A])

    def get(key, n):
        if key not in A:
            raise ValueError(f"EFIT arrays: {key} absent")
        a = np.atleast_1d(A[key]).ravel()
        if a.size < n:
            raise ValueError(f"EFIT arrays: {key} has {a.size} entries for {n} channels")
        if a.size > n and np.any(np.isfinite(a[n:]) & (a[n:] != 0.0)):
            raise ValueError(f"EFIT arrays: {key} has nonzero entries beyond the {n} channels of the description")
        return a[:n]

    def build(name, keys_list, labels, geometry, scale=1.0, coil_rule=None):
        val, sig, wt, fit, chi = (np.concatenate([get(k[i], m) for k, m in keys_list]) for i in range(5))
        val, sig, fit = val * scale, sig * np.abs(scale), fit * scale
        good = np.isfinite(val) & np.isfinite(sig) & (sig > EFIT_SIGMA_FLOOR * np.abs(scale))
        sig = np.where(good, sig, np.nan)
        if coil_rule is not None:
            valid, weight = _coil_validity(wt, good, coil_rule)
        else:
            valid, weight = good & (wt > 0), wt
        return ChannelTable(group=name, labels=list(labels), measured=val, sigma=sig, weight=weight, valid=valid,
                            geometry=geometry, meta={"sigma_rule": "EFIT's stored sigma", "efit_fit_weight": wt,
                                                     "efit_fitted": fit, "efit_chi2": chi,
                                                     "sigma_model_id": "efit_stored"})

    out = SliceTables(time=float(np.atleast_1d(A["MTIME"])[0]) * 1e-3, time_window=float(time_window), tables={},
                      meta={"source": "efit_arrays", "device_source": dict(device.source)})
    for g in groups:
        if g == "flux_loop":
            labs = device.labels(g)
            t = build(g, [(EFIT_GROUP_NODES[g], len(labs))], labs,
                      {"r": list(device.flux_loops["r"]), "z": list(device.flux_loops["z"])}, scale=flux_scale)
            if flux_storage == "relative":
                if flux_reference not in labs:
                    raise ValueError("flux_storage='relative' needs flux_reference, a flux-loop label")
                psiref = get("PSIREF", 1)[0]
                t.meta.update(coils_form="relative", coils_form_rule="caller", reference_convention="measured",
                              absolute_offset=float(flux_scale) * float(psiref), flux_reference=flux_reference)
            else:
                if flux_reference is not None:
                    raise ValueError("flux_reference is given but flux_storage is 'absolute'")
                t.meta.update(coils_form="absolute", coils_form_rule="caller", absolute_offset=0.0,
                              reference_convention=None, flux_reference=None)
            t.meta["flux_scale"] = flux_scale
            out.tables[g] = t
        elif g == "bpol_probe":
            labs = device.labels(g)
            out.tables[g] = build(g, [(EFIT_GROUP_NODES[g], len(labs))], labs,
                                  {k: list(device.probes[k]) for k in ("r", "z", "angle_deg", "length")})
            out.tables[g].meta["probe_n_avg"] = device.probe_n_avg
        elif g == "pf_current":
            nf, ne = len(device.f_coils["labels"]), len(device.e_coils["labels"])
            scale = np.concatenate([1.0 / np.asarray(device.f_coils["turns"], float), np.ones(ne)])
            t = build(g, [(EFIT_GROUP_NODES["f_coil"], nf), (EFIT_GROUP_NODES["e_coil"], ne)],
                      device.labels(g), {"coil_names": device.labels(g)}, scale=scale, coil_rule=unfitted_coils)
            wt = t.meta["efit_fit_weight"]
            t.meta.update(coil_roles={lab: ("fitted" if wt[i] > 0 else "free") for i, lab in enumerate(t.labels)},
                          units="A per turn", unfitted_coils=unfitted_coils,
                          not_fitted_by_efit=[t.labels[i] for i in np.nonzero(wt <= 0)[0]])
            out.tables[g] = t
        elif g in ("ip", "diamagnetic_flux"):
            out.tables[g] = build(g, [(EFIT_GROUP_NODES[g], 1)], [g], {})
        elif g == "mse":
            if er_corrected is None or not isinstance(er_corrected, (bool, np.bool_)):
                raise ValueError("MSE: state er_corrected=True or False (whether TANGAM is E_r-corrected)")
            n = np.atleast_1d(A["TANGAM"]).size
            if any(f"A{i}GAM" not in A for i in range(1, 5)):
                raise ValueError("MSE: A1GAM..A4GAM are required")
            co = {i: (get(f"A{i}GAM", n) if f"A{i}GAM" in A else None) for i in range(1, 8)}
            from OpenFUSIONToolkit.TokaMaker.kinetic.measurements import efit_to_imas_coefficients
            t = build(g, [(EFIT_GROUP_NODES[g], n)], [f"mse_{i:03d}" for i in range(n)],
                      {"r": get("RRGAM", n), "z": get("ZZGAM", n),
                       "coefficients": efit_to_imas_coefficients(*[co[i] for i in range(1, 8)])})
            t.valid &= np.abs(t.measured) > 1e-8
            t.meta.update(quantity="tan", er_corrected=bool(er_corrected))
            out.tables[g] = t
        else:
            raise ValueError(f"unknown group {g!r}")
    return out


# =====================================================================================================
# Channel tables -> the kinetic fit's measurement set
# =====================================================================================================
_COPY_META = ("sigma_rule", "sigma_model_id", "coils_form", "coils_form_rule", "coils_form_evidence", "FITSIREF",
              "reference_convention", "siref", "NSLREF", "kersil", "bit_source", "coil_roles", "IECURR", "units",
              "current_convention", "not_fitted_by_efit", "unfitted_coils", "er_corrected", "KEECUR", "n_active",
              "no_data_sentinel")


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


def to_measurement_set(slice_tables, machine="DIII-D", *, probe_n_avg=None, point_probes=False, groups=None,
                       f0=None):
    '''The kinetic fit's ``kinetic.interfaces.MeasurementSet`` from :class:`SliceTables`.

    Per group (units and signs of the fit's ``kinetic.diagnostics``):

    * ``flux_loop`` [Wb, IMAS sign]: ``measured`` in the storage form of the table (``(-2 pi / flux_scale)`` times
      the table's value), with ``meta`` ``coils_form``, ``absolute_offset`` (the absolute flux is ``measured +
      absolute_offset``; the forward model's rows use it) and ``flux_reference`` (the reference loop of relative
      storage with a measured reference: the score then models ``psi_m - psi_ref``); EFIT-fitted reference fluxes
      (``FITSIREF``) carry ``reference_convention = "fitted"`` and ``flux_offset = "fitted"``; an undetermined form
      is refused;
    * ``bpol_probe`` [T]: ``direction = (cos AMP2, sin AMP2)``, ``length = SMP2``; finite-length probes with
      ``probe_n_avg`` (default: the description's ``NSMP2``; refused when neither states it) unless
      ``point_probes``;
    * ``ip`` [A], ``diamagnetic_flux`` [Wb]: as in the tables;
    * ``pf_current`` [A per turn]: ``geometry["coil_names"]`` and ``meta["coil_roles"]`` (``fitted`` / ``held`` /
      ``free``); coils EFIT did not fit keep weight 1 and are scored, not fitted (the fit fits only ``fitted``
      coils);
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
    out = {}
    for g in names:
        if g not in st.tables:
            raise ValueError(f"group {g!r} is not in the slice tables")
        t = st.tables[g]
        ok = np.asarray(t.valid, bool) & (np.asarray(t.weight, float) > 0)
        sig, wt = _weighted(t, ok)
        meas = np.asarray(t.measured, float).copy()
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
                   unused="skip", missing_coils="refuse", fit_unfitted_coils=False, fitted_reference=False, f0=None):
    '''Constraint objects of ``TokaMaker.reconstruction`` from :class:`SliceTables`.

    The fit weight is folded into the error (``err = sigma / weight``).  Flux loops become ``fluxLoop_con`` on the
    solver's ``2 pi psi`` [Wb]: the ABSOLUTE flux ``(2 pi / flux_scale) (measured + absolute_offset)``; an
    undetermined storage form is refused, and so is a reference flux that EFIT fitted (``FITSIREF``) unless
    ``fitted_reference=True``.  Probes are ``Mirnov_con`` with normal ``(cos AMP2, 0, sin AMP2)``, finite length
    (``SMP2``, ``n_avg`` = ``probe_n_avg`` or the description's ``NSMP2``) unless ``point_probes``.  Coil currents
    are ``coil_current_con`` [A per turn] on ``coil_index[name]`` (e.g. ``{k: v['id'] for k, v in
    mygs.coil_sets.items()}``); only coils whose role is ``"fitted"`` are active (``use=True``): ``"held"`` and
    ``"free"`` coils are added with ``use=False`` unless ``fit_unfitted_coils=True``; a coil the mesh does not have
    raises unless ``missing_coils="skip"``.  MSE chords are ``MSE_con`` (``quantity='tan'``): E_r-corrected data
    take ``E_R = 0`` and refuse a supplied ``mse_E_R``; uncorrected data need ``mse_E_R`` (one value per chord
    [V/m], zeros allowed and recorded).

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
    cons, labs, skipped = {}, {}, {}
    rec = {"error": "sigma / EFIT fit weight", "probe_model": None, "probe_n_avg": None, "mse_E_R": None,
           "coils_active": "fitted" + (", held and free (fit_unfitted_coils)" if fit_unfitted_coils else " only")}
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
                c = coil_current_con(ind=int(coil_index[lab]), val=ori.to_solve_frame(float(t.measured[i]), o), err=err,
                                     use=ok)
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
# Fetch (on a login host the user names, with the user's ssh configuration) and cache
# =====================================================================================================
#: Profile-fit nodes of a profile-fit tree (tree name an argument); OMAS ``d3d.py`` core-profiles mapping.
PROFILE_FIT_NODES = ("EDENSFIT", "ETEMPFIT", "ITEMPFIT", "ZDENSFIT", "TROTFIT")
#: Neutral-beam names and per-beam node fields; OMAS ``d3d.py``, ``nbi_active_hardware``.
BEAM_NAMES = ("30L", "30R", "15L", "15R", "21L", "21R", "33L", "33R")
#: Stored transport-code point names used by :func:`transport_code_sources` (tree name an argument).
TRANSPORT_CODE_POINTS = ("EQU:PRESS_BEAM", "HCD:J_CD", "NBI:J_NBCD", "EQU:RMAJ0")


def node_spec(*, efit_tree=None, profile_tree=None, transport_tree=None, beam_tree=None, extra=()):
    '''Node list ``[(tree, TDI expression)]`` of the named node sets.  Every tree name is the caller's.

    ``efit_tree``: :data:`EFIT_MEASUREMENT_NODES` as ``\\TREE::TOP.MEASUREMENTS.NAME`` (the OMAS form);
    ``profile_tree``: :data:`PROFILE_FIT_NODES` as ``\\TOP.PROFILES.NAME``; ``transport_tree``:
    :data:`TRANSPORT_CODE_POINTS` as ``\\TREE::TOP.POINT``; ``beam_tree``: per beam of :data:`BEAM_NAMES` the
    injected power and time, voltage and gas (OMAS form); ``extra``: further ``(tree, expression)`` pairs
    (``tree = ""`` for expressions that need no tree).
    '''
    spec = []
    if efit_tree:
        spec += [(efit_tree, f"\\{efit_tree}::TOP.MEASUREMENTS.{n}") for n in EFIT_MEASUREMENT_NODES]
    if profile_tree:
        spec += [(profile_tree, f"\\TOP.PROFILES.{n}") for n in PROFILE_FIT_NODES]
    if transport_tree:
        spec += [(transport_tree, f"\\{transport_tree}::TOP.{p}") for p in TRANSPORT_CODE_POINTS]
    if beam_tree:
        for b in BEAM_NAMES:
            spec += [(beam_tree, f"\\{beam_tree}::TOP.NB{b}.{f}_{b}") for f in ("PINJ", "TINJ")]
            spec += [(beam_tree, f"\\{beam_tree}::TOP.NB{b}.{f}") for f in ("VBEAM", "GAS")]
    for tree, expr in extra:
        spec.append((str(tree), str(expr)))
    if not spec:
        raise ValueError("node_spec: no node set selected")
    for tree, expr in spec:
        if re.search(r"[\x00-\x1f]", tree + expr):
            raise ValueError(f"node_spec: control character in {tree!r} / {expr!r}")
    return spec


# The pull, run on the login host with the user's Python and MDSplus.  argv: server, node list (JSON), output
# file, discharge.  Reads data only; writes the output file only.  Each node opens its own tree; a node that fails
# is recorded with its error and the others are still read.
_REMOTE_PULL = '''import json, sys
import numpy as np
import MDSplus
server, spec, out_file, discharge = sys.argv[1], json.loads(sys.argv[2]), sys.argv[3], int(sys.argv[4])
conn = MDSplus.Connection(server)
d, errs = {}, {}
for i, (tree, expr) in enumerate(spec):
    try:
        if tree:
            conn.openTree(tree, discharge)
        v = np.asarray(conn.get(expr).data())
        d["n%d_data" % i] = v.astype(float) if v.dtype.kind in "biuf" else np.array(str(v.tolist()))
        for ax in (0, 1):
            try:
                d["n%d_dim%d" % (i, ax)] = np.asarray(conn.get("dim_of(%s,%d)" % (expr, ax)).data(), float)
                d["n%d_dim%d_units" % (i, ax)] = np.array(str(conn.get("units_of(dim_of(%s,%d))" % (expr, ax)).data()))
            except Exception:
                pass
        try:
            d["n%d_units" % i] = np.array(str(conn.get("units_of(%s)" % expr).data()))
        except Exception:
            pass
    except Exception as e:
        errs[str(i)] = "%s: %s" % (type(e).__name__, str(e))
    finally:
        if tree:
            try:
                conn.closeTree(tree, discharge)
            except Exception:
                pass
np.savez_compressed(out_file, nodes=np.array(["%s\\t%s" % (t, x) for t, x in spec]), errors=json.dumps(errs), **d)
print("PULL_DONE", len(spec) - len(errs), "of", len(spec))
'''


class FetchError(RuntimeError):
    '''A fetch step failed; the fetch stopped there (no retry)'''


@dataclass
class FetchPlan:
    '''The commands of one pull, composed by :func:`compose_fetch` and never run by it.

    ``steps``: ``[(name, argv, timeout_s, stdout_path or None)]`` in order; ``result``: local path of the pulled
    file; ``remote_file``: the one remote file the pull writes (inside the scratch directory).
    '''
    discharge: int
    spec: list
    steps: list
    result: str
    remote_file: str
    mode: str


def _plain(name, s):
    if not isinstance(s, str) or not s:
        raise ValueError(f"compose_fetch: {name} is required (a non-empty string; no default)")
    if re.search(r"[\x00-\x1f]", s):
        raise ValueError(f"compose_fetch: {name} contains a control character")
    return s


def compose_fetch(discharge, spec, *, host, scratch_dir, server, local_dir, setup=(), python="python3",
                  timeout_s=3600, require_existing_connection=False, control_path=None):
    '''Commands that pull ``spec`` for one discharge on the user's login host.

    @param discharge Discharge number (the caller's)
    @param spec Node list (:func:`node_spec`)
    @param host The ssh destination: a host or an alias of the user's ssh configuration (no leading ``-``)
    @param scratch_dir Absolute directory on the login host for the pulled file (created when absent; the only
    remote write)
    @param server Data server as seen from the login host
    @param local_dir Local directory for the pulled file
    @param setup Commands that prepare the user's Python with MDSplus on the login host, each an argument vector
    (e.g. ``[["module", "load", "<module>"]]``), run in a login bash before the pull
    @param require_existing_connection Use only the user's open master connection: ``ssh -O check`` on
    ``control_path`` before EVERY remote command, and every remote command with ``ControlMaster=no`` and
    ``ProxyCommand=false`` (when the socket is gone ssh fails locally instead of connecting); requires
    ``control_path``.  False (default): plain ``ssh`` with the user's configuration, which may open a connection
    and authenticate.

    Steps: ``pull`` (create the scratch directory, run the setup and the pull), ``fetch_result`` (``cat`` of the
    remote file into the local one), ``cleanup`` (``rm -f`` of the remote file); with
    ``require_existing_connection`` each is preceded by ``check_master``.  Every user-supplied string reaches the
    remote shell as one ``shlex.quote``-d word.
    '''
    discharge = int(discharge)
    host, server, local_dir = _plain("host", host), _plain("server", server), _plain("local_dir", local_dir)
    scratch_dir, python = _plain("scratch_dir", scratch_dir), _plain("python", python)
    if host.startswith("-") or re.search(r"\s", host):
        raise ValueError("compose_fetch: host must not start with '-' or contain white space")
    if not scratch_dir.startswith("/") or ".." in scratch_dir.split("/"):
        raise ValueError("compose_fetch: scratch_dir must be an absolute path without '..'")
    if require_existing_connection:
        control_path = _plain("control_path", control_path)
    elif control_path is not None:
        raise ValueError("compose_fetch: control_path is used only with require_existing_connection=True")
    if isinstance(setup, str) or any(isinstance(cmd, str) or not cmd for cmd in setup):
        raise ValueError("compose_fetch: setup is a list of argument vectors (lists of words)")
    setup = [[_plain("setup word", w) for w in cmd] for cmd in setup]
    spec = [(str(t), str(e)) for t, e in spec]
    remote_file = posixpath.join(scratch_dir, f"d3d_{discharge}_{FetchCache.key(discharge, spec)}.npz")
    pull = [["mkdir", "-p", "--", scratch_dir]] + setup + \
        [[python, "-c", _REMOTE_PULL, server, json.dumps(spec), remote_file, str(discharge)]]
    pull_cmd = shlex.join(["bash", "-l", "-c", " && ".join(shlex.join(c) for c in pull)])
    if require_existing_connection:
        opts = ["-S", control_path, "-o", "ControlMaster=no", "-o", "ProxyCommand=false",
                "-o", "CanonicalizeHostname=no", "-o", "BatchMode=yes"]
        check = ("check_master", ["ssh", "-S", control_path, "-O", "check", "--", host], 15, None)
    else:
        opts = ["-o", "BatchMode=yes"]
        check = None

    def remote(cmd):
        return ["ssh"] + opts + ["--", host, cmd]

    result = os.path.join(local_dir, os.path.basename(remote_file))
    steps = [("pull", remote(pull_cmd), int(timeout_s), None),
             ("fetch_result", remote(shlex.join(["cat", "--", remote_file])), 900, result),
             ("cleanup", remote(shlex.join(["rm", "-f", "--", remote_file])), 60, None)]
    if check is not None:
        steps = [s for step in steps for s in (check, step)]
    return FetchPlan(discharge=discharge, spec=spec, steps=steps, result=result, remote_file=remote_file,
                     mode="existing connection only" if require_existing_connection else "user's ssh configuration")


def run_command(argv, timeout, stdout=None):
    '''Run one argument vector locally (no shell); ``stdout``: a file path that receives the standard output.
    Returns the ``subprocess.CompletedProcess``.  An ``execute`` for :func:`run_fetch`.'''
    if stdout is None:
        return subprocess.run(list(argv), stdin=subprocess.DEVNULL, stdout=subprocess.DEVNULL,
                              stderr=subprocess.PIPE, timeout=timeout, check=False)
    with open(stdout, "wb") as fh:
        return subprocess.run(list(argv), stdin=subprocess.DEVNULL, stdout=fh, stderr=subprocess.PIPE,
                              timeout=timeout, check=False)


def run_fetch(plan, execute):
    '''Run a :class:`FetchPlan` with ``execute(argv, timeout=..., stdout=...)`` (e.g. :func:`run_command`; required,
    no default).

    Runs the steps in order and stops at the first failure with :class:`FetchError` (no retry; nothing further is
    run on the remote host, and the message names a remote file left behind).  Returns the local path of the pulled
    file.
    '''
    if execute is None:
        raise ValueError("run_fetch needs execute= (e.g. run_command): nothing runs by default")
    os.makedirs(os.path.dirname(plan.result) or ".", exist_ok=True)
    pulled = False
    for name, argv, timeout, stdout in plan.steps:
        res = execute(argv, timeout=timeout, stdout=stdout)
        rc = getattr(res, "returncode", res)
        if rc != 0:
            hint = ""
            if name == "check_master":
                hint = " -- the ssh master connection is not open: open it yourself, then call again"
            if pulled and name != "cleanup":
                hint += f"; the remote file {plan.remote_file} may remain: remove it yourself"
            elif pulled:
                hint += f"; the remote file {plan.remote_file} was not removed: remove it yourself"
            raise FetchError(f"fetch step '{name}' failed (return code {rc}){hint}; stopped, nothing retried")
        if name == "pull":
            pulled = True
    if not os.path.isfile(plan.result) or os.path.getsize(plan.result) == 0:
        raise FetchError(f"fetch finished but {plan.result} is missing or empty")
    return plan.result


def load_pull(path):
    '''A pulled file to ``{(tree, expression): {"data", "dim0", "dim1", "units", "dim0_units", "dim1_units"} or
    {"error": text}}``'''
    with np.load(path, allow_pickle=False) as z:
        nodes = [str(n) for n in z["nodes"]]
        errs = json.loads(str(z["errors"]))
        out = {}
        for i, n in enumerate(nodes):
            tree, expr = n.split("\t", 1)
            if str(i) in errs:
                out[(tree, expr)] = {"error": errs[str(i)]}
                continue
            rec = {}
            for k in ("data", "dim0", "dim1", "units", "dim0_units", "dim1_units"):
                key = f"n{i}_{k}"
                if key in z.files:
                    rec[k] = str(z[key]) if k.endswith("units") else z[key]
            out[(tree, expr)] = rec
    return out


class FetchCache:
    '''Pulled files by discharge and node list under ``root``: ``d3d_<discharge>_<key>.npz`` with a JSON manifest
    (the node list and the file's SHA-256).  A changed node list is a different entry; a file whose SHA-256 does
    not match its manifest is refused.'''

    def __init__(self, root):
        self.root = str(root)

    @staticmethod
    def key(discharge, spec):
        text = json.dumps({"discharge": int(discharge), "spec": [list(map(str, s)) for s in spec]}, sort_keys=True)
        return hashlib.sha256(text.encode()).hexdigest()[:16]

    def path(self, discharge, spec):
        return os.path.join(self.root, f"d3d_{int(discharge)}_{self.key(discharge, spec)}.npz")

    def has(self, discharge, spec):
        p = self.path(discharge, spec)
        return os.path.isfile(p) and os.path.isfile(p + ".json")

    def store(self, discharge, spec, pulled):
        os.makedirs(self.root, exist_ok=True)
        p = self.path(discharge, spec)
        shutil.copyfile(pulled, p)
        with open(p, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        with open(p + ".json", "w") as fh:
            json.dump({"discharge": int(discharge), "spec": [list(s) for s in spec], "sha256": sha}, fh, indent=1)
        return p

    def load(self, discharge, spec):
        p = self.path(discharge, spec)
        if not self.has(discharge, spec):
            raise FileNotFoundError(f"no cache entry for discharge {int(discharge)} with this node list ({p})")
        with open(p + ".json") as fh:
            man = json.load(fh)
        with open(p, "rb") as fh:
            sha = hashlib.sha256(fh.read()).hexdigest()
        if sha != man["sha256"] or man["spec"] != [list(s) for s in spec]:
            raise ValueError(f"cache entry {p} does not match its manifest: refused")
        return load_pull(p)


# =====================================================================================================
# Stored transport-code run -> current-model sources
# =====================================================================================================
#: Units accepted for the stored time base (factor to s); anything else is refused.
TC_TIME_UNITS = {"ms": 1e-3, "msec": 1e-3, "s": 1.0, "sec": 1.0}
#: Units accepted per stored point (factor to Pa, A/m^2, m); anything else, or no units, is refused.
TC_DATA_UNITS = {
    "EQU:PRESS_BEAM": {"pa": 1.0, "n/m^2": 1.0, "n/m**2": 1.0, "kpa": 1e3},
    "HCD:J_CD": {"a/m^2": 1.0, "a/m**2": 1.0, "a/cm^2": 1e4, "a/cm**2": 1e4, "ma/m^2": 1e6, "ma/m**2": 1e6},
    "NBI:J_NBCD": {"a/m^2": 1.0, "a/m**2": 1.0, "a/cm^2": 1e4, "a/cm**2": 1e4, "ma/m^2": 1e6, "ma/m**2": 1e6},
    "EQU:RMAJ0": {"m": 1.0, "cm": 1e-2},
}


def transport_code_coverage(times, t, max_gap_s):
    '''Whether a stored transport-code time grid ``times`` [s] covers the slice time ``t`` [s]: a stored time, or the
    two stored times around ``t`` at most ``max_gap_s`` apart (linear in time between them).  No extrapolation.'''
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


def transport_code_values(pulled, tree, t, max_gap_s, points=("EQU:PRESS_BEAM", "HCD:J_CD", "EQU:RMAJ0")):
    '''Values of stored transport-code points at ``t`` [s] from a :func:`load_pull` dict, in Pa, A/m^2 and m.

    Time is the node's ``dim0`` in its stored units (:data:`TC_TIME_UNITS`) on the LAST axis of its data; the data
    are converted from their stored units (:data:`TC_DATA_UNITS`); missing or unknown units are refused, as is a
    missing point.  Every point must share the first point's time grid; ``max_gap_s`` [s] (no default) is the
    largest spacing of the two stored times around ``t``.'''
    def node(p):
        rec = pulled.get((tree, f"\\{tree}::TOP.{p}"))
        if rec is None or "error" in rec or "data" not in rec or "dim0" not in rec:
            raise ValueError(f"transport-code point {p} not in the pulled data"
                             + (f" ({rec['error']})" if rec and "error" in rec else ""))
        tu = str(rec.get("dim0_units", "")).strip().lower()
        if tu not in TC_TIME_UNITS:
            raise ValueError(f"transport-code point {p}: time units {rec.get('dim0_units')!r} not one of "
                             f"{sorted(TC_TIME_UNITS)}: refused")
        du = str(rec.get("units", "")).strip().lower().replace(" ", "")
        table = TC_DATA_UNITS.get(p)
        if table is None or du not in table:
            raise ValueError(f"transport-code point {p}: units {rec.get('units')!r} not known here: refused")
        d, tp = np.asarray(rec["data"], float) * table[du], np.asarray(rec["dim0"], float) * TC_TIME_UNITS[tu]
        if d.shape[-1] != tp.size:
            raise ValueError(f"transport-code point {p}: last data axis {d.shape} does not match its time axis")
        return d, tp
    d0, t0 = node(points[0])
    cov = transport_code_coverage(t0, t, max_gap_s)
    if not cov["covered"]:
        raise ValueError(f"transport-code run does not cover t = {t} s: {cov['reason']}")
    out = {}
    for p in points:
        d, tp = node(p)
        if tp.shape != t0.shape or not np.allclose(tp, t0, rtol=0.0, atol=1e-9):
            raise ValueError(f"transport-code point {p} is on another time grid than {points[0]}")
        k0, k1 = cov["bracket"]
        w = cov["weight"]
        out[p] = (1 - w) * d[..., k0] + w * d[..., k1]
    return out, cov


def transport_code_sources(pulled, tree, t, rho, max_gap_s, ec_supplied_separately=False):
    '''``kinetic.current_model.SourceProfiles`` from a stored transport-code run at ``t`` [s] on ``rho``.

    ``rho``: the rho_tor,norm grid of the stored profiles (the caller's statement; its length must match).
    Fast-ion pressure ``EQU:PRESS_BEAM`` and the driven current ``HCD:J_CD`` (total), or ``NBI:J_NBCD`` (beam only)
    when an electron-cyclotron current is supplied to the fit separately (the caller's statement, not checked);
    ``EQU:RMAJ0`` is the reference radius.  The stored driven current is taken in the form ``<J_phi R0/R>``: the
    caller confirms that the stored run uses it (not checked here).  A negative pressure is refused.  The profiles
    stay on the transport code's own rho_tor,norm and are placed by the fit's rho_tor,norm in every pass.'''
    from OpenFUSIONToolkit.TokaMaker.kinetic.current_model import SourceProfiles
    cd = "NBI:J_NBCD" if ec_supplied_separately else "HCD:J_CD"
    v, cov = transport_code_values(pulled, tree, t, max_gap_s, points=("EQU:PRESS_BEAM", cd, "EQU:RMAJ0"))
    pb = np.asarray(v["EQU:PRESS_BEAM"], float)
    rho = np.asarray(rho, float)
    if pb.shape != rho.shape or np.asarray(v[cd]).shape != rho.shape:
        raise ValueError(f"rho has {rho.size} points; the stored profiles have {pb.size}")
    if np.any(pb < 0):
        raise ValueError("EQU:PRESS_BEAM < 0: refused (no clipping)")
    sp = SourceProfiles(rho, p_fast=pb, jtor_r0_cd=np.asarray(v[cd], float),
                        r0_cd=float(np.asarray(v["EQU:RMAJ0"]).ravel()[0]), coordinate="rho_tor_norm",
                        convention={"jtor_r0_cd": f"stored transport-code {cd}, taken as <J_phi R0/R>",
                                    "p_fast": "stored transport-code EQU:PRESS_BEAM (isotropic equivalent)"},
                        source=f"stored transport-code run at {t} s ({cov['rule']})")
    return sp, cov
