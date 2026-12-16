#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! EFIT inputs to per-channel tables: an EFIT k-file (:func:`kfile_tables`) or an EFIT run's stored measurement
arrays at one time (:func:`efit_array_tables`), with EFIT's uncertainty rules
'''
import os
from dataclasses import dataclass, field
from typing import Dict, List

import numpy as np

from .device import _flag_bool, _num, _read_namelist, _scalar, normalize_label

TWO_PI = 2.0 * np.pi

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
#: Roles the caller may state for every E-coil on the stored-array route (:func:`efit_array_tables`, ``e_coil_role``):
#: ``"held"`` (currents held at the measured values, EFIT's ``IECURR = 1``), ``"fitted"`` (measurement rows in the
#: solve) or ``"free"`` (no constraint in the solve; scored as a cross-check).
E_COIL_ROLES = ("held", "fitted", "free")
#: Role of the E-coils on the stored-array route when the caller states none (:func:`efit_array_tables`): each
#: E-coil current is a scored measurement row with its uncertainty, fitted like the F-coils.
E_COIL_ROLE_DEFAULT = "fitted"
#: Measurement models of the flux loops' common offset on the stored-array route (:func:`efit_array_tables`,
#: ``flux_offset``): ``"reference"`` (the loops relative to the measured reference loop: its measured flux is the
#: offset, with no freedom) or ``"fitted"`` (the loops absolute plus ONE fitted additive offset, with the measured
#: reference flux as a prior row on it).
FLUX_OFFSET_MODELS = ("reference", "fitted")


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


def _label_record(device, part, label):
    '''How a label is stated in the description it was read from and in the normalized form every match uses
    (:func:`.device.normalize_label`)'''
    return {"normalized": label, "as_read": (getattr(device, "label_normalization", None) or {}).get(part, {}).get(
        label, label), "rule": "blank padding removed (device.normalize_label)"}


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
    @param flux_reference Label of the reference loop; must agree with ``|NSLREF|`` when both are known (matched
    after :func:`.device.normalize_label`, as the description's labels are)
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
                            "IMAGSIGMA": imag, "device_source": dict(device.source),
                            "device_label_normalization": dict(getattr(device, "label_normalization", None) or {})})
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
        flux_reference = None if flux_reference is None else normalize_label(flux_reference)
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
        if extra["flux_reference"] is not None:
            extra["flux_reference_label"] = _label_record(device, "flux_loops", extra["flux_reference"])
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
    erole = sorted({roles[lab] for lab in names.get("ECURRT", []) if lab in roles})
    extra = {"coil_roles": roles, "e_coil_role": {"role": erole[0] if len(erole) == 1 else erole, "stated": False,
                                                  "rule": f"from the k-file's IECURR = {iecurr}"},
             "IECURR": iecurr, "bit_source": "; ".join(src), "units": "A per turn",
             "current_convention": {"BRSP": "k-file ampere-turns / TURNFC: amperes per turn of the description",
                                    "ECURRT": "as written (A)"},
             "device_turns": dict(zip(device.f_coils["labels"], (float(x) for x in device.f_coils["turns"]))),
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
#: The nodes of each group that a fit needs from an EFIT run's stored arrays: the measured values and their fit
#: weights (``ip``: the measured current only; an EFIT run need not store its weight ``FWTPASMA``).  The stored
#: uncertainties, chi-squared values and computed signals are optional: a group whose stored uncertainty is absent
#: needs another uncertainty source (:func:`.fit_inputs.slice_tables`).
EFIT_REQUIRED_NODES = {"flux_loop": ("SILOPT", "FWTSI"), "bpol_probe": ("EXPMPI", "FWTMP2"),
                       "f_coil": ("FCCURT", "FWTFC"), "e_coil": ("ECCURT", "FWTEC"), "ip": ("PLASMA",),
                       "diamagnetic_flux": ("DIAMAG", "FWTDIA"), "mse": ("TANGAM", "FWTGAM")}
#: MSE geometry nodes of an EFIT run (``A5GAM`` .. ``A7GAM`` may be absent: taken as 0, and recorded).
MSE_GEOMETRY_NODES = ("RRGAM", "ZZGAM", "A1GAM", "A2GAM", "A3GAM", "A4GAM", "A5GAM", "A6GAM", "A7GAM")
#: The units :func:`efit_array_tables` takes each EFIT node to be in (written to the discharge file as
#: ``reader_units``).  ``MTIME`` [ms]: OMAS ``_common.py``; ``PSIREF`` the reference flux of relative storage, on
#: the run's a-file time base ``ATIME`` [ms]; ``TAVEM`` the half-width of the run's averaging window on that time
#: base, read through its stored time unit (:func:`.fit_inputs.efit_averaging_window`);
#: ``BCENTR`` [T] at ``RZERO`` [m] and ``GTIME`` [ms]: the run's g-file block (OMAS ``_efit.json``).  The diamagnetic
#: flux is taken as stored, in Wb.
EFIT_NODE_UNITS = dict(
    MTIME="ms", PSIREF="Wb/rad, EFIT sign", ATIME="ms", TAVEM="its stored time unit", GTIME="ms", BCENTR="T", RZERO="m",
    **{n: "Wb/rad, EFIT sign" for n in ("SILOPT", "SIGSIL", "CSILOP")},
    **{n: "T" for n in ("EXPMPI", "SIGMPI", "CMPR2")},
    **{n: "ampere-turns" for n in ("FCCURT", "SIGFCC", "CCBRSP")},
    **{n: "A" for n in ("ECCURT", "SIGECC", "CECURR", "PLASMA", "SIGPASMA", "CPASMA")},
    **{n: "Wb, as stored" for n in ("DIAMAG", "SIGDIA", "CDFLUX")},
    **{n: "1" for n in ("TANGAM", "SIGGAM", "CMGAM", "A1GAM", "A2GAM", "A3GAM", "A4GAM", "A5GAM", "A6GAM",
                        "A7GAM")},
    **{n: "m" for n in ("RRGAM", "ZZGAM")},
    **{n: "1 (fit weight or chi^2)" for n in ("FWTSI", "SAISIL", "FWTMP2", "SAIMPI", "FWTFC", "CHIFCC", "FWTEC",
                                              "CHIECC", "FWTPASMA", "CHIPASMA", "FWTDIA", "CHIDFLUX", "FWTGAM",
                                              "CHIGAM")})


#: How the stored fit weights of an EFIT run are read (recorded in every table's ``meta["weight_convention"]``):
#: EFIT writes each fit weight already divided by the channel's uncertainty, ``FWT = w / SIG`` (its chi-squared is
#: ``((measured - computed) x FWT)^2``), so the uncertainty is ``1 / FWT`` and the fit weight 1.
WEIGHT_CONVENTION = "folded"
#: Relative tolerance of the check ``SIG x FWT = 1`` on the weighted channels of a group whose stored uncertainty
#: ``SIG`` is in the arrays as well (round-off of single-precision storage is below 1e-6).
FOLDED_WEIGHT_RTOL = 1.0e-6


def _state_e_coil_role(t, nf, ne, roles, role, e_coil_sigma, stated=True):
    '''Apply the E-coil role (stated, or the default :data:`E_COIL_ROLE_DEFAULT` when ``stated`` is False) to the
    coil table ``t`` of :func:`efit_array_tables` (E-coils are its last ``ne`` channels) and return the record.
    E-coils with fit weight 0 and no stored uncertainty take ``e_coil_sigma``; ``"fitted"`` and ``"free"`` E-coils
    must have an uncertainty (refused otherwise: no uncertainty is assumed and no other role is taken), ``"held"``
    E-coils without one are held but not scored.'''
    idx = np.arange(nf, nf + ne)
    sig = np.asarray(t.sigma, float).copy()
    src = "stored (1 / fit weight, or SIGECC)"
    if e_coil_sigma is not None:
        given = np.asarray(e_coil_sigma, float).ravel()
        given = np.full(ne, given[0]) if given.size == 1 else given
        if given.size != ne or np.any(~np.isfinite(given)) or np.any(given <= 0):
            raise ValueError(f"e_coil_sigma must be one finite value > 0 or {ne} of them (one per E-coil) [A]")
        fill = ~np.isfinite(sig[idx])
        sig[idx[fill]] = given[fill]
        src = "e_coil_sigma (stated) where the arrays hold none"
    meas = np.asarray(t.measured, float)
    good = np.isfinite(meas[idx]) & np.isfinite(sig[idx]) & (sig[idx] > 0)
    if role in ("fitted", "free") and not np.all(good):
        bad = [t.labels[i] for i, g in zip(idx, good) if not g]
        how = "" if stated else " (the default role)"
        raise ValueError(f"e_coil_role={role!r}{how}: E-coils {bad} have no uncertainty (no fit weight, no stored "
                         "SIGECC): a fitted or free E-coil is scored, which needs one.  State e_coil_sigma (a value "
                         "[A], one or one per E-coil; through slice_tables also 'kfile', EFIT's bit rule with a stored "
                         "k-file's constants), or state e_coil_role='held' (the currents held at the measured values, "
                         "as an EFIT run with IECURR = 1).  No uncertainty is assumed and no other role is taken.")
    valid, weight = np.asarray(t.valid, bool).copy(), np.asarray(t.weight, float).copy()
    valid[idx], weight[idx] = good, np.where(good, 1.0, 0.0)
    t.sigma, t.valid, t.weight = np.where(np.isfinite(sig), sig, np.nan), valid, weight
    for i in idx:
        roles[t.labels[i]] = role
    return {"role": role, "stated": bool(stated), "default": E_COIL_ROLE_DEFAULT, "uncertainty": src,
            "scored": [t.labels[i] for i, g in zip(idx, good) if g],
            "rule": {"held": "currents held at the measured values (EFIT IECURR = 1)",
                     "fitted": "measurement rows in the solve", "free": "no constraint in the solve; scored"}[role]}


def efit_array_tables(arrays, device, *, time_window, flux_storage, flux_reference=None, groups=None,
                      flux_scale=-TWO_PI, er_corrected=None, unfitted_coils="score", e_coil_role=None,
                      e_coil_sigma=None, flux_offset="reference"):
    '''Channel tables from the stored measurement arrays of one EFIT time (EFIT's own uncertainties).

    @param arrays ``{node name: array at this time}`` (names of :data:`EFIT_GROUP_NODES` and
    :data:`MSE_GEOMETRY_NODES`, case-blind; ``MTIME`` [ms] gives the time)
    @param device :class:`Device` in the arrays' channel order
    @param time_window Full averaging window [s] of the EFIT run (the arrays do not state it)
    @param flux_storage Storage form of ``SILOPT``, stated by the caller: ``"absolute"`` (offset 0) or
    ``"relative"`` (to the measured reference flux ``PSIREF`` of loop ``flux_reference``; matched after
    :func:`.device.normalize_label`, as the description's labels are)
    @param flux_scale Multiplies ``SILOPT``, ``SIGSIL`` and ``PSIREF`` [Wb/rad] (default ``-2 pi``)
    @param er_corrected Whether ``TANGAM`` is E_r-corrected (stated; required for the MSE group)
    @param unfitted_coils As in :func:`kfile_tables`; every F-coil's role is ``"fitted"`` (weight > 0) or ``"free"``
    (the arrays carry no ``IECURR``, so no coil is ``"held"`` unless stated with ``e_coil_role``).  An unfitted
    F-coil with no uncertainty (no stored ``SIGFCC``) cannot be scored: it is invalid; every coil that is not scored
    is named in ``meta["not_scored"]``
    @param e_coil_role One of :data:`E_COIL_ROLES` for every E-coil (what EFIT did with the measured E-coil currents
    is a namelist option the arrays do not carry); ``None`` (default) is :data:`E_COIL_ROLE_DEFAULT`, ``"fitted"``:
    each E-coil current is a scored measurement row with its uncertainty, fitted like the F-coils.  ``"fitted"`` and
    ``"free"`` (no constraint in the solve, scored as a cross-check) need an uncertainty for every E-coil (stored
    fit weight, stored ``SIGECC`` or ``e_coil_sigma``); without one the call is refused with the arguments to state.
    ``"held"`` as EFIT's ``IECURR = 1``: the right choice to compare with an EFIT run that held its E-coil currents.
    Recorded as ``meta["e_coil_role"]`` (``stated`` False for the default)
    @param e_coil_sigma Uncertainty [A] of the E-coil currents (one value or one per E-coil) for E-coils with fit
    weight 0 and no stored ``SIGECC``
    @param flux_offset Measurement model of the loops' common offset (:data:`FLUX_OFFSET_MODELS`), stated by the
    caller; only with ``flux_storage="relative"`` when ``"fitted"``.  ``"reference"`` (default): the loops are
    scored relative to the reference loop ``flux_reference``, whose measured flux ``PSIREF`` fixes the offset.
    ``"fitted"``: the loops are scored absolutely plus ONE additive offset ``c`` common to all loops, fitted in
    closed form in the score, with one prior row ``(c - c0) / s0`` on it, where ``c0 = -absolute_offset`` (the
    measured reference flux expressed as an offset) and ``s0`` the reference loop's own uncertainty (``1 / FWTSI``
    of that loop).  This is the model of an EFIT run that fits its reference flux.  In the degrees of freedom the
    prior row counts as one datum and the offset as one parameter.  When the reference loop is not valid the prior
    row is absent and the offset is fitted to the loops alone.  The forward solve's loop targets are the same in
    both models (``measured + absolute_offset``).  Recorded in the flux-loop table's ``meta`` as ``flux_offset``,
    ``flux_offset_reference`` and ``flux_offset_prior`` (``(c0, s0)`` in the table's units); with
    ``"reference"`` these keys are not set and the tables are as without this argument

    Uncertainties (:data:`WEIGHT_CONVENTION`): an EFIT run stores its fit weights folded with the uncertainty,
    ``FWT = w / SIG``.  A channel with ``FWT > 0`` has the uncertainty ``1 / FWT`` and weight 1; a channel with
    ``FWT = 0`` was not fitted (weight 0; a coil not fitted keeps a stored ``SIG`` when the arrays hold one, else it
    has no uncertainty).  When the arrays hold the stored uncertainty ``SIG*`` of a group as well, ``SIG x FWT``
    must be 1 within :data:`FOLDED_WEIGHT_RTOL` on every weighted channel, else the group is refused.  A channel is
    valid when its weight is positive and its uncertainty finite and above :data:`EFIT_SIGMA_FLOOR`.  Coil currents
    are ``FCCURT / TURNFC`` (ampere-turns to amperes per turn of the description, as ``BRSP``) and ``ECCURT`` as
    stored.  The computed signals and chi-squared values (``CSILOP``, ``SAISIL``, ...) are only recorded
    (``meta["efit_fitted"]``, ``meta["efit_chi2"]``): when absent they are recorded as NaN and named in
    ``meta["not_stored"]``.
    '''
    A = {str(k).upper(): np.asarray(v, dtype=float) for k, v in arrays.items()}
    flux_reference = None if flux_reference is None else normalize_label(flux_reference)
    if "MTIME" not in A:
        raise ValueError("the EFIT arrays have no MTIME: the time of the slice is not stated")
    if flux_storage not in ("relative", "absolute"):
        raise ValueError("flux_storage must be 'relative' or 'absolute' (stated; the arrays do not say)")
    if unfitted_coils not in UNFITTED_COIL_RULES:
        raise ValueError(f"unfitted_coils must be one of {UNFITTED_COIL_RULES}")
    if e_coil_role is not None and e_coil_role not in E_COIL_ROLES:
        raise ValueError(f"e_coil_role must be None (the default, {E_COIL_ROLE_DEFAULT!r}) or one of {E_COIL_ROLES}")
    if flux_offset not in FLUX_OFFSET_MODELS:
        raise ValueError(f"flux_offset must be one of {FLUX_OFFSET_MODELS}")
    if flux_offset == "fitted" and flux_storage != "relative":
        raise ValueError("flux_offset='fitted' needs flux_storage='relative': its prior row is the measured "
                         "reference flux PSIREF of loop flux_reference")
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
        val, fwt = (np.concatenate([get(k[i], m) for k, m in keys_list]) for i in (0, 2))
        absent = [k[i] for k, _ in keys_list for i in (1, 3, 4) if k[i] not in A]
        fit, chi = (np.concatenate([get(k[i], m) if k[i] in A else np.full(m, np.nan) for k, m in keys_list])
                    for i in (3, 4))
        pos = np.isfinite(fwt) & (fwt > 0)
        stored = None
        if all(k[1] in A for k, _ in keys_list):
            stored = np.concatenate([get(k[1], m) for k, m in keys_list])
            prod = stored[pos] * fwt[pos]
            bad = ~(np.abs(prod - 1.0) <= FOLDED_WEIGHT_RTOL)
            if np.any(bad):
                raise ValueError(f"EFIT arrays, group '{name}': stored uncertainty x fit weight is not 1 on "
                                 f"{int(bad.sum())} of {prod.size} weighted channels (from {np.nanmin(prod):.7g} to "
                                 f"{np.nanmax(prod):.7g}): the stored weights are not the inverse of these stored "
                                 "uncertainties; refused")
        sig = np.where(pos, 1.0 / np.where(pos, fwt, 1.0), np.nan if stored is None else stored)
        wt = np.where(pos, 1.0, 0.0)
        val, sig, fit = val * scale, sig * np.abs(scale), fit * scale
        good = np.isfinite(val) & np.isfinite(sig) & (sig > EFIT_SIGMA_FLOOR * np.abs(scale))
        sig = np.where(good, sig, np.nan)
        if coil_rule is not None:
            valid, weight = _coil_validity(wt, good, coil_rule)
        else:
            valid, weight = good & (wt > 0), wt
        rule = "1 / EFIT's stored fit weight" + ("" if stored is None else " (stored uncertainty checked equal)")
        return ChannelTable(group=name, labels=list(labels), measured=val, sigma=sig, weight=weight, valid=valid,
                            geometry=geometry, meta={"sigma_rule": rule, "weight_convention": WEIGHT_CONVENTION,
                                                     "efit_fit_weight": fwt, "efit_fitted": fit, "efit_chi2": chi,
                                                     "not_stored": absent, "sigma_model_id": "efit_stored"})

    out = SliceTables(time=float(np.atleast_1d(A["MTIME"])[0]) * 1e-3, time_window=float(time_window), tables={},
                      meta={"source": "efit_arrays", "device_source": dict(device.source),
                            "device_label_normalization": dict(getattr(device, "label_normalization", None) or {})})
    for g in groups:
        if g == "flux_loop":
            labs = device.labels(g)
            t = build(g, [(EFIT_GROUP_NODES[g], len(labs))], labs,
                      {"r": list(device.flux_loops["r"]), "z": list(device.flux_loops["z"])}, scale=flux_scale)
            if flux_storage == "relative":
                if flux_reference not in labs:
                    raise ValueError(f"flux_storage='relative' needs flux_reference, a flux-loop label: "
                                     f"{flux_reference!r} is not a flux-loop label (labels {labs})")
                psiref = get("PSIREF", 1)[0]
                t.meta.update(coils_form="relative", coils_form_rule="caller", reference_convention="measured",
                              absolute_offset=float(flux_scale) * float(psiref), flux_reference=flux_reference,
                              flux_reference_label=_label_record(device, "flux_loops", flux_reference))
                if flux_offset == "fitted":
                    iref = labs.index(flux_reference)
                    t.meta.update(flux_offset="fitted", flux_offset_reference=flux_reference,
                                  flux_offset_prior=[-float(t.meta["absolute_offset"]), float(t.sigma[iref])],
                                  flux_offset_rule="one additive offset common to all loops, fitted, with the prior "
                                                   "row (c - c0) / s0: c0 = -absolute_offset (the measured "
                                                   "reference flux), s0 = the reference loop's uncertainty")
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
            roles = {lab: ("fitted" if wt[i] > 0 else "free") for i, lab in enumerate(t.labels)}
            erec = _state_e_coil_role(t, nf, ne, roles, E_COIL_ROLE_DEFAULT if e_coil_role is None else e_coil_role,
                                      e_coil_sigma, stated=e_coil_role is not None)
            t.meta.update(coil_roles=roles, e_coil_role=erec,
                          not_scored=[lab for lab, v in zip(t.labels, t.valid) if not v],
                          units="A per turn", unfitted_coils=unfitted_coils,
                          current_convention={"FCCURT": "ampere-turns / TURNFC: amperes per turn of the description",
                                              "ECCURT": "as stored (A)"},
                          device_turns=dict(zip(device.f_coils["labels"],
                                                (float(x) for x in device.f_coils["turns"]))),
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
            t.meta.update(quantity="tan", er_corrected=bool(er_corrected),
                          coefficients_absent_taken_as_0=[f"A{i}GAM" for i in (5, 6, 7) if co[i] is None])
            out.tables[g] = t
        else:
            raise ValueError(f"unknown group {g!r}")
    return out
