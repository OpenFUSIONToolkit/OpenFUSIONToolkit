#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Osborne p-file of a kinetic fit: writer, reader and the kinetic profiles the fit used

An Osborne p-file holds one-dimensional kinetic profiles on the normalized poloidal flux ``psinorm``.  Each block is
a header line ``<n> psinorm <key>(<units>) d<key>/dpsiN`` followed by ``n`` rows ``psinorm value derivative``,
each number written with ``%f`` (six decimals); the block ``<n> N Z A of ION SPECIES`` (atomic number, charge and
mass number of each ion species, in the order impurities, main ion, beam ion) is always the last block.

Units of the blocks written here (:data:`PFILE_UNITS`): densities ``ne``, ``ni``, ``nb``, ``nz1`` in 10^20/m^3,
temperatures ``te``, ``ti`` in keV (written ``KeV``), pressures ``pb``, ``ptot`` in kPa (written ``KPa``).

:func:`write_pfile` and :func:`read_pfile` are the format; :func:`fit_profile_blocks` evaluates the kinetic profiles
a fit used for its pressure, exactly as the fit's assembly (:func:`.current_model.assemble`) evaluates them: the
kinetic inputs at the fit's temperature factor ``s_temp``, on the fit's own psi_N <-> rho_tor,norm map and
placement, and the fast-ion pressure times ``s_pfast``.  The pressure factor ``s_press`` (the pressure of the force
balance is ``s_press`` times this kinetic pressure) is NOT applied to any block; the caller records it.  Nothing is
smoothed, clipped or extrapolated: a point outside the inputs' coverage is refused by the inputs themselves.
'''
from collections import OrderedDict

import numpy as np

from .current_model import _placed, full_params, kinetics_at
from .kinetics import PSI_N_KEPT

#: Units of the p-file blocks written here, in the order they are written.
PFILE_UNITS = OrderedDict([("ne", "10^20/m^3"), ("te", "KeV"), ("ni", "10^20/m^3"), ("ti", "KeV"),
                           ("nb", "10^20/m^3"), ("pb", "KPa"), ("ptot", "KPa"), ("nz1", "10^20/m^3")])
#: Largest change of one number by the format: half a unit of the sixth decimal of ``%f``, with a margin of 1e-6 of it
#: for the binary representation of the decimals read back.
FORMAT_ROUNDING = 5.0e-7 * (1.0 + 1e-6)
#: Header of the ion-species block (always the last block).
SPECIES_HEADER = "N Z A of ION SPECIES"
#: SI value times this factor = the value in the p-file's unit (m^-3 -> 10^20/m^3, eV -> keV, Pa -> kPa).
SI_TO_PFILE = dict(ne=1e-20, te=1e-3, ni=1e-20, ti=1e-3, nb=1e-20, pb=1e-3, ptot=1e-3, nz1=1e-20)
#: What each block holds (record text).
BLOCK_STATES = dict(
    ne="electron density of the fit's kinetic inputs",
    te="electron temperature of the fit's kinetic inputs at the fitted temperature factor s_temp",
    ni="thermal main-ion density of the fit's kinetic inputs",
    ti="ion temperature of the fit's kinetic inputs at the fitted temperature factor s_temp",
    nb="fast-ion density of the fit's kinetic inputs (the fast-ion model's density; s_pfast not applied)",
    pb="fast-ion pressure of the fit's fast-ion model times s_pfast (the fast-ion pressure of the fit's kinetic "
       "pressure)",
    ptot="kinetic pressure the fit used: e (ne Te + (ni + nz1) Ti) + pb, WITHOUT the pressure factor s_press (the "
         "force balance's pressure, the g-file's PRES, is s_press times this, plus nothing else)",
    nz1="impurity density of the fit's kinetic inputs (the impurity of the species block's first row)")
#: How the derivative column is computed.
DERIVATIVE_RULE = ("numpy.gradient of the written value (file units) on the file's psinorm column: second-order "
                   "central differences inside, first-order one-sided at the two ends")


def _row(a, b, c):
    return f" {a:f}   {b:f}   {c:f}\n"


def write_pfile(filename, blocks, species=None):
    '''Write an Osborne p-file.

    @param filename Output path
    @param blocks Sequence of ``(key, psinorm, value, derivative)`` in the file's units, written in this order;
    ``key`` one of :data:`PFILE_UNITS` (its units are written in the header); every array finite and of one length
    (at least 2), ``psinorm`` increasing
    @param species Rows ``(N, Z, A)`` of the ion-species block (impurities, main ion, beam ion), written last; None:
    no species block
    @result ``{"blocks": [keys], "n": [lengths], "species_rows": n or 0}``
    '''
    lines, keys, sizes = [], [], []
    for key, x, v, d in blocks:
        if key not in PFILE_UNITS:
            raise ValueError(f"p-file block {key!r}: not one of {list(PFILE_UNITS)}")
        if key in keys:
            raise ValueError(f"p-file block {key!r} given twice")
        x, v, d = (np.asarray(a, dtype=float) for a in (x, v, d))
        if x.ndim != 1 or x.size < 2 or v.shape != x.shape or d.shape != x.shape:
            raise ValueError(f"p-file block {key!r}: psinorm, value and derivative must be 1-D of one length >= 2")
        if not (np.all(np.isfinite(x)) and np.all(np.isfinite(v)) and np.all(np.isfinite(d))):
            raise ValueError(f"p-file block {key!r}: non-finite values")
        if np.any(np.diff(x) <= 0.0):
            raise ValueError(f"p-file block {key!r}: psinorm must increase")
        lines.append(f"{x.size} psinorm {key}({PFILE_UNITS[key]}) d{key}/dpsiN\n")
        lines.extend(_row(a, b, c) for a, b, c in zip(x, v, d))
        keys.append(key)
        sizes.append(int(x.size))
    nsp = 0
    if species is not None:
        sp = np.asarray(species, dtype=float)
        if sp.ndim != 2 or sp.shape[1] != 3 or sp.shape[0] < 1 or not np.all(np.isfinite(sp)):
            raise ValueError("species: rows (N, Z, A) of finite numbers are required")
        lines.append(f"{sp.shape[0]} {SPECIES_HEADER}\n")
        lines.extend(_row(*r) for r in sp)
        nsp = int(sp.shape[0])
    with open(filename, "w") as fh:
        fh.writelines(lines)
    return {"blocks": keys, "n": sizes, "species_rows": nsp}


def read_pfile(filename):
    '''Read an Osborne p-file (any block names; the round-trip partner of :func:`write_pfile`).

    @result ``{"blocks": OrderedDict(key -> {"psinorm", "value", "derivative", "units", "derivative_label"}),
    "species": (n, 3) array of (N, Z, A) or None, "order": [block keys in file order, "N Z A" for the species]}``
    '''
    with open(filename) as fh:
        lines = fh.read().splitlines()
    blocks, species, order = OrderedDict(), None, []
    i = 0
    while i < len(lines):
        head = lines[i].strip()
        if not head:
            i += 1
            continue
        n = int(head.split()[0])
        rows = np.array([[float(t) for t in lines[i + 1 + j].split()[:3]] for j in range(n)], dtype=float)
        rows = rows.reshape(n, 3)
        if head.endswith(SPECIES_HEADER):
            species = rows
            order.append("N Z A")
        else:
            tok = head.split(None, 3)
            if len(tok) < 3 or tok[1] != "psinorm" or "(" not in tok[2] or not tok[2].endswith(")"):
                raise ValueError(f"p-file {filename}: unreadable block header {head!r}")
            key, units = tok[2][:-1].split("(", 1)
            blocks[key] = dict(psinorm=rows[:, 0], value=rows[:, 1], derivative=rows[:, 2], units=units,
                               derivative_label=tok[3] if len(tok) > 3 else "")
            order.append(key)
        i += 1 + n
    return {"blocks": blocks, "species": species, "order": order}


def fit_profile_blocks(kin, src, lag, params, psi_n):
    '''The kinetic profiles a fit used for its pressure, in SI units, at the surfaces ``psi_n`` (psi_N of the fit's
    equilibrium), evaluated as :func:`.current_model.assemble` evaluates them.

    @param kin The fit's kinetic inputs (:class:`.kinetics.KineticInputs`) BEFORE the temperature factor (it is
    applied here, :func:`.current_model.kinetics_at`)
    @param src The fit's sources (``p_fast_at``)
    @param lag The geometry inputs the fit's final assembly was evaluated on (``ConsistentResult.lag``): its
    ``rho_map`` and, when present, its ``placement``
    @param params The fit's parameters (``s_temp``, ``s_pfast``; ``s_press`` is not applied)
    @param psi_n Surfaces [psi_N]
    @result ``{"ne", "te", "ni", "ti", "nb", "nz1", "pb", "ptot"}`` [m^-3, eV, Pa] (``nb`` and ``nz1`` only when the
    inputs hold them; ``ptot`` is the inputs' own thermal pressure plus ``pb``) and ``"rho"``, the rho_tor,norm of the
    surfaces from the fit's map
    '''
    p = full_params(params)
    k = kinetics_at(kin, p)
    x = np.asarray(psi_n, dtype=float)
    rho = lag["rho_map"].rho_of_psin(x)
    pl = lag.get("placement")
    if pl is None and _placed(k):
        pl = PSI_N_KEPT     # the fit kept psi_N (placement fallback): the geometry holds no placement
    prof = k.profiles_at(psi_n=x, rho=rho) if pl is None else k.profiles_at(psi_n=x, rho=rho, x_map=pl)
    pth = k.thermal_pressure_at(psi_n=x, rho=rho) if pl is None else k.thermal_pressure_at(psi_n=x, rho=rho, x_map=pl)
    pb = p["s_pfast"] * np.asarray(src.p_fast_at(x, rho=rho), dtype=float)
    out = dict(ne=prof["ne"], te=prof["te"], ni=prof["ni"], ti=prof["ti"], nb=prof.get("n_fast"),
               nz1=prof.get("nimp"), pb=pb, ptot=np.asarray(pth, dtype=float) + pb)
    # a quantity the inputs do not hold (no fast-ion density, no impurity density) is left out, never filled in
    out = {kk: np.asarray(v, dtype=float) for kk, v in out.items() if v is not None}
    out["rho"] = np.asarray(rho, dtype=float)
    return out


def pfile_blocks(profiles, psinorm):
    '''``(key, psinorm, value, derivative)`` blocks in the file's units and order (:data:`PFILE_UNITS`) from SI
    profiles (:func:`fit_profile_blocks`) on the file's ``psinorm`` column; derivative: :data:`DERIVATIVE_RULE`.'''
    x = np.asarray(psinorm, dtype=float)
    out = []
    for key in PFILE_UNITS:
        if key not in profiles:
            continue
        v = np.asarray(profiles[key], dtype=float) * SI_TO_PFILE[key]
        out.append((key, x, v, np.gradient(v, x)))
    return out


def precision_record(blocks):
    '''Per block, what the six decimals of ``%f`` keep: the largest absolute rounding (5e-7 at most), the smallest
    nonzero magnitude written, and the number of points whose value or derivative changes by more than 1e-4 of its
    own magnitude when rounded to six decimals (a record only).'''
    out = {}
    for key, _, v, d in blocks:
        r = {}
        for name, a in (("value", np.asarray(v, float)), ("derivative", np.asarray(d, float))):
            rounded = np.round(a, 6)
            err = np.abs(rounded - a)
            mag = np.abs(a)
            big = mag > 0
            rel = np.zeros_like(a)
            rel[big] = err[big] / mag[big]
            r[name] = dict(max_abs_rounding=float(err.max()), min_abs_nonzero=(float(mag[big].min()) if big.any()
                                                                                 else None),
                           n_rel_rounding_above_1e_4=int(np.count_nonzero(rel > 1e-4)),
                           n_written_as_zero=int(np.count_nonzero(big & (rounded == 0.0))))
        out[key] = r
    return out
