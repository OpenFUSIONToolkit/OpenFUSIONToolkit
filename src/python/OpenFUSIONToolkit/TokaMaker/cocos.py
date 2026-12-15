#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! COCOS sign conventions for gEQDSK (g-file) data: table, conversion, identification and checks

All COCOS rules used by TokaMaker's g-file tools live in this module. They follow O. Sauter and S. Yu. Medvedev,
"Tokamak coordinate conventions: COCOS", Comput. Phys. Commun. 184 (2013) 293 (Table I and Eqs. 14 and 23).

The functions act on the plain dict of a g-file, as returned by `eqdsk._read_geqdsk` (upper-case keys such as
`SIMAG`, `PSIRZ`, `FPOL`) or by `util.read_eqdsk` (lower-case keys such as `psimag`, `psirz`, `fpol`).

TokaMaker writes its native g-file in COCOS 7 (\f$\psi\f$ per radian, decreasing outward for \f$I_p > 0\f$, with
\f$(R,\phi,Z)\f$ right-handed). The solver requires \f$I_p > 0\f$; a state with \f$I_p < 0\f$ is obtained with
`reverse_ip`.

Dependencies: numpy.

@date December 2026
@ingroup doxy_oft_python
'''

import os
import re
import stat
import tempfile

import numpy as np


# ---------------------------------------------------------------------------
# Table I
# ---------------------------------------------------------------------------

#: Valid COCOS indices
COCOS_INDICES = tuple(list(range(1, 9)) + list(range(11, 19)))

# O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. 184 (2013) 293, Table I:
#   base  sigma_Bp  sigma_RphiZ  sigma_rhothetaphi
#    1       +1         +1             +1
#    2       +1         -1             +1
#    3       -1         +1             -1
#    4       -1         -1             -1
#    5       +1         +1             -1
#    6       +1         -1             -1
#    7       -1         +1             +1
#    8       -1         -1             +1
# exp_Bp = 0 for 1-8 (psi per radian) and 1 for 11-18 (psi per full turn)


def cocos_params(cocos_index):
    r'''! Return the COCOS sign and exponent parameters for a given COCOS index

    - `sigma_Bp`: +1 if \f$\psi\f$ increases outward for \f$I_p > 0\f$ (in the COCOS's own \f$\phi\f$)
    - `sigma_RpZ`: +1 if \f$(R,\phi,Z)\f$ is right-handed (odd COCOS, \f$\phi\f$ counter-clockwise from above),
      -1 if \f$(R,Z,\phi)\f$ is (even COCOS)
    - `sigma_rhotp`: +1 if \f$(\rho,\theta,\phi)\f$ is right-handed, -1 if \f$(\rho,\phi,\theta)\f$ is;
      \f$\mathrm{sign}(q) = \sigma_{\rho\theta\phi}\,\mathrm{sign}(I_p B_0)\f$
    - `exp_Bp`: 0 if \f$\psi\f$ is per radian (1-8), 1 if per full turn (11-18)

    @param cocos_index COCOS convention index (1-8 or 11-18)
    @result Dict with keys `sigma_Bp`, `sigma_RpZ`, `sigma_rhotp`, `exp_Bp`
    '''
    if isinstance(cocos_index, (bool, np.bool_)) or int(cocos_index) != cocos_index:
        raise ValueError(f"Invalid COCOS index: {cocos_index}")
    cocos_index = int(cocos_index)
    if cocos_index not in COCOS_INDICES:
        raise ValueError(f"Invalid COCOS index: {cocos_index}")

    exp_Bp = 0 if cocos_index < 10 else 1
    base = cocos_index if cocos_index < 10 else cocos_index - 10

    sigma_Bp = +1 if base in (1, 2, 5, 6) else -1
    sigma_RpZ = +1 if base in (1, 3, 5, 7) else -1
    sigma_rhotp = +1 if base in (1, 2, 7, 8) else -1

    return {
        "sigma_Bp": sigma_Bp,
        "sigma_RpZ": sigma_RpZ,
        "sigma_rhotp": sigma_rhotp,
        "exp_Bp": exp_Bp,
    }


# ---------------------------------------------------------------------------
# Transform
# ---------------------------------------------------------------------------

_KEEP_OPTIONS = ("lab", "numeric_signs")


def _transform_signs(cocos_in, cocos_out, keep):
    r'''! Signs and the \f$2\pi\f$ exponent of a COCOS transform (exact integers)

    @param cocos_in COCOS index of the input
    @param cocos_out COCOS index of the output
    @param keep `"lab"` or `"numeric_signs"`, see `transform_factors`
    @result Dict of integer signs with keys `PSI`, `dPSI`, `F`, `IP`, `Q`, `BP` and the exponent `exp_Bp`
    '''
    if keep not in _KEEP_OPTIONS:
        raise ValueError(f"keep must be one of {_KEEP_OPTIONS}, got {keep!r}")
    cc_in = cocos_params(cocos_in)
    cc_out = cocos_params(cocos_out)
    s_Bp = cc_out["sigma_Bp"] * cc_in["sigma_Bp"]
    s_RpZ = cc_out["sigma_RpZ"] * cc_in["sigma_RpZ"]
    s_rhotp = cc_out["sigma_rhotp"] * cc_in["sigma_rhotp"]
    exp_eff = cc_out["exp_Bp"] - cc_in["exp_Bp"]
    # keep="lab": Ip and B0 keep their physical direction, so their numerical signs follow phi
    # keep="numeric_signs": Ip and B0 keep their numerical signs (a mirror of the state in phi when phi flips)
    s_Ip = s_RpZ if keep == "lab" else 1
    s_B0 = s_RpZ if keep == "lab" else 1
    return {
        "PSI": s_Ip * s_Bp,
        "dPSI": s_Ip * s_Bp,
        "F": s_B0,
        "IP": s_Ip,
        "Q": s_Ip * s_B0 * s_rhotp,
        "BP": s_Ip * s_rhotp,
        "exp_Bp": exp_eff,
    }


def transform_factors(cocos_in, cocos_out, *, keep="lab"):
    r'''! Multipliers that convert g-file quantities from `cocos_in` to `cocos_out`

    Sauter and Medvedev (2013), Eqs. 14 and 23, with \f$\sigma_{Ip,eff}\f$ and \f$\sigma_{B0,eff}\f$ set by `keep`:
    - `keep="lab"`: the physical directions of \f$I_p\f$ and \f$B_0\f$ are kept, so
      \f$\sigma_{Ip,eff} = \sigma_{B0,eff} = \sigma_{R\phi Z,in}\sigma_{R\phi Z,out}\f$ (as OMAS `cocos_transform`);
    - `keep="numeric_signs"`: the numerical signs of \f$I_p\f$ and \f$B_0\f$ are kept,
      \f$\sigma_{Ip,eff} = \sigma_{B0,eff} = 1\f$. When \f$\phi\f$ changes direction this mirrors the state.

    Keys of the result:
    - `PSI`: \f$\psi\f$ (`SIMAG`, `SIBRY`, `PSIRZ`), \f$\pm(2\pi)^{e}\f$
    - `dPSI`: derivatives with respect to \f$\psi\f$ (`PPRIME`, `FFPRIM`, `PWPRIM`), \f$\pm(2\pi)^{-e}\f$
    - `F`: \f$F\f$ and \f$B_0\f$ (`FPOL`, `BCENTR`), \f$\pm 1\f$
    - `IP`: \f$I_p\f$ (`CURRENT`), \f$\pm 1\f$
    - `Q`: \f$q\f$ (`QPSI`), \f$\pm 1\f$
    - `BP`: the poloidal field component along \f$\hat{\theta}\f$, \f$\pm 1\f$ (OMAS `BP`); the cylindrical
      components \f$B_R\f$, \f$B_Z\f$ are multiplied by `IP` times the change of \f$\phi\f$ direction, which is 1
      for `keep="lab"`
    - `exp_Bp`: the exponent \f$e = e_{Bp,out} - e_{Bp,in}\f$ of the \f$2\pi\f$ factor (-1, 0 or 1)

    @param cocos_in COCOS index of the input
    @param cocos_out COCOS index of the output
    @param keep `"lab"` (default) or `"numeric_signs"`
    @result Dict of multipliers
    '''
    s = _transform_signs(cocos_in, cocos_out, keep)
    twopi_exp = (2.0 * np.pi) ** s["exp_Bp"]
    return {
        "PSI": s["PSI"] * twopi_exp,
        "dPSI": s["dPSI"] / twopi_exp,
        "F": s["F"],
        "IP": s["IP"],
        "Q": s["Q"],
        "BP": s["BP"],
        "exp_Bp": s["exp_Bp"],
    }


# Quantity class of each g-file key, for both key styles (`_read_geqdsk` and `util.read_eqdsk`)
_KEY_CLASS = {
    "SIMAG": "PSI", "SIBRY": "PSI", "PSIRZ": "PSI",
    "PPRIME": "dPSI", "FFPRIM": "dPSI", "PWPRIM": "dPSI",
    "FPOL": "F", "BCENTR": "F",
    "CURRENT": "IP",
    "QPSI": "Q",
    "psimag": "PSI", "psibry": "PSI", "psirz": "PSI",
    "pprime": "dPSI", "ffprim": "dPSI",
    "fpol": "F", "bcentr": "F",
    "ip": "IP",
    "qpsi": "Q",
}

# Canonical names, for the checks
_ALIASES = {
    "SIMAG": ("SIMAG", "psimag"), "SIBRY": ("SIBRY", "psibry"), "PSIRZ": ("PSIRZ", "psirz"),
    "PPRIME": ("PPRIME", "pprime"), "FFPRIM": ("FFPRIM", "ffprim"), "PRES": ("PRES", "pres"),
    "FPOL": ("FPOL", "fpol"), "BCENTR": ("BCENTR", "bcentr"), "CURRENT": ("CURRENT", "ip"),
    "QPSI": ("QPSI", "qpsi"),
}


def _get(fields, name):
    r'''! Look up a g-file field under either key style

    @param fields Dict of g-file fields (`_read_geqdsk` or `util.read_eqdsk` keys)
    @param name Canonical (upper-case) field name, a key of `_ALIASES`
    @result The field's value
    '''
    for key in _ALIASES[name]:
        if key in fields:
            return fields[key]
    raise KeyError(f"g-file field {name} (or {'/'.join(_ALIASES[name][1:])}) not found")


def _scale(value, sign, exp):
    r'''! Multiply by `sign` * (2 pi)**exp with one rounding (exact when exp == 0)

    @param value Scalar or array (an array is copied, never modified)
    @param sign +1 or -1
    @param exp Exponent of \f$2\pi\f$: -1, 0 or 1
    @result Scaled value
    '''
    if isinstance(value, np.ndarray):
        value = value.copy()
    if exp == 0:
        return value * sign if sign != 1 else value
    if exp > 0:
        return value * (sign * 2.0 * np.pi)
    return value / (sign * 2.0 * np.pi)


def _copy_fields(fields):
    r'''! Copy a dict of g-file fields (arrays are copied, scalars shared)

    @param fields Dict of g-file fields
    @result New dict
    '''
    return {k: (v.copy() if isinstance(v, np.ndarray) else v) for k, v in fields.items()}


def convert_geqdsk(fields, cocos_in, cocos_out, *, keep="lab"):
    r'''! Convert the raw dict of a g-file from `cocos_in` to `cocos_out`

    \f$\psi\f$ (`SIMAG`, `SIBRY`, `PSIRZ`) is multiplied by the `PSI` factor of `transform_factors`, the
    \f$\psi\f$ derivatives (`PPRIME`, `FFPRIM`, `PWPRIM`) by `dPSI`, `FPOL` and `BCENTR` by `F`, `CURRENT` by
    `IP` and `QPSI` by `Q`. Every other entry is copied. Sign changes are exact; a \f$2\pi\f$ factor is applied as
    one multiplication (\f$\times 2\pi\f$) or one division (\f$/2\pi\f$), so converting there and back restores
    each value to within one unit in the last place.

    @param fields Dict of g-file fields (`_read_geqdsk` or `util.read_eqdsk` keys); not modified
    @param cocos_in COCOS index of `fields`
    @param cocos_out COCOS index of the result
    @param keep `"lab"` (default) or `"numeric_signs"`, see `transform_factors`
    @result New dict
    '''
    s = _transform_signs(cocos_in, cocos_out, keep)
    out = _copy_fields(fields)
    for key, cls in _KEY_CLASS.items():
        if key not in out:
            continue
        if cls == "PSI":
            out[key] = _scale(out[key], s["PSI"], s["exp_Bp"])
        elif cls == "dPSI":
            out[key] = _scale(out[key], s["dPSI"], -s["exp_Bp"])
        else:
            out[key] = _scale(out[key], s[cls], 0)
    return out


def _reverse(fields, classes):
    r'''! Negate every field of the given quantity classes

    @param fields Dict of g-file fields; not modified
    @param classes Quantity classes to negate (values of `_KEY_CLASS`, e.g. `("F", "Q")`)
    @result New dict
    '''
    out = _copy_fields(fields)
    for key, cls in _KEY_CLASS.items():
        if key in out and cls in classes:
            out[key] = _scale(out[key], -1, 0)
    return out


def reverse_ip(fields):
    r'''! The mirror state with the plasma current reversed, in the same COCOS

    Negates \f$\psi\f$ (`SIMAG`, `SIBRY`, `PSIRZ`), `PPRIME`, `FFPRIM`, `PWPRIM`, `CURRENT` and `QPSI`. The
    toroidal field is unchanged.

    @param fields Dict of g-file fields; not modified
    @result New dict
    '''
    return _reverse(fields, ("PSI", "dPSI", "IP", "Q"))


def reverse_bt(fields):
    r'''! The mirror state with the toroidal field reversed, in the same COCOS

    Negates `FPOL`, `BCENTR` and `QPSI`. The plasma current and \f$\psi\f$ are unchanged.

    @param fields Dict of g-file fields; not modified
    @result New dict
    '''
    return _reverse(fields, ("F", "Q"))


# ---------------------------------------------------------------------------
# Identification and checks
# ---------------------------------------------------------------------------

def _nonzero_sign(value, name):
    r'''! Sign of a scalar that must be nonzero

    @param value Scalar
    @param name Name used in the error message
    @result +1 or -1; raises `ValueError` if `value` is zero (or NaN)
    '''
    s = int(np.sign(value))
    if s == 0:
        raise ValueError(f"{name} is zero; its sign is needed")
    return s


def _q_sign(qpsi):
    r'''! The single sign of the nonzero values of \f$q\f$

    @param qpsi `QPSI` profile
    @result +1 or -1; raises `ValueError` if the nonzero values do not share one sign
    '''
    q = np.asarray(qpsi, dtype=float)
    signs = np.unique(np.sign(q[q != 0.0]))
    if len(signs) != 1:
        raise ValueError("QPSI has no single sign")
    return int(signs[0])


def _b0_sign(fields):
    r'''! Sign of the toroidal field: `BCENTR`, or `FPOL` at the boundary if `BCENTR` is zero

    @param fields Dict of g-file fields
    @result +1 or -1; raises `ValueError` if both are zero
    '''
    b0 = float(_get(fields, "BCENTR"))
    if b0 != 0.0:
        return int(np.sign(b0))
    return _nonzero_sign(np.asarray(_get(fields, "FPOL"))[-1], "BCENTR and FPOL at the boundary")


def identify_cocos(fields, *, odd_phi, psi_per_radian):
    r'''! Identify the COCOS index of a g-file from its signs

    The direction of \f$\psi\f$ (`SIBRY` - `SIMAG`), the signs of `CURRENT`, `BCENTR` and `QPSI` fix
    \f$\sigma_{Bp}\f$ and \f$\sigma_{\rho\theta\phi}\f$. The handedness of \f$\phi\f$ and the \f$2\pi\f$ factor of
    \f$\psi\f$ cannot be read from a file and must be stated by the caller.

    @param fields Dict of g-file fields
    @param odd_phi `True` if \f$\phi\f$ is counter-clockwise seen from above, i.e. \f$(R,\phi,Z)\f$ right-handed
                   (odd COCOS); `False` for \f$(R,Z,\phi)\f$ right-handed (even COCOS)
    @param psi_per_radian `True` if \f$\psi\f$ is per radian (COCOS 1-8), `False` if per full turn (11-18)
    @result COCOS index
    '''
    s_ip = _nonzero_sign(float(_get(fields, "CURRENT")), "CURRENT")
    s_dpsi = _nonzero_sign(float(_get(fields, "SIBRY")) - float(_get(fields, "SIMAG")), "SIBRY - SIMAG")
    s_q = _q_sign(_get(fields, "QPSI"))
    s_b0 = _b0_sign(fields)
    want = {
        "sigma_Bp": s_dpsi * s_ip,
        "sigma_RpZ": +1 if odd_phi else -1,
        "sigma_rhotp": s_q * s_ip * s_b0,
        "exp_Bp": 0 if psi_per_radian else 1,
    }
    for index in COCOS_INDICES:
        if cocos_params(index) == want:
            return index
    raise RuntimeError("no COCOS index matches")  # unreachable: Table I covers every sign combination


def _derivative_sign_problem(name, deriv, values, psi):
    r'''! Sign check of a tabulated derivative against the numerical derivative of its profile

    @param name Field name used in the message (`PPRIME` or `FFPRIM`)
    @param deriv Tabulated derivative with respect to \f$\psi\f$
    @param values Profile whose derivative `deriv` should be (same length as `psi`)
    @param psi \f$\psi\f$ grid of the profiles
    @result Message if the two have opposite signs on the whole (a negative dot product), else `None`
    '''
    deriv = np.asarray(deriv, dtype=float)
    num = np.gradient(np.asarray(values, dtype=float), psi)
    if not (np.any(deriv) and np.any(num)):
        return None
    if np.dot(deriv, num) < 0.0:
        return (f"{name} has the opposite sign to the numerical derivative of its profile with respect to the "
                f"file's psi")
    return None


def check_cocos(fields, cocos):
    r'''! Check the signs of a g-file against a stated COCOS index

    Checks:
    - the direction of \f$\psi\f$: \f$\mathrm{sign}(\psi_{bry} - \psi_{axis}) = \sigma_{Bp}\,\mathrm{sign}(I_p)\f$;
    - the sign of \f$q\f$: \f$\mathrm{sign}(q) = \sigma_{\rho\theta\phi}\,\mathrm{sign}(I_p B_0)\f$;
    - `PPRIME` and `FFPRIM` against the numerical \f$dP/d\psi\f$ and \f$d(F^2/2)/d\psi\f$ of `PRES` and `FPOL`.

    The handedness of \f$\phi\f$ and the \f$2\pi\f$ factor cannot be checked from the file.

    @param fields Dict of g-file fields
    @param cocos Stated COCOS index
    @result List of messages, empty if every check passes
    '''
    cc = cocos_params(cocos)
    problems = []
    ip = float(_get(fields, "CURRENT"))
    simag = float(_get(fields, "SIMAG"))
    sibry = float(_get(fields, "SIBRY"))
    s_ip = int(np.sign(ip))
    s_dpsi = int(np.sign(sibry - simag))
    if s_ip == 0 or s_dpsi == 0:
        problems.append("CURRENT or SIBRY - SIMAG is zero; the psi direction cannot be checked")
    elif s_dpsi != cc["sigma_Bp"] * s_ip:
        problems.append(
            f"psi {'increases' if s_dpsi > 0 else 'decreases'} outward with CURRENT "
            f"{'> 0' if s_ip > 0 else '< 0'}, but COCOS {cocos} has sigma_Bp = {cc['sigma_Bp']:+d}")
    try:
        s_q = _q_sign(_get(fields, "QPSI"))
        s_b0 = _b0_sign(fields)
    except ValueError as err:
        problems.append(f"q sign not checked: {err}")
    else:
        if s_ip != 0 and s_q != cc["sigma_rhotp"] * s_ip * s_b0:
            problems.append(
                f"sign(q) = {s_q:+d} with sign(Ip * B0) = {s_ip * s_b0:+d}, but COCOS {cocos} has "
                f"sigma_rhotp = {cc['sigma_rhotp']:+d}")
    fpol = np.asarray(_get(fields, "FPOL"), dtype=float)
    if sibry != simag:
        psi = np.linspace(simag, sibry, len(fpol))
        for msg in (
            _derivative_sign_problem("PPRIME", _get(fields, "PPRIME"), _get(fields, "PRES"), psi),
            _derivative_sign_problem("FFPRIM", _get(fields, "FFPRIM"), 0.5 * fpol ** 2, psi),
        ):
            if msg is not None:
                problems.append(msg)
    return problems


# ---------------------------------------------------------------------------
# Native writer output -> any COCOS (text edit of the written file)
# ---------------------------------------------------------------------------

NATIVE_COCOS = 7

_WIDTH = 16
# Scalar positions in the 20-value header block that hold converted quantities
_SCALAR_SLOTS = {7: "SIMAG", 8: "SIBRY", 9: "BCENTR", 10: "CURRENT", 11: "SIMAG", 17: "SIBRY"}
_NUM_RE = re.compile(r"^([-+]?)(\d)\.(\d+)([EeDd])([-+]\d+)$")


def _writer_plan(cocos=NATIVE_COCOS, ip_sign=1, keep=None):
    r'''! How `save_eqdsk` produces a file in `cocos` (checks the arguments)

    The native writer's file is final for COCOS 7 with \f$I_p > 0\f$, and for `cocos=2` with \f$I_p > 0\f$
    and `keep` either `None` or `"numeric_signs"` (the native writer's own `cocos=2` option, which negates
    \f$\psi\f$, \f$P'\f$ and \f$FF'\f$ and nothing else). Every other request is converted from the native COCOS 7
    file in Python.

    @param cocos Requested COCOS index (an integral float such as `2.0` is accepted)
    @param ip_sign +1, or -1 for the mirror state with \f$I_p < 0\f$ (`reverse_ip`)
    @param keep `None`, `"lab"` or `"numeric_signs"` (see `transform_factors`); `None` means `"lab"`, except
                for `cocos=2` with `ip_sign=+1`, which keeps the output of the native writer's `cocos=2` option
    @result (`fortran_cocos`, `keep`): the COCOS index (an `int`) for the native writer, and the conversion
            rule for the Python step, `None` when the native writer's file is final
    '''
    cocos_params(cocos)
    cocos = int(cocos)
    if ip_sign not in (1, -1):
        raise ValueError(f"ip_sign must be +1 or -1, got {ip_sign!r}")
    if keep is not None and keep not in _KEEP_OPTIONS:
        raise ValueError(f"keep must be None or one of {_KEEP_OPTIONS}, got {keep!r}")
    if ip_sign == 1:
        if cocos == NATIVE_COCOS:
            return NATIVE_COCOS, None
        if cocos == 2 and keep in (None, "numeric_signs"):
            return 2, None
    return NATIVE_COCOS, ("lab" if keep is None else keep)


def _format_like(template, value):
    r'''! Format `value` in the fixed-width style of the field `template` (Fortran 0.ddd or C d.ddd)

    @param template A 16-character number field of the file, whose style (leading digit, number of digits,
                    exponent character) is copied
    @param value Value to format
    @result 16-character field
    '''
    m = _NUM_RE.match(template.strip())
    if m is None:
        raise ValueError(f"unrecognized g-file number {template!r}")
    lead, ndig, echar = m.group(2), len(m.group(3)), m.group(4)
    sign = "-" if value < 0.0 else ""
    a = abs(float(value))
    if lead == "0":
        # Fortran E format: 0.ddddddddd E+xx, ndig significant digits
        if a == 0.0:
            mant, exp = "0" * ndig, 0
        else:
            s = f"{a:.{ndig - 1}e}"
            d, e = s.split("e")
            mant, exp = d.replace(".", ""), int(e) + 1
        text = f"{sign}0.{mant}{echar}{'-' if exp < 0 else '+'}{abs(exp):02d}"
    else:
        s = f"{a:.{ndig}e}"
        d, e = s.split("e")
        exp = int(e)
        text = f"{sign}{d}{echar}{'-' if exp < 0 else '+'}{abs(exp):02d}"
    if len(text) > _WIDTH:
        raise ValueError(f"{value!r} does not fit a {_WIDTH}-character g-file field")
    return text.rjust(_WIDTH)


def _negate_text(field):
    r'''! Negate a fixed-width number by editing its sign character (zero is left as it is)

    @param field A 16-character number field
    @result The negated field, of the same width
    '''
    stripped = field.strip()
    if float(stripped.replace("D", "E").replace("d", "e")) == 0.0:
        return field
    i = len(field) - len(field.lstrip())
    if field[i] == "-":
        return field[:i] + " " + field[i + 1:]
    if field[i] == "+":
        return field[:i] + "-" + field[i + 1:]
    if i == 0:
        raise ValueError(f"no room for a sign in g-file field {field!r}")
    return field[:i - 1] + "-" + field[i:]


def _gfile_layout(lines):
    r'''! Line positions of the converted blocks of a g-file with packed PSIRZ (as TokaMaker writes)

    @param lines Lines of the file, without line endings
    @result Dict of (first line, number of values) for `SCALARS`, `FPOL`, `PRES`, `FFPRIM`, `PPRIME`, `PSIRZ`
            and `QPSI`
    '''
    # Fixed columns of the (a48,3i4) header: with nz >= 1000 the numbers run together (nr=65 and nz=1000 give
    # '  65' and '1000' as one token)
    try:
        nw, nh = int(lines[0][52:56]), int(lines[0][56:60])
    except ValueError:
        raise ValueError(f"g-file header {lines[0]!r} does not have the (a48,3i4) layout") from None
    nl_nw = -(-nw // 5)
    start = 1
    layout = {"SCALARS": (start, 20)}
    start += 4
    for name in ("FPOL", "PRES", "FFPRIM", "PPRIME"):
        layout[name] = (start, nw)
        start += nl_nw
    layout["PSIRZ"] = (start, nw * nh)
    start += -(-(nw * nh) // 5)
    layout["QPSI"] = (start, nw)
    return layout


def _edit_fields(lines, start, count, edit):
    r'''! Apply `edit` to each 16-character field of a block of five values per line, in place

    @param lines Lines of the file, without line endings; modified in place
    @param start Index of the block's first line
    @param count Number of values in the block
    @param edit Function (index in the block, field) returning the new field
    '''
    for k in range(count):
        row = start + k // 5
        col = _WIDTH * (k % 5)
        line = lines[row]
        field = line[col:col + _WIDTH]
        if len(field) != _WIDTH:
            raise ValueError(f"g-file line {row + 1} is shorter than expected")
        new = edit(k, field)
        if new != field:
            lines[row] = line[:col] + new + line[col + _WIDTH:]


def _convert_text(text, signs):
    r'''! Apply the class signs (and the 2 pi exponent) of `signs` to the text of a g-file

    @param text Text of a g-file with packed PSIRZ (as TokaMaker writes)
    @param signs Dict of signs and `exp_Bp`, as from `_transform_signs`
    @result Converted text; line endings and every unconverted byte are kept
    '''
    lines = text.splitlines(keepends=True)
    body = [ln.rstrip("\r\n") for ln in lines]
    ends = [ln[len(b):] for ln, b in zip(lines, body)]
    layout = _gfile_layout(body)
    exp = signs["exp_Bp"]

    def editor(cls):
        sign = signs[cls]
        e = exp if cls == "PSI" else (-exp if cls == "dPSI" else 0)

        def edit(_k, field):
            if e != 0:
                value = float(field.strip().replace("D", "E").replace("d", "e"))
                return _format_like(field, _scale(value, sign, e))
            return _negate_text(field) if sign == -1 else field
        return edit

    def scalar_edit(k, field):
        name = _SCALAR_SLOTS.get(k)
        if name is None:
            return field
        return editor(_KEY_CLASS[name])(k, field)

    _edit_fields(body, layout["SCALARS"][0], 20, scalar_edit)
    for name in ("FPOL", "FFPRIM", "PPRIME", "PSIRZ", "QPSI"):
        start, count = layout[name]
        _edit_fields(body, start, count, editor(_KEY_CLASS[name]))
    return "".join(b + e for b, e in zip(body, ends))


def _native_text_signs(cocos, ip_sign, keep):
    r'''! Signs that take a native (COCOS 7) file to `cocos`, after `reverse_ip` when `ip_sign=-1`

    @param cocos COCOS index of the result
    @param ip_sign +1, or -1 for the state with \f$I_p\f$ reversed
    @param keep `"lab"` or `"numeric_signs"`, see `transform_factors`
    @result Dict of signs and `exp_Bp`, as from `_transform_signs`
    '''
    s =_transform_signs(NATIVE_COCOS, cocos, keep)
    if ip_sign == -1:
        for cls in ("PSI", "dPSI", "IP", "Q"):
            s[cls] = -s[cls]
    return s


def _rewrite_native_geqdsk(filename, cocos, ip_sign=1, keep="lab"):
    r'''! Convert a g-file written natively by TokaMaker (COCOS 7) to `cocos`, in place

    Applies `reverse_ip` when `ip_sign=-1`, then `convert_geqdsk` from COCOS 7 to `cocos`. Sign changes are made
    by editing the sign character of each field, so every other byte of the file is unchanged; a \f$2\pi\f$ factor
    rewrites the affected numbers in the file's own number format. The result is read back and checked against
    the same conversion of the dict of the native file: equal for sign changes, and within half a unit of the
    last written digit where a \f$2\pi\f$ factor was applied.

    @param filename Path of the native g-file; replaced by the converted file only if the check passes (the
                    converted text is written to a temporary file in the same directory, checked, and moved onto
                    `filename`); if the check fails, `RuntimeError` is raised and `filename` is left unchanged
    @param cocos COCOS index of the result
    @param ip_sign +1, or -1 for the state with \f$I_p\f$ reversed
    @param keep `"lab"` or `"numeric_signs"`, see `transform_factors`
    '''
    from .eqdsk import _read_geqdsk

    with open(filename, "r") as fid:
        text = fid.read()
    native = _read_geqdsk(filename)
    signs = _native_text_signs(cocos, ip_sign, keep)
    new_text = _convert_text(text, signs)
    # Write next to the target, check, and only then replace the target (the same file system, so atomic)
    fd, tmp_path = tempfile.mkstemp(prefix=".cocos_", suffix=".tmp", dir=os.path.dirname(os.path.abspath(filename)))
    try:
        with os.fdopen(fd, "w") as fid:
            fid.write(new_text)
        expected = reverse_ip(native) if ip_sign == -1 else native
        _check_read_back(_read_geqdsk(tmp_path), convert_geqdsk(expected, NATIVE_COCOS, cocos, keep=keep),
                         signs["exp_Bp"], cocos)
        os.chmod(tmp_path, stat.S_IMODE(os.stat(filename).st_mode))
        os.replace(tmp_path, filename)
    except BaseException:
        try:
            os.remove(tmp_path)
        except OSError:
            pass
        raise


def _check_read_back(result, expected, exp, cocos):
    r'''! Check a converted g-file, read back, against the conversion of the native dict

    @param result Dict read back from the converted file
    @param expected `convert_geqdsk` of the native dict (after `reverse_ip` if requested)
    @param exp Exponent of the \f$2\pi\f$ factor applied to \f$\psi\f$
    @param cocos COCOS index of the result (for the message)
    '''
    for key in expected:
        a, b = np.asarray(result[key]), np.asarray(expected[key])
        cls = _KEY_CLASS.get(key)
        if exp != 0 and cls in ("PSI", "dPSI"):
            # E16.9 keeps 9 significant digits: half a unit of the 9th digit is at most 5e-9 of the value
            ok = np.all(np.abs(a - b) <= 5.0e-9 * np.abs(b) + np.finfo(float).tiny)
        else:
            ok = np.array_equal(a, b)
        if not ok:
            raise RuntimeError(f"COCOS {cocos} g-file read-back check failed for {key}")
