#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Directions of the plasma current and of the toroidal field: the map between a discharge and the solved frame

TokaMaker solves with a positive plasma current (the poloidal flux has its maximum on the magnetic axis) and carries
the sign of the vacuum toroidal field ``F0 = R0 B_phi`` through the solve.  Every discharge is therefore solved in the
POSITIVE-CURRENT FRAME: at ``|Ip|``, with ``F0`` of the discharge's own sign.  Reversing the plasma current is an exact
symmetry of the Grad-Shafranov problem (psi -> -psi, every toroidal current -> its negative, F unchanged), so a
discharge with ``Ip < 0`` is the mirror image of the same discharge with ``Ip > 0``: its poloidal-field inputs are
multiplied by ``s = sign(Ip)`` on the way in, its poloidal-field outputs by ``s`` on the way out, and the solver does
the same arithmetic for both.  The toroidal field needs no map: the solver keeps the sign of ``F0``.

Inputs (the lab frame, as a measurement set holds them):

* the toroidal angle ``phi`` is counter-clockwise seen from above, ``(R, phi, Z)`` right-handed;
* flux-loop fluxes (and the absolute flux offset), probe fields, coil currents and the plasma current are signed in
  the lab; the diamagnetic flux is signed with the toroidal field;
* MSE geometric coefficients in the IMAS order of :func:`.diagnostics.mse_from_field`; measured angles and the radial
  electric field are lab-signed and need no map.  The score evaluates the positive-current equilibrium with the field
  orientation ``(sign(Ip), 1)`` (:meth:`Orientation.mse_field_orientation`).

Outputs:

* coil and vertical-stability-coil currents are returned to the lab frame (:func:`to_lab`), and so is the loop
  voltage of a time series (:func:`loop_voltage_to_lab`);
* q is recorded as ``|q|`` with the helicity signs beside it (:meth:`Orientation.helicity`);
* a g-file is written by default in the convention of a facility's own reconstruction files
  (:func:`gfile_text_to_facility`): ``CURRENT``, ``BCENTR`` and ``FPOL`` signed in the lab, psi increasing outward for
  either current direction (``SIMAG < SIBRY``) with ``PPRIME`` and ``FFPRIM`` the derivatives with respect to that psi,
  and ``QPSI > 0``.  Only signs change: every other character of TokaMaker's own file is copied.

Every map with a factor ``+1`` returns an exact copy of its input, so a discharge with ``Ip > 0`` is mapped to exactly
the values it had before.  The module depends on numpy only and reads measurement sets by their attributes
(``groups``, ``measured``, ``valid``, ``meta``).

@authors Daniel Burgess
@date December 2026
@ingroup doxy_oft_python
'''
from dataclasses import dataclass

import numpy as np

#: The frame every discharge is solved in.
SOLVED_FRAME = "positive plasma current (Ip > 0 in the solver); toroidal field with the discharge's own sign"

#: g-file conventions of :func:`gfile_text_to_facility` and of the fit's g-file writer.
GFILE_CONVENTIONS = ("facility", "native")


def _sign_of(value, what):
    """+1.0 or -1.0 for a finite nonzero ``value``; zero and non-finite values are refused."""
    try:
        v = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{what} = {value!r}: not a number") from exc
    if not np.isfinite(v):
        raise ValueError(f"{what} = {value!r}: must be finite")
    if v == 0.0:
        raise ValueError(f"{what} = 0: its direction is undefined")
    return 1.0 if v > 0.0 else -1.0


def _check_sign(value, what):
    v = float(value)
    if v not in (1.0, -1.0):
        raise ValueError(f"{what} = {value!r}: must be +1 or -1")
    return v


@dataclass(frozen=True)
class Orientation:
    """Directions of a discharge's plasma current and toroidal field in the lab frame.

    ``sign_ip`` is the sign of the measured plasma current, ``sign_bt`` the sign of the vacuum toroidal field (of
    ``F0``).  Built with :meth:`from_values` or :meth:`from_measurements`; immutable.
    """

    sign_ip: float
    sign_bt: float
    source: str = "stated"

    def __post_init__(self):
        object.__setattr__(self, "sign_ip", _check_sign(self.sign_ip, "sign_ip"))
        object.__setattr__(self, "sign_bt", _check_sign(self.sign_bt, "sign_bt"))

    @classmethod
    def from_values(cls, ip, f0, source="values"):
        """From a plasma current [A] and ``F0`` [T m] (or ``B_T``); zero and non-finite values are refused."""
        return cls(_sign_of(ip, "Ip"), _sign_of(f0, "F0"), source=source)

    @classmethod
    def from_measurements(cls, measurements, f0):
        """From the first valid, finite plasma-current sample of a measurement set and ``F0``.

        A ``discharge_orientation`` declared in ``measurements.meta`` (``ip_sign``, ``bt_sign``) must agree with the
        measured Ip and with ``F0``; a disagreement is refused, as is a set without a valid Ip sample.
        """
        ipg = measurements.groups.get("ip")
        if ipg is None:
            raise ValueError("the measurement set has no 'ip' group: the current direction cannot be read")
        meas = np.asarray(ipg.measured, dtype=float).reshape(-1)
        valid = np.asarray(ipg.valid, dtype=bool).reshape(-1) & np.isfinite(meas)
        idx = np.nonzero(valid)[0]
        if idx.size == 0:
            raise ValueError("the measurement set has no valid, finite Ip sample: the current direction cannot be read")
        o = cls.from_values(meas[idx[0]], f0, source="measured Ip (first valid sample) and F0")
        declared = dict(measurements.meta.get("discharge_orientation") or {})
        if declared.get("ip_sign") is not None and float(declared["ip_sign"]) != o.sign_ip:
            raise ValueError(f"declared Ip sign {declared['ip_sign']} disagrees with the measured Ip's sign "
                             f"{o.sign_ip:+g}")
        if declared.get("bt_sign") is not None and float(declared["bt_sign"]) != o.sign_bt:
            raise ValueError(f"declared B_T sign {declared['bt_sign']} disagrees with the sign of F0 {o.sign_bt:+g}")
        return o

    @classmethod
    def from_record(cls, record):
        """From the ``discharge`` entry of :meth:`record`."""
        d = record["discharge"]
        return cls(d["ip_sign"], d["bt_sign"], source=d.get("source", "record"))

    @property
    def is_identity(self):
        """True when the discharge has ``Ip > 0``: every input and output map is then an exact copy."""
        return self.sign_ip == 1.0

    def score_map(self):
        """The orientation map of :func:`.score.score` for an equilibrium solved in the positive-current frame: the
        poloidal-field quantities times ``sign_ip``; the toroidal field is solved with its own sign (``sign_bt`` 1)."""
        return {"sign_ip": self.sign_ip, "sign_bt": 1.0}

    def mse_field_orientation(self):
        """``(sign_pol, sign_tor)`` of the MSE group for the positive-current equilibrium: the poloidal field reverses
        with the current, the toroidal field is solved with its own sign."""
        return (self.sign_ip, 1.0)

    def helicity(self):
        """Signs recorded beside ``|q|``: ``sign_q_lab`` is the sign of q in TokaMaker's own convention in the lab
        frame, ``sign(Ip) sign(B_T)``; ``sign_q_solved`` the sign of the solver's q (that of ``F0``)."""
        return {"sign_ip": self.sign_ip, "sign_bt": self.sign_bt, "sign_q_lab": self.sign_ip * self.sign_bt,
                "sign_q_solved": self.sign_bt}

    def frame(self):
        """The short frame block of every record that carries a lab-signed value."""
        return {"frame": "lab", "solved_frame": SOLVED_FRAME, "sign_ip": self.sign_ip, "sign_bt": self.sign_bt}

    def record(self):
        """The discharge's signs, the frame solved in and every factor applied."""
        return {"discharge": {"ip_sign": self.sign_ip, "bt_sign": self.sign_bt, "source": self.source},
                "frame_solved": SOLVED_FRAME, "identity": self.is_identity,
                "inputs_to_solve_frame": {"ip": "|Ip|", "flux_loop": self.sign_ip, "absolute_offset": self.sign_ip,
                                          "bpol_probe": self.sign_ip, "coil_current": self.sign_ip,
                                          "held_coil_bounds": ("[lo, hi]" if self.is_identity else "[-hi, -lo]"),
                                          "F0": 1.0},
                "score_map": self.score_map(), "mse_field_orientation": list(self.mse_field_orientation()),
                "helicity": self.helicity(),
                "outputs_to_lab": {"coil_current": self.sign_ip, "vsc_current": self.sign_ip, "q": "|q|"}}


def _times(values, factor):
    """``values`` times a sign factor: an exact copy for ``+1``, an exact negation for ``-1`` (float64)."""
    factor = _check_sign(factor, "factor")
    if np.ndim(values) == 0:
        v = float(values)
        return v if factor == 1.0 else -v
    a = np.array(values, dtype=float, copy=True)
    if factor == -1.0:
        np.negative(a, out=a)
    return a


# ------------------------------------------------------------------------------------------------- lab <-> solved
def to_solve_frame(values, o):
    """A poloidal-field quantity of the lab in the positive-current frame: times ``sign(Ip)``.  Used for flux-loop
    fluxes and the absolute flux offset, probe fields and coil currents (every toroidal current and every poloidal
    field reverses with the plasma current; probe positions and directions are geometry and do not change)."""
    return _times(values, o.sign_ip)


def to_lab(values, o):
    """A poloidal-field quantity of the positive-current solve in the lab (coil and vertical-stability-coil
    currents): times ``sign(Ip)``, the inverse of :func:`to_solve_frame`."""
    return _times(values, o.sign_ip)


def loop_voltage_to_lab(value, o):
    """Loop voltage back to the lab: positive along the solved (positive) current, so times ``sign(Ip)``."""
    return _times(value, o.sign_ip)


def ip_to_solve_frame(ip, o):
    """The plasma current in the positive-current frame, ``sign(Ip) Ip = |Ip|``.  A sample of the opposite direction to
    the discharge's, or zero, is refused."""
    out = _times(ip, o.sign_ip)
    if np.any(np.isfinite(np.asarray(out, dtype=float)) & (np.asarray(out, dtype=float) <= 0.0)):
        raise ValueError("a plasma-current sample has the opposite direction to the discharge's (or is zero)")
    return out


def coil_bounds_to_solve_frame(lo, hi, o):
    """Bounds ``[lo, hi]`` of a held coil current in the positive-current frame: each bound is a current (times
    ``sign(Ip)``), and for ``sign(Ip) = -1`` the bounds trade places, ``[-hi, -lo]``.  This equals bounds built
    around the mapped measurement with the same half-width, bit for bit (rounding is symmetric in sign)."""
    lo, hi = float(lo), float(hi)
    if not (np.isfinite(lo) and np.isfinite(hi)) or lo > hi:
        raise ValueError(f"coil bounds [{lo!r}, {hi!r}]: must be finite with lo <= hi")
    return (lo, hi) if o.sign_ip == 1.0 else (-hi, -lo)


def q_magnitude(q):
    """``|q|`` for the records; the winding direction is in :meth:`Orientation.helicity`."""
    if np.ndim(q) == 0:
        return abs(float(q))
    return np.abs(np.asarray(q, dtype=float))


# ------------------------------------------------------------------------------------------------- g-file fields
#: g-file fields (names of ``OpenFUSIONToolkit.TokaMaker.util.read_eqdsk``) that carry no sign: copied unchanged.
GFILE_SIGN_FREE_KEYS = ("case", "nr", "nz", "rdim", "zdim", "rcentr", "rleft", "zmid", "raxis", "zaxis", "pres",
                        "nbbs", "nlim", "rzout", "rzlim")
_GFILE_SIGNED_KEYS = ("ip", "bcentr", "fpol", "psirz", "psimag", "psibry", "pprime", "ffprim", "qpsi")


def gfile_to_facility(fields, o):
    """TokaMaker's own g-file fields (written from the positive-current solve) in the facility convention.

    ``fields``: the dictionary of ``OpenFUSIONToolkit.TokaMaker.util.read_eqdsk``.  Returns the new dictionary:

    * ``ip`` -> ``sign(Ip) |Ip|``, the lab current;
    * ``bcentr``, ``fpol`` -> unchanged (the solver carries the lab toroidal field);
    * ``psirz``, ``psimag``, ``psibry`` -> negated (the solved psi falls outward, the facility's rises);
    * ``pprime``, ``ffprim`` -> negated (derivatives with respect to the negated psi);
    * ``qpsi`` -> ``|q|``;
    * every key of :data:`GFILE_SIGN_FREE_KEYS` -> copied.

    The input must be TokaMaker's pattern for this orientation (``ip > 0``, ``psimag > psibry``, ``bcentr``, ``fpol``
    and ``qpsi`` all of the sign of ``o.sign_bt``); anything else is refused, so the map cannot be applied twice or to
    the file of another orientation.  A key that is listed neither as signed nor as sign-free is refused.
    """
    unknown = sorted(set(fields) - set(GFILE_SIGN_FREE_KEYS) - set(_GFILE_SIGNED_KEYS))
    if unknown:
        raise ValueError(f"g-file fields {unknown}: their sign rule is not stated")
    missing = sorted(set(_GFILE_SIGNED_KEYS) - set(fields))
    if missing:
        raise ValueError(f"g-file fields {missing} missing")
    ip = float(fields["ip"])
    simag, sibry = float(fields["psimag"]), float(fields["psibry"])
    problems = []
    if not (np.isfinite(ip) and ip > 0.0):
        problems.append(f"plasma current {ip!r} is not > 0")
    if not simag > sibry:
        problems.append(f"psi on axis {simag!r} is not above psi on the boundary {sibry!r}")
    for k in ("bcentr", "fpol", "qpsi"):
        v = np.asarray(fields[k], dtype=float)
        if not np.all(np.isfinite(v)) or not np.all(np.sign(v) == o.sign_bt):
            problems.append(f"{k} is not everywhere finite and of the toroidal field's sign {o.sign_bt:+g}")
    if problems:
        raise ValueError("not a TokaMaker g-file of a positive-current solve of this orientation: "
                         + "; ".join(problems))
    out = {}
    for k in GFILE_SIGN_FREE_KEYS:
        if k in fields:
            v = fields[k]
            out[k] = np.array(v, copy=True) if isinstance(v, np.ndarray) else v
    out["ip"] = _times(abs(ip), o.sign_ip)
    out["bcentr"] = _times(fields["bcentr"], 1.0)
    out["fpol"] = _times(fields["fpol"], 1.0)
    for k in ("psirz", "psimag", "psibry", "pprime", "ffprim"):
        out[k] = _times(fields[k], -1.0)
    out["qpsi"] = q_magnitude(fields["qpsi"])
    return out


def facility_gfile_sign_checks(fields, o):
    """Sign checks of g-file fields against the facility convention for orientation ``o`` (exact, pass/fail): the
    sign of the plasma current, of ``BCENTR`` and of every ``FPOL``, ``SIMAG < SIBRY``, and ``QPSI > 0`` everywhere.
    Usable on a facility file as read and on a file this module wrote."""
    fpol = np.asarray(fields["fpol"], dtype=float)
    qpsi = np.asarray(fields["qpsi"], dtype=float)

    def one_sign(a):
        s = np.sign(a)
        return float(s[0]) if s.size and np.all(s == s[0]) else "mixed"
    checks = {"ip_sign": dict(expected=o.sign_ip, read=float(np.sign(float(fields["ip"])))),
              "bcentr_sign": dict(expected=o.sign_bt, read=float(np.sign(float(fields["bcentr"])))),
              "fpol_sign": dict(expected=o.sign_bt, read=one_sign(fpol)),
              "psi_increasing_outward": dict(expected=True, read=bool(float(fields["psimag"]) < float(fields["psibry"]))),
              "qpsi_sign": dict(expected=1.0, read=one_sign(qpsi))}
    for c in checks.values():
        c["pass"] = c["expected"] == c["read"]
    return checks


# ------------------------------------------------------------------------------------------------- g-file text
#: Width of one value of the g-file format (``5e16.9``).
_GFILE_WIDTH = 16


def _gfile_layout(lines):
    """``(nr, nz, blocks, end)`` of a g-file's lines: ``blocks`` maps each profile array to its first line index and
    its number of values (every array starts on a new line, five values per line); ``end`` is the line of the
    boundary and limiter sizes."""
    try:
        nr, nz = (int(v) for v in lines[0][48:].split()[-2:])
    except (ValueError, IndexError) as exc:
        raise ValueError("g-file: the first line does not end with the grid sizes nr, nz") from exc
    blocks, at = {}, 5
    for name, n in (("fpol", nr), ("pres", nr), ("ffprim", nr), ("pprime", nr), ("psirz", nr * nz), ("qpsi", nr)):
        blocks[name] = (at, n)
        at += -(-n // 5)
    return nr, nz, blocks, at


def _gfile_values(line):
    """The fixed-width values of one g-file line (16 characters each, the line end removed)."""
    body = line.rstrip("\r\n")
    if len(body) % _GFILE_WIDTH:
        raise ValueError(f"g-file line of {len(body)} characters is not a whole number of {_GFILE_WIDTH}-wide values")
    return [body[i:i + _GFILE_WIDTH] for i in range(0, len(body), _GFILE_WIDTH)]


def _negated_token(tok):
    """The text of ``-x`` for the fixed-width text of ``x``: the leading blank becomes a minus sign and back (the
    format is symmetric in sign).  Checked: the new text reads back as exactly the negated value."""
    if tok[0] == " ":
        new = "-" + tok[1:]
    elif tok[0] == "-":
        new = " " + tok[1:]
    else:
        raise ValueError(f"g-file value {tok!r}: no sign position (expected a leading blank or minus sign)")
    if np.float64(float(new)).tobytes() != np.negative(np.float64(float(tok))).tobytes():
        raise ValueError(f"g-file value {tok!r}: its sign-flipped text {new!r} does not read back as the negated value")
    return new


def _flip_line(line, positions):
    """``line`` with the values at ``positions`` (0-based) negated in its text."""
    vals = _gfile_values(line)
    for p in positions:
        vals[p] = _negated_token(vals[p])
    return "".join(vals) + line[len(line.rstrip("\r\n")):]


def read_gfile_text(text):
    """The fields of a g-file's text, with the names and reading rules of
    ``OpenFUSIONToolkit.TokaMaker.util.read_eqdsk`` (header values from their first places; the boundary and the
    limiter as ``(n, 2)`` arrays)."""
    lines = text.splitlines(keepends=True)
    nr, nz, blocks, at = _gfile_layout(lines)
    out = {"case": lines[0][:48], "nr": nr, "nz": nz}
    keys = [["rdim", "zdim", "rcentr", "rleft", "zmid"], ["raxis", "zaxis", "psimag", "psibry", "bcentr"],
            ["ip", None, None, None, None], [None, None, None, None, None]]
    for i in range(4):
        vals = _gfile_values(lines[1 + i])
        for j, k in enumerate(keys[i]):
            if k is not None:
                out[k] = float(vals[j])

    def block(start, n):
        vals = [v for ln in lines[start:start + -(-n // 5)] for v in _gfile_values(ln)]
        return np.array([float(v) for v in vals[:n]])

    for k in ("fpol", "pres", "ffprim", "pprime", "qpsi"):
        out[k] = block(*blocks[k])
    out["psirz"] = block(*blocks["psirz"]).reshape(nz, nr)
    nb, nl = (int(v) for v in lines[at].split()[:2])
    out["nbbs"], out["nlim"] = nb, nl
    out["rzout"] = block(at + 1, 2 * nb).reshape(nb, 2)
    out["rzlim"] = block(at + 1 + -(-2 * nb // 5), 2 * nl).reshape(nl, 2)
    return out


def gfile_text_to_facility(native_text, o):
    """The text of TokaMaker's own g-file (written from the positive-current solve) in the facility convention.

    Every signed value is negated in its own text where :func:`gfile_to_facility` negates it (the plasma current for
    ``Ip < 0``; psi on the grid and ``SIMAG``, ``SIBRY`` in both header places; ``PPRIME``, ``FFPRIM``; ``QPSI`` for
    ``B_T < 0``); everything else is copied character for character.  The result is checked: read back, it equals
    :func:`gfile_to_facility` of the native file's fields in every field, bit for bit.  Returns ``(text, record)``;
    the record lists the fields whose signs changed and the sign checks of the new text
    (:func:`facility_gfile_sign_checks`)."""
    native = read_gfile_text(native_text)
    expected = gfile_to_facility(native, o)           # refuses a text that is not TokaMaker's of this orientation
    lines = native_text.splitlines(keepends=True)
    _nr, _nz, blocks, _at = _gfile_layout(lines)
    flip_ip = o.sign_ip == -1.0
    flip_q = o.sign_bt == -1.0
    out = list(lines)
    out[2] = _flip_line(lines[2], [2, 3])                                   # psimag, psibry
    out[3] = _flip_line(lines[3], [1] + ([0] if flip_ip else []))           # ip, psimag (second place)
    out[4] = _flip_line(lines[4], [2])                                      # psibry (second place)
    for name, flip in (("ffprim", True), ("pprime", True), ("psirz", True), ("qpsi", flip_q)):
        if not flip:
            continue
        start, n = blocks[name]
        for i in range(start, start + -(-n // 5)):
            out[i] = _flip_line(lines[i], range(min(5, n - 5 * (i - start))))
    text = "".join(out)
    back = read_gfile_text(text)
    for k, v in expected.items():
        a, b = np.asarray(back[k]), np.asarray(v)
        same = (a.shape == b.shape and a.tobytes() == b.tobytes()) if a.dtype.kind == "f" else bool(np.all(a == b))
        if not same:
            raise ValueError(f"g-file text in the facility convention: field {k!r} does not read back as mapped")
    changed = ["SIMAG", "SIBRY", "PSIRZ", "PPRIME", "FFPRIM"] + (["CURRENT"] if flip_ip else []) + \
        (["QPSI"] if flip_q else [])
    rec = dict(convention="facility", fields_negated=changed, sign_checks=facility_gfile_sign_checks(back, o),
               rule=("CURRENT, BCENTR and FPOL signed in the lab; psi increasing outward (SIMAG < SIBRY), PPRIME and "
                     "FFPRIM with respect to that psi; QPSI > 0; written from TokaMaker's own file by negating "
                     "signed values in their own text, all other characters copied"),
               **o.frame())
    return text, rec
