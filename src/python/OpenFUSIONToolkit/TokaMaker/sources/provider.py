#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! The provider output container :class:`NonInductiveSources` and its provenance record

A *provider* is anything that returns a :class:`NonInductiveSources` for one time slice (or
window): :func:`.arrays.from_arrays` (any transport code's arrays with declared
conventions), :func:`.imas.from_imas` (IMAS ``core_sources`` / ``core_profiles``),
:class:`.beam.SimpleBeamModel` and :class:`.ec.SimpleECModel` (built-in zeroth-order
models).  Every field is a plain numpy array on the stated grid, in the frame stated in
:mod:`.conventions`:

=====================  ========================================================  ===========
field                  meaning                                                   units
=====================  ========================================================  ===========
``rho``                rho_tor_norm grid (C1), strictly increasing               --
``jdotb[name]``        <J_CD . B> per source, signed relative to Ip              A T/m^2
``B0``, ``R0``         reference vacuum field magnitude and its major radius     T, m
``p_fast[species]``    isotropic-equivalent fast-ion pressure (C8)               Pa
``p_par[species]``,    TRUE directional pressures (optional; only when the       Pa
``p_perp[species]``    producer computed or stored the anisotropy)
``n_fast[species]``    fast-ion density                                          m^-3
``heating[name]``      (q_e, q_i) power densities (optional)                     W/m^3
``provenance``         :class:`Provenance`                                       --
``not_validated``      ``{"jdotb:<name>": reason}``: outputs the producer marks  --
                       as NOT validated (hard flag; see below)
=====================  ========================================================  ===========

**Not-validated outputs.**  A producer may return a quantity that is known not to be
trustworthy (the built-in beam model's driven current, :mod:`.beam`) only with an entry in
``not_validated``.  Reading such a current -- ``jdotb[name]``, ``get``, ``values``, ``items``,
``dict(jdotb)``, ``{**jdotb}``, :attr:`jdotb_total`, :meth:`j_parallel`, :meth:`toroidal`,
:meth:`on_psi_n` -- raises
:class:`NotValidatedError` until the caller acknowledges it explicitly with
:meth:`acknowledge_not_validated`, which returns the arrays and records the
acknowledgement in ``meta["acknowledged_not_validated"]``.  The flag is serialized.

``j_parallel`` (= <J.B>/B0, eq. C2) and the toroidal frames (eqs. C3-C7, need geometry) are
computed on request, never stored twice.

No silent defaults: the constructor refuses a missing grid, mismatched lengths, non-finite
values, a non-positive B0, or a pressure entry whose true components disagree with its
isotropic-equivalent value.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import datetime
import json
from collections.abc import Mapping
from dataclasses import dataclass, field
from typing import Dict, List, Tuple

import numpy as np

from .conventions import (CURRENT_FRAME, PRESSURE_CONVENTION, RADIAL_COORDINATE, jpar_from_jdotb, p_fast_from_true,
                          psi_n_to_rho, toroidal_frames)

__all__ = ["Provenance", "NonInductiveSources", "SOURCES_VERSION", "NotValidatedError", "GuardedArrays"]

#: Version of the sources module recorded in every provenance record.
SOURCES_VERSION = "0.1.0"

class NotValidatedError(RuntimeError):
    """A not-validated output was read without an explicit acknowledgement (module docstring)."""


class GuardedArrays(Mapping):
    """A read-only mapping of arrays whose flagged keys raise :class:`NotValidatedError` when read.

    ``keys()``, ``in`` and ``len`` work normally (a caller can see what exists).  Every read of a flagged
    value raises: ``[]``, ``get``, ``values``, ``items``, and the copies that go through them (``dict(...)``,
    ``{**...}``).  There is no ``copy``, ``pop`` or item assignment.  The arrays are held in a private
    attribute, which Python cannot hide: the guarantee covers this public interface, not code that reaches
    into private attributes.
    """

    def __init__(self, data, flagged, what):
        self._data = dict(data)
        self._flagged = dict(flagged)
        self._what = what

    def __getitem__(self, key):
        if key in self._flagged:
            raise NotValidatedError(f"{self._what}[{key!r}] is NOT validated ({self._flagged[key]}); call "
                                    "acknowledge_not_validated(...) to use it explicitly")
        return self._data[key]

    def __contains__(self, key):
        return key in self._data

    def __iter__(self):
        return iter(self._data)

    def __len__(self):
        return len(self._data)


@dataclass
class Provenance:
    """Where the numbers came from.  Every field is required except ``notes``.

    ``provider`` -- the provider of this module (``"arrays"``, ``"imas"``, ``"simple_beam"``, ...);
    ``source_code`` / ``source_version`` -- the producing code (its name /
    ``"5.9.7"``, ``"TokaMaker.sources.beam"`` / :data:`SOURCES_VERSION`); ``inputs`` -- what was
    read (paths, hashes, time window); ``conventions`` -- the declared units/frames/pressure
    form of the inputs; ``settings`` -- every model setting, defaults included;
    ``assumptions`` and ``limitations`` -- plain-language lists.
    """

    provider: str
    source_code: str
    source_version: str
    inputs: Dict[str, object]
    conventions: Dict[str, object]
    settings: Dict[str, object]
    assumptions: List[str]
    limitations: List[str]
    notes: str = ""
    created_utc: str = field(default_factory=lambda: datetime.datetime.now(datetime.timezone.utc).isoformat())
    sources_version: str = SOURCES_VERSION

    def __post_init__(self):
        for name in ("provider", "source_code", "source_version"):
            if not isinstance(getattr(self, name), str) or not getattr(self, name):
                raise ValueError(f"Provenance.{name} must be a non-empty string")
        for name in ("inputs", "conventions", "settings"):
            if not isinstance(getattr(self, name), dict):
                raise ValueError(f"Provenance.{name} must be a dict")
        for name in ("assumptions", "limitations"):
            if not isinstance(getattr(self, name), list):
                raise ValueError(f"Provenance.{name} must be a list")

    def to_dict(self):
        return {k: getattr(self, k) for k in ("provider", "source_code", "source_version", "inputs", "conventions",
                                              "settings", "assumptions", "limitations", "notes", "created_utc",
                                              "sources_version")}


def _arr(x, n, name):
    a = np.array(x, dtype=float)
    if a.shape != (n,):
        raise ValueError(f"{name} must have shape ({n},), got {a.shape}")
    if not np.all(np.isfinite(a)):
        raise ValueError(f"{name} contains non-finite values")
    return a


@dataclass
class NonInductiveSources:
    """Driven current, fast-ion pressure/density and heating on one rho_tor_norm grid.

    See the module docstring for fields and units.  ``time`` is the slice time [s] and
    ``time_window`` the averaging window [s] (0 for a single slice).
    """

    rho: np.ndarray
    time: float
    time_window: float
    B0: float
    R0: float
    jdotb: Dict[str, np.ndarray]
    p_fast: Dict[str, np.ndarray]
    n_fast: Dict[str, np.ndarray]
    provenance: Provenance
    p_par: Dict[str, np.ndarray] = field(default_factory=dict)
    p_perp: Dict[str, np.ndarray] = field(default_factory=dict)
    heating: Dict[str, Tuple[np.ndarray, np.ndarray]] = field(default_factory=dict)
    meta: Dict[str, object] = field(default_factory=dict)
    not_validated: Dict[str, str] = field(default_factory=dict)

    radial_coordinate = RADIAL_COORDINATE
    current_frame = CURRENT_FRAME
    pressure_convention = PRESSURE_CONVENTION

    def __post_init__(self):
        rho = np.array(self.rho, dtype=float)
        if rho.ndim != 1 or rho.size < 2 or np.any(np.diff(rho) <= 0) or rho[0] < 0 or rho[-1] > 1.0 + 1e-12:
            raise ValueError("rho must be a strictly increasing rho_tor_norm grid within [0, 1]")
        self.rho = rho
        n = rho.size
        for name in ("B0", "R0"):
            v = float(getattr(self, name))
            if not np.isfinite(v) or v <= 0:
                raise ValueError(f"{name} must be a positive magnitude")
            setattr(self, name, v)
        self.time = float(self.time)
        self.time_window = float(self.time_window)
        if self.time_window < 0:
            raise ValueError("time_window must be >= 0")
        if not isinstance(self.provenance, Provenance):
            raise TypeError("provenance must be a Provenance record")
        raw = dict(self.jdotb._data) if isinstance(self.jdotb, GuardedArrays) else dict(self.jdotb)
        self.not_validated = {str(k): str(v) for k, v in dict(self.not_validated).items()}
        for key in self.not_validated:
            if not key.startswith("jdotb:"):
                raise ValueError(f"not_validated key {key!r}: only 'jdotb:<name>' entries are supported")
            if key[6:] not in raw:
                raise ValueError(f"not_validated names {key!r} but there is no such jdotb entry")
        flagged = {k[6:]: v for k, v in self.not_validated.items()}
        self.jdotb = GuardedArrays({k: _arr(v, n, f"jdotb[{k!r}]") for k, v in raw.items()}, flagged, "jdotb")
        self.p_fast = {k: _arr(v, n, f"p_fast[{k!r}]") for k, v in self.p_fast.items()}
        self.n_fast = {k: _arr(v, n, f"n_fast[{k!r}]") for k, v in self.n_fast.items()}
        self.p_par = {k: _arr(v, n, f"p_par[{k!r}]") for k, v in self.p_par.items()}
        self.p_perp = {k: _arr(v, n, f"p_perp[{k!r}]") for k, v in self.p_perp.items()}
        if set(self.p_par) != set(self.p_perp):
            raise ValueError("p_par and p_perp must name the same species")
        for k in self.p_par:
            if k not in self.p_fast:
                raise ValueError(f"true components given for {k!r} without its p_fast")
            iso = p_fast_from_true(self.p_par[k], self.p_perp[k])
            scale = max(np.max(np.abs(self.p_fast[k])), 1e-30)
            if np.max(np.abs(iso - self.p_fast[k])) > 1e-9 * scale + 1e-12:
                raise ValueError(f"p_fast[{k!r}] disagrees with (P_par + 2 P_perp)/3 of its true components")
        for k, v in self.p_fast.items():
            if np.any(v < 0):
                raise ValueError(f"p_fast[{k!r}] is negative somewhere (refused; clip upstream and say so)")
        for k, v in self.n_fast.items():
            if np.any(v < 0):
                raise ValueError(f"n_fast[{k!r}] is negative somewhere")
        self.heating = {k: (_arr(qe, n, f"heating[{k!r}].q_e"), _arr(qi, n, f"heating[{k!r}].q_i"))
                        for k, (qe, qi) in self.heating.items()}

    # ------------------------------------------------------------------ totals and frames
    @property
    def jdotb_total(self):
        """Sum of <J_CD.B> over sources [A T/m^2] (raises :class:`NotValidatedError` if any is flagged)."""
        return sum(self.jdotb.values(), np.zeros_like(self.rho))

    def acknowledge_not_validated(self, names, reason):
        """Return ``{name: <J.B> array}`` for flagged sources, recording the caller's ``reason``.

        ``names``: the flagged source names (``"*"`` for all flagged).  The acknowledgement is appended to
        ``meta["acknowledged_not_validated"]`` (name, flag, reason) so that it travels with the object.
        """
        flagged = {k[6:]: v for k, v in self.not_validated.items()}
        names = list(flagged) if names == "*" else list(names)
        if not reason:
            raise ValueError("acknowledge_not_validated needs a reason")
        raw = self.jdotb._data
        out = {}
        for nme in names:
            if nme not in flagged:
                raise KeyError(f"{nme!r} is not a flagged jdotb source")
            out[nme] = raw[nme]
            self.meta.setdefault("acknowledged_not_validated", []).append(
                dict(source=nme, flag=flagged[nme], reason=str(reason)))
        return out

    @property
    def p_fast_total(self):
        """Sum of the isotropic-equivalent fast-ion pressure over species [Pa] (C8)."""
        return sum(self.p_fast.values(), np.zeros_like(self.rho))

    @property
    def n_fast_total(self):
        """Sum of fast-ion densities over species [m^-3]."""
        return sum(self.n_fast.values(), np.zeros_like(self.rho))

    def j_parallel(self, name=None):
        """IMAS ``j_parallel`` = <J.B>/B0 [A/m^2] of one source or the total (C2)."""
        return jpar_from_jdotb(self.jdotb_total if name is None else self.jdotb[name], self.B0)

    def toroidal(self, geometry, name=None):
        """Toroidal-current frames (C3-C7) of one source or the total; needs a FluxSurfaceGeometry."""
        return toroidal_frames(self.jdotb_total if name is None else self.jdotb[name], self.rho, geometry)

    def on_psi_n(self, psi_n, psi_n_table, rho_table, which="p_fast_total"):
        """A total profile resampled onto ``psi_n`` through the caller's psi_N <-> rho table.

        ``which`` is ``"p_fast_total"``, ``"jdotb_total"`` or ``"n_fast_total"``.  Points outside the
        provider's grid are NaN (no extrapolation).
        """
        rho_q = psi_n_to_rho(psi_n, psi_n_table, rho_table)
        y = getattr(self, which)
        out = np.interp(rho_q, self.rho, y, left=np.nan, right=np.nan)
        out[~np.isfinite(rho_q)] = np.nan
        return out

    # ------------------------------------------------------------------ serialization
    def to_dict(self):
        """JSON-ready dict (arrays as lists); :meth:`from_dict` inverts it."""
        return {
            "radial_coordinate": RADIAL_COORDINATE, "current_frame": CURRENT_FRAME,
            "pressure_convention": PRESSURE_CONVENTION,
            "rho": self.rho.tolist(), "time": self.time, "time_window": self.time_window,
            "B0": self.B0, "R0": self.R0,
            "jdotb": {k: v.tolist() for k, v in self.jdotb._data.items()},
            "p_fast": {k: v.tolist() for k, v in self.p_fast.items()},
            "n_fast": {k: v.tolist() for k, v in self.n_fast.items()},
            "p_par": {k: v.tolist() for k, v in self.p_par.items()},
            "p_perp": {k: v.tolist() for k, v in self.p_perp.items()},
            "heating": {k: [qe.tolist(), qi.tolist()] for k, (qe, qi) in self.heating.items()},
            "provenance": self.provenance.to_dict(), "meta": self.meta,
            "not_validated": dict(self.not_validated),
        }

    @classmethod
    def from_dict(cls, d):
        for key, want in (("radial_coordinate", RADIAL_COORDINATE), ("current_frame", CURRENT_FRAME),
                          ("pressure_convention", PRESSURE_CONVENTION)):
            if d.get(key) != want:
                raise ValueError(f"serialized sources declare {key}={d.get(key)!r}; this version reads {want!r}")
        prov = dict(d["provenance"])
        return cls(rho=d["rho"], time=d["time"], time_window=d["time_window"], B0=d["B0"], R0=d["R0"],
                   jdotb=d["jdotb"], p_fast=d["p_fast"], n_fast=d["n_fast"], p_par=d.get("p_par", {}),
                   p_perp=d.get("p_perp", {}), heating={k: tuple(v) for k, v in d.get("heating", {}).items()},
                   provenance=Provenance(**prov), meta=d.get("meta", {}),
                   not_validated=d.get("not_validated", {}))

    def to_json(self, path):
        with open(path, "w") as f:
            json.dump(self.to_dict(), f)

    @classmethod
    def from_json(cls, path):
        with open(path) as f:
            return cls.from_dict(json.load(f))
