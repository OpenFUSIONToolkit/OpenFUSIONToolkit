#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Conversion of :class:`.provider.NonInductiveSources` into the inputs of the kinetic reconstruction

The kinetic reconstruction takes its sources in two places:

* :class:`..kinetic.current_model.SourceProfiles` -- the driven current and the fast-ion pressure
  (:func:`to_source_profiles`);
* the ``n_fast`` argument of :func:`..kinetic.kinetics.assemble_kinetic_inputs` -- the fast-ion
  density that enters quasineutrality (:func:`fast_ion_density`).

Every quantity keeps its convention; nothing is rescaled.

==================  =================================================================  ==============
quantity            convention (both sides)                                            units
==================  =================================================================  ==============
grid                rho_tor_norm = sqrt(Phi / Phi_b) (C1); ``SourceProfiles`` gets     --
                    ``coordinate="rho_tor_norm"``, so the fit places the profiles by
                    its own rho_tor_norm on every pass
driven current      ``jdotb_cd`` = sum over the chosen sources of the flux-surface      A T/m^2
                    average <J_CD . B> of a PARALLEL current (not a toroidal current
                    density), signed relative to Ip: co-Ip drive positive, counter-Ip
                    negative, for either sign of Ip and of B_phi
fast-ion pressure   ``p_fast`` = sum over species of the isotropic-equivalent           Pa
                    (P_par + 2 P_perp) / 3 (C8), fast electrons included
fast-ion density    sum over the ion species of ``n_fast`` (fast electrons excluded),   m^-3
                    resampled onto the caller's radial grid; the kinetic inputs count
                    each fast ion once with charge 1 (quasineutrality K1), so every
                    species must be singly charged (hydrogenic beam ions are)
heating             not converted: the kinetic reconstruction does not take it          --
==================  =================================================================  ==============

A driven current that its producer flagged as not validated (the built-in beam model's,
:mod:`.beam`) is converted only with ``acknowledge=<reason>``, which is recorded on the
sources object (:meth:`.provider.NonInductiveSources.acknowledge_not_validated`) and in the
returned convention record; without it the conversion raises
:class:`.provider.NotValidatedError`.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import numpy as np

from .conventions import psi_n_to_rho
from .provider import NonInductiveSources

__all__ = ["to_source_profiles", "fast_ion_density", "FAST_ELECTRONS"]

#: Species label of fast electrons (IMAS ``electrons`` block, :mod:`.imas`); excluded from the fast-ion density.
FAST_ELECTRONS = "electrons"


def _check(sources):
    if not isinstance(sources, NonInductiveSources):
        raise TypeError("sources must be a NonInductiveSources")


def to_source_profiles(sources, *, include=None, acknowledge=None):
    """:class:`..kinetic.current_model.SourceProfiles` on rho_tor_norm from ``sources`` (module docstring).

    ``include``: names of the driven-current sources to sum (default: all); ``acknowledge``: the
    reason for using flagged (not validated) driven currents among them, required when there are any.
    """
    from ..kinetic.current_model import SourceProfiles
    _check(sources)
    names = list(sources.jdotb) if include is None else list(include)
    unknown = [n for n in names if n not in sources.jdotb]
    if unknown:
        raise KeyError(f"no driven-current source named {unknown}; the sources have {list(sources.jdotb)}")
    flagged = [n for n in names if f"jdotb:{n}" in sources.not_validated]
    arrays = {}
    if flagged:
        if not acknowledge:
            # the guarded read raises NotValidatedError with the producer's reason
            sources.jdotb[flagged[0]]
        arrays.update(sources.acknowledge_not_validated(flagged, reason=str(acknowledge)))
    for n in names:
        if n not in arrays:
            arrays[n] = sources.jdotb[n]
    jdotb = sum((arrays[n] for n in names), np.zeros_like(sources.rho)) if names else None
    p_fast = sources.p_fast_total if sources.p_fast else None
    prov = sources.provenance
    convention = {
        "coordinate": "rho_tor_norm (C1)",
        "jdotb_cd": "<J_CD.B> [A T/m^2], flux-surface average of a parallel current, signed relative to Ip "
                    "(co-Ip positive); sum of " + (", ".join(names) if names else "no sources"),
        "p_fast": "(P_par + 2 P_perp)/3 [Pa], summed over " + (", ".join(sorted(sources.p_fast)) or "no species"),
        "heating": "not converted (not an input of the kinetic reconstruction)",
    }
    if flagged:
        convention["not_validated_acknowledged"] = {n: sources.not_validated[f"jdotb:{n}"] for n in flagged}
        convention["acknowledgement"] = str(acknowledge)
    return SourceProfiles(sources.rho, jdotb_cd=jdotb, p_fast=p_fast, convention=convention,
                          source=f"{prov.provider} ({prov.source_code} {prov.source_version})",
                          coordinate="rho_tor_norm")


def fast_ion_density(sources, x, *, coordinate, psi_n_table=None, rho_table=None):
    """Fast-ion density [m^-3] on the kinetic inputs' grid ``x`` and a source string for ``n_fast_source``.

    ``coordinate`` is that of ``x``, as for :func:`..kinetic.kinetics.assemble_kinetic_inputs`:
    ``"rho_tor_norm"`` (``x`` is rho_tor_norm), or ``"psi_n"`` with ``psi_n_table`` / ``rho_table``
    from the caller's equilibrium (C1; never inferred).  The sum over the ion species (fast electrons
    excluded) is interpolated linearly in rho; points outside the sources' grid are refused (no
    extrapolation).  Returns ``(n_fast, source)``.
    """
    _check(sources)
    x = np.asarray(x, float)
    if coordinate == "rho_tor_norm":
        rho = x
    elif coordinate == "psi_n":
        if psi_n_table is None or rho_table is None:
            raise ValueError("coordinate='psi_n' needs psi_n_table and rho_table from the caller's equilibrium")
        rho = psi_n_to_rho(x, psi_n_table, rho_table)
    else:
        raise ValueError(f"coordinate must be 'rho_tor_norm' or 'psi_n' (got {coordinate!r})")
    grid = sources.rho
    if not np.all(np.isfinite(rho)) or rho.min() < grid[0] - 1e-12 or rho.max() > grid[-1] + 1e-12:
        raise ValueError(f"the grid reaches rho outside the sources' grid [{grid[0]:g}, {grid[-1]:g}]: "
                         "not extrapolated")
    species = sorted(k for k in sources.n_fast if k != FAST_ELECTRONS)
    if not species:
        raise ValueError("the sources carry no fast-ion density; declare n_fast='none' in the kinetic inputs if "
                         "there are no fast ions")
    total = sum((sources.n_fast[k] for k in species), np.zeros_like(grid))
    prov = sources.provenance
    src = f"{prov.provider} ({prov.source_code} {prov.source_version}): n_fast summed over " + ", ".join(species)
    return np.interp(np.clip(rho, grid[0], grid[-1]), grid, total), src
