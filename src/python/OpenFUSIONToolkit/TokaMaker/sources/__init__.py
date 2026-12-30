#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Non-inductive sources for kinetic equilibrium reconstruction: driven current and fast ions

A separate module, adjacent to the reconstruction module and not part of the solver core: it
takes arrays and device data (beam geometry, launcher settings) from the caller, imports only
numpy, scipy and the kinetic helper package, and never drives the solver.

Every provider returns :class:`.provider.NonInductiveSources` -- plain arrays on a stated
rho_tor_norm grid:

* ``jdotb[name]`` -- ``<J_CD . B>`` [A T/m^2], signed relative to Ip (the non-inductive source
  term of the current-diffusion model); ``j_parallel()`` gives
  ``<J.B>/B0`` and ``toroidal(geometry)`` the toroidal frames and enclosed current;
* ``p_fast[species]`` -- the isotropic-equivalent fast-ion pressure
  ``(P_par + 2 P_perp)/3 = (2/3) W_fast`` [Pa], the scalar that enters P' (true components in
  ``p_par``/``p_perp`` when known);
* ``n_fast[species]`` [m^-3] (dilution, bootstrap), ``heating`` (optional);
* ``provenance`` -- producing code, settings, assumptions, limitations.

Providers:

=====================================  ==========================================================
:func:`.arrays.from_arrays`            any transport code's arrays with declared units/frames
:func:`.imas.from_imas`                IMAS ``core_sources`` / ``core_profiles`` (OMAS, FUSE, OMFIT)
:class:`.beam.SimpleBeamModel`         built-in NBI model (pencil beam or given deposition,
                                       classical slowing down, shielded fast-ion current; options:
                                       finite beams from beamlets (:mod:`.beam_optics`), fast-ion
                                       trapping in the driven current (:mod:`.trapping`))
:class:`.ec.SimpleECModel`             built-in ECCD estimate from a stated efficiency
=====================================  ==========================================================

Connection to the kinetic reconstruction (:mod:`.fit_inputs`): :func:`.fit_inputs.to_source_profiles`
returns the :class:`..kinetic.current_model.SourceProfiles` (driven current, fast-ion pressure) the fit
takes, and :func:`.fit_inputs.fast_ion_density` the ``n_fast`` of its kinetic inputs; the conventions
of each quantity are tabulated there.

Physics modules: :mod:`.slowing_down` (tau_s, E_c, distribution moments), :mod:`.nbcd`
(electron shielding).  Conventions and every frame
conversion live in :mod:`.conventions`.  Bootstrap and ohmic current are NOT provided here
(the reconstruction computes its own); a provider's bootstrap is never used.

The built-in beam-driven current (:class:`.beam.SimpleBeamModel` with ``compute_nbcd=True``) is
opt-in and NOT validated: it is flagged in the output, in its provenance and in its limitations,
and reading it raises until the caller acknowledges the flag.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

from .conventions import (AmbiguousConventionError, enclosed_current, jdotb_from_jpar, jpar_from_jdotb,
                          p_fast_from_energy_density, p_fast_from_imas_components, p_fast_from_true, psi_n_to_rho,
                          rho_to_psi_n, toroidal_frames)
from .provider import SOURCES_VERSION, NonInductiveSources, Provenance
from .arrays import from_arrays
from .imas import from_imas
from .slowing_down import IonSpecies, classical_moments
from .beam import NeutralBeam, SimpleBeamModel, current_fractions_from_power, power_fractions_from_current
from .beam_optics import Aperture, BeamOptics, DivergenceComponent, optics_from_ids
from .trapping import FluxSurfaceField
from .ec import ECLauncher, SimpleECModel
from .fit_inputs import fast_ion_density, to_source_profiles

__all__ = [
    "AmbiguousConventionError", "NonInductiveSources", "Provenance", "SOURCES_VERSION",
    "from_arrays", "from_imas", "IonSpecies", "classical_moments", "NeutralBeam", "SimpleBeamModel",
    "Aperture", "BeamOptics", "DivergenceComponent", "optics_from_ids", "FluxSurfaceField",
    "power_fractions_from_current", "current_fractions_from_power", "ECLauncher", "SimpleECModel",
    "to_source_profiles", "fast_ion_density",
    "enclosed_current", "jdotb_from_jpar", "jpar_from_jdotb", "p_fast_from_energy_density",
    "p_fast_from_imas_components", "p_fast_from_true", "psi_n_to_rho", "rho_to_psi_n", "toroidal_frames",
]
