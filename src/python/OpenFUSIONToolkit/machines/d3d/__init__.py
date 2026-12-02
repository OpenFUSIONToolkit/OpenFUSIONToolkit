#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Device layer of kinetic equilibrium reconstruction for DIII-D

What is specific to the device, kept out of the solver and the kinetic helper packages.  The submodules follow the
order of use:

* :mod:`.device` -- F-coil and E-coil names and :func:`device_from_mhdin`, which reads the sensor and coil tables of
  the user's EFIT ``mhdin.dat`` with the solver's reader (:func:`OpenFUSIONToolkit.TokaMaker.util.read_mhdin`);
* :mod:`.fetch` -- :func:`compose_fetch` writes down the commands that pull a node list for one discharge on a login
  host the user names, through the user's own ssh configuration, and :func:`run_fetch` runs them only with a
  function the caller passes in (:func:`run_command` is one).  :class:`FetchCache` keeps the pulled files by
  discharge and node list;
* :mod:`.tables` -- an EFIT k-file (:func:`kfile_tables`) or an EFIT run's stored measurement arrays at one time
  (:func:`efit_array_tables`) to per-channel tables of value, uncertainty, weight and validity
  (:class:`SliceTables`);
* :mod:`.fit_inputs` -- the tables to the kinetic fit's measurement set (:func:`to_measurement_set`, a
  ``kinetic.interfaces.MeasurementSet``) or to the solver's reconstruction constraints (:func:`to_constraints`); a
  stored transport-code run to the driven-current and fast-ion pressure profiles of the current model
  (:func:`transport_code_sources`).

Every public name is importable from this package (``from OpenFUSIONToolkit.machines import d3d``).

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
from .device import E_COILS, F_COILS, Device, device_from_mhdin
from .fetch import (BEAM_NAMES, PROFILE_FIT_NODES, TRANSPORT_CODE_POINTS, FetchCache, FetchError, FetchPlan,
                    compose_fetch, load_pull, node_spec, run_command, run_fetch)
from .fit_inputs import (discharge_orientation, to_constraints, to_measurement_set, transport_code_coverage,
                         transport_code_sources, transport_code_values)
from .tables import (EFIT_DEFAULTS, EFIT_MEASUREMENT_NODES, ChannelTable, SliceTables, efit_array_tables,
                     flux_gauge, kersil_loop_sigma, kfile_tables)

__all__ = [
    "F_COILS", "E_COILS", "Device", "device_from_mhdin", "EFIT_DEFAULTS", "ChannelTable", "SliceTables",
    "flux_gauge", "kersil_loop_sigma", "kfile_tables", "efit_array_tables", "to_measurement_set",
    "to_constraints", "discharge_orientation", "EFIT_MEASUREMENT_NODES", "PROFILE_FIT_NODES", "BEAM_NAMES",
    "TRANSPORT_CODE_POINTS", "node_spec", "FetchPlan", "FetchError", "compose_fetch", "run_fetch", "run_command",
    "load_pull", "FetchCache", "transport_code_coverage", "transport_code_values", "transport_code_sources",
]
