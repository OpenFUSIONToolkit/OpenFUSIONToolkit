#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Device layer of kinetic equilibrium reconstruction for DIII-D

What is specific to the device, kept out of the solver and the kinetic helper packages.  The submodules follow the
order of use:

* :mod:`.device` -- F-coil and E-coil names and :func:`device_from_mhdin`, which reads the sensor and coil tables of
  the user's EFIT ``mhdin.dat`` with the solver's reader (:func:`OpenFUSIONToolkit.TokaMaker.util.read_mhdin`), or
  :func:`device_from_omas`, the same tables from the public OMAS machine description;
* :mod:`.fetch` -- :func:`fetch_discharge`, the entry point: one call with a discharge number, a file path, a
  :class:`Connection` (the user's login host and data server) and the choice of what to fetch.  Only the EFIT run's
  magnetic measurements are required; MSE, k-files, Thomson scattering, profile fits, beams and transport-code
  points are opt-in.  It is built on :func:`compose_fetch` (the commands, never run by it) and :func:`run_fetch`
  (runs them with a function the caller passes in, :func:`run_command` by default in :func:`fetch_discharge`);
* :mod:`.shot_file` -- the discharge file: one HDF5 file per discharge holding everything fetched for it, with each
  node's source, units and status, the requests made and the machine description; :func:`read_shot_file`,
  :func:`describe_shot_file`;
* :mod:`.tables` -- an EFIT k-file (:func:`kfile_tables`) or an EFIT run's stored measurement arrays at one time
  (:func:`efit_array_tables`) to per-channel tables of value, uncertainty, weight and validity
  (:class:`SliceTables`), with the stored fit weights read as folded with the uncertainty;
* :mod:`.fit_inputs` -- :func:`slice_tables` takes the tables of one time of a discharge file with the groups of
  one kind of fit (:data:`FIT_KINDS`: magnetics; magnetics and MSE; kinetic); the tables to the kinetic fit's
  measurement set (:func:`to_measurement_set`, a ``kinetic.interfaces.MeasurementSet``) or to the solver's
  reconstruction constraints (:func:`to_constraints`), with the coil currents checked against the solver mesh's
  coil turns (:func:`coil_turns_check`); a stored transport-code run to the driven-current and fast-ion pressure
  profiles of the current model and its fast-ion density (:func:`transport_code_sources`, at the nearest good stored
  time, :func:`transport_code_time`; a tie to the earlier time, :func:`nearest_stored_time`);
  :func:`kinetic_inputs`, every input of a kinetic fit of one slice in one call;
* :mod:`.profiles` -- profile fits in SI units (:func:`profiles_at`) or from an IDA-lite profile file
  (:func:`ida_lite_profiles`, the preferred input; its effective charge, raw points, E_r and midplane radius to the
  fit's inputs with :func:`ida_lite_zeff_inputs`, :func:`ida_lite_mse_er`, :func:`ida_lite_midplane_radius`; the
  profile fits are an explicit alternative, used only when the caller names them), neutral beams
  (:func:`neutral_beams`, or :func:`beams_from_nbi_ids` and :func:`beam_optics_from_nbi_ids` with the beam lines of an
  IMAS ``nbi`` description) and the
  E_r correction of the MSE angles (:func:`er_ratio_table`, :func:`mse_er_on_chords`, :func:`er_correct_mse`);
* :mod:`.equilibrium` -- the EFIT run's g-file of a slice, written with TokaMaker's writer (:func:`write_gfile`);
* :mod:`.kinetic_defaults` -- :data:`KINETIC_DEFAULTS`, the stated defaults of a kinetic fit of one slice, each with
  its source;
* :mod:`.kinetic_fit` -- the one-call route: :func:`fetch_kinetic` (everything a kinetic fit takes from the facility,
  with a k-file of the EFIT run generated on the login host or copied, after one check that each named tree exists
  for the discharge), :func:`fit_kinetic_slice` (discharge file and time to fit result, record and g-file with the
  stated defaults; the IDA-lite profiles by default, the discharge file's profile fits only when named with
  ``profile_source="profile_fits"``; ``setup_only=True`` stops before the first solve) and :func:`kinetic_case` (the
  paths of a case directory);
* :mod:`.checks` -- optional quality checks that return a report and steer nothing (:func:`thomson_check`).

Every public name is importable from this package (``from OpenFUSIONToolkit.machines import d3d``).

Names.  Host names, user names, paths, discharge numbers and tree names are always arguments: none is written here.
The coil and beam names and the EFIT measurement node names are those of the public data-mapping package OMAS
(``gafusion/omas``, ``omas/machine_mappings``: ``d3d.py``, ``_efit.json``).

Fetch: what it does to the network is described in :mod:`.fetch`.  In short: only through an ssh connection the
user opened (its control socket is checked before every remote command; no command can log in, prompt or retry),
one pull and one copy back per call, none when the file already holds everything asked for.  Fetching and the
discharge file need only ``numpy`` and ``h5py``; the tables (:mod:`.tables`, :mod:`.fit_inputs`) use the solver's
readers.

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
* beams: the beam-line geometry is the caller's; a beam's ``direction`` (+1 co-Ip) is the caller's injection
  direction along phi times the sign of the measured plasma current (with an IMAS ``nbi`` description,
  :func:`beams_from_nbi_ids`: its ``beamlets_group.direction``, +1 counter-clockwise seen from above, times that
  sign);
* coil currents: amperes per turn of the machine description; the solver's are per turn of the mesh coil
  (:func:`coil_turns_check`).

Current and field directions: the tables keep the file's signs.  :func:`discharge_orientation` reads the
discharge's directions from the sign of the plasma current and of ``F0`` (``BTOR x RCENTR`` of a k-file,
``BCENTR x RZERO`` of the EFIT run in a discharge file, or a caller's value) with the kinetic fit's own ``kinetic.orientation`` module;
:func:`to_measurement_set` declares them (``meta["discharge_orientation"]``, signed ``meta["F0"]``) so the fit
checks its ``F0`` against them, and :func:`to_constraints` maps the constraints into the solver's positive-current
frame with the same module.
'''
from .checks import thomson_check
from .device import E_COILS, F_COILS, Device, device_from_mhdin, device_from_omas, normalize_label
from .equilibrium import gfile_arrays, write_gfile
from .fetch import (BEAM_FIELDS, BEAM_NAMES, BEAM_TIME_UNIT, OPEN_A_CONNECTION, PROFILE_FIT_NODES,
                    PROFILE_FIT_POINT_FITS, PROFILE_FIT_POINT_PARTS, THOMSON_QUANTITIES, THOMSON_TIME_UNIT,
                    TRANSPORT_CODE_POINTS, TRANSPORT_CODE_RUN_NODES, TRANSPORT_CODE_THERMAL_POINTS,
                    Connection, FetchError, FetchPlan, Node, compose_copy, compose_fetch, fetch_discharge, load_pull,
                    request_nodes, run_command, run_fetch)
from .fit_inputs import (COIL_TURN_CONVERSIONS, FAST_ION_SOURCES, FIT_KINDS, IP_SIGMA_SOURCES, KINETIC_PARTS,
                         GFILE_COCOS_BY_IP_SIGN, AnchorDirectionRefused, PROFILE_FALLBACKS,
                         TRANSPORT_DRIVEN_CURRENTS, TransportCodeNotCovered, TransportCodeRefused,
                         coil_turns_check, discharge_orientation, efit_averaging_window, kinetic_inputs,
                         linear_time_coverage, nearest_stored_time, TIE_ROUNDOFF_S, slice_tables, to_constraints,
                         to_measurement_set,
                         transport_code_fast_ion_density, transport_code_sources, transport_code_time,
                         transport_code_values, transport_code_profile_consistency, FAST_ION_PRESSURE_SCALING,
                         transport_code_good_times, transport_code_slice_against_run, MSE_SIGMA_SOURCES,
                         mse_sigma_of, mse_sigma_rescore)
from .kinetic_defaults import KINETIC_DEFAULTS, KINETIC_DEFAULTS_VERSION
from .kinetic_fit import (EFIT_EXECUTABLE_DEFAULT, EFIT_GRID_DEFAULT, EFIT_SETUP_DEFAULT, MSE_CERTREE_DEFAULT,
                          MSE_USECER_DEFAULT, PROFILE_SOURCES, KFILE_KINDS, KfileGenerationError, KineticCase, KineticFitRefused, KineticInputMissing,
                          KineticOverrideRefused, KineticSeriesFit, KineticSliceFit, SolverOutputBuffered, ExportSolveWarning, PfileWriteWarning, FIT_MESH_GFILE,
                          EXPORT_STATE_FILE,
                          TreeNotFound, compose_kfile_generation, compose_tree_check, device_for_discharge, edit_snap_namelist, fetch_kinetic,
                          fit_kinetic_series, fit_kinetic_slice, kfile_name, kinetic_case, resolve_settings,
                          BEAM_DESCRIPTION_FILE, BEAM_DESCRIPTION_SOURCE, BEAM_TIMEOUT_S_DEFAULT, BEAM_TRIM_MARGIN_S,
                          BEAM_TRIM_TMAX_DEFAULT_S, BEAM_TRIM_TMIN_S, OMFIT_BEAM_SCRIPT, OMFIT_SETUP_DEFAULT,
                          BeamDescriptionError, beam_description_coverage, beam_description_path, beam_trim_window,
                          compose_beam_description)
from .profiles import (IDA_LITE_QUANTITIES, IDA_LITE_RAW_POINTS, IDA_LITE_VARIABLES, BeamSplitOutsideWindow,
                       ER_AXIS_PSI_N, ER_AXIS_RULE, IdaLiteNotCovered, beam_optics_from_nbi_ids, beams_from_nbi_ids,
                       er_correct_mse, er_ratio_table,
                       ida_lite_midplane_radius, ida_lite_mse_er, ida_lite_profiles, ida_lite_zeff_inputs,
                       mse_er_on_chords, neutral_beams,
                       profile_fit_points_at, profile_on_grid, profiles_at)
from .shot_file import (ITEMS, KFILE_ITEMS, STATUSES, add_kfile, describe_shot_file, kfile_mse_usecer, load_device,
                        node_records, read_shot_file, store_device, store_device_file, time_coverage)
from .tables import (E_COIL_ROLE_DEFAULT, E_COIL_ROLES, EFIT_DEFAULTS, FLUX_OFFSET_MODELS, EFIT_REQUIRED_NODES, ChannelTable, SliceTables, efit_array_tables, flux_gauge,
                     kersil_loop_sigma, kfile_tables)

__all__ = [
    # device
    "F_COILS", "E_COILS", "Device", "device_from_mhdin", "device_from_omas", "normalize_label",
    # fetch
    "fetch_discharge", "Connection", "request_nodes", "Node", "FetchError", "FetchPlan", "compose_fetch",
    "compose_copy", "run_fetch", "run_command", "load_pull", "OPEN_A_CONNECTION", "PROFILE_FIT_NODES", "BEAM_NAMES",
    "PROFILE_FIT_POINT_FITS", "PROFILE_FIT_POINT_PARTS",
    "BEAM_FIELDS", "BEAM_TIME_UNIT",
    "THOMSON_QUANTITIES", "THOMSON_TIME_UNIT", "TRANSPORT_CODE_POINTS", "TRANSPORT_CODE_RUN_NODES", "TRANSPORT_CODE_THERMAL_POINTS",
    # discharge file
    "ITEMS", "STATUSES", "read_shot_file", "describe_shot_file", "store_device", "store_device_file", "load_device",
    "add_kfile", "node_records", "time_coverage", "KFILE_ITEMS", "kfile_mse_usecer",
    # tables
    "E_COIL_ROLE_DEFAULT", "E_COIL_ROLES", "EFIT_DEFAULTS", "FLUX_OFFSET_MODELS", "EFIT_REQUIRED_NODES", "ChannelTable", "SliceTables", "flux_gauge", "kersil_loop_sigma",
    "kfile_tables", "efit_array_tables",
    # fit inputs
    "FIT_KINDS", "IP_SIGMA_SOURCES", "COIL_TURN_CONVERSIONS", "coil_turns_check", "slice_tables", "kinetic_inputs",
    "to_measurement_set", "to_constraints", "discharge_orientation", "linear_time_coverage", "nearest_stored_time",
    "TIE_ROUNDOFF_S", "transport_code_time",
    "transport_code_values", "transport_code_sources", "transport_code_fast_ion_density",
    "transport_code_profile_consistency", "FAST_ION_PRESSURE_SCALING", "FAST_ION_SOURCES",
    "transport_code_good_times", "transport_code_slice_against_run",
    "TRANSPORT_DRIVEN_CURRENTS", "PROFILE_FALLBACKS", "TransportCodeNotCovered", "TransportCodeRefused",
    "efit_averaging_window", "GFILE_COCOS_BY_IP_SIGN", "AnchorDirectionRefused", "MSE_SIGMA_SOURCES", "mse_sigma_of",
    "mse_sigma_rescore",
    # kinetic inputs: profiles, beams, E_r of the MSE chords, the run's g-file
    "KINETIC_PARTS", "profiles_at", "profile_fit_points_at", "ida_lite_profiles", "IDA_LITE_VARIABLES", "IdaLiteNotCovered",
    "neutral_beams", "mse_er_on_chords", "er_ratio_table", "ER_AXIS_PSI_N", "ER_AXIS_RULE",
    "er_correct_mse", "gfile_arrays", "write_gfile", "IDA_LITE_QUANTITIES", "IDA_LITE_RAW_POINTS",
    "profile_on_grid", "ida_lite_zeff_inputs", "ida_lite_mse_er", "ida_lite_midplane_radius", "beams_from_nbi_ids",
    "beam_optics_from_nbi_ids", "BeamSplitOutsideWindow",
    # stated defaults
    "KINETIC_DEFAULTS", "KINETIC_DEFAULTS_VERSION",
    # one-call route
    "fetch_kinetic", "fit_kinetic_slice", "fit_kinetic_series", "kinetic_case", "KineticCase", "KineticSliceFit",
    "KineticSeriesFit", "KineticFitRefused",
    "KineticInputMissing", "KineticOverrideRefused", "SolverOutputBuffered",
     "ExportSolveWarning", "PfileWriteWarning", "FIT_MESH_GFILE", "EXPORT_STATE_FILE",
    "KfileGenerationError", "TreeNotFound", "compose_kfile_generation", "compose_tree_check", "edit_snap_namelist", "kfile_name", "device_for_discharge",
    "resolve_settings", "EFIT_SETUP_DEFAULT", "EFIT_EXECUTABLE_DEFAULT", "EFIT_GRID_DEFAULT", "MSE_USECER_DEFAULT",
    "MSE_CERTREE_DEFAULT", "PROFILE_SOURCES", "KFILE_KINDS",
    "BEAM_DESCRIPTION_FILE", "BEAM_DESCRIPTION_SOURCE", "BEAM_TIMEOUT_S_DEFAULT", "BEAM_TRIM_MARGIN_S",
    "BEAM_TRIM_TMAX_DEFAULT_S", "BEAM_TRIM_TMIN_S", "OMFIT_BEAM_SCRIPT", "OMFIT_SETUP_DEFAULT", "BeamDescriptionError",
    "beam_description_coverage", "beam_description_path", "beam_trim_window", "compose_beam_description",
    # checks
    "thomson_check",
]
