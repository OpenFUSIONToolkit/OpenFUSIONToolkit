#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! Stated defaults of a DIII-D kinetic fit of one slice (:data:`KINETIC_DEFAULTS`)

One dictionary: per choice its ``value`` and a one-line ``source``.  A value with a literature or data-mapping
source names it; a value with none says "set on the DIII-D validation suite" (the slices on which the kinetic fit
of this module was validated: the values were chosen there and are published as they were used, not tuned for any
other case).  Every value is a default the caller may replace; none is a convergence criterion of the fit.  The
lower-level calls of this module keep their own arguments without defaults; these values are what a caller passes
to them for the validated route.  The EFIT run and the beam tree the validation suite used are published
(``efit_tree``, ``beam_tree``); the lower-level calls still take every tree name as an argument, and no other tree
name is a default.  The ``profile_fit_*`` values apply only when the caller names the profile fits as the profile
source (``fit_kinetic_slice(..., profile_source="profile_fits")``), never otherwise.  Likewise the ``transport_*``
values apply only when the caller names a transport-code run as the source of the fast ions
(``fit_kinetic_slice(..., fast_ion_source="transport_code")``), never otherwise: they never switch the source.
The COCOS label of the EFIT run's g-file is not a default and cannot be replaced: it follows the measured direction
of the plasma current (:data:`.fit_inputs.GFILE_COCOS_BY_IP_SIGN`).
'''
#: Version of :data:`KINETIC_DEFAULTS` (changes when any value or key changes).  11: keys renamed to TokaMaker's
#: own argument names (fe_order -> order, export_fe_order -> export_order, profile_points -> npsi, output_grid ->
#: nr and nz); no value changed.  12: order 2 -> 3 (the validated recipe).  13: write_pfile added (the Osborne p-file
#: beside the fit's g-file); no other value changed.  14: pprime_source added (at its default the fit is unchanged).
#: 14 (also): no value or key changed; bumped because the fit's current-correction basis changed (three
#: zero-net-current Bernstein dipoles, prior N(0, 0.02 Ip) on each dipole's moved current, replace the three Gaussian
#: corrections), which changes every fit result.  15: the integration of the boundary joint fit, the export
#: re-score and polish, and the core-confined correction.  No value or key of this dictionary changed; bumped
#: because (i) the default fit record changed: the export re-score is on by default (record only,
#: record["export"]["rescore"]) and (ii) the fit accepts new options (joint fit of the boundary, core-confined
#: correction and its rules, a per-amplitude hold, the record-only Jacobian hook, the export polish), all off by
#: default, so one number names the tree that carries all of them; and (iii) the 14 left pending when the
#: dipole basis and the fixed-point boundary scheme were merged (both parents set 14) is settled here.  16: the keys
#: pprime_source, profile_representation and rule_knot_spacing removed with the options they set (all three were
#: off at their defaults; the fit at the defaults is unchanged), and the off-by-default prototypes removed from the
#: fit (joint fit of the boundary, fixed-point boundary scheme, core-confined correction and its rules, the
#: record-only Jacobian hook, the export polish).
KINETIC_DEFAULTS_VERSION = 16

_VALIDATION = "set on the DIII-D validation suite"

#: The thresholds of the checked-source Z_eff rule (``TokaMaker.kinetic.zeff_sources.ZeffRuleThresholds``), as used
#: on the validation suite.
ZEFF_THRESHOLDS = dict(coverage_rho_inner_max=0.30, coverage_rho_outer_min=0.80, coverage_min_points=8,
                       coverage_window_s=0.025, placeholder_rel_spread_min=1e-3, placeholder_rel_sigma_max=1.0,
                       ni_fraction_min=0.0, ni_fraction_warn=0.1, points_abs_median_z_max=2.0,
                       points_ratio_min=2.0 / 3.0, points_ratio_max=3.0 / 2.0, points_rho_max=0.9,
                       points_core_rho_max=0.5, line_rel_sigma_max=0.25, copy_rel_diff_min=1e-3, flat_ptp_min=0.02,
                       core_cv_advisory=0.05, tension_z_max=2.0, psi_n_test_max=0.9, psi_n_plasma_max=1.0,
                       psi_n_core_median_max=0.5)

#: The stated defaults: ``{key: {"value": ..., "source": "..."}}``.
KINETIC_DEFAULTS = {
    "efit_tree": dict(value="EFIT02", source="the EFIT run (MSE-constrained) whose magnetics, MSE, averaging window "
                                             "and g-file the kinetic fit used; " + _VALIDATION),
    "beam_tree": dict(value="NB", source="the facility's neutral-beam tree, whose beam power nodes the kinetic fit "
                                         "used; " + _VALIDATION),
    "time_window_rule": dict(value="2 x TAVEM", source="EFIT input documentation: TAVEM is the half-width of the "
                                                       "run's averaging window (efit_averaging_window)"),
    "flux_storage_rule": dict(value="absolute when the run's PSIREF at the slice is exactly 0, else relative",
                              source="inferred from the stored PSIREF (the stored arrays do not state the storage); "
                                     + _VALIDATION),
    "flux_reference": dict(value="PSF1A", source="the reference loop of relative storage; " + _VALIDATION),
    "ip_sigma": dict(value="kfile", source="EFIT's bit rule max(SERROR |Ip|, VBIT BITIP) with the discharge's "
                                           "k-file, when the run stores no Ip fit weight (slice_tables)"),
    "e_coil_role": dict(value="fitted", source="E_COIL_ROLE_DEFAULT of this module"),
    "e_coil_sigma": dict(value="kfile", source="EFIT's bit rule max(SERROR |I|, VBIT BITEC) with the discharge's "
                                               "k-file (slice_tables)"),
    "fit_groups": dict(value=("flux_loop", "bpol_probe", "pf_current", "ip", "mse"),
                       source="the kinetic fit's default fit groups (kinetic.fit.FitSettings)"),
    "coil_turn_conversion": dict(value="per_mesh_turn", source="a unit conversion (ampere-turns per mesh turn), "
                                                               "recorded (coil_turns_check)"),
    "mse_er_max_dropped": dict(value=1, source=_VALIDATION),
    "profile_max_offset_s": dict(value=0.030, source="nearest stored IDA-lite time at most this far from the "
                                                     "slice (a tie to the earlier time); " + _VALIDATION),
    "profile_grid_points": dict(value=201, source="psi_N 0..1 (normalized toroidal rho 0..1 for the profile "
                                                  "fits), the file's profiles resampled by profile_resample "
                                                  "(profile_on_grid); " + _VALIDATION),
    "profile_resample": dict(value="pchip", source="the resample of the file's profiles onto the profile grid: "
                                                   "'pchip' (shape-preserving cubic through the file's own points, "
                                                   "no overshoot) or 'linear' (the earlier resample, kept for the "
                                                   "resolution study's bridge arm)"),
    "file_points_in_grids": dict(value=True, source="True: the file's own points are kept through to the solver: "
                                                    "all of them in 0..1 merged into the profile grid with their own "
                                                    "values, and those with psi_N in 0.9..0.995 into the physics grid "
                                                    "and the solver knots (a uniform point within the knot rule's "
                                                    "min_gap of a file point is the one removed; no file point is "
                                                    "dropped); False: the uniform grids alone (the earlier grids)"),
    "profile_fit_time_axis": dict(value=(1, "ms"), source="the profile fits' time dimension and its unit when the "
                                                          "file states none (OMAS d3d core-profiles mapping: "
                                                          "dim_of(node, 1) in ms)"),
    "profile_fit_max_gap_s": dict(value=0.04, source="largest spacing of the two stored profile-fit times around "
                                                     "the slice (linear in time between them); " + _VALIDATION),
    "zeff_source": dict(value="checked", source="the checked-source Z_eff rule (TokaMaker.kinetic.zeff_sources) "
                                                "with candidates cer_carbon and vb_zeff (ida_lite_zeff_inputs)"),
    "zeff_thresholds": dict(value=ZEFF_THRESHOLDS,
                            source="each threshold set from its measured distribution over the files of the DIII-D "
                                   "validation suite; psi_n_plasma_max (the boundary) and ni_fraction_min (n_i >= 0) "
                                   "are definitional"),
    "z_imp": dict(value=6.0, source="carbon, the impurity whose C6+ line the charge-exchange (CER) system "
                                    "measures; T_i taken as the carbon temperature"),
    "ti_core_psi_n_max": dict(value=0.5, source="T_i coverage: the raw CER temperature points must reach inside "
                                                "this psi_N; " + _VALIDATION),
    "beam_window_s": dict(value=0.100, source="full window of the beam power mean (beams_from_nbi_ids) and of the "
                                              "beam model; " + _VALIDATION),
    "beam_min_power_w": dict(value=1e4, source="a beam source whose mean power does not exceed this is off; "
                                               + _VALIDATION),
    "beam_on_fraction": dict(value=0.05, source="samples above this fraction of a unit group's largest in-window "
                                                "power give its energy and fractions; " + _VALIDATION),
    "beam_model": dict(value=dict(smoothing_width=0.05, compute_nbcd=True, deposition="beamlets", n_beamlets=128,
                                  trapping="zero_orbit_width"),
                       source="TokaMaker.sources.SimpleBeamModel settings; smoothing_width smooths the modeled "
                              "deposition, not data; no convergence test of n_beamlets is cited; the driven current "
                              "is not validated; " + _VALIDATION),
    "transport_tree": dict(value="AOT", source="the facility's tree of the automated transport-code (autoONETWO) runs; "
                                              "used only with fast_ion_source='transport_code'"),
    "transport_max_offset_s": dict(value=0.010, source="the transport-code run's nearest good stored time at most this "
                                                       "far from the slice (half the runs' usual 20 ms spacing); no "
                                                       "interpolation in time; transport-code route only"),
    "transport_driven_current": dict(value="NBI:J_NBCD", source="the run's beam-driven current only (the default "
                                                                "route models no electron-cyclotron current); "
                                                                "transport-code route only"),
    "transport_psi_rho_max_diff": dict(value=0.02, source="largest allowed difference of the run's psi_N(rho) from the "
                                                          "anchor g-file's, anywhere in rho 0..1 (the coordinate "
                                                          "check, refusing); set before any run; transport-code route "
                                                          "only"),
    "vsc": dict(value={"F9A": 1.0, "F9B": -1.0}, source="the vertical stability coil pair of the DIII-D example "
                                                        "and docs"),
    "r0_rule": dict(value="RCENTR of the EFIT run's g-file at the slice", source="the g-file's own reference "
                                                                                "radius"),
    "order": dict(value=3, source="finite-element order of the fit's equilibrium solves (TokaMaker setup_model "
                                  "order; 2, 3 or 4, kinetic.forward.FE_ORDERS): order 3 is the validated recipe, "
                                  "order-3 fits on the example's fine fit mesh followed by the export solve at order "
                                  "3 (export_order); the lower-level forward model's own default stays 2"),
    "npsi": dict(value=None, source="number of psi_N points of every flux-function grid of the fit, not only the "
                                    "flux-surface-average surfaces: None, each grid its own value (solver knots 129, "
                                    "input profiles profile_grid_points, physics grid 201, flux-surface averages "
                                    "200 / 201, current-diffusion cells 100, anchor g-file geometry 100 / 201, "
                                    "starting current 129); a whole number N sets them all to N (diffusion cells "
                                    "N - 1); the comparison grid of the pass-consistency criterion (129) and the q "
                                    "check are not among them"),
    "nr": dict(value=257, source="radial points of the written g-file (TokaMaker save_eqdsk nr; its own default "
                                 "65); an output setting: the fit does not depend on it"),
    "nz": dict(value=257, source="vertical points of the written g-file (TokaMaker save_eqdsk nz; its own default "
                                 "65); an output setting: the fit does not depend on it"),
    "output_lcfs_pad": dict(value=1e-4, source="lcfs_pad of the written g-file (TokaMaker save_eqdsk; its own default "
                                               "0.01): with output_truncate_eq True the file ends at the solver's "
                                               "surface psi_N = 1 - pad; an output setting: the fit does not "
                                               "depend on it"),
    "output_truncate_eq": dict(value=True, source="truncate_eq of the written g-file (TokaMaker save_eqdsk): True, "
                                                  "the file ends at psi_N = 1 - output_lcfs_pad, every profile "
                                                  "point inside the plasma (False runs the file to the separatrix "
                                                  "itself); an output setting"),
    "write_pfile": dict(value=True, source="write the Osborne p-file of the kinetic profiles the fit used beside the "
                                           "fit's g-file (fit.geqdsk -> fit.peqdsk), whenever that g-file is "
                                           "written; an output setting: the fit does not depend on it"),
    "export_order": dict(value=3, source="finite-element order of the export solve (fit_kinetic_slice(..., "
                                         "export_mesh=...): one solve of the fit's final state on the export mesh, "
                                         "whose equilibrium is the written g-file), independent of the fit's "
                                         "order; validated only as order 3 on the example's export mesh after "
                                         "order-3 fits on the example's fit mesh; " + _VALIDATION),
    "nthreads": dict(value=1, source="one thread: results reproducible bit for bit (the internal inductance "
                                     "varies with the thread count); " + _VALIDATION),
}
