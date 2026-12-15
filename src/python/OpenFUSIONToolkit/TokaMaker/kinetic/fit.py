#------------------------------------------------------------------------------
# Flexible Unstructured Simulation Infrastructure with Open Numerics (Open FUSION Toolkit)
#
# SPDX-License-Identifier: LGPL-3.0-only
#------------------------------------------------------------------------------
r'''! The kinetic reconstruction: a MAP fit over a small set of physical parameters

Model: :mod:`.current_model` (ohmic + bootstrap + driven current with the time-averaged q-floor core state by
default, thermal + fast-ion pressure) iterated to consistency with the anchored forward solve
(:mod:`.forward`).  Data: the residuals of :func:`.score.score` for the fit groups

* ``flux_loop`` and ``bpol_probe``: every channel the measurement set marks valid (for the EFIT
  k-file route: the EFIT-weighted channels), scored in the measurement's own form (flux loops
  relative to the reference loop when the set says so; probes length-averaged when lengths exist);
* ``pf_current``: only coils whose measurement is a constraint (role ``"fitted"``; held coils are
  exact by construction, free coils carry no measurement constraint -- EFIT semantics).  Held coils are therefore
  not data rows: they are not in ``chi2["n_data"]``, the coil rows of ``chi2["inner_dof_record"]``,
  ``chi2["dof"]`` or ``chi2["fit_groups"]["pf_current"]``; the descriptive ``chi2["scored_all"]`` (its
  ``pf_current`` and ``total``) and ``chi2["scored_all_dof"]["n_channels"]`` do count them, with residuals near
  zero by construction;
* ``ip``;
* ``mse``: only when the group is declared E_r-corrected (``meta['er_corrected']``) -- MSE whose
  E_r status is not established is not a fit constraint;

plus one prior row ``(theta_j - mu_j)/sigma_j`` per free parameter with a Gaussian prior, and -- when the
flux loops are scored with a fitted additive offset that carries a reference prior row
(:func:`.score.score`, ``flux_offset_prior``) -- that prior row ``(c - c0)/s0`` as one more datum, with the
offset counted as one more parameter in the degrees of freedom (the offset is solved in closed form inside
the score, so the objective is the full chi^2 minimized over it, the same footing as
:func:`.score.chi2_report`).  Thomson is never a weight.  The objective is ``chi^2 = sum r^2`` (diagonal Gaussian
likelihood + Gaussian priors); the MAP point is found by Levenberg-Marquardt with a forward-difference Jacobian.

Parameters (:data:`PARAMETERS`; default free set: the ``a_corr`` current corrections and the pressure factor
``s_press``):

=================  ==========================================  ======================================
name               meaning                                     default prior / bounds
=================  ==========================================  ======================================
``s_pfast``        fast-ion pressure scale                     N(1, 0.20); bounds 0.2..3
``s_cd``           driven-current scale                        N(1, 0.25); bounds 0..3
``s_temp``         temperature factor: T_e and T_i both        N(1, 0.10); bounds 0.5..2.  Not free by
                   multiplied by it; thermal pressure,         default.  The fast-ion sources are the
                   bootstrap and conductivity follow           caller's and do not follow it.
``s_press``        pressure factor: the pressure of the force  N(1, 0.10); bounds 0.5..2.  FREE by default
                   balance = s_press x the kinetic pressure;   in a single-slice fit.  The kinetic profiles,
                   recorded with every result                  bootstrap and conductivity do NOT follow it.
``s_bs``           bootstrap multiplier                        N(1, 0.5); bounds 0..3
``a_corr_k``       current-correction amplitude k (moved       N(0, 0.02) (fraction of Ip); +-0.2
                   fraction of Ip; Bernstein dipoles on
                   rho_tor,norm^2, ``correction_shapes``)
``ip_rel``         plasma-current target relative to the       no prior row (its datum is the Ip
                   measured Ip: target = Ip_meas (1 + ip_rel)  measurement row); +-0.2
=================  ==========================================  ======================================

The current corrections are three zero-net-current dipoles (:func:`.current_model.correction_shapes`); each
amplitude ``a_corr_k`` is the fraction of Ip that dipole moves inward between its two lobes, and its prior
N(0, 0.02 Ip) is a prior on that moved current, the same width for all three dipoles.  ``free`` may name one
amplitude (``a_corr_<k>``) instead of the family; an amplitude not named is held at its starting value (a
diagnostic option; the default frees all three).

Ramp-up term (:attr:`FitSettings.ramp_rule`, :data:`RAMP_RULES`): the current model's non-uniform loop voltage of a
current ramp (:func:`.current_model.ramp_term`, rate ``s_ramp`` in 1/s).  The measured rate
``s_meas = (d|Ip|/dt) / I_ind`` is formed at the first center from :attr:`FitSettings.ramp_measure` (a front end
supplies the measured d|Ip|/dt) and held for the whole reconstruction; the first center is then re-evaluated with the
term on (:data:`RAMP_MEASURE_RULE`).  "held": ``s_ramp = s_meas``, no fitted parameter.  "auto" (the default,
:data:`RAMP_AUTO_RULE`): s_meas is formed at the first center from the state already solved (no solve of its own);
above :data:`RAMP_AUTO_MIN_RATE` the fit is the "held" fit, otherwise (falling, flat or slow current, or no measured
rate) the "off" fit, bit for bit.  "off": no term.  The record carries ``ramp`` (the rule, s_meas, the inductive
current, the measure and its window, the lagged rate :data:`RAMP_LAGGED_RULE` as a record only, and the term at the
first and the returned center; under "auto" also the threshold, the choice and its reason); with "off" nothing of it is
present.

The plasma current is fitted, not pinned (``FitSettings.ip_target = "fitted"``, default): whenever the
Ip measurement row is one of the fit groups, ``ip_rel`` joins the parameters (also when it is not named
in ``free``), so the forward solve's Ip target is a fit parameter whose datum is the Ip row with its own
sigma -- one datum, one parameter, no prior row.  This is the least invasive form for the solver, which
takes Ip as a target and renormalizes the current profile to it.  ``ip_target = "measured"`` holds the target at
the measured value (the Ip noise then enters as an unmodeled input error).  Every
result records the measured Ip, the fitted Ip (the solved equilibrium's) and ``(measured -
fitted)/sigma`` (``record["ip_fit"]``).

Every result records its core treatment (``record["core"]``, :func:`.current_model.core_record`: the
``core_relaxation``, ``q_floor`` and its form, whether the floor acted, the floor radius and the floor crossings in
rho_tor,norm) and, as a record for the reader with no threshold, whether the data pull the core below the floor
(``record["core_vs_floor"]``, :func:`.current_model.core_vs_floor_record`: the fitted model q at the axis and its
minimum against the floor, and the signed change the corrections made to the core current and the axis q) and what the
floor did (``record["floor_effect"]``, :func:`.current_model.floor_effect_record`: the achieved q0 and q_min of the
solved equilibrium, the flattening region, and the change of the loop voltage and of l_i(1) and the fraction of Ip moved
outside the region against the same model without the floor); nothing reads them.

Every result also records what its current corrections did to the core (``record["correction_core_effect"]``,
:func:`.current_model.correction_core_effect`; a record only): each amplitude against its prior sigma, and the
change of the current inside rho_tor,norm 0.3, of the axis current density and of q at the axis and at rho 0.2
between the final center and the same center with the amplitudes set to zero (the current model re-evaluated on the
center's geometry).

Every result with a final center also records, as records that steer nothing, the solver's vertical-stability coil
current and each of its coils' own current and total (``record["coil_currents"]``,
:meth:`.forward.ForwardModel.coil_current_record`), and how far the fitted surfaces sit from those of the equilibrium
that produced the kinetic profiles in outboard-midplane major radius (``record["radial_coordinate"]``,
:meth:`.forward.ForwardModel.midplane_radius_record`; "not supplied" unless the kinetic inputs carry that
equilibrium's table).  With the opt-in minor-radius placement (:mod:`.kinetics`, ``placement="minor_radius"``) that
table also places the profiles; the fit then records ``record["placement"]`` (:func:`placement_fit_record`) and, when
the first center does not start under the placement, makes the whole fit once more with psi_N kept, recorded as the
fallback.

Every result with a final center records the safety factor at the magnetic axis and a q profile that reaches it
(``record["q_axis"]``, :func:`q_axis_record`; records that steer nothing): the closed-form axis value from the
second derivatives of psi on a patch of solver nodes around the axis (:func:`.coordinates.psi_hessian_patch`), with
its patch rule and its spread over half and twice the patch, a cross-check from a straight-line extrapolation in
psi_N of the traced q of the innermost surfaces and the difference of the two, and a q profile on psi_N = 0 (the
closed-form value) plus :data:`Q_PROFILE_AXIS_PSIN`.  The statistic ``q_0`` of ``record["q"]`` is that closed-form
axis value; q at psi_N = 0.02 (the solver's definition of its ``q_0``) is kept beside it as ``q_psin_0p02``, and the
solver's own statistics (``record["final_center"]["stats"]``) are unchanged.  The flag ``q_axis_cross_check``
(:func:`fit_flags`) is set when the closed form and its cross-check differ by more than
:data:`FLAG_Q_AXIS_CROSS_CHECK_REL`.

Every prior, bound, step rule and stopping criterion is an explicit setting recorded in the
result (they are decisions for the user; the defaults are this package's proposals).

Algorithm (Levenberg-Marquardt with the diagonal scaling of D. W. Marquardt, J. SIAM 11, 431 (1963); the damping
lambda is multiplied by the fixed factors ``lm_down`` after an accepted step (not below ``lm_lambda_min``) and
``lm_up`` after a rejected one; the gain ratio of every trial is recorded and does not set lambda):

1. center = consistent solve at the initial parameters (from the supplied starting state); the
   channel set of the fit is fixed there (a later state that cannot model one of these channels is
   a failed trial, never a silently smaller chi^2);
2. Jacobian columns by forward differences, each a FULL CONSISTENT solve warm from the center (no
   lagged inputs); the step of parameter j starts at ``step0_j`` and is enlarged x``step_growth``
   (up to ``max_step_growths`` times) until ``|dr| >= step_noise_factor * |noise|``, where ``noise``
   is the residual change of a consistent re-solve of the first center's parameters from another
   state (measured once, with its chi^2 noise ``noise_chi2``); a column still below that is flagged
   "no information".  A step is taken forward when it fits inside the parameter's bounds, else backward; when it
   fits in neither direction it is cut to the larger room inside the bounds and not grown further (no parameter is
   ever evaluated outside its bounds).  A column whose solve fails is retried once with the opposite step; when a
   grown step fails after a smaller step gave a column, that smaller column is kept (flagged "no information",
   ``kept_smaller_step`` in the column record); a column with no successful solve stops the fit as
   ``jacobian_failed``;
3. stopping tests at the center, with that fresh Jacobian (:func:`stopping_tests`): converged when
   (a) the UNDAMPED Gauss-Newton step is below ``step_tol_sigma`` posterior sigmas in every
   parameter, or (b) the Newton decrement ``g^T A^-1 g`` (the predicted chi^2 decrease of that step)
   is below ``max(grad_tol_chi2, noise_factor * noise_chi2)``, or (c) the last ``chi2_rel_window``
   accepted steps each decreased chi^2 by less than ``chi2_rel_tol`` (relative) while the GN step is
   below 1 sigma.  A single damped step is never convergence: the tests are always made at a new
   center with a new Jacobian.  When a test holds, the undamped Gauss-Newton step it computed is
   taken as a last trial (``final_gn_step``) and kept if chi^2 does not rise by more than the noise;
4. LM step ``(J^T J + lambda diag(J^T J)) delta = -J^T r`` shrunk as a whole to the trust caps
   ``max_step`` and clipped to the bounds (each correction amplitude by default at most 0.04 of Ip per
   step; a step rule only, no stopping test reads it); when the cap binds and the step does not change with
   lambda, lambda is raised without a solve; the trial is a FULL consistent solve warm from the
   center; a failed trial (any solve not converged or not verified, a model failure, a q-consistency
   failure, a changed channel set) is a rejected step (lambda x ``lm_up``);
5. a trial is accepted only if it lowers chi^2 by more than ``noise_factor * noise_chi2``; when no
   trial does up to ``lm_lambda_max`` the fit stops as ``stalled_no_significant_descent`` (NOT
   converged; the stopping-test values are recorded; by default the moves of the anchor target still
   start after a stalled first fit, :func:`reconstruct`);
6. final: the accepted center is consistent and verified by construction; the Laplace covariance
   ``(J_a^T J_a)^-1`` (data and prior rows) uses a fresh consistent-solve Jacobian at that center.

Lagged step columns (``jacobian_steps="lagged"``, an option; default ``"broyden"``).  The
optimizer's STEPS may use lagged columns: each a single forward solve with the geometry-dependent
inputs (geometry, conductivity, bootstrap) held at
the center's own values (:func:`.current_model.lagged_solve` on the geometry the center's assembly
used), differenced against a lagged solve at the center's parameters; the step-size rule and the
opposite-step retry are those of the consistent columns.  The definition of convergence is
unchanged: the stopping tests are ALWAYS made on consistent-solve columns.  With lagged steps, the
tests on the lagged columns only decide when the consistent columns are computed -- when they
hold, and when no lagged step descends (before a stall is declared) -- and a consistent-column
Jacobian computed for that purpose is then also used for that iteration's step.  The covariance is
always from consistent columns, also after ``failed_trials``.

Rank-one updated step Jacobian (``jacobian_steps="broyden"``, the DEFAULT; ``"consistent"`` computes consistent
columns at every center, steps 2-3 above, and is the way to turn it off).  The optimizer's STEPS may use a Jacobian
that is not recomputed at every center: the last consistent-column Jacobian, updated after every trial whose solve
succeeded (accepted or rejected) by the rank-one secant update of C. G. Broyden, Math. Comp. 19, 577 (1965), in
parameters scaled by their first steps ``step0`` (``J += (dr - J s) (s/step0^2)^T / |s/step0|^2``, ``dr`` the
change of the data residuals over the step ``s``).
Consistent columns are recomputed at the center of an iteration when (1) there is no step Jacobian yet, (2) the
iteration is the last one allowed (``max_iter``), (3) the step Jacobian was already used for
:data:`BROYDEN_MAX_AGE` iterations since its consistent columns, (4) the previous iteration had a failed or a
rejected trial, or its accepted trial's gain ratio (realized over predicted chi^2 decrease) was below
:data:`BROYDEN_GAIN_MIN`, (5) the stopping tests hold on the step Jacobian, or (6) no step descends with it (before
a stall is declared, as with lagged columns).  The definition of convergence is unchanged: the stopping tests that
end a fit, its status and its covariance are ALWAYS made on consistent columns at that center; the tests on the
step Jacobian only decide when the consistent columns are computed.  The noise is the same measurement as with
``"consistent"`` (the first column of the first center; made before the first step when that center has a step
Jacobian).
Within the moving anchor target (:func:`reconstruct`) each refit starts with the step Jacobian of the fit before
it.  The record says which Jacobian each iteration used and why consistent columns were computed
(``record["broyden"]``, per iteration ``jacobian_refresh`` or ``jacobian_broyden``).

The columns of a Jacobian are evaluated one after the other in this process.
The in-process speed options (the memo of pure evaluations, the indexed point location, reused statistics) are on
by default and change no value; ``speed=SpeedSettings.all_off()`` turns them off (:mod:`.speed`).

Statuses: ``converged``, ``converged_within_noise``, ``stalled_no_significant_descent``, ``max_iter``,
``failed_trials``, ``jacobian_failed``, ``failed_initial_consistency``, ``no_free_parameters`` (and
``<status>_no_final_jacobian`` when the covariance Jacobian failed).  ``converged_within_noise`` is a
fit that stopped through a stopping test like ``converged`` but whose stop rests on the measured
noise: test (b) held only through its noise-scaled floor (the Newton decrement is above
``grad_tol_chi2`` and at or below ``noise_factor * noise_chi2``), or the final Gauss-Newton step was
kept although it raised chi^2 (by less than the noise).  The stopping criteria are the same for both
labels; the label says which kind of stop it was (:func:`convergence_label`).  The number of forward
solves, wall time, every trial (predicted and realized chi^2 change, gain ratio) are recorded, and
``stopping_summary`` (:func:`stopping_summary`) states which stopping test ended the fit, the value
of test (b)'s floor and whether its noise-scaled branch set it, and whether the final Gauss-Newton
step was kept with a chi^2 increase (and by how much).

Robustness options (NON-DEFAULT; off by default, and with them off the fit is the one described above; the
pass-loop option is :class:`.current_model.CurrentModelSettings`'s EXPERIMENTAL ``pass_relaxation``):

* ``noise_retries = 1`` (0 by default; 0 or 1): the noise re-solve of step 2 is a single consistent solve; when it
  fails (it did not converge or verify), the default fit stops as ``jacobian_failed``.  With the option it is
  repeated once, from the state of a consistent solve at the first column's parameter moved by
  ``NOISE_RETRY_STEPS[0]`` (-1) times that column's own signed step (the opposite step, as a failed column's retry
  takes); the solves and the verification criterion are the same.  A successful retry is a NEW noise
  draw from another starting state, not a repeat of the failed one (one draw of the noise can differ several-fold
  between starting states); ``record["noise"]["method"]`` then says so, and every attempt is recorded
  (``record["noise"]["retries"]``).  It acts only when the first measurement failed.
* ``stall_diagnostics = True``: a RECORD ONLY.  When a stall is about to be declared, it records the stopping tests
  on central-difference columns of that center (each forward column averaged with a backward column at the
  opposite step), the noise of a consistent re-solve of that center from the first backward column's state, and
  the stopping tests on the forward columns read with that noise.  The stall stays a stall; no value recorded
  here is read by the fit.  Cost: one consistent solve per parameter plus one noise re-solve, at a stall only.

* ``stall_central_columns = True``: a REMEDY at a stall, not a record.  When a stall is about to be declared on the
  consistent forward-difference columns of a center, the columns are made central once at that center (each forward
  column averaged with a backward column at the opposite of its own final signed step, a consistent solve each; a
  column whose opposite step leaves the bounds, or whose backward solve fails, keeps its forward column), and the SAME
  stopping tests (same thresholds, same measured noise) are made on them; when they hold the fit ends as converged
  through them (the final Gauss-Newton step and the covariance follow as for any converged fit), else the LM steps
  are retried once with the central columns before the stall is declared.  The stopping tests, their floors, the acceptance test and
  the noise are unchanged; only the derivative estimate at that one center is second-order instead of first-order
  (the forward columns' truncation error is O(step), and near an optimum it can carry a gradient that is not
  there).  Cost: one consistent solve per parameter, at a stall only.  Nothing changes in a fit that does not stall.

``record["robustness"]`` (present only when an option is set) says which options were in effect and what they did.

@authors Daniel Burgess
@date November 2026
@ingroup doxy_oft_python
'''

import time
import warnings
from dataclasses import asdict, dataclass, field, replace
from typing import Any, Dict, Sequence

import numpy as np

from . import current_model as _cm
from . import orientation as _ori
from . import placement as _pl
from . import pressure as _pressure
from . import solver_rows as _rows
from . import speed as _speed
from .score import chi2_under_sigma_convention, flux_offset_record, score
from .interfaces import coil_names
from ..sources.priors import DRIVEN_CURRENT_SCALE_SIGMA, FAST_ION_PRESSURE_SCALE_SIGMA

#: The errors a record that evaluates the model (the correction effect, the placement map) records instead of raising:
#: numerical failures (a model failure is a RuntimeError).  Any other error in record code is a defect and raises.
RECORD_ERRORS = (ValueError, ArithmeticError, RuntimeError, np.linalg.LinAlgError)
#: Column kinds the optimizer's steps may use (:attr:`FitSettings.jacobian_steps`).
JACOBIAN_STEP_KINDS = ("consistent", "lagged", "broyden")
#: ``jacobian_steps="broyden"``: the number of iterations a rank-one updated step Jacobian is used before its
#: consistent columns are computed again (module docstring, rule 3).
BROYDEN_MAX_AGE = 2
#: ``jacobian_steps="broyden"``: an accepted trial whose gain ratio (realized over predicted chi^2 decrease) is below
#: this value makes the next iteration compute consistent columns (module docstring, rule 4).
BROYDEN_GAIN_MIN = 0.25
#: Prior width of the temperature factor ``s_temp`` (relative; a stated value, of the size of the systematic
#: uncertainty of the temperature profiles).
TEMPERATURE_FACTOR_SIGMA = 0.10
#: Prior width of the pressure factor ``s_press`` (relative; a stated value, of the size of the combined systematic
#: uncertainty of the kinetic pressure: density and temperature calibration, dilution, fast ions).
#: PROVISIONAL, pending more data (as is the flag range, :data:`.current_model.PRESSURE_FACTOR_FLAG_RANGE`).
PRESSURE_FACTOR_SIGMA = 0.10


#: The ramp-up term's rules (:func:`.current_model.ramp_term`; :attr:`FitSettings.ramp_rule`): "auto" (default;
#: :data:`RAMP_AUTO_RULE`), "off" (no term) or "held" (the rate s_ramp held at the measured value s_meas; no new
#: fitted parameter).
RAMP_RULES = ("auto", "off", "held")
#: The rate above which the "auto" rule switches the term on [1/s] (a chosen threshold: 0.3/s).
RAMP_AUTO_MIN_RATE = 0.3
#: How the measured ramp rate is formed (recorded with the rule).
RAMP_MEASURE_RULE = (
    "s_meas = (d|Ip|/dt) / I_ind: d|Ip|/dt the measured plasma current's rate of change at the slice (ramp_measure, "
    "supplied by the front end with its window and trace), I_ind = the ohmic + correction current of the model at the "
    "FIRST center (before the term is switched on), held for the whole reconstruction (moves included); the first "
    "center is then re-evaluated with the term on.  'held': s_ramp = s_meas")
#: The "auto" rule (recorded with the choice).
RAMP_AUTO_RULE = (
    "s_meas is formed by RAMP_MEASURE_RULE at the first center, from the state already solved (no solve of its own); "
    "s_meas > RAMP_AUTO_MIN_RATE: the fit is the 'held' fit; otherwise (falling or flat current, a rate at or below the "
    "threshold, or no measured rate or no positive inductive current) the 'off' fit, bit for bit; one-sided (rising "
    "current only); decided once per reconstruction (the moves keep the first fit's choice)")
#: The lagged ramp rate (a record only; it steers nothing).
RAMP_LAGGED_RULE = (
    "s_lag = (1 / I_ind) int (d|Ip|/dt)(t') exp(-(t - t')/tau_1) dt' / tau_1 over the measured history up to the slice "
    "(piecewise-linear |Ip| between stored samples, integrated exactly), tau_1 = 1 / lambda_1 of the slice's own "
    "diffusion operator at the first center with the term on; history before the first stored sample is not "
    "included (coverage = 1 - exp(-(t - t_first)/tau_1))")

#: Parameter specifications: prior (mean, sigma; sigma None = no prior row), bounds, initial step.
PARAMETERS = {
    "s_pfast": dict(prior=(1.0, FAST_ION_PRESSURE_SCALE_SIGMA), bounds=(0.2, 3.0), step0=0.05, unit="1",
                    note="fast-ion pressure scale (prior width: sources.priors)"),
    "s_temp": dict(prior=(1.0, TEMPERATURE_FACTOR_SIGMA), bounds=(0.5, 2.0), step0=0.02, unit="1",
                   note="temperature factor on T_e and T_i (thermal pressure, bootstrap and conductivity follow; "
                        "the fast-ion sources do not); a measure of the mismatch between the kinetic profiles and "
                        "the magnetic measurements, to be reported with every result"),
    "s_press": dict(prior=(1.0, PRESSURE_FACTOR_SIGMA), bounds=(0.5, 2.0), step0=0.02, unit="1",
                    note="pressure factor: the pressure of the force balance = s_press x the kinetic pressure "
                         "(thermal + scaled fast-ion); the kinetic profiles, the bootstrap current and the "
                         "conductivity are NOT scaled, so the equilibrium pressure and the kinetic pressure differ "
                         "by this factor; free by default in a single-slice fit; recorded with every result "
                         "(pressure_factor); the prior width is provisional, pending more data"),
    "s_cd": dict(prior=(1.0, DRIVEN_CURRENT_SCALE_SIGMA), bounds=(0.0, 3.0), step0=0.05, unit="1",
                 note="driven-current scale (prior width: sources.priors)"),
    "s_bs": dict(prior=(1.0, 0.5), bounds=(0.0, 3.0), step0=0.05, unit="1", note="bootstrap multiplier"),
    "a_corr": dict(prior=(0.0, 0.02), bounds=(-0.2, 0.2), step0=0.005, unit="fraction of Ip",
                   note="model-discrepancy current amplitudes (one per zone-transfer dipole)"),
    "ip_rel": dict(prior=(None, None), bounds=(-0.2, 0.2), step0=0.002, unit="fraction of the measured Ip",
                   note="plasma-current target relative to the measured Ip; no prior row: the Ip measurement row "
                        "(its own sigma) is its datum"),
}

#: How the plasma-current target of the forward solve is treated by a fit (:attr:`FitSettings.ip_target`).
IP_TARGETS = ("fitted", "measured")

#: Starting state of the noise re-solve's retry (:attr:`FitSettings.noise_retries`, an option): the retry starts from
#: the state of a consistent solve at the first Jacobian column's parameter moved by this multiple of that column's
#: own signed step (the first try used +1; -1 is the opposite step, as a failed column's retry takes).
NOISE_RETRY_STEPS = (-1.0,)

@dataclass
class FitSettings:
    """Free parameters, priors and the algorithm's settings (all recorded; all decisions)."""
    # default: the current corrections and the pressure factor
    free: Sequence[str] = ("a_corr", "s_press")
    priors: Dict[str, Any] = field(default_factory=dict)        # overrides: name -> (mean, sigma); names as max_step
    bounds: Dict[str, Any] = field(default_factory=dict)        # overrides: name -> (lo, hi); names as max_step
    max_iter: int = 12
    lm_lambda0: float = 1.0e-2
    lm_up: float = 10.0
    lm_down: float = 0.3
    lm_lambda_min: float = 1.0e-6
    lm_lambda_max: float = 1.0e6
    step_tol_sigma: float = 0.1          # (a) undamped GN step below this many posterior sigmas
    grad_tol_chi2: float = 1.0e-2        # (b) Newton decrement floor (chi^2 units)
    noise_factor: float = 1.0            # acceptance / (b): multiples of the measured chi^2 noise
    chi2_rel_tol: float = 1.0e-4         # (c) relative chi^2 decrease per accepted step
    chi2_rel_window: int = 2             # (c) number of consecutive accepted steps
    step_noise_factor: float = 20.0
    step_growth: float = 4.0
    max_step_growths: int = 3
    max_failed_trials: int = 4
    fit_groups: Sequence[str] = ("flux_loop", "bpol_probe", "pf_current", "ip", "mse")
    # trust caps of one LM step (step 4 of the algorithm); a_corr: fraction of Ip per correction amplitude per step
    max_step: Dict[str, float] = field(default_factory=lambda: dict(s_pfast=0.1, s_cd=0.1, s_bs=0.2, a_corr=0.04,
                                                                    ip_rel=0.02, s_temp=0.05, s_press=0.05))
    final_gn_step: bool = True           # take the undamped GN step of the converged test (accepted within noise)
    jacobian_steps: str = "broyden"      # "broyden" (default), "consistent" or "lagged": the columns used for the
    #                                      optimizer's STEPS (stopping tests and covariance always use consistent
    #                                      columns); "consistent" computes consistent columns at every center
    ip_target: str = "fitted"            # "fitted": ip_rel joins the parameters (Ip row its datum); "measured":
    #                                      the Ip target is held at the measured value
    # NON-DEFAULT robustness options (module docstring, "Robustness options"):
    noise_retries: int = 0               # 1: a failed noise re-solve is repeated once from a stated other state
    stall_diagnostics: bool = False      # True: at a stall, RECORD central-column tests and the noise at the center
    stall_central_columns: bool = False  # True: at a stall, the same stopping tests and steps on central columns once
    # Moving anchor target (:func:`reconstruct`, "anchor_follow"), ON by default:
    anchor_follow: bool = True           # True (default): after the fit, move the anchor target toward the solved boundary and
    #                                      refit, while the fitted groups' chi^2 falls (the weight never changes)
    anchor_follow_fraction: float = 1.0  # fraction of the way to the solved boundary per move (1.0: a full step)
    anchor_follow_max_steps: int = 8     # cost bound: at most this many moves
    # first-fit statuses after which the moves may start (:func:`reconstruct`, "Moves after a first fit that did not
    # converge"); default: the converged statuses and a stalled first fit; ("converged", "converged_within_noise")
    # starts the moves only after a converged first fit; "max_iter" may be added
    anchor_follow_after: Sequence[str] = ("converged", "converged_within_noise", "stalled_no_significant_descent")
    # run-time option of the moving anchor target, ON by default (:func:`reconstruct`, "Final Jacobian of the returned
    # fit only")
    anchor_follow_defer_final_jacobian: bool = True
    # keep rule of a move of the anchor target (:func:`reconstruct`, "Keep rule of a move"): "significance" (default:
    # a fall of chi2['data'] beyond the fit's chi^2 noise and beyond what the move's effective parameters explain at
    # level anchor_keep_alpha; the boundary's freedom counted in dof) or "any_decrease" (any fall of chi2['data'])
    anchor_keep_rule: str = "significance"
    anchor_keep_alpha: float = 0.05
    # geometry of a move of the anchor target (:func:`reconstruct`, "Geometry of a move"): "ray" (default: the fraction
    # of the way to the first psi_N = 1 along the ray from the solved axis) or "normal" (along the target polygon's
    # local outward normal within +-anchor_normal_window_mm, plasma side of the X-point half-planes only, each point's
    # move capped at min(anchor_move_cap_factor x the step's median move, anchor_move_cap_mm); a point without an
    # admissible crossing or over the cap stays this step, recorded); points within anchor_xpoint_radius_mm of an
    # active X-point: anchor_xpoint_points = "move" | "hold" | "drop" ("hold" and "drop" with "normal" only)
    anchor_move_geometry: str = "ray"
    anchor_normal_window_mm: float = 50.0
    anchor_move_cap_factor: float = 3.0
    anchor_move_cap_mm: float = 20.0
    anchor_xpoint_points: str = "move"
    anchor_xpoint_radius_mm: float = 50.0
    # ramp-up term (current_model.ramp_term; RAMP_RULES): "auto" (default, RAMP_AUTO_RULE: the "held" fit above
    # RAMP_AUTO_MIN_RATE, else the "off" fit bit for bit), "off" (no term; the tree before the option, byte for byte)
    # or "held" (s_ramp = s_meas, no new fitted parameter; RAMP_MEASURE_RULE).  ramp_measure: the measured d|Ip|/dt at
    # the slice, a dict with "dip_dt_A_per_s" (and optionally "t_s", "history" = {"t_s": [...], "ip_abs_A": [...]}
    # for the lagged rate's record, and "record", the trace and window); supplied by a front end (machines.d3d does,
    # from the EFIT run's measured Ip); under "auto" it may instead be {"unavailable": <reason>} (the front end found
    # no measured rate: the "off" fit, with the reason recorded).  The rule is always recorded in the settings, the
    # measure only under "held" (under "auto" the record's ramp block states the measure and the choice).
    ramp_rule: str = "auto"
    ramp_measure: Any = None

    def __post_init__(self):
        for what, given in (("priors", self.priors), ("bounds", self.bounds), ("max_step", self.max_step)):
            unknown = sorted(str(k) for k in set(given) - set(PARAMETERS))
            if unknown:
                raise ValueError(f"FitSettings.{what}: unknown parameter name(s) {unknown}; the keys are the parameter "
                                 f"names {sorted(PARAMETERS)} ('a_corr' sets every correction amplitude)")
        for name, b in self.bounds.items():
            if len(tuple(b)) != 2 or not float(b[0]) < float(b[1]):
                raise ValueError(f"FitSettings.bounds[{name!r}] must be (lo, hi) with lo < hi, got {b!r}")
        if self.jacobian_steps not in JACOBIAN_STEP_KINDS:
            raise ValueError(f"jacobian_steps must be one of {JACOBIAN_STEP_KINDS}")
        if isinstance(self.noise_retries, bool) or int(self.noise_retries) != self.noise_retries \
                or not 0 <= self.noise_retries <= len(NOISE_RETRY_STEPS):
            raise ValueError(f"noise_retries must be a whole number from 0 to {len(NOISE_RETRY_STEPS)}")
        if not isinstance(self.stall_diagnostics, bool):
            raise ValueError("stall_diagnostics must be True or False")
        if not isinstance(self.stall_central_columns, bool):
            raise ValueError("stall_central_columns must be True or False")
        if self.ip_target not in IP_TARGETS:
            raise ValueError(f"ip_target must be one of {IP_TARGETS}")
        if not isinstance(self.anchor_follow, bool):
            raise ValueError("anchor_follow must be True or False")
        if not 0.0 < float(self.anchor_follow_fraction) <= 1.0:
            raise ValueError("anchor_follow_fraction must be in (0, 1]")
        if isinstance(self.anchor_follow_max_steps, bool) or int(self.anchor_follow_max_steps) != \
                self.anchor_follow_max_steps or self.anchor_follow_max_steps < 1:
            raise ValueError("anchor_follow_max_steps must be a whole number >= 1")
        after = self.anchor_follow_after
        if isinstance(after, str) or not all(isinstance(s, str) for s in after) \
                or not set(CONVERGED_STATUSES) <= set(after) \
                or not set(after) <= set(CONVERGED_STATUSES) | set(ANCHOR_FOLLOW_AFTER_EXTRA):
            raise ValueError(f"anchor_follow_after must be a sequence of statuses holding {CONVERGED_STATUSES} and "
                             f"optionally any of {ANCHOR_FOLLOW_AFTER_EXTRA}")
        if self.ip_target == "measured" and "ip_rel" in self.free:
            raise ValueError("ip_rel is free but ip_target='measured' holds the Ip target: choose one")
        if not isinstance(self.anchor_follow_defer_final_jacobian, bool):
            raise ValueError("anchor_follow_defer_final_jacobian must be True or False")
        if self.anchor_keep_rule not in ANCHOR_KEEP_RULES:
            raise ValueError(f"anchor_keep_rule must be one of {ANCHOR_KEEP_RULES}")
        if not 0.0 < float(self.anchor_keep_alpha) < 1.0:
            raise ValueError("anchor_keep_alpha must be in (0, 1)")
        if self.anchor_move_geometry not in ANCHOR_MOVE_GEOMETRIES:
            raise ValueError(f"anchor_move_geometry must be one of {ANCHOR_MOVE_GEOMETRIES}")
        if self.anchor_xpoint_points not in ANCHOR_XPOINT_MODES:
            raise ValueError(f"anchor_xpoint_points must be one of {ANCHOR_XPOINT_MODES}")
        if self.anchor_xpoint_points != "move" and self.anchor_move_geometry != "normal":
            raise ValueError("anchor_xpoint_points 'hold' / 'drop' act under anchor_move_geometry='normal' only")
        for n in ("anchor_normal_window_mm", "anchor_move_cap_factor", "anchor_move_cap_mm", "anchor_xpoint_radius_mm"):
            v = getattr(self, n)
            if isinstance(v, bool) or not np.isfinite(float(v)) or float(v) <= 0.0:
                raise ValueError(f"{n} must be a positive number")
        if self.ramp_rule not in RAMP_RULES:
            raise ValueError(f"ramp_rule must be one of {RAMP_RULES}")
        if self.ramp_measure is not None and not _ramp_unavailable(self.ramp_measure):
            _ramp_dipdt(self.ramp_measure)

    def as_dict(self):
        d = asdict(self)
        # the options below are recorded only when in use, so the default record is as before they existed
        if not self.stall_central_columns:
            d.pop("stall_central_columns", None)
        if self.ramp_rule != "held":
            # "off" and the default "auto": the rule is stated, the measure is not (under "auto" the fit record's
            # ramp block states the measure and the choice)
            d.pop("ramp_measure", None)
        return d


def _ramp_dipdt(measure):
    """The measured d|Ip|/dt [A/s] of a :attr:`FitSettings.ramp_measure` (checked: a dict with a finite
    ``dip_dt_A_per_s``)."""
    if not isinstance(measure, dict) or "dip_dt_A_per_s" not in measure:
        raise ValueError("ramp_measure must be a dict with 'dip_dt_A_per_s' (the measured d|Ip|/dt [A/s])")
    v = measure["dip_dt_A_per_s"]
    if isinstance(v, (bool, np.bool_, str, bytes)) or v is None or not np.isfinite(float(v)):
        raise ValueError(f"ramp_measure['dip_dt_A_per_s'] must be a finite number, got {v!r}")
    return float(v)


def _ramp_unavailable(measure):
    """The reason a front end found no measured rate (``{"unavailable": <reason>}``), or None."""
    if isinstance(measure, dict) and "dip_dt_A_per_s" not in measure and isinstance(measure.get("unavailable"), str):
        return measure["unavailable"]
    return None


def ramp_auto_choice(measure, assembly):
    """The "auto" rule's choice (:data:`RAMP_AUTO_RULE`) from the measure (:attr:`FitSettings.ramp_measure`) and the
    first center's assembly (its ``currents_A``; no solve): ``(choice, reason, dip_dt [A/s] or None, I_ind [A] or
    None, s_meas [1/s] or None)``, choice "held" or "off".  Never raises for a missing or unusable measure: the choice
    is then "off" with the reason."""
    if measure is None:
        return "off", "no measured rate: no ramp_measure was supplied", None, None, None
    why = _ramp_unavailable(measure)
    if why is not None:
        return "off", f"no measured rate: {why}", None, None, None
    dip = _ramp_dipdt(measure)
    try:
        cur = assembly["currents_A"]
        i_ind = float(cur["ohmic"]) + float(cur["correction"])
    except (KeyError, TypeError, ValueError) as exc:
        return "off", f"no inductive current at the first center ({type(exc).__name__}: {exc})"[:300], dip, None, None
    if not (np.isfinite(i_ind) and i_ind > 0.0):
        return "off", f"the first center's inductive current is not positive ({i_ind!r} A)", dip, i_ind, None
    s_meas = dip / i_ind
    if s_meas > RAMP_AUTO_MIN_RATE:
        return "held", f"rising current above the threshold (s_meas {s_meas:.6g}/s > {RAMP_AUTO_MIN_RATE:g}/s)", \
            dip, i_ind, s_meas
    if s_meas < 0.0:
        why = "falling current"
    elif s_meas == 0.0:
        why = "flat current"
    else:
        why = "rate at or below the threshold"
    return "off", f"{why} (s_meas {s_meas:.6g}/s, threshold {RAMP_AUTO_MIN_RATE:g}/s)", dip, i_ind, s_meas


def _ramp_after_first_fit(base, fr):
    """Settings of the fits after the first of a reconstruction (the moves): under "auto", a first fit that chose
    "off" makes the later fits "off" (they start from parameters that carry no rate, so they would decide again from
    another state); a "held" choice is carried by the parameters (``ramp_s_meas``).  Returns ``(settings, the first
    fit's ramp block or None)``."""
    if base.ramp_rule != "auto":
        return base, None
    r0 = (fr.record or {}).get("ramp") if isinstance(getattr(fr, "record", None), dict) else None
    if isinstance(r0, dict) and r0.get("choice") == "off":
        return replace(base, ramp_rule="off"), r0
    return base, r0


def _ramp_final_record(fr, r0):
    """The returned fit's ramp block under "auto": the first fit's decision (a record only)."""
    if r0 is None or not isinstance(getattr(fr, "record", None), dict):
        return
    if r0.get("choice") == "off":
        fr.record["ramp"] = r0
    elif isinstance(fr.record.get("ramp"), dict):
        fr.record["ramp"].update({k: r0[k] for k in ("rule", "choice", "reason", "threshold", "auto_rule", "s_meas")
                                  if k in r0})


def ramp_lagged_rate(history, t, tau, i_ind):
    """The lagged ramp rate (:data:`RAMP_LAGGED_RULE`, a record only): ``(s_lag [1/s], coverage, n_samples)`` from the
    measured history ``{"t_s": [...], "ip_abs_A": [...]}`` up to the slice time ``t`` [s], the diffusion time ``tau``
    [s] and the inductive current ``i_ind`` [A]."""
    ts = np.asarray(history["t_s"], dtype=float)
    ip = np.asarray(history["ip_abs_A"], dtype=float)
    keep = np.isfinite(ts) & np.isfinite(ip) & (ts <= float(t) + 1e-9)
    ts, ip = ts[keep], ip[keep]
    order = np.argsort(ts)
    ts, ip = ts[order], ip[order]
    if ts.size < 2:
        return float("nan"), 0.0, int(ts.size)
    rate = np.diff(ip) / np.diff(ts)
    wgt = np.exp(-(float(t) - ts[1:]) / tau) - np.exp(-(float(t) - ts[:-1]) / tau)
    return (float(np.sum(rate * wgt)) / float(i_ind), float(1.0 - np.exp(-(float(t) - ts[0]) / tau)), int(ts.size))


def _expand(free):
    """Free parameter names expanded (``a_corr`` -> one entry per correction dipole).  A single amplitude may be named
    (``a_corr_<k>``): the amplitudes not named are then held at their starting values (``params0``, else 0)."""
    single = [f"a_corr_{k}" for k in range(_cm.N_CORRECTIONS)]
    out = []
    for name in free:
        if name == "a_corr":
            out += single
        elif name in PARAMETERS or name in single:
            out.append(name)
        else:
            raise ValueError(f"unknown parameter {name!r}; known: {sorted(PARAMETERS)} and {single}")
    if len(set(out)) != len(out):
        raise ValueError(f"a parameter is named twice in free {tuple(free)!r} ('a_corr' names every amplitude)")
    return out


def _spec(name, settings):
    """The specification of parameter ``name`` (``a_corr_<k>``: the ``a_corr`` family's) with the overrides of
    ``settings.priors`` and ``settings.bounds``, keyed by the family name as ``max_step`` is."""
    family = "a_corr" if name.startswith("a_corr_") else name
    base = PARAMETERS[family]
    prior = settings.priors.get(family, base["prior"])
    bounds = settings.bounds.get(family, base["bounds"])
    return dict(prior=tuple(prior), bounds=tuple(bounds), step0=base["step0"], unit=base["unit"], note=base["note"])


def _step_cap(name, settings):
    """The trust cap of one LM step in parameter ``name`` (keys as ``max_step``)."""
    key = "a_corr" if name.startswith("a_corr_") else name
    return settings.max_step.get(key, FitSettings().max_step[key])


def _to_params(theta, names, base):
    p = _cm.full_params(base)
    a = list(p["a_corr"])
    for n, v in zip(names, theta):
        if n.startswith("a_corr_"):
            a[int(n.split("_")[-1])] = float(v)
        else:
            p[n] = float(v)
    p["a_corr"] = tuple(a)
    return p


def _from_params(p, names):
    p = _cm.full_params(p)
    out = []
    for n in names:
        out.append(p["a_corr"][int(n.split("_")[-1])] if n.startswith("a_corr_") else p[n])
    return np.array(out, dtype=float)


# ============================================================== residuals
def fit_groups(ms, settings):
    """The groups that enter the fit and why others do not."""
    use, why = [], {}
    for g in settings.fit_groups:
        if g not in ms.groups:
            why[g] = "absent from the measurement set"
            continue
        if g == "mse" and not bool(ms.groups[g].meta.get("er_corrected", False)):
            why[g] = "MSE not declared E_r-corrected: not a fit constraint"
            continue
        use.append(g)
    return use, why


def _score_map(fm):
    """The orientation map of the forward model's solved frame for :func:`.score.score`
    (:meth:`.forward.ForwardModel.score_map`; None, the identity, for Ip > 0 or a forward model without one)."""
    get = getattr(fm, "score_map", None)
    return None if get is None else get()


#: Definition of ``q_0`` of :func:`q_record`.
Q0_DEFINITION = ("|q| at the magnetic axis in closed form, |F0| / (R0 sqrt(psi_RR psi_ZZ - psi_RZ^2)) "
                 "(record['q_axis']['q0']); q_psin_0p02 is |q| at psi_N = 0.02, the solver's own q_0")


def q_record(stats, orientation, q_axis=None):
    """``|q|`` on axis (``q_0``: the closed-form axis value ``q_axis["q0"]`` of :func:`q_axis_record`, ``None``
    without that record), at psi_N 0.95 and 0.9 of a solved state's statistics, and at psi_N = 0.02
    (``q_psin_0p02``, the solver's statistic ``q_0``), with the helicity signs of the discharge
    (:meth:`.orientation.Orientation.helicity`): the solver's q carries the sign of F0 in its own frame, the record
    states magnitudes and the signs apart.  A record only."""
    st = stats or {}
    out = {k: (None if st.get(k) is None else _ori.q_magnitude(st[k])) for k in ("q_95", "q_90")}
    q0 = (q_axis or {}).get("q0") if isinstance(q_axis, dict) else None
    out["q_0"] = None if q0 is None else float(q0)
    out["q_psin_0p02"] = None if st.get("q_0") is None else _ori.q_magnitude(st["q_0"])
    out["q_0_definition"] = Q0_DEFINITION
    out["helicity"] = None if orientation is None else orientation.helicity()
    out["note"] = "|q|; the direction of the field-line winding is in helicity"
    return out


#: psi_N of the traced surfaces of the axis cross-check of :func:`q_axis_record` (straight line in psi_N).
Q_AXIS_TRACE_PSIN = (0.01, 0.015, 0.02, 0.025, 0.03)
#: psi_N of the traced part of the q profile of :func:`q_axis_record` (after the axis point psi_N = 0).  The outer
#: limit is fixed at 0.995: q diverges at a separatrix, and the record does not trace closer to it; a failed trace
#: is NaN and the record states the outermost finite point.
Q_PROFILE_AXIS_PSIN = tuple(np.linspace(0.01, 0.995, 100).tolist())


def _closed_form_axis_q(gs, patches):
    """The closed-form axis q of the solver's present state on each patch size of ``patches`` (nodes nearest the
    axis): ``(R0, Z0, F0, {n: hessian}, {n: signed q0})`` (:func:`q_axis_record`).  Raises on failure."""
    from . import coordinates as _co
    r0, z0 = (float(v) for v in gs.o_point)
    f0 = float(np.asarray(gs.get_profiles(psi=np.array([0.0]))[1], float)[0])
    psi = np.asarray(gs.get_psi(False), float)
    r, z = np.asarray(gs.r, float)[:, 0], np.asarray(gs.r, float)[:, 1]
    hs = {m: _co.psi_hessian_patch(r, z, psi, r0, z0, m) for m in patches}
    qs = {m: _co.q_axis_closed_form(f0, r0, h) for m, h in hs.items()}
    return r0, z0, f0, hs, qs


def q_axis_record(gs, n_nodes=None):
    """RECORD that steers nothing: q at the magnetic axis of the solver's present state and a q profile that reaches
    the axis (module docstring).  ``q0`` is ``|F0| / (R0 sqrt(psi_RR psi_ZZ - psi_RZ^2))`` with F0 the solver's F
    at psi_N = 0, R0 its axis and the second derivatives of :func:`.coordinates.psi_hessian_patch` on the
    ``n_nodes`` (default :data:`.coordinates.Q_AXIS_PATCH_NODES`) nodes nearest the axis; ``q0_solver_signed`` keeps
    the sign the solver's q carries (that of F0 in its frame), the helicity of the discharge is in
    ``record["q"]``.  ``patch_sensitivity``: the same value with half and twice the nodes and the largest relative
    deviation from ``q0``.  ``cross_check``: the straight-line extrapolation in psi_N of the traced ``|q|`` on
    :data:`Q_AXIS_TRACE_PSIN` and its difference from ``q0``.  ``profile``: psi_N = 0 (``q0``) and
    :data:`Q_PROFILE_AXIS_PSIN` with the traced ``|q|``.  A failure of any part is stated in the record and never
    raised."""
    from . import coordinates as _co
    n = int(_co.Q_AXIS_PATCH_NODES if n_nodes is None else n_nodes)
    out = dict(method="F0 / (R0 sqrt(psi_RR psi_ZZ - psi_RZ^2)); second derivatives of psi from a least-squares "
                      "quadratic fit on the solver nodes nearest the axis",
               patch_rule=f"the {n} nodes nearest the axis in (R, Z)", note="|q|; the solver's q carries the sign "
               "of F0 in its frame; the direction of the field-line winding is in record['q']['helicity']")
    try:
        r0, z0, f0, hs, qs = _closed_form_axis_q(gs, (max(6, n // 2), n, 2 * n))
        q0s = qs[n]
        out.update(q0=_ori.q_magnitude(q0s), q0_solver_signed=q0s, F0=f0, R0=r0, Z0=z0,
                   hessian={k: hs[n][k] for k in ("psi_rr", "psi_zz", "psi_rz", "grad", "radius_m", "rms")},
                   n_nodes=n, patch_sensitivity=dict(
                       n_nodes=list(qs), q0=[_ori.q_magnitude(v) for v in qs.values()],
                       max_rel_deviation=float(max(abs(abs(v) - abs(q0s)) for v in qs.values()) / abs(q0s))))
    except Exception as exc:  # noqa: BLE001 -- a record: any failure is stated, never raised
        out.update(q0=float("nan"), error=f"{type(exc).__name__}: {exc}"[:300])
    try:
        xs = np.asarray(Q_AXIS_TRACE_PSIN, float)
        qt = np.abs(np.asarray(gs.get_q(psi=xs)[1], float))
        ex = _co.q_axis_linear_extrapolation(xs, qt)
        q0 = out.get("q0", float("nan"))
        out["cross_check"] = dict(method="straight-line least squares in psi_N of the traced |q|", psi_n=xs, q=qt,
                                  q0=ex["q0"], slope=ex["slope"], rms_rel=ex["rms_rel"],
                                  difference=float(q0 - ex["q0"]), rel_difference=float((q0 - ex["q0"]) / ex["q0"]))
    except Exception as exc:  # noqa: BLE001
        out["cross_check"] = dict(error=f"{type(exc).__name__}: {exc}"[:300])
    try:
        xp = np.asarray(Q_PROFILE_AXIS_PSIN, float)
        qp = np.abs(np.asarray(gs.get_q(psi=xp)[1], float))
        fin = np.isfinite(qp)
        out["profile"] = dict(psi_n=np.concatenate(([0.0], xp)), q=np.concatenate(([out.get("q0", np.nan)], qp)),
                              axis_point="psi_N = 0 is the closed-form q0; the rest is the traced |q|",
                              outer_limit="fixed at psi_N = 0.995", n_failed_traces=int(np.count_nonzero(~fin)),
                              outermost_finite_psi_n=(float(xp[fin][-1]) if fin.any() else None))
    except Exception as exc:  # noqa: BLE001
        out["profile"] = dict(error=f"{type(exc).__name__}: {exc}"[:300])
    return out


#: Keys of a solved state's statistics that hold q (stated as ``|q|`` in the records).
Q_STATS_KEYS = ("q_0", "q_95", "q_90")


def stats_record(stats):
    """A solved state's statistics for the records: ``q_0``, ``q_95`` and ``q_90`` as ``|q|``, the solver's signed
    values beside them in ``q_solver_signed`` (the solver's q carries the sign of F0 in its own frame; the helicity
    of the discharge is in ``record["q"]``), every other entry unchanged.  A record only."""
    if not isinstance(stats, dict):
        return stats
    out = dict(stats)
    signed = {k: stats[k] for k in Q_STATS_KEYS if stats.get(k) is not None}
    out.update({k: _ori.q_magnitude(v) for k, v in signed.items()})
    out["q_solver_signed"] = signed
    return out


def residual_vector(fm, ms, groups, settings, coil_roles, gs=None):
    """Normalized residuals of the fit groups on the solver's current state, plus the score table.  ``gs``: another
    solved TokaMaker object of the same discharge scored in place of the forward model's own (the export re-score,
    :func:`score_state`); the forward model's orientation map is used for it (None: the forward model's solver)."""
    tab = score(fm.gs if gs is None else gs, ms, groups=groups, orientation=_score_map(fm))
    parts, index = [], []
    for g in groups:
        r = np.asarray(tab.residual(g), dtype=float)
        if g == "pf_current":
            grp = ms.groups[g]
            used = tab.used(g)
            names = coil_names(grp)
            lab = [names[i] for i in np.nonzero(used)[0]]
            keep = np.array([coil_roles.get(n) == "fitted" for n in lab], dtype=bool)
            r = r[keep]
            lab = [lab_i for lab_i, k in zip(lab, keep) if k]
        else:
            grp = ms.groups[g]
            lab = [grp.labels[i] for i in np.nonzero(tab.used(g))[0]]
        parts.append(r)
        index += [(g, s) for s in lab]
    off = flux_offset_record(tab) if "flux_loop" in groups else None
    if off is not None and off.get("prior") is not None:
        # the fitted loop offset's reference prior row (module docstring): one more datum of the objective
        c0, s0 = (float(v) for v in off["prior"])
        parts.append(np.array([(float(off["offset"]) - c0) / s0]))
        index.append(("flux_offset_prior", "offset"))
    return (np.concatenate(parts) if parts else np.zeros(0)), index, tab


#: Rule of :func:`score_state` (the record of the export re-score states it).
SCORE_STATE_RULE = ("the fit's own data rows evaluated on a solved state: the residuals of residual_vector (the fit "
                    "groups, the channels and weights of the measurement set, fitted coils only for pf_current, the "
                    "loop offset's prior row when present) with the forward model's orientation map; chi^2 by group "
                    "as the fit's chi2['fit_groups'] and chi2['data'] = sum of the squared data rows; no prior rows")


def score_state(fm, settings, groups, gs=None):
    """RECORD that steers nothing: the fit's data rows on a solved state (:data:`SCORE_STATE_RULE`).  ``gs`` None
    scores the forward model's own solver as it stands; another TokaMaker object (the export solve's) is scored with
    the same rows, weights and conventions.  Returns ``by_group`` (as ``chi2["fit_groups"]``), ``data``, ``n_data``,
    ``index`` (the (group, channel) rows), ``excluded`` (valid channels the state could not model) and ``notes``."""
    coil_roles = {n: v["role"] for n, v in fm.rows_record["coils"]["per_coil"].items()}
    r, idx, tab = residual_vector(fm, fm.ms, list(groups), settings, coil_roles, gs=gs)
    by = {g: float(np.sum(r[[i for i, (gg, _) in enumerate(idx) if gg == g]] ** 2)) for g in groups}
    off_rows = [i for i, (gg, _) in enumerate(idx) if gg == "flux_offset_prior"]
    if off_rows:
        by["flux_offset_prior"] = float(np.sum(r[off_rows] ** 2))
    return dict(by_group=by, data=float(r @ r), n_data=int(r.size), index=[[str(a), str(b)] for a, b in idx],
                excluded={k: [list(map(str, e)) for e in v] for k, v in tab.excluded.items()},
                notes=list(tab.notes))


def _offset_params(tab, groups):
    """Number of fitted loop-offset parameters in the fit groups' score table (0 or 1; module docstring)."""
    off = flux_offset_record(tab) if "flux_loop" in groups else None
    return 0 if off is None else int(off["n_extra_params"])


def _prior_rows(theta, names, settings):
    rows, lab = [], []
    for n, v in zip(names, theta):
        mu, sig = _spec(n, settings)["prior"]
        if sig is not None:
            rows.append((v - mu) / sig)
            lab.append(("prior", n))
    return np.array(rows, dtype=float), lab


def _prior_jac(names, settings):
    J = []
    for j, n in enumerate(names):
        mu, sig = _spec(n, settings)["prior"]
        if sig is not None:
            row = np.zeros(len(names))
            row[j] = 1.0 / sig
            J.append(row)
    return np.array(J).reshape(-1, len(names))


def constraints_table(tab, ms, groups):
    """``equilibrium.time_slice[:].constraints``-compatible table of one score table: per group a list
    of ``{source, measured, measured_error_upper, reconstructed, weight, chi_squared}`` over the used
    channels (IMAS DD names; MSE in the group's own quantity)."""
    names = {"mse": "mse_polarisation_angle"}
    out = {}
    for g in groups:
        grp = ms.groups[g]
        use = tab.used(g)
        model = np.asarray(tab.model[g], dtype=float)
        rows = []
        for i in np.nonzero(use)[0]:
            r = grp.weight[i] * (model[i] - grp.measured[i]) / grp.sigma[i]
            rows.append(dict(source=str(grp.labels[i]), measured=float(grp.measured[i]),
                             measured_error_upper=float(grp.sigma[i]), reconstructed=float(model[i]),
                             weight=float(grp.weight[i]), chi_squared=float(r * r)))
        out[names.get(g, g)] = rows
    return out


# ============================================================== the fit
@dataclass
class FitResult:
    status: str
    params: Dict[str, Any]
    free: Sequence[str]
    theta: np.ndarray
    sigma: np.ndarray
    covariance: np.ndarray
    chi2: Dict[str, Any]
    record: Dict[str, Any]


def _consistent(fm, kin, src, params, cfg, start, label, initial_profiles=None, start_geometry=None, state_fn=None):
    kw = {} if start_geometry is None else dict(start_geometry=start_geometry)
    if state_fn is not None:
        kw["state_fn"] = state_fn
    return _cm.consistent_solve(fm, kin, src, params, cfg, start=start, label=label,
                                initial_profiles=initial_profiles, **kw)


def _scaled_state_fn(state_fn, params, base_ip=None):
    """``state_fn`` with the supplied state scaled to the forward solve's Ip target ``|base_ip| (1 + ip_rel)``.
    The state's own current is its ``meta["ip_A"]`` (the Ip boundary value it was advanced to; set by the caller
    that advanced it), so a state that already carries the target is NOT rescaled; a state without that record is
    taken to carry ``base_ip``.  A state function whose state depends on the parameters (attribute
    ``takes_parameters``, :func:`.current_model.call_state_fn`) receives ``params``.  None when there is no
    state function."""
    if state_fn is None:
        return None
    k = 1.0 + float(_cm.full_params(params).get("ip_rel", 0.0))

    def fn(lag, _params=None):
        st = _cm.call_state_fn(state_fn, lag, params)
        ip_s = (st.meta or {}).get("ip_A")
        f = (abs(float(base_ip)) * k / abs(float(ip_s))) if (ip_s and base_ip is not None) else k
        return st if f == 1.0 else _cm.scale_state(st, f, ip_A=None if ip_s is None or base_ip is None
                                                    else abs(float(base_ip)) * k)
    fn.takes_parameters = bool(getattr(state_fn, "takes_parameters", False))
    return fn


# ============================================================== the profile model
class ProfileModel:
    """What the fit asks of a profile model: its parameters and their priors, and a consistent equilibrium at a
    parameter vector.  The fit (:func:`_reconstruct`) reaches the model only through these methods; the model is
    constructed bound to its own inputs.  :class:`KineticProfileModel` is the implementation in use.

    * ``parameter_names(free)``: the free list of the settings expanded to one entry per fitted number;
    * ``family(name)``: the family of an entry, the key of :attr:`FitSettings.priors`, ``bounds`` and ``max_step``;
    * ``spec(name, settings)``: ``prior`` (mean, sigma; sigma None: no prior row), ``bounds``, ``step0``, ``unit``,
      ``note`` of an entry under the settings' overrides;
    * ``step_cap(name, settings)``: the trust cap of one LM step in an entry (default: ``settings.max_step`` of its
      family);
    * ``base_params(given)``, ``to_params(theta, names, base)``, ``from_params(params, names)``: the model's
      parameter dictionary and the fit's vector;
    * ``start_value(name, given, base, settings)``: the starting value of an entry;
    * ``prior_rows(theta, names, settings)`` -> (rows, labels) and ``prior_jac(names, settings)`` -> their
      Jacobian: the prior part of the objective (any rows with their Jacobian);
    * ``evaluate(fm, params, start, label, initial_profiles=None, start_geometry=None)``: the consistent
      equilibrium on ``fm`` (a :class:`.current_model.ConsistentResult`);
    * ``lagged_evaluate(fm, lag, params, label)``: one forward solve with a center's lagged inputs
      (``jacobian_steps="lagged"``), as :func:`.current_model.lagged_solve` returns it;
    * ``geometry_of(result, snapshot)``: the start-geometry hand-off of a solve that starts from ``snapshot``;
    * ``records(center, settings, branch_jacobians)``: the model's records of the final center (a dict, in order).
    """

    def parameter_names(self, free):
        raise NotImplementedError

    def family(self, name):
        raise NotImplementedError

    def spec(self, name, settings):
        raise NotImplementedError

    def step_cap(self, name, settings):
        key = self.family(name)
        return settings.max_step.get(key, FitSettings().max_step[key])

    def base_params(self, given):
        raise NotImplementedError

    def to_params(self, theta, names, base):
        raise NotImplementedError

    def from_params(self, params, names):
        raise NotImplementedError

    def start_value(self, name, given, base, settings):
        raise NotImplementedError

    def prior_rows(self, theta, names, settings):
        raise NotImplementedError

    def prior_jac(self, names, settings):
        raise NotImplementedError

    def evaluate(self, fm, params, start, label, initial_profiles=None, start_geometry=None):
        raise NotImplementedError

    def lagged_evaluate(self, fm, lag, params, label):
        raise NotImplementedError

    def geometry_of(self, result, snapshot):
        raise NotImplementedError

    def records(self, center, settings, branch_jacobians):
        raise NotImplementedError


class KineticProfileModel(ProfileModel):
    """The kinetic profile model: :mod:`.current_model` iterated to consistency with the forward solve
    (:func:`.current_model.consistent_solve`) over the kinetic inputs ``kin``, the sources ``src`` and the
    settings ``cfg``; parameters :data:`PARAMETERS` (``a_corr``: one amplitude per correction dipole).

    ``state_fn`` (default None: the steady state, the single-slice model): a supplied current state for every
    evaluation (the time-dependent path, :mod:`.current_model` module docstring), passed to the consistent solve and to
    the lagged solve scaled to each evaluation's Ip target (:func:`_scaled_state_fn`)."""

    def __init__(self, kin, src, cfg, state_fn=None):
        self.kin, self.src, self.cfg = kin, src, cfg
        self.state_fn = state_fn

    def parameter_names(self, free):
        return _expand(free)

    def family(self, name):
        return "a_corr" if name.startswith("a_corr_") else name

    def spec(self, name, settings):
        return _spec(name, settings)

    def step_cap(self, name, settings):
        return _step_cap(name, settings)

    def base_params(self, given):
        return _cm.full_params(given)

    def to_params(self, theta, names, base):
        return _to_params(theta, names, base)

    def from_params(self, params, names):
        return _from_params(params, names)

    def start_value(self, name, given, base, settings):
        """The prior mean, or the given value (``a_corr``: the given amplitudes, else the prior mean or 0)."""
        mu = self.spec(name, settings)["prior"][0]
        if name.startswith("a_corr_"):
            return base["a_corr"][int(name.split("_")[-1])] if "a_corr" in given else (mu or 0.0)
        if name in given and given[name] is not None:
            return float(given[name])
        if mu is not None:
            return mu
        if base.get(name) is not None:
            return float(base[name])
        raise ValueError(f"no starting value for {name}")

    def prior_rows(self, theta, names, settings):
        return _prior_rows(theta, names, settings)

    def prior_jac(self, names, settings):
        return _prior_jac(names, settings)

    def evaluate(self, fm, params, start, label, initial_profiles=None, start_geometry=None):
        kw = {} if start_geometry is None else dict(start_geometry=start_geometry)
        if self.state_fn is not None:
            kw["state_fn"] = _scaled_state_fn(self.state_fn, params, getattr(fm, "ip_measured", None))
        return _consistent(fm, self.kin, self.src, params, self.cfg, start, label, initial_profiles, **kw)

    def lagged_evaluate(self, fm, lag, params, label):
        if self.state_fn is None:
            return _cm.lagged_solve(fm, lag, self.kin, self.src, params, self.cfg, label=label)
        st = _scaled_state_fn(self.state_fn, params, getattr(fm, "ip_measured", None))(lag)
        return _cm.lagged_solve(fm, lag, self.kin, self.src, params, self.cfg, label=label, state=st)

    def geometry_of(self, result, snapshot):
        return _cm.final_geometry_of(result, snapshot)

    def records(self, center, settings, branch_jacobians):
        """The correction's steady core effect, the core treatment of the final center and what the q floor did
        (records only, nothing reads them)."""
        cfg = self.cfg
        out = {}
        if self.state_fn is not None:
            # a time-series filter fit: the series records it per slice in the form the slice used
            out["correction_core_effect"] = dict(computed=False, reason="time-dependent path: recorded by the series "
                                                                        "in the slice record")
        else:
            out["correction_core_effect"] = _correction_effect_record(center, self.kin, self.src, cfg, settings)
        # the core treatment of the final center: core_relaxation, q_floor, whether the floor acted, the floor radius
        out["core"] = ((center["res"].assembly or {}).get("core") if center is not None and center["res"].assembly
                       else dict(core_relaxation=cfg.core_relaxation, q_floor=float(cfg.q_floor),
                                 note="no consistent center"))
        # whether the data pull the core below the floor: a record only, nothing reads it
        out["core_vs_floor"] = _cm.core_vs_floor_record(out["core"], out["correction_core_effect"])
        # what the q floor did (achieved q0 / q_min, region, loop voltage, l_i(1), current moved): a record only
        res_c = center["res"] if center is not None else None
        q_chk = (getattr(res_c, "record", None) or {}).get("q_check")
        lag_c = getattr(res_c, "lag", None)
        phys_c = lag_c.get("phys") if isinstance(lag_c, dict) else None
        q_eq = None if phys_c is None else phys_c.get("q")
        q_tr = None if phys_c is None else phys_c.get("q_axis")
        q_s0 = (getattr(getattr(res_c, "solve", None), "stats", None) or {}).get("q_0")
        out["floor_effect"] = _cm.floor_effect_record(out["core"], q_chk, q_eq, q_tr, q_s0)
        # whether the floor's branch changed between the assemblies of this fit: a record only, nothing reads it
        out["floor_branch_record"] = _cm.branch_flip_record(_cm.current_branch_log(), branch_jacobians, out["core"])
        return out


@dataclass
class FitProblem:
    """The free parameters, fit groups, starting vector, bounds and trust caps of one fit (:func:`fit_problem`)."""
    names: list
    groups: list
    excluded: Dict[str, Any]
    ip_note: Dict[str, Any]
    given: Dict[str, Any]
    base: Dict[str, Any]
    theta0: np.ndarray
    lo: np.ndarray
    hi: np.ndarray
    cap: np.ndarray
    settings: Any = None        # the settings in effect


def fit_problem(model, ms, settings, params0=None):
    """The one place that builds a fit's free parameters (the model's, with ``ip_rel`` when the Ip target is
    fitted), its fit groups, the starting vector (clipped to the bounds), the bounds and the trust caps of one LM
    step, from the settings and the profile model."""
    names = model.parameter_names(settings.free)
    groups, excluded = fit_groups(ms, settings)
    ip_note = _ip_parameter(names, groups, ms, settings)
    given = dict(params0 or {})
    base = model.base_params(given)
    th = np.zeros(len(names))
    for j, n in enumerate(names):
        th[j] = model.start_value(n, given, base, settings)
    lo = np.array([model.spec(n, settings)["bounds"][0] for n in names])
    hi = np.array([model.spec(n, settings)["bounds"][1] for n in names])
    th = np.clip(th, lo, hi)
    cap = np.array([model.step_cap(n, settings) for n in names])
    return FitProblem(names=names, groups=groups, excluded=excluded, ip_note=ip_note, given=given, base=base,
                      theta0=th, lo=lo, hi=hi, cap=cap, settings=settings)


def _same_index(a, b):
    return len(a) == len(b) and all(x == y for x, y in zip(a, b))


def lm_step(A, g, lam, cap):
    """Damped Gauss-Newton step ``(A + lam diag(A)) delta = -g`` shrunk as a whole to the trust caps.
    Returns ``(delta, capped)``."""
    Ad = A + lam * np.diag(np.maximum(np.diag(A), 1e-12))
    delta = -np.linalg.solve(Ad, g)
    scale = float(np.max(np.abs(delta) / cap)) if np.any(delta) else 0.0
    if scale > 1.0:
        return delta / scale, True
    return delta, False


def broyden_update(J, s, dr, scale):
    """Rank-one secant update of a step Jacobian (``jacobian_steps="broyden"``, module docstring): returns ``J'`` with
    ``J' s = dr`` that differs from ``J`` least in the parameters scaled by ``scale`` (their first steps).  A zero
    step returns ``J`` unchanged."""
    J = np.array(J, dtype=float, copy=True)
    s = np.asarray(s, float)
    su = s / scale
    den = float(su @ su)
    if not den > 0.0:
        return J
    return J + np.outer(np.asarray(dr, float) - J @ s, su / scale) / den


def broyden_refresh_reason(has_jacobian, it, age, last_entry, settings):
    """Why consistent columns are computed at the start of iteration ``it`` with ``jacobian_steps="broyden"`` (rules
    1-4 of the module docstring; rules 5 and 6 are applied in the iteration), or None when the step Jacobian is
    used."""
    if not has_jacobian:
        return "no step Jacobian yet"
    if it >= settings.max_iter - 1:
        return "last iteration allowed"
    if age >= BROYDEN_MAX_AGE:
        return f"step Jacobian used for {BROYDEN_MAX_AGE} iterations"
    if last_entry is not None:
        trials = last_entry.get("trials", [])
        if any(t.get("status") != "consistent" for t in trials):
            return "a failed trial in the previous iteration"
        if len(trials) > (1 if last_entry.get("accepted") else 0):
            return "a rejected trial in the previous iteration"
        if last_entry.get("accepted"):
            gr = trials[-1].get("gain_ratio") if trials else None
            if gr is None or gr < BROYDEN_GAIN_MIN:
                return f"gain ratio of the accepted trial below {BROYDEN_GAIN_MIN}"
    return None


def stopping_tests(A, g, settings, noise_chi2, history):
    """The stated stopping criteria at a center with a FRESH Jacobian (module docstring).

    ``A = J_a^T J_a`` (data and prior rows), ``g = J_a^T r``.  Returns a dict with the undamped
    Gauss-Newton step in posterior sigmas, the Newton decrement ``g^T A^-1 g`` (the predicted chi^2
    decrease of that step), the last relative chi^2 decreases, and which criterion (if any) holds."""
    try:
        Ainv = np.linalg.inv(A)
        dgn = -Ainv @ g
        post = np.sqrt(np.maximum(np.diag(Ainv), 0.0))
        step_sig = np.abs(dgn) / np.where(post > 0, post, np.inf)
        dec = float(g @ Ainv @ g)
    except np.linalg.LinAlgError:
        return dict(converged=False, reason="J^T J singular")
    grad_floor = max(settings.grad_tol_chi2, settings.noise_factor * noise_chi2)
    rel = [h for h in history[-settings.chi2_rel_window:]]
    out = dict(gn_step_sigma=step_sig.tolist(), newton_decrement=dec, grad_floor=grad_floor,
               grad_floor_fixed=float(settings.grad_tol_chi2), grad_floor_noise=float(settings.noise_factor * noise_chi2),
               grad_floor_noise_scaled=bool(settings.noise_factor * noise_chi2 > settings.grad_tol_chi2),
               last_rel_decreases=rel, noise_chi2=noise_chi2, test=None)
    if np.all(step_sig < settings.step_tol_sigma):
        out.update(converged=True, test="a",
                   criterion=f"undamped Gauss-Newton step < {settings.step_tol_sigma} posterior sigma in every parameter")
    elif dec <= grad_floor:
        out.update(converged=True, test="b",
                   criterion=f"Newton decrement g^T A^-1 g = {dec:.3g} <= {grad_floor:.3g} "
                             f"(max(grad_tol_chi2, noise_factor x chi^2 noise))")
    elif (len(rel) >= settings.chi2_rel_window and all(r < settings.chi2_rel_tol for r in rel)
          and np.all(step_sig < 1.0)):
        out.update(converged=True, test="c",
                   criterion=f"{settings.chi2_rel_window} accepted steps each decreased chi^2 by "
                             f"< {settings.chi2_rel_tol:g} (relative) and the GN step is < 1 sigma")
    else:
        out.update(converged=False)
    return out


def stopping_summary(status, stop, log):
    """Which stopping test ended a fit and how (recorded in every result as ``stopping_summary``).

    ``test``: ``"a"`` (undamped Gauss-Newton step), ``"b"`` (Newton decrement) or ``"c"`` (small
    relative decreases) when a test held, else ``None``; ``grad_floor`` of test (b) and whether its
    noise-scaled branch set it (``grad_floor_noise_scaled``: ``noise_factor x chi^2 noise`` above
    ``grad_tol_chi2``); ``final_gn_step``: whether the undamped Gauss-Newton step of the test was
    taken and kept, and the chi^2 change it made (``kept_with_chi2_increase`` and ``chi2_increase``
    when it was kept although chi^2 rose, within the measured noise).  Values only; no rule is
    applied here."""
    st = stop or {}
    fin = (log[-1].get("final_gn_step") if log else None)
    fgn = dict(taken=fin is not None)
    if fin is not None:
        dchi = fin.get("chi2_change")
        kept = bool(fin.get("accepted"))
        fgn.update(accepted=kept, status=fin.get("status"), chi2_change=dchi,
                   kept_with_chi2_increase=bool(kept and dchi is not None and dchi > 0),
                   chi2_increase=(float(dchi) if (kept and dchi is not None and dchi > 0) else 0.0))
    within = []
    if (st.get("converged") and st.get("test") == "b" and st.get("grad_floor_noise_scaled")
            and st.get("newton_decrement") is not None and st.get("grad_floor_fixed") is not None
            and st["newton_decrement"] > st["grad_floor_fixed"]):
        within.append("test (b) held only through its noise-scaled floor")
    if fgn.get("kept_with_chi2_increase"):
        within.append("final Gauss-Newton step kept with a chi^2 increase")
    return dict(status=status, within_noise_reasons=within, test=st.get("test") if st.get("converged") else None,
                criterion=st.get("criterion") if st.get("converged") else None,
                grad_floor=st.get("grad_floor"), grad_floor_fixed=st.get("grad_floor_fixed"),
                grad_floor_noise=st.get("grad_floor_noise"), grad_floor_noise_scaled=st.get("grad_floor_noise_scaled"),
                newton_decrement=st.get("newton_decrement"), gn_step_sigma=st.get("gn_step_sigma"),
                final_gn_step=fgn)


def _posterior_sigma(A):
    """sqrt(diag(A^-1)) of the normal matrix ``A`` of the stopping tests (``None`` when it is singular): the posterior
    sigmas in which the stopping tests measure the Gauss-Newton step, used by the records only."""
    try:
        return np.sqrt(np.maximum(np.diag(np.linalg.inv(A)), 0.0))
    except np.linalg.LinAlgError:
        return None


def _step_sigma_max(step, post):
    """Largest |step_j| / posterior sigma_j of a trial step (a record only; ``None`` without posterior sigmas)."""
    if post is None:
        return None
    s = np.abs(np.asarray(step, float)) / np.where(post > 0, post, np.inf)
    return float(np.max(s)) if s.size else None


def _tests_brief(st):
    """The stopping tests of one consistent (or step-) Jacobian in brief: the test that held, the Newton decrement
    against its floor, and the largest undamped Gauss-Newton step in posterior sigma."""
    if not st:
        return None
    gs = st.get("gn_step_sigma")
    out = dict(test=st.get("test") if st.get("converged") else None, newton_decrement=st.get("newton_decrement"),
               grad_floor=st.get("grad_floor"), gn_step_sigma_max=(float(max(gs)) if gs else None))
    if st.get("reason"):
        out["reason"] = st["reason"]
    return out


#: What :func:`fit_brief` keeps (recorded with it).
FIT_BRIEF_NOTE = ("record only, steers nothing: per iteration the center's chi^2 objective, the Jacobian used for the "
                  "steps (consistent / step Jacobian with the refresh reason), the stopping tests in brief (test held, "
                  "Newton decrement, its floor max(grad_tol_chi2, noise_factor x noise), largest undamped Gauss-Newton "
                  "step in posterior sigma), every LM trial (lambda, predicted and realized chi^2 change, largest step "
                  "in posterior sigma, solve status when not consistent), whether a trial was accepted, the final "
                  "Gauss-Newton step and a stall")


def fit_brief(status, log, noise, stop):
    """A compact record of one fit of :func:`reconstruct` (a record that steers nothing), kept for every fit of the
    moving anchor target -- the first fit and every move's refit, kept or not -- in
    ``record["anchor_follow"]["steps"][k]["fit_brief"]``: the fit's status, its noise measurement (status, chi^2,
    residual norm), the stopping tests that ended it (:func:`_tests_brief`) and per iteration the summary of
    :data:`FIT_BRIEF_NOTE`.  ``log``: the fit's iteration record; ``noise``: its ``record["noise"]``; ``stop``: the
    last stopping tests made on consistent columns.  No state arrays (parameters, residuals, columns) are kept."""
    nz = noise or {}
    its = []
    for e in log or []:
        row = dict(it=e.get("it"), chi2=e.get("chi2"))
        if e.get("jacobian_refresh"):
            row["jacobian"] = "consistent: " + str(e["jacobian_refresh"])
        elif e.get("jacobian_broyden"):
            row["jacobian"] = "step Jacobian"
        elif e.get("jacobian_lagged") is not None and e.get("stopping_tests") is None:
            row["jacobian"] = "lagged"
        else:
            row["jacobian"] = "consistent"
        if e.get("stopping_tests_broyden"):
            row["tests_step_jacobian"] = _tests_brief(e["stopping_tests_broyden"])
        if e.get("stopping_tests"):
            row["tests"] = _tests_brief(e["stopping_tests"])
        tr = []
        for t in e.get("trials") or []:
            b = dict(lam=t.get("lam"), predicted=t.get("predicted_dchi2"), realized=t.get("realized_dchi2"),
                     step_sigma_max=t.get("step_sigma_max"), columns=t.get("columns"))
            if t.get("status") != "consistent":
                b["status"] = t.get("status")
            tr.append(b)
        row["trials"] = tr
        row["accepted"] = bool(e.get("accepted"))
        if e.get("accepted"):
            row["dchi2"] = e.get("dchi2")
        fin = e.get("final_gn_step")
        if fin is not None:
            row["final_gn"] = dict(accepted=fin.get("accepted"), chi2_change=fin.get("chi2_change"))
        sc = e.get("stall_central")
        if sc is not None:
            row["stall_central"] = dict(complete=sc.get("complete"), by=sc.get("by", "stall_central_columns"),
                                        tests_forward=_tests_brief(sc.get("stopping_tests_forward")),
                                        tests_central=_tests_brief(sc.get("stopping_tests_central")))
        if e.get("note"):
            row["stalled"] = True
        if e.get("status"):
            row["status"] = e["status"]
        its.append(row)
    return dict(status=status, noise=dict(status=nz.get("status"), chi2=nz.get("chi2"), norm=nz.get("norm")),
                stopping=_tests_brief(stop), n_iterations=len(its), iterations=its, note=FIT_BRIEF_NOTE)


def _fit_brief_of(r):
    """:func:`fit_brief` of a fit's result: the brief a deferred fit carries, else made from its full record."""
    rec = r.record if isinstance(getattr(r, "record", None), dict) else {}
    if "fit_brief" in rec:
        return rec["fit_brief"]
    its = rec.get("iterations") or []
    stop = rec.get("final_stopping_tests")
    if stop is None:
        stop = next((e.get("stopping_tests") for e in reversed(its) if e.get("stopping_tests")), None)
    return fit_brief(getattr(r, "status", rec.get("status")), its, rec.get("noise"), stop)


def convergence_label(stop, final_gn=None):
    """Status of a fit that stopped through a stopping test (module docstring): ``"converged"``, or
    ``"converged_within_noise"`` when the stop rests on the measured noise -- test (b) held only through
    its noise-scaled floor (decrement above ``grad_floor_fixed``), or the final Gauss-Newton step
    (``final_gn``: its record) was kept although chi^2 rose.  No criterion is applied here beyond the
    stopping test's own values."""
    st = stop or {}
    via_noise_floor = bool(st.get("converged") and st.get("test") == "b" and st.get("grad_floor_noise_scaled")
                           and st.get("newton_decrement") is not None and st.get("grad_floor_fixed") is not None
                           and st["newton_decrement"] > st["grad_floor_fixed"])
    fin = final_gn or {}
    kept_up = bool(fin.get("accepted") and fin.get("chi2_change") is not None and fin["chi2_change"] > 0)
    return "converged_within_noise" if (via_noise_floor or kept_up) else "converged"


@_rows.keep_constraints()        # the solver's constraint set kept between score calls (solver_rows; no value changes)
def reconstruct(fm, kin, src, cfg, settings=None, params0=None, start=None, initial_profiles=None, label="fit",
                speed=None, state_fn=None, defer_box=None):
    """MAP reconstruction (module docstring).

    ``fm``: :class:`.forward.ForwardModel` in reconstruction mode (with the measurement set);
    ``kin``/``src``: kinetic inputs (:class:`.kinetics.KineticInputs` or
    :class:`.current_model.KineticProfiles`) and :class:`.current_model.SourceProfiles`;
    ``cfg``: :class:`.current_model.CurrentModelSettings`; ``params0``: starting parameters
    (default: the prior means of the free parameters and :data:`current_model.DEFAULT_PARAMS`
    otherwise); ``start``: starting state (snapshot or psi on nodes); ``initial_profiles``:
    ``(x, jphi, p)`` for the first solve when ``start`` is only a guess; ``speed``:
    :class:`.speed.SpeedSettings` (changes no result; not given: ``SpeedSettings()``, the in-process options on and
    one process; ``SpeedSettings.all_off()`` turns every option off; set for the duration of the fit; recorded as
    ``speed`` when given).  The options in effect are recorded as ``record["speed_in_effect"]`` in every fit record,
    also when ``speed`` is not given and when a fit ends before its first Jacobian (:func:`.speed.in_effect`).

    ``state_fn`` (default None: the single-slice model): a supplied current state for every solve of the fit, the
    time-dependent path of a time series (:mod:`.series`, the filter fit of a slice): the fit runs on
    :class:`KineticProfileModel` with that state function (scaled to each evaluation's Ip target,
    :func:`_scaled_state_fn`); its record leaves the correction's core effect to the series
    (``correction_core_effect`` not computed).  ``anchor_follow_defer_final_jacobian`` takes the supplied-state form
    there (:data:`SUPPLIED_STATE_DEFERRAL_RULE`): only a refit of the moving target whose move is not kept skips its
    final Jacobian; the first fit and every kept refit make theirs at once, as without the option, so the returned fit
    and every step Jacobian handed on are those of the default.  ``defer_box`` (a dict; only with ``state_fn``,
    ``anchor_follow`` off and the option on; the time series' re-test of a carried target): a converged fit that needs
    a fresh final Jacobian is returned without it and ``defer_box["complete"]`` receives the function that makes it
    (call it at most once; the result is the fit the call without ``defer_box`` returns, its records included).
    Without these every call is the call as before.

    A branch log (:func:`.current_model.open_branch_log`) is open while the fit runs: the q floor's branch at every
    assembly is recorded (``record["floor_branch_record"]``, :func:`.current_model.branch_flip_record`), a record
    only; where a log was already open (opened by a caller), this fit's entries are appended to it as
    well, marked ``nested_fit``.

    ``settings.anchor_follow`` (on by default): the moving anchor target.  The fit above first,
    with the reference boundary as the anchor target.  Then, at most ``anchor_follow_max_steps`` times: every point of
    the anchor target moves ``anchor_follow_fraction`` of the way to the solved boundary (default 1.0, a full step: the
    target is put on the solved boundary; a value below 1 takes that fraction of the step)
    (:meth:`.forward.ForwardModel.move_anchor_target`; the anchor weight never changes) and the fit is run again from
    the previous fit's state and parameters.  A move is KEPT only if the refit converges and passes the keep rule
    below; at the first move that is not kept the target and the state are put back and the last kept fit is the
    result.  The reference boundary then acts as a starting guess and an implicit prior whose strength is the number
    of moves; every step is in ``record["anchor_follow"]``.  The moves run under the fit's speed options, as the fits
    do.

    Moves after a first fit that did not converge (``settings.anchor_follow_after``): ``anchor_follow_after`` lists
    the first-fit statuses after which the moves may start: the converged statuses always, and optionally
    ``stalled_no_significant_descent`` and ``max_iter``.  The default is the converged statuses and
    ``stalled_no_significant_descent``: a first fit that stalls (NOT converged) goes on to the moves, and a refit
    after a move may then converge; ``max_iter`` is not in the default.
    ``("converged", "converged_within_noise")`` starts the moves only after a converged first fit.  Nothing else
    changes: the keep rule, the cap and the boundary's freedom counted in dof are the same, a move is kept only if its
    refit converges, and the returned fit carries its own status (the first fit, with its own status, when no move is
    kept, at the cost of the moves tried).  A fit whose first fit converges is the same under every value of the
    option.  ``record["anchor_follow"]["first_fit"]`` records the first fit's status, the statuses in effect, whether
    the moves could start, whether they started after a first fit that did not converge (``by_option``) and how many
    moves were tried.

    Per-move diagnostics (a record that steers nothing): ``record["anchor_follow"]["move_diagnostics"]``, one entry
    per fit (step 0, the first fit, then each move tried) with ``kept``, the solves and wall time of that fit (the
    first fit's, or the refit's, without a deferred final Jacobian), the summary of its accepted center
    (:func:`_fit_summary`: l_i, |q_95|, closed-form axis |q| ``q_0``, |q| at psi_N = 0.02, pressure factor, free
    parameters, chi^2 of the fitted groups and by group) and, for a move, the anchor target's points before and after
    it and the solved boundary points it went toward (m, rounded to 0.01 mm; about 3 x 2 x the number of target
    points numbers per move).  Every step also carries ``fit_brief`` (:func:`fit_brief`, a record that steers
    nothing): that fit's status, noise measurement, final stopping tests and per-iteration summary (stopping tests
    with the Newton decrement and its floor, every trial's predicted and realized chi^2 change and step in posterior
    sigma), for the first fit and for every refit, kept or not -- the full iteration record exists only for the
    returned fit.

    Keep rule of a move (``settings.anchor_keep_rule``): ``"significance"`` (default,
    :data:`ANCHOR_SIGNIFICANCE_RULE`) keeps a move only if the fall of ``chi2["data"]`` exceeds the fit's measured
    chi^2 noise (x ``noise_factor``) and ``s2 Q(1 - alpha; k)``: under the hypothesis that the move only fits noise,
    releasing ``k`` effective parameters lowers chi^2 by ``s2 chi^2_k`` (``s2`` = the fit's chi^2 per dof).  ``k`` is
    the coil freedom the anchor holds (``t_iso``, the isoflux rows' share of the trace of the in-solve coil fit's hat
    matrix, all of which the data take over at the fixed point target = solved boundary) times the fraction of the
    anchor tension the move removes (measured: the rms distance from the target to the solved boundary before and
    after the refit).  Each move's test, threshold, alternative (AIC / Mallows Cp: ``2 k s2``), tension and target
    displacement (rms, maximum, at the reference X-points) are recorded; the kept moves' ``k`` is subtracted from the
    returned fit's dof (``chi2["dof_anchor_boundary"]``) and the covariance carries :data:`ANCHOR_COVARIANCE_NOTE`.
    ``"any_decrease"`` keeps a move on any fall of ``chi2["data"]``; the boundary's freedom is then not counted in
    dof.  Either rule judges a converged refit only: a move whose refit ends in any other status (stalled, failed its
    initial consistency check, ...) is not kept, for a solver reason and not on the data.  Such a step carries the
    record ``solver_drop`` (:func:`_solver_drop_record`: the refit's status, its chi^2 of the fitted groups, the fall,
    the threshold the rule gives a converged refit, and whether the fall exceeded it; it steers nothing) and the fit's
    flags name it (``record["flags"]["anchor_move_dropped_solver"]``, :func:`fit_flags`).

    Geometry of a move (``settings.anchor_move_geometry``): ``"ray"`` (default) is the move above, along the ray from
    the solved axis to the first psi_N = 1 (near an X-point that ray can pass through the private-flux region, where
    psi_N < 1 too, and find psi_N = 1 far beyond the divertor).  ``"normal"`` (:data:`ANCHOR_NORMAL_GEOMETRY`,
    :meth:`.forward.ForwardModel.move_anchor_target_normal`) moves each point along the target's local outward normal
    to the admissible crossing within a window, caps each point's move and records every point that does not move;
    ``settings.anchor_xpoint_points`` treats the points near an active X-point (``"move"``, ``"hold"``, ``"drop"``).
    The keep rules and "the first move not kept ends the sequence" are the same under both geometries.

    Final Jacobian of the returned fit only (``settings.anchor_follow_defer_final_jacobian``, a run-time option ON by
    default).  By default every fit of the moving target ends with its covariance Jacobian
    (a fresh one where the final Gauss-Newton step moved the center), also the fits that are not returned.  With the
    option, a converged fit whose covariance needs a fresh Jacobian is first returned without it; that Jacobian is
    computed only for the fit that is returned, at its own center, anchor target and branch log, with the same
    columns and the same measured noise, after the last move.  When it fails, the default would not have kept that
    fit's move (its status ends in ``_no_final_jacobian``): the fit before it is then completed and returned in its
    place, its later steps are dropped and the stop is stated as the default states it.  Identical to the default in
    the returned fit (status, parameters, sigma, covariance, chi^2, state) except when a final Jacobian of an
    EARLIER kept fit would fail while a later one succeeds: the default then stops at that earlier move, this option
    does not (``record["anchor_follow"]["final_jacobian_deferred"]`` states the rule).  Counters and records that sum
    over the forward model (its total solve count, the anchor-follow totals) differ; the
    returned fit's own ``n_solves`` and ``solver_iterations`` count its solves and its final Jacobian's.

    Kinetic inputs that requested the minor-radius placement (:mod:`.kinetics`): when the fit ends
    ``failed_initial_consistency`` under it, the solver's starting state, probe correction and anchor target are put
    back and the whole fit is made once more with psi_N kept (:meth:`.kinetics.KineticInputs.psi_n_kept`, stage
    ``"first_center"``); no other failure falls back.  The forward model's cumulative bookkeeping (solve counter,
    iteration log, solve history) is put back to where it stood before the first attempt, so the re-run starts clean; the first attempt's share is kept in the fallback record
    (``first_attempt["forward"]``).  ``record["placement"]``: :func:`placement_fit_record`.  The fit's covariance
    and sigmas do not include the placement's dependence on the parameters: the Jacobian columns hold the map of the
    center's pass fixed, so d(placement)/d(parameters) is omitted (``record["placement"]["covariance_note"]``).
    """
    req = getattr(kin, "placement", None)
    dkw = {} if defer_box is None else dict(defer_box=defer_box)
    if req is None:
        return _reconstruct_entry(fm, kin, src, cfg, settings, params0, start, initial_profiles, label, speed,
                                  state_fn=state_fn, **dkw)
    # the minor-radius placement (opt-in, kinetics module docstring): the first-center fallback and the record
    placed = kin.placed_by_minor_radius()
    if placed:
        snap0, pc0 = fm.snapshot(), np.array(getattr(fm, "probe_correction", np.zeros(0)), float)
        get_t = getattr(fm, "anchor_target", None)
        tgt0 = get_t() if get_t is not None else None
        tally0 = _forward_tally(fm)
    fr = _reconstruct_entry(fm, kin, src, cfg, settings, params0, start, initial_profiles, label, speed,
                            state_fn=state_fn, **dkw)
    if placed and fr.status == "failed_initial_consistency":
        # the fit does not start under the minor-radius placement: the whole fit is made once more with psi_N kept,
        # from the same starting state; explicit, recorded and warned about.  The forward model's cumulative
        # bookkeeping (solve counter, iteration log, solve history) is put back to where it stood before the first
        # attempt, so the re-run starts clean; the first attempt's share of it is kept in the fallback record
        # (``first_attempt["forward"]``).
        r = fr.record if isinstance(getattr(fr, "record", None), dict) else {}
        c0 = r.get("center0") or {}
        first = dict(status=fr.status, center0_status=c0.get("status"), center0_passes=c0.get("passes"),
                     center0_reason=c0.get("reason"), n_solves=r.get("n_solves"), wall_s=r.get("wall_s"),
                     forward=_rewind_forward_tally(fm, tally0))
        fm.restore(snap0)
        if hasattr(fm, "probe_correction"):
            fm.probe_correction = pc0.copy()
        if tgt0 is not None:
            fm.set_anchor_target(tgt0)
        reason = (f"the fit did not start under the minor-radius placement ({fr.status}; first center "
                  f"{c0.get('status')}: {c0.get('reason')})")
        kin = kin.psi_n_kept(stage="first_center", reason=reason, first_attempt=first)
        warnings.warn("minor-radius placement requested but psi_N is kept (first center): " + reason,
                      _kin_fallback_warning(), stacklevel=2)
        fr = _reconstruct_entry(fm, kin, src, cfg, settings, params0, start, initial_profiles, label, speed,
                                state_fn=state_fn, **dkw)
    if isinstance(getattr(fr, "record", None), dict):
        fr.record["placement"] = placement_fit_record(kin, fr)
    if defer_box is not None and "complete" in defer_box:
        inner, kin_used = defer_box["complete"], kin

        def complete():
            done = inner()
            if isinstance(getattr(done, "record", None), dict):
                done.record["placement"] = placement_fit_record(kin_used, done)
            return done

        defer_box["complete"] = complete
    return fr


#: Fixed note of the fit's placement record when the minor-radius placement is in use: what the covariance leaves out.
PLACEMENT_COVARIANCE_NOTE = ("the covariance and sigmas do not include the placement's dependence on the fit "
                             "parameters: every Jacobian column uses the map of the center's pass (held fixed, as the "
                             "bootstrap and conductivity are), so d(placement)/d(parameters) is omitted")


def _kin_fallback_warning():
    from .kinetics import PlacementFallbackWarning
    return PlacementFallbackWarning


def _forward_tally(fm):
    """Where the forward model's cumulative bookkeeping stands (before a first attempt under the minor-radius
    placement): the solve counter and the lengths of the iteration log and the solve history.  Attributes a forward
    model does not have are skipped."""
    lens = {n: len(getattr(fm, n)) for n in ("iteration_log", "history") if isinstance(getattr(fm, n, None), list)}
    return dict(n_solves=getattr(fm, "n_solves", None), lens=lens)


def _rewind_forward_tally(fm, t0):
    """Put the forward model's cumulative bookkeeping back to ``t0`` (:func:`_forward_tally`) and return the share
    the attempt since ``t0`` added to it, for the fallback record: forward solves counted, the iteration record of
    its solver calls (:meth:`.forward.ForwardModel.iteration_record`) and the number and labels of its solve-history
    entries.  The solver's equilibrium is not touched here (the caller restores its snapshot)."""
    out = dict(note="the first attempt's share of the forward model's cumulative counters; removed from them so "
                    "that the psi_N-kept re-run starts from the counts before the first attempt")
    if t0.get("n_solves") is not None and getattr(fm, "n_solves", None) is not None:
        out["n_solves"] = int(fm.n_solves) - int(t0["n_solves"])
        fm.n_solves = t0["n_solves"]
    lens = t0.get("lens") or {}
    if "iteration_log" in lens:
        i0 = lens["iteration_log"]
        rec = None
        if callable(getattr(fm, "iteration_record", None)):
            rec = fm.iteration_record(start=i0)
        out["iteration_log"] = dict(n_entries=len(fm.iteration_log) - i0, record=rec)
        del fm.iteration_log[i0:]
    if "history" in lens:
        h0 = lens["history"]
        out["history"] = dict(n_entries=len(fm.history) - h0,
                              labels=[e.get("label") if isinstance(e, dict) else None for e in fm.history[h0:]])
        del fm.history[h0:]
    return out


def placement_fit_record(kin, fr):
    """``record["placement"]`` of a fit whose kinetic inputs requested the minor-radius placement (kinetics module
    docstring): requested and used placement, the fallback (None, or its stage, reason and the first attempt), the
    producer table's provenance, the near-axis rule; with the placement in use and a consistent returned center, the
    fit's map on that center, the label residual at convergence (the map of the lag used by the center's last solve
    against the map re-evaluated on the converged state, :func:`.placement.label_residual`, mm), the per-pass label
    change of the center's consistent solve and the displacement between psi_N-kept and minor-radius placement (the
    uncertainty hook, :func:`.placement.placement_displacement`).  With the placement in use, ``covariance_note`` is
    :data:`PLACEMENT_COVARIANCE_NOTE` (the covariance omits d(placement)/d(parameters)); otherwise None.  A record
    only (no stop rule, no criterion); a numerical failure of the map is recorded (:data:`RECORD_ERRORS`), any other
    error raises."""
    st = getattr(kin, "placement", None) or {}
    base = dict((getattr(kin, "record", {}) or {}).get("placement") or {})
    out = dict(requested=st.get("requested"), used=st.get("used"), fallback=base.get("fallback"),
               near_axis_rule=base.get("near_axis_rule"), producer=base.get("producer"), rule=base.get("rule"),
               carried=base.get("carried"), not_carried=base.get("not_carried"),
               where="in the pass-consistency loop (current_model.evaluate_geometry, every pass)", stages=1,
               final_map=None, label_residual=None, label_change_history=None, displacement=None,
               note="the residual and the label changes are recorded only: no stop rule or pass criterion reads them",
               covariance_note=None)
    if st.get("used") != "minor_radius":
        return out
    out["covariance_note"] = PLACEMENT_COVARIANCE_NOTE
    try:
        c = fr.record.get("center") if isinstance(getattr(fr, "record", None), dict) else None
        res = c.get("res") if isinstance(c, dict) else None
        fin = getattr(res, "final_geometry", None)
        if res is None or fin is None or "placement" not in (res.lag or {}) or "placement" not in fin["lag"]:
            out["final_map"] = dict(computed=False, reason=f"no consistent returned center (fit status {fr.status!r})")
            return out
        used, now = res.lag["placement"], fin["lag"]["placement"]
        resid = _pl.label_residual(used.c_of_psi, now)
        m = _pl.placement_record(st["producer"], now.fit, requested="minor_radius", residual=resid)
        out.update(final_map=dict(computed=True, of="the converged state of the returned center", fit=m["fit"],
                                  dpsi_at=m["dpsi_at"], map_slope_min_max=m.get("map_slope_min_max")),
                   label_residual=resid, displacement=m["displacement"])
        hist = [dict(k=p.get("k"), **p["placement_label_change"]) for p in (res.record.get("passes") or [])
                if isinstance(p, dict) and "placement_label_change" in p]
        out["label_change_history"] = dict(of="the returned center's consistent solve (pass k against pass k-1)",
                                           passes=hist)
    except RECORD_ERRORS as exc:          # a numerical failure of the map on the converged state; others raise
        out["final_map"] = dict(computed=False, reason=f"{type(exc).__name__}: {exc}"[:300])
    return out


#: What a fit with a supplied state (``state_fn``: a filter fit of a time series) refuses, and why.
SUPPLIED_STATE_REFUSALS = dict(
    ramp_rule="the ramp-up term (ramp_rule='held'): a later slice of a time series never applies it, the series "
              "evolves the current itself")
#: ``FitSettings.anchor_follow_defer_final_jacobian`` in a fit with a supplied state (a filter fit of a time series;
#: ``record["anchor_follow"]["final_jacobian_deferred"]``).
SUPPLIED_STATE_DEFERRAL_RULE = (
    "supplied-state form: the first fit and every refit whose move is kept make their final Jacobian at once, as "
    "without the option (a kept fit's fresh final Jacobian is the next refit's starting step Jacobian); a refit whose "
    "move is not kept by the keep rule on its center (chi^2, measured noise, solved boundary; never the covariance) "
    "skips it, so its record holds no covariance and its solve count leaves it out; the returned fit and everything "
    "that follows are those of the fit without the option, except that a not-kept refit whose final Jacobian would "
    "have failed is recorded with its converged status (the move is not kept either way)")
#: The ramp block of a fit with a supplied state under the default "auto" rule: the rule is not applied.
SUPPLIED_STATE_RAMP_NOTE = "not applied (the series evolves the current)"


def _check_supplied_state_settings(st, params0=None):
    """Refuse (ValueError) the fit settings a supplied state does not take (:data:`SUPPLIED_STATE_REFUSALS`), and
    starting parameters ``params0`` that carry ``s_ramp`` (the supplied state does not take it)."""
    bad = []
    if params0 is not None and "s_ramp" in params0:
        bad.append("starting parameters that carry s_ramp (params0)")
    if st.ramp_rule == "held":
        bad.append(SUPPLIED_STATE_REFUSALS["ramp_rule"])
    if bad:
        raise ValueError("a fit with a supplied state (time series) refuses " + "; ".join(bad))


def _reconstruct_entry(fm, kin, src, cfg, settings, params0, start, initial_profiles, label, speed, state_fn=None,
                       defer_box=None):
    """The body of :func:`reconstruct` for one set of kinetic inputs (``defer_box``: :func:`reconstruct`)."""
    st = settings or FitSettings()
    ramp_not_applied = False
    if state_fn is not None:
        _check_supplied_state_settings(st, params0)
        if st.ramp_rule == "auto":
            # a supplied state (a later slice of a time series) never applies the ramp-up rule: the fit is the "off"
            # fit (its settings record states "off") and its ramp block says so
            st = replace(st, ramp_rule="off")
            settings = st
            ramp_not_applied = True
    if defer_box is not None and not (state_fn is not None and not st.anchor_follow
                                      and st.anchor_follow_defer_final_jacobian):
        raise ValueError("defer_box: only for a fit with a supplied state (state_fn), anchor_follow off and "
                         "anchor_follow_defer_final_jacobian on")
    kw = dict(label=label, speed=speed)
    if state_fn is not None:
        kw["state_fn"] = state_fn
    drop = _apply_anchor_drop(fm, st)
    if not st.anchor_follow:
        fr = _reconstruct_checked(fm, kin, src, cfg, settings=settings, params0=params0, start=start,
                                  initial_profiles=initial_profiles, defer_box=defer_box, **kw)
    else:
        base = replace(st, anchor_follow=False, anchor_follow_defer_final_jacobian=False)
        # the moves of the anchor target and everything else between the fits run under the fit's own speed options
        # (the default SpeedSettings() when none is given), as the fits do: the same values bit for bit, the indexed
        # point location instead of the plain scan in the boundary crossings
        with _speed.speed_scope(_speed.effective(speed)):
            fr = _follow_anchor(fm, kin, src, cfg, base, st, params0, start, initial_profiles, label, speed,
                                **({} if state_fn is None else dict(state_fn=state_fn)))

    def post(r):
        if drop is not None and isinstance(getattr(r, "record", None), dict):
            r.record["anchor_xpoint_drop"] = drop
        if isinstance(getattr(r, "record", None), dict):
            r.record["flags"] = fit_flags(r.record, st)
            if ramp_not_applied:
                r.record["ramp"] = dict(rule="auto", choice="off", reason=SUPPLIED_STATE_RAMP_NOTE)
        return r

    if defer_box is not None and "complete" in defer_box:
        # the fit was returned without its final Jacobian (reconstruct's defer_box): its completion gets the records
        # this function gives a finished fit
        inner = defer_box["complete"]
        defer_box["complete"] = lambda: post(inner())
    return post(fr)


#: Thresholds of the per-fit flags (:func:`fit_flags`), mm.
FLAG_X_POINT_MM = 15.0
FLAG_OUTBOARD_MIDPLANE_MM = 5.0
#: Smallest point move of an anchor-target step that the outlier flag counts as a jump, mm: the X-point distance the
#: record already flags as a disagreement of the boundary (:data:`FLAG_X_POINT_MM`).  Ordinary moves of a first step
#: reach several mm over a whole zone of the outline (a few times the step's median, so above the relative cap); a
#: move above 15 mm is larger than any boundary displacement the record treats as ordinary.  The flag only: the cap
#: that steers the "normal" geometry (``FitSettings.anchor_move_cap_factor`` / ``anchor_move_cap_mm``) is unchanged.
FLAG_ANCHOR_MOVE_FLOOR_MM = 15.0
#: Relative difference of the closed-form axis q and its straight-line cross-check (``record["q_axis"]``) above which
#: the flag ``q_axis_cross_check`` of :func:`fit_flags` is set.
FLAG_Q_AXIS_CROSS_CHECK_REL = 0.05


def fit_flags(record, settings=None):
    """Flags of one fit for its reader, from what the fit already recorded: a record only, nothing is steered by them.
    Each entry holds ``flag`` (``True``, ``False``, or ``None`` when the record does not hold the quantity), the
    threshold or rule and the values behind it.

    * ``x_point_from_reference``: a solved X-point more than :data:`FLAG_X_POINT_MM` from its reference X-point
      (``record["boundary"]["displacement_mm"]["x_points"]``; ``None`` without reference X-points);
    * ``outboard_midplane``: the solved boundary more than :data:`FLAG_OUTBOARD_MIDPLANE_MM` from the reference
      boundary at the outboard midplane (either sign);
    * ``anchor_move_outliers``: a move of the anchor target (``record["anchor_follow"]``) with a point whose move
      exceeds both ``min(anchor_move_cap_factor x median point move of that step, anchor_move_cap_mm)``, the cap of
      the "normal" geometry at the fit's settings, and :data:`FLAG_ANCHOR_MOVE_FLOOR_MM` (a jump, not an ordinary
      move); the flag is set by a kept move only, every move is listed (under the "normal" geometry the capped
      points do not move: they are listed and the flag stays ``False``);
    * ``anchor_move_beyond_x_point``: a kept move with a point whose boundary crossing lies beyond a solved X-point
      (the private-flux side of its half-plane); under the "normal" geometry such points do not move, so the flag
      stays ``False`` and their count is listed;
    * ``q_axis_cross_check``: the closed-form axis q (``record["q_axis"]["q0"]``, the record's ``q_0``) and the
      straight-line extrapolation of the traced q (``record["q_axis"]["cross_check"]``) differ by more than
      :data:`FLAG_Q_AXIS_CROSS_CHECK_REL` relative to the extrapolation (``None`` when either is missing);
    * ``anchor_move_dropped_solver``: a move of the anchor target was not kept because its refit did not end converged
      (stalled, failed its initial consistency check, any other status; or a kept move whose final Jacobian failed):
      dropped for a solver reason, not on the data (``message``: :data:`SOLVER_DROP_MESSAGE`); per such move its step,
      the refit's status, chi^2 of the fitted groups, the fall, the keep threshold as for a converged refit and
      whether the fall exceeded it (from ``record["anchor_follow"]["steps"][k]["solver_drop"]``).
    """
    st = settings or FitSettings()
    rec = record if isinstance(record, dict) else {}
    b = rec.get("boundary")
    dm = b.get("displacement_mm") if isinstance(b, dict) else None
    dm = dm if isinstance(dm, dict) else {}
    xd = [x.get("distance") for x in (dm.get("x_points") or []) if isinstance(x, dict)]
    xv = [float(v) for v in xd if v is not None]
    out = dict(x_point_from_reference=dict(flag=(any(v > FLAG_X_POINT_MM for v in xv) if xv else None),
                                           threshold_mm=FLAG_X_POINT_MM, distances_mm=xd))
    om = dm.get("outboard_midplane")
    out["outboard_midplane"] = dict(flag=(abs(float(om)) > FLAG_OUTBOARD_MIDPLANE_MM if om is not None else None),
                                    threshold_mm=FLAG_OUTBOARD_MIDPLANE_MM, displacement_mm=om)
    af = rec.get("anchor_follow")
    steps = [x for x in ((af or {}).get("steps") or [])[1:] if isinstance(x, dict) and isinstance(x.get("move"), dict)]
    cap_rule = (f"above both min({float(st.anchor_move_cap_factor):g} x median point move of the step, "
                f"{float(st.anchor_move_cap_mm):g} mm) and {FLAG_ANCHOR_MOVE_FLOOR_MM:g} mm")
    outl, beyond = [], []
    for x in steps:
        mv = x["move"]
        if mv.get("geometry") == "normal":
            idx = [int(i) for i, _ in (mv.get("capped") or [])]
            nb = int(mv.get("n_crossing_beyond_x_point") or 0)
            outl.append(dict(step=x.get("step"), kept=bool(x.get("kept")), moved=False, points=idx))
            beyond.append(dict(step=x.get("step"), kept=bool(x.get("kept")), moved=False, n_points=nb))
            continue
        m = np.array([np.nan if v is None else float(v) for v in (mv.get("moves_mm") or [])], float)
        ok = np.isfinite(m)
        med = float(np.median(m[ok])) if np.any(ok) else 0.0
        cap = min(float(st.anchor_move_cap_factor) * med, float(st.anchor_move_cap_mm))
        idx = np.where(ok & (m > max(cap, FLAG_ANCHOR_MOVE_FLOOR_MM)))[0].tolist()
        outl.append(dict(step=x.get("step"), kept=bool(x.get("kept")), moved=True, cap_mm=cap,
                         floor_mm=FLAG_ANCHOR_MOVE_FLOOR_MM, points=idx, moves_mm=[float(m[i]) for i in idx]))
        nb = mv.get("n_crossing_beyond_x_point")
        beyond.append(dict(step=x.get("step"), kept=bool(x.get("kept")), moved=True, n_points=nb,
                           points=mv.get("crossing_beyond_x_point")))
    out["anchor_move_outliers"] = dict(
        flag=(any(r["kept"] and r["moved"] and r["points"] for r in outl) if af else None), rule=cap_rule, steps=outl)
    out["anchor_move_beyond_x_point"] = dict(
        flag=(any(r["kept"] and r["moved"] and (r["n_points"] or 0) > 0 for r in beyond) if af else None),
        rule="the boundary crossing of a moved point lies beyond a solved X-point, (c - x).(o - x) <= 0", steps=beyond)
    cc = (rec.get("q_axis") or {}).get("cross_check") if isinstance(rec.get("q_axis"), dict) else None
    rel = cc.get("rel_difference") if isinstance(cc, dict) else None
    rel = float(rel) if rel is not None and np.isfinite(float(rel)) else None
    out["q_axis_cross_check"] = dict(flag=(abs(rel) > FLAG_Q_AXIS_CROSS_CHECK_REL if rel is not None else None),
                                     threshold_rel=FLAG_Q_AXIS_CROSS_CHECK_REL, rel_difference=rel,
                                     q0_closed_form=(rec.get("q_axis") or {}).get("q0") if rel is not None else None,
                                     q0_extrapolated=cc.get("q0") if rel is not None else None)
    drops = [dict(step=x.get("step"), **{k: x["solver_drop"].get(k) for k in
                                         ("refit_status", "chi2_data", "dchi2", "threshold", "exceeded")})
             for x in ((af or {}).get("steps") or [])[1:] if isinstance(x, dict) and isinstance(x.get("solver_drop"),
                                                                                                 dict)]
    out["anchor_move_dropped_solver"] = dict(
        flag=(bool(drops) if af else None), message=(SOLVER_DROP_MESSAGE if drops else None),
        rule="a move of the anchor target not kept because its refit did not end converged (the keep rule judges "
             "converged refits only); per move the refit's status, chi^2 of the fitted groups, its fall, the keep "
             "threshold as for a converged refit and whether the fall exceeded it "
             "(anchor_follow['steps'][k]['solver_drop'])", steps=drops)
    out["note"] ="record only: no flag changes the fit, its status or its uncertainties"
    return out


def _apply_anchor_drop(fm, st):
    """``FitSettings.anchor_xpoint_points = "drop"``: the isoflux rows of the anchor-target points within
    ``anchor_xpoint_radius_mm`` of a reference X-point are removed for the whole fit
    (:meth:`.forward.ForwardModel.set_anchor_drop`, which states the weight normalization); the solved X-points are
    not known before the fit, so the dropped set is that of the reference X-points.  A forward model left with dropped
    rows by an earlier fit gets them back otherwise.  Returns the record, or None when nothing is dropped."""
    if st.anchor_xpoint_points == "drop":
        zone, _vert, zrec = fm.anchor_xpoint_zone(1e-3 * float(st.anchor_xpoint_radius_mm), xs=np.zeros((0, 2)),
                                                  pn=np.zeros(0))
        r = fm.set_anchor_drop(zone)
        r.update(zone=zrec, rule="the isoflux rows of the anchor-target points within the radius of a reference X-point "
                                 "are removed for the whole fit (FitSettings.anchor_xpoint_points='drop')")
        return r
    if getattr(fm, "_anchor_drop", None) is not None:
        fm.set_anchor_drop(None)
    return None


#: Fit statuses that count as converged for the moving anchor target.
CONVERGED_STATUSES = ("converged", "converged_within_noise")
#: First-fit statuses that ``FitSettings.anchor_follow_after`` may add to :data:`CONVERGED_STATUSES`.
ANCHOR_FOLLOW_AFTER_EXTRA = ("stalled_no_significant_descent", "max_iter")


def _moves_may_start(status, st):
    """Whether the moves of the anchor target may start after a first fit of this status
    (``FitSettings.anchor_follow_after``; the converged statuses always)."""
    return status in CONVERGED_STATUSES or status in tuple(st.anchor_follow_after)

#: Keep rules of a move of the anchor target (``FitSettings.anchor_keep_rule``).
ANCHOR_KEEP_RULES = ("any_decrease", "significance")

#: Geometries of a move of the anchor target (``FitSettings.anchor_move_geometry``).
ANCHOR_MOVE_GEOMETRIES = ("ray", "normal")
#: Treatments of the anchor-target points near an X-point (``FitSettings.anchor_xpoint_points``).
ANCHOR_XPOINT_MODES = ("move", "hold", "drop")      # = forward.ANCHOR_XPOINT_MODES (tested)

#: Statement of the "normal" move geometry (recorded in ``record["anchor_follow"]["geometry"]``).
ANCHOR_NORMAL_GEOMETRY = (
    "each anchor-target point moves the fraction of the way to the solved boundary along the target polygon's local "
    "outward normal: the admissible psi_N = 1 crossing nearest the point within +-window (plasma side of every solved "
    "X-point's half-plane, (p - x).(o - x) > 0); a point without an admissible crossing, an X-point vertex (normal "
    "undefined) or a point whose move exceeds min(cap_factor x the step's median attempted move, cap) does not move "
    "this step and is recorded; points within the radius of an active X-point (solved, abs(psi_N - 1) <= "
    "forward.ANCHOR_ACTIVE_XPOINT_PSIN, or reference) move ('move'), stay at the reference ('hold') or carry no isoflux "
    "row for the whole fit ('drop', the reference X-points' zone; per-row weight x sqrt(n_rows_all / n_rows_kept), "
    "the sum of squared row weights unchanged); the anchor tension of the significance rule is measured along the "
    "same normals (0 at points without an admissible crossing, X-point vertices and dropped points)")

#: Statement of the "significance" keep rule (recorded in ``record["anchor_follow"]["rule"]``).
ANCHOR_SIGNIFICANCE_RULE = (
    "a move is kept only if the refit converges and the fall of chi2['data'] exceeds BOTH noise_factor x the fit's "
    "measured chi^2 noise AND s2 x Q(1 - alpha; k), the (1 - alpha) quantile of chi^2 with k degrees of freedom, "
    "where s2 = chi2['data'] / dof of the fit before the move (the fit's own noise scale; dof with the boundary "
    "freedom already charged) and k the effective parameters the move gives the data: k = t_iso (r_before - "
    "r_after), t_iso = trace of the in-solve coil fit's hat matrix over the isoflux rows (the coil freedom the "
    "anchor holds, released in full only at the fixed point target = solved boundary), r = the anchor tension "
    "(rms distance from the target to the solved boundary along the rays from the axis) relative to that of the "
    "first fit; the kept moves' k is subtracted from the reported dof; alternative recorded, not acting: the "
    "information-criterion (AIC / Mallows Cp) threshold 2 k s2")

#: Covariance note of a fit whose anchor target was moved under the "significance" rule.
ANCHOR_COVARIANCE_NOTE = (
    "the covariance and sigmas are those of the returned fit at its final anchor target, held fixed: they do not "
    "include the target's dependence on the parameters (the moves), whose effective parameters are counted in dof "
    "(chi2['dof_anchor_boundary']) but not in the covariance")


def _chi2_quantile(p, k):
    """The ``p`` quantile of chi^2 with ``k`` (real, >= 0) degrees of freedom; 0 for k = 0."""
    if not k > 0:
        return 0.0
    from scipy.stats import chi2 as _chi2
    return float(_chi2.ppf(p, k))


def _anchor_tension(fm, fr, st=None):
    """rms distance [m] from the anchor target now to the solved boundary of ``fr``'s accepted center, along the rays
    from its magnetic axis (:meth:`.forward.ForwardModel.boundary_crossings`; points without a crossing count 0, as in
    :meth:`.forward.ForwardModel.move_anchor_target`), and the largest one; the solver's state is put back.  Under
    ``st.anchor_move_geometry = "normal"`` the distance is measured along the target's local outward normals
    (:meth:`.forward.ForwardModel.anchor_tension_normal`), the geometry of that move."""
    c = fr.record.get("center") if isinstance(getattr(fr, "record", None), dict) else None
    if not isinstance(c, dict) or c.get("snap") is None:
        return None, None
    s0 = fm.snapshot()
    try:
        fm.restore(c["snap"])
        if st is not None and st.anchor_move_geometry == "normal":
            return fm.anchor_tension_normal(1e-3 * float(st.anchor_normal_window_mm), st.anchor_xpoint_points,
                                            1e-3 * float(st.anchor_xpoint_radius_mm))
        b = fm.anchor_target()
        x = fm.boundary_crossings(b)
        d = np.where(np.isfinite(x[:, 0]), np.hypot(*(x - b).T), 0.0)
        return float(np.sqrt(np.mean(d ** 2))), float(d.max())
    finally:
        fm.restore(s0)


def _target_record(fm):
    """Where the anchor target stands against the reference boundary (mm): rms and maximum point distance, and per
    reference X-point (``fm.reference_points["x_points"]`` when given) the target point nearest to it and its
    distance from the reference point nearest to it."""
    ref, tgt = np.asarray(fm.reference_boundary, float), fm.anchor_target()
    d = np.hypot(*(tgt - ref).T)
    out = dict(target_from_reference_rms_mm=1e3 * float(np.sqrt(np.mean(d ** 2))),
               target_from_reference_max_mm=1e3 * float(d.max()))
    xs = (getattr(fm, "reference_points", None) or {}).get("x_points") or []
    xr = []
    for x in xs:
        x = np.asarray(x, float)
        i = int(np.argmin(np.hypot(*(ref - x).T)))
        xr.append(dict(reference_x_point=x.tolist(), nearest_reference_point_mm=1e3 * float(np.hypot(*(ref[i] - x))),
                       target_moved_there_mm=1e3 * float(d[i])))
    if xr:
        out["at_reference_x_points"] = xr
    return out


def _boundary_brief(fr):
    """Outboard-midplane and X-point displacement of a fit's solved boundary from the reference (mm), when recorded."""
    b = ((fr.record.get("boundary") or {}) if isinstance(getattr(fr, "record", None), dict) else {})
    dm = b.get("displacement_mm") if isinstance(b, dict) else None
    if not isinstance(dm, dict):
        return None
    return dict(rms=dm.get("rms"), outboard_midplane=dm.get("outboard_midplane"),
                x_points=[x.get("distance") for x in (dm.get("x_points") or [])])


#: Rounding of the boundary points of the per-move diagnostics (:func:`_move_diagnostics`), m (0.01 mm).
MOVE_POINTS_DECIMALS = 5


def _points_m(p):
    """An (n, 2) point array as a list of [R, Z] (m, rounded to :data:`MOVE_POINTS_DECIMALS`), None for a point
    with a non-finite coordinate; None when ``p`` is None."""
    a = None if p is None else np.asarray(p, float)
    if a is None or a.ndim != 2 or a.shape[1] != 2:
        return None
    a = np.round(a, MOVE_POINTS_DECIMALS)
    return [None if not np.all(np.isfinite(x)) else [float(x[0]), float(x[1])] for x in a]


def _fit_summary(fm, fr):
    """Summary scalars of one fit of the moving anchor target (a record that steers nothing): status, the fitted
    groups' chi^2 (``chi2_data``) and by group, the free parameters, and at the fit's accepted center l_i, |q_95|,
    |q| on axis in closed form (``q_0``, as ``record["q"]["q_0"]``), |q| at psi_N = 0.02 and the pressure factor.
    The closed form is evaluated at the center's state, and the solver's state is put back."""
    out = dict(status=fr.status)
    ch = fr.chi2 if isinstance(getattr(fr, "chi2", None), dict) else {}
    out["chi2_data"] = ch.get("data")
    out["chi2_by_group"] = dict(ch["fit_groups"]) if isinstance(ch.get("fit_groups"), dict) else None
    out["parameters"] = {str(n): float(v) for n, v in zip(getattr(fr, "free", None) or [],
                                                          np.ravel(getattr(fr, "theta", [])))}
    c = fr.record.get("center") if isinstance(getattr(fr, "record", None), dict) else None
    res = c.get("res") if isinstance(c, dict) else None
    if res is None:
        return out
    st = getattr(getattr(res, "solve", None), "stats", None) or {}
    q = {k: (None if st.get(k) is None else _ori.q_magnitude(st[k])) for k in ("q_95", "q_0")}
    out.update(l_i=st.get("l_i"), q_95=q["q_95"], q_psin_0p02=q["q_0"])
    pf = (getattr(res, "assembly", None) or {}).get("pressure_factor")
    out["pressure_factor"] = pf.get("value") if isinstance(pf, dict) else pf
    out["q_0"] = None
    if c.get("snap") is not None:
        s0 = fm.snapshot()
        try:
            fm.restore(c["snap"])
            from . import coordinates as _co
            n = int(_co.Q_AXIS_PATCH_NODES)
            out["q_0"] = _ori.q_magnitude(_closed_form_axis_q(fm.gs, (n,))[4][n])
        except Exception as exc:  # noqa: BLE001 -- a record: any failure is stated, never raised
            out["q_0_error"] = f"{type(exc).__name__}: {exc}"[:200]
        finally:
            fm.restore(s0)
    return out


def _move_diagnostics(target_before, target_after, move, n_solves, wall_s):
    """Per-move diagnostics (a record that steers nothing): the anchor target's points before and after the move,
    the solved boundary points the move went toward (``move["solved_boundary_points"]``, taken out of the move
    record; None from a forward model that does not give them), and the solves and wall time of the refit."""
    pts = move.pop("solved_boundary_points", None) if isinstance(move, dict) else None
    return dict(target_before=_points_m(target_before), target_after=_points_m(target_after),
                solved_boundary=_points_m(pts), refit_n_solves=int(n_solves), refit_wall_s=round(float(wall_s), 2),
                units="m; points rounded to 0.01 mm; refit solves and wall time without a deferred final Jacobian")


def _follow_anchor(fm, kin, src, cfg, base, st, params0, start, initial_profiles, label, speed, state_fn=None):
    """The moving anchor target of :func:`reconstruct` (``FitSettings.anchor_follow``; with
    ``anchor_follow_defer_final_jacobian``, the final Jacobian of the returned fit only; with a supplied state
    ``state_fn``, in the form of :data:`SUPPLIED_STATE_DEFERRAL_RULE`)."""
    t0, n0 = time.perf_counter(), fm.n_solves
    # the supplied-state form (SUPPLIED_STATE_DEFERRAL_RULE): only a refit whose move is not kept skips its final
    # Jacobian; otherwise the deferral of the returned fit's final Jacobian (_complete_deferred)
    sdefer = bool(st.anchor_follow_defer_final_jacobian) and state_fn is not None
    defer = bool(st.anchor_follow_defer_final_jacobian) and state_fn is None
    skipped = []
    box = {}
    dbox = {} if defer else None
    target0 = fm.anchor_target() if defer else None
    # jacobian_steps="broyden": each refit starts with the step Jacobian of the kept fit before it
    jbox = {} if base.jacobian_steps == "broyden" else None
    jkw = {} if jbox is None else dict(jacobian_box=jbox)
    if state_fn is not None:
        jkw["state_fn"] = state_fn
    fr = _reconstruct_checked(fm, kin, src, cfg, settings=base, params0=params0, start=start,
                              initial_profiles=initial_profiles, label=label, speed=speed, start_box_out=box,
                              defer_box=dbox, record_settings=st, **jkw)
    base, ramp0 = _ramp_after_first_fit(base, fr)     # the "auto" ramp rule: decided once, by the first fit

    def data_chi2(r):
        return float((r.chi2 or {}).get("data", float("nan")))

    steps = [dict(step=0, status=fr.status, chi2_data=data_chi2(fr), kept=True)]
    briefs = [_fit_brief_of(fr)]        # every fit's iterations in brief (fit_brief; a record that steers nothing)
    # per-move diagnostics (:func:`reconstruct`, "Per-move diagnostics"): a record beside the steps
    diags = [dict(step=0, fit_n_solves=fm.n_solves - n0, fit_wall_s=round(time.perf_counter() - t0, 2),
                  fit_summary=_fit_summary(fm, fr))]
    rec = dict(applied=True, fraction=float(st.anchor_follow_fraction), max_steps=int(st.anchor_follow_max_steps),
               rule="a move is kept only if the refit converges and the fitted groups' chi^2 (chi2['data']) is lower "
                    "than before; the anchor weight never changes; the reference boundary is the first target",
               steps=steps)
    if st.anchor_move_geometry == "normal":
        rec["geometry"] = dict(name="normal", rule=ANCHOR_NORMAL_GEOMETRY,
                               window_mm=float(st.anchor_normal_window_mm),
                               cap_factor=float(st.anchor_move_cap_factor), cap_mm=float(st.anchor_move_cap_mm),
                               xpoint_points=st.anchor_xpoint_points,
                               xpoint_radius_mm=float(st.anchor_xpoint_radius_mm))
    sig = st.anchor_keep_rule == "significance"
    if sig:
        # the significance keep rule (FitSettings.anchor_keep_rule): t_iso of the first fit, the tension history
        t_iso = None
        try:
            t_iso = float(fr.chi2["inner_dof_record"]["by_kind"]["isoflux"])
        except (KeyError, TypeError, ValueError):     # no hat-matrix trace: no move can be charged, none is kept
            pass
        sigrec = dict(rule_name="significance", alpha=float(st.anchor_keep_alpha), t_iso=t_iso,
                      noise_factor=float(st.noise_factor), r=1.0, dof_charged=0.0)
        rec.update(rule=ANCHOR_SIGNIFICANCE_RULE, significance=sigrec)
        steps[0].update(boundary=_boundary_brief(fr), **_target_record(fm))
    # the kept fits in order (deferred final Jacobians only): (step, result, deferral box, anchor target, start box)
    chain = [(0, fr, dbox, target0, box)] if defer else None
    stop = None
    # the first fit's status and the statuses after which the moves may start (FitSettings.anchor_follow_after; a
    # record that steers nothing)
    first = dict(status=fr.status, moves_after=list(st.anchor_follow_after),
                 moves_may_start=_moves_may_start(fr.status, st),
                 by_option=bool(fr.status not in CONVERGED_STATUSES and _moves_may_start(fr.status, st)))
    rec["first_fit"] = first
    for k in range(1, int(st.anchor_follow_max_steps) + 1):
        if fr.status not in CONVERGED_STATUSES and not (k == 1 and first["moves_may_start"]):
            stop = f"the fit before move {k} is not converged ({fr.status})"
            break
        c_prev = fr.record.get("center") if isinstance(getattr(fr, "record", None), dict) else None
        if isinstance(c_prev, dict) and c_prev.get("snap") is not None:
            # the kept fit's accepted center is the state to move from and to put back (the solver may hold the state
            # of the fit's last solve, a column or a trial)
            fm.restore(c_prev["snap"])
            if c_prev.get("probe_correction") is not None:
                fm.probe_correction = np.array(c_prev["probe_correction"], float)
        keep_target, keep_state = fm.anchor_target(), fm.snapshot()
        keep_pc = np.array(getattr(fm, "probe_correction", np.zeros(0)), float)
        if st.anchor_move_geometry == "normal":
            move = fm.move_anchor_target_normal(st.anchor_follow_fraction,
                                                window_m=1e-3 * float(st.anchor_normal_window_mm),
                                                cap_factor=float(st.anchor_move_cap_factor),
                                                cap_m=1e-3 * float(st.anchor_move_cap_mm),
                                                xpoint_points=st.anchor_xpoint_points,
                                                radius_m=1e-3 * float(st.anchor_xpoint_radius_mm))
        else:
            move = fm.move_anchor_target(st.anchor_follow_fraction)
        target_after = fm.anchor_target()
        n_r, t_r = fm.n_solves, time.perf_counter()
        nbox = {}
        ndbox = {} if defer else (dict(with_boundary=True) if sdefer else None)
        ntarget = fm.anchor_target() if defer else None
        njbox = None if jbox is None else {"in": jbox.get("out")}
        jkw = {} if njbox is None else dict(jacobian_box=njbox)
        if state_fn is not None:
            jkw["state_fn"] = state_fn
        new = _reconstruct_checked(fm, kin, src, cfg, settings=base, params0=dict(fr.params), start=keep_state,
                                   label=f"{label}:anchor{k}", speed=speed, start_box_out=nbox, defer_box=ndbox,
                                   record_settings=st, **jkw)
        if sdefer and "complete" in ndbox:
            # the supplied-state form: the keep rule on the refit's center (it reads chi^2, the measured noise and the
            # solved boundary, never the covariance); a move kept on it gets its final Jacobian now, before anything
            # reads the refit, so everything after is as without the option; one not kept never gets it
            if sig:
                pre_kept = _significance_keep(fm, fr, new, move, sigrec, st, data_chi2(fr), data_chi2(new))[0]
            else:
                pre_kept = bool(new.status in CONVERGED_STATUSES and data_chi2(new) < data_chi2(fr))
            if pre_kept:
                new = ndbox.pop("complete")()
            else:
                skipped.append(k)
        diags.append(dict(step=k, **_move_diagnostics(keep_target, target_after, move, fm.n_solves - n_r,
                                                      time.perf_counter() - t_r), fit_summary=_fit_summary(fm, new)))
        briefs.append(_fit_brief_of(new))
        c_old, c_new = data_chi2(fr), data_chi2(new)
        if not sig:
            kept = bool(new.status in CONVERGED_STATUSES and c_new < c_old)
            steps.append(dict(step=k, status=new.status, chi2_data=c_new, kept=kept, move=move))
        else:
            kept, srow = _significance_keep(fm, fr, new, move, sigrec, st, c_old, c_new)
            steps.append(dict(step=k, status=new.status, chi2_data=c_new, kept=kept, move=move, **srow))
        if not kept and new.status not in CONVERGED_STATUSES:
            # a move dropped for a solver reason, not on the data (a record that steers nothing; fit_flags)
            steps[-1]["solver_drop"] = _solver_drop_record(fm, fr, new, move, sigrec if sig else None, st, c_old,
                                                           c_new)
        if not kept:
            fm.set_anchor_target(keep_target)
            fm.restore(keep_state)
            fm.probe_correction = keep_pc
            stop = (f"move {k} not kept: refit {new.status}" if new.status not in CONVERGED_STATUSES else
                    (f"move {k} not kept: chi^2 of the fitted groups did not fall ({c_old:.6g} -> {c_new:.6g})"
                     if not sig else
                     f"move {k} not kept: chi^2 fall {c_old - c_new:.6g} not above the threshold "
                     f"{steps[-1].get('threshold', float('nan')):.6g}"))
            break
        if sig:
            sigrec["r"] = steps[-1]["r_after"]
            sigrec["dof_charged"] += steps[-1]["k_eff"]
        fr, box = new, nbox
        if jbox is not None:
            jbox = njbox
        if defer:
            chain.append((k, new, ndbox, ntarget, nbox))
    else:
        stop = f"the cap of {int(st.anchor_follow_max_steps)} moves"
    first["moves_tried"] = len(steps) - 1
    if defer:
        fr, box, stop, drec = _complete_deferred(fm, chain, steps, stop,
                                                 after=st.anchor_follow_after if first["moves_may_start"] else ())
        rec["final_jacobian_deferred"] = drec
    if sdefer:
        rec["final_jacobian_deferred"] = dict(on=True, form="supplied state", rule=SUPPLIED_STATE_DEFERRAL_RULE,
                                              not_computed_at_steps=skipped)
    rec.update(stop=stop, n_moves_kept=sum(1 for x in steps[1:] if x["kept"]), n_solves_total=fm.n_solves - n0,
               wall_s_total=round(time.perf_counter() - t0, 2))
    kept_at = {x["step"]: bool(x["kept"]) for x in steps}
    for d in diags:
        d["kept"] = kept_at.get(d["step"], False)        # a move dropped by a failed deferred final Jacobian: False
    rec["move_diagnostics"] = diags
    for x in steps:
        # the brief of every fit made, kept or not (a step dropped by a failed deferred final Jacobian keeps its own)
        if x["step"] < len(briefs):
            # the status as the step states it (a deferred final Jacobian that failed changes it, as by default)
            x["fit_brief"] = dict(briefs[x["step"]], status=x["status"])
    if sig:
        _anchor_dof_and_note(fr, steps, sigrec)
    if isinstance(getattr(fr, "record", None), dict):
        fr.record["anchor_follow"] = rec
    _ramp_final_record(fr, ramp0)
    return fr


def _significance_threshold(fr, move, sigrec, st, c_old, tension_after):
    """The threshold of the "significance" keep rule of one move (:data:`ANCHOR_SIGNIFICANCE_RULE`) for a refit whose
    anchor tension after the move is ``tension_after`` [m] (None: not measured).  Returns the rule's intermediate
    values (``noise``, ``dof_prev``, ``s2``, ``tension_before``, ``rho``, ``t_iso``, ``r_before``, ``k_eff``, ``q``,
    ``noise_thr``, ``stat_thr``, ``thr``)."""
    noise = (fr.record.get("noise") or {}).get("chi2") if isinstance(getattr(fr, "record", None), dict) else None
    try:
        dof_prev = float(fr.chi2["dof"]) - float(sigrec["dof_charged"])
        s2 = float(c_old) / dof_prev if dof_prev > 0 else float("nan")
    except (KeyError, TypeError, ValueError):
        dof_prev, s2 = float("nan"), float("nan")
    f = float(move.get("fraction", st.anchor_follow_fraction))
    if "tension_rms_mm" in move:
        # the "normal" geometry: the tension before the move, measured as the move measures it (points that do not
        # move this step keep their tension, so the move's rms over the fraction is not the tension)
        tension_before = 1e-3 * float(move["tension_rms_mm"])
    else:
        tension_before = 1e-3 * float(move.get("move_rms_mm", float("nan"))) / f
    rho = (min(1.0, max(0.0, tension_after / tension_before))
           if tension_after is not None and tension_before > 0 else float("nan"))
    t_iso = sigrec.get("t_iso")
    r_before = float(sigrec["r"])
    k_eff = (t_iso * r_before * (1.0 - rho)) if (t_iso is not None and np.isfinite(rho)) else float("nan")
    q = _chi2_quantile(1.0 - float(sigrec["alpha"]), k_eff) if np.isfinite(k_eff) else float("nan")
    noise_thr = float(sigrec["noise_factor"]) * float(noise) if noise is not None else float("nan")
    stat_thr = s2 * q
    thr = max(noise_thr, stat_thr) if np.isfinite(noise_thr) and np.isfinite(stat_thr) else float("nan")
    return dict(noise=noise, dof_prev=dof_prev, s2=s2, tension_before=tension_before, rho=rho, t_iso=t_iso,
                r_before=r_before, k_eff=k_eff, q=q, noise_thr=noise_thr, stat_thr=stat_thr, thr=thr)


def _significance_keep(fm, fr, new, move, sigrec, st, c_old, c_new):
    """The "significance" keep rule of one move (:data:`ANCHOR_SIGNIFICANCE_RULE`).  Returns ``(kept, record row)``."""
    row = dict(dchi2=float(c_old - c_new))
    tension_after = tension_after_max = None
    if new.status in CONVERGED_STATUSES:
        tension_after, tension_after_max = _anchor_tension(fm, new, st)
    sv = _significance_threshold(fr, move, sigrec, st, c_old, tension_after)
    noise, dof_prev, s2, tension_before, rho = sv["noise"], sv["dof_prev"], sv["s2"], sv["tension_before"], sv["rho"]
    t_iso, r_before, k_eff, q = sv["t_iso"], sv["r_before"], sv["k_eff"], sv["q"]
    noise_thr, stat_thr, thr = sv["noise_thr"], sv["stat_thr"], sv["thr"]
    conv = new.status in CONVERGED_STATUSES
    kept = bool(conv and np.isfinite(thr) and row["dchi2"] > thr)
    aic = 2.0 * k_eff * s2
    row.update(noise_chi2=noise, noise_threshold=noise_thr, s2=s2, dof_before=dof_prev, t_iso=t_iso,
               tension_before_mm=1e3 * tension_before,
               tension_after_mm=None if tension_after is None else 1e3 * tension_after,
               tension_after_max_mm=None if tension_after_max is None else 1e3 * tension_after_max,
               rho=rho, r_before=r_before, r_after=r_before * rho if np.isfinite(rho) else float("nan"),
               k_eff=k_eff, chi2_quantile=q, stat_threshold=stat_thr, threshold=thr,
               alternatives=dict(any_decrease=bool(conv and c_new < c_old),
                                 aic_threshold=max(noise_thr, aic) if np.isfinite(noise_thr) else aic,
                                 aic=bool(conv and row["dchi2"] > max(noise_thr, aic))),
               boundary=_boundary_brief(new) if conv else None)
    if conv:
        row.update(_target_record(fm))
    return kept, row


#: The reader's sentence of the flag ``anchor_move_dropped_solver`` (:func:`fit_flags`).
SOLVER_DROP_MESSAGE = "a boundary move was dropped for a solver reason, not on the data"
#: ``exceeded`` of a solver-dropped move whose refit has no chi^2 of the fitted groups (:func:`_solver_drop_record`).
SOLVER_DROP_NOT_JUDGED = "not judged: no chi^2"


def _solver_drop_record(fm, fr, new, move, sigrec, st, c_old, c_new, thresholds=None):
    """A move of the anchor target not kept because its refit ``new`` did not end converged (the keep rule judges
    converged refits only): a RECORD that steers nothing.  The refit's end status, its chi^2 of the fitted groups where
    it has one, the fall against the fit before the move, the keep threshold as the keep rule computes it for a
    converged refit (the "significance" rule: its noise and statistical parts with the anchor tension measured at the
    refit's own accepted center; "any_decrease": 0), and whether the fall exceeded it (``True`` / ``False`` /
    :data:`SOLVER_DROP_NOT_JUDGED`).  The move stays not kept whatever these values are.  ``thresholds``: the
    "significance" rule's values already computed for this refit (``thr``, ``noise_thr``, ``stat_thr``; a kept move
    whose deferred final Jacobian failed, :func:`_complete_deferred`) instead of computing them again."""
    has = bool(np.isfinite(c_new))
    ss = (new.record.get("stopping_summary") or {}) if isinstance(getattr(new, "record", None), dict) else {}
    nz = (new.record.get("noise") or {}) if isinstance(getattr(new, "record", None), dict) else {}
    out = dict(reason="solver", refit_status=new.status, chi2_data=c_new if has else None, chi2_data_before=c_old,
               dchi2=float(c_old - c_new) if has else None, refit_noise_chi2=nz.get("chi2"),
               refit_newton_decrement=ss.get("newton_decrement"), refit_grad_floor=ss.get("grad_floor"),
               note="record only: the move is not kept because its refit did not end converged; the keep rule and "
                    "its threshold are unchanged")
    if sigrec is None:
        out.update(threshold=0.0, threshold_rule="any_decrease: any fall of chi2['data']")
    else:
        sv = thresholds
        if sv is None:
            ta = _anchor_tension(fm, new, st)[0] if has else None
            sv = _significance_threshold(fr, move, sigrec, st, c_old, ta)
        out.update(threshold=sv["thr"] if np.isfinite(sv["thr"]) else None,
                   noise_threshold=sv["noise_thr"] if np.isfinite(sv["noise_thr"]) else None,
                   stat_threshold=sv["stat_thr"] if np.isfinite(sv["stat_thr"]) else None,
                   threshold_rule="significance: the keep rule's threshold with the anchor tension at the refit's "
                                  "accepted center, as for a converged refit")
    if not has:
        out["exceeded"] = SOLVER_DROP_NOT_JUDGED
    elif out["threshold"] is None:
        out["exceeded"] = "not judged: no threshold"
    else:
        out["exceeded"] = bool(out["dchi2"] > out["threshold"])
    return out


def _anchor_dof_and_note(fr, steps, sigrec):
    """The boundary's freedom of the kept moves in the returned fit's dof, and the covariance note."""
    kd = float(sum(float(x.get("k_eff") or 0.0) for x in steps[1:] if x.get("kept")))
    sigrec["dof_charged"] = kd
    ch = getattr(fr, "chi2", None)
    if isinstance(ch, dict) and "dof" in ch:
        ch["dof_anchor_boundary"] = kd
        ch["dof_before_anchor_boundary"] = ch["dof"]
        ch["dof"] = float(ch["dof"]) - kd
        ch["chi2_per_dof"] = (float(ch["data"]) / ch["dof"] if ch["dof"] > 0 else float("nan"))
        ch["dof_rule"] = str(ch.get("dof_rule", "")) + ("; minus dof_anchor_boundary, the effective parameters of the "
                                                        "kept anchor moves (FitSettings.anchor_keep_rule)")
    if isinstance(getattr(fr, "record", None), dict):
        fr.record["covariance_note_anchor"] = ANCHOR_COVARIANCE_NOTE


def _complete_deferred(fm, chain, steps, stop, after=()):
    """The final Jacobian of the returned fit (``FitSettings.anchor_follow_defer_final_jacobian``): the last kept fit
    of ``chain`` is completed at its own anchor target (its deferral box's ``complete``); when its final Jacobian
    fails and an earlier kept fit exists, that move is marked not kept (as the default would have marked it), the
    later steps are dropped and the fit before it is completed in its place.  Returns ``(result, start box, stop,
    record)``; ``steps`` is edited in place.  ``after``: the first-fit statuses after which the moves started
    (``FitSettings.anchor_follow_after``); a first fit of such a status keeps the record of the moves tried."""
    drec = dict(on=True, completed=[], backtracked=[],
                rule="the final Jacobian is computed only for the returned fit, at its own center, anchor target and "
                     "branch log; a fit whose final Jacobian fails is not kept (as by default) and the fit before it "
                     "is completed in its place; identical to the default unless a final Jacobian of an earlier kept "
                     "fit would have failed")
    while True:
        k, fr, dbox, target, box = chain[-1]
        if dbox is not None and "complete" in dbox:
            if target is not None:
                fm.set_anchor_target(target)
            fr = dbox.pop("complete")()
            drec["completed"].append(dict(step=k, status=fr.status))
        else:
            drec["completed"].append(dict(step=k, status=fr.status, note="final Jacobian not deferred (reused from "
                                                                         "the stopping test, or not a converged fit)"))
            c = fr.record.get("center") if isinstance(getattr(fr, "record", None), dict) else None
            if drec["backtracked"] and isinstance(c, dict) and c.get("snap") is not None:
                fm.restore(c["snap"])                  # the state the default leaves: this fit's center
                fm.probe_correction = np.array(c["probe_correction"], float)
        if fr.status in CONVERGED_STATUSES or len(chain) == 1:
            break
        # the default computes this Jacobian with the refit: a failure there makes the move not kept
        drec["backtracked"].append(dict(step=k, status=fr.status))
        del steps[k + 1:]
        # a move dropped for a solver reason (a record that steers nothing; fit_flags): the record the default makes
        # for this refit, whose final Jacobian fails with the refit (the keep rule's values are those of the row)
        row = steps[k]
        thr = (None if "threshold" not in row else
               dict(thr=row["threshold"], noise_thr=row["noise_threshold"], stat_thr=row["stat_threshold"]))
        drop = _solver_drop_record(fm, None, fr, row.get("move") or {}, None if thr is None else {}, None,
                                   float(steps[k - 1]["chi2_data"]), float(row["chi2_data"]), thresholds=thr)
        steps[k] = dict(row, status=fr.status, kept=False, solver_drop=drop)
        stop = f"move {k} not kept: refit {fr.status}"
        chain.pop()
        fm.set_anchor_target(chain[-1][3] if chain[-1][3] is not None else target)
    if len(chain) == 1 and fr.status not in CONVERGED_STATUSES and fr.status not in tuple(after):
        # the first fit itself, of a status not in anchor_follow_after: no move is made after it
        del steps[1:]
        steps[0] = dict(steps[0], status=fr.status)
        stop = f"the fit before move 1 is not converged ({fr.status})"
    return fr, box, stop, drec


def _reconstruct_checked(fm, kin, src, cfg, settings=None, params0=None, start=None, initial_profiles=None,
                         label="fit", speed=None, start_box_out=None, defer_box=None, record_settings=None,
                         jacobian_box=None, state_fn=None):
    """One fit of :func:`reconstruct` with its branch log (``start_box_out`` receives the starting parameters; ``defer_box``: :func:`_follow_anchor` with ``anchor_follow_defer_final_jacobian``, receives
    ``complete`` when the fit was returned without its final Jacobian; ``jacobian_box``: with
    ``jacobian_steps="broyden"``, ``"in"`` the step Jacobian to start from, receives ``"out"``)."""
    token = blog = parent = None
    start_box = {} if start_box_out is None else start_box_out
    parent = _cm.current_branch_log()             # the branch log: a record only
    blog, token = _cm.open_branch_log()
    try:
        eff = _speed.effective(speed)                 # the default SpeedSettings() when none is given
        _speed.check_speed(eff, fm)
        dkw = {} if defer_box is None else dict(defer_box=defer_box)      # without it, the call as before
        if jacobian_box is not None:
            dkw["jacobian_box"] = jacobian_box
        if state_fn is not None:
            # a time-series filter fit: the kinetic model with the supplied state (KineticProfileModel)
            dkw["profile_model"] = KineticProfileModel(kin, src, cfg, state_fn=state_fn)
        with _speed.speed_scope(eff):                 # each in-process option set as in eff, also when off
            out = _reconstruct(fm, kin, src, cfg, settings=settings, params0=params0, start=start,
                               initial_profiles=initial_profiles, label=label, speed=speed,
                               start_box=start_box, record_settings=record_settings, **dkw)
    finally:
        _cm.close_branch_log(token)
        if parent is not None:
            # a fit inside another log (opened by a caller): its assemblies belong to that log too
            parent.extend(dict(e, nested_fit=str(label)) for e in blog if isinstance(e, dict))
    if defer_box is not None and "complete" in defer_box:
        # the fit was returned without its final Jacobian (:func:`_follow_anchor`): completing it later runs in this
        # fit's speed options and branch log, as the fit itself did
        inner = defer_box["complete"]

        def complete():
            n_log = len(blog)
            tok = _cm.reopen_branch_log(blog)
            try:
                with _speed.speed_scope(eff):
                    done = inner()
            finally:
                _cm.close_branch_log(tok)
                if parent is not None:
                    parent.extend(dict(e, nested_fit=str(label)) for e in blog[n_log:] if isinstance(e, dict))
            return done

        defer_box["complete"] = complete
    return out


def _note_jacobian(jacobians, log, i0, c, lab):
    """Record the floor branches of one Jacobian's assemblies (``log[i0:]``) and of its center ``c``."""
    if log is None or i0 is None:
        return
    center_branch = (((c.get("res").assembly or {}).get("core") or {}).get("floor_branch")
                     if c.get("res") is not None else None)
    br = sorted({str(e.get("branch")) for e in log[i0:]} | {str(center_branch)})
    jacobians.append(dict(label=lab, center_branch=center_branch, branches=br, n_assemblies=len(log) - i0,
                          mixed=len(br) > 1))


def _reconstruct(fm, kin, src, cfg, settings=None, params0=None, start=None, initial_profiles=None, label="fit",
                 speed=None, start_box=None, defer_box=None, record_settings=None, jacobian_box=None,
                 profile_model=None):
    """:func:`reconstruct` with its branch log open (``start_box`` receives the starting parameters; ``defer_box`` and
    ``jacobian_box``: see :func:`_reconstruct_checked`; ``record_settings``: the caller's settings, recorded as ``settings`` when this
    fit runs under internal ones -- the fits of the moving anchor target, :func:`_follow_anchor`; ``profile_model``:
    a :class:`ProfileModel`, None: :class:`KineticProfileModel` over ``kin``, ``src``, ``cfg``)."""
    t_all = time.perf_counter()
    speed_given = speed
    speed = _speed.check_speed(speed, fm)
    branch_jacobians = []
    settings = settings or FitSettings()
    # jacobian_steps="broyden" (module docstring): the step Jacobian and its counters; None in the other modes
    bro = (dict(J=None, age=0, handed_over=False, n_fresh=0, n_approx=0, n_updates=0, pre=None)
           if settings.jacobian_steps == "broyden" else None)
    # the profile model (default: the kinetic model over kin, src, cfg) and the one place that builds the free
    # parameters, fit groups, starting vector, bounds and trust caps (fit_problem)
    model = profile_model if profile_model is not None else KineticProfileModel(kin, src, cfg)
    ms = fm.ms
    coil_roles = {n: v["role"] for n, v in fm.rows_record["coils"]["per_coil"].items()}
    settings_rec = settings
    prob = fit_problem(model, ms, settings, params0)
    names, groups, excluded, ip_note = prob.names, prob.groups, prob.excluded, prob.ip_note
    base, th, lo, hi, cap = prob.base, prob.theta0, prob.lo, prob.hi, prob.cap
    settings = prob.settings

    if start_box is not None:
        start_box["params"] = model.to_params(th, names, base)
    n0 = fm.n_solves
    i0 = len(getattr(fm, "iteration_log", None) or [])
    log = []
    rec = dict(label=label, free=names, specs={n: model.spec(n, settings) for n in names},
               settings=(record_settings or settings_rec).as_dict(),
               model_settings=cfg.as_dict(), fit_groups=groups, excluded_groups=excluded, iterations=log,
               forward=None, kinetics_source=getattr(kin, "source", ""), sources_source=src.source,
               sources_convention=dict(src.convention),
               kinetics_provenance=dict(getattr(kin, "provenance", {}) or {}),
               kinetics_record=dict(getattr(kin, "record", {}) or {}), ip_target=ip_note,
               speed_in_effect=_speed.in_effect(speed_given))
    if speed_given is not None:
        # the speed settings when they were given (the default record is unchanged)
        rec["speed"] = dict(settings=speed_given.as_dict())

    def finish(status, center, J=None, extra=None, jinfo=None, segments=None):
        # ``segments`` (a deferred final Jacobian, :func:`_follow_anchor`): ((n_solves, iteration-log index, wall
        # clock) at the fit's start and at its deferral, the same at the start of the final Jacobian): the fit's own
        # solves, iterations and wall time, without those of the fits made in between
        rec["status"] = status
        rec["stopping_summary"] = stopping_summary(status, rec.get("final_stopping_tests") or (extra or {}).get(
            "final_stopping_tests") or (log[-1].get("stopping_tests") if log else None), log)
        if segments is None:
            rec["n_solves"] = fm.n_solves - n0
            rec["wall_s"] = round(time.perf_counter() - t_all, 2)
        else:
            (n_d, _i_d, t_d), (n_c, _i_c, t_c) = segments
            rec["n_solves"] = (n_d - n0) + (fm.n_solves - n_c)
            rec["wall_s"] = round((t_d - t_all) + (time.perf_counter() - t_c), 2)
        # the failed-trial stopping budget (counted over the whole fit) and the failed trial steps of every iteration:
        # a record only, nothing reads it
        rec["failed_trials"] = dict(
            counting="over_fit",
            max_failed_trials=int(settings.max_failed_trials),
            per_iteration=[sum(1 for t in e.get("trials", []) if t.get("status") != "consistent") for e in log])
        rec["forward"] = fm.settings_record()
        get_its = getattr(fm, "iteration_record", None)
        if get_its is not None:   # every solve's iteration count and the limit in effect: a record only
            rec["solver_iterations"] = (get_its(start=i0) if segments is None else
                                        get_its(segments=((i0, segments[0][1]), (segments[1][1], None))))
        if extra:
            rec.update(extra)
        p_rlx = getattr(cfg, "pass_relaxation", None)
        if settings.noise_retries or settings.stall_diagnostics or settings.stall_central_columns or p_rlx is not None:
            # NON-DEFAULT robustness options in effect and what they did (a record only; absent when all are off)
            sd = [e["stall_diagnostics"] for e in log if e.get("stall_diagnostics")]
            rec["robustness"] = dict(
                noise_retries=int(settings.noise_retries), stall_diagnostics=bool(settings.stall_diagnostics),
                pass_relaxation=p_rlx, pass_relaxation_note=(_cm.PASS_RELAXATION_NOTE if p_rlx is not None else None),
                noise_retried=bool((rec.get("noise") or {}).get("retries")),
                stall_diagnostics_made=[dict(
                    central_test=(d.get("stopping_tests_central") or {}).get("test"),
                    noise_chi2_at_center=(d.get("noise_at_center") or {}).get("chi2"),
                    test_with_noise_at_center=(d.get("stopping_tests_with_noise_at_center") or {}).get("test"))
                    for d in sd])
            if settings.stall_central_columns:
                rec["robustness"]["stall_central_columns"] = True
                rec["robustness"]["stall_central_columns_made"] = [dict(
                    it=e["it"], complete=e["stall_central"]["complete"],
                    test_forward=(e["stall_central"].get("stopping_tests_forward") or {}).get("test"),
                    test_central=(e["stall_central"].get("stopping_tests_central") or {}).get("test"),
                    newton_decrement_forward=(e["stall_central"].get("stopping_tests_forward") or {}).get(
                        "newton_decrement"),
                    newton_decrement_central=(e["stall_central"].get("stopping_tests_central") or {}).get(
                        "newton_decrement"),
                    accepted_after=bool(e.get("accepted"))) for e in log if e.get("stall_central")]
        rec["ip_fit"] = ip_record(center["all_tab"] if center is not None else None, ms,
                                  center["params"] if center is not None else model.to_params(th, names, base),
                                  "ip_rel" in names)
        rec["q"] = q_record(getattr(getattr(center["res"], "solve", None), "stats", None) if center is not None
                            else None, getattr(fm, "orientation", None), rec.get("q_axis"))
        rec["coil_residuals"] = coil_residual_record(center["all_tab"] if center is not None else None, ms, coil_roles)
        # the profile model's records of the final center (kinetic: the correction's core effect, the core
        # treatment, what the q floor did, the floor's branch record)
        rec.update(model.records(center, settings, branch_jacobians))
        if bro is not None:
            # jacobian_steps="broyden": what the step Jacobian did (a record only; absent in the other modes)
            rec["broyden"] = dict(
                handed_over=bro["handed_over"], n_consistent_jacobians=bro["n_fresh"],
                n_iterations_on_step_jacobian=bro["n_approx"], n_updates=bro["n_updates"],
                max_age=BROYDEN_MAX_AGE, gain_min=BROYDEN_GAIN_MIN,
                rule="steps may use the last consistent-column Jacobian with rank-one secant updates; the stopping "
                     "tests that end the fit, its status and its covariance use consistent columns at that center")
        cov = np.full((len(names), len(names)), np.nan)
        sig = np.full(len(names), np.nan)
        chi = {}
        if center is not None:
            chi = center["chi2"]
            if J is not None and len(names):
                Ja = np.vstack((J, model.prior_jac(names, settings)))
                try:
                    cov = np.linalg.inv(Ja.T @ Ja)
                    sig = np.sqrt(np.diag(cov))
                except np.linalg.LinAlgError:
                    rec["covariance_note"] = "J^T J singular: covariance not available"
                if jinfo is not None:
                    info_flags = {}
                    for col in jinfo.get("columns", []):
                        if col.get("noise_limited"):
                            info_flags[col["name"]] = "no information: column at the noise floor after the step growths"
                    rec["covariance_column_flags"] = info_flags
        par = model.to_params(center["theta"] if center is not None else th, names, base)
        if rec.get("ramp") is not None and rec["ramp"].get("choice") != "off":
            # the ramp-up term at the returned center (a record)
            fin = dict(s_ramp=par.get("s_ramp"))
            sm = rec["ramp"].get("s_meas")
            if fin["s_ramp"] is not None and sm:
                fin["s_over_s_meas"] = float(fin["s_ramp"]) / float(sm)
            if center is not None and center["res"].assembly is not None:
                fin["term"] = {k: v for k, v in (center["res"].assembly.get("ramp") or {}).items() if k != "rule"}
            rec["ramp"]["final"] = fin
        return FitResult(status=status, params=par,
                         free=names, theta=(center["theta"] if center is not None else th).copy(), sigma=sig,
                         covariance=cov, chi2=chi, record=rec)

    def evaluate(theta, start_state, lab, init_prof=None, ref_index=None, start_geometry=None):
        p = model.to_params(theta, names, base)
        res = model.evaluate(fm, p, start_state, lab, init_prof, start_geometry=start_geometry)
        if not res.converged:
            return None, res
        r, idx, tab = residual_vector(fm, ms, groups, settings, coil_roles)
        if ref_index is not None and not _same_index(idx, ref_index):
            res = _cm.ConsistentResult(False, "channel_set_changed", res.passes, res.assembly, res.lag, res.solve,
                                       dict(res.record, reason="a fit channel became unmodelable (the channel set "
                                                               "is fixed at the first center)"), res.wall_s)
            return None, res
        return pack(theta, p, res, r, idx, tab), res

    def pack(theta, p, res, r, idx, tab):
        # the center dict of a consistent state that is the solver's present state (evaluate; the optional core
        # correction re-packs its first center under the free names / prior settled there, no new solve)
        rp, lp = model.prior_rows(theta, names, settings)
        full = np.concatenate((r, rp))
        all_groups = [g for g in ms.groups if g in settings.fit_groups]      # the scored set, in the set's order
        all_tab = score(fm.gs, ms, groups=all_groups, orientation=_score_map(fm))
        summ = headline_summary(all_tab, ms, coil_roles)
        summ_offset = flux_offset_record(all_tab)
        fit_chi = {g: float(np.sum(r[[i for i, (gg, _) in enumerate(idx) if gg == g]] ** 2)) for g in groups}
        n_off = _offset_params(tab, groups)
        off_rows = [i for i, (gg, _) in enumerate(idx) if gg == "flux_offset_prior"]
        if off_rows:
            fit_chi["flux_offset_prior"] = float(np.sum(r[off_rows] ** 2))
        inner = _inner_dof_record(fm, groups)
        dof = float(r.size - len(names) - n_off - inner["data"])
        c = dict(theta=np.array(theta, float), params=p, res=res, r=full, r_data=r, index=idx, prior_index=lp,
                 chi2=dict(objective=float(full @ full), data=float(r @ r), prior=float(rp @ rp), fit_groups=fit_chi,
                           n_data=int(r.size), n_params=len(names) + n_off, n_params_outer=len(names),
                           n_params_flux_offset=n_off, n_data_flux_offset_prior=len(off_rows),
                           inner_dof=inner["data"], inner_dof_record=inner, dof=dof,
                           dof_outer_only=int(r.size) - len(names) - n_off,
                           chi2_per_dof=(float(r @ r) / dof if dof > 0 else float("nan")),
                           dof_rule="N_data (with the loop offset's prior row when present) - n_params (outer, with "
                                    "the fitted loop offset) - inner_dof (trace of the coil solve's hat matrix "
                                    "over the data rows of the fit groups)",
                           scored_all=summ,
                           scored_all_dof=dict(n_channels=summ["total"]["n"], n_params=len(names),
                                               inner_dof=_inner_dof_record(fm, all_groups)["data"],
                                               dof=summ["total"]["n"] - len(names)
                                               - _inner_dof_record(fm, all_groups)["data"],
                                               note="chi2/n in scored_all is descriptive (sigma are "
                                                    "conventions); the n_params were fitted to the fit "
                                                    "groups, a subset of these channels; free coils are "
                                                    "reported apart (pf_current_free) and not in the total"),
                           flux_offset=summ_offset),
                 tab=tab, all_tab=all_tab, snap=fm.snapshot(), probe_correction=fm.probe_correction.copy())
        # the geometry hand-off of a solve that starts from this snapshot (current_model.consistent_solve; used only
        # with the memo on and only when such a solve starts from exactly c["snap"]; not part of any record)
        c["geometry"] = model.geometry_of(res, c["snap"])
        return c

    if isinstance(start, np.ndarray):
        fm.set_psi(start)
        start = None
    if start is not None:
        fm.restore(start)
    center, res0 = evaluate(th, None, f"{label}:center0", initial_profiles)
    rec["center0"] = dict(status=res0.status, passes=res0.passes, wall_s=res0.wall_s,
                          passes_record=res0.record.get("passes"), reason=res0.record.get("reason"),
                          q_check=res0.record.get("q_check"))
    if "merge_hold" in res0.record:
        rec["center0"]["merge_hold"] = res0.record["merge_hold"]
    if center is None:
        return finish("failed_initial_consistency", None)
    ref_index = center["index"]
    ramp_on = settings.ramp_rule == "held"
    auto = None
    if settings.ramp_rule == "auto":
        # the "auto" rule (RAMP_AUTO_RULE): decided from the state already solved (no solve, no change of state); a fit
        # started from the parameters of an earlier fit that chose "held" (a move) keeps that choice and its s_meas
        auto = dict(rule="auto", threshold=RAMP_AUTO_MIN_RATE, auto_rule=RAMP_AUTO_RULE,
                    measure_rule=RAMP_MEASURE_RULE)
        if base.get("ramp_s_meas") is not None:
            auto.update(choice="held", s_meas=float(base["ramp_s_meas"]),
                        reason="held from the starting parameters (an earlier fit of this reconstruction chose "
                               "'held')")
        else:
            meas = settings.ramp_measure
            choice, why, dip_a, i_ind_a, s_a = ramp_auto_choice(meas, center["res"].assembly)
            auto.update(choice=choice, s_meas=s_a, reason=why, dip_dt_A_per_s=dip_a, i_ind_A=i_ind_a)
            if isinstance(meas, dict):
                auto["measure"] = {k: v for k, v in meas.items() if k != "history"}
        ramp_on = auto["choice"] == "held"
        if not ramp_on:
            rec["ramp"] = auto
    if ramp_on:
        # the ramp-up term (RAMP_MEASURE_RULE): s_meas from the measured d|Ip|/dt and the first center's inductive
        # current, held for the whole reconstruction; a fit started from an earlier fit's parameters (a move) keeps
        # that fit's s_meas
        rrec = dict(rule=settings.ramp_rule, measure_rule=RAMP_MEASURE_RULE, term_rule=_cm.RAMP_TERM_RULE)
        if auto is not None:
            rrec.update({k: auto[k] for k in ("choice", "reason", "threshold", "auto_rule")})
        if base.get("ramp_s_meas") is None:
            meas = settings.ramp_measure
            if meas is None:
                raise ValueError(f"ramp_rule={settings.ramp_rule!r} needs ramp_measure, the measured d|Ip|/dt at the "
                                 "slice (a front end supplies it); the fit is refused")
            dip = _ramp_dipdt(meas)
            cur = center["res"].assembly["currents_A"]
            i_ind = float(cur["ohmic"]) + float(cur["correction"])
            if not (np.isfinite(i_ind) and i_ind > 0.0):
                raise ValueError(f"ramp-up term: the first center's inductive current is not positive ({i_ind!r} A); "
                                 "the fit is refused")
            s_meas = dip / i_ind
            base["ramp_s_meas"] = s_meas
            base["ramp_i_ind_A"] = i_ind
            base["s_ramp"] = s_meas
            # the first center again, with the term on (from the first center's state)
            c_r, res_r = evaluate(center["theta"], center["snap"], f"{label}:center0_ramp")
            rrec["center0_ramp"] = dict(status=res_r.status, passes=res_r.passes, wall_s=res_r.wall_s,
                                        reason=res_r.record.get("reason"))
            if c_r is None:
                rec["ramp"] = rrec
                return finish("failed_initial_consistency", None)
            center, res0 = c_r, res_r
            ref_index = center["index"]
            if start_box is not None:
                start_box["params"] = model.to_params(th, names, base)
            asm_r = (center["res"].assembly or {}).get("ramp") or {}
            tau = asm_r.get("tau_1_s")
            lag_rec = dict(rule=RAMP_LAGGED_RULE, computed=False)
            hist, t_meas = meas.get("history"), meas.get("t_s")
            if hist is not None and t_meas is not None and tau is not None:
                s_lag, cov_, n_h = ramp_lagged_rate(hist, float(t_meas), float(tau), i_ind)
                lag_rec.update(computed=True, s_lag=s_lag, coverage=cov_, n_samples=n_h, tau_1_s=float(tau),
                               s_lag_over_s_meas=(s_lag / s_meas if s_meas != 0.0 else None))
            else:
                lag_rec["reason"] = "no history, slice time or tau_1 available"
            rrec.update(source="first center", dip_dt_A_per_s=dip, i_ind_A=i_ind, s_meas=s_meas,
                        measure={k: v for k, v in meas.items() if k != "history"}, lagged=lag_rec,
                        first_center_term={k: v for k, v in asm_r.items() if k not in ("rule", "profile")})
        else:
            rrec.update(source="held from the starting parameters (an earlier fit of this reconstruction)",
                        s_meas=float(base["ramp_s_meas"]), i_ind_A=base.get("ramp_i_ind_A"))
        rec["ramp"] = rrec

    def restore_center(c):
        fm.restore(c["snap"])
        fm.probe_correction = c["probe_correction"].copy()

    if not names:
        restore_center(center)
        extra = _final_extra(center, fm, ms, kin)
        out = finish("no_free_parameters", center, None, extra)
        out.record["center"] = center
        return out

    noise = dict(chi2=None, r=None, norm=None)

    def column_solve(c, theta, lab):
        """Consistent solve at theta warm from the center; returns the data residuals or None."""
        restore_center(c)
        trial, tres = evaluate(theta, c["snap"], lab, ref_index=ref_index, start_geometry=c.get("geometry"))
        state_after = fm.snapshot()
        restore_center(c)
        if trial is None:
            return None, tres.status, None
        return trial["r_data"], "ok", (state_after, trial)

    def lagged_column_solve(c, theta, lab):
        """ONE forward solve at theta with the center's geometry-dependent inputs; data residuals or None."""
        restore_center(c)
        p = model.to_params(theta, names, base)
        lag = c["res"].lag
        sres, _, why = model.lagged_evaluate(fm, lag, p, lab)
        if sres is None or not sres.converged:
            restore_center(c)
            return None, (why if sres is None else sres.status), None
        r, idx, _ = residual_vector(fm, ms, groups, settings, coil_roles)
        state_after = fm.snapshot()
        restore_center(c)
        if not _same_index(idx, ref_index):
            return None, "channel_set_changed", None
        return r, "ok", (state_after, None)

    def measure_noise(c, from_state, lab=None):
        """chi^2 and residual noise of a consistent re-solve: the center's parameters re-solved from a
        different (nearby) starting state."""
        trial, tres = evaluate(c["theta"], from_state, lab or f"{label}:noise", ref_index=ref_index)
        restore_center(c)
        if trial is None:
            return dict(status=tres.status)
        dr = trial["r_data"] - c["r_data"]
        return dict(status="ok", chi2=abs(trial["chi2"]["objective"] - c["chi2"]["objective"]), r=dr,
                    norm=float(np.linalg.norm(dr)))

    def noise_retries(c, j, hs, m_first):
        """NON-DEFAULT option (``noise_retries=1``): the failed noise re-solve is repeated once, from the state of a
        consistent solve at parameter ``j`` moved by ``NOISE_RETRY_STEPS[0] * hs`` (``hs`` = the first column's
        signed step), with the same solves and the same verification; a success is the noise measurement -- a new
        draw, recorded as such.  Every attempt is recorded under ``record["noise"]["retries"]``."""
        tries = []
        m = m_first
        for n, s in enumerate(NOISE_RETRY_STEPS[:int(settings.noise_retries)], 1):
            tr = c["theta"].copy()
            tr[j] += s * hs
            row = dict(retry=n, step_multiple=s, parameter=names[j], step=float(s * hs))
            if not lo[j] <= tr[j] <= hi[j]:
                tries.append(dict(row, status="starting state outside the parameter bounds: skipped"))
                continue
            _, why_r, es_r = column_solve(c, tr, f"{label}:noise_state_retry{n}")
            if es_r is None:
                tries.append(dict(row, status=f"starting-state solve failed: {why_r}"))
                continue
            m = measure_noise(c, es_r[0], f"{label}:noise_retry{n}")
            tries.append(dict(row, status=m["status"], chi2=m.get("chi2"), norm=m.get("norm")))
            if m["status"] == "ok":
                break
        first_method = rec["noise"].get("method")
        rec["noise"].update(status=m["status"], chi2=m.get("chi2"), norm=m.get("norm"))
        ok_try = next((t for t in tries if t.get("status") == "ok"), None)
        if ok_try is not None:
            rec["noise"]["method"] = (
                f"RETRY (noise_retries): consistent re-solve of the first center's parameters from the state of a "
                f"consistent solve at {ok_try['parameter']} moved by {ok_try['step_multiple']:g} x the first column's "
                f"signed step ({ok_try['step']:.6g}); a NEW noise draw from another starting state, not a repeat of "
                f"the failed one")
        rec["noise"]["retries"] = dict(
            first_status=m_first["status"], first_method=first_method, attempts=tries,
            setting=int(settings.noise_retries), measured_by_retry=ok_try is not None,
            rule="NON-DEFAULT option noise_retries: a failed noise re-solve repeated once from the state of a "
                 "consistent solve at the first column's parameter moved by NOISE_RETRY_STEPS x its signed step; same "
                 "solves, same verification criterion; the retry's measurement is a new draw")
        return m

    def jacobian(c, lab, lagged=False):
        log = _cm.current_branch_log()            # the floor branches of this Jacobian's assemblies: a record only
        i0 = len(log) if log is not None else None
        out = _jacobian(c, lab, lagged)
        _note_jacobian(branch_jacobians, log, i0, c, lab)
        return out

    def one_column(c, j, n, lab, lagged, solve_col, r_ref, J, cols):
        """The loop body of column ``j`` (step, opposite-step retry, step growth against the noise).  Writes
        ``J[:, j]``; returns ``(info, early)`` where ``early`` is the Jacobian's return value when the noise
        measurement failed."""
        h = model.spec(n, settings)["step0"]
        info = dict(name=n, attempts=[])
        kept = None             # the signed step of the column in J[:, j] (None: no column yet)
        for gi in range(settings.max_step_growths + 1):
            tj = c["theta"].copy()
            at_bound = False
            if tj[j] + h <= hi[j]:
                direction = 1.0
            elif tj[j] - h >= lo[j]:
                direction = -1.0
            else:
                # the step fits inside the bounds in neither direction: it is cut to the larger room and not grown
                # further (a parameter is never evaluated outside its bounds)
                up, down = hi[j] - tj[j], tj[j] - lo[j]
                direction, h, at_bound = (1.0, up, True) if up >= down else (-1.0, down, True)
                if not h > 0.0:
                    info["attempts"].append(dict(h=0.0, status="no room for a step inside the parameter bounds"))
                    break
            tj[j] += direction * h
            rj, why, extra_state = solve_col(c, tj, f"{lab}:col{j}")
            if rj is None and tj[j] - 2 * direction * h >= lo[j] \
                    and tj[j] - 2 * direction * h <= hi[j]:
                # the column solve failed: one retry with the opposite step (a backward difference); the
                # failure is recorded
                info["attempts"].append(dict(h=direction * h, status=why, retried_opposite=True))
                direction = -direction
                tj = c["theta"].copy()
                tj[j] += direction * h
                rj, why, extra_state = solve_col(c, tj, f"{lab}:col{j}:opp")
            if rj is None:
                info["attempts"].append(dict(h=direction * h, status=why))
                break
            if noise["norm"] is None:
                # the same measurement in both column modes: the starting state is that of a CONSISTENT solve
                # at the first column's step (in lagged mode that solve is made for this purpose; a lagged
                # column's state would make the noise -- and every threshold built on it -- depend on the mode)
                from_state, why_n = (extra_state[0] if not lagged else None), None
                if lagged:
                    _, why_n, es_c = column_solve(c, tj, f"{lab}:noise_state")
                    from_state = None if es_c is None else es_c[0]
                m = (measure_noise(c, from_state) if from_state is not None
                     else dict(status=f"noise starting state failed: {why_n}"))
                rec["noise"] = dict(status=m["status"], chi2=m.get("chi2"), norm=m.get("norm"),
                                    method="consistent re-solve of the first center's parameters from the "
                                           "state of a consistent solve at its first Jacobian column's step"
                                           + (" (made for the noise measurement: the columns are lagged)"
                                              if lagged else ""))
                if m["status"] != "ok" and settings.noise_retries > 0:
                    m = noise_retries(c, j, direction * h, m)
                if m["status"] != "ok":
                    return info, (None, dict(reason=f"noise measurement failed: {m['status']}", columns=cols))
                noise.update(chi2=m["chi2"], r=m["r"], norm=m["norm"])
            dr = rj - r_ref
            ok = np.linalg.norm(dr) >= settings.step_noise_factor * noise["norm"]
            info["attempts"].append(dict(h=direction * h, norm_dr=float(np.linalg.norm(dr)), ok=bool(ok)))
            if at_bound:
                info["attempts"][-1]["cut_to_bound"] = True
            J[:, j] = dr / (direction * h)
            kept = direction * h
            if ok or at_bound:
                break
            h *= settings.step_growth
        last = info["attempts"][-1]
        if last.get("status") and kept is not None:
            # a grown step failed after a smaller step gave a column (below the noise): that column is kept
            info["kept_smaller_step"] = dict(h=kept, failed_h=last.get("h"), failed_status=last["status"])
            info["final_h"] = kept
            info["noise_limited"] = True
            return info, None
        if last.get("status"):
            info["failed"] = last["status"]
        info["final_h"] = last.get("h")
        info["noise_limited"] = not last.get("ok", False)
        return info, None

    def _jacobian(c, lab, lagged=False):
        solve_col = lagged_column_solve if lagged else column_solve
        r_ref = c["r_data"]
        if lagged:
            # reference for the differences: the lagged solve at the center's own parameters
            r_ref, why, _ = lagged_column_solve(c, c["theta"].copy(), f"{lab}:lagref")
            if r_ref is None:
                return None, dict(reason=f"lagged reference solve failed: {why}", columns=[], column_kind="lagged")
        J = np.zeros((c["r_data"].size, len(names)))
        cols = []
        pre = bro["pre"] if (bro is not None and not lagged) else None
        for j, n in enumerate(names):
            if pre is not None and pre["center"] is c and pre["j"] == j:
                # jacobian_steps="broyden": this column was made at this center before its first step (with the
                # noise measurement); the same solves, not repeated
                J[:, j] = pre["col"]
                info, early = dict(pre["info"], made_before_first_step=True), None
            else:
                info, early = one_column(c, j, n, lab, lagged, solve_col, r_ref, J, cols)
            if early is not None:
                return early
            cols.append(info)
            if info.get("failed"):
                return None, dict(reason=f"column {n} failed: {info['failed']}", columns=cols,
                                  column_kind="lagged" if lagged else "consistent")
        out = dict(noise_norm=noise["norm"], noise_chi2=noise["chi2"],
                   noise_source="consistent re-solve (measured once)", columns=cols,
                   column_kind=("lagged single solves (geometry-dependent inputs of the center)" if lagged
                                else "consistent solves (no lagged inputs)"))
        return J, out

    def stall_diagnostics(c, Jf, jf_info, lab):
        """NON-DEFAULT diagnostic (``stall_diagnostics=True``), RECORD ONLY -- nothing here steers the fit, the stall
        stays a stall.  At the center ``c`` where no trial descended, with its consistent forward-difference Jacobian
        ``Jf``: (1) central-difference columns (each forward column averaged with a backward one, a consistent solve
        at the opposite of that column's own final signed step) and the stopping tests on them; (2) the noise of a
        consistent re-solve of this center from the first backward column's state, and the stopping tests on the
        forward columns read with that noise instead of the first measurement."""
        Jc, cols, ok, first_state = central_columns(c, Jf, jf_info, lab)
        out = dict(note="record only (stall_diagnostics): nothing here steers the fit", central_columns=cols,
                   column_kind="central differences of consistent solves: the forward columns of this center averaged "
                               "with backward columns at the opposite step")
        if ok:
            A_c, g_c = normal_eq(Jc)
            out["stopping_tests_central"] = stopping_tests(A_c, g_c, settings, noise["chi2"] or 0.0, rel_hist)
        if first_state is not None:
            m = measure_noise(c, first_state, f"{lab}:noise_record")
            out["noise_at_center"] = dict(status=m["status"], chi2=m.get("chi2"), norm=m.get("norm"),
                                          chi2_first_measurement=noise["chi2"], norm_first_measurement=noise["norm"])
            if m["status"] == "ok":
                A_f, g_f = normal_eq(Jf)
                out["stopping_tests_with_noise_at_center"] = stopping_tests(A_f, g_f, settings, m["chi2"], rel_hist)
        return out

    def central_columns(c, Jf, jf_info, lab, keep_forward_on_failure=False):
        """Central-difference columns at the center ``c`` from its consistent forward columns ``Jf``: each forward
        column averaged with a backward column, a consistent solve at the opposite of that column's own final signed
        step; a column whose opposite step leaves the bounds keeps its forward column.  Returns ``(Jc, columns,
        complete, first_backward_state)``; ``complete`` is False when a backward solve failed (the loop stops
        there), except with ``keep_forward_on_failure`` (``stall_central_columns``), where that column keeps its
        forward column, as one outside the bounds does, and the other columns are still made central."""
        Jc = np.array(Jf, dtype=float, copy=True)
        cols, first_state, ok = [], None, True
        for j, n in enumerate(names):
            col = (jf_info.get("columns") or [{}] * len(names))[j]
            hs = col.get("final_h")
            row = dict(name=n, forward_step=hs)
            if hs is None or not lo[j] <= c["theta"][j] - hs <= hi[j]:
                cols.append(dict(row, central=False, reason="no forward step or opposite step outside the bounds"))
                continue
            tj = c["theta"].copy()
            tj[j] -= hs
            rj, why, es = column_solve(c, tj, f"{lab}:col{j}:back")
            if rj is None:
                if keep_forward_on_failure:
                    cols.append(dict(row, central=False, reason=f"backward solve failed: {why}; forward column kept"))
                    continue
                cols.append(dict(row, central=False, reason=f"backward solve failed: {why}"))
                ok = False
                break
            if first_state is None:
                first_state = es[0]
            jb = (rj - c["r_data"]) / (-hs)
            Jc[:, j] = 0.5 * (Jf[:, j] + jb)
            nf = float(np.linalg.norm(Jf[:, j]))
            cols.append(dict(row, central=True, rel_change=(float(np.linalg.norm(Jc[:, j] - Jf[:, j])) / nf
                                                             if nf > 0 else None)))
        return Jc, cols, ok, first_state

    lam = settings.lm_lambda0
    fails = 0
    J = None
    jinfo = None
    J_consistent = False
    status = "max_iter"
    rel_hist = []
    stop = None
    lagged_steps = settings.jacobian_steps == "lagged"
    broyden = bro is not None
    step_scale = np.array([model.spec(n, settings)["step0"] for n in names]) if broyden else None

    def normal_eq(Jm):
        Ja = np.vstack((Jm, model.prior_jac(names, settings)))
        return Ja.T @ Ja, Ja.T @ center["r"]

    def broyden_fresh(Jm):
        # jacobian_steps="broyden": consistent columns were computed; they are the new step Jacobian
        bro.update(J=np.array(Jm, dtype=float, copy=True), age=0, n_fresh=bro["n_fresh"] + 1)
        if jacobian_box is not None:
            jacobian_box["out"] = dict(index=ref_index, names=list(names), J=bro["J"])

    def broyden_secant(c, trial_c):
        # jacobian_steps="broyden": rank-one update from a trial whose solve succeeded (accepted or rejected)
        if bro["J"] is None:
            return
        bro["J"] = broyden_update(bro["J"], trial_c["theta"] - c["theta"], trial_c["r_data"] - c["r_data"],
                                  step_scale)
        bro["n_updates"] += 1
        if jacobian_box is not None:
            jacobian_box["out"] = dict(index=ref_index, names=list(names), J=bro["J"])

    def broyden_first_column(c, lab):
        """jacobian_steps="broyden", a center with a step Jacobian before its first step: its consistent first column
        (which measures the noise, as the first column of the default does), kept for that center's consistent
        Jacobian.  Returns ``None`` or the failed Jacobian's ``(None, info)``."""
        Jt = np.zeros((c["r_data"].size, len(names)))
        info, early = one_column(c, 0, names[0], lab, False, column_solve, c["r_data"], Jt, [])
        if early is not None:
            return early
        if info.get("failed"):
            return None, dict(reason=f"column {names[0]} failed: {info['failed']}", columns=[info],
                              column_kind="consistent solves (no lagged inputs)")
        bro["pre"] = dict(center=c, j=0, col=Jt[:, 0].copy(), info=info)
        bro["J"][:, 0] = Jt[:, 0]
        return None

    if broyden and jacobian_box is not None:
        hin = jacobian_box.get("in")
        if hin is not None and hin.get("names") == list(names) and _same_index(hin.get("index"), ref_index):
            bro.update(J=np.array(hin["J"], dtype=float, copy=True), handed_over=True)

    for it in range(settings.max_iter):
        entry = dict(it=it, theta=center["theta"].tolist(), chi2=center["chi2"]["objective"])
        need_consistent = not (lagged_steps or broyden)
        if broyden:
            stop = None                         # only consistent-column tests are recorded as stopping tests
            why = broyden_refresh_reason(bro["J"] is not None, it, bro["age"], log[-1] if log else None, settings)
            if why is None and noise["norm"] is None:
                failed = broyden_first_column(center, f"{label}:it{it}")
                if failed is not None:
                    entry.update(jacobian=failed[1], status="jacobian_failed")
                    log.append(entry)
                    return finish("jacobian_failed", center, None)
            if why is None:
                A, g = normal_eq(bro["J"])
                stop_b = stopping_tests(A, g, settings, noise["chi2"] or 0.0, rel_hist)
                entry["stopping_tests_broyden"] = stop_b
                if stop_b.get("converged"):
                    why = "the stopping tests hold on the step Jacobian"
            if why is None:
                J, J_consistent = bro["J"], False
                jinfo = dict(column_kind="rank-one updated step Jacobian", age=bro["age"],
                             handed_over=bro["handed_over"], n_updates=bro["n_updates"])
                entry["jacobian_broyden"] = jinfo
                bro["age"] += 1
                bro["n_approx"] += 1
            else:
                need_consistent = True
                entry["jacobian_refresh"] = why
        elif lagged_steps:
            stop = None                         # only consistent-column tests are recorded as stopping tests
            Jl, jl_info = jacobian(center, f"{label}:it{it}:lag", lagged=True)
            entry["jacobian_lagged"] = jl_info
            if Jl is None:
                need_consistent = True          # a failed lagged column: this iteration uses consistent columns
            else:
                A, g = normal_eq(Jl)
                stop_l = stopping_tests(A, g, settings, noise["chi2"] or 0.0, rel_hist)
                entry["stopping_tests_lagged"] = stop_l
                if stop_l.get("converged"):
                    need_consistent = True      # convergence is decided on consistent columns only
                else:
                    J, jinfo, J_consistent = Jl, jl_info, False
        converged_now = False
        if need_consistent:
            J, jinfo = jacobian(center, f"{label}:it{it}")
            J_consistent = True
            entry["jacobian"] = jinfo
            if J is None:
                entry["status"] = "jacobian_failed"
                log.append(entry)
                return finish("jacobian_failed", center, None)
            if broyden:
                broyden_fresh(J)
            A, g = normal_eq(J)
            stop = stopping_tests(A, g, settings, noise["chi2"] or 0.0, rel_hist)
            entry["stopping_tests"] = stop
            converged_now = bool(stop.get("converged"))
        else:
            entry["jacobian"] = jinfo
        for attempt in range(3 if settings.stall_central_columns else 2):
            if converged_now:
                break
            accepted = False
            last_delta = None
            while not accepted:
                try:
                    delta, capped = lm_step(A, g, lam, cap)
                except np.linalg.LinAlgError:
                    lam *= settings.lm_up
                    continue
                tt = np.clip(center["theta"] + delta, lo, hi)
                step = tt - center["theta"]
                if last_delta is not None and np.allclose(step, last_delta, rtol=1e-6, atol=1e-12):
                    # the trust cap binds and the step did not change: raise lambda without a solve
                    lam *= settings.lm_up
                    if lam > settings.lm_lambda_max:
                        break
                    continue
                last_delta = step
                pred = float(-(g @ step) * 2.0 - step @ A @ step)       # predicted chi^2 decrease (quadratic model)
                trial, tres = evaluate(tt, center["snap"], f"{label}:it{it}:trial",
                                       ref_index=ref_index, start_geometry=center.get("geometry"))
                tr = dict(lam=lam, delta=step.tolist(), capped=bool(capped), predicted_dchi2=pred,
                          status=(tres.status if trial is None else "consistent"), passes=tres.passes,
                          chi2=(None if trial is None else trial["chi2"]["objective"]), wall_s=tres.wall_s,
                          columns=(("central" if jinfo and jinfo.get("central") else "consistent") if J_consistent
                                   else ("broyden" if broyden else "lagged")))
                # record only: the trial step's largest component in posterior sigma of this A (fit_brief)
                tr["step_sigma_max"] = _step_sigma_max(step, _posterior_sigma(A))
                entry.setdefault("trials", []).append(tr)
                if broyden and trial is not None:
                    broyden_secant(center, trial)
                if trial is None:
                    fails += 1
                    lam *= settings.lm_up
                    restore_center(center)
                    if fails >= settings.max_failed_trials:
                        log.append(entry)
                        if not J_consistent:        # the covariance is always from consistent columns
                            J, jinfo = jacobian(center, f"{label}:it{it}:cov")
                        # the status stays "failed_trials"; the record says whether the covariance Jacobian failed
                        rec["covariance_jacobian_failed"] = J is None
                        return finish("failed_trials", center, J, jinfo=jinfo)
                    continue
                dchi = center["chi2"]["objective"] - trial["chi2"]["objective"]
                tr["realized_dchi2"] = dchi
                tr["gain_ratio"] = dchi / pred if pred > 0 else None
                if dchi > settings.noise_factor * (noise["chi2"] or 0.0) and dchi > 0:
                    rel_hist.append(dchi / max(center["chi2"]["objective"], 1e-300))
                    center = trial
                    lam = max(lam * settings.lm_down, settings.lm_lambda_min)
                    accepted = True
                    entry.update(accepted=True, dchi2=dchi)
                else:
                    lam *= settings.lm_up
                    restore_center(center)
                    if lam > settings.lm_lambda_max:
                        break
            if not accepted and J_consistent and settings.stall_diagnostics and "stall_diagnostics" not in entry:
                # NON-DEFAULT diagnostic, record only: the stall is about to be declared; nothing here changes that
                entry["stall_diagnostics"] = stall_diagnostics(center, J, jinfo, f"{label}:it{it}:stall_diag")
            if not accepted and J_consistent and settings.stall_central_columns and "stall_central" not in entry:
                # NON-DEFAULT remedy (stall_central_columns): before the stall is declared, the same stopping tests
                # and, when they do not hold, the steps once more, on central columns of this center
                Jc, ccols, cok, _ = central_columns(center, J, jinfo, f"{label}:it{it}:central",
                                                    keep_forward_on_failure=True)
                entry["stall_central"] = dict(complete=bool(cok), columns=ccols, stopping_tests_forward=stop,
                                              n_forward_kept=sum(1 for x in ccols if not x.get("central")))
                if cok:
                    J = Jc
                    jinfo = dict(central=True, columns=ccols, forward_columns=jinfo,
                                 noise_norm=noise["norm"], noise_chi2=noise["chi2"],
                                 column_kind="central differences of consistent solves (stall_central_columns): the "
                                             "forward columns of this center averaged with backward columns at the "
                                             "opposite step")
                    if broyden:
                        broyden_fresh(J)
                    A, g = normal_eq(J)
                    stop = stopping_tests(A, g, settings, noise["chi2"] or 0.0, rel_hist)
                    entry["stopping_tests"] = stop
                    entry["stall_central"]["stopping_tests_central"] = stop
                    converged_now = bool(stop.get("converged"))
                    lam = settings.lm_lambda0
                    continue
            if accepted or J_consistent:
                break
            # no lagged step descended: before a stall is declared, the consistent columns decide (stopping
            # tests), and when they do not hold, the steps are retried with them
            J, jinfo = jacobian(center, f"{label}:it{it}:stall_check")
            J_consistent = True
            entry["jacobian_stall_check"] = jinfo
            if J is None:
                entry["status"] = "jacobian_failed"
                log.append(entry)
                return finish("jacobian_failed", center, None)
            if broyden:
                broyden_fresh(J)
            A, g = normal_eq(J)
            stop = stopping_tests(A, g, settings, noise["chi2"] or 0.0, rel_hist)
            entry["stopping_tests"] = stop
            converged_now = bool(stop.get("converged"))
            lam = settings.lm_lambda0
        if converged_now:
            entry["stop_rule"] = stop["criterion"]
            # final undamped Gauss-Newton step (the stopping test computed it): taken when it does not
            # raise chi^2 by more than the measured noise; the covariance is then evaluated at the new center
            try:
                dgn = -np.linalg.solve(A, g)
            except np.linalg.LinAlgError:
                dgn = np.zeros_like(g)
            tt = np.clip(center["theta"] + dgn, lo, hi)
            if settings.final_gn_step and np.any(tt != center["theta"]):
                trial, tres = evaluate(tt, center["snap"], f"{label}:it{it}:final_gn",
                                       ref_index=ref_index, start_geometry=center.get("geometry"))
                if broyden and trial is not None:
                    broyden_secant(center, trial)
                fin = dict(delta=(tt - center["theta"]).tolist(), status=(tres.status if trial is None else "consistent"),
                           chi2=None if trial is None else trial["chi2"]["objective"],
                           chi2_center=center["chi2"]["objective"],
                           chi2_change=(None if trial is None else
                                        trial["chi2"]["objective"] - center["chi2"]["objective"]))
                if trial is not None and trial["chi2"]["objective"] <= center["chi2"]["objective"] + \
                        settings.noise_factor * (noise["chi2"] or 0.0):
                    center = trial
                    fin["accepted"] = True
                else:
                    fin["accepted"] = False
                    restore_center(center)
                entry["final_gn_step"] = fin
            status = convergence_label(stop, entry.get("final_gn_step"))
            log.append(entry)
            break
        if not accepted:
            entry["note"] = (f"no trial decreased chi^2 by more than the measured noise up to lambda = "
                             f"{settings.lm_lambda_max:g}; stopping criteria NOT met")
            log.append(entry)
            status = "stalled_no_significant_descent"
            break
        log.append(entry)
    restore_center(center)
    # Laplace covariance from a FRESH Jacobian of consistent solves at the final, verified center (the
    # convergence test above already computed one at this center when it stopped there)
    if status in ("converged", "converged_within_noise") and J is not None and J_consistent and log \
            and log[-1].get("stopping_tests") is not None \
            and log[-1]["theta"] == center["theta"].tolist():
        Jf, jf_info = J, dict(jinfo, reused="Jacobian computed at the final center for the stopping test")
    elif defer_box is not None and status in CONVERGED_STATUSES:
        # FitSettings.anchor_follow_defer_final_jacobian (:func:`_follow_anchor`): the fresh final Jacobian is made
        # only if this fit is the one returned; until then the fit is returned with its center and chi^2 and without
        # a covariance.
        mark = (fm.n_solves, len(getattr(fm, "iteration_log", None) or []), time.perf_counter())
        stop_final = stop

        def complete():
            here = (fm.n_solves, len(getattr(fm, "iteration_log", None) or []), time.perf_counter())
            restore_center(center)
            Jf, jf_info = jacobian(center, f"{label}:final")
            restore_center(center)
            if broyden and Jf is not None:
                broyden_fresh(Jf)
            extra = _final_extra(center, fm, ms, kin)
            extra["final_jacobian"] = jf_info
            extra["final_stopping_tests"] = stop_final
            done = finish(status if Jf is not None else status + "_no_final_jacobian", center, Jf, extra,
                          jinfo=jf_info, segments=(mark, here))
            done.record["center"] = center
            return done

        defer_box["complete"] = complete
        nan_cov = np.full((len(names), len(names)), np.nan)
        return FitResult(status=status, params=model.to_params(center["theta"], names, base), free=names, theta=center["theta"].copy(),
                         sigma=np.full(len(names), np.nan), covariance=nan_cov, chi2=center["chi2"],
                         record=dict(center=center, label=label, status=status,
                                     final_jacobian=dict(deferred=True, note="computed only if this fit is returned "
                                                                             "(anchor_follow_defer_final_jacobian)"),
                                     # the fit's iterations in brief, kept by the moving target for every fit (a
                                     # record only: the full record of a fit that is not returned is never made)
                                     fit_brief=fit_brief(status, log, rec.get("noise"), stop),
                                     # the measured noise, read by the significance keep rule of the moving target
                                     **({"noise": rec["noise"]} if settings.anchor_keep_rule == "significance"
                                        and "noise" in rec else {}),
                                     # the "auto" ramp rule's choice, read by the moving target (decided once)
                                     **({"ramp": rec["ramp"]} if settings.ramp_rule == "auto"
                                        and "ramp" in rec else {}),
                                     # a fit with a supplied state (:func:`_follow_anchor`): the solved boundary's
                                     # displacement at the center, read by the keep rule's record as the full record's
                                     # ``boundary`` is (no solve)
                                     **({"boundary": fm.boundary_distance()} if defer_box.get("with_boundary")
                                        else {})))
    else:
        Jf, jf_info = jacobian(center, f"{label}:final")
        if broyden and Jf is not None:
            broyden_fresh(Jf)
    restore_center(center)
    extra = _final_extra(center, fm, ms, kin)
    extra["final_jacobian"] = jf_info
    extra["final_stopping_tests"] = stop
    out = finish(status if Jf is not None else status + "_no_final_jacobian", center, Jf, extra, jinfo=jf_info)
    out.record["center"] = center
    return out


def _ip_parameter(names, groups, ms, settings):
    """Add ``ip_rel`` to the parameter list when the Ip target is fitted (``settings.ip_target``); returns the
    record of what was done.  The parameter has no prior row: its datum is the Ip measurement row of the fit
    groups (one datum, one parameter).  Without an Ip row in the fit groups the target stays at the measured
    value (recorded)."""
    if settings.ip_target == "measured":
        return dict(mode="measured", note="Ip target held at the measured value (ip_target='measured')")
    if "ip" not in groups:
        if "ip_rel" in names:
            raise ValueError("ip_rel is free but the fit groups have no Ip measurement row to constrain it")
        return dict(mode="measured", note="no Ip measurement row in the fit groups: the Ip target is held at the "
                                          "measured value")
    if "ip_rel" not in names:
        names.append("ip_rel")
    g = ms.groups["ip"]
    return dict(mode="fitted", parameter="ip_rel",
                rule="Ip target = measured Ip x (1 + ip_rel); ip_rel has no prior row, its datum is the Ip "
                     "measurement row with its own sigma",
                sigma_model=g.meta.get("sigma_model_id", g.meta.get("sigma_model")))


def correction_prior_sigmas(settings):
    """The prior sigma of each current-correction amplitude under ``settings`` (None where there is no prior row)."""
    return [_spec(f"a_corr_{k}", settings)["prior"][1] for k in range(_cm.N_CORRECTIONS)]


def _correction_effect_record(center, kin, src, cfg, settings):
    """``record["correction_core_effect"]`` (:func:`.current_model.correction_core_effect`; a record only): the
    steady re-evaluation at the final center."""
    if center is None or center["res"].assembly is None:
        return dict(computed=False, reason="no consistent center")
    if not {"params", "ip"} <= set(center["res"].assembly):
        return dict(computed=False, reason="the center's assembly carries no parameters or Ip target")
    try:
        return _cm.steady_correction_effect(center["res"].lag, center["res"].assembly, kin, src, cfg,
                                            correction_prior_sigmas(settings))
    except RECORD_ERRORS as exc:          # a numerical failure of the steady re-evaluation; other errors raise
        return dict(computed=False, reason=f"{type(exc).__name__}: {exc}"[:300])


def _inner_dof_record(fm, groups):
    """The forward model's inner (coil) degrees of freedom on the data rows of ``groups`` (``fm.inner_dof``), or
    zero with the reason when the forward model does not provide them."""
    get = getattr(fm, "inner_dof", None)
    if get is None:
        return dict(data=0.0, note="forward model provides no inner degrees of freedom")
    d = get()
    if d is None:
        return dict(data=0.0, note="no data rows in the forward solve (generation mode)")
    return dict(data=float(fm.inner_dof_data(groups)), by_kind=d["by_kind"], n_rows=d["n_rows"],
                n_unknowns=d["n_unknowns"], rank=d["rank"], condition=d["condition"], method=d["method"])


def headline_summary(tab, ms, coil_roles):
    """Per-group ``{chi2, n, chi2_per_n}`` of a score table and their ``total``, with the coils the source left
    free (role ``"free"``: no measurement constraint in the solve) taken OUT of ``pf_current`` and of the total
    and reported apart as ``pf_current_free`` (with the coil names): their residuals are a cross-check, not part
    of the headline all-channels score."""
    out = {k: dict(chi2=v[0], n=v[1], chi2_per_n=v[2]) for k, v in chi2_under_sigma_convention(tab).items()}
    if "pf_current" not in tab.model or "pf_current" not in ms.groups:
        return out
    grp = ms.groups["pf_current"]
    used = tab.used("pf_current")
    names = coil_names(grp)
    lab = [names[i] for i in np.nonzero(used)[0]]
    r = np.asarray(tab.residual("pf_current"), float)
    free = np.array([coil_roles.get(n, "free") == "free" for n in lab], dtype=bool)
    c_free, n_free = float(np.sum(r[free] ** 2)), int(free.sum())
    out["pf_current_free"] = dict(chi2=c_free, n=n_free, chi2_per_n=(c_free / n_free if n_free else float("nan")),
                                  coils=[n for n, f in zip(lab, free) if f],
                                  note="coils without a measurement constraint in the solve (free); not in the total")
    pc = out["pf_current"]
    c_pf, n_pf = pc["chi2"] - c_free, pc["n"] - n_free
    out["pf_current"] = dict(chi2=c_pf, n=n_pf, chi2_per_n=(c_pf / n_pf if n_pf else float("nan")))
    t = out["total"]
    c_t, n_t = t["chi2"] - c_free, t["n"] - n_free
    out["total"] = dict(chi2=c_t, n=n_t, chi2_per_n=(c_t / n_t if n_t else float("nan")))
    return out


#: REPORTING level of a fitted coil's current residual [sigma] (:func:`coil_residual_record`): a plain flag for the
#: reader where the magnitude of a coil's normalized residual reaches it.  Not an acceptance criterion; nothing reads
#: it and it steers nothing.
COIL_RESIDUAL_REPORT_LEVEL = 3.0


def coil_residual_record(tab, ms, coil_roles):
    """How far the solve left the coils that carry a measurement constraint from their measured currents.

    The coil currents are not parameters of the fit: the forward solve's least squares chooses them against the
    magnetics, the measured currents and the boundary anchor rows together (:mod:`.forward`), so a coil that
    ends well away from its measurement says those rows disagree.  Per coil with a role other than ``"free"``
    (held and fitted, ``coils_counted``): the normalized residual ``w (model - measured) / sigma``; over them the rms,
    the largest magnitude with its coil, and the coils at or above :data:`COIL_RESIDUAL_REPORT_LEVEL`.  Held coils are
    pinned to their measurement (within the held half-width), so their residual is near zero by construction and
    lowers that rms; ``fitted`` gives ``n``, ``rms_sigma`` and the largest magnitude over the fitted coils alone (the
    coils whose measurement rows enter the solve's least squares and the fit's residual).  A record only: nothing
    reads it."""
    if tab is None or ms is None or "pf_current" not in getattr(tab, "model", {}) or "pf_current" not in ms.groups:
        return dict(available=False, note="no scored pf_current group")
    grp = ms.groups["pf_current"]
    used = tab.used("pf_current")
    names = coil_names(grp)
    lab = [names[i] for i in np.nonzero(used)[0]]
    r = np.asarray(tab.residual("pf_current"), float)
    keep = np.array([coil_roles.get(n, "free") != "free" for n in lab], dtype=bool)
    lab, r = [n for n, k in zip(lab, keep) if k], r[keep]
    if not r.size:
        return dict(available=False, note="no coil with a measurement constraint in the solve")
    i = int(np.argmax(np.abs(r)))
    lvl = COIL_RESIDUAL_REPORT_LEVEL
    flags = [dict(coil=n, residual_sigma=float(v)) for n, v in zip(lab, r) if abs(v) >= lvl]
    fit_m = np.array([coil_roles.get(n) == "fitted" for n in lab], dtype=bool)
    rf, lf = r[fit_m], [n for n, k in zip(lab, fit_m) if k]
    jf = int(np.argmax(np.abs(rf))) if rf.size else None
    fitted = dict(n=int(rf.size), rms_sigma=(float(np.sqrt(np.mean(rf ** 2))) if rf.size else None),
                  max_abs_sigma=(float(abs(rf[jf])) if rf.size else None), max_coil=(lf[jf] if rf.size else None))
    return dict(available=True, coils_counted="held and fitted", fitted=fitted,
                n=int(r.size), rms_sigma=float(np.sqrt(np.mean(r ** 2))),
                max_abs_sigma=float(abs(r[i])), max_coil=lab[i], max_residual_sigma=float(r[i]),
                residual_sigma={n: float(v) for n, v in zip(lab, r)},
                report_level_sigma=lvl, flags=flags, flagged=bool(flags),
                sign="model - measured",
                note="a record for the reader: the reporting level is not an acceptance criterion and steers nothing")


def ip_record(tab, ms, params, fitted):
    """Measured, fitted (the solved equilibrium's Ip) and ``(measured - fitted)/sigma`` of the plasma current,
    with the target rule (``fitted``: ``ip_rel`` was a fit parameter)."""
    g = ms.groups.get("ip") if ms is not None else None
    if g is None:
        return dict(available=False, note="no Ip group in the measurement set")
    meas, sig = float(np.asarray(g.measured, float)[0]), float(np.asarray(g.sigma, float)[0])
    model = None
    if tab is not None and "ip" in getattr(tab, "model", {}):
        mv = np.asarray(tab.model["ip"], float)
        model = float(mv[0]) if mv.size and np.isfinite(mv[0]) else None
    rel = float(_cm.full_params(params).get("ip_rel", 0.0))
    return dict(available=True, measured_A=meas, sigma_A=sig, fitted_A=model, ip_rel=rel, ip_target_fitted=bool(fitted),
                pull_measured_minus_fitted_sigma=(None if model is None or not sig > 0 else (meas - model) / sig))


def _final_extra(center, fm, ms, kin=None):
    asm = center["res"].assembly
    return dict(final_center=dict(passes=center["res"].passes, passes_record=center["res"].record.get("passes"),
                                  stats=stats_record(center["res"].solve.stats), solve_status=center["res"].solve.status,
                                  verification=center["res"].solve.record["policy"].get("verification"),
                                  q_check=center["res"].record.get("q_check"),
                                  **{k: center["res"].record[k] for k in ("merge_hold",) if k in center["res"].record}),
                assembly=dict({k: v for k, v in asm.items() if k != "state"}),
                constraints=constraints_table(center["all_tab"], ms, list(center["all_tab"].model)),
                chi2_detail=center["chi2"], boundary=fm.boundary_distance(),
                coil_currents=_coil_currents(fm, center["res"].solve),
                radial_coordinate=_radial_coordinate(fm, kin),
                q_axis=q_axis_record(fm.gs),
                pressure_frames=pressure_frames_record(center["res"].solve, fm),
                pressure_factor=asm.get("pressure_factor"),
                excluded_channels={k: v for k, v in center["all_tab"].excluded.items()},
                score_notes=list(center["all_tab"].notes))


def _coil_currents(fm, solve):
    """The forward model's coil-current record of the present state (:meth:`.forward.ForwardModel.
    coil_current_record`: the VSC current and each VSC coil's own current and total); a record only."""
    get = getattr(fm, "coil_current_record", None)
    if get is None:
        return dict(computed=False, reason="the forward model has no coil-current record")
    return get(solve)


def _radial_coordinate(fm, kin):
    """The radial-coordinate record of the present state (:meth:`.forward.ForwardModel.midplane_radius_record`)
    against the producing equilibrium's midplane table carried by the kinetic inputs, when supplied; a record only."""
    get = getattr(fm, "midplane_radius_record", None)
    if get is None:
        return dict(computed=False, reason="the forward model has no radial-coordinate record")
    return get(getattr(kin, "midplane_radius", None))


def pressure_frames_record(solve, fm):
    """RECORD that steers nothing: the stored energy, the betas and the axis pressure of a solved state in BOTH
    pressure frames (:func:`.pressure.pressure_frames`).

    The solver's own numbers (``stats``) count the pressure above its boundary value only; with the default
    ``separatrix_pressure="offset"`` the kinetic pressure at psi_N = 1 (``p_sep``) is added back in the full frame
    (W_MHD + 1.5 p_sep V).  A comparison with another code's stored energy, or with a diamagnetic measurement, must use
    the full frame.  Under ``"legacy"`` no offset was applied and both frames are the solver's.  ``computed`` is False,
    with the reason, when the solve carries no statistics or no boundary pressure."""
    stats = getattr(solve, "stats", None) or {}
    p_sep = (getattr(solve, "record", None) or {}).get("p_sep")
    mode = getattr(getattr(fm, "settings", None), "separatrix_pressure", None)
    if p_sep is None or "vol" not in stats or "W_MHD" not in stats:
        return dict(computed=False, reason="the solve carries no boundary pressure, volume or stored energy")
    applied = 0.0 if mode == "legacy" else float(p_sep)
    try:
        out = _pressure.pressure_frames(stats, applied)
    except ValueError as exc:
        return dict(computed=False, reason=str(exc)[:200])
    return dict(out, computed=True, separatrix_pressure=mode, p_sep_kinetic=float(p_sep))

