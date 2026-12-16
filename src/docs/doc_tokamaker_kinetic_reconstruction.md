Kinetic equilibrium reconstruction in TokaMaker     {#doc_tokamaker_kinetic_reconstruction}
================

[TOC]

The \ref OpenFUSIONToolkit.TokaMaker.reconstruction.kinetic_reconstruction "kinetic_reconstruction" class fits one
time slice of a tokamak discharge: it finds the free-boundary equilibrium whose current profile follows from a
current model driven by the measured kinetic profiles, and whose magnetic signals best match the measurements. It
sits beside the \ref OpenFUSIONToolkit.TokaMaker.reconstruction.reconstruction "reconstruction" class (whose
constraint types are described in \ref doc_tokamaker_recon_constraints) and is a thin layer over the helper package
`OpenFUSIONToolkit.TokaMaker.kinetic`, which holds the measurement containers, the synthetic diagnostics, the
current model, the anchored forward solve and the fit. The class adds no computation of its own: a fit through it
gives exactly the result of calling `kinetic.fit.reconstruct` with the same inputs.

An example on a synthetic DIII-D-like case is \ref doc_tMaker_DIIID_ex7.

**What the example does and does not demonstrate.** The example makes its own slice: the "measurements" are
evaluated, with Gaussian noise of their stated uncertainties, on an equilibrium computed by the same current model
the fit uses (default model, \f$ s_{bs} = 1 \f$, analytic L-mode profiles, no driven current or fast ions), with
made-up sensor and MSE geometry, on the public DIII-D-like mesh of the examples and tests (`DIIID_mesh.h5`, 34,660
cells, element order 2; a coarse mesh that does not resolve an H-mode pedestal). It shows the inputs the class
needs, one run, the fit record and a comparison with the known truth, and it serves as a regression case. It is
not a physics validation: the model cannot be wrong for its own synthetic data, so the example says nothing about
model error on a real discharge, about a finer mesh, or about real diagnostics. It frees the bootstrap multiplier
\f$ s_{bs} \f$ (with `ip_rel`), started deliberately wrong, so that one recovered parameter is easy to see; the
default free set, used when `FitSettings()` is passed, is the correction amplitudes `a_corr` and the pressure factor
`s_press` (with `ip_rel`).

## What is solved for, and from which data
The unknowns are a few physical parameters of the current model (table below), not free coefficients of
\f$ F F' \f$ and \f$ P' \f$. For each trial value the current model and the free-boundary solve are iterated to
consistency ("consistent solve"), and the parameters are found as the maximum a posteriori (MAP) point of

\f[ \chi^2 = \sum_i \left( \frac{m_i - v_i}{\sigma_i} \right)^2 + \sum_j \left( \frac{\theta_j - \mu_j}{s_j} \right)^2 \f]

over the valid channels, with the modeled signal \f$ m_i \f$, the measured value \f$ v_i \f$ and its uncertainty
\f$ \sigma_i \f$, and a Gaussian prior \f$ (\mu_j, s_j) \f$ per free parameter. A channel is left out by marking it
invalid (`valid=False`); `kinetic.interfaces.ConstraintGroup` refuses a valid channel without a finite value and a
finite \f$ \sigma > 0 \f$, and any weight other than 1 on a valid channel. The minimum is found by Levenberg-Marquardt
with forward-difference Jacobian columns, each a full consistent solve. The fit stops only through stated tests on a
fresh Jacobian (the undamped Gauss-Newton step below 0.1 posterior standard deviations, or the predicted decrease
below a floor set by the measured solver noise, or small relative decreases); the uncertainties are the Laplace
covariance at the final point. By default (`jacobian_steps="broyden"`) the steps between fresh Jacobians reuse the
last fresh Jacobian with rank-one secant (Broyden) updates, so fewer columns are solved; the stopping tests, the
status and the covariance still use fresh finite-difference Jacobians at that point, and
`FitSettings(jacobian_steps="consistent")` turns the reuse off (a fresh Jacobian at every step). Every prior, bound,
step rule and stopping test is a field of `kinetic.fit.FitSettings` and is written to the fit record.

The rows of \f$ \chi^2 \f$ (groups of `kinetic.interfaces.MeasurementSet`, named after the IMAS data dictionary):

| Group | Rows used in the fit |
|---|---|
| `flux_loop` | every valid flux loop on the mesh; the solve takes them in the absolute gauge, so the group must state it (`meta['absolute_offset']` and `meta['coils_form']`; the IMAS adapter sets `'absolute'` and 0); the score compares them in the stored form (absolute, or relative to `meta['flux_reference']`) |
| `bpol_probe` | every valid poloidal-field probe, length-averaged when the probe has a length |
| `pf_current` | coils with the role `'fitted'` (their total current, including the vertical stability coil share); `'held'` coils are fixed at their measurement, `'free'` coils are unconstrained. Roles come from `coil_roles` or the group's `meta['coil_roles']`; a coil with a measurement but no role is refused, a coil of the mesh with neither is free (the adapters require a role for every coil channel). Coil names are `geometry['coil_names']`, else the channel labels |
| `ip` | the plasma current |
| `mse` | MSE chords, only when the group is declared E_r-corrected (`meta['er_corrected']`) |

These are the fit's groups (`FitSettings.fit_groups`); the fit scores and records only them. Other groups of the
set (Thomson scattering, diamagnetic flux) are neither fitted nor scored by the fit; `kinetic.score.score` scores
them on any solved equilibrium.

How held coils are counted. A coil with the role `'held'` (for example the E-coils with `e_coil_role="held"`) is
fixed at its measured current in the solve, so it is not a data row of the fit: it is not in `chi2["n_data"]`, not
in the coil rows of the inner degrees of freedom (`chi2["inner_dof_record"]["n_rows"]["fitted_coil"]`), not in
`chi2["dof"]` (= `n_data` - `n_params` - `inner_dof` - `dof_anchor_boundary`) and not in
`chi2["fit_groups"]["pf_current"]`, which sums the fitted coils only. The descriptive all-channels table
`chi2["scored_all"]` does include held coils: its `pf_current` and `total` entries count them, with residuals near
zero by construction, and `chi2["scored_all_dof"]["n_channels"]` counts them as channels. For example, with 40 flux
loops, 67 probes, 18 fitted F-coils, 6 held E-coils, the plasma current and 15 MSE chords, `n_data` is 141 and
`scored_all["total"]["n"]` is 147. `record["coil_residuals"]` lists held and fitted coils (`coils_counted`).

The free-boundary solve of each pass ("anchored forward solve", `kinetic.forward.ForwardModel`) takes the model's
\f$ \langle j_\phi \rangle \f$ and pressure as TokaMaker `jphi-linterp` and `linterp` profiles and fits the coil
currents in the same solve to the flux loops, probes and coil measurements, plus isoflux rows on a supplied
boundary outline (the anchor, from a prior magnetic equilibrium). A solve counts as converged only when the solver
converged and a warm re-solve reproduces the magnetic axis within 0.5 mm and \f$ q_0 \f$, \f$ l_i(3) \f$ and the
plasma current within \f$ 10^{-3} \f$.

## The current model in brief
On the geometry of the current equilibrium,

\f[ \langle \mathbf{J}\cdot\mathbf{B} \rangle = \sigma_{neo} \langle \mathbf{E}\cdot\mathbf{B} \rangle
    + s_{bs} \langle \mathbf{J}\cdot\mathbf{B} \rangle_{BS} + s_{cd} \langle \mathbf{J}\cdot\mathbf{B} \rangle_{CD}
    + \sum_k a_k g_k(\rho) \f]

converted to the plain surface average \f$ \langle j_\phi \rangle \f$ by the Grad-Shafranov identity (see
\ref doc_tokamaker_current_conventions), and \f$ p = p_{thermal}(n_e, T_e, n_i, T_i, n_{imp}) + s_{pf}\, p_{fast} \f$.

- Ohmic part: the steady state of the flux-diffusion equation with the plasma current as boundary condition and
  the neoclassical conductivity (Redl 2021) of the kinetic profiles.
- Core: by default the time-averaged state with a resistive q floor at 1 (where the steady state's \f$ q \f$ on
  axis falls below the floor, the resistivity in a central region is flattened until \f$ q \ge 1 \f$). What the
  floor did is recorded.
- Ramp-up term (`FitSettings.ramp_rule`, default `"auto"`): while the plasma current rises, the ohmic current is
  not yet relaxed; it is peaked toward the edge. The term models this as the self-similar response of an
  inductive current growing as \f$ e^{s t} \f$ with the conductivity and geometry frozen
  (`kinetic.current_model.ramp_term`): the ohmic current of the model's steady state times
  \f$ f_s / \langle f_s \rangle - 1 \f$, with \f$ f_s \f$ the loop-voltage shape of that growth, solved in the
  diffusion solver's own finite-volume form. It carries zero net current, so \f$ I_p \f$ and the steady loop
  voltage are unchanged, and it is added after the q floor like the corrections. The rate is not fitted: at the
  first center the fit forms \f$ s_{meas} = (d|I_p|/dt) / I_{ind} \f$ from the measured rate of change of the
  plasma current at the slice (`FitSettings.ramp_measure`, supplied by a front end; the DIII-D front end takes the
  central difference of the EFIT run's measured \f$ I_p \f$ over the neighboring stored times) and the inductive
  current of the model, and holds it for the whole reconstruction (moves of the anchor target included). Under
  `"auto"` the term is on (the `"held"` fit) when \f$ s_{meas} \f$ exceeds `RAMP_AUTO_MIN_RATE` = 0.3/s, and off
  otherwise: for a flat, falling or slowly rising current, and when no measured rate is available, the fit is the
  `"off"` fit bit for bit, with the reason recorded. `ramp_rule="off"` never uses the term; `"held"` always uses it at
  the measured rate. `record["ramp"]` states the rule, \f$ s_{meas} \f$, the threshold,
  the choice and its reason, and a lagged rate over the measured history as a record only. Without a front end
  that supplies `ramp_measure` (for example the generic entry point), `"auto"` gives the `"off"` fit.
- Bootstrap current: Redl 2021, evaluated by TokaMaker's own bootstrap evaluation, multiplier \f$ s_{bs} \f$.
- Driven current and fast-ion pressure: the fit takes them as arrays (`kinetic.current_model.SourceProfiles`) and
  does not compute them itself. They come from a transport code or from the built-in neutral-beam model of
  `TokaMaker.sources` (`SimpleBeamModel`; beam-driven current with `compute_nbcd=True`). That model flags its
  driven current as not validated: `sources.to_source_profiles` passes a flagged driven current only with a stated
  reason (`acknowledge=...`, otherwise it raises), and the flag and the reason travel with the arrays
  (`SourceProfiles.convention["not_validated_acknowledged"]` and `["acknowledgement"]`).
- Corrections: three smooth (\f$ C^\infty \f$ across the poloidal plane) zero-net-current adjacent zone-transfer
  dipoles \f$ g_k \f$ (\f$ k = 0, 1, 2 \f$) constructed from the first four degree-4 Bernstein polynomials in
  \f$ u = \rho_{tor,norm}^2 \f$, \f$ B_{m,4}(u) = \binom{4}{m} u^m (1 - u)^{4 - m} \f$ (\f$ m = 0, 1, 2, 3 \f$, peaks
  at \f$ \rho_{tor,norm} \in \{0,\, 0.5,\, \sqrt{0.5},\, \sqrt{0.75}\} \f$, all vanishing at \f$ u = 1 \f$).
  Vanishing at the separatrix does not keep the outer dipole out of the pedestal: \f$ B_{3,4} = 4 u^3 (1 - u) \f$
  goes to zero only linearly in \f$ 1 - u \f$ (68 % of its peak at \f$ \rho_{tor,norm} = 0.95 \f$), so the outer
  dipole (\f$ k = 2 \f$) changes the current in the pedestal region and can change the height of the edge
  bootstrap-current peak of the fitted \f$ \langle j_\phi \rangle \f$ (by a few percent per prior sigma on the
  validation slices; its position barely moves). Each dipole \f$ g_k \f$ transfers current between lobe
  \f$ k + 1 \f$ and lobe \f$ k \f$ and is normalized to zero net current (\f$ \mathcal{I}[g_k] = 0 \f$) and unit
  moved current \f$ \frac{1}{2}\mathcal{I}[|g_k|] = |I_p| \f$ on the cell midpoints and outer-layer samples of the
  diffusion grid, so each amplitude \f$ a_k \f$ is the signed fraction of \f$ I_p \f$ moved inward from lobe
  \f$ k + 1 \f$ into lobe \f$ k \f$ (linear in \f$ a_k \f$). The solver interpolates the shapes onto its own cells,
  so the net current it sees is small but not zero (at most \f$ 3 \times 10^{-5} \f$ of the moved current on the
  package's test geometry); to that accuracy a dipole leaves the steady loop voltage and the ohmic background
  current unchanged. The prior is \f$ N(0,\, 0.02\, I_p) \f$ on each dipole's moved current, the same width for
  all three dipoles. Because \f$ g_k \f$ is a polynomial in \f$ \rho_{tor,norm}^2 \f$, its radial derivative
  vanishes on the magnetic axis (\f$ dg_k / d\psi_N \f$ finite at \f$ \psi_N = 0 \f$) for both signs of \f$ a_k \f$, and
  \f$ g_1(0) = g_2(0) = 0 \f$. Every result records the amplitudes' prior chi-squared
  \f$ \sum_k (a_k / \sigma_k)^2 \f$, the largest \f$ |a_k| / \sigma_k \f$ and a diagnostic flag when the chi-squared
  exceeds `CurrentModelSettings.corr_prior_flag_level` (default 50, provisional) in
  `record["correction_core_effect"]["prior_flag"]`: corrections far outside their priors mean the model does not
  represent the measured current profile (for example one that has not yet relaxed early in a discharge). The flag
  steers nothing and is not an acceptance criterion.

| Parameter | Meaning | Prior (mean, sigma) |
|---|---|---|
| `a_corr` | the correction amplitudes (free by default) | (0, 0.02) |
| `s_press` | pressure factor: the pressure of the force balance is `s_press` times the kinetic pressure (thermal plus scaled fast-ion); the profiles, bootstrap current and conductivity are not scaled (free by default; recorded as `pressure_factor`, flagged outside 0.9 to 1.1) | (1, 0.10), provisional |
| `ip_rel` | plasma-current target relative to the measured \f$ I_p \f$ (joins automatically, `ip_target='fitted'`) | none; its datum is the \f$ I_p \f$ row |
| `s_bs` | bootstrap multiplier | (1, 0.5) |
| `s_cd` | driven-current multiplier | (1, 0.25) |
| `s_pfast` | fast-ion pressure multiplier | (1, 0.2) |
| `s_temp` | temperature factor on \f$ T_e \f$ and \f$ T_i \f$ (thermal pressure, bootstrap current and conductivity follow) | (1, 0.10) |

The default free set is `FitSettings.free = ('a_corr', 's_press')`, with `ip_rel` joining as above.

**Moving anchor target (on by default).** After the fit with the supplied outline as the anchor target, every
point of the target moves to the solved boundary (a full step, `anchor_follow_fraction` = 1.0; a value below 1
moves it that fraction of the way) and the fit is repeated from the previous result, at most `anchor_follow_max_steps` = 8 moves.
The moves start after a first fit that converged and, by default, also after one that stalled
(`stalled_no_significant_descent`, which is not converged): `anchor_follow_after` = ('converged',
'converged_within_noise', 'stalled_no_significant_descent'); `'max_iter'` may be added, and
`anchor_follow_after=('converged', 'converged_within_noise')` starts them only after a converged first fit. A move is
kept only if the refit converges and the fall of the fitted groups' \f$ \chi^2 \f$ exceeds both the measured \f$ \chi^2 \f$ noise and
\f$ s^2 Q_{0.95}(k) \f$, the 95 % quantile of \f$ \chi^2 \f$ with \f$ k \f$ degrees of freedom scaled by the fit's
\f$ \chi^2 \f$ per degree of freedom, where \f$ k \f$ is the share of the coil freedom held by the anchor that the
move releases to the data (`anchor_keep_rule='significance'`, level `anchor_keep_alpha` = 0.05); the kept moves'
\f$ k \f$ is subtracted from the reported degrees of freedom (`chi2['dof_anchor_boundary']`), and the covariance does
not include the target's dependence on the parameters (stated in the record). `anchor_keep_rule='any_decrease'`
keeps a move on any fall of that \f$ \chi^2 \f$. A move whose refit does not end converged (it stalled, failed its
initial consistency check, or ended in any other status) is not kept for a solver reason, not on the data; the step
then records the refit's status, its \f$ \chi^2 \f$, the fall, the threshold the rule gives a converged refit and
whether the fall exceeded it (`anchor_follow['steps'][k]['solver_drop']`), and the flag
`record['flags']['anchor_move_dropped_solver']` names the step (the DIII-D front end repeats it as
`fit.record['anchor_move_dropped_solver']`); the record steers nothing. By default each point moves along the ray from the solved magnetic
axis (`anchor_move_geometry='ray'`); `'normal'` moves it along the target's local outward normal to a crossing on the
plasma side of the X-points within a window, caps each point's move, and treats the points near an active X-point
as set by `anchor_xpoint_points` (`'move'`, `'hold'` at the outline, or `'drop'` their isoflux rows, with the
remaining rows' weight raised so that the anchor's total weight is unchanged). The anchor's total weight never
changes, the supplied outline stays the reference of every boundary record, and every step is in the record
(`anchor_follow`). Per-move diagnostics that steer nothing are in `anchor_follow['move_diagnostics']`: for the first
fit and each move tried, the solves and wall time of that fit and its summary (\f$ l_i \f$, \f$ q_{95} \f$, the
closed-form axis \f$ q \f$, the pressure factor, the free parameters, the fitted groups' \f$ \chi^2 \f$ in all and by
group), and for a move the target's points before and after it and the solved boundary points it went toward. `FitSettings(anchor_follow=False)` gives the fit of the supplied outline alone. By default the final covariance Jacobian is computed only for
the fit that is returned (`anchor_follow_defer_final_jacobian`, a run-time option); the returned fit is the same as
without it except when an earlier kept fit's final Jacobian would fail while a later one succeeds, which the record
states. When no move is kept, the first fit is returned with its own status; a stalled first fit then stays
`stalled_no_significant_descent`, after the solves of the moves tried. The record `anchor_follow['first_fit']` states
the first fit's status, whether the moves could start and how many were tried. A fit whose first fit converges is the
same for every value of `anchor_follow_after`. Each step of `anchor_follow['steps']`, the first fit included and
whether the move was kept or not, also carries `fit_brief`: the fit's status, its noise measurement, the stopping
tests that ended it and, per iteration, the stopping tests in brief and every Levenberg-Marquardt trial (damping,
predicted and realized \f$ \chi^2 \f$ change, step size in posterior sigma). It is a record only and steers nothing.

**Stated assumptions.**
- Steady state: the ohmic current is the relaxed (steady-state) response; the slice carries no current history,
  apart from the ramp-up term above (a rising current's self-similar response at the measured rate).
- The kinetic profiles, \f$ Z_{eff} \f$ and the supplied sources are inputs, not fitted (only their multipliers).
- Fixed axisymmetric equilibrium, isotropic pressure (the fast-ion pressure enters as \f$ (p_\parallel + 2 p_\perp)/3 \f$).
- Either direction of the plasma current and of the toroidal field (see "Current and field directions" under
  Conventions).

**Opt-in items, not validated.** Lagged Jacobian columns (`jacobian_steps="lagged"`), the noise retry and stall
diagnostics of the fit, a finite-element order of 3 or 4 (`ForwardSettings.order`, default 2), one point count for every profile grid
(`CurrentModelSettings.profile_points`, default None: each grid its own value), and any driven current from a
built-in source model. Each is off by default and recorded when on.

**Provisional defaults.** The anchor weight factor 3 (a lower factor fits the magnetics better and converges less
often), the q-floor level 1, the prior width of the pressure factor and its flag range are proposals still under
validation.

## Internal inductance
Two definitions are used and always named:

- \f$ l_i(1) = \dfrac{\langle B_p^2 \rangle_V}{B_{p,a}^2} \f$ with \f$ B_{p,a} = \mu_0 I_p / L \f$ and \f$ L \f$ the
  length of the boundary contour: TokaMaker's `get_stats()` default (`'std'`) normalization, which traces the
  \f$ \hat{\psi} = 0.99 \f$ surface. It is the quantity of the consistency loop's state test.
- \f$ l_i(3) = \dfrac{2 \int B_p^2\, dV}{\mu_0^2 I_p^2 R_{axis}} \f$: TokaMaker's `'iter'` normalization, which uses
  no traced length. It is the quantity of the verified-convergence test, because the traced length of a diverted
  boundary can jump by a few tenths of a percent between states that do not move.

## Conventions
- **Flux sign.** Flux-loop values in a `MeasurementSet` follow IMAS (COCOS 11): \f$ \psi_{11} = -2\pi\psi \f$ with
  TokaMaker's \f$ \psi \f$ per radian (see \ref doc_tokamaker_recon_constraints). The forward solve's flux-loop
  targets are converted to TokaMaker's \f$ 2\pi\psi \f$; field components, currents and the diamagnetic flux need no
  conversion.
- **MSE.** Coefficients in the IMAS order, frame and \f$ E_r \f$ status stated by the caller
  (`meta['field_orientation']`, `meta['er_corrected']`); the fit models the chords on its positive-current solve
  with `field_orientation` \f$ (\mathrm{sign}(I_p), 1) \f$ and refuses a set that states another one.
- **Current and field directions.** A `MeasurementSet` and `F0` are given as measured, in the lab frame (toroidal
  angle counter-clockwise seen from above). TokaMaker solves with a positive plasma current, so every slice is
  solved in the positive-current frame: at \f$ |I_p| \f$, with `F0` of its own sign. Reversing the plasma current
  is an exact symmetry of the Grad-Shafranov problem (\f$ \psi \to -\psi \f$, every toroidal current reversed,
  \f$ F \f$ unchanged), so a slice with \f$ I_p < 0 \f$ is solved as its mirror image
  (`kinetic.orientation`):

  | quantity | sign used |
  |---|---|
  | inputs to the solve: flux loops and their absolute offset, probe fields, coil currents | times \f$ \mathrm{sign}(I_p) \f$; held-coil bounds built around the mapped measurement |
  | plasma-current target | \f$ \lvert I_p \rvert \f$ |
  | `F0`, diamagnetic flux, MSE angles, \f$ E_r \f$ | as given |
  | modeled signals in the score and the records | lab frame: poloidal-field quantities times \f$ \mathrm{sign}(I_p) \f$; MSE with field orientation \f$ (\mathrm{sign}(I_p), 1) \f$ |
  | coil and vertical stability coil currents in the records | lab frame (`coil_currents`; the solver's values under `solved_frame`) |
  | q in the records | \f$ \lvert q \rvert \f$, with the signs beside it (`q`, entry `helicity`: \f$ \mathrm{sign}(I_p)\,\mathrm{sign}(B_T) \f$ is the sign of q in TokaMaker's own convention in the lab); the final solve's statistics (`final_center`, entry `stats`) also state \f$ \lvert q \rvert \f$, with the solver's signed values in `q_solver_signed` |
  | driven current and beam or EC directions (`sources`) | relative to \f$ I_p \f$ (co-current positive), so the same for either direction |

  The fit with \f$ I_p < 0 \f$ is then the fit with \f$ I_p > 0 \f$ of the mirror-image data, bit for bit, and
  with \f$ B_T \f$ reversed the solve and the fit are the same except for the toroidal-field signs. The direction
  is read from the first valid Ip sample and from `F0`; a set that states `meta['discharge_orientation']`
  (`ip_sign`, `bt_sign`) or `meta['orientation_map']` that disagrees with them, or an Ip sample of the other
  direction, is refused. A starting flux from a g-file enters the solver's convention (flux maximum on the axis)
  with the sign \f$ -\mathrm{sign}(\mathrm{SIBRY} - \mathrm{SIMAG}) \f$ of that file (`kinetic.forward.psi_on_nodes`),
  not with the sign of \f$ I_p \f$.

  g-file: \ref OpenFUSIONToolkit.TokaMaker.reconstruction.kinetic_slice_result.save_geqdsk "save_geqdsk()" writes
  by default the convention of a facility's own reconstruction files (`convention='facility'`): `CURRENT` signed as
  \f$ I_p \f$, `BCENTR` and `FPOL` as \f$ B_T \f$, \f$ \psi \f$ increasing outward (`SIMAG < SIBRY`) with
  `PPRIME` and `FFPRIM` the derivatives with respect to that \f$ \psi \f$, and `QPSI > 0`. It is TokaMaker's own
  file with only the signs of the signed values changed, checked on read-back; the record lists the fields changed
  and the sign checks. `convention='native'` writes TokaMaker's own file of the positive-current solve unchanged
  (`CURRENT > 0`, `SIMAG > SIBRY`, `QPSI` and `FPOL` of the sign of \f$ B_T \f$; its `cocos` option applies). The
  rule `QPSI > 0` is that of facility files with \f$ (I_p, B_T) \f$ = (+, -), (-, -) and (+, +); no file with
  \f$ I_p < 0 \f$ and \f$ B_T > 0 \f$ was available to check it.
- **Radial coordinate.** Model profiles live on \f$ \rho_{tor,norm} \f$ of the current equilibrium; kinetic inputs
  are placed by the coordinate they carry, which the caller states (`assemble_kinetic_inputs(coordinate=...)`,
  required, no default; `kinetic.current_model.KineticProfiles` on \f$ \hat{\psi} \f$). Profiles on
  \f$ \rho_{tor,norm} \f$ are placed by the fit's own \f$ \rho_{tor,norm} \f$. Profiles on \f$ \psi_N \f$ are
  placed by one of two rules (`assemble_kinetic_inputs(placement=...)`):
  - `placement="psi_n"`, **the default**: \f$ \psi_N \f$ kept. Every profile point is used at the same
    \f$ \psi_N \f$ on the fit's equilibrium, in every pass.
  - `placement="minor_radius"`, **opt-in**: every pass places the profiles by normalized outboard-midplane minor
    radius \f$ x = (R - R_{axis}) / (R_{sep} - R_{axis}) \f$, along the horizontal ray through the magnetic axis.
    A point is used where the fit's current equilibrium has the same \f$ x \f$ that the producer's equilibrium had
    at that point. \f$ n_e \f$, \f$ T_e \f$, \f$ T_i \f$, \f$ Z_{eff} \f$ (and with it the impurity and ion
    densities) and the fast-ion density follow this map. The fast-ion pressure and the driven current
    (`SourceProfiles`) do not.

  Limits of the opt-in:
  - It needs the outboard-midplane table of the producer's equilibrium (`midplane_radius`), and it is refused for
    profiles on \f$ \rho_{tor,norm} \f$.
  - It falls back to \f$ \psi_N \f$ kept in two cases: when no map can be built from that table (no table, or a
    check of the table fails), and when the fit does not start under the placement, in which case the whole fit is
    made once more with \f$ \psi_N \f$ kept. A fallback is never silent: it is warned about and recorded with its
    reason (`placement`, entry `fallback`).
  - The reported uncertainties (covariance and sigmas) do not include the placement's dependence on the fit
    parameters. Each Jacobian column holds the map of its pass fixed, so this derivative is left out (stated in the
    record, `placement`, entry `covariance_note`).

  The record `placement` also states the producer's table, the map on the converged equilibrium, the label residual
  at convergence and the label change in every pass. None of these steers the fit. When the kinetic inputs carry the
  outboard-midplane major radius of the equilibrium that produced them, the record `radial_coordinate` states how far
  the fitted flux surfaces sit from those surfaces in real space (the largest \f$ |\Delta R| \f$ and the value at the
  edge); it steers nothing.
- **Pressure frame.** TokaMaker solves with zero pressure at the boundary; the separatrix pressure is carried
  separately, and the g-file written by
  \ref OpenFUSIONToolkit.TokaMaker.reconstruction.kinetic_slice_result.save_geqdsk "save_geqdsk()" holds the full
  pressure (TokaMaker's `lcfs_pressure`); its record states the fitted pressure factor, for which the g-file format
  has no field.
- **Where the g-file ends.** Every g-file of the kinetic fit (`save_geqdsk()`, the fit's `fit.geqdsk` and
  `fit_mesh.geqdsk`, the export solve's file) ends just inside the solver's separatrix, at its surface
  \f$ \hat{\psi} = 1 - 10^{-4} \f$: it is written with TokaMaker's `save_eqdsk` options `truncate_eq=True` and
  `lcfs_pad=1e-4` (`kinetic.pressure.GFILE_TRUNCATE_EQ`, `GFILE_LCFS_PAD`; TokaMaker's own default pad, `0.01`, ends
  the file at the solver's \f$ \hat{\psi} = 0.99 \f$ surface). `SIBRY`, the profile grid of `FPOL`, `PRES`, `FFPRIM`,
  `PPRIME` and `QPSI`, and the boundary (`RBBBS`, `ZBBBS`) all end at that surface, so every profile point lies
  inside the plasma and the last `QPSI` is finite (large next to an X-point); the file's \f$ \hat{\psi} \f$ is the
  solver's divided by \f$ 1 - 10^{-4} \f$. `PSIRZ` is the solver's flux map, so the X-point of the flux map lies at
  file \f$ \hat{\psi} \approx 1.0001 \f$. The record's `edge` states the two values and the ratio
  (`SIBRY - SIMAG`) / (solver separatrix flux - axis flux), \f$ 1 - 10^{-4} \f$ for these settings. Both can be
  passed: `truncate_eq=False` runs the file to the separatrix flux itself (the pad is then only where the edge
  surface is traced), where the last `FFPRIM` and `PPRIME` are evaluated on the separatrix and can come out as zero;
  `save_geqdsk(..., lcfs_pad=0.01, truncate_eq=True)` reproduces the earlier files. For the DIII-D fit they are
  the settings `output_lcfs_pad` and `output_truncate_eq`.

## Use
```python
from OpenFUSIONToolkit import OFT_env
from OpenFUSIONToolkit.TokaMaker.reconstruction import kinetic_reconstruction, kinetic_slice_data
from OpenFUSIONToolkit.TokaMaker.kinetic.fit import FitSettings

myOFT = OFT_env(nthreads=2)
recon = kinetic_reconstruction(myOFT, 'mesh.h5', machine={'vsc': {'F9A': 1.0, 'F9B': -1.0}, 'r0': 1.6955},
                               fit_settings=FitSettings())      # settings objects of the helper package
data = kinetic_slice_data(measurements, kinetics, sources, boundary, F0, start=psi_nodes,
                          initial_profiles=(x, jphi, p))   # first solve of a new solver
result = recon.run(data, measurements.time, mode='slice')   # mode is required
print(result.status, result.free, result.theta, result.sigma)
result.save_geqdsk('g_fit')        # full pressure, facility sign convention (see Conventions)
result.record                      # every setting, default and diagnostic in effect
```

- `measurements`: `kinetic.interfaces.MeasurementSet` (built by hand, by
  `kinetic.adapters.imas_json.measurements_from_imas` from IMAS JSON, or by a machine module such as
  `machines.d3d.to_measurement_set`). The IMAS reader
  follows the data dictionary of major version 3 (COCOS 11): it reads and records each IDS's data-dictionary version
  and refuses another major version, a COCOS other than 11 or an IDS without a stated version (the caller may state
  it, `data_dictionary=`); it takes the IDS time base of `homogeneous_time = 1`; it leaves saddle and other
  non-toroidal flux loops invalid with the reason recorded; it reads probe lengths; and it needs `coil_roles` for
  the coil currents and `mse_er_corrected` for MSE.
- `kinetics`: `kinetic.kinetics.assemble_kinetic_inputs(...)` (on \f$ \psi_N \f$ or \f$ \rho_{tor,norm} \f$, stated
  by the required `coordinate`; profiles on \f$ \psi_N \f$ are used on the fit's own \f$ \psi_N \f$ unless
  `placement="minor_radius"` is chosen, see Conventions; with the checked
  \f$ Z_{eff} \f$ source rule and the required ion-temperature coverage check `ti_coverage`: a slice whose
  \f$ T_i \f$ is not measured inside the boundary is refused unless an assumption is named) or
  `kinetic.current_model.KineticProfiles` (on \f$ \hat{\psi} \f$).
- `sources`: `kinetic.current_model.SourceProfiles` (`SourceProfiles(psi_n)` for none).
- `boundary`: the anchor outline (R, Z) [m]; `F0` = \f$ R B_\phi \f$ [T m] signed; `start`: \f$ \psi \f$ on the
  solver's nodes, or a callable that returns it from the solver's node coordinates (for example
  `lambda nodes: psi_on_nodes(nodes, ...)` with `kinetic.forward.psi_on_nodes` of a prior g-file). With finite
  elements of order 2 (the default) or more the solver has nodes that are not mesh vertices, known only once the
  reconstruction has set up its solver inside `run()`: the callable is called then. A new solver has no solved equilibrium to
  evaluate the current model on, so the first run from \f$ \psi \f$ also needs `initial_profiles` = \f$ (\hat{\psi},
  \langle j_\phi \rangle, p) \f$ for one starting solve (for example the prior equilibrium's current density and the
  kinetic pressure); it is a starting state, not part of the answer.
- Settings: `forward_settings` (`kinetic.forward.ForwardSettings`), `fit_settings` (`kinetic.fit.FitSettings`),
  `model_settings` (`kinetic.current_model.CurrentModelSettings`) and `speed` (`kinetic.speed.SpeedSettings`) are
  the helper package's own objects with their own defaults; nothing is renamed. `FitSettings.priors`, `bounds` and
  `max_step` are keyed by the parameter family names of the table above (for example `priors={'a_corr': (0.0,
  0.02)}` sets the prior of every correction amplitude); an unknown name is refused. The consistency loop's test on
  the probe correction has its own threshold, `CurrentModelSettings.probe_tol_sigma` (in probe sigmas; the same
  default value as `pass_tol`). `result.record['settings']` holds the fit settings as the caller passed them.

### From a g-file and measured data to a fit
A prior equilibrium (a g-file, for example the facility's own reconstruction of the slice) gives the anchor
outline, the starting flux, the starting current and the geometry a beam model needs; the measured data give the
measurement set and the kinetic profiles. Every step is a public call (`measurements`, `kinetics` and `recon` as
in the block above, as the example notebook builds them for its synthetic slice; `beams`, `ions`, the profiles on
`G.rho`, the slice time `t` and `e_r_on_chords` are the caller's):

```python
import numpy as np
from OpenFUSIONToolkit.TokaMaker.eqdsk import GEQDSKEquilibrium
from OpenFUSIONToolkit.TokaMaker.kinetic.gfile_geometry import gfile_geometry
from OpenFUSIONToolkit.TokaMaker.kinetic.forward import psi_on_nodes
from OpenFUSIONToolkit.TokaMaker.kinetic.diagnostics import mse_er_correction
from OpenFUSIONToolkit.TokaMaker.sources import FluxSurfaceField, SimpleBeamModel, to_source_profiles

eq = GEQDSKEquilibrium('g_prior', cocos=1)            # TokaMaker's own reader; state the file's COCOS
geo = gfile_geometry(eq)                              # surfaces traced on the bicubic flux map
G = geo.geometry                                      # rho, dV/drho, trapped fraction, <R>, <1/R> on rho_tor_norm

# MSE: remove the electric-field terms with E_R on the chords (its source is the caller's)
mse = measurements.groups['mse']
pts = (mse.geometry['r'], mse.geometry['z'])
mse.measured = mse_er_correction(mse.measured, mse.geometry['coefficients'], geo.field(*pts), e_r_on_chords,
                                 quantity=mse.meta.get('quantity', 'polarisation_angle'))
mse.meta['er_corrected'] = True

# beams on the prior equilibrium's geometry (kinetic profiles evaluated on G.rho by the caller)
field = FluxSurfaceField(*geo.field_surfaces(), geo.b_of_rz)
beam = SimpleBeamModel(beams, smoothing_width=0.05, compute_nbcd=True).compute(
    G.rho, time=t, ne=ne, te_ev=te, ions=ions, zeff=zeff, ft=G.trapped_fraction, B0=G.B0, R0=G.R0,
    dvol_drho=G.dvol_drho, rho_of_rz=geo.rho_of_rz, field=field)
sources = to_source_profiles(beam, acknowledge='built-in driven current used for this fit')

# starting state: the prior flux on the solver's nodes and the prior <j_phi> with the kinetic pressure
x = np.linspace(0.0, 1.0, 129)
start = lambda nodes: psi_on_nodes(nodes, eq.R_grid, eq.Z_grid, eq.psi_RZ, -np.sign(eq.psi_boundary - eq.psi_axis))
init = (x, geo.jphi(x), kinetics.thermal_pressure_at(psi_n=x, rho=geo.rho_of_psi_n(x)))
data = kinetic_slice_data(measurements, kinetics, sources, np.column_stack((eq.boundary_R, eq.boundary_Z)),
                          eq.R_center * eq.B_center, start=start, initial_profiles=init)
result = recon.run(data, measurements.time, mode='slice')
```

- `gfile_geometry` normalizes rho to the toroidal flux inside the file's boundary (traced to
  \f$ \psi_N = 0.999 \f$, the rest extrapolated and recorded); `geo.jphi` is the plain \f$ \langle j_\phi
  \rangle = p'\langle R \rangle + FF'\langle 1/R \rangle/\mu_0 \f$ of the file in the fit's positive-current frame,
  the starting current only. `geo.field` takes its signs from the file's COCOS. The resolution arguments and the
  conventions are in the module's documentation (`kinetic.gfile_geometry`).
- `mse_er_correction` is exact for the coefficient form: it solves the form for the \f$ B_Z \f$ the chord saw and
  evaluates it again without the electric field (for chords with only \f$ A_1, A_2, A_5 \f$ this is
  \f$ \tan\gamma - A_5 E_R/(A_2 B_\phi) \f$). Where \f$ E_R \f$ comes from, and what to do with chords outside the
  range where it is known, belong to the caller or a machine module.
- The record holds flags for the reader (`record['flags']`; they steer nothing): an X-point of the fit more than
  15 mm from its reference X-point, the boundary more than 5 mm from the reference at the outboard midplane, a kept
  move of the anchor target with a point that jumped (moved more than both the relative cap of the move and 15 mm),
  a kept move with a point beyond a solved X-point, the closed-form axis \f$ q \f$ more than 5 % from its
  cross-check (`q_axis_cross_check`, below), and a move of the anchor target dropped because its refit did not end
  converged (`anchor_move_dropped_solver`: a solver reason, not the data).
- The safety factor at the magnetic axis (`record['q_axis']`, a record that steers nothing). The statistic `q_0`
  of `record['q']` is the closed-form axis value `q_axis['q0']`; \f$ q \f$ at \f$ \hat{\psi} = 0.02 \f$, the
  solver's own `q_0`, is kept beside it as `record['q']['q_psin_0p02']`, and the solver's statistics
  (`record['final_center']['stats']`) are unchanged. `q_axis['q0']` is the closed form
  \f$ q_0 = |F_0| / (R_0 \sqrt{\psi_{RR}\psi_{ZZ} - \psi_{RZ}^2}) \f$ at the axis, with the second derivatives of
  \f$ \psi \f$ from a least-squares quadratic fit on the 48 solver nodes nearest the axis (with elements of order 2
  the second derivatives are constant on each element, so a patch of elements is needed); `patch_sensitivity`
  repeats it with 24 and 96 nodes. `cross_check` extrapolates the traced \f$ q \f$ on
  \f$ \hat{\psi} = 0.01 \ldots 0.03 \f$ linearly to the axis and states the difference. `profile` gives
  \f$ q \f$ on \f$ \hat{\psi} = 0 \f$ (the closed form) and 100 points from 0.01 to 0.995 (traced; the outer limit
  is fixed, a failed trace is NaN). On a Solov'ev equilibrium with known \f$ q_0 \f$ the closed form is within
  0.1-0.4 % on the test meshes. The flag `record['flags']['q_axis_cross_check']` is set when the closed form and
  the cross-check differ by more than 5 % (`fit.FLAG_Q_AXIS_CROSS_CHECK_REL`); it steers nothing.

Set the environment variable `GFORTRAN_UNBUFFERED_PRECONNECTED=y` in the shell before Python starts (setting it
from inside Python has no effect once the Fortran runtime is loaded): the forward model reads the solver's
per-iteration output (residual history, vertical stability coil current), and without it that output may arrive
buffered. The record says whether the variable was set when OpenFUSIONToolkit was imported (`history_capture`).
With buffered output a solve can fail to find its own iteration lines and stop with an error. For the same reason
the TokaMaker object's print setting (`settings.pm`, on by default) must stay on: a solver with it off prints no
iteration lines and is refused by name (`kinetic.forward.SolverOutputDisabled`).

## What is device-specific: the machine module
Everything device-specific is an argument: the mesh, the vertical stability coil pairing and the reference radius
(`machine`), sensor geometry and uncertainties (inside the `MeasurementSet`), coil roles, the anchor outline, the
kinetic profiles and the sources. A machine module (`OpenFUSIONToolkit.machines`, starting with DIII-D) builds the
measurement set and the sources from a device's own data: the coil names and the sensor tables of the user's EFIT
machine description, EFIT k-file and stored-array readers with EFIT's uncertainty rules, their conversion to the
`MeasurementSet` above (`machines.d3d.to_measurement_set`: flux-loop storage form and offset, coil roles, MSE stated
as E_r-corrected or not, the discharge's current and field directions with the signed `F0` to pass to the fit), the
transport-code source arrays as `SourceProfiles`, and a data fetch that writes everything fetched for a discharge
into one file, from which one call gives the inputs of a kinetic fit of one slice (measurement set, profiles,
beams, transport-code sources, the EFIT run's g-file and boundary). The vertical stability coil pairing, the
reference radius and the choices listed below stay the caller's; the class does not import the module.

## Known limits
- **Single slice only.** `run(..., mode='slice')` is the only mode.
- **The anchor's strength depends on the outline's point count.** Every fourth point of the supplied boundary
  becomes an isoflux row with the same weight, so an outline with more points anchors the boundary more strongly.
  The displacement of the fitted boundary from the anchor is recorded (`boundary`).
- **Ramp-up phases are not validated.** The model assumes a relaxed (steady-state) ohmic current.
- **Wall time is minutes per slice, not seconds**: each Jacobian column is a full consistent solve of several
  free-boundary solves, and the moving anchor target (default) repeats the fit once per move (at most 8 moves; each
  refit starts from the previous result), also after a first fit that stalled. On the registered DIII-D-like test
  mesh with one thread and a fresh Jacobian at every step (`jacobian_steps="consistent"`; the default reuses
  Jacobians between fresh ones), the example's
  fit (free `s_bs`, with `ip_rel`) made 46 solves in the returned fit and 344 in all (8 moves), about 9 minutes;
  the default free set (`a_corr`, `s_press`, with `ip_rel`) made 124 and 836, about 18 minutes. The record's
  `n_solves` counts the returned fit's solves, `anchor_follow` the total.
- **One process per fit.** The Jacobian columns are solved one after the other; the speed options (on by default)
  change no value.
- The solver offers no getter for the vertical stability coil current and the residual history; both are parsed
  from its printed output (see `GFORTRAN_UNBUFFERED_PRECONNECTED` above).
- **Solver warnings that change no result.** A fit started from a flux array on a new TokaMaker object prints
  `gs_get_qprof: Trace did not complete` on every profile node and then `jphi_update: flux-surface evaluation
  failed on a profile node`, once: setting the first current profile evaluates it on a state whose magnetic axis
  and boundary have not been located yet. The solve that follows locates them, clears the failure and evaluates the
  profile again before its first iteration. A solve from a rough starting flux (for example `init_psi`) can
  likewise warn about surfaces near the boundary that cannot be traced at its first evaluation; for that evaluation
  only they take the averages of the nearest traced surface.
