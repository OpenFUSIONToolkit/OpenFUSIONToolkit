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

An example on a synthetic DIII-D-like case is \ref doc_tMaker_DIIID_ex5.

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

**Opt-in items, not validated.** The experimental under-relaxation of the consistency loop (`pass_relaxation`),
lagged Jacobian columns (`jacobian_steps="lagged"`), the noise retry and stall diagnostics of the fit, a
finite-element order of 3 or 4 (`ForwardSettings.order`, default 2), one point count for every profile grid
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

## DIII-D data: fetch, discharge file and fit inputs
The DIII-D module (`from OpenFUSIONToolkit.machines import d3d`) is used in this order: fetch a discharge into its
discharge file, look at what the file holds, take the tables of one time with the measurement groups of the kind of
fit wanted, and pass them to the fit.

### What you need
- An ssh login (`user@login-host`, or an alias of your own ssh configuration) on a host that reaches the data
  server, with a Python that has `numpy` and `MDSplus` there (the commands that load them are `setup`).
- An absolute scratch directory on that host (the pull writes one file there and removes it).
- The name of the EFIT tree whose measurement block is your reconstruction input, and a machine description in the
  order of that EFIT's arrays: your EFIT `mhdin.dat` (`device='mhdin.dat'`), or the public OMAS description of the
  period (`d3d.device_from_omas('<omas>/machine_mappings/support_files/d3d/<period>/mhdin_ods.json')`, passed as
  `device=`; it states no probe averaging count, so give `probe_n_avg=` there or when the measurement set is built).
  Channel labels are normalized once, when a description is read (`d3d.normalize_label`: blank padding removed, as
  an `mhdin.dat` writes its names as fixed-width quoted text); a label you name (`flux_reference`) is matched in the
  same form, and `device.label_normalization` and the tables' `meta['device_label_normalization']` record each
  label as read and as used (`fit.record['measurements']['flux_reference_label']` for the reference loop).
- Locally: OpenFUSIONToolkit with `h5py` (already a dependency). Fetching and the discharge file use only `numpy` and
  `h5py` and work without the compiled library; building the tables uses the solver's readers.

### Connection
The module never logs in. It uses only an ssh connection you opened yourself, so no call can make a failed or new
login attempt (facilities that count failed logins can block your address). Open one connection first, with
connection sharing in your ssh configuration, for example in `~/.ssh/config`:
```
Host <alias>
    HostName <login host>
    User <user>
    ControlMaster auto
    ControlPath ~/.ssh/cm-%r@%h:%p
    ControlPersist 4h
```
then run `ssh <alias>` yourself, log in, and leave it (or exit: `ControlPersist` keeps the connection). Pass the same
socket path to the module as `control_path` (with `%r`, `%h`, `%p` expanded, for example
`~/.ssh/cm-<user>@<login host>:22`). Before every remote command the module checks that socket (`ssh -O check`), and
every remote command runs with `ControlMaster=no`, `ProxyCommand=false` and `BatchMode=yes`: when the connection is
closed the fetch stops at once with `the ssh connection you opened is not open ... open it first`; open it again
yourself and call again. Nothing is retried and no other mode or host is tried. `allow_new_login=True` is the only
way to let ssh connect and authenticate on its own; it is never chosen for you.

### The one call
```python
from OpenFUSIONToolkit.machines import d3d

conn = d3d.Connection(host='<alias>', server='<data server>', scratch_dir='/scratch/<user>/oft',
                      control_path='~/.ssh/cm-<user>@<login host>:22',
                      setup=[['module', 'load', '<module with MDSplus>']])
report = d3d.fetch_discharge(147131, 'd147131.h5', conn, efit_tree='<EFIT tree>', device='mhdin.dat')
print(d3d.describe_shot_file('d147131.h5'))
```
Only the EFIT run's magnetic
measurements are fetched by default. Add what you need with the options below; calling again on the same file fetches
only what it does not hold yet (for example `mse=True` later adds MSE and refetches nothing else). Each call issues
one remote pull and one copy back for everything it fetches (each after the socket check), plus one copy per k-file;
a call that finds everything in the file issues no remote command. `dry_run=True` returns the connection mode and
every command that would run, and runs none. `times=[...]` reports whether each fetched item covers those slice
times.

| Option | Item | Default | What is fetched |
|--------|------|---------|-----------------|
| `efit_tree` | `magnetics` | required | flux loops, probes, coil currents, Ip, diamagnetic flux, `MTIME`, and the run's `BCENTR`, `RZERO` |
| `mse=True` | `mse` | off | the EFIT run's MSE angles, uncertainties, weights and chord geometry |
| `equilibrium=True` | `equilibrium` | off | the rest of the EFIT run's g-file block (grids, flux, profiles, boundary, limiter), for the g-file of a slice |
| `kfiles=[...]` | `kfiles` | none | k-files copied from absolute paths on the login host (`d3d.add_kfile` stores local ones) |
| `thomson_tree` | `thomson` | off | Thomson density and temperature with errors, time, R, Z (`thomson_systems`, `thomson_revision`) |
| `profile_tree` | `profiles` | off | fitted n_e, T_e, T_i, n_imp and rotation profiles |
| `profile_tree` | `profile_fit_points` | off | the input points of the T_i fit (`ITEMPFIT:RAWDATA`): values, positions, uncertainty, channel names |
| `beam_tree` | `beams` | off | power (by its tag and by the source's node path), time, voltage, the source's scalar voltage and gas of each neutral beam |
| `transport_tree` | `transport_code` | off | stored fast-ion pressure, fast-ion density, driven currents, flux, signs, powers; the run's own n_e, T_e, T_i, Z_eff (record only); the run's times, success flags and label |
| `extra=[(tree, expression)]` | `extra` | none | any further node |

What a node of an EFIT item must be, decided by what a fit needs, not by what a complete tree would hold:

| Item | Required | Optional (recorded as `not available` when the tree has none) |
|------|----------|---------------------------------------------------------------|
| `magnetics` | `MTIME`; measured values and fit weights: `SILOPT`, `FWTSI`, `EXPMPI`, `FWTMP2`, `FCCURT`, `FWTFC`, `ECCURT`, `FWTEC`; `PLASMA` | stored uncertainties `SIGSIL`, `SIGMPI`, `SIGFCC`, `SIGECC`, `SIGPASMA`; chi-squared `SAISIL`, `SAIMPI`, `CHIFCC`, `CHIECC`, `CHIPASMA`; computed signals `CSILOP`, `CMPR2`, `CCBRSP`, `CECURR`, `CPASMA`; the Ip weight `FWTPASMA`; the diamagnetic group; `BCENTR`, `RZERO`, `GTIME`; the reference flux `PSIREF` with its time base `ATIME`, from the run's a-file results |
| `mse` | `TANGAM`, `FWTGAM`, `RRGAM`, `ZZGAM`, `A1GAM` .. `A4GAM` | `SIGGAM`, `CMGAM`, `CHIGAM`, `A5GAM` .. `A7GAM` (absent ones are taken as 0, and recorded) |
| `equilibrium` | `R`, `Z`, `PSIRZ`, `RMAXIS`, `ZMAXIS`, `SSIMAG`, `SSIBRY`, `CPASMA`, `FPOL`, `PRES`, `FFPRIM`, `PPRIME`, `QPSI`, `NBBBS`, `RBBBS`, `ZBBBS` | `XLIM`, `YLIM` |

An optional node or item the server cannot deliver is recorded as `not available` with the server's reason, and the
fetch goes on. A missing required node of the `magnetics` item raises `d3d.FetchError` naming the node, after storing
what was fetched.

### What the discharge file contains
One HDF5 file per discharge. Every fetched node is a group with `data` (and `dim0`, `dim1` when the server gives
them) and the attributes `tree`, `expression` (the exact node), `item`, `status`, `reason`, `units` (as the server
states them; often empty), `reader_units` (what the module's readers take the values to be), `request` and
`data_sha256`. Values are stored as the server returned them: no unit, sign or time conversion happens when the file
is written. Every read checks each node against its checksum and refuses a node changed after it was written. Every
change is made on a copy that replaces the file only when complete, so a fetch that stops never leaves a damaged file
(a leftover `<file>.writing-<n>` from a stopped process can be deleted).

| Path | Holds |
|------|-------|
| `/meta` | discharge, creation time, code version, conventions; per item and source the status (`fetched`, `not available`, `failed`, `not fetched`; an item never asked for is absent) with the reason and the missing nodes |
| `/meta/requests/NNN` | the exact request of each call: options, node lists, commands, outcome |
| `/device` | the machine description used: your `mhdin.dat` as stored bytes (read when the tables are built), or the tables of a `Device`; file name and SHA-256 |
| `/efit/<tree>/measurements/<NODE>` | the EFIT run's measurement block (`SILOPT`, `EXPMPI`, `FCCURT`, `ECCURT`, `PLASMA`, ...) |
| `/efit/<tree>/geqdsk/<NODE>` | `BCENTR`, `RZERO`, `GTIME`; the rest of the g-file block with `equilibrium=True` |
| `/efit/<tree>/mse/<NODE>` | MSE arrays and geometry |
| `/efit/<source>/kfiles/<name>` | k-file text, origin, SHA-256, slice time |
| `/efit/<source>/kfiles_mse_er/<name>` | the same, for k-files of a run with EFIT's own MSE E_r correction on (`MSE_USECER = 1`; `d3d.add_kfile(..., item='kfiles_mse_er')` refuses any other) |
| `/thomson/<tree>/<SYSTEM>/<QUANTITY>` | Thomson scattering |
| `/profiles/<tree>/<NODE>` | fitted profiles |
| `/beams/<tree>/<BEAM>/<FIELD>` | neutral beams |
| `/transport_code/<tree>/<POINT>` | transport-code points |
| `/transport_code/<tree>/run/<NODE>` | the transport-code run's own nodes (`TIME`, `SUCCESS`, `GOOD_TIMES`, `TREE`, `EFITID`, ...) |
| `/extra/<tree>/<nNNN>` | further nodes |

`d3d.read_shot_file(path)` returns the file as a plain nested dictionary, `d3d.describe_shot_file(path)` lists it.

### From the file to the fit
`d3d.slice_tables(file, t, fit=...)` takes one stored EFIT time `t` [s] and builds the measurement groups of the kind
of fit; a time that is not stored is refused with the nearest stored times. The EFIT run's stored arrays do not state
the averaging window or the storage form of the loop fluxes, so both are stated (`time_window`, `flux_storage`, and
`flux_reference` for relative storage); with `kfile=True` the stored k-file at `t` is read instead and states them
itself. MSE is never included unless the kind of fit asks for it. Units the server did not state (often all of
them, `MTIME` included) are read in the documented reader units, and this is recorded in `meta["assumptions"]`.

#### The flux loops' common offset
With relative storage the loops are measured against a reference loop, so their common offset has to be modeled.
`slice_tables(..., flux_offset=...)` states the model on the stored-array route (`d3d.FLUX_OFFSET_MODELS`):
- `"reference"` (default): the loops are scored relative to the reference loop (`flux_reference`); its measured
  flux `PSIREF` fixes the offset, with no freedom.
- `"fitted"`: the loops are scored absolutely plus ONE additive offset `c`, common to all loops and fitted in closed
  form in the score, with one prior row `(c - c0) / s0` on it: `c0 = -absolute_offset` is the measured reference
  flux expressed as an offset, and `s0` is the reference loop's own uncertainty (`1 / FWTSI` of that loop). This is
  the model of an EFIT run that fits its reference flux. The prior row counts as one datum and the offset as one
  parameter in the degrees of freedom (`chi2["n_data_flux_offset_prior"]`, `chi2["n_params_flux_offset"]`); when
  the reference loop is not valid the prior row is absent and the offset is fitted to the loops alone. The forward
  solve's loop targets (`measured + absolute_offset`) are the same in both models. Only with
  `flux_storage='relative'`; `to_constraints` refuses such tables (the solver's constraints cannot fit an offset).

#### Where uncertainties come from
No uncertainty is ever assumed; `meta["uncertainty_source"]` records the one used for every group.
- **The EFIT run's stored fit weights**: an EFIT run writes each fit weight already divided by the channel's
  uncertainty (`FWT = w / SIG`; its chi-squared is `((measured - computed) x FWT)^2`). The tables take the
  uncertainty as `1 / FWT` with weight 1; a channel with `FWT = 0` was not fitted. When the tree also holds the
  stored uncertainty (`SIGSIL`, `SIGMPI`, `SIGFCC`, `SIGECC`, `SIGDIA`, `SIGGAM`), `SIG x FWT` must be 1 on every
  weighted channel (relative `1e-6`), else the group is refused. Every table records `weight_convention="folded"`.
- **The plasma current**: many runs store no Ip weight or uncertainty (`FWTPASMA`, `SIGPASMA`). Then
  `slice_tables(..., ip_sigma=...)` is required: `ip_sigma='kfile'` uses EFIT's bit rule
  `max(SERROR |Ip|, VBIT BITIP)` (the k-file reader's rule) with the constants of a k-file of the discharge in the
  file (`kfiles=[...]` or `d3d.add_kfile`; the one at `t`, else the only one, else name it with `ip_kfile=`), or
  `ip_sigma=<value in A>` states it.
- **The E-coils**: the stored arrays do not say what the EFIT run did with the measured E-coil currents (EFIT's
  `IECURR` is a namelist option). By default every E-coil is `"fitted"` (`d3d.E_COIL_ROLE_DEFAULT`): its current
  is a scored measurement row with its uncertainty, fitted like the F-coils. `slice_tables(..., e_coil_role=...)`
  states another role for every E-coil (`d3d.E_COIL_ROLES`): `"held"` (currents held at the measured values, as
  `IECURR = 1`) or `"free"` (no constraint in the solve, scored as a cross-check). Fitted and free E-coils need an
  uncertainty: the stored one, or `e_coil_sigma='kfile'` (EFIT's bit rule `max(SERROR |I|, VBIT BITEC)` with the
  k-file of `ip_sigma='kfile'`) or a value in A; when the arrays hold none and none is stated, the call is refused
  and names these arguments (no uncertainty is assumed and no other role is taken). `"held"` is the right choice
  for a comparison with an EFIT run that held its E-coil currents. The table records the role
  (`meta["e_coil_role"]`, `stated` False for the default) and every coil that is not scored
  (`meta["not_scored"]`). A k-file states `IECURR` itself.
- **A rule-based model on the run's k-file**: fetch the k-file at `t` (`kfiles=[...]`, or `d3d.add_kfile`) and call
  `slice_tables(..., kfile=True, sigma_model=...)` naming the model: `'efit_kersil'` (with
  `kersil_reference='source'` or `'siref'`; `ERRSIL`, `SICONT`, `ERSIL8` from the k-file, or
  `efit_constants=d3d.EFIT_DEFAULTS`) or `'efit_vbit'` (`SERROR`, `VBIT` from the k-file, or `serror=`, `vbit=`), with
  the k-file's digitizer bits (or `allow_missing_bits=True` to take a zero floor explicitly). `sigma_model` has no
  default here.

#### Coil turns
The tables give F-coil currents in amperes per turn of the machine description (`FCCURT / TURNFC`, `BRSP / TURNFC`);
the solver's coil current is per turn of the mesh's coil region, and a mesh may carry other turn counts (a mesh with
one turn per coil region is common). `to_measurement_set` and `to_constraints` therefore need the mesh's coil turns
whenever coil currents are converted, and `d3d.coil_turns_check` compares them with the description's: a mismatch is
refused unless you state `coil_turn_conversion='per_mesh_turn'` (ampere-turns per mesh turn). The record
(`meta["coil_turns"]`) names the coils that differ.
```python
from OpenFUSIONToolkit.TokaMaker.meshing import load_gs_mesh
mesh_coils = load_gs_mesh('<mesh file>')[3]          # {coil name: {..., 'nturns': ...}}
```

Magnetics only (flux loops, probes, coil currents, Ip, and the diamagnetic flux when fetched):
```python
st = d3d.slice_tables('d147131.h5', 2.495, fit='magnetics', time_window=0.02, flux_storage='absolute',
                      ip_sigma='kfile', e_coil_sigma='kfile')   # or kfile=True with a named sigma_model
coil_index = {k: v['id'] for k, v in mygs.coil_sets.items()}     # mygs: the TokaMaker object
cons = d3d.to_constraints(st, coil_index, mesh_coil_turns=mesh_coils)   # the solver's reconstruction constraints
```
Magnetics and MSE (fetched with `mse=True`; whether the angles are E_r-corrected is stated):
```python
st = d3d.slice_tables('d147131.h5', 2.495, fit='magnetics_mse', er_corrected=True, time_window=0.02,
                      flux_storage='absolute', ip_sigma='kfile', e_coil_sigma='kfile')
ms = d3d.to_measurement_set(st, mesh_coil_turns=mesh_coils)
```

#### MSE and the radial electric field
The kinetic fit uses MSE only when its angles are declared E_r-corrected. For angles that are not, the module can
remove the E_r effect itself, as an explicit step (`mse_er` of `d3d.kinetic_inputs`, or `d3d.er_correct_mse` on the
tables built with `er_corrected=False`):
- E_r at the outboard midplane as a table `{'psi_n', 'e_r', 'dpsin_dr'}` on psi_N: the IDA-lite file's
  (`d3d.ida_lite_mse_er`), or your own.
- At each chord, `E_R = E_r,mid(psi_N) (d psi_N/dR)(chord) / (d psi_N/dR)_mid(psi_N)` and
  `E_Z = E_r,mid(psi_N) (d psi_N/dZ)(chord) / (d psi_N/dR)_mid(psi_N)` (the electric field is a flux function times
  `grad psi`; E_Z positive upward), and the field `(B_R, B_phi, B_Z)` of the equilibrium at the chord
  (`d3d.mse_er_on_chords`; B. W. Rice et al., Phys. Rev. Lett. 79, 2694 (1997)). Chords outside the E_r table or the
  plasma are dropped up to `max_dropped` (stated, no default); more are refused.
- The flux function `E_r,mid / (d psi_N/dR)_mid = -dPhi/dpsi_N` is formed at the table's nodes and interpolated
  itself (`d3d.er_ratio_table`): interpolating the two factors separately would put a pole where the interpolated
  `d psi_N/dR` crosses zero. At the axis node (first node, psi_N < 1e-6) both factors vanish and the node's values do
  not give the ratio: it takes the next node's ratio (recorded, with the node's own values; the table is not
  changed). A node off the axis with `d psi_N/dR <= 0` is refused.
- The correction itself is the kinetic package's `diagnostics.mse_er_correction` (above) with both components (E_Z
  through the A6 coefficient of the denominator); the corrected table states `er_corrected=True`, keeps the
  uncorrected angles and records `E_R`, `E_Z`, the field and the dropped chords. The correction is evaluated once, on
  the geometry given (the anchor g-file), before the fit; the fit scores the stored corrected angles. An `e_r` or
  `e_z` given to `score` for a group declared E_r-corrected is refused. With the
  equilibrium part of `d3d.kinetic_inputs`, its g-file geometry gives `psi_N(R, Z)` and the field. Without an E_r table the step refuses;
  uncorrected MSE can still be scored by stating `er_corrected=False`, and the fit then does not fit it.

#### Kinetic: from the file to the inputs of the fit
Fetch what a kinetic fit needs into the discharge file, then take one slice in one call:
```python
d3d.fetch_discharge(147131, 'd147131.h5', conn, efit_tree='<EFIT tree>', device='mhdin.dat', mse=True,
                    equilibrium=True, profile_tree='<profile tree>', beam_tree='<beam tree>',
                    kfiles=['/<path on the login host>/<k-file>'])
ki = d3d.kinetic_inputs(
    'd147131.h5', 2.495,
    measurements=dict(time_window=0.02, flux_storage='absolute', ip_sigma='kfile', e_coil_sigma='kfile', mse=True,
                      er_corrected=False, mesh_coil_turns=mesh_coils),
    mse_er=dict(max_dropped=1, er=er_table, er_source='<where the E_r comes from>'),   # {'psi_n', 'e_r', 'dpsin_dr'}
    profiles=dict(max_gap_s=0.04, coordinate='rho_tor_norm',      # what the profile fits' coordinate is
                  assemble=dict(zeff_candidates=..., zeff_source=..., zeff_rule=dict(thresholds=...), z_imp=6.0,
                                ti_coverage=..., n_fast=...)),
    beams=dict(time_window=0.02, geometry=<beam lines>, min_power_w=<W>),
    equilibrium=dict(gfile='g147131.02500', cocos='by_ip_sign'))
print(ki['parts'])          # every part: present, or absent with the reason
eq = ki['equilibrium']
data = kinetic_slice_data(ki['measurements'], ki['kinetics'], sources, eq['boundary'], ki['F0'], start=eq['start'],
                          initial_profiles=(*eq['jphi'], pressure))
```
The result holds the measurement set (`ki['measurements']`), the profile fits in m^-3, eV and rad/s with their unit
table (`ki['profiles']['units']`), the assembled kinetic inputs (`ki['kinetics']`), the neutral beams as the sources
module's `NeutralBeam` objects (`ki['beams']`), the stored transport-code sources when asked for
(`transport_code=dict(source=..., rho=..., max_offset_s=..., driven_current=..., max_psi_n_diff=...)`, `rho='stored'`
for the run's own radial grid; the run's nearest good stored time within `max_offset_s`, never interpolated in time;
a run that does not cover the slice, whose Ip or B_T sign differs from the measured one, or whose psi_N(rho) differs
from the anchor's by more than `max_psi_n_diff` is refused), which source of the fast ions -- pressure, density and
driven current together -- the slice uses (`fast_ion_source=`: `'classical_slowing_down'`, the default, or
`'transport_code'`; never chosen automatically; recorded in `ki['fast_ion_source']`, with the transport-code sources
in `ki['sources']` and its fast-ion density in the kinetics part when that route is used), the EFIT run's
g-file written with TokaMaker's writer, its boundary, its g-file geometry (`eq['geometry']`, the beam model's
geometry as in "From a g-file and measured data to a fit"), the starting flux as a callable of the solver's nodes
(`eq['start']`) and the starting current (`eq['jphi']`) (`ki['equilibrium']`; `cocos='by_ip_sign'` reads the g-file
with COCOS 1 or 7 by the measured current direction and checks its signs, `eq['sign_checks']`, refusing a `CURRENT` or
`BCENTR` of the other sign; or state an index), the discharge's directions and the signed `F0` (`ki['F0']`). A part
asked for that cannot be built raises; nothing is skipped silently. Profile units:
an empty or unknown stored unit is refused unless stated (`profiles=dict(..., units={'ITEMPFIT': 'keV'})`; a time
dimension stored with no unit: `time_axis=(1, 'ms')`). Beam time unit: the power and voltage nodes' time dimension,
when the file stores no unit for it (as a live fetch does), is taken in the module's `d3d.BEAM_TIME_UNIT` (`'ms'`, the
facility's convention), recorded per node as stated by the module and not read from the file, and only when the slice
time in that unit lies inside the node's stored time range (`min(dim0) <= t <= max(dim0)`, edges included, no
allowance); otherwise refused. A stored unit is always used instead (an unknown one is refused), and a unit you state
(`beams=dict(..., time_axis='ms')`; `beam_time_axis=` of `fit_kinetic_slice`) wins and is recorded as yours.
Beams: the power is read from the node fetched by its tag, else by the source's node path (both holding different
data is refused); the full energy from the time-dependent voltage, else from the source's stored scalar voltage; the
node and rule used are recorded per beam (`ki['beam_record']`).
Profiles from an IDA-lite file: `profiles=dict(ida_lite=dict(path=..., time_unit='ms', max_offset_s=...),
fallback='profile_fits', max_gap_s=..., coordinate=...)` reads n_e, T_e, the carbon temperature (as T_i), the carbon
density and rotation on the file's psi_N (`d3d.ida_lite_profiles`). With `max_offset_s` the slice takes the nearest
stored time; a slice exactly halfway between two stored times (distances equal within 1e-9 s, `d3d.TIE_ROUNDOFF_S`)
takes the earlier one, the rule of the transport-code time (`d3d.nearest_stored_time`), and the choice is recorded
(`time_choice`: stored time, offset, tie, rule). The profile fits of the discharge file are an
explicit alternative, never a default: they are used in place of an absent or non-covering IDA-lite file only when
you state `fallback='profile_fits'` (with the default `fallback=None` such a slice is refused); the route used is
recorded (`ki['profiles']['route']`).

#### Further readers and stated defaults
| Call | Reads | Gives |
|------|-------|-------|
| `d3d.ida_lite_profiles(..., quantities=..., raw_points=...)` | the IDA-lite file's `Zeff`, `q`, `Rmaj_midplane`, `E_r`, `dPsiN_dR_midplane` (`d3d.IDA_LITE_QUANTITIES`) and the raw carbon density and temperature points (`d3d.IDA_LITE_RAW_POINTS`) | values in SI units on the file's psi_N. `Zeff` is a profile (a missing point is refused); the others are as stored, a missing point kept as NaN and counted. Raw points come from the one stored time the slice uses (fill values removed) and are never interpolated in time; `slice_window` is that time's averaging window as stored |
| `d3d.profile_on_grid(x, grid, values, what, method='pchip')` | a profile on the file's grid | PCHIP through the file's own finite points onto the fit's grid (no overshoot; the file's values kept at its points), or `method='linear'`; refused outside the grid |
| `d3d.ida_lite_zeff_inputs(read, x, slice_time=, thresholds=)` | the read above | the `zeff_candidates` (`cer_carbon` with its raw points, `vb_zeff`) and `zeff_rule` of `assemble_kinetic_inputs` with `zeff_source='checked'` |
| `d3d.ida_lite_mse_er(read)`, `d3d.ida_lite_midplane_radius(read)` | the read above | the E_r table of `mse_er=dict(er=...)` (points where E_r and d psi_N/dR hold values); the `midplane_radius` argument of `assemble_kinetic_inputs` |
| `d3d.beams_from_nbi_ids(path, file, t, ip_sign=, time_window=, min_power_w=, on_fraction=)` | the beam power nodes of the discharge file and an IMAS `nbi` description (HDF5, OMAS layout) | `NeutralBeam` objects. Power: mean of the power node in the window (tested in the node's stored time unit, both edge samples kept), split over a source's unit groups by their in-window power ratio. Energy and current fractions: medians over the window's samples above `on_fraction` of a group's in-window peak. Geometry comes from the description. A source with power in the window whose groups hold none there is refused (`d3d.BeamSplitOutsideWindow`): power from outside the window is never used. The description's own provenance (`code`, `ids_properties`) is recorded |
| `d3d.beam_optics_from_nbi_ids(path, beams)` | the same description | each beam's optics (`sources.optics_from_ids`: widths, focal lengths, divergence, apertures) |
| `d3d.efit_averaging_window(file, t)` | `TAVEM` of the EFIT run's a-file results (fetched with the `magnetics` item), exact time match on `ATIME` | `time_window = 2 x TAVEM` [s] (TAVEM is the half-width), for `slice_tables(time_window=...)` |
| `GfileGeometry.psi_n_of_rho(rho)`, `.psi_rho_tables()` | the traced surfaces of a g-file geometry | psi_N at rho (linear in the tables, with the axis and boundary added); the tables of `fast_ion_density(..., coordinate='psi_n')` |

`d3d.KINETIC_DEFAULTS` holds the stated defaults of the validated route, each as `{'value': ..., 'source': ...}`: the
EFIT run (`EFIT02`), the time-window and flux-storage rules, the Ip and E-coil uncertainty rules, the fit groups, the
coil-turn conversion, `max_dropped` of the MSE step, the IDA-lite time offset (30 ms) and fit grid (201 points) with its resample (`profile_resample`, PCHIP), the
Z_eff rule and its 21 thresholds, carbon as the impurity, the T_i coverage limit (psi_N 0.5), the beam window (100
ms), off-power (1e4 W) and on-fraction (0.05), the beam model's settings (`n_beamlets=128`, `smoothing_width=0.05`,
...), the vertical stability coil pair, the reference radius rule, the FE order (`order`, 3), the profile
point count (`npsi`, None: each grid its own value), the file's own points in the grids
(`file_points_in_grids`, True), the grid of the written g-file (`nr`, `nz`, 257 x 257) and its edge
(`output_lcfs_pad`, 1e-4; `output_truncate_eq`, True), the FE order of the export
solve (`export_order`, 3) and the thread count,
and the profile fits' time gap (40 ms) and time unit (ms), used only when you name the
profile fits. Values
with no literature source say "set on the DIII-D validation suite". The EFIT run and the beam tree (`NB`) are the only
tree names published as defaults; every call still takes its tree names as arguments. The IMAS `nbi` description is
not part of the public fetch of the nodes: the public OMAS mapping of the DIII-D beams fills only names, power, energy
and species, not the geometry, fractions or optics these readers take from the description. `fetch_kinetic` makes it
on the login host with OMFIT, or you make it yourself (see "Beam description" below).

#### The validated route in two calls: `fetch_kinetic`, then `fit_kinetic_slice`
`d3d.fetch_kinetic` fetches everything the route takes from the facility into the discharge file, and
`d3d.fit_kinetic_slice` takes the file and one time to the fit, with `d3d.KINETIC_DEFAULTS` as the stated defaults.
You supply four inputs that have no default: the mesh of the fit (one that resolves the pedestal), the mesh of the
export solve (or `export_mesh=False`, see "Export solve" below), the discharge's IDA-lite profile file and the IMAS
`nbi` description of its beam lines (made by `fetch_kinetic` into the case, or yours; see "Beam description" below).
```python
from OpenFUSIONToolkit.machines import d3d

conn = d3d.Connection(host='<alias>', server='<data server>', scratch_dir='/scratch/<user>/oft',
                      control_path='~/.ssh/cm-<user>@<login host>:22',
                      setup=[['module', 'load', '<module with MDSplus>']])
case = d3d.kinetic_case('cases', 147131)                 # cases/147131/discharge.h5, cases/147131/t<ms>/
d3d.fetch_kinetic(147131, case.discharge_file, conn, times=[2.495], omas_root='<omas package directory>',
                  omfit_command=['python', '-u', '<OMFIT source>/omfit/omfit.py'])   # also makes the beam description
fit = d3d.fit_kinetic_slice(case, 2.495, mesh='<pedestal-resolving mesh>.h5', export_mesh='<export mesh>.h5',
                            ida_lite='<IDA-lite file>',      # the beam description: the case's beam_description.h5
                            beam_window_s=0.1, zeff_thresholds={'coverage_min_points': 8})   # any default by name
print(fit.status, fit.record['chi2'], fit.gfile)
```
`fetch_kinetic` first opens each tree it names (the EFIT run, the beam tree, the profile-fit and transport-code trees when asked for) once
for the discharge on the login host: a tree that does not exist stops it with one `d3d.TreeNotFound` naming the tree
and the discharge, before anything is pulled or written. Then it makes one `fetch_discharge` call (the EFIT run's
magnetics with `TAVEM` and `PSIREF`, MSE, the g-file block, the beam nodes of `beam_tree`, the profile fits of
`profile_tree` with the input points of its T_i fit only when you give it, the transport-code run of `transport_tree` only when you give it, and the machine description: `device=`, or `omas_root=` for the public
OMAS description of the discharge's period), plus a k-file of the EFIT run at every time in `times`. The k-file is
copied when you name it (`kfiles=[<path on the login host>]`, which takes precedence), else generated on the login
host from the run's own snap namelist (`\<EFIT tree>::TOP.NAMELIST`) with `write_kfile` on and EFIT's own MSE E_r
correction off (`mse_usecer=0`): EFIT in input mode 5 (k-files only, no solve) in a new directory under the
connection's scratch directory, removed after the copy. With `profile_tree` a second k-file per time is generated the
same way with EFIT's own correction on (`mse_usecer=1`, `mse_certree` an option) and stored apart
(`/efit/<tree>/kfiles_mse_er`); a k-file of one kind never counts as the other. EFIT's environment on the login host is an option with the
facility's documented values as defaults (`efit_setup`, `efit_executable`, `efit_grid`).
Then it makes the beam description on the login host (on by default, `make_beam_description=False` switches it off;
see "Beam description" below).
`dry_run=True` lists every command, the tree check, the generation's and the beam description's included.

`fit_kinetic_slice` composes the readers above: the measurements over 2 x `TAVEM`, flux storage from `PSIREF`, the Ip
and E-coil uncertainties by the k-file bit rule, MSE corrected with the IDA-lite E_r, the EFIT run's g-file as anchor
and start, the IDA-lite profiles with the checked Z_eff rule and the T_i coverage points, the beams from the power
nodes and the `nbi` description through the beam model (its fast-ion density in a second assembly of the profiles,
its fast-ion pressure and driven current as the sources; the driven current is flagged not validated by the model),
one thread. A live-fetched file needs no `beam_time_axis`: the beam time unit the file does not store is the module's
`d3d.BEAM_TIME_UNIT`, recorded as such in `fit.record['beams']['beams']['time_axis']` and per source (see the beam
time unit above). Every default is a keyword of the same name (`fit.record['front_end']` records the overrides and the
defaults' version; an unknown name is refused); `zeff_thresholds` and `beam_model` are updated entry by entry.
`setup_only=True` stops before the first solve and returns the assembled inputs (`fit.inputs['slice_data']`, the
`kinetic_slice_data`, with the measurement set, kinetic inputs, sources, beams and machine). With a case (or
`out_dir=`) the slice's directory receives `record.json`, `efit.geqdsk` (the anchor) and `fit.geqdsk`, written for a
converged fit only unless `write_gfile='always'` (then `fit.<status>.geqdsk`); with an export mesh `fit.geqdsk` is
the export solve's equilibrium and the fit's own solution is `fit_mesh.geqdsk` (see "Export solve"). Beside the
fit's g-file, whenever it is written, goes an Osborne p-file of the kinetic profiles the fit used, with the same name
and the suffix `.peqdsk` (`fit.peqdsk`, `fit.pfile`, `fit.paths['pfile']`; setting `write_pfile`, default True; see
"The p-file" below). `record.json` holds no memory
address and no path into the installed package: an object without a JSON form is written by its class or function
name, and the solver build by its library's file name and hash (`liboftpy_file`, `liboftpy_sha256`); the paths you
give (discharge file, mesh, IDA-lite file, beam description, output directory) are recorded as given, so two runs of
one slice from two install locations differ only there. The IDA-lite time the slice used is in
`fit.record['kinetics']['ida_lite']['time_choice']`. A refused input raises; with
`on_refusal='record'` it is returned as the status `refused_inputs` with its class, message and stage. Not done yet:
a check that the mesh resolves the pedestal (`fit.mesh_check` says it was not checked).

Resolution settings (for convergence studies; the defaults reproduce the validated route bit for bit).
`npsi=N` (TokaMaker's own name for a psi_N point count) sets every grid that carries a profile to N points together: the solver knots (the P' and FF'
tables TokaMaker receives; 129 by default), the input profile grid (201), the current model's physics grid (201) and
flux-surface-average geometry (200 / 201), the current-diffusion cells (N - 1; 100 by default), the anchor g-file
geometry the beam model uses (100 / 201) and the starting current (129). It does not change the comparison grid of
the pass-consistency criterion (129 points) or the points of the q check: both are part of what "consistent" means.
The lower-level form is `CurrentModelSettings(profile_points=N)` (whose own `npsi` is the flux-surface-average
geometry alone); `fit.record['npsi']` lists the grids set
and not set. `profile_resample` (default `'pchip'`) is how the file's profiles and their uncertainties reach the input profile
grid: the shape-preserving cubic (PCHIP) through the file's own points, which keeps the file's values at its points
and does not overshoot between them; `'linear'` is the earlier linear interpolation, kept for comparison
(`fit.record['profile_resample']`: method, grid and the file's point counts). The fast-ion density of the built-in
beam model or of a transport-code run follows the same setting onto the input profile grid: PCHIP in normalized
toroidal rho through the model's (run's) own points, or linear (`fast_ion_density(..., method=)`,
`transport_code_fast_ion_density(..., method=)`; the record's `fast_ion_density` entry). The fast-ion pressure and the
driven current are not resampled there: the current model reads them by PCHIP on the sources' own grid.
`file_points_in_grids` (default True)
keeps the profile file's own points through to the solver: every file point in [0, 1] (psi_N for IDA-lite, normalized
toroidal rho for the profile fits) is a point of the input profile grid with the file's own value, and the file
points with psi_N from 0.9 to the domain edge (0.995) are points of the current model's physics grid and solver knots
in every pass (placed by rho through the pass's equilibrium for the profile fits). A uniform point closer than the
knot rule's `min_gap` (1e-6) to a file point is the one removed, except the grid's ends 0 and 1, which always stay
where they are: a file point closer than `min_gap` to an end without being equal to it (a file whose first point is
3.6e-24, or whose last point below 1 is 7.7e-7 below it) is not a point of the grid, and the end stands for it (both
together would hold the same value one point apart and zero the PCHIP slope there; `points_at_ends` in the record).
Such a point is a knot position, not a measurement: its value still shapes the resample at the end, so no file
value is dropped. No other file point is left out or moved, and two close file points are both kept.
The solver knots keep 0 and 1 exactly and refuse a source point closer than `min_gap` to 0 without being 0 (none
can be with the default window from 0.9). N (`npsi`, or the grids' own counts) keeps its meaning: the uniform part
of each grid.
Within one consistent solve (one call of the pass-consistency loop, `current_model.consistent_solve`) the merge
decides once which uniform points it removes. The uniform points move with each pass's equilibrium and the file
points do not, so a uniform point lying about `min_gap` from a file point would otherwise be removed on one pass and
kept on the next; derivative estimates at that surface depend on the spacing of the neighboring points, and the
loop could alternate between the two grids without becoming consistent. The first merge of the physics grid and of
the knots in a solve therefore decides by the rule above, and every later pass of that solve removes the same
uniform points (by their index in the rule; they still move with the equilibrium); the next solve decides afresh.
A kept uniform point that comes within 1e-9 in psi_N of a file point (one surface) is removed for the rest of the
solve, so no grid holds two points at one place. Each pass record gives the merge (`merge_hold`: decided or held,
the points removed, how many the plain rule would have decided differently on that pass, and the removals by the
1e-9 guard), and the fit record's `center0` and `final_center` give the counts of that solve.
`fit.record['file_points_in_grids']` gives the counts of the input grid; the fit record's assembly gives those of
the knots (`knots['source_points']`) and the physics grid (`physics_grid`). `file_points_in_grids=False` gives the
uniform grids alone (the earlier grids, bit for bit). At the lower level the kinetic inputs carry the points as
`source_points` (`assemble_kinetic_inputs(..., source_points=...)`) and `CurrentModelSettings
.source_points_psin_min` (0.9) sets where they enter the physics grid and the knots; inputs without source points
use the grids of the rules alone.
`order` (2, 3 or 4; default 3; TokaMaker's `setup_model(order=)`) is the finite-element order of the solve: TokaMaker builds the higher-order
elements on the same triangle mesh, no other input changes, and a solve at order 3 takes about 1.8 times as long.
`nr` and `nz` (default 257 each; TokaMaker's `save_eqdsk(nr=, nz=)`) are the grid of the written `fit.geqdsk`
(`fit.record['eqdsk']['grid']`); it changes the file and the record's q profile, not the fit. `output_lcfs_pad` (1e-4) and
`output_truncate_eq` (True) are TokaMaker's `lcfs_pad` and `truncate_eq` of every written g-file: the file ends at
the solver's surface \f$ \hat{\psi} = 1 - 10^{-4} \f$ (`fit.record['eqdsk']['edge']`, see "Where the g-file ends"); every other export setting
is TokaMaker's.
The record's q profile (`fit.record['q_profile']`, |q|, a record that steers nothing) is on the same
\f$ \hat{\psi} \f$ grid as the file: `nr` points uniform from 0 to `1 - output_lcfs_pad`. The point at
\f$ \hat{\psi} = 0 \f$ is not traced; it is the closed-form axis value `q_axis['q0']` (`axis_point`). The other points
are traced on the fit-mesh equilibrium (`equilibrium: "fit mesh"`; with an export solve, `fit.geqdsk` comes from the
export equilibrium instead). A point whose trace fails is stored as null and counted (`n_failed`), never filled;
`edge_psi_n`, `n` and `rule` state the grid. `nr` therefore sets the length of this block as well as the file's grid.

The p-file (`fit.peqdsk`, `TokaMaker.kinetic.pfile`). An Osborne p-file: one block per quantity, a header
`<n> psinorm <key>(<units>) d<key>/dpsiN` and `n` rows of \f$ \hat{\psi} \f$, the value and its derivative with
respect to \f$ \hat{\psi} \f$, each written with six decimals, and the ion-species block `N Z A of ION SPECIES` last
(atomic number, charge and mass number of the impurity, the main ion and the beam ion: carbon, deuterium and the
beams' own ion). The blocks, in this order: `ne`, `te`, `ni`, `ti`, `nb`, `pb`, `ptot`, `nz1`; the densities
(`ne`, `ni`, `nb` of the fast ions, `nz1` of carbon) in \f$ 10^{20} \f$ m\f$^{-3} \f$, `te` and `ti` in keV, the
pressures (`pb` of the fast ions, `ptot`) in kPa. They are the profiles of the fit's final
assembly, evaluated as the fit evaluated them: the kinetic inputs at the fitted temperature factor `s_temp`, placed
with the fit's own \f$ \hat{\psi} \f$ to normalized toroidal rho map (which places the fast-ion pressure and every
profile tabulated on rho), and the fast-ion pressure times `s_pfast`; `ptot` is \f$ e (n_e T_e + (n_i + n_C) T_i) \f$
plus `pb`. The pressure factor `s_press` is applied to no block: the g-file's `PRES` is `s_press` times `ptot` (both
values are in `fit.record['pfile']['factors']`). The blocks are on the g-file's own \f$ \hat{\psi} \f$ column (`nr`
points uniform from 0 to 1), and each row is the solver's surface of the g-file's row: \f$ \hat{\psi}_{solver} =
\hat{\psi} (1 - 10^{-4}) \f$ with the default `output_lcfs_pad` and `output_truncate_eq`, so the file's last row is the
g-file's last surface; nothing is extrapolated, smoothed or clipped. The derivative column is `numpy.gradient` of the
written values on that column. `fit.record['pfile']` holds the path and SHA-256, the blocks with their units and what
each holds, the grid and the equilibrium it belongs to, the species, the factors, a check that the evaluation
reproduces the final assembly's kinetic pressure on its knots, and what six decimals keep of each block
(`precision`). No rotation or radial electric field block is written: the fit holds no rotation profile, and the
IDA-lite file's E_r enters only the MSE correction at the chords.

Export solve (`export_mesh=`, required: a mesh file or `False`). A fit iterates a few hundred solves on its own mesh;
the flux map of its final solve represents the pedestal current only as well as that mesh does, and on a mesh that is
fine enough for the fit itself the written equilibrium's edge current can still be smeared (on a validation slice
with an 8.5 mm wide edge-current peak, the peak of -Delta* psi / (mu0 R) in the flux map of an order-3 fit on the
example's `DIIID_mesh_fine.h5` was 0.73 of a 2 mm band-mesh reference, while its integral and everything the fit
determines agreed). With `export_mesh='<mesh>.h5'` the fit's FINAL state is solved ONCE more on that mesh, at the
order `export_order` (default 3, independent of the fit's `order`), in the profile form of the fit's own
solves: the `<j_phi>` table and P' table of the fit's final solve, its Ip and pax targets and F0, the fit's
separatrix as 128 isoflux points (psi_N = 1 by bisection along rays from the O-point with the fit solver's own
interpolation) with the fit's anchor weight, the fit's coil rows with each single-coil target at the fitted current,
the fitted coil currents, and the fit's psi interpolated onto the export nodes as the start
(`TokaMaker.kinetic.export`). The nonlinear tolerance, relaxation and iteration limit are the fit's (checked equal);
nothing is fitted again (no consistency passes, no bootstrap or fast-ion recomputation), and the hand-off never goes
through g-file arrays. It runs in the fit's process on a second TokaMaker object (the TokaMaker objects are
independent instances; the hand-off is also written to `export_state.npz` and reads back bit for bit,
`export.load_export_state`). The export mesh must hold the fit mesh's coils (checked before the fit).

| Case | `fit.gfile` | Files in the slice directory | `fit.record['export']` |
|------|-------------|------------------------------|-------------------------|
| `export_mesh=False` | `fit.geqdsk` (the fit mesh's solution) | as without the export | `{'on': False}` |
| export mesh, converged fit, export converged | `fit.geqdsk` = the export solve | `fit.geqdsk` and `fit.peqdsk` (export), `fit_mesh.geqdsk` (fit mesh), `export_state.npz` | `status='converged'`, solve, differences |
| export mesh, converged fit, export not converged | None (`ExportSolveWarning`) | `fit_mesh.geqdsk`, `export_state.npz`; no `fit.geqdsk`, no `fit.peqdsk` | `status='not_converged'` (or `'failed'`) with the solver's message |
| export mesh, fit not converged | as without the export | as without the export | `attempted=False` with the fit's status |

`fit.fit_mesh_gfile` and `fit.export_gfile` name the two files; the fit's status never depends on the export. The
export file is written by the writer of the fit's file (`TokaMaker.kinetic.export.write_kinetic_geqdsk`: the full
pressure with the fit's separatrix pressure, the facility sign convention of the discharge's directions, the
`nr`, `nz` grid). `fit.record['export']` holds the export mesh (path and SHA-256, as `record['mesh']`) and order, the
solver set-up, the hand-off (table sizes, targets, separatrix rays, start), the solve (`converged`, `error`,
`iterations`, `final_residual`, residual history, `solve_wall_s`), `wall_s`, the fit's and the export's Ip, axis
pressure, W, l_i, q_0, q_95 and outboard-midplane separatrix and their differences (`export_minus_fit`), and for each
written file the mesh and order it came from (`files`). After a converged export solve, the fit's own data rows
(its fit groups, channels, weights and conventions) are evaluated on the export equilibrium
(`fit.record['export']['rescore']`): the \f$ \chi^2 \f$ by group and in total beside the fit's own values, the same
rows re-evaluated on the fit-mesh state as a self-check, and \f$ l_i \f$, \f$ q_0 \f$, \f$ q_{min} \f$, the
edge-current peak and the outboard-midplane separatrix of both states side by side. This re-score is a record only:
no result, status, file or verdict depends on it. It is on by default; `fit_kinetic_slice(..., export_rescore=False)`
leaves it out (about one minute per fit) and the record says so. A solve that does not converge is never repeated with other
settings. The example notebook uses `DIIID_mesh_export.h5` (about 126,000 cells), stored next to it. Validated only
for order-3 fits on `DIIID_mesh_fine.h5` followed by an order-3 export on `DIIID_mesh_export.h5`: on seven validation
slices the export converged in 2-4 iterations (5-9 s), its edge-current peak was within 0.1 % of a full consistent
re-evaluation on the export mesh, and its edge current, separatrix, l_i, q_0, q_95 and W met the study's criteria
against fits on 2 mm band meshes (data chi^2 not compared). An order-2 fit followed by an order-3 export has not been tested.

MSE sigma, a record. `fit.record['mse_sigma_rescore']` holds the fitted state's MSE chi^2, total and per chord,
recomputed with the other MSE sigma: on the default route (which scores with the EFIT run's stored `1 / FWTGAM`) with
`SGAMMA / FWTGAM` of the k-file at the slice, on the profile-fit route (which scores with the switch-on k-file's
`SGAMMA / FWTGAM`) with the stored `1 / FWTGAM`; chords matched by index. It steers nothing and changes no weight of
the fit; "not stored" when the file does not hold the other sigma (`d3d.mse_sigma_of`, `d3d.mse_sigma_rescore`).

Current and field directions. Both directions of the plasma current and of the toroidal field are taken. The EFIT
run's g-file is read with the COCOS label of the measured current direction, 1 for Ip > 0 and 7 for Ip < 0
(`d3d.GFILE_COCOS_BY_IP_SIGN`; not a default, no override), so its flux, `F` and field components -- the poloidal
field enters the MSE E_r correction -- have their lab signs. A g-file whose `CURRENT` or `BCENTR` has the other sign
than the measured plasma current or `F0` is refused (`d3d.AnchorDirectionRefused`). The label, the rule and every
sign check of the file (`CURRENT`, `BCENTR`, `FPOL`, `SIMAG < SIBRY`, `QPSI > 0`) are in `fit.record['anchor']`. The
beams' co- or counter-current direction is the description's direction times the measured current direction. The
solver works with a positive plasma current: `fit.record['stats']`, `['q_profile']` (|q|) and `['boundary_solved']`
come from that solve, as `fit.record['frame']` states with the discharge's directions and the measured Ip; the fit's
own record (`fit.record['fit_record']`) holds its lab values, and `fit.geqdsk` is written in the facility's
convention (`CURRENT`, `BCENTR` and `FPOL` signed as in the lab, `SIMAG < SIBRY`, `QPSI > 0`).

Transport-code fast ions instead of the built-in model (explicit only). The fast ions -- pressure, density and driven
current -- come from the built-in model by default (`fast_ion_source='classical_slowing_down'`: the beams deposited
and slowed down classically, no orbit or transport effects). A stored autoONETWO run is used only when you name it:
```python
d3d.fetch_kinetic(147131, case.discharge_file, conn, times=[2.495], omas_root='<omas>', transport_tree='AOT')
fit = d3d.fit_kinetic_slice(case, 2.495, mesh='<mesh>.h5', ida_lite='<IDA-lite file>',
                            fast_ion_source='transport_code')            # transport_tree= names another run tree
```
The run's fast-ion pressure (`EQU:PRESS_BEAM`, the isotropic equivalent), fast-ion density (`NBI:ENBEAM`, in
quasineutrality) and beam-driven current (`NBI:J_NBCD`, `transport_driven_current`) are read at the run's nearest good
stored time (in `GOOD_TIMES` with `SUCCESS` 1) within `transport_max_offset_s` (10 ms; a tie goes to the earlier time;
no interpolation in time) and placed on the fit's surfaces by normalized toroidal rho. The run stores its currents in
the lab frame as `<J_phi R0/R>` (checked against its own total currents on three runs: the integral over the
volume divided by 2 pi R0 gives the stored total to 0.2 %); the driven current is multiplied by the run's own Ip
sign. Refused: a run that does not cover the slice (`TransportCodeNotCovered`); stored units or a time unit not
known, a radial grid that is not exactly 0..1, a negative pressure or density, the run's Ip or B_T sign against the
measured one, or the run's psi_N(rho) farther than `transport_psi_rho_max_diff` (0.02) from the anchor g-file's
(`TransportCodeRefused`). The beam description is optional on this route; when given, the built-in model runs for
comparison only. `fit.record['fast_ion_source']` states the run (its label, the EFIT run it used and its run date
at the stored time), the stored time
and offset, the points and units, the sign conversion, the coordinate check, the power balance and the comparison;
the `transport_*` keys of `d3d.KINETIC_DEFAULTS` are refused without `fast_ion_source='transport_code'`.
The run computed its fast ions from its own n_e, T_e, T_i and Z_eff, which need not be the fit's.
`fit.record['fast_ion_source']['profile_consistency']` states how far apart they are on the run's rho grid at the
stored time (relative difference (run - fit) / fit: largest, where, on axis, volume average), with a classical scaling
estimate of the implied change of the fast-ion pressure, p_fast ~ T_e^1.5 / n_e at a fixed source (an estimate only,
its limits stated). It is a record: it changes no input and refuses nothing; profiles the file does not hold
(`d3d.TRANSPORT_CODE_THERMAL_POINTS`, fetched with the run) are "not stored".
A run can hold stored times it marks good whose fast-ion content is far from that of the rest of the run.
`fit.record['fast_ion_source']['slice_against_run']` puts the stored time the slice uses against all good stored times
of the same run: the fast-ion energy (1.5 x the volume integral of the stored fast-ion pressure, with the anchor's
volume at the slice time for every stored time), the absorbed beam power and the energy per absorbed power, each with
the run's median, the value over the median and the fraction of good stored times below it. Also a record only: no
threshold, nothing refused. Look at it before trusting a single stored time.

Profile fits instead of IDA-lite (explicit only). A slice without an IDA-lite file is refused unless you name the
facility's automatic profile fits (ZIPFIT) as the profile source; they are never used automatically:
```python
d3d.fetch_kinetic(147131, case.discharge_file, conn, times=[2.495], omas_root='<omas>', profile_tree='<profile-fit tree>')
fit = d3d.fit_kinetic_slice(case, 2.495, mesh='<mesh>.h5', beam_description='<nbi>.h5', profile_source='profile_fits')
```
n_e, T_e, T_i (the carbon temperature) and the carbon density are read at the slice (`d3d.profiles_at`, linear in time
between stored times at most 40 ms apart; stored times in ms), interpolated onto normalized toroidal rho 0..1 and
placed on the fit's own surfaces by it. Z_eff is the named candidate of the carbon-density fit (Z = 6; the checked
rule is not used) and no midplane radius is supplied. The MSE is EFIT's own E_r-corrected MSE: the MSE block
(`TGAMMA`, `SGAMMA`, `FWTGAM` and the chord geometry) of the run's k-file at the slice generated with EFIT's correction
on, which corrects for the toroidal-rotation term only. It is refused when the file holds no such k-file at the slice,
when the stored k-file does not switch the correction on, or when EFIT did not apply it (`TGAMMA` equal to
`TGAMMAUNCOR`, as EFIT leaves it when it finds no rotation data). The T_i coverage check (the same check and
limit as on the default route) takes the input points of the profile-fit tree's own T_i fit (`ITEMPFIT:RAWDATA`,
fetched with the fits; `d3d.profile_fit_points_at`) from the stored time(s) the fit at the slice is taken from: their
position is the fit's own normalized toroidal rho, mapped to psi_N by the anchor g-file; points beyond rho 1 are
outside the plasma and are not used. `fit.record['ti_coverage_points']` records the rows, the counts and the mapping.
An IDA-lite file given with the profile fits is refused (`KineticOverrideRefused`): nothing of this route comes from
it; use the default route for the IDA-lite profiles and E_r.
`fit.record['kinetics']['sources_of']` states the source of the profiles, the MSE E_r, Z_eff, the T_i coverage points
and the midplane radius. Known differences from the IDA-lite route on the DIII-D validation suite: the pedestal sits
0.03-0.04 further in in psi_N, q95 is about 0.2 lower, and slices whose edge Z_eff from the carbon-density fit exceeds
6 are refused.

| Refusal | What to supply |
|---------|----------------|
| `KineticInputMissing: mesh / ida_lite / beam_description ... (required, no default)` | the file (for `ida_lite`, or name the profile fits with `profile_source='profile_fits'`; for `beam_description`, or make it with `fetch_kinetic` into the case) |
| `KineticInputMissing: the beam description is to be made ...: pass omfit_command=[...]` | the OMFIT launcher on the login host, or `make_beam_description=False` and a description of your own |
| `KineticInputMissing: a beam description ... the discharge file does not record it` | move that file away (the fetch then makes one), or pass `make_beam_description=False` and give it to the fit |
| `BeamDescriptionError` | the OMFIT run failed or timed out: the message ends with the end of OMFIT's log; the run's directory is kept on the login host |
| `TreeNotFound: tree ... cannot be opened for discharge ...` | a named tree does not exist for the discharge: check the tree name and the discharge number |
| `KfileGenerationError: ... Invalid line in namelist` | the stored snap namelist holds a line this EFIT build rejects: pass `kfiles=[...]`, or fetch with `generate_kfile=False` and state `ip_sigma` / `e_coil_sigma` in the fit |
| `KineticInputMissing: ... holds no k-file of <tree>` | fetch it with `fetch_kinetic`, or state the uncertainties in A |
| `mse_from_kfile=True: no k-file of EFIT run ... with EFIT's MSE E_r switch on` | profile fits: fetch with `fetch_kinetic(..., profile_tree=...)`, which generates it |
| `KineticInputMissing: ... takes the input points of the ion-temperature fit` | profile fits: fetch with `fetch_kinetic(..., profile_tree=...)`, which stores them |
| `KineticOverrideRefused: ida_lite: an IDA-lite file is not taken with profile_source='profile_fits'` | drop `ida_lite=`, or use the default route |
| `KineticInputMissing: ... no finite input point of ITEMPFIT` | the T_i fit has no input point at the slice: T_i is not measured there |
| `KineticOverrideRefused: unknown override(s)` | name a key of `d3d.KINETIC_DEFAULTS` |
| `KineticInputMissing: ... no transport-code run` / `... lacks [...]` | fetch it with `fetch_kinetic(..., transport_tree=...)` |
| `TransportCodeNotCovered` | the run has no good stored time within `transport_max_offset_s` of the slice: use the built-in model |
| `TransportCodeRefused: ... orientation mismatch` / `... coordinate mismatch` | the run does not match the discharge's directions or the anchor's flux-surface map: use the built-in model |
| `AnchorDirectionRefused` | the EFIT run's g-file of the slice has a `CURRENT` or `BCENTR` of the other sign than the measured plasma current or `F0`: check that the g-file and the measurements are of the same discharge and run |
| `SolverOutputBuffered` | set `GFORTRAN_UNBUFFERED_PRECONNECTED=y` before Python starts |

#### Beam description
The built-in fast-ion model takes the geometry, energy, current fractions and optics of each beam line from an IMAS
`nbi` description of the discharge (HDF5 in the OMAS layout); only the injected power comes from the discharge file's
beam nodes. The public fetch of the nodes does not provide it.

Made by the fetch. `fetch_kinetic` makes it on the login host with OMFIT, the way the facility's own beam-input
script does: the OMFIT `RABBIT` module, its `DIII-D_BEAMS` beam data mapped to OMAS (`nubeam_to_omas`) and saved.
The module ships the small OMFIT script that does this (`d3d.OMFIT_BEAM_SCRIPT`); the fetch writes it into a new
directory of its own under the scratch directory, runs it there once, copies the description back and removes the
directory. The run is direct (not through the facility's batch scheduler, as the k-file generation): about two
minutes on one core of the login host. It lands beside the discharge file as `beam_description.h5`
(`d3d.beam_description_path(file)`, in a case `case.beam_description`), and the discharge file records it (item
`beam_description`: file name, SHA-256, time range of `nbi/time`, trim window and the request; `describe_shot_file`
lists it and `time_coverage` reports whether a slice time lies in its time range).
```python
d3d.fetch_kinetic(147131, case.discharge_file, conn, times=[2.495], omas_root='<omas package directory>',
                  omfit_command=['python', '-u', '<OMFIT source>/omfit/omfit.py'],
                  omfit_pythonpath=['<OMAS checkout>'])        # only when your OMFIT needs one in front
print(case.beam_description)                                   # cases/147131/beam_description.h5
```

| Argument of `fetch_kinetic` | Default | What it is |
|-----------------------------|---------|------------|
| `make_beam_description` | `True` | make it when it is not beside the discharge file or does not cover `times`; `False`: nothing about it is done |
| `omfit_command` | none (required to make it) | the OMFIT launcher on the login host as a list of words; the script name and its arguments follow it |
| `omfit_setup` | `[['module', 'purge'], ['module', 'load', 'omfit']]` | commands that prepare OMFIT (`d3d.OMFIT_SETUP_DEFAULT`) |
| `omfit_pythonpath` | none | absolute directories put in front of `PYTHONPATH` |
| `beam_trim_tmax` | from `times` | end of the trim window [s] |
| `remake_beam_description` | `True` | make it again when the recorded one does not cover a requested time |
| `beam_scratch_dir` | the connection's | absolute directory on the login host for the run |
| `beam_timeout_s` | 900 | timeout of the OMFIT run [s] |

Trim window. The beam module trims the beam waveforms to a time window whose default ends at 6.0 s, so a slice
after that has no beam power in the description and is refused (`d3d.BeamSplitOutsideWindow`). The fetch sets the
window from 0 to the latest time in `times` plus 0.5 s, never ending before 6.0 s (`d3d.beam_trim_window`), or to
`beam_trim_tmax`; the window used is recorded. A recorded description that covers every requested time is not made
again; one that does not is made again with a covering window (with `remake_beam_description=False` it is reported
as not covering and kept). A file at that path which the discharge file does not record (made by hand, for another
discharge, or changed since) is refused, never used or replaced by the fetch. A run that fails or times out raises
`d3d.BeamDescriptionError` with the end of OMFIT's log, after recording the failure; nothing is retried, nothing
partial is written (a description already there is kept), and the run's directory is kept on the login host for
inspection.

In the fit. `fit_kinetic_slice(case, t, ...)` without `beam_description=` takes the case's `beam_description.h5`
and records its path and SHA-256, with `from_case` and whether the discharge file records that file
(`fit.record['beam_description']['recorded_by_fetch']`). A path passed as `beam_description=` always wins; without
a case nothing changes (the path is required). With `fast_ion_source='transport_code'` the case's file is not taken
unless passed.

By hand. Without the fetch, make it on a host with OMFIT and the facility's data: load OMFIT's `RABBIT` module,
set the experiment's shot and device (`DIII-D`), set the `DIII-D_BEAMS` physics settings `trim_tmin` and `trim_tmax`
(the module trims to `trim_tmin = 0` .. `trim_tmax = 6.0` s by default: extend `trim_tmax` past your latest slice),
run the `DIII-D_BEAMS` script `nubeam_to_omas` on an empty ODS and save it (`ods.save('<dir>/nbi_ods_<shot>.h5')`).
The facility's RABBIT beam-input script does the same and also writes a `beams_<shot>.dat` (not used here). The
module's own script is `d3d.OMFIT_BEAM_SCRIPT`, run as
`<OMFIT launcher> <script>.py shot=<shot> "output_path='<absolute dir>'" trim_tmin=0.0 trim_tmax=<s>`. Pass the file
as `beam_description=` (keep `make_beam_description=False` in the fetch if you put it beside the discharge file).

### Plots of the written files
`TokaMaker.kinetic.plotting` plots the files a fit writes, read back from disk, so a figure shows exactly what the fit
handed over; nothing is computed, smoothed or rescaled. Each function takes a path (or the object its reader
returns), an optional figure and a dict of axes (`ax=`), returns `(fig, ax)`, does not call `plt.show` and saves only
with `filename=`; matplotlib is imported only when a function is called.

```python
from OpenFUSIONToolkit.TokaMaker.kinetic.plotting import plot_gfile_summary, plot_pfile_summary, plot_fit_summary

fig, ax = plot_gfile_summary('fit.geqdsk', label='kinetic fit', compare='efit.geqdsk',
                             compare_label='reference EFIT', record='record.json')
fig, ax = plot_pfile_summary('fit.peqdsk', gfile='fit.geqdsk', record='record.json')
fig, ax = plot_fit_summary('record.json', filename='fit_summary.png')
```

- `plot_gfile_summary`: the flux map (contours of \f$ \hat{\psi} \f$ of `PSIRZ`, the boundary, the limiter and the
  axis) and \f$ |q| \f$, `PRES` [kPa], \f$ P' \f$ and \f$ FF' \f$ on the file's uniform \f$ \hat{\psi} \f$ column. A
  second g-file (`compare=`) is drawn dashed under the caller's label; with `record=` the record's on-axis value
  `q_axis['q0']` is a marker at \f$ \hat{\psi} = 0 \f$.
- `plot_pfile_summary`: the p-file's densities, temperatures and pressures in its own units; the thermal pressure is
  drawn as `ptot - pb`. With `gfile=` the g-file's `PRES` is drawn dashed on the pressure panel, labeled as
  `s_press` times `ptot` (with `record=`, with the fitted value): the g-file carries the pressure factor and the
  p-file does not, and neither curve is rescaled.
- `plot_fit_summary`: the normalized residual `weight * (reconstructed - measured) / measured_error_upper` of every
  used channel of `record['fit_record']['constraints']`, by group, and \f$ \chi^2 \f$ per channel of each group of
  `record['chi2']['scored_all']` (descriptive: divided by the channel count, not the degrees of freedom); the groups
  the fit was fitted to (`record['chi2']['fit_groups']`) are filled, the groups only scored are hatched. A record
  without a constraint table (a refused fit) is refused.

### Optional checks
Checks return a report and steer nothing; no fetch or fit needs them. `d3d.time_coverage(file, t)` says whether each
fetched item covers `t`. Time bases the server stored with no unit are read by stated rules, named in the report's
`time_base` (`[ms, the reader's unit (...); server silent]`): EFIT's `MTIME`/`GTIME`/`ATIME` in ms, a Thomson `TIME`
node in `d3d.THOMSON_TIME_UNIT` and the time dimension of the beam power and voltage nodes in `d3d.BEAM_TIME_UNIT`
(both `'ms'`, the facility's convention as OMAS `d3d.py` maps it); a stored unit is always used instead, and files
written before these rules were stated are read the same way, unchanged. `d3d.thomson_check(file, t, window_s=..., coordinate_of=f, max_gap_s=...)` counts the
Thomson points near `t` and, with a map `f(R, Z)` onto the profile fit's coordinate, gives the normalized differences
between the Thomson points and the fitted profiles.

### Common failures
| Message | Meaning and what to do |
|---------|------------------------|
| `Connection: no control_path ...` | the fetch only uses a connection you opened: open one and pass its socket (see Connection) |
| `fetch step 'check_master' failed ... the ssh connection you opened is not open` | your connection is closed (or the socket path is wrong): open it again yourself, then call again |
| `fetch step 'pull' failed (return code 255)` | the connection dropped during the pull: open it again; what was stored is kept, call again |
| `fetch step 'pull' failed (return code 1) -- ...` | the pull itself failed on the login host (Python or MDSplus not found, data server unreachable): check `setup`, `python`, `server` |
| `... timed out after N s` | a command ran longer than its timeout (`Connection.timeout_s` for the pull) |
| `required item 'magnetics' ... is not available from tree ...` | the EFIT tree has no run for this discharge, or the name is wrong; the message names a missing required node and the server's error |
| `TreeNODATA` / `TreeNNF` on optional nodes in `describe_shot_file` | normal: the tree holds no stored uncertainty, chi-squared value, `PSIREF`, `A7GAM`, ...; recorded, not an error |
| `stores no plasma-current fit weight or uncertainty` | pass `ip_sigma='kfile'` (with a k-file of the discharge in the file) or `ip_sigma=<A>` |
| `stored uncertainty x fit weight is not 1` | the tree's stored uncertainties disagree with its weights: the group is refused; use the k-file route |
| `coil turns of the description and of the mesh differ` | use a description with the mesh's turns, or state `coil_turn_conversion='per_mesh_turn'` |
| `pass mesh_coil_turns=...` | the coil currents are checked against the solver mesh's coil turns: pass them |
| `stored unit '' is empty` | state the unit of that node (`units={node: unit}`) |
| `profile fit ...: no time base` | the profile fits' time dimension has no stored unit: state it (`time_axis=(dimension, unit)`, e.g. `(1, 'ms')`) |
| `beam ...: power node ... has no usable time base` | the stored time unit is not a time unit (refused) |
| `beam ... outside the stored range` | no stored time unit; slice time outside the node's range in `BEAM_TIME_UNIT` |
| `beam ...: the power by tag ... and by node path ... differ` | the two power nodes of a beam disagree: check which is right before fitting |
| `beam ...: injects ... but none of its unit groups ... holds power within ...` | the beam description has no power for that source in the window (`d3d.BeamSplitOutsideWindow`): check the description's time base against the discharge's; power from outside the window is not used |
| `EFIT run ...: TAVEM not readable: the discharge file holds no node /efit/<tree>/aeqdsk/TAVEM ...` | the file's magnetics item was fetched before `TAVEM` was requested (a `TAVEM` fetched as an `extra` node is not read, and the message says so): call `fetch_discharge` on the file again with the current version, which fetches only the nodes it lacks; or state the window (`time_window=` [s] of the readers, `time_window_rule=<seconds>` of `fit_kinetic_slice`) |
| `EFIT run ...: TAVEM not readable: ... recorded as not available by the fetch` | the server did not deliver `TAVEM`: fetch again with `refetch=True` if it now does, or state the window as above |
| `flux_reference ... is not a flux-loop label` | the reference loop is not in the machine description (labels and the name you give are compared without blank padding) |
| `kfile=True: name the uncertainty model with sigma_model=...` | the k-file route has no default model: name one |
| `holds discharge A, not B` | the file belongs to another discharge: one file per discharge |
| `... do not match the checksum written with them` | the file was changed after it was written: fetch the node again (`refetch=True`) or restore the file |
| `has format version 1` | the file was written by an earlier version: fetch into a new file |
| `t = ... is not a stored EFIT (MTIME) time` | choose one of the stored times listed |
| `MSE is not in the discharge file` | fetch it with `mse=True` (only that is fetched) |
| `the EFIT run's stored arrays do not state ...` | pass `time_window` and `flux_storage` (or use `kfile=True`) |
| `EFIT arrays: PSIREF absent` | `flux_storage='relative'` needs the reference flux, which the tree may not hold: use the k-file route, or state `'absolute'` only if it is |
| `the EFIT run stores no reference flux PSIREF at this time` | the run wrote no a-file result at this time (its `ATIME` holds fewer times than `MTIME`); the reference flux is matched to the slice time exactly, never interpolated: choose a time it holds, or use the k-file route |
| `... the time axis cannot be decided` | an array whose two axes both have the length of the time base: refused rather than guessed |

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
