TokaMaker: 2D static and time-dependent Grad-Shafranov Equilibria     {#doc_gs_main}
================

[TOC]

\image html tokamaker_logo.png width=25%

TokaMaker solves variants of a system of equations corresponding to Ideal MHD force balance
for an axisymmetric plasma in response to actively and passively driven currents in nearby
conductors (eg. coils and structures).

\f[
\Delta^* \psi = 
\begin{cases}
    -\frac{1}{2}\frac{\partial F^2}{\partial \psi} - \mu_0 R^2 \frac{\partial P}{\partial \psi} & \text{if } \textbf{r} \in \mathcal{P}\\
    -R \mu_0 J_{\phi} & \text{if } \textbf{r} \in \mathcal{S},\mathcal{C} \\
    0 & \text{elsewhere;}
\end{cases}
\f]
where \f$ \mathcal{P} \f$, \f$ \mathcal{S} \f$, and \f$ \mathcal{C} \f$ are axisymmetric domains corresponding to the plasma, passive conducting structures (eg. vacuum vessels), coils respectively.

TokaMaker should primarily be used through the python interface using the \ref OpenFUSIONToolkit.TokaMaker "OpenFUSIONToolkit.TokaMaker" python module
and the \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker "OpenFUSIONToolkit.TokaMaker.TokaMaker" and \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker_equilibrium "OpenFUSIONToolkit.TokaMaker.TokaMaker_equilibrium" classes.

\section doc_gs_main_ex TokaMaker examples
The following examples illustrate usage of TokaMaker to compute different Grad-Shafranov equilibria. For examples of how to create
new meshes, see \ref doc_gs_main_mesh_ex.

### Fixed Boundary Equilibria
 - \subpage doc_tMaker_fixed_ex1
 - \subpage doc_tMaker_fixed_ex2

### Free Boundary Equilibria
 - \subpage doc_tMaker_ITER_ex2
 - \subpage doc_tMaker_HBT_ex2
 - \subpage doc_tMaker_DIIID_ex2
 - \subpage doc_tMaker_DIIID_ex4
 - \subpage doc_tMaker_CUTE_ex2
 - \subpage doc_tMaker_LTX_ex2
 - \subpage doc_tMaker_ITER_ex3
 - \subpage doc_tMaker_MANTA_ex2
 - \subpage doc_tMaker_ARC_ex2
 - \subpage doc_tMaker_SPARC_ex2
 - \subpage doc_tMaker_MASTU_ex1

### Equilibrium Reconstruction
 - \subpage doc_tMaker_ITER_ex4

### Dipole Equilibria
 - \subpage doc_tMaker_dipole_ex2

### Mirror Equilibria
 - \subpage doc_tMaker_wham_ex2

### Other workflows/examples
 - \subpage doc_tMaker_ITER_ex5
 - \subpage doc_tMaker_HBT_ex3
 - \subpage doc_tMaker_CUTE_ex3
 - \subpage doc_tMaker_CUTE_ex4
 - \subpage doc_tMaker_CUTE_ex5
 - \subpage doc_tMaker_ARC_ex3
 - \subpage doc_tMaker_ARC_ex4
 - \subpage doc_tMaker_DIIID_ex5
 - \subpage doc_tMaker_GPEC_ex1
 - \subpage doc_tMaker_blanket_vde_ex
 - \subpage doc_tMaker_DIIID_ex3

### Deprecated workflows
 - \subpage doc_tMaker_ITER_ex4-legacy

\section doc_gs_main_opts Model options
Settings that change the model being solved (eg. free- or fixed-boundary, limiters, dipole and mirror configurations)
are described in:
 - \subpage doc_tokamaker_model_options

\section doc_gs_main_ballooning Ballooning stability
The infinite-n ideal MHD ballooning stability of any TokaMaker equilibrium with nested flux surfaces can be tested with
\ref OpenFUSIONToolkit.TokaMaker.ballooning.compute_ballooning_stability "compute_ballooning_stability":

~~~{.py}
from OpenFUSIONToolkit.TokaMaker.ballooning import compute_ballooning_stability
results = compute_ballooning_stability(mygs, npsi=40)
unstable = results['valid'] & ~results['stable']
print(results['psi_N'][unstable])
~~~

`stable` means that no instability was found with the settings used. **An unstable surface can be reported as stable**, so
keep the following in mind:

| Cause | Where it matters | What to do |
|---|---|---|
| Testing only \f$ \theta_k = 0 \f$ | Above the first stability boundary, where a surface can look "second stable" at one angle and be unstable at others | Keep the default scan of 16 angles. `ballooning_stable` and `ballooning_eigenvalue` test one angle per call |
| Too few poloidal turns | Low magnetic shear (near the axis or a minimum in \f$ q \f$), where modes are very wide | Leave `nturns` at its default, which is set from the shear |
| Nearly zero shear | Very close to a minimum in \f$ q \f$ | Do not rely on the result there. A warning is given if such a surface is reported as stable |
| Using the sign of `lambda` | Just above the Mercier limit, where `lambda` can still be positive | Use `stable` and `D_I` (\f$ D_I > 0 \f$ is unstable) |
| Coarse poloidal grid | Low shear or large pressure gradient | Repeat marginal results with a larger `ntheta` |
| Surfaces that failed | Any | They have `valid` False. Check it, not only `stable` |
| Modes outside the model | Pedestals, low mode numbers | A stable result does not cover finite-n, resistive or kinetic modes |

The value of `lambda` on a stable surface is not a stability margin. For a margin, find the pressure gradient at which the
surface becomes unstable using \ref OpenFUSIONToolkit.TokaMaker.ballooning.ballooning_scale_pressure "ballooning_scale_pressure".
Also note that `dq/dpsi` is negative for ordinary (positive) shear when \f$ I_p > 0 \f$, as \f$ \psi \f$ decreases outward.

The equations, references and further limits are given in the
\ref OpenFUSIONToolkit.TokaMaker.ballooning "ballooning module documentation", and \ref doc_tMaker_GPEC_ex1 shows an application
to a negative triangularity pedestal.

\section doc_gs_main_conv Conventions
 - \subpage doc_tokamaker_current_conventions

\section doc_gs_main_geqdsk gEQDSK files and COCOS
TokaMaker writes gEQDSK files natively in COCOS 7 (O. Sauter and S. Yu. Medvedev, Comput. Phys. Commun. **184**, 293 (2013)):
\f$ \psi \f$ per radian, decreasing outward for \f$ I_p > 0 \f$, with \f$ \phi \f$ counter-clockwise seen from above. The solver
requires \f$ I_p > 0 \f$. All COCOS rules for g-files are in the \ref OpenFUSIONToolkit.TokaMaker.cocos "TokaMaker.cocos" module.

 * Writing: \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.save_eqdsk "save_eqdsk()" writes COCOS 7 by default, unchanged from
   earlier versions. `cocos=k` (1-8 or 11-18) converts the native file to COCOS k in Python, and `ip_sign=-1` writes the mirror
   state with the plasma current reversed. `keep="lab"` keeps the physical directions of \f$ I_p \f$ and \f$ B_0 \f$ when
   \f$ \phi \f$ changes direction; `keep="numeric_signs"` keeps their numerical signs. With the default `keep`, `cocos=2` gives the
   same file as before (\f$ \psi \f$, \f$ P' \f$ and \f$ FF' \f$ negated; \f$ F \f$, \f$ B_0 \f$, \f$ I_p \f$ and \f$ q \f$ kept).
 * Reading: \ref OpenFUSIONToolkit.TokaMaker.eqdsk.read_geqdsk "read_geqdsk()" takes the file's COCOS index (default 1), or
   `cocos="identify"` with `odd_phi` and `psi_per_radian`, which cannot be read from a file. A stated index that the file's signs
   contradict is used as given, with a warning.
 * Converting raw g-file data: `cocos.convert_geqdsk()`, `cocos.reverse_ip()`, `cocos.reverse_bt()`; identifying and checking:
   `cocos.identify_cocos()`, `cocos.check_cocos()`.

\section doc_gs_main_lcfs Plasma integrals at the boundary (cut-cell quadrature)
The setting `lcfs_rule` (\ref OpenFUSIONToolkit.TokaMaker._core.tokamaker_settings "TokaMaker settings") selects how
the plasma source and the plasma integrals (current, stored energy, volume, ...) treat the cells crossed by the LCFS:

- `lcfs_rule = 1` (default): cut-cell quadrature, described below.
- `lcfs_rule = 0`: point test. The integrals are evaluated at the quadrature points of each cell in the plasma region,
  and a point contributes only if it lies inside the LCFS (\f$ \psi > \psi_{LCFS} \f$ and on the plasma side of the
  X-point half-planes). This was the only rule in v26.9 and earlier.

With the point test, when the pressure gradient or the current density is finite at the LCFS (for example pedestal
profiles from reconstructions), the assembled source changes by a finite amount whenever a quadrature point crosses
the boundary between two nonlinear iterations, and the Picard iteration can end in a limit cycle (period 2 or 3, often
with a nearly constant residual) instead of converging.

The cut-cell quadrature removes this jump. In each plasma-region cell the plasma part is the part where the
linear interpolant of \f$ \psi - \psi_{LCFS} \f$ on the cell's vertices is positive (also restricted by the X-point
half-planes); the cell's quadrature rule is mapped onto triangles covering that part, and the flux functions are
evaluated at \f$ \max(\psi, \psi_{LCFS}) \f$. A cell wholly inside the LCFS gets its standard rule, which the clipped
rule reduces to exactly, so these integrals are continuous functions of the nodal \f$ \psi \f$, of \f$ \psi_{LCFS} \f$
and of the X-point locations. The half-planes are those of the point test: the cut at every X-point and the second
cut across the core axis of the active X-point, so both quadratures integrate over the same plasma region. The same
quadrature is used for the right-hand side and the target rows of the solve,
the reported global quantities (`get_stats`, `get_globals`), the plasma current and diamagnetic flux fit constraints,
the `jphi-linterp` current normalization, the bootstrap current integrals, the plasma-coil mutual inductances, the
loop voltage, and the plasma terms of the time-dependent and linear-stability operators (`setup_td`, `step_td`,
`compute_linear_stability`, and the toroidal-field coupling of time-dependent MUG runs), so the reported plasma
current equals the current of the solved source and a time-dependent run or stability analysis starts from an
equilibrium its own operator holds in balance. With the bounding-flux terms (`include_bounds=True`, the default of
`compute_linear_stability`) the linearized stability operator also includes the motion of the LCFS with
\f$ \psi \f$: a contour integral along the LCFS of the source there times
\f$ (\delta\psi - \delta\psi_{LCFS})/|\nabla\psi| \f$, which matters when the pressure gradient or current density is
finite at the LCFS (in one ITER test case it doubles the vertical growth rate, bringing it in line with a
time-dependent run). The point test has no such term. Without the bounding-flux terms \f$ \psi_{LCFS} \f$ is held
fixed and so is the plasma part of each cell (the boundary of a diverted plasma could otherwise only move through the
X-point, where \f$ 1/|\nabla\psi| \f$ diverges); the Jacobian of the time-dependent solve (its preconditioner) also
holds it fixed.

The continuum problem is unchanged; only the integration over the cells crossed by the LCFS differs, by the mesh's own
boundary discretization error. Converged results therefore differ slightly between the two rules (on the meshes
tested 1e-5 to 1e-3 relative in stored energy and q; in q95 a median of 2e-4 and up to 5e-3); `lcfs_rule = 0`
restores the rule of v26.9 and earlier (see \ref doc_gs_main_versions). Not changed: point evaluations of fields and profiles (`get_field_eval`,
`get_jtor_plasma`) and the pointwise pressure fit constraint. Changes of the plasma topology remain discontinuous with either quadrature: an
X-point appearing or a change of the active X-point, a switch between diverted and limited plasmas, and the choice of
the O-point between two maxima of nearly equal flux.

### Negative quadrature weights {#doc_gs_main_lcfs_weights}
Some weights of the cut-cell quadrature can be negative. This does not affect the use of TokaMaker, but matters for code
that adds plasma integrals.

**What happens:** in a cell cut by an X-point half-plane, the rule adds and subtracts contributions from the kept and the
removed part of the cell, so that integrals stay continuous as the half-plane moves. Individual weights, usually near an
X-point, can then be negative. Cells cut only by the LCFS and cells wholly inside the plasma have non-negative weights.

**When it is safe:** the weights still sum to the area of the plasma part, and the rule is exact for the same polynomials
as the standard rule of the cell. Integrands that are smooth across a cell are therefore integrated accurately, whatever the
sign of the weights.

**When it is not:** if a non-negative integrand varies strongly within a cell, its integral over the cell can come out
negative, and a matrix that should be positive (semi-)definite can become indefinite. Take care with:
 - mass-like or energy-like matrices and quadratic forms
 - integrands with factors such as \f$ 1/|\nabla\psi| \f$, which peak at an X-point
 - profiles that are steep or have kinks near the LCFS
 - anything that uses the points individually instead of summing over the cell (binning, minima and maxima, thresholds,
   sampling)

For example, with this rule the plasma inertia matrix of the \ref doc_gs_main_stab "linear stability" analysis, which contains
\f$ 1/|\nabla\psi|^2 \f$, has directions of negative inertia at the X-point, and these appear as false unstable modes. Such
a mode can be recognized as an extra unstable mode localized at the X-point, next to the expected ones. It is not specific to
density profiles. On the ITER test case at order 2, with a uniform density of 5E2 kg/m^3 (unphysically large), `omega=1.E2` and
`include_bounds=False`, the leading growth rate is 139 /s with the standard rule and 6.65 /s with `nonneg`. At order 3 the same
case does not show it.

\warning The regression tests do not detect these false modes if `nonneg` is removed from the inertia matrix
(`build_linearized` in `grad_shaf_td.F90`). Repeat the case above by hand when that code changes.

**What to do:** pass `nonneg=.TRUE.` to \ref oft_gs::gs_plasma_cell_quad "gs_plasma_cell_quad()". The rule then covers only the
kept part, with non-negative weights and the same polynomial exactness. The integral is no longer continuous as a half-plane
enters a cell, which can bring back the limit cycles described above. For this reason it is not the default, and the
equilibrium source, with everything that must match it (such as the linearized plasma current), should keep the standard rule.

**New code:** anyone adding a call to `gs_plasma_cell_quad` should decide which of the two rules the integrand needs. Of the
present calls only those for the plasma inertia use `nonneg`. The others sum over cells, mostly with smooth integrands: on the
ITER test case the choice of rule changes the global quantities and the loop voltage by less than 1E-8 (relative).

\section doc_gs_main_anderson Anderson acceleration of the nonlinear iteration
The nonlinear Grad-Shafranov solve (\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.solve "solve()") is a
fixed-point (Picard) iteration \f$ x_{k+1} = G(x_k) \f$: each iteration computes the plasma source from the current
flux, solves the linear problem for the new flux (fitting coil currents, scale factors and eddy currents to the
targets and constraints) and under-relaxes the result, \f$ x_{k+1} = x_k + \beta f_k \f$ with the residual
\f$ f_k = G(x_k) - x_k \f$ and \f$ \beta = 1 - \f$ `urf`. By default this iteration is accelerated with Anderson
acceleration (Anderson 1965; type-II, Fang and Saad 2009, Walker and Ni 2011), which combines the last `aa_depth`
iterations:
\f[
x_{k+1} = x_k + \beta f_k - \sum_{i=1}^{m} \alpha_i \left( \Delta x_i + \beta \Delta f_i \right),
\qquad \alpha = \arg\min_\alpha \left\| f_k - \sum_{i=1}^{m} \alpha_i \Delta f_i \right\|_2 ,
\f]
where \f$ \Delta x_i \f$ and \f$ \Delta f_i \f$ are the differences between successive iterates and residuals and
\f$ m \le \f$ `aa_depth`. The coefficients minimize the residual of the combination of earlier iterates, linearized
about them, which extrapolates where the plain iteration converges slowly.

\note Anderson acceleration is on by default (`aa_depth = 5`). v26.12 and earlier used the plain under-relaxed Picard
iteration (`aa_depth = 0`, see \ref doc_gs_main_versions).

\subsection doc_gs_main_anderson_settings Settings
The relevant \ref OpenFUSIONToolkit.TokaMaker._core.tokamaker_settings "TokaMaker settings" can be changed at any time,
taking effect after a call to \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.update_settings "update_settings()".

| Setting | Default | Description |
|---------|---------|-------------|
| `aa_depth` | 5 | Number of previous iterations combined (integer from 0 to 10); 0 uses the plain under-relaxed Picard iteration. Larger depths give little further improvement. The maximum is the parameter `gs_aa_max_depth` in `grad_shaf.F90`, which can be changed before compiling |
| `urf` | 0.2 | Under-relaxation factor: weight kept on the previous flux in a plain Picard step. With acceleration it sets the mixing of the newest Picard update (weight \f$ 1 - \f$ `urf`), and it is used as before for the first iterations and wherever acceleration is not used |
| `nl_tol` | \f$ 10^{-6} \f$ | Absolute tolerance on the residual of the nonlinear solve, unchanged |
| `maxits` | 40 | Maximum number of nonlinear iterations, unchanged |

\subsection doc_gs_main_anderson_details When acceleration is used
 - The first two iterations of each solve are plain (under-relaxed) Picard steps, and the change from the initial
   guess is not used, as the initial guess is generally not consistent with the targets (eg. coil currents are refit
   in the first iteration).
 - Fields from the previous iteration that the next update depends on (the wall eddy flux when shape targets are used
   with time dependence, and the vacuum flux when hard O-point targets are used) are accelerated together with the
   flux. The accelerated values are used only in the fit of the next iteration: the convergence check and the outputs
   use the fields of the current coil and eddy currents, so the returned flux is consistent with the returned
   currents. With `mode = 0` (\f$ F' \f$ profiles) the \f$ FF' \f$ source is quadratic in the \f$ F' \f$ scale, which
   is then also accelerated. Other scalars carried over from the previous iteration are not accelerated: the
   \f$ FF' \f$ scale with a diamagnetic flux target and `mode = 1`, and the toroidal flux of profiles given on
   toroidal flux.
 - Plain Picard steps are taken, and the history is discarded, while O-point targets are ramped (the first 6
   iterations), while the step toward a diamagnetic flux target is limited, while the toroidal flux map is stale and
   while a profile is iterated from its own state of the previous iteration (eg. the sawtooth reset of the bootstrap
   current profile in \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.solve_bootstrap "solve_bootstrap()", until it
   is frozen).
 - The single frozen-source step of \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.lin_solve "lin_solve()" (used by
   linearized reconstruction fits) is not accelerated, as it has no earlier iterations to combine.
 - Equilibria advanced together with \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.multistep "multistep()" each
   have their own history, which describes the iteration for fixed inputs. It is therefore discarded whenever targets,
   constraints, profiles, coil regularization or settings are set between calls, even to the same values. If inputs
   are updated before every call to couple equilibria to each other, every step is a plain Picard step. Several calls
   between updates allow each equilibrium to be accelerated, but convergence is then usually set by the coupling,
   which can be accelerated separately (see \ref doc_tMaker_CUTE_ex5).
 - Fixed-boundary solves without an F offset (`F0 = 0`) are eigenvalue problems: the flux is normalized every
   iteration and the eigenvalue is carried by the \f$ FF' \f$ scale. The plain Picard iteration is always used for them.
 - If the least-squares problem cannot be solved or an accelerated update is not finite (an overflowing
   extrapolation), the history is discarded and the plain Picard step is taken instead; the number of such steps is
   printed at the end of the solve if `pm` is set.

\subsection doc_gs_main_anderson_convergence Which equilibria the solve can reach
The plain Picard iteration converges only to equilibria that are stable fixed points of its own update: a
perturbation along any direction in which the update amplifies the error grows from one iteration to the next. The
most important such direction is the vertical (\f$ n = 0 \f$) instability of an elongated plasma with fixed coil
currents. Free-boundary solves that hold the coil currents fixed (no shape or position targets, no vertical
stability coil) can therefore fail, drift or lose the plasma with the plain iteration, even though the equilibrium
exists and a solver using a different method (eg. Newton's method) finds it. Shape or position targets usually avoid
this, as the coil currents are refit in every iteration and act as vertical control.

Where the plain iteration converges, the accelerated iteration generally finds the same equilibrium. It can also
converge where the plain iteration does not, including to equilibria that are vertically unstable with fixed coils.
These are valid solutions of the Grad-Shafranov equation, but a converged solve is therefore not evidence of
vertical stability; use
\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.compute_linear_stability "compute_linear_stability()" to assess it
(see \ref doc_gs_main_stab, including how a plasma past the ideal-wall limit can look stable without `mass_density`).

The same applies to time-dependent solves (\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_psi_dt "set_psi_dt()"),
each of which is an implicit (backward Euler) step. With fixed coils and no vertical control the step amplifies an
unstable mode with growth rate \f$ \gamma \f$ by \f$ 1/(1 - \gamma \Delta t) \f$, which correctly approximates the
growth only for \f$ \gamma \Delta t \ll 1 \f$. For \f$ \Delta t > 1/\gamma \f$ the factor changes sign, and for
\f$ \Delta t > 2/\gamma \f$ its magnitude also falls below one, so the step damps the instability and a vertically
unstable plasma can appear stationary.
The plain iteration usually fails for such steps, while the accelerated iteration can converge, so the time step must
be chosen well below the growth time to follow the instability.

Acceleration can also fail where the plain iteration converges, when the early iterations are far from linear and the
extrapolation loses the plasma: for example from a poor initial guess, or at a very low toroidal field (edge safety
factor well below one). If a solve fails with acceleration, try `aa_depth = 0`, or start from a converged equilibrium
closer to the target.

\subsection doc_gs_main_anderson_results Effect on results and performance
As `nl_tol` is an absolute tolerance on the residual, a solve stops at a point within the tolerance of the converged
equilibrium, and which point depends on the iteration used. Results therefore differ slightly from those of the plain
iteration (and of earlier versions); the difference is noticeable only when `nl_tol` is loose compared to the flux
scale of the problem. Tightening `nl_tol` reduces it, at a much smaller cost than with the plain iteration.

Over the TokaMaker examples (free- and fixed-boundary, time-dependent, reconstruction, pulse-design and bootstrap
workflows), acceleration reduces the total number of nonlinear iterations by about 40%, and gains most for slowly
converging solves and tight tolerances. No solve that converged with the plain iteration failed with acceleration.
Each iteration adds a few vector operations per stored iteration, a few percent of the cost of an iteration.

References:
 - D. G. Anderson, "Iterative procedures for nonlinear integral equations", J. ACM 12, 547 (1965).
 - H. Fang and Y. Saad, "Two classes of multisecant methods for nonlinear acceleration", Numer. Linear Algebra Appl.
   16, 197 (2009).
 - H. F. Walker and P. Ni, "Anderson acceleration for fixed-point iterations", SIAM J. Numer. Anal. 49, 1715 (2011).

\section doc_gs_main_versions Reproducing results of earlier versions
Changes in the nonlinear solve between versions change converged results slightly (within the nonlinear tolerance,
or the boundary discretization error of the mesh). The closest match to earlier versions is given by:
 - v26.12: the plain Picard iteration, `aa_depth = 0` (\ref doc_gs_main_anderson).
 - v26.9 and earlier: also the point test for the plasma integrals at the LCFS, `lcfs_rule = 0`
   (\ref doc_gs_main_lcfs).

Other changes to the solver between versions can still separate the results. For example, for v26.9 and earlier:
```
mygs.settings.aa_depth = 0
mygs.settings.lcfs_rule = 0
mygs.update_settings()
```

\section doc_gs_main_stab Linear stability
\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker_equilibrium.compute_linear_stability "compute_linear_stability()"
computes growth rates \f$ \gamma \f$ and flux eigenvectors \f$ x = \delta\psi \f$ of the axisymmetric system linearized
about an equilibrium:
\f[
\left( K + \gamma M_{\sigma} + \gamma^2 M_{\rho} \right) x = 0
\f]
 - \f$ K \f$ is the linearized Grad-Shafranov operator (magnetic energy and the response of the plasma current).
 - \f$ M_{\sigma} \f$ holds the conductivity of the passive structures.
 - \f$ M_{\rho} = \mu_0 \int_{\mathcal{P}} \rho R \, \phi_i \phi_j / |\nabla \psi_0|^2 \, dA \f$ is the plasma inertia, present
   only if `mass_density` is set.

### Massless plasma (default)
Without `mass_density` the conductors alone set all time scales. The growth rate of a mode rises without bound as it nears
the ideal-wall limit. Past that limit it returns with the opposite sign, as a strongly damped mode, so an ideally unstable
plasma can look stable.

### Plasma inertia
With `mass_density` such a mode stays in the spectrum, with a finite growth rate on Alfvenic time scales. The inertia is that
of the motion normal to the flux surfaces, \f$ \xi_n = -\delta\psi/|\nabla\psi_0| \f$, inside the LCFS.
\f$ |\nabla\psi_0| \f$ vanishes at the magnetic axis and at X-points, so it is limited below by `grad_floor` times its maximum
in the plasma.

`mass_density` is a mass density in kg/m^3, _not_ a number density in m^-3: multiply the ion number density by the ion mass.
For example, a 50/50 DT plasma (average ion mass 2.5 u = 4.15E-27 kg) with an ion density of 1E20 m^-3 has a mass density of
about 4.2E-7 kg/m^3:
```
gamma, eig_vecs = mygs.compute_linear_stability(omega=1.E2, mass_density=4.2E-7)
```

\note Plasma inertia is _not_ meant to provide accurate growth rates. Its purpose is to limit growth rates, so that modes are
not lost from the spectrum when they become ideal-wall unstable. A uniform `mass_density` is enough for this. Density
profiles are experimental: they do not make the growth rates more accurate, and a warning is issued if one is used.

The main limits of the model are:
 - Growth rates on conductor time scales do not depend on a realistic density or on `grad_floor`. The growth rate in the ideal
   limit does: on the ITER test case without a wall it changes by 5% for `grad_floor` between 1E-1 and 1E-3.
 - Motion along the flux surfaces, including parallel flow, carries no mass. For a rigid vertical shift of a uniform ellipse
   only \f$ 1/(1+\kappa) \f$ of the mass is included, which makes the ideal growth rate \f$ \sqrt{1+\kappa} \f$ too large.
   Compressional energy, which is stabilizing, is also left out. Both overestimate the growth rate for a given \f$ K \f$.
 - The growth rate is not an upper bound where \f$ K \f$ itself is not the ideal-MHD energy. With `include_bounds=True` (the
   default) the profiles follow the moving axis and LCFS instead of the fluid. With `include_bounds=False` the motion of the
   LCFS is left out, which is destabilizing if the current density or pressure gradient is finite there (see
   \ref doc_gs_main_lcfs).
 - The region outside the LCFS is a vacuum, without the response of any plasma on open field lines.
 - The inertia can also matter below the ideal-wall limit once a feedback system is added, which this analysis does not
   include.

### Flux constraint
The fixed flux-function profiles do not hold flux conservation inside the plasma. \f$ K \f$ can then have an unstable
direction that raises \f$ \psi \f$ throughout the plasma, which ideal MHD forbids: if the toroidal field function moves with
the flux surfaces, conservation of toroidal flux requires the average of \f$ \delta\psi \f$ with area weight \f$ 1/R \f$ to
vanish on every flux surface. `flux_constraint` (on by default with `mass_density`) imposes only the average of this condition
over the whole plasma, \f$ \int_{\mathcal{P}} \delta\psi / R \, dA = 0 \f$. It removes at most one unstable direction, so other
equilibria may keep some. On the ITER test case it removes the only one and changes the wall-limited vertical growth rate by
0.2% with `include_bounds=False`. The assumption is weakest where the toroidal field is weak (eg. FRCs and spheromaks).

### Choosing options
 - Use a uniform `mass_density` to keep modes past the ideal-wall limit in the spectrum. It replaces `damping_scale`, which is
   deprecated: that option uses a plasma resistivity, and its result depends on the value chosen and on `omega`.
 - Set `flux_constraint` to the same value in runs with and without `mass_density` that are compared, since it also changes the
   stable modes.
 - Search with `omega` near the conductor time scales. The many stable oscillations near Alfvenic rates can keep a search there
   from converging. Modes that do not converge are returned last, with a growth rate of -1E99, and a warning is issued.
 - Without conductor modes near `omega`, request more modes to reach past the stable oscillations. On the ITER test case without
   a wall, the vertical mode is found from `omega=1.E2` with 8 modes but not with 4.

\section doc_gs_main_mesh Building meshes using gs_Domain
TokaMaker includes built-in meshing functionality through the \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain "gs_Domain" class,
which leverages the [triangle](https://pypi.org/project/triangle/) python package to generated unstructured triangular grids.
The process of geometry definition is broken into two stages:

First, logical information about the geometry is defined using \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain.define_region "define_region()".
This method's functionality varies based on the type of region being defined, which must be one of the following:
 * `plasma`: The region where the plasma can exist and the classic Grad-Shafranov equation with \f$ F*F' \f$ and \f$ P' \f$ are allowed. **There can only be one region of this type**
 * `vacuum`: A region where no current can flow and \f$ \nabla^* \psi = 0 \f$ is solved
 * `boundary`: A special case of the `vacuum` region, which forms the outer boundary of the computational domain. **A region of this type is required if more than one region is specified**
 * `conductor`: A region where toroidal current can flow passively (no externally applied voltage). For this type of region the resistivity should be specified with the argument `eta` in units of \f$ \omega \mathrm{-m} \f$.
 * `coil`: A region where toroidal current can flow with specified amplitude through \ref OpenFUSIONToolkit.TokaMaker.TokaMaker.set_coil_currents "set_coil_currents()" or via shape optimization \ref OpenFUSIONToolkit.TokaMaker.TokaMaker.set_coil_reg "set_coil_reg()" and \ref OpenFUSIONToolkit.TokaMaker.TokaMaker.set_isoflux "set_isoflux()"

Next, geometric information about each region defined in the prior step is performed using one of the following methods:
 * \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain.add_rectangle "add_rectangle()" defines the region as a simple rectangle with a specified center, width, height, and optional rotation.
 * \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain.add_polygon "add_polygon()" defines the region as any closed polygon from a list of (R,Z) points.
 * \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain.add_annulus "add_annulus()" defines the region as an annulus between two closed polygons that must not cross.
 * \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain.add_enclosed "add_enclosed()" defines the region by specifying a point within a space enclosed by other regions (eg. between a VV and a limiter). This is useful to avoid having to define a new curve(s) in complex configurations.

\subsection doc_gs_main_mesh_ex Mesh generation examples using gs_Domain
The following examples illustrate usage of \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain "gs_Domain" to create meshes for TokaMaker.

 - \subpage doc_tMaker_HBT_ex1
 - \subpage doc_tMaker_ITER_ex1
 - \subpage doc_tMaker_DIIID_ex1
 - \subpage doc_tMaker_CUTE_ex1
 - \subpage doc_tMaker_MANTA_ex1
 - \subpage doc_tMaker_LTX_ex1
 - \subpage doc_tMaker_dipole_ex1
 - \subpage doc_tMaker_wham_ex1
 - \subpage doc_tMaker_ARC_ex1
 - \subpage doc_tMaker_SPARC_ex1
