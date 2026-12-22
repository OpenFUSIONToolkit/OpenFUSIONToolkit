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
  X-point half-planes). This was the only rule in earlier versions.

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
reproduces results of earlier versions. Not changed: point evaluations of fields and profiles (`get_field_eval`,
`get_jtor_plasma`) and the pointwise pressure fit constraint. Changes of the plasma topology remain discontinuous with either quadrature: an
X-point appearing or a change of the active X-point, a switch between diverted and limited plasmas, and the choice of
the O-point between two maxima of nearly equal flux.

To reproduce results of earlier versions:
```
mygs.settings.lcfs_rule = 0
mygs.update_settings()
```

\section doc_gs_main_anderson Anderson acceleration of the nonlinear iteration
The nonlinear Grad-Shafranov solve is a fixed-point (Picard) iteration: each iteration computes the plasma source from
the current flux, solves the linear problem for the new flux (fitting coil currents, scale factors and eddy currents
to the targets and constraints) and under-relaxes the result. By default this iteration is accelerated with
Anderson acceleration (type-II, Walker and Ni 2011): instead of taking only the newest Picard update, the next iterate
is the combination of the last `aa_depth` + 1 Picard updates that minimizes the norm of the fixed-point residual,
which extrapolates where plain Picard iteration converges slowly. The converged equilibrium is the same, only the
path to it changes (see \ref doc_gs_main_anderson_results "below" for the effect of the tolerance).

\note Anderson acceleration is on by default (`aa_depth = 5`). Earlier versions of TokaMaker used the plain
under-relaxed Picard iteration.

To use the plain iteration, for example to reproduce earlier results exactly:
```
mygs.settings.aa_depth = 0
mygs.update_settings()
```

\subsection doc_gs_main_anderson_settings Settings
The relevant \ref OpenFUSIONToolkit.TokaMaker._core.tokamaker_settings "TokaMaker settings" can be changed at any time,
taking effect after a call to \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.update_settings "update_settings()".

| Setting | Default | Description |
|---------|---------|-------------|
| `aa_depth` | 5 | Number of previous iterations combined (integer from 0 to 10); 0 uses the plain under-relaxed Picard iteration. Larger depths give little further improvement. The maximum is the parameter `gs_aa_max_depth` in `grad_shaf.F90`, which can be changed before compiling. Depths beyond `maxits` - 2 (the most previous iterations the last update of a solve can combine) are not stored |
| `urf` | 0.2 | Under-relaxation factor: weight kept on the previous flux in a plain Picard step. With acceleration it sets the mixing of the newest Picard update (weight \f$ 1 - \f$ `urf`), and it is used as before for the first iterations and wherever acceleration is not used |
| `nl_tol` | \f$ 10^{-6} \f$ | Absolute tolerance on the residual of the nonlinear solve, unchanged |
| `maxits` | 40 | Maximum number of nonlinear iterations, unchanged |

\subsection doc_gs_main_anderson_details When acceleration is used
 - The first two iterations of each solve are plain (under-relaxed) Picard steps, and the change from the initial
   guess is not used, as the initial guess is generally not consistent with the targets (eg. coil currents are refit
   in the first iteration).
 - Fields from the previous iteration that the next update depends on (the wall eddy flux when shape targets are used
   with time dependence, and the vacuum flux when O-point targets are used) are accelerated together with the flux.
   The accelerated values are used only in the fit of the next iteration: the convergence check and the outputs use
   the fields of the current coil and eddy currents, so the returned flux is consistent with the returned currents.
 - Plain Picard steps are taken, and the history is discarded, while O-point targets are ramped (`nR0_ramp`), while the
   step toward a diamagnetic flux target is limited, while the toroidal flux map is stale and while a profile is
   iterated from its own state of the previous iteration (eg. the sawtooth reset of the bootstrap current profile in
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.solve_bootstrap "solve_bootstrap()", until it is frozen).
 - The single frozen-source step of \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.lin_solve "lin_solve()" (used by
   linearized reconstruction fits) is not accelerated, as it has no earlier iterations to combine.
 - Fixed-boundary solves without an F offset (`F0 = 0`) are eigenvalue problems: the flux is normalized every
   iteration and the eigenvalue is carried by the \f$ FF' \f$ scale. The plain Picard iteration is always used for them.
 - If an accelerated update is not finite (an overflowing extrapolation), the history is discarded and the plain
   Picard step is taken instead.

\subsection doc_gs_main_anderson_results Effect on results and performance
As `nl_tol` is an absolute tolerance on the residual, a solve stops at a point within the tolerance of the converged
equilibrium, and which point depends on the iteration used. Results therefore differ slightly from those of the plain
iteration (and of earlier versions); the difference is noticeable only when `nl_tol` is loose compared to the flux
scale of the problem. Tightening `nl_tol` reduces it, at a much smaller cost than with the plain iteration.

Over the TokaMaker examples (about 360 solves of free- and fixed-boundary, time-dependent, reconstruction,
pulse-design and bootstrap workflows), `aa_depth = 5` reduced the total number of nonlinear iterations by about 40%
(cold-start solves typically by a factor of 2) and the time spent in the nonlinear solves by about 35%, with no solve
failing that converged with the plain iteration. The benefit is largest for slowly converging solves: with
`nl_tol = 1E-10` the HBT example needs 12-22 iterations instead of 208-282. Each iteration adds only a few vector
operations, so the cost per iteration is unchanged.

Reference: H. F. Walker and P. Ni, "Anderson acceleration for fixed-point iterations", SIAM J. Numer. Anal. 49,
1715 (2011).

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
