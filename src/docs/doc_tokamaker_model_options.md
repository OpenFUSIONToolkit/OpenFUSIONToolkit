TokaMaker model options     {#doc_tokamaker_model_options}
================

[TOC]

Some of the \ref OpenFUSIONToolkit.TokaMaker._core.tokamaker_settings "TokaMaker settings" change the model that is solved,
rather than how the solver behaves. This page describes those options. Settings are attributes of `mygs.settings`, and
values set before \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.setup_model "setup_model()" are applied during setup.
```
mygs.settings.mirror_mode = True
mygs.setup_model(mesh_pts, mesh_lc, mesh_reg, cond_dict=cond_dict, coil_dict=coil_dict)
```

Several of these options are used only to build the model during setup, so they **must be set before `setup_model()`**:
`free_boundary` (the boundary condition of the operators), `lim_zmax`, `limiter_file`, `dipole_mode` and `mirror_mode`
(the mesh and inner limiters, and the points read from `limiter_file`), and `axis_regularity` (constraints in the
operators). Changing them later would not rebuild the model, so
once it is set up \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.update_settings "update_settings()" raises an exception naming any of them
that differ from the values used during setup, and applies none of the settings passed in that call. Restore the original
values to continue with the current model, or call \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.reset "reset()"
(which also restores all settings to their defaults) and set them again before calling `setup_model()`.
The other options on this page (`mode`, `lcfs_rule` and `rmin`) can also be changed after setup, taking effect after a call to
\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.update_settings "update_settings()". Limiter points can be changed at
any time after setup with \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_limiter_points "set_limiter_points()".

\section doc_tokamaker_model_options_bc Free- and fixed-boundary equilibria
`free_boundary` (default: `True`) selects the boundary condition on the outer boundary of the mesh. With a free boundary,
the flux there is set by the currents inside the domain (plasma, coils and conductors), so the mesh boundary does not
need to conform to any flux surface. With `free_boundary = False`, \f$ \psi = 0 \f$ is enforced on the mesh boundary,
which then forms the boundary of the plasma (see \ref doc_tMaker_fixed_ex1). Time-dependent, linear stability and
wall-mode calculations, and eddy currents in equilibrium solves, require a free boundary. If the boundary reaches
\f$ R = 0 \f$, see \ref doc_tokamaker_model_options_axis.

\section doc_tokamaker_model_options_source Parallel current source
`mode` selects which flux function defines the parallel (\f$ F \f$) part of the current source: `mode = 1` (default)
defines \f$ F F' \f$ directly and `mode = 0` defines \f$ F' \f$.

\section doc_tokamaker_model_options_lim Limiters and the plasma boundary
The last closed flux surface (LCFS) is set either by an X-point or by the limiting point, the point with the largest
\f$ \psi \f$ among the limiters inside the spatial extent of the plasma region. Two sets of limiters are used:

 - **Mesh limiters:** the nodes on the boundary of the plasma region, where it meets another region or the edge of the
   mesh. `lim_zmax` excludes cells with \f$ |Z| > \f$ `lim_zmax` from this set, which can be used to ignore complex
   divertor regions.
 - **Limiter points:** additional points that are not nodes of the mesh. They can be loaded from a file at setup with
   `limiter_file`, or set (and later replaced or removed) after setup with
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_limiter_points "set_limiter_points()". Points from either
   source must lie within the plasma region; `set_limiter_points()` and `setup_model()` (for points from `limiter_file`)
   raise an error for a point that does not.

`lcfs_rule` selects how the plasma integrals treat the cells crossed by the LCFS (see \ref doc_gs_main_lcfs).

`rmin` (default: 0) sets a minimum major radius for the magnetic axis; a solve whose axis moves inside it is treated
as failed, which catches equilibria that are "lost" at the inner edge of the plasma region.

\section doc_tokamaker_model_options_dipole Dipole mode
`dipole_mode = True` (experimental) adapts TokaMaker to levitated dipole configurations, where the plasma surrounds a
floating coil:
 - Regions defined with `inner_limiter=True` in
   \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain.define_region "define_region()" form the inner limiter. The inner
   flux bound of the plasma is set by the inner limiter node with the lowest \f$ \psi \f$, in place of a magnetic axis.
 - The \f$ F F' \f$ scale is held at zero in the nonlinear solve (an `Ip` target is not used), so the plasma current is
   carried by the pressure profile, whose scale is set with the `pax` target. An anisotropic pressure can be used with
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_dipole_a "set_dipole_a()".

See \ref doc_tMaker_dipole_ex2 for an example. If the plasma region or a conductor reaches \f$ R = 0 \f$, see
\ref doc_tokamaker_model_options_axis.

\section doc_tokamaker_model_options_mirror Mirror mode
`mirror_mode = True` (experimental) adapts TokaMaker to axisymmetric magnetic mirrors, where the plasma extends to the
symmetry axis (\f$ R = 0 \f$):
 - The flux on the axis (\f$ \psi = 0 \f$) is the inner flux bound of the plasma; no search for a magnetic axis or
   X-points is performed.
 - Mesh limiters are not used. The LCFS is set only by limiter points, so **at least one limiter point is required**.
   Set them after setup with \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_limiter_points "set_limiter_points()"
   (or with `limiter_file`). Without them, calls that compute or update the plasma boundary (for example
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.init_psi "init_psi()",
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.solve "solve()", the time-dependent and linear stability methods, and
   reconstructions) raise an error.
 - The \f$ F F' \f$ scale is held at zero in the nonlinear solve (an `Ip` target is not used), so the plasma current is
   carried by the pressure profile, whose scale is set with the `pax` target. An anisotropic pressure from sloshing ions can be used with
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_mirror_slosh "set_mirror_slosh()".

See \ref doc_tMaker_wham_ex2 for an example. For fields on the symmetry axis see \ref doc_tokamaker_model_options_axis.

\section doc_tokamaker_model_options_axis Geometric axis regularity
When the mesh reaches the geometric axis (\f$ R = 0 \f$), a smooth axisymmetric field requires
\f$ \psi = \psi_0 + \frac{1}{2} B_Z(0,Z) R^2 + O(R^4) \f$ there, where \f$ \psi_0 \f$ is the (constant)
flux on the axis, so that \f$ \nabla \psi = 0 \f$ on the axis. By default only the value of \f$ \psi \f$ is fixed there.
The small remaining slope makes \f$ \vec{B} \propto \nabla \psi / R \f$ diverge very close to the axis, even though
\f$ \psi \f$ itself, global quantities and current densities are accurate.

`axis_regularity = True` (default: `False`, setup-only) removes this slope with exact linear constraints on the degrees
of freedom of the cells touching the axis, with no additional length scale:
 - along each mesh edge that leaves the axis, the derivative of \f$ \psi \f$ along the edge is zero at the axis (for order
   2 the edge midpoint is \f$ \psi_{mid} = (3 \psi_A + \psi_B)/4 \f$, where \f$ A \f$ is the end on the axis);
 - for order \f$ p \geq 3 \f$, \f$ \partial \psi / \partial R = 0 \f$ also at \f$ p-2 \f$ points inside each edge that
   lies on the axis.

Each condition removes one unknown, which is eliminated from both the solution and the test functions, so the reduced
operators stay symmetric. Where a boundary with prescribed flux meets the axis, the boundary value nearest the axis follows
from the constraint instead of the prescribed value. Flux supplied by
\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.set_psi "set_psi()",
\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.init_psi "init_psi()" or a loaded equilibrium is adjusted to satisfy the
constraints. This approach keeps \f$ \psi \f$ as the unknown and uses the same elements and mesh as without it.

\subsection doc_tokamaker_model_options_axis_use When to enable it
Enable it when fields are needed at or very close to the axis, for example for on-axis profiles or field-line tracing
in mirror and other open-field-line configurations (see \ref doc_tMaker_wham_ex2), and use order \f$ \geq 3 \f$ elements.
It is **not** a general improvement in accuracy. In cells with an edge on the axis \f$ \psi - \psi_0 \f$ is restricted to
\f$ R^2 \f$ times a polynomial of degree \f$ p-2 \f$, so one polynomial order of accuracy is lost there (cells that only
touch the axis at a vertex have \f$ \nabla \psi = 0 \f$ at that vertex). With order 2 this leaves no variation in
\f$ Z \f$, which degrades \f$ B_R \f$ over the first few cells. Without the setting, order 2 is also inaccurate near the
axis.

\subsection doc_tokamaker_model_options_axis_output Affected outputs
 - **\f$ \psi \f$ and \f$ \vec{B} \f$** change in the cells near the axis. At \f$ R = 0 \f$ the field evaluator
   (\ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.get_field_eval "get_field_eval('B')") and the anisotropic pressure
   models return the regular limit \f$ B_R = 0 \f$, \f$ B_Z = \partial^2 \psi / \partial R^2 \f$, which agrees with nearby points to
   within the discretization error (at a mesh vertex on the axis \f$ B_Z \f$ is averaged over the neighboring cells with an edge on the axis).
   Without the setting, \f$ \vec{B} \f$ should not be evaluated at or very close to \f$ R = 0 \f$.
 - \ref OpenFUSIONToolkit.TokaMaker.util.eval_poloidal_field "eval_poloidal_field()", which evaluates an arbitrary flux
   vector, raises an error at \f$ R = 0 \f$ with or without the setting.
 - **Current densities** from \f$ \Delta^* \psi \f$ (for example
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.calc_delstar_curr "calc_delstar_curr()",
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.get_conductor_currents "get_conductor_currents()" and
   \ref OpenFUSIONToolkit.TokaMaker._core.TokaMaker.plot_eddy "plot_eddy()") do **not** need this setting. They are computed
   by projecting \f$ \mu_0 R J_\phi = -\Delta^* \psi \f$ and are zero on the axis. A driven coil region with uniform current
   density that reaches \f$ R = 0 \f$ therefore also shows zero at its nodes on the axis.

\subsection doc_tokamaker_model_options_axis_flux Toroidal field and flux functions
The setting acts only on \f$ \psi \f$. Where the plasma reaches the axis, \f$ B_\phi = F/R \f$ and
\f$ J_\phi = R p' + F F' / (\mu_0 R) \f$ are finite only if both \f$ F \f$ and \f$ F F' \f$ vanish at the value of
\f$ \psi \f$ on the axis, which requires `F0 = 0`. For example, \f$ F \f$ proportional to \f$ \psi - \psi_0 \f$
satisfies both conditions, while a constant \f$ F F' \f$ does not. If \f$ F F' \f$ is nonzero on the axis,
\f$ \psi \f$ gains a term proportional to \f$ R^2 \ln R \f$ and \f$ B_Z \f$ diverges logarithmically, which no constraint
on \f$ \psi \f$ can remove. If open flux surrounds the axis, \f$ F = F_0 \f$ there, so \f$ B_\phi \f$ is singular unless
`F0 = 0`.

\subsection doc_tokamaker_model_options_axis_warn Warnings and limitations
Warnings are printed when:
 - the plasma region touches the axis with order 2 elements (with or without the setting), or with order
   \f$ \geq 3 \f$ and the setting disabled;
 - the plasma region touches the axis with nonzero `F0`;
 - after a solve, the plasma reaches the axis (one of its flux bounds is the axis value \f$ \psi = 0 \f$) and
   \f$ F \f$ or \f$ F F' \f$ is nonzero at that bound.

The constraints are not applied for order 1 elements (a warning is printed if the setting is enabled). MHD regions
coupled to TokaMaker (\ref doc_mug_xmhd_2d_eqns) may not touch the axis when the setting is enabled.

\subsection doc_tokamaker_model_options_axis_ref References
 - F. Assous, P. Ciarlet and S. Labrunie, "Theoretical tools to solve the axisymmetric Maxwell equations",
   [Math. Methods Appl. Sci. **25**, 49 (2002)](https://doi.org/10.1002/mma.279).
 - J. Gopalakrishnan and J. E. Pasciak, "The convergence of V-cycle multigrid algorithms for axisymmetric Laplace and
   Maxwell equations", [Math. Comp. **75**, 1697 (2006)](https://doi.org/10.1090/S0025-5718-06-01884-9).
 - H. R. Lewis and P. M. Bellan, "Physical constraints on the coefficients of Fourier expansions in cylindrical
   coordinates", [J. Math. Phys. **31**, 2592 (1990)](https://doi.org/10.1063/1.529009).
 - E. C. Howell and C. R. Sovinec, "Solving the Grad-Shafranov equation with spectral elements",
   [Comput. Phys. Commun. **185**, 1415 (2014)](https://doi.org/10.1016/j.cpc.2014.02.008).
