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
(the mesh and inner limiters, and the points read from `limiter_file`). Changing them later would not rebuild the model, so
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
wall-mode calculations, and eddy currents in equilibrium solves, require a free boundary.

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

See \ref doc_tMaker_dipole_ex2 for an example.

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

See \ref doc_tMaker_wham_ex2 for an example.
