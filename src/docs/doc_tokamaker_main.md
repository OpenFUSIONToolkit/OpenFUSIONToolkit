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

\section doc_gs_main_mesh Building meshes using gs_Domain
TokaMaker includes built-in meshing functionality through the \ref OpenFUSIONToolkit.TokaMaker.meshing.gs_Domain "gs_Domain" class,
which leverages the [triangle](https://pypi.org/project/triangle/) python package to generated unstructured triangular grids.
The process of geometry definition is broken into two stages:

First, logical information about the geometry is defined using \ref OpenFUSIONToolkit.TokaMaker.gs_Domain.define_region "define_region()".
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
