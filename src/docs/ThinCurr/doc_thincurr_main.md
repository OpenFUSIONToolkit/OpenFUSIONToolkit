ThinCurr: 3D thin-wall electromagnetic simulation package     {#doc_tw_main}
================

[TOC]

\image html thincurr_logo.png width=25%

ThinCurr solves variants of a system of equations corresponding to inductive-resistive dynamics of currents
flowing in thin conducting structures (2D sheets in 3D geometry)

\f[ \mathrm{L} \frac{\partial I}{\partial t} + \mathrm{R} I = V. \f]

ThinCurr should primarily be used through the python interface using the \ref OpenFUSIONToolkit.ThinCurr "OpenFUSIONToolkit.ThinCurr" python module
and the \ref OpenFUSIONToolkit.ThinCurr._core.ThinCurr "OpenFUSIONToolkit.ThinCurr.ThinCurr" class.

\section doc_tw_scripts ThinCurr helper scripts
 - \subpage thincurr_holes_tool
 - \subpage thincurr_mesh_tool

\section doc_tw_main_ex ThinCurr Examples
The following examples illustrate usage of ThinCurr to perform calculations using the thin-wall model.

 - \subpage doc_tCurr_plate_eig
 - \subpage doc_tCurr_cyl_td
 - \subpage doc_tCurr_cyl_td-jumpers
 - \subpage doc_tCurr_cyl_td-force
 - \subpage doc_tCurr_torus_mode
 - \subpage doc_tCurr_torus_fr
 - \subpage doc_tCurr_torus_td
 - \subpage doc_tCurr_torus_rwm
 - \subpage doc_tCurr_regcoil
 - \subpage doc_tCurr_hodlr
 - \subpage doc_tCurr_reduction
 - \subpage doc_tCurr_fourier
 - \subpage doc_tCurr_xml
 - \subpage doc_tCurr_junctions
 - \subpage doc_tCurr_junctions_td

\section doc_tw_main_settings ThinCurr settings groups

\subsection doc_tw_main_settings_xml XML input settings
Settings for ThinCurr runs are contained in the `oft->thincurr` element, with the following elements:
  * `eta`: Comma separated values for surface resistivity (\f$ \eta_s = \eta / t \f$) in each region
  * `sens_mask`: Comma separated integer mask for removing regions from sensor signals (optional; default: 0 for all regions)
  * `icoils`: Definition of coils with fixed current for \ref thincurr_td and \ref thincurr_fr (see \ref doc_tw_main_filament_def)
  * `vcoils`: Definition of coils with fixed voltage (see \ref doc_tw_main_filament_def)

```xml
<oft>
  <thincurr>
    <eta></eta>
    <sens_mask></sens_mask>
    <icoils>
      ...
    </icoils>
    <vcoils>
      ...
    </vcoils>
  </thincurr>
</oft>
```


\section doc_tw_main_num Description of numerics
Currents in ThinCurr are represented in terms of a surface current (\f$ \textbf{J}_s = \int \textbf{J} dt_w = \textbf{J} * t_w \f$),
where \f$ t_w \f$ is the direction through the thickness of the wall, represents a uniform current flowing in a wall of approximately
zero thickness. To produce a convienient basis that satisfies \f$ \nabla \cdot \textbf{J}_s = 0 \f$, a surface potential is used such that
\f$ \textbf{J}_s = \nabla \phi \times \hat{\textbf{n}} \f$, where \f$ \hat{\textbf{n}} \f$ is the unit normal on the surface. \f$ \phi \f$ is
then expanded in a scalar Lagrange basis

\f[ \textbf{J}_s (\textbf{r}) = \sum_j \alpha_j \phi_j (\textbf{r}) \times \hat{\textbf{n}} \f]

on an unstructured triangular grid. Additional filament elements can also be defined to represent coils and other suitable structures.
With these preliminaries a Boundary Finite Element Method (BFEM) is then used to define the inductance \f$ \mathrm{L} \f$ and
resistance \f$ \mathrm{R} \f$ operators as

\f[ \mathrm{L}_{i,j} = \frac{\mu_0}{4 \pi} \int_{\Omega} \int_{\Omega'} \left( \nabla \phi_i (r) \times \hat{\textbf{n}} \right) \cdot \frac{\nabla \phi_j (r') \times \hat{\textbf{n}}}{|\textbf{r}-\textbf{r}'|} dA' dA \f]

and

\f[ \mathrm{R}_{i,j} = \int_{\Omega} \eta_s(r) \left( \nabla \phi_i (r) \times \hat{\textbf{n}} \right) \cdot \left( \nabla \phi_j (r) \times \hat{\textbf{n}} \right) dA, \f]

yielding the final discretized system

\f[ \mathrm{L}_{i,j} \frac{\partial \alpha_j}{\partial t} + \mathrm{R}_{i,j} \alpha_j = V_i, \f]

where \f$ \alpha_j \f$ and \f$ V_i \f$ are the finite element weights and externally-applied voltages respectively. Voltages can be directly
applied to filament elements or through the action of defined current waveforms through inductive coupling as in \f$ \mathrm{L} \f$.

\image html thincurr_pot_ex.png "Potential (shading) and current (vectors) for the first (left) and second (right) eigenvalues of a square plate"

\subsection doc_tw_main_filament Filament elements
In addition to the meshed surfaces, conducting structures can also be represented using filaments. Filaments can have fixed current
(`icoils`) or voltage (`vcoils`) waveforms as a function of time. In the latter case, resistance per unit length and effective radius
can be specified for calculating self-inductance and resistive dissipation. For coupling between filaments and other filaments and
surface elements zero cross-sectional area is assumed (ie. a simple line integral).

Note that for `icoils` the current in a given `coil_set` is fixed, but the voltage on the coil will vary according to the
mutual coupling of all coils and surfaces. Conversely, for `vcoils` the voltage is fixed and the current evolution will vary
consistent with the mutual coupling of all coils and surfaces and the coils self-inductance and resistivity.

\subsubsection doc_tw_main_filament_def Defining filaments
The `icoils` element should contain one or more `coil_set` elements each with one or more `coil` elements.
 * Individual coil sets can be masked from sensor signals using the `sens_mask` attribute (default: 0).
 * All coils in a coil_set share the same current waveform with scale factor set by the optional `scale` attribute (default: 1.0).

If two values are given for inside a `coil` element, they are treated as the R,Z position of a circular coil. If a general 3D
coil is desired, the number of points may be specified using the `npts` attribute and a corresponding list of points (1 per line)
provided in the element with comma-separated X,Y,Z positions.
```xml
<icoils>
  <coil_set sens_mask="1">
    <coil scale="1.0">1.0, 0.1</coil>
    <coil npts="5" scale="1.0">1.0, 0.0, -0.1
      0.0, 1.0, -0.1
      -1.0, 0.0, -0.1
      0.0, -1.0, -0.1
      1.0, 0.0, -0.1
    </coil>
  </coil_set>
</icoils>
```

The `vcoils` element should contain one or more `coil_set` elements each with one or more `coil` elements.
 * Individual coil sets can be masked from sensor signals using the `sens_mask` attribute (default: 0).
 * All coils in a coil_set share the same current waveform with scale factor set by the optional `scale` attribute (default: 1.0).
 * The `res_per_len` attribute is used to specify the resistance per unit length (\f$ \Omega/m \f$) of the filament
 * The `radius` attribute is used to set the effective radius of the conductor for calculation of the self-inductance

As above, if two values are given for inside a `coil` element, they are treated as the R,Z position of a circular coil. If a general 3D
coil is desired, the number of points may be specified using the `npts` attribute and a corresponding list of points (1 per line)
provided in the element with comma-separated X,Y,Z positions.
```xml
<vcoils>
  <coil_set sens_mask="1">
    <coil res_per_len="2.195E-4" radius="0.005" scale="1.0">1.1, 0.25</coil>
    <coil res_per_len="2.195E-4" radius="0.005" npts="5" scale="1.0">1.0, 0.0, -0.1
      0.0, 1.0, -0.1
      -1.0, 0.0, -0.1
      0.0, -1.0, -0.1
      1.0, 0.0, -0.1
    </coil>
  </coil_set>
</vcoils>
```


\subsection doc_tw_main_bc Boundary conditions
At the edge of a surface a boundary condition is required to ensure that no current flows normal to the boundary, which would
result in divergence or lost current. By considering the potential representation we can easily show that zero normal current is
satisfied by the condition \f$ | \nabla \phi \times \hat{\textbf{n}} \times \hat{\textbf{t}} | = | \nabla \phi \cdot \hat{\textbf{t}} | = 0\f$,
where \f$ \hat{\textbf{t}} \f$ is the unit normal in the direction tangential to the boundary. This amounts to the condition that
\f$ \phi \f$ is a constant on a given boundary. A simple solution that satisfies this boundary condition is to set the
value on all boundary nodes to a single fixed value (generally zero). However as we will see in the next section this is overly
restrictive for many cases.

\image html thincurr_elem_ex.png "Example currents associated with nodes on the boundary (red) and interior (blue) showing a non-zero divergence at the edge without boundary conditions. The boundary conditions ensure no net current flows normal to the surfaces as in the red element."

\subsection doc_tw_main_holes "Hole" elements
Note the boundary condition above requires a constant potential on a given boundary. However, for multiply connected geometry, such
as a cylinder, one or more distinct boundaries exist such that the potential can be different on each boundary. For the case of
the cylinder there are two geometrically distinct boundarys, the top and bottom circular edges. If we consider the potential formulation
we can show that the current flow across a line between two points on a given surface is given by the difference in the potential between
those points

\f[ \mathrm{I}_{l} = \int_a^b \hat{\textbf{n}} \cdot (\nabla \phi \times \hat{\textbf{n}} \times \textbf{dl}) = \int_a^b \nabla \phi \cdot \textbf{dl} = (\phi_b - \phi_a). \f]

So if point \f$ a \f$ and \f$ b \f$ exist on different boundaries then the difference in the constant for each boundary
defines the current passing between them. In the case of the cylinder this corresponds to the total current flowing azimuthally around
the cylinder.

To enable the values on boundaries to vary self-consistently in the model we define a new element that corresponds to a constant potential
on a given closed boundary loop. In ThinCurr we call these elements "holes", as they are related to the topological concept of "holes".
These elements correspond to current flowing around the boundary loop, and correspondingly to capturing magnetic flux within this loop.
This captures flux that links the mesh without crossing through any of the triangles themselves (eg. flux down the center of a cylinder).

\image html thincurr_cyl_hole.png "Example current associated with a hole element from the upper edge of a cylinder"

While one may think we should add two holes in the case of the cylinder this is not the case as it would introduce a
[gauge ambiguity](https://en.wikipedia.org/wiki/Gauge_fixing) in the system, resulting in a singular \f$ \textbf{L} \f$ matrix. We can see
this by considering the azimuthal flowing current, which as above is given by the difference in potential between the top \f$ \phi_a \f$
and bottom \f$ \phi_b \f$ of the cylinder. This means that a single current in our model is dependent on two values, indicating a redundancy
that means \f$ \textbf{L} \f$ is not full rank, or in other words singular. To avoid this we only introduce only one hole, which in turn sets
the potential on the other boundary to zero and eliminates the gauge ambiguity.

\image html thincurr_torus_holes.png "Example currents associated with the hole elements for the poloidal (blue) and toroidal (red) directions"

**Multiply connected regions**:

Hole elements are not just necessary when there is a visible boundary, but whenever there are multiple distinct topological paths on
a given surface. An example of this case is the torus, where there are two topologically distinct paths corresponding to the short (poloidal)
and long (toroidal) way around the torus. We can see this using the consideration of the difference in potentials above, as the potential
difference between any two points will always be zero and as a result no net current can flow in the poloidal or toroidal directions. To
correct this two holes must be added, corresponding to loops in each of these two directions, which makes \f$ \phi \f$
[mutlivalued](https://en.wikipedia.org/wiki/Multivalued_function) so that a difference in potential can exist even on closed paths.
This use of jumps and a single-valued potential to represent a multivalued potential is common practice in numerical methods.

\subsubsection doc_tw_main_holes_def Defining holes
Holes can be defined using the `OFT_ThinCurr_holes.py` script. This script analyzes the toplogy of a given
mesh and automatically locates and defines needed hole elements. This is now the recommended way of defining holes in
ThinCurr models, although \ref doc_tw_dep_leg_holes "manual definition" is also still supported.
The script also records the version of its hole construction in the mesh file (`thincurr/HOLES_VERSION`), so that
ThinCurr can skip checks that only apply to holes defined in other ways (duplicate holes and unordered loops).

The script should be available in one of two ways depending on the installation/build setup:
 - If OFT is installed via `pip` or similar, then it should be available via command line as `OFT_ThinCurr_holes` in any environment where OFT is also available (eg. virtual environment)
 - If OFT is installed any other way, including installation from source, the `OFT_ThinCurr_holes.py` script will be located in the `python` directory of the install or build folder

For each connected surface, all boundary loops except the longest are used as holes and the remaining holes are selected using a
tree-cotree approach (see \ref OpenFUSIONToolkit.ThinCurr._tree_homology "_tree_homology"). Candidate loops are taken from shortest-path trees and
kept, shortest first, when they are independent of the loops already selected; the search is then repeated once from the far side of
each selected loop to shorten them. The previous Greedy Homotopy method is still available using the `--use_legacy` option.
(`--optimize_holes` repeats the second search until the selection no longer changes, but this rarely shortens the holes further.)


\subsection doc_tw_main_close "Closure" elements
As stated above the fact that the solution depends only on the gradient and not on the absolute value of \f$ \phi \f$ itself can
introduce a gauge ambiguity, resulting in redundant degrees of freedom. In the cases considered above this is resolved by keeping
the potential on at least one boundary fixed to zero. However, when a surface is fully closed, as is the case for a sphere or torus,
there are no boundaries. So to fix the gauge on these surfaces we must remove an element from the system, effectively fixing the
potential to zero at that point. We call these elements "closure" elements as they are used to close the system, making it
solveable.

\subsubsection doc_tw_main_close_def Defining closures
As with holes, closures can also be defined using the `OFT_ThinCurr_holes.py` script. This is now the recommended way of defining
closures in ThinCurr models, although \ref doc_tw_dep_leg_holes "manual definition" is also still supported.

\subsection doc_tw_main_junctions Junctions between sheets
ThinCurr's stream-function formulation requires each edge of the mesh to be shared by at most two cells. Structures
where three or more conducting sheets meet along an edge, a *junction* (for example a plate with a stiffening rib),
are supported by splitting the mesh at the junctions:

 - Each region is a sheet, and a junction edge is an edge shared by more than two cells. Only meshes with junctions
   (or with sheets of different regions that touch only at a point) are split, so a mesh whose regions form a
   manifold sheet is not split unless requested (see below). By default the mesh is only split at its junction edges;
   if requested, edges where two regions meet are also treated as junction edges, even where only two cells share
   them, so that those regions can be insulated from each other; with two cells, current conservation there is
   ordinary continuity, so this does not change the currents. At each vertex, every group of cells connected through
   ordinary edges gets its own copy of the vertex,
   so the split mesh is an ordinary (manifold) ThinCurr mesh. Cells keep their index and region. Sheets that touch
   only at a point are therefore not connected (no current passes through a point), and a region may lie on both
   sides of a junction (for example a plate under a stiffening rib).
 - Current conservation (Kirchhoff's law) across each junction edge joins the cells again:
   \f$ \sum_c s_c (\phi_c(b) - \phi_c(a)) = 0 \f$ over the cells on the edge \f$ a \rightarrow b \f$, where
   \f$ s_c = \pm 1 \f$ follows each cell's orientation, so that each term is the current leaving that cell.
 - The resulting constraints define a map \f$ \textbf{P} \f$ from the reduced (joined) unknowns to the unknowns of
   the split mesh, \f$ \phi_{split} = \textbf{P} x \f$. ThinCurr assembles all operators on the split mesh as usual
   and reduces them, e.g. \f$ \textbf{L} \rightarrow \textbf{P}^T \textbf{L} \textbf{P} \f$, so that all solvers,
   coils, sensors, HODLR compression and plotting work on the joined model.

Holes are chosen automatically for junction meshes. The currents the model can carry are the cycles of a graph
whose nodes are the cells and the junction edges, linked wherever current can cross an edge. The stream function is
uniform along each sheet boundary (a chain of outer edges); constant shifts that carry no current are removed by
fixing one sheet boundary (or one vertex, a closure, on a closed surface) per connected piece; and the currents these
unknowns do not represent are added as hole elements built from cycles of the graph (a jump of the stream function at
the vertex where each cell on the cycle is entered and left). This covers holes of any kind, including loops that
cross junctions (for example the long way around a torus divided into sectors, with or without ribs). The number of
unknowns is checked against the number of cycles of the graph.

\subsubsection doc_tw_main_junctions_def Defining junction meshes
 - Give each sheet its own region, e.g. a gmsh physical surface converted with `OFT_convert_gmsh --physical_regions`.
 - Run `OFT_ThinCurr_holes` (\ref thincurr_holes_tool) on the mesh. If it finds junctions (or sheets of different
   regions touching at a point) it writes the split mesh with a `thincurr/junctions` group (junction table, hole
   elements, vertex map and \f$ \textbf{P} \f$). Add `--split_regions` to also split the mesh at every edge where two
   regions meet, with or without junctions, so that those sheets can be insulated from each other (for example the
   sectors of a torus, which only meet two at a time). Without insulation this does not change the model, so it is
   only needed for insulation (see \ref OFT_ThinCurr_holes_split). The choice is stored in the file
   (`SPLIT_REGIONS`) and used when the mesh is verified or insulated. The legacy hole method (`--use_legacy`) does not support junctions, so it
   gives an error for meshes with junctions or with `--split_regions`.
 - When a model is set up, an unsplit mesh with junctions is rejected, and a split mesh is checked against its unsplit
   mesh (split, number of junction edges, and number of unknowns for the stored insulation).
 - Use the resulting file as any other ThinCurr mesh. Sheets can be insulated at the junctions when the model is set
   up, without a new mesh file, with \ref OpenFUSIONToolkit.ThinCurr.ThinCurr.setup_model "setup_model(insulated_junctions=[...])".
   A region in the list is insulated at every junction it touches; a pair of regions, e.g. `(1,2)`, is insulated
   only from each other (for example a single insulating break in a sectored torus). Where a third sheet meets both
   on the same junction edge, current can pass between the pair through it, so the pair has no effect there (a
   warning is given). Insulation only acts at junction edges, so regions that meet two at a time can only be
   insulated from each other in a mesh split with `--split_regions`. Insulation that would have no effect (a region
   on no junction edge, or a pair of regions that never meet on one) is rejected with an error. Without
   `--split_regions`, a region (or pair) that also meets another region on ordinary two-cell edges stays joined
   across them, so it is only partly insulated (a warning is given).

Junctions are not yet supported for periodic models (`nfp`, or a periodic point map `pmap`).

See \ref doc_tCurr_junctions for an example, and \ref doc_tCurr_junctions_td for a time-domain simulation of a
larger structure with closed junction lines.

\subsection doc_tw_main_hodlr Hierarchical Off-Diagonal Low-Rank (HODLR) approximation
In the standard BFEM approach described above every element interacts with every other element, leading to a dense \f$ \textrm{L} \f$ and
growth of memory and time requirements at a rate of \f$ O(N^2) \f$, where \f$ N \f$ is the number of elements in the model. This limits
the size of models on most systems to < 20k elements on a typical laptop with 16GB of RAM and < 180k on even a large workstation with
1TB of RAM. In addition to memory limits, these models will take a very long time to compute as the number of FLOPs required will also
scale as \f$ O(N^2) \f$.

To avoid this ThinCurr models can take advantage of the structure of the \f$ \textrm{L} \f$ matrix to generate an approximation of the
full matrix with some desired tolerance. As application of these models to engineering and other studies often do not require extremely
high accuracy, this can dramatically reduce the computational requirement while retaining sufficient fidelity for a desired study. This
is possible as the \f$ \textrm{L} \f$ constructed from the BFEM exhibits a low-rank structure for interactions between elements that are
physically separated by a large distance relative to their size. If we spatial partition our mesh into regions, the interactions between
separate regions, so called off-diagonal blocks of the matrix, will possess this low-rank structure, meaning they can be well
approximated by a matrix with smaller rank (eg. truncated SVD). To improve efficiency and performance such a spatial partitioning
can be done in a nested fashion, leading to a so-called Hierarchical Off-Diagonal Low-Rank (HODLR) approximation to the matrix.

\image html thincurr_aca_scaling.png "Improvement in required memory (top) and time (bottom) for a eigenvalue calculation using ACA+, compared to the direct approach"

\subsection doc_tw_main_hodlr_part Spatial partitioning
ThinCurr currently utilizes a binary tree to partition the surface mesh used to discretize currents in the model. Initially, a
bounding box is created that encloses the full mesh. The mesh is then recursively subdivided by looking at each partition and
subdividing it in one of the three principal cartesian directions if the number of elements is greater than a given size
(`target_size`). On each level, the direction of subdivision is chosen to be the direction with largest standard deviation of
position over the contained points. Near and far interactins between mesh regions are then determined on each level, taking
into account appropriate "masking" of interactions from higher levels.

\image html thincurr_aca_part.png "Example mesh regions following partition of a ThinCurr mesh for HODLR"

\subsection doc_tw_main_hodlr_aca Adaptive Cross-Approximation (ACA+)
Once the spatial partitioning is complete the individual matrix blocks can be constructed. First, diagonal blocks are fully assembled
and stored as dense matrices. Next, low-rank approximations are computed for all off-diagonal blocks. For blocks whose corresponding
mesh regions are "close" to eachother, as determined by the ratio of the center-center separation to the circumradius of
each region, the full block is computed and then compressed using an SVD. The compression is set by truncating the SVD
at a user-specified tolerance (specified by `L_svd_tol`), based on the Frobenius norm of the singular values.

For all other blocks, which correspond to off-diagonal blocks whose corresponding mesh regions are not "close" to eachother
the Adaptive Cross-Appoximation technique is used. This technique iteratively builds a low-rank approximation
(\f$ \textrm{M} \approx \textrm{U} \textrm{V}^T \f$) by sampling rows and columns of the block and stopping once a desired
tolerance, defined relative to the SVD tolerance (`L_aca_rel_tol < 1.0`), has been reached. As ACA+ has some inherent
random variation, the tolerance specified for ACA+ should be higher than the SVD tolerance (`L_aca_rel_tol < 1.0`).
After a block's approximation by ACA+ is complete the resulting block is then recompressed using SVD for greater run
to run consistency.

\note The same techniques can also be applied to the magnetic field reconstruction operator, with corresponding settings of
`B_svd_tol` and `B_aca_rel_tol`. However, as these tolerances are absolute the magnetic versions should generally be 4-5 orders of
magnitude larger than those for the \f$ \textrm{L} \f$ matrix.

\subsection doc_tw_main_hodlr_pre Block-Jacobi preconditioning
When iterative solvers are used with a HODLR \f$ \textrm{L} \f$ matrix (time-dependent and frequency-response runs), a block-Jacobi
preconditioner is constructed from the dense diagonal blocks of the HODLR operator. By default the inverse of each block is computed and
stored in double precision. Alternatively, by setting `pre_single=T` (`pre_single=True` in
\ref OpenFUSIONToolkit.ThinCurr._core.ThinCurr.set_hodlr_options "set_hodlr_options"), each block is rounded to single precision and
the inverse is computed, stored, and applied in single precision. This halves the memory required for the preconditioner and reduces
the cost of both constructing and applying it, at the cost of a small perturbation to the preconditioner itself.

For models split at junctions (\ref doc_tw_main_junctions) the diagonal blocks \f$ \textrm{B}_i \f$ are formed on the elements of
the split mesh, and the preconditioner is the exact inverse of their projection onto the joined model,
\f$ (\textrm{P}^T \textrm{B} \textrm{P})^{-1} \f$ with \f$ \textrm{B} = diag(\textrm{B}_i) \f$. Most reduced unknowns lie within a
single block, so this matrix is block diagonal apart from the few unknowns whose columns of \f$ \textrm{P} \f$ span several blocks
(for example the unknowns shared along a closed junction line). It is applied by inverting the projected blocks of the other unknowns
and solving a small dense Schur complement for these interface unknowns, at about the cost of block-Jacobi on a model without
junctions. Applying \f$ \textrm{P}^T \textrm{B}^{-1} \textrm{P} \f$ instead (projecting the inverse of the split-mesh blocks)
approximates the inverse of the reduced operator poorly along those unknowns, and needed one to two orders of magnitude more iterations.

Block-Jacobi preconditioning cannot represent smooth, long-range current patterns that extend over many blocks, which
limits its effect on large models and on models with junctions. Setting `pre_coarse=T` (`pre_coarse=True` in
\ref OpenFUSIONToolkit.ThinCurr._core.ThinCurr.set_hodlr_options "set_hodlr_options") adds a global coarse correction
(two-level preconditioner) for time-dependent runs. The coarse space \f$ \textrm{Z} \f$ starts from a constant and the
linear and quadratic functions of position on each diagonal block, plus one vector for each hole and V-coil. Because
these functions jump at block boundaries, which gives them a large inductive and resistive energy, each vector is then
smoothed `pre_smooth` times (default 3) with the block preconditioner \f$ \textrm{M} \f$,
\f$ \textrm{Z} \leftarrow (\textrm{I} - \textrm{M} \textrm{A}) \textrm{Z} \f$. The correction is applied in the
balancing form \f$ (\textrm{I} - \textrm{Q} \textrm{A}) \textrm{M} (\textrm{I} - \textrm{A} \textrm{Q}) + \textrm{Q} \f$,
with \f$ \textrm{Q} = \textrm{Z} (\textrm{Z}^T \textrm{A} \textrm{Z})^{-1} \textrm{Z}^T \f$ and
\f$ \textrm{A} = \textrm{L} + \beta \textrm{R} \f$ the time-step matrix.

This typically reduces the number of CG iterations several-fold (four to more than ten times on the nested-tori and
ports examples), and the most on models with junctions. Building the coarse space costs a few matrix-matrix products
with the HODLR operator per coarse vector, and it is rebuilt whenever the time step changes. It also adds four dense
products with \f$ \textrm{Z} \f$ and \f$ \textrm{A} \textrm{Z} \f$ to each iteration. The setup cost can outweigh the
savings on short runs of models that already converge quickly, so it is off by default. Fewer smoothing steps
(`pre_smooth`) make the setup cheaper at the cost of more iterations.

\f$ \textrm{Z} \f$ and \f$ \textrm{A} \textrm{Z} \f$ are stored as dense matrices with one row per unknown and about ten
columns per diagonal block. As the number of blocks grows with the model size \f$ N \f$, their memory, and the cost of
the dense products in each iteration, grow as \f$ N^2 / \f$ `target_size`: about 0.1 GB for 22,000 unknowns at the
default `target_size`, but about 9 GB for 200,000 unknowns. The memory needed is printed when the coarse space is
built, with a warning if it exceeds that of the HODLR \f$ \textrm{L} \f$ matrix. For large models, increase
`target_size` (fewer, larger blocks) or leave `pre_coarse` off.

With `pre_coarse=T`, setting `pre_neigs` to a positive value (`pre_neigs=N` in
\ref OpenFUSIONToolkit.ThinCurr._core.ThinCurr.set_hodlr_options "set_hodlr_options") also adds the `pre_neigs`
slowest \f$ \textrm{L}/\textrm{R} \f$ eigenmodes to the coarse space before smoothing. The eigenmodes are computed with
ARPACK on the first run and reused by later runs on the same model while the resistivity is unchanged. These physical
decay modes are usually not the modes that limit convergence, so they rarely reduce the iteration count further.