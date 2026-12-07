Available Solvers     {#doc_solvers}
=================

[TOC]

This page outlines the solvers that are currently available through Open FUSION Toolkit solver objects. Additional
solvers may be used through backend implementations, but only internally controlled and supported solvers
are outlined here.

\section doc_solvers_petsc Mixing Native and PETSc Solvers

Solver interfaces have been designed to allow mixing of native and PETSc methods. Most native solvers are
written with generic API calls for linear algebra and as a result can be used when either backend is used
for vectors and matrices. There are many cases however where the PETSc implementation of a particular
solver/preconditioner is more optimal for its matrices and vectors. Additionally, there are some
methods, ex. direct methods, which are only available through PETSc. The
\ref oft_petsc_solvers::oft_petsc_pre_solver "oft_petsc_pre_solver" class is provided to allow using PETSc
solvers as preconditioners for native solvers. This class acts as a wrapper around the PETSc solver, allowing
it to be called using the standard solver calling sequence.  

\section doc_solvers_basic Basic Solvers and Preconditioners

\subsection doc_solvers_basic_jacobi Jacobi Iteration

Jacobi iterations solves a system of linear equations by iterating on the method

\f[ x^{n+1} = x^n + D^{-1}(A*x^n - y) \f]

where \f$ D \f$ is a matrix of only the diagonal elements of \f$ A \f$. Functionality is provided through
either a general native interface \ref oft_solvers::oft_diag_scale "oft_diag_scale" and an optimized PETSc
interface \ref oft_petsc_solvers::oft_petsc_diagprecond "oft_petsc_diagprecond".

**XML Spec:** `<pre type="jacobi">`

\subsection doc_solvers_basic_lu LU Factorization

This method is supported through both the native and PETSc backends through
\ref oft_lu::oft_lusolver "oft_lusolver" and
\ref oft_petsc_solvers::oft_petsc_direct_solver "oft_petsc_direct_solver" for a full solver or
\ref oft_petsc_solvers::oft_petsc_luprecond "oft_petsc_luprecond" as a PETSc preconditioner.

By default the native solver performs local solves (ie as a sub-solver to Block Jacobi). With the
`superd`, `mumps`, and `strumpack` packages, the full distributed system can instead be factored across
all MPI tasks by setting `distributed` to true and using the solver directly on the global system (not
as a sub-solver to Block Jacobi). This option has no effect in serial runs or for local systems.
Distributed factorization with `strumpack` requires STRUMPACK built with MPI support (`--strumpack_mpi=1`
with `build_libs.py`), in which case the STRUMPACK options below also apply.

**XML Spec:** `<solver type="lu">` (or `<solver type="ilu">` for ILU(0))

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `package`  | Solver package to use: native {super, superd, umfpack, mumps, mkl, lapack, strumpack}, PETSc {petsc, super, superd, umfpack, mumps}. Native default: first available of mkl, strumpack, umfpack, mumps, super, superd; PETSc default: first available of mumps, super, superd, umfpack, petsc for `lu`, and `petsc` for `ilu` | str | No |

Native only options

| Group         | Description | Type      | List |
|---------------|-------------|-----------|------|
| `distributed` | Factor full distributed system across all MPI tasks (`superd`, `mumps`, and `strumpack` only) | bool | No |
| `single_prec` | Factor and solve in single precision (FP32) with FP64 conversion (`lapack`, `super`, and `superd` when built with single precision; also supported for native `<solver type="ilu">` / `<pre type="ilu">` with `<package>native</package>`) | bool | No |
| `row_perm`    | Permute rows to place large entries on the diagonal before factorization (default: true): MC64 for `superd`, MC64 matching and scaling for `strumpack`, weighted matching and scaling (`iparm(13)` and `iparm(11)`) for `mkl`, and `ICNTL(6)` for `mumps` (local factorizations only, MUMPS does not apply it to distributed matrices). Other packages pivot during factorization and ignore this option | bool | No |

\note Disabling the row permutation (`<row_perm>F</row_perm>`) is often advantageous when the LU solver is
used as a preconditioner (eg. Block Jacobi sub-solver), as it reduces setup cost and keeps the factorization
closer to the original matrix ordering. SuperLU-DIST uses static pivoting, so without the row permutation no
pivoting is performed and the factorization may be inaccurate for matrices that are not diagonally dominant.

Native STRUMPACK options, in a `<strumpack>` group (values of `-1` or omitted use the STRUMPACK defaults)

| Group          | Description | Type      | List |
|----------------|-------------|-----------|------|
| `comp_type`    | Compression of frontal matrices {none, hss, blr} (default: none) | str | No |
| `comp_rel_tol` | Relative compression tolerance | float | No |
| `comp_abs_tol` | Absolute compression tolerance | float | No |
| `leaf_size`    | Size of leaf/tile blocks for compression | int | No |
| `max_rank`     | Maximum rank of compressed blocks | int | No |
| `min_sep_size` | Minimum separator size for compression | int | No |
| `verbose`      | Print STRUMPACK information | bool | No |

\note With compression the STRUMPACK factorization is approximate, which is intended for use as a
preconditioner (eg. Block Jacobi sub-solver). STRUMPACK's iterative refinement is not supported. A
refactorization with an unchanged non-zero pattern reuses the reordering and MC64 matching/scaling from the
last full factorization (local and distributed solves). STRUMPACK only pivots within each front, so after large
changes in matrix values the solution can be inaccurate unless a full factorization is requested
(`update(.TRUE.)`, as for a change in the non-zero pattern), even though the pattern has not changed.

\subsection doc_solvers_basic_bjacobi Block Jacobi

This method is supported through both the native and PETSc backends through
\ref oft_solvers::oft_bjprecond "oft_bjprecond" and
\ref oft_petsc_solvers::oft_petsc_asprecond "oft_petsc_asprecond".

**XML Spec:** `<pre type="block_jacobi">`

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `nlocal`   | Number of local blocks (-1 for field based, `-n` for `n` field groups; empty groups are skipped) | int | Yes |
| `groups`   | Group index for each field in multi-field vector [n], in `1..-nlocal` and required for every field with `nlocal<-1` (native) | int | Yes |
| `boverlap` | Overlap boundary rows (native only) | bool | false |

\subsection doc_solvers_basic_schwarz Additive Schwarz

This method is provided as a preconditioner through both the native and PETSc backends through
\ref oft_native_solvers::oft_schwarz_precond "oft_schwarz_precond" and
\ref oft_petsc_solvers::oft_petsc_asprecond "oft_petsc_asprecond". Subdomains are grown from a
non-overlapping partition by `overlap` layers and solved with the sub-solver given by the nested
`solver` (or `pre`) element, as for \ref doc_solvers_basic_bjacobi "Block Jacobi".

In the native backend subdomains are grown in one of two modes (`overlap_mode`):
- **Graph mode** (default): layers of the matrix graph. With `nlocal=1` each process has one
  subdomain made of its owned rows, grown across processes (rows held only by other processes are
  transferred). With several local blocks (`nlocal>1`, or negative for field based blocks) the
  blocks are grown within the owned rows of each process. With `boverlap` the blocks are those of
  block-Jacobi with `boverlap`, grown within each process. `overlap=0` is block-Jacobi with the
  same `nlocal`, bit for bit, and restricted `overlap=1` with `nlocal>1` is block-Jacobi with
  `loverlap`.
- **Cell mode** (`<overlap_mode>cell</overlap_mode>`): blocks are grown by `overlap` layers of mesh
  cells instead. Cells are adjacent if they share at least a point, an edge or a face (`adjacency`),
  and a block contains every DoF of its cells. The cells and the number of blocks per process are
  defined by a cell overlap builder (\ref fem_cell_overlap::oft_fem_cell_overlap
  "oft_fem_cell_overlap") that the physics module or application attaches to the matrix
  (`cell_ovl`; MUG attaches one to its native Jacobians on every level, with `xmhd_nparts` setting
  the blocks); cell mode aborts if none is attached, and the builder's block count replaces a
  positive `nlocal` (`boverlap` is not supported, and aborts). Blocks may cross process
  boundaries for any number of blocks per process: the union of the blocks of each process is
  assembled as one subdomain across processes, so the setup needs a fixed number of exchanges
  whatever the overlap. With `overlap=0` the blocks are the DoFs of the core cells, which already
  overlap at process and block interfaces.
  Field based blocks are supported in cell mode as in graph mode: with `nlocal=-1` each block of
  the builder is split into one block per field of the matrix, and with `nlocal=-n` (`n>1`) into
  `n` blocks by field group, field `i` going to group `groups(i)` (every field must be given a
  group in `1..n`; a group with no fields gives empty blocks, which are skipped). Without
  `groups`, the default groups set on the cell overlap builder by the application are used, and
  `n` must be their number: MUG defines three, B, V, and the density and temperatures (n, T, and
  with their options Te and the hyper-diffusion field n2), with the hyper-resistivity current j2 in
  the B group, so `<nlocal>-3</nlocal>` selects them. The cells, and so
  the cross-process subdomain, are computed once and shared by all groups: block `(b,g)` holds the
  DoFs of the cells of block `b` that belong to a field of group `g`, giving the builder's block
  count times `n` blocks. Each DoF keeps its assigned block for the restricted combination, and the
  partition of unity of `weighted` counts the blocks of its own group. Coupling between fields of
  different groups inside a block is dropped, so field based blocks are cheaper to factor but
  generally need more iterations, and even blocks covering the whole mesh are not exact (they are
  then block-Jacobi by field group).

Subdomain solutions are combined (`type`, native only):
- `restricted` (default): each row is taken from the one subdomain (or block) it is assigned to;
- `additive`: sum of the subdomain solutions (rows in several subdomains are counted once per
  subdomain);
- `weighted`: additive with partition of unity weights, where each subdomain's solution is scaled
  on every row by one over the number of subdomains containing that row. Unlike `additive`, rows in
  the overlap are not over-weighted.

Periodic meshes are supported in both modes: the periodic images of a DoF held by one process form
a single subdomain DoF, and blocks grow across periodic seams. Revolved periodic domains have not
been tested with this preconditioner.

**XML Spec:** `<pre type="add_schwarz">`

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `nlocal`   | Number of local blocks (-1 for field based, `-n` for `n` field groups; in cell mode a positive value is replaced by the builder's block count, and field based blocks split each builder block) | int | Yes |
| `groups`   | Group index for each field in multi-field vector [n], in `1..-nlocal` and required for every field with `nlocal<-1` (except for the default groups in cell mode; native only) | int | Yes |
| `boverlap` | Overlap boundary rows, as for block-Jacobi (native graph mode only) | bool | No |
| `overlap`  | Number of overlap layers (native default: 1; layers of cells in cell mode) | int | Yes |
| `type`     | Combination of subdomain solutions: `restricted` (default), `additive` or `weighted` (native only) | str | No |
| `overlap_mode` | How subdomains are grown: `graph` (default, matrix graph) or `cell` (layers of mesh cells; native only) | str | No |
| `adjacency` | Cell contact defining a layer in cell mode: `point` (default), `edge` or `face` (native only) | str | No |
| `base_layers` | Layers of base mesh cells bounding the cells exchanged between processes in cell mode (default -1: equal to `overlap`, always sufficient; smaller values can truncate blocks at process boundaries and print a warning; native only) | int | Yes |

The block-Jacobi option `loverlap` is not accepted for the native Schwarz preconditioner (use
`overlap`). Values given as a list are taken per multigrid level.

\section doc_solvers_krylov Krylov Solvers

\subsection doc_solvers_krylov_cg Conjugate Gradient

This method is provided through both the native and PETSc backends through \ref oft_cg::oft_cg_solver
"oft_cg_solver" and \ref oft_petsc_solvers::oft_petsc_cg_solver "oft_petsc_cg_solver".

**XML Spec:** `<solver type="cg">`

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `atol`     | Absolute convergence tolerance | real | Yes |
| `rtol`     | Relative convergence tolerance | real | Yes |
| `its`      | Iteration limit | int | Yes |

\subsection doc_solvers_krylov_gmres Generalized Minimum Residual Method

This method is provided through both the native and PETSc backends through \ref oft_gmres::oft_gmres_solver
"oft_gmres_solver" and \ref oft_petsc_solvers::oft_petsc_gmres_solver "oft_petsc_gmres_solver".

**XML Spec:** `<solver type="gmres">`

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `atol`     | Absolute convergence tolerance | real | Yes |
| `rtol`     | Relative convergence tolerance | real | Yes |
| `its`      | Iteration limit | int | Yes |
| `nrit`     | Restart size | int | Yes |
