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
Without it, a system distributed across MPI tasks cannot be factored directly (the solver aborts and asks
for Block Jacobi or Additive Schwarz), except on periodic grids, where the locally-owned rows and columns
are factored, as by Block Jacobi with one block per task.
Distributed factorization with `strumpack` requires STRUMPACK built with MPI support (`--strumpack_mpi=1`
with `build_libs.py`), in which case the STRUMPACK options below also apply.

**XML Spec:** `<solver type="lu">` (or `<solver type="ilu">` for incomplete LU, see \ref doc_solvers_basic_ilu)

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `package`  | Solver package to use: native {super, superd, umfpack, mumps, mkl, lapack, strumpack}, PETSc {petsc, super, superd, umfpack, mumps}. Native default: first available of mkl, strumpack, umfpack, mumps, super, superd; PETSc default: first available of mumps, super, superd, umfpack, petsc for `lu`, and `petsc` for `ilu` | str | No |

Native only options

| Group         | Description | Type      | List |
|---------------|-------------|-----------|------|
| `distributed` | Factor full distributed system across all MPI tasks (`superd`, `mumps`, and `strumpack` only) | bool | No |
| `single_prec` | Factor and solve in single precision (FP32) with FP64 conversion (`lapack`, `super`, and `superd` when built with single precision; also supported for native `<solver type="ilu">` / `<pre type="ilu">` with `<package>native</package>` or `<package>super</package>`, see \ref doc_solvers_basic_ilu) | bool | No |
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

\subsection doc_solvers_basic_ilu Incomplete LU Factorization

This method is supported through the native backend through \ref oft_lu::oft_ilusolver "oft_ilusolver"
(with the PETSc backend the same XML selects PETSc's ILU instead, and the options below do not apply).
Three native packages are available:
- `native`: ILU(0) (no fill outside the non-zero pattern of the matrix) with native kernels, with an
  OpenMP threaded (level-scheduled) solve, in double or single precision (`single_prec`); the default
  unless OFT is built with MKL.
- `mkl`: ILU(0) from MKL; the default when OFT is built with MKL.
- `super`: threshold-based ILU with partial pivoting (ILUTP) from SuperLU (`dgsitrf`, as used by its
  `dgsisx` driver, without the driver's equilibration and MC64 row permutation), in double or single
  precision (`single_prec`, with `sgsitrf`). Requires OFT to be built with SuperLU, and for single
  precision a SuperLU library with its single-precision routines (detected at configure time). Fill
  is controlled by a drop tolerance and a fill bound, so the factors are more accurate (and more
  expensive) than ILU(0).

The symbolic setup is redone automatically when the non-zero pattern or size of the matrix changes,
and the factorization after the solver is updated. For `super`, a refactorization with an unchanged
pattern reuses the column permutation and elimination tree, which gives the same factors as a new
factorization.

With `single_prec` (`native` and `super`; `mkl` aborts, as does `super` without the single-precision
SuperLU routines) the matrix is divided by its largest magnitude and the factors are computed and
applied in single precision (FP32), with each right hand side scaled the same way and the solution
scaled back in double precision, which halves the memory and bandwidth of the factors and keeps the
factorization within the FP32 range for matrices of any scale. The precision cannot be changed while
the solver is in use (delete it first). The `native` pivot threshold and the `super` tolerances
(`drop_tol`, `fill_tol`) are relative to the magnitudes of the matrix rows or columns, so they do not
depend on the scaling, and FP32 ILUTP drops essentially the same entries as FP64 ILUTP. A `drop_tol`
near or below FP32 round-off (about 1.E-7) keeps entries that are round-off noise, so single precision
is best combined with moderate drop tolerances (eg. the default 1.E-3), where the preconditioner is far
less accurate than FP32 anyway. Matrix entries smaller than about 1.E-38 times the largest one
underflow to zero in FP32, which can turn a small pivot into a replaced zero pivot (`fill_tol`). The
threaded solve gives the same results as the serial one up to rounding (eg. from fused multiply-add
contraction) in both precisions, with the same operations in the same order for each row; it is used when
more than one thread is available, the solver is not applied inside a parallel region (eg. Block
Jacobi with several blocks per task), and the level structure of the matrix makes it worthwhile.

The `super` defaults keep a moderate amount of fill. On the Lagrange Laplacian (quadratic and cubic
elements, 1-30k rows, one process) `drop_tol=1.E-3` gives factors with 3.5-5 times the non-zeros
of the matrix and 4-7 times fewer GMRES iterations than ILU(0), while the factorization is 10-50
times slower than ILU(0) and each application 3-5 times slower. Smaller drop tolerances need a
larger `fill_factor`: once the fill bound is reached entries are dropped by size alone, which can
weaken the preconditioner considerably (`drop_tol=1.E-4` with the default bound needed more
iterations than ILU(0) on the larger cases). The MILU variants needed more iterations than standard
ILU on these operators. ILUTP therefore pays off when a factorization is reused for many solves, or
when ILU(0) converges slowly or not at all. The `native` options (`pivot_tol`, `diag_shift`,
`threaded`) do not apply to `mkl` or `super`, and the `super` options do not apply to the ILU(0)
packages. As the default package is `mkl` in builds with MKL, give `<package>native</package>`
explicitly when relying on the `native` options or on single precision.

\warning The native solver only supports local solves: as a sub-solver to Block Jacobi or Additive
Schwarz, or directly in serial runs. Applied directly to a system distributed across MPI tasks it aborts,
except on periodic grids, where (as for the LU solver) the locally-owned rows and columns are factored.

**XML Spec:** `<pre type="ilu">`

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `package`  | Solver package to use {native, mkl, super} | str | No |
| `single_prec` | Factor and solve in single precision (FP32) with matrix and right hand side scaling (`native` and `super`; default: false) | bool | No |

`native` only options

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `pivot_tol`  | Relative small-pivot threshold: pivots smaller in magnitude than `pivot_tol` times the largest magnitude in their row are replaced (default: 1.E-12) | real | No |
| `diag_shift` | Relative diagonal shift \f$ \alpha \f$: factor \f$ A + \alpha \mathrm{diag}(A) \f$ (default: 0) | real | No |
| `threaded`   | Use the level-scheduled threaded solve (default: true) | bool | No |

`super` only options

| Group      | Description | Type      | List |
|------------|-------------|-----------|------|
| `drop_tol`     | Drop tolerance (SuperLU `ILU_DropTol`): factor entries smaller than this in relative magnitude are dropped (default: 1.E-3; SuperLU default: 1.E-4) | real | No |
| `fill_factor`  | Bound on the fill of the factors relative to the matrix (SuperLU `ILU_FillFactor`, default: 10) | real | No |
| `milu`         | Modified ILU variant (SuperLU `ILU_MILU`): 0 standard ILU, 1-3 SMILU_1-3 (dropped entries added to the diagonal; default: 0) | int | No |
| `col_perm`     | Column permutation: -1 default (COLAMD), 0 natural, 1 minimum degree on \f$ A^T A \f$, 2 minimum degree on \f$ A^T + A \f$, 3 COLAMD (default: -1) | int | No |
| `fill_tol`     | Zero pivot replacement threshold (SuperLU `ILU_FillTol`, default: 1.E-2) | real | No |
| `pivot_thresh` | Diagonal pivoting threshold (SuperLU `DiagPivotThresh`): 0 always keeps the diagonal pivot when it is non-zero, 1 is partial pivoting (default: 0.1) | real | No |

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
  (`cell_ovl`; MUG attaches one to its native Jacobians and Block-Schur sub-block matrices
  `J_BB`, `S_V`, `J_SS` on every level, with `xmhd_nparts` setting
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

\subsection doc_solvers_basic_schur Physics-Based Block-Schur (MUG)

For both 3-D xMHD models -- the mixed \f$ H(\text{curl}) + \nabla H^1 \f$ model (\ref xmhd) and the
Lagrange-only model (\ref xmhd_lag) -- a physics-based Block-Schur preconditioner
(\ref xmhd_schur::oft_xmhd_schur_pre "oft_xmhd_schur_pre", following Chacon (2008), *Phys. Plasmas*
**15**, 056103; see also Lutjens & Luciani (2010), *J. Comput. Phys.* **229**, 8130) separates the
system into magnetic (\f$ B_c, B_g \f$ in \ref xmhd or \f$ B_x, B_y, B_z \f$ in \ref xmhd_lag, plus
\f$ j_2 \f$ when hyper-resistivity is active), velocity (\f$ V_x, V_y, V_z \f$), and optional scalar
(\f$ n, T \f$, plus \f$ T_e, n_2 \f$ when active) sub-blocks. The velocity block uses the parabolized
Schur complement \f$ S_V = J_{VV} + c (\theta \Delta t)^2 W(B_0, p_0) \f$ combining the velocity
Jacobian \f$ J_{VV} \f$ with the principal (`full = .FALSE.`) symmetric positive semidefinite (for
non-negative coefficients) parabolized Alfven and acoustic wave operator \f$ W(B_0, p_0) \f$ (see
\ref xmhd_si_ops), allowing independent sub-block solvers or
\f$ h+p \f$-multigrid on each physics block with either the native or PETSc linear algebra backend.
In each cell, the magnetic wave coefficient in \f$ S_V \f$ is attenuated by
\f$ [1 + \pi^2 \eta (\theta \Delta t) \sum_k |\nabla \xi_k|^2]^{-1} \f$ (scaling by the cell
inverse-metric trace, independent of polynomial order \f$ p \f$) to avoid over-stiffening \f$ S_V \f$
in strongly resistive regions on stretched meshes. The approximation \f$ S_V \f$ omits direct
magnetic-scalar (\f$ J_{BS} \f$, \f$ J_{SB} \f$) coupling and equilibrium current/pressure-gradient
terms (`full = .FALSE.`). Because \f$ S_V \f$ adds the full velocity Jacobian \f$ J_{VV} \f$ (which
includes advection, velocity-gradient, and boundary row terms that can break symmetry), the complete
velocity operator is generally nonsymmetric; use `gmres` for general flows and reserve `cg` for
cases where both the complete operator and its preconditioner satisfy CG symmetry and
positive-definiteness assumptions.

\note Because `block_schur` uses iterative sub-block solvers (making the preconditioner slightly
variable across outer Krylov steps), the outer linear solver must be flexible GMRES (as used by
OFT's native GMRES driver in MUG); avoid non-flexible PETSc GMRES (`algorithm` 2 or 3) with
`block_schur`.

**XML Spec:** `<pre type="block_schur">` (inside `<xmhd>`)

| Group        | Description | Type | List |
|--------------|-------------|------|------|
| `schur_type` | Block factorization: `lower` (default), `ldu`, `upper`, or `diag` | str | No |
| `sv_scale`   | Finite non-negative tuning factor \f$ c \f$ on the parabolized Alfven/acoustic term in \f$ S_V \f$ (default `1.0`, matching the parabolized ideal wave Schur complement; values `< 1` can be explored when strong diffusive or parallel thermal-conduction damping weakens the physical wave coupling) | float | No |
| `b_pre`      | Optional sub-block XML container (`<solver>` or `<pre>`, including `<pre type="mg">` or `<solver type="gmres">` / `<solver type="cg">` wrapping `<pre type="mg">`) for \f$ J_{BB} \f$ | group | No |
| `v_pre`      | Optional sub-block XML container for \f$ S_V \f$ | group | No |
| `s_pre`      | Optional sub-block XML container for \f$ J_{SS} \f$ (used when density or temperature advance is active) | group | No |

Each sub-block accepts any standard OFT solver/preconditioner (including `jacobi`, `block_jacobi`,
`add_schwarz` in graph or cell mode, `mg`, `lu`/`ilu`, and `<single_prec>T</single_prec>` for
native FP32 direct/ILU sub-solvers). When `<pre type="mg">` is specified on a single-level mesh,
it falls back to its `<smoother>` (or `<coarse>`) solver. When `<pre type="mg">` is wrapped inside
`<solver type="gmres">` or `<solver type="cg">` with the PETSc backend enabled, the outer Krylov
wrapper defaults to OFT's native implementation (`native="T"`) because OFT's multilevel
preconditioner (`oft_ml_precond`) and non-`oft_petsc_precond` single-level fallbacks (such as a
`<smoother>` or `<coarse>` `<solver>`) cannot be attached directly to a PETSc KSP; PETSc matrices,
vectors, smoothers, and coarse solvers are still used inside the multigrid hierarchy. Explicitly
setting `native="F"` on a PETSc Krylov wrapper around an incompatible `<pre type="mg">` object
aborts during XML setup. If a sub-block element is omitted, default solvers are used:
- `b_pre`: GMRES(4) + field-split block-Jacobi ILU (`nlocal=-1`) for \f$ J_{BB} \f$ in \ref xmhd, or GMRES(4) + coupled block-Jacobi ILU (`nlocal=1`) for \f$ J_{BB} \f$ in \ref xmhd_lag (preserving cross-component \f$ \nabla \times (\eta \nabla \times B) - \nabla (\kappa_{db} \nabla \cdot B) \f$ coupling)
- `s_pre`: GMRES(2) + field-split block-Jacobi ILU (`nlocal=-1`) for \f$ J_{SS} \f$
- `v_pre`: multigrid (`create_mlpre`, GMRES smoother) when `nlevels > 1`, or GMRES(4) + coupled block-Jacobi ILU (`nlocal=1`) when `nlevels == 1`

For high Alfven CFL numbers (\f$ \mathrm{CFL}_A \gg 10 \f$), `<pre type="block_schur">` can be paired
with the opt-in semi-implicit velocity inertia options (`xmhd_si`, `xmhd_si_sound`, `xmhd_si_full`
in `xmhd_options`), trading temporal accuracy and wave phase speed for improved iterative
conditioning (use with caution alongside two-fluid Hall or gyroviscosity terms, which can be
distorted by added inertia; see \ref doc_mug_xmhd_eqns_time for accuracy and resolution guidance).

Example configuration with \f$ h+p \f$-multigrid on \f$ S_V \f$ (use `<nlocal>1</nlocal>` in `b_pre` for \ref xmhd_lag):
```xml
<xmhd>
  <pre type="block_schur">
    <schur_type>lower</schur_type>
    <b_pre>
      <solver type="gmres">
        <its>4</its><nrits>4</nrits>
        <pre type="block_jacobi">
          <nlocal>-1</nlocal>
          <solver type="ilu"></solver>
        </pre>
      </solver>
    </b_pre>
    <v_pre>
      <pre type="mg">
        <smoother direction="both">
          <solver type="gmres">
            <its>2</its><nrits>2</nrits>
            <pre type="block_jacobi">
              <nlocal>1</nlocal>
              <solver type="ilu"></solver>
            </pre>
          </solver>
        </smoother>
        <coarse>
          <solver type="gmres">
            <its>20</its><nrits>20</nrits>
            <pre type="block_jacobi">
              <nlocal>1</nlocal>
              <solver type="ilu"></solver>
            </pre>
          </solver>
        </coarse>
      </pre>
    </v_pre>
  </pre>
</xmhd>
```

For general 3-D runs, `lower` avoids a second \f$ J_{BB} \f$ solve per outer iteration (use `ldu`
when \f$ J_{BB} \f$ is solved accurately with a direct LU sub-solver). For double-precision (FP64)
runs, omitting `<package>` inside `<solver type="ilu">` keeps XML configurations portable across
both native and PETSc backends; on builds with MKL, `<single_prec>T</single_prec>` requires
explicitly specifying `<package>native</package>` or `<package>super</package>` (see
\ref doc_solvers_basic_ilu). When `<pre type="block_schur">` is enabled, coarse-level monolithic
Jacobians are not allocated or assembled; in matrix-free Newton-Krylov mode (`xmhd_mfnk=T`), the
fine monolithic Jacobian is skipped as well and only the sparse off-diagonal coupling blocks
required by `schur_type` (\f$ J_{VB}, J_{VS} \f$ for `lower`, \f$ J_{BV}, J_{SV} \f$ for `upper`,
both for `ldu`, none for `diag`) are assembled on the finest level, whereas linear and assembled
nonlinear runs (`xmhd_mfnk=F`) reuse the fine monolithic Jacobian directly to avoid duplicating
off-diagonal storage. For \f$ h+p \f$-multigrid on \f$ S_V \f$, an iterative coarse solver
(`GMRES(20)` + `block_jacobi` ILU) avoids distributed-LU memory overhead while matching direct
coarse solves at large mesh sizes; add `<pre type="mg">` on \f$ J_{BB} \f$ for
Hall/hyper-resistivity runs or on \f$ J_{SS} \f$ for strong anisotropic thermal conduction. For
multi-iteration nonlinear solves (\ref xmhd::xmhd_run "xmhd_run", \ref xmhd_lag::xmhd_run "xmhd_lag::xmhd_run"),
enabling Eisenstat-Walker Choice 2 adaptive linear tolerance forcing (`ew_forcing=T`, with
`ew_gamma`, `ew_alpha`, `ew_eta0`, `ew_eta_max` in `xmhd_options`) avoids oversolving early Newton
steps.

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
