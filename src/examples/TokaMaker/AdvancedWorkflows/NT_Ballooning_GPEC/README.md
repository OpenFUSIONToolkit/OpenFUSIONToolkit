# NT_Ballooning_GPEC

_Estimating the ballooning-limited pedestal height of a negative triangularity plasma with TokaMaker (and, optionally, GPEC)_

## Overview

This workflow predicts how large an edge pedestal a **negative triangularity** (NT) plasma can
support before it becomes unstable to ideal **infinite-n ballooning modes**.

TokaMaker generates a family of bootstrap-consistent free-boundary equilibria that scan the
pedestal height at fixed shape and plasma current, and evaluates the infinite-n ballooning
stability boundary of each one with its built-in `OpenFUSIONToolkit.TokaMaker.ballooning`
module. The pedestal at which the edge first crosses that boundary is the prediction.
[GPEC](https://github.com/OpenFUSIONToolkit/GPEC) can optionally compute the same boundary from a
gEQDSK of each equilibrium, as an independent check and as an example of coupling TokaMaker to
GPEC. NT is the interesting case here because high-n ballooning modeling has found that NT
equilibria do not have access to the second stable region
([A.O. Nelson et al., Nucl. Fusion 62, 096020 (2022)](https://doi.org/10.1088/1741-4326/ac8064)).
This example relies on that result, and does not test it, when it takes the first ballooning
boundary as the operative pedestal limit.

The example uses the same DIII-D NT discharge (shot 192185 at 2440 ms) and mesh as the other
DIII-D examples in `examples/TokaMaker/DIIID`, which it reads directly from that folder.

## File overview

| File | Role |
|---|---|
| `DIIID_NT_ballooning_GPEC_ex.ipynb` | Main notebook — run top to bottom |
| `compute_ballooning_boundary.jl` | Julia driver that calls GPEC for the ballooning boundary of each gEQDSK (optional GPEC step) |
| `requirements_NT_Ballooning_GPEC.txt` | Python packages needed in addition to OFT |

The notebook creates a `ballooning_scan/` directory at runtime holding the gEQDSK written for
each equilibrium and, when GPEC is run, the `ballooning_boundary_*.json` file GPEC writes back
for it. These
outputs are not shipped with the example.

## Prerequisites

### 1. Python and OpenFUSIONToolkit

- The packages in `requirements_NT_Ballooning_GPEC.txt`:
  ```bash
  pip install -r requirements_NT_Ballooning_GPEC.txt
  ```
- A build of OFT providing `OpenFUSIONToolkit.TokaMaker`, including the `ballooning`, `bootstrap`
  and `util` submodules. As in the other examples, set `OFT_ROOTPATH` to the OFT install root before
  launching Jupyter, or have OFT on your `PYTHONPATH`.

### 2. Julia and GPEC (optional, recommended)

GPEC is developed alongside OFT but distributed as a separate Julia package, so it is treated
here the way the TokaMaker+TORAX pulse design workflow treats TORAX: as an external module that
you install yourself and point the notebook at.

GPEC is optional. If the notebook cannot find GPEC or Julia, it prints these setup instructions,
runs every step with TokaMaker alone, and warns at each step that would have used GPEC that the
result has not been independently checked. To skip GPEC on purpose, even when it is installed,
set `use_gpec = False` in the notebook's GPEC setup cell.

1. Install [Julia](https://julialang.org/) and make sure `julia` is on your `PATH`.
2. Obtain GPEC. Either add it to this repository as a submodule:
   ```bash
   # from the root of the OpenFUSIONToolkit repository
   git submodule add https://github.com/OpenFUSIONToolkit/GPEC.git external/GPEC
   git submodule update --init --recursive
   ```
   or clone it anywhere you like:
   ```bash
   git clone https://github.com/OpenFUSIONToolkit/GPEC.git
   ```
3. Instantiate the Julia project once, so its dependencies are installed:
   ```bash
   julia --project=/path/to/GPEC -e 'using Pkg; Pkg.resolve(); Pkg.instantiate(); Pkg.precompile()'
   ```
   `Pkg.resolve()` is what regenerates GPEC's `Manifest.toml` when it has fallen out of date with
   respect to its `Project.toml`. If you skip it and the notebook fails with

   ```
   ERROR: LoadError: ArgumentError: Package DelaunayTriangulation [...] is required but does
   not seem to be installed: - Run `Pkg.instantiate()` to install all recorded dependencies.
   ```

   (or the same message for any other package), run the command above — `Pkg.instantiate()` on
   its own cannot install a direct dependency that is missing from the manifest. GPEC's
   `Manifest.toml` is git-ignored, so regenerating it is a local operation only.

4. Optional: If you would like to use [juliacall](https://juliapy.github.io/PythonCall.jl/stable/) to
   call GPEC directly from Python you must also ensure that `juliacall` is installed in your
   python environment _and_ that `PythonCall` is available in your Julia environment.

The notebook locates GPEC by looking, in order, at the `GPEC_PROJECT` environment variable,
`external/GPEC` in any parent directory (the submodule location above), and a `GPEC` clone
sitting next to the OpenFUSIONToolkit checkout. Setting `GPEC_PROJECT` explicitly is the
unambiguous option:

```bash
export GPEC_PROJECT=/path/to/GPEC
```

## Running

```bash
export OFT_ROOTPATH=/path/to/OpenFUSIONToolkit   # or have OFT on PYTHONPATH
export GPEC_PROJECT=/path/to/GPEC                 # optional, see above
jupyter lab DIIID_NT_ballooning_GPEC_ex.ipynb
```

Run the cells top to bottom. The TokaMaker equilibrium solves take roughly ten seconds each, and
the TokaMaker ballooning boundary of each equilibrium less than a second more. When GPEC is used, the
two cells that call Julia are the slow steps: the first GPEC call pays Julia's JIT compilation
cost (a minute to a few minutes), after which each equilibrium takes about ten seconds.

This example is not part of the automatically tested example suite (`test_examples.sh`), since
it depends on external tools.

## Method

1. **Baseline equilibrium.** The DIII-D NT gEQDSK is reproduced with an inverse solve, using the
   LCFS as an isoflux constraint and the EFIT coil currents as regularization targets, exactly as
   in the `DIIID_baseline_ex` example.
2. **Local NT proxy.** `eval_NT_H_proxy()` gives a cheap geometric read on edge ballooning
   stability — whether the maximum local shear on a near-edge surface sits in good or bad
   curvature ([A.O. Nelson et al., Nucl. Fusion 62, 096020 (2022)](https://doi.org/10.1088/1741-4326/ac8064)).
   It says whether the surface is favourably arranged, not how much pressure gradient it holds,
   which is what the ballooning calculations below add.
3. **Pedestal family.** `Hmode_profiles()` builds kinetic profiles at fixed density and fixed
   pedestal width, scanning the pedestal temperature with a stiff core ($T_{core}/T_{ped}$ fixed).
4. **Bootstrap-consistent equilibria.** `solve_with_bootstrap()` evaluates the Redl/Sauter
   bootstrap current from the kinetic profiles and reconstructs $FF'$ self-consistently, so the
   pedestal bootstrap current — and the reduction in edge magnetic shear it causes — feeds into the
   stability calculation.
5. **Ballooning boundary (TokaMaker).** On each surface with $\psi_N \geq 0.8$,
   `ballooning_surface()` and `ballooning_stable()` test infinite-n ballooning stability while
   `ballooning_scale_pressure()` multiplies $p'$ at fixed $dq/d\psi$ (Greene and Chance's local
   equilibrium variation). The smallest unstable scaling $s_{crit}$ gives $\alpha/\alpha_{crit} = 1/s_{crit}$,
   independent of how $\alpha$ is normalized.
6. **Ballooning boundary (GPEC, optional).** For each gEQDSK, GPEC's
   `LocalStability.ballooning_alpha_boundary` returns the experimental pressure-gradient drive
   $\alpha(\psi_N)$ and the first critical $\alpha_{crit}(\psi_N)$ at which the ballooning
   $\Delta'$ changes sign, from the same scan of $p'$ at fixed shear. The gEQDSK is truncated at
   TokaMaker's $\psi_N = 1 -$ `lcfs_pad`, so GPEC's $\psi_N$ is rescaled by $1 -$ `lcfs_pad`
   before the two are compared.
7. **Marginal pedestal.** The scan is reduced to $\max(\alpha/\alpha_{crit})$ over
   $\psi_N \geq 0.8$ per case, and TokaMaker's ratio is interpolated to one to give the
   ballooning-limited pedestal height. A final equilibrium is solved at that pedestal and checked
   with TokaMaker and, when available, GPEC.

## Limitations

- The two ballooning calculations use different methods: TokaMaker tests a finite-difference
  matrix on a field line, with the ends matched to the decaying large-angle solution, while GPEC integrates the
  ballooning equation for $\Delta'$. On this example they agree to within a few percent in
  $\max(\alpha/\alpha_{crit})$ and in the marginal pedestal height, and by a few percent more on
  individual surfaces. Part of the difference is that GPEC sets the solution to zero at a finite
  distance along the field line. For the 260 eV case, making that distance 16 times longer reduces
  the difference from 2.5-3.8% to 1.1-1.5% for $\psi_N$ = 0.4-0.85, but it does not explain the
  difference in the pedestal. Only the ballooning angle $\theta_k = 0$ is used in both. This is enough for
  the first boundary here, but not for judging stability above it, where surfaces that are stable at
  $\theta_k = 0$ can be unstable at other angles.

- Only the **infinite-n** ballooning limit is imposed. A complete pedestal prediction (EPED-like)
  also needs the finite-n peeling-ballooning boundary and a pedestal width scaling; here the
  width is fixed by hand.
- The core profile shape, density profile, $Z_{eff}$, and pedestal width are prescribed rather
  than predicted, so the absolute pedestal height depends on those choices. The workflow is most
  useful for comparing configurations (shape, collisionality, current) under a fixed set of
  assumptions.
