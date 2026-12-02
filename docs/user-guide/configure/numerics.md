# Numerics

`[MOSE-Numerics]` holds the choices of the scheme: how the solution advances in time, how large the step may be, and how each face flux is computed. This page lists the switches and their hard rules. How to *choose* among them is in [Advanced Setup](../advanced/index.md).

## Time scheme and integration variables

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `time-accurate` | required | `true`: time-accurate (transient). `false`: steady. | fixed |
| `time-scheme` | required | `euler` (forward Euler), `RK2` (Heun), `RK3` (SSP-RK3) | fixed |
| `integration-variables` | `cons` | `cons` (conservative update), `prim` (linearised primitive update), `prec` (Weiss–Smith preconditioning; steady runs, with `HLLC-PC`) | fixed |

- `time-scheme` is required: a run without it stops at set-up with `[ERROR] Required parameter not set: time-scheme`. The Default column of the registry lists `euler` for it, a placeholder that a required key never uses.

## Time step

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `cfl` | required | Courant number of the convective step | taken |
| `vnn` | 0.3 | Diffusion number of the viscous step | taken |
| `cfl-rise-threshold` | 0 | CFL ramp at the start of a run | taken |

`cfl` and `vnn` have hard limits that depend on `time-scheme`. How to choose them is in [Choosing the time step](../advanced/time-step.md).

## Reconstruction and Riemann solver

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `space-reconstruction` | required | `MUSCL` or `first-order` | fixed |
| `flux-limiter` | van Leer | `vanalbada`, `minmod`, `superbee`, `vanleer`, `mc` (MUSCL only) | fixed |
| `riemann-solver` | `HLLC` | `HLLC`, `HLLC+Tramel`, `HLLC+Chen`, `HLLC-PC`, `HLLE`, `HLLE++`, `SLAU`, `SLAU2`, `LMRoe`, `MiczekRoe`, `AUSM+`, `AUSM+M`, `LLF`, `Rusanov`, `exact` | fixed |
| `riemann-options-Mco` | 0.0 | Low-Mach acoustic-dissipation cutoff Mach (floor) | taken |
| `shock-detector` | from the solver | `Tramel` or `Chen` | fixed |
| `diffusive-metric` | `stencil` | Face metric of the viscous fluxes: `stencil` (exact for a linear field on any mesh) or `mean` (mean of the two cell metrics) | fixed |
| `cut-overlap-fill` | `linear` | Fill of the ghost cells of the `105` faces of a cut-overlap mesh: `linear` (exact for a linear field) or `convex` (the mean of the donors' values) | fixed |

- `space-reconstruction = MUSCL` without `flux-limiter` takes van Leer, with a warning. A `flux-limiter` given with `first-order` is ignored, with a warning.
- Without `shock-detector`, `HLLC+Tramel` and `HLLE++` take the Tramel sensor, `HLLC+Chen` and `AUSM+M` that of Chen, and the other Riemann solvers none.
- `riemann-options-Mco = 0` with a low-Mach Riemann solver (`AUSM+M`, `HLLC+Chen`, `LMRoe`) is an error, at the start and at every reading.
- The solvers are described in [Riemann solvers](../../theory/numerics/riemann/index.md).
- `cut-overlap-fill` acts on a cut-overlap mesh only: [Cut-overlap](../boundaries/connections.md#cut-overlap-105-106).

## Other options of the scheme

These are switched on elsewhere in `[MOSE-Numerics]` or in their own sections. Each has a page in [Advanced Setup](../advanced/index.md) that says when to use it.

| I want… | Switch | Page |
|---|---|---|
| Faster steady convergence | `irs = true` or `irs-beta` > 0 (steady only) | [Residual smoothing](../advanced/residual-smoothing.md) |
| Steady low-Mach flow | `integration-variables = prec` with `riemann-solver = HLLC-PC` | [Low-Mach preconditioning](../advanced/preconditioning.md) |
| Coarse grids to start, or a multigrid cycle | `[MOSE-Multigrid]` `levels`, `cycle` | [Multigrid](../advanced/multigrid.md) |
| Local time stepping (time-accurate) | `[MOSE-Multirate]` `enabled = true` | [Multirate](../advanced/multirate.md) |
