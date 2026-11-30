# Configure

MOSE is configured with one INI file, `input.ini`, in the case directory. This page answers **"how do I switch X on?"**. Find your goal in the tables, copy the key, and follow the link for the rules that go with it. Every topic page leads with the switch, then lists its keys, then the restrictions.

Keys you leave out take their defaults. For exact allowed values, use the [Parameter Registry](../reference/registry.md). New to the file? Start with [Input file basics](../input-file.md).

!!! tip "How to read the tables"
    **Mid-run** says what happens when MOSE re-reads `input.ini` during a run: **yes**: the new value is used; **no**: chosen at startup and cannot change; **start**: used only at startup. Logicals accept `true` or `false`.

## The five required keys

A case needs all five. They have no usable default.

| Key | Section | Values |
|---|---|---|
| `equations` | `[MOSE-Physics]` | `euler`, `navier-stokes` |
| `time-scheme` | `[MOSE-Numerics]` | `euler`, `RK2`, `RK3` |
| `cfl` | `[MOSE-Numerics]` | number > 0 |
| `time-accurate` | `[MOSE-Numerics]` | `true`, `false` |
| `space-reconstruction` | `[MOSE-Numerics]` | `MUSCL`, `first-order` |

## Find your switch

### Run control

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Converge to a steady state | `time-accurate = false` | no | [Numerics](numerics.md#time-scheme-and-integration-variables) |
| Follow a transient | `time-accurate = true` | no | [Numerics](numerics.md#time-scheme-and-integration-variables) |
| Stop after N iterations | `iter-threshold = N` | yes | [Run control](run-control.md) |
| Stop at a physical time | `time-threshold = t` (seconds) | yes | [Run control](run-control.md) |
| Stop when converged (steady only) | `res-threshold = 1e-6` (drop relative to iteration 1; default `1e-10`) | yes | [Run control](run-control.md) |
| Continue a saved run | `newrun = false` | start | [Restart](../restart.md) |

### Physics

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Solve viscous flow | `equations = navier-stokes` | no | [Equations](equations.md) |
| Add a turbulence model | `turbulence = SA` (or `SST`, `SSGLRR`, …; default `none`); tune in `[MOSE-Turbulence]` | no | [Turbulence](turbulence.md) |
| Add finite-rate chemistry | `chemistry = finite-rate` (default `frozen`); needs `chemistry-info.txt` and `chemistry-*.dat` | no | [Chemistry](chemistry.md) |
| Use equilibrium chemistry | `chemistry = equilibrium`; needs `composition.txt` | no | [Chemistry](chemistry.md) |
| Choose the chemistry ODE solver | `ode-solver = H-radau5` (default) in `[MOSE-Chemistry]` | no | [Chemistry](chemistry.md) |
| Skip chemistry in some blocks | `exclude-blocks = 2 5` | no | [Chemistry](chemistry.md#blocks-without-chemistry-exclude-blocks) |
| Run in a rotating frame | `rotational-frame = rigid-body`, then `omega`, `axis`, `origin` in `[MOSE-Rotating-Frame]` | no (`omega`, `axis`, `origin`: yes) | [Rotating frame](rotating-frame.md) |

### Numerics

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Change the time step | `cfl` (convective) and `vnn` (diffusive, default `0.3`) | yes | [Choosing the time step](../advanced/time-step.md) |
| Pick the Riemann solver | `riemann-solver = HLLC` (default; many others) | no | [Numerics](numerics.md#reconstruction-and-riemann-solver) |
| Go first-order | `space-reconstruction = first-order` | no | [Numerics](numerics.md#reconstruction-and-riemann-solver) |
| Change the limiter (MUSCL) | `flux-limiter = minmod` (also `vanalbada`, `superbee`, `vanleer`, `mc`) | no | [Numerics](numerics.md#reconstruction-and-riemann-solver) |
| Speed up steady convergence | `irs = true` or `irs-beta > 0` (steady only; cannot be switched on mid-run) | yes, if on at start | [Residual smoothing](../advanced/residual-smoothing.md) |
| Precondition for low Mach (steady) | `integration-variables = prec` with `riemann-solver = HLLC-PC` | no | [Low-Mach preconditioning](../advanced/preconditioning.md) |

### Multigrid and multirate

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Start on coarse grids (grid sequencing) | `[MOSE-Multigrid]` `levels = 3`, plus `level<n>-iter`; one `bc<n>.txt` per level | `levels`: no; `level<n>-iter`: yes | [Multigrid](../advanced/multigrid.md) |
| Add a V or W cycle (steady, no chemistry) | `cycle = v` or `w` in `[MOSE-Multigrid]` | yes, but not switched on mid-run | [FAS cycle](../advanced/multigrid.md#fas-cycle) |
| Use local time stepping (time-accurate) | `[MOSE-Multirate]` `enabled = true`, with `time-scheme = RK2`, `time-accurate = true`, `cfl ≤ 1` | no | [Multirate](../advanced/multirate.md) |

### Output

| I want to… | Set | Mid-run | Page |
|---|---|---|---|
| Choose the solution format | `sol-format = tecplot ascii` (default), `tecplot binary`, `vtk ascii`, `vtk raw` | no | [Output](output.md#formats) |
| Write the solution every N iterations | `sol-diter = N` | yes | [Output](output.md#switches) |
| Write the solution every Δt (time-accurate) | `sol-dtime = Δt` | yes | [Output](output.md#switches) |
| Keep numbered snapshots instead of overwriting | `sol-overwrite = false` | yes | [Output](output.md#switches) |
| Choose what is written | `sol-variables`, `wall-variables` | no | [Output](output.md#variables) |
| Record a point over time | `[MOSE-Probes]` `probe1 = name`, then a `[name]` section | no | [Probes](output.md#probes) |
| Change the residual-history frequency | `res-diter = N` (default `1`) | yes | [Output](output.md#switches) |
| Print a timing report | `timer-diter = N` (default `0` = off) | yes | [Log messages](../log-messages.md#timing) |

By default MOSE writes the solution only when the run ends. For long jobs, set `sol-diter` or `sol-dtime` and `sol-overwrite = false` before launching: see [Restart a simulation](../restart.md#keep-intermediate-checkpoints).

### Reading the file

| I want to… | Set | Mid-run |
|---|---|---|
| Read the initial condition in another format | `ic-format = vtk raw` | start |
| Change how often `input.ini` is re-read | `ini-diter = N` (default `10000`) | yes |
| Stop instead of ignoring a bad re-read | `ini-error = stop` (default `warn`) | yes |

A value outside its allowed range, or of the wrong type, stops MOSE at startup. See [Validation and runtime changes](input-validation.md).

## How `input.ini` is organised

The file is a list of sections; each holds `key = value` lines.

```ini
[MOSE-Parameters]
res-threshold = 1e-8
iter-threshold = 500000

[MOSE-Physics]
equations = navier-stokes
turbulence = SST

[MOSE-Numerics]
time-scheme = RK3
cfl = 0.9
time-accurate = false
space-reconstruction = MUSCL
```

| Section | Controls | Page |
|---|---|---|
| `[MOSE-Parameters]` | When the run starts and stops | [Run control](run-control.md) |
| `[MOSE-Physics]` | Equations, turbulence, chemistry, soot, rotating frame | [Equations](equations.md) |
| `[MOSE-Turbulence]` | Turbulence-model options | [Turbulence](turbulence.md) |
| `[MOSE-Chemistry]` | Chemistry integrator, blocks without chemistry | [Chemistry](chemistry.md) |
| `[MOSE-Rotating-Frame]` | Rotating reference frame | [Rotating frame](rotating-frame.md) |
| `[MOSE-Numerics]` | Time scheme, time step, reconstruction, Riemann solver | [Numerics](numerics.md) |
| `[MOSE-Multigrid]` | Grid sequencing and FAS cycles | [Multigrid](../advanced/multigrid.md) |
| `[MOSE-Multirate]` | Local time stepping (time-accurate) | [Multirate](../advanced/multirate.md) |
| `[MOSE-IO]` | Solution files, output frequency, re-reading the file | [Output and probes](output.md) |
| `[MOSE-Probes]` | Point probes for time histories | [Output and probes](output.md#probes) |

**Rules in one minute.**

- Section and key names are case-sensitive. Copy the spelling from the registry.
- A key you leave out takes its default, silently. A key MOSE does not know is warned about and ignored.
- A missing required value, a wrong type, a non-finite number, or a value outside its allowed range stops the run at the start.
- Full-line comments start with `!`, `;` or `#`. After a value, use `;` for a comment (`cfl = 0.9 ; CFL number`); a `#` or `!` after a value is part of the value.
- MOSE re-reads the file every `ini-diter` iterations. Only keys marked *taken* in the registry change during the run.

`levels` of `[MOSE-Multigrid]`, `probe<n>` of `[MOSE-Probes]` and `stationary-face-<n>` of `[MOSE-Rotating-Frame]` are read at set-up before the registry is built, so the registry shows them only in part.
