# Multirate time stepping

In a time-accurate run, multirate time stepping lets each cell advance with a sub-step close to its own stability limit instead of the global minimum. In MOSE it is available for **time-accurate runs only** and uses a recursive Heun (SSP-RK2) method. It is configured in `[MOSE-Multirate]`.

The method is in [Time Integration](../../theory/numerics/time/multirate/index.md); its checks are in [Multirate Verification](../../vv/multirate/index.md).

## Minimal configuration

```ini
[MOSE-Numerics]
time-scheme = RK2
time-accurate = true
integration-variables = cons

[MOSE-Multirate]
enabled = true
max-level = 10
safety = 2.0
levels = recompute
recompute-every = 1
```

The defaults suit production runs. Set `cfl` and `vnn` within the [limits below](#limits-on-cfl-and-vnn). Before relying on it, check the [scope](#scope): several models and boundary types are not supported.

## Keys

One iteration is one macro step $H$, and the residual printed is the change of the state over it.

| Key | Default | Meaning |
|-----|---------|---------|
| `enabled` | `.false.` | Turns the integrator on. Fixed for the run. |
| `max-level` | 10 | Deepest level allowed. The finest cells advance with $H/2^L$, $L \le$ `max-level`; fewer levels are used when the local steps span fewer octaves. |
| `safety` | 2.0 | Safety factor $\sigma \ge 1$: every cell advances with a sub-step of at most $\Delta t^\text{cap}/\sigma$, $\Delta t^\text{cap}$ being its local CFL/VNN step. With `max-level = 0`, $\sigma = 1$ gives the single-rate step. |
| `macro-step-target` | 0 | Caps $H$, in seconds; 0 = no cap. |
| `levels` | `recompute` | `recompute` rebuilds the level map for the $H$ taken: use it for production. `fixed` keeps the map of the first macro step, so that the error of a run measures the order of the scheme alone: use it for order studies only. |
| `recompute-every` | 1 | Macro steps between two rebuilds of the map (`levels = recompute`). |
| `fixed-macro-step` | 0 | A constant $H$, as a multiple of the smallest local step of the first macro step, for verification runs; 0 = adaptive. |
| `nonlocal-cfl` | `redo` | Check of condition (4) of Gnedin et al.: `off`, `count` or `redo` ([below](#the-check-nonlocal-cfl)). |
| `interface-margin` | `.false.` | Keeps the coarse step at a face between levels within $\Delta t^\text{cap}/\kappa$ of the finer cell. Always on with `redo`. |
| `max-attempts` | 21 | With `redo`: the most attempts of one macro step. |
| `force-redo` | `.false.` | Test device: rejects the first attempt of every macro step; the results must not change. |
| `conservative-correction` | `.true.` | `.false.` removes the flux correction between levels, as a positive control of the conservation tests. Keep it on for production. |
| `trace` | `.false.` | Prints the stage sequence, level map and halo lists of the first macro step (lines `MR-TRACE`, `MR-LEVEL`, `MR-HALO`, `MR-VISC`). |

`fixed-macro-step` is for verification runs. With `levels = fixed` and an $H$ above the step of the map, the finest cells start beyond their limit, and the run warns once.

## The check `nonlocal-cfl`

| Mode | What happens |
|---|---|
| `off` | No check. |
| `count` | The violations are counted and printed at the end of a run that has some. Nothing else changes. |
| `redo` | A macro step that violates the condition is redone from its start, with finer levels (at most `max-level`) or with $H$ halved when a cell needs more levels than that. |

With `redo`:

- A macro step in which a cell or a face takes a state that is not physical (not finite, a total density that is not positive, a negative pressure, a temperature outside the tables of the gas) is redone with $H$ halved on the same levels.
- A face that is not physical at the start of the macro step stops the run, as in the single-rate step.
- The run stops, with the rejections by cause, when $H$ falls below $2^{-10}$ of its first attempt or when `max-attempts` attempts have been rejected.

With `count`, `off`, `fixed-macro-step` or `levels = fixed`, `max-attempts` gives a warning and does nothing.

At the start of every macro step, a local step that is zero, negative, infinite or not a number stops the run, with the number of such cells and the first one, with its local step and primitive variables.

## Limits on `cfl` and `vnn`

With `max-level` > 0, `nonlocal-cfl = redo` and `levels = recompute` and no `fixed-macro-step`, the run stops at set-up when:

- `cfl` exceeds 1, or
- in a Navier–Stokes run, `vnn` exceeds 0.5.

These are the stability limits of the Heun scheme ([Time step](time-step.md)). Otherwise the set-up checks neither value.

## What the run prints

Every `shell-diter` iterations the run prints:

- the macro step $H$, the depth $L$ of its map and the cells per level;
- the wall time per level, and on several processes the part spent in the exchanges (these are the times of process 0);
- $r_\text{post}$ and $r_\text{nb}$, the largest ratios of the step each cell took to the step admitted on the state it reached, and to that of a face neighbour; a line with the number of cells above 1 for each.

When a macro step is rejected, more lines say why. At the end of the run the largest ratios are printed, with the number of macro steps that had a cell above 1. A run in which none of this happened prints no such lines. A run on several processes ends with the minimum, mean and maximum over the processes of the time of the stages and of their exchanges, per level (see [Timing](../log-messages.md#timing)). These lines only report: they change neither the steps nor the results.

## Output times, probes and restarts

- The macro step lands exactly on the output instants $k\,$`sol-dtime` and on `time-threshold`: when one falls within $H$, $H$ is cut to end there, and the time-based solution is written at that macro step. A cut macro step counts as an iteration.
- Time-based probe rows come at the end of the macro steps. A probe whose `dtime` is below $H$ writes one row per macro step.
- A restart (`newrun = false`) from a `vtk raw` or `tecplot ascii` solution goes on bit for bit as the uninterrupted run with `levels = recompute`. With `recompute-every` = $k$ > 1 it does so when it falls on a multiple of $k$. `levels = fixed` and `fixed-macro-step` cannot restart, and stop the run at set-up.
- The multirate integrator writes no file of its own.

To configure checkpoints and resume a job, see [Restart a simulation](../restart.md).

## Reading `input.ini` during the run

- The multirate keys are fixed for the run (column *During the run* of the [Parameter Registry](../reference/registry.md)): another value written during the run, `enabled` included, is an error of the reading, which `ini-error` decides. `time-accurate` is fixed too.
- The checks of `cfl`, `vnn` and `cfl-rise-threshold` are made again at every reading: a `cfl` or `vnn` above its limit, or `cfl-rise-threshold` > 0, is an error of the reading.
- A `cfl` within the limit is taken, and the interface margin follows it from the next macro step.

## Scope

The integrator runs time-accurate Heun (`time-scheme = RK2`) with `integration-variables = cons`, for the Euler and Navier–Stokes equations, laminar or with:

- `SA`, `SA-R` or `SST`, with `k-energy-coupling` and either `sst-production`, and `sst-dilatation-dissipation`;
- with `max-level = 0` also `SA-RC` and `SST-RC`.

It runs on several blocks (the 2-D axisymmetric wedge included), with an SRM grain (`502`) in mode 2, and on several MPI processes with OpenMP threads, with the same results as on one process. With `SA`, `SA-R` or `SST` the local step includes a bound of the stiffness of the turbulence sources.

Outside its scope the run stops at set-up or at its first macro step, with a message `[MOSE-Multirate] <item>` and a non-zero exit code:

- other time schemes, `prim` or `prec`, steady runs, `cfl-rise-threshold` > 0, multigrid sequences;
- implicit residual smoothing, a shock detector (also implied by `HLLC+Tramel`, `HLLC+Chen`, `HLLE++`, `AUSM+M`);
- chemistry, soot, the rotating frame;
- `Wilcox2006`, `SAcomp`, and with `max-level` > 0 `SA-RC` and `SST-RC`;
- chimera (`102`), coupled walls (`103`), an SRM grain in mode 1, gas–surface interaction (`503`–`505`), rotational periodicity (`200`) in 3-D, and boundary types without a multirate boundary flux;
- a `cfl` or `vnn` above the [limits above](#limits-on-cfl-and-vnn);
- a restart with `levels = fixed` or a `fixed-macro-step`.
