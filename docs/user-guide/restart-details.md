# Restart & Recovery

## Do I need a restart?

No, not for a new simulation. The default `newrun = true` starts from `INPUT/ic.*`. A restart is only for continuing a previous run from a solution already written in `OUTPUT/`.

To continue a run, keep the case directory and its output files, set `newrun = false` in `[MOSE-Parameters]`, and launch a new MOSE process. The setting is read at startup; changing it while the solver is running does nothing.

```ini
[MOSE-Parameters]
newrun = false
```

At startup MOSE looks for `OUTPUT/field.*` in the format selected by `sol-format`. If there is no `field.*`, it searches the numbered `field<N>.*` snapshots. A usable solution must contain its simulation time; a file without time metadata cannot be used as a restart.

**Plan checkpoints before a long job.** Set `sol-diter` for steady runs or `sol-dtime` for time-accurate runs. The defaults are so large that they do not provide regular recovery points. With `sol-overwrite = true`, the checkpoint is replaced each time; with `false`, numbered snapshots are retained.

To start a *new* run from a previous flow field instead, copy the solution to `INPUT/ic.*`, select its format with `ic-format`, and leave `newrun = true`. That reuses the field but resets time and run counters.

---

This page gives the details behind [Restart](reference/initial-conditions.md#restart): how a solution is read, what a restart continues
exactly, what each format keeps, and the cases where a restart is not identical to the run in one go.

## Reading the solution

When resuming from a previous run (`newrun = false` in `input.ini`), MOSE reads the initial condition from the latest solution file in `OUTPUT/` instead of from `INPUT/`: `OUTPUT/field.*`, written at the end of a run, or else the highest-numbered `OUTPUT/field<N>.*` (`sol-overwrite = false`). The file is read through ORION, in the `sol-format` format. The flow field is restored, with the physical time of a time-accurate run and the global iteration count of a steady run: from a vtk solution, `CYCLE`, or `|TIME|` when the file holds no `CYCLE`; from a Tecplot solution, the magnitude of `SOLUTIONTIME`.

## Time of a solution

A steady run writes its Tecplot solutions at a negative `SOLUTIONTIME`, minus the global iteration count, in zones without `STRANDID` (static zones), and a time-accurate run at its physical time, with the zone of block *b* in strand *b* (`STRANDID` = *b*), so that Tecplot follows each block through the solutions of the run. A restart from Tecplot reads a negative `SOLUTIONTIME` as a steady solution, whose global iteration count is its magnitude; in a `.szplt` file it is the solution time of the zones (the data set auxiliary data `Time` holds the magnitude only).

Tecplot solutions written by earlier versions of MOSE hold the count of a steady run as a positive `SOLUTIONTIME`, with `STRANDID = 0`: a steady restart goes on from them as before, but a time-accurate restart takes them for a solution at time t = count. To start a transient from such a solution, use it as the initial condition (`INPUT/ic.tec`, `newrun = true`), which starts at t = 0.

A solution that holds no time, a vtk file without `TIME` or a Tecplot ASCII file without `SOLUTIONTIME`, cannot be restarted from, since a restart goes on from the time of its solution: the run stops at setup with a message. To start a run from such a solution, use it as the initial condition (`INPUT/ic.*`, `newrun = true`). A solution whose time, or one of the counters it holds (below), is not finite (NaN or infinity) stops the run at setup as well, with the file and the name of the value.

## Files of the run

If the run went on after the solution the restart reads (it stopped without writing `field.*`, and the restart reads the last `field<N>`), `residual-history.dat`, the probe files and, with the rotating frame, `torque.dat` still hold the rows written after that solution: MOSE passes every row of these files to the file system when it writes it, so a run stopped before its end, killed or at the time limit of a queue, leaves in them all the rows it wrote.

A restart from a solution with its counters (below) drops those rows first, the rows of later iterations and the time-based probe rows of later times, and then appends its own, so the files go on as those of the uninterrupted run; a last row cut in the middle (a file cut by hand) is dropped too, and a file that does not end with a newline gets one. With any other solution the rows stay and the restart appends its rows after them: remove them before restarting, and leave a newline at the end of the file.

## Exact restart

Every solution stores the values of its cells so that a restart reads back the 64-bit values written: the binary formats (`vtk raw`, `tecplot binary`) store their bits, and the text formats (`vtk ascii`, `tecplot ascii`) write 17 significant digits, the fewest that give back every 64-bit value. The field solution also stores the counters that decide what the run does and writes next, with the same names in every format: as field data of the `.vts` files of a vtk solution, as data set auxiliary data of a Tecplot solution (`DATASETAUXDATA` records after the zones of a `.tec` file):

| Item | Content |
|------|---------|
| time | Physical time; in a steady run minus the global iteration count (`CYCLE`), as in the wall and diagnostic outputs: `TIME` in vtk, the `SOLUTIONTIME` of the zones in Tecplot |
| `CYCLE` | Global iteration count, over all grid levels: first column of `residual-history.dat`, probe rows with `diter` |
| `MOSE_ITERATION` | Iteration count of the grid level of the solution: CFL ramp (`cfl-rise-threshold`), `sol-diter`, `res-diter` |
| `MOSE_OUTPUT_NUMBER` | Number of the last numbered solution (`sol-overwrite = false`) |
| `MOSE_GRID_LEVEL` | Grid level being solved (multigrid sequence) |
| `MOSE_LAST_OUTPUT_TIME` | Time of the last time-based solution (`sol-dtime`) |
| `MOSE_RES_REFERENCE` | Density residual of the first iteration of the grid level: the unit of `res-threshold` (steady runs) |

A restart from such a solution goes on as the uninterrupted run would: within the limits below, the run split in two parts writes the same files as the run in one go, byte for byte, numbered solutions, `residual-history.dat` and probe files included. The first part may end on any iteration, an output iteration too: the last iteration of a run writes the outputs due there as any other iteration does (the probe rows, and the numbered or time-based solution with its wall and diagnostic files), then the final solution, with the counters as they are after those outputs (with `sol-overwrite = true` the final solution is that output).

Why the run is the same: an iteration of MOSE computes the next state from the primitive variables of every cell, the physical time, the counters of the table above and the time counter of each probe. Everything else it uses (ghost cells, shock sensor, reference velocity of the preconditioning (but see the k–ω models and its smoothing below), stiffness of the turbulence sources, time steps, fluxes and residuals) is computed again from these at every stage or step, and the boundary data from the input and the time.

A solution holds the primitive variables with all their bits (64-bit values written and read back as they are), the time and the counters; the restart sets the time counter of each probe from the time and drops the rows of `residual-history.dat` and of the probe files written after the solution (below). The restarted run therefore starts from the state of the uninterrupted run and, with the same executable and the same numbers of MPI ranks and OpenMP threads, repeats the same operations and writes the same bits.

The limits below are the cases in which part of that state is not in the solution, or in which the uninterrupted run writes something that the solution does not record. The tests `Restart`, `Restart.Counters` and `MPIRestart` check it on steady, time-accurate and multigrid runs, with probes, on one and two ranks, in every format (`Restart.Counters`; `tecplot binary` when MOSE is built with TecIO).

The counters are taken only from a solution written by a run of the same kind, steady or time-accurate (a steady run writes its solutions at a negative time, minus the global iteration count; the vtk files written before at `TIME` = −1 are steady too). A time-accurate restart from a steady solution starts a new transient at t = 0, with the counters of a new run.

Time-based probe rows (`dtime`) fall on the multiples of `dtime`. A restart that goes on in time writes next the row of the first multiple its time has not reached, whatever the format of the solution; a transient started from a steady solution starts again from the first one.

## What each format keeps

| `sol-format`, `ic-format` | Files | Written | Read | Steady solution | Restart | Counters |
|---|---|---|---|---|---|---|
| `tecplot ascii` | `.tec` | yes | yes | negative `SOLUTIONTIME`, zones without `STRANDID` | exact: 17 significant digits | `DATASETAUXDATA` records after the zones |
| `tecplot binary` | `.szplt` (needs TecIO) | yes | yes | negative solution time of the zones, static zones | exact: the bits | data set auxiliary data |
| `vtk ascii` | `.vtm` and its `.vts` block files, ascii data | yes | yes | negative `TIME` | exact: 17 significant digits | field data |
| `vtk raw` | `.vtm` and its `.vts` block files, raw appended data | yes | yes | negative `TIME` | exact: the bits | field data |
| (vtk binary) | `.vtm` and its `.vts` block files, base64 data | no | yes, with `vtk ascii` or `vtk raw`: the reader takes the format that each block file declares | negative `TIME` | exact: the bits | field data |

The time of a solution is its physical time in a time-accurate run, with the zone of block *b* in strand *b* in Tecplot, and minus the global iteration count in a steady run; the wall and diagnostic outputs carry the time of the field. A restart reads the time, the steady marker and the counters in every format; an initial condition (`INPUT/ic.*`, `newrun = true`) takes the field only and starts at time 0 (or iteration 0).

The older binary format of Tecplot (`.plt`) is neither written nor read. The tests `Restart.Counters` (restart and counters in `vtk raw`, `vtk ascii`, `tecplot ascii` and, when MOSE is built with TecIO, `tecplot binary`), `Restart` (initial condition from `vtk raw`, `vtk ascii` and `tecplot ascii`; a solution without a time refused) and `OutputFiles.VtkNames` (the time of the field, wall and diagnostic outputs) check it.

## Limits

- **Solutions written by earlier versions of MOSE.** Earlier versions wrote no counters, in any format: from a solution without the counters the restart restores the field, the time or the global iteration count, and starts the other counters as a new run does. The CFL ramp starts again, `sol-diter` counts from the restart, the numbered solutions start again from `field1` (replacing those of the first part) and a multigrid sequence starts again from the coarsest level. Text files written with 15 significant digits do not give back every 64-bit value either: the restarted run is then close to the uninterrupted one, not identical.
- **Solutions without `MOSE_RES_REFERENCE`.** A solution written by an earlier version of MOSE does not hold the density residual of the first iteration: a steady restart from it measures `res-threshold` from the residual of its own first iteration, as a new run, and says so with a warning. When the residual has already fallen, the restart asks for a further fall by `res-threshold`, which can lie below the round-off of the run: it may then end only at `iter-threshold`. To end about where the uninterrupted run would, set `res-threshold` to ε R₁/Rₙ, with ε the threshold of the first part and R₁, Rₙ the density residuals of `residual-history.dat` at the first iteration and at the iteration of the solution.
- **Time-based probe rows.** The uninterrupted run writes at most one time-based row per probe and per step: when a step passes a multiple of `dtime` without writing its row (a step longer than `dtime`, or a step that writes a `diter` row), the run writes the missed rows later, one per step, while a restart writes next the row of the first multiple its time has not reached. The probe files of a restart are those of the run in one go only when no step passes a multiple of `dtime` without writing its row.
- **Probe variables changed before the restart.** To drop the rows written after the solution, the restart counts the values of each probe row with the `variables` of its own input (a row can take more than one line): if the variables of a probe changed, the rows of its file are not those the restart counts, and it may keep or drop the wrong ones.
- **Multigrid.** A run ends on the finest grid level, where `field` and `field<N>` are written: from a solution with its counters, the restart goes on on the finest level, without solving the coarser ones again. A solution written while a coarser level was being solved (`field-prolongated`, prolongated to the finest level, and `field-level<L>`, on level *L*, both with the time of their iteration) is not read by a restart. Renamed `field` by hand, it goes on on its grid level, from iteration 0 of that level and from the solution restricted again from the finest level, which differs from the solution of that level (restriction after prolongation does not give it back): the run does not reproduce the uninterrupted one.
- **`res-diter` greater than 1, steady runs.** The first iteration of a restart computes the density residual, which the uninterrupted run computes only every `res-diter` iterations: the rows of `residual-history.dat` are the same, but up to the next multiple the convergence test (`res-threshold`) uses that residual, where the uninterrupted run uses the one of the last multiple. When that residual meets the test there, the two runs stop at different iterations.
- **Preconditioning with SST or Wilcox 2006.** The reference velocity Ur is recomputed from the restored solution. Its viscous floor takes the eddy viscosity of the model with the velocity gradient of the state the last stage started from ([theory](../theory/numerics/time/preconditioning.md#reference-velocity-of-the-preconditioning)), which the solution does not hold: the restart takes the gradient of the restored state, so its first step can differ from that of the uninterrupted run in the cells where the strain rate limits the eddy viscosity and the floor sets Ur. The eddy viscosity of Spalart–Allmaras does not take the gradient: with it, and without a turbulence model, the restart is exact.
- **Smoothing of the reference velocity (`preconditioning-Ur-smooth` > 0) with block connections.** During a run, the smoothing at the end of a stage takes, in the ghost cells of a block connection, the Ur of the neighbouring block copied at the start of the stage, not yet updated. The solution does not hold it: in the smoothing that prepares the first step after the restart, the Ur of the connection ghost cells is zero, so that step can differ next to the connections. With the default, 0, there is no smoothing.
