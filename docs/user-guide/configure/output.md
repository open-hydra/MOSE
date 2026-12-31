# Output and probes

`[MOSE-IO]` controls what is written, how often, and how MOSE re-reads `input.ini`. This page covers the switches, the files MOSE writes, their formats and variables, and probes.

## Switches

`[MOSE-IO]` controls what is written and how often, and how MOSE re-reads `input.ini`.

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `ic-format` | `tecplot ascii` | Format of the initial condition `INPUT/ic.*` | start only |
| `sol-format` | `tecplot ascii` | Format of the solution `OUTPUT/field.*`: `tecplot ascii`, `tecplot binary`, `vtk ascii`, `vtk raw` | fixed |
| `sol-diter` | 1000000000 | Write the solution every this many iterations | taken |
| `sol-dtime` | 1e30 | Write the solution every this much time | taken |
| `sol-overwrite` | `true` | `true` overwrites the solution; `false` keeps numbered snapshots `field<N>.*` | taken |
| `atomic-output` | `true` | How an output replaces the previous one ([files written whole](#files-written-whole)): `true`, `nosync` or `false` | start only |
| `sol-variables` | `thermo` | Solution variables to write | fixed |
| `wall-variables` | `mech thermal` | Wall variables to write | fixed |
| `res-diter` | 1 | Residual-history frequency (iterations) | taken |
| `shell-diter` | 1 | Screen (shell) output frequency (iterations) | taken |
| `timer-diter` | 0 | Wall-clock timing report frequency (0 = off) | taken |
| `decomposition-map` | `none` | Block-to-rank map in `INPUT/` (`none`: MOSE assigns the blocks) | start only |
| `ini-diter` | 10000 | Re-read `input.ini` every this many iterations | taken |
| `ini-error` | `warn` | Error in a re-read: `warn` keeps the previous values, `stop` stops the run | taken |

The defaults write the solution only when the run ends. For long jobs set `sol-diter` or `sol-dtime` and `sol-overwrite = false` before launching ([checkpoints](../restart.md#keep-intermediate-checkpoints)). 

## Output files

After a run completes, the `OUTPUT/` directory contains:


| File | Description |
|------|-------------|
| `field.*` | Solution fields ($\rho$, $u$, $v$, $w$, $p$, $T$, …) |
| `residual-history.dat` | Iteration-by-iteration residual norms |
| `wall.tec` | Wall quantities ([wall variables](#wall-variables)) — viscous cases only |
| `diagnostic.*` | Per-cell residuals of $\rho$, $\rho u$, $\rho v$, $\rho w$, $\rho E$, of the soot and RANS variables, local time step `dt`, shock-sensor flag `beta` — steady runs only |
| `<probe>.txt` | Time-history data at probe locations called <probe>|
| `field-level<n>.*`, `wall-level<n>.*` | Multigrid runs: solution and wall quantities of coarse level `<n>`, written with every output of that level and when the run moves on to the next finer level |
| `field-prolongated.*`, `wall-prolongated.*` | Multigrid runs: the solution of the coarse level being computed, prolongated to the finest level, written with every coarse-level output (with `prolongated-diter` > 0 at most once every `prolongated-diter` iterations of the level) and at the end of every coarse level |

The residuals of `diagnostic.*` are those of the last stage of the iteration written (the wall output, written just
before, leaves them alone); with the multigrid cycle (`cycle` of `[MOSE-Multigrid]`), those of the state at the end of
the step, before its coarse-grid correction, which the cycle computes for its forcing term. With a single species the
diagnostic output needs `sol-variables` to name `thermo` (the default) or `transport`; otherwise the run stops at its
first solution output.

## Files written whole

With `atomic-output = true`, the default, every field, wall and diagnostic output is written under a temporary name, `field.part.tec` for `field.tec`, forced to the disk and renamed over the previous file. A reader, a copy taken during the write, a run stopped during it (a time limit, `kill -9`), a full disk or a crash of the machine leave the previous complete file or the new complete one, never a file written in part. `nosync` writes and renames the file without forcing it to the disk first: a crash of the machine before the system has written the data may leave the new name on an empty or short file; it saves the sync, a wait for the disk at each output file, which is large on rotational disks and can be long on a network file system. `false` writes the files in place, as earlier versions of MOSE did: no room for a second copy is needed, and a write that is interrupted leaves a broken file.

A vtk output takes in turn two sets of block files, `vtk/fieldBlock1.vts`, ... and `vtk/fieldBlock1.b.vts`, ...: each output writes the set that `field.vtm` does not list, puts the new `field.vtm` in the place of the old one, and deletes the block files that only the old one listed. A viewer that holds the old `.vtm` open loses its block files: reload it. With `false` the set that `field.vtm` lists is written over.

An output that cannot be written (disk full, quota, permission) leaves the previous file and prints `[WARNING] <file> was not written (status <n>): disk full, quota or permission?`, `<file>` the file the output writes (`OUTPUT/field.tec`, `OUTPUT/wall.vtm`, ...); the run goes on. A run stopped during a write leaves its temporary file, which no reader takes for an output: MOSE deletes the temporary files of its outputs (the names `field*`, `wall*` and `diagnostic*` of `OUTPUT/`, after the phase prefix, with `.part` before their extension) at the start and at the normal end of every run.

### When the disk is full

- **A solution that cannot be written** is a warning and the run goes on: the solution is still in memory, and the next output may find space. The third solution output in a row that is not written stops the run with exit code 1, every MPI rank together. The solution files written at one iteration are one output; the walls and the diagnostic do not count, and the output at the end of a run stops nothing.
- **A row of `residual-history.dat`, a probe file or `torque.dat` that cannot be written** is lost with a warning, and the run goes on. The file keeps whole rows only. MOSE prints how many rows were lost when it writes the next one, and at the end of the run.

With ORION 2.3.0 and gfortran, a text Tecplot or a vtk file cut by a full disk can pass for a whole one: it is then neither a warning nor counted. A run built with ifx stops when the file that takes its standard output is on the full disk.

A program that runs MOSE, such as hydra, gives the value that a run takes when `[MOSE-IO]` does not hold `atomic-output` (`MOSE_atomic_default`, `true` when MOSE runs alone).

## Formats

Controlled by `sol-format` in `[MOSE-IO]`:

| Value | Format |
|-------|--------|
| `tecplot ascii` | Tecplot ASCII (`.tec`) — default |
| `tecplot binary` | Tecplot binary (`.szplt`) — requires TecIO |
| `vtk ascii` | VTK ASCII (`.vts`) |
| `vtk raw` | VTK binary (`.vts`): the data of the field, wall and diagnostic outputs in raw binary, appended to each file |

With the vtk formats each output is a multi-block file, `OUTPUT/field.vtm` for instance, that lists its blocks relative to its own folder: `vtk/fieldBlock1.vts`, ... (or `vtk/fieldBlock1.b.vts`, ..., [the second set](#files-written-whole)). In every format a restart can reproduce the uninterrupted run exactly (see [Restart](../reference/initial-conditions.md#restart)): the binary formats store the bits of every value, the text formats write 17 significant digits. A field solution also holds the counters of a restart: field data in vtk, data set auxiliary data in Tecplot, which a Tecplot ASCII file writes as `DATASETAUXDATA` records after its zones; a script that reads every number after a zone header must stop at them.

## Variables

By default, MOSE writes primitive variables ($\rho$, $u$, $v$, $w$, $p$, $T$) and, under a RANS model, the density-weighted turbulence variables it advances: `rhoNuTilde` $= \rho\tilde\nu$ (Spalart-Allmaras), `rhoK` and `rhoOmega` ($k$-$\omega$ models), `ru'u'`, `rv'v'`, `rw'w'`, `ru'v'`, `ru'w'`, `rv'w'` and `rhoOmega` (SSG/LRR Reynolds-stress model), the names of the initial condition ([Initial Conditions](../reference/initial-conditions.md#required-variables)). Additional variable groups can be enabled in `[MOSE-IO]` via `sol-variables`:

- `thermo` — specific heat ratio $\gamma$, gas constant $R$
- `transport` — laminar viscosity $\mu_l$ (`mil`), thermal conductivity $k_l$ (`kl`) and, under a RANS model, eddy viscosity $\mu_t$ (`mut`)

### Wall variables

The wall output always starts with `y+`. `wall-variables` adds these groups, in this order whatever the order of the names; the default is `mech thermal`:

| Group | Columns |
|---|---|
| `mech` | Traction of the gas on the wall `tauX`, `tauY`, `tauZ` and wall pressure `pw` |
| `thermal` | Wall temperature `Tw`, heat flux `qw` and, with more than one species, diffusive heat flux `qdiff` |
| `mass` | Mass flux `mdot` of the walls `503`–`506` |
| `species` | Wall mass fractions `Yw(k)`, species surface fluxes `omega(k)` and wall gas enthalpy `hw` |

`qw`, `qdiff` and `mdot` are positive into the gas. The sign and the definition of the stress, of `qw` and of `mdot` are in the [viscous-wall records](../reference/boundary-conditions.md#viscous-walls).

`qdiff` and the group `species` are computed on the walls `504`–`506`, and are zero on the other walls:

- `qdiff` is the diffusive heat flux into the gas, $\sum_s J_s\,h_s(T_w)$, with $J_s = \omega_s - \dot m\,Y_{w,s}$ the diffusive mass flux of species $s$ into the gas.
- `omega(k)` is along the face normal of the solver, toward growing index: on a high face it is minus the flux into the gas.
- `hw` is the enthalpy of the wall gas at the wall temperature, $\sum_s Y_{w,s}\,h_s(T_w)$.

A mass-transfer coefficient follows as `qdiff` $/\,(h_e(T_w) - $ `hw`$)$, with $h_e(T_w)$ the enthalpy of the edge composition at $T_w$.

## Probes

Point-measurement time histories are configured with probe sections:

```ini
[MOSE-Probes]
probe1 = exit

[exit]
variables = p T u
dtime = 1e-4
```

Each probe writes a text file named after the probe — here `OUTPUT/exit.txt` — with columns for time (or the iteration, with `diter`) and the requested variables.

A probe records one cell: the cell that `index-position` gives (block, i, j, k), or, when `index-position` is left out, the cell whose centre, the mean of its eight nodes, is the nearest to `position`.

Accepted variables: `rho(n)` (density of species `n`), `u`, `v`, `w`, `p`, `T`, `M` (Mach number) and, with a RANS model, `mi_tilde`, the first turbulence variable, which the solution files name `rhoNuTilde` (Spalart–Allmaras), `rhoK` (two-equation models) or `ru'u'` (Reynolds-stress model). An unknown name stops the run at set-up.

A new run replaces the probe files; a restart appends to them, and creates any that are missing (for example a probe added before the restart). Time-based rows fall on the multiples of `dtime`, from the first. A restart that goes on in time writes its next time-based row at the first multiple of `dtime` its time has not reached; a restart that goes on from the counters of a solution, in any format, first drops the rows written after that solution (see [Restart](../reference/initial-conditions.md#restart)).

---

All the probe keys are fixed for the run, as is the number of probes; more `probe<n>` keys in a later read is an error of the reading.
