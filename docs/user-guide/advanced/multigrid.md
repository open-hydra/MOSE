# Multigrid and FAS cycles

MOSE can use multiple nested grids to obtain an initial solution on the finest grid more efficiently. It supports **grid sequencing** and, for steady runs without chemistry, a **Full Approximation Scheme (FAS) cycle**. Both are configured in `[MOSE-Multigrid]`.

| I want… | Set | Section below |
|---|---|---|
| Start on coarse grids and refine | `levels`, `level<n>-iter` | [Grid sequencing](#grid-sequencing) |
| Also use coarse grids while solving each level | `cycle = v` or `w` | [FAS cycle](#fas-cycle) |

## Grid sequencing

Set `levels` in `[MOSE-Multigrid]` to the number of grid levels. MOSE starts on the coarsest level and proceeds to the finest.

```ini
[MOSE-Multigrid]
levels = 3
level3-iter = 2000
level2-iter = 2000
level1-iter = 100000
```

### `levels`

- `levels` is the number of grid levels. The default is 1 (a single grid, no sequence). It is not listed in the [registry](../reference/registry.md).
- MOSE reads it at set-up as an integer. A value that is not an integer, or no value, stops the run. A value below 1 counts as 1.
- With `levels = n`, the number of cells of every block must be a multiple of 2^(n−1) in `i`, and in `j` and `k` unless it is 1. Otherwise the run stops at set-up. Each coarser level halves the cell count in every direction that has more than one cell.
- It is fixed for the run: another `levels` in a later read is an error of the reading ([validation](../configure/input-validation.md)).

### `level<n>-iter`

`level1-iter`, `level2-iter`, … give the iterations of each level. They are read again with `input.ini` during the run: lowering one below the iterations already done ends that level at the iteration after that reading. With `levels` above 1 they replace `iter-threshold`, which is not read: `level1-iter` is the limit of the finest grid.

The line written on the screen names the grid level (`MOSE Grid Level n | Iter = ...`) only when the run solves a coarser level of the grid sequence. A run on the finest level only, whose coarser levels serve the multigrid cycle, writes the line of a single grid (`MOSE | Iter = ...`).

### Boundary-condition files

Provide a boundary-condition file for each grid level:

| File | Grid |
|---|---|
| `INPUT/bc.txt` | Level 1, finest grid |
| `INPUT/bc2.txt` | Level 2 |
| `INPUT/bc3.txt` | Level 3 |
| `INPUT/bc4.txt` | Level 4 |

## FAS cycle

`cycle` in `[MOSE-Multigrid]` makes the levels below the one being computed a multigrid cycle (Full Approximation Scheme, [theory](../../theory/numerics/time/multigrid/fas-cycle.md)), for steady runs without chemistry.

- With `cycle = none`, the default, the coarse levels only give the starting solution of the finer ones (grid sequencing).
- With `cycle = v` or `w`, the levels still run from the coarsest to the finest, so level 2 has its cycle on levels 3, 4, … and level 1 on levels 2, 3, …; the coarsest level has none. A V-cycle visits each coarser level once, a W-cycle twice.

```ini
[MOSE-Multigrid]
levels = 3
level3-iter = 2000
level2-iter = 2000
level1-iter = 100000
cycle = w
```

A complete case is `test/2D/viscous/flat-plate-laminar-fas`: the laminar flat plate with the cycle at its defaults, with the boundary files of its coarse levels (`INPUT/bc2.txt`, `INPUT/bc3.txt`).

### Keys

Every key is read again during the run.

| Key | Default | Meaning |
|-----|---------|---------|
| `cycle` | `none` | `none`: grid sequencing only; `v`: each coarser level visited once per cycle; `w`: twice. |
| `cycle-start` | 0 | Iteration of the level being computed from which the cycle acts; before it the level iterates as with `none`. |
| `pre-iter` | 2 | Iterations of each level, the level being computed included, before its visit to the coarser ones. |
| `post-iter` | 0 | Iterations of each level after the correction from the coarser ones. The cycle runs once every `pre-iter + post-iter` iterations, a sum of at least 1. |
| `coarse-iter` | 1 | Iterations of the coarsest level of the cycle. |
| `damp-restriction` | 1.0 | Factor of the restricted residual in the forcing term. |
| `damp-prolongation` | 0.5 | Factor of the prolongated correction. |
| `cycle-turbulence` | `.false.` | `.true.`: the equations of a one- or two-equation RANS model are solved on the coarse levels too; otherwise they keep the restricted values. |
| `cycle-turbulence-start` | 0 | Iterations after `cycle-start` from which `cycle-turbulence` acts: with both at 2000 the RANS equations enter the cycle at iteration 4000. |

### When the run stops

The cycle stops the run at set-up with:

- `time-accurate = true`;
- a `chemistry` model other than `frozen`;
- `levels = 1`;
- `pre-iter + post-iter` below 1;
- `cycle-turbulence = .true.` and a Reynolds-stress model (SSG/LRR).

Its arrays are allocated at set-up. `cycle = none` switches it off during the run, but `v` or `w` written during a run started with `none` is an error of the reading (with `ini-error = stop` the run stops, with `warn` the reading is not taken), as is every other value that the set-up refuses.

### Settings

- Start from the defaults. Where they gain little, change one key at a time, and go back to the defaults if the residual stalls above that of the grid sequencing.
- `damp-prolongation = 1` can be faster, but stalls or stops the run more often.
- Keep `coarse-iter = 1`.
- With Spalart–Allmaras try `cycle-turbulence = .true.`; with the k–ω models keep it off.
- In general, use no implicit residual smoothing with the cycle (`irs-beta = 0`).
- On a level that starts far from the solution, start the cycle, or the turbulence in it, later (`cycle-start`, `cycle-turbulence-start`).
- On runs that converge in seconds or a few minutes, and with strong shocks, use `cycle = none`.

How the defaults and these [guidelines](../../vv/fas-cycles.md#guidelines) were chosen is in the V&V ([FAS-cycle verification](../../vv/fas-cycles.md)).

## Under the hydra coupling

With `[HYDRA-Multigrid] levels` above 1, MOSE takes `level<n>-iter` and `prolongated-diter` from `[HYDRA-Multigrid]`,
and its own `cycle`, `pre-iter`, `post-iter`, `coarse-iter` and `cycle-start` are not read. The cycle is then
hydra-MF's (`[HYDRA-Multigrid] cycle = v` or `w`, with those keys): MOSE's coarse levels are smoothed together with
FUSS's, the coupled walls set on every level from both solvers' state, through MOSE's own transfers, forcing terms and
coarse-level settings. Four keys stay MOSE's, in `[MOSE-Multigrid]`: `damp-restriction`, `damp-prolongation`,
`cycle-turbulence` and `cycle-turbulence-start` (counted from hydra's `cycle-start`). MOSE's set-up stops, as for
its own cycle ([When the run stops](#when-the-run-stops)), with a `chemistry` model other than `frozen` and with
`cycle-turbulence = .true.` and a Reynolds-stress model; hydra stops time-accurate runs and `levels = 1`. See
[hydra's input guide](https://open-hydra.github.io/hydra/user/input/#hydra-multigrid).

With `[HYDRA-Multigrid] levels = 1` (or no section), MOSE reads its own `[MOSE-Multigrid]`, and its own cycle sees the
coupled walls on the finest level only: on the coarse levels they are adiabatic.

## Restart and multigrid

A normal completed run writes its final restart solution on the finest grid. A restart from that solution continues on the finest level; it does not repeat the coarse-grid sequence. Intermediate files such as `field-level<N>` or `field-prolongated` are diagnostic/output products, not the usual restart checkpoint. See [Restart a simulation](../restart.md) and [Restarts in detail](../restart-details.md#limits).
