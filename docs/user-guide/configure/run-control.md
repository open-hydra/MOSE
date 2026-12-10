# Run control

How a run starts and when it stops. These keys are in `[MOSE-Parameters]`.

| Key | Default | Meaning | During the run |
|---|---|---|---|
| `newrun` | `true` | `true`: start from `INPUT/ic.*`. `false`: restart from a solution in `OUTPUT/`. | start only |
| `iter-threshold` | 1000000000 | Stop at this iteration. With multigrid (`levels` above 1), [`level<n>-iter`](../advanced/multigrid.md) replaces it. | taken |
| `time-threshold` | 1e30 | Stop at this physical time (time-accurate). | taken |
| `res-threshold` | 1e-10 | Stop when the density residual falls below this fraction of its first-iteration value (steady only). | taken |

A run stops when it reaches `iter-threshold` or, for a time-accurate run, `time-threshold`. A steady run can also stop when the density residual falls below `res-threshold` times the density residual of its first iteration. Residual convergence is not a stopping criterion for time-accurate runs.

To continue a saved run, see [Restart a simulation](../restart.md). `newrun` is read at startup only.
