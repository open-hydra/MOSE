# Chemistry

`chemistry` in `[MOSE-Physics]` selects how the species react:

| Value | Meaning | Files needed in `INPUT/` |
|---|---|---|
| `frozen` (default) | Composition changes by transport only. | none |
| `finite-rate` | Reaction rates integrated in each cell. | `chemistry-info.txt` (the name of the mechanism, its reactions and their types) and its rate tables `chemistry-*.dat` |
| `equilibrium` | Local chemical equilibrium. | `composition.txt` (the elements of the species) |

Without `chemistry-info.txt` (finite-rate) or `composition.txt` (equilibrium), MOSE stops at the start with a message that names the file. The formats are in [Running MOSE](../case-directory.md); the models are in [Kinetics](../../theory/physics/chemistry/finite-rate.md) and [Equilibrium](../../theory/physics/chemistry/equilibrium.md).

The integrator and its tolerances are set in `[MOSE-Chemistry]`. All are fixed for the run.

| Key | Default | Meaning |
|---|---|---|
| `ode-solver` | `H-radau5` | ODE solver for chemistry |
| `ode-max-steps` | 100000 | Maximum ODE integration steps |
| `ode-analytical-jacobian` | `.false.` | Use the mechanism's analytical Jacobian instead of finite differences |
| `ode-relative-tol-species`, `ode-relative-tol-temperature` | 1e-5 | ODE relative tolerances |
| `ode-absolute-tol-species`, `ode-absolute-tol-temperature` | 1e-5 | ODE absolute tolerances |
| `exclude-blocks` | `none` | Blocks that take no chemistry (below) |

- The default `H-radau5` is the Radau IIA method of order 5. `H-dopri5` is explicit, for non-stiff mechanisms only. `cvode` needs OSLO built with SUNDIALS.
- `ode-max-steps` bounds the integrators of Hairer and of FATODE; `cvode` and `dodesol` do not take it.
- The full list of solvers is in the [registry](../reference/registry.md#mose-chemistry).

## Blocks without chemistry: `exclude-blocks`

- `exclude-blocks` lists the blocks that take no chemistry. With `chemistry = finite-rate` or `equilibrium` the chemistry step skips them, on every grid level of a multigrid sequence, so their composition changes by transport only. The set-up summary lists them as inactive blocks.
- The value is `none` (the default) or the numbers of the blocks separated by blanks, for example `exclude-blocks = 2 5`. Blocks are numbered from 1, in the order of the mesh.
- A word that is not a block number, or a number beyond the blocks of the mesh, stops the run at set-up.
