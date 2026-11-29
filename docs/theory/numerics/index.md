# Numerics

How the equations of [Physics](../physics/index.md) are discretised and advanced: a cell-centred finite-volume method on structured multi-block grids, with an explicit time march.

## From the equations to the solution

| Stage | What happens | Section |
|---|---|---|
| 1. Reconstruct | Each face gets a left and a right state from the cell values, MUSCL-limited, with a shock sensor that lowers the order near discontinuities | [Spatial Discretization](spatial/index.md) |
| 2. Flux | The convective flux of the face is the solution of a Riemann problem between the two states | [Riemann Solvers](riemann/index.md) |
| 3. Boundaries | Boundary faces take their state from the boundary type and the ghost cells | [Boundaries](boundaries/index.md) |
| 4. Advance | The residual of each cell advances the state in time | [Time Integration](time/index.md) |

The viscous fluxes use the face gradients of [Spatial Discretization](spatial/gradients.md); the chemistry and turbulence sources are advanced with the same stages.

## Sections

| Section | What it holds |
|---|---|
| [Spatial Discretization](spatial/index.md) | Finite volumes, MUSCL reconstruction, flux limiters, shock detection, mesh geometry, face gradients, the axisymmetric wedge |
| [Riemann Solvers](riemann/index.md) | Fourteen solvers in five families, how to choose one, the low-Mach cutoff |
| [Boundaries](boundaries/index.md) | Inlet, outlet and nozzle states; ghost cells at walls |
| [Time Integration](time/index.md) | Runge–Kutta, the time step, operator splitting, preconditioning, residual smoothing, multigrid, multirate |

To switch these methods on, see [Configure: Numerics](../../user-guide/configure/numerics.md) and [Advanced Setup](../../user-guide/advanced/index.md).
