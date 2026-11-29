# Time Integration

MOSE advances the semi-discrete equations with an explicit strong-stability-preserving (SSP) Runge–Kutta scheme. That scheme is the core. The other techniques either set its step, split off a stiff source, or accelerate it, and each applies to some kinds of run only.

## The core

| Page | What it covers |
|---|---|
| [Explicit Runge–Kutta Schemes](runge-kutta.md) | Forward Euler, SSP RK2 and RK3 in one coefficient form; the state update |
| [Stage Times and Boundary Data](stage-times.md) | The time at which each stage sees time-dependent boundary data |
| [Time-Step Limits](time-step.md) | The local and global step from the CFL and VNN numbers |
| [Derivation of the Limits](time-step-derivation.md) | Where the limits come from, with proofs and evidence *(deep dive)* |

## Techniques

| Technique | Applies to | What it does | Page |
|---|---|---|---|
| Operator splitting | Reacting flows | Integrates the chemistry source separately, keeping second order | [Strang Splitting](splitting.md) |
| Preconditioning | Steady, low-Mach flows | Scales the update and the dissipation with a reference velocity | [Low-Mach Preconditioning](preconditioning.md) |
| Implicit residual smoothing | Steady runs | Raises the CFL limit by smoothing the residual | [Residual Smoothing](residual-smoothing.md) |
| Multigrid | Steady runs without chemistry (the cycle) | Starts on coarse grids, and corrects the fine grid from the coarse ones | [Multigrid](multigrid/index.md) |
| Multirate | Time-accurate runs | Each cell advances with a step near its own limit | [Multirate](multirate/index.md) |

To choose among them for a case, see [Advanced Setup](../../../user-guide/advanced/index.md).
