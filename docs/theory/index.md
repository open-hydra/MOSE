# Theoretical Guide

What MOSE solves, and how. The guide has two branches:

<div class="grid cards" markdown>

-   :material-math-integral:{ .lg .middle } __Physics__

    ---

    The model: the governing equations and what closes them. Thermodynamics and transport, chemistry, turbulence, the rotating frame and gas–surface interaction.

    [:octicons-arrow-right-24: Physics](physics/index.md)

-   :material-grid:{ .lg .middle } __Numerics__

    ---

    The method: spatial discretization, Riemann solvers, boundaries, and time integration with its techniques (Runge–Kutta, preconditioning, residual smoothing, multigrid, multirate).

    [:octicons-arrow-right-24: Numerics](numerics/index.md)

</div>

## Start from a question

| I want to know… | Go to |
|---|---|
| Which equations MOSE solves, all of them | [Governing Equations](physics/governing-equations/index.md) |
| How the gas is described: equation of state, viscosity, diffusion | [Thermodynamics and Transport](physics/thermo/index.md) |
| How chemistry enters | [Chemistry](physics/chemistry/index.md) |
| What a turbulence model solves | [Turbulence Modelling](physics/turbulence/index.md) |
| What changes in a rotating frame | [Rotating Frame](physics/rotating-frame.md) |
| How an ablating or burning wall is modelled | [Gas–Surface Interaction](physics/gsi/index.md) |
| How a face value and a face flux are computed | [Spatial Discretization](numerics/spatial/index.md), [Riemann Solvers](numerics/riemann/index.md) |
| What a boundary imposes | [Boundaries](numerics/boundaries/index.md) |
| How the solution is advanced in time | [Time Integration](numerics/time/index.md) |
| Why the time step is limited | [Time-Step Limits](numerics/time/time-step.md) |
| How a cell can advance with its own step | [Multirate Time Stepping](numerics/time/multirate/index.md) |

## The solver in one table

| Stage | Method | Page |
|---|---|---|
| **Governing system** | Multi-species Euler / Navier–Stokes | [Governing Equations](physics/governing-equations/index.md) |
| **Spatial discretization** | Cell-centred finite volumes, MUSCL-limited reconstruction | [Spatial Discretization](numerics/spatial/index.md) |
| **Interface fluxes** | 14 Riemann solvers: AUSM, SLAU, HLL, Roe, Godunov, Lax–Friedrichs | [Riemann Solvers](numerics/riemann/index.md) |
| **Boundaries** | Outlets, inlets at total conditions, choked nozzle, ghost cells | [Boundaries](numerics/boundaries/index.md) |
| **Time marching** | SSP Runge–Kutta, with preconditioning, residual smoothing, multigrid, multirate | [Time Integration](numerics/time/index.md) |
| **Turbulence closure** | SA, SST, Wilcox 2006 k–ω, SSG/LRR-ω | [Turbulence Modelling](physics/turbulence/index.md) |
| **Thermochemistry** | Ideal-gas mixture, tabulated species data | [Thermodynamics](physics/thermo/index.md) |
| **Chemistry** | Finite-rate (Arrhenius, Troe) or equilibrium (CEA) | [Chemistry](physics/chemistry/index.md) |
| **Ablating walls** | Melting, pyrolysis, surface reactions, solid propellant | [Gas–Surface Interaction](physics/gsi/index.md) |

## How the pages are organised

Every topic has an **overview** page, then **detail** pages, one per technique or model. A page states the idea, the main equations and the values the solver uses. Pages that hold a long derivation, a proof or a body of evidence are marked *deep dive* in the table of their section: read the overview first, and go to a deep dive when you want to check or extend the argument.

For the input keys that switch these models on, see the [User Guide](../user-guide/index.md). For the tests that check them, see [Verification & Validation](../vv/index.md).
