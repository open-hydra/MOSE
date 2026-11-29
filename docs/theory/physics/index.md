# Physics

The model that MOSE solves: the conservation laws, and what closes them.

## What each topic adds

| Topic | What it adds to the conservation laws |
|---|---|
| [Governing Equations](governing-equations/index.md) | The laws themselves: species, momentum and energy, with their fluxes |
| [Thermodynamics and Transport](thermo/index.md) | The closure of the gas: equation of state, enthalpy, viscosity, conductivity, diffusion |
| [Chemistry](chemistry/index.md) | The species source terms, from finite-rate kinetics or from equilibrium |
| [Turbulence Modelling](turbulence/index.md) | The closure of the Reynolds-averaged equations: eddy viscosity or Reynolds stresses, with their own transport equations |
| [Rotating Frame](rotating-frame.md) | The Coriolis and centrifugal sources of a frame that turns |
| [Gas–Surface Interaction](gsi/index.md) | The boundary: mass, species and energy exchanged with a melting, pyrolysing or burning wall |

## Reading order

1. [The Full System](governing-equations/index.md) lists every equation in one page and points to the rest.
2. [Thermodynamics and Transport](thermo/index.md) closes the gas.
3. Then the topic that your case needs: [chemistry](chemistry/index.md), [turbulence](turbulence/index.md), a [rotating frame](rotating-frame.md) or a [reacting wall](gsi/index.md). They are independent of each other.

How these equations are discretised and advanced is in [Numerics](../numerics/index.md).
