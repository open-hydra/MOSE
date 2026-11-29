# Chemistry

Chemistry enters the species equations as the source term $\dot\omega_s$ of the [governing equations](../governing-equations/index.md#3-source-terms). MOSE has three treatments, chosen with `chemistry` in `[MOSE-Physics]`:

| Treatment | What it computes | Page |
|---|---|---|
| Frozen (default) | No source: the composition changes by transport only | |
| Finite-rate | Reaction rates, integrated in each cell | [Finite-Rate Kinetics](finite-rate.md) |
| Equilibrium | The composition of maximum entropy at constant internal energy and volume | [Chemical Equilibrium](equilibrium.md) |

## Pages

| Page | What it covers |
|---|---|
| [Finite-Rate Kinetics](finite-rate.md) | Rate of progress and the Arrhenius law |
| [Pressure-Dependent Reactions](pressure-dependent.md) | Three-body reactions, Lindemann falloff, Troe formulation |
| [Integration of the Kinetics](ode-integration.md) | The stiff ODE of the source term |
| [Chemical Equilibrium](equilibrium.md) | The NASA CEA algorithm |
| [Strang Operator Splitting](../../numerics/time/splitting.md) | How the source is coupled to the transport step (Numerics) |

The kinetics and the equilibrium solver come from the [FLINT](https://github.com/MarcoGrossi92/FLINT) library. The input keys and files are in [Configure: Chemistry](../../../user-guide/configure/chemistry.md).
