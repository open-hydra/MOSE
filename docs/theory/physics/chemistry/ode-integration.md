# Integration of the Kinetics

The species production rates form a stiff system of ordinary differential equations that must be integrated at each grid cell during operator-split time advancement. MOSE uses the stiff ODE solvers provided by the [OSLO](https://github.com/MarcoGrossi92/OSLO) library:

OSLO offers twenty integrators; the default is the Radau IIA method of order 5 of Hairer and Wanner. The explicit
Dormand–Prince method suits non-stiff mechanisms only.

Each cell integrates its chemistry step from its own state. An integration that fails (too many steps, or tolerances
the integrator refuses) does not reach the end of the step: the cell keeps its state and the run stops before any flux
reads it ([Running MOSE](../../../user-guide/log-messages.md)).
