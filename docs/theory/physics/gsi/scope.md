# Scope, Limits and Verification

* **The solid is thermally thin in the model sense.** There is no in-depth conduction solver: the solid is characterised by a bulk temperature $T_i$ and a specific heat, and the sensible term $c_s(T_w-T_i)$ stands in for the whole thermal history. Transients in which the heat soak into the solid matters are outside the model.
* **No char layer.** Pyrolysis products are released at the surface; a porous char through which gas percolates is not represented. The pyrolysing ablator (506) takes the char and the pyrolysis gas into its surface balances, with steady conduction in the solid, not an in-depth solution.
* **Reynolds-stress turbulence at a reacting wall.** With the SSG/LRR Reynolds-stress model a wall 505 or 506 is not covered: no test runs it, and the blowing-wall treatment of its turbulence wall values was not checked for that model.
* **Radiative input is prescribed.** $q_{\mathrm{rad}}$ is a constant per boundary, not coupled to a radiation solution or to the local gas state.
* **Pyrolysis constants are compiled in**, and the pyrolysis gas composition is prescribed rather than derived from a decomposition mechanism.
* **Grain combustion is a prescribed-rate model.** Flame temperature, burn-rate law and product composition are all inputs; the propellant flame is not resolved, and the burn rate responds only to pressure — erosive burning, the enhancement of the rate by cross-flow over the grain, is not represented.

## Verification

The melting and pyrolysis boundary conditions are verified against a closed-form solution on a blown-column configuration, in both face orientations, together with the inert-surface fallback: see [2D Ablating Wall](../../../vv/2D-ablating-wall.md).

The grain-combustion boundary condition is verified on the same configuration, against Saint-Robert's law and the flame temperature it imposes. The surface reactions (505) and the pyrolysing ablator (506) are verified on the same column by the relations of the wall model at the state the solver reached (the column has no steady state: the reactions consume its oxidisers), together with the identity of 506 without pyrolysis and 505, and by the unit checks `GSIBradley` and `GSIAblator`.

    [Gas–Surface Interaction: Surface Models in Detail](pyrolysis.md): the energy and mass balances of pyrolysis, solid propellant combustion, heterogeneous surface reactions and the pyrolysing ablator.

## References

[5] Bradley, D., Dixon-Lewis, G., El-Din Habik, S., and Mushi, E. M. J., "The Oxidation of Graphite Powder in Flame Reaction Zones," *20th Symposium (International) on Combustion*, 1984.
