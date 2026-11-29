# Coupling to the Gas Phase

The surface models modify the gas through the boundary fluxes.

When there is net material release,

$$
\mathbf u_b
=
\frac{\dot m}{\rho_w}\mathbf n
$$

defines the corresponding blowing velocity.

The released material contributes to the gas species, mass, momentum, and enthalpy.

The resulting transpiration also modifies the near-wall momentum and heat transfer, so the interaction is two-way coupled:

$$
\boxed{
\text{surface chemistry}
\leftrightarrow
\text{boundary-layer transport}
}
$$

For turbulent calculations, the blowing associated with the reactive surface is correspondingly coupled to the wall treatment.

Because the wall injects mass, an ablating face is **not** closed with the reflective (symmetry) flux used for an impermeable wall: the complete boundary flux is assembled from the wall state, carrying the true wall pressure, the viscous stress and the enthalpy of the injected gas. Substituting a mirror-state flux leaves an error in the wall-adjacent cell that does not vanish under mesh refinement, identifying it as a flux inconsistency rather than discretization error; the [verification case](../../../vv/2D-ablating-wall.md#results) checks the injected mass flux through the wall-adjacent cell for exactly this reason.

## Inert surfaces

Nothing guarantees that a GSI boundary is ablating: if the surface is a net *loser* of heat, the melting balance returns a non-positive mass flux, and the wall would otherwise be made to swallow gas. Every GSI face is therefore tested before its flux is applied, and a non-ablating face falls back to an impermeable wall — reflective in the inviscid flux, isothermal at the surface temperature in the viscous flux.

!!! note "Pyrolysis never switches off exactly"
    An Arrhenius law returns a strictly positive rate at any finite temperature, so a pyrolysing surface always blows *something*. The guard protects against non-physical or non-converged states rather than against a cold wall; at low temperature the mass flux simply becomes negligible.

## Surface recession

The mass, species and energy leaving the solid are supplied to the gas, but **the surface itself does not move**: the mesh is fixed and the grain port does not open up over the burn. Regression rate is a reported output, not a geometric evolution. Motor-scale simulations over a significant fraction of the burn therefore require the geometry to be updated externally.
