# Thermally Coupled Surface Models

The surface models in short: melting, pyrolysis, solid propellant combustion, heterogeneous surface reactions and the pyrolysing ablator, and what the implementation covers. The balances of the last four are in the deep-dive pages of [this section](index.md#pages).

## Melting

The melting model represents a surface held at a prescribed melting temperature,

$$
T_w=T_m.
$$

The available surface energy is used to raise the solid from its initial temperature $T_i$ to the melting point and then supply the latent heat of melting:

$$
\boxed{
\dot m=
\frac{q_{\mathrm{cond}}+q_{\mathrm{rad}}}
{\Delta h_m+c_s(T_m-T_i)}
}
$$

The released material is injected into the gas with a prescribed species composition,

$$
\omega_s=\dot m\,Y_s.
$$

Thus the implemented melting model represents **phase-change-driven ablation**: the wall temperature is prescribed and the recession/mass flux follows from the energy balance.

**Model parameters**: $c_s$, $T_m$, $T_i$, $\Delta h_m$, $q_{\mathrm{rad}}$, $\varepsilon_w$, $Y_{1\ldots N_s}$. All material properties are given per boundary, so the model is not tied to a particular wax — any material characterised by a melting point, a latent heat and a solid specific heat can be used.

!!! warning "Liquefying fuels: melt flux is not the full regression rate"
    Paraffin-based hybrid fuels regress three to four times faster than classical polymers because the low-viscosity melt layer becomes unstable and sheds droplets into the gas stream — the *entrainment* mechanism. The model above supplies only the mass gasified by the surface energy balance; entrainment of liquid is **not** modelled. For a liquefying fuel the predicted regression rate is therefore a lower bound, and the model is best read as the thermal part of the problem.

---

## Pyrolysis

The pyrolysis model represents the thermal decomposition of a solid fuel: heat breaks the polymer chain into gaseous fragments, which
leave the surface and burn in the boundary layer. The mass flux is a function of the wall temperature, which the surface energy
balance fixes. The kinetic laws and the balance are in [Gas–Surface Interaction: Surface Models in Detail](pyrolysis.md).

## Solid propellant combustion

The grain model stands apart from the others: its mass flux does not come from a surface energy balance. A solid propellant carries
its own oxidizer, so the surface is a deflagration front whose rate is set by the flame standing off it. The rate, in the mass-flux form
of Saint-Robert's law, and the flame temperature are supplied as properties of the propellant. The model is in [Gas–Surface Interaction: Surface Models in Detail](solid-propellant.md).

## Heterogeneous surface reactions

The surface-reaction model represents the heterogeneous attack of a carbon surface (graphite or carbon–carbon, as in nozzle throat
inserts) by the oxidizing species of the gas. No material property is prescribed: the mass flux follows from the reaction mechanism
and the local gas composition, and the product composition from stoichiometry. The mechanism is in [Gas–Surface Interaction: Surface Models in Detail](surface-reactions.md).

## Pyrolysing ablator (BC 506)

A charring ablator is modelled at its surface as the carbon wall of the heterogeneous reactions plus the gas of the pyrolysing virgin
material, which percolates through the char and is blown into the boundary layer. The balances are in [Gas–Surface Interaction: Surface Models in Detail](ablator.md).

## Summary

The implemented GSI capability can therefore be summarized as:

| Physical capability                       |            Implemented            |
| ----------------------------------------- | :-------------------------------: |
| Thermally active surface                  |                 ✓                 |
| External radiative heating                |                 ✓                 |
| Solid propellant grain combustion (APN law) |               ✓                 |
| Melting / phase-change ablation           |                 ✓                 |
| Polymer pyrolysis                         |                 ✓                 |
| Temperature-dependent regression laws     |                 ✓                 |
| Heterogeneous carbon reactions            |                 ✓                 |
| Pyrolysing ablator: char reactions and blown pyrolysis gas, steady conduction | ✓ |
| Multi-species gas coupling                |                 ✓                 |
| Surface-generated mass flux               |                 ✓                 |
| Species injection from the surface        |                 ✓                 |
| Blowing / transpiration coupling          |                 ✓                 |
| Turbulence coupling with blowing          |                 ✓                 |
| Inert-surface fallback to impermeable wall |                 ✓                 |
| Liquid-layer entrainment (liquefying fuels) |          Not implemented          |
| In-depth solid conduction / charring      |          Not implemented          |
| Surface recession (moving boundary)       |          Not implemented          |
| Erosive burning (rate coupled to cross-flow) |        Not implemented          |
| Surface re-radiation $\varepsilon\sigma T_w^4$ |   Parsed, not applied         |
| Purely catalytic, non-consumptive surface | **Not documented as implemented** |

## References

[3] Lengellé, G., "Thermal Degradation Kinetics and Surface Pyrolysis of Vinyl Polymers," *AIAA Journal*, Vol. 8, No. 11, 1970.
