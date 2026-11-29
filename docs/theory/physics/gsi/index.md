# Gas–Surface Interaction

Gas–surface interaction (GSI) describes the coupling between the gas phase and a thermally active or chemically reactive surface. A GSI boundary differs from an inert impermeable wall because the surface can exchange **energy and chemical species** with the gas and can, in some physical regimes, also exchange net mass.

Two broad physical classes are possible:

* **Consumptive surfaces**, for which material is removed from the surface and transferred to the gas, as in melting, pyrolysis, or surface oxidation.
* **Catalytic surfaces**, for which heterogeneous reactions modify the gas composition and reaction rates without net consumption of the surface material.

MOSE implements the **consumptive/ablative class** through three surface models:

| Model | Surface physics | Wall temperature | Surface mass flux |
|-------------------|---------------------------------------------------------|-----------------------------------------|--------------------------------------|
| Melting | phase change and heating of the solid | prescribed at the melting temperature | obtained from the energy balance |
| Pyrolysis | thermally activated decomposition of a solid | solved from the coupled surface balance | temperature-dependent kinetic law |
| Surface reactions | heterogeneous reaction of a carbon surface with the gas | solved from the coupled surface balance | obtained from the reaction mechanism |

These models couple surface thermodynamics and chemistry to the gas-phase conservation equations through the wall mass, species, momentum, and energy fluxes.

## Propulsive context

The GSI models in MOSE were selected for **chemical rocket propulsion**, where the chamber or nozzle wall is not an inert boundary but an active participant in the flow. Three distinct propulsion problems are covered.

### Hybrid rocket fuel grains

In a hybrid rocket motor a solid fuel grain is burned with a liquid or gaseous oxidizer injected into the port. There is no premixed propellant: the fuel enters the flow **only** through gasification of the grain surface, and the fuel mass flow rate is therefore an *output* of the boundary condition rather than an input.

Classically this is closed with the Marxman correlation

$$
\dot r = a\,G^{\,n}
$$

where $G$ is the port mass flux. This is an empirical fit whose coefficients must be measured for every fuel, oxidizer and geometry. The GSI models replace it with the underlying physics: the surface energy balance sets the wall temperature, a material-specific kinetic law sets the gasification rate, and the injected mass feeds back on the near-wall transport. The regression rate is then *predicted* rather than prescribed.

Three grain materials are implemented, spanning the two families used in practice:

* **HTPB** — hydroxyl-terminated polybutadiene, the reference hybrid fuel and the standard binder of composite solid propellants. Represented by the two-branch pyrolysis law.
* **HDPE** and **PP** — high-density polyethylene and polypropylene: inexpensive, well-characterised thermoplastics widely used in laboratory-scale and additively manufactured grains. Represented by thermal-wave pyrolysis laws.
* **Liquefying fuels** (paraffin waxes) — represented by the melting model, which supplies the phase-change mass flux (see the caveat on entrainment in [Surface Models](models.md#melting)).

### Solid rocket propellant

For a solid rocket motor the propellant burning surface itself is not directly modelled due to the complex burning phenomena occurring in a very thin space. Instead, a boundary condition is used to impose mass and energy fluxes. MOSE implements the standard APN law, the mathematical shorthand for Saint Robert’s Law (also called Vieille’s Law), which dictates the linear burning rate of a solid propellant as a function of combustion chamber pressure:

$$
\dot{r} = a\,p^n
$$

where $\dot{r}$ is the linear burning rate (typically in mm/s or in/s), representing how fast the propellant surface regresses perpendicularly to itself; $a$ is the burn rate coefficient (or constant); p is the gas pressure; n is the pressure exponent (or burning index).

### Carbon oxidation

In the rocket propulsion scenario, the carbon oxidation is particularly relevant for the **nozzle throat erosion**: the graphite or carbon–carbon throat insert is attacked chemically by the oxidizing species of the combustion products of hybrid and solid propellants ($\mathrm{H_2O}$, $\mathrm{CO_2}$, $\mathrm{OH}$, $\mathrm{O}$, $\mathrm{O_2}$). Erosion enlarges the throat, lowering chamber pressure and delivered specific impulse over the burn. This is the target of the surface-reaction model.

The same model applies to carbon–carbon and graphite surfaces in any high-enthalpy oxidizing environment like atmospheric re-entry.

## Physical picture

The defining feature of a GSI boundary is that the surface response depends on the gas state, while the resulting surface fluxes modify the gas.

$$
\boxed{
\text{gas state}
\;\longrightarrow\;
\text{surface heat / chemical loading / gas pressure}
\;\longrightarrow\;
\text{surface response}
\;\longrightarrow\;
\text{gas-side fluxes}
}
$$

* For the melting, pyrolysis, and surface reactions models, the surface depends on the heat from conduction and radiation. These models are thus thermally coupled GSI. 

* A much simpler relation holds for solid propellants where the material is dependent on the gas pressure.

The central relation for all thermally coupled GSI models is the surface energy balance

$$
\boxed{
q_{\mathrm{cond}}+q_{\mathrm{rad}}
=
q_{\mathrm{surf}}
}
$$

where $q_{\mathrm{cond}}$ is the heat transferred from the gas to the surface, $q_{\mathrm{rad}}$ is externally supplied radiative heating, and $q_{\mathrm{surf}}$ is the energy associated with the surface process.

For melting, $q_{\mathrm{surf}}$ is the energy required to heat and melt the material.

For pyrolysis, it includes sensible heating and the heat of decomposition,

$$
q_{\mathrm{surf}}
=
\dot m
\left[
\Delta h_p+c_s(T_w-T_i)
\right].
$$

For heterogeneous surface reactions, the surface energy exchange follows from the enthalpy carried by the reacting species,

$$
q_{\mathrm{surf}}
=
\sum_s \omega_s h_s(T_w),
$$

as represented by the implemented surface-reaction model.

The wall temperature is therefore either imposed by the physical model or determined as part of the coupled gas–surface problem. In the latter case the balance is a single nonlinear equation in $T_w$ — $q_{\mathrm{cond}}$ falls with increasing $T_w$ while $q_{\mathrm{surf}}$ rises steeply through the Arrhenius factor — and MOSE solves it with a secant iteration at every boundary face and every time step.

## Pages

| Page | What it covers |
|---|---|
| [Surface Models](models.md) | The three thermally coupled models, and what the implementation does and does not include |
| [Coupling to the Gas Phase](coupling.md) | The fluxes that the surface gives to the gas |
| [Pyrolysis](pyrolysis.md) | Energy and mass balance of HTPB, HDPE and PP *(deep dive)* |
| [Solid Propellant](solid-propellant.md) | Burn-rate law and flame temperature *(deep dive)* |
| [Surface Reactions](surface-reactions.md) | Carbon oxidation: rate laws and the two-site mechanism *(deep dive)* |
| [Pyrolysing Ablator](ablator.md) | The model of boundary 506 *(deep dive)* |
| [Scope, Limits and Verification](scope.md) | What is not modelled, and which tests check the models |

## References

[1] Marxman, G. A., and Gilbert, M., "Turbulent Boundary Layer Combustion in the Hybrid Rocket," *9th Symposium (International) on Combustion*, 1963.

[2] Karabeyoglu, M. A., Altman, D., and Cantwell, B. J., "Combustion of Liquefying Hybrid Propellants: Part 1, General Theory," *Journal of Propulsion and Power*, Vol. 18, No. 3, 2002.

[4] Nagle, J., and Strickland-Constable, R. F., "Oxidation of Carbon between 1000–2000 °C," *Proceedings of the Fifth Carbon Conference*, Vol. 1, 1962.

[6] Sutton, G. P., and Biblarz, O., *Rocket Propulsion Elements*, 9th ed., Wiley, 2016.
