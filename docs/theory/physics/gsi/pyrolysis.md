# Pyrolysis

The pyrolysis model represents thermal decomposition of a solid fuel: the polymer chain is broken by heat into gaseous fragments, which leave the surface and burn in the boundary layer.

The mass flux is a function of wall temperature,

$$
\dot m=\dot m(T_w),
$$

and the surface energy balance is

$$
q_{\mathrm{cond}}+q_{\mathrm{rad}}
=
\dot m(T_w)
\left[
\Delta h_p+c_s(T_w-T_i)
\right].
$$

The wall temperature is therefore an unknown of the coupled problem. The bracket is the total energy cost of producing a unit mass of pyrolysis gas: the heat of decomposition $\Delta h_p$ plus the sensible heat needed to bring the solid from its bulk temperature $T_i$ to the reacting surface temperature $T_w$.

All three models share the same interface — given $T_w$ they return $\dot m$, the species source terms $\omega_s = \dot m Y_s$, and $q_{\mathrm{surf}}$ — and differ only in the kinetic law. The product composition $Y_s$ is **prescribed per boundary**, not derived from a decomposition mechanism: the user supplies the mass fractions of the pyrolysis gas, which then reacts in the gas phase through the ordinary finite-rate [kinetics](../chemistry/finite-rate.md).

## Fuels loaded with a condensed phase

A fuel loaded with a condensed phase (a metal powder in the binder) exposes the binder over a share of its surface equal to the binder volume fraction $\phi_b$. The binder alone pyrolyses, at the regression rate of its law, so the gas mass flux, the species sources and the heat absorbed are those of the law times $\phi_b$:

$$
\dot m = \phi_b\,\dot m_{\mathrm{law}}(T_w),
\qquad
q_{\mathrm{surf}} = \phi_b\,\dot m_{\mathrm{law}}(T_w)\left[\Delta h_p+c_s(T_w-T_i)\right].
$$

$\phi_b$ is the optional last value of the `504` record (`binder_vf`, 1 when absent: an unloaded fuel). The condensed phase leaves with the receding surface and is not part of the gas flux; the heat that brings it to $T_w$ is **not** in the balance. For a coupler that injects the condensed phase (hydra-MI2) the wall keeps, at every flux evaluation, the gas mass flux it blows and its blowing velocity $\dot m/\rho_w$ along the normal; both are zero while the surface is inert.

## HTPB

HTPB is the workhorse hybrid fuel and the binder of AP/Al composite solid propellants. Its decomposition proceeds by two distinct chemical routes — depolymerisation of the butadiene backbone at lower temperature, and scission of the resulting fragments above it — so the regression rate is fitted by a **two-branch Arrhenius law** in the surface regression velocity $\dot r$, converted to a mass flux through the solid density:

$$
\dot m = \rho_f\,\dot r,
\qquad
\dot r =
\begin{cases}
A_1
\exp\!\left(-\dfrac{E_1}{\mathcal RT_w}\right),
& T_w\leq T_s,\\[2ex]
A_2
\exp\!\left(-\dfrac{E_2}{\mathcal RT_w}\right),
& T_w>T_s.
\end{cases}
$$

| Symbol | Value | Units | Description |
|---|---|---|---|
| $\rho_f$ | 960 | kg/m³ | solid density |
| $c_s$ | 1632 | J/(kg·K) | solid specific heat |
| $\Delta h_p$ | 1.1 × 10⁶ | J/kg | heat of pyrolysis |
| $T_i$ | 298.15 | K | bulk solid temperature |
| $A_1$ | 3.965 | m/s | pre-exponential, low-temperature branch |
| $E_1$ | 55.8564 × 10⁶ | J/kmol | activation energy, low-temperature branch ($E_1/\mathcal R$ = 6718 K) |
| $A_2$ | 11.04 × 10⁻³ | m/s | pre-exponential, high-temperature branch |
| $E_2$ | 20.54344 × 10⁶ | J/kmol | activation energy, high-temperature branch ($E_2/\mathcal R$ = 2471 K) |
| $T_s$ | 722 | K | switch temperature between branches |

The two branches are matched at $T_s$: evaluated there they agree to within 0.2 %, so $\dot r(T_w)$ is continuous to the precision of the fit and the secant iteration does not see a jump when it crosses the switch. The high-temperature branch is much less sensitive to $T_w$ ($E_2 \approx E_1/2.7$), which is the physical statement that above $T_s$ the rate is limited by heat supply rather than by chemistry.

## HDPE

HDPE is described by a single Arrhenius-type law returning the mass flux directly, without an explicit solid density:

$$
\dot m
=
A\exp\!\left(
-\frac{E}{2\mathcal RT_w}
\right).
$$

| Symbol | Value | Units | Description |
|---|---|---|---|
| $c_s$ | 1255.2 | J/(kg·K) | solid specific heat |
| $\Delta h_p$ | 2.72 × 10⁶ | J/kg | heat of pyrolysis |
| $T_i$ | 298.15 | K | bulk solid temperature |
| $A$ | 4.5888 × 10⁶ | kg/(m²·s) | pre-exponential factor |
| $E$ | 251.03973 × 10⁶ | J/kmol | activation energy ($E/2\mathcal R$ = 15096 K) |

!!! note "The factor of two in the exponent"
    The $2\mathcal R T_w$ in the denominator is not a typographical quirk: it is the signature of a **thermal-wave** (in-depth) pyrolysis analysis, in which the regression rate comes out as the square root of the volumetric reaction rate, $\dot r \propto \sqrt{A'\exp(-E/\mathcal R T_w)}$, halving the effective activation energy. The HDPE law is that result with the remaining thermal factors absorbed into $A$; the PP law below keeps them explicit.

## PP

Polypropylene uses the same thermal-wave physics written out in full. The pyrolysis front is treated as a reaction zone embedded in the conduction wave that precedes it, and the regression rate follows from balancing the two:

$$
\dot m = \rho_f
\sqrt{
\frac{A\,e^{-\Xi}}{\Xi}\,
\frac{\alpha}{\Theta}
},
\qquad
\Xi=\frac{E}{\mathcal RT_w},
\qquad
\alpha = \frac{k_s}{\rho_f c_s}.
$$

The factor $\Theta$ is the dimensionless thickness of the reacting layer, defined by the depth over which the reaction rate falls by two decades:

$$
\Theta=
\sqrt{
\ln(100)\left(1-\frac{T_i}{T_w}+\beta\right)-\beta
},
\qquad
\beta = \frac{\Delta h_p}{c_s T_w}.
$$

| Symbol | Value | Units | Description |
|---|---|---|---|
| $\rho_f$ | 910 | kg/m³ | solid density |
| $c_s$ | 1700 | J/(kg·K) | solid specific heat |
| $k_s$ | 0.2 | W/(m·K) | solid thermal conductivity ($\alpha$ = 1.29 × 10⁻⁷ m²/s) |
| $\Delta h_p$ | 2.4823 × 10⁶ | J/kg | heat of pyrolysis |
| $T_i$ | 298.15 | K | bulk solid temperature |
| $A$ | 2.12 × 10¹⁵ | 1/s | pre-exponential factor |
| $E$ | 2.12 × 10⁸ | J/kmol | activation energy ($E/\mathcal R$ = 25498 K) |

$\Theta$ is a weak, slowly varying function of $T_w$, so the temperature dependence is dominated as usual by $e^{-\Xi/2}$ — consistent with the HDPE form.
