# Finite-Rate Kinetics

## Overview

MOSE computes species mass source terms for chemically reacting flows using finite-rate kinetics, accounting for elementary, three-body, and pressure-dependent reactions. The kinetics framework is provided by the [FLINT](https://github.com/MarcoGrossi92/FLINT) library and supports both general (runtime-loaded) and mechanism-specific (hard-coded) evaluation routines.

## Mathematical Formulation

The rate of change of molar concentration $c_i$ for species $i$ is governed by contributions from all $N_r$ reactions:

$$
\frac{dc_i}{dt} = \sum_{r=1}^{N_r} \nu_{i,r} \, R_r
$$

where:

- $c_i$ = molar concentration of species $i$ (mol/m³)
- $\nu_{i,r} = \nu'_{i,r} - \nu''_{i,r}$ = net stoichiometric coefficient of species $i$ in reaction $r$
- $\nu''_{i,r}$ = stoichiometric coefficient of species $i$ as a reactant
- $\nu'_{i,r}$ = stoichiometric coefficient of species $i$ as a product
- $R_r$ = rate of progress for reaction $r$ (mol/(m³·s))

For a general elementary reaction:

$$
\sum_{i=1}^{N_s} \nu''_{i,r} \, X_i \rightleftharpoons \sum_{i=1}^{N_s} \nu'_{i,r} \, X_i
$$

The mass production rate $\dot{\omega}_i$ (kg/(m³·s)) used in the species conservation equations is related to the molar rate by:

$$
\dot{\omega}_i = M_i \frac{dc_i}{dt}
$$

where $M_i$ is the molecular weight of species $i$.

## Reaction Rate (Arrhenius)

The rate of progress for reaction $r$ follows the modified Arrhenius form [1,2]:

$$
R_r = k_{f,r}(T) \prod_{j=1}^{N_s} c_j^{\nu''_{j,r}} - k_{b,r}(T) \prod_{j=1}^{N_s} c_j^{\nu'_{j,r}}
$$

where the forward rate coefficient is:

$$
k_{f,r}(T) = A_r \, T^{b_r} \exp\!\left(-\frac{E_{a,r}}{R_u T}\right)
$$

**Parameters:**

| Symbol | Description |
|--------|-------------|
| $A_r$ | Pre-exponential factor (units depend on reaction order) |
| $b_r$ | Temperature exponent (dimensionless) |
| $E_{a,r}$ | Activation energy (J/mol) |
| $R_u$ | Universal gas constant, 8.314 J/(mol·K) |

The backward rate coefficient is computed from thermodynamic equilibrium:

$$
k_{b,r}(T) = \frac{k_{f,r}(T)}{K_{c,r}(T)}
$$

where $K_{c,r}(T)$ is the equilibrium constant in concentration units [3].

## References

[1] Arrhenius, S. "Über die Reaktionsgeschwindigkeit bei der Inversion von Rohrzucker durch Säuren." *Zeitschrift für Physikalische Chemie*, vol. 4, 1889, pp. 226–248.

[2] Kee, R. J., Coltrin, M. E., and Glarborg, P. *Chemically Reacting Flow: Theory and Practice*, 2nd edition. John Wiley & Sons, 2003.

[3] Smith, G. P., et al. "GRI-Mech 3.0." http://www.me.berkeley.edu/gri_mech/
