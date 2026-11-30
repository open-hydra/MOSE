# Heterogeneous Surface Reactions

The surface-reaction model represents the heterogeneous attack of a **carbon surface** — graphite or carbon–carbon, as used for nozzle throat inserts — by the oxidizing species of the gas. Unlike pyrolysis, no material property is prescribed: the mass flux is an outcome of the reaction mechanism and the local gas composition, and the product composition is fixed by stoichiometry rather than by the user.

## Reaction set

Five surface reactions consume solid carbon:

| Reaction | Oxidizer | Rate |
|---|---|---|
| $\mathrm{C_{(s)}} + \mathrm{H_2O} \rightarrow \mathrm{CO} + \mathrm{H_2}$ | steam | $\dot m_{\mathrm{H_2O}}$ |
| $\mathrm{C_{(s)}} + \mathrm{CO_2} \rightarrow 2\,\mathrm{CO}$ | Boudouard | $\dot m_{\mathrm{CO_2}}$ |
| $\mathrm{C_{(s)}} + \tfrac12\mathrm{O_2} \rightarrow \mathrm{CO}$ | molecular oxygen | $\dot m_{\mathrm{O_2}}$ |
| $\mathrm{C_{(s)}} + \mathrm{OH} \rightarrow \mathrm{CO} + \mathrm{H}$ | hydroxyl | $\dot m_{\mathrm{OH}}$ |
| $\mathrm{C_{(s)}} + \mathrm{O} \rightarrow \mathrm{CO}$ | atomic oxygen | $\dot m_{\mathrm{O}}$ |

This requires the gas mixture to contain $\mathrm{H}$, $\mathrm{OH}$, $\mathrm{CO}$, $\mathrm{CO_2}$, $\mathrm{H_2}$, $\mathrm{H_2O}$, $\mathrm{O_2}$ and $\mathrm{O}$ — the species set of a hydrocarbon or hydrogen combustion product. A run with a wall `505` or `506` whose gas lacks one of them stops at set-up with a message that names the missing species; without $\mathrm{O_2}$ in the gas ($p_{\mathrm{O_2}} = 0$) the oxygen rate is 0 ($\chi = 0$). The steam and Boudouard routes usually dominate in a solid-motor throat, since $\mathrm{H_2O}$ and $\mathrm{CO_2}$ are major products while free $\mathrm{O}$, $\mathrm{OH}$ and $\mathrm{O_2}$ are minor.

## Rate laws

Rates are written in terms of **partial pressures in atmospheres**, $p_s = \rho_s R_s T_w / p_{\mathrm{ref}}$ with $p_{\mathrm{ref}}$ = 1.01325 × 10⁵ Pa, and return a carbon mass flux in kg/(m²·s):

$$
\dot m_{\mathrm{H_2O}} = k_{\mathrm{H_2O}}\sqrt{p_{\mathrm{H_2O}}},
\qquad
\dot m_{\mathrm{CO_2}} = k_{\mathrm{CO_2}}\sqrt{p_{\mathrm{CO_2}}},
$$

$$
\dot m_{\mathrm{OH}} = k_{\mathrm{OH}}\,p_{\mathrm{OH}},
\qquad
\dot m_{\mathrm{O}} = k_{\mathrm{O}}\,p_{\mathrm{O}}.
$$

The half-order dependence of the steam and Boudouard routes reflects dissociative adsorption of the oxidizer on the carbon surface; the radical routes are first order because $\mathrm{OH}$ and $\mathrm{O}$ react on impact. The radical rate coefficients carry no activation energy at all — they are collision-limited, with the $T_w^{-1/2}$ of a gas-kinetic flux:

| Coefficient | Expression | Activation temperature |
|---|---|---|
| $k_{\mathrm{H_2O}}$ | $4.80\times10^{5}\exp\!\left(-E/\mathcal RT_w\right)$, $E$ = 288.00 × 10⁶ J/kmol | 34 640 K |
| $k_{\mathrm{CO_2}}$ | $9.00\times10^{3}\exp\!\left(-E/\mathcal RT_w\right)$, $E$ = 285.00 × 10⁶ J/kmol | 34 279 K |
| $k_{\mathrm{OH}}$ | $3.61\times10^{2}\,T_w^{-1/2}$ | — |
| $k_{\mathrm{O}}$ | $6.655\times10^{2}\,T_w^{-1/2}$ | — |

The very large activation temperatures of the $\mathrm{H_2O}$ and $\mathrm{CO_2}$ routes are why throat erosion is negligible at moderate wall temperature and grows abruptly once the insert approaches its operating temperature.

## Oxidation: two-site mechanism

Molecular oxygen is handled with a two-site surface mechanism — the Nagle–Strickland-Constable form — in which the carbon surface presents reactive sites of two types whose relative population shifts with temperature and oxygen pressure:

$$
\dot m_{\mathrm{O_2}} =
\chi\,\frac{k_5\,p_{\mathrm{O_2}}}{1+k_6\,p_{\mathrm{O_2}}}
+
(1-\chi)\,k_7\,p_{\mathrm{O_2}},
\qquad
\chi=\frac{1}{1+\dfrac{k_8}{k_7\,p_{\mathrm{O_2}}}}
$$

where $\chi$ is the fraction of the surface covered by the more reactive site type. The first term saturates at high $p_{\mathrm{O_2}}$ (site-limited); the second stays linear. Bianchi and Nasuti (J. Propuls. Power 29(3), 2013, eq. 7) print $1+k_6\,\chi$ in the denominator; their own Fig. 1a, at 1 atm, follows the form above within about 0.1 % from 1000 to 4000 K and lies up to a factor 4.7 below the printed form (at 3000 K): the print is a misprint. MOSE had $1+k_6\,p_{\mathrm{O_2}}\,\chi$ in the denominator from September 2026 until this correction (`CHANGELOG.md`).

| Coefficient | Expression | Note |
|---|---|---|
| $k_5$ | $2.40\times10^{3}\exp\!\left(-125.60\times10^{6}/\mathcal RT_w\right)$ | reactive-site rate |
| $k_6$ | $2.13\times10^{1}\exp\!\left(+17.17\times10^{6}/\mathcal RT_w\right)$ | site saturation — note the **positive** exponent |
| $k_7$ | $5.35\times10^{-1}\exp\!\left(-63.64\times10^{6}/\mathcal RT_w\right)$ | less-reactive-site rate |
| $k_8$ | $1.81\times10^{7}\exp\!\left(-406.10\times10^{6}/\mathcal RT_w\right)$ | thermal site conversion |

The positive exponent of $k_6$ is physical, not a sign slip: it describes desorption-controlled coverage, which *falls* with temperature.

## Source terms and surface energy

Each route contributes to the gas-phase species according to its stoichiometry, scaled by the molecular-weight ratio to the carbon atom consumed:

$$
\omega_s = \frac{W_s}{W_{\mathrm C}}\,\nu_s\,\dot m_{(\cdot)},
\qquad
\dot m = \sum_s \omega_s,
\qquad
q_{\mathrm{surf}} = \sum_s \omega_s\,h_s(T_w).
$$

The net mass flux is the **sum of the species sources**, which is exactly the carbon removed from the surface: the oxidizers consumed carry negative $\omega_s$, the products positive, and the difference is the eroded solid. The surface energy term is the enthalpy flux of that species exchange evaluated at the wall temperature, so an exothermic reaction set heats the surface and feeds back into the wall-temperature solution.
