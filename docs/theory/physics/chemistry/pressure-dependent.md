# Pressure-Dependent Reactions

Reactions whose rate depends on the pressure through a collision partner $M$: the three-body reaction, the Lindemann falloff, and the Troe formulation of the falloff.

## Three-Body Reactions

Three-body (chaperon) reactions involve a collision partner $M$ that provides or absorbs energy without being consumed [4]:

$$
A + B + M \rightleftharpoons AB + M
$$

The effective third-body concentration is:

$$
[M] = \sum_{j=1}^{N_s} \alpha_{j,r} \, c_j
$$

where $\alpha_{j,r}$ is the third-body efficiency of species $j$ in reaction $r$ (default $\alpha_{j,r} = 1$ unless specified otherwise).

## Lindemann Falloff

Lindemann reactions describe the transition between low-pressure (termolecular) and high-pressure (bimolecular) limiting kinetics [5,6]:

$$
k_r(T, P) = k_{\infty,r}(T) \left(\frac{P_r}{1 + P_r}\right) F_r
$$

where:

- $k_{\infty,r}(T)$ = high-pressure limit rate coefficient
- $k_{0,r}(T)$ = low-pressure limit rate coefficient
- $P_r$ = reduced pressure:

$$
P_r = \frac{k_{0,r}(T) \, [M]}{k_{\infty,r}(T)}
$$

- $F_r$ = broadening factor (see Troe formulation below; $F_r = 1$ for simple Lindemann)

**Limiting behavior:**

| Regime | Condition | Effective rate |
|--------|-----------|----------------|
| Low pressure | $P_r \ll 1$ | $k_r \approx k_{0,r}[M]$ (third-order) |
| High pressure | $P_r \gg 1$ | $k_r \approx k_{\infty,r}$ (second-order) |

## Troe Formulation

The Troe formulation provides an empirical broadening factor $F_r$ that better matches experimental falloff curves [7,8]:

$$
\log_{10} F_r = \frac{\log_{10} F_{\text{cent},r}}{1 + \left[\dfrac{\log_{10} P_r + c}{n - d\,(\log_{10} P_r + c)}\right]^2}
$$

where the centering factor is:

$$
F_{\text{cent},r} = (1-a) \exp\!\left(-\frac{T}{T^{***}}\right) + a \exp\!\left(-\frac{T}{T^*}\right) + \exp\!\left(-\frac{T^{**}}{T}\right)
$$

and the auxiliary constants are:

$$
c = -0.4 - 0.67 \log_{10} F_{\text{cent},r}, \qquad n = 0.75 - 1.27 \log_{10} F_{\text{cent},r}, \qquad d = 0.14
$$

The four Troe parameters ($a$, $T^*$, $T^{**}$, $T^{***}$) are fitted to experimental data for each reaction.

!!! note "Simplified Troe form"
    When only three parameters are available ($T^{**} \to \infty$), the centering factor reduces to:
    $F_{\text{cent},r} = (1-a) \exp(-T/T^{***}) + a \exp(-T/T^*)$

## References

[4] Baulch, D. L., et al. "Evaluated Kinetic Data for Combustion Modeling: Supplement II." *Journal of Physical and Chemical Reference Data*, vol. 34, no. 3, 2005, pp. 757–1397.

[5] Lindemann, F. A. "Discussion on 'The Radiation Theory of Chemical Action'." *Transactions of the Faraday Society*, vol. 17, 1922, pp. 598–599.

[6] Gilbert, R. G., Luther, K., and Troe, J. "Theory of Thermal Unimolecular Reactions in the Fall-off Range. II." *Berichte der Bunsengesellschaft für Physikalische Chemie*, vol. 87, 1983, pp. 169–177.

[7] Troe, J. "Predictive Possibilities of Unimolecular Rate Theory." *Journal of Physical Chemistry*, vol. 83, no. 1, 1979, pp. 114–126.

[8] Gilbert, R. G., Smith, S. C., and Jordan, M. J. T. *UNIMOL: Calculation of Fall-off Curves for Unimolecular and Recombination Reactions*. Blackwell Scientific Publications, 1990.

---
