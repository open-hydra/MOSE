# Viscosity and Thermal Conductivity

The transport properties consumed by the [viscous
fluxes](../governing-equations/fluxes.md#viscous-fluxes) are the mixture viscosity
$\mu_\ell$, the mixture thermal conductivity $k_\ell$, and the per-species mass
diffusion coefficients $D_s$. The first two are mixture averages of the tabulated
single-species data; the third has two selectable closures ([Species Diffusion](diffusion.md)).

## Viscosity and thermal conductivity

Mixture viscosity and conductivity are computed with **Wilke's mixing rule** [3,4],
which accounts for molecular interactions between different species.

**Wilke's interaction parameter:**

$$
\phi_{ij} = \frac{\left[1 + \left(\mu_i/\mu_j\right)^{1/2} \left(M_j/M_i\right)^{1/4}\right]^2}{\sqrt{8 \left(1 + M_i/M_j\right)}}
$$

where $\mu_i$ is the dynamic viscosity of species $i$ and $M_i$ is its molecular weight.

**Mixture dynamic viscosity:**

$$
\mu_\ell = \sum_{i=1}^{N_s} \frac{X_i \mu_i}{\sum_{j=1}^{N_s} X_j \phi_{ij}}
$$

**Mixture thermal conductivity:**

$$
k_\text{Wilke} = \sum_{i=1}^{N_s} \frac{X_i k_i}{\sum_{j=1}^{N_s} X_j \phi_{ij}}
$$

**Mole–mass fraction conversion:**

$$
X_s = \frac{Y_s / M_s}{\sum_{j=1}^{N_s} Y_j / M_j}
$$

The laminar conductivity actually used in the energy flux is selected by the
laminar Prandtl number $Pr_\ell$:

$$
k_\ell =
\begin{cases}
k_\text{Wilke} & Pr_\ell \le 0 \quad (\text{computed mixture conductivity}) \\[4pt]
\dfrac{\mu_\ell\, c_{p,\text{mix}}}{Pr_\ell} & Pr_\ell > 0 \quad (\text{constant-Prandtl override})
\end{cases}
$$

The override $k_\ell = \mu_\ell c_{p}/Pr_\ell$ is the path used, for example, to
impose a unity Lewis number ($Pr_\ell = Sc = 1$).

The walls make the same selection for the gas at the wall, with $\mu_\ell$ and
$c_p$ at the wall temperature and composition: the gas–surface interaction walls
(BC 502–506, and a coupled face 103 while it blows) and the isothermal wall 302,
which is also the fallback of a gas–surface interaction wall that does not
ablate and of a coupled face 103 while no mass crosses it. The heat-flux wall
301 imposes its energy flux; the wall temperature it reports is estimated with
the boundary cell's $k_\text{Wilke}$ whatever $Pr_\ell$.

## References

[3] Wilke, C. R. "A Viscosity Equation for Gas Mixtures." *The Journal of Chemical Physics*, vol. 18, no. 4, 1950, pp. 517–519.

[4] Bird, R. B., Stewart, W. E., and Lightfoot, E. N. *Transport Phenomena*, 2nd edition. John Wiley & Sons, 2002.
