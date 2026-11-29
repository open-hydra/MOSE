# Wilcox 2006 k–ω

The Wilcox (2006) model [4, 12] with the exact production
$P = \tau_{ij}\,\partial u_i/\partial x_j$ and the optional TMR $k$-equation
limiter (below): TMR's Wilcox2006-klim, in its "e" form (Wilcox2006-klim-e) unless
the [energy coupling](energy-coupling.md) is on [8].

## Model constants

| Constant | Value |
|:--------:|:-----:|
| $\sigma_k$ | 0.6 |
| $\sigma_\omega$ | 0.5 |
| $\beta^\ast$ | 0.09 |
| $\beta_0$ | 0.0708 |
| $\gamma$ | 13/25 |
| $C_\text{lim}$ | 7/8 |
| $\sigma_d$ | 1/8 |

## Eddy viscosity

$$
\mu_t = \frac{\rho\,k}{\hat\omega}, \qquad
\hat\omega = \max\!\left(\omega,\;
  C_\text{lim}\,\sqrt{\frac{2\,\bar S_{ij}\,\bar S_{ij}}{\beta^\ast}}\right), \qquad
\bar S_{ij} = S_{ij} - \tfrac{1}{3}\,\frac{\partial u_k}{\partial x_k}\,\delta_{ij}
$$

The limiter $C_\text{lim}$ prevents excessive eddy viscosity in regions
where $\omega$ is small relative to the strain rate.

## Destruction with stress-limiter correction

The $\omega$-destruction coefficient is modified by Wilcox's
vortex-stretching function $f_\beta$:

$$
\beta = \beta_0\,f_\beta, \qquad
X_\omega = \frac{|W_{ij}\,W_{jk}\,\hat S_{ki}|}{(\beta^\ast\omega)^3},
\qquad
f_\beta = \frac{1 + 85\,X_\omega}{1 + 100\,X_\omega}
$$

with $\hat S_{ki} = S_{ki} - \tfrac{1}{2}\,(\partial u_m/\partial x_m)\,\delta_{ki}$ (NASA Turbulence Modeling
Resource, Wilcox 2006 page): off the diagonal $\hat S = S$. On that page the formula of $\chi_\omega$ reads
$\Omega_{ij}\Omega_{ij}\hat S_{ki}$, whose indices do not close; MOSE takes $W_{ij}W_{jk}\hat S_{ki}$, the form of the Wilcox
1998 model on the same page ($\Omega_{ij}\Omega_{jk}S_{ki}$) and the only one for which the statement of the page that
$\chi_\omega$ is zero in 2-D holds. In 2-D flows the product $W_{ij}W_{jk}\hat S_{ki}$ is zero and $f_\beta = 1$.

## Wall boundary conditions

$k_\text{wall} = 0$. With the asymptotic condition the wall takes the near-wall limit of the $\omega$ equation of the
model, $\omega_\text{wall} = 6\nu/(\beta_0 y^2)$ with $\beta_0 = 0.0708$ (NASA Turbulence Modeling Resource, Wilcox 2006
page), that is $84.7\,\nu/y^2$, $y$ the distance of the centre of the wall cell from the wall. With the practical one, the default,
it takes Menter's condition of the [SST section](sst.md#wall-boundary-conditions), $800\,\nu/y^2$ with the $\beta_1$ of SST,
as the same page advises for this model. The wall flux of the walls that blow (pyrolysis and surface-reaction walls while
they ablate, a solid propellant grain while it burns) takes $800\,\nu/y^2$ with either value.

## Cross-diffusion *(conditional)*

Cross-diffusion is included only when $\nabla k\!\cdot\!\nabla\omega > 0$:

$$
\text{CD} = \frac{\sigma_d\,\rho}{\omega}\,
  (\nabla k\!\cdot\!\nabla\omega), \qquad
\sigma_d = \tfrac{1}{8} \ \text{if } \nabla k\!\cdot\!\nabla\omega > 0, \qquad
\sigma_d = 0 \ \text{if } \nabla k\!\cdot\!\nabla\omega \le 0
$$

## Production limiter

More permissive than SST, and in the $k$ equation only (the $\omega$ production
uses the unlimited $P$), as in TMR's Wilcox2006-klim:

$$
P_k = \min\!\bigl(\tau_{ij}\,\partial u_i/\partial x_j,\;20\,\beta^\ast\,\rho\,\omega\,k\bigr)
$$

## References

[4] D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.

[8] NASA Langley Turbulence Modeling Resource, "The Menter Shear Stress Transport turbulence model," <https://tmbwg.github.io/turbmodels/sst.html> (formerly turbmodels.larc.nasa.gov/sst.html): definitions and naming of the SST variants (SST-2003, SST-2003m/s/e, SST-RC) and of Wilcox2006-klim.

[12] D. C. Wilcox, "Formulation of the k-ω turbulence model revisited," *AIAA J.*, 46(11), pp. 2823–2838, 2008, doi:10.2514/1.36541.
