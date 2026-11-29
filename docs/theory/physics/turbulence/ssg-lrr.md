# SSG/LRR-ω Reynolds-Stress Model

The SSG/LRR-$\omega$ model of Eisfeld, Rumsey & Togiti [15] does not use the
Boussinesq hypothesis: it transports the six Reynolds stresses
$\rho R_{ij} = \overline{\rho\,u_i''u_j''}$ and the specific dissipation rate
$\omega$, seven equations in all.  The pressure–strain model and the $\omega$
equation blend the Launder–Reece–Rodi (LRR) coefficients near walls with the
Speziale–Sarkar–Gatski (SSG) ones away from them [7].  Being anisotropy-resolving, the
model captures secondary flows and the effects of streamline curvature and
rotation that the eddy-viscosity models miss, at the cost of the additional
equations.

MOSE follows the specification of the NASA Turbulence Modeling Resource [16],
in four variants:

| TMR name | Diffusion of the stresses | Length-scale correction |
|---|---|---|
| SSGLRR-RSM-w2012 | generalized gradient | no |
| SSGLRR-RSM-w2012-SD | simple (eddy viscosity) | no |
| SSGLRR-RSM-w2019 | generalized gradient | yes |
| SSGLRR-RSM-w2019-SD | simple (eddy viscosity) | yes |

## Transport equations

$$
\frac{\partial(\rho R_{ij})}{\partial t}
+ \nabla\!\cdot\!(\rho\,\mathbf{v}\,R_{ij})
= \rho P_{ij} + \rho\,\Pi_{ij} - \rho\,\varepsilon_{ij} + \rho D_{ij}
$$

with $k = \tfrac12 R_{ii}$ and $\varepsilon = C_\mu\,k\,\omega$, $C_\mu = 0.09$.
The production is exact and the dissipation isotropic:

$$
\rho P_{ij} = -\rho R_{ik}\,\frac{\partial u_j}{\partial x_k}
              -\rho R_{jk}\,\frac{\partial u_i}{\partial x_k},
\qquad
\rho\,\varepsilon_{ij} = \tfrac23\,\rho\,\varepsilon\,\delta_{ij}
$$

The pressure–strain correlation is written with the anisotropy tensor
$a_{ij} = R_{ij}/k - \tfrac23\delta_{ij}$, the strain rate $S_{ij}$, its
deviator $S^\ast_{ij} = S_{ij} - \tfrac13 S_{kk}\delta_{ij}$ and the rotation
tensor $W_{ij} = \tfrac12(\partial u_i/\partial x_j - \partial u_j/\partial x_i)$:

$$
\begin{aligned}
\rho\,\Pi_{ij} ={}& -\bigl(C_1\,\rho\,\varepsilon + \tfrac12 C_1^\ast\,\rho P_{kk}\bigr)\,a_{ij}
 + C_2\,\rho\,\varepsilon\,\bigl(a_{ik}a_{kj} - \tfrac13 a_{kl}a_{kl}\,\delta_{ij}\bigr) \\
 & + \bigl(C_3 - C_3^\ast\sqrt{a_{kl}a_{kl}}\bigr)\,\rho k\,S^\ast_{ij}
 + C_4\,\rho k\,\bigl(a_{ik}S_{jk} + a_{jk}S_{ik} - \tfrac23 a_{kl}S_{kl}\,\delta_{ij}\bigr) \\
 & + C_5\,\rho k\,\bigl(a_{ik}W_{jk} + a_{jk}W_{ik}\bigr)
\end{aligned}
$$

The diffusion is the generalized gradient model of Daly & Harlow [17], or, with
the -SD suffix, a simple gradient model built on $\mu_t = \rho k/\omega$:

$$
\rho D_{ij} = \frac{\partial}{\partial x_k}\!\left[
  \left(\mu\,\delta_{kl} + D\,\frac{\rho R_{kl}}{C_\mu\,\omega}\right)
  \frac{\partial R_{ij}}{\partial x_l}\right]
\qquad\text{or}\qquad
\rho D_{ij} = \frac{\partial}{\partial x_k}\!\left[
  \left(\mu + \frac{D_\text{SD}}{C_\mu}\,\mu_t\right)
  \frac{\partial R_{ij}}{\partial x_k}\right]
$$

with $D_\text{SD} = 0.5\,C_\mu F_1 + \tfrac23\,0.22\,(1 - F_1)$.  The length-scale
equation is

$$
\frac{\partial(\rho\omega)}{\partial t}
+ \nabla\!\cdot\!(\rho\,\mathbf{v}\,\omega)
= \alpha_\omega\,\frac{\omega}{k}\,\frac{\rho P_{kk}}{2} - \beta_\omega\,\rho\,\omega^2
+ \nabla\!\cdot\!\Bigl[\Bigl(\mu + \sigma_\omega\frac{\rho k}{\omega}\Bigr)\nabla\omega\Bigr]
+ \sigma_d\,\frac{\rho}{\omega}\,\max\!\bigl(\nabla k\!\cdot\!\nabla\omega,\;0\bigr)
$$

## Model constants

Every coefficient $\phi$ is blended as
$\phi = F_1\,\phi^{(\omega)} + (1 - F_1)\,\phi^{(\varepsilon)}$ with Menter's function

$$
F_1 = \tanh\!\bigl(\zeta^4\bigr), \qquad
\zeta = \min\!\left[
  \max\!\left(\frac{\sqrt{k}}{C_\mu\,\omega\,d},\;\frac{500\,\mu}{\rho\,\omega\,d^2}\right),\;
  \frac{4\,\sigma_\omega^{(\varepsilon)}\rho k}{\text{CD}\,d^2}\right],
\qquad
\text{CD} = \sigma_d^{(\varepsilon)}\,\frac{\rho}{\omega}\,\max\!\bigl(\nabla k\!\cdot\!\nabla\omega,\;0\bigr)
$$

where $d$ is the distance to the nearest wall.

| Set | $\alpha_\omega$ | $\beta_\omega$ | $\sigma_\omega$ | $\sigma_d$ | $C_1$ | $C_1^\ast$ | $C_2$ | $C_3$ | $C_3^\ast$ | $C_4$ | $C_5$ | $D$ |
|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|:---:|
| $\omega$ (LRR, near wall) | 0.5556 | 0.075 | 0.5 | 0 | 1.8 | 0 | 0 | 0.8 | 0 | $\tfrac{9C_2^\text{LRR}+6}{11}$ | $\tfrac{-7C_2^\text{LRR}+10}{11}$ | $0.75\,C_\mu$ |
| $\varepsilon$ (SSG, outer) | 0.44 | 0.0828 | 0.856 | 1.712 | 1.7 | 0.9 | 1.05 | 0.8 | 0.65 | 0.625 | 0.2 | 0.22 |

with $C_2^\text{LRR} = 0.52$.

## Length-scale correction (w2019)

The w2019 variants [18] multiply the destruction of $\omega$ by
$1 - F^\text{(LSC)}$, which removes it where the turbulent length scale exceeds
that of the log layer, near stagnation and reattachment points:

$$
F^\text{(LSC)} = \tfrac12\Bigl\{1 + \tanh\bigl[A\,(\chi - \chi_T)\bigr]\Bigr\},
\qquad
\chi = \max\!\bigl[(r - 1)\,r^2,\;0\bigr],
\qquad
r = \frac{\sqrt{k}}{C_\mu^{1/4}\,\kappa\,\omega\,d}
$$

with $A = 31$, $\chi_T = 1$ and $\kappa = 0.41$.  In an attached boundary layer
$r \le 1$ and the correction is inactive.

## Coupling with the mean flow

The momentum and energy equations carry the modelled stress directly,

$$
\tau_{ij} = 2\mu\bigl(S_{ij} - \tfrac13\nabla\!\cdot\!\mathbf{v}\,\delta_{ij}\bigr) - \rho R_{ij},
$$

and the turbulent heat and species fluxes are gradient models with
$\mu_t = \rho k/\omega$ and the turbulent Prandtl and Schmidt numbers $Pr_t$ and
$Sc_t$ (TMR uses $Pr_t = 0.9$).  The same $\mu_t$ enters the time-step limit.

The energy is treated as with the [energy coupling](energy-coupling.md),
which the Reynolds-stress model always has: MOSE advances the mean-flow energy
$E_m = e + \tfrac12 u_iu_i$, whose equation is the total-energy equation of
TMR [11] minus the $k$ equation (half the trace of the stress equations).  The
diffusion of $k$ cancels in the difference, and what is left is the exchange
with the turbulence,

$$
\frac{\partial(\rho E_m)}{\partial t} + \dots = \dots
- \bigl(\tfrac12\rho P_{kk} - \rho\,\varepsilon\bigr),
$$

so that $E_m + k$ is conserved: the work of the Reynolds stresses in the energy
flux contains the production of $k$, which is returned to the turbulence here,
and the dissipated $k$ comes back as heat.

## Boundary conditions

**Walls.**  $R_{ij} = 0$ and
$\omega_\text{wall} = C\,\nu_w/y_c^2$, imposed on the wall face exactly as for
[SST](sst.md#wall-boundary-conditions), with the same two values of $C$; the default,
practical ($C = 800$), is the condition of TMR.  The wall stress is the
molecular one.  On blowing (ablating) walls the stresses are zero as well.

**Symmetry planes.**  The ghost cell holds the mirror image of the stress
tensor, $\mathbf{Q}\,\mathbf{R}\,\mathbf{Q}$ with
$\mathbf{Q} = \mathbf{I} - 2\,\mathbf{n}\mathbf{n}^T$, and the face their mean,
which has no shear stress on the plane.  For a plane normal to an axis this is
the condition of TMR (the two shear stresses carrying that index vanish on the
plane, the other stresses have zero gradient); the plane may have any
orientation.

**Inlets and initial conditions.**  ATLAS gives the three normal stresses one
value (isotropic turbulence, $R_{11} = R_{22} = R_{33} = \tfrac23 k$) and sets
the shear stresses to $10^{-8}$; with $\omega$ this fixes the state.  At an
inlet the specific values are multiplied by the inlet density, as for the
two-equation models ([Initial Conditions](../../../user-guide/reference/initial-conditions.md#required-variables)
gives the input keys).  The freestream values follow
the [same rule](freestream-values.md) as for the
two-equation models, with $R_{ii} = \tfrac23 k_\infty$.

**Inflow, outflow and extrapolation faces.**  They carry no diffusive flux, but
the Reynolds stress is not one: it acts on these faces as the pressure does, and
its flux in the momentum and energy equations, $\rho R_{ij}n_j$ and
$\rho R_{ij}n_j u_i$, is taken from the boundary cell.  Without it the pressure
jumps by $\rho R_{nn}$ in the cells next to an open boundary.

**Axisymmetric and rotationally periodic faces.**  The stress tensor turns
with the ghost cell, as the velocity does, in the inviscid flux of these faces
and in their viscous flux, whose
stress includes $-\rho R_{ij}$ of the face: on the two side faces of an
axisymmetric wedge the azimuthal normal stress $\rho R_{\theta\theta}$ thus
enters the radial momentum balance with the viscous hoop stress.

## Realizability

After every update the normal stresses are kept positive, the shear stresses
within $|R_{ij}| \le \sqrt{R_{ii}R_{jj}}$ (no sum), and $\omega$ positive.

## Rotating frame

In a [rotating frame](../rotating-frame.md) of angular velocity $\boldsymbol\Omega$
the stress equations gain the Coriolis term

$$
\rho\,G_{ij} = -2\,\Omega_k\,\bigl(\epsilon_{ikm}\,\rho R_{jm} + \epsilon_{jkm}\,\rho R_{im}\bigr),
$$

which redistributes the stresses without producing $k$ ($G_{kk} = 0$), and the
pressure–strain model uses the absolute rotation tensor
$W_{ij} + \epsilon_{mji}\,\Omega_m$ [19, 20].

## References

[7] C. G. Speziale, S. Sarkar, T. B. Gatski, "Modelling the pressure–strain correlation of turbulence: an invariant dynamical systems approach," *J. Fluid Mech.*, 227, 1991 (SSG model); B. E. Launder, G. J. Reece, W. Rodi, "Progress in the development of a Reynolds-stress turbulence closure," *J. Fluid Mech.*, 68(3), 1975 (LRR model).

[11] NASA Langley Turbulence Modeling Resource, "Implementing turbulence models into the compressible RANS equations," <https://tmbwg.github.io/turbmodels/implementrans.html>.

[15] B. Eisfeld, C. Rumsey, V. Togiti, "Verification and validation of a second-moment-closure model," *AIAA J.*, 54(5), pp. 1524–1541, 2016, doi:10.2514/1.J054718; erratum *AIAA J.*, 54(9), p. 2926, 2016, doi:10.2514/1.J055336.

[16] NASA Langley Turbulence Modeling Resource, "SSG/LRR full Reynolds stress model," <https://tmbwg.github.io/turbmodels/rsm-ssglrr.html>: definitions and naming of the variants (SSGLRR-RSM-w2012, -SD, -w2019).

[17] B. J. Daly, F. H. Harlow, "Transport equations in turbulence," *Phys. Fluids*, 13, pp. 2634–2649, 1970, doi:10.1063/1.1692845.

[18] B. Eisfeld, C. Rumsey, "Length-scale correction for Reynolds-stress modeling," *AIAA J.*, 58(4), pp. 1518–1528, 2020, doi:10.2514/1.J058858.

[19] B. E. Launder, D. P. Tselepidakis, B. A. Younis, "A second-moment closure study of rotating channel flow," *J. Fluid Mech.*, 183, pp. 63–75, 1987.

[20] C. G. Speziale, "Turbulence modeling in noninertial frames of reference," *Theor. Comput. Fluid Dyn.*, 1, pp. 3–19, 1989.
