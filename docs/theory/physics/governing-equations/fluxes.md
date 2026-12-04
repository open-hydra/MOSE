# Fluxes and Source Terms

The flux vectors of the system: the convective flux, the viscous flux (stress, species diffusion, heat conduction) and the source terms. They are used in the equations of [The Full System](index.md).

## Convective Fluxes

The convective flux through a face of outward unit normal $\hat{\mathbf{n}}$ is

$$
\mathbf{F}^{c}\!\cdot\!\hat{\mathbf{n}} = [
  \rho_1\,(\mathbf{v}\!\cdot\!\hat{\mathbf{n}}), 
  \ldots, 
  \rho_{N_s}\,(\mathbf{v}\!\cdot\!\hat{\mathbf{n}}),
  \rho\,u\,(\mathbf{v}\!\cdot\!\hat{\mathbf{n}}) + p\,\hat{n}_x,
  \rho\,v\,(\mathbf{v}\!\cdot\!\hat{\mathbf{n}}) + p\,\hat{n}_y,
  \rho\,w\,(\mathbf{v}\!\cdot\!\hat{\mathbf{n}}) + p\,\hat{n}_z,
  \rho\,H_0\,(\mathbf{v}\!\cdot\!\hat{\mathbf{n}})
]
$$

where $H_0 = h + \tfrac{1}{2}\lvert\mathbf{v}\rvert^2$ is the total
specific enthalpy.  The normal mass flux is: $\dot{m} = \rho\,(\mathbf{v}\,\cdot\,\hat{\mathbf{n}})$

## Viscous Fluxes

### Stress tensor

The viscous stress tensor follows the Newtonian fluid model with the
Stokes hypothesis $\lambda = -\tfrac{2}{3}\mu$:

$$
\tau_{ij} =
\mu\!\left(\frac{\partial v_i}{\partial x_j}
+ \frac{\partial v_j}{\partial x_i}\right)
- \frac{2}{3}\,\mu\,(\nabla\!\cdot\!\mathbf{v})\,\delta_{ij}
$$

where $\mu = \mu_\ell + \mu_t$ is the sum of laminar and eddy viscosity.

For two-equation RANS models the isotropic part of the Reynolds stress
is included:

$$
\tau_{ij}^{\text{2eq}} = \tau_{ij} - \tfrac{2}{3}\,\rho\,k\,\delta_{ij}
$$

### Species diffusion

Each species has a diffusive mass flux

$$
\mathbf{j}_s = -\rho\,D_{s}\,\nabla Y_s
$$

where the species diffusion coefficient $D_{s} = D_s^{\ell} + \mu_t/(\rho\,\text{Sc}_t)$
combines a turbulent part with a laminar part $D_s^{\ell}$ from one of two closures —
a single constant-Schmidt diffusivity $\mu_\ell/(\rho\,\text{Sc})$, or per-species
mixture-averaged (Curtiss–Hirschfelder) coefficients — selected by the sign of $\text{Sc}$
(see [Transport Properties](../thermo/diffusion.md)).

The coefficients $D_s$ of the mixture-averaged closure differ, and these fluxes do not sum to zero. A correction
enforces $\sum_s \mathbf{j}_s = 0$:

$$
\mathbf{j}_s = -\rho\,D_{s}\,\nabla Y_s + Y_s \sum_l \rho\,D_{l}\,\nabla Y_l
$$

The species equations and the energy equation take the same corrected fluxes. With a constant Schmidt number the
correction is zero.

### Heat conduction

The effective thermal conductivity is

$$
\kappa = k_\ell + \frac{\mu_t\,c_p}{\text{Pr}_t}
$$

### Diffusive flux vector

The complete viscous flux projected onto $\hat{\mathbf{n}}$ is

$$
\mathbf{F}^{v}\!\cdot\!\hat{\mathbf{n}} = [
  -\mathbf{j}_1 \cdot \hat{\mathbf{n}},
  \ldots,
  -\mathbf{j}_{N_s} \cdot \hat{\mathbf{n}},
  \boldsymbol{\tau}\!\cdot\!\hat{\mathbf{n}},
  (\boldsymbol{\tau}\!\cdot\!\mathbf{v})\!\cdot\!\hat{\mathbf{n}} + \kappa\,\nabla T\!\cdot\!\hat{\mathbf{n}} - \sum_s h_s\,\mathbf{j}_s\!\cdot\!\hat{\mathbf{n}}
]
$$

The energy flux therefore comprises viscous work, heat conduction,
and species enthalpy diffusion. Since $\sum_s \mathbf{j}_s = 0$, the energy flux does not depend on
the reference state of the enthalpies $h_s$.

## Source Terms

Beyond convection and diffusion, the flow may be driven by source terms in chemistry,
turbulence, and soot formation. These are summarized below:

| Physical Process | Affected Variables | Integration Strategy |
|--------|-------------------|----------|
| Chemical kinetics | Species partial densities $\rho_s$ | Strang operator splitting; finite-rate or equilibrium chemistry |
| Turbulence | RANS variables $k, \omega, \tilde{\nu}$, etc. | Explicit source in spatial residual; wall-bounded corrections |
| Soot transport (under development) | Soot volume fraction $f_\text{soot}$ | Explicit source; includes nucleation, surface reactions, coagulation |
