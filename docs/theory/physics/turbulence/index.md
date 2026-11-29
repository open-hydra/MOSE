# Turbulence Modelling

MOSE provides Reynolds-averaged (RANS) closures. The eddy-viscosity models relate the Reynolds stress to the mean strain through an eddy viscosity $\mu_t$; the Reynolds-stress model transports the stresses themselves. The equations of all of them are collected in [Governing Equations, section 4](../governing-equations/index.md#4-turbulence).

## Pages

| Model or topic | `turbulence =` | Page |
|---|---|---|
| Spalart–Allmaras, one equation | `SA` | [Spalart–Allmaras](spalart-allmaras.md) |
| SA with rotation, rotation-curvature or compressibility corrections | `SA-R`, `SA-RC`, `SAcomp` | [SA variants](sa-variants.md) |
| Menter SST k–ω, two equations | `SST` | [Menter SST](sst.md) |
| SST with its options | `SST-RC`; keys of `[MOSE-Turbulence]` | [SST variants](sst-variants.md) |
| Wilcox 2006 k–ω | `Wilcox2006` | [Wilcox 2006](wilcox-2006.md) |
| SSG/LRR-ω Reynolds-stress model, seven equations | `SSGLRR`, `SSGLRR-SD`, `SSGLRR-w2019`, `SSGLRR-w2019-SD` | [SSG/LRR-ω](ssg-lrr.md) |
| The coupling of $k$ with the mean-flow energy | `k-energy-coupling` | [Energy coupling](energy-coupling.md) |
| What to give $k$, $\omega$, $\tilde\nu$ at an inlet | | [Freestream values](freestream-values.md) |
| Wall ghost cells, gradients and wall distance *(deep dive)* | | [Walls, gradients and distance](wall-quantities.md) |
| Advance of the stiff source terms *(deep dive)* | | [Source-term advance](source-term-advance.md) |

The input keys are in [Configure: Turbulence](../../../user-guide/configure/turbulence.md).

## Boussinesq Hypothesis

All eddy-viscosity models assume that the Reynolds stress tensor is
proportional to the mean strain rate:

$$
\tau_{ij}^R = 2\,\mu_t\bigl(S_{ij} - \tfrac{1}{3}\,\nabla\!\cdot\!\mathbf{v}\,\delta_{ij}\bigr) - \tfrac{2}{3}\,\rho\,k\,\delta_{ij}
$$

where $S_{ij} = \tfrac{1}{2}(\partial v_i / \partial x_j + \partial v_j / \partial x_i)$
is the mean strain-rate tensor, $\mu_t$ is the eddy (turbulent) viscosity,
and $k$ is the turbulence kinetic energy.  The isotropic term
$-\tfrac{2}{3}\rho k\,\delta_{ij}$ is left out of the stress of the momentum
and energy equations unless the energy coupling is on, with which the
two-equation models (SST, Wilcox 2006) include it (see
[Energy coupling](energy-coupling.md)); SA has no $k$.

## Other models

### QCR2000 (non-linear constitutive correction)

The **Quadratic Constitutive Relation** (Spalart, 2000) is an algebraic,
non-linear correction to the Boussinesq stress rather than a standalone
model. It adds a quadratic dependence on the rotation tensor to the modelled
stress, improving the prediction of anisotropy-driven secondary flows
(corner flows, square ducts) while reusing the eddy viscosity of the
underlying model. MOSE does not offer it as a model choice; its stress is
checked against the definition by the tests.

## General RANS Features

The wall values of the turbulence variables are imposed through the ghost cells, which take $Z_\text{ghost} = 2Z_\text{wall} - Z_\text{cell}$.
The source terms take the central differences of the values along the three index directions, mapped with a cell metric. The wall
distance of the models is the minimum distance from the cell centre to the wall surface, as the NASA Turbulence Modeling Resource
requires. The details are in [Turbulence: Numerical Treatment](wall-quantities.md).

## Numerical treatment of the source terms

The source terms are added to the residual and advanced with the same explicit Runge–Kutta stages as the mean flow. Their destruction
parts are stiff near walls. A steady run divides the increment of each turbulence equation by $1 + \Delta t\,d$ (the point-implicit
factor of Bussing and Murman). A time-accurate run keeps the sources explicit, since the factor would make the equations first-order
accurate in time, and bounds their stiffness in the time step. The derivations are in
[Turbulence: Numerical Treatment](source-term-advance.md).

    - [Turbulence: Numerical Treatment](wall-quantities.md): wall ghost cells, cell gradients, wall distance, and the advance of the source terms.

## References

[1] P. R. Spalart, S. R. Allmaras, "A one-equation turbulence model for aerodynamic flows," AIAA-92-0439, 1992.

[6] P. R. Spalart, "Strategies for turbulence modelling and simulations," *Int. J. Heat Fluid Flow*, 21(3), 2000 (Quadratic Constitutive Relation, QCR2000).

[13] NASA Langley Research Center, Turbulence Modeling Resource, "The Spalart–Allmaras Turbulence Model", https://turbmodels.larc.nasa.gov/spalart.html (TMBWG/turbmodels commit 20a39f5, consulted 2026-09-29): minimum distance to the wall.
