# Getting Started

MOSE (**M**ultipurpose **O**pen **S**olver for ideal-gas **E**quations) is an open-source compressible-flow solver for the Euler and Navier-Stokes equations on multi-block structured grids, written in modern Fortran. It targets a wide range of inviscid and viscous compressible flow problems — from classical shock-tube benchmarks to turbulent reacting flows.

!!! info "MOSE within Hydra"
    MOSE is the ideal-gas compressible-flow solver of **Hydra** (see the [home page](../index.md#hydra-cfd-suite)).
    The pre-processor [ATLAS](https://github.com/open-hydra/ATLAS), distributed separately, generates the input files
    that MOSE reads: initial conditions, boundary conditions, and thermodynamic, transport and chemistry data. Without
    ATLAS the same files can be written by hand; the [User Guide](../user-guide/run-a-case.md) gives their formats.

<div class="grid cards" markdown>

-   :material-download:{ .lg .middle } __Installation__

    ---

    Build the API and the executable from source

    [:octicons-arrow-right-24: Install MOSE](installation.md)

-   :material-rocket-launch:{ .lg .middle } __Quick Start__

    ---

    Get up and running in minutes

    [:octicons-arrow-right-24: Quick start tutorial](quick-start.md)

</div>

---

## MOSE Capabilities

MOSE solves the compressible Navier–Stokes equations for multi-species ideal-gas mixtures in conservative form:

$$
\frac{\partial \mathbf{U}}{\partial t}
+ \nabla\!\cdot\!\mathbf{F}^{c}(\mathbf{U})
= \nabla\!\cdot\!\mathbf{F}^{v}(\mathbf{U})
+ \mathbf{S}
$$

where $\mathbf{U}$ is the conservative-variable vector, $\mathbf{F}^c$ convective fluxes, $\mathbf{F}^v$ viscous fluxes, and $\mathbf{S}$ source terms (chemistry, turbulence, rotating frame). Both the inviscid limit (Euler equations) and the full viscous form (Navier–Stokes) are supported.

---

## Physical Models

### Thermally perfect gas

MOSE models the gas mixture as a collection of $N_s$ **thermally perfect** species, each obeying the ideal-gas equation of state $p = \rho R_\text{mix} T$. All thermodynamic and transport properties are **temperature-dependent** and evaluated from tabulated data (NASA 7/9-coefficient polynomials) via the [FLINT](https://github.com/MarcoGrossi92/FLINT) library. Mixture quantities are formed by mass-weighted averaging.

| Property | Model |
|----------|-------|
| Equation of state | Thermally perfect gas ($p = \rho R_\text{mix} T$) |
| Specific heat $c_p(T)$, enthalpy $h(T)$, entropy $s(T)$ | NASA polynomial tables (FLINT) |
| Dynamic viscosity $\mu(T)$ | Species-level kinetic-theory fits; Wilke mixture rule |
| Thermal conductivity $\lambda(T)$ | Species-level kinetic-theory fits; Wilke mixture rule |
| Species diffusion | Fick's law with constant Schmidt number |
| Back-end (optional) | [Cantera](https://cantera.org) integration for extended evaluation |

### Chemistry

MOSE supports two chemistry modes that can be used independently or together:

**Finite-rate kinetics** — species mass fractions evolve by elementary, three-body, and pressure-dependent reactions following the modified Arrhenius law $k_f = A\,T^b\,\exp(-E_a/R_u T)$. The kinetics framework is provided by [FLINT](https://github.com/MarcoGrossi92/FLINT). Stiff source terms are integrated with Strang operator splitting via the [OSLO](https://github.com/MarcoGrossi92/OSLO) ODE library.

**Chemical equilibrium** — NASA CEA integration for flows where the chemistry time scale is much shorter than the flow time scale (e.g. rocket nozzle expansions).

**Soot formation** — two-moment models (soot mass fraction and particle number density; Leung–Lindstedt `LL91` and a linear model `LIN`) for soot growth and oxidation in hydrocarbon combustion.

!!! warning "Under development"
    The soot models are not validated and no test covers them, and they are not available with the multirate integrator. MOSE prints a warning when `soot-generation` selects one. Passive scalars cannot be enabled from `input.ini` yet.

| Capability | Details |
|------------|---------|
| Reaction types | Elementary, three-body, pressure-dependent (Lindemann/Troe) |
| Rate law | Modified Arrhenius; forward–backward via equilibrium constants |
| Stiff integration | Strang splitting + [OSLO](https://github.com/MarcoGrossi92/OSLO) / SUNDIALS |
| Equilibrium | NASA CEA back-end |
| Soot | Two-moment models `LL91`, `LIN` (under development) |

### Turbulence

The models that `turbulence` selects at run time are RANS closures. The eddy-viscosity models link the Reynolds stress tensor to the mean strain rate via the turbulent viscosity $\mu_t$ (Boussinesq hypothesis); the Reynolds-stress model transports the stresses themselves.

| Model | Type | Key feature |
|-------|------|-------------|
| Spalart–Allmaras (SA) | 1-equation | Rotation correction (`SA-R`) and rotation/curvature correction (`SA-RC`) |
| Menter SST | 2-equation | $k$–$\omega$ / $k$–$\varepsilon$ blending; robust in adverse pressure gradients |
| Wilcox k-$\omega$ 2006 | 2-equation | Updated cross-diffusion; improved freestream sensitivity |
| SSG/LRR-$\omega$ | Reynolds-stress (7-equation) | Speziale–Sarkar–Gatski / Launder–Reece–Rodi pressure–strain; resolves the stress anisotropy |
| QCR2000 | Algebraic correction | Non-linear Boussinesq (Quadratic Constitutive Relation); in the source code, `turbulence` does not accept it |

### Gas-Surface Interaction (GSI)

The GSI model enables **reactive wall boundary conditions** for high-enthalpy flows where the gas composition at the wall changes due to heterogeneous reactions (catalysis, ablation). Species mass fluxes at the surface are computed from user-specified catalytic efficiencies or recombination probabilities.

| Capability | Details |
|------------|---------|
| Catalytic walls | Fully catalytic, partially catalytic, or non-catalytic |
| Species fluxes | Computed from surface reaction rates and diffusion |
| Coupling | Implicit coupling with the flow solver at each time step |

### Rotating Frame (SRF)

The **Single Rotating Frame** model re-casts the Navier–Stokes equations in a reference frame rotating rigidly at constant angular velocity $\boldsymbol{\Omega}$. The solver stores and evolves the **relative velocity** $\boldsymbol{w} = \boldsymbol{u}_\text{abs} - \boldsymbol{\Omega}\times\boldsymbol{r}$, so the convective and diffusive flux modules require no modification.

Additional source terms account for the inertial forces:

$$
\boldsymbol{S}_\text{mom} = -2\rho(\boldsymbol{\Omega}\times\boldsymbol{w}) + \rho\,\omega^2\boldsymbol{r}_\perp
$$

| Term | Expression |
|------|-----------|
| Coriolis | $-2\rho(\boldsymbol{\Omega}\times\boldsymbol{w})$ |
| Centrifugal | $+\rho\,\omega^2\boldsymbol{r}_\perp$ |
| Energy source | Modified rothalpy conservation |

Typical applications: turbomachinery (impellers, rotors), swirling jets, and propeller aerodynamics.

---

## Numerical Methods

### Spatial discretisation

| | Details |
|-|---------|
| Framework | Cell-centred finite volume on structured multi-block hexahedral grids |
| Reconstruction | MUSCL — first- and second-order accurate |
| Flux limiters | van Leer · van Albada · minmod · MC · superbee |
| Riemann solvers | HLLC, HLLC+Tramel, HLLC+Chen, HLLC-PC · HLLE, HLLE++ · SLAU, SLAU2 · AUSM+, AUSM+M · LMRoe, MiczekRoe · Godunov (`exact`) · local Lax–Friedrichs (`LLF` or `Rusanov`) |
| Diffusive fluxes | 10-point stencil with face-metric tensor mapping |

### Time integration

| | Details |
|-|---------|
| Explicit | Multi-stage Runge–Kutta (up to RK3) |
| Implicit | Implicit Residual Smoothing (IRS) |
| Chemistry coupling | Strang operator splitting for stiff source terms (via [OSLO](https://github.com/MarcoGrossi92/OSLO)) |

### Parallel computing

| Mode | Details |
|------|---------|
| Shared memory | OpenMP thread-level parallelism within a block |
| Distributed memory | MPI domain decomposition across blocks, halo exchange with persistent requests |
| Hybrid | OpenMP + MPI combined runs on HPC clusters — the recommended mode beyond one socket |

Measured strong scaling on a 6.8 M-cell case, with the processor clock held
constant: **94.9–99.6 % parallel efficiency up to half a node, 87–89 % from one
to three full nodes**, and 99–101 % of ideal when crossing node boundaries at a
fixed per-node layout. Efficiency depends strongly on how ranks and threads are
placed — see [Parallel Execution](../user-guide/reference/parallel.md).

---

## Code Dependencies

### Required libraries

| Library | Role | Source |
|---------|------|--------|
| [FLINT](https://github.com/MarcoGrossi92/FLINT) | Thermodynamic & chemical kinetics database | Release 2.1 or a later 2.x, fetched by the configure |
| [ORION](https://github.com/MarcoGrossi92/ORION) | Multi-format I/O — Tecplot, VTK, Plot3D | Release 2.1 or a later 2.x, fetched by the configure |
| [OSLO](https://github.com/MarcoGrossi92/OSLO) | Stiff ODE solver (chemistry integration) | Release 1.1 or a later 1.x, fetched by the configure |
| [FiNeR](https://github.com/szaghi/FiNeR) | INI configuration file parser | Submodule `lib/FiNeR`, v2.3.0 |

### Optional libraries

| Library | Role |
|---------|------|
| OpenMP | Shared-memory thread parallelism |
| MPI | Distributed-memory parallelism |
| SUNDIALS | Alternative stiff ODE integrator |
| Cantera | Extended thermochemistry back-end |
| TecIO | Binary Tecplot output |

### Build toolchain

| Tool | Minimum version |
|------|----------------|
| CMake | 3.23 |
| Fortran compiler | GNU gfortran 11+ or Intel ifx/ifort |
| C and C++ compilers | GCC and G++, or Intel icx and icpx: every configuration needs both |
| Python | 3.9+ (for validation scripts) |

---

## Documentation Guide

| Section | What you'll find |
|---------|-----------------|
| [**User Guide**](../user-guide/index.md) | Running simulations, configuring input files, boundary conditions, output |
| [**Input File Reference**](../user-guide/configure/index.md) | `input.ini` structure, all sections, auto-generated parameter registry |
| [**Theory Guide**](../theory/index.md) | Governing equations, numerical methods, turbulence and chemistry models |
| [**Verification & Validation**](../vv/index.md) | Worked examples validated against exact or reference solutions |
| [**Developer Guide**](../development/index.md) | Repository architecture, testing framework, contribution guidelines |
| [**About**](../about/index.md) | License, acknowledgements, and contributors |

---

## License

MOSE is free and open-source software released under the **[GNU General Public License v3.0](../about/license.md)** (GPL-3.0).

| Permission | |
|------------|-|
| :white_check_mark: Use freely | For any purpose, including commercial |
| :white_check_mark: Modify | Change the source code as needed |
| :white_check_mark: Distribute | Share original or modified versions |
| :white_check_mark: Patent grant | Contributors grant patent rights |
| :warning: Share-alike | Derivative works must use GPL-3.0 |
| :warning: Disclose source | Source code must be provided when distributing |

Full license text: [`LICENSE`](../about/license.md)
