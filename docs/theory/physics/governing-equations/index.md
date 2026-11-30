# Governing Equations

MOSE solves the compressible Navier–Stokes equations for a mixture of $N_s$ thermally perfect gases, in conservative form on structured multi-block grids. The Euler equations are the inviscid limit. This page writes down **every equation of the model once**. Each block ends with the page where it is detailed.

## The system in one line

$$
\frac{\partial \mathbf{U}}{\partial t}
+ \nabla\!\cdot\!\mathbf{F}^{c}(\mathbf{U})
= \nabla\!\cdot\!\mathbf{F}^{v}(\mathbf{U})
+ \mathbf{S}
$$

| Symbol | Meaning | Page |
|---|---|---|
| $\mathbf{U}$ | Conservative variables: species densities, momentum, total energy, turbulence variables | [State variables](state-variables.md) |
| $\mathbf{F}^{c}$ | Convective flux | [Fluxes](fluxes.md#convective-fluxes) |
| $\mathbf{F}^{v}$ | Viscous (diffusive) flux | [Fluxes](fluxes.md#viscous-fluxes) |
| $\mathbf{S}$ | Sources: chemistry, rotating frame, turbulence | [Section 3](#3-source-terms) and [Section 4](#4-turbulence) below |

The rest of this page is that equation written component by component.

## 1. Conservation laws

With $\rho_s$ the partial density of species $s$, $\rho=\sum_s\rho_s$, $Y_s=\rho_s/\rho$, $\mathbf{v}$ the velocity, $p$ the pressure, $e$ the specific internal energy, $h$ the specific enthalpy, and

$$
E_0 = e + \tfrac12|\mathbf{v}|^2, \qquad H_0 = h + \tfrac12|\mathbf{v}|^2 = E_0 + \frac{p}{\rho},
$$

the laws are:

| | Equation |
|---|---|
| **Species** ($s=1,\dots,N_s$) | $\displaystyle \frac{\partial\rho_s}{\partial t} + \nabla\!\cdot\!(\rho_s\mathbf{v}) = -\nabla\!\cdot\!\mathbf{j}_s + \dot\omega_s$ |
| **Mass** | $\displaystyle \frac{\partial\rho}{\partial t} + \nabla\!\cdot\!(\rho\mathbf{v}) = 0$ |
| **Momentum** | $\displaystyle \frac{\partial(\rho\mathbf{v})}{\partial t} + \nabla\!\cdot\!(\rho\mathbf{v}\otimes\mathbf{v} + p\,\mathbf{I}) = \nabla\!\cdot\!\boldsymbol\tau$ |
| **Energy** | $\displaystyle \frac{\partial(\rho E_0)}{\partial t} + \nabla\!\cdot\!(\rho H_0\mathbf{v}) = \nabla\!\cdot\!(\boldsymbol\tau\!\cdot\!\mathbf{v}) - \nabla\!\cdot\!\mathbf{q} - \nabla\!\cdot\!\Bigl(\sum_s h_s\mathbf{j}_s\Bigr)$ |

Mass is the sum of the species equations: the diffusive fluxes sum to zero, $\sum_s\mathbf{j}_s=0$, and reactions conserve mass, $\sum_s\dot\omega_s=0$. The viscous stress $\boldsymbol\tau$, the heat flux $\mathbf{q}$ and the species flux $\mathbf{j}_s$ are closed in the next section. The energy equation carries three viscous terms: the work of the stress, heat conduction, and the enthalpy carried by species diffusion.

## 2. Closure of the gas

| Quantity | Relation | Detailed in |
|---|---|---|
| Equation of state | $p = \rho R_\text{mix}T$, with $R_\text{mix}=\sum_s Y_sR_s$ | [Thermodynamics](../thermo/index.md) |
| Enthalpy | $h=\sum_s Y_s h_s(T)$, $\;e = h - p/\rho$ | [Thermodynamics](../thermo/index.md) |
| Viscous stress | $\tau_{ij}=\mu\bigl(\partial_j v_i+\partial_i v_j\bigr)-\tfrac23\mu(\nabla\!\cdot\!\mathbf{v})\delta_{ij}$ | [Fluxes](fluxes.md#stress-tensor) |
| Heat flux | $\mathbf{q}=-\kappa\nabla T$ | [Fluxes](fluxes.md#heat-conduction) |
| Species flux | $\mathbf{j}_s=-\rho D_s\nabla Y_s$, corrected so that $\sum_s\mathbf{j}_s=0$ | [Fluxes](fluxes.md#species-diffusion) |

The effective coefficients add a turbulent part to the laminar one:

$$
\mu = \mu_\ell + \mu_t, \qquad
\kappa = k_\ell + \frac{\mu_t\,c_p}{\text{Pr}_t}, \qquad
D_s = D_s^{\ell} + \frac{\mu_t}{\rho\,\text{Sc}_t}.
$$

The laminar parts come from the species data of the phase:

| Coefficient | Model | Detailed in |
|---|---|---|
| $\mu_\ell$ | Wilke mixing rule | [Viscosity and conductivity](../thermo/transport.md) |
| $k_\ell$ | Wilke mixing rule, or $\mu_\ell c_p/\text{Pr}_\ell$ for a constant Prandtl number | [Viscosity and conductivity](../thermo/transport.md) |
| $D_s^\ell$ | $\mu_\ell/(\rho\,\text{Sc})$ for a constant Schmidt number, or the Curtiss–Hirschfelder mixture-averaged rule | [Species diffusion](../thermo/diffusion.md) |

## 3. Source terms

### Chemistry

The mass production rate of species $s$ is

$$
\dot\omega_s = M_s\sum_{r=1}^{N_r}\nu_{s,r}\,R_r ,
$$

with $M_s$ the molar mass, $\nu_{s,r}$ the net stoichiometric coefficient and $R_r$ the rate of progress of reaction $r$. The rates are Arrhenius, three-body, Lindemann or Troe ([Finite-rate kinetics](../chemistry/finite-rate.md)). With equilibrium chemistry the composition is instead the one of maximum entropy at constant internal energy and volume ([Chemical equilibrium](../chemistry/equilibrium.md)). The source is advanced by [Strang splitting](../../numerics/time/splitting.md).

### Rotating frame

In a frame that turns with the constant angular velocity $\boldsymbol\Omega$, $\Omega=|\boldsymbol\Omega|$, the stored velocity $\mathbf{w}$ is the relative one, the continuity and species equations keep their form, and the momentum and energy equations gain

$$
\mathbf{S}_\text{mom} = -2\rho\,(\boldsymbol\Omega\times\mathbf{w}) + \rho\,\Omega^2\,\mathbf{r}_\perp ,
\qquad
S_E = \mathbf{w}\cdot\bigl(\rho\,\Omega^2\,\mathbf{r}_\perp\bigr),
$$

with $\mathbf{r}_\perp$ the position vector perpendicular to the axis. The Coriolis force does no work. Details, and the changes to the turbulence closures, in [Rotating Frame](../rotating-frame.md).

### Soot and passive scalar

Under development: no validated model, no test. See [State variables](state-variables.md).

## 4. Turbulence

The eddy-viscosity models enter the equations above through $\mu_t$ (in $\mu$, $\kappa$, $D_s$) and the Boussinesq stress

$$
\tau_{ij}^R = 2\,\mu_t\bigl(S_{ij} - \tfrac13\,\nabla\!\cdot\!\mathbf{v}\,\delta_{ij}\bigr) - \tfrac23\,\rho\,k\,\delta_{ij},
$$

where the last term is kept only with the [energy coupling](../turbulence/energy-coupling.md). Each model adds transport equations for its own variables:

=== "Spalart–Allmaras"

    One equation for the modified viscosity $\tilde\nu$, with $\mu_t=\rho\tilde\nu f_{v1}$:

    $$
    \frac{\partial(\rho\tilde\nu)}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,\tilde\nu)
    = c_{b1}\,\tilde{S}\,\rho\tilde\nu
    + \frac{1}{\sigma}\Bigl[
      \nabla\!\cdot\!\bigl((\mu + \rho\tilde\nu)\,\nabla\tilde\nu\bigr)
      + c_{b2}\,\rho\,|\nabla\tilde\nu|^2
      - (\nu + \tilde\nu)\,\nabla\rho\cdot\nabla\tilde\nu
    \Bigr]
    - c_{w1}\,f_w\,\rho\!\left(\frac{\tilde\nu}{y}\right)^{\!2}
    $$

    Closure functions, constants and wall values: [Spalart–Allmaras](../turbulence/spalart-allmaras.md).

=== "Menter SST"

    Two equations for $k$ and $\omega$, with $\mu_t=\rho k a_1/\max(a_1\omega,\,S F_2)$:

    $$
    \frac{\partial(\rho k)}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,k)
    = P_k - \beta^\ast\,\rho\,\omega\,k
    + \nabla\!\cdot\!\bigl[(\mu + \sigma_{k}\,\mu_t)\,\nabla k\bigr]
    $$

    $$
    \frac{\partial(\rho\omega)}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,\omega)
    = \frac{\gamma\,\rho}{\mu_t}\,P_k - \beta\,\rho\,\omega^2
    + \nabla\!\cdot\!\bigl[(\mu + \sigma_{\omega}\,\mu_t)\,\nabla\omega\bigr]
    + 2(1 - F_1)\,\frac{\rho\,\sigma_{\omega 2}}{\omega}\,\nabla k\!\cdot\!\nabla\omega
    $$

    with $P_k=\min(\mu_t S^2,\,10\beta^\ast\rho\omega k)$ and every coefficient blended as $\phi=F_1\phi_1+(1-F_1)\phi_2$. Constants and blending functions: [Menter SST](../turbulence/sst.md).

=== "Wilcox 2006"

    Two equations for $k$ and $\omega$, with $\mu_t=\rho k/\hat\omega$ and $P=\tau_{ij}\,\partial u_i/\partial x_j$:

    $$
    \frac{\partial(\rho k)}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,k)
    = P_k - \beta^\ast\rho\,\omega\,k
    + \nabla\!\cdot\!\Bigl[\Bigl(\mu + \sigma_k\frac{\rho k}{\omega}\Bigr)\nabla k\Bigr]
    $$

    $$
    \frac{\partial(\rho\omega)}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,\omega)
    = \gamma\,\frac{\omega}{k}\,P - \beta\,\rho\,\omega^2
    + \nabla\!\cdot\!\Bigl[\Bigl(\mu + \sigma_\omega\frac{\rho k}{\omega}\Bigr)\nabla\omega\Bigr]
    + \sigma_d\,\frac{\rho}{\omega}\,\max\!\bigl(\nabla k\!\cdot\!\nabla\omega,\,0\bigr)
    $$

    with $P_k=\min(P,\,20\beta^\ast\rho\omega k)$ in the $k$ equation only, and $\beta=\beta_0 f_\beta$. Constants and corrections: [Wilcox 2006](../turbulence/wilcox-2006.md).

=== "SSG/LRR-ω"

    No Boussinesq hypothesis: the six Reynolds stresses $\rho R_{ij}$ and $\omega$ are transported, seven equations in all, with $k=\tfrac12R_{ii}$ and $\varepsilon=C_\mu k\omega$:

    $$
    \frac{\partial(\rho R_{ij})}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,R_{ij})
    = \rho P_{ij} + \rho\,\Pi_{ij} - \rho\,\varepsilon_{ij} + \rho D_{ij}
    $$

    $$
    \frac{\partial(\rho\omega)}{\partial t}
    + \nabla\!\cdot\!(\rho\,\mathbf{v}\,\omega)
    = \alpha_\omega\,\frac{\omega}{k}\,\frac{\rho P_{kk}}{2} - \beta_\omega\,\rho\,\omega^2
    + \nabla\!\cdot\!\Bigl[\Bigl(\mu + \sigma_\omega\frac{\rho k}{\omega}\Bigr)\nabla\omega\Bigr]
    + \sigma_d\,\frac{\rho}{\omega}\,\max\!\bigl(\nabla k\!\cdot\!\nabla\omega,\;0\bigr)
    $$

    The stress in the momentum and energy equations is $\tau_{ij}=2\mu\bigl(S_{ij}-\tfrac13\nabla\!\cdot\!\mathbf{v}\,\delta_{ij}\bigr)-\rho R_{ij}$. The pressure–strain model $\Pi_{ij}$, the diffusion $D_{ij}$ and the constants: [SSG/LRR-ω](../turbulence/ssg-lrr.md).

Options that modify these equations:

| Option | Applies to | Page |
|---|---|---|
| Compressibility correction, rotation and rotation-curvature corrections | SA | [SA variants](../turbulence/sa-variants.md) |
| Compressible production, dilatation dissipation, rotation-curvature correction | SST | [SST variants](../turbulence/sst-variants.md) |
| Coupling of $k$ with the mean-flow energy | SST, Wilcox 2006 (always on for SSG/LRR) | [Energy coupling](../turbulence/energy-coupling.md) |

The values to give the turbulence variables at an inlet are in [Freestream values](../turbulence/freestream-values.md).

## 5. Boundaries and surfaces

| Boundary | What it imposes | Page |
|---|---|---|
| Outlet, inlet at total conditions, choked nozzle | The state of the boundary face | [Inlet, outlet and nozzle states](../../numerics/boundaries/inlets-outlets.md) |
| Viscous wall, extrapolation face | The two ghost layers behind the face | [Ghost cells](../../numerics/boundaries/ghost-cells.md) |
| Melting, pyrolysing, burning or reacting wall | Surface mass, species and energy fluxes, from $q_\text{cond}+q_\text{rad}=q_\text{surf}$ | [Gas–Surface Interaction](../gsi/index.md) |

## 6. Geometry

The equations are integrated in 3-D, also on the axisymmetric wedge, with no axisymmetric source terms: the pressure and centrifugal terms come from the fluxes of the two faces of the wedge ([Wedge and sector](../../numerics/spatial/wedge.md)).

## Where to next

The discretisation of these equations starts at [Spatial Discretization](../../numerics/spatial/index.md); their time advance at [Time Integration](../../numerics/time/index.md).
