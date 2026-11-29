# State Variables and Conversions

The flow state is described by two complementary representations: **primitive variables**
used for physical interpretation and I/O, and **conservative variables** for the temporal
integration and flux evaluation in the solver.

## Primitive variables

The primitive state vector is

$$
\mathbf{P} = [\rho_1, \rho_2, \ldots, \rho_{N_s}, u, v, w, p, f_\text{soot}, f_\text{pass}, \mathbf{q}_\text{rans}]
$$

where the components are:

| Component | Symbol | Description |
|:-----------:|:------:|----------|
| Species densities | $\rho_s$ ($s=1,\ldots,N_s$) | Partial mass density of each species |
| Velocity | $u, v, w$ | Cartesian velocity components |
| Pressure | $p$ | Thermodynamic pressure |
| Soot variable | $f_\text{soot}$ | Soot volume fraction or total soot density (optional, under development) |
| Passive scalar | $f_\text{pass}$ | Inert tracer field for mixing studies (optional, under development) |
| RANS variables | $\mathbf{q}_\text{rans}$ | Turbulence model variables (optional) |

!!! warning "Under development"
    The soot and passive-scalar transport is under development. The soot models are not validated and no test covers
    them; passive scalars have no input key yet.

**Soot Model Variables (if active):**
  
- $f_\text{soot} = \rho_\text{soot} / \rho$: volume fraction of soot particles  
- Additional soot moments or precursor scalars may be tracked

**RANS Model Variables (if active):**
  
- **Spalart–Allmaras**: $\tilde{\nu}$ (modified eddy viscosity)  
- **$k$–$\omega$ (SST)**: $k$ (turbulent kinetic energy), $\omega$ (specific dissipation rate)  

## Conservative variables

Conservation laws require the flux-divergence form, which motivates the conservative
variable vector:

$$
\mathbf{U} = [\rho_1, \rho_2, \ldots, \rho_{N_s}, \rho\,u, \rho\,v, \rho\,w, \rho\,E_0, f_\text{soot}, f_\text{pass}, \mathbf{q}_\text{rans}]
$$

where the first $N_s + 4$ components correspond to mass-momentum-energy conservation:

$$
\rho = \sum_{s=1}^{N_s} \rho_s \quad \text{(total density)}
$$

$$
E_0 = e + \frac{1}{2}(u^2 + v^2 + w^2) \quad \text{(total specific energy)}
$$

$$
e = h - \frac{p}{\rho} \quad \text{(internal specific energy)}
$$

The mixture specific enthalpy is computed as a mass-fraction-weighted sum:

$$
h = \sum_{s=1}^{N_s} Y_s\, h_s(T), \quad Y_s = \frac{\rho_s}{\rho}
$$

where species enthalpies $h_s(T)$ are obtained from NASA polynomial correlations
(see [Thermodynamic and Transport Properties](../thermo/index.md)).

**Passive and Turbulence Variables:**

Soot, passive scalars, and RANS variables do not enter the energy equation
or equation of state. They are advected with the bulk flow and obey scalar transport equations with their own source terms.

## Transformation between conservative and primitive variables

Forward transformation ($\mathbf{P} \to \mathbf{U}$): Given primitive variables, the transformation is straightforward: species densities remain unchanged, and the conservative energy is computed by combining internal energy with kinetic energy.

Inverse transformation ($\mathbf{U} \to \mathbf{P}$): Recovering primitive variables from conservative ones requires solving for temperature implicitly, since the ideal-gas law couples pressure, density, and temperature through the equation of state. The algorithm employs Newton–Raphson iteration:

1. Extract densities and momentum:  
   $\rho_s = U_s$ for each species; $\rho = \sum_s \rho_s$  
   
2. Recover velocity:  
   $(u, v, w) = (U_u, U_v, U_w) / \rho$
   
3. Compute specific internal energy:  
   $e = \frac{U_E}{\rho} - \frac{1}{2}(u^2 + v^2 + w^2)$
   
4. Solve for temperature iteratively:  
   Newton–Raphson iterations with the implicit relation:
   $$T^{(k+1)} = T^{(k)} + \frac{e - e(T^{(k)})}{c_v(T^{(k)})}$$
   where $e(T)$ and $c_v(T)$ are from NASA polynomial fits.  
   Iterate until $|e(T^{(k)}) - e| < 10^{-6}\,|e|$, with at most 20 iterations.
   
5. Compute pressure:  
   From the ideal-gas equation of state,
   $$p = \rho\, R_\text{mix}\, T$$
   where $R_\text{mix} = \sum_s Y_s\, R_s$ is the mixture gas constant (mass-fraction-weighted).
