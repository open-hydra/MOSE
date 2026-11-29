# Coupling of k with the Mean-Flow Energy

The compressible RANS equations [11] carry the turbulent kinetic energy in two
places: the total energy, $E = e + \tfrac12 u_iu_i + k$, and the Boussinesq
Reynolds stress,
$\tau_{ij} = 2\mu_t\bigl(S_{ij} - \tfrac13\nabla\!\cdot\!\mathbf{v}\,\delta_{ij}\bigr) - \tfrac23\rho k\,\delta_{ij}$.
By default MOSE drops both (the TMR "m"/"e" variants): its energy is that of the
mean flow, $E_m = e + \tfrac12 u_iu_i$, and the $-\tfrac23\rho k$ term is not in
the stress.  With the energy coupling (two-equation models: SST and
Wilcox 2006) MOSE keeps both:

- the stress of the momentum and energy equations includes
  $-\tfrac23\rho k\,\delta_{ij}$, so it also enters the work term
  $\nabla\!\cdot\!(\boldsymbol{\tau}\cdot\mathbf{v})$ of the energy equation;
- the mean-flow energy gives up what the turbulence receives,

$$
\frac{\partial(\rho E_m)}{\partial t} + \dots = \dots - \bigl(P_k - \beta^\ast\rho\,\omega\,k\bigr),
$$

with the same source as the $k$ equation, so $E_m + k$ is conserved.  In steady
runs the [point-implicit](source-term-advance.md#steady-runs-point-implicit-factor) factor treats the
energy and $k$ equations as one system: the two increments add up to that of the
fluxes of $E_m + k$ at every stage, and the steady state does not depend on the
time step.  This is the total-energy form of TMR [11] and Wilcox [4] written for
$E_m$: subtracting the $k$ equation from the equation for $E = E_m + k$ leaves
exactly this sink, and the diffusion of $k$ in the two equations cancels.

The
pressure follows from $e = E_m - \tfrac12 u_iu_i$, MOSE's conserved energy being
$E_m$ in either case: for an ideal gas this is TMR's
$p = (\gamma-1)\,\rho\,(E - \tfrac12 u_iu_i - k)$.  TMR notes that the $k$
terms are sometimes dropped "for non-supersonic speed flows"; they matter where
$k$ is not small against the kinetic energy of the mean flow.
With the default, MOSE leaves $k$ out of the energy and the pressure of the
fluxes, as OpenFOAM-dev does: its compressible solvers carry the kinetic energy
of the mean flow, $\tfrac12|\mathbf{U}|^2$, and no $k$ (OpenFOAM-dev, commit
10f026fd, `applications/modules/shockFluid/thermophysicalPredictor.C` and
`applications/modules/fluid/thermophysicalPredictor.C`).

The $-\tfrac23\rho k\,\delta_{ij}$ part of the stress is a pressure in all but
name, and is applied wherever the pressure is: besides the interior faces, on the
inflow, outflow and extrapolation faces (from the boundary cell) and, on an
axisymmetric mesh, on the two side faces of the wedge, where it adds
$\tfrac23\rho k$ to the pressure in the radial momentum balance.  At a wall
$k = 0$ and the term vanishes.

## References

[4] D. C. Wilcox, *Turbulence Modeling for CFD*, 3rd ed., DCW Industries, 2006.

[11] NASA Langley Turbulence Modeling Resource, "Implementing turbulence models into the compressible RANS equations," <https://tmbwg.github.io/turbmodels/implementrans.html>.
