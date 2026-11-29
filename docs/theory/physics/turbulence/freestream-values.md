# Freestream and Inlet Values

For the two-equation models the freestream/inlet values of $k$ and $\omega$
must be chosen consistently — the destruction of $k$ scales with $\omega$
($D_k = \beta^\ast\rho\,\omega\,k$), so an $\omega$ that is set too low
starves the $k$-equation of dissipation and lets $k$ grow without bound.
The recommended (NASA Turbulence-Modelling-Resource) freestream values are
built from a turbulence intensity $Tu$ and an eddy-to-molecular viscosity
ratio $\mu_t/\mu$:

$$
k_\infty = \tfrac{3}{2}\,\bigl(Tu\,U_\infty\bigr)^2, \qquad
\omega_\infty = \frac{\rho_\infty\,k_\infty}{\mu\,(\mu_t/\mu)}
             = \frac{k_\infty}{\nu_\infty\,(\mu_t/\mu)} .
$$

Typical verification values are $Tu \approx 0.04\%\!-\!1\%$ and
$\mu_t/\mu \approx 0.009\!-\!1$ (smaller $\mu_t/\mu$ ⇒ larger $\omega_\infty$
⇒ more near-wall dissipation and a more robust start-up).  The TMR SST
freestream used in the [SWBLI case](../../../vv/2D-swbli.md) is
$k_\infty = 9\times10^{-9}\,a_\infty^2$, $\omega_\infty = 10^{-6}\,a_\infty^2/\nu_\infty$
($\mu_t/\mu = 0.009$): at $p=4000$ Pa, $T=68.3$ K
($\rho_\infty=0.2041$ kg m⁻³, $a_\infty=165.7$ m s⁻¹,
$\nu_\infty=2.257\times10^{-5}$ m² s⁻¹ with Sutherland's law) this is
$k_\infty = 2.47\times10^{-4}$ m² s⁻², $\omega_\infty = 1216$ s⁻¹.
Values of $\omega_\infty$ orders of magnitude below the $\mu_t/\mu$ estimate are
a frequent cause of $k$ runaway.

**Specific and density-weighted values.**  The values above are specific, as TMR and
OpenFOAM give them; $\tilde\nu$ is the variable the Spalart–Allmaras model transports,
not the eddy viscosity $\mu_t = \rho\tilde\nu f_{v1}$.  MOSE solves for the
density-weighted variables $\rho\tilde\nu$, $\rho k$, $\rho\omega$: the specific values of an
inlet are multiplied by the density of the inlet state, and those of the initial condition by
the density of each cell.  The input keys and file variables are in
[Initial Conditions](../../../user-guide/reference/initial-conditions.md#required-variables).
