# Unity-Lewis Diffusion

A quiescent CH$_4$ / air mixture with a front of temperature and composition relaxes by
molecular transport alone. With $Sc = Pr = 1$ the Lewis number is 1: heat and every species
diffuse with the same coefficient $\mu/\rho$. The case verifies the **viscosity of the
mixture, the species fluxes, the conductivity and the enthalpy carried by the species**.

**Result:** MOSE converges with second order to an independent solution of the governing
equations, in temperature and in every mass fraction.

The [Multicomponent Diffusion](1D-multicomponent-diffusion.md) case has the same geometry
and states, with a diffusion coefficient for each species.

---

## Problem setup

A periodic domain of length $L = 0.05$ m at uniform initial pressure $p_0 = 101325$ Pa and
zero velocity. The initial temperature and species mass fractions follow a smooth
Gaussian front between an **oxidizer** state at the domain centre and a **fuel**
state in the far field,

$$
\phi(x) = \phi_0 + (\phi_f - \phi_0)\,f(x), \qquad
f(x) = 1 - \exp\!\left[-\frac{(x - x_0)^2}{d^2}\right],
$$

with $x_0 = 25\times10^{-3}$ m and $d = 2.5\times10^{-3}$ m. Subscript $0$ denotes
the oxidizer side ($f=0$ at the centre), subscript $f$ the fuel side
($f\to 1$ far field).

| State | $T$ [K] | $Y_{\mathrm{CH_4}}$ | $Y_{\mathrm{H_2O}}$ | $Y_{\mathrm{N_2}}$ | $Y_{\mathrm{O_2}}$ |
|---|---:|---:|---:|---:|---:|
| Oxidizer (centre, $f=0$) | 1350 | 0.000 | 0.100 | 0.758 | 0.142 |
| Fuel (far field, $f=1$)  |  320 | 0.214 | 0.000 | 0.591 | 0.195 |

Density follows from the ideal-gas EoS, $\rho = p\,W_{\rm mix}/(R_u T)$ with
$1/W_{\rm mix} = \sum_k Y_k/W_k$, and partial densities $\rho_k = Y_k\rho$. The
$\sim\!4{:}1$ temperature ratio gives a $\sim\!4{:}1$ density ratio across the
front, so the gas expands and contracts as heat diffuses.

Laminar Navier–Stokes on 50, 100 and 200 cells, $Sc = Pr = 1$. **Scheme**: HLLC, MUSCL with the Van Leer limiter.

## Governing equations

The closure sets the diffusion coefficient and the conductivity from the mixture viscosity
$\mu$ (Wilke's rule), with $Sc = Pr = 1$:

$$
D_k = \frac{\mu}{\rho\,Sc} = \frac{\mu}{\rho}, \qquad
\kappa = \frac{\mu\,c_p}{Pr} = \mu\,c_p .
$$

All species share one coefficient, so the mass fluxes $\mathbf{j}_k = -\mu\nabla Y_k$ sum to
zero without a correction. The heat flux becomes a gradient of the enthalpy:

$$
\mathbf{q} = -\kappa\,\nabla T + \sum_k h_k\,\mathbf{j}_k = -\mu\,\nabla h .
$$

This takes both parts of $\mathbf{q}$, the conduction and the enthalpy carried by the
species.

## Reference solution

The reference is the solver of the
[Multicomponent Diffusion](1D-multicomponent-diffusion.md#reference-solution) case, with
this closure: low Mach number, Fourier pseudo-spectral in space, adaptive fifth-order
Runge–Kutta in time. It shares the gas data with MOSE, and no discretisation. It
evaluates the conduction and the species enthalpy separately and does not use
$\mathbf{q} = -\mu\nabla h$.

The box is closed, so its pressure changes: it falls by 98 Pa in the first 10 ms.

Two checks show that the reference is converged at 10 ms:

| Check | Result |
|---|---:|
| Largest difference of $T$ between 128 and 256 points | $2\times10^{-5}$ K |
| Relative change of the internal energy of the box, which the solver does not impose | $1.5\times10^{-8}$ |

## Results

### Grid convergence

RMS errors against the reference at 10 ms, when the front is steepest. The mean pressure
column is the difference between the means.

| Cells | $T$ [K] | Mean pressure [Pa] | $Y_{\mathrm{CH_4}}$ | $Y_{\mathrm{H_2O}}$ | $Y_{\mathrm{N_2}}$ | $Y_{\mathrm{O_2}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 50  | 2.17 | 3.68 | $5.03\times10^{-4}$ | $2.35\times10^{-4}$ | $3.93\times10^{-4}$ | $1.25\times10^{-4}$ |
| 100 | 0.638 | 0.80 | $1.44\times10^{-4}$ | $6.70\times10^{-5}$ | $1.12\times10^{-4}$ | $3.56\times10^{-5}$ |
| 200 | 0.170 | 0.17 | $3.79\times10^{-5}$ | $1.77\times10^{-5}$ | $2.96\times10^{-5}$ | $9.38\times10^{-6}$ |
| **Order, 100 to 200** | **1.91** | | **1.92** | **1.92** | **1.92** | **1.92** |

The test detects an error of 2 % in either coefficient. These are MOSE runs with one number
changed, against the reference with $Sc = Pr = 1$:

| MOSE run | Order of $T$ | Order of $Y_k$ | Error of $T$, 200 cells [K] | Error of the mean pressure, 200 cells [Pa] |
|---|---:|---:|---:|---:|
| $Sc = Pr = 1$ | 1.91 | 1.92 | 0.17 | 0.17 |
| $Sc = 1.02$ | 1.78 | 0.65–0.66 | 0.19 | 2.74 |
| $Pr = 1.02$ | 0.59 | 1.27–1.28 | 0.90 | −2.66 |

### Profiles

Profiles on 200 cells at 50, 100, 150 and 200 ms. Lines: MOSE. Circles: reference.

<figure>
  --8<-- "docs/vv/images/diffusion_T.svg"
</figure>

<figure>
  --8<-- "docs/vv/images/diffusion_CH4.svg"
</figure>

<figure>
  --8<-- "docs/vv/images/diffusion_N2.svg"
</figure>

Values in the cell next to the centre, and RMS error of $T$ over the domain:

| $t$ [ms] | $T$ (MOSE / reference) [K] | $Y_{\mathrm{CH_4}}$ | $Y_{\mathrm{N_2}}$ | RMS error of $T$ [K] |
|---:|---:|---:|---:|---:|
|  50 | 745.09 / 744.72 | 0.12267 / 0.12275 | 0.66227 / 0.66221 | 0.111 |
| 100 | 641.39 / 641.18 | 0.14528 / 0.14533 | 0.64463 / 0.64459 | 0.068 |
| 150 | 589.39 / 589.25 | 0.15666 / 0.15669 | 0.63575 / 0.63573 | 0.049 |
| 200 | 556.60 / 556.49 | 0.16381 / 0.16383 | 0.63017 / 0.63015 | 0.037 |

The error falls with time as the front spreads.

## Scope

The gas tables are common to MOSE and the reference: the case verifies the closure and its
discretisation, and does not validate the property data or the assumption $Le = 1$.
