# Multicomponent Diffusion

A quiescent CH$_4$ / air mixture with a front of temperature and composition relaxes by
molecular transport alone. The case verifies the **species and energy fluxes** of the
mixture-averaged closure: the diffusion coefficient of each species, the correction of
the mass fluxes, the conductivity and the enthalpy carried by the species.

**Result:** MOSE converges with second order to an independent solution of the governing
equations, in temperature and in every mass fraction.

The [Unity-Lewis Diffusion](1D-diffusion.md) case has the same geometry and states, with
one diffusivity $\mu/\rho$ for all species. Its mass fluxes need no correction.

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
front — the key feature of this case (see below).

Laminar Navier–Stokes on 50, 100 and 200 cells, mixture-averaged diffusion and Wilke conductivity (the defaults). **Scheme**: HLLC, MUSCL with the Van Leer limiter.

## Governing equations

Each species has its own diffusion coefficient, and a correction makes the mass fluxes
sum to zero:

$$
D_k = \frac{1 - X_k}{\displaystyle\sum_{j \ne k} X_j / \mathcal{D}_{kj}}, \qquad
\mathbf{j}_k = -\rho D_k \nabla Y_k + Y_k \sum_{l} \rho D_l \nabla Y_l .
$$

The heat flux carries the enthalpy of the **same** fluxes $\mathbf{j}_k$:

$$
\mathbf{q} = -\kappa\,\nabla T + \sum_k h_k\,\mathbf{j}_k .
$$

Because $\sum_k \mathbf{j}_k = 0$, a constant added to every $h_k$ does not change
$\mathbf{q}$. With the uncorrected fluxes the heat flux would have an error of
$h\sum_l \rho D_l \nabla Y_l$, which depends on the reference state of the enthalpy. In the
initial front the uncorrected fluxes sum to up to 8.5 % of the largest of them.

See [Species Diffusion](../theory/physics/thermo/diffusion.md) for the closure.

## Reference solution

The reference integrates these equations at low Mach number, with the pressure $p(t)$
uniform in space. It shares the gas data with MOSE (the tables of $c_p$, $h$, $\mu$, $k$
and $\mathcal{D}_{kj}$, and Wilke's rule), and no discretisation: Fourier
pseudo-spectral in space, adaptive fifth-order Runge–Kutta in time.

Heat and species diffusion expand and contract the gas. The equation of state and the
energy equation give this dilatation:

$$
\nabla\!\cdot\mathbf{u} = S - \left(\frac{1}{p} - \frac{1}{\rho c_p T}\right)\frac{dp}{dt},
\qquad
S = \frac{-\nabla\!\cdot\mathbf{q} + \sum_k h_k \nabla\!\cdot\mathbf{j}_k}{\rho\,c_p\,T}
- \frac{W}{\rho}\sum_k \frac{\nabla\!\cdot\mathbf{j}_k}{W_k} .
$$

The box is closed: the mean of $\nabla\!\cdot\mathbf{u}$ is zero, which gives $dp/dt$.
The pressure falls by 84 Pa in the first 10 ms.

Two checks show that the reference is converged at 10 ms:

| Check | Result |
|---|---:|
| Largest difference of $T$ between 128 and 256 points | $2\times10^{-5}$ K |
| Relative change of the internal energy of the box, which the solver does not impose | $1\times10^{-8}$ |

## Results

### Grid convergence

RMS errors against the reference at 10 ms, when the front is steepest. The mean pressure
column is the difference between the means.

| Cells | $T$ [K] | Mean pressure [Pa] | $Y_{\mathrm{CH_4}}$ | $Y_{\mathrm{H_2O}}$ | $Y_{\mathrm{N_2}}$ | $Y_{\mathrm{O_2}}$ |
|---:|---:|---:|---:|---:|---:|---:|
| 50  | 2.16 | 2.44 | $5.01\times10^{-4}$ | $2.39\times10^{-4}$ | $3.88\times10^{-4}$ | $1.24\times10^{-4}$ |
| 100 | 0.634 | 0.41 | $1.44\times10^{-4}$ | $6.82\times10^{-5}$ | $1.11\times10^{-4}$ | $3.56\times10^{-5}$ |
| 200 | 0.169 | 0.06 | $3.80\times10^{-5}$ | $1.80\times10^{-5}$ | $2.95\times10^{-5}$ | $9.42\times10^{-6}$ |
| **Order, 100 to 200** | **1.91** | | **1.92** | **1.92** | **1.92** | **1.92** |

The test is sensitive to the enthalpy flux. With the uncorrected mass fluxes in the energy
equation, the order of $T$ is 1.24, its error on 200 cells is 0.34 K, and that of the
mean pressure is 0.69 Pa. The orders of the mass fractions are still 1.84 to 1.85: only the
temperature and the pressure reveal the error.

### Fluxes of one face

A unit check evaluates the flux of one face directly. To round-off:

- the mass fluxes sum to zero;
- the energy flux less the conduction is $-\sum_k h_k\,\mathbf{j}_k\cdot\mathbf{n}$;
- $10^7$ J/kg added to every $h_k$ changes no flux;
- for two species, $\mathbf{j}_1 = -\rho\,\mathcal{D}_{12}\nabla Y_1$, the exact binary law.

### Profiles

Profiles on 200 cells at 50, 100, 150 and 200 ms. Lines: MOSE. Circles: reference.

<figure>
  --8<-- "docs/vv/images/multicomp_T.svg"
</figure>

<figure>
  --8<-- "docs/vv/images/multicomp_CH4.svg"
</figure>

<figure>
  --8<-- "docs/vv/images/multicomp_N2.svg"
</figure>

Values in the cell next to the centre, and RMS error of $T$ over the domain:

| $t$ [ms] | $T$ (MOSE / reference) [K] | $Y_{\mathrm{CH_4}}$ | $Y_{\mathrm{N_2}}$ | RMS error of $T$ [K] |
|---:|---:|---:|---:|---:|
|  50 | 688.40 / 688.11 | 0.13434 / 0.13441 | 0.65493 / 0.65488 | 0.090 |
| 100 | 594.57 / 594.42 | 0.15487 / 0.15490 | 0.63847 / 0.63844 | 0.051 |
| 150 | 548.81 / 548.72 | 0.16491 / 0.16493 | 0.63038 / 0.63037 | 0.035 |
| 200 | 520.36 / 520.29 | 0.17115 / 0.17117 | 0.62536 / 0.62534 | 0.025 |

The error falls with time as the front spreads.

## Scope

The gas tables are common to MOSE and the reference: the case verifies the closure and its
discretisation, and does not validate the property data or the mixture-averaged model.
