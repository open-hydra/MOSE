# Time-Step Limits

The explicit scheme is stable only below a time step that depends on the cell. This page gives the local step of each cell, from the convective and diffusive limits set by `cfl` and `vnn`, and the global step. The proofs and the evidence for the limits are in [Derivation of the Limits](time-step-derivation.md).

## Local time step

Each cell $i$ gets a local time step that combines convection and diffusion in one additive rule
([8], §6 and §9.3; [5], eq. 26–28):

$$
\frac{1}{\Delta t_i} =
\frac{1}{\text{CFL}} \sum_{d=1}^{n_d} \Bigl( \bigl|\mathbf{v}\cdot\nabla\xi_d\bigr| + a\,\bigl|\nabla\xi_d\bigr| \Bigr)
\;+\; \frac{D_{\max}}{\text{VNN}} \sum_{d=1}^{n_d} \bigl|\nabla\xi_d\bigr|^2 ,
$$

where $\nabla\xi_d$ is the row $d$ of the cell metric (its modulus is the inverse of the width of the
cell across its faces of direction $d$), $n_d$ the number of computational directions (one cell in
$k$ gives $n_d = 2$), $a$ the speed of sound and $D_{\max}$ the largest diffusivity of the equations:

$$
D_{\max} = \max\!\left(
\frac{4}{3}\,\frac{\mu_\ell + \mu_t}{\rho},\;
\frac{k_\ell + \mu_t\,c_p/\text{Pr}_t}{\rho\,c_v},\;
D_s,\;
\frac{\mu_\ell + \rho\tilde\nu}{\sigma\,\rho}
\right).
$$

The conductivity acts on the internal energy $\rho c_v T$, so the energy diffusivity is
$\gamma\nu/\text{Pr} \approx 1.94\,\nu$ in air, larger than the momentum one; $D_s$ are the species
diffusivities (more than one species only); the last term enters with Spalart–Allmaras
($\sigma = 2/3$). The $k$ and $\omega$ diffusivities of SST and Wilcox 2006,
$(\mu_\ell + \sigma\mu_t)/\rho$ with $\sigma \le 1$, stay below the momentum one. Euler runs have
no diffusive term.

On a skewed 3-D cell the viscous rate carries an extra factor, at most 9/8
([Skewed cells in 3-D](time-step-derivation.md#skewed-cells-in-3-d)), and on the 2-D axisymmetric wedge a term $s_h$ is added
([The axisymmetric wedge](time-step-derivation.md#the-axisymmetric-wedge)).

The rule adds up the convective and the diffusive limits of the directions, as an explicit scheme without dimensional
splitting needs. Its constants are the stability limits of the time scheme:

| Scheme | real stability interval | CFL ≤, MUSCL, smooth flow | CFL ≤, first order (limiter at extrema and shocks) | VNN ≤ | CFL and VNN ≤ for positivity with the limiter (equal rectangular cells, smooth flow) |
|---|---|---|---|---|---|
| Heun | $[-2, 0]$ | 1 | 1 | 1/2 | 1/2 |
| SSP-RK3 | $[-2.5127, 0]$ | 1.17 | 1.25 | 0.62 | 1/2 |
| forward Euler | $[-2, 0]$ | unstable | 1 | 1/2 | 1/2 |

The limits are linear (von Neumann, smooth solutions). With the limiter, positivity is guaranteed only for smaller steps:
both CFL and VNN at most 1/2 in smooth flow (last column).

With moving shocks and Heun, keep CFL at 0.5–0.7; with strong shocks and RK3, keep CFL ≤ 0.8. The local step changes the path
of a steady run, not the steady solution it converges to.

With preconditioning, $|\mathbf{v}\cdot\nabla\xi_d| + a|\nabla\xi_d|$ is replaced by the preconditioned eigenvalue
$\bigl(u_n (1-\alpha) + c^\ast\bigr)|\nabla\xi_d|$, with $u_n$ the velocity normal to the $d$ faces,
$\alpha = \tfrac12(1 - U_r^2/a^2)$ and $c^\ast = \sqrt{\alpha^2 u_n^2 + U_r^2}$.

**Recommended values.** For time-accurate runs with moving shocks and RANS models: with RK3, CFL = 0.8 (the face Courant
numbers of the HLLC flux at a captured shock, [derived here](time-step-derivation.md#shocks-and-the-hllc-flux), stay within the
first-order limit of the scheme, which applies at the shock: 1.47 × 0.8 = 1.18 < 1.256) and VNN = 0.5, 20 % below the limit 0.628 of the scheme (up to that limit, for example at VNN = 0.6,
4.5 % below it, the linearised scheme is stable); with Heun, CFL from 0.5 to 0.7 and VNN = 0.4, below its limit 0.5.

The CFL number of a
run with local time steps, as a steady run, is a parameter of the pseudo-time, not a Courant number of the physical time: it is
not a value to carry to a time-accurate run.

!!! info "Going deeper"
    [Local Time Step: Derivation and Evidence](time-step-derivation.md) gives where the constants come from, the proof of the
    limits, the evidence next to the axis of a wedge, positivity with the limiter, and the Courant numbers at captured shocks.

## Global time step

In a time-accurate run all cells advance with the smallest local step:

$$
\Delta t = \min_i \Delta t_i .
$$

In time-accurate RANS runs the turbulence sources are explicit, and each local step also includes
a bound $\hat d_i$ of their stiffness, the derivative $d_i$ of the destruction terms, from the state of the cell at
the start of the step alone: $1/\Delta t_i$ gains the term $\hat d_i$, so that
$\Delta t\,d_i \le \Delta t\,\hat d_i \le 1$ and no stage makes $\tilde\nu$, $k$ or $\omega$ negative through their
destruction
([Turbulence](../../physics/turbulence/source-term-advance.md#time-accurate-runs-explicit-sources)), the Reynolds-stress model SSG/LRR included (its bound
leaves out the part of the return to isotropy that the production drives).

!!! tip "CFL ramp-up"

    The time step can be ramped linearly over the first $N$ iterations (no ramp by default): at
    iteration $n$ below $N$ the local step of every cell is multiplied by $n/N$, with $n$ the iteration number of
    the grid level (1 at its first iteration). This improves robustness when the initial
    condition is far from the solution, and a time-accurate start of a $k$–$\omega$ model
    far from the wall value of $\omega$ needs it
    ([Turbulence](../../physics/turbulence/source-term-advance.md#time-accurate-runs-explicit-sources)).

## References

[5] A. Arnone, M.-S. Liou, L. A. Povinelli, "Multigrid time-accurate integration of Navier–Stokes equations," NASA TM-106373 (ICOMP-93-37), 1993.

[8] W. Hundsdorfer, *Numerical Solution of Advection–Diffusion–Reaction Equations*, lecture notes, Thomas Stieltjes Institute, CWI, Amsterdam, 2000.
