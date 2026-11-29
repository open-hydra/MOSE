# Implicit Residual Smoothing (IRS)

IRS increases the effective CFL limit of the explicit RK scheme by
smoothing the residual with a Laplacian operator before the state
update.

## Smoothing equation

In each coordinate direction $d$ the smoothed residual $\mathbf{R}^\ast$
satisfies, with the smoothing coefficient $\varepsilon$,

$$
\mathbf{R}^\ast_i =
\frac{\mathbf{R}_i
  + \varepsilon\,(\mathbf{R}^\ast_{i-1} + \mathbf{R}^\ast_{i+1})}
{1 + 2\varepsilon}
$$

This implicit tridiagonal system is approximated with **2 Jacobi
sweeps**, which is sufficient for practical convergence.

## Acceleration effect

The smoothing amplifies the stable CFL limit by approximately
$1 + 2\varepsilon$. The cases of the repository that use IRS take
$\varepsilon = 0.5$ (0.3 in the frozen rocket nozzle).

## Steady runs only

The smoothed residual is not the residual of the space discretization, so a
run with IRS does not follow the transient of the discretized equations: IRS
accelerates the convergence of steady (pseudo-time) runs, and MOSE applies it to
steady runs only. In unsteady computations residual smoothing
belongs to the pseudo-time iterations of dual time stepping [5], which MOSE
does not implement.

The change does not vanish as $\Delta t \to 0$: the smoothing turns the
semi-discrete system into $(I - \varepsilon\,\delta^2)\,d\mathbf{U}/dt =
-\mathbf{R}/V$ in each direction, which slows a Fourier mode of wavenumber
$k$ by the factor $1 + 4\varepsilon\sin^2(k\Delta x/2)$: a change of order
$\varepsilon (k\Delta x)^2$ for well-resolved waves and of order one at
discontinuities. Residual smoothing has also been used in time-accurate
computations with a constant time step: Jorgenson and Chima raised the step
limit of a four-stage Runge–Kutta scheme by a factor of six, with negligible
differences in the unsteady results of periodic rotor–stator flows [6]; MOSE
refuses it because its time-accurate targets include moving shocks.

## Implementation

1. Extrapolate residuals to ghost cells (boundary conditions)
2. For each of the three coordinate directions:
    - Perform 2 Jacobi iterations of the 3-point stencil
    - Pass the smoothed residual to the next direction
3. Use the smoothed residual in the RK stage

By default only the flow residuals (species, momentum, energy) are
smoothed; the turbulence equations then advance with the same local time
step without smoothing, and above the explicit limit they become the
unstable part. Optionally every residual (turbulence, soot and passive
scalars too) is smoothed in the same way. That suits Spalart–Allmaras: the
k-omega models diverge with it (the SST and Wilcox 2006 flat plates of the
tests at $\varepsilon = 0.5$).
Smoothing changes the path to the steady state, not the steady state
itself (a zero residual stays zero).

## References

[5] A. Arnone, M.-S. Liou, L. A. Povinelli, "Multigrid time-accurate integration of Navier–Stokes equations," NASA TM-106373 (ICOMP-93-37), 1993.

[6] P. C. E. Jorgenson, R. V. Chima, "An unconditionally stable Runge–Kutta method for unsteady flows," NASA TM-101347, 1989.
