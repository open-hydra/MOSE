# Choosing the time step: `cfl` and `vnn`

How large a step MOSE takes, and how to choose `cfl` and `vnn` for your scheme. The keys are in `[MOSE-Numerics]`.

The defaults are `cfl = 0.5` and `vnn = 0.3`; `cfl-rise-threshold` (default 0) sets the CFL ramp. All three are *taken* during the run.

## Suggested values

- `RK3`: `cfl = 0.8` (above the guaranteed 0.5) and `vnn = 0.5`.
- `RK2` (Heun): `cfl = 0.5` with moving shocks, up to `cfl = 0.7` where the flow is smooth, and `vnn = 0.4`. Never `cfl` ≥ 0.95 or `vnn` ≥ 0.5.
- In a viscous time-accurate run, raise `vnn` within the limits of the table before `cfl`.
- With the multirate integrator, `cfl` above 1 or (Navier–Stokes) `vnn` above 0.5 is rejected at set-up and at every reading. See [Multirate limits](multirate.md#limits-on-cfl-and-vnn). The values suggested above stay suggestions.

## Stability limits

These are the stability limits of the linearised schemes (MUSCL with upwind fluxes, central diffusion). The additive rule stays stable for any `cfl` and `vnn` up to these values:

| `time-scheme` | `cfl` ≤ | `vnn` ≤ |
|---|---|---|
| `RK2` (Heun) | 1 | 0.5 |
| `RK3` | 1.17 | 0.62 |
| `euler` | 1 with `first-order` reconstruction (unstable with `MUSCL`) | 0.5 |

The `vnn` limits are sharp: a run a little beyond them blows up.

## Positivity

The limits above are linear limits. With the limiter, positivity (a maximum principle; the scheme is not TVD in more than one dimension) is guaranteed only up to `cfl = 0.5` and `vnn = 0.5`, with Heun and with RK3 ([theory](../../theory/numerics/time/time-step.md#local-time-step)). The transport then keeps the turbulence variables, and with `integration-variables = cons` (the default) the species, non-negative on any mesh, provided:

- every limiter but `vanalbada` is used;
- there is no implicit residual smoothing (`irs`, which mixes the updates of neighbouring cells);
- the Courant number of the flow leaving each cell is at most 1/2, which `cfl = 0.5` gives in smooth flow.

The bound is lower in the first cell next to a wall, and positivity is not guaranteed next to faces whose ghost cells extrapolate the cells (types `408` and `502` in its mode 1).

## How the step is set

Each cell takes the largest explicit step that keeps it stable, from one rule ([theory](../../theory/numerics/time/time-step.md)):

- `cfl` is the Courant number of the **sum over the directions** of the convective spectral radii, $|\mathbf{v}\cdot\nabla\xi_d| + a|\nabla\xi_d|$, measured on the width of the cell across its faces.
- `vnn` is the diffusion number of the **largest diffusivity** of the equations, also summed over the directions: in air the energy one, $\gamma\nu/\text{Pr} \approx 1.94\,\nu$; with Spalart–Allmaras also $(\nu + \tilde\nu)/\sigma$.
- The convective and the diffusive rates **add up**: a cell where both matter gets a step smaller than either limit alone.
- In time-accurate RANS runs the stiffness of the turbulence sources adds up as well, with no parameter. Near walls, where the destruction of $k$, $\omega$ or $\tilde\nu$ is fast, the step can be smaller than the convective and diffusive limits ([theory](../../theory/physics/turbulence/source-term-advance.md#time-accurate-runs-explicit-sources)).
- With SST or Wilcox 2006, a time-accurate start far from the wall value of $\omega$ (100 times or more below it, in wall cells where diffusion sets the step) needs the CFL ramp `cfl-rise-threshold`. Without it the first step can make $\omega$ negative.
