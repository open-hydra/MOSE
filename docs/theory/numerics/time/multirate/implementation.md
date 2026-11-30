# Multirate: Boundaries, Turbulence, MPI and Scope

How the method treats blocks and boundary conditions, turbulence models and several MPI processes, and where its analysis stops.

## Blocks and boundary conditions

The level map spans all the blocks.  Because the two sides of a block
connection (direct and periodic) always have the same level, a connection
is never a face between levels: at the stages of that level the record that
owns the face computes its one flux for both cells, as the single-rate step
does, from ghost cells that every stage of the level refreshes from the
partner block at the stage time.  The cells of
the partner block read through those ghost cells are part of the halo, so a
coarser one takes its interpolant.

Equal levels cost a few cells: a
connection on the edge between two bands raises the cells of the coarser side
next to it, and the nesting rule follows.

Every boundary record is evaluated at the stages of the level of its cell,
at the stage time $t_n + \tau$ of that level.  The time-dependent data of the
tabulated inlets and of the assigned boundary states are therefore read at the stage times of each level,
the conventional imposition of [7] applied level by level; with one level the
times coincide with those of the single-rate Heun step (section
[Stage times](../stage-times.md)).

## Turbulence models

With the Spalart–Allmaras or SST model the stage of a level ends, as the
single-rate stage, with the turbulence sources of its cells, evaluated on the
state of the stage; they read the ghost cells of the fluxes of the stage (at
the walls those of the wall values, one set for the fluxes and the sources).  In
time-accurate runs the sources are explicit and the admissible local step
includes a bound $\hat d_c$ of the rate of their destruction, $D_q/q$, on the state of the cell at the start of the
macro step alone (for the Spalart–Allmaras model twice the largest value of that rate, for SST 1.84 times the rate of
$k$ and at least twice that of $\omega$) ([turbulence sources](../../../physics/turbulence/source-term-advance.md#time-accurate-runs-explicit-sources)):
$1/\Delta t^{\text{cap}}_c$ gains $\hat d_c$.

The levels and the macro step
inherit it, so every cell advances with
$h_{\ell_c}\,D_q/q \le h_{\ell_c}\,\hat d_c \le 1/\sigma$, and each stage of a level is a forward-Euler
step on its cells that keeps $\tilde\nu$, $k$ and $\omega$ positive against
their destruction (the coarser cells read by the stage take a convex
combination of two states, the interpolant with $0 \le \eta \le 1$).  The
correction on the faces between levels is not a convex combination, so the
positivity there rests on the step margin and is checked by the tests. With one level the macro step is the
single-rate step to the bit.

## Several processes (MPI)

With MPI every block belongs to one process.  The level map is the one of a
single process: at every sweep of the two rules the levels of the partner
cells of the connections between processes are exchanged, and the sweeps stop
when no process changes its map; $H$ and $L$ are global.  Every process runs
the same recursion, so the stages of a level are simultaneous everywhere.

A stage of level $\ell$ exchanges only what it reads from other processes:
the ghost cells of the connection records whose partner block is on another
process and whose ghost positions the stage reads, in viscous runs the
tangential ghost values of the connection records of its cells, and the share
of the flux of the connection faces whose owner record is on the other
process.  The process
of the partner block sends them at the stage time, as the single-rate
exchange does: cells of level $\ell$ or finer as they are, coarser cells with
their interpolant, which that process evaluates as part of its own halo of
level $\ell$.

The two processes agree on these lists, record by record and
level by level, every time the lists are built (first the tangential values,
whose sources the partner's process may read from a third process, then the
ghost cells).  Because both sides of a connection have the same level, no
face between levels crosses a connection and the conservative correction
stays within a process.

## Scope and limits of the analysis

The integrator advances time-accurate runs with Heun's scheme on the conservative variables, for the Euler and the
Navier–Stokes equations, laminar or with the Spalart–Allmaras or SST models. The configurations it runs, and those that stop at set-up,
are listed in the [User Guide](../../../../user-guide/advanced/multirate.md#scope).

The production of the rotation-corrected Spalart–Allmaras model and the dilatation part of the compressible SST production can
be a sink outside the bound of the stiffness that the step takes
([turbulence sources](../../../physics/turbulence/source-term-advance.md#time-accurate-runs-explicit-sources)), as in the single-rate step. No multirate test
measures their accuracy.

What is proven, and where:

- **Stability** is proven only in the linear setting of Theorem 2 of
  [Appendix A](order-stability.md) (first-order upwind flux,
  central diffusion) and, for the limited reconstruction, in the setting of
  [Appendix B](total-variation.md): the advection equation in one
  dimension, two levels, and three levels with a band of one cell, a bound of the total variation.
- **The second order in time** is proven on a fixed mesh (Appendix A, Theorem 1, and for every sequence of maps its
  Corollary (a)). With the mesh and the macro step refined together at a fixed Courant number, the local error next to a
  face between levels is of first order (Appendix A, Remark 2). It is bounded only for linear two-cell fluxes (Corollary
  (b): $O(H)$ in the maximum norm and $O(H^2)$ in the volume-weighted $L^1$ norm); outside them it is measured
  ([Recursive Heun scheme](recursive-heun.md)).

Outside the proofs are the limited reconstruction in several dimensions, more than three levels or three levels in another
arrangement, HLLC on the Euler and Navier–Stokes equations, the turbulence sources, the terms of the axisymmetric wedge (faces
`200`) and shocks that cross faces between levels. For them the stability rests on the tests of
[Multirate Verification](../../../../vv/multirate/index.md).

!!! note "Stability of Heun with a limiter"
    Every cell advances within its own local step divided by $\sigma$.  In
    one dimension, for the advection equation with a limited reconstruction,
    the forward-Euler step is a convex combination of the values of the cell
    and of its upwind neighbour, so it keeps a local maximum principle and the
    positivity, for a Courant number up to $1/(1+\theta)$, where $\theta$
    bounds the face increment of the reconstruction relative to the upwind
    difference: $\theta = 1$ for the limiters whose slope can reach twice the
    smaller difference (van Leer, MC, superbee) and $\theta = 1/2$ for minmod.
    On cells of different widths the bounds of the slopes of the reconstruction keep the property on every mesh, for
    $\nu_j\,(1 + \min(2\theta w^-_j, 1)) \le 1$, which $\nu_j\,(1+\theta) \le 1$ gives with one time step for all the cells
    (see the interface margin in [Non-local CFL condition](nonlocal-cfl.md)).
    This is the bound $(1+\mu)\,\nu \le 1$ of Hundsdorfer [8] (§6.4, p. 54, with
    $\theta$ the $\mu$ of the limiter condition (5.4) of his §5.2, p. 39),
    stated there for the explicit trapezoidal rule, which is Heun: Heun keeps
    the property of its forward-Euler stages (Hundsdorfer [8], §6.2, Theorem 6.4
    and the example after it, pp. 51–52; Shu and Osher [1], Proposition 2.1 and Remark 2.1).  In several
    dimensions no second-order scheme is TVD
    ([Local time step](../time-step.md#local-time-step)): the forward-Euler stage is a convex
    combination of one-dimensional steps with the Courant number
    $\sum_d \nu_d$ (sum of the directional Courant numbers), so
    $\sum_d \nu_d \le 1/(1+\theta)$ keeps a local maximum principle.  The
    local step adds up the directions, so a cell at its limit has
    $\sum_d \nu_d \le \text{CFL}/\sigma$, 0.4 with $\sigma = 2$ and CFL 0.8, on
    every cell, isotropic ones included.  On a face between levels the coarse
    step measured with the limit of the fine cell can reach
    $2\,\text{CFL}/\sigma$, above $1/(1+\theta)$, without the interface
    margin; with it (always on with the redo, the default) it stays
    within $1/(1+\theta)$ on the state at the start of the macro step, where the
    levels are built ([Non-local CFL condition](nonlocal-cfl.md)),
    the bound that Hoang et al. [11] (Theorem 4.2, condition (4.15)) assume on
    the first fine cell.  Their theorem, for a one-dimensional scalar law
    discretised by piecewise-linear discontinuous Galerkin elements with the
    second-order strong-stability-preserving Runge–Kutta scheme in two
    regions, with a solution regular at the interface, is not a foundation of
    the stability at the faces between levels of a finite-volume scheme for
    systems, in several dimensions and with several levels: there the
    monotonicity is proven for linear two-cell fluxes (first-order upwind,
    central diffusion), for every cell within 0.86 of its forward-Euler
    positivity step (Appendix A, Theorem 2).  With a limited reconstruction the
    coarse corrector is not a convex combination of forward-Euler steps
    (Appendix A, Remark 4); for the advection equation in one dimension with two
    levels Appendix B bounds the total variation, without the condition (4.15),
    and elsewhere the stability there rests on the tests.

## References

[1] C.-W. Shu, S. Osher, "Efficient implementation of essentially non-oscillatory shock-capturing schemes," *J. Comput. Phys.*, 77(2), 1988.

[7] M. H. Carpenter, D. Gottlieb, S. Abarbanel, W.-S. Don, "The theoretical accuracy of Runge–Kutta time discretizations for the initial boundary value problem: a study of the boundary error," *SIAM J. Sci. Comput.*, 16(6), 1241–1252, 1995, doi:10.1137/0916072 (ICASE Report 93-83, 1993).

[8] W. Hundsdorfer, *Numerical Solution of Advection–Diffusion–Reaction Equations*, lecture notes, Thomas Stieltjes Institute, CWI, Amsterdam, 2000.

[11] T.-T.-P. Hoang, L. Ju, W. Leng, Z. Wang, "High order explicit local time stepping methods for hyperbolic conservation laws," *Math. Comp.*, 89(324), 2020, 1807–1842, doi:10.1090/mcom/3507 (arXiv:1905.09705).
