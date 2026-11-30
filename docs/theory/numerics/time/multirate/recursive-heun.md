# Multirate: Recursive Heun Scheme

With $\mathbf{U}^0$ the state of a cell at the start of its sub-step, the
macro step is the recursion below.  It is the *Prop. RK2* scheme of
Jeanmasson, Mary and Mieussens [10] with two differences: the coarse corrector
reads the final values of the finer cells (their Table 16 reads the predictor
of the fine cells), and the recursion over several levels, with bands of one
cell, is ours (they write the scheme for two levels).  Both keep the
conservation, which needs only that the two sides of a face receive the same
flux with the same weights.

Both differences keep the second order on a fixed mesh
([Appendix A](order-stability.md),
Theorem 1).  Every stage vector is first-order consistent on the stencil it
is read from (the coarse cells through the interpolant, the finer cells at
their final values, the cells of the level at the start state or at the
predictor), and every cell receives each face flux with the weights of Heun,
sum $H$ and first moment $H^2/2$, also on the corrected side of a face between
levels, where the coarse cell receives $h_m A = \tfrac{h_m}{4}\sum_j G_j$ at
the four fine stage times: the two differences enter only the $O(H^3)$ term,
so the macro step is a one-step method of order 2, uniformly at the faces
between levels, for every linear semi-discretisation and for $f \in C^2$ (the
limiter and the switches of the turbulence models break $C^2$ where they
act).

This is what the order tests of [Multirate Verification](../../../../vv/multirate/index.md) measure: fixed mesh,
fixed map, $H \to 0$.  At a fixed Courant number ($H \propto \Delta x$) the
local error of a macro step is $O(H^2)$ in the cells next to a face between
levels and $O(H^3)$ elsewhere (first order locally, as the conventional
boundary data of [7]; Appendix A, Remark 2).  When the map is rebuilt
(a recomputed map) and a face between levels travels with a wave at the
speed of the wave, the errors of order $H^2$ that each macro step leaves next
to the face stay on the same part of the wave and can add up.
[Appendix A, Corollary](order-stability.md#corollary-every-sequence-of-maps) bounds the error
for every sequence of nested maps, this one included: on a fixed mesh by
$O(H^2)$, under (H2)–(H4) of Theorem 1; at a fixed Courant number, for the
linear two-cell fluxes of Theorem 2, by $O(H)$ in the maximum norm and by
$O(H^2)$ in the volume-weighted $L^1$ norm (with faces between levels of
bounded total area).

Outside that linear setting no
bound is proven at a fixed Courant number: the moving-levels test of
[Multirate Verification](../../../../vv/multirate/index.md) measures the $L^1$ order of this
case on a simple wave of the Euler equations (second order); its global
$L^\infty$ order, near 1.3 as for the single-rate step with
the same limiter, has its largest error at the maximum of the wave and does
not isolate the cells next to the moving faces, where the test reports,
without deciding on it, a lower $L^\infty$ order (1.67 on its last pair,
against 2.02 to 2.03 for the single-rate step on the same cells).

The
stability of the two differences is proven for the first-order upwind flux
of a velocity field without discrete divergence and the central diffusion:
the macro step is monotone (non-negative matrix,
maximum principle, conservation, norms 1, 2 and $\infty$ at most 1) for every
nested map and every number of levels when every cell advances within 0.86 of
its forward-Euler positivity step in the setting of Theorem 2 (linear two-cell fluxes, Appendix A): on a mesh of
equal rectangular cells with constant coefficients, where the diffusive flux of a scalar is the two-cell flux of
Theorem 2, the additive local-step rule
starts every cell within $\max(\text{cfl}, 2\,\text{vnn})/\sigma$ of that step, 0.4 with $\sigma = 2$, cfl 0.8 and
vnn 0.4, and at most 1/2 with cfl $\le 1$, vnn $\le 1/2$ and the default $\sigma = 2$.

The bounds that the redo
imposes are necessary conditions of linear stability
([Non-local CFL condition](nonlocal-cfl.md)), not of positivity: on skewed cells the face gradient also takes
the central differences of the two cells along the face, whose cross metric terms can give corner
neighbours a negative weight (on equal parallelograms they do, so that no step makes that diffusion positive), and
Theorem 2 does not cover it.  With a limited
reconstruction the coarse corrector is not a convex combination of
forward-Euler steps (Appendix A, Remark 4): for the advection equation in one
dimension, with two levels and with three levels and a band of one cell, Appendix B bounds the growth of the total variation
by terms local to the faces between levels, and elsewhere the stability at the
faces between levels rests on the tests of
[Multirate Verification](../../../../vv/multirate/index.md).

```text
ADVANCE(l, tau):  U0 := U on the cells of level l
                  STAGE(l, 1, tau)                       predictor
                  if l < L:  ADVANCE(l+1, tau);  ADVANCE(l+1, tau + h_l/2)
                  STAGE(l, 2, tau + h_l)                 corrector
STAGE(l, k, t):   coarser cells read by the stage <- interpolant at time t
                  ghost cells read by the stage at time t
                  viscous runs: viscous variables of the cells and ghost cells read by the stage
                  fluxes of the faces with a cell of level l (direction by direction, the convective
                  then the diffusive faces, as the single-rate step), boundary fluxes
                  turbulence models: turbulence sources of the cells of level l
                  U := U0 + c_k (U - U0 + h_l L(U)),  c = (1, 1/2),  on the cells of level l only
```

A macro step with all levels $0\dots L$ populated has $2^{L+2}-2$ stages.
When a stage of level $\ell$ runs, every finer cell is already at the stage
time (finer levels complete their two sub-steps before the coarser
corrector), and every coarser cell $m<\ell$ that the stage reads receives the
**linear interpolant in conservative variables** between its start state and
its predictor (Hoang, Ju, Leng and Wang [11], eq. (3.2), with the predictor of
their App.

B.1, eq. (B.4): the full Heun stage of the coarse cell with its true
neighbours, as stage 1 above, not the step 1 of their section 3, which uses the
coarse cell alone; the same values as [10], Tables 13 and 16):

$$
\mathbf{U}_c(t) = \mathbf{U}^0_c + \eta\,(\mathbf{U}^{(1)}_c - \mathbf{U}^0_c),
\qquad \eta = \frac{t - \tau_m}{h_m},
$$

with exact copies at $\eta = 0$ and $\eta = 1$.  Stage times are dyadic
fractions of $H$ and are handled as integers, so $\eta$ is exact.  Boundary
conditions are evaluated at the stage time.

The halo can hold cells two or more levels coarser (bands of one cell, below).
The interpolant has an error $O(h_m^2)$ for every $\eta$ in $[0, 1]$, and the
equations (B.3)–(B.6) of [11] hold for any integer ratio of the steps, so these
cells are read with the same local order.  They exchange no flux with the
cells that read them: only face fluxes enter the balance of a cell, and with
the nesting and the equal levels across connections a face joins levels at
most one apart, so the correction below keeps the conservation.

For linear
two-cell fluxes (first-order upwind, central diffusion) Theorem 2 of
Appendix A covers them (every nested map, bands of one cell included); with the limited reconstruction
Appendix B bounds the total variation for the advection equation in one dimension with three levels and a band of one
cell (Theorem 3b), and their effect on the stability is tested in
[Multirate Verification](../../../../vv/multirate/index.md) (bands of one cell, 2000 macro steps).

The coarser cells read by a stage (the **halo**) are the union of the true
stencils of the routines the stage calls: the four cells along the axis of
every convective face and the cells read through the ghost cells of the
boundary records.  With the laminar Navier–Stokes equations the halo also
holds the ten cells of every diffusive face (the two cells of the face and
their neighbours $\pm 1$ in the two other directions, diagonals included)
and the four tangential neighbours of the partner cell of every block
connection of the level, which the viscous connection flux reads through the
tangential ghost values refreshed at every stage after the ghost cells.

The
viscous fluxes take the viscous variables of these cells (mass fractions,
velocity, temperature and turbulence variables per unit mass) from an array
that the single-rate stage fills once for every cell after the ghost cells; a
stage of level $\ell$ fills it, after the interpolation and the ghost cells, on
the cells of the level, their face neighbours and their diagonal neighbours in
every pair of directions, ghost cells across one face included: the coarser
cells at the stage time, the finer ones at their current values, so that no
flux reads a value computed from an older state.

The
turbulence sources of a cell read its neighbours $\pm 1$ along the axes and its
own ghost cells, already in that union.  Bands of one cell are therefore
allowed.

## Conservative correction

On a face between a coarse cell (level $m$) and a fine cell (level $m+1$) the
two sides would integrate different fluxes.  The coarse side is corrected so
that it receives exactly the impulse of the fine side (the refluxing principle
of Berger and Colella [12], eq. (2), stated there for a one-step scheme; the
form for the two Heun stages is derived here, with the algebra of [11],
eq. (3.5)): at its stage 1 the coarse cell uses and saves its own flux $G_s$; each
of the four fine stages adds $\tfrac14$ of its flux to an accumulator $A$
(weight $b\,h_{m+1}/h_m = \tfrac12\cdot\tfrac12$); at its stage 2 the coarse cell
uses $2A - G_s$.

Over its step the coarse cell then receives
$h_m A = \sum_{\text{fine stages}} \tfrac12 h_{m+1} G$, the same as the fine cell,
and mass, momentum and energy are conserved to round-off.  The convective and
the diffusive flux of a face are corrected each with its own accumulator, so
every cell receives its contributions in the order of the single-rate step.

## References

[7] M. H. Carpenter, D. Gottlieb, S. Abarbanel, W.-S. Don, "The theoretical accuracy of Runge–Kutta time discretizations for the initial boundary value problem: a study of the boundary error," *SIAM J. Sci. Comput.*, 16(6), 1241–1252, 1995, doi:10.1137/0916072 (ICASE Report 93-83, 1993).

[10] G. Jeanmasson, I. Mary, L. Mieussens, "On some explicit local time stepping finite volume schemes for CFD," *J. Comput. Phys.*, 397, 2019, 108818, doi:10.1016/j.jcp.2019.07.017 (Prop. RK2: section on the second-order scheme and its conservative correction).

[11] T.-T.-P. Hoang, L. Ju, W. Leng, Z. Wang, "High order explicit local time stepping methods for hyperbolic conservation laws," *Math. Comp.*, 89(324), 2020, 1807–1842, doi:10.1090/mcom/3507 (arXiv:1905.09705).

[12] M. J. Berger, P. Colella, "Local adaptive mesh refinement for shock hydrodynamics," *J. Comput. Phys.*, 82(1), 1989.
