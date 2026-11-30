# Multirate: Non-Local CFL Condition

The CFL condition is not local: within a step a wave crosses the faces of a
cell and reaches its neighbours, which advance with their own steps.
Gnedin, Semenov and Kravtsov [13, section 2] state two requirements for a
local time stepping scheme:

- **(3)** the step of a cell satisfies its own admissible step and the
  admissible steps of all its neighbours;
- **(4)** if the admissible step of a cell at a time $t_0$ is $\Delta t$, all
  its immediate neighbours end their step at or before $t_0 + \Delta t$.

(3) is necessary but not sufficient [13, fig. 5]: when the admissible step of
a cell drops during the steps of its neighbours (a shock reaching it), a
neighbour that keeps its step delays the wave.  The source asks for (4) at any
time $t_0$ and imposes it in its code, where the tests show no delay; it gives
no proof that (4) is sufficient.

**(3) on the state at the start of the macro step.**  Let $c$ and $v$ share a
face in a block.  Nesting gives $\ell_c \ge \ell_v - 1$ and the levels give
$h_{\ell_v} \le \Delta t^{\text{cap}}_v/\sigma$, so

$$
h_{\ell_c} = \frac{H}{2^{\ell_c}} \le \frac{2H}{2^{\ell_v}} = 2\,h_{\ell_v}
\le \frac{2}{\sigma}\,\Delta t^{\text{cap}}_v ,
$$

and with $\sigma \ge 2$ every cell advances within the admissible step of each
of its face neighbours.  The two cells of a block connection have the same
level, so there $h_{\ell_c} = h_{\ell_p} \le \Delta t^{\text{cap}}_p/\sigma$.
Where the convective limit rules, the step of $c$ measured with the limit of
$v$ has a Courant number of at most $2\,\text{cfl}/\sigma$, which exceeds the
cfl of the limit of $v$ when $\sigma < 2$.  With the interface margin (below, always on with the redo) the levels and
$H$ also keep $h_{\ell_c} \le \Delta t^{\text{cap}}_v/\kappa$, $\kappa \ge 1.1$,
for every face neighbour $v$ in the block, so (3) holds there for every $\sigma \ge 1$.

So $\sigma \ge 2$ is what gives
(3) without the margin; $\sigma$ can take every value of at least 1.  Without the margin, a Sod tube with $\sigma = 1$ breaks down ([Multirate Verification](../../../../vv/multirate/index.md)).  With
$L_{\max} = 0$ every cell advances with $H \le \min_c \Delta t^{\text{cap}}_c/\sigma$, (3) holds with $\sigma = 1$
and the macro step is the single-rate step.  The default is $\sigma = 2$, the smallest value that gives (3) without
the margin: the term $\sigma H/\Delta t^{\text{cap}}_c = 2^{L}\Delta t_{\min}/\Delta t^{\text{cap}}_c$ of the levels of
the adaptive step does not depend on $\sigma$, while $H$ is inversely proportional to it, so a larger $\sigma$ costs that
much more work per unit of simulated time.

With the margin, a $\sigma$ below $\kappa$ lets the margin set the levels of
every cell next to a neighbour with a step as small as its own, and a $\sigma$ near 1 makes the cell that sets $H$ start at
its limit, so that every fall of its admissible step within the macro step rejects the attempt (see the floor of
$\kappa$ below): more attempts, not a failure.

**Interface margin.**  On a face between levels the coarse cell $c$ next to
the finer cell $v$ advances with a Courant number, measured with the limit of
$v$, up to $2\,\text{cfl}/\sigma$.  In one dimension, for the advection
equation, the forward-Euler MUSCL step is positive and TVD for a Courant
number up to $1/(1+\theta)$: with
$u^-_{j+1/2} = \bar u_j + \tfrac12\phi(r_j)\,\Delta_+\bar u_j$ and
$r_j = \Delta_-\bar u_j/\Delta_+\bar u_j$,

$$
u^-_{j+1/2} - u^-_{j-1/2} = \Delta_-\bar u_j\,\Bigl[1 + \frac{\phi(r_j)}{2r_j}
- \frac{\phi(r_{j-1})}{2}\Bigr],
$$

so that, with $B_j$ the bracket, in $[0, 1+\theta]$, and $\nu\,(1+\theta) \le 1$,
the step $u^{n+1}_j = (1-\nu B_j)\,\bar u_j + \nu B_j\,\bar u_{j-1}$ is a
convex combination and
$u^{n+1}_j - u^{n+1}_{j-1} = (1-\nu B_j)\,\Delta_-\bar u_j + \nu B_{j-1}\,\Delta_-\bar u_{j-1}$
has non-negative coefficients, so the total variation does not grow (the
argument of Hundsdorfer [8], §6.4, p. 54, where the limiter condition (5.4) of his
§5.2, p. 39, bounds the bracket by $1+\mu$):
$\theta = 1$ for van Leer, MC and superbee ($\phi$ and $\phi/r$ in $[0, 2]$),
$\theta = 1/2$ for minmod ($[0, 1]$), $\theta = \sqrt2/2$ for van Albada
($[-0.207, 1.207]$), $\theta = 0$ with the first-order reconstruction.

These bounds hold on cells of equal width. The
reconstruction of MOSE limits the slopes divided by the
distances between the cell centres and bounds the limited slope so that the value of a cell at each of its faces lies between
the value of the cell and that of the neighbour across the face
([Spatial Discretization](../../spatial/muscl.md)), so on cells of different widths the face value is
$u^-_{j+1/2} = \bar u_j + \hat\phi_j\,w^+_j\,\Delta_+\bar u_j$, with $w^+_j = \Delta x_j/(\Delta x_j + \Delta x_{j+1})$,
$w^-_j = \Delta x_j/(\Delta x_{j-1} + \Delta x_j)$, $r'_j = r_j\,(\Delta x_j + \Delta x_{j+1})/(\Delta x_{j-1} + \Delta x_j)$ and
$\hat\phi_j = \min(\phi(r'_j),\ 1/w^+_j,\ r'_j/w^-_j)$ for $r'_j > 0$ and $\hat\phi_j = \phi(r'_j)$ for $r'_j \le 0$, which is 0
for every limiter but van Albada.

For a limiter whose $\phi$ and $\phi/r$ lie in $[0, 2\theta]$ (all but van Albada) the
bracket lies in $[1 - \min(2\theta w^+_{j-1}, 1),\ 1 + \min(2\theta w^-_j, 1)] \subset [0, 2]$ on every mesh (with van Albada
in $[w^-_j - 0.207,\ w^-_j + 1.207]$), and the step is a convex combination when $\nu_j\,(1 + \min(2\theta w^-_j, 1)) \le 1$
([Appendix B](total-variation.md), Lemma 1).  With one time step for all the cells this
follows from $\nu_j\,(1+\theta) \le 1$ on every cell.

Hoang
et al. [11, Theorem 4.2] prove a total-variation bound for a one-dimensional
scalar law, discretised by piecewise-linear discontinuous Galerkin elements
with the second-order strong-stability-preserving Runge–Kutta scheme in
two regions joined by one interface cell, with their limiter condition (4.14)
on the reconstructed values, for a solution regular at the interface and under
the hypothesis (4.15) that the coarse step meets this bound on the first fine
cell.  With the interface margin, always on with the redo, the levels and $H$ also satisfy
$h_{\ell_c} \le \Delta t^{\text{cap}}_v/\kappa$ for every face neighbour $v$ in
the block, $\kappa = \max(\text{cfl}\,(1+\theta),\ \kappa_0)$, $\kappa_0 = 1.1$, with the cfl
in force (when cfl changes during the run, $\kappa$ follows it from the next macro step): the level of a cell comes from
$\max(\sigma H/\Delta t^{\text{cap}}_c,\ \kappa H/\min_v \Delta t^{\text{cap}}_v)$
and $H_{\text{cap}}$ takes the term $\min_v \Delta t^{\text{cap}}_v\,2^{\ell_c}/\kappa$.

Here $\theta$ is that of the limiter: 1 for van Leer, MC and superbee, 1/2 for minmod, $\sqrt2/2$ for van Albada, and 0
for first order.
With $\sigma \ge \kappa$ this adds nothing on the faces between equal levels or
towards coarser cells, and nesting and equal levels across connections only
raise levels.  It raises a ring of cells on the coarse side of a face between
levels where the fine cell runs above $1/\kappa$ of its limit.

The coarse cells run with $\text{cfl}/\sigma$, within $1/(1+\theta)$ when
$\text{cfl} \le \sigma/(1+\theta)$: with the default $\sigma = 2$ and $\theta \le 1$, $\sigma/(1+\theta) \ge 1$, so every
cfl up to 1 meets it for every limiter (with $L_{\max} > 0$ and the redo, cfl is bounded by 1: the bounds of cfl and
vnn, below); a $\sigma$ below 2 meets it only for $\text{cfl} \le \sigma/(1+\theta)$, a property and not a constraint
that MOSE imposes.

This is the hypothesis of the theorem, not the theorem: the scheme is
a finite-volume MUSCL scheme, in several dimensions, for systems, with several
levels.  At the faces between levels the monotonicity is proven for linear
two-cell fluxes, the first-order upwind flux of a given velocity field without
discrete divergence and the central diffusion
([Appendix A](order-stability.md),
Theorem 2).  For the advection equation in one dimension, with the limited reconstruction of MOSE, a limiter
whose $\phi$ and $\phi/r$ lie in $[0, 2\theta]$ (van Albada, whose $\phi$ is negative for $-1 < r < 0$, is outside) and two
levels, on cells of any widths, one macro step raises the total variation at most by a term local to the face between levels,
a multiple of the Courant number of the coarse cell of the face times the differences of the solution next to the face.

Summed
over a run, this bounds the total variation of a solution that is Lipschitz
continuous next to the face, as in Hoang et al. [11, Theorem 4.2], without their hypothesis (4.15). The derivation asks every
cell to satisfy $c_j\,(1 + \min(2\theta w^-_j, 1)) \le 1$, with $c_j$ its own Courant number.  With
$\text{cfl}/\sigma \le 1/2$ (cfl $\le 1$ and the default $\sigma = 2$) every cell has $c_j \le 1/2$, and with it this condition, on every mesh
and for every such limiter: also, with minmod, at the coarse cell downstream of a face from a finer to a coarser cell, where
it reads $\lambda\,(1 + r/(r+1)) \le 1$ with $r$ the ratio of the coarse to the fine width, which $c\,(1+\theta) \le 1$ alone
does not give ([Appendix B](total-variation.md)).

Several levels, several dimensions, systems and the
positivity at the faces between levels are outside this result: for them, and for the limited reconstruction outside it, the
stability at the faces between levels rests on the tests of [Multirate Verification](../../../../vv/multirate/index.md).

**The floor of $\kappa$.**  $\text{cfl}\,(1+\theta)$ is the hypothesis above; $\kappa_0$ is the margin of condition (4)
below.  With $\kappa \le 1$ and $\sigma = 2$ the margin would raise no cell above the level that nesting gives it: the cell that sets $H$, next to a coarser cell,
would start with $\hat h_v = \Delta t^{\text{cap}}_v$ exactly, any fall of its admissible step at a later start of a
sub-step shared with that cell would reject the attempt, and the next macro step, whose map comes from the state alone, would
meet the same limit.

With $1 < \kappa \le \sigma$ (the default $\sigma = 2$ with cfl $\le 1$) a rejection for a violation of
(4) needs a fall of the admissible step of a cell of more
than $1 - 1/\kappa$ within the macro step, on every mesh and state, for every limiter and number of dimensions and of
processes ([Appendix A, Proposition](order-stability.md#proposition-the-margin-on-condition-4)); a front is rejected only when
it makes the step fall by more than that, and then only where the pair of cells runs that close to its limit: a fall by more
than $1 - 1/\kappa$ is necessary for a rejection, not sufficient.

That proposition does not fix the value.  $\kappa_0 = 1.1$ is a practice taken from Castro, whose
check of the step tolerates the same quantity, the fall of the admissible step within the step, up to $1/1.1$
[16]; it is not a quantity that the scheme gives.  PETSc and DOPRI5 take a step of 0.9 of the one they estimate on the same
principle, that a rejection be rare [14, 17], with another quantity, the error of the step.

Castro accepts a step
above its limit by up to that factor; here the margin is built into the map, and condition (4) stays imposed as stated.  The
margin raises a cell only where the admissible step jumps by more than $\sigma/\kappa$ across one of its faces, and
the rule of a cell reads the local steps of its neighbours, not their levels, so it does not propagate beyond those
neighbours.  How many cells it raises depends on the mesh and on the state.

Below
$\text{cfl}\,(1+\theta) = 1.1$ the margin does not depend on cfl; a $\sigma$ above 2 gives more
margin at the price of a shorter $H$.

**The certificate of (4).**  A state exists only at the start of the
sub-steps, so (4) is checked there: for every cell $v$ and every start $\tau$
of one of its sub-steps,

$$
\hat h_v(\tau) \le \Delta t^{\text{cap}}_v(\tau), \qquad
\hat h_v = 2\,h_{\ell_v} \text{ if a face neighbour one level coarser starts a
sub-step at } \tau, \quad \hat h_v = h_{\ell_v} \text{ otherwise}
$$

(finer neighbours start and end within the sub-step of $v$, nesting limits the
jumps to one, connections have none).  At $t_n$ this is (3).  The certificate
evaluates $\Delta t^{\text{cap}}_v(\tau)$ with the local-step formula of the
single-rate step, cell by cell, in the first stage of every sub-step after the
turbulence sources, on the start state of the sub-step; a value that is not a
number is a violation, and $\hat h_v$ above $\Delta t^{\text{cap}}_v$ by less than
$10^{-12}$ of it is not, the tolerance of the formula of the levels: a cell that
starts at its limit gives a ratio of 1 within some units in the last place, which
no map and no $H$ would change.

Two cells that share only an edge and are two levels
apart satisfy neither (3) nor (4) ($h_c = 4h_d \le 2\Delta t^{\text{cap}}_d$
with $\sigma = 2$): a wave reaches a cell only through its faces, along which
(4) holds pair by pair.

- Not checked: (4) is not imposed; the run measures $r_{post}$ and $r_{nb}$ (below).
- Counted: the certificate counts the violations per level and the macro steps
  that would be rejected; the results do not change.
- Redo (the default): a macro step whose certificate fails is rejected.  The state goes back
  to $t_n$, the map is rebuilt with the same $H$ from the smallest admissible
  step that every cell showed in the attempt, so the levels only rise, up to
  $L_{\max}$ (the map can become deeper than that of the first attempt), and $H$
  is halved while a cell would need a level above $L_{\max}$ or a value was not a
  number.  An accepted macro step satisfies (4) at every start of a sub-step.
  With $L > 0$ an attempt is rejected also when a cell or a face takes a state
  that is not physical: a cell whose update gives a conservative variable that
  is not finite or a total density that is not positive (tested before the
  conversion to primitive variables, which divides by the density), or a
  primitive variable that is not finite, a negative pressure or a temperature
  outside the tables of the gas (after the floor of the partial densities, the
  test of the faces); an internal face of a block or a face between levels
  whose reconstructed left or right state has a negative pressure or a
  temperature outside the tables (the faces of block connections and of
  boundaries have no such test, as in the single-rate step).  The cell keeps the
  start state of its sub-step and the face gives no flux; from the next stage
  on, the process that took the state computes no internal face and updates no
  cell (its exchanges go on, so the processes stay together), and the attempt is
  rejected on every process.  The state goes back to $t_n$ and the attempt is
  redone on the same map and local steps with $H$ halved once: the admissible
  steps that the certificate sees after such a state come from states that are
  not the solution, so they do not lower the local steps.  A face that is not
  physical at the first stage of a level at $t_n$ sees only the state at $t_n$,
  which a shorter $H$ does not change: there the run stops with the lines of the
  face, as the single-rate step does.  In a macro step accepted after attempts
  that the redo can redo (a recomputed map, an adaptive macro step, $L > 0$)
  every cell ends with finite values, partial densities not below the floor, a
  pressure that is not negative and a temperature within the tables.
  The attempts end: the levels are bounded by $L_{\max}$, and as $H$ halves the states
  of the step tend to those at $t_n$, where (3) holds with the margins (the
  local step is continuous in the state where density and pressure are
  positive); every rejection for a state that is not physical halves $H$, so a
  macro step has at most 11 of them; below $2^{-10}$ of the first $H$ the run
  stops.  With a map of depth $L \le 10$, the default cap, the
  first $H$ is at most $2^{L}\Delta t_{\min}/\sigma$, so this floor is at most
  $\Delta t_{\min}/\sigma$: every cell then advances with at most the step of a single-rate
  run with the same margin.  Their number is bounded too, by a bound
  that grows with the mesh: $H$ takes at most 11 values, and with the same $H$
  the local steps only decrease, so the levels of the rebuilt maps only rise,
  and every rejection that keeps $H$, but the forced one of the test option
  below, raises a cell by at least one level; over the $N$ cells of the mesh a
  macro step has at most $1 + 11\,(N L_{\max} + 2)$ attempts (the term 1 is the
  forced rejection).  $H$ is halved, the factor of the retry of Castro when it has no suggested
  step [16], and not set to $H_{\text{cap}}$, so that it takes these 11 values, on which the
  bound rests; the macro step can then come out up to twice shorter than $H_{\text{cap}}$.
  A limit on the attempts (21 by default) bounds them: when that many
  attempts of a macro step are rejected (the forced rejection is not counted),
  the run stops.  The floor and the limit are rules that stop a run, not
  conditions of the scheme: the bound above ends the attempts
  without them.  The floor is 10 halvings of $H$, as many rejections as PETSc
  allows a step by default [14] and as many failures of the nonlinear solver or
  of the inequality constraints as end a step of the ARKODE integrators of
  SUNDIALS [15]; there every rejection shortens the step.  21 is one attempt for
  each of the 11 values of $H$ that the floor allows and 10 more for the
  rejections that keep $H$ and raise levels, which those integrators do not
  have.  The limit is checked after the floor, so with a limit of 11 or more a
  macro step whose rejections all halve $H$ ends as without it.
  With a fixed macro step or a fixed map the certificate only counts: there
  (4) is not imposed, and, as with one level, the stops of the single-rate step
  stay: a cell whose update gives a value that is not finite or a negative
  pressure, or a face that is not physical, stops the run.  With $k > 1$ the map raised by a redo
  stays in use until the next rebuild of the counter.  With $L = 0$ there is one
  level and the check is the own limit at $t_n$, true by construction.  A test
  option rejects the first attempt of every macro step that the certificate
  accepts and redoes it with the same $H$ and map: the state goes back to $t_n$
  to the bit, so the results do not change.

**The bounds of cfl and vnn.**  At $t_n$ the map runs every cell with $h \le \Delta t^{\text{cap}}/\sigma$; with
the redo the certificate accepts, at every later start $\tau$ of a sub-step, $\hat h_v$ up to
$\Delta t^{\text{cap}}_v(\tau)$ itself, without $\sigma$ (to the $10^{-12}$ of its test), so within the macro step a cell
can advance with the whole step that cfl and vnn admit on its state at $\tau$.  On a uniform mesh of equal cells, for the
frozen-coefficient advection–diffusion model with the first-order upwind flux and the central diffusion, the
checkerboard datum $u_j = (-1)^j$ gives a zero limited slope with every reconstruction of MOSE (first order, minmod,
superbee, van Leer, van Albada, MC), so on it every limited scheme is the first-order scheme, and the datum is an
eigenvector of Heun with the factor $R(z) = 1 + z + z^2/2$, $z = -2\,\text{cfl}\,a - 4\,\text{vnn}\,b$, where $a$ and $b$
($a + b = 1$) are the convective and diffusive shares of the local step of a cell at its limit; $|R(z)| > 1$ exactly when
$\text{cfl}\,a + 2\,\text{vnn}\,b > 1$.

Hence a sub-step with the whole admissible step is linearly stable on every cell
only if cfl $\le 1$ and vnn $\le 1/2$ (pure convection: $R(-2\,\text{cfl}) = 1 - 2\,\text{cfl} + 2\,\text{cfl}^2 > 1$ for
cfl $> 1$; pure diffusion: $R(-4\,\text{vnn}) = 1 - 4\,\text{vnn} + 8\,\text{vnn}^2 > 1$ for vnn $> 1/2$), for every
limiter; with a larger value it is not, on a cell where that number sets the step (with cfl $= 1$ and vnn $> 1/2$ on every
cell with $b > 0$; with cfl $< 1$ where $b > (1 - \text{cfl})/(2\,\text{vnn} - \text{cfl})$).

These bounds are also
sufficient for the first-order reconstruction and for the limiters with a linearisation (van Leer, MC, van Albada)
([Local time step](../time-step.md#local-time-step)), and are the bound of the other slopes for minmod and superbee, for which no linear
limit is proven: their one-sided linearisations are the fully upwind slope, whose Heun limit on the checkerboard mode is
1/2, and the central slope, which Heun does not integrate stably at any Courant number; what is proven for them is the
bound of the total variation of the forward-Euler step, 2/3 for minmod and 1/2 for superbee, on equal cells in one
dimension (interface margin, above).

In two and three dimensions, with the additive rule of the local step, the bounds
are those of the checkerboard in every direction and are the same numbers (on cells skewed in all three pairs of
directions the viscous rate takes a factor that raises the diffusive threshold on those cells).  For the Euler and
Navier–Stokes equations linearised about a uniform state the convective bound is attained by the fastest wave with the
Roe, Rusanov and HLL-type fluxes in one dimension, in several dimensions with Rusanov on every state and with Roe and HLLC
on a state at rest; the diffusive bound is attained by the scalar that owns the largest diffusivity (the energy with
gases of Prandtl number near 0.7, the species, the turbulence variables) in the limit of a cell where the diffusion sets
the step.

The bound vnn = 1/2 is proven on a uniform mesh of equal cells
of any skew and aspect ratio (in 3-D with the factor that the local step takes on cells skewed in all three pairs of
directions), with frozen coefficients and away from boundaries, for the scalars exactly and for the momentum
conservatively ([Local time step](../time-step.md#local-time-step)); on cells of varying size or shape, next to boundaries and at the
axis of the wedge the local-step rule applies the same bound cell by cell, and its support there is the evidence of
that section.

So with $L_{\max} > 0$ and the redo, where the certificate redoes the attempts
(a recomputed map and an adaptive macro step), MOSE refuses a cfl above 1 and, in Navier–Stokes runs, a vnn above
1/2: these bounds are necessary for every sub-step that the certificate accepts to be linearly stable there.  A larger value would not show at
$t_n$, where the cells run within $1/\sigma$ of their step.  That a run with a larger value fails is not proven: an
unstable sub-step occurs only where the admissible step of a cell falls within the macro step by more than
$\sigma/\text{cfl}$ or $\sigma/(2\,\text{vnn})$, for the sub-steps of that macro step that remain.

When (4) is not
checked or only counted, and with the redo and a fixed map or a fixed macro step, where the certificate only counts,
nothing bounds the sub-steps after the start of the macro step, where every
cell runs within cfl/$\sigma$ and vnn/$\sigma$, and neither bound is imposed.  The two conditions are distinct: at
the start of the macro step every cell runs within $\Delta t^{\text{cap}}/\sigma$, so every cell, the coarse cells of a
face between levels included, has on its own width a Courant number of at most $\text{cfl}/\sigma$, 1/2 with cfl $\le 1$
and the default $\sigma = 2$, within the bound $1/(1+\theta)$ of the total variation above for every limiter (measured
with the limit of the finer neighbour, the coarse step reaches $2\,\text{cfl}/\sigma$; the interface margin keeps it
within $1/(1+\theta)$); within the macro step, with the redo, the certificate keeps
every sub-step within the linear stability limit of Heun, on the state where the sub-step starts.

For a cell next to a wall where the diffusion sets the step, with 1 µs its step
at the limit of Heun (a diffusion number $h\,D_{\max}\sum_d|\nabla\xi_d|^2$ of 1/2 on its state):

| | step at the start | diffusion number at the start | the certificate rejects above a diffusion number of |
|---|---|---|---|
| single rate, vnn 0.5 | 1 µs | 0.5, the limit | — (the step is computed again at every step) |
| multirate, vnn 0.5 | 0.5 µs | 0.25 | 0.5, the limit |
| multirate, vnn 0.98, which the redo does not allow | 0.98 µs | 0.49 | 0.98: between 0.5 and 0.98 an accepted sub-step is not linearly stable |

For the convection, cfl $\le 1$ puts the threshold of the certificate at the linear limit of Heun in the same way.  With
$L_{\max} = 0$ the macro step is the single-rate step, whose limits are not imposed
([Local time step](../time-step.md#local-time-step)).

**Measures without the certificate.**  When (4) is not checked the levels and
$H$ come from the state at the start of the macro step and stay fixed during
it: if the admissible step of a cell drops within the macro step, its
neighbours keep their steps.  The run measures (4) on the state reached at
$t_{n+1} = t_n + H$, whose admissible steps the next macro step computes
anyway:

$$
r_{post} = \max_c \frac{h_{\ell_c}}{\Delta t^{\text{cap}}_c(t_{n+1})},
\qquad
r_{nb} = \max_c\, \max_{v \in N(c)} \frac{h_{\ell_c}}{\Delta t^{\text{cap}}_v(t_{n+1})},
$$

with $N(c)$ the face neighbours of $c$ in its block; across a block
connection $h_{\ell_c} = h_{\ell_p}$, so the ratio with the partner $p$ is the
$r_{post}$ of $p$.  The last sub-step of $c$ ends at $t_{n+1}$: if the
admissible step of $v$ does not fall below $\Delta t^{\text{cap}}_v(t_{n+1})$
during that sub-step, $r_{nb} \le 1$ gives (4) for it, and $r_{post} \le 1$
gives the own limit of $c$; a value above 1 flags a possible violation.

The
measure is partial: it sees only the state at the end of the macro step (not
the earlier sub-steps) and only the face neighbours in the block (not the
cells that share an edge or a vertex).

## References

[8] W. Hundsdorfer, *Numerical Solution of Advection–Diffusion–Reaction Equations*, lecture notes, Thomas Stieltjes Institute, CWI, Amsterdam, 2000.

[13] N. Y. Gnedin, V. A. Semenov, A. V. Kravtsov, "Enforcing the Courant–Friedrichs–Lewy condition in explicitly conservative local time stepping schemes," *J. Comput. Phys.*, 359, 2018, 93–105, doi:10.1016/j.jcp.2018.01.008 (arXiv:1801.03108; section 2, conditions (3) and (4)).

[14] PETSc, `TSSetMaxStepRejections` (option `-ts_max_step_rejections`) in `src/ts/interface/ts.c` and the default `max_reject = 10` of `TSCreate` in `src/ts/interface/tscreate.c`; a step rejected more often fails with `TS_DIVERGED_STEP_REJECTED` (`src/ts/impls/explicit/rk/rk.c`), https://github.com/petsc/petsc, commit febf3a0.

[15] SUNDIALS, ARKODE: the defaults `MAXNCF` and `MAXCONSTRFAILS` (10) and `MAXNEF` (7) of `src/arkode/arkode_impl.h`, the failures of the nonlinear solver, of the inequality constraints and of the error test at which a step ends (`src/arkode/arkode.c`), set by `ARKodeSetMaxConvFails`, `ARKodeSetMaxNumConstrFails` and `ARKodeSetMaxErrTestFails` (`src/arkode/arkode_io.c`), https://github.com/LLNL/sundials, commit 312fc0f.

[16] Castro: `change_max` (1.1 by default, `Source/driver/_cpp_parameters`) in the check before and after the advance of `Source/driver/Castro_advance.cpp`, the fall of the time step tolerated within a step; `retry_subcycle_factor` (0.5) in `Source/driver/Castro_advance_ctu.cpp`, with `dt_cutoff` (1e-12) on the landing of the sub-steps, https://github.com/AMReX-Astro/Castro, commit 371ba40.

[17] E. Hairer, G. Wanner, the code DOPRI5, `WORK(2)`, the safety factor in step size prediction, 0.9 by default; and PETSc [14], the default `safety = 0.9` of `TSAdaptCreate` in `src/ts/adapt/interface/tsadapt.c`.
