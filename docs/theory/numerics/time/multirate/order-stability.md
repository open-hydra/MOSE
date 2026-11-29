# Multirate Analysis: Order and Stability

This appendix proves the two properties of the macro step that the section
[Recursive Heun scheme](recursive-heun.md) states: the second order on a
fixed mesh (Theorem 1) and the monotonicity for linear two-cell fluxes
(Theorem 2), with their hypotheses and their range, and what they give for a
map that changes from one macro step to the next (Corollary).

**Setting.**  The semi-discretisation is $y' = f(y) = \sum_k f_k(y)$, with $y$
the cell averages of the conservative variables (and of the turbulence
variables) and $k$ running over the faces (convective and diffusive fluxes),
the boundary records and the turbulence sources; $f_k$ depends only on the
cells of its stencil $S_k$.  The level map is nested ($|\ell_c - \ell_v| \le 1$
across every face, equal levels across connections), $h_\ell = H/2^\ell$, and
every stage is $U := U^0 + c_k\,(U - U^0 + h_\ell L(U))$ with $c = (1, \tfrac12)$:
Heun in the form of Shu and Osher [1], $U^{(1)} = U^0 + h\,L(Y^{(1)})$ and
$U^1 = U^0 + \tfrac h2\,[L(Y^{(1)}) + L(Y^{(2)})]$, where $Y^{(1)}$ and $Y^{(2)}$
are the stage vectors, the states that the whole stencil reads.

On a face
between a coarse level $m$ and a fine level $m+1$ the coarse side uses and
saves $G_s$ at its stage 1, the four fine stages accumulate
$A = \tfrac14\sum_{j=1}^4 G_j$, and the coarse side uses $2A - G_s$ at its
stage 2 without evaluating the face
([Conservative correction](recursive-heun.md#conservative-correction)).

Two facts carry both proofs.

**(F1) Weights and first moments.**  Every stage is linear in the evaluations
of $L$, and the correction replaces a flux by a linear combination of fluxes,
so a macro step updates a cell $c$ as
$U^{n+1}_c = U^n_c + \sum_k \sum_j w_{kj}\, f_{k,c}(Y_{kj})$, with weights
$w_{kj} > 0$ and stage times $t_{kj} \in [0, H]$ counted from $t_n$.  For every
pair of a cell and a face, $\sum_j w_{kj} = H$ and $\sum_j w_{kj}\, t_{kj} = H^2/2$:

- a face without correction, seen by a cell of level $\ell$: the $2^\ell$ Heun
  sub-steps put the weight $h_\ell/2$ at the times $m h_\ell$ and $(m+1) h_\ell$,
  $m = 0, \dots, 2^\ell - 1$, so $\sum w = 2^\ell h_\ell = H$ and
  $\sum w t = \sum_m \tfrac{h_\ell^2}{2}(2m+1) = \tfrac{h_\ell^2}{2}\,4^\ell = \tfrac{H^2}{2}$;
- the coarse side of a corrected face: on each of its sub-steps
  $[\tau, \tau + h]$ it receives $\tfrac h2\,(G_s + 2A - G_s) = hA$, the weight
  $h/4$ at the four fine stage times $\tau$, $\tau + h/2$, $\tau + h/2$ and
  $\tau + h$: $\sum w = h$ and $\sum w t = h\tau + h^2/2$, the moments of a face
  without correction on the same sub-step;
- the fine side of a corrected face: its own four stages, as a face without
  correction.

**(F2) Consistency of the stage vectors.**  Every evaluation reads, on its whole
stencil, $Y_{kj} = y^n + t_{kj}\, f(y^n) + O(H^2)$, with a constant that depends
on the mesh and the map but not on the stage time.  By induction over the
recursion: the cells of the level are read at the start of their sub-step or
at the predictor, $y(\tau) + O(H^2)$ and $y(\tau + h_\ell) + O(H^2)$ (each
sub-step is first-order consistent, and at most $2^L$ of them precede $\tau$);
the finer cells are at the stage time, because the finer levels complete their
sub-steps before the coarser corrector; a coarser cell of level $m$ is read
through the interpolant,
$\hat U_m(t) = U_m(\tau_m) + (t - \tau_m)\, f_m(Y(\tau_m)) = y_m(t) + O(h_m^2)$ for
$t \in [\tau_m, \tau_m + h_m]$, also when it is two or more levels coarser; the
ghost cells are set at the stage time, from boundary data of that time and
from cells for which (F2) holds.

## Theorem 1 (order on a fixed mesh)

*Hypotheses.*  (H1) The mesh and the level map are fixed.  (H2) $f \in C^2$ in a
neighbourhood of the trajectory (no hypothesis for a linear $f$).  (H3) The
recursion, the interpolant and the correction are those above: steps in the
ratio 2 between levels, nesting, equal levels across connections, bands of one
cell allowed, the coarse corrector reading the final values of the finer
cells.  (H4) Time-dependent boundary data are evaluated at the stage times.

*Statement.*  The macro step $\Psi_H$ satisfies $\Psi_H(y) - \varphi_H(y) = O(H^3)$,
with $\varphi_H$ the exact flow of $y' = f(y)$ over $H$ and a constant that
depends on $f$, the mesh and the map, not on where a cell lies with respect to
the faces between levels.  The error of the macro steps up to a time $T$ is
$O(H^2)$, uniformly over the cells, the cells next to the faces between levels
included.

*Proof.*  By (F2), $f_k(Y_{kj}) = f_k(y) + t_{kj}\, f_k'(y)\, f(y) + O(H^2)$, where
the Jacobian $f_k'$ involves only the components of $S_k$, on which (F2)
holds.  With (F1),

$$
\Psi_H(y) - y = \sum_k \Bigl(\sum_j w_{kj}\Bigr) f_k(y)
+ \sum_k \Bigl(\sum_j w_{kj}\, t_{kj}\Bigr) f_k'(y)\, f(y) + O(H^3)
= H f + \frac{H^2}{2}\, f' f + O(H^3),
$$

the expansion of $\varphi_H(y) - y$; for a linear $f = Ly$ the same count gives
$\Psi_H = I + HL + \tfrac{H^2}{2}L^2 + O(H^3)$.  The macro step is a composition
of $2^{L+2} - 2$ maps $Y \mapsto Y + h\,L(Y)$ and of linear combinations with
bounded coefficients, so it is Lipschitz with a constant $1 + CH$, $C$
proportional to $\|f'\|$.  Then $|e_{n+1}| \le (1 + CH)\,|e_n| + DH^3$ and
$|e_n| \le DH^2\,(e^{CT} - 1)/C$. ∎

*Remark 1 (the two differences from [10]).*  (i) The coarse corrector reads the
finer cells at their final values, $y_F(\tau + h) + O(h^3)$, where the scheme of
[10] reads their predictor, $y_F(\tau + h) + O(h^2)$: both satisfy (F2), and the
choice enters only the $O(H^3)$ term.  With two-cell fluxes the two choices
give the same scheme, since the face between levels is not evaluated again at
the coarse stage 2.  (ii) With several levels and bands of one cell, (F1) and
(F2) hold level by level, and a halo cell two or more levels coarser changes
only the constant, through $O(h_m^2)$.  Neither difference adds an order
condition.

*Remark 2 (range).*  The constant of Theorem 1 contains $\|f'\| \sim 1/\Delta x$:
the theorem holds for $H \to 0$ on a fixed mesh, which is what the order tests
of [Multirate Verification](../../../../vv/multirate/index.md) measure.  Where the limiter switches, and at the
switches of HLLC and of the turbulence models, (H2) fails locally, and the
local error of Heun itself is $O(H^2)$ there.  At a fixed Courant number
($H \propto \Delta x$) the theorem gives no bound (the Corollary below gives
one for linear two-cell fluxes).

At the coarse stage 2 the
coarse cells are at their forward-Euler predictor, with the error
$-\tfrac{h^2}{2}L^2 y$, and the finer cells at their final values, with an
error $O(h^3)$.  A flux that reads both sides of a face between levels (the
MUSCL slope of the coarse cell next to the face, the HLLC flux, the diffusive
flux) sees a jump $O(h^2)$ in the errors of its stencil, and its error,
$O(h^2)$, differs by as much from that of the next face: the error of the
state is $h \cdot O(h^2)/\Delta x = O(h^2)$ per macro step in the two cells of
the face, with opposite signs.

The local error is then $O(H^2)$ next to a face
between levels and $O(H^3)$ elsewhere: first order locally, as the
conventional boundary data of [7].

## Theorem 2 (monotonicity for linear two-cell fluxes)

*Hypotheses.*  $dU_i/dt = \sum_j \beta_{ij}\,(U_j - U_i)$ with $\beta_{ij} \ge 0$, the
flux of every face being a linear function of its two cells alone: the
first-order upwind flux ($\beta_{ij} = |a_f| A_f/V_i$ for the upwind neighbour,
with $a_f$ the normal velocity through the face of area $A_f$, and 0 for the
downwind one) and the central diffusion ($\beta_{ij} = D A_f/(\delta_f V_i)$, with
$\delta_f$ the distance between the two cell centres), on any mesh and in any
dimension (the diffusive flux of MOSE is this two-cell flux for a scalar on orthogonal cells; on skewed cells it also
reads the neighbours along the face).

With the upwind flux the velocity field has no discrete divergence
($\sum_f a_f A_f = 0$ over the faces of every cell, $a_f$ outward); this form
is then the conservative scheme of the face fluxes $|a_f| A_f U_j$, also in the
macro step, where every cell sends its outflow at its own stage values (on a
corrected face too: $2A - G_s = |a_f| A_f\,U_i^{(1)}$ when the coarse cell $i$
is upwind), and the conservation in the statement uses it.

The load of cell
$i$ with its step $h_i = H/2^{\ell_i}$ is
$x_i = h_i \sum_j \beta_{ij}$; the forward-Euler step
$(1 - x_i)\,U_i + h_i\sum_j \beta_{ij}U_j$ is positive for $x_i \le 1$, and on a
Cartesian mesh $x_i = h_i\sum_d\bigl(|a_d|/\Delta x_d + 2D/\Delta x_d^2\bigr)$,
the ratio of $h_i$ to the local step with CFL = 1 and VNN = 1/2
([Local time step](../time-step.md#local-time-step)).  Any nested map, any number of levels,
and:

- (C1) $x_i \le 1$ for every cell;
- (C2) $x_i \le 2\,c(x_j)$, with $c(x) = 1 - x + x^2/2 - x^3/8$, on every face
  where a finer cell $j$ feeds a coarser cell $i$ ($\beta_{ij} > 0$,
  $\ell_j = \ell_i + 1$).

*Statement.*  The matrix $M$ of the macro step has non-negative entries,
$M\mathbf 1 = \mathbf 1$ and $\mathbf 1^T V M = \mathbf 1^T V$, with $V$ the diagonal
of the cell volumes.  Hence $\|M\|_\infty = 1$ (maximum principle),
$\|M\|_{1,V} = 1$ (conservation and positivity) and $\|M\|_{2,V} \le 1$, and the
same holds for every product of macro steps, with different maps.

*Proof.*  By induction over the recursion, every stage vector, interpolant and
end-of-sub-step state is a combination of the values at $t_n$ with
non-negative coefficients that sum to 1; such combinations are preserved by
composition, and the only coefficient that can become negative arises in the
coarse corrector.  Take a cell $i$ on a sub-step $[\tau, \tau + h]$, $h = h_i$.
Stage 1 gives $U_i^{(1)} = (1 - x_i)\,U_i^0 + h\sum_j \beta_{ij}\,\hat U_j(\tau)$, a
convex combination by (C1), $\hat U_j$ being the neighbour at the stage time
(its state, or its interpolant, itself a convex combination).

On a corrected
face with a finer neighbour $j$ the four fine stages read the coarse cell at
$\eta = 0, \tfrac12, \tfrac12, 1$, whose mean is $(U_i^0 + U_i^{(1)})/2$, so
$2A - G_s = \beta_{ij}\,[\,2\bar U_j - U_j(\tau) - U_i^{(1)}\,]$, with $\bar U_j$ the
mean of the four fine stage vectors.  Stage 2 then gives

$$
U_i^1 = \Bigl(1 - \frac{x_i}{2}\Bigr)U_i^0 - \frac{x_i}{2}\,U_i^{(1)}
+ \frac h2 \sum_{j\ \text{not finer}} \beta_{ij}\,\bigl[\hat U_j(\tau) + \hat U_j(\tau + h)\bigr]
+ h \sum_{j\ \text{finer}} \beta_{ij}\,\bar U_j .
$$

With $U_i^{(1)}$ substituted, $U_i^0$ has the coefficient $1 - x_i + x_i^2/2 > 0$;
a neighbour that is not finer contributes
$\tfrac h2\,\beta_{ij}(1 - x_i)\,\hat U_j(\tau) + \tfrac h2\,\beta_{ij}\,\hat U_j(\tau + h)$,
non-negative by (C1); a finer neighbour contributes $h\beta_{ij}\,(c_j - x_i/2)$
on $U_j(\tau)$, with $c_j$ the coefficient of $U_j(\tau)$ in $\bar U_j$, plus
non-negative terms.  The four fine stage vectors carry $U_j(\tau)$ with the
coefficients 1, $1 - x_j$ (the predictor), at least $1 - x_j + x_j^2/2$ (the
state after the first fine sub-step: the diagonal of Heun,
$I + hL + h^2L^2/2$, plus non-negative products) and at least
$(1 - x_j)(1 - x_j + x_j^2/2)$ (the predictor of the second fine sub-step), so
$c_j \ge c(x_j)$, and (C2) makes the coefficient non-negative.

A cell of a
band of one cell is coarse on one side and fine on the other, and falls in the
cases above.  The rows sum to 1 because a constant is an exact solution (every
flux of a constant vanishes, and with it $A$, $G_s$ and the correction); the
columns weighted by the volumes sum to 1 because every face gives its two
sides the same impulse with opposite signs (in the conservative form of the
hypotheses), also through the correction ($h_m A$ on either side).

$M \ge 0$ with $M\mathbf 1 = \mathbf 1$ gives
$\|M\|_\infty = 1$; with $\mathbf 1^T V M = \mathbf 1^T V$ it gives
$\|M\|_{1,V} = 1$; and since the rows are convex,
$(MU)_i^2 \le \sum_j M_{ij}U_j^2$ (Jensen), so
$\sum_i V_i\,(MU)_i^2 \le \sum_j V_j U_j^2$. ∎

*Remark 3 (threshold).*  $c$ decreases on $[0, 1]$, with $c(1) = 3/8$, and
$2c(x) \ge x$ exactly when $x^3/4 - x^2 + 3x - 2 \le 0$, that is for
$x \le x^* = 0.8603$: $x_i \le 0.86$ for every cell implies (C1) and (C2).  The
threshold is exact for the pure upwind flux with the finer cell upstream.
With the additive local-step rule and $h_c \le \Delta t_c/\sigma$, writing
$r_c = \sum_d |a_d|/\Delta x_d$ and $r_v = \sum_d D/\Delta x_d^2$,

$$
x = h\,(r_c + 2r_v) \le \frac{r_c + 2r_v}{\sigma\,(r_c/\text{cfl} + r_v/\text{vnn})}
\le \frac{\max(\text{cfl},\, 2\,\text{vnn})}{\sigma},
$$

0.4 with $\sigma = 2$, cfl 0.8 and vnn 0.4.  A single-rate Heun step is
positive up to $x = 1$ (Hundsdorfer [8], §6.1, pp. 49–50): the faces between
levels cost at most 14 % of the positivity step.  On a mesh of equal rectangular cells with constant coefficients, with
cfl $\le 1$ and, in Navier–Stokes
runs, vnn $\le 1/2$, the bounds that the redo imposes when $L_{\max} > 0$
([Non-local CFL condition](nonlocal-cfl.md)), and the default $\sigma = 2$, every cell starts the macro step with
$x \le 1/2$ (in Euler runs $r_v = 0$ and $x \le \text{cfl}/\sigma$), below $x^*$: (C1) and (C2) hold for every map that
the level rule builds, whatever the limiter of the run (the loads are those of the first-order fluxes of Theorem 2), for
every $\sigma \ge 2$, with or without the interface margin; with a smaller
$\sigma$ they hold while $\max(\text{cfl}, 2\,\text{vnn})/\sigma \le x^*$.

Within the macro
step the certificate of (4) (with the redo) accepts, on the state at every start $\tau$ of a sub-step, a cell with $x \le 1$, the load of
(C1), and the finer
cell of a face between levels, at a start that it shares with the coarser one ($\hat h = 2h$), with $x \le 1/2$, where
$2c(1/2) = 1.22 > 1$, the load of (C2).  Theorem 2 takes the coefficients fixed within the macro step; when they change,
these bounds at the starts of the sub-steps are what the certificate checks, not a theorem.

The bound
$x \le \max(\text{cfl}, 2\,\text{vnn})/\sigma$ is written for a mesh of equal rectangular cells with constant
coefficients; on other rectangular cells the load of the diffusion can exceed $2r_v$
([Stability Conditions](../time-step.md)), and on skewed cells the diffusion of MOSE is not a two-cell flux and
is outside Theorem 2.

*Remark 4 (what Theorem 2 does not cover).*  With a limited reconstruction the
coarse corrector is
$U_i^1 = \tfrac12 U_i^0 + \tfrac12\,[\,U_i^{(1)} + h\,\tilde L_i(Y^{(2)})\,]$, where
$\tilde L$ has, on a face between levels, the extrapolation $2A - G_s$ (twice
the mean of the fine fluxes minus the flux at $\tau$) in place of a flux: it
is not a convex combination of forward-Euler steps.  For a monotone flux
$G = aU$, $2A - G_s = a\,(2\bar U_j - U_j(\tau))$ leaves the range of the values
when the fine value decreases fast.

In the linear two-cell case this is the
term $-\tfrac{x_i}{2}\,h\beta_{ij}\,U_j(\tau)$ that $c_j$ absorbs above; with a
limiter the corresponding coefficient depends on the limiter at different
times, and the argument by convex combinations, by which Heun inherits the
properties of its forward-Euler stages, does not go through at the faces
between levels.  Outside Theorem 2 are also HLLC on the Euler and
Navier–Stokes equations, the turbulence sources, the terms of the
axisymmetric wedge (faces 200, which are not two-cell fluxes) and shocks that
cross faces between levels.

## Corollary (every sequence of maps)

*Hypotheses.*  The macro steps $n = 0, \dots, N-1$ take the steps $H_n \le H$,
with $\sum_n H_n = T$, and nested maps $M_n$ with levels in
$\{0, \dots, L\}$, $L$ fixed.  $M_n$ and $H_n$ may depend on the numerical
solution $y_n$: the map rebuilt at every macro step, the levels raised by a
redo, a step shortened to land on an output instant.  The error
$e_n = y_n - y(t_n)$ is taken against the exact solution of $y' = f(y)$ on the
same mesh, as in Theorem 1.

*Statement.*  (a) On a fixed mesh, under (H2)–(H4) and for $H$ small enough,
$|e_N| \le DH^2\,(e^{CT} - 1)/C$, with $D$ and $C$ the largest constants of
Theorem 1 over the nested maps.  (b) In the setting of Theorem 2, with every
$M_n$ within (C1) and (C2) for its step $H_n$ (as the maps of the level rule
are, on a mesh of equal rectangular cells with constant coefficients, with cfl $\le 1$, vnn $\le 1/2$ and
$\sigma \ge 2$, Remark 3), let the
second and third time derivatives of the exact
solution be bounded on $[0, T]$ by $K_2$ and $K_3$ independently of the mesh
(since $y^{(k)}(t) = e^{tL} L^k y(0)$ and $e^{tL}$ is non-negative with unit
row sums, bounds on $L^2 y(0)$ and $L^3 y(0)$ suffice), and let $|B|$ bound the
volume of the cells within $2^{L+2}$ cells of a face between levels of every
$M_n$. Then

$$
\|e_N\|_\infty \le c_L K_2\, T H, \qquad
\|e_N\|_{1,V} \le \Bigl(c_L K_2\,\frac{|B|}{H} + \frac{K_3\,|\Omega|}{6}\Bigr)\, T H^2,
$$

with $c_L$ that depends only on $L$ and $|\Omega|$ the volume of the domain.
At a fixed Courant number ($H \propto \Delta x$), with faces between levels of
bounded total area on a quasi-uniform family of meshes, $|B| = O(\Delta x)$:
the error is $O(H)$ in the maximum norm and $O(H^2)$ in the volume-weighted
$L^1$ norm, for every sequence of maps, a face between levels that travels
with a wave included.

*Proof.*  In both parts
$e_{n+1} = [\Psi_{H_n}^{M_n}(y_n) - \Psi_{H_n}^{M_n}(y(t_n))] + \tau_n$, with
$\tau_n = \Psi_{H_n}^{M_n}(y(t_n)) - y(t_{n+1})$ the local error of the map
$M_n$ on the exact solution: every bound below holds for every admissible map,
so the choice of $M_n$ from the numerical solution does not enter.  (a) On a
fixed mesh the nested maps are finitely many, so the largest constants exist,
$|e_{n+1}| \le (1 + CH_n)\,|e_n| + DH_n^3$, and
$|e_N| \le DH^2 \sum_n H_n\, e^{C(T - t_{n+1})} \le DH^2\,(e^{CT} - 1)/C$; for
$H$ small enough, by induction, the numerical solution stays in the
neighbourhood of (H2).

(b) The macro step is linear, $y_{n+1} = M_n y_n$, so
$e_N = \sum_n M_{N-1} \cdots M_{n+1}\, \tau_n$, and every product has norm 1 in
$\|\cdot\|_\infty$ and in $\|\cdot\|_{1,V}$ (Theorem 2).  Take every value that
the macro step computes (start state, predictor, interpolant, end of a
sub-step) with its deviation from the exact solution at its time.  A predictor
is a convex combination, by (C1), of values read at $\tau$, and adds the
remainder $y_i(\tau + h) - y_i(\tau) - h\,y_i'(\tau)$, at most $h^2 K_2/2$; an
interpolant adds at most $h_m^2 K_2/8$; a corrector adds at most twice the
largest deviation of the values it reads (the weights of each face sum to $h$,
and $h \sum_j \beta_{ij} \le 1$) and a quadrature error at most $h^2 K_2$ (the
weights of each face have the moments of (F1), and
$|\beta_{ij}\,(y_j'' - y_i'')| \le 2\beta_{ij} K_2$).

Over the at most
$2^{L+2} - 2$ stages of a macro step every deviation, $\tau_n$ included, stays
within $c_L K_2 H_n^2$.  The value of a cell after the macro step depends only
on the cells within $2^{L+2}$ cells of it (each stage reads face neighbours);
if they all have its level $\ell$, it is the value after $2^\ell$ single-rate
Heun steps of $h_\ell$, whose rows there are non-negative with unit sums
(by (C1), since $I + hL + \tfrac{h^2}{2}L^2 = \tfrac12 I + \tfrac12 (I + hL)^2$),
each with the local error $y(\tau + h) - (I + hL + \tfrac{h^2}{2}L^2)\,y(\tau)$,
at most $h^3 K_3/6$: $|\tau_{n,i}| \le 2^\ell h_\ell^3 K_3/6 \le K_3 H_n^3/6$. With $\sum_n H_n^2 \le HT$ and $\sum_n H_n^3 \le H^2 T$ the bounds follow. ∎

Part (b) holds in the setting of Theorem 2 only: outside it (Remark 4) the
bound of the products of macro steps is missing, and at a fixed Courant number
no bound is proven.  Part (a) holds on a fixed mesh, with constants that grow
with $1/\Delta x$ (Remark 2).  In the maximum norm the order 1 is what the
errors of order $H^2$ of the $T/H$ macro steps give when they add up on the
same cells, as next to a face between levels that travels with a wave at its
speed.

## Proposition (the margin on condition (4))

*Setting.*  $\Delta t_c$ is the admissible step of cell $c$ for the attempt: the local step at $t_n$, a positive finite
number ([Local steps](levels.md)), lowered by a redo to the smallest value that the cell showed;
$\Delta t_c(\tau)$ its value at the start $\tau$ of a sub-step, as the certificate evaluates it.  $v \sim c$ runs over the
face neighbours of $c$ in its block, every one of them on the process of $c$.  $\varepsilon = 10^{-12}$ and

$$
H_{\text{cap}} = \min_c\ 2^{\ell_c} \min\Bigl(\frac{\Delta t_c}{\sigma},\ \min_{v \sim c} \frac{\Delta t_v}{\kappa}\Bigr)
$$

over all the processes, for a nested map with equal levels across connections.

*Hypotheses.*  (M1) $\sigma \ge 2$, $L_{\max} > 0$, the interface margin on (with the redo or alone).
(M2) $\kappa = \max(\text{cfl}\,(1+\theta), \kappa_0)$ with $1 < \kappa_0 \le 2$ and $\text{cfl}\,(1+\theta) \le \sigma$ (from
cfl $\le 1$, which the redo imposes, with $\theta \le 1$ and $\sigma \ge 2$), so $1 < \kappa \le \sigma$.  (M3) $H \le (1 + \varepsilon)\, H_{\text{cap}}$: true of every
attempt with an adaptive macro step, since the redo halves $H$ while it is above that bound of the map it has rebuilt, a target and
a halving only shorten $H$, and a landing lengthens it by at most $\varepsilon H$ plus half a unit in the last place of the time
(a relative $1.1\cdot10^{-16}\,t/H$, above $\varepsilon$ when $H < 10^{-4}\,t$); (a) then holds with that larger $\varepsilon$, without
consequence next to $1 - 1/\kappa_0$. No hypothesis on the mesh, the state, the limiter, the fluxes, the number of dimensions, of blocks or of
processes.

*Statement.*

(a) If $\Delta t_v(\tau) \ge \Delta t_v/\kappa$ for every cell $v$ and every start $\tau$ of its sub-steps in the attempt,
the certificate finds no violation.  So every rejection of a violation of (4) comes from a cell whose admissible step fell by more
than $1 - 1/\kappa \ge 1 - 1/\kappa_0$ within the macro step.

(b) The margin raises a cell $c$ only where a face neighbour has $\Delta t_c/\Delta t_v > \sigma/\kappa$.  Where no face
of the mesh has that jump, the levels and $H$ are those of the rule without the margin, to the bit.

(c) Before nesting and connections the level of a cell is at most the largest level that its own term gives to the cell or to
one of its face neighbours.  So the margin does not propagate through the rule, and the deepest level does not change.

(d) In the adaptive step without a target, on a map built for $H_{\text{try}} = 2^{L}\Delta t_{\min}/\sigma$,
$2^{-\varepsilon} H_{\text{try}} \le H_{\text{cap}} \le H_{\text{try}}$: the first $H$ does not depend on $\kappa$, to a
relative $7\cdot10^{-13}$.

*Proof.*  (a) Take $v$ and a start $\tau$ of a sub-step.  If a face neighbour $g$ of $v$ in the block is one level coarser and
starts a sub-step at $\tau$, then $\hat h_v = h_{\ell_g} = H/2^{\ell_g}$, and $v \sim g$ gives in $H_{\text{cap}}$ the
term $2^{\ell_g} \Delta t_v/\kappa$, so $\hat h_v \le (1 + \varepsilon) \Delta t_v/\kappa$ by (M3).  Otherwise $\hat h_v =
h_{\ell_v} \le (1 + \varepsilon) \Delta t_v/\sigma \le (1 + \varepsilon) \Delta t_v/\kappa$ by (M2).

A neighbour across a connection has
the level of $v$, so it is never the coarser one, and a finer neighbour does not enter $\hat h_v$.  By hypothesis the
last member is at most $(1 + \varepsilon) \Delta t_v(\tau)$, the test of the certificate.  (b) The rule takes for $c$ the larger
of $\sigma H/\Delta t_c$ and $\kappa H/\Delta t_v$, $v \sim c$; the second exceeds the first only if
$\Delta t_c/\Delta t_v > \sigma/\kappa$.

Without that jump every cell has the first in the rule, and in
$H_{\text{cap}}$ the term of $v$ is not below that of $c$.  (c) $\kappa H/\Delta t_v \le \sigma H/\Delta t_v$ by (M2), and the
formula of the levels is monotone: the margin term of $c$ asks at most the level of the own term of $v$; it reads the local
steps of the neighbours, not their levels.  (d) By (c) the cell with $\Delta t_{\min}$ keeps level $L$, the rules cannot
take it higher (their fixed point does not exceed the largest level of the rule), and its term is $H_{\text{try}}$, so
$H_{\text{cap}} \le H_{\text{try}}$.

Every level satisfies $\log_2 x \le \ell_c + \varepsilon$ for both terms $x$ of the rule, so every
term of $H_{\text{cap}}$ is at least $2^{-\varepsilon} H_{\text{try}}$; no level is cut at $L_{\max}$, since $x \le 2^{L}$ by
(c).  ∎

*The extremes.*  cfl $\to 0$ gives $\kappa = \kappa_0$, the same relative fall.  At $\text{cfl}\,(1+\theta) = \kappa_0$ the two
terms of $\kappa$ meet, and at $\text{cfl}\,(1+\theta) = \sigma$, which (M1) and (M2) allow only with $\sigma = 2$, $\theta = 1$ and
cfl 1, the margin is the term of the cell itself.  With $\sigma > 2$ a coarse neighbour of a cell at the limit of its level is raised only if $\kappa > \sigma/2$;
(a) holds as it stands.

With $\sigma < \kappa$, outside (M1) and (M2), a cell at the limit of its own term has, at a start
that no coarser neighbour shares, $\hat h_v = \Delta t_v/\sigma$, and a fall of its admissible step by more than
$1 - 1/\sigma$ rejects the attempt: with $\sigma = 1$, every fall.  A cell with no neighbour in its block has no margin term.  At $L_{\max}$ a level can be cut, after a redo,
and (a) holds in that case too, because it rests on the term of $H_{\text{cap}}$ and not on the level.

With $L_{\max} = 0$ the margin
is off and there is no face between levels.  At $\kappa = 1$, $\sigma = 2$ (a) leaves no room: a cell at the limit of its level with a
coarser neighbour has $\hat h_v = \Delta t_v$.

*What it does not say.*  It does not say that (4) is sufficient (the source gives no proof either [13]); that a front is
not rejected (a fall by more than $1 - 1/\kappa$ is necessary for a rejection, not sufficient; where it happens, (4) asks for it); how much the raised cells cost, which depends on how many
faces have the jump of (b); or why $\kappa_0$ is 1.1, a value taken from another code (section
[Non-local CFL condition](nonlocal-cfl.md)).

With a fixed macro step (M3) fails, and there the certificate only counts.
A map with the margin is a nested map, so Theorem 1, Theorem 2, the Corollary and Appendix B hold for it as for any other.

## References

[1] C.-W. Shu, S. Osher, "Efficient implementation of essentially non-oscillatory shock-capturing schemes," *J. Comput. Phys.*, 77(2), 1988.

[7] M. H. Carpenter, D. Gottlieb, S. Abarbanel, W.-S. Don, "The theoretical accuracy of Runge–Kutta time discretizations for the initial boundary value problem: a study of the boundary error," *SIAM J. Sci. Comput.*, 16(6), 1241–1252, 1995, doi:10.1137/0916072 (ICASE Report 93-83, 1993).

[8] W. Hundsdorfer, *Numerical Solution of Advection–Diffusion–Reaction Equations*, lecture notes, Thomas Stieltjes Institute, CWI, Amsterdam, 2000.

[10] G. Jeanmasson, I. Mary, L. Mieussens, "On some explicit local time stepping finite volume schemes for CFD," *J. Comput. Phys.*, 397, 2019, 108818, doi:10.1016/j.jcp.2019.07.017 (Prop. RK2: section on the second-order scheme and its conservative correction).

[13] N. Y. Gnedin, V. A. Semenov, A. V. Kravtsov, "Enforcing the Courant–Friedrichs–Lewy condition in explicitly conservative local time stepping schemes," *J. Comput. Phys.*, 359, 2018, 93–105, doi:10.1016/j.jcp.2018.01.008 (arXiv:1801.03108; section 2, conditions (3) and (4)).
