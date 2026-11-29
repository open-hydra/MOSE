# Multirate Analysis: Total Variation at a Level Face

This appendix proves the bound of the total variation that the section
[Non-local CFL condition](nonlocal-cfl.md) states for the limited reconstruction, in a restricted setting: the
advection equation in one dimension, two levels and one face between them (Theorem 3), and three levels with a band of one
cell (Theorem 3b), with the reconstruction of MOSE on cells of different widths.  It is a bound, not the TVD
property: one macro step can raise the total variation, by terms local to the faces between levels (Remark 6).

**Setting.**

- (B1) $u_t + a\,u_x = 0$, $a > 0$ constant, on cells $I_j$ of widths $\Delta x_j$, with cell averages $u_j$ and a constant
  state on each side far from the face between levels; $d_j = u_j - u_{j-1}$ is the difference across the face $j - \tfrac12$
  and $TV(u) = \sum_j |d_j|$.  The weights $w^+_j = \Delta x_j/(\Delta x_j + \Delta x_{j+1})$ and
  $w^-_j = \Delta x_j/(\Delta x_{j-1} + \Delta x_j)$ satisfy $w^+_{j-1} + w^-_j = 1$ and are $\tfrac12$ on cells of equal
  width.  The face between levels lies between the cells 0 and 1, the cell 1 downstream; $\rho = \Delta x_0/\Delta x_1$ is the
  ratio of the upstream to the downstream width there, and $r$ the ratio of the coarse to the fine width ($\rho = r$ with the
  coarse cell upstream, $\rho = 1/r$ with the fine cell upstream).
- (B2) The reconstruction of MOSE, with the distances between the cell centres
  $l^0_j = (\Delta x_{j-1} + \Delta x_j)/2$ and $l^1_j = (\Delta x_j + \Delta x_{j+1})/2$ and the half width $\Delta x_j/2$, and the
  upwind flux $a\,q_{j+1/2}$: $q_{j+1/2} = u_j + s_j$ with $s_j = \hat\phi_j\,w^+_j\,\Delta_+u_j$,
  $r'_j = (\Delta_-u_j/\Delta_+u_j)\,(l^1_j/l^0_j)$, $\hat\phi_j = \min(\phi(r'_j),\ 1/w^+_j,\ r'_j/w^-_j)$ for $r'_j > 0$ and
  $\hat\phi_j = 0$ for $r'_j \le 0$, and $s_j = 0$ when $\Delta_+u_j = 0$.  The limiter receives the bounds
  $l^1_j/(\Delta x_j/2) = 1/w^+_j$ and $l^0_j/(\Delta x_j/2) = 1/w^-_j$, which keep the face value between $u_j$ and $u_{j+1}$;
  with minmod and the first-order reconstruction they never act.  The small term ($10^{-30}$) added to the
  denominator of the ratio of the slopes is left out.  On cells of equal width the bounds are 2 and $2r'_j$, which no limiter of
  (B3) exceeds, and this is the form of the interface margin above.
- (B3) The limiter: $\phi(r) = 0$ for $r \le 0$, and $0 \le \phi(r) \le 2\theta$, $0 \le \phi(r)/r \le 2\theta$ for $r > 0$,
  with the $\theta$ of the interface margin: 0 with the first-order reconstruction, $\tfrac12$ for minmod, 1 for van Leer, MC
  and superbee.  Van Albada, whose $\phi$ is negative for $-1 < r < 0$, is outside.
- (B4) Two levels with the macro step of MOSE: the coarse cells advance with $H$ and the fine cells with $h = H/2$, with the
  Courant numbers $\lambda_j = aH/\Delta x_j$ and $\mu_j = ah/\Delta x_j$.  The coarse stage 1 at $t_n$; the two Heun
  sub-steps of the fine cells, whose four stages read the coarse cells through the interpolant at the fractions
  $0, \tfrac12, \tfrac12, 1$ of $H$; the coarse stage 2, which reads the fine cells at their final values.  On the face between
  levels the coarse cell uses and saves its flux $G_s$ at its stage 1, each fine stage adds a quarter of its flux to $A$, and
  the coarse cell uses $2A - G_s$ at its stage 2 ([Conservative correction](recursive-heun.md#conservative-correction)).
- (B5) Every cell satisfies $c_j\,(1 + \min(2\theta w^-_j, 1)) \le 1$, with $c_j$ its own Courant number ($\lambda_j$ or
  $\mu_j$); on cells of equal width this is $c_j\,(1+\theta) \le 1$ (Remark 5).

A forward-Euler stage on a state $w$ (the values that the stage reads on its whole stencil) updates the cells of its level as
$w'_j = w_j - c_j\,(q_{j+1/2} - q_{j-1/2})$, with the face values of $w$.

**Lemma 1 (incremental form of a stage).**  For every state $w$ and cell $j$ there are
$\alpha_j \in [0, \min(2\theta w^+_j, 1)]$ and $\beta_j \in [0, \min(2\theta w^-_j, 1)]$ with
$s_j = \alpha_j\,(w_{j+1} - w_j) = \beta_j\,(w_j - w_{j-1})$, so that

$$
q_{j+1/2} - q_{j-1/2} = B_j\,(w_j - w_{j-1}), \qquad
B_j = 1 + \beta_j - \alpha_{j-1} \in [\,1 - \min(2\theta w^+_{j-1}, 1),\ 1 + \min(2\theta w^-_j, 1)\,] \subset [0, 2].
$$

*Proof.*  If $\Delta_+w_j = 0$ or $r'_j \le 0$, then $s_j = 0$: take $\alpha_j = \beta_j = 0$.  Otherwise take
$\alpha_j = w^+_j\,\hat\phi_j$ and, since $(l^1_j/l^0_j)\,w^+_j = w^-_j$, $\beta_j = w^-_j\,\hat\phi_j/r'_j$.  By (B2) and (B3),
$0 \le \hat\phi_j \le \phi(r'_j) \le 2\theta$ and $0 \le \hat\phi_j/r'_j \le \phi(r'_j)/r'_j \le 2\theta$, and by (B2)
$\hat\phi_j \le 1/w^+_j$ and $\hat\phi_j/r'_j \le 1/w^-_j$: so $\alpha_j \le \min(2\theta w^+_j, 1)$ and
$\beta_j \le \min(2\theta w^-_j, 1)$.  Then $q_{j+1/2} - q_{j-1/2} = (w_j - w_{j-1}) + s_j - s_{j-1}$, with
$s_j = \beta_j\,(w_j - w_{j-1})$ and $s_{j-1} = \alpha_{j-1}\,(w_j - w_{j-1})$, and $\alpha_{j-1} \le 1$, $\beta_j \le 1$ give
$0 \le B_j \le 2$. ∎

So $B_j \ge 0$ at every face, the face between levels included, on cells of any widths.  The bound of $\beta_j$ does not depend
on the width of the downstream cell: the slope of a cell that leaves through a face is written with its upstream difference,
whatever lies downstream, and the two sides of the face between levels can be treated apart.

**Lemma 2 (a region with a ghost upstream).**  Let $J = \{j_a, j_a + 1, \dots\}$ be consecutive cells that end in a constant
state or in an outflow cell $j_b$ (one whose slope reads a cell outside $J$), $g = w_{j_a - 1}$ the value upstream of $J$ (the
ghost), and $TV_J(w; g) = |w_{j_a} - g| + \sum_{j \in J,\ j > j_a} |w_j - w_{j-1}|$.  If (B5) holds in $J$, a forward-Euler stage on
$J$ with the ghost fixed gives

$$
TV_J(w'; g) \le TV_J(w; g) - c_{j_b}B_{j_b}\,|w_{j_b} - w_{j_b - 1}|,
$$

without the last term when $J$ ends in a constant state.

*Proof.*  By Lemma 1, $w'_{j_a} - g = (1 - c_{j_a}B_{j_a})(w_{j_a} - g)$ and
$d'_j = (1 - c_jB_j)\,d_j + c_{j-1}B_{j-1}\,d_{j-1}$ for $j > j_a$.  By Lemma 1 and (B5),
$0 \le c_jB_j \le c_j\,(1 + \min(2\theta w^-_j, 1)) \le 1$ in $J$.  Taking absolute values and summing, each
$c_{j-1}B_{j-1}|d_{j-1}|$ cancels the $-c_{j-1}B_{j-1}|d_{j-1}|$ of the row before; the outflow term remains. ∎

**Lemma 3 (a Heun sub-step).**  (a) Let $\tilde w = \tfrac12 w + \tfrac12 E_2(E_1(w))$, with $E_k$ a forward-Euler stage on $J$
with the ghost $g_k$, under the hypotheses of Lemma 2.  Then
$TV_J(\tilde w; g_2) \le TV_J(w; g_1) + |g_2 - g_1|$.
(b) If $J$ starts at a constant state and ends in an outflow cell $j_b$, then
$TV_J(\tilde w) \le TV_J(w) - D$, with
$D = \tfrac12\,c_{j_b}\,(B^{(1)}_{j_b}|d^{(1)}_{j_b}| + B^{(2)}_{j_b}|d^{(2)}_{j_b}|) \ge |\tilde w_{j_b} - w_{j_b}|$, the
superscripts naming the two stages.

*Proof.*  $TV_J(\cdot\,; g)$ is convex.  (a) $TV_J(\tilde w; g_2) \le \tfrac12\,TV_J(w; g_2) + \tfrac12\,TV_J(E_2E_1w; g_2)$, with
$TV_J(w; g_2) \le TV_J(w; g_1) + |g_2 - g_1|$ and, by Lemma 2 twice,
$TV_J(E_2E_1w; g_2) \le TV_J(E_1w; g_1) + |g_2 - g_1| \le TV_J(w; g_1) + |g_2 - g_1|$.  (b) Lemma 2 twice, and
the convexity; $\tilde w_{j_b} - w_{j_b} = -\tfrac12\,c_{j_b}(B^{(1)}_{j_b}d^{(1)}_{j_b} + B^{(2)}_{j_b}d^{(2)}_{j_b})$. ∎

## Theorem 3 (total variation at a face between levels)

*Statement.*  Under (B1)–(B5), one macro step with one face between levels gives

$$
TV(u^{n+1}) \le TV(u^n) + R,
$$

with $R$ as follows.

- *Coarse cell upstream* (cells $j \le 0$ coarse, $j \ge 1$ fine).  Let $p_0$ be the predictor of the cell 0,
  $d^p_0 = p_0 - p_{-1}$, $X = B^0_0\,d_0$ and $Y = B^1_0\,d^p_0$ the increments of Lemma 1 of the cell 0 at its two stages
  without the correction, and $\delta_0$ the change that the correction makes to the cell 0.  Then

  $$
  R = \tfrac12\lambda_0\,(|X| - |Y| + |X - Y|) + 2|\delta_0|
  \le \lambda_0\,\bigl[(1 + \tfrac32\theta)\,|d_0| + \theta\,|d^p_0|\bigr]
  \le \lambda_0\,\bigl[(1 + \tfrac52\theta)\,|d_0| + \theta\,|d_{-1}|\bigr],
  $$

- *Fine cell upstream* (cells $j \le 0$ fine, $j \ge 1$ coarse).  Let $\Phi = 2A - G_s$ and $\Phi_H$ be the face values that
  the cell 1 uses at its stage 2 with and without the correction (without it, from the fine cells at their final values),
  $d^{(s)}_0$ the difference of the last fine cell at the fine stage $s$ ($d^{(1)}_0 = d_0$) and $d^{n+1}_0$ at the end, and
  $m = \mu_0\,(1 + \theta) \le 1$.  Then

  $$
  R = \lambda_1\,|\Phi - \Phi_H| \le \lambda_1\,\bigl[(m + 3\theta)\,|d_0| + (m + 4\theta)\,|d_{-1}|
  + (\tfrac34 m + 3\theta)\,|d_{-2}| + (\tfrac14 m + \tfrac54\theta)\,|d_{-3}| + \tfrac14\theta\,|d_{-4}|\bigr],
  $$

The bounds of $R$ take the two cells upstream of the face of equal width (otherwise $\theta$ becomes $\min(2\theta w^-_0, 1)$ in
them).

*Proof, coarse cell upstream.*

1. *Regions.*  The coarse region $C = \{\dots, -1, 0\}$ reads the fine cells only in the slope $s_0$, which leaves through the
   face $\tfrac12$: written as $s_0 = \beta_0\,(w_0 - w_{-1})$ with $\beta_0 \in [0, \min(2\theta w^-_0, 1)]$, whatever the
   fine cell, it makes $C$ a region with the outflow cell 0, and $B_j \ge 0$ in $C$.  The fine region $F = \{1, 2, \dots\}$ reads
   the cells $-1$ and 0 through the interpolant: its ghost is $g(\tau) = u_0 + \tau\,(p_0 - u_0)$ at the fraction $\tau$ of $H$,
   and $w_{-1}$ enters only $\alpha_0 \in [0, \min(2\theta w^+_0, 1)]$, $w^+_0 = \rho/(\rho + 1)$; $B_j \ge 0$ for $j \ge 1$
   (Lemma 1).  $TV(u) = TV_C(u) + TV_F(u_F; u_0)$.
2. *Fine region.*  The four fine stages have the ghosts $g(0)$, $g(\tfrac12)$ and $g(\tfrac12)$, $g(1)$.  Lemma 3(a) on the
   two fine sub-steps (entry cell 1, $c = \mu_1$) gives $TV_F(u^{n+1}_F; p_0) \le TV_F(u_F; u_0) + |p_0 - u_0|$, the path
   of the ghost being monotone, of length $|p_0 - u_0|$; then
   $TV_F(u^{n+1}_F; u^{n+1}_0) \le TV_F(u^{n+1}_F; p_0) + |u^{n+1}_0 - p_0|$.
3. *Coarse region without the correction.*  The cells $j \le -1$ take the coarse Heun step, whose faces read no fine cell.
   With $v_0$ the Heun value of the cell 0 with its own flux at both stages, Lemma 3(b) gives
   $TV_C(\dots, u^{n+1}_{-1}, v_0) \le TV_C(u) - \tfrac12\lambda_0\,(|X| + |Y|)$.
4. *Correction.*  The cell 0 receives on the face $\tfrac12$ the mean of the four fine face values in place of the mean of its
   own two.  With $q_{1/2} = w_0 + \beta_0\,(w_0 - w_{-1})$ on each state, the parts $w_0$ have the same mean,
   $\tfrac14\,(u_0 + 2g(\tfrac12) + p_0) = \tfrac12\,(u_0 + p_0)$, and the interpolated differences are
   $(1 - \tau)\,d_0 + \tau\,d^p_0$, so that

   $$
   \delta_0 = -\lambda_0\,\bigl[(-\tfrac14\beta^{(1)} + \tfrac18\beta^{(2)} + \tfrac18\beta^{(3)})\,d_0
   + (\tfrac18\beta^{(2)} + \tfrac18\beta^{(3)} + \tfrac14\beta^{(4)} - \tfrac12\beta^{c})\,d^p_0\bigr],
   $$

   with $\beta^{(s)}$ that of the cell 0 at the fine stage $s$ and $\beta^c$ at its own stage 2: $|\delta_0| \le
   \lambda_0\,\theta\,(\tfrac14|d_0| + \tfrac12|d^p_0|)$ with the cells $-1$ and 0 of equal width.  Only the last difference of
   $C$ changes: $TV_C(u^{n+1}) \le TV_C(\dots, u^{n+1}_{-1}, v_0) + |\delta_0|$.
5. *Sum.*  With $|p_0 - u_0| = \lambda_0|X|$, $v_0 - p_0 = \tfrac12\lambda_0\,(X - Y)$ and
   $|u^{n+1}_0 - p_0| \le |v_0 - p_0| + |\delta_0|$, steps 2–4 give
   $TV(u^{n+1}) - TV(u^n) \le \lambda_0|X| + \tfrac12\lambda_0|X - Y| - \tfrac12\lambda_0(|X| + |Y|) + 2|\delta_0| = R$.
   Then $\tfrac12(|X| - |Y| + |X - Y|) \le |X| \le (1 + \theta)\,|d_0|$, and $|d^p_0| \le |d_0| + |d_{-1}|$ by Lemma 2 on the
   coarse cells, whose coefficients lie in $[0, 1]$. ∎

*Proof, fine cell upstream.*

1. *Regions.*  The fine region $F = \{\dots, -1, 0\}$ reads the cell 1 only in the slope $s_0 = \beta_0\,(w_0 - w_{-1})$,
   $\beta_0 \in [0, \min(2\theta w^-_0, 1)]$: it is a region with the outflow cell 0, with $B_j \ge 0$.  The coarse region
   $G = \{1, 2, \dots\}$ has the fine cell 0 as its ghost, and $B_1 = 1 + \beta_1 - \alpha_0$ lies in
   $[1 - \min(2\theta\rho/(\rho + 1), 1),\ 1 + \min(2\theta/(\rho + 1), 1)] \subset [0, 2]$; $B_j \ge 0$ for $j \ge 2$.  $TV(u) = TV_F(u_F) + TV_G(u_G; u_0)$.
2. *Fine region.*  Lemma 3(b) on the two fine sub-steps gives $TV_F(u^{n+1}_F) \le TV_F(u_F) - D_1 - D_2$, with
   $|u^{n+1}_0 - u_0| \le D_1 + D_2$.
3. *Coarse region without the correction.*  The coarse Heun step reads the ghost at $u_0$ at its stage 1 (face value $G_s$) and
   at $u^{n+1}_0$ at its stage 2 (face value $\Phi_H$); Lemma 3(a), with the entry cell 1 and $c = \lambda_1$, gives
   $TV_G(u^H; u^{n+1}_0) \le TV_G(u_G; u_0) + |u^{n+1}_0 - u_0|$.  Here (B5) of the cell 1 is used, since $B_1$ reaches
   $1 + \min(2\theta/(\rho + 1), 1)$.
4. *Correction.*  It changes the cell 1 only, by $\tfrac12\lambda_1\,(\Phi - \Phi_H)$, and the cell 1 enters two terms of
   $TV_G$: $TV_G(u^{n+1}_G; u^{n+1}_0) \le TV_G(u^H; u^{n+1}_0) + \lambda_1|\Phi - \Phi_H|$.
5. *Sum.*  Steps 2–4 give $TV(u^{n+1}) \le TV(u^n) + R$.
6. *The form of $R$.*  With $A = \tfrac14\sum_s q_{1/2}(S_s)$ over the states $S_s$ of the four fine stages, $G_s = q_{1/2}(S_1)$
   and $q_{1/2}(S) = w_0 + \beta_0\,(w_0 - w_{-1})$ on each state, $\Phi - \Phi_H = \tfrac12\,[q_{1/2}(S_2) + q_{1/2}(S_3) +
   q_{1/2}(S_4)] - \tfrac12\,q_{1/2}(S_1) - q_{1/2}(S^{n+1})$, with $S^{n+1}$ the fine cells at their final values.  The parts
   $w_0$, through the Heun stages of the fine cell 0, give $\tfrac12\mu_0\,(B^{(4)}_0d^{(4)}_0 - B^{(1)}_0d^{(1)}_0)$, and the
   slopes give $\tfrac12\,(\beta^{(2)}d^{(2)}_0 + \beta^{(3)}d^{(3)}_0 + \beta^{(4)}d^{(4)}_0) - \tfrac12\beta^{(1)}d^{(1)}_0 -
   \beta^{n+1}d^{n+1}_0$; with $B \le 1 + \theta$ and $\beta \le \theta$ on cells of equal width,
   $R \le \lambda_1\,[\tfrac12 m\,(|d^{(1)}_0| + |d^{(4)}_0|) + \theta\,(\tfrac12\sum_s |d^{(s)}_0| + |d^{n+1}_0|)]$.
7. *Locality.*  In $F$ a stage gives $|d'_j| \le |d_j| + |d_{j-1}|$ (Lemma 2, coefficients in $[0, 1]$): on the coefficients of
   $|d_0|, |d_{-1}|, \dots$ a stage adds the vector shifted by one cell upstream.  From $[1]$ this gives $[1, 1]$ after the
   first stage, $[1, 1, \tfrac12]$ at the end of the first sub-step, $[1, 2, \tfrac32, \tfrac12]$ after the third stage and
   $[1, 2, 2, 1, \tfrac14]$ at the end, which in step 6 give the bound of the statement. ∎

## Corollary (a solution Lipschitz continuous next to the face)

Let $\Delta x_*$ be the largest distance between the centres of two neighbouring cells among those whose differences $R$
reads (with cells of equal width within each level, $\Delta x_* = \Delta x_0$).  If $u$ is Lipschitz continuous with the constant
$K$, the cell averages have $|u_j - u_{j-1}| \le K\,(\Delta x_{j-1} + \Delta x_j)/2$.  If up to $T = NH$ every difference that
$R$ reads is at most $K\Delta x_*$, Theorem 3 summed over the $N$ macro steps gives, with the coarse cell upstream (the
first bound of $R$),

$$
TV(u^N) \le TV(u^0) + (1 + \tfrac52\theta)\,a K T\,\frac{\Delta x_*}{\Delta x_0},
$$

and with the fine cell upstream

$$
TV(u^N) \le TV(u^0) + (1 + 3\theta)\,a K T\,\frac{\Delta x_*}{\Delta x_1} .
$$

This is the form $TV(\bar u^n) \le TV(\bar u^0) + CT$ of Theorem 4.2 of Hoang et al. [11], here for the finite-volume scheme of
MOSE, and like theirs it asks the solution to be regular next to the face.  Each estimate is for one macro step and carries no
memory from one macro step to the next: it holds for every position of the face at every macro step, that is for every
sequence of two-level maps, with the regularity next to the face at every macro step.

Of the step, the proof uses only (B5), the own Courant number of every cell with the weights of the widths of (B1): not the coarse step measured on the first fine cell, which
the hypothesis (4.15) of [11] bounds and which in MOSE the interface margin bounds.

*Remark 5 (the step condition).*  With one time step for all the cells of a level, $c_j\,(1 + \min(2\theta w^-_j, 1)) \le 1$
follows from $c\,(1 + \theta) \le 1$, and at a face from a coarser to a finer cell (B5) asks nothing more.  At a face from a
finer to a coarser cell with $r > 1$ it asks, of the coarse cell downstream, $\lambda_1\,(1 + \min(2\theta r/(r + 1), 1)) \le 1$:
with $\theta = 1$ (van Leer, MC, superbee) this is $\lambda_1\,(1 + \theta) \le 1$; with $\theta = \tfrac12$ (minmod) it is
$\lambda_1\,(1 + r/(r + 1)) \le 1$, which $\lambda_1\,(1 + \theta) \le 1$ does not give.

Where the convective limit rules,
$\lambda_1 \le \text{cfl}/\sigma$, so with minmod $\text{cfl} \le \sigma/(1 + r/(r + 1))$ suffices, and $\text{cfl} \le \sigma/2$
for every $r$: with $\sigma = 2$, every $r$ with cfl 1, the largest cfl that the redo allows when $L_{\max} > 0$, so
the bound on cfl gives (B5) for every $r$ and every limiter.  It is a hypothesis of the proof, not a condition shown to be
necessary.

*Remark 6 (what the bound does not give).*  The total variation can grow at a face between levels, at first order too: with
the coarse cell upstream, $\lambda_0 = \mu_1 = 1$, cells of widths 1 and $\tfrac12$, $u_j = 0$ for $j \le -1$ and $u_j = 1$
for $j \ge 0$, the macro step gives 0.5 to the cell 0 and 0.375, 0.75, 0.875, 1 to the fine cells: the values stay in
$[0, 1]$, as Theorem 2 says, and the total variation goes from 1 to 1.25.

Away from the face between levels, on cells of any
widths, the stages of one level do not raise the total variation (Lemma 2).  More than three levels, three levels in another arrangement, several dimensions, systems, nonlinear fluxes, and the
positivity and the maximum principle at the faces between levels are outside this appendix.

## Theorem 3b (three levels, a band of one cell)

*Statement.*  Under (B1)–(B3) and (B5), let the map have three levels, with steps $H$, $H/2$ and $H/4$,
and one cell of the middle level (the band) between the coarse and the fine cells, in either order along the flow; the macro step is
the recursion above, every coarser cell read by a stage is taken at its interpolant at the stage time (the coarse cells also by the
stages of the fine cells, two levels finer), and the correction acts on both faces between levels, each with its own accumulator, the
band being the fine side of one face and, once per sub-step, the coarse side of the other.

Then one macro step gives
$TV(u^{n+1}) \le TV(u^n) + R_A + R_B$, with $R_A$ the remainder $R$ of Theorem 3 at the face between the coarse cells and the band
(the band in place of the fine cell or of the fine region) and $R_B$ the sum, over the two sub-steps of the band, of the remainder $R$
of Theorem 3 at the face between the band and the fine cells, with the band as the coarse cell and its own Courant number
$\mu_b = aH/(2\Delta x_b)$; with the fine cells upstream, $R_A$, the remainder of the downstream face, also carries one half of the remainder of the
upstream face in the second sub-step of the band, the correction that the band receives there.

With the coarse cells upstream every
difference read by $R_A + R_B$ lies at $t_n$ in the cells $-1$, $0$ and the band, and with $\theta = 1$ and a width ratio of 2,
$R_A + R_B \le \lambda_0\,(3.5\,|d_0| + |d_{-1}|) + \mu_b\,(7.34\,|d_b| + 5.34\,\lambda_0\,|d_0|)$, so that
$TV(u^N) \le TV(u^0) + 17.2\,aKT\,\Delta x_*/\Delta x_0$ when those differences stay below $K\Delta x_*$ up to $T = NH$.  With the fine
cells upstream the remainders read the differences of the last fine cell and of the band at the stages of the band; with $\theta = 1$
and a width ratio of 2, if every difference they read stays below $K\Delta x_*$, $TV(u^N) \le TV(u^0) + 13\,aKT\,\Delta x_*/\Delta x_2$,
$\Delta x_2$ the width of the coarse cells.

(B5) is required of the band with its own Courant number and, with the fine cells
upstream, of the first coarse cell after the band with $\min(2\theta \cdot 2/3, 1)$ (Remark 5).  As Theorem 3, this is a bound and not the
TVD property: the total variation can grow at a face between levels (Remark 6).

*Outline of the proof.*  Lemmas 1–3 hold as they stand.  The one new step is Lemma 3 written for a region of one cell: a band $b$ with
Courant number $c$ that takes a Heun sub-step with the ghosts $g_1$ and $g_2$, with $X$ and $Y$ the increments of Lemma 1 at its two
stages and $\tilde v_b$ the value of the sub-step, has $|\tilde v_b - g_2| \le |w_b - g_1| + |g_2 - g_1| - \tfrac12 c\,(|X| + |Y|)$.

The recursion is
nested: within each sub-step of the band, the band and the fine cells form the configuration of Theorem 3, with the band as the
coarse cell; on the scale of the macro step, the band and the fine cells together take the place of the fine region of Theorem 3
towards the coarse cells, with the same path of the ghost.  With the fine cells upstream the band reads the fine cell at its current
value and the coarse cells read the band at its final value; the correction that the band receives in its second sub-step reappears
in the remainder of the downstream face. Each face between levels then gives its own remainder.

## References

[11] T.-T.-P. Hoang, L. Ju, W. Leng, Z. Wang, "High order explicit local time stepping methods for hyperbolic conservation laws," *Math. Comp.*, 89(324), 2020, 1807–1842, doi:10.1090/mcom/3507 (arXiv:1905.09705).
