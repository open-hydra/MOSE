# Roe Family

**Physical principle:**
Roe solvers linearise the Riemann problem about a special **Roe-averaged state** and decompose the jump between the left and right states onto the **eigenvectors** of the resulting flux Jacobian. Each wave (two acoustic, one entropy, two shear) is upwinded by the sign of its own eigenvalue, giving sharp resolution of every wave family.

$$
\mathbf{F}_{\frac{1}{2}} =
\tfrac{1}{2}(\mathbf{F}_L + \mathbf{F}_R)
- \tfrac{1}{2}\sum_i |\lambda_i|\,\alpha_i\,\mathbf{r}_i ,
\qquad
\mathbf{U}_R - \mathbf{U}_L = \sum_i \alpha_i\,\mathbf{r}_i
$$

with eigenvalues $\lambda_i = \{\tilde v_n - \tilde a,\ \tilde v_n,\ \tilde v_n,\ \tilde v_n,\ \tilde v_n + \tilde a\}$
and Roe-averaged eigenvectors $\mathbf r_i$.

The standard Roe flux is accurate and low-cost but suffers two well-known issues:
it admits expansion shocks without an **entropy fix**, and — crucially for this
code's target applications — it is **not accurate in the low-Mach limit**: its
momentum dissipation contains a term $\sim \tfrac{1}{2}\rho a\,\Delta v_n$ that
is $\mathcal{O}(1/M)$ too large. MOSE therefore exposes the low-Mach-corrected
variant directly.

## LMRoe (Rieper, 2011)

**Low-Mach fix for Roe.** The asymptotic analysis shows the offending term is the **jump in the normal velocity** $\Delta v_n$ carried by the acoustic waves. Rieper's remedy is a one-line change: multiply that jump by the local Mach number before forming the acoustic wave strengths,

$$
\Delta v_n \;\longrightarrow\; \phi\,\Delta v_n ,
\qquad
\phi = \min\!\bigl(1,\; \tilde M\bigr),
\quad
\tilde M = \frac{|\tilde v_n| + |\tilde v_t|}{\tilde a},
$$

applied **only** to the two acoustic characteristics. Eigenvalues, eigenvectors, and the entropy/shear wave strengths are **unchanged**. This removes the $\mathcal{O}(1/M)$ momentum dissipation while leaving density, shear, and energy dissipation at their correct level.

A floor $\phi = \max(M_{co}, \min(1,\tilde M))$ is retained, set by the shared
low-Mach cutoff Mach $M_{co}$: without it
$\phi \to 0$ at stagnation points removes the acoustic pressure–velocity coupling
and re-introduces odd–even (checkerboard) modes. See
[Low-Mach Cutoff Mach](low-mach-cutoff.md) for how to choose it.

**Advantages:**
- Accurate in the incompressible limit on a fixed mesh — preserves vortices and
  acoustic-scale structures that standard Roe/HLLC diffuse away.
- Trivial, parameter-light, and **time-accurate** (a pure flux modification — it
  does not touch the time integration).
- Robust: the eigen-structure is untouched, so there is no preconditioning
  singularity at stagnation.

**Disadvantages:**
- Mildly under-dissipative if the floor is too small (amplitude overshoot /
  checkerboard noise).
- For *steady-state convergence acceleration* it offers nothing — it is an
  accuracy fix, not a preconditioner.

## MiczekRoe (Miczek, Roepke & Edelmann, 2015)

**Preconditioned Roe** for the low-Mach regime. Where LMRoe rescales a single
jump, MiczekRoe applies a full **preconditioner** $\mathbf P$ to the Roe
dissipation, $\tfrac12\,\mathbf P^{-1}|\mathbf P\mathbf A|\,(\mathbf U_R-\mathbf U_L)$,
which rebalances *all* wave speeds so the acoustic and convective scales become
comparable as $M\to 0$. The preconditioner is built from a limited local Mach

$$
\mu = \min\!\bigl(1,\ \max(M_{\text{loc}},\,M_{co})\bigr),
\qquad \delta = \tfrac{1}{\mu}-1,
$$

so $\delta\to 0$ ($\mathbf P\to\mathbf I$) recovers the standard Roe flux for
$M\ge 1$. The floor $M_{co}$ is the **same**
cutoff Mach used by the other low-Mach solvers; here it prevents the
$\delta=1/\mu-1\to\infty$ singularity of the preconditioner at stagnation.

**Advantages:**
- Designed to also **accelerate steady convergence** at low Mach (a genuine
  preconditioner, not only an accuracy fix).

**Disadvantages:**
- The preconditioner couples the eigen-structure, so it is more intrusive and
  less time-accurate than LMRoe; validated in MOSE at $M=0.1$, but
  checkerboard-prone at $M=10^{-3}$ under explicit time stepping (the reference
  uses implicit integration).
