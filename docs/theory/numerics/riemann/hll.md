# HLL Family

**Physical principle:**
HLL solvers approximate the exact Riemann solution by **bracketing the entire wave fan between two bounding waves**.
Instead of resolving each acoustic/contact wave individually (as in Roe), HLL computes a single
intermediate state across the entire fan, leading to unconditional stability.

**Key variants:**  
- **HLLE:** Two-wave solver; very robust but highly dissipative  
- **HLLC:** Three waves (contact explicitly resolved); sharp contacts, may oscillate at shocks  
- **HLLC-PC:** Low-Mach preconditioned HLLC (steady)  
- **HLLC+Chen:** All-speed low-Mach shock-stable HLLC (Chen et al. 2020)  
- **HLLE++, HLLC+Tramel:** Tramel variants with improved eigenvalue handling and shock detection  

The Harten–Lax–van Leer (HLL) solvers form a family of approximate Riemann solvers
that compute the flux by integrating over a simplified wave structure. They avoid
the expensive eigenvalue decomposition of the Roe solver while maintaining strong
stability properties. The key idea is to **replace the exact Riemann fan with two or
three waves** (left shock/rarefaction, contact/shear, and right shock/rarefaction)
and integrate the conserved variables across these waves.

## Wave Speed Estimates (Batten)

All HLL variants solve a limited Riemann problem by estimating **two bounding wave speeds**
$S_L$ (leftmost) and $S_R$ (rightmost) that bracket the entire wave structure.
MOSE takes the estimates that Batten et al. (1997) recommend, those of Einfeldt et al.
with the Roe average (Batten's eq. 51), and bounds them by zero:

$$
S_L = \min\!\bigl(0,\;v_{n,L} - a_L,\;\tilde{v}_n - \tilde{a}\bigr),\qquad
S_R = \max\!\bigl(0,\;v_{n,R} + a_R,\;\tilde{v}_n + \tilde{a}\bigr)
$$

where $\tilde{v}_n$ and $\tilde{a}$ are **Roe-averaged** values. The Roe average with
sqrt-weighting $w = \sqrt{\rho_L/\rho_R}$ is:

$$\tilde{v}_n = \frac{w\,v_{n,L} + v_{n,R}}{w + 1}, \quad
\tilde{a}^2 = (\tilde{\gamma} - 1)\Bigl(\tilde{H} - \tfrac{1}{2}|\tilde{\mathbf{v}}|^2 + \tilde{c}_v\tilde{T} - \tilde{e}\Bigr),
\quad \tilde{\gamma} = 1 + \tilde{R}/\tilde{c}_v$$

with $\tilde{H}$, $\tilde{T}$ and $\tilde{R}$ the Roe averages of the total enthalpy, the temperature and the gas
constant, and $\tilde{c}_v$ and $\tilde{e}$ the averages of the specific heats and of the internal energies of the
species. For a single calorically perfect gas this is the sound speed of
Batten et al. (their p. 1563), $\tilde{c}^2 = (\gamma - 1)\bigl(\tilde{H} - \tfrac{1}{2}|\tilde{\mathbf{v}}|^2\bigr)$.

The zero is not in Batten's eq. (51), $S_L = \min(v_{n,L} - a_L,\;\tilde{v}_n - \tilde{a})$,
$S_R = \max(v_{n,R} + a_R,\;\tilde{v}_n + \tilde{a})$; in Batten et al. the zero appears
where the flux or the intermediate state is selected, their eqs. (23)–(26): $\mathbf{F}_L$ when $S_L > 0$,
$\mathbf{F}_R$ when $S_R < 0$.

**Purpose of the bounds:**
- $\max(0, \ldots)$ ensures $S_R \geq 0$ (rightmost wave travels right or stalls)  
- $\min(0, \ldots)$ ensures $S_L \leq 0$ (leftmost wave travels left or stalls)  
- The Roe averages provide entropy-consistent estimates that capture expansion fans correctly  

## HLLE

The simplest two-wave variant: assumes the entire Riemann fan collapses to a single
intermediate state. The flux is computed as a conservative average:

$$
\mathbf{F}_{\frac{1}{2}} =
\frac{S_R\,\mathbf{F}_L - S_L\,\mathbf{F}_R
+ S_L\,S_R\,(\mathbf{U}_R - \mathbf{U}_L)}{S_R - S_L}
$$

**Characteristics:**
- **Unconditionally stable** (mathematically proven; often called entropy-stable)  
- Highly dissipative, especially on **contact discontinuities** and **shear layers**  
- Diffuses small-amplitude acoustic waves and material interfaces  
- Recommended as a fallback when more sophisticated solvers fail  

**Use cases:** Extremely strong shocks, near-vacuum flows, severe transients.

## HLLC (Batten, 1997)

**Three-wave solver:** Explicitly resolves the **contact discontinuity** to overcome HLLE's 
excessive diffusion of material interfaces.

**Contact-wave speed:** Computed from pressure and momentum balance:

$$
S^\ast =
\frac{p_R - p_L + \rho_L\,v_{n,L}(S_L - v_{n,L})
                 - \rho_R\,v_{n,R}(S_R - v_{n,R})}
     {\rho_L(S_L - v_{n,L}) - \rho_R(S_R - v_{n,R})}
$$

**Intermediate pressure:** Pressure continuity constraint gives

$$
p^\ast =
\rho_L\,(v_{n,L} - S_L)(v_{n,L} - S^\ast) + p_L
$$

**Advantages:**  
- Exact contact-wave resolution for smooth flows  
- Sharp material interface tracking  
- Moderate cost increase over HLLE

**Disadvantages:**  
- Can show oscillations at strong shocks (carbuncle)  
- Requires stabilization for robustness  

**Recommendation:** Use HLLC+Tramel instead for adaptive shock-aware fallback.

## HLLC-PC

HLLC with the signal speeds of the preconditioned system:

$$
S_{L,R} = v^\ast \mp c^\ast,\qquad
v^\ast = v_n\,(1-\alpha),\qquad
c^\ast = \sqrt{\alpha^2 v_n^2 + U_r^2},\qquad
\alpha = \tfrac{1}{2}\bigl(1 - U_r^2/a^2\bigr),
$$

taken on the left (right) state and on the average of the two with the weights $\sqrt\rho$, and bounded by
zero, before the star states of HLLC. $U_r$ is the reference velocity of the Weiss–Smith preconditioning, at most
$a$ ([Time Integration](../time/preconditioning.md#reference-velocity-of-the-preconditioning)); where $U_r = a$ the
speeds are $v_n \mp a$. The solver goes with the preconditioned update, which serves steady runs. It is the only flux that takes $U_r$: with it the dissipation scales with $U_r$, so
the pressure of a flow at Mach number $M$ fluctuates by $O(M^2)$, the incompressible limit, where a flux scaled with $a$
gives $O(M)$ ([Time Integration](../time/preconditioning.md#preconditioned-update)).

Keep the floor fraction $\varepsilon$ below
the Mach number of the flow (about $M/10$): the floor $\varepsilon a$ of $U_r$ otherwise brings back the dissipation of
a speed of sound.

## HLLC+Chen (Chen et al., 2020)

A genuine **all-speed** HLLC (Chen, Lin, Li & Yan, *SIAM J. Sci. Comput.* 42(4),
2020). It is the standard HLLC star flux plus a single correction term
(their Eq. 3.25):

$$
\mathbf{F}^{\ast+}_K = \mathbf{F}^{\ast}_K +
\frac{\varphi_L \varphi_R}{\varphi_R - \varphi_L}
\bigl[\,0,\ (f^\ast\!-\!1)\,\Delta U\,\hat{\mathbf n} + \zeta\,\Delta\mathbf{u}_t,\ (f^\ast\!-\!1)\,\Delta U\,S^\ast\,\bigr]^T
$$

with $\varphi_K = \rho_K(S_K - U_K)$. Two effects, on the normal and transverse
velocity jumps respectively:

- **Low-Mach fix:** the $f(M)$ factor (Thornber interface Mach) scales away the
  $\mathcal O(a)$ pressure dissipation that makes plain HLLC over-diffuse at low
  Mach — added to **both** momentum and energy to recover the correct $M^2$
  pressure *and* density scaling. The interface Mach is floored,
  $M \to \max(M_{co}, M)$, by the shared low-Mach cutoff Mach
  (see [Low-Mach Cutoff Mach](low-mach-cutoff.md)).
- **Carbuncle cure:** a transverse shear dissipation, active only near strong
  shocks via the **multidimensional** pressure-ratio sensor $g = 1 - h^{M}$
  (where $h$ scans the neighbouring interfaces, shared with AUSM+M's sensor) and
  the factor $\zeta = g\,S_K/(S_K - S^\ast)$. The same $g$ also restrains the
  low-Mach $f^\ast$ near shocks (in place of the paper's separate sonic sensor).

It reduces to plain HLLC at $M\ge 1$ in smooth flow; its only tuning is the shared
low-Mach cutoff $M_{co}$ (the floor on the interface Mach).

**Advantages:** all-speed accuracy + carbuncle robustness in one solver; cheap
(a small add-on to HLLC). In MOSE testing it held the Gresho vortex at
$M=10^{-3}$ (peak velocity 0.995 vs exact 1.0, vs 0.91 for plain HLLC) and gave a
Sod profile essentially identical to HLLC. **Recommendation:** excellent default
for **reacting / low-Mach + shock** problems.

## HLLC+Tramel (Tramel, 2009)

Hybrid solver that **adaptively blends HLLC and HLLE** using a shock-detection parameter.

**Hybrid blending formula:**

Given a shock-detection indicator $\beta \in [0,1]$ computed from pressure gradients
(see [Shock Detection](../spatial/shock-detection.md)):

$$\mathbf{F}_{\frac{1}{2}} = \beta\,\mathbf{F}_{\text{HLLC}} + (1-\beta)\,\mathbf{F}_{\text{HLLE}}$$

| Regime | $\beta$ | Solver | Characteristic |
|:------:|:-------:|:------:|----------------|
| Smooth flow (no shock) | 1 | HLLC | Sharp contact waves, lower dissipation |
| Shock / discontinuity | 0 | HLLE | Maximum dissipation, unconditionally stable |

With the sensor of Tramel, which HLLC+Tramel takes unless another sensor is chosen, $\beta$ has only
these two values ([Shock Detection for Hybrid Solvers](selection.md#shock-detection-for-hybrid-solvers)).

**Use cases:**  
- Flows with shock-boundary layer interactions  
- Unsteady shock-contact interactions  
- Carbuncle-prone geometries (e.g., blunt bodies) where HLLC exhibits instabilities  

**Recommended:** Excellent all-around choice for compressible flows with mixed subsonic/supersonic regions and shocks.

## HLLE++ (Tramel, 2009)

Tramel's improved variant of HLLE for better shear-layer resolution.

**Key modification:**

For the contact and shear waves HLLE++ takes the Roe eigenvalue $|\tilde{v}_n|$ itself,
blended with the HLLE eigenvalue as below.
This change preserves **Eulerian shear waves** (pure tangential velocity jumps)
that would otherwise be artificially diffused by standard HLLE.

**Eigenvalue scaling:**

HLLE++ blends Roe eigenvalues with HLLE eigenvalues via a parameter $\beta$:

$$\lambda_i^{++} = \beta\,\lambda_i^{\text{Roe}} + (1-\beta)\,\lambda_i^{\text{HLLE}}$$

For the normal eigenvalue: $ \lambda_1^{\text{Roe}} = |\tilde{v}_n|\quad \text{(not } \max(|\tilde{v}_n|, \tilde{a})\text{)} $

For acoustic eigenvalues, Harten–Hyman entropy correction is applied.

**Advantages:**  
- Sharp contact and shear resolution at moderate additional cost

**Disadvantages:**  
- Less robust at strong normal shocks than HLLE

## Rotated HLLC / HLLE

Described for reference: MOSE does not offer this flux.

Alternative hybrid approach using a **frame rotation** aligned with the local
velocity-difference direction.

**Concept:**

Instead of a single scalar $\beta$, this variant rotates the Riemann problem
into a frame where the velocity vector $\mathbf{v}_R - \mathbf{v}_L$ is normal.
The rotated problem is then solved with a blend of HLLC and HLLE, and the result
is rotated back.

**Advantages over scalar-$\beta$ blending:**  

- Better handling of **oblique shocks** and **shear layers** at non-normal angles  
- Natural detection of flow-aligned discontinuities  
- Smooth transition between solvers in multi-dimensional problems  

**Trade-off:** Additional rotation overhead; primarily beneficial for flows with
complex shock orientations.

**Comparison:**
While HLLC+Tramel uses shock detection in the original frame, the rotated variant
senses shock proximity through the velocity-difference orientation, providing
a complementary robustness mechanism for angled discontinuities.
