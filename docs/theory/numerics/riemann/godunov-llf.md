# Godunov and Lax–Friedrichs

The two ends of the range: the exact solution of the Riemann problem, which is the most accurate and the most expensive, and the Lax–Friedrichs fluxes, which are the simplest and the most dissipative.

## Godunov (Exact Solver)

The exact Riemann solver computes the entropy-satisfying weak solution to the
Riemann problem by iterating on the contact velocity and pressure simultaneously.

**Algorithm**:

1. Rotate left/right states into normal–tangential frame.
2. Initial guess from Riemann invariants:
   $\displaystyle R_L^+ = v_{n,L} + \frac{2\,a_L}{\gamma - 1},\qquad
   R_R^- = v_{n,R} - \frac{2\,a_R}{\gamma - 1}$
3. Newton–Raphson on $v_n^\ast$ (contact velocity) until the
   pressure jump $|p_L^\ast - p_R^\ast|$ vanishes.
   For each iteration the 1-D shock/rarefaction relations of each wave
   family are evaluated.
4. Sample the full wave structure at the interface ($x/t = 0$).
5. Compute fluxes from the interface state.

Most accurate solver available; higher computational cost
(Newton–Raphson with up to 1000 iterations).

## Lax–Friedrichs Family

Simple, globally stable first-order solvers based on Lax–Friedrichs averaging.
They serve as robust fallback options and as dissipative building blocks in
more sophisticated schemes.

### Local Lax–Friedrichs (LLF) / Rusanov

Average flux with global dissipation proportional to the maximum eigenvalue magnitude:

$$
\mathbf{F}_{\frac{1}{2}} =
\tfrac{1}{2}\bigl(\mathbf{F}_L + \mathbf{F}_R\bigr)
- \tfrac{1}{2}\,\Lambda_{\max}\,(\mathbf{U}_R - \mathbf{U}_L)
$$

where the spectral radius (worst-case wave speed) is

$$
\Lambda_{\max} = \max\!\bigl(|v_{n,L} - a_L|,\;|v_{n,L} + a_L|,\;
                              |v_{n,R} - a_R|,\;|v_{n,R} + a_R|\bigr)
$$

**Characteristics:**  
- **Unconditionally stable** and robust  
- Simplest implementation (no eigenvalue decomposition)  
- Extreme dissipation; smears all features (shocks, contacts, acoustics)  
- Useful as a debugging baseline and emergency fallback  

**Cost:** Very low.
