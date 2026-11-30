# AUSM Family

**Physical principle:**
AUSM solvers exploit the **splitting of flux into convective (mass-driven) and pressure-driven components**.
Instead of decomposing along eigenvectors, AUSM splits the interface velocity into upwinded parts
and the interface pressure via smoothed functions, avoiding expensive eigenvalue calculations.

**Mathematical foundation:**  
- **Convective part:** Advects mass and species based on directional velocity  
- **Pressure part:** Local pressure from left and right, weighted smoothly across incompressible--hypersonic Mach range  
- **Advantage:** Naturally handles low-Mach flows by decoupling velocity and pressure solutions

The Advection Upstream Splitting Method (AUSM) family splits the
convective flux into a **convective** (mass-flux) part and a **pressure**
part, treated independently.  This avoids a full eigenvalue decomposition
and naturally handles low-Mach flows.

## AUSM+ (Liou, 1996)

Mach-based splitting extending standard AUSM with improved behavior near $|M|=1$.

**Key features:**

1. **Pressure-dependent Mach splitting** (for $|M| < 1$):

   $$ \mathcal{M}^{\pm}(M) =
     \pm\tfrac{1}{4}(M \pm 1)^2 + \beta\,(M^2 - 1)^2,\quad\beta = \tfrac{1}{8} $$

2. **Pressure splitting** (for $|M| < 1$):
   $$ \mathcal{P}^{\pm}(M) =
     \tfrac{1}{4}(M \pm 1)^2(2 \mp M) + \alpha\,M\,(M^2 - 1)^2, \quad \alpha = \tfrac{3}{16} $$

3. **Interface pressure:** Combination of left and right contributions,
   $$ p_{\frac{1}{2}} = \mathcal{P}^+(M_L)\,p_L + \mathcal{P}^-(M_R)\,p_R $$

**Advantages:** Conservative, handles subsonic and supersonic regions, simple.
**Disadvantages:** Can exhibit odd–even decoupling at very low Mach; not all-speed.
**Role in MOSE:** kept as the simple AUSM **baseline** (teaching/reference). For
production all-speed work use **AUSM+M** below.

## AUSM+M (Chen et al., 2020)

An improved AUSM-family all-speed scheme (Chen, Cai, Xue, Wang & Yan, *Applied
Mathematical Modelling* 77, 2020). It fixes the two weaknesses of AUSM+-up — the
$K_p/f_a$ stagnation time-step restriction and carbuncle at high Mach — with three
ingredients:

- **Pressure-diffusion mass flux** whose denominator has **no Mach number**
  (Eq. 14), so no stagnation singularity and a larger stable time step than
  AUSM+-up at low speed: $M_p = -\tfrac12(1-f)\,\frac{\Delta p}{\rho_{1/2}c_{1/2}^2}(1-g)$,
  with $f = \tfrac12(1-\cos\pi M)$.
- **Pressure flux** with a scaling Mach function $f_o$ for low-Mach accuracy,
  plus a multidimensional **velocity-diffusion** term gated by a pressure-ratio
  shock sensor $g$ for carbuncle control.
- **AUSMPW+ numerical sound speed** (Kim et al.) for correct oblique shocks and
  no unphysical expansion shocks.

The scaling function is floored, $f_o = \min(1,\max(f, M_{co}))$, by the shared
low-Mach cutoff Mach $M_{co}$ — see [Low-Mach Cutoff Mach](low-mach-cutoff.md).
The paper uses $f_o=\max(f,M_\infty^2)$ with $M_\infty$ the *freestream* Mach; MOSE
floors it **linearly** in $M_{co}$ so a single input value is consistent across all
low-Mach solvers.
