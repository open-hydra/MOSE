# SLAU Family

**Physical principle:**
SLAU (Simple Low-dissipation AUSM) combines aspect-ratio-preserving Mach splitting with compressibility-dependent dissipation. The key innovation is a compressibility parameter $\chi = (1 - \tilde{M})^2$ that suppresses artificial viscosity near $M \to 0$ while maintaining shock-capturing at high Mach.

**Mathematical structure:**  
- **Mass flux:** Upwind-weighted convection based on Mach-dependent splitting  
- **Pressure reconstruction:** Blends AUSM+ splitting with compressibility-aware dissipation  
- **Low-Mach limit:** $\chi \to 1$ reduces dissipation to near-incompressible accuracy  
- **High-Mach limit:** $\chi \to 0$ recovers good shock resolution

The SLAU solvers are designed for all-speed flows, from incompressible subsonic through hypersonic regimes. They provide superior accuracy at low Mach while maintaining robustness at shocks, a difficult balance to achieve.

**Unique advantage:** Single solver suitable for entire Mach range without solver switching.

## Common Low-Mach Stabilization Parameters

Both SLAU variants use Mach-dependent scaling to suppress dissipation in low-speed flows:

**Density-weighted velocity scale:**
$\bar{V}_n = \frac{\rho_L\,|v_{n,L}| + \rho_R\,|v_{n,R}|}{\rho_L + \rho_R}$

**Reference Mach number** (capped at unity):
$\tilde{M} = \min\!\left(1,\;\sqrt{\frac{|\mathbf{v}|^2}{2\,a_F^2}}\right)$
where $a_F = \sqrt{a_L\,a_R}$ is the face sound speed.

**Compressibility parameter** (vanishes at $\tilde{M} \to 0$):
$\chi = (1 - \tilde{M})^2$

## SLAU (Shima & Kitamura, 2011)

Simple low-dissipation AUSM with Mach-dependent scaling.

**Mass flux:** Weighted average of left/right contributions with velocity correction:  

$$ \dot{m}_L = \rho_L\,v_{n,L},\quad \dot{m}_R = \rho_R\,v_{n,R} $$

$$ \dot{m} = \frac{1}{2}(\dot{m}_L + \dot{m}_R) + \frac{1}{2}(\dot{m}_L - \dot{m}_R)\,\text{sgn}(v_{n,L} + v_{n,R}) - \frac{\chi}{2a_F}(p_R - p_L) $$

where the third term provides compressibility-dependent pressure correction.

**Interface pressure:** Weighted by pressure-splitting functions:  

$$  p_{\frac{1}{2}} = \frac{1}{2}(p_L + p_R) + \frac{1}{2}(\beta_L^+ - \beta_L^-)(p_L - p_R)  $$

with 
$\beta^{+}(M) = \tfrac{1}{4}(2 - M)(M + 1)^2, \quad \beta^{-}(M) = \tfrac{1}{4}(2 + M)(M - 1)^2 \quad (|M| < 1)$

**Characteristics:** Clean formulation, excellent subsonic accuracy, simple implementation.

## SLAU2 (Kitamura & Shima, 2013)

Enhanced SLAU with velocity-based shock detection for better shock resolution.

**Interface pressure:** Improves dissipation scaling near normal shocks:  

$$ p_{\frac{1}{2}} = \frac{1}{2}(p_L + p_R) + \frac{1}{2}(\beta_L^+ - \beta_L^-)(p_L - p_R) + (\beta_L^+ + \beta_L^- - 1) \cdot f_v \cdot a_F \cdot \frac{1}{2}(\rho_L + \rho_R) $$

where the shock-detection term $f_v = \sqrt{\frac{1}{2}(|\mathbf{v}_L|^2 + |\mathbf{v}_R|^2)}$ represents a velocity-based shock indicator normalizing the dissipation strength.

**Key improvement:** The velocity weighting $f_v$ provides automatic strong dissipation near normal shocks (high velocity magnitude = shock present) while maintaining low-dissipation accuracy in smooth regions.

**Advantages:**  
- Best low-Mach performance in SLAU family (subsonic flows)
- Converges to exact solver near strong normal shocks
- Seamless all-speed handling from incompressible to hypersonic
- Conservative and naturally handles multi-species flows
