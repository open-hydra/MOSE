# Choosing a Solver

## Quick Reference

**For most compressible-flow simulations:** Start with **HLLC+Tramel** (or **SLAU/SLAU2** for all-speed flows).
HLLC+Tramel balances accuracy, robustness, and cost.

**By application:**

| Flow Type | Recommended Solver | Reason |
|---|---|---|
| **Shock-dominated** (hypersonic, detonation) | HLLE, HLLC+Tramel, AUSM+M | Robust; AUSM+M/HLLC+Chen are carbuncle-stable |
| **All-speed (low Mach + shocks)** | **HLLC+Chen**, **AUSM+M**, SLAU2 | single solver across the whole Mach range |
| **Smooth subsonic** (combustor, inlet) | SLAU2, AUSM+M | Low-Mach accuracy; SLAU2 best |
| **Mixed subsonic/transonic** | HLLC+Tramel, AUSM+M | HLLC+Tramel adaptive; AUSM+M all-speed |
| **Boundary layers + shocks** | HLLC+Tramel, HLLC+Chen | shock-aware; HLLC+Chen preserves shear |
| **Very low Mach, time-accurate** | **LMRoe**, SLAU2, HLLC+Chen | flux-only low-Mach fix; time-accurate |
| **Very low Mach, steady** | HLLC-PC (with the preconditioned update), MiczekRoe, LMRoe | preconditioned / low-Mach; clean convergence |
| **Vortex / acoustic-near-field preservation** | LMRoe, HLLC+Chen | removes the $\mathcal{O}(1/M)$ momentum dissipation |
| **Unsteady shock interaction** | HLLC+Tramel | Shock detection tracks transients |
| **Emergency (solver divergence)** | HLLE, LLF | Maximum stability; accept extra diffusion |

## Convergence Tips

1. **Start robust, refine if needed:** Begin with HLLE or SLAU2, switch to HLLC+Tramel after convergence behaves.
2. **Monitor divergence:** If solver crashes, switch to HLLE (fallback).
3. **Verify solution structure:** Check shock positions, contact discontinuities, and Mach numbers.
4. **Mesh refinement:** Coarse meshes tolerate more dissipative solvers (HLLE); fine meshes benefit from HLLC+Tramel.

## Shock Detection for Hybrid Solvers

HLLC+Tramel blends its two fluxes, and HLLE++ its eigenvalues, with the parameter $\beta \in [0,1]$ of the
[shock detector](../spatial/shock-detection.md), computed from the pressures of the cell and of its six neighbours.
With the Jameson-type sensor of Tramel, which both take unless another sensor is chosen, $\beta$ is 1, to
within $2\cdot10^{-7}$, where the sensor value is below $1/\Delta = 0.05$, and 0 elsewhere:

| $\beta$ | Region Type | Solver Behavior |
|:-------:|:----------:|-----------------|
| 1 | Smooth flow, no shock | HLLC (contact-capturing) or HLLE++ with the Roe eigenvalues (shear-capturing) |
| 0 | Shock | HLLE (maximum stability) |

This adaptive approach **combines accuracy in smooth regions with robustness at shocks**,
making hybrid solvers like HLLC+Tramel ideal for general-purpose simulations.
