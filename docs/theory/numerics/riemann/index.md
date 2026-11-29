# Riemann Solvers

The numerical convective flux at each cell interface is obtained by
solving a **Riemann problem** between the reconstructed left ($L$) and right
($R$) states.  MOSE provides several solvers grouped into five families,
each with distinct characteristics regarding accuracy, computational cost, and robustness.

| Page | Solvers |
|---|---|
| [Choosing a Solver](selection.md) | A quick reference by flow type, convergence tips, the shock switch of the hybrid solvers |
| [AUSM Family](ausm.md) | AUSM+, AUSM+M |
| [SLAU Family](slau.md) | SLAU, SLAU2 |
| [HLL Family](hll.md) | HLLE, HLLC, HLLC-PC, HLLC+Chen, HLLC+Tramel, HLLE++, rotated HLLC and HLLE |
| [Roe Family](roe.md) | LMRoe, MiczekRoe |
| [Godunov and Lax–Friedrichs](godunov-llf.md) | The exact solver; local Lax–Friedrichs (Rusanov) |
| [Low-Mach Cutoff](low-mach-cutoff.md) | The dissipation floor $M_{co}$ shared by the low-Mach solvers |

Solvers are selected at run time via the input file and can optionally be combined with
the [shock detector](../spatial/shock-detection.md)

**Why multiple solvers?**

- **Accuracy:** Different solvers capture different flow features (shocks, contacts, shear layers)
- **Robustness:** Dissipativeness trades accuracy for stability
- **Cost:** Approximate solvers are much faster than the exact solver
- **Regime:** Low-Mach flows, hypersonic flows, and boundary layers have different requirements

The pages of this section give the mathematical foundations of each family and how to choose among them.

## Notation

| Symbol | Definition |
|--------|-----------|
| $v_n$ | Normal velocity $\mathbf{v}\!\cdot\!\hat{\mathbf{n}}$ |
| $a$ | Speed of sound |
| $M$ | Mach number $v_n / a$ |
| $H_0$ | Total specific enthalpy |
| $\dot{m}$ | Interface mass flux per unit area |
| $M_{co}$ | Low-Mach cutoff Mach (shared dissipation floor) |

Subscripts $L$ and $R$ denote left and right states; subscript $\frac{1}{2}$
denotes the interface value.

## References

1. M.-S. Liou, "A sequel to AUSM, Part II: AUSM+-up for all speeds,"
   *J. Comput. Phys.*, 214(1), 2006.
2. E. F. Toro, M. Spruce, W. Speares, "Restoration of the contact surface
   in the HLL-Riemann solver," *Shock Waves*, 4, 1994.
3. P. Batten, N. Clarke, C. Lambert, D. M. Causon, "On the choice of
   wavespeeds for the HLLC Riemann solver," *SIAM J. Sci. Comput.*,
   18(6), 1997.
4. B. Einfeldt, C. D. Munz, P. L. Roe, B. Sjögreen, "On Godunov-type
   methods near low densities," *J. Comput. Phys.*, 92, 1991.
5. E. Shima, K. Kitamura, "Parameter-free simple low-dissipation
   AUSM-family scheme for all speeds," *AIAA J.*, 49(8), 2011.
6. K. Kitamura, E. Shima, "Towards shock-stable and accurate hypersonic
   heating computations: A new pressure flux for AUSM-family schemes,"
   *J. Comput. Phys.*, 245, 2013.
7. R. Tramel, R. Nichols, P. Buning, "Addition of improved shock-capturing
   schemes to OVERFLOW 2.1," *19th AIAA Computational Fluid Dynamics*,
   2009. AIAA Paper 2009-3988.
8. S.-s. Chen, B. Lin, Y. Li, C. Yan, "HLLC+: Low-Mach shock-stable HLLC-type
   Riemann solver for all-speed flows," *SIAM J. Sci. Comput.*, 42(4), 2020,
   B921–B950.
9. S.-s. Chen, F.-j. Cai, H.-c. Xue, N. Wang, C. Yan, "An improved AUSM-family
   scheme with robustness and accuracy for all Mach number flows,"
   *Appl. Math. Modelling*, 77, 2020, 1065–1081.
10. F. Rieper, "A low-Mach number fix for Roe's approximate Riemann solver,"
    *J. Comput. Phys.*, 230(13), 2011, 5263–5287.
11. F. Miczek, F. K. Röpke, P. V. F. Edelmann, "New numerical solver for flows
    at various Mach numbers," *Astron. Astrophys.*, 576, 2015, A50.
