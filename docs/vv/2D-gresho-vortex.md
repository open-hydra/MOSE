# Gresho Vortex

A stationary, rotating vortex held in exact centrifugal balance. Because the
Gresho vortex is a **steady solution of the Euler equations**, the exact answer
is simply the initial field preserved unchanged in time — any departure of the
computed solution is *pure numerical error*. Running the same vortex at
decreasing Mach numbers turns it into a stringent probe of a Riemann solver's
**low-Mach accuracy**: standard upwind fluxes carry an acoustic dissipation that
scales as $\mathcal O(1/M)$ and spin the vortex down, whereas all-speed schemes
must keep it alive. This case therefore validates the low-Mach treatment of the
[Riemann solvers](../theory/numerics/riemann/index.md) and the role of the shared
cutoff Mach $M_{co}$.

**Reference**: Gresho & Chan (1990); Mach-scaled formulation of Miczek, Röpke &
Edelmann, *Astron. Astrophys.* 576 (2015) A50; low-Mach Roe analysis of Rieper,
*J. Comput. Phys.* 230 (2011).

---

## Problem setup

A vortex of unit density is centred in a unit square. The azimuthal velocity is a
fixed triangular profile (peak $|u_\phi| = 1$), and the pressure carries exactly
the radial increment needed for centrifugal balance, $\mathrm{d}p/\mathrm{d}r =
\rho\,u_\phi^2/r$:

$$
u_\phi(r) =
\begin{cases}
5r & 0 \le r < 0.2 \\
2 - 5r & 0.2 \le r < 0.4 \\
0 & r \ge 0.4
\end{cases}
\qquad
\rho = 1 .
$$

The background pressure sets the Mach number. With the peak velocity fixed at
unity,

$$
p_0 = \frac{\rho\,u_{\max}^2}{\gamma M^2} = \frac{1}{\gamma M^2},
$$

so the **same vortex** is run at any target Mach number $M$ by changing $p_0$
only. The balance increment $\mathrm{d}p$ is independent of $M$, hence the
relative pressure fluctuation scales as $\mathrm{d}p/p_0 \sim M^2$ — the
hallmark of the low-Mach regime that the scheme must resolve without being
swamped by acoustic dissipation.

Three reference Mach numbers are tested: $M_{\rm ref} = 0.1,\ 0.01,\ 0.001$.

## Grid structure

A uniform $100 \times 100$ Cartesian grid on the unit square $[0,1]^2$, vortex
centred at $(0.5, 0.5)$. All four boundaries are **periodic**, so the only error
sources are the spatial flux and the time integration — there is no boundary
contamination.

Three Riemann solvers are compared, all with MUSCL reconstruction (minmod limiter), RK3 time-accurate at CFL 0.3 up to $t = 1$, and the low-Mach cutoff $M_{co} = 0.005$ ([theory](../theory/numerics/riemann/low-mach-cutoff.md)): **HLLC**, the control without low-Mach treatment, and the low-Mach-corrected **LMRoe** and **AUSM+M**. The deck, how to run it and the script that writes the figures and the metrics below are in the case's [README](https://github.com/open-hydra/MOSE/blob/main/test/2D/euler/gresho-vortex/README.md).

## Results and verification

### Mach-number field: solver vs Mach matrix

The normalised Mach field $M/M_{\rm ref}$ is shown for the three solvers (rows)
across the three reference Mach numbers (columns). A perfectly preserved vortex
reproduces the same ring pattern at every Mach number.

<figure>
  --8<-- "docs/vv/images/gresho_mach_matrix.svg"
</figure>

- **HLLC (baseline)** keeps the ring at $M_{\rm ref}=0.1$ but spins the vortex
  down more and more as the Mach number falls: **41 %** of the peak velocity is
  lost at $M_{\rm ref}=0.01$ and **52 %** at $0.001$. The $\mathcal O(1/M)$
  acoustic dissipation drains the rotation; this is exactly the low-Mach failure
  the all-speed schemes are designed to remove.
- **LMRoe** and **AUSM+M** keep the vortex across the **entire** Mach range —
  the ring is nearly Mach-independent (peak decay 8–9 % at $0.1$ and $0.01$,
  12–14 % at $0.001$), confirming the low-Mach scaling of their dissipation.

### Azimuthal velocity profiles

The tangential velocity along the horizontal centreline ($y = 0.5$), compared to
the exact triangular profile:

<figure>
  --8<-- "docs/vv/images/gresho_profiles_by_mach.svg"
</figure>

At $M_{\rm ref}=0.01$ and $0.001$ the HLLC profile is strongly clipped (peak
well below $1$), while LMRoe and AUSM+M track the exact profile closely. At
$M_{\rm ref}=0.1$ all three are reasonable, the low-Mach schemes always being
less dissipative.

### Quantitative error metrics

For each run: peak azimuthal velocity decay (exact $|u_\phi|_{\max} = 1$),
kinetic-energy loss relative to the analytic vortex, and the $L_2$ error of
$u_\phi(r<0.4)$.

| Solver | $M_{\rm ref}$ | Peak $u_\phi$ decay | KE lost | $L_2(u_\phi)$ |
|---|---|---|---|---|
| HLLC (baseline) | 0.1   | 14.6 % | 9.4 % | 4.90e-2 |
| HLLC (baseline) | 0.01  | **40.7 %** | **44.5 %** | **2.00e-1** |
| HLLC (baseline) | 0.001 | **52.3 %** | **51.1 %** | **3.11e-1** |
| LMRoe | 0.1   | 8.3 % | 1.5 % | 1.68e-2 |
| LMRoe | 0.01  | 8.5 % | 2.0 % | 1.80e-2 |
| LMRoe | 0.001 | 12.1 % | 5.6 % | 3.60e-2 |
| AUSM+M | 0.1   | 8.1 % | 1.3 % | 1.69e-2 |
| AUSM+M | 0.01  | 8.5 % | 2.1 % | 1.86e-2 |
| AUSM+M | 0.001 | 13.9 % | 7.7 % | 4.41e-2 |

The contrast below $M_{\rm ref}=0.1$ is decisive: HLLC loses **45 %** of the
kinetic energy at $M_{\rm ref}=10^{-2}$ and **51 %** at $10^{-3}$, whereas LMRoe
and AUSM+M lose **2.0 %** and **2.1 %** at $10^{-2}$, **5.6 %** and **7.7 %** at
$10^{-3}$. Both
low-Mach schemes also keep density variations below $\sim 0.1\%$ and reproduce
the expected $\mathrm{d}p/p_0 \sim M^2$ pressure scaling, confirming a clean
incompressible-limit behaviour.

### Effect of the cutoff Mach number

The cutoff Mach is swept for LMRoe at the hardest case $M_{\rm ref}=10^{-3}$:

<figure>
  --8<-- "docs/vv/images/gresho_lmroe_sweep.svg"
</figure>

| $M_{co}$ | Peak $u_\phi$ decay | KE change | $L_2(u_\phi)$ | Behaviour |
|---|---|---|---|---|
| 0.500 | 54.1 % | −52.5 % | 3.13e-1 | **Too high** — over-dissipation; vortex spun down |
| 0.005 | 12.1 % | −5.6 % | 3.60e-2 | Vortex preserved |
| 0.001 | 9.2 % | −3.0 % | 2.07e-2 | Vortex preserved, least dissipation |

- **Too high** ($M_{co}=0.5$): the floor reinstates a large acoustic
  dissipation $\sim M_{co}/M_{\rm local}$, draining the vortex as badly as
  plain HLLC (54 % against 52 % peak decay). In the limit $M_{co}\to 1$ the
  low-Mach correction switches off and the baseline scheme is recovered — stable
  but inaccurate.
- **Lower** ($M_{co}=0.005 \approx 5\,M_{\rm peak}$ and $M_{co}=0.001 =
  M_{\rm peak}$): the dissipation falls with the floor. At $M_{co}=0.001$ the
  vortex keeps 97 % of its kinetic energy (94 % at $0.005$), the spurious radial
  velocity is three times smaller, and the run stays stable up to $t = 1$: the
  odd–even (checkerboard) mode that a floor far below the flow's Mach lets in
  ([theory](../theory/numerics/riemann/low-mach-cutoff.md)) stays negligible up to
  $t = 1$ down to $M_{co} = M_{\rm peak}$ in this case.

The practical take-away: *too high* is stable but inaccurate, and here the floor
can go down to the flow's peak Mach without harm. Set $M_{co}$ to one to a few
times the flow's peak Mach.

## Conclusions

- Plain HLLC exhibits the textbook $\mathcal O(1/M)$ low-Mach failure, losing
  45 % of the vortex kinetic energy at $M=10^{-2}$ and half of it at $M=10^{-3}$.
- **LMRoe and AUSM+M preserve the vortex across the full $M = 0.1\!-\!0.001$
  range** with the shared cutoff $M_{co}=0.005$ (at most 14 % peak decay and 8 %
  of the kinetic energy lost), validating their all-speed dissipation scaling.
- The $M_{co}$ sweep shows the high side of the window: $M_{co}=0.5$ brings back
  HLLC's dissipation, while lowering the floor to the flow's peak Mach reduces the
  dissipation further and stays stable in this case.
