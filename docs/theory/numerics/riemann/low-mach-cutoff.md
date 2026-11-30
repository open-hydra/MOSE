# Low-Mach Cutoff Mach

All of MOSE's low-Mach-capable solvers (LMRoe, MiczekRoe, HLLC+Chen, AUSM+M)
share a single tuning parameter, the **cutoff Mach** $M_{co}$. This section explains what it does and how to
choose it.

## Why a floor is needed

A compressible upwind flux adds numerical dissipation scaled by the acoustic wave
speed. Written per unit of velocity jump, the offending acoustic (pressure↔velocity
coupling) dissipation is

$$
D_{\text{acoustic}} \;\sim\; \rho\,a\,\Delta v_n ,
$$

which is $\mathcal O(a) = \mathcal O(u/M)$ — a factor $1/M$ **too large** at low
Mach. It swamps the physical convective fluxes and destroys vortices, shear
layers and acoustic-scale structures. Every all-speed scheme cures this by
multiplying that term by a Mach-like factor (LMRoe's $\phi$, AUSM+M's $f_o$,
HLLC+Chen's $f(M)$, MiczekRoe's $\mu$) so the dissipation collapses back to the
convective scale $\mathcal O(u)$.

The catch: that factor $\to 0$ as $M\to 0$. On a collocated grid the
pressure–velocity system with **vanishing** acoustic dissipation has a non-trivial
null space — the classic **odd–even / checkerboard** decoupling. So the factor
cannot be allowed to reach zero; it must be **floored**. $M_{co}$ *is* that floor.

## One knob, consistent across schemes

Each scheme has its own low-Mach factor with its own parametrization, but $M_{co}$
maps to all of them so that the **effective acoustic-dissipation coefficient**
$D$ (the coefficient of $\rho a\,\Delta v_n$) is essentially the same number:

| Scheme | Native floor | Effective $D$ |
|--------|-------------|---------------|
| LMRoe        | $\phi_{\min} = M_{co}$            | $D \approx M_{co}$ |
| HLLC+Chen    | $M_{\text{loc}} \ge M_{co}$, $f(M)\!\approx\!\sqrt5\,M$, prefactor $\approx\tfrac12\rho a$ | $D \approx M_{co}$ |
| AUSM+M       | $f_o \ge M_{co}$ (pressure-flux coeff $\approx 0.67$) | $D \approx 0.67\,M_{co}$ |
| MiczekRoe    | $\mu \ge M_{co}$ (preconditioner)  | $D \approx \mathcal O(M_{co})$ |

The only subtlety is **AUSM+M**: the original paper floors its scaling function
*quadratically*, $f_o=\max(f, M_\infty^2)$ with $M_\infty$ the freestream Mach.
That makes the input number look very different (e.g. $M_\infty=0.1$ gives the
same dissipation as $\phi_{\min}=0.01$). MOSE instead floors $f_o$ **linearly** in
$M_{co}$, so the *same* $M_{co}$ value gives matched dissipation for every solver —
you set one number and they all behave consistently.

## Choosing $M_{co}$: the two-sided window

$M_{co}$ lives inside a window bounded below by stability and above by accuracy.

**Too low → odd–even / checkerboard instability.**
Below a (grid- and time-step-dependent) threshold the acoustic coupling is too
weak to suppress the spurious checkerboard pressure mode, and the solution
develops a growing high-frequency $\pm$ pattern that eventually crashes. The
floor must stay above the representative local Mach **everywhere**, including
regions where the physical Mach itself $\to 0$ (vortex cores, stagnation
points) — which is why a *constant* floor is needed rather than $\phi=M$.

**Too high → excessive dissipation / loss of low-Mach accuracy.**
This is the question often overlooked. The artificial velocity dissipation
introduced by the floor scales as

$$
\frac{D}{M_{\text{local}}} \;\approx\; \frac{M_{co}}{M_{\text{local}}},
$$

so raising $M_{co}$ *linearly* increases the over-dissipation. Concretely:

- vortices and shear layers are smeared, and **kinetic energy decays
  unphysically** — a steady vortex spins down, a free shear layer thickens;
- small pressure/acoustic fluctuations are over-damped;
- in the limit $M_{co}\to 1$ the low-Mach correction is switched off entirely and
  you recover the **baseline compressible scheme**: perfectly stable, but with
  the original $\mathcal O(1/M)$ dissipation — i.e. no low-Mach accuracy at all.

Note the asymmetry: too high is *stable but inaccurate* (more dissipation always
helps stability), whereas too low is *outright unstable*. When in doubt, err
slightly high.

**Practical rule.** Set $M_{co}$ to **a few times the flow's peak Mach**
($M_{co}\approx 5\,M_{\text{peak}}$ is a good default). For the Gresho vortex at
$M_{\text{peak}}=10^{-3}$, $M_{co}=0.005$ sits comfortably in the window: above
the checkerboard threshold, and only $\sim 5\times$ over-dissipative at the vortex
peak (vs $\sim 50\times$ for a generic $0.05$ floor calibrated for $M\sim 10^{-2}$
flows). Because the optimum tracks the problem's Mach number, $M_{co}$ should be
revisited per case rather than left at a single hard-coded value.
