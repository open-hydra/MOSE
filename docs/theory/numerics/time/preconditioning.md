# Low-Mach Preconditioning

Weiss–Smith preconditioning serves **steady runs at low Mach number**. It changes the transient, so it is not used in time-accurate runs. It is paired with the `HLLC-PC` flux ([Riemann Solvers](../riemann/hll.md)). The input is in [Low-Mach preconditioning](../../../user-guide/advanced/preconditioning.md).

## Preconditioned update

The preconditioned update solves, at each stage and in every cell,

$$
\Gamma\,\Delta\mathbf Q = -\frac{\Delta t}{V}\,\mathbf R,\qquad
\mathbf Q = (p,\ u,\ v,\ w,\ T,\ Y_1, \dots, Y_{N-1}),
$$

where $\mathbf R$ is the residual of the conservative variables and $\Gamma$ is the matrix of Weiss and Smith [19]: the
Jacobian $\partial\mathbf U/\partial\mathbf Q$ in which $\rho_p = (\partial\rho/\partial p)_T = 1/(RT)$ is replaced by

$$
\Theta = \frac{1}{U_r^2} - \frac{\rho_T}{\rho\,c_p} = \frac{1}{U_r^2} + \frac{1}{c_p T},
$$

with $U_r$ the reference velocity of the cell (below). The rows of $\Gamma\,\Delta\mathbf Q$ are the changes of the
total density, $\Delta\rho^\ast = \Theta\,\Delta p + \rho_T\,\Delta T + \sum_i (\partial\rho/\partial Y_i)\,\Delta Y_i$,
of the momentum, $\mathbf v\,\Delta\rho^\ast + \rho\,\Delta\mathbf v$, of the energy,
$H\,\Delta\rho^\ast + \rho\,(c_p\,\Delta T + \sum_i h_i\,\Delta Y_i + \mathbf v\cdot\Delta\mathbf v) - \Delta p$, and of the
species, $Y_i\,\Delta\rho^\ast + \rho\,\Delta Y_i$. MOSE solves this system in closed form, then converts $\Delta\mathbf Q$ to
the primitive variables with the physical equation of state.

Where $U_r = a$, $\Theta = \rho_p$ (for a thermally perfect
gas $1/a^2 + 1/(c_pT) = 1/(RT)$) and the update is the primitive one. Below $a$ the pressure moves faster than the
density: the acoustic waves of the preconditioned system travel at about $U_r$, close to the flow speed, so at low Mach
number all the waves of a cell have speeds of one order and the local time step is set by the flow, not by the speed of
sound. The turbulence, soot and passive-scalar variables are not preconditioned: they take their residual as in the
primitive update.

Preconditioning changes the path of a steady run, not the steady state of a given flux. Only the HLLC-PC flux takes
$U_r$ ([Riemann solvers](../riemann/hll.md#hllc-pc)), and it is the one that keeps the low-Mach accuracy: its
dissipation scales with $U_r$ instead of $a$, so the pressure fluctuations of a flow at Mach number $M$ are of order
$M^2$, the incompressible limit, instead of order $M$. With another flux the preconditioned update meets a dissipation
scaled with $a$ and a time step scaled with $U_r$: on the [low-Mach cylinder](../../../vv/2D-low-mach-cylinder.md) at Mach
0.01 the preconditioned update with the HLLC flux diverges. The preconditioned update is paired with HLLC-PC.

## Reference velocity of the preconditioning

The preconditioned update of a stage, the local time step ([Time-Step Limits](time-step.md)) and the HLLC-PC flux take in every cell the reference
velocity $U_r$ of the Weiss–Smith preconditioning, the same value in the three. It is computed after the update of each
stage from the new state of the cell, and the ghost cells of the faces between blocks receive it with the state at the
start of the next stage. It is defined in one of three ways, with a floor fraction $\varepsilon$ of the speed of sound and
a factor $f$ on the flow speed:

| Mode | $U_r$ | Viscous floor |
|---|---|---|
| Uniform, with a reference speed $U_\text{ref}$ | $U_\text{ref}$ where $\lvert\mathbf v\rvert \le U_\text{ref}$, $a$ elsewhere | no |
| Target Mach number $M_t$ | the $U_r$ whose preconditioned Mach number $\lvert\mathbf v\rvert(1-\alpha)/\sqrt{\alpha^2\lvert\mathbf v\rvert^2+U_r^2}$ equals $M_t$, kept within $[\varepsilon a, a]$; $a$ where the flow is faster than the target | yes |
| Weiss–Smith (default) | $\varepsilon a$ for $\lvert\mathbf v\rvert < \varepsilon a$, $a$ for $\lvert\mathbf v\rvert \ge a$, $f\,\lvert\mathbf v\rvert$ otherwise | yes |

$\alpha = \tfrac12(1 - U_r^2/a^2)$. A lower bound $U_{\min}$ can then raise $U_r$ in every mode, and $n$ smoothing passes
give each cell the largest $U_r$ of itself and its six face neighbours, $n$ times.
$\varepsilon$ sets how far the preconditioning reaches: at Mach numbers below $\varepsilon$ the floor $\varepsilon a$
holds $U_r$ above the flow speed, and the dissipation of HLLC-PC grows back towards that of a speed of sound; the
default, 0.05, suits flows down to about Mach 0.05. For a flow at Mach number $M$, take $\varepsilon$ about $M/10$.
The viscous floor is

$$
U_{\text{visc}} = \max\Bigl( \frac{\mu + \mu_t}{\rho\,\Delta_{\min}},\;
\frac{k + \mu_t\,c_p/\text{Pr}_t}{\rho\,c_p\,\Delta_{\min}} \Bigr),
$$

with $\Delta_{\min}$ the smallest width of the cell. With a RANS model $\mu_t$ is the eddy
viscosity of the model with the velocity gradient of the cell: SST takes $\mu_t = \rho a_1 k/\max(a_1\omega, S F_2)$
and Wilcox 2006 $\mu_t = \rho k/\hat\omega$, $\hat\omega = \max\bigl(\omega, C_{\lim}\sqrt{2\bar S_{ij}\bar
S_{ij}/\beta^*}\bigr)$, so the strain rate lowers it; Spalart–Allmaras does not use the gradient. The gradient is
that of the state the stage starts from, computed after the ghost cells of the stage are filled, with the cell metric of
the source terms, as the turbulence sources take it; the setup computes it from the initial state.

After the update the
ghost cells still hold the start of the stage: a gradient computed there would take, in a cell next to a face between
blocks, the cell across the face at the start of the stage and the cells of its own block after the update, and $U_r$
would depend on how the mesh is divided into blocks.

## References

[19] J. M. Weiss, W. A. Smith, "Preconditioning applied to variable and constant density flows," *AIAA J.*, 33(11), 2050–2057, 1995, doi:10.2514/3.12946.
