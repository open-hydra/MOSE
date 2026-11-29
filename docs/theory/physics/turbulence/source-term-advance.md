# Advance of the Turbulence Source Terms

The turbulence source terms are added to the residual and advanced with the same explicit
Runge–Kutta stages as the mean flow. Their destruction parts are stiff near walls: for the
$k$–$\omega$ models $\omega$ grows like $1/y^2$ towards the wall, and an explicit stage on
$\dot q = -D(q)$ gives $q - \Delta t\,D = q\,(1 - \Delta t\,D/q)$, negative for $\Delta t\,D/q > 1$. Here
$q$ is the conserved turbulence variable; the destruction rate $D/q$ is at most $d$, the derivative
of the destruction ($d/2$ for $\tilde\nu$ and $\omega$, whose destruction is quadratic):

| Model | Equation | $d = \partial D/\partial q$ |
|-------|----------|------------------------------|
| SST / Wilcox | $k$ | $\beta^\ast\,\omega$ |
| SST / Wilcox | $\omega$ | $2\,\beta\,\omega$ |
| SA | $\tilde\nu$ | $2\,c_{w1}\,f_w\,\tilde\nu/y^2$ |
| SSG/LRR | $R_{ij}$ | $C_1\,C_\mu\,\omega + \tfrac12 C_1^\ast\max(P_{kk},0)/k$ (dissipation and return to isotropy) |
| SSG/LRR | $\omega$ | $2\,\beta_\omega\,\omega$ |

($y$ the wall distance; $f_w$ is held fixed.) Steady and time-accurate runs treat this
stiffness in two different ways.

## Steady runs: point-implicit factor

With the point-implicit factor (the default) the increment of each turbulence equation is divided
by $1 + \Delta t\,d$, with the local time step $\Delta t$ of the cell:

$$
q^{n+1} = q^n + \frac{\Delta t}{1 + \Delta t\,d}\,\bigl( F(q^n) + S(q^n) \bigr),
$$

where $F$ stands for the fluxes and $S = P - D$ for the source (in each Runge–Kutta stage, with the
residual of the stage). This is the point-implicit form of Bussing and Murman,
$D\,\Delta q = \Delta t\,(F + S)$ with $D = 1 - \Delta t\,\partial S/\partial q$ approximated by its
destruction part $1 + \Delta t\,d$, in its first-order form, «suitable for steady-state
calculations» (H. C. Yee, J. L. Shinn, NASA TM-89415, 1986, eq. 3.1).

Like any approximation of the
implicit operator of a delta form, it leaves the steady state where the residual vanishes
(T. H. Pulliam, *Time Accuracy and the Use of Implicit Methods*, AIAA Paper 93-3360, eq. 8): the
converged solution is that of $F + S = 0$, whatever the time step, and the factor only lets
steady runs keep the mean-flow CFL near walls. The residuals of $\tilde\nu$, $k$ and $\omega$ printed during
the run (the change of the variable over the step) are scaled by the same factor, so near walls they
are smaller than without it; the convergence check uses the density residual and is
not affected.

With the [energy coupling](energy-coupling.md) the energy of the mean flow has
the sink $-S_k$ of the $k$ equation, whose derivative with respect to $\rho k$ is $+\beta^\ast\omega$, so
the factor is that of the two equations together: the implicit operator of the $k$ and energy rows
is $D = \begin{pmatrix} 1 + \Delta t\,\beta^\ast\omega & 0 \\ -\Delta t\,\beta^\ast\omega & 1 \end{pmatrix}$, and the
energy takes its own increment plus $\Delta t\,\beta^\ast\omega$ times that of $k$,

$$
\Delta(\rho E_m) = \Delta t\,\bigl(F_E - S_k\bigr) + \Delta t\,\beta^\ast\omega\,\Delta(\rho k), \qquad
\Delta(\rho k) = \frac{\Delta t}{1 + \Delta t\,\beta^\ast\omega}\,\bigl(F_k + S_k\bigr).
$$

The two increments add up to $\Delta t\,(F_E + F_k)$, the fluxes of $E_m + k$ alone, at every stage, and
the converged solution, $F_k + S_k = 0$ and $F_E = S_k$, does not depend on the time step.

The Reynolds-stress model SSG/LRR, always in this energy form, takes one factor $1/(1 + \Delta t\,d)$ for its six
stress equations, with the rate $d$ of the table, and its own for $\omega$; its energy row is treated in the same way,
with $\rho k = \tfrac12(\rho R_{11} + \rho R_{22} + \rho R_{33})$ and $S_k$ half the trace of the stress sources.

## Time-accurate runs: explicit sources

In time-accurate runs the factor is not applied. Since $(F + S)/(1 + \Delta t\,d) = (F + S)(1 - \Delta t\,d) + O(\Delta t^2)$, the factor
would make the turbulence equations, and the mean flow through $\mu_t$, first-order accurate in
time. With the $k$–$\omega$ models the error of the factor would not even vanish when the mesh and the
step are refined together, as in an explicit run, whose global step goes as $h^2$ in the wall cells: in
the first cell $\omega \approx 6\nu/(\beta_1 y^2)$ gives $\Delta t\,d \approx 24.7$ VNN at every level (7.4 at
VNN = 0.3, a factor of 0.12), and the next two cells stay of order one.

With Spalart–Allmaras
$\Delta t\,d \approx 1.64\,f_w\,y_1^+$ at VNN = 0.3 ($y_1^+$ the height of the first cell in wall units): it
vanishes as the mesh is refined, but is of order one at the usual heights.
The sources are explicit, like the fluxes, and the local time step of each cell
([Time Integration](../../numerics/time/time-step.md#local-time-step)) includes a bound of their stiffness:

$$
\frac{1}{\Delta t_i} = \bigl(\text{convective and diffusive rates}\bigr) + \hat d_i ,
\qquad \hat d_i \ge d_i = \max_q \frac{\partial D_q}{\partial q} ,
$$

with $\hat d$ a bound of the rates $d$ of the table that the state of the cell at the start of the step gives
alone, without gradients or ghost cells:

| Model | $\hat d$ | $\hat d / d$ |
|-------|----------|--------------|
| SST | $\max(\beta^\ast, 2\max(\beta_1, \beta_2))\,\omega$ | $\beta = F_1\beta_1 + (1 - F_1)\beta_2$, and $F_1$ takes gradients: $\beta_2/\beta_1 = 1.10$ where $F_1 = 1$ (next to walls), 1 where $F_1 = 0$ |
| Wilcox 2006 | $\max(\beta^\ast, 2\beta_0)\,\omega$ | $\beta = \beta_0 f_\beta$, and $f_\beta \le 1$ takes the velocity gradient: $1/f_\beta$, 1 in 2-D ($\chi_\omega = 0$), at most $1/0.85$ |
| SA | $2\,c_{w1}\,(1 + c_{w3}^6)^{1/6}\,\tilde\nu/y^2$ | $f_w = g\,[(1 + c_{w3}^6)/(g^6 + c_{w3}^6)]^{1/6}$ grows with $g \ge 0$ towards $(1 + c_{w3}^6)^{1/6} = 2.005$: $2.005/f_w$, 1 where $r$ reaches its cap of 10, about 2 where $r \approx 1$ (an equilibrium boundary layer, where the destruction is slow against the diffusion) |

($y$ the wall distance of the source, moved below a rough wall.) For the Reynolds-stress model SSG/LRR,
$\hat d = \max\bigl(\max(C_1^\text{LRR}, C_1^\text{SSG})\,C_\mu,\ 2\max(\beta_\omega^\text{LRR}, \beta_\omega^\text{SSG})\bigr)\,\omega
= 0.1656\,\omega$: with $\omega$ held, the dissipation and the return to isotropy of the stresses,
$-\tfrac23\rho\varepsilon\,\delta_{ij} - C_1\rho\varepsilon\,a_{ij}$ with $\varepsilon = C_\mu k\omega$, decay the trace at
$C_\mu\omega$ and the deviatoric part at $C_1 C_\mu\omega$, and $\omega$ at $2\beta_\omega\omega$; the bound leaves out the part
$\tfrac12 C_1^\ast P_{kk}/k$ of the return to isotropy, which needs the velocity gradient.

Then
$\Delta t\,d \le \Delta t\,\hat d \le 1$: a forward-Euler stage cannot make
$\tilde\nu$, $k$ or $\omega$ negative through their destruction, and neither can Heun and RK3, whose
stages are convex combinations of forward-Euler stages (W. Hundsdorfer, *Numerical Solution of
Advection–Diffusion–Reaction Equations*, lecture notes, 2000, §6.2, Theorem 6.4; C.-W. Shu,
S. Osher, *J. Comput. Phys.* 77, 1988, Proposition 2.1 of its report version, ICASE Report 87-33).
The destruction of $\tilde\nu$ and of $\omega$ is quadratic, $D = (d/2)\,q$, which leaves them a
margin of 2.

Where the destruction is faster than the transport, as in the wall cells of fine
meshes, above all with SST, the step is smaller than the convective and diffusive limits.

The bound covers the destruction only. Three sinks stay outside it: the cross-diffusion of SST,
$2(1-F_1)\,\rho\,\sigma_{\omega 2}\,\nabla k\cdot\nabla\omega/\omega$, negative where $\nabla
k\cdot\nabla\omega < 0$ (Wilcox 2006 switches its cross-diffusion off there); with the compressible
production, the dilatation part of the production of SST, $-\tfrac23\rho k\,\nabla\cdot\mathbf{u}$
and $-\tfrac23\gamma\rho\omega\,\nabla\cdot\mathbf{u}$, negative where the flow expands; and the
production of SA-R and SA-RC, which can be negative («the SA-RC production term can be negative»,
NASA Turbulence Modeling Resource). Like the transport, they can make a stage negative.

The convex combination keeps the bound of the forward-Euler stage only where that bound holds on the
state each stage starts from: Shu and Osher assume that the forward-Euler step keeps the property,
under one step restriction, for every state it is applied to (ICASE Report 87-33, (2.7) and
Proposition 2.1), while here the restriction depends on the state through $d$, and the rates are
those of the state at the start of the step.

A stage from a state where the rate is $d_s$ takes
$q_s - \Delta t\,(d_s/2)\,q_s$ through a quadratic destruction, positive while $\Delta t\,d_s < 2$; with
$\Delta t\,\hat d \le 1$ this holds as long as $d_s < 2\,\hat d$. The margin of 2 of $\tilde\nu$ and $\omega$
therefore covers a rate that grows within the step up to twice the bound at the start (at least twice the rate),
and no more; $k$, whose destruction is linear, keeps only the margin by which its rate $\beta^\ast\omega$ lies below
$\hat d$.

An
impulsive start of a $k$–$\omega$ model from a state far from the wall value of $\omega$ goes beyond
that: during the first step the wall condition raises $\omega$ in the wall cells by orders of
magnitude, and with the full step the explicit destruction overshoots ($\omega < 0$, then the floor
and a very large $\mu_t$). Start such runs with the
[CFL ramp](../../numerics/time/time-step.md#global-time-step).

MOSE counts the cell updates in which a stage made $\tilde\nu$, $k$ or $\omega$ negative before the
realizability floor ([Running MOSE](../../../user-guide/log-messages.md)). In a steady run the count covers the whole run: the start, and the fronts of $k$ that the fluxes
push below zero where $k$ is about zero, which can last to the last iteration; it is a total, which
convergence does not bring back to zero. The transport keeps the turbulence variables non-negative,
with every limiter but van Albada, when at every stage the Courant number of the flow leaving each
cell is at most 1/2 ([Time Integration](../../numerics/time/time-step.md#local-time-step)); a front can go below
zero with a larger step (a CFL above 0.5, such as the 0.8 suggested with RK3, or the faster waves at captured shocks),
through the sources, in the first cell next to a wall, whose bound is lower, and next to faces whose
ghost cells extrapolate the cells (the velocity inlet, the solid propellant grain), and with residual smoothing of
every equation, which mixes the updates of neighbouring cells.

The residuals of the residual history are the change of
each variable over a step ([Stopping criteria](../../../user-guide/log-messages.md#stopping-criteria)): a variable
that the floor holds at its value in a cell from one step to the next adds nothing there to its
residual, so these fronts do not show in the residual history, and the count is their trace.

## Relation to under-relaxation

Point-implicit damping is a *physically weighted, automatic* form of
under-relaxation: the effective relaxation factor $1/(1+\Delta t\,d)$ is
large (≈1) where the source is mild and small only where the destruction is
stiff, and it scales with the local time step.  A constant global
under-relaxation factor on the turbulence update achieves a similar
stabilising effect but is blunter — it slows convergence everywhere, must be
hand-tuned per case/grid, and (if applied to the whole update rather than the
increment) can bias the transient.  Point-implicit treatment is therefore the
preferred technique; global under-relaxation remains a valid, simpler
fallback when a model's destruction Jacobian is not readily available.
