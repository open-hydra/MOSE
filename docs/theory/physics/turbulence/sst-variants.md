# SST Variants and Corrections

The options of the [SST model](sst.md) beyond its default: the compressible production, the dilatation dissipation and the rotation-curvature correction (SST-RC). The coupling of $k$ with the mean-flow energy has its own page, [Energy coupling](energy-coupling.md).

## Compressible production

The production of the [SST model](sst.md#production-limiter) is the SST-2003m form $\mu_t S^2$, which drops the
dilatation terms of $P = \tau_{ij}\,\partial u_i/\partial x_j$.  The
compressible production (not the default) keeps them, with
$\tau_{ij} = \mu_t\bigl(2S_{ij} - \tfrac23\,\nabla\!\cdot\!\mathbf{v}\,\delta_{ij}\bigr) - \tfrac23\,\rho k\,\delta_{ij}$:

$$
P_k = \min\!\Bigl(\mu_t\bigl[S^2 - \tfrac23(\nabla\!\cdot\!\mathbf{v})^2\bigr],\;10\,\beta^\ast\rho\,\omega\,k\Bigr)
      - \tfrac23\,\rho k\,\nabla\!\cdot\!\mathbf{v},
$$

$$
P_\omega = \frac{\gamma\,\rho}{\mu_t}\,\min\!\Bigl(\mu_t\bigl[S^2 - \tfrac23(\nabla\!\cdot\!\mathbf{v})^2\bigr],\;10\,\beta^\ast\rho\,\omega\,k\Bigr)
      - \tfrac23\,\gamma\,\rho\,\omega\,\nabla\!\cdot\!\mathbf{v}.
$$

This is the exact production, with the dilatation terms arranged as in
OpenFOAM's `kOmegaSST` [9]: the deviatoric
part, $\mu_t[S^2 - \tfrac23(\nabla\!\cdot\!\mathbf{v})^2] = 2\mu_t S^{d}_{ij}S^{d}_{ij} \ge 0$,
stays under the limiter, and $-\tfrac23\rho k\,\nabla\!\cdot\!\mathbf{v}$ ($k$ equation) and
$-\tfrac23\gamma\rho\omega\,\nabla\!\cdot\!\mathbf{v}$ ($\omega$ equation) are added outside it.  TMR's
SST-2003e and SST-2003 limit the whole of $P$ and take $\gamma/\nu_t$ times the
limited value as the production of $\omega$, whose term in $\rho k\,\nabla\!\cdot\!\mathbf{v}$, below the
limiter, is $-\tfrac23\gamma\rho(k/\nu_t)\,\nabla\!\cdot\!\mathbf{v}$.  The two
arrangements coincide where $\nabla\!\cdot\!\mathbf{v} = 0$, and elsewhere where the
production of neither reaches the limiter and $a_1\omega \ge S F_2$, so that
$k/\nu_t = \omega$.

Without the energy coupling (the default) the
$-\tfrac23\rho k\,\delta_{ij}$ part of $\tau_{ij}$ enters the production but not the
momentum and energy equations, as in TMR's "e" variants.  In attached, nearly
incompressible boundary layers the compressible and the incompressible productions
coincide; through a compression ($\nabla\!\cdot\!\mathbf{v}<0$:
shock feet, reattachment) the dilatation terms amplify $k$ more than $\omega$
($\gamma<1$), so $\mu_t$ grows.  In the Mach-5
[shock/boundary-layer interaction](../../../vv/2D-swbli.md) the incompressible form gives
a separation bubble about 16% longer and a slower recovery of $C_f$.

## Dilatation dissipation (`sst-dilatation-dissipation`)

A compressibility correction of the dissipation, for the reduced growth of
compressible shear layers (Rumsey, NASA/TM-2009-215705, eqs. 40–43, after
Wilcox and Zeman). The destruction coefficients of $k$ and $\omega$ become

$$
\beta^\ast_c = \beta^\ast\,[1 + \xi^\ast F(M_T)], \qquad
\beta_c = \beta - \beta^\ast\,\xi^\ast F(M_T), \qquad
M_T = \frac{\sqrt{2k}}{a},
$$

with $M_T$ the turbulent Mach number and $a$ the local speed of sound.
`sst-dilatation-dissipation` (default `none`) selects $F$:

| Value | $F(M_T)$ | Constants | Meant for |
|---|---|---|---|
| `wilcox` | $(M_T^2 - M_{T0}^2)\,\mathcal H(M_T - M_{T0})$ | $\xi^\ast = 2$, $M_{T0} = 0.25$ | jets and mixing layers (Sarkar/Zeman/Wilcox family) |
| `zeman` | $\bigl[1 - \exp(-((M_T - M_{T0})/\Lambda)^2)\bigr]\,\mathcal H(M_T - M_{T0})$ | $\xi^\ast = 0.75$, $M_{T0} = 0.2$, $\Lambda = 0.66$ | boundary layers (milder) |

Both raise the dissipation of $k$ and lower that of $\omega$ where $M_T$ is
above the threshold: less eddy viscosity, a shear layer that spreads more
slowly. Rumsey's survey: the Wilcox form gives the measured trend of mixing
layers and over-corrects high-Mach boundary layers (skin friction too low);
the Zeman form improves cold-wall hypersonic skin friction and is too weak
for free shear layers. In a boundary layer $M_T$ stays below 0.25 up to
about Mach 4 (his Fig. 7b), so the Wilcox form leaves it alone there.

MOSE floors $\beta_c$ at 0 (not in the papers): with the Wilcox constants
$\beta_c$ would turn negative for $M_T > 0.65$ and feed $\omega$. The
point-implicit factors of steady runs take $\beta^\ast_c$ and $\beta_c$.
With `none` the coefficients are $\beta^\ast$ and $\beta$ exactly. The
option acts on `SST` and `SST-RC`, not on `Wilcox2006`; the multirate integrator
carries it too (its cell-wise copy of the SST sources, checked by `verify_copies.py`).

## Rotation/curvature correction (SST-RC)

SST-RC sensitizes the model to streamline curvature and system
rotation with the Spalart–Shur correction as adapted to SST by Smirnov and
Menter [10] (TMR SST-RC [8], here on the SST-2003 variants of the model).  The production $P$ of
both equations is multiplied by

$$
f_{r1} = \max\!\bigl[\min(f_\text{rot},\,1.25),\,0\bigr], \qquad
f_\text{rot} = (1 + c_{r1})\,\frac{2\,r^\ast}{1 + r^\ast}
  \bigl[1 - c_{r3}\arctan(c_{r2}\,\tilde r)\bigr] - c_{r1},
$$

$$
r^\ast = \frac{S}{\Omega}, \qquad
\tilde r = \frac{2\,\Omega_{ik}\,S_{jk}}{\Omega\,D^3}\,\frac{DS_{ij}}{Dt}, \qquad
D^2 = \max(S^2,\;0.09\,\omega^2),
$$

with $c_{r1} = 1$, $c_{r2} = 2$, $c_{r3} = 1$, $S = \sqrt{2S_{ij}S_{ij}}$,
$\Omega = \sqrt{2\Omega_{ij}\Omega_{ij}}$.  $f_{r1}$ multiplies $P$ before the
production limiter, so it reaches the $\omega$ equation through the limited
$P$; with the compressible production it multiplies the deviatoric part of
$P$, and the dilatation terms, added after the limiter, are not multiplied.  In
simple shear $r^\ast = 1$ and $\tilde r = 0$, so $f_{r1} = 1$ and the
model reduces to SST.

Implementation notes: $r^\ast$ and the numerator of $\tilde r$ are those of
SA-RC.  $DS_{ij}/Dt$ is its steady convective part
$\mathbf{u}\!\cdot\!\nabla S_{ij}$; in a [rotating frame](../rotating-frame.md)
the frame enters through the absolute vorticity in $\Omega_{ik}$ and $\Omega$,
but the frame-rotation term $(\epsilon_{imn}S_{jn} + \epsilon_{jmn}S_{in})\,\Omega^\text{rot}_m$
of the published $\tilde r$ is not included.  $\Omega$ is floored at
$10^{-30}$ s⁻¹, so cells with no vorticity take the limit $f_{r1} = 1.25$
instead of an undefined value (their production is negligible there).

## References

[8] NASA Langley Turbulence Modeling Resource, "The Menter Shear Stress Transport turbulence model," <https://tmbwg.github.io/turbmodels/sst.html> (formerly turbmodels.larc.nasa.gov/sst.html): definitions and naming of the SST variants (SST-2003, SST-2003m/s/e, SST-RC) and of Wilcox2006-klim.

[9] OpenFOAM Foundation, OpenFOAM-10, `kOmegaSST` model (`src/MomentumTransportModels/momentumTransportModels/Base/kOmegaSST/kOmegaSSTBase.C`).

[10] P. E. Smirnov, F. R. Menter, "Sensitization of the SST turbulence model to rotation and curvature by applying the Spalart–Shur correction term," *J. Turbomach.*, 131(4), 041010, 2009, doi:10.1115/1.3070573.
