# Menter SST k–ω

The Shear Stress Transport model blends a $k$–$\omega$ formulation
(near walls) with a $k$–$\varepsilon$-like behaviour (in the
freestream) using blending functions.

MOSE implements the **SST-2003** version of the model (Menter, Kuntz &
Langtry [3]; the original model is Menter 1994 [2]) as specified by the NASA
Turbulence Modeling Resource [8]: eddy viscosity built from the strain
invariant $S$, production limiter $10\,\beta^\ast\rho\,\omega k$ in both
equations, and the 2003 constants.  Two choices set the remaining
details, the form of the production and the energy coupling; the last two columns give the TMR name of each variant:

| Production | $P$ | Without energy coupling (default) | With energy coupling |
|---|---|---|---|
| incompressible (default) | $\mu_t S^2$ | SST-2003m | SST-2003s |
| compressible | $\tau_{ij}\,\partial u_i/\partial x_j$ (exact), arranged as in OpenFOAM's `kOmegaSST` | none | none |

The suffix records the approximations [8]: without the
[energy coupling](energy-coupling.md) the
$-\tfrac23\rho k\,\delta_{ij}$ part of $\tau_{ij}$ is left out of the
momentum and energy equations ("m", "e"); "m" and "s" approximate the production
by $\mu_t S^2$, which TMR describes as exact for incompressible flow and
"typically considered a very good approximation, except perhaps for very high
Mach number flows"; SST-2003e and SST-2003 take the exact production and limit
all of it.  With the compressible production the limiter acts on the deviatoric part of $P$
only, and the $\omega$ equation takes the dilatation term
$-\tfrac23\gamma\rho\omega\,\nabla\!\cdot\!\mathbf{v}$, as in OpenFOAM: these two
variants have no TMR name (see [Compressible production](sst-variants.md#compressible-production)). SST-RC adds the
[rotation/curvature correction](sst-variants.md#rotationcurvature-correction-sst-rc).

## Transport equations

$$
\frac{\partial(\rho k)}{\partial t}
+ \nabla\!\cdot\!(\rho\,\mathbf{v}\,k)
= P_k - \beta^\ast\,\rho\,\omega\,k
+ \nabla\!\cdot\!\bigl[(\mu + \sigma_{k}\,\mu_t)\,\nabla k\bigr]
$$

$$
\frac{\partial(\rho\omega)}{\partial t}
+ \nabla\!\cdot\!(\rho\,\mathbf{v}\,\omega)
= \frac{\gamma\,\rho}{\mu_t}\,P_k - \beta\,\rho\,\omega^2
+ \nabla\!\cdot\!\bigl[(\mu + \sigma_{\omega}\,\mu_t)\,\nabla\omega\bigr]
+ 2(1 - F_1)\,\frac{\rho\,\sigma_{\omega 2}}{\omega}\,\nabla k\!\cdot\!\nabla\omega
$$

The last term is the **cross-diffusion** term, active only in the
freestream ($F_1 \to 0$).

## Production limiter

$$
P_k = \min\!\bigl(\mu_t\,S^2,\;10\,\beta^\ast\,\rho\,\omega\,k\bigr)
$$

This prevents unbounded growth of $k$ in stagnation regions.

!!! note "$\omega$-production uses the *limited* $P_k$"
    Per the NASA Turbulence-Modelling-Resource SST-2003 specification [8], the
    $\omega$-equation production is

    $$
    P_\omega = \frac{\alpha}{\nu_t}\,\tilde P_k
             = \frac{\gamma\,\rho}{\mu_t}\,\tilde P_k, \qquad
    \tilde P_k = \min\!\bigl(\mu_t S^2,\;10\,\beta^\ast\rho\,\omega\,k\bigr),
    $$

    i.e. it is built from the **same limited** production $\tilde P_k$ used in
    the $k$-equation, *not* the unlimited $\gamma\rho S^2$.  (The unlimited form
    that appears in the original 2003 paper is a typographical error, corrected
    on the TMR page.)  MOSE therefore applies the production limiter first and
    forms $P_\omega$ from the limited value; this matches the reference SST-2003
    codes (e.g. SU2's default `V2003`).

## SST Variants and Options

Beyond the model above, SST has four options: the compressible form of the production, a compressibility correction of the
dissipation, a rotation-curvature correction (SST-RC), and the coupling of $k$ with the energy of the mean flow, which the default
drops. Their definitions are in [Turbulence Model Variants and Corrections](sst-variants.md).

## Eddy viscosity

$$
\mu_t = \frac{\rho\,k\,a_1}{\max(a_1\,\omega,\;S\,F_2)}
$$

where $S = \sqrt{2\,S_{ij}\,S_{ij}}$ is the strain-rate magnitude and
$a_1 = 0.31$.

## Model constants

All blended coefficients $\phi$ are computed as
$\phi = F_1\,\phi_1 + (1 - F_1)\,\phi_2$.

| Constant | Set 1 ($\phi_1$) | Set 2 ($\phi_2$) |
|:--------:|:-----------------:|:-----------------:|
| $\sigma_k$ | 0.85 | 1.0 |
| $\sigma_\omega$ | 0.5 | 0.856 |
| $\beta$ | 0.075 | 0.0828 |
| $\gamma$ | 5/9 | 0.44 |

Universal: $\beta^\ast = 0.09$, $a_1 = 0.31$, $\kappa = 0.41$.

## Blending functions

$$
F_1 = \tanh\!\bigl(\arg_1^4\bigr), \qquad
\arg_1 = \min\!\left(
  \max\!\left(\frac{\sqrt{k}}{0.09\,\omega\,y},\;
              \frac{500\,\nu}{\omega\,y^2}\right),\;
  \frac{4\,\rho\,\sigma_{\omega 2}\,k}{CD_{k\omega}\,y^2}\right), \qquad
CD_{k\omega} = \max\!\bigl(2\,\rho\,\sigma_{\omega 2}\,\omega^{-1}\,\nabla k\!\cdot\!\nabla\omega,\;10^{-10}\bigr)
$$

$$
F_2 = \tanh\!\bigl(\arg_2^2\bigr), \qquad
\arg_2 = \max\!\left(\frac{2\sqrt{k}}{0.09\,\omega\,y},\;
                      \frac{500\,\nu}{\omega\,y^2}\right)
$$

## Wall boundary conditions

$$
k_\text{wall} = 0, \qquad
\omega_\text{wall} = C\,\frac{\nu_w}{y_c^2}
$$

with $y_c$ the wall distance of the wall-adjacent cell centre and $\nu_w$ the
laminar viscosity at the wall.  $C$ takes one of two values:

- practical (default): $C = 10 \times 6/\beta_1 = 800$, Menter's
  over-specification of the near-wall limit, robust on meshes that do not
  resolve the viscous sublayer;
- asymptotic: $C = 6/\beta_1 = 80$, the viscous-sublayer solution
  $\omega = 6\nu/(\beta_1 y^2)$ evaluated at $y_c$, for wall-resolved meshes.

The wall flux of the walls that blow (pyrolysis and surface-reaction walls while they ablate, a solid
propellant grain while it burns) takes $C = 800$ with either value.

MOSE imposes $\omega_\text{wall}$ on the wall **face** (ghost value
$2\,\omega_\text{wall} - \omega_P$) and solves the $\omega$ equation in the
wall-adjacent cell.  Codes that instead **fix the wall-adjacent cell** to
$6\nu_w/(\beta_1 y_c^2)$ (OpenFOAM's `omegaWallFunction`) are not equivalent
even with the same $C$: since the sublayer solution is infinite at the wall, the
face value $80\,\nu_w/y_c^2$ yields $\omega \approx 6\nu/[\beta_1 (y + y_c)^2]$,
about a quarter of the sublayer value in the first cell.  In the
[SWBLI case](../../../vv/2D-swbli.md) that alone moves the separation point by about
1 mm, so a code-to-code comparison must apply the condition in the same way.

Either value grows as $1/y_c^2$ under grid refinement, which is the origin of the
near-wall stiffness handled by the [numerical treatment of the source
terms](source-term-advance.md).

## References

[2] F. R. Menter, "Two-equation eddy-viscosity turbulence models for engineering applications," *AIAA J.*, 32(8), pp. 1598–1605, 1994, doi:10.2514/3.12149.

[3] F. R. Menter, M. Kuntz, R. Langtry, "Ten years of industrial experience with the SST turbulence model," in *Turbulence, Heat and Mass Transfer 4*, Begell House, pp. 625–632, 2003.

[8] NASA Langley Turbulence Modeling Resource, "The Menter Shear Stress Transport turbulence model," <https://tmbwg.github.io/turbmodels/sst.html> (formerly turbmodels.larc.nasa.gov/sst.html): definitions and naming of the SST variants (SST-2003, SST-2003m/s/e, SST-RC) and of Wilcox2006-klim.
