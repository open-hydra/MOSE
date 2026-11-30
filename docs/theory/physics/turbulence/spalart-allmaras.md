# Spalart–Allmaras (SA)

One transport equation, for the modified eddy viscosity $\tilde\nu$. The corrections are in [SA variants](sa-variants.md).

## Transport equation

The SA model solves a single transport equation for the modified
turbulent viscosity $\tilde\nu$. MOSE takes the model without the $f_{t2}$
term, SA-noft2 in the naming of the NASA Turbulence Modeling Resource, whose
standard SA has it, with $c_{t3} = 1.2$; SA-R and SA-RC apply their
corrections to this model (SA-noft2-R and SA-noft2-RC in that naming). The
equation is

$$
\frac{\partial(\rho\tilde\nu)}{\partial t}
+ \nabla\!\cdot\!(\rho\,\mathbf{v}\,\tilde\nu)
= \underbrace{c_{b1}\,\tilde{S}\,\rho\tilde\nu}_{\text{Production}}
+ \underbrace{\frac{1}{\sigma}\Bigl[
  \nabla\!\cdot\!\bigl((\mu + \rho\tilde\nu)\,\nabla\tilde\nu\bigr)
  + c_{b2}\,\rho\,|\nabla\tilde\nu|^2
  - (\nu + \tilde\nu)\,\nabla\rho\cdot\nabla\tilde\nu
\Bigr]}_{\text{Diffusion}}
- \underbrace{c_{w1}\,f_w\,\rho\!\left(\frac{\tilde\nu}{y}\right)^{\!2}}_{\text{Destruction}}
$$

This is the conservation form of the original equation, which has no density and holds for
compressible flows too: it is $\rho$ times the original equation plus $\tilde\nu$ times the
continuity equation (S. R. Allmaras, F. T. Johnson, P. R. Spalart, *Modifications and
Clarifications for the Implementation of the Spalart–Allmaras Turbulence Model*, ICCFD7-1902,
2012, eq. 9; NASA Turbulence Modeling Resource, Spalart–Allmaras page). Since
$\rho\,\nabla\cdot\bigl((\nu+\tilde\nu)\nabla\tilde\nu\bigr) = \nabla\cdot\bigl(\rho(\nu+\tilde\nu)\nabla\tilde\nu\bigr)
- (\nu+\tilde\nu)\nabla\rho\cdot\nabla\tilde\nu$, the last diffusion term is needed wherever density
and $\tilde\nu$ vary together (boundary layers at high Mach number, shocks): without it, as in
implementations that put the density inside the derivatives, the predictions of supersonic flows
change (NASA Turbulence Modeling Resource, Note 4).

## Model constants

| Constant | Value | Description |
|:--------:|:-----:|-------------|
| $c_{b1}$ | 0.1355 | Production coefficient |
| $c_{b2}$ | 0.622 | Diffusion coefficient |
| $\sigma$ | 2/3 | Turbulent Schmidt number |
| $\kappa$ | 0.41 | von Kármán constant |
| $c_{w1}$ | $c_{b1}/\kappa^2 + (1+c_{b2})/\sigma$ | Destruction coefficient |
| $c_{w2}$ | 0.3 | Destruction coefficient |
| $c_{w3}$ | 2.0 | Destruction coefficient |
| $c_{v1}$ | 7.1 | Damping-function constant |

## Auxiliary functions

$$
\chi = \frac{\tilde\nu}{\nu}, \qquad
f_{v1}(\chi) = \frac{\chi^3}{\chi^3 + c_{v1}^3}, \qquad
f_{v2}(\chi) = 1 - \frac{\chi}{1 + \chi\,f_{v1}(\chi)}
$$

Modified vorticity:

$$
\tilde{S} =
\begin{cases}
\Omega + \bar S, & \bar S \ge -c_2\,\Omega,\\[1ex]
\Omega + \dfrac{\Omega\,(c_2^2\,\Omega + c_3\,\bar S)}{(c_3 - 2c_2)\,\Omega - \bar S}, & \bar S < -c_2\,\Omega,
\end{cases}
\qquad
\bar S = \frac{\tilde\nu}{\kappa^2 y^2}\,f_{v2}(\chi), \quad c_2 = 0.7, \quad c_3 = 0.9,
$$

where $\Omega = \sqrt{2\,W_{ij}\,W_{ij}}$ is the vorticity magnitude, with the rotation tensor
$W_{ij} = \tfrac{1}{2}\left(\partial u_i/\partial x_j - \partial u_j/\partial x_i\right)$ (NASA Turbulence
Modeling Resource, Spalart–Allmaras page), and $y$ is the distance to the nearest wall.  This is
Note 1(c) of that page (from ICCFD7-1902), which replaces $\Omega + \bar S$ where $\bar S < -c_2\,\Omega$:
with it $\tilde S > 0.1\,\Omega$ wherever $\Omega > 0$, without clipping $\tilde S$.

Destruction function:

$$
r = \min\!\left(\frac{\tilde\nu}{\kappa^2 y^2 \tilde{S}},\ 10\right), \qquad
g = r + c_{w2}(r^6 - r), \qquad
f_w = g\!\left(\frac{1 + c_{w3}^6}{g^6 + c_{w3}^6}\right)^{\!1/6}
$$

## Eddy viscosity

$$
\mu_t = \rho\,\tilde\nu\,f_{v1}(\chi)
$$

## Wall boundary condition

$$
\tilde\nu_\text{wall} = 0
$$

on the viscous walls, on the grain of a solid rocket motor that blows its products in through a wall,
and on the gas–surface interaction walls; the wall distance $y$ is measured from them and from the walls
coupled to another solver. A slip wall (in MOSE the same boundary as the symmetry plane) follows the
standard model: the ghost cell copies the cell, a zero normal derivative of $\tilde\nu$, and the
slip wall is not a wall for the distance («the free-slip wall points are not included in the search
when $d$ is computed», P. R. Spalart, S. R. Allmaras,
*La Recherche Aérospatiale* 1994(1), p. 21).

Allmaras, Johnson and Spalart (ICCFD7-1902, §3.3)
propose instead $\tilde\nu = 0$ on slip walls and their inclusion in the distance, as distinct
from symmetry planes; MOSE, whose one boundary serves both, does not make that change.

Negative values are clipped: after every stage MOSE keeps $\rho\tilde\nu \ge 10^{-10}$ (the
realizability floor) and counts the cell updates in which a stage made it negative
([Time-accurate runs](source-term-advance.md#time-accurate-runs-explicit-sources)). ICCFD7-1902 (§3.2) replaces the
clipping with the negative SA model, since clipping «prevents the convergence of discrete PDE
residuals»; MOSE does not implement SA-neg.

## Rough walls — SA-rough

A wall face with a sand-grain roughness height $k_s > 0$ (see the
[wall BCs](../../../user-guide/reference/boundary-conditions.md#viscous-walls)) switches on the
Boeing extension of Aupoix & Spalart (2003). Each cell takes the $k_s$ of its
nearest wall face, and the model changes in three places.

The wall is displaced below the surface by $d_0 = 0.03\,k_s$. Every $y$ above
becomes

$$
d = y + 0.03\,k_s
$$

The damping variable carries the roughness, and $f_{v2}$ is written without
$\chi$ alone, which no longer equals $\tilde\nu/\nu$:

$$
\chi = \frac{\tilde\nu}{\nu} + c_{R1}\,\frac{k_s}{d}, \qquad
f_{v2} = 1 - \frac{\tilde\nu}{\nu + \tilde\nu\,f_{v1}(\chi)}, \qquad c_{R1} = 0.5
$$

The wall condition becomes a Robin condition, so $\tilde\nu$ is nonzero at the wall:

$$
\left.\frac{\partial\tilde\nu}{\partial n}\right|_\text{wall} = \frac{\tilde\nu_\text{wall}}{d_0}
\quad\Longrightarrow\quad
\tilde\nu_\text{wall} = \tilde\nu_1\,\frac{d_0}{y_1 + d_0}
$$

where $\tilde\nu_1$ and $y_1$ are the value and wall distance of the boundary
cell. The eddy viscosity at the wall, $\mu_{t,\text{wall}} = \rho_\text{wall}\,\tilde\nu_\text{wall}\,f_{v1}(\chi_\text{wall})$
with $d = d_0$, then enters the wall shear stress and, on isothermal walls, the
wall heat flux through $\mu_t c_p/\mathrm{Pr}_t$.

With $k_s = 0$ every expression reduces to the smooth model, and MOSE takes the
smooth code path bit for bit.

!!! warning "Scope"
    Roughness is modelled for SA only. With SST, Wilcox 2006, SSG–LRR or a
    laminar run, MOSE prints a warning at start-up and treats every wall as
    smooth. Gas–surface interaction walls are always smooth.

---

## SA Variants

The model has three variants: a compressibility correction (SAcomp), a rotation correction (SA-R) and the Spalart–Shur
rotation-curvature correction (SA-RC). Their definitions are in
[Turbulence Model Variants and Corrections](sa-variants.md).

## References

[5] P. R. Spalart, M. L. Shur, "On the sensitization of turbulence models to rotation and curvature," *Aerosp. Sci. Technol.*, 1(5), 1997.
