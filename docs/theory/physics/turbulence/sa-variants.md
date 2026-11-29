# SA Variants and Corrections

The variants of the [Spalart–Allmaras model](spalart-allmaras.md): a compressibility correction (SAcomp), a rotation correction (SA-R) and the Spalart–Shur rotation-curvature correction (SA-RC).

## Compressibility Correction

The correction of Paciorri and Sabetta (J. Spacecraft Rockets 40(3), 2003,
doi:10.2514/2.3967) for the reduced growth of compressible mixing layers.
The production term is multiplied by $f_1(\tilde M_c)\,f_2(\tilde M_c)$, with

$$
f_1(M_c) = \frac{0.6}{1 + 9 M_c^6} + 0.4, \qquad
f_2(M_c) = \frac{0.44}{1 + 14 M_c^5} + 0.56
$$

(their eqs. 5 and 6: the growth-rate and shear-stress ratios of a
compressible mixing layer to the incompressible one, fitted to measurements
against the convective Mach number $M_c$). The local estimate $\tilde M_c$
solves their eq. 12,

$$
\tilde M_c^2\, f_2(\tilde M_c) = \frac{\nu_t\,|\omega|}{4\,\tau_i\,a^2}
= 25\,\frac{\tilde\nu f_{v1}\,|\omega|}{a^2},
$$

with $\tau_i = 0.01$ the shear-stress ratio of the incompressible model,
$\nu_t = \tilde\nu f_{v1}$ the eddy viscosity, $|\omega|$ the vorticity and
$a$ the local speed of sound; both sides are numbers. The code solves it by
Newton's method from $\tilde M_c = 1$ (the left side grows with $\tilde M_c$:
one root). At low $\tilde M_c$ the factor is 1; it falls to 0.22 at
$\tilde M_c \gtrsim 1.5$.

!!! note "Boundary layers"
    The paper fits mixing layers and warns that the correction alters the
    compressible boundary layer at high Mach number, where $\tilde M_c$ is
    large too; it gives no switch, and MOSE applies the correction in every
    cell. Before 2026-11 the code divided by $a$ instead of $a^2$: the factor
    then depended on the unit of length and cut the production wherever the
    shear was strong, whatever the Mach number.

## SA-R — Rotation Correction

SA-R replaces $\tilde S$ in the production by $\tilde S + C_\text{rot}\min(0,\,S - \Omega)$,
with the strain-rate magnitude $S = \sqrt{2\,S_{ij}\,S_{ij}}$:

$$
P_\text{SA-R} = c_{b1}\,\bigl[\tilde{S} + C_\text{rot}\,\min(0,\,S - \Omega)\bigr]\,\rho\tilde\nu
\qquad (C_\text{rot} = 2)
$$

The production is reduced where the vorticity exceeds the strain rate, as in vortex cores, and
unchanged where it does not (NASA Turbulence Modeling Resource, Spalart–Allmaras page, SA-R, after
Dacles-Mariani et al., *AIAA J.* 33(9), 1995).

## SA-RC — Spalart–Shur Rotation-Curvature Correction

A more sophisticated rotation/curvature correction that modulates the
production term via a correction factor $f_{r1}$:

$$
r^\ast = \frac{S}{\Omega}, \qquad
\tilde{r} = \frac{2\,\omega_{ik}\,S_{jk}}{D^4}\left(\frac{DS_{ij}}{Dt}
  + (\varepsilon_{imn}S_{jn} + \varepsilon_{jmn}S_{in})\,\Omega'_m\right), \qquad
D^2 = \tfrac{1}{2}\,(S^2 + \Omega^2)
$$

where $\omega_{ik}$ is the rotation tensor of the absolute vorticity and $\Omega'$ the rotation rate
of the frame, zero in a fixed frame (NASA Turbulence Modeling Resource, SA-RC). MOSE computes the
factor $2r^\ast/(1 + r^\ast)$ of $f_{r1}$ below as $2S/(S + \Omega)$: where the vorticity vanishes it
takes its limit, 2. Where strain and vorticity are both below $10^{-30}\ \mathrm{s^{-1}}$, in a fluid
at rest in a fixed frame or a uniform flow, $r^\ast$ is not defined (the velocity gradient there is the
$10^{-40}$ that MOSE adds to the velocity differences, times the metric of the cell): MOSE takes the
value of simple shear, 1, with $\tilde r = 0$, so that the correction does not act and the production
there is that of SA.

The correction factor:

$$
f_{r1} = (1 + c_{r1})\,\frac{2\,r^\ast}{1 + r^\ast}\,
  \bigl(1 - c_{r3}\arctan(c_{r2}\,\tilde{r})\bigr) - c_{r1}
$$

with constants $c_{r1} = 1$, $c_{r2} = 12$, $c_{r3} = 1$ (NASA Turbulence Modeling Resource,
SA-RC). Production is multiplied by $f_{r1}$, which is not bounded and can be negative.

MOSE evaluates the Lagrangian derivative $DS_{ij}/Dt = \partial S_{ij}/\partial t + u_k\,\partial
S_{ij}/\partial x_k$ with its convective part only. Without the time term the correction holds for
steady flows only: «Without the time term, the model is not correct in a time-dependent flowfield»
(NASA Turbulence Modeling Resource, Spalart–Allmaras page, SA-RC). Time-accurate runs with the
correction are outside its validity.

MOSE takes $\partial S_{ij}/\partial x_k$ with central differences of the velocity gradients
$G = \nabla\mathbf{u}$ of the cell and of its neighbours, mapped to Cartesian components with a cell metric. Next to a block face the
neighbour is the first ghost cell, and the difference is right when the ghost cell holds the value
of a definite cell and the metric takes the position of that same cell: for $S_{ij}$ linear in
space the difference is then exact (with the stencil metric, the metric of the
differences of these positions: [Cell gradients of the source terms](wall-quantities.md#cell-gradients-of-the-source-terms)).

- Behind a face between blocks or of a periodic pair the ghost cell holds $G$ of the
  cell across (from another MPI rank by message), and the metric
  takes its centre, plus the translation of a periodic pair. $G$ is a tensor in Cartesian
  components: it is copied whatever the orientation of the two blocks. The cell next to the face
  then takes the central difference of the undivided mesh, and the result does not depend on how
  the mesh is divided into blocks or among ranks.
- Behind a face of rotational periodicity, the ghost cell holds $R\,G\,R^{\mathsf T}$, $G$ of
  the image cell that the velocity takes there, turned by the same rotation $R$ about $x$: a flow
  invariant under the turn, $\mathbf{u}(R\mathbf{x}) = R\,\mathbf{u}(\mathbf{x})$, has
  $G(R\mathbf{x}) = R\,G(\mathbf{x})\,R^{\mathsf T}$. On a 3-D sector the image is the cell next to the
  opposite face and the metric takes its position turned; on the 2-D wedge it is the cell itself,
  and along $k$ the metric takes the edge of the cell, as for the velocity. With a zero sector angle
  (a planar mesh, a translated sector) the ghost cell holds a copy of the cell, as below.
- Behind the other faces (walls, symmetry, inflow, outflow, chimera, mapped faces) the ghost cell
  holds a copy of the gradient of the cell and the metric takes the cell itself: the difference
  across the boundary cell is one-sided, a choice of the model.
