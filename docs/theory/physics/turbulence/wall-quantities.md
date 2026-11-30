# Turbulence at Walls: Ghost Cells, Gradients, Wall Distance

What the turbulence source terms read at and near the walls: the ghost cells, the cell gradients and the wall distance. How the source terms are advanced is in [Source-term advance](source-term-advance.md).

## Wall ghost cells of the turbulence variables

Behind a viscous wall the ghost cell of each turbulence variable takes the value that puts the wall
value on the face,

$$
Z_\text{ghost} = 2\,Z_\text{wall} - Z_\text{cell}, \qquad Z = \tilde\nu,\ k,\ \omega ,
$$

with the wall values of the models in [Turbulence Modelling](index.md), here of the specific variables $Z = \tilde\nu, k, \omega$
(the ghost value of $\rho Z$ is that times the density of the ghost cell). It is the rule of CFL3D,
«the actual wall boundary conditions for the turbulence quantities (unlike the primitive variables)
are applied at ghost cells» (S. L. Krist, R. T. Biedron, C. L. Rumsey, *CFL3D User's Manual
(Version 5.0)*, NASA/TM-1998-208444, 1998, appendix H, eq. H-186).

MOSE sets these
values once per stage, from the wall values of the wall flux routines (the same wall state), with
the other ghost values of the wall ([Numerics](../../numerics/spatial/index.md), *Ghost Cells of Walls and Extrapolation Faces*):
the fluxes through the first interior faces and the source terms read the same ghost cells, at every
stage. The source terms read
them in the gradients of the wall cells: the $c_{b2}$ term of SA and its term
$-(\nu+\tilde\nu)\,\nabla\rho\cdot\nabla\tilde\nu/\sigma$, $F_1$ and the cross-diffusion of SST, the
cross-diffusion of Wilcox 2006.

With $\tilde\nu = a\,y$ next to a wall the $c_{b2}$ term of the wall
cell sees $\partial\tilde\nu/\partial y = a$ (manufactured-solution tests); a ghost cell that copied the cell
would give $a/2$. A solid propellant grain that blows its products in through a wall takes the
same rule for its turbulence variables, with the wall values of its flux: those of the blowing wall while
it burns, of the wall at the flame temperature when it does not; a grain modelled as an inflow is a
mass-flux inlet.

## Cell gradients of the source terms

The source terms take, in every cell, the central differences of the values along the three index
directions and map them to Cartesian components with a cell metric. With
the stencil metric it is $M_s = (J_c^{T})^{-1}$ with
$J_c^{T}(:,d) = (\mathbf{x}_{c+e_d} - \mathbf{x}_{c-e_d})/2$, the same central differences of the
cell centres (the mean of the eight nodes): the gradient of a linear field is exact on stretched,
skewed and non-smooth cells (along an index direction with one cell, the edge of the cell and no
difference).

On a mesh of equal parallelograms these gradients are the reference gradient of [14]
(Eq. 1), second order on smooth structured meshes. In a wall cell, for a field that is not linear,
the reflected ghost value $2\phi_\text{wall} - \phi_\text{cell}$ makes the gradient first order, as
the Green–Gauss gradient is in the boundary cells of [14] (Eq. 13).
The ghost cells sit where their value is right: those of the fluxes, at the positions
of the face metric ([Numerics](../../numerics/spatial/index.md)); behind a wall the position of the class of the
quantity, one metric per group: the velocity, the density (whose ghost value follows the temperature:
exact where the pressure and the composition do not vary across the wall cell), the turbulence
variables (a metric of their own only next to gas–surface interaction walls, where the velocity is
extrapolated and they take their wall value).

Behind a zero-gradient face (unused faces, and the inlets
and outlets but the velocity inlet), whose ghost cell copies the
cell, the position is the cell itself, so the difference across the boundary cell is one-sided. The
strain gradient of SA-RC takes, behind the faces between blocks and of a turned sector, the position
of the cell whose velocity gradient the ghost cell holds, and the cell itself behind the other faces
(see [SA-RC](sa-variants.md#sa-rc-spalartshur-rotation-curvature-correction)).

The metrics are computed once at setup and serve the source terms of SA, SA-RC, SST, Wilcox 2006 and
SSG/LRR and the eddy viscosity of the output. With the mean metric it is that of the cell:
the central difference across a cell next to a jump of size $r$ is then wrong by $(r-1)/4$, on a
skewed wall cell a copied density takes a normal gradient it does not have (manufactured-solution tests),
and next to a zero-gradient face the normal component is half the one-sided difference.

## Blowing / wall-suction correction

A wall value of $\omega$ for walls that inject or suck gas, for SST and Wilcox 2006, is
implemented but not offered as a model choice.

## Wall distance

The distance $y$ of the models (SA, the SST blending functions, the wall
value of $\omega$) is the minimum distance from the cell centre, the mean of
its eight nodes, to the wall surface, as the NASA Turbulence Modeling
Resource requires (ref. 13). It is not the distance to the nearest wall node
or face centre, which differs from it wherever the grid lines are not normal
to the wall; next to a convex corner or at the end of a wall it is the
distance to the corner or the end.

The distance to the centre of the nearest wall face is wrong by a fixed
fraction in the first cell of a skewed mesh. With the grid lines at an angle
$\theta$ to the wall normal, the centre of the first cell, at the height
$d_1$, lies $d_1\tan\theta$ along the wall from the centre of its wall face,
the nearest face centre while $d_1\tan\theta$ is at most half the face, at
the distance $d_1/\cos\theta$. The relative error,
$1/\cos\theta - 1$, does not fall with refinement: 1.5 % at 10°, 6.4 % at 20°,
15.5 % at 30°, 41 % at 45°. It enters squared the destruction of SA,
$c_{w1} f_w (\tilde\nu/d)^2$ (a factor $\cos^2\theta$: 0.97, 0.88, 0.75,
0.50), and the arguments of $F_1$ and $F_2$ and the wall value
$\omega_w = 60\nu/(\beta_1 d_1^2)$ of SST. That distance is exact only on
meshes orthogonal to the wall, with the cell centres above the face centres.

- Each face of a wall boundary (viscous walls, coupled walls, a grain that blows through a wall, gas–surface
  interaction walls) is the bilinear
  surface through its four nodes, the face of the cells
  ([Cell volume](../../numerics/spatial/geometry.md#cell-volume)):
  $\mathbf{x}(s,t) = \mathbf{x}_1 + s\mathbf{a} + t\mathbf{b} + st\mathbf{T}$,
  $\mathbf{a} = \mathbf{x}_2 - \mathbf{x}_1$, $\mathbf{b} = \mathbf{x}_4 - \mathbf{x}_1$,
  with the twist $\mathbf{T} = \mathbf{x}_1 - \mathbf{x}_2 + \mathbf{x}_3 - \mathbf{x}_4$
  (corners in cyclic order). The distance to it is its minimum over the face,
  exact to the rounding of the size of the face and of the distance: a face plane
  to the resolution of its coordinates (every face of a 2-D mesh) takes the four
  triangles between its centre and its sides, any other face a certified minimum
  ([Code Structure](../../../development/structure.md#wall-distance) gives the
  algorithm). The four triangles of a twisted face would be wrong by up to
  $(|\mathbf{T}|/16)/y$, 6 % on a unit face twisted by 0.1 at the height 0.1.
- On a 2-D axisymmetric wedge the distance is measured in the
  meridional plane $(x, r)$, $r = \sqrt{y^2+z^2}$, from the cell centre to the
  wall curve. This is the distance to the wall surface of revolution, and it
  does not depend on the angle of the wedge. A wall on the faces of the wedge
  (faces 5–6) stops the run. It is the one exception to the single geometric
  model of the cells: for the wall distance the wall of the wedge is the
  surface of revolution of its meridional curve, for the volumes and the fluxes
  the cells are polyhedra with plane faces; the two differ by
  $r(1 - \cos(\delta/2)) \approx r\delta^2/8$.
- The distance and the face that gives it do not depend on the threads or on
  the ranks.
- Across periodic boundaries the wall goes on: the distance is the minimum over
  the periodic images of the wall too. A periodic connection gives
  the translation from its source face to its own face, and on a 3-D mesh
  without sectors so does a block closed in $k$ by rotational periodicity (its last node
  plane is the first one translated). The images are the integer combinations of
  these translations (along $x$ on an axisymmetric wedge). The two sides of a
  periodic boundary match only to the round-off of the coordinates in the mesh
  file: translations that
  differ by at most $10^{-2}$ of the thinnest cell across the periodic
  boundaries are the same, as in the type of the mesh. The thickness of a
  cell across a periodic face is the distance from the centre of the face to
  the centre of the opposite face of the cell, along the normal of the face;
  for a block closed in $k$ by rotational periodicity, the move of its nodes per cell in
  $k$. The round-off of a coordinate grows with its size, so a tolerance
  relative to the size of the coordinates would depend on where the mesh
  lies; relative to the cells it does not. On a 3-D mesh whose
  sectors are closed by the rotational periodicity (on faces 5–6)
  the images are also the turns by multiples of the sector angle about the
  $x$ axis, up to half a turn either way. A channel periodic in $x$ and turned by
  30 degrees about $z$ gives translations that differ by 1.1e-4 of its cells with
  five significant digits, by 8.8e-4 with four, and by 0.15 with two, which stops
  the run. Translations that do not form a lattice stop the run: one that is not
  an integer combination of the others, more than three independent ones, or one
  not along $x$ on a wedge or with sectors. Only a bounded set of images can hold
  the nearest wall, and only those are searched: a mesh without periodic
  boundaries costs nothing more.
- Each cell takes the sand-grain roughness $k_s$ of the face that gives the
  minimum distance; between faces at the same distance, the first one in the
  boundary file.

## References

[13] NASA Langley Research Center, Turbulence Modeling Resource, "The Spalart–Allmaras Turbulence Model", https://turbmodels.larc.nasa.gov/spalart.html (TMBWG/turbmodels commit 20a39f5, consulted 2026-09-29): minimum distance to the wall.

[14] A. Syrakos, S. Varchanis, Y. Dimakopoulos, A. Goulas, J. Tsamopoulos, "A critical analysis of some popular methods for the discretisation of the gradient operator in finite volume methods," *Phys. Fluids*, 29, 127103, 2017, doi:10.1063/1.4997682.
