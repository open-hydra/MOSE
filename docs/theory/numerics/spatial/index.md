# Spatial Discretization

MOSE uses a cell-centred finite-volume method on structured multi-block grids. This section covers how a face value is built from the cells, and the geometry behind it.

| Page | What it covers |
|---|---|
| [MUSCL Reconstruction](muscl.md) | Second-order face states |
| [Flux Limiters](limiters.md) | The five limiters, and the TVD diagram |
| [Shock Detection](shock-detection.md) | The sensor that lowers the order near shocks |
| [Mesh Geometry and Block Interfaces](geometry.md) | Cell volume, checks of the cells, faces between blocks *(deep dive)* |
| [Face Gradients and Metrics](gradients.md) | Stencil and metric of the viscous fluxes *(deep dive)* |
| [Axisymmetric Wedge and 3-D Sector](wedge.md) | Rotational periodicity *(deep dive)* |

The fluxes through the faces are in [Riemann Solvers](../riemann/index.md); boundary faces in [Boundaries](../boundaries/index.md).

## Finite Volume Framework

The integral form of the conservation law over a cell $\Omega_i$ with
boundary $\partial\Omega_i$ reads

$$
\frac{\mathrm{d}}{\mathrm{d}t}
\int_{\Omega_i}\!\mathbf{U}\,\mathrm{d}V
+ \oint_{\partial\Omega_i}\!\mathbf{F}^{c}\!\cdot\!\hat{\mathbf{n}}\,\mathrm{d}A
= \oint_{\partial\Omega_i}\!\mathbf{F}^{v}\!\cdot\!\hat{\mathbf{n}}\,\mathrm{d}A
+ \int_{\Omega_i}\!\mathbf{S}\,\mathrm{d}V
$$

Approximating the integrals with midpoint quadrature yields the
semi-discrete update

$$
\frac{\mathrm{d}\mathbf{U}_i}{\mathrm{d}t}
= -\frac{1}{V_i}\sum_{f}\bigl(\mathbf{F}^{c}_f
  - \mathbf{F}^{v}_f\bigr)\,A_f
+ \mathbf{S}_i
$$

where $V_i$ is the cell volume and the sum runs over the six faces $f$
of each hexahedral cell. The numerical algorithm consists of the following steps:  
- Convective fluxes: left and right states at each face are
  reconstructed, then an approximate (or exact) Riemann solver returns
  the numerical convective flux $\mathbf{F}^{c}_f$ based on these states and the face normal vector (see [Riemann Solvers](../riemann/index.md)).  
- Diffusive fluxes: velocity, temperature, and species gradients are
  computed at each face with a 10-point stencil and mapped to Cartesian
  coordinates using the face metric tensor.

Rotationally periodic faces join the two $k$ faces of one block, turned about the $x$
axis or translated (see
[Rotational Periodicity and Axisymmetric Wedge](wedge.md)).

### Cell geometry

A cell is the image of the unit cube by the trilinear map of its eight nodes. Each face is the bilinear surface through its four
nodes, the same for the two cells that share it, and its area vector, the one the fluxes take, is half the cross product of its
diagonals. The volume of the cell is the integral of the Jacobian of the map.

At set-up MOSE checks every cell and stops the run on a cell whose Jacobian is zero, folded at a corner or turned against its
block. The volume formula and the checks are in [Mesh Geometry and Block Interfaces](geometry.md).

## Gradient Computation for Diffusive Fluxes

The velocity, temperature and species gradients of the viscous flux are computed with a 10-point stencil at each cell interface: the
two cells that share the face, and four cells along each of the two tangential directions. The gradient in computational space is
mapped to Cartesian coordinates with a face metric tensor $M_f$.

The default face metric takes the same differences of the cell centres as of the field, so the gradient of a linear field is exact on
skewed, stretched and non-smooth meshes. The alternative averages the metrics of the two cells: it is faster, and biased on stretched
meshes. The metric of the ghost cells, the exceptions at some boundaries and the evidence are in
[Face Gradients and Metrics](gradients.md).

## Ghost Cells of Walls and Extrapolation Faces

Behind a viscous wall and an extrapolation face the two layers of ghost cells are filled once per stage, before the fluxes, and the
viscous fluxes, the MUSCL reconstruction and the source terms of the turbulence models read the same values. What is extrapolated
are the quantities whose differences those terms take (the mass fractions, the temperature, the velocity, the specific turbulence and
scalar variables, the pressure); the ghost state follows from them. The rules for each boundary type are in
[Ghost Cells at Walls and Extrapolation Faces](../boundaries/ghost-cells.md).

## Rotational Periodicity and Axisymmetric Wedge

Rotational periodicity on the $k$ faces closes a mesh that turns about the $x$ axis: an axisymmetric wedge (one cell in $k$) or a 3-D
sector (several). The flow beyond one $k$ face is the flow next to the other turned by the angle $\delta$ of the wedge or sector.

MOSE integrates the 3-D equations on the wedge, with no axisymmetric source terms: the pressure and centrifugal terms come from the
fluxes of its two faces. The rotation of the ghost cells, the viscous terms of the wedge and the sector are in
[Axisymmetric Wedge and 3-D Sector](wedge.md).

## Faces Between Blocks

A face shared by two blocks (a block connection or a periodic connection) has one flux, computed once and given to both cells with
opposite signs, as an interior face. Which cell computes it, the shock sensor and the preconditioning velocity it takes, and when
the result equals that of the unsplit mesh, are in [Mesh Geometry and Block Interfaces](geometry.md#faces-between-blocks).

    - [Axisymmetric Wedge and 3-D Sector](wedge.md): rotational periodicity.
