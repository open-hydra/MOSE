# Block and periodic connections

Connection types join mesh faces or transfer a state between blocks. They are not ordinary external boundaries.

| Type | Meaning | Data line |
|---:|---|---|
| `0` | Null / unused face | None |
| `101` | Block connection | Target block, cell, face, and index-direction mapping |
| `201` | Periodic connection by translation | Same record structure as `101` |
| `102` | Chimera / overset connection | Donor counts followed by donor block, cell, and volume-fraction records |
| `103` | Coupled wall | Target block, cell, face, and index-direction mapping |
| `105` | Cut-overlap, a face of the owner block | As `102`; the face flux is that of its pieces in `cut.txt` |
| `106` | Cut-overlap, a face of the cut block inside the owner | As `102`; no flux |

For `101` and `201`, the two faces must point to each other: each record identifies the cell and face on the opposite side. The index-direction cosine matrix maps source indices to target indices.

MOSE takes the two ghost-cell layers of a connected face from the first two cells of the block across it. If that block is only one cell thick across the face, on the mesh or at a coarse multigrid level, the second layer repeats its cell. An inviscid flux computed with that layer is first order on that block's side, and MOSE prints a warning at set-up. This repeated cell does not make the result depend on the order of the records, the threads or the MPI ranks. For second-order accuracy, use at least two cells across every connected face, also at the coarse multigrid levels.

The face flux is computed once and applied with opposite signs to the two adjoining cells, including when the blocks are assigned to different MPI ranks. The result does not depend on the order of the records in `bc.txt`.

For the exact data-line order, donor record syntax, and validation messages, see the [connection records in the complete reference](../reference/boundary-conditions.md#connection). For block decomposition and MPI assignment, see [Parallel execution](../reference/parallel.md#block-to-rank-assignment).

## Cut-overlap (105, 106)

Two overlapping blocks, an owner H and a cut block G, joined conservatively: the cells of G under H are cut by the
boundary of H (open in part) or retired (wholly under H). ATLAS writes two files, `INPUT/<prefix>bc.txt` with the `105`
faces of H inside G and the `106` faces of G inside H (the grammar of `102`), and the cut file `INPUT/<prefix>cut.txt`
with the cut and retired cells, the groups (a cut cell open by less than one half joined to a face neighbour), the open
parts of the faces of the cut cells and the pieces (the part of a `105` face inside one cut cell).

MOSE then advances:

- the cells of H, and the cells of G that are not retired, a cut cell with the volume of its open part and a group as
  one cell (the two members take one state, with the volume of the group: at set-up the mean of their conserved
  variables weighted by their open volumes, so members holding different velocities give the group a temperature above
  theirs by the spread of their kinetic energy);
- across each piece one flux, added to the cell of H and taken from the cut cell; across the open part of each face of
  a cut cell its flux; a closed face carries none. Next to the cut the states of these faces come from least-squares
  gradients limited by Barth and Jespersen; the side of H of a piece takes the limited slopes of its cell along the
  index lines, the partial densities, the pressure and the turbulence variables of a one- or two-equation model each
  scaled by a factor of its own so that at its pieces it stays at least half the cell's value (the partial densities
  and those turbulence variables also at most twice it), the velocity untouched: a strong jump across the cut keeps
  them positive there, as at the faces of the regular scheme, a steep trace species scales its own slope only, and a
  variable that falls by less than half the cell's value toward every piece is not touched (a species born from zero,
  as the radicals of a finite-rate mechanism, can be). With viscous terms each of these faces and pieces
  also carries the viscous flux (and the diffusion of species, turbulence variables and soot) from quadratic
  least-squares fits of the viscous variables of its two cells: the mean of the two fits' gradients at the centroid of
  the face or piece, corrected along the line between the two cells by the difference of their values less the mean of
  the fits' gradients at the midpoint of that line, exact for a quadratic field; the viscosity and conductivity at the
  mean of the two states of the convective flux there. A fit takes the cells within one index ring of its cell (two for
  an owner's cell, and for a cell whose ring does not span a quadratic: the least eigenvalue of the scaled normal
  matrix at most 1e-3 of the largest), a group once by its holder, no retired cell, and the ghost cells that the
  least-squares gradients take, within one index of the cell (across a connection, behind a symmetry face, on the
  wedge faces of a mesh one cell thick, turned by the wedge angle, across an edge or a corner of symmetry faces; never
  behind a `105` face): on a mesh one cell thick
  the third direction, and on a wedge the hoop strain, come from them. The sources of Spalart-Allmaras take the
  velocity, `nu~` and density gradients of these cells and of the owner's cells that hold pieces from their linear
  least-squares gradients over the same kinds of stencil;
- the retired cells of G and the ghost cells of `106` faces from the cells of H, the ghost cells of `105` faces from the
  cells of G, as means of the donors' primitive variables (partial densities, velocity, pressure, and rho times the
  turbulence variable) with the weights of the files, exact for a linear field whatever the gas, at the start of each
  stage; then, from the retired cells, the ghost cells of every boundary face whose fill takes one: the faces of the
  retired cells (a wall or a wedge face of G) and the faces beside them (the second cell of a wall, the source one cell
  deep of a connection), and the tangential neighbours of the source cells of the connections that their viscous flux
  takes (a retired one, or a ghost cell filled from one, only where the owner's boundary passes exactly through an edge
  of the source cell's face: elsewhere the set-up refuses such a source, a cell beside a retired cell being cut and its
  face then listed). Each fill takes the current state of its donors only, so a second fill at once would change
  nothing; a restart reproduces the run in one go, bit for bit.

The mean of the donors' values is exact for a linear field where the weights of the files interpolate it at the ghost
cell; next to the cut, where a donor is cut, grouped or retired, they do not: a linear field is filled to first order
there, and the cells of H next to its `105` faces see it. With `cut-overlap-fill = linear` (`[MOSE-Numerics]`, the
default) each donor of a `105` ghost cell enters the mean (the same primitive variables, the same weights) with its
state taken at the ghost cell, its value plus its least-squares gradient times the offset from the point it stands for
to the centroid of the ghost cell: the fill is exact for a linear field, and the cells of H next to the cut are then as
exact as the rest. The gradient is that of the donor's fluxes, limited at its faces and pieces by Barth and Jespersen
within the bounds of those fluxes (its stencil and the ghost cells across its `106` faces; without the shock detector,
which follows the fills), and the value at the ghost cell is kept within the least and the largest value of the ghost
cell's donors, of their stencils and of those ghost cells: each donor's state stays admissible, and the densities and
the pressure of the mean positive. The linear fill follows the fills that its donors' gradients read (the retired cells
and the ghost cells filled from them) and precedes the tangential neighbours of the connections, which can be ghost
cells of a `105` face. `cut-overlap-fill = convex` keeps the mean of the donors' values. The set-up prints the number of
donor cells; a retired cell or a `106` ghost cell whose donor is a ghost cell of a `105` face (H locally coarser than G)
reads that ghost cell before its linear fill, and the set-up prints a warning with their number.

The least-squares gradients of the cut block are those of the cells of its band (the cut and grouped cells and every
cell within one cell of a cut, grouped or retired cell) and of the donors of the linear fill: each over its 26
neighbours (a group over those of its two members, as one cell; the retired cells with their fills), at the points
their values stand for, weighted by the inverse square of the distance. A neighbour outside the block is a point of
the stencil where its value is that of a point: across a connection the cell it copies, behind a symmetry face
(`300`) or a face of a direction of one cell (`0`) the mirror image of the boundary cell, on the wedge faces of a mesh
one cell thick (`200`) the cell turned by the wedge angle, and across an edge or a corner whose faces are all `300`
or `0` the cell of the block mirrored through each face in turn, its velocity reflected through each symmetry plane
(these edge and corner ghosts are filled at every stage after the retired cells). Next to two symmetry planes the
stencil is then symmetric, and a field that varies along the planes takes no slope across them. The other
neighbours outside the block (behind an extrapolated face `400`, a wall, an inflow or outflow, a `105` or `106`
face, and across an edge or a corner of any of them) are left out: the stencil is lopsided, and a linear
least-squares gradient on it takes a slope from the curvature of the field (next to an extrapolated face, a slope
across the face from the curvature along it: a transverse velocity in a flow along the face). A cell of the band or
a donor whose stencil leaves out a neighbour takes its gradient from a weighted quadratic least-squares fit over the
same points instead, its value at the cell held: the second-order term along an axis only where the points lie on
both sides of the cell along it, the products where they have both components, the coordinates scaled by the
largest distance (on a plane one cell thick, each axis by its own largest offset). The fit is exact for a field
quadratic in its terms, and on points that lie on three planes normal to an axis for any field that varies along
that axis alone. Only its gradient at the cell is used: the second derivatives are dropped, and the state at a face
or piece is the linear reconstruction with that gradient, limited by Barth and Jespersen within the bounds of the
stencil as any other. A cell with a complete stencil keeps the linear least squares; so do the owner's cells, whose
convective states take the slopes along their index lines.

The fit does not touch conservation: it changes the states from which each face and piece computes its one flux,
which still leaves one cell and enters the other. `Cut.Conservation` with every cell of the band and every donor
fitted (a scratch build) drifts the total mass and energy by at most 1.6e-14 over ten steps, as with the selective
rule (1.7e-14), and its residual sums stay at 3.1e-15 or less. A flow along a channel whose band lies on its outer
faces keeps its transverse velocity at most 2.2e-13 of the axial one, with symmetry or extrapolated lateral faces and
on a plane one cell thick (`Cut.OneDimensional`; 6e-4 and 1.3e-2 with the linear gradients alone). Limits: a
neighbour across an edge of a wedge face (`200`) or of any face but `300` and `0` is left out (the cell takes the
fit); the sides are judged along x, y and z, so a missing side oblique to them, or a plane one cell thick oblique to
them, can leave a fit whose points do not support it (the least eigenvalue of its normal matrix at most 1e-3 of the
largest): that cell keeps the linear gradient, and the set-up counts it and warns. An x-only flow past an owner
turned to the cut block (the decks `A20`, `T`, `D`) keeps a transverse velocity of the order of the truncation
error: the cut cells' centroids and the owner's faces are not symmetric about the flow.

With viscous terms the fluxes of the cut are second order in their viscous part. On the decks of
`test/checks/cut-overlap/decks` in the periodic cube (`A20`, the owner rotated; `Aeq0`, coincident faces; `A0e1e-6`, a
layer of cut cells open by 1e-6) the error of the viscous fluxes of the cut layer falls at orders 1.91 to 2.02 between
the two finest levels, 0.82 to 1.41 with linear gradients (`Cut.ViscousTruncation`), and the velocity of a manufactured
solution converges at second order through all three pairs: on `A20` every variable in every region at orders 1.81 to
2.87 (`Cut.MMSViscous`), and in the cut layer of the cut block the pairs' velocity error at most 1.59 times that of the
cut block alone in the same cells (`Cut.MMSViscousPair`). The density and the pressure converge more slowly where the
cut fractions are small: orders 0.47 and 0.53 in the groups of `Aeq0`, 1.46 to 1.79 in the cut cells and groups of
`A0e1e-6`, 1.67 to 1.77 in the band beside them, between the two finest levels. That error is the convective fluxes' of
the cut (made exact by defect correction they leave 0.35 to 0.7 of it), and the second-order viscous fluxes no longer
offset part of it (the density error of the cut cells of `A0e1e-6` is 1.72 times that with linear viscous gradients).
Not measured: an owner coarser than the cut block (no deck: keep the owner no coarser), and the order next to a wall
parallel to the cut (first order where the fits take the linear gradient, below), and a cut in the row of the cut
block next to the axis of a wedge (no deck).

Each flux leaves one cell and enters the other, so the residuals of the cells sum to the fluxes through the boundary of
the mesh to round-off, whatever the options. In a time-accurate run with `integration-variables = cons` (the default)
the update keeps that sum: the totals of mass, momentum and energy change by the boundary fluxes and the sources only,
to round-off. The primitive updates (`prim`, `prec`) and, in steady runs, the step of each cell and the residual
smoothing (`irs`) change the totals as they do on a mesh without a cut; a converged steady solution is conservative. A
group or a cut cell takes the time step of its open faces and pieces; with viscous terms the viscous part of that step
(`vnn`) takes the width of the open cell, the sum of the areas of its open faces and pieces over its volume, instead of
the width of the whole cell, and the largest diffusivity of its members. At the end of the run MOSE writes the line
`Cut-overlap: limited least-squares gradients (variable, cell, stage): <n>`, not counting the variables uniform to
round-off over the stencil of the cell. The solution files end with `cut_class`,
the class of each cell (1 cut, 2 retired, 0 any other: [Output](../configure/output.md#variables)); in the diagnostic
file of a steady run both members of a group show the residual of the group; the wall file holds zeros on the walls of
the retired cells, which carry no flux. At set-up a mesh with edge or corner ghosts in its stencils writes
`Cut-overlap: <n> ghost cells across the edges and corners of the blocks in the least-squares stencils (mirror
images through their symmetry faces)`, and every cut mesh `Cut-overlap: least-squares cells of the band and donors
of the linear fill: <n> complete stencils (linear), <m> leaving out neighbours (across 400: <a>, 105/106: <b>, walls:
<c>, other faces: <d>, edges or corners: <e>), whose quadratic fits take 9 terms: <n9>, 8: <n8>, 7: <n7>, fewer:
<nf>` (a stencil can leave out several kinds), and where a fit's points do not support it `[WARNING] MOSE:
cut-overlap: <n> least-squares cells leave out neighbours and their points do not support a quadratic fit: their
gradients take a slope from the curvature of the field (the linear least squares)`. A viscous run also writes
`Cut-overlap: quadratic fits of the viscous variables for the viscous fluxes of the cut: <n1> over one index ring,
<n2> over two (least eigenvalue ratio <r>)` and, where two rings of a cell do not span a quadratic,
`[WARNING] MOSE: cut-overlap: <n> cells whose neighbours within two index rings do not span a quadratic: their viscous
fluxes take a linear least-squares gradient (first order)`: the cell's least-squares gradient of the convective
fluxes, unlimited, whose stencil holds the retired cells with their fills. A cut layer between a wall and the owner
takes it where two rings of a cell hold no cell across the layer that is not retired: 4 of the 156 cut cells of the
deck `W` of `test/checks/cut-overlap/decks`, 10 to 16 of the 160 cut and grouped cells of `B`, whose viscous fluxes
are first order. So do cells next to the axis of a wedge: with the owner's lower face in the cut block's third row
from the axis, the cut block's second row and the owner's first row take the linear gradient. A cut next to the walls
`300` to `302` holds the free stream at rest and conserves mass over its steps, and energy except where a wall holds a
fixed temperature. On a wall `301` or `302` of a cut cell or of a member of a group, the differences across the wall
(the stress, the heat flux, the temperature of the wall `301` and the wall values of the turbulence model) are taken
over the distance from the wall of the point where the state of the cell stands, the centroid of its open part or of the
group, not over that of the whole cell's centre: a velocity or a temperature linear in the distance from the wall gives
its stress and heat flux to round-off. On a symmetry plane `300` of a cut cell or of a member of a group the viscous
flux takes the normal derivative of the normal velocity over twice that distance (the cell and its mirror image), and on
the plane of any cell next to them too the derivatives along the plane from the cell's least-squares gradient, not from
its index neighbours, whose states stand at other points: a velocity linear in the position that the plane mirrors gives
its stress to round-off. A wall or symmetry face that the cut file lists carries its flux through its open area. The
wall distance of Spalart-Allmaras of a cut cell or of a member of a group is moved at set-up to the same point: the
distance of the whole cell's centre plus its gradient, from the distances of the cell's neighbours along its index
lines, times the offset of the point, exact where the nearest wall is a plane.

This version runs a cut-overlap mesh with the Euler equations, laminar Navier-Stokes or the Spalart-Allmaras model in
its plain form (`turbulence = SA`), one grid level and one MPI process (OpenMP threads are fine), without `102` records
in the same `bc.txt` (`104` is allowed) and without a rotating frame (`rotational-frame = rigid-body`: the frame
velocity of a face is taken at the mean of its nodes, not at the centroid of its open part). The other turbulence models
are refused: the rotation and curvature terms (`SA-RC`, `SST-RC`) and the sources of `SST`, `Wilcox2006` and the SSG/LRR
models take central differences next to the cut, and `SA-R` and `SAcomp` have no test on a cut mesh. The reconstruction
is `space-reconstruction = MUSCL`: the cut cells and the cells beside them reconstruct with their limited least-squares
gradients whatever the key says, so a first-order run would be first order on the other cells only. Soot
(`soot-generation`) is not supported. Otherwise it stops at set-up with one of:

```text
[ERROR] MOSE: boundary codes 105/106 (cut-overlap) in a rotating frame are not supported by this version
[ERROR] MOSE: boundary codes 105/106 (cut-overlap) need one grid level: [MOSE-Multigrid] levels (or [HYDRA-Multigrid] levels) is <n>
[ERROR] MOSE: boundary codes 105/106 (cut-overlap) run on one MPI process: this run has <n>
[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with turbulence = <model> are not supported by this version: a cut-overlap mesh runs the Euler equations, laminar Navier-Stokes or turbulence = SA
[ERROR] MOSE: <prefix>bc.txt holds 102 (chimera) records beside 105/106 (cut-overlap) records: a phase uses one of the two (104 is allowed beside either)
[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with a first-order reconstruction are not supported by this version: a cut-overlap mesh runs space-reconstruction = MUSCL
[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with soot-generation = <model> are not supported by this version
```

The multirate integrator (`[MOSE-Multirate]`) refuses a cut-overlap mesh at its first step.

The cut region (the cut cells, the groups and the retired cells of the cut block) may not reach a connection of the cut
block: a connection or periodic face (`101`, `201`) of a retired or a cut cell, or one that the cut file lists, stops
the set-up; the partner of a group, a whole cell, may carry one. On a 3-D mesh a `200` face may not belong to a cut,
grouped or retired cell, on either side of the pair (two retired cells included). A coupler face (`103`, `104`), an inflow or outflow face (`401` to
`408`, `410`, `420`), a manifold (`501`) or a wall of `502` to `506` may not lie on a cut, grouped or retired cell: their
routines take the open area of the face but nothing else of the cut. The walls `300` to `302`, the extrapolated faces
(`400`), the wedge faces of a mesh one cell thick (`200`) and the faces without a flux (`0`) may.

The two files must agree, and the cut file must be complete; the set-up stops otherwise, with one of:

```text
[ERROR] MOSE: INPUT/<prefix>bc.txt holds 105/106 records but INPUT/<prefix>cut.txt is missing
[ERROR] MOSE: INPUT/<prefix>cut.txt is present but INPUT/<prefix>bc.txt holds no 105/106 record
[ERROR] MOSE: <prefix>cut.txt: format version <n> is not 1
[ERROR] MOSE: <prefix>cut.txt line <l>: block, cell or face index out of range (<block> <i> <j> <k>)
[ERROR] MOSE: <prefix>cut.txt: cut cell (<b>, <i>, <j>, <k>) does not close: <x> h^2 above 1e-9 h^2
[ERROR] MOSE: <prefix>cut.txt: cut cell (<b>, <i>, <j>, <k>) has open fraction <f> below 0.5 and no group
[ERROR] MOSE: <prefix>cut.txt: cell (<b>, <i>, <j>, <k>) of group <id> is not cut and its volume <v> is not the cell's, <V> (tolerance 1e-9 relative)
[ERROR] MOSE: <prefix>cut.txt: group <id> is not a pair of face neighbours of one block, one with an open fraction below 0.5 and one with 0.5 or more
[ERROR] MOSE: <prefix>cut.txt retired cell (<b>, <i>, <j>, <k>): donor (<hb>, <hi>, <hj>, <hk>) is not a cell of block <hb> or of its first ghost layer across one face
[ERROR] MOSE: <prefix>cut.txt retired cell (<b>, <i>, <j>, <k>): donor (<hb>, <hi>, <hj>, <hk>) is a retired cell
[ERROR] MOSE: <prefix>cut.txt retired cell (<b>, <i>, <j>, <k>): donor (<hb>, <hi>, <hj>, <hk>) is a ghost cell of the cut block
[ERROR] MOSE: <prefix>cut.txt retired cell (<b>, <i>, <j>, <k>): weight <q> is <w>, not in [0, 1]
[ERROR] MOSE: <prefix>cut.txt retired cell (<b>, <i>, <j>, <k>): its weights do not sum to 1: sum - 1 = <x> (tolerance 1e-12)
[ERROR] MOSE: <prefix>bc.txt record <n> (106): donor (<hb>, <hi>, <hj>, <hk>) is not a cell of block <hb> or of its first ghost layer across one face
[ERROR] MOSE: <prefix>bc.txt record <n> (106): donor (<hb>, <hi>, <hj>, <hk>) is a retired cell
[ERROR] MOSE: <prefix>bc.txt record <n> (106): donor (<hb>, <hi>, <hj>, <hk>) is a ghost cell of the cut block
[ERROR] MOSE: <prefix>bc.txt record <n> (<105 or 106>): donor (<b>, <i>, <j>, <k>) is not a cell of a block of the mesh
[ERROR] MOSE: <prefix>bc.txt record <n> (105): donor (<b>, <i>, <j>, <k>) is not a cell of block <b>
[ERROR] MOSE: <prefix>bc.txt record <n> (105): donor (<b>, <i>, <j>, <k>) is a retired cell or a group partner (a group is named by its holder)
[ERROR] MOSE: <prefix>bc.txt record <n> (105): weight <q> of ghost layer <l> is <w>, not in (0, 1]
[ERROR] MOSE: <prefix>bc.txt record <n> (106): weight <q> of ghost layer <l> is <w>, not in [0, 1]
[ERROR] MOSE: <prefix>bc.txt record <n> (<105 or 106>): the weights of ghost layer <l> do not sum to 1: sum - 1 = <x> (tolerance 1e-12)
[ERROR] MOSE: <prefix>cut.txt: piece <p> lies on face <f> of cell (<b>, <i>, <j>, <k>), which is not a 105 record of <prefix>bc.txt
[ERROR] MOSE: <prefix>cut.txt: the pieces of 105 record <n> (cell (<b>, <i>, <j>, <k>), face <f>) do not make up its face: <x> h^2 above 1e-9 h^2
[ERROR] MOSE: <prefix>cut.txt: the face between cell (<b>, <i>, <j>, <k>) and the retired cell (<b>, <i>, <j>, <k>) is listed open in FACES: a face of a retired cell is closed
[ERROR] MOSE: <prefix>cut.txt: cell (<b>, <i>, <j>, <k>) is neither cut nor retired but has a face to the retired cell (<b>, <i>, <j>, <k>) (an internal wall: the cut misses it)
[ERROR] MOSE: <prefix>bc.txt record <n> (<101 or 201>) joins the retired cell (<b>, <i>, <j>, <k>): the faces of a connection lie outside the owner
[ERROR] MOSE: <prefix>bc.txt record <n> (200) joins the cell (<b>, <i>, <j>, <k>) to the retired cell (<b>, <i>, <j>, <k>) across the k faces of a 3-D mesh: a retired cell takes no flux
[ERROR] MOSE: <prefix>bc.txt record <n> (<101 or 201>) joins the cut cell (<b>, <i>, <j>, <k>): the cut region may not reach a connection of the cut block
[ERROR] MOSE: <prefix>bc.txt record <n> (200) joins the <cut, grouped or retired> cell (<b>, <i>, <j>, <k>) to the cell (<b>, <i>, <j>, <k>) across the k faces of a 3-D mesh: a 200 face of a cut, grouped or retired cell is not supported by this version
[ERROR] MOSE: <prefix>bc.txt record <n> (<code>) lies on the <cut, grouped or retired> cell (<b>, <i>, <j>, <k>): boundary code <code> on a cut, grouped or retired cell is not supported by this version
[ERROR] MOSE: <prefix>bc.txt record <n> (<101, 201 or 200>) lies on face <f> of the cut cell (<b>, <i>, <j>, <k>), which the cut file lists (FACES): a connection gives both sides the flux through the open area of one side, from index stencils that read values at open centroids
[ERROR] MOSE: cut-overlap: the least-squares stencil of cell (<b>, <i>, <j>, <k>) does not span three directions
```

An open fraction of 0.5 within 1e-9 is not below one half. The h of the two closures is the size of the whole cell, as
ATLAS scales its own: the cube root of its volume, on a mesh one cell thick (a plane or a wedge) sqrt(V / t), t the
cell's thickness. The cut file's own reading adds the lines

```text
[ERROR] MOSE: <prefix>cut.txt: cannot open <path>
[ERROR] MOSE: <prefix>cut.txt line <l>: cannot read <what the line holds>
[ERROR] MOSE: <prefix>cut.txt line <l>: cannot read the line: the file ends before it
[ERROR] MOSE: <prefix>cut.txt line <l>: cell (<b>, <i>, <j>, <k>) is listed twice in CELLS
[ERROR] MOSE: <prefix>cut.txt line <l>: group <id> is negative
[ERROR] MOSE: <prefix>cut.txt: retired cell (<b>, <i>, <j>, <k>) has no line in RETIRED
```

and the like for the faces and pieces listed twice or not matching CELLS.
