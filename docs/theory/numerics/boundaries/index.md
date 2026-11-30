# Boundaries

A boundary face needs a state on its outer side. Two kinds of boundary supply it in different ways: some impose a physical state, which the flux then uses; the others fill the two layers of ghost cells behind the face.

| Page | What it covers |
|---|---|
| [Inlet, Outlet and Nozzle States](inlets-outlets.md) | The state imposed by the outlet (406), the inlets at total conditions (401, 402, 407) and the choked nozzle (420); the directions of one cell |
| [Ghost Cells at Walls and Extrapolation Faces](ghost-cells.md) | What is extrapolated into the two ghost layers, per boundary type *(deep dive)* |

Related pages:

- The records that define a boundary in the case are in [Boundary-Condition Records](../../../user-guide/reference/boundary-conditions.md), and the families in the [User Guide](../../../user-guide/boundaries/index.md).
- Walls that melt, pyrolyse or burn are in [Gas–Surface Interaction](../../physics/gsi/index.md).
- Blocks that meet at a face are in [Mesh Geometry and Block Interfaces](../spatial/geometry.md#faces-between-blocks).
