# Block and periodic connections

Connection types join mesh faces or transfer a state between blocks. They are not ordinary external boundaries.

| Type | Meaning | Data line |
|---:|---|---|
| `0` | Null / unused face | None |
| `101` | Block connection | Target block, cell, face, and index-direction mapping |
| `201` | Periodic connection by translation | Same record structure as `101` |
| `102` | Chimera / overset connection | Donor counts followed by donor block, cell, and volume-fraction records |
| `103` | Coupled wall | Target block, cell, face, and index-direction mapping |

For `101` and `201`, the two faces must point to each other: each record identifies the cell and face on the opposite side. The index-direction cosine matrix maps source indices to target indices.

MOSE takes the two ghost-cell layers of a connected face from the first two cells of the block across it. If that block is only one cell thick across the face, on the mesh or at a coarse multigrid level, the second layer repeats its cell. An inviscid flux computed with that layer is first order on that block's side, and MOSE prints a warning at set-up. This repeated cell does not make the result depend on the order of the records, the threads or the MPI ranks. For second-order accuracy, use at least two cells across every connected face, also at the coarse multigrid levels.

The face flux is computed once and applied with opposite signs to the two adjoining cells, including when the blocks are assigned to different MPI ranks. The result does not depend on the order of the records in `bc.txt`.

For the exact data-line order, donor record syntax, and validation messages, see the [connection records in the complete reference](../reference/boundary-conditions.md#connection). For block decomposition and MPI assignment, see [Parallel execution](../reference/parallel.md#block-to-rank-assignment).
