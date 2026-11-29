# The case directory

A MOSE case is one directory. This page shows what goes in it, where each file comes from, and how MOSE decides what kind of mesh you gave it.

All configuration comes from two places:

- `input.ini`, the INI file that defines the simulation: numerical settings and physical models ([Configure](configure/index.md)).
- `INPUT/`, a directory with the supporting data: the mixture, the initial condition and the boundary conditions.

!!! tip
    All files within `INPUT/` can be built with the ATLAS pre-processing tools. ATLAS is not required to run MOSE: the files can be created manually or with custom scripts, provided they follow the documented formats.

## The workflow

A typical run, using ATLAS, has four steps:

1. **Setup**: define the mesh, thermodynamic data, initial and boundary conditions.
2. **Preprocess**: run the ATLAS tools to generate the files in `INPUT/`.
3. **Solve**: advance the solution (explicit time integration). See [Run a case](run-a-case.md).
4. **Postprocess**: MOSE writes solution files, wall data, probes and diagnostics. See [Output and probes](configure/output.md).

## Layout

```text
my_case/
├── input.ini                 ← case configuration
├── MOSE.sh                   ← convenience run script (optional)
├── INPUT/
│   ├── phase.txt             ← species and mixture definition
│   ├── thermo.dat            ← thermodynamic property tables
│   ├── ...                   ← other mixture files (chemistry, transport, etc.)
│   ├── ic.*                  ← initial condition grid + flow field
│   ├── bc.txt                ← face-by-face boundary condition data
│   └── decomposition.map     ← block-to-rank assignment, read when decomposition-map names it
└── OUTPUT/                   ← created at runtime
    ├── field.*               ← solution fields (when sol-overwrite = true)
    ├── field1.*              ← solution snapshots (when sol-overwrite = false)
    ├── field2.*
    ├── ...
    ├── wall.*                ← wall quantities (viscous cases only)
    ├── residual-history.dat  ← residual norm vs. iteration
    └── <name>.txt            ← time-history at probe locations
```

| Where | What | Page |
|---|---|---|
| `input.ini` | Models and numerical settings | [Configure](configure/index.md) |
| `INPUT/phase.txt`, `thermo.dat`, … | The gas mixture | [Phase and thermodynamic data](phase.md) |
| `INPUT/ic.*` | Mesh coordinates and starting flow field | [Initial conditions](initial-conditions.md) |
| `INPUT/bc.txt` | Boundary condition of every block face | [Boundary conditions](boundary-conditions.md) |
| `INPUT/decomposition.map` | Which rank takes which block (optional) | [Parallel execution](parallel.md) |
| `OUTPUT/` | Everything MOSE writes | [Output and probes](configure/output.md) |

!!! warning "There is no separate mesh file"
    MOSE reads the grid geometry directly from the initial condition file (the `x`, `y`, `z` node coordinates).

## Files for the models you use

Besides `phase.txt` and `thermo.dat`, `INPUT/` holds the files of the models in use, with the phase prefix in a multi-phase run:

- **`chemistry = finite-rate`**: `chemistry-info.txt` (the name of the mechanism, its reactions and their types) and its rate tables `chemistry-*.dat`. Without `chemistry-info.txt` MOSE stops at the start with a message that names the file (FLINT would otherwise read no rate table and answer every evaluation of the source terms with its bail-out value, which is not a rate). `frozen` and `equilibrium` do not need it.
- **`chemistry = equilibrium`**: `composition.txt`, the elements of the species. Without it MOSE stops at the start with a message.
- **Viscous runs with more than one species and `schmidt = 0`**: `diffusion.dat`, the table of the binary diffusion coefficients, written by the preprocessor with the thermodynamic and transport tables ([Thermodynamics](../theory/physics/thermo/index.md)).

The layouts are in [Phase and thermo file formats](reference/phase-format.md).

## Mesh type

MOSE takes the type of the mesh from the nodes of every block; you do not declare it.

| Mesh | When |
|---|---|
| 3-D | a block has more than one cell in $k$ |
| 2-D | not 3-D, and a block has more than one cell in $j$ |
| 1-D | otherwise |

The set-up summary names the type as `Mesh type`: 1-D, 2-D plane, 2-D axisymmetric wedge (with its angle in rad), 3-D, or 3-D with the angle of its sectors in rad.

**2-D: plane or axisymmetric wedge.**

- A 2-D mesh is an **axisymmetric wedge** when, in every block, the $k = 1$ node plane is the $k = 0$ plane turned about the $x$ axis by the same angle ($x$ and $r = \sqrt{y^2+z^2}$ kept, nodes on the axis included).
- It is **plane** when no block is so turned.
- A mesh with blocks of both kinds stops the run.

**3-D: sectors.** Type `200` on faces 5 and 6 closes a sector: the last $k$ node plane of the block is the first one turned about the $x$ axis by the same angle in every such block, or translated (a periodicity with no rotation). Otherwise the run stops. A block closed on itself over a full turn about $x$, its last $k$ node plane on the first one, is translated by zero: the periodicity by the identity.

**The 1 % rule.** Every node is checked against the move of the nodes per cell in $k$ (defined in [Spatial Discretization](../theory/numerics/spatial/wedge.md)). A block is:

- **turned** when its nodes match the turn to within 1 % of that move and better than a translation;
- **translated** when they match a translation to within 1 % of it and better than a turn, or when the angle is null (a turn by the null angle is the translation by zero);
- and the angles of the blocks agree to 1 %.

So the round-off of the coordinates in the file has to stay below 1 % of a cell in $k$, and a plane slab far from the $x$ axis, which a small turn nearly fits, stays plane. In a wedge whose two planes lie symmetric about $z = 0$ ($y$ the same in both), four significant digits are enough at any angle; three are not in general.

**When the run stops.**

- A 2-D block is nearer a turn than a translation, or nearer a translation than a turn, but not to 1 %: write its coordinates with more digits, or make its $k$ planes parallel for a plane mesh.
- A 2-D block whose node $(0,1)$ (or the node farthest from the axis, when that one lies on it) keeps its azimuth while its $k = 1$ node plane is not the $k = 0$ plane translated to 1 %: $k$ planes that touch or cross, or a $k = 1$ plane scaled radially about the axis.

The periodic images of the wall in the wall distance of the turbulence models follow the same 1 % rule ([Turbulence](../theory/physics/turbulence/wall-quantities.md#wall-distance)).
