# Phase and thermodynamic data

Every MOSE case needs a **phase**: the species of the gas mixture, and the tables that give their properties as functions of temperature. MOSE reads these files from `INPUT/` through the FLINT library. This page tells you which files your case needs and where to get them. The exact file layouts are in [Phase and thermo file formats](reference/phase-format.md).

## What your case needs

| Your case | Files in `INPUT/` |
|---|---|
| Any run | `phase.txt` (species and molar masses) and `thermo.dat` (thermodynamic tables) |
| Viscous run (`equations = navier-stokes`) | also `transport.dat` (viscosity and conductivity) |
| `chemistry = finite-rate` | also `chemistry-info.txt` and the rate tables `chemistry-*.dat` |
| `chemistry = equilibrium` | also `composition.txt` (elements of each species) |
| Viscous, more than one species, `schmidt = 0` | also `diffusion.dat` (binary diffusion coefficients) |

The files of the models you do not use can be absent. A missing file that your settings need stops the run at the start with a message that names it ([below](#when-a-file-is-wrong)).

## Where the files come from

- **ATLAS.** The ATLAS pre-processor (its GPB tool) writes the phase files from a mechanism, into `fromATLAStoSolver/`. This is the normal route; copy or link the files into `INPUT/`.
- **Ready-made mixtures.** The test suite keeps small mixtures in `test/common/`, which the tests link into their `INPUT/`:

    | Folder | Mixture |
    |---|---|
    | `Air` | one species, `air` (no transport) |
    | `Air-viscous` | one species, `Air`, with `transport.dat` |
    | `CHO-N2-viscous` | nine species (CO, CO₂, H, H₂, H₂O, N₂, O, OH, O₂), with `transport.dat` and `composition.txt` |

- **By hand or by script.** ATLAS is not required. Any tool that writes the documented formats works, provided every table is on the same temperature grid.

## The smallest phase

A single gas needs two tiny files and one table. `phase.txt` lists the species and their molar masses in g/mol:

```text
ideal-gas phase
air 28.970418
```

`thermo.dat` then holds one table per species, with the heat capacity, enthalpy and entropy per unit mass at every kelvin. Species with more entries follow the same pattern: one line per species in `phase.txt`, one table per species in `thermo.dat`.

## Rules that keep a phase consistent

- **Species order.** Every file lists the species in the order of `phase.txt`: the tables of `thermo.dat`, the rows of `composition.txt`, the species of the chemistry files.
- **One temperature grid.** All tables of a folder are written on a 1 K grid, with the same last row. `transport.dat` and `diffusion.dat` must end at the last row of `thermo.dat` and start at or below its first row.
- **SI units.** Properties are per unit mass, in SI (J/kg, J/(kg·K), Pa·s, W/(m·K), m²/s). Molar masses in `phase.txt` are in g/mol.
- **Several phases.** The files of a named phase carry its name as a prefix in the ATLAS output. MOSE sets no prefix itself, so put the files of the phase you run into `INPUT/` without the prefix (`phase.txt`, `thermo.dat`, …). The same holds for `bc.txt`.

## When a file is wrong

The set-up summary reports what it loaded, and a file that does not read stops the run with one of these messages:

| Message | What to check |
|---|---|
| `Phase file (phase.txt) not found` / `found but could not be read` | The file is in `INPUT/`; its first line is `ideal-gas phase`; each following line is a name and a molar mass. |
| `Thermo table file not found` / `found but could not be read` | `thermo.dat` is present, with one table per species of `phase.txt`, on the 1 K grid. |
| `Composition file found but could not be read` | `composition.txt` matches the layout in the [format page](reference/phase-format.md#compositiontxt). |
| `Transport table file found but could not be read` | `transport.dat` has one table per species. |
| `Transport data temperature range does not match thermo data range` | `transport.dat` ends at the last temperature of `thermo.dat` and starts at or below its first. |
| `Binary diffusion table (diffusion.dat) found but could not be read` | The file is complete; see the [format page](reference/phase-format.md#diffusiondat). |
| `Binary diffusion table zone count does not match ns*(ns-1)/2 species pairs` | `diffusion.dat` has one table for each pair of species. |
| `Binary diffusion table temperature range does not match thermo data range` | Same rule as for `transport.dat`. |

If `transport.dat` is missing, the transport model is reported as `Unavailable` in the set-up summary.

## Next

- File layouts: [Phase and thermo file formats](reference/phase-format.md).
- Models that use these files: [Equations](configure/equations.md), [Chemistry](configure/chemistry.md).
- The rest of the case: [Initial conditions](initial-conditions.md), [Boundary conditions](boundary-conditions.md).
