# Phase and thermo file formats

The files that define the gas mixture, as MOSE reads them from `INPUT/` through the FLINT library. For which files a case needs and where they come from, see [Phase and thermodynamic data](../phase.md).

MOSE uses **ideal-gas phases**: a mixture of species whose properties are tabulated against temperature. The tables are written ready to use, so no polynomial evaluation or mechanism parsing happens at run time. The full specification, including the chemistry tables, is the [FLINT native format](https://github.com/MarcoGrossi92/FLINT).

| File | Content | Needed for |
|---|---|---|
| [`phase.txt`](#phasetxt) | Species names and molar masses | every run |
| [`thermo.dat`](#thermodat) | Cp, enthalpy, entropy per species | every run |
| [`transport.dat`](#transportdat) | Viscosity and conductivity per species | viscous runs |
| [`composition.txt`](#compositiontxt) | Elements of each species | `chemistry = equilibrium` |
| [`diffusion.dat`](#diffusiondat) | Binary diffusion coefficients per species pair | viscous, several species, `schmidt = 0` |
| [`chemistry-*`](#chemistry-files) | Mechanism and rate tables | `chemistry = finite-rate` |

All tables are in SI units, per unit mass. In a multi-phase set of files the names carry the phase prefix; MOSE reads the files of the phase it runs without a prefix ([details](../phase.md#rules-that-keep-a-phase-consistent)).

## `phase.txt`

The species of the mixture, one per line, after a header line:

```text
ideal-gas phase
<species name>  <molar mass in g/mol>
<species name>  <molar mass in g/mol>
...
```

A mixture of nine species (`test/common/CHO-N2-viscous`):

```text
ideal-gas phase
CO 28.010000
CO2 44.009000
H 1.008000
H2 2.016000
H2O 18.015000
N2 28.014000
O 15.999000
OH 17.007000
O2 31.998000
```

- Line 1 is always `ideal-gas phase`.
- Each following line is a species name and its molar mass, separated by blanks.
- **The order of this file is the species order of the whole case**: `thermo.dat`, `transport.dat`, `composition.txt` and the chemistry files all follow it.

## `thermo.dat`

Tabulated thermodynamic properties, one table (Tecplot zone) per species, in the order of `phase.txt`:

```text
TITLE = "Mass Thermodynamic Properties"
VARIABLES = "Temperature", "Cp", "Enthalpy", "Entropy", "dCp"
ZONE T="Air"
I=5000, F=POINT
1.0 1004.500000 1004.500000 0.034518 0.000000
2.0 1004.500000 2009.000000 696.300861 0.000000
...
```

| Column | Unit | Meaning |
|---|---|---|
| `Temperature` | K | 1 K steps |
| `Cp` | J/(kg·K) | Specific heat at constant pressure |
| `Enthalpy` | J/kg | Specific enthalpy |
| `Entropy` | J/(kg·K) | Specific entropy |
| `dCp` | — | Temperature derivative of Cp (zero for a constant-Cp gas) |

Row T of every table is the value at T kelvin, whatever the first row of the file. `I=` is the number of rows (5000 above; production tables run to 15000 K).

## `transport.dat`

Viscosity and thermal conductivity, one table per species, on the same layout as `thermo.dat`:

```text
TITLE = "Transport Properties"
VARIABLES = "Temperature", "Viscosity", "Conductivity"
ZONE T="Air"
I=5000, F=POINT
1.0 0.000011858686 0.016544513989
...
```

| Column | Unit | Meaning |
|---|---|---|
| `Viscosity` | Pa·s | Laminar viscosity of the species |
| `Conductivity` | W/(m·K) | Thermal conductivity of the species |

The table must end at the last temperature of `thermo.dat` and may start at or below its first; a table that starts higher or ends elsewhere stops the run ("temperature range does not match"). MOSE also accepts the table as `transport.szplt`.

## `composition.txt`

The elements of every species, for `chemistry = equilibrium`:

```text
4
C
H
N
O

composition
1 0 0 1
1 0 0 2
0 1 0 0
...
```

1. The number of elements.
2. Their names, one per line.
3. A blank line, then the word `composition`.
4. One line per species, **in the order of `phase.txt`**, with the number of atoms of each element, in the order of the element list.

In the example, the first species (CO) has one C and one O. Without the file an equilibrium run stops at the start with a message.

## `diffusion.dat`

Binary diffusion coefficients $\mathcal{D}_{ij}$, one table per unordered species pair, for the mixture-averaged diffusion model. It is optional: a viscous run with `schmidt` above 0 does not need it.

```text
TITLE = "Binary Diffusion Coefficients (Pref=101325.000000 Pa)"
VARIABLES = "Temperature", "Dij"
ZONE T="H2-H"
I=15000, F=POINT
...
```

- `Dij` is in m²/s, at the reference pressure `Pref` of the `TITLE`. MOSE rescales it to the local pressure ($\mathcal{D}\propto 1/p$). Without the tag, 1 atm is assumed.
- For $N_s$ species the file holds $N_s(N_s-1)/2$ tables, with the first pair index outermost: (1,2), (1,3), …, (1,$N_s$), (2,3), …, ($N_s$−1,$N_s$). Only one of (i,j) and (j,i) is stored.
- A different number of tables stops the run ("zone count does not match"). The temperature range must cover that of `thermo.dat`, as for `transport.dat`.

## Chemistry files

For `chemistry = finite-rate`:

| File | Content |
|---|---|
| `chemistry-info.txt` | Mechanism name, counts of species and reactions, the type of each reaction, and the stoichiometry |
| `chemistry-Arrhenius.dat` | Forward and backward rate constants of every reaction against temperature |
| `chemistry-Troe.dat`, `chemistry-Lindemann.dat` | Fall-off tables, only for pressure-dependent reactions |

`chemistry-info.txt` starts with the mechanism name, `N.ro species = <n>` and `N.ro reactions = <n>`, followed by a `Reaction type` list (`Arrhenius`, `three-body-Arrhenius` or `falloff-Troe`, one per reaction) and a `Reaction definition` block that gives, for every reaction and every species in the order of `phase.txt`, the coefficient as reactant, as product and as third body. An optional `Reaction orders` block at the end lists explicit forward orders. Without `chemistry-info.txt`, MOSE stops at the start with a message that names the file.

The tables use the same 1 K grid as `thermo.dat`; `chemistry-Arrhenius.dat` must cover its range, and the fall-off tables must have the same first and last row as `chemistry-Arrhenius.dat`. The full layout, with the units of the rates, is in the [FLINT native format](https://github.com/MarcoGrossi92/FLINT).

## The temperature grid

All tables of one `INPUT/` folder share a 1 K grid. MOSE checks it when the files load, and a table that breaks it stops the run with an `[ERROR]` line that names the zone.

- **Every zone** of every table holds the rows T₁, T₁+1, …, T₂ of its first zone: no row missing or repeated.
- **`transport.dat` and `diffusion.dat`** end at the last row of `thermo.dat` and start at or below its first. A table that starts lower is accepted; rows below the range of `thermo.dat` are not used.
- **`chemistry-Arrhenius.dat`** covers the range of `thermo.dat`: first row at or below, last row at or above. A wider rate table is accepted and read at T kelvin.
