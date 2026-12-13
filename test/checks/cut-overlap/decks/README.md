# Cut-overlap decks

The files of the cut-overlap gates (`Cut.FreeStream`, `Cut.LinearContact`, `Cut.Conservation`, `Cut.SmallCells`,
`Cut.Positivity`, `Cut.Discontinuities`, `Cut.Order`, `Cut.MMSViscous`, `Cut.MMSViscousPair`, `Cut.ViscousTruncation`,
`Cut.Steady`, the cut-overlap legs of `OpenMPEquiv` and `InputChecks.CutOverlap`): per deck and level `<deck>-r<r>/`,
the cut file `cut.txt` and one `bc-<faces>.txt` per kind of outer faces of the cut block (`extrapolation`, `symmetry`,
`periodic`, `steady`), as ATLAS's BCB writes them into `fromATLAStoSolver/`. The meshes and the states are not stored:
`make_deck.py case` writes a case folder from the deck's map and a state (its header lists the decks, the faces and the
states); `check_cut.py` measures the runs (standard library), `cell_average.py` the vortex of `Cut.Order` against cell
averages (numpy); `cases.sh` holds the helpers of the gates' `run.sh`.

| Deck | Levels | Faces | What |
|---|---|---|---|
| `A20` | 1, 2 | extrapolation, symmetry, periodic | the owner rotated by 20, 15, 10 degrees, every edge and corner inside G |
| `A20` | 3, 4 | periodic | the levels 3 and 4 of `Cut.Order` |
| `Aeq0` | 1 to 3 | periodic; extrapolation at 1, 2 (and symmetry at 1) | equal grids, the owner's faces on node planes of the cut block (ties) |
| `A0e1e-6` | 1 to 3 | periodic; extrapolation, symmetry at 1, 2 | a layer of cut cells open by 1e-6 |
| `D` | 1 (and 2) | extrapolation, symmetry (1) | a wedge of 5 degrees one cell thick |
| `B` | 1 | symmetry, steady, extrapolation | common walls and a sheared face of the cut block, its `106` faces |
| `T` | 1 | extrapolation | a plane one cell thick (t = 1e-3 h) 1e4 from the origin along x |
| `W` | 1 | symmetry | the unit cube, its first layer cut parallel to the wall y = 0 by the face y = 0.6 h of a box of cells h / 4 |
| `G1` | 1 to 4 | periodic (symmetry at 2, steady at 1) | the cube alone: the one block of the references |
| `C` | 1 | symmetry | a channel along x, the owner flush with its end: the band on the outer faces (`Cut.OneDimensional`) |
| `CT` | 1 | symmetry | `C` one cell thick, 1e-3 h thick: a plane (`Cut.OneDimensional`) |

Provenance: ATLAS `50dcb4d` (its BCB is byte-identical to that of `a7f2124`), built with gfortran 12.3.0, `RELEASE`
(`-O3 -march=native -funroll-loops -finline-functions`, OpenMP, no TecIO) on an Intel Xeon W-1370P; `bin/BCB` md5
`3ceadd1aa3f9c23a2bc9f280424fef4d`. The decks were run on an Intel Xeon W-2265 with one thread: `python3 make_deck.py
atlas <deck> <r> <faces> <dir>`, then `ATLAS.sh BCB` in `<dir>`. The same runs of the ifx build of ATLAS (`eb82a89`, ifx
2023.1) write the same integers (classes, groups, records, indices) and reals within 2e-14 in `bc.txt` and 3e-8 in
`cut.txt` (the centroids of cells open by 1e-9); every gate gives the same verdict on both, the figures of the one-step
and time-accurate gates within 5e-14, those of `Cut.Order` the same to the five digits printed.

The periodic decks of `Aeq0` and `A0e1e-6` were written later by the same `bin/BCB` (md5 above) on the same W-2265
with one thread; at levels 1 and 2 their `cut.txt` are byte-identical to those of the other faces. ATLAS `2f361ad`
builds BCB from the same files as `50dcb4d`: `src/BCB`, `src/common` and the CMake files outside `test/` are the
same, the submodules FiNeR, PiNeR and CEA at the same commits, ORION required by the same range (between the two
only GPB's Python, the GUI, the docs and the tests change).

`C` and `CT` were written by another build: the BCB of ATLAS `d471644` (ifx 2023.1, `-xHost`, `bin/BCB` md5
`36fc845ab2ba9509b2385abfbf43cb45`) on an Intel Xeon of pcprop3 with one thread, from the mesh and the faces of
`make_deck.py atlas C 1 symmetry` and `make_deck.py atlas CT 1 symmetry`. The faces across the thickness of `CT` as
300 are not a deck of their own either: `make_deck.py kfaces` writes 300 for the 0 that BCB writes there. Its extrapolated lateral faces are not a deck of their own: `make_deck.py
extrapolation` writes 400 for 300 on them, as BCB writes the files of one deck for the two kinds (`A20-r1`: its
`bc-symmetry.txt` and `bc-extrapolation.txt` differ in those codes alone).
