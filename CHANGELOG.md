# Changelog

All notable changes to MOSE are documented in this file.

The format is based on [Keep a Changelog](https://keepachangelog.com/en/1.1.0/).

## [Unreleased]

### Added

- Cut-overlap meshes (boundary codes `105`, `106`, written by ATLAS with the cut file `INPUT/<prefix>cut.txt`): a
  conservative overlap of two blocks, inviscid or viscous, on one grid level and one MPI process, MUSCL, without soot;
  no connection, 3-D sector, coupler, inflow, outflow or injecting face on the cut region.
  The reader of the cut file with
  its checks (closure of the cut cells and of the owner's faces, groups, indices, the faces of the retired cells, the
  weights of the fills; an open fraction of 0.5 within 1e-9 is not below the merging threshold; group ids as numbered
  over the whole mesh); the positions and limited least-squares gradients of the
  cells next to the cut; one flux per piece and per open face; groups advanced as one cell; retired cells and the ghost
  cells of `105`/`106` faces filled from the other block; the time step of groups and cut cells (its viscous part from
  the width of the open cell). The fills take means of the primitive variables, not of the conserved ones: a uniform
  pressure and velocity are preserved for any gas, where the mean of the conserved variables put the spread of the
  kinetic energy over the donors into the pressure. Tests
  `Cut.CellCentroid`, `Cut.KnownAnswer`, `Cut.FileChecks`, `Cut.FillOrder`, `InputChecks.CutOverlap`,
  `MPICutOverlapRanks`, `Restart` (three pairs, bit for bit), and on decks written by ATLAS
  (`test/checks/cut-overlap/decks`) `Cut.FreeStream`,
  `Cut.LinearContact`, `Cut.Conservation`, `Cut.SmallCells`, `Cut.ViscousStep`, `Cut.Steady`, `Cut.Order` and the
  cut-overlap legs of `OpenMPEquiv`. The solution files end with `cut_class`, the class of each cell, and the wall file
  holds zeros on the walls of the retired cells (test `OutputFiles.CutClass`); a coupling takes `blk(b)%cut_class`,
  `domain%cut%active`, `Cut_Holder` and `Cut_Group_Volume` (`MOSE_Lib_Cut`, test `Cut.Publics`). See
  [Cut-overlap](docs/user-guide/boundaries/connections.md#cut-overlap-105-106).
- `cut-overlap-fill` (`linear`, default, or `convex`): the ghost cells of the `105` faces of a cut-overlap mesh take
  each donor's state at the ghost cell (its limited least-squares gradient), exact for a linear field, within the bounds
  of the donors' stencils; `convex` keeps the mean of the donors' values. A linear contact is then exact in the cut and
  grouped cells and in the owner's first layers too, away from the cut block's outer faces (`Cut.LinearContact`), and so
  are the viscous, temperature and Spalart-Allmaras closures (`Cut.FreeStream`). Contacts and shocks crossing the cut:
  no overshoot where the convex fill has none, at shocks at most 1.15 times the convex fill's (measured 1.105)
  (`Cut.Discontinuities`).
- Cut-overlap pieces: the owner's state at each piece keeps the partial densities, the pressure and the turbulence
  variables of a one- or two-equation model at least half the cell's value (each by a factor of its own on its limited
  slope, the velocity untouched; the partial densities and those turbulence variables also within twice it); the limited
  slopes alone reconstructed a negative pressure there when a jump of pressure ratio 100 met the cut, and the run
  stopped, and a negative `nu~` at the steep foot of a front of it; a steep trace species scales its own slope only
  (`Cut.Positivity`). A variable that falls by less than half the cell's value toward every piece is not touched; a
  species born from zero (the radicals of a finite-rate mechanism) can be.
- Cut-overlap viscous fluxes second order: the viscous flux of the band faces and of the pieces (with the diffusion of
  species, turbulence variables and soot) takes each side's gradient at the centroid of the face or piece from a
  quadratic least-squares fit of the viscous variables of its cell (one index ring, two where one does not span a
  quadratic and always for the owner's cells, with the face ghosts of the least-squares gradients: a mesh one cell thick
  takes its third direction, a wedge its hoop strain, from them), in place of the mean of two linear gradients and the
  metric gradient of a regular cell beside the cut. The error of those fluxes in the cut layer fell at orders 0.82 to
  1.41 on the decks `A20`, `Aeq0` and `A0e1e-6`, now 1.91 to 2.02 (`Cut.ViscousTruncation`); the velocity of the
  manufactured solution converges at second order through all three pairs (on `A20` every variable in every region at
  orders 1.81 to 2.87, `Cut.MMSViscous`; the pairs' velocity error in the cut layer at most 1.59 times the cut block's
  alone, `Cut.MMSViscousPair`). The density and the pressure converge more slowly where the cut fractions are small
  (orders 0.47 and 0.53 in the groups of `Aeq0`, 1.46 to 1.79 in the cut cells and groups of `A0e1e-6`): the convective
  cut fluxes' error (made exact by defect correction they leave 0.35 to 0.7 of it), which the first-order viscous error
  partly offset (the density error of the cut cells of `A0e1e-6` 1.72 times that with linear gradients). Set-up writes
  the fits per ring and warns where two rings do not span a quadratic in the directions of the block: that cell's
  viscous fluxes take its linear least-squares gradient, first order, as in a cut layer between a wall and the owner
  whose cells across the layer are retired (4 of the 156 cut cells of the deck `W`), and next to the axis of a wedge.
  The sources of Spalart-Allmaras and the symmetry planes keep the linear gradients. Not measured: an owner coarser than
  the cut block. Cost per iteration on `A20`: 10 % to 20 %. Tests `Cut.ViscousTruncation`, `Cut.MMSViscous`,
  `Cut.MMSViscousPair` (the pairs against the cut block alone), the viscous closure of the plane and of the wedge one
  cell thick in `Cut.FreeStream` (on the wedge a radial velocity, a hoop stress that varies along the axis, Poiseuille's
  profile and an axial velocity linear in the radius), the species of a viscous gas of two in `Cut.Conservation`.
- Cut-overlap least-squares stencils next to the outer faces of the cut block: a neighbour across an edge or a corner
  of symmetry faces (`300`) and faces of a direction of one cell (`0`) is in the stencil as the mirror image of the
  cell of the block (filled at every stage, its velocity reflected through each symmetry plane; the viscous variables
  there too), so that next to two symmetry planes the stencil is symmetric. A cell of the band or a donor of the linear
  fill whose stencil still leaves out a neighbour (behind an extrapolated face, a wall, an inflow or outflow, a `105`
  or `106` face, across an edge or a corner of them) takes its gradient from a weighted quadratic fit over the same
  points (the second-order terms its points support; on a plane one cell thick each axis scaled by its own extent):
  its gradient at the cell only, limited as before, the reconstruction linear; a cell whose points do not support the
  fit keeps the linear gradient (counted, a warning). The linear least squares took a slope across those faces from
  the curvature of the field along them: a flow along x on a channel whose band lies on its outer faces made a
  transverse velocity of 6e-4 (symmetry planes) and 1.3e-2 (extrapolated faces) of the axial one, now 2.2e-13 or less,
  also on a plane one cell thick (`Cut.OneDimensional`, decks `C`, `CT`). Each face and piece still carries one flux:
  `Cut.Conservation` unchanged (also with every band cell fitted). Set-up lines with the edge ghosts and the classes of
  the stencils. Cost per iteration within the run-to-run spread (1 %) on `A20` at level 4, on `B` and on a channel of
  245760 cells. The quadratic row of the fits has its terms written out (ifx 2023.1 at -O3 miscompiled its loop where
  the new fit inlines it).

### Changed

- Boundary codes `105` and `106` (cut-overlap) in `bc.txt` are read with the grammar of `102`, instead of stopping on a
  count error. A mesh with them stops at set-up when its cut file is missing or wrong, in a rotating frame, with two
  grid levels, two MPI processes, `102` records beside them, a connection record on a retired cell or on a face that
  the cut file lists, or a turbulence model other than `SA`; tests `InputChecks.CutOverlap`, `Cut.Connections`. It
  runs with viscous terms: the viscous flux (with the diffusion of species, turbulence variables and soot) crosses the
  open faces next to the cut and the pieces. On the walls `301` and `302` of a cut cell or of a group the stress and the
  heat flux take the distance from the wall of the point where its state stands, and so does the wall distance of
  Spalart-Allmaras; on a symmetry plane `300` the viscous flux takes the same distance across the plane and the cell's
  least-squares gradient along it, and every cell next to them that gradient along the plane.

## [1.1.0] - 2026-12-11

### Added

- hydra-MF's coupled FAS cycle (`[HYDRA-Multigrid] cycle`, flag `HYDRA_FAS`) smooths MOSE's levels together with
  FUSS's: the parts of the cycle (`FAS_Cycle_Begin`, `FAS_Smooth`, `FAS_Restrict`, `FAS_Forcing`, `FAS_Correct`,
  `FAS_Cycle_End`) are public and `FAS_Level` is made of them, its results unchanged. Under it MOSE keeps
  `damp-restriction`, `damp-prolongation`, `cycle-turbulence` and `cycle-turbulence-start` in `[MOSE-Multigrid]`. See
  [Multigrid](docs/user-guide/advanced/multigrid.md#under-the-hydra-coupling).

## [1.0.0] - 2026-12-10

The first stable release: from now on, a change that requires editing an input or a build raises the major version.

### Added

- Core-cycle counter: with `timer-diter`, a `MOSE Cycles` line gives the cycles per iteration over every thread and rank,
  and the parallel efficiency. See [Log messages](docs/user-guide/log-messages.md).

### Changed

- Halo exchanges are packed and unpacked by the whole OpenMP team; results bit-identical, hybrid runs faster.
- Tests: ExactPack is no longer needed (exact solutions in `test/common/python`); the scripts run on macOS. Duplicate
  tests and the reproduction runs of several hours are no longer registered with CTest.

### Fixed

- Exact Riemann solver: the energy flux takes the whole face velocity, not the normal one alone. Tests
  `ExactRiemannFlux`, `RiemannFlux`.
- Low-Mach Roe solver (`LMRoe`): |u|² of the Roe state was read undefined (results depended on the build). Test
  `RiemannFlux`.
- Inlets `401`-`404`, `407`, `408` with the direction `normal`: on faces without an x component of the normal the gas
  entered with a tangential velocity; one angle `normal` now takes the azimuth or elevation of the normal, as `405` does.
- Rotating frame, inlets `401`, `402`, `407`: the flow elevation angle was read as the angle of w = u tan β.
- Extrapolated ghost cells (`502` and the default rule) in a direction of fewer than three cells: zero gradient, so that
  they no longer read the ghost cells of the opposite face.
- Boundary fluxes: no out-of-bounds index under the bounds checks of ifx 2023.1.
- Docs: the Gresho vortex re-recorded with the fixed `LMRoe`; with multigrid, `level<n>-iter` replaces `iter-threshold`.

## [0.2.0] to [0.3.2] - 2026-11-22 to 2026-12-09

Versions 0.2.0, 0.2.1, 0.3.0, 0.3.1 and 0.3.2 were tagged without sections of their own: their changes since 0.1.0 are
listed together here.

### Added

- `Shared_Step_Begin`, `_Stage`, `_End` (`MOSE_Mod_Explicit`): a coupler takes a time-accurate step stage by stage,
  between another solver's stages.
- Inflow records `401`-`404` (a grain `502` of mode 2 among them) and `408`: `bc % u_face`, the gas velocity of the face
  state their flux takes, set at every flux evaluation (both the single-rate and the multirate dispatch), 0 while the
  face is closed (a slip wall), for the couplers: hydra-MI2 hands it to IGLOO as the reference velocity of a particle
  inlet; test `BoundaryConditions.InletFaceVelocity`.
- Wall output: `qdiff`, the diffusive heat flux into the gas, in the group `thermal` of multi-species runs; keyword
  `species` of `wall-variables`: wall mass fractions `Yw(k)`, species surface fluxes `omega(k)` and the wall gas enthalpy
  `hw` of the walls `504`–`506`. See [Wall variables](docs/user-guide/configure/output.md#wall-variables).
- Manifold boundary `501`: outlet and inlet faces of a group joined by a lumped plenum, on any ranks; tests
  `BoundaryConditions.Manifold`, `MPIManifold`. See [Boundary Conditions](docs/user-guide/reference/boundary-conditions.md#manifold).
- SSG/LRR-ω Reynolds-stress model (`turbulence = SSGLRR`, `-SD`, `-w2019`, `-w2019-SD`); tests `RSMDecay`, `FlatPlateTMR`.
- Multirate (local time stepping) integrator for time-accurate runs, `[MOSE-Multirate]`; tests in `test/multirate`.
- NASA TMR turbulent flat plate as a verification case (SA, SST, Wilcox 2006, SSG/LRR on three grids).
- SRM grain `502` mode 2: the grain as a mass-flux inlet.
- `diffusive-metric` (`stencil`, default, or `mean`): face metric of the viscous fluxes.
- `irs-variables` (`flow` or `all`): which residuals IRS smooths.
- `prolongated-diter`: spacing of the prolongated outputs of coarse levels.
- `decomposition-map`: MPI rank of each block, from the ATLAS MDB map.
- `ini-error` (`warn` or `stop`): what an error in a re-read `input.ini` does.
- Exact restarts: solutions store the run counters; a split run matches the run in one go bit for bit.
- Coarse multigrid levels write their own wall files (`wall-level<n>`).
- Warnings for keys of `input.ini` that are not read; reports of inflow through `400` faces.
- Probes can record `mi_tilde`.
- Test tiers `needs-mpi` (with a CI job) and `verification`; `MOSE_mms` wall fields; `ViscousOpenPatch`.
- Preconditioning tests: `PrecTransform` (unit), `Preconditioning` (low-Mach cylinder), `InputChecks`/`PrecScope`.
- A [Versioning](docs/development/versioning.md) page: the releases MOSE requires of its libraries, and how a build gets them.
- Boundary condition `506`, the pyrolysing ablator: the surface reactions of `505` plus the pyrolysis gas blown at `phi` times the char mass flux, steady conduction.
  - Line `pyro_id, reac_id, phi, h_v0, q_rad, eps_wall`; composition from `INPUT/<prefix>pyrolysis.dat` (ATLAS GPB), read by FLINT 2.1.
  - With `phi = 0` and `h_v0 = 0` it is `505` bit for bit; a `506` line of an older ATLAS must be regenerated.
- Tests of the reacting walls: `AblatingWall` runs `505` and `506` on the gas `test/common/CHO-N2-viscous`; unit checks `GSIBradley`, `GSIAblator`.
- `sst-dilatation-dissipation` (`none`, `wilcox`, `zeman`): compressibility correction of the SST dissipation.
- FAS multigrid cycle for steady runs without chemistry, `cycle = v` or `w` of `[MOSE-Multigrid]`; tests `TimeIntegration.Multigrid*`, `FlatPlateLaminar.FAS`.

### Changed

- A block one cell thick across a connection: the second ghost cell repeats its cell, so the face is first order on that
  side, and no longer depends on the order of the records, the threads or the ranks. The warning says so.
- The screen line names the grid level only when the run solves a coarser level of the grid sequence.
- The soot models (`soot-generation = LL91`, `LIN`) are flagged as under development: a run that selects one prints a
  warning, and the docs say they are not validated. Passive scalars have no input key yet.
- Tests in three tiers by time: `light` (under 5 s), `medium` (5 s to 100 s), `heavy` (100 s and more), in place of `fast`, `validation`, `verification`; pull requests run `light` and `medium` in parallel, `heavy` runs locally.
- One test per check or part of a check (`TimeIntegration.TimeControl`, `Multirate.Order`, `FlatPlateTMR.SST`); `test/fast` is now `test/checks`; the list of tests in `test/TESTING-PLAN.md` is generated from the registrations.
- `MOSE_mms`, the driver of the manufactured-solution tests, is `test/unit/mms.f90` and is built in `build/test` with the other test programs, no longer in `bin/` (the scripts take `build/test/MOSE_mms` or `MOSE_MMS_BIN`).
- Docs built with Zensical; new home page; Overview merged into Getting Started.
- Theory Guide presents the methods only; input keys, files and messages moved to the User Guide (Models and methods).
- **Breaking:** the `p0_file` of inlet `402` is read in Pa, not bar.
- **Breaking:** the grain `502` line is `mdot_ref, n, p_ref, T_af, mode, massf(1:ns)`; `T_af` is the total temperature.
- **Breaking:** `res-threshold` is relative to the first-iteration residual; it ends steady runs only.
- **Breaking:** the mass flux of inlets `403`, `404`, `420` and the velocity of `408` are positive into the domain.
- **Breaking:** the wall output gives traction, heat and mass flux into the gas on every face (signs change on some faces).
- Local time step: sums the limits over directions, convection and diffusion (smaller steps, stable at the guide's values).
- Time-accurate RANS: explicit turbulence sources, with their stiffness in the time step; point-implicit only in steady runs.
- Viscous fluxes default to the `stencil` face metric, exact for linear fields on any mesh.
- `k-energy-coupling`: walls take k = 0 and open faces carry −2/3 ρk of the boundary cell.
- Choked nozzle `420`: design exit state below the normal-shock pressure; stricter checks of its record.
- `rel_fac` no longer acts on `401`, `402` and `407`.
- Re-reads of `input.ini`: rules checked, fixed keys refused, all ranks take rank 0's text.
- Invalid values in `input.ini` stop the run at set-up.
- Set-up errors stop every rank before the initial condition is read.
- Unsupported records (`409`, `501`) and inconsistent block connections stop the run at set-up.
- Residual and torque sums are independent of threads and ranks.
- Outputs:
  - `vtk raw` fields are raw binary.
  - `.vtm` files list their blocks correctly.
  - Steady outputs carry −iteration as their time.
  - Text formats write 17 digits.
- ORION, OSLO and FLINT come by release range (`cmake/SemVerDeps.cmake`), fetched at configure: ORION 2.1, OSLO 1.1, FLINT 2.1 (the pyrolysis-gas tables of BC 506) or a later release of the same major. OSLO 1.1 has no `dodesol`; ifx with OpenMP refuses FATODE's Rosenbrock solvers (`ros2`, `ros3`, `ros4`, `rodas3`, `rodas4`; use `H-rodas`).
- FiNeR v2.3.0 is the submodule `lib/FiNeR` (run `git submodule sync && git submodule update --init`); the configure
  fetches its libraries, and stops when FiNeR is not the pinned commit.
- A local ORION, OSLO or FLINT clone outside MOSE's ranges stops the configure (`-DMOSE_PIN_CHECK=WARNING` allows it).
- CI:
  - Runs on Ubuntu 24.04 and on merge groups.
  - Checks out only the submodules it needs.
  - The fast tier holds only tests of about 10 s or less.
- ifx 2024.1 at `-O2` or above without IPO is refused at configure.

### Removed

- The old turbulent flat plate (`test/2D/viscous/flat-plate-turbulent`), replaced by the TMR case.
- `diffusive-metric = inverse-mean`.
- `turbulence = SAcomp` (unit-dependent).
- IRS in time-accurate runs.
- The submodules `lib/ORION` and `lib/FLINT`, and the CMake variables `ORION_PATH`, `FLINT_PATH` and `OSLO_PATH` (use `FETCHCONTENT_SOURCE_DIR_<NAME>`).
- The submodules of `lib/third_party` and the CMake variables `FINER_PATH` and `FINER_DEPS_PATH` (use `FETCHCONTENT_SOURCE_DIR_FINER`).

### Fixed

- Mixture-averaged diffusion (`schmidt = 0`): the energy flux takes the corrected species fluxes, as the species equations
  do; it depended on the reference state of the enthalpies. Tests `DiffusiveFlux`, `MulticomponentDiffusion`.
- The 1-D diffusion cases (`1D/diff1`, `diff2`) are tests against a converged low-Mach solution, in place of a comparison
  with Cantera that held the pressure of the closed box fixed; new test `UnityLewisDiffusion`.
- Soot (under development): the thermophoretic flux of the model without the species `C(gr)` read out of bounds and now
  acts on its own variables; it takes the molecular viscosity only. A run whose species lack `C2H2` or `O2` stops at the start.
- `prec`: the update no longer clamps Ur at 1e-3 a; runs with Ur below it (small `eps-min`) diverged.
- Finite-rate chemistry: a step that the integrator reports as a success but that returns a non-physical state stops the run.
- Turbulence models:
  - SA conservative term −(1/σ)(ν + ν̃)∇ρ·∇ν̃.
  - Point-implicit form in steady runs (the steady state no longer depends on Δt), also with `k-energy-coupling`.
  - Sign of W₂₃ in 3-D, the frame rotation in SA-RC/SST-RC, RC at rest, and the full Ŝ of Wilcox 2006.
  - Wilcox 2006 wall ω and QCR2000 argument order.
  - Wall ghost values in the sources; SA-RC gradients across blocks.
  - `prec` with SST/Wilcox.
- Thin layers between mirror planes (1-D tubes, planar cases with symmetry on all k faces): round-off in the normal velocity
  no longer stops the run; that velocity is not integrated, with a warning.
- `diffusive-metric = stencil`: exact wall-face gradients on skewed walls, correct cell gradients in the turbulence sources
  near boundaries, and meshes with zero-area faces (axis, polar line) no longer stop at set-up.
- Wall distance is exact (bilinear faces, periodic images, SRM grain); mesh type taken from all nodes; exact cell volumes.
- MUSCL keeps face values between neighbours on stretched cells (Berger–Aftosmis–Murman bound).
- Axisymmetric wedge and 3-D sectors (`200`):
  - Viscous stress on the k faces, and wedge stiffness in the time step.
  - Ghost-cell orientation; consistency checks of the records.
- Boundary conditions:
  - Inflow at total conditions: decided by the reservoir, choked when supersonic.
  - `407`/`405` with `normal`; `420` supersonic root.
  - `301` heat-flux sign on odd faces; `502` gas constant and turbulence ghosts.
  - Faces between blocks computed once (conservative).
  - Fluxes independent of the order of `bc.txt`.
  - Surface reactions `505`: the O2 rate is the Nagle–Strickland-Constable form, 1 + k6 p in the denominator (was up to 4.7 times too high).
  - Surface reactions `505`: a gas without one of their eight species stops at set-up; no division by zero without O2.
- Ghost cells: wall and `400` fills bounded, linear node extrapolation, `410` values placed correctly, coupled walls `103`/`104`.
- Rotating frame:
  - Stationary faces no longer hang; stationary-wall velocity in the outputs; wall-velocity derivatives and work.
  - Re-read `omega`/`axis`/`origin` taken by every term.
- Time-dependent boundary data evaluated at each Runge–Kutta stage (was first order); tables before their first time.
- Chemistry:
  - Integrator failures stop the run with a message.
  - Missing mechanism or element files stop at set-up.
  - Equilibrium chemistry honours `exclude-blocks` and MPI.
  - Fixed the `exclude-blocks` crash.
- MPI:
  - Stale neighbours at block edges; outputs computed on the owning rank.
  - Tags within 32767; FUNNELED calls from the primary thread.
  - Intel MPI with gfortran.
  - Aborts flush the log; errors found by every rank stop every rank together.
- Restarts:
  - From vtk; probe and `torque.dat` appends; duplicate rows dropped; files flushed.
  - Last outputs written at the end; time handling of steady and timeless solutions.
- Input validation stops at set-up with a located message:
  - Non-finite values (initial condition, `bc.txt`, `410` files, restart counters, rotating frame).
  - Malformed `bc.txt` lines, `402` tables and `410` files.
  - Unknown probe variables; bad `exclude-blocks` words.
  - Degenerate and folded cells.
- Exact Riemann solver wave choice; `shock-detector` values; MUSCL without a limiter; IRS switch logic.
- Outputs:
  - Diagnostic variables named and counted correctly.
  - Well-formed VTK XML; vtk wall block sizes.
  - Wall output independent of `bc.txt` order and leaving the residual intact.
  - Probes by position take the nearest cell; time-based probe rows.
- Data races: `410` edges, chimera edges, symmetry ghost metrics, thread-count print.
- Chimera:
  - Donor-side tangential gradient.
  - Receiver wall distance.
  - Extrapolated ghost row.
  - Inverse-mean metric at block faces.
- Divergence check catches NaN and infinity with `-ffast-math`.
- ifx IPO tools found on oneAPI 2023/2024.
- Test scripts: rocket nozzle vs CEA, finite-rate nozzle, ramp channel, 3-D MMS figure, Shu–Osher GCI, non-OpenMP builds.
- Registry rules checked in full; unreadable `input.ini` reported.
- Docs corrected:
  - The preconditioned update, the Ur modes and the choice of `eps-min` documented.
  - Boundary types `420`, `502`, `506`; multigrid `bc<n>.txt` names.
  - SST production and SA variants; CMake defaults.
  - Loss of order on wedges and zigzag grids.
