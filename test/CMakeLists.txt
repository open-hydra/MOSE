# ---------------------------------------------------------------------------
#  CTest definitions of MOSE: one ctest per case, check or part of a check.
#  Tiers, kinds of check and the list of tests: test/TESTING-PLAN.md.
#
#  Every test is registered with mose_test() below: a name, a one-line DESC, the
#  KIND of check and the area LABELS. Its tier is not written here: it comes from
#  test/tiers.txt (one line per test), because the tier follows from the measured
#  time of the test, not from what it checks:
#
#    light    under 5 s     pre-push hook (ctest -L light) and every PR
#    medium   5 s to 100 s  every PR
#    heavy    100 s and up  local, on request (ctest -L heavy)
#
#  Labels of a test: its tier; its kind (exact order identity invariant robustness
#  contract unit reference); its area (physics numerics implementation unit); the
#  dimensions it runs (1D 2D 3D); multirate; and, where it needs a build option,
#  needs-mpi. PR CI: ctest -L "light|medium" -LE needs-mpi, and in a second job
#  built with USE_MPI=ON, ctest -L needs-mpi -LE heavy.
#
#  At configure the registration writes <build>/test/inventory.tsv, from which
#  test/tools/inventory.py renders the tables of the plan.
# ---------------------------------------------------------------------------

# Common environment for all solver tests
set(_MOSE_TEST_ENV
    "OMP_NUM_THREADS=1"
    "KMP_STACKSIZE=100M"
)
# The restart tests also write and read the Tecplot binary format (.szplt), which ORION writes with TecIO
if(USE_TECIO)
    list(APPEND _MOSE_TEST_ENV "MOSE_TECIO=1")
endif()

# The driver of the manufactured-solution tests, test/unit/mms.f90: the solver with an external callback that
# injects the analytic source term. It is built here, in <build>/test with the checks of test/unit, and not in bin/;
# the tests that run it find it through MOSE_MMS_BIN (the scripts by hand: build/test/MOSE_mms, or MOSE_MMS_BIN).
add_fortran_executable(MOSE_mms unit/mms.f90)
list(APPEND _MOSE_TEST_ENV "MOSE_MMS_BIN=$<TARGET_FILE:MOSE_mms>")
# The driver of BoundaryConditions.InletFaceVelocity, test/unit/inlet_face_velocity.f90: the set-up of the case and one
# evaluation of its residual, then bc%u_face of its inflow records; found through MOSE_FACEVEL_BIN.
add_fortran_executable(inlet_face_velocity_check unit/inlet_face_velocity.f90)
list(APPEND _MOSE_TEST_ENV "MOSE_FACEVEL_BIN=$<TARGET_FILE:inlet_face_velocity_check>")
# The idempotence check of the ghost fill of a cut-overlap mesh, test/unit/cut_fill_check.f90: the set-up of the solver
# on a case folder, then two fills (Cut.FillOrder finds it through MOSE_CUT_FILL_BIN)
add_fortran_executable(cut_fill_check unit/cut_fill_check.f90)
# The owner's states at the pieces of a cut-overlap mesh, test/unit/cut_owner_check.f90: the set-up of the solver on a
# case folder, then the state of every piece as its flux takes it (Cut.Positivity finds it through MOSE_CUT_OWNER_BIN)
add_fortran_executable(cut_owner_check unit/cut_owner_check.f90)

# ---------------------------------------------------------------------------
#  Tiers: test/tiers.txt, "<Name> <light|medium|heavy> <seconds>" per line; the seconds are the time on the CI runner
#  (tools/ctest_tiers.py keeps them). A change of the file reconfigures.
# ---------------------------------------------------------------------------
set_property(DIRECTORY APPEND PROPERTY CMAKE_CONFIGURE_DEPENDS "${CMAKE_CURRENT_SOURCE_DIR}/tiers.txt")
file(STRINGS "${CMAKE_CURRENT_SOURCE_DIR}/tiers.txt" _tier_lines)
set(_tier_names "")
foreach(_line IN LISTS _tier_lines)
    if(_line MATCHES "^[ \t]*(#|$)")
        continue()
    endif()
    if(NOT _line MATCHES "^([^ \t]+)[ \t]+(light|medium|heavy)[ \t]+([0-9.]+|-)[ \t]*$")
        message(FATAL_ERROR "test/tiers.txt: cannot read the line '${_line}'")
    endif()
    set(MOSE_TIER_${CMAKE_MATCH_1} ${CMAKE_MATCH_2})
    set(MOSE_SECONDS_${CMAKE_MATCH_1} ${CMAKE_MATCH_3})
    list(APPEND _tier_names ${CMAKE_MATCH_1})
endforeach()

# ---------------------------------------------------------------------------
#  mose_test(<Name>
#      DESC "<what it checks, one line, no semicolon>"
#      KIND <exact|order|identity|invariant|robustness|contract|unit|reference>
#      LABELS <area and dimension labels>
#      [DIR <folder of test/>] [RUN "<shell command>"]   a script run in DIR (default ./run.sh)
#      [COMMAND <program> <arguments>]                   a program of the build instead (unit checks)
#      [TIMEOUT <s>] [LOCK <name>] [PROCESSORS <n>] [ENV <VAR=value>...]
#      [REQUIRES <MPI|LINUX>...])                         built only with USE_MPI, only on Linux
#  A test that is not built is still listed in the inventory. Two tests that share a folder have the same LOCK.
# ---------------------------------------------------------------------------
function(mose_test NAME)
    cmake_parse_arguments(T "" "DIR;RUN;KIND;DESC;TIMEOUT;LOCK;PROCESSORS" "LABELS;COMMAND;ENV;REQUIRES" ${ARGN})
    if(NOT T_DESC OR NOT T_KIND OR NOT T_LABELS)
        message(FATAL_ERROR "mose_test(${NAME}): DESC, KIND and LABELS are required")
    endif()
    if(NOT T_KIND MATCHES "^(exact|order|identity|invariant|robustness|contract|unit|reference)$")
        message(FATAL_ERROR "mose_test(${NAME}): unknown KIND '${T_KIND}'")
    endif()
    if(NOT DEFINED MOSE_TIER_${NAME})
        message(FATAL_ERROR "mose_test(${NAME}): no line for it in test/tiers.txt")
    endif()
    set(_tier ${MOSE_TIER_${NAME}})
    if(NOT T_TIMEOUT)
        if(_tier STREQUAL "light")
            set(T_TIMEOUT 60)
        elseif(_tier STREQUAL "medium")
            set(T_TIMEOUT 600)
        else()
            set(T_TIMEOUT 3600)
        endif()
    endif()
    set(_labels ${_tier} ${T_KIND} ${T_LABELS})
    set(_env ${_MOSE_TEST_ENV} ${T_ENV})
    set(_build TRUE)
    foreach(_r IN LISTS T_REQUIRES)
        if(_r STREQUAL "MPI")
            list(APPEND _labels needs-mpi)
            list(APPEND _env "MOSE_MPIEXEC=${MPIEXEC_EXECUTABLE}" "MOSE_MPIEXEC_NUMPROC_FLAG=${MPIEXEC_NUMPROC_FLAG}")
            if(NOT T_PROCESSORS)
                set(T_PROCESSORS 4)
            endif()
            if(NOT USE_MPI)
                set(_build FALSE)
            endif()
        elseif(_r STREQUAL "LINUX")
            if(NOT CMAKE_SYSTEM_NAME STREQUAL "Linux")
                set(_build FALSE)
            endif()
        else()
            message(FATAL_ERROR "mose_test(${NAME}): unknown REQUIRES '${_r}'")
        endif()
    endforeach()
    list(REMOVE_DUPLICATES _labels)

    set_property(GLOBAL APPEND PROPERTY MOSE_TEST_NAMES ${NAME})
    set_property(GLOBAL PROPERTY MOSE_TEST_${NAME}_KIND "${T_KIND}")
    set_property(GLOBAL PROPERTY MOSE_TEST_${NAME}_DESC "${T_DESC}")
    set_property(GLOBAL PROPERTY MOSE_TEST_${NAME}_LABELS "${_labels}")
    set_property(GLOBAL PROPERTY MOSE_TEST_${NAME}_BUILT "${_build}")
    if(NOT _build)
        return()
    endif()

    if(T_COMMAND)
        add_test(NAME ${NAME} COMMAND ${T_COMMAND})
    else()
        if(NOT T_RUN)
            set(T_RUN "./run.sh")
        endif()
        add_test(NAME ${NAME} COMMAND bash -c "${T_RUN}" WORKING_DIRECTORY "${CMAKE_SOURCE_DIR}/test/${T_DIR}")
    endif()
    set_tests_properties(${NAME} PROPERTIES LABELS "${_labels}" TIMEOUT ${T_TIMEOUT} ENVIRONMENT "${_env}")
    if(T_LOCK)
        set_tests_properties(${NAME} PROPERTIES RESOURCE_LOCK ${T_LOCK})
    endif()
    if(T_PROCESSORS)
        set_tests_properties(${NAME} PROPERTIES PROCESSORS ${T_PROCESSORS})
    endif()
endfunction()

# ---------------------------------------------------------------------------
#  Reference cases: 1-D, 2-D and 3-D problems of test/1D, test/2D, test/3D (each folder: MOSE.sh and a verifier)
# ---------------------------------------------------------------------------
mose_test(Sod79
    DIR 1D/Sod79  RUN "./MOSE.sh solve && python3 -B check.py"
    KIND exact  LABELS numerics 1D
    DESC "Sod tube against the exact solution")
mose_test(Einfeldt91
    DIR 1D/Ein91  RUN "./MOSE.sh test && python3 -B verify.py"
    KIND exact  LABELS numerics 1D
    DESC "Einfeldt 1-2-0 tube against the exact solution")
mose_test(Noh87
    DIR 1D/Noh87  RUN "./MOSE.sh test && python3 -B verify.py"
    KIND exact  LABELS numerics 1D
    DESC "Noh implosion against the exact solution")
mose_test(Toro99
    DIR 1D/Tor99  RUN "./MOSE.sh test && python3 -B verify.py"
    KIND exact  LABELS numerics 1D
    DESC "Toro tubes against the exact solution")
mose_test(ShuOsherConvergence
    DIR 1D/Shu-Osher  RUN "./MOSE.sh test && python3 -B convergence.py"
    KIND order  LABELS numerics 1D
    DESC "Shu-Osher on N=200, 400, 800: monotone convergence")
mose_test(UnityLewisDiffusion
    DIR 1D/diff1  RUN "./run.sh"
    KIND order  LABELS physics 1D
    DESC "diffusion with Sc = Pr = 1 in a closed box, N=50, 100, 200 against a spectral low-Mach solution: order 2, pressure of the closed box")
mose_test(MulticomponentDiffusion
    DIR 1D/diff2  RUN "./run.sh"
    KIND order  LABELS physics 1D
    DESC "mixture-averaged diffusion in a closed box, N=50, 100, 200 against a spectral low-Mach solution: order 2, pressure of the closed box")
mose_test(PrandtlMeyer
    DIR 2D/euler/prandtl-meyer  RUN "./MOSE.sh solve && python3 -B check.py"
    KIND exact  LABELS numerics 2D
    DESC "Prandtl-Meyer expansion against the analytic solution")
mose_test(IsentropicVortex
    DIR 2D/euler/isentropic-vortex  RUN "./MOSE.sh test && python3 -B verify.py"
    KIND order  LABELS numerics 2D
    DESC "isentropic vortex on 32, 64, 128 cells: order of accuracy")
mose_test(MMSViscous
    DIR 2D/viscous/mms  RUN "./MOSE.sh testfast && python3 -B verify.py"
    KIND order  LABELS numerics 2D
    DESC "viscous operator, manufactured solution: order of accuracy")
mose_test(MMSViscousSkewed
    DIR 2D/viscous/mms/skewed  RUN "./MOSE.sh testfast && python3 -B verify.py"
    KIND order  LABELS numerics 2D 3D
    DESC "manufactured solutions on skewed two-block grids: order of accuracy")
mose_test(MMSViscous3D
    DIR 3D/viscous/mms  RUN "./MOSE.sh testfast && python3 -B verify.py"
    KIND order  LABELS numerics 3D
    DESC "3-D viscous manufactured solutions on two-block grids: order of accuracy")
mose_test(PlanarNozzleGrids
    DIR 2D/viscous/planar-nozzle  RUN "./MOSE.sh testfast && python3 -B verify.py"
    KIND invariant  LABELS numerics 2D
    DESC "planar nozzle on O and H grids stays mirror-symmetric")

# ---------------------------------------------------------------------------
#  TMR turbulent flat plate: one test per model (restart from the converged 35x25 solution), the criteria of the V&V page, and the full form
# ---------------------------------------------------------------------------
mose_test(FlatPlateTMR.SA
    DIR 2D/viscous/flat-plate-turbulent-tmr  RUN "./MOSE.sh testfast SA && python3 -B verify.py --short SA"
    KIND reference  LABELS physics 2D
    LOCK flat-plate-tmr
    DESC "TMR flat plate, Spalart-Allmaras: restart from the converged 35x25 solution keeps Cf and CD")
mose_test(FlatPlateTMR.SST
    DIR 2D/viscous/flat-plate-turbulent-tmr  RUN "./MOSE.sh testfast SST && python3 -B verify.py --short SST"
    KIND reference  LABELS physics 2D
    LOCK flat-plate-tmr
    DESC "TMR flat plate, SST: restart from the converged 35x25 solution keeps Cf and CD")
mose_test(FlatPlateTMR.Wilcox2006
    DIR 2D/viscous/flat-plate-turbulent-tmr  RUN "./MOSE.sh testfast Wilcox2006 && python3 -B verify.py --short Wilcox2006"
    KIND reference  LABELS physics 2D
    LOCK flat-plate-tmr
    DESC "TMR flat plate, Wilcox 2006: restart from the converged 35x25 solution keeps Cf and CD")
mose_test(FlatPlateTMR.SSGLRR
    DIR 2D/viscous/flat-plate-turbulent-tmr  RUN "./MOSE.sh testfast SSGLRR && python3 -B verify.py --short SSGLRR"
    KIND reference  LABELS physics 2D
    LOCK flat-plate-tmr
    DESC "TMR flat plate, SSG/LRR-omega: restart from the converged 35x25 solution keeps Cf and CD")
mose_test(FlatPlateLaminar.FAS
    DIR 2D/viscous/flat-plate-laminar-fas  RUN "./MOSE.sh test"
    KIND reference  LABELS numerics 2D
    DESC "laminar flat plate to convergence, FAS cycle at its defaults and grid sequencing: skin friction within 2.5 % RMS of Blasius and within 0.5 % RMS of each other, residual 1e-7 in at most half the iterations")

# ---------------------------------------------------------------------------
#  Cases with their own run.sh in test/2D and test/3D
# ---------------------------------------------------------------------------
mose_test(MMSResiduals
    DIR 2D/viscous/mms/residuals
    KIND exact  LABELS physics 2D 3D
    DESC "RANS right-hand sides on manufactured fields (SA, SST, Wilcox 2006)")
mose_test(PointImplicitSteady
    DIR 2D/viscous/point-implicit-steady
    KIND invariant  LABELS numerics 2D
    DESC "steady state with the point-implicit factor does not depend on the time step")
mose_test(WedgeAxisStep
    DIR 2D/viscous/wedge-axis-step
    KIND robustness  LABELS numerics 2D
    DESC "local time step next to the axis of a wedge is stable at the largest vnn")
mose_test(Preconditioning
    DIR 2D/euler/low-mach-cylinder
    KIND exact  LABELS numerics 2D
    DESC "low-Mach cylinder, Mach 0.01 and 0.001: Cp Mach-independent, near potential flow")
mose_test(AblatingWall
    DIR 2D/viscous/ablating-wall
    KIND exact  LABELS physics 2D
    DESC "ablation 503, 504 and SRM grain 502 against the closed form, surface reactions 505 and pyrolysing ablator 506 by the relations of the wall model")
mose_test(RSMDecay
    DIR 2D/viscous/rsm-decay
    KIND exact  LABELS physics 2D
    DESC "SSG/LRR decay of isotropic turbulence against the closed form")

# ---------------------------------------------------------------------------
#  test/checks: small cases that check one mechanism; a check with parts has one test per part (Area.Part)
# ---------------------------------------------------------------------------
mose_test(RiemannSmoke
    DIR checks/riemann-smoke
    KIND robustness  LABELS numerics 1D
    DESC "every Riemann solver stays positive, shock sensor on")
mose_test(NumericsSmoke
    DIR checks/numerics-smoke
    KIND robustness  LABELS numerics 1D
    DESC "limiter, scheme, reconstruction and variable sweep stays positive")
mose_test(Conservation
    DIR checks/conservation
    KIND invariant  LABELS implementation 1D
    DESC "closed slip-wall box conserves mass to round-off")
mose_test(OpenMPEquiv
    DIR checks/openmp-equiv
    KIND identity  LABELS implementation 1D 3D
    DESC "1 against 4 threads, bit for bit: Sod tube, a chimera case and three cut-overlap decks, one again with the convex fill, one again with Navier-Stokes")
mose_test(Restart
    DIR checks/restart
    KIND identity  LABELS implementation 1D 3D
    DESC "split run plus restart equals the straight run, every format, probes, three cut-overlap pairs, one again with the convex fill")
mose_test(Restart.Counters
    DIR checks/restart/restart-counters
    KIND identity  LABELS implementation 1D
    DESC "a restart carries every counter: numbered outputs, histories, probes")
mose_test(TimeIntegration.TimeControl
    DIR checks/time-integration/time-control
    KIND order  LABELS numerics 1D
    DESC "second order in time with a time-dependent inlet, time tables, stop rules")
mose_test(TimeIntegration.LocalTimeStep
    DIR checks/time-integration/local-time-step
    KIND robustness  LABELS numerics 2D 3D
    DESC "local time step stable on square, skewed and cubic cells")
mose_test(TimeIntegration.TurbulenceSources
    DIR checks/time-integration/turbulence-sources
    KIND order  LABELS numerics 1D
    DESC "turbulence sources in time-accurate runs: order and positivity at a wall")
mose_test(TimeIntegration.Quasi2DSymmetry
    DIR checks/time-integration/quasi2d-symmetry
    KIND invariant  LABELS numerics 1D 2D
    DESC "symmetry faces of quasi-2-D and 1-D cases: round-off in w does not grow")
mose_test(TimeIntegration.MultigridNoneInert
    DIR checks/time-integration/multigrid-none-inert
    KIND identity  LABELS numerics 1D
    DESC "cycle = none with the other keys of the FAS cycle set writes the files of the run without them, bit for bit")
mose_test(TimeIntegration.MultigridStart
    DIR checks/time-integration/multigrid-start
    KIND identity  LABELS numerics 3D
    DESC "FAS cycle from cycle-start and Spalart-Allmaras in it from cycle-turbulence-start: as a restart, bit for bit")
mose_test(TimeIntegration.MultigridChecks
    DIR checks/time-integration/multigrid-checks
    KIND contract  LABELS implementation 1D 2D 3D
    DESC "a FAS cycle that cannot work stops at the set-up and at a reading of input.ini, the grid level in the shell line")
mose_test(BoundaryConditions.Inlets
    DIR checks/boundary-conditions/inlets
    KIND exact  LABELS physics 1D
    DESC "inlets at total conditions, mass flux, normal velocity: fluxes against the face state")
mose_test(BoundaryConditions.InletFaceVelocity
    DIR checks/boundary-conditions/inlet-face-velocity
    KIND exact  LABELS physics implementation 1D
    DESC "the velocity of the face state of the inflow records kept for the couplers (bc%u_face): 401 403 404 408 and a grain of mode 2 against the face state computed apart; 0 on a closed face")
mose_test(BoundaryConditions.Manifold
    DIR checks/boundary-conditions/manifold
    KIND identity  LABELS numerics 1D
    DESC "manifold (501): a duct cut by a manifold, straight or turned back, keeps the exact state and finds it from a perturbed one as one block does; mass flow, total enthalpy and total pressure cross it in the relations of the record")
mose_test(BoundaryConditions.Nozzle
    DIR checks/boundary-conditions/nozzle
    KIND exact  LABELS physics 1D
    DESC "choked nozzle 420: exit state below and above the shock pressures")
mose_test(BoundaryConditions.BCInput
    DIR checks/boundary-conditions/bc-input
    KIND contract  LABELS implementation 1D
    DESC "property lines of bc.txt are read as written or refused")
mose_test(BoundaryConditions.RotatingFrame
    DIR checks/boundary-conditions/rotating-frame
    KIND contract  LABELS implementation 1D
    DESC "stationary faces of the rotating frame are read and listed")
mose_test(BoundaryConditions.WallHeatSign
    DIR checks/boundary-conditions/wall-heat-sign
    KIND exact  LABELS physics 1D
    DESC "sign of the wall heat flux and of the wall stress")
mose_test(BoundaryConditions.Extrapolation400
    DIR checks/boundary-conditions/extrapolation-400
    KIND exact  LABELS physics 1D
    DESC "extrapolation faces 400: flux of the cell state, report of the gas entering")
mose_test(BoundaryConditions.InletDirection
    DIR checks/boundary-conditions/inlet-direction
    KIND exact  LABELS physics 1D
    DESC "inlets with the flow direction normal: 405 against its angles, the subsonic inlets on normals without an x component")
mose_test(Connections.ChimeraFace
    DIR checks/connections/chimera-face
    KIND exact  LABELS numerics 2D 3D
    DESC "viscous stencil of chimera faces on a linear field")
mose_test(Connections.ConnectionFlux
    DIR checks/connections/connection-flux
    KIND identity  LABELS numerics 1D
    DESC "faces between blocks: one block equals two, bit for bit, and conserves")
mose_test(Connections.ConnectionOrder
    DIR checks/connections/connection-order
    KIND identity  LABELS implementation 2D
    PROCESSORS 4
    DESC "sorted and reversed connection records give the same bits, also with a block one cell thick")
mose_test(Connections.SectorRadial
    DIR checks/connections/sector-radial
    KIND invariant  LABELS physics 3D
    DESC "3-D sector with rotational periodicity keeps a radial flow its own mirror image")
mose_test(Connections.SectorViscous
    DIR checks/connections/sector-viscous
    KIND exact  LABELS physics 3D
    DESC "viscous flux across the rotational periodicity of a 3-D sector")
mose_test(InputChecks.ExitCodes
    DIR checks/input-checks/exit-codes
    KIND contract  LABELS implementation 1D 2D
    DESC "error stops end with a non-zero exit code and their message")
mose_test(InputChecks.LimiterDefaults
    DIR checks/input-checks/limiter-defaults
    KIND contract  LABELS numerics 1D
    DESC "the declared limiter is the one that runs, set-up warnings say so")
mose_test(InputChecks.IRSTimeAccurate
    DIR checks/input-checks/irs-time-accurate
    KIND contract  LABELS numerics 1D
    DESC "residual smoothing is refused in time-accurate runs")
mose_test(InputChecks.PrecScope
    DIR checks/input-checks/prec-scope
    KIND contract  LABELS numerics 1D
    DESC "prec refused in time-accurate runs, HLLC-PC refused without prec")
mose_test(InputChecks.CutOverlap
    DIR checks/input-checks/cut-overlap
    KIND contract  LABELS implementation 3D
    DESC "cut-overlap meshes (105, 106): cut file and records disagree, two levels, chimera beside, multirate, a turbulence model other than SA, a first-order reconstruction, soot, a connection or 3-D sector face or a coupler, inflow, outflow or injecting face on the cut region: refused at set-up, Navier-Stokes runs")
mose_test(InputChecks.DecompositionMap
    DIR checks/input-checks/decomposition-map
    KIND contract  LABELS implementation 2D
    DESC "block-to-rank map: valid maps keep the bits, bad maps are refused")
mose_test(InputChecks.RuntimeInput
    DIR checks/input-checks/runtime-input
    KIND contract  LABELS implementation 1D 2D
    DESC "input.ini read again during a run: errors, fixed keys, warn and stop")
mose_test(MeshGeometry.WallDistance
    DIR checks/mesh-geometry/wall-distance
    KIND exact  LABELS physics 2D
    DESC "wall distance of the turbulence models on constructed meshes")
mose_test(MeshGeometry.MeshType
    DIR checks/mesh-geometry/mesh-type
    KIND exact  LABELS implementation 2D
    DESC "type of the mesh told by its nodes")
mose_test(OutputFiles.WallOutput
    DIR checks/output-files/wall-output
    KIND contract  LABELS implementation 2D
    DESC "wall files: extent, points, cell values, one file per wall face")
mose_test(OutputFiles.VtkNames
    DIR checks/output-files/vtk-names
    KIND contract  LABELS implementation 2D
    DESC "VTK outputs are well-formed XML with the right names and times")
mose_test(OutputFiles.VtkRawFormat
    DIR checks/output-files/vtk-raw-format
    KIND contract  LABELS implementation 1D
    DESC "vtk raw solutions hold raw appended data")
mose_test(OutputFiles.WallOutputResidual
    DIR checks/output-files/wall-output-residual
    KIND invariant  LABELS implementation 2D
    DESC "wall output does not change the residual")
mose_test(OutputFiles.CutClass
    DIR checks/output-files/cut-class
    KIND contract  LABELS implementation 3D
    DESC "cut_class ends the solution of a cut-overlap mesh with the class of cut.txt, absent without a cut, the wall file zero on retired cells")
mose_test(OutputFiles.ProbePosition
    DIR checks/output-files/probe-position
    KIND exact  LABELS implementation 2D
    DESC "probes given by position take the nearest cell")
mose_test(ViscousPatch.ViscousLinearPatch
    DIR checks/viscous-patch/viscous-linear-patch
    KIND exact  LABELS numerics 2D 3D
    DESC "patch test of the viscous fluxes: linear fields on any mesh")
mose_test(ViscousPatch.ViscousWallPatch
    DIR checks/viscous-patch/viscous-wall-patch
    KIND exact  LABELS numerics 2D 3D
    DESC "patch test next to walls of prescribed temperature")
mose_test(ViscousPatch.ViscousOpenPatch
    DIR checks/viscous-patch/viscous-open-patch
    KIND exact  LABELS numerics 2D 3D
    DESC "patch test next to inlets and outlets")

# ---------------------------------------------------------------------------
#  test/unit: Fortran programs that check one routine
# ---------------------------------------------------------------------------
add_fortran_executable(qcr2000_check unit/qcr2000_check.f90)
add_fortran_executable(cell_volume_check unit/cell_volume_check.f90)
add_fortran_executable(reflective_pressure_check unit/reflective_pressure_check.f90)
add_fortran_executable(riemann_flux_check unit/riemann_flux_check.f90)
add_fortran_executable(volatile_order_check unit/volatile_order_check.f90)
add_fortran_executable(bilinear_distance_check unit/bilinear_distance_check.f90)
add_fortran_executable(remote_blocks_check unit/remote_blocks_check.f90)
add_fortran_executable(muscl_face_bounds_check unit/muscl_face_bounds_check.f90)
add_fortran_executable(prec_transform_check unit/prec_transform_check.f90)
add_fortran_executable(gsi_bradley_check unit/gsi_bradley_check.f90)
add_fortran_executable(gsi_ablator_check unit/gsi_ablator_check.f90)
add_fortran_executable(diffusive_flux_check unit/diffusive_flux_check.f90)
add_fortran_executable(exact_riemann_flux_check unit/exact_riemann_flux_check.f90)
add_fortran_executable(cell_centroid_check unit/cell_centroid_check.f90)
add_fortran_executable(cut_known_answer_check unit/cut_known_answer_check.f90)
add_fortran_executable(cut_connections_check unit/cut_connections_check.f90)

mose_test(QCR2000Stress
    COMMAND qcr2000_check
    KIND unit  LABELS physics unit
    DESC "QCR2000 constitutive relation")
mose_test(CellVolume
    COMMAND cell_volume_check
    KIND unit  LABELS numerics unit
    DESC "cell volume from the metric tensor")
mose_test(ReflectivePressure
    COMMAND reflective_pressure_check
    KIND unit  LABELS numerics unit
    DESC "face pressure of a reflective wall")
mose_test(RiemannFlux
    COMMAND riemann_flux_check
    KIND unit  LABELS numerics unit
    DESC "every Riemann solver keeps a uniform flow, F(q, q) = F(q); the low-Mach Roe flux against the documentation")
mose_test(VolatileOrder
    COMMAND volatile_order_check 1 18014398509481984 3
    KIND unit  LABELS numerics unit
    DESC "rounding order of VOLATILE variables")
mose_test(BilinearDistance
    COMMAND bilinear_distance_check ${CMAKE_CURRENT_SOURCE_DIR}/unit/bilinear_distance_cases.txt
    KIND unit  LABELS numerics unit
    DESC "wall distance to a bilinear face")
mose_test(RemoteBlocks
    COMMAND remote_blocks_check
    KIND unit  LABELS implementation unit
    DESC "blocks held by an MPI rank")
mose_test(MusclFaceBounds
    COMMAND muscl_face_bounds_check 1 18014398509481984 3
    KIND unit  LABELS numerics unit
    DESC "MUSCL face values stay between the neighbours")
mose_test(PrecTransform
    COMMAND prec_transform_check
    KIND unit  LABELS numerics unit
    DESC "Weiss-Smith update of prim and prec, and the reference velocity")
mose_test(GSIBradley
    COMMAND gsi_bradley_check
    KIND unit  LABELS physics unit
    DESC "surface reactions of a carbon wall (505, 506): O2 rate of Nagle and Strickland-Constable, no division by pO2 = 0")
mose_test(GSIAblator
    COMMAND gsi_ablator_check ${CMAKE_CURRENT_SOURCE_DIR}/unit/gsi_ablator_table.dat
    KIND unit  LABELS physics unit
    DESC "pyrolysing ablator (506): pyrolysis gas of the table, element balance, heat with h_v0")
mose_test(DiffusiveFlux
    COMMAND diffusive_flux_check
    KIND unit  LABELS physics unit
    DESC "species and energy fluxes of a face: same mass fluxes in both, no effect of the enthalpy reference, exact binary law")
mose_test(ExactRiemannFlux
    COMMAND exact_riemann_flux_check
    KIND unit  LABELS numerics unit
    DESC "exact Riemann solver: flux of the exact face state on every branch with tangential velocities, Galilean shift along the face")
mose_test(Cut.CellCentroid
    COMMAND cell_centroid_check
    KIND unit  LABELS numerics unit
    DESC "position of a whole cell of a cut-overlap mesh: the 24-tetrahedron centroid and volume of four pinned cells")
mose_test(Cut.KnownAnswer
    DIR checks/cut-overlap/known-answer
    KIND exact  LABELS numerics unit 3D
    ENV "MOSE_CUT_CHECK_BIN=$<TARGET_FILE:cut_known_answer_check>"
    DESC "cut-overlap fluxes of pieces and open faces: exact for linear fields, closure of the cut cells, closed-form pair and ATLAS deck")
mose_test(Cut.FreeStream
    DIR checks/cut-overlap/free-stream
    KIND invariant  LABELS numerics 3D
    DESC "cut-overlap decks of ATLAS at rest and in a uniform flow: closure of every cell through its fluxes, step of the cut against the regular one, viscous closure of a uniform stress (momentum and the work of the stress, also on the plane and on the wedge one cell thick, the wedge with a radial velocity), on the wedge of three axisymmetric velocities against the divergence of their stress (a hoop stress that varies along the axis, Poiseuille's profile, an axial velocity linear in the radius), and of a linear temperature with mu and k proportional to it, Spalart-Allmaras closure of a linear nu~ and its point-implicit factor next to a wall (the model's distance of the cut cells and groups at the point where their state stands), the thin plane, every Riemann solver, LMRoe and HLLC also at Mach 1.1e-3, the CFL ramp, the mean diffusive metric, the walls at rest, the wall stress and heat flux of the cut cells and groups to round-off, the wall temperature of a wall that heats the gas, the closure of the walls and of a symmetry plane through the open areas of their faces")
mose_test(Cut.LinearContact
    DIR checks/cut-overlap/linear-contact
    KIND exact  LABELS numerics 3D
    DESC "cut-overlap decks of ATLAS: a linear contact exact with the linear fill of the 105 ghosts away from the outer faces of the cut block, with every Riemann solver and every limiter, and with two species whose fractions vary, and with the convex fill within 0.17 next to the cut in units of the speed times the density gradient (3 times the largest measured)")
mose_test(Cut.OneDimensional
    DIR checks/cut-overlap/one-dimensional
    KIND invariant  LABELS numerics 3D
    DESC "a flow along x only on a channel whose band lies on the outer faces, four of its columns on two of them: v and w at most 1e-12 of u after one step and through the cut, with symmetry and with extrapolated lateral faces; the same on the channel one cell thick, its faces across the thickness 0 and 300")
mose_test(Cut.Conservation
    DIR checks/cut-overlap/conservation
    KIND invariant  LABELS numerics 3D
    DESC "cut-overlap decks of ATLAS in closed boxes (Euler) and the periodic cube (Navier-Stokes, Spalart-Allmaras): mass and energy conserved to round-off over ten RK3 steps, momentum too in the periodic cube, the merge of a group at set-up keeping mass and rho nu~, the walls 300 to 302 with Navier-Stokes, the mass of each species of a gas of two whose composition diffuses, and a reacting gas (finite-rate chemistry at two tolerances and equilibrium chemistry: the inert element at round-off, the drift of each element within 3 times that of the cube alone, the members of a group one state)")
mose_test(Cut.ViscousStep
    DIR checks/cut-overlap/viscous-step
    KIND robustness  LABELS numerics 3D
    DESC "cut cells open by one half under a viscous step: 2000 Heun steps at vnn 0.44 finite, their step from the open geometry, and a shear on the smallest cut cells and groups at each cell's own step (vnn 0.49) never growing")
mose_test(Cut.SmallCells
    DIR checks/cut-overlap/small-cells
    KIND robustness  LABELS numerics 3D
    DESC "a layer of cut cells open by 1e-6 crossed by a vortex: finite, conserved as the one block, global and local steps")
mose_test(Cut.Positivity
    DIR checks/cut-overlap/positivity
    KIND robustness  LABELS numerics 3D
    ENV "MOSE_CUT_OWNER_BIN=$<TARGET_FILE:cut_owner_check>"
    DESC "a Riemann problem of pressure ratio 100 across the cut of a cut-overlap pair, finite and positive with both fills, and the owner's states at its pieces at a steep front of the Spalart-Allmaras variable and of a trace species, at least half the cell's value, the trace species' factor on its own slope only")
mose_test(Cut.Discontinuities
    DIR checks/cut-overlap/discontinuities
    KIND robustness  LABELS numerics 3D
    DESC "contacts and shocks crossing the cut of a cut-overlap pair: no overshoot added by the linear fill, at shocks at most 1.15 x the convex fill's (measured 1.10)")
mose_test(Cut.Order
    DIR checks/cut-overlap/order
    KIND order  LABELS numerics 3D  TIMEOUT 10800
    DESC "vortex tube through the rotated owner at four levels: errors per region against the one block (minmod within 1.2), and the same vortex at Mach 1e-2 at three levels, LMRoe's velocity within 1.2, HLLC printed")
mose_test(Cut.MMSViscous
    DIR checks/cut-overlap/mms
    KIND order  LABELS numerics 3D  TIMEOUT 86400
    DESC "viscous manufactured solution through the rotated owner at three levels: order at least 1.8 in every region")
mose_test(Cut.MMSViscousPair
    DIR checks/cut-overlap/mms-pair
    KIND order  LABELS numerics 3D  TIMEOUT 86400
    DESC "viscous manufactured solution through three pairs at three levels: the velocity error of the cut layer of G within 2 times the one block's in the same cells, the order of that ratio at least -0.3")
mose_test(Cut.ViscousTruncation
    DIR checks/cut-overlap/viscous-truncation
    KIND order  LABELS numerics 3D
    DESC "viscous part of one residual of a manufactured field on three decks at three levels: in the cut layer the errors of the face fluxes of each cell fall at order at least 1.8")
mose_test(Cut.Steady
    DIR checks/cut-overlap/steady
    KIND invariant  LABELS numerics 3D
    DESC "steady sheared flow through a cut-overlap pair with common walls: converges to 10 x the one block's floor, with the primitive update and residual smoothing to the same field, preconditioned to its own floor")
mose_test(Cut.Publics
    DIR checks/cut-overlap/publics
    KIND unit  LABELS numerics unit 3D
    ENV "MOSE_CUT_CHECK_BIN=$<TARGET_FILE:cut_known_answer_check>"
    DESC "cut-overlap publics of MOSE_Lib_Cut: Cut_Holder and Cut_Group_Volume of every cell against the cut file")
mose_test(Cut.Connections
    COMMAND cut_connections_check
    KIND unit  LABELS numerics unit
    DESC "cut-overlap connection records: a 200 face of a 3-D mesh refused when a cell of either side is cut, grouped or retired (a wedge accepted), a 201 face on a retired or cut cell or on a face the cut file lists refused, on a group partner accepted")
mose_test(Cut.FillOrder
    DIR checks/cut-overlap/fill
    KIND invariant  LABELS numerics unit 3D
    ENV "MOSE_CUT_FILL_BIN=$<TARGET_FILE:cut_fill_check>"
    DESC "cut-overlap ghost fill on the box with walls and its periodic variant: a second fill at once changes no ghost cell, retired cell or connection array, the members of every group one reference velocity of the preconditioning, with a wall the model's wall distance of the cut cells and groups at the point where their state stands, and on A20 the linear fill of the 105 ghosts reproduces a field linear in every stored row and keeps a uniform velocity and pressure across a curved composition of two species, as the convex fill does")
mose_test(Cut.FileChecks
    DIR checks/cut-overlap/file-checks
    KIND contract  LABELS numerics unit 3D
    ENV "MOSE_CUT_CHECK_BIN=$<TARGET_FILE:cut_known_answer_check>"
    DESC "cut file: a cut cell open by one half within 1e-9 accepted in no group, below refused, group ids of the whole mesh")

# ---------------------------------------------------------------------------
#  Multirate integrator ([MOSE-Multirate]): one test per check of test/multirate/mr-<check>; the full forms are heavy
# ---------------------------------------------------------------------------
mose_test(Multirate.Smoke
    DIR multirate/mr-smoke  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation 1D
    DESC "one level equals the single rate, conservation, restart, refusal at set-up")
mose_test(Multirate.OneLevel
    DIR multirate/mr-onelevel  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation numerics 1D 2D 3D
    DESC "one level equals the single-rate step, bit for bit, on 33 configurations")
mose_test(Multirate.Threads
    DIR multirate/mr-threads  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation 1D 2D 3D
    DESC "1 against 3 and 4 threads, bit for bit")
mose_test(Multirate.Blocks
    DIR multirate/mr-blocks  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation 1D 2D
    DESC "equal levels across block faces, one block equals three")
mose_test(Multirate.Halo
    DIR multirate/mr-halo  RUN "bash ./run.sh"
    KIND exact  LABELS multirate implementation 1D 2D
    DESC "halo of every level against an independent construction")
mose_test(Multirate.Sym
    DIR multirate/mr-sym  RUN "bash ./run.sh"
    KIND invariant  LABELS multirate numerics 2D
    DESC "mirror symmetry of a centred pulse with levels")
mose_test(Multirate.Free
    DIR multirate/mr-free  RUN "bash ./run.sh"
    KIND invariant  LABELS multirate numerics 2D
    DESC "free stream preserved on a curvilinear periodic mesh with levels")
mose_test(Multirate.Conservation
    DIR multirate/mr-conservation  RUN "bash ./run.sh"
    KIND invariant  LABELS multirate numerics 1D 2D 3D
    DESC "mass, momentum and energy conserved with levels, diffusive, turbulence, mixture")
mose_test(Multirate.Restart
    DIR multirate/mr-restart  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation 1D 2D
    DESC "exact restart and output instants with levels")
mose_test(Multirate.Order
    DIR multirate/mr-order  RUN "bash ./run.sh"
    KIND order  LABELS multirate numerics 1D 2D
    DESC "temporal order with levels: waves, vortex, plate, hot square, wall, SA, SST")
mose_test(Multirate.Deep
    DIR multirate/mr-deep  RUN "bash ./run.sh"
    KIND order  LABELS multirate numerics 1D
    DESC "9 and 13 levels: order, conservation, 2000-step stability")
mose_test(Multirate.Bc
    DIR multirate/mr-bc  RUN "bash ./run.sh"
    KIND order  LABELS multirate numerics 1D
    DESC "time-dependent inlets 402 and 410 on the finest level: order at the inlet")
mose_test(Multirate.MovingLevels
    DIR multirate/mr-moving-levels  RUN "bash ./run.sh"
    KIND order  LABELS multirate numerics 1D
    DESC "order with level boundaries moving with a simple wave")
mose_test(Multirate.Sod
    DIR multirate/mr-sod  RUN "bash ./run.sh"
    KIND exact  LABELS multirate numerics 1D
    DESC "Sod tube with levels rebuilt every macro step against the exact solution")
mose_test(Multirate.Shock
    DIR multirate/mr-shock  RUN "bash ./run.sh"
    KIND exact  LABELS multirate numerics 2D
    DESC "planar shock through the faces between levels")
mose_test(Multirate.Rpost
    DIR multirate/mr-rpost  RUN "bash ./run.sh"
    KIND invariant  LABELS multirate numerics 1D 2D
    DESC "step taken against the step admitted on the new state")
mose_test(Multirate.Cfl4
    DIR multirate/mr-cfl4  RUN "bash ./run.sh"
    KIND invariant  LABELS multirate numerics 1D 2D
    DESC "non-local CFL condition: certificate, interface margin, redo")
mose_test(Multirate.Positivity
    DIR multirate/mr-positivity  RUN "bash ./run.sh"
    KIND robustness  LABELS multirate physics 1D
    DESC "no negative nu~, k or omega after a stage with levels")
mose_test(Multirate.Reject
    DIR multirate/mr-reject  RUN "bash ./run.sh"
    KIND contract  LABELS multirate implementation 1D 2D 3D
    DESC "35 configurations outside the scope are refused with their message")
mose_test(Multirate.FixedStep
    DIR multirate/mr-fixedstep  RUN "bash ./run.sh"
    KIND contract  LABELS multirate implementation 1D 2D
    DESC "fixed macro step and re-reading of the multirate keys")
mose_test(Multirate.Trace
    DIR multirate/mr-trace  RUN "bash ./run.sh"
    KIND exact  LABELS multirate implementation 1D
    DESC "stage sequence of one macro step against the reference recursion")
mose_test(Multirate.Daru
    DIR multirate/mr-daru  RUN "bash ./run.sh"
    KIND reference  LABELS multirate numerics 2D
    DESC "Daru-Tenaud tube on 50x25 cells: multirate against the single rate")
mose_test(Multirate.Nozzle
    DIR multirate/mr-nozzle  RUN "bash ./run.sh"
    KIND reference  LABELS multirate numerics 1D
    DESC "nozzle start-up: moving shock across levels against the single rate")

# ---------------------------------------------------------------------------
#  needs-mpi: built with USE_MPI=ON (the second CI job); up to 4 ranks x threads each, so PROCESSORS says so
# ---------------------------------------------------------------------------
if(USE_MPI AND CMAKE_SYSTEM_NAME STREQUAL "Linux")
    # the probe library of MPIThreadFunnel and of Multirate.Hybrid: it reports an MPI call from a thread other than the main one
    find_package(Threads REQUIRED)
    add_library(mpi_thread_probe MODULE mpi/thread-funnel/mpi_thread_probe.c)
    target_link_libraries(mpi_thread_probe PRIVATE ${CMAKE_DL_LIBS} Threads::Threads)
    set_target_properties(mpi_thread_probe PROPERTIES LIBRARY_OUTPUT_DIRECTORY "${CMAKE_CURRENT_BINARY_DIR}")
endif()

mose_test(MPIRestart
    DIR mpi/restart
    KIND identity  LABELS implementation 2D
    REQUIRES MPI
    DESC "exact restart on 2 ranks x 2 threads")
mose_test(MPIBoundaryRecords
    DIR mpi/boundary-records
    KIND identity  LABELS implementation 2D
    REQUIRES MPI
    DESC "boundary fluxes identical on any ranks x threads and any record order")
mose_test(MPIVertexStencil
    DIR mpi/vertex-stencil
    KIND identity  LABELS implementation 2D
    REQUIRES MPI
    DESC "viscous stencil at a vertex of four blocks: same bits on any layout")
mose_test(MPIBitIdentity
    DIR mpi/bit-identity
    KIND identity  LABELS implementation 2D 3D
    REQUIRES MPI
    DESC "same output bits on 1x1, 1x4, 2x1, 4x1, 2x2 ranks x threads")
mose_test(MPIThreadFunnel
    DIR mpi/thread-funnel
    KIND contract  LABELS implementation 2D
    REQUIRES MPI LINUX
    DESC "no MPI call from a thread other than the main one")
mose_test(MPIConnectionFlux
    DIR mpi/connection-flux
    KIND identity  LABELS implementation 1D
    REQUIRES MPI
    DESC "faces between ranks give the one-rank bits and conserve")
mose_test(MPIManifold
    DIR mpi/manifold
    KIND identity  LABELS implementation 1D
    REQUIRES MPI
    DESC "manifold (501) with its two sides on two ranks gives the one-rank bits")
mose_test(MPIConnectionOrder
    DIR mpi/connection-order
    KIND identity  LABELS implementation 2D
    REQUIRES MPI
    DESC "faces between ranks, sorted and reversed records: same bits, also with a block one cell thick")
mose_test(MPIDecompositionMap
    DIR mpi/decomposition-map
    KIND contract  LABELS implementation 2D
    REQUIRES MPI
    DESC "block-to-rank map: valid maps are used, bad maps are refused")
mose_test(MPIExitCodes
    DIR mpi/exit-codes
    KIND contract  LABELS implementation 1D
    REQUIRES MPI
    DESC "an input error found by rank 0 stops every rank with exit code 1")
mose_test(MPICutOverlapRanks
    DIR mpi/cut-overlap-ranks
    KIND contract  LABELS implementation 3D
    REQUIRES MPI
    DESC "a cut-overlap mesh (105, 106) on two ranks: refused at set-up")
mose_test(MPIRuntimeInput
    DIR mpi/runtime-input
    KIND contract  LABELS implementation 2D
    TIMEOUT 120  REQUIRES MPI
    DESC "input.ini read again during a run on several ranks")
mose_test(Multirate.Hybrid
    DIR multirate/mr-hybrid  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation 1D 2D 3D
    PROCESSORS 8  REQUIRES MPI
    DESC "multirate on MPI ranks and threads: same bits as 1x1, timers")
mose_test(Multirate.RestartHybrid
    DIR multirate/mr-restart-hybrid  RUN "bash ./run.sh"
    KIND identity  LABELS multirate implementation 2D
    PROCESSORS 4  REQUIRES MPI
    DESC "multirate exact restart on 2 ranks x 2 threads")

if(TARGET mpi_thread_probe)
    foreach(_t MPIThreadFunnel Multirate.Hybrid)
        if(TEST ${_t})
            set_property(TEST ${_t} APPEND PROPERTY ENVIRONMENT "MOSE_MPI_THREAD_PROBE=$<TARGET_FILE:mpi_thread_probe>")
        endif()
    endforeach()
endif()
if(TEST MPIThreadFunnel)
    set_tests_properties(MPIThreadFunnel PROPERTIES SKIP_RETURN_CODE 77)   # no probe library: the test skips itself
endif()

# ---------------------------------------------------------------------------
#  The tiers file and the registrations must list the same tests; the inventory goes to the build folder
# ---------------------------------------------------------------------------
get_property(_names GLOBAL PROPERTY MOSE_TEST_NAMES)
foreach(_n IN LISTS _tier_names)
    if(NOT _n IN_LIST _names)
        message(FATAL_ERROR "test/tiers.txt lists '${_n}', which no mose_test() registers")
    endif()
endforeach()
string(ASCII 9 _tab)
set(_inventory "")
foreach(_n IN LISTS _names)
    get_property(_kind GLOBAL PROPERTY MOSE_TEST_${_n}_KIND)
    get_property(_desc GLOBAL PROPERTY MOSE_TEST_${_n}_DESC)
    get_property(_labels GLOBAL PROPERTY MOSE_TEST_${_n}_LABELS)
    get_property(_built GLOBAL PROPERTY MOSE_TEST_${_n}_BUILT)
    string(REPLACE ";" "," _labels "${_labels}")
    string(APPEND _inventory "${_n}${_tab}${MOSE_TIER_${_n}}${_tab}${MOSE_SECONDS_${_n}}${_tab}${_kind}${_tab}${_labels}${_tab}${_built}${_tab}${_desc}\n")
endforeach()
file(WRITE "${CMAKE_CURRENT_BINARY_DIR}/inventory.tsv" "${_inventory}")
