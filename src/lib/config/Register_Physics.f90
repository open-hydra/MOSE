module MOSE_Read_Physics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Parameters_m
  use MOSE_Config_Types_m, only: obj_chemistry, obj_soot, obj_rans, obj_rot, obj_sim_param, obj_coupled_wall
  use MOSE_Input_Registry

  implicit none
  private
  public :: Register_Physics

contains

  subroutine Register_Physics()
    use MOSE_Global_m
    use IR_Precision, only: str
    implicit none
    integer :: k
    character(len=:), allocatable :: section

    !! ------------------------------------------------------
    !! Physical models ------------------------
    !! ------------------------------------------------------
    section = trim(codename)//'-Physics'
    call reg%add(section, 'equations', obj_sim_param%simulation_type, '', 'Gas dynamics equations', 'euler , navier-stokes', .true., KEY_FIXED)
    call reg%add(section, 'turbulence', obj_rans%model, 'none', 'RANS turbulence model', 'SA, SA-R, SA-RC, SAcomp, SST, SST-RC, Wilcox2006, SSGLRR, SSGLRR-SD, SSGLRR-w2019, SSGLRR-w2019-SD, none', .false., KEY_FIXED)
    call reg%add(section, 'chemistry', obj_chemistry%model, 'frozen', 'Chemistry model', 'frozen, finite-rate, equilibrium', .false., KEY_FIXED)
    call reg%add(section, 'soot-generation', obj_soot%model, 'none', 'Soot generation model (under development: not validated)', 'LL91, LIN, none', .false., KEY_FIXED)
    call reg%add(section, 'rotational-frame', obj_rot%model, 'none', 'Rotational frame model', 'rigid-body, none', .false., KEY_FIXED_OWN)
    ! Laminar (molecular) transport closure
    call reg%add(section, 'schmidt', obj_sim_param%Sc, '0.0', 'Laminar Schmidt number', '>= 0', .false., KEY_TAKEN)
    call reg%add(section, 'prandtl', obj_sim_param%Prl, '0.0', 'Laminar Prandtl number', '>= 0', .false., KEY_TAKEN)

    !! ------------------------------------------------------
    !! Chemistry --------------------------------------------
    !! ------------------------------------------------------
    section = trim(codename)//'-Chemistry'
    ! Exclude blocks from chemistry
    call reg%add(section, 'exclude-blocks', obj_chemistry%exclude_blocks_str, 'none', &
                 'Blocks to exclude from chemistry (finite-rate and equilibrium, on every multigrid level)', &
                 '', .false., KEY_FIXED)
    ! ODE solver selection
    ! Every integrator OSLO's setup_odesolver knows. cvode needs OSLO built with
    ! USE_SUNDIALS; H-dopri5 is explicit and only suited to non-stiff mechanisms.
    call reg%add(section, 'ode-solver', obj_chemistry%ode_name, 'H-radau5', 'ODE solver for chemistry', &
                 'H-radau5, H-rodas, H-sdirk4, H-dopri5, '// &
                 'radau2a, lobatto3c, gauss, radau1a, '// &
                 'ros2, ros3, ros4, rodas3, rodas4, '// &
                 'sdirk2a, sdirk2b, sdirk3a, sdirk4a, sdirk4b, '// &
                 'dodesol, cvode', .false., KEY_FIXED)
    ! ODE solver parameters
    call reg%add(section, 'ode-max-steps', obj_chemistry%max_ode_steps, '100000', 'Maximum ODE integration steps', '> 0', .false., KEY_FIXED)
    ! Only ONERA-7 and Frolov_nopressure ship an analytical Jacobian, and only
    ! the Hairer solvers can use one; anything else falls back to finite
    ! differences.
    call reg%add(section, 'ode-analytical-jacobian', obj_chemistry%analytical_jacobian, '.false.', 'Use the mechanism analytical Jacobian instead of finite differences', 'logical', .false., KEY_FIXED)
    call reg%add(section, 'ode-relative-tol-species', obj_chemistry%RT(1:nsc), '1e-5', 'ODE relative tolerance for species', '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-relative-tol-temperature', obj_chemistry%RT(nsc+1), '1e-5', 'ODE relative tolerance for temperature', '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-absolute-tol-species', obj_chemistry%AT(1:nsc), '1e-5', 'ODE absolute tolerance for species', '> 0', .false., KEY_FIXED)
    call reg%add(section, 'ode-absolute-tol-temperature', obj_chemistry%AT(nsc+1), '1e-5', 'ODE absolute tolerance for temperature', '> 0', .false., KEY_FIXED)


    !! ------------------------------------------------------
    !! Turbulence -------------------------------------------
    !! ------------------------------------------------------
    section = trim(codename)//'-Turbulence'
    call reg%add(section, 'Prt', obj_rans%Prt, '0.85', 'Turbulent Prandtl number', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'Sct', obj_rans%Sct, '0.90', 'Turbulent Schmidt number', '> 0', .false., KEY_TAKEN)
    call reg%add(section, 'point-implicit', obj_rans%point_implicit, '.true.', 'Point-implicit factor 1/(1 + dt d) on the increment of the turbulence equations, steady runs only (time-accurate runs: explicit sources, stiffness in the time step)', 'logical', .false., KEY_TAKEN)
    call reg%add(section, 'omega-wall-bc', obj_rans%omega_wall_bc, 'practical', 'Wall value of omega: practical (Menter, 60 nu/(beta1 y^2)) or asymptotic (6 nu/(beta y^2), for wall-resolved meshes)', 'practical, asymptotic', .false., KEY_FIXED)
    call reg%add(section, 'sst-production', obj_rans%sst_production, 'incompressible', 'SST production term: incompressible (mu_t S^2) or compressible (tau_ij du_i/dx_j, as OpenFOAM kOmegaSST)', 'incompressible, compressible', .false., KEY_FIXED)
    call reg%add(section, 'sst-dilatation-dissipation', obj_rans%sst_dilatation_dissipation, 'none', 'Compressibility correction of the SST dissipation (Rumsey 2009): none, wilcox (free shear layers) or zeman (boundary layers)', 'none, wilcox, zeman', .false., KEY_FIXED)
    call reg%add(section, 'k-energy-coupling', obj_rans%k_energy_coupling, '.false.', 'Two-equation models: k in the total energy and in the stress tensor (full NASA TMR form), .false. = TMR m/e variants; SSGLRR is always in this form', 'logical', .false., KEY_FIXED)

    
    !! ------------------------------------------------------
    !! Rotating Frame ---------------------------------------
    !! ------------------------------------------------------
    section = trim(codename)//'-Rotating-Frame'
    call reg%add(section, 'omega',  obj_rot%omega,      '0.0',         'Angular speed [rad/s]', '>= 0', .false., KEY_TAKEN)
    call reg%add(section, 'axis',   obj_rot%axis_str,   '0.0 0.0 1.0', 'Rotation axis direction (3 components)', '', .false., KEY_TAKEN)
    call reg%add(section, 'origin', obj_rot%origin_str, '0.0 0.0 0.0', 'Point on the rotation axis [m]', '', .false., KEY_TAKEN)
    ! Stationary face entries (count scanned in Scan_Ini, strings allocated there)
    do k = 1, obj_rot%n_stationary
      call reg%add(section, 'stationary-face-'//trim(str(.true.,k)), obj_rot%stationary_face_str(k),'', 'Stationary face: block_index face_direction', '', .false., KEY_FIXED_OWN)
    end do

    !! ------------------------------------------------------
    !! Coupled blowing wall (hydra) -------------------------
    !! ------------------------------------------------------
    !! The gas a coupled face (103) blows when its solid partner ablates (FUSS BC 307):
    !! one mass fraction per species, in phase.txt order, or a file of such compositions
    !! against the wall temperature. One of the two is required once a face blows.
    section = trim(codename)//'-Coupled-Wall'
    call reg%add(section, 'pyrolysis-gas', obj_coupled_wall%pyrolysis_gas(1:nsc), '-1', &
                 'Mass fractions of the gas a coupled ablating wall blows, one per species in phase.txt order '// &
                 '(hydra, FUSS BC 307; required once a face blows)', '', .false., KEY_FIXED)
    call reg%add(section, 'pyrolysis-gas-file', obj_coupled_wall%pyrolysis_gas_file, 'none', &
                 'File in INPUT/ of the composition a coupled ablating wall blows against the wall temperature, '// &
                 'instead of pyrolysis-gas: a line "species" with the species in phase.txt order, then rows '// &
                 '"T y_1 .. y_nsc" (T strictly increasing), interpolated linearly in T; read at setup', '', .false., KEY_FIXED)

    !! ------------------------------------------------------
    !! GSI --------------------------------------------------
    !! ------------------------------------------------------
    !! TODO: Refactor GSI material properties to registry
    !! For now: HDPE, PP, Paraffin, HTPB properties
    !! These require dedicated sections in config types
    !! ======================================================

  end subroutine Register_Physics

end module MOSE_Read_Physics