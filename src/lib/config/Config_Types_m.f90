module MOSE_Config_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Parameters_m

  implicit none
  private

  !! ------------------------------------------------------
  !! Simulation Parameters --------------------------------
  !! ------------------------------------------------------
  type :: simulation_parameters_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    logical   :: newrun           ! Flag di restart
    real(R8)  :: res_threshold    ! Residuo min. per arresto esecuzione
    real(R8)  :: time_threshold   ! Tempo max per arresto esecuzione 
    integer   :: iter_threshold            ! Numero max iterate per arresto esecuzione
    character(len=clen) :: simulation_type ! Type of simulation (euler, laminar, turbulent)
    real(R8)  :: Sc               ! Laminar (molecular) Schmidt number (<=0: use mixture-averaged multicomponent diffusion)
    real(R8)  :: Prl              ! Laminar (molecular) Prandtl number (<=0: use computed mixture conductivity)
    ! Useful variables
    integer         :: iter_general     ! Number of iteration - including all MG levels
    integer         :: iter_from_call
    real(R8)        :: time_from_call
    real(R8), allocatable :: residuotot(:)
    real(R8)        :: res_reference = 0._R8   ! Density residual of the first iteration (grid level), the unit of res-threshold
    logical         :: res_restored = .false.  ! res_reference read with the restart solution: its first iteration keeps it
    integer         :: nthreads         ! Number of threads for simulation
    integer         :: TODO             ! Decide solve and/or postprocess
    logical         :: HYDRA_time_accurate = .false.
    logical         :: HYDRA_postprocess   = .false.
    logical         :: HYDRA_MG = .false.
    logical         :: HYDRA_FAS = .false.  ! hydra's coupled FAS cycle ([HYDRA-Multigrid] cycle)
  end type simulation_parameters_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Input-Output -----------------------------------------
  !! ------------------------------------------------------
  !> Counters stored with every solution (field data of the vtk files, data set auxiliary data of
  !> the Tecplot files) and read back by a restart, so that the restarted run goes on as the uninterrupted one would: CFL ramp and
  !> output cadence, output numbering, residual history and probe rows, multigrid level,
  !> convergence test; and what a restart reads of the time of its solution, in every format.
  type :: restart_counters_t
    logical   :: found = .false.            ! The restart solution holds the counters
    logical   :: time_found = .false.       ! The restart solution holds a time (vtk TIME, Tecplot SOLUTIONTIME)
    logical   :: steady = .false.           ! The restart solution is a steady one: negative time (vtk TIME, Tecplot SOLUTIONTIME)
    integer   :: cycle = 0                  ! Iteration count over all grid levels (CYCLE)
    integer   :: iteration = 0              ! Iteration count of the grid level of the solution
    integer   :: output_number = 0          ! Number of the last numbered solution
    integer   :: grid_level = 1             ! Grid level being solved
    real(R8)  :: last_output_time = 0._R8   ! Time of the last time-based solution
    real(R8)  :: res_reference = 0._R8      ! Density residual of the first iteration of the grid level
    logical   :: res_found = .false.        ! The solution holds it (vtk solutions of earlier versions of MOSE do not)
  end type restart_counters_t

  type :: io_t
    character(len=llen)  :: warning_message
    character(len=llen)  :: error_message
    character(len=llen)  :: description
    ! USER-DEFINED INPUTS
    integer              :: sol_diter, res_diter   ! iteration interval to save the solution
    real(R8)             :: sol_dtime              ! time interval to save the solution
    logical              :: sol_overwrite      ! switch to overwrite the solution
    character(len=llen)  :: sol_format, ini_format   ! solution format (native,tecplot,vtk) and formatting (ascii,raw)
    character(len=llen)  :: sol_variables, wall_variables   ! Variables to be printed in solution and wall files
    integer              :: shell_diter  ! Shell update
    integer              :: ini_diter    ! input.ini update
    character(len=llen)  :: ini_error    ! input.ini read again with an error: warn (the reading not taken) or stop
    integer              :: timer_diter  ! Wall-clock timing report (0 = off)
    character(len=llen)  :: decomposition_map   ! Block-to-rank map in INPUT/ (none: MOSE assigns the blocks)
    character(len=llen)  :: atomic_output  ! How the output files are written: true, nosync or false (Lib_AtomicFile of ORION)
    ! Useful variables
    character(len=llen)  :: nameinit  ! Initial file name
    logical              :: write_thermo, write_transport, write_composition
    character(len=hlen)  :: Ovarnames, ORANSname
    integer              :: Onvar
    real(R8)             :: IOtime
    logical              :: write_wall, write_wall_mechanical, write_wall_thermal, write_wall_mass
    character(len=hlen)  :: Owallnames
    integer              :: Onwall
    integer              :: unitRES             ! Residuals file unit
    character(len=llen)  :: unitRES_format      ! Format for residual_history_file
    integer              :: output_number = 0   ! Number of the last numbered solution (sol-overwrite = false)
    type(restart_counters_t) :: restart         ! Counters read with a vtk restart solution
  end type io_t

  type :: io_probes_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8)            :: dtime
    integer             :: diter
    character(len=llen) :: file
    character(len=hlen) :: varnames
    integer             :: iloc(4)
    real(R8)            :: loc(3)
    ! Useful variables
    ! ...
  end type io_probes_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!! NUMERICAL SCHEME !!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Time Scheme ------------------------------------------
  !! ------------------------------------------------------
  type :: time_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: solver_type      ! Solver type (explicit/implicit)
    real(R8)            :: cfl              ! Parametro di stabilita' convettiva
    real(R8)            :: vnn              ! Parametro di stabilita' diffusiva
    integer             :: rampa_cfl_iter   ! Numero di iterazioni per rampa di cfl
    logical             :: time_accurate    ! Flag per integrazione time-accurate
    integer             :: n_RK
    character(len=llen) :: integration_variables ! Integration variables (cons/prim/prec), as input.ini gives them
    character(len=llen) :: integration_name = '' ! Their name in the set-up summary
    ! Useful variables
    ! ...
  end type time_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Implicit residual smoothing --------------------------
  !! ------------------------------------------------------
  type irs_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DRFINED INPUTS
    real(R8)  :: beta
    character(len=llen) :: variables   ! flow (species, momentum, energy) or all (also RANS, soot, passive scalars)
    logical   :: requested = .false.           ! The key irs: IRS asked for by name (irs-beta > 0 switches it on too)
    ! Useful variables
    logical   :: enabled = .false.             ! IRS on: irs, or irs-beta > 0 (IRS_On), at set-up and at every reading taken
    logical   :: at_setup = .false.            ! IRS on at setup: only then are its arrays allocated
  end type irs_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Weiss-Smith Preconditioning --------------------------
  !! ------------------------------------------------------
  type :: prec_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    real(R8) :: eps_min     = 0.0_R8  ! Low-Mach cutoff for Ur
    real(R8) :: Ur_ref      = 0.0_R8   ! Uniform reference velocity
    real(R8) :: Ur_min      = 0.0_R8   ! Floor on Ur [m/s]
    real(R8) :: Mach_target = 0.0_R8   ! Target preconditioned Mach
    real(R8) :: Ur_factor   = 1.0_R8   ! Multiplicative factor on Ur in Weiss-Smith
    integer  :: n_smooth_Ur = 0        ! Ur max-smoothing passes (0 = disabled)
    ! Useful variables
    logical   :: enabled
  end type prec_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Space Discretization ---------------------------------
  !! ------------------------------------------------------
  type :: space_scheme_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    character(len=llen) :: space_reconstruction ! Space reconstruction method
    character(len=llen) :: flux_limiter         ! Flux limiter for space reconstruction, as input.ini gives it
    character(len=llen) :: limiter_name = ''    ! Name of the limiter in use in the set-up summary (blank: first order)
    character(len=llen) :: diffusive_metric     ! Face metric of the viscous fluxes (stencil/mean)
    ! Useful variables
    logical             :: stencil_metric = .true.  ! diffusive_metric == stencil
    integer             :: metric_mode = 2          ! 0 mean, 2 stencil (MOSE_Lib_Stencil_Metrics)
  end type space_scheme_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Riemann solver ---------------------------------------
  !! ------------------------------------------------------
  type :: riemann_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description          ! The solver as input.ini gives it (riemann-solver)
    character(len=llen) :: name = ''            ! Its name in the set-up summary
    ! USER-DEFINED INPUTS
    real(R8) :: Mco
    ! Useful variables
    ! ...
  end type riemann_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Shock Detector ---------------------------------
  !! ------------------------------------------------------
  type :: shock_detector_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    integer :: id
  end type shock_detector_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Multirate (local time stepping) ----------------------
  !! ------------------------------------------------------
  type, public :: multirate_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS ([MOSE-Multirate], see MOSE_Mod_Multirate)
    logical             :: enabled = .false.           ! Multirate integration (recursive Heun with per-cell levels)
    integer             :: max_level = 10              ! Deepest level allowed: L = max_level, or fewer for fewer octaves of dtcap
    real(R8)            :: safety = 2.0_R8             ! sigma: every cell advances with h_c <= dtcap_c/sigma
    real(R8)            :: macro_step_target = 0.0_R8  ! Target macro step H [s] (0: none)
    character(len=llen) :: levels = 'recompute'        ! Level map policy: fixed | recompute
    integer             :: recompute_every = 1         ! Macro steps between two recomputations of the map
    real(R8)            :: fixed_macro_step = 0.0_R8   ! H as a multiple of the dt_min of the first macro step (0: adaptive)
    logical             :: conservative_correction = .true. ! Flux correction at the faces between levels
    logical             :: trace = .false.             ! Stage sequence of the first macro step, level map and halo lists
    character(len=llen) :: nonlocal_cfl = 'redo'       ! Certificate of condition (4) of Gnedin et al.: off | count | redo
    logical             :: interface_margin = .false.  ! h_c <= dtcap_v/kappa on faces between levels, kappa = max(cfl(1+theta),1.1)
    logical             :: force_redo = .false.        ! Test device: the first attempt of every macro step is redone
    integer             :: max_attempts = 21           ! nonlocal-cfl = redo: attempts of a macro step at most
    ! Useful variables
    logical             :: empty_external_function = .false. ! Set by a program whose per-stage External_Function is empty
  end type multirate_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Multigrid --------------------------------------------
  !! ------------------------------------------------------
  type :: multigrid_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    integer              :: MGL                ! Number of multigrid levels
    integer, allocatable :: iter_threshold(:)  ! Number of iterations for each level
    integer              :: prolongated_diter = 0  ! Level iterations between two prolongated writes (0: with every field write)
    character(len=llen)  :: cycle              ! FAS cycle: none (grid sequencing only), v, w
    integer              :: pre_iter           ! Smoothing iterations on a level before its coarse-grid visit
    integer              :: post_iter          ! Smoothing iterations on a level after the coarse-grid correction
    integer              :: coarse_iter        ! Smoothing iterations on the coarsest level of a cycle
    real(R8)             :: damp_restriction   ! Factor of the restricted residual in the forcing term
    real(R8)             :: damp_prolongation  ! Factor of the prolongated correction
    integer              :: cycle_start        ! Iteration of the running level from which the cycle acts
    logical              :: cycle_turbulence   ! RANS equations also on the coarse levels of a cycle
    integer              :: cycle_turbulence_start  ! ... from this many iterations after cycle_start
    ! Useful variables
    integer, public :: MG_level    ! Current MG-level being solved
    logical, public :: change_MG   ! Logical variable to change MG-level
    integer, public :: prolongated_last = 0  ! Level iteration of the last prolongated write on the current level
    logical, public :: cycle_at_setup = .false.  ! FAS cycle on at setup: only then are its arrays allocated
  end type multigrid_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! BC ---------------------------------------------------
  !! ------------------------------------------------------
  type :: io_bc_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    logical, allocatable :: viscous_flag(:,:)
    logical, allocatable :: coupling_flag(:,:)
  end type io_bc_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!! PHYSICS !!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Chemistry --------------------------------------------
  !! ------------------------------------------------------
  type :: chemistry_t
    character(len=llen)   :: warning_message
    character(len=llen)   :: error_message
    character(len=llen)   :: description
    ! USER-DEFINED INPUTS
    character(len=llen)   :: model
    character(llen)       :: ode_name
    integer               :: max_ode_steps
    logical               :: analytical_jacobian
    character(llen)       :: exclude_blocks_str
    integer               :: iopt(3)
    real(R8), allocatable :: RT(:), AT(:)
    integer, allocatable  :: no_chem_list(:)
    ! Useful variables
    character(llen) :: mechanism_name
    logical         :: info_found = .false. !> INPUT/<prefix>chemistry-info.txt opened by read_chemistry (Load_Chemistry)
    logical         :: use_strang
    integer         :: imodel         !> 0 no chemistry; 1 finite-rate; 2 equilibrium
    integer         :: N_strang       !> 1 w/o strang;   2 w strang  
    real(R8)        :: strangcoeff    !> 1 w/o strang; 0.5 w strang
  end type chemistry_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Soot -------------------------------------------------
  !! ------------------------------------------------------
  type :: soot_t
    character(len=llen)   :: warning_message
    character(len=llen)   :: error_message
    character(len=llen)   :: description
    ! USER-DEFINED INPUTS
    character(len=llen)   :: model
    logical               :: enabled
    logical               :: LL91
    logical               :: LIN
    ! Useful variables
    real(R8)              :: rho_soot
  end type soot_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! Turbulence closure -----------------------------------
  !! ------------------------------------------------------
  type :: rans_t
    character(len=llen)   :: warning_message
    character(len=llen)   :: error_message
    character(len=llen)   :: description
    ! USER-DEFINED INPUTS
    real(R8) :: Sct    ! Schmidt turbolento
    real(R8) :: Prt    ! Prandtl turbolento
    character(len=llen) :: model
    logical :: SAcomp, SpalartShur, SAR
    logical :: QCR2000, blowing_corr
    logical :: k_energy_coupling = .false. ! k in the total energy (k-energy-coupling, two-equation models)
    logical :: point_implicit  ! Point-implicit factor on the increment of the turbulence equations (steady runs)
    character(len=llen) :: omega_wall_bc  ! omega wall condition: 'practical' or 'asymptotic'
    character(len=llen) :: sst_production ! SST production: 'incompressible' or 'compressible'
    character(len=llen) :: sst_dilatation_dissipation ! SST dilatation dissipation: 'none', 'wilcox' or 'zeman'
    ! Useful variables
    logical :: RSM  ! Reynolds-stress model: the stresses are transported (set by Setup_RANS_Model)
    logical :: SD   ! SSGLRR with simple diffusion (set by Setup_RANS_Model)
    logical :: LSC  ! SSGLRR with the length-scale correction, w2019 (set by Setup_RANS_Model)
    real(R8) :: omega_wall_coef  ! coefficient C in omega_wall = C*mi_l/dist**2 (set by Setup_RANS_Model)
    logical :: sst_compressible  ! SST production with the dilatation terms (set by Setup_RANS_Model)
    integer :: sst_dd = 0        ! SST dilatation dissipation: 0 none, 1 Wilcox, 2 Zeman (set by Setup_RANS_Model)
  end type rans_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  !! ------------------------------------------------------
  
  !! Rotating-frame -----------------------------------
  !! ------------------------------------------------------
  type :: rot_t
    character(len=llen)   :: warning_message
    character(len=llen)   :: error_message
    character(len=llen)   :: description
    ! USER-DEFINED INPUTS
    character(len=llen)   :: model
    real(R8)              :: omega                   !> Angular speed [rad/s]
    real(R8)              :: axis(3)                 !> Unit rotation axis
    real(R8)              :: origin(3)               !> A point on the axis [m]
    real(R8)              :: Omega_vec(3) = 0.0_R8   !> omega * axis  [rad/s]
    character(len=128)    :: axis_str      !> String read from registry, parsed in setup
    character(len=128)    :: origin_str    !> String read from registry, parsed in setup
    !> Number and string descriptors for stationary wall patches (registry-populated).
    !> Each stationary_face_str(k) = 'block_index face_direction', parsed in setup.
    ! Useful variables
    logical               :: enabled
    character(len=llen)   :: model_setup = ''   !> The model read at set-up: input.ini read again may not change it
    integer :: n_stationary = 0
    character(len=32), allocatable :: stationary_face_str(:)
    !> Stationary wall patches in the lab frame, stored as (2, N) pairs:
    !>   stationary_face(1, k) = block index
    !>   stationary_face(2, k) = face direction (1-6)
    !> When ROTATING_FRAME is active, patches in this list receive
    !>   w_wall = -(Omega x r)  (casing/hub); all other type-5/6 walls use
    !>   w_wall = 0             (blades, default).
    !> If unallocated, all type-5/6 walls are treated as rotating (default).
    integer, allocatable :: stationary_face(:,:)
  end type rot_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! Coupled blowing wall ---------------------------------
  !! ------------------------------------------------------
  !> A coupled face (103) whose solid partner ablates (a FUSS ablating wall, BC 307,
  !> under hydra) blows the solid's pyrolysis gas; the gas is a property of the
  !> material, the same on every such face. Mass fractions in phase.txt order, from
  !> [MOSE-Coupled-Wall] pyrolysis-gas; the default -1 means "not given", which hydra
  !> refuses once a face blows. With [MOSE-Coupled-Wall] pyrolysis-gas-file instead, the
  !> composition depends on the wall temperature: the file's rows, read at set-up and
  !> interpolated in T_w (MOSE_Lib_BC_Fluxes_GSI_Coupled, Pyrolysis_Gas).
  type :: coupled_wall_t
    real(R8), allocatable :: pyrolysis_gas(:)
    character(len=llen)   :: pyrolysis_gas_file    ! the file in INPUT/ ('none': pyrolysis-gas)
    real(R8), allocatable :: pyrolysis_gas_T(:)    ! its temperatures [K], strictly increasing
    real(R8), allocatable :: pyrolysis_gas_y(:,:)  ! its mass fractions (nsc, rows)
  end type coupled_wall_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!! OTHER TYPES !!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!

  !! ------------------------------------------------------
  !! Basic  -----------------------------------------------
  !! ------------------------------------------------------
  type :: basic_t
    character(len=llen) :: warning_message
    character(len=llen) :: error_message
    character(len=llen) :: description
    ! USER-DEFINED INPUTS
    ! ...
    ! Useful variables
    ! ...
  end type basic_t
  !! ------------------------------------------------------
  !! ------------------------------------------------------


  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  !!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!!
  type(simulation_parameters_t), public :: obj_sim_param
  type(io_t), public                    :: obj_io
  ! The value of atomic-output when input.ini does not give it: a program that runs MOSE (hydra) sets it before the set-up
  character(len=8), public              :: MOSE_atomic_default = 'true'
  type(io_probes_t), allocatable, public:: obj_io_probes(:)
  type(io_bc_t), public                 :: obj_io_bc
  type(time_scheme_t), public           :: obj_time_scheme
  type(irs_t), public                   :: obj_irs
  type(prec_t), public                  :: obj_prec
  type(space_scheme_t), public          :: obj_space_scheme
  type(riemann_t), public               :: obj_riemann
  type(shock_detector_t), public        :: obj_shock_detector
  type(multigrid_t), public             :: obj_multigrid
  type(multirate_t), public             :: obj_multirate
  type(chemistry_t), public             :: obj_chemistry
  type(soot_t), public                  :: obj_soot
  type(rans_t), public                  :: obj_rans
  type(rot_t),  public                  :: obj_rot
  type(coupled_wall_t), public          :: obj_coupled_wall
  type(basic_t), public                 :: obj_thermo
  type(basic_t), public                 :: obj_transport
  !! ------------------------------------------------------
  !! ------------------------------------------------------

end module MOSE_Config_Types_m