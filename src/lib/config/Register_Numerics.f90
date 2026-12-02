module MOSE_Read_Numerics
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Config_Types_m
  use MOSE_Input_Registry
  
  implicit none
  private
  public :: Register_Numerics

contains

  subroutine Register_Numerics (nmgl)
    use MOSE_Parameters_m
    use IR_precision
    implicit none
    ! Local
    integer, intent(in) :: nmgl
    character(len=llen) :: section

    section = trim(codename)//'-Numerics'

    !! ------------------------------------------------------
    !! Time Scheme ------------------------------------------
    !! ------------------------------------------------------
    obj_time_scheme%warning_message = 'none'
    obj_time_scheme%error_message   = 'none'
    obj_time_scheme%description     = 'none'

    ! Solver-type
    call reg%add( trim(section), 'time-scheme', obj_time_scheme%solver_type, 'euler', 'Time integration solver', 'euler, RK2, RK3', .true., KEY_FIXED )

    ! Stability coefficients and related options
    call reg%add( trim(section), 'cfl', obj_time_scheme%cfl, '0.5', &
                  'CFL number of the convective spectral radii, summed over the directions (RK2 <= 1, RK3 <= 1.17; at most 1 with the multirate integrator)', &
                  '> 0', .true., KEY_TAKEN )
    call reg%add( trim(section), 'vnn', obj_time_scheme%vnn, '0.3', &
                  'Diffusion number of the largest diffusivity, summed over the directions (RK2 <= 0.5, RK3 <= 0.62; at most 0.5 with the multirate integrator)', &
                  '> 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'cfl-rise-threshold', obj_time_scheme%rampa_cfl_iter, '0', 'CFL rise threshold', '>= 0', .false., KEY_TAKEN )

    ! Time-accurate switch
    call reg%add( trim(section), 'time-accurate', obj_time_scheme%time_accurate, '.false.', 'Time accurate switch', 'logical', .true., KEY_FIXED )

    ! New state
    call reg%add( trim(section), 'integration-variables', obj_time_scheme%integration_variables, 'cons', &
          'Integration variables: cons, prim (linearised primitive update) or prec (Weiss-Smith '// &
          'preconditioning; steady runs, with HLLC-PC)', 'cons, prim, prec', .false., KEY_FIXED )


    ! Implicit residual smoothing --------------------------
    obj_irs%description     = 'none'
    obj_irs%warning_message = 'none'
    obj_irs%error_message   = 'none'
    call reg%add( trim(section), 'irs', obj_irs%requested, '.false.', &
          'Implicit Residual Smoothing (steady runs only; a run started without it cannot switch it on)', 'logical', .false., KEY_TAKEN )
    call reg%add( trim(section), 'irs-beta', obj_irs%beta, '0.0', &
          'IRS beta parameter (> 0 also enables IRS; steady runs only)', '>= 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'irs-variables', obj_irs%variables, 'flow', &
          'Residuals smoothed by IRS: flow (species, momentum, energy) or all (also the RANS, '// &
          'soot and passive-scalar equations; for Spalart-Allmaras: the k-omega models diverge with all)', 'flow, all', .false., KEY_TAKEN )

    ! Preconditioning controls (used when integration-variables = prec)
    obj_prec%description     = 'none'
    obj_prec%warning_message = 'none'
    obj_prec%error_message   = 'none'
    obj_prec%enabled         = .false.
    call reg%add( trim(section), 'preconditioning-Uref', obj_prec%Ur_ref, '0.0', &
          'Uniform Ur [m/s], a where the flow speed exceeds it, no viscous floor; 0: not used', '>= 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'preconditioning-Mach', obj_prec%Mach_target, '0.0', &
          'Ur that gives this preconditioned Mach number, a where the flow is faster; 0: not used', '>= 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'preconditioning-eps-min', obj_prec%eps_min, '0.05', &
          'Floor of Ur as a fraction of a: keep it below the Mach number of the flow (about M/10)', 'in (0, 1)', .false., KEY_TAKEN )
    call reg%add( trim(section), 'preconditioning-Ur-min', obj_prec%Ur_min, '0.0', &
          'Floor on Ur [m/s], in every mode', '>= 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'preconditioning-Ur-factor', obj_prec%Ur_factor, '1.0', &
          'Ur = factor times the flow speed in the default (Weiss-Smith) mode', '> 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'preconditioning-Ur-smooth', obj_prec%n_smooth_Ur, '0', &
          'Passes of max-smoothing of Ur over the face neighbours', '>= 0', .false., KEY_TAKEN )

    !! ------------------------------------------------------
    !! ------------------------------------------------------


    !! ------------------------------------------------------
    !! Space Scheme ------------------------------------------
    !! ------------------------------------------------------

    ! Space Discretization ---------------------------------
    obj_space_scheme%description     = 'none'
    obj_space_scheme%warning_message = 'none'
    obj_space_scheme%error_message   = 'none'
    call reg%add( trim(section), 'space-reconstruction', obj_space_scheme%space_reconstruction, '', 'Space reconstruction method', 'MUSCL, first-order', .true., KEY_FIXED )
    call reg%add( trim(section), 'flux-limiter', obj_space_scheme%flux_limiter, '', &
          'Flux limiter for MUSCL reconstruction (van Leer if omitted; ignored with first-order)', &
          'vanalbada, minmod, superbee, vanleer, mc', .false., KEY_FIXED )
    call reg%add( trim(section), 'diffusive-metric', obj_space_scheme%diffusive_metric, 'stencil', &
                  'Face metric of the viscous fluxes: stencil (exact for a linear field on any mesh) or mean (mean of the two cell metrics)', &
                  'stencil, mean', .false., KEY_FIXED )
    call reg%add( trim(section), 'cut-overlap-fill', obj_space_scheme%cut_overlap_fill, 'linear', &
                  'Fill of the ghost cells of the 105 faces of a cut-overlap mesh: linear (each donor taken at the ghost &
                  &cell with its limited least-squares gradient, exact for a linear field) or convex (the donors'' values)', &
                  'linear, convex', .false., KEY_FIXED )

    ! Shock Detector ---------------------------------------
    obj_shock_detector%warning_message = 'none'
    obj_shock_detector%error_message   = 'none'
    call reg%add( trim(section), 'shock-detector', obj_shock_detector%description, '', 'Shock detector method', 'Tramel, Chen', .false., KEY_FIXED )

    ! Riemann solver ---------------------------------------
    obj_riemann%description     = 'none'
    obj_riemann%warning_message = 'none'
    obj_riemann%error_message   = 'none'
    call reg%add( trim(section), 'riemann-solver', obj_riemann%description, 'HLLC', &
          'Riemann solver', 'HLLC, HLLC+Tramel, HLLC+Chen, HLLC-PC, HLLE, HLLE++, SLAU, SLAU2, LMRoe, MiczekRoe, AUSM+, AUSM+M, LLF, Rusanov, exact', .false., KEY_FIXED )
    call reg%add( trim(section), 'riemann-options-Mco', obj_riemann%Mco, '0.0', 'Low-Mach acoustic-dissipation cutoff Mach (floor)', '>= 0', .false., KEY_TAKEN )


    ! Multigrid levels --------------------------------------
    call Register_Multigrid_Levels(nmgl)

    ! Multirate (local time stepping) ----------------------
    call Register_Multirate()

    !! ------------------------------------------------------
    !! ------------------------------------------------------

  end subroutine Register_Numerics


  subroutine Register_Multirate()
    !> Keys of the multirate integrator (MOSE_Mod_Multirate), section [MOSE-Multirate].
    use MOSE_Config_Types_m
    use MOSE_Parameters_m
    implicit none
    character(len=llen) :: section

    section = trim(codename)//'-Multirate'

    obj_multirate%warning_message = 'none'
    obj_multirate%error_message   = 'none'
    obj_multirate%description     = 'none'

    call reg%add( trim(section), 'enabled', obj_multirate%enabled, '.false.', 'Multirate local time stepping: recursive &
      &Heun (SSP-RK2) with a level per cell, time-accurate runs only', 'logical', .false., KEY_FIXED )
    call reg%add( trim(section), 'max-level', obj_multirate%max_level, '10', &
      'Deepest multirate level allowed: the finest cells advance with H/2^L (fewer levels when the local steps span fewer octaves)', &
      'in [0, 50]', .false., KEY_FIXED )
    call reg%add( trim(section), 'safety', obj_multirate%safety, '2.0', &
      'Safety factor sigma: every cell advances with a sub-step of at most dtcap/sigma (dtcap = local CFL/VNN step)', &
      '>= 1', .false., KEY_FIXED )
    call reg%add( trim(section), 'macro-step-target', obj_multirate%macro_step_target, '0.0', &
      'Target macro step H [s]; 0 = set by the level map', &
      '>= 0', .false., KEY_FIXED )
    call reg%add( trim(section), 'levels', obj_multirate%levels, 'recompute', &
      'Level map: computed at the first macro step and kept (fixed) or recomputed from the local steps (recompute)', &
      'fixed, recompute', .false., KEY_FIXED )
    call reg%add( trim(section), 'recompute-every', obj_multirate%recompute_every, '1', &
      'Macro steps between two recomputations of the level map (levels = recompute)', '> 0', .false., KEY_FIXED )
    call reg%add( trim(section), 'fixed-macro-step', obj_multirate%fixed_macro_step, '0.0', 'Fixed macro step as a multiple &
      &of the dt_min of the first macro step; 0 = adaptive (verification runs)', '>= 0', .false., KEY_FIXED )
    call reg%add( trim(section), 'conservative-correction', obj_multirate%conservative_correction, '.true.', 'Conservative &
      &flux correction at the faces between levels (.false. only as a positive control)', 'logical', .false., KEY_FIXED )
    call reg%add( trim(section), 'trace', obj_multirate%trace, '.false.', 'Print the stage sequence, the level map and the &
      &halo lists of the first macro step (standard output)', 'logical', .false., KEY_FIXED )
    call reg%add( trim(section), 'nonlocal-cfl', obj_multirate%nonlocal_cfl, 'redo', &
      'Check of condition (4) of Gnedin et al. at every sub-step: off, count (counts only) or redo (a failing macro step is redone with finer levels or a smaller H)', &
      'off, count, redo', .false., KEY_FIXED )
    call reg%add( trim(section), 'interface-margin', obj_multirate%interface_margin, '.false.', &
      'Faces between levels: the coarse step stays within dtcap/kappa of the fine cell (always on with nonlocal-cfl = redo)', 'logical', .false., KEY_FIXED )
    call reg%add( trim(section), 'force-redo', obj_multirate%force_redo, '.false.', &
      'Test device: the first attempt of every macro step is rejected and redone; the results must not change', 'logical', .false., KEY_FIXED )
    call reg%add( trim(section), 'max-attempts', obj_multirate%max_attempts, '21', &
      'nonlocal-cfl = redo: most attempts of one macro step before the run stops', '>= 1', .false., KEY_FIXED )

  end subroutine Register_Multirate


  subroutine Register_Multigrid_Levels(nmgl)
    use MOSE_Config_Types_m
    use MOSE_Parameters_m
    use IR_precision
    implicit none
    integer, intent(in) :: nmgl
    integer :: m
    character(len=llen) :: option, section

    ! Allocate iteration threshold array for each level
    obj_multigrid%MGL = max(nmgl, 1)
    allocate( obj_multigrid%iter_threshold(obj_multigrid%MGL) )
    obj_multigrid%iter_threshold = 0

    ! Register per-level iteration parameters (level-2-iter, level-3-iter, ...)
    if (.not. obj_sim_param%HYDRA_MG) then 
      do m = 1, obj_multigrid%MGL
        write(option,'(A5,I0,A5)') 'level', m, '-iter'
        call reg%add( trim(codename)//'-Multigrid', trim(option), obj_multigrid%iter_threshold(m), '0', 'Iterations for multigrid level '//trim(str(.true.,m)), '>= 0', .false., KEY_TAKEN )
      enddo
      call reg%add( trim(codename)//'-Multigrid', 'prolongated-diter', obj_multigrid%prolongated_diter, '0', &
        'Coarse levels: least iterations between two writes of field/wall-prolongated; the end of a level always writes them (0 = every field write)', '>= 0', .false., KEY_TAKEN )
    else
      do m = 1, obj_multigrid%MGL
        write(option,'(A5,I0,A5)') 'level', m, '-iter'
        call reg%add( 'HYDRA-Multigrid', trim(option), obj_multigrid%iter_threshold(m), '0', 'Iterations for multigrid level '//trim(str(.true.,m)), '>= 0', .false., KEY_TAKEN )
      enddo
      call reg%add( 'HYDRA-Multigrid', 'prolongated-diter', obj_multigrid%prolongated_diter, '0', &
        'Coarse levels: least iterations between two writes of field/wall-prolongated; the end of a level always writes them (0 = every field write)', '>= 0', .false., KEY_TAKEN )
    endif

    ! Multigrid FAS cycle -------
    obj_multigrid%description     = 'none'
    obj_multigrid%error_message   = 'none'
    obj_multigrid%cycle             = 'none'
    ! Defaults of the cycle: two smoothing iterations before the coarse-grid visit, none after, the restricted residual
    ! in full and half the prolongated correction
    obj_multigrid%pre_iter          = 2
    obj_multigrid%post_iter         = 0
    obj_multigrid%coarse_iter       = 1
    obj_multigrid%damp_restriction  = 1d0
    obj_multigrid%damp_prolongation = 0.5d0
    obj_multigrid%cycle_start       = 0
    obj_multigrid%cycle_turbulence  = .false.
    obj_multigrid%cycle_turbulence_start = 0
    section = trim(codename)//'-Multigrid'
    ! Under hydra the schedule is [HYDRA-Multigrid]'s; with its coupled cycle (HYDRA_FAS) only the keys below
    if (obj_sim_param%HYDRA_MG) then
      if (obj_sim_param%HYDRA_FAS) call Register_Cycle_Own_Keys ()
      return
    endif
    call reg%add( trim(section), 'cycle', obj_multigrid%cycle, 'none', &
      'FAS cycle on the levels below the running one: none = grid sequencing only, v, w (steady runs without '// &
      'chemistry; a run started without it cannot switch it on)', 'none, v, w', .false., KEY_TAKEN )
    call reg%add( trim(section), 'pre-iter', obj_multigrid%pre_iter, '2', &
      'FAS: smoothing iterations on a level before its coarse-grid visit', '>= 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'post-iter', obj_multigrid%post_iter, '0', &
      'FAS: smoothing iterations on a level after the coarse-grid correction', '>= 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'coarse-iter', obj_multigrid%coarse_iter, '1', &
      'FAS: smoothing iterations on the coarsest level of a cycle', '> 0', .false., KEY_TAKEN )
    call reg%add( trim(section), 'cycle-start', obj_multigrid%cycle_start, '0', &
      'FAS: iteration of the running level from which the cycle acts; before it the level iterates as in grid '// &
      'sequencing (0: from the first iteration)', '>= 0', .false., KEY_TAKEN )
    call Register_Cycle_Own_Keys ()

  contains

    !> The keys of a cycle that stay MOSE's under hydra's coupled cycle
    subroutine Register_Cycle_Own_Keys ()
      call reg%add( trim(section), 'damp-restriction', obj_multigrid%damp_restriction, '1.0', &
        'FAS: factor of the restricted residual in the forcing term of a cycle', 'in (0, 1]', .false., KEY_TAKEN )
      call reg%add( trim(section), 'damp-prolongation', obj_multigrid%damp_prolongation, '0.5', &
        'FAS: factor of the prolongated coarse-grid correction of a cycle', 'in (0, 1]', .false., KEY_TAKEN )
      call reg%add( trim(section), 'cycle-turbulence', obj_multigrid%cycle_turbulence, '.false.', &
        'FAS: the equations of a one- or two-equation RANS model also on the coarse levels of a cycle, with forcing term '// &
        'and correction (.false.: frozen at the restricted state)', 'logical', .false., KEY_TAKEN )
      call reg%add( trim(section), 'cycle-turbulence-start', obj_multigrid%cycle_turbulence_start, '0', &
        'FAS: iterations of the running level after cycle-start from which cycle-turbulence acts; before it the RANS '// &
        'equations stay frozen on the coarse levels (0: from the start of the cycle)', '>= 0', .false., KEY_TAKEN )
    end subroutine Register_Cycle_Own_Keys

  end subroutine Register_Multigrid_Levels  

end module MOSE_Read_Numerics