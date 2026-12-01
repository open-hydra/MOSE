module MOSE_Mod_Explicit
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Explicit_Step, Assemble_Residual, Smoothing_Step
  public :: Shared_Step_Begin, Shared_Step_Stage, Shared_Step_End

  ! Stage k of the Runge-Kutta scheme with n_RK stages (coefficients in Lib_RK.f90) evaluates the residual of an
  ! approximation of the solution at t^n + RKtheta(n_RK,k)*dt: forward Euler 0; Heun 0, 1; SSP RK3 0, 1, 1/2.
  real(R8), parameter :: RKtheta(3,3) = reshape([ 0._R8, 0._R8,  0._R8, &
                                                  0._R8, 1._R8,  0._R8, &
                                                  0._R8, 1._R8, 0.5_R8 ], shape(RKtheta), order=[2,1])

  !> The time at the start of the step a coupler drives stage by stage (Shared_Step_*)
  real(R8) :: shared_t0 = 0._R8

contains

  subroutine Explicit_Step ( domain, External_Function )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    use MOSE_Global_m
    use MOSE_Mod_dt,              only: Set_Global_dt, Compute_dt
    use MOSE_Mod_Newstate,        only: RK_Newstate
    use MOSE_Lib_Preconditioning, only: update_derived_variables
    use MOSE_Lib_Chemistry,       only: Chemistry_Newstate, Chemistry_Equilibrium, Chemistry_Failure_Reduce, &
                                        Chemistry_Failed, Chemistry_Failure_Stop
    use MOSE_Mod_MPI,             only: is_local_block
    use MOSE_Mod_Timers,          only: timer_iter_begin
    use MOSE_Mod_Multirate,       only: Multirate_Advance
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    external :: External_Function
    ! Local
    logical  :: accurate
    integer  :: i_rk, i_strang, b, level
    real(R8) :: time_old, time_new

    call timer_iter_begin()

    level = obj_multigrid%MG_level
    obj_multigrid%change_MG = .false.
    domain(level) % iter = domain(level) % iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    obj_sim_param%iter_general   = obj_sim_param%iter_general + 1

    accurate = obj_sim_param%HYDRA_time_accurate .or. obj_time_scheme%time_accurate
    time_old = domain(level) % time

    if (obj_multirate%enabled) then
      ! Multirate: one macro step of all levels (MOSE_Mod_Multirate); residual and controls as below
      call Multirate_Advance ( domain(level) )
    else

    if (obj_sim_param%HYDRA_time_accurate) then
      call Set_Global_dt ( domain(level) )
      domain(level) % time = domain(level) % time + domain(level) % dtglobal
    else
      domain(level) % dtglobal = 1d5
      call Compute_dt ( domain(level), obj_time_scheme%cfl, obj_time_scheme%vnn, obj_time_scheme%rampa_cfl_iter )  ! Compute local and minimum time step
      if ( obj_time_scheme%time_accurate ) then
        call Set_Global_dt ( domain(level) )  ! Time-accurate: apply global minimum time step
        domain(level) % time = domain(level) % time + domain(level) % dtglobal 
      endif
    endif
    time_new = domain(level) % time

    !$omp parallel
    strang: do i_strang = 1, obj_chemistry%N_strang ! Strang splitting: L = L_rk(dt/2) * L_chem(dt) * L_rk(dt/2)

      if (obj_chemistry%imodel == 2) then
        do b = 1, domain(level) % nb
          if (.not. is_local_block(b)) cycle                 ! the state of a block lives on the rank that owns it
          if (domain(level)%blk(b)%no_chem) cycle            ! exclude-blocks, as for the finite-rate chemistry below
          if ( allocated ( domain(level) % blk(b) % cut_class ) ) then
            call Chemistry_Equilibrium ( domain(level) % blk(b) % P, domain(level) % blk(b) % dim, &
                                         domain(level) % blk(b) % cut_class )
            cycle
          end if
          call Chemistry_Equilibrium ( domain(level) % blk(b) % P, domain(level) % blk(b) % dim )
        enddo
      end if

      call Copy_State ( domain(level) )

      rk: do i_rk = 1, obj_time_scheme%n_RK

        ! Time-dependent boundary data (BC 402, 410) read domain%time: during a stage of a time-accurate step it is
        ! the stage time t^n + (i_strang - 1 + theta) * strangcoeff * dt (Carpenter et al., ICASE Report 93-83)
        if (accurate) then
          !$omp single
          domain(level) % time = time_old + ( real(i_strang - 1, R8) + RKtheta(obj_time_scheme%n_RK, i_rk) ) &
                                          * obj_chemistry%strangcoeff * domain(level) % dtglobal
          !$omp end single
        endif

        call Assemble_Residual ( domain(level), External_Function ) ! Residual of the stage

        call RK_Newstate ( domain(level), i_rk )             ! State update
        call Update_Derived_Variables ( domain(level) )

      enddo rk

      ! Chemistry, only if i_strang=1 and N_strang=2
      if ( i_strang + obj_chemistry%N_strang == 3 ) then
        do b = 1, domain(level) % nb
          if (.not. is_local_block(b)) cycle
          if (domain(level)%blk(b)%no_chem) cycle
          if ( allocated ( domain(level) % blk(b) % cut_class ) ) then
            call Chemistry_Newstate ( domain(level) % blk(b) % P, domain(level) % blk(b) % dtlocal, &
                                      domain(level) % blk(b) % dim, b, domain(level) % blk(b) % cut_class )
            cycle
          end if
          call Chemistry_Newstate ( domain(level) % blk(b) % P, domain(level) % blk(b) % dtlocal, domain(level) % blk(b) % dim, b )
        enddo
        ! A failed integration in a cell of any rank ends the step here, on every thread and rank, before the fluxes of the
        ! second half step read the state of the cell: once every thread has integrated its cells, the primary thread takes
        ! the decision of all ranks (MPI calls from the primary thread only, MPI_THREAD_FUNNELED, as in Fill_Ghost_Cell), every
        ! thread reads it after the barrier and all leave the splitting loop together; the run stops after the parallel region
        !$omp barrier
        !$omp master
        call Chemistry_Failure_Reduce ()
        !$omp end master
        !$omp barrier
        if ( Chemistry_Failed () ) exit strang
      endif

    enddo strang
    !$omp end parallel
    domain(level) % time = time_new                          ! end of the step
    if ( Chemistry_Failed () ) call Chemistry_Failure_Stop ( level, obj_multigrid%MGL )

    endif

    call End_Of_Step ( domain, level, accurate )

  end subroutine Explicit_Step


  !> After the update of a step of level `level`: the residual monitor, the decision to go on, write or stop (TODO),
  !> and the wall-clock report. accurate: the step is one of physical time
  subroutine End_Of_Step ( domain, level, accurate )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    use MOSE_Global_m
    use MOSE_Mod_Diagnostic,      only: Compute_Residual, Compute_Residual_Cut
    use MOSE_Mod_MPI,             only: is_local_block, mpi_reduce_sum_r8_array, &
                                        mpi_is_root, mpi_bcast_logical, mpi_bcast_integer
    use MOSE_Mod_Timers,          only: timer_iter_end, timer_report, timer_sync_begin, timer_sync_end
    use MOSE_Mod_Multirate,       only: Multirate_Report, mr_output_landed
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: level
    logical, intent(in) :: accurate
    ! Local
    logical  :: endsim, iosim, endmg
    integer  :: b
    real(R8) :: average(nres)
    real(R8), allocatable :: res_block(:,:)   ! residual sums over the cells of each block

    ! Save residuals
    if ( (obj_sim_param%iter_from_call == 1) .or. (mod (domain(level) % iter, obj_io%res_diter) == 0) ) then
      ! Sums in a fixed order, the same for any number of threads and ranks: over the cells of each block
      ! (Compute_Residual), then over the blocks in turn on the root; each column of res_block comes from the one rank that
      ! holds the block, so its sum over the ranks is exact
      obj_sim_param%residuotot = 0.d0
      allocate ( res_block(nres, domain(level)%nb) )
      res_block = 0.d0
      do b = 1, domain(level) % nb
        if (.not. is_local_block(b)) cycle
        if ( allocated ( domain(level)%blk(b)%cut_class ) ) then
          call Compute_Residual_Cut ( new=domain(level)%blk(b)%P, old=domain(level)%blk(b)%PO, &
                                      n=domain(level)%blk(b)%dim, cls=domain(level)%blk(b)%cut_class, &
                                      total=res_block(:,b) )
          cycle
        end if
        call Compute_Residual ( new=domain(level)%blk(b)%P, &
                                old=domain(level)%blk(b)%PO, &
                                dt=domain(level)%blk(b)%dtlocal, &
                                n=domain(level)%blk(b)%dim, &
                                average=average, &
                                total=res_block(:,b) )
      enddo
      call timer_sync_begin()
      call mpi_reduce_sum_r8_array(res_block, nres*domain(level)%nb)
      call timer_sync_end()
      if (mpi_is_root) then
        do b = 1, domain(level) % nb
          obj_sim_param%residuotot = obj_sim_param%residuotot + res_block(:,b)
        enddo
        obj_sim_param%residuotot = sqrt ( obj_sim_param%residuotot ) ! L2 norm time derivative
      endif
      deallocate ( res_block )
      ! The unit of res-threshold: the density residual of the first iteration of the run (of the grid level), or that of
      ! the uninterrupted run, read with the restart solution (MOSE_Wrap_Setup)
      if ( obj_sim_param%iter_from_call == 1 ) then
        if ( mpi_is_root .and. .not. obj_sim_param%res_restored ) obj_sim_param%res_reference = obj_sim_param%residuotot(1)
        obj_sim_param%res_restored = .false.
      endif
    endif

    ! Determine simulation control flags on root, then broadcast to all ranks
    if (mpi_is_root) then
      endsim = .false.
      endmg  = .false.
      ! res-threshold is a convergence test of steady runs: the change per iteration does not end a time-accurate run.
      ! A steady run ends when its density residual has fallen by res-threshold from the first iteration.
      if (level == 1) then
        endsim = ( obj_sim_param%iter_from_call >= domain(1) % itermax ) &
            .or. ( .not. accurate .and. &
                   obj_sim_param%residuotot(1) <= obj_sim_param%res_threshold * obj_sim_param%res_reference ) &
            .or. ( domain(1) % time >= obj_sim_param%time_threshold )
      else
        endmg = ( obj_sim_param%iter_from_call >= domain(level) % itermax ) &
           .or. ( .not. accurate .and. &
                  obj_sim_param%residuotot(1) <= obj_sim_param%res_threshold * obj_sim_param%res_reference ) &
           .or. ( domain(level) % time >= obj_sim_param%time_threshold )
      endif

      if (obj_multirate%enabled) then
        ! multirate: the time-based solution is written at the macro step that landed on t_k = k*sol-dtime
        iosim = ( mod (domain(level) % iter, obj_io%sol_diter) == 0) .or. mr_output_landed
      else
        iosim = ( mod (domain(level) % iter, obj_io%sol_diter) == 0) &
           .or. ( domain(level) % time >= obj_sim_param%time_from_call + obj_io%sol_dtime )
      endif

      if ( endsim ) then
        obj_sim_param%TODO = 3
      elseif ( iosim .or. endmg ) then
        obj_sim_param%TODO = 2
        if (endmg .and. obj_multigrid%MGL > 1) then
          obj_multigrid%change_MG = .true.
        endif
      else
        obj_sim_param%TODO = 1
      endif
    end if

    ! Broadcast simulation control from root to all ranks
    call timer_sync_begin()
    call mpi_bcast_integer(obj_sim_param%TODO)
    call mpi_bcast_logical(obj_multigrid%change_MG)
    call timer_sync_end()
    ! multirate: the lines of the whole run (largest ratios, certificate, redo, times per level), when the run ends
    if (obj_multirate%enabled .and. obj_sim_param%TODO == 3) call Multirate_Report ()

    ! Wall-clock report (collective: every rank runs the same iteration counter)
    call timer_iter_end()
    if ( obj_io%timer_diter > 0 ) then
      if ( mod (domain(level) % iter, obj_io%timer_diter) == 0 ) &
        call timer_report ( level, domain(level) % iter )
    endif

  end subroutine End_Of_Step



  ! ---------------------------------------------------------------------------------------------------------------------
  !  A step of physical time that a coupler drives stage by stage, interleaving the stages of another solver: the stages
  !  of Explicit_Step, one call each, so that before each stage the coupler can hand MOSE what the other solver gives at
  !  that stage's state (a partitioned Runge-Kutta scheme). The coupler has set dtglobal; Strang chemistry and multirate
  !  are not supported (it checks). Begin, then Stage for i_rk = 1 .. n_RK, then End.
  ! ---------------------------------------------------------------------------------------------------------------------

  !> The start of the step: the iteration counted, the coupler's dtglobal in every cell, the state saved for the stages
  subroutine Shared_Step_Begin ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    use MOSE_Mod_dt,          only: Set_Global_dt
    use MOSE_Lib_Chemistry,   only: Chemistry_Equilibrium
    use MOSE_Mod_MPI,         only: is_local_block
    use MOSE_Mod_Timers,      only: timer_iter_begin
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    ! Local
    integer :: b, level

    call timer_iter_begin()

    level = obj_multigrid%MG_level
    obj_multigrid%change_MG = .false.
    domain(level) % iter = domain(level) % iter + 1
    obj_sim_param%iter_from_call = obj_sim_param%iter_from_call + 1
    obj_sim_param%iter_general   = obj_sim_param%iter_general + 1

    shared_t0 = domain(level) % time
    call Set_Global_dt ( domain(level) )

    ! in the parallel region, as in Explicit_Step: Chemistry_Equilibrium shares its cells among the threads (omp do)
    !$omp parallel
    if (obj_chemistry%imodel == 2) then
      do b = 1, domain(level) % nb
        if (.not. is_local_block(b)) cycle
        if (domain(level)%blk(b)%no_chem) cycle
        if ( allocated ( domain(level) % blk(b) % cut_class ) ) then
          call Chemistry_Equilibrium ( domain(level) % blk(b) % P, domain(level) % blk(b) % dim, &
                                       domain(level) % blk(b) % cut_class )
          cycle
        end if
        call Chemistry_Equilibrium ( domain(level) % blk(b) % P, domain(level) % blk(b) % dim )
      enddo
    end if
    call Copy_State ( domain(level) )
    !$omp end parallel

  end subroutine Shared_Step_Begin


  !> Stage i_rk of the step: the residual of the current state at the stage time, and the update
  subroutine Shared_Step_Stage ( domain, i_rk, External_Function )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    use MOSE_Mod_Newstate,        only: RK_Newstate
    use MOSE_Lib_Preconditioning, only: update_derived_variables
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    integer, intent(in) :: i_rk
    external :: External_Function
    ! Local
    integer :: level

    level = obj_multigrid%MG_level
    domain(level) % time = shared_t0 + RKtheta(obj_time_scheme%n_RK, i_rk) * domain(level) % dtglobal

    !$omp parallel
    call Assemble_Residual ( domain(level), External_Function )
    call RK_Newstate ( domain(level), i_rk )
    call Update_Derived_Variables ( domain(level) )
    !$omp end parallel

  end subroutine Shared_Step_Stage


  !> The end of the step: the time t0 + dtglobal, then the residual monitor and the controls of Explicit_Step
  subroutine Shared_Step_End ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    ! Local
    integer :: level

    level = obj_multigrid%MG_level
    domain(level) % time = shared_t0 + domain(level) % dtglobal
    call End_Of_Step ( domain, level, .true. )

  end subroutine Shared_Step_End


  !> Residual of the domain for its current state: fluxes, boundary fluxes and source terms. Call it inside a parallel
  !> region
  subroutine Assemble_Residual ( domain, External_Function )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    use MOSE_Global_m
    use MOSE_Lib_Ghost,           only: Fill_Ghost_Cell
    use MOSE_Mod_Fluxes,          only: Zero_Residuals, Internal_Fluxes, Zero_W_Residual, Zero_V_Residual, &
                                        Viscous_Variables
    use MOSE_Mod_BC_Fluxes,       only: BC_Fluxes
    use MOSE_Lib_RANS,            only: RANS_Source_Terms
    use MOSE_Mod_Soot,            only: Soot_Source_Terms
    use MOSE_Lib_SpalartShur,     only: Cell_Velocity_Gradient
    use MOSE_Lib_RotatingFrame,   only: RotatingFrame_Source_Terms
    use MOSE_Mod_Cut,             only: Cut_Band_Fluxes
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    external :: External_Function

    call Zero_Residuals ( domain )                       ! Zero residuals
    call Fill_Ghost_Cell ( domain )                      ! Fill ghost cells
    if (model>0) call Viscous_Variables ( domain )       ! Viscous variables of the cells, for the viscous fluxes
    call Internal_Fluxes ( domain )                      ! Convective and Diffusive fluxes
    if (domain % cut % active) call Cut_Band_Fluxes ( domain )  ! Cut-overlap mesh: the faces next to the cut
    call BC_Fluxes ( domain )                            ! Boundary fluxes

    call External_Function ( domain )                    ! External function (e.g. source terms)

    if (obj_rot%enabled) &
       call RotatingFrame_Source_Terms ( domain )        ! Coriolis and centrifugal source terms

    if (model==2) then
      ! The eddy viscosity of the reference velocity of the preconditioner (Update_Derived_Variables, after the state
      ! update) takes the velocity gradient of the cells of this state, with the ghost cells of this stage; the -RC models
      ! compute it with their sources
      if ( obj_prec%enabled .and. .not. obj_rans%SpalartShur ) call Cell_Velocity_Gradient ( domain )
      call RANS_Source_Terms ( domain )                  ! RHS of turbulence equations (the ghost cells of the fluxes)
    endif

    if (obj_soot%enabled) then
      call Soot_Source_Terms ( domain )                  ! RHS of soot equations
    end if

    if (freeze_w) call Zero_W_Residual ( domain )        ! Quasi-2D, symmetry k faces: w not integrated
    if (freeze_v) call Zero_V_Residual ( domain )        ! 1-D, symmetry j faces: v not integrated

  end subroutine Assemble_Residual


  !> One step of a coarse level of the multigrid cycle: the stages of Explicit_Step with the forcing term (Jameson 1983),
  !> without residual monitor or output. ramp scales the CFL and VNN numbers
  subroutine Smoothing_Step ( domain, ramp, External_Function )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m
    use MOSE_Mod_dt,              only: Compute_dt
    use MOSE_Mod_Newstate,        only: RK_Newstate
    use MOSE_Lib_Preconditioning, only: update_derived_variables
    use MOSE_Lib_Multigrid,       only: Add_FAS_Forcing
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    real(R8), intent(in) :: ramp
    external :: External_Function
    ! Local
    integer :: i_rk

    domain % dtglobal = 1d5
    call Compute_dt ( domain, obj_time_scheme%cfl * ramp, obj_time_scheme%vnn * ramp, 0 )

    !$omp parallel
    call Copy_State ( domain )

    do i_rk = 1, obj_time_scheme%n_RK
      call Assemble_Residual ( domain, External_Function ) ! Residual of the stage
      call Add_FAS_Forcing ( domain )                      ! Forcing term
      call RK_Newstate ( domain, i_rk )                    ! State update
      call Update_Derived_Variables ( domain )
    enddo
    !$omp end parallel

  end subroutine Smoothing_Step


  subroutine Copy_State ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Mod_MPI, only: is_local_block
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: i, j, k, b

    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle
      !$omp do collapse(3)
      do k = 1, domain % blk(b) % dim(3)
      do j = 1, domain % blk(b) % dim(2)
      do i = 1, domain % blk(b) % dim(1)
        
        domain % blk(b) % PO (:,i,j,k) = domain % blk(b) % P (:,i,j,k)
      
      enddo; enddo; enddo
      !$omp end do
    enddo

  end subroutine Copy_State

end module MOSE_Mod_Explicit