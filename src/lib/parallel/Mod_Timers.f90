!>@brief Wall-clock instrumentation of the solver loop.
!> Every rank accumulates the time spent in one `Explicit_Step` and in its
!> multigrid cycle (`cycle` of `[MOSE-Multigrid]`), the time
!> blocked on the exchanges between the ranks (the wait for their messages and
!> the copy from the receive buffers, between `timer_comm_begin` and
!> `timer_comm_end`) and the time blocked on collectives (between
!> `timer_sync_begin` and `timer_sync_end`).
!> The accumulators are reduced over the ranks and reported every `timer-diter`
!> iterations (0 = off) and once at the end of the run. A run that turns it on
!> (`timer_xstart_enable`: the multirate integrator, on several ranks) also
!> accumulates the start of its exchanges (receives and sends posted, send
!> buffers filled, between `timer_xstart_begin` and `timer_xstart_end`), a part
!> of the work of the rank that the end-of-run summary gives on its own line.
!>
!> Times are reported as the **maximum** over the ranks, which is the critical
!> path and therefore what sets the time to solution; the spread between the
!> slowest and the mean rank is the load imbalance.
module MOSE_Mod_Timers
#ifdef USE_MPI
  use mpi
#endif
  use iso_fortran_env, only: R8 => real64, I8 => int64
  use iso_c_binding,   only: c_int, c_int64_t
  !$ use omp_lib, only: omp_get_thread_num, omp_get_num_threads, omp_get_max_threads, omp_get_dynamic

  implicit none
  private

  !> Reduced timings for one window of iterations.
  type :: stats_type
    real(R8) :: tmax = 0.0_R8       !< iteration time on the slowest rank
    real(R8) :: tmin = 0.0_R8       !< iteration time on the fastest rank
    real(R8) :: tavg = 0.0_R8       !< iteration time, mean over ranks
    real(R8) :: imbalance = 0.0_R8  !< (tmax-tavg)/tavg, %
    real(R8) :: commfrac = 0.0_R8   !< time blocked on the halo exchange, %
    real(R8) :: syncfrac = 0.0_R8   !< time blocked on collectives, %
    real(R8) :: wmax = 0.0_R8       !< compute time (iteration minus waits), max
    real(R8) :: wmin = 0.0_R8       !< compute time, min
    real(R8) :: wavg = 0.0_R8       !< compute time, mean
    real(R8) :: wspread = 0.0_R8    !< (wmax-wavg)/wavg, %
    real(R8) :: xstartfrac = 0.0_R8 !< start of the exchanges, part of the compute, %
    integer  :: rmax = 0            !< rank holding wmax
    integer  :: rmin = 0            !< rank holding wmin
  end type stats_type

  real(R8) :: t_iter_beg = 0.0_R8   !< start of the current iteration
  real(R8) :: t_cycle_beg = 0.0_R8  !< start of the current multigrid cycle
  real(R8) :: t_comm_beg = 0.0_R8   !< start of the current exchange wait
  real(R8) :: t_sync_beg = 0.0_R8   !< start of the current collective
  real(R8) :: t_iter_acc = 0.0_R8   !< iteration time since the last report
  real(R8) :: t_comm_acc = 0.0_R8   !< exchange wait since the last report
  real(R8) :: t_sync_acc = 0.0_R8   !< collective wait since the last report
  integer  :: n_iter_acc = 0        !< iterations since the last report

  real(R8) :: t_run_beg = 0.0_R8    !< start of the solver loop
  real(R8) :: t_run_iter = 0.0_R8   !< iteration time over the whole run
  real(R8) :: t_run_comm = 0.0_R8   !< exchange wait over the whole run
  real(R8) :: t_run_sync = 0.0_R8   !< collective wait over the whole run
  integer  :: n_run = 0             !< iterations over the whole run

  logical  :: xstart_on = .false.   !< the run times the start of its exchanges
  real(R8) :: t_xstart_beg = 0.0_R8 !< start of the current start of an exchange
  real(R8) :: t_run_xstart = 0.0_R8 !< start of the exchanges over the whole run

  ! Per-thread core-cycle counters (mose_cycles.c): parallel efficiency with the clock divided out
  interface
    subroutine mose_cyc_open_thread(slot) bind(C, name='mose_cyc_open_thread')
      import :: c_int
      integer(c_int), intent(inout) :: slot
    end subroutine mose_cyc_open_thread
    subroutine mose_cyc_count(n) bind(C, name='mose_cyc_count')
      import :: c_int
      integer(c_int), intent(out) :: n
    end subroutine mose_cyc_count
    subroutine mose_cyc_read_all(total) bind(C, name='mose_cyc_read_all')
      import :: c_int64_t
      integer(c_int64_t), intent(out) :: total
    end subroutine mose_cyc_read_all
  end interface
  logical     :: cyc_ok    = .false.  !< every thread of this rank's team carries a counter
  integer     :: cyc_team  = 1        !< team size the counters were opened for
  integer(I8) :: c_iter_beg  = 0_I8   !< counter at the start of the current iteration
  integer(I8) :: c_cycle_beg = 0_I8   !< counter at the start of the current multigrid cycle
  integer(I8) :: c_acc       = 0_I8   !< cycles of the timed iterations since the last report

  public :: timer_wtime
  public :: timer_run_begin, timer_summary
  public :: timer_iter_begin, timer_iter_end
  public :: timer_cycle_begin, timer_cycle_end
  public :: timer_comm_begin, timer_comm_end
  public :: timer_sync_begin, timer_sync_end
  public :: timer_xstart_enable, timer_xstart_begin, timer_xstart_end
  public :: timer_report

contains


  !> Wall-clock reading, in seconds. MPI_WTIME when available (monotonic and
  !> consistent across the ranks of a job), SYSTEM_CLOCK otherwise.
  real(R8) function timer_wtime()
#ifdef USE_MPI
    timer_wtime = MPI_WTIME()
#else
    integer(I8) :: count, rate
    call system_clock(count, rate)
    timer_wtime = real(count, R8) / real(rate, R8)
#endif
  end function timer_wtime


  !> Mark the start of the solver loop, i.e. the end of set-up.
  !> Clears the window accumulators as well as the run totals.
  subroutine timer_run_begin()
    t_run_beg  = timer_wtime()
    t_run_iter = 0.0_R8
    t_run_comm = 0.0_R8
    t_run_sync = 0.0_R8
    n_run      = 0
    t_run_xstart = 0.0_R8

    t_iter_acc = 0.0_R8
    t_comm_acc = 0.0_R8
    t_sync_acc = 0.0_R8
    n_iter_acc = 0

    ! One counter per thread of the team, keyed by thread number: the count is complete only if every later
    ! parallel region runs the same team (no dynamic teams, same maximum), checked again at every report
    block
      integer(c_int) :: slot, nc
      cyc_team = 1
      !$omp parallel private(slot)
      slot = 0_c_int
      !$ slot = int(omp_get_thread_num(), c_int)
      !$omp single
      !$ cyc_team = omp_get_num_threads()
      !$omp end single nowait
      call mose_cyc_open_thread(slot)
      !$omp end parallel
      call mose_cyc_count(nc)
      cyc_ok = (nc == cyc_team)
      c_acc = 0_I8
    end block
  end subroutine timer_run_begin


  !> Open the iteration timer. Call outside any OpenMP parallel region.
  subroutine timer_iter_begin()
    t_iter_beg = timer_wtime()
    if (cyc_ok) c_iter_beg = cyc_now()
  end subroutine timer_iter_begin


  !> Close the iteration timer and accumulate.
  subroutine timer_iter_end()
    real(R8) :: dt
    dt = timer_wtime() - t_iter_beg
    if (cyc_ok) c_acc = c_acc + (cyc_now() - c_iter_beg)
    t_iter_acc = t_iter_acc + dt
    t_run_iter = t_run_iter + dt
    n_iter_acc = n_iter_acc + 1
    n_run      = n_run + 1
  end subroutine timer_iter_end


  !> Open the multigrid-cycle timer, after `Explicit_Step`. Call outside any
  !> OpenMP parallel region.
  subroutine timer_cycle_begin()
    t_cycle_beg = timer_wtime()
    if (cyc_ok) c_cycle_beg = cyc_now()
  end subroutine timer_cycle_begin


  !> Close the multigrid-cycle timer and add its time to the iteration time,
  !> without counting one more iteration.
  subroutine timer_cycle_end()
    real(R8) :: dt
    dt = timer_wtime() - t_cycle_beg
    if (cyc_ok) c_acc = c_acc + (cyc_now() - c_cycle_beg)
    t_iter_acc = t_iter_acc + dt
    t_run_iter = t_run_iter + dt
  end subroutine timer_cycle_end


  !> Open the exchange-wait timer. Call from a single-threaded region only.
  subroutine timer_comm_begin()
    t_comm_beg = timer_wtime()
  end subroutine timer_comm_begin


  !> Close the exchange-wait timer and accumulate; dt, when present, returns the
  !> time just accumulated, for a caller that keeps its own record of it.
  subroutine timer_comm_end(dt)
    real(R8), intent(out), optional :: dt
    real(R8) :: d
    d = timer_wtime() - t_comm_beg
    t_comm_acc = t_comm_acc + d
    t_run_comm = t_run_comm + d
    if (present(dt)) dt = d
  end subroutine timer_comm_end


  !> Open the collective timer: the reduction of the local time steps
  !> (`Compute_dt`), the residual reduction and the control broadcasts of
  !> `Explicit_Step`, and in multirate runs the reductions of the macro step
  !> (MOSE_Mod_Multirate). These are synchronisation points, so a
  !> rank that finished its own work early blocks here — which is where load
  !> imbalance shows up when the halo exchange does not reveal it.
  subroutine timer_sync_begin()
    t_sync_beg = timer_wtime()
  end subroutine timer_sync_begin


  !> Close the collective timer and accumulate.
  subroutine timer_sync_end()
    real(R8) :: dt
    dt = timer_wtime() - t_sync_beg
    t_sync_acc = t_sync_acc + dt
    t_run_sync = t_run_sync + dt
  end subroutine timer_sync_end


  !> After this call the run times the start of its exchanges, and the end-of-run
  !> summary gives it. Every rank must call it, or none: the summary reduces
  !> that time over the ranks.
  subroutine timer_xstart_enable()
    xstart_on = .true.
  end subroutine timer_xstart_enable


  !> Open the timer of the start of an exchange (the receives and the sends
  !> posted, the send buffers filled). Call from a single-threaded region only.
  !> That time stays in the work of the rank: it is not part of the exchange
  !> wait nor of the collective wait.
  subroutine timer_xstart_begin()
    t_xstart_beg = timer_wtime()
  end subroutine timer_xstart_begin


  !> Close the timer of the start of an exchange and accumulate.
  subroutine timer_xstart_end()
    t_run_xstart = t_run_xstart + (timer_wtime() - t_xstart_beg)
  end subroutine timer_xstart_end


  !> Reduce the accumulators over the ranks. Collective: every rank must call
  !> it on the same iteration, with t_xstart present on every rank or on none.
  function reduce_times(t_iter, t_comm, t_sync, n, t_xstart) result(s)
    use MOSE_Mod_MPI, only: mpi_size_, mpi_allreduce_sum_r8, &
                            mpi_allreduce_min_r8, mpi_allreduce_max_r8, &
                            mpi_gather_r8
    real(R8), intent(in) :: t_iter  !< iteration time on this rank
    real(R8), intent(in) :: t_comm  !< exchange wait on this rank
    real(R8), intent(in) :: t_sync  !< collective wait on this rank
    integer,  intent(in) :: n       !< iterations the times were accumulated over
    real(R8), intent(in), optional :: t_xstart  !< start of the exchanges on this rank, part of t_iter - t_comm - t_sync
    type(stats_type)     :: s
    ! Local
    real(R8) :: tsum, csum, ssum, xsum, t_work
    real(R8), allocatable :: work(:)
    integer  :: r, ni

    ni = max(n, 1)

    ! Time this rank spent on its own cells: everything not blocked waiting for
    ! a neighbour's halo or for a collective.
    t_work = t_iter - t_comm - t_sync

    call mpi_allreduce_max_r8(t_iter, s%tmax)
    call mpi_allreduce_min_r8(t_iter, s%tmin)
    call mpi_allreduce_sum_r8(t_iter, tsum)
    call mpi_allreduce_sum_r8(t_comm, csum)
    call mpi_allreduce_sum_r8(t_sync, ssum)

    allocate(work(max(mpi_size_, 1)))
    work = 0.0_R8
    call mpi_gather_r8(t_work, work)

    s%tavg = tsum / real(mpi_size_, R8)
    if (s%tavg > 0.0_R8) s%imbalance = (s%tmax - s%tavg) / s%tavg * 100.0_R8
    if (tsum   > 0.0_R8) s%commfrac  = csum / tsum * 100.0_R8
    if (tsum   > 0.0_R8) s%syncfrac  = ssum / tsum * 100.0_R8
    if (present(t_xstart)) then
      call mpi_allreduce_sum_r8(t_xstart, xsum)
      if (tsum > 0.0_R8) s%xstartfrac = xsum / tsum * 100.0_R8
    end if

    s%wmin = work(1); s%wmax = work(1)
    do r = 1, mpi_size_
      if (work(r) > s%wmax) then; s%wmax = work(r); s%rmax = r - 1; end if
      if (work(r) < s%wmin) then; s%wmin = work(r); s%rmin = r - 1; end if
      s%wavg = s%wavg + work(r)
    end do
    s%wavg = s%wavg / real(mpi_size_, R8)
    if (s%wavg > 0.0_R8) s%wspread = (s%wmax - s%wavg) / s%wavg * 100.0_R8

    deallocate(work)

    ! Per-iteration figures
    s%tmax = s%tmax / real(ni, R8); s%tmin = s%tmin / real(ni, R8)
    s%tavg = s%tavg / real(ni, R8)
    s%wmax = s%wmax / real(ni, R8); s%wmin = s%wmin / real(ni, R8)
    s%wavg = s%wavg / real(ni, R8)

  end function reduce_times


  !> Report the current window and reset it. Collective.
  subroutine timer_report(level, iter)
    use MOSE_Mod_MPI, only: mpi_is_root, mpi_size_, mpi_allreduce_sum_r8, mpi_allreduce_min_r8
    integer, intent(in) :: level   !< multigrid level the iterations were run on
    integer, intent(in) :: iter    !< iteration counter on that level
    ! Local
    type(stats_type) :: s
    real(R8)    :: cyc_loc, cyc_iter, ghz, full_loc, full_all
    integer     :: ncyc

    s = reduce_times(t_iter_acc, t_comm_acc, t_sync_acc, n_iter_acc)

    ! core-cycles of the iterations of this window (the same intervals as wall/iter), summed over every thread of
    ! every rank; reported only if every rank counted every thread of its team
    full_loc = 0.0_R8
    if (cyc_ok .and. same_team()) full_loc = 1.0_R8
    call mpi_allreduce_min_r8(full_loc, full_all)
    cyc_loc = real(c_acc, R8)
    call mpi_allreduce_sum_r8(cyc_loc, cyc_iter)
    cyc_iter = cyc_iter / real(max(n_iter_acc, 1), R8)
    call mose_cyc_count(ncyc)
    ghz = 0.0_R8
    if (s%tmax > 0.0_R8) ghz = cyc_iter / s%tmax / 1.0e9_R8
    c_acc = 0_I8

    if (mpi_is_root) then
      write(*,'(A,I0,A,I0,A,I0,A,ES11.4,A,ES11.4,A,ES11.4,A,F7.1,A,F7.1,A,F7.1,A)') &
        ' MOSE Timing | Level ', level, ' | Iter ', iter, ' | ', &
        max(n_iter_acc, 1), ' iters | wall/iter ', s%tmax, &
        ' s | rank min ', s%tmin, ' avg ', s%tavg, &
        ' | imbalance ', s%imbalance, &
        ' % | exchange wait ', s%commfrac, &
        ' % | collective wait ', s%syncfrac, ' %'

      if (mpi_size_ > 1) &
        write(*,'(A,ES11.4,A,I0,A,ES11.4,A,I0,A,ES11.4,A,F7.1,A)') &
          ' MOSE Ranks  | compute/iter max ', s%wmax, &
          ' s (rank ', s%rmax, ') | min ', s%wmin, &
          ' s (rank ', s%rmin, ') | mean ', s%wavg, &
          ' s | spread ', s%wspread, ' %'

      ! only where the kernel lets every thread of every rank count its own cycles
      if (full_all > 0.5_R8) write(*,'(A,I0,A,ES11.4,A,F9.2,A,I0)') &
        ' MOSE Cycles | Iter ', iter, ' | core-cycles/iter ', cyc_iter, &
        ' | aggregate ', ghz, ' GHz | rank0 threads counted ', ncyc
    end if

    t_iter_acc = 0.0_R8
    t_comm_acc = 0.0_R8
    t_sync_acc = 0.0_R8
    n_iter_acc = 0

  end subroutine timer_report


  !> End-of-run timing summary. Collective, so every rank must call it.
  !> `Solver` is the time inside the iteration loop and is the figure to quote
  !> when timing the code; `Elapsed` adds what is spent between iterations,
  !> which is dominated by solution output.
  subroutine timer_summary()
    use MOSE_Mod_MPI, only: mpi_is_root, mpi_size_, mpi_allreduce_max_r8
    ! Local
    type(stats_type) :: s
    real(R8) :: elapsed

    ! Both figures are taken on the critical path, i.e. the slowest rank
    call mpi_allreduce_max_r8(timer_wtime() - t_run_beg, elapsed)
    if (xstart_on) then
      s = reduce_times(t_run_iter, t_run_comm, t_run_sync, n_run, t_run_xstart)
    else
      s = reduce_times(t_run_iter, t_run_comm, t_run_sync, n_run)
    end if

    if (mpi_is_root) then
      write(*,*)
      write(*,'(A)') ' ========================================================================================='
      write(*,'(A)') ' Timing'
      write(*,'(A)') ' ========================================================================================='
      write(*,'(A,T35,I0)')          '   Iterations', n_run
      write(*,'(A,T35,ES12.5,A)')    '   Solver', s%tmax * real(max(n_run,1), R8), ' s'
      write(*,'(A,T35,ES12.5,A)')    '   Solver per iteration', s%tmax, ' s'
      write(*,'(A,T35,ES12.5,A)')    '   Elapsed', elapsed, ' s'
      if (mpi_size_ > 1) then
        write(*,'(A,T35,F7.1,A)')    '   Load imbalance', s%imbalance, ' %'
        write(*,'(A,T35,F7.1,A)')    '   Exchange wait', s%commfrac, ' %'
        write(*,'(A,T35,F7.1,A)')    '   Collective wait', s%syncfrac, ' %'
        write(*,'(A,T35,F7.1,A)')    '   Compute spread over ranks', s%wspread, ' %'
        ! the start of the exchanges is part of the compute above, not of the exchange wait
        if (xstart_on) write(*,'(A,T35,F7.1,A)') '   Exchange start', s%xstartfrac, ' %'
      end if
      write(*,'(A)') ' ========================================================================================='
    end if

  end subroutine timer_summary


  !> Cycles of this rank's counted threads since they were opened.
  function cyc_now() result(c)
    integer(I8) :: c
    integer(c_int64_t) :: craw
    call mose_cyc_read_all(craw)
    c = int(craw, I8)
  end function cyc_now


  !> The current parallel regions run the team the counters were opened for.
  logical function same_team()
    same_team = .true.
    !$ same_team = (.not. omp_get_dynamic()) .and. (omp_get_max_threads() == cyc_team)
  end function same_team

end module MOSE_Mod_Timers
