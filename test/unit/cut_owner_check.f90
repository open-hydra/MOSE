!> The owner's states at its pieces of a cut-overlap mesh (MOSE_Lib_Cut: Cut_Owner_Gradient, Cut_Reconstruct).
!>
!> Usage, in a case folder (input.ini, INPUT/): cut_owner_check. MOSE sets the case up as it does for a run (the ghost
!> cells filled from the state of the initial condition); then, for every owner's cell that holds pieces, the gradient
!> that the fluxes of its pieces take (Cut_Owner_Gradient, without the shock detector: beta = 1) and the state at each
!> of its pieces, at the centroid where the flux takes it (Cut_Reconstruct), as Cut_Piece_Fluxes computes them. Prints
!> the number of pieces and, over all of them, the least partial density, the least pressure and, with a turbulence
!> model, the least turbulence variable, and the least fraction of the cell's value of these variables. Exit status 0
!> when every state at a piece is finite and its partial densities, its pressure and the turbulence variables of a one-
!> or two-equation model are at least half the cell's value (less 1e-12 of it: the round-off of the reconstruction).
!> With the environment variable CUT_OWNER_TRACE = v (a species), also: the owner's cells where species v is at most
!> half the cell's value at a piece (where its factor acts), and the gradients of every owner's cell again with species v
!> made uniform in the owner's blocks: the velocity's and the pressure's must be the same, bit for bit (the factor of a
!> species scales its own slope only); exit status 0 then also requires at least one such cell.
program cut_owner_check
#if defined (_OPENMP)
  use omp_lib
#endif
  use iso_fortran_env,       only: R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use MOSE_Advanced_Types_m, only: MOSE_simulation_type, MOSE_domain_type
  use MOSE_Config_Types_m,   only: obj_sim_param
  use MOSE_Procedures_m,     only: MOSE_type
  use MOSE_Global_m,         only: nprim, nsc, np, nt, nrans, model
  use MOSE_Lib_Cut,          only: Cut_Owner_Gradient, Cut_Reconstruct
  use MOSE_Mod_MPI
  implicit none

  type :: grad_type
    real(R8), allocatable :: g(:,:,:)
  end type grad_type

  type(MOSE_type)                    :: MOSE
  type(MOSE_simulation_type), target :: simulation
  type(MOSE_domain_type), pointer    :: dom
  type(grad_type), allocatable       :: og(:)
  type(grad_type), allocatable       :: og2(:)
  integer  :: b, n, p, h(5), eo, m(3), npc, nbad, vt, st, nbite, nvp, ndiff
  real(R8) :: PH(64), gl(64,3), least(3), PC(64), frac, rmin
  real(R8), allocatable :: Psave(:,:,:,:)
  logical  :: turb, ok, chk(64)
  character(len=16) :: arg

  call mpi_init_env()
  obj_sim_param%nthreads = 1
#if defined (_OPENMP)
  !$omp parallel
  !$omp single
  obj_sim_param%nthreads = OMP_GET_NUM_THREADS()
  !$omp end single
  !$omp end parallel
#endif

  call MOSE%setup ( simulation )
  dom => simulation % domain(1)
  if ( .not. dom % cut % active ) then
    write(*,'(A)') ' cut_owner_check: the case is not a cut-overlap mesh'
    error stop 1
  end if
  if ( nprim > size(PH) ) then
    write(*,'(A)') ' cut_owner_check: more primitive variables than the program holds'
    error stop 1
  end if
  turb = model == 2 .and. nrans >= 1 .and. nrans <= 2
  ! the variables that stay at least half the cell's value at the pieces
  chk = .false.
  chk(1:nsc) = .true.
  chk(np) = .true.
  if ( turb ) chk(nt:nt+nrans-1) = .true.
  vt = 0
  call get_environment_variable ( 'CUT_OWNER_TRACE', arg, status = st )
  if ( st == 0 .and. len_trim(arg) > 0 ) read(arg, *) vt
  if ( vt < 0 .or. vt > nsc ) then
    write(*,'(A)') ' cut_owner_check: CUT_OWNER_TRACE is not a species'
    error stop 1
  end if

  ! the gradient of every owner's cell that holds pieces
  allocate ( og(dom % nb) )
  do b = 1, dom % nb
    if ( .not. allocated ( dom % cut % blk(b) % own ) ) cycle
    allocate ( og(b) % g(nprim, 3, size(dom % cut % blk(b) % own)) )
    do n = 1, size(dom % cut % blk(b) % own)
      m = dom % cut % blk(b) % own(n) % m(:,1)
      call Cut_Owner_Gradient ( dom % blk(b), m, dom % cut % blk(b) % own(n), 1.0_R8, gl(1:nprim,:) )
      og(b) % g(:,:,n) = gl(1:nprim,:)
    end do
  end do

  ! the owner's state at every piece
  npc = size(dom % cut % pc)
  nbad = 0
  least = huge(1.0_R8)
  frac = huge(1.0_R8)
  do p = 1, npc
    h = dom % cut % pc(p) % h
    eo = dom % cut % blk(h(1)) % own_at(h(2), h(3), h(4))
    PC(1:nprim) = dom % blk(h(1)) % P(:, h(2), h(3), h(4))
    PH(1:nprim) = Cut_Reconstruct ( PC(1:nprim), og(h(1)) % g(:,:,eo), dom % cut % blk(h(1)) % own(eo) % xc, &
                                    dom % cut % pc(p) % xp )
    least(1) = min ( least(1), minval ( PH(1:nsc) ) )
    least(2) = min ( least(2), PH(np) )
    if ( turb ) least(3) = min ( least(3), minval ( PH(nt:nt+nrans-1) ) )
    frac = min ( frac, minval ( PH(1:nprim) / PC(1:nprim), mask = chk(1:nprim) .and. PC(1:nprim) > 0.0_R8 ) )
    if ( .not. all ( ieee_is_finite ( PH(1:nprim) ) ) ) then
      nbad = nbad + 1
    else if ( any ( chk(1:nprim) .and. PH(1:nprim) < 0.5_R8 * PC(1:nprim) * ( 1.0_R8 - 1.0e-12_R8 ) ) ) then
      nbad = nbad + 1
    end if
  end do

  write(*,'(A,I0)') ' pieces: ', npc
  write(*,'(A,ES12.4)') ' least partial density at a piece: ', least(1)
  write(*,'(A,ES12.4)') ' least pressure at a piece:        ', least(2)
  if ( turb ) write(*,'(A,ES12.4)') ' least turbulence variable at a piece: ', least(3)
  write(*,'(A,F12.9)') ' least fraction of the cell''s value at a piece: ', frac
  write(*,'(A,I0)') ' pieces whose state is not finite or below half the cell''s value: ', nbad
  ok = npc > 0 .and. nbad == 0

  if ( vt > 0 ) then
    ! the owner's cells where species vt is at most half the cell's value at a piece
    nbite = 0
    nvp = 0
    do b = 1, dom % nb
      if ( .not. allocated ( dom % cut % blk(b) % own ) ) cycle
      do n = 1, size(dom % cut % blk(b) % own)
        m = dom % cut % blk(b) % own(n) % m(:,1)
        PC(1:nprim) = dom % blk(b) % P(:, m(1), m(2), m(3))
        if ( PC(vt) <= 0.0_R8 ) cycle
        rmin = huge(1.0_R8)
        do p = 1, npc
          if ( any ( dom % cut % pc(p) % h(1:4) /= [b, m] ) ) cycle
          PH(1:nprim) = Cut_Reconstruct ( PC(1:nprim), og(b) % g(:,:,n), dom % cut % blk(b) % own(n) % xc, &
                                          dom % cut % pc(p) % xp )
          rmin = min ( rmin, PH(vt) / PC(vt) )
        end do
        if ( rmin > 0.5_R8 * ( 1.0_R8 + 1.0e-10_R8 ) ) cycle
        nbite = nbite + 1
        if ( any ( og(b) % g(nsc+1:np,:,n) /= 0.0_R8 ) ) nvp = nvp + 1
      end do
    end do
    ! the gradients again with species vt uniform in each owner's block
    allocate ( og2(dom % nb) )
    ndiff = 0
    do b = 1, dom % nb
      if ( .not. allocated ( dom % cut % blk(b) % own ) ) cycle
      Psave = dom % blk(b) % P
      dom % blk(b) % P(vt,:,:,:) = maxval ( Psave(vt,:,:,:) )
      allocate ( og2(b) % g(nprim, 3, size(dom % cut % blk(b) % own)) )
      do n = 1, size(dom % cut % blk(b) % own)
        m = dom % cut % blk(b) % own(n) % m(:,1)
        call Cut_Owner_Gradient ( dom % blk(b), m, dom % cut % blk(b) % own(n), 1.0_R8, gl(1:nprim,:) )
        og2(b) % g(:,:,n) = gl(1:nprim,:)
        if ( any ( og2(b) % g(nsc+1:np,:,n) /= og(b) % g(nsc+1:np,:,n) ) ) ndiff = ndiff + 1
      end do
      dom % blk(b) % P = Psave
    end do
    write(*,'(A,I0,A,I0)') ' owner''s cells where species ', vt, ' is at most half the cell''s value at a piece: ', nbite
    write(*,'(A,I0)') ' of them with a velocity or pressure gradient: ', nvp
    write(*,'(A,I0)') ' owner''s cells whose velocity or pressure gradient changes with the species uniform: ', ndiff
    ok = ok .and. nbite > 0 .and. nvp > 0 .and. ndiff == 0
  end if
  if ( ok ) then
    write(*,'(A)') 'CutOwner: all checks passed'
  else
    write(*,'(A)') 'CutOwner: FAILED'
  end if
  call mpi_finalize_env()
  if ( .not. ok ) error stop 1

end program cut_owner_check
