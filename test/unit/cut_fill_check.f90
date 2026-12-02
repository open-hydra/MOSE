!> Idempotence of the ghost fill of a cut-overlap mesh (MOSE_Lib_Ghost: Fill_Ghost_Cell).
!>
!> Usage, in a case folder (input.ini, INPUT/): cut_fill_check. MOSE sets the case up as it does for a run; then every
!> cell that the scheme advances (all but the retired cells) takes another state, smooth in the cell indices, the two
!> members of a group one state (the holder's), as after the update of a stage, while the ghost cells, the retired cells
!> and the tangential arrays of the connections (Pg) keep the fill of the set-up. The stage's fill (Fill_Ghost_Cell) runs
!> once, then at once again. Each fill takes the current state of its donors only, so the second changes nothing: the
!> program counts the ghost cells (outside 1..dim along at least one direction), the retired cells and the records whose
!> Pg differ (value by value) after the second fill from after the first, and the other cells (never written by a fill).
!> A fill that reads a cell before the fill that writes it, within one call (a record filled before the retired cells
!> that its fill reads), takes the previous state there in the first fill and the current one in the second: a count
!> above zero. The first fill must change at least one ghost cell and one retired cell (else the state was not moved and
!> the check sees nothing). It prints the boundary records filled after the retired cells (Mark_Late_Records): on a
!> retired cell, and the others (whose fill reads one). Then the reference velocity of the preconditioning of that state
!> (Update_Derived_Variables, smoothed twice over the face neighbours: the two members of a group have different
!> neighbours): the two members of every group must hold one value. Exit status 0 when every count of the second fill
!> is zero, the first changed ghost cells and retired cells and no other cell, and no group's members differ. On a mesh
!> with walls (301, 302) whose faces are planes, the wall distance of the turbulence model of every cut cell and group
!> member (MOSE_Mod_Cut: Open_Wall_Distance) against the distance from the nearest plane of a wall face of the point
!> where its state stands: relative miss at most 1e-12.
!>
!> With the argument linear (a case with cut-overlap-fill = linear, the default): every cell takes a field linear in
!> every stored row (the partial densities, the velocity, the pressure and the rows beyond it as MOSE stores them, rho
!> phi; the density linear too) at the position it stands for (Cut_Cell_Position: a cut cell at its centroid, both
!> members of a group at the group's), and the stage's fill runs once: every ghost cell of both layers of every 105
!> face, over the sum of its donors' weights, must hold the field at its position (domain % cut % xg), per row within
!> 1e-12 of the row's gradient times 1 m (the reader takes weights whose sum is 1 within 1e-12: without the division
!> the velocity row would miss by up to 80 times that).
!> Exit status 0 when it does and at least one 105 face was checked.
!>
!> With the argument composition (a case of two species or more, either fill): every cell takes a uniform velocity and
!> pressure and a composition curved in space (the first two partial densities 0.6 (1 + f) and 0.7 (1 - 0.6 f),
!> f = sin(pi x) sin(pi y) sin(pi z); the others 1e-3), so that the donors of a ghost cell disagree on it; the stage's
!> fill runs once: every ghost cell of both layers of every 105 face, over the sum of its donors' weights, must hold
!> that velocity and that pressure, within 1e-12 of them. A blend of the donors' conserved variables misses the
!> pressure there by the spread of their internal energies.
program cut_fill_check
#if defined (_OPENMP)
  use omp_lib
#endif
  use iso_fortran_env,       only: R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_nan
  use MOSE_Advanced_Types_m, only: MOSE_simulation_type, MOSE_domain_type
  use MOSE_Config_Types_m,   only: obj_sim_param
  use MOSE_Procedures_m,     only: MOSE_type
  use MOSE_Global_m,         only: nprim, nsc, nu, nv, nw, np
  use MOSE_Lib_Ghost,        only: Fill_Ghost_Cell
  use MOSE_Lib_Cut,          only: Cut_Holder
  use MOSE_Lib_Preconditioning, only: Update_Derived_Variables, obj_prec
  use MOSE_Lib_BC_Fluxes,    only: Face_Index
  use MOSE_Mod_MPI
  implicit none

  type :: field_type
    real(R8), allocatable :: P(:,:,:,:)
  end type field_type
  type :: pg_type
    real(R8), allocatable :: Pg(:,:)
  end type pg_type

  type(MOSE_type)                         :: MOSE
  type(MOSE_simulation_type), target      :: simulation
  type(MOSE_domain_type), pointer         :: dom
  type(field_type), allocatable           :: f0(:), f1(:)
  type(pg_type), allocatable              :: g0(:), g1(:)
  integer :: b, i, j, k, r, hb, hi, hj, hk, nlate, nlate_on
  integer :: ch1(3), ch2(3)   ! ghost cells, retired cells, other cells changed by the first and by the second fill
  integer :: pg1, pg2         ! records whose Pg changed
  integer :: g, nur           ! groups whose members hold different reference velocities
  integer :: c, nwd, dir, fi, fj, fk, a1, a2, a3, l3(3), u3(3), ff(3)
  real(R8) :: xs(3), xf(3), ye, wmiss
  real(R8) :: s1, s2, s3
  logical :: ok
  character(len=16) :: mode

  call mpi_init_env()
  obj_sim_param%nthreads = 1
#if defined (_OPENMP)
  !$omp parallel
  !$omp single
  obj_sim_param%nthreads = OMP_GET_NUM_THREADS()
  !$omp end single
  !$omp end parallel
#endif

  mode = ''
  if ( command_argument_count() > 0 ) call get_command_argument ( 1, mode )
  call MOSE%setup ( simulation )
  dom => simulation % domain(1)
  if ( .not. dom % cut % active ) then
    write(*,'(A)') ' cut_fill_check: the case is not a cut-overlap mesh'
    error stop 1
  end if
  if ( mode == 'linear' .or. mode == 'composition' ) then
    if ( mode == 'linear' ) call Linear_Ghosts ( ok )
    if ( mode == 'composition' ) call Composition_Ghosts ( ok )
    if ( ok ) then
      write(*,'(A)') 'CutFill: all checks passed'
    else
      write(*,'(A)') 'CutFill: FAILED'
    end if
    call mpi_finalize_env()
    if ( .not. ok ) error stop 1
    stop
  end if

  ! the records filled after the retired cells
  nlate = count ( dom % cut % late )
  nlate_on = 0
  do r = 1, dom % nbound
    if ( dom % cut % late(r) .and. Retired ( dom % bc(r) % b, dom % bc(r) % i, dom % bc(r) % j, dom % bc(r) % k ) ) &
      nlate_on = nlate_on + 1
  end do
  write(*,'(A,I0,A,I0,A,I0,A)') ' records filled after the retired cells: ', nlate, ' (on a retired cell ', nlate_on, &
    ', reading one ', nlate - nlate_on, ')'

  ! the state of a stage: every cell that the scheme advances moved, a group one state
  do b = 1, dom % nb
    do k = 1, dom % blk(b) % dim(3)
      do j = 1, dom % blk(b) % dim(2)
        do i = 1, dom % blk(b) % dim(1)
          if ( Retired ( b, i, j, k ) ) cycle
          s1 = sin ( 0.37_R8 * i + 0.61_R8 * j + 0.83_R8 * k + 0.29_R8 * b )
          s2 = cos ( 0.53_R8 * i - 0.41_R8 * j + 0.71_R8 * k )
          s3 = sin ( 0.23_R8 * i + 0.47_R8 * j - 0.59_R8 * k + 1.0_R8 )
          dom % blk(b) % P(1:nsc,i,j,k) = dom % blk(b) % P(1:nsc,i,j,k) * ( 1.0_R8 + 0.1_R8 * s1 )
          dom % blk(b) % P(nu:nw,i,j,k) = dom % blk(b) % P(nu:nw,i,j,k) + 5.0_R8 * [ s2, s3, s1 ]
          dom % blk(b) % P(np,i,j,k) = dom % blk(b) % P(np,i,j,k) * ( 1.0_R8 + 0.1_R8 * s2 )
          if ( nprim > np ) dom % blk(b) % P(np+1:nprim,i,j,k) = dom % blk(b) % P(np+1:nprim,i,j,k) * ( 1.0_R8 + 0.1_R8 * s3 )
        end do
      end do
    end do
  end do
  do b = 1, dom % nb
    do k = 1, dom % blk(b) % dim(3)
      do j = 1, dom % blk(b) % dim(2)
        do i = 1, dom % blk(b) % dim(1)
          call Cut_Holder ( dom, b, i, j, k, hb, hi, hj, hk )
          if ( hb < 1 .or. ( hb == b .and. hi == i .and. hj == j .and. hk == k ) ) cycle
          dom % blk(b) % P(:,i,j,k) = dom % blk(hb) % P(:,hi,hj,hk)
        end do
      end do
    end do
  end do

  allocate ( f0(dom % nb), f1(dom % nb), g0(dom % nbound), g1(dom % nbound) )
  call Keep ( f0, g0 )
  call Fill ( )
  call Keep ( f1, g1 )
  call Changed ( f0, g0, ch1, pg1 )
  call Fill ( )
  call Changed ( f1, g1, ch2, pg2 )

  write(*,'(A,I0,A,I0,A,I0,A,I0,A)') ' first fill:  changed ', ch1(1), ' ghost cells, ', ch1(2), ' retired cells, ', &
    ch1(3), ' other cells, the tangential arrays of ', pg1, ' records'
  write(*,'(A,I0,A,I0,A,I0,A,I0,A)') ' second fill: changed ', ch2(1), ' ghost cells, ', ch2(2), ' retired cells, ', &
    ch2(3), ' other cells, the tangential arrays of ', pg2, ' records'
  ok = all ( ch2 == 0 ) .and. pg2 == 0 .and. ch1(1) > 0 .and. ch1(2) > 0 .and. ch1(3) == 0

  ! the reference velocity of the preconditioning, smoothed twice over the face neighbours, inside a parallel region as
  ! in a stage: the two members of every group one value
  obj_prec % n_smooth_Ur = 2
  !$omp parallel
  call Update_Derived_Variables ( dom )
  !$omp end parallel
  nur = 0
  do g = 1, size ( dom % cut % grp )
    associate ( h => dom % cut % grp(g) % holder, p => dom % cut % grp(g) % partner )
      if ( dom % blk(h(1)) % Ur(h(2), h(3), h(4)) /= dom % blk(p(1)) % Ur(p(2), p(3), p(4)) ) nur = nur + 1
    end associate
  end do
  write(*,'(A,I0,A,I0,A)') ' reference velocity: the members of ', nur, ' of ', size ( dom % cut % grp ), &
    ' groups differ'
  ok = ok .and. nur == 0 .and. size ( dom % cut % grp ) > 0

  ! the wall distance of the cut cells and group members: against the distance of their state's point from the nearest
  ! plane of a wall face
  nwd = 0
  wmiss = 0.0_R8
  do c = 1, size ( dom % cut % cl )
    g = dom % cut % cl(c) % group
    if ( g > 0 ) then
      xs = dom % cut % grp(g) % xc
    else if ( dom % cut % cl(c) % class == 1 ) then
      xs = dom % cut % cl(c) % xc
    else
      cycle
    end if
    ye = huge ( 1.0_R8 )
    do r = 1, dom % nbound
      if ( dom % bc(r) % type /= 301 .and. dom % bc(r) % type /= 302 ) cycle
      b = dom % bc(r) % b
      call Face_Index ( dom % bc(r) % f, dir, dom % bc(r) % i, dom % bc(r) % j, dom % bc(r) % k, fi, fj, fk )
      l3 = [ dom % bc(r) % i - 1, dom % bc(r) % j - 1, dom % bc(r) % k - 1 ]
      u3 = [ dom % bc(r) % i, dom % bc(r) % j, dom % bc(r) % k ]
      ff = [ fi, fj, fk ]
      l3(dir) = ff(dir)
      u3(dir) = l3(dir)
      xf = 0.0_R8
      do a3 = l3(3), u3(3)
        do a2 = l3(2), u3(2)
          do a1 = l3(1), u3(1)
            xf = xf + 0.25_R8 * dom % blk(b) % node(a1,a2,a3) % c
          end do
        end do
      end do
      ye = min ( ye, abs ( dot_product ( xs - xf, dom % blk(b) % dir(dir) % f(fi,fj,fk) % n ) ) )
    end do
    if ( ye > 0.5_R8 * huge ( 1.0_R8 ) ) exit
    b = dom % cut % cl(c) % c(1)
    nwd = nwd + 1
    wmiss = max ( wmiss, abs ( dom % blk(b) % yn(dom % cut % cl(c) % c(2), dom % cut % cl(c) % c(3), &
                                                 dom % cut % cl(c) % c(4)) - ye ) / ye )
  end do
  if ( nwd > 0 ) then
    write(*,'(A,I0,A,ES10.3)') ' wall distance: cut cells and group members ', nwd, ', largest relative miss ', wmiss
    ok = ok .and. wmiss <= 1.0e-12_R8
  else
    write(*,'(A)') ' wall distance: no wall'
  end if
  if ( ok ) then
    write(*,'(A)') 'CutFill: all checks passed'
  else
    write(*,'(A)') 'CutFill: FAILED'
  end if
  call mpi_finalize_env()
  if ( .not. ok ) error stop 1

contains

  !> The cell (i1, j1, k1) of block b1 is a retired cell
  logical function Retired ( b1, i1, j1, k1 )
    integer, intent(in) :: b1, i1, j1, k1
    Retired = .false.
    if ( .not. allocated ( dom % blk(b1) % cut_class ) ) return
    if ( i1 < 1 .or. j1 < 1 .or. k1 < 1 ) return
    if ( i1 > dom % blk(b1) % dim(1) .or. j1 > dom % blk(b1) % dim(2) .or. k1 > dom % blk(b1) % dim(3) ) return
    Retired = dom % blk(b1) % cut_class(i1, j1, k1) == 2
  end function Retired

  !> The sum of the weights of the donors of ghost layer lay of the record rr (the file's, 1 within 1e-12)
  real(R8) function Weight_Sum ( rr, lay )
    integer, intent(in) :: rr, lay
    if ( lay == 1 ) then
      Weight_Sum = sum ( dom % bc(rr) % volume_fraction(1:dom % bc(rr) % ni(1)) )
    else
      Weight_Sum = sum ( dom % bc(rr) % volume_fraction(dom % bc(rr) % ni(1) + 1:sum ( dom % bc(rr) % ni )) )
    end if
  end function Weight_Sum

  !> The check of the argument linear (see the head): the field, the fill, the 105 ghost cells against it
  subroutine Linear_Ghosts ( ok )
    use MOSE_Lib_Cut,      only: Cut_Cell_Position
    use MOSE_Parameters_m, only: guide
    logical, intent(out) :: ok
    integer  :: bb, ii, jj, kk, rr, lay, v, ng, gi, gj, gk
    real(R8) :: q0(nprim), gq(nprim,3), gn(nprim), miss(nprim), x(3)

    if ( .not. dom % cut % linear_fill ) then
      write(*,'(A)') ' cut_fill_check linear: the case does not set the linear fill'
      ok = .false.
      return
    end if
    ! the field: rho = 1.3 + (1.1, -0.7, 0.5) . x shared by the species, the velocity (30, 15, 7.5) + A x, the pressure
    ! 1e5 + (12000, -9000, 6000) . x, each row beyond it 60 + (24, -18, 12) . x
    q0(1:nsc) = 1.3_R8 / nsc
    gq(1:nsc,1) = 1.1_R8 / nsc
    gq(1:nsc,2) = -0.7_R8 / nsc
    gq(1:nsc,3) = 0.5_R8 / nsc
    q0(nu:nw) = [ 30.0_R8, 15.0_R8, 7.5_R8 ]
    gq(nu,:) = [ 0.3_R8, -0.2_R8, 0.1_R8 ]
    gq(nv,:) = [ 0.05_R8, 0.4_R8, -0.3_R8 ]
    gq(nw,:) = [ -0.1_R8, 0.2_R8, 0.25_R8 ]
    q0(np) = 1.0e5_R8
    gq(np,:) = [ 12000.0_R8, -9000.0_R8, 6000.0_R8 ]
    do v = np + 1, nprim
      q0(v) = 60.0_R8
      gq(v,:) = [ 24.0_R8, -18.0_R8, 12.0_R8 ]
    end do
    gn = sqrt ( gq(:,1)**2 + gq(:,2)**2 + gq(:,3)**2 )
    do bb = 1, dom % nb
      do kk = 1, dom % blk(bb) % dim(3)
        do jj = 1, dom % blk(bb) % dim(2)
          do ii = 1, dom % blk(bb) % dim(1)
            x = Cut_Cell_Position ( dom, bb, ii, jj, kk )
            dom % blk(bb) % P(:,ii,jj,kk) = q0 + matmul ( gq, x )
          end do
        end do
      end do
    end do
    call Fill ( )
    miss = 0.0_R8
    ng = 0
    do rr = 1, dom % nbound
      if ( dom % bc(rr) % type /= 105 ) cycle
      do lay = 1, 2
        gi = dom % bc(rr) % i - lay * guide(dom % bc(rr) % f, 1)
        gj = dom % bc(rr) % j - lay * guide(dom % bc(rr) % f, 2)
        gk = dom % bc(rr) % k - lay * guide(dom % bc(rr) % f, 3)
        x = dom % cut % xg(:,lay,rr)
        miss = max ( miss, abs ( dom % blk(dom % bc(rr) % b) % P(:,gi,gj,gk) / Weight_Sum ( rr, lay ) - q0 - &
                                 matmul ( gq, x ) ) / gn )
        ng = ng + 1
      end do
    end do
    write(*,'(A,I0,A)') ' linear field, the ghost cells of the 105 faces (', ng, ' of both layers):'
    do v = 1, nprim
      write(*,'(A,I0,A,ES10.3,A)') '   row ', v, ': largest miss ', miss(v), ' x |gradient| x 1 m'
    end do
    ok = ng > 0 .and. all ( miss <= 1.0e-12_R8 )
  end subroutine Linear_Ghosts

  !> The check of the argument composition (see the head): the field, the fill, the 105 ghost cells against it
  subroutine Composition_Ghosts ( ok )
    use MOSE_Lib_Cut,      only: Cut_Cell_Position
    use MOSE_Parameters_m, only: guide
    logical, intent(out) :: ok
    integer  :: bb, ii, jj, kk, rr, lay, ng, gi, gj, gk
    real(R8) :: x(3), f, u0(3), p0, du, dp, ws
    real(R8), parameter :: pi = 4.0_R8 * atan ( 1.0_R8 )

    if ( nsc < 2 ) then
      write(*,'(A)') ' cut_fill_check composition: the case holds one species'
      ok = .false.
      return
    end if
    u0 = [ 60.0_R8, 30.0_R8, 15.0_R8 ]
    p0 = 1.0e5_R8
    do bb = 1, dom % nb
      do kk = 1, dom % blk(bb) % dim(3)
        do jj = 1, dom % blk(bb) % dim(2)
          do ii = 1, dom % blk(bb) % dim(1)
            x = Cut_Cell_Position ( dom, bb, ii, jj, kk )
            f = sin ( pi * x(1) ) * sin ( pi * x(2) ) * sin ( pi * x(3) )
            dom % blk(bb) % P(1:nsc,ii,jj,kk) = 1.0e-3_R8
            dom % blk(bb) % P(1,ii,jj,kk) = 0.6_R8 * ( 1.0_R8 + f )
            dom % blk(bb) % P(2,ii,jj,kk) = 0.7_R8 * ( 1.0_R8 - 0.6_R8 * f )
            dom % blk(bb) % P(nu:nw,ii,jj,kk) = u0
            dom % blk(bb) % P(np,ii,jj,kk) = p0
            if ( nprim > np ) dom % blk(bb) % P(np+1:nprim,ii,jj,kk) = 60.0_R8
          end do
        end do
      end do
    end do
    call Fill ( )
    du = 0.0_R8
    dp = 0.0_R8
    ng = 0
    do rr = 1, dom % nbound
      if ( dom % bc(rr) % type /= 105 ) cycle
      do lay = 1, 2
        gi = dom % bc(rr) % i - lay * guide(dom % bc(rr) % f, 1)
        gj = dom % bc(rr) % j - lay * guide(dom % bc(rr) % f, 2)
        gk = dom % bc(rr) % k - lay * guide(dom % bc(rr) % f, 3)
        ws = Weight_Sum ( rr, lay )
        du = max ( du, norm2 ( dom % blk(dom % bc(rr) % b) % P(nu:nw,gi,gj,gk) / ws - u0 ) / norm2 ( u0 ) )
        dp = max ( dp, abs ( dom % blk(dom % bc(rr) % b) % P(np,gi,gj,gk) / ws - p0 ) / p0 )
        ng = ng + 1
      end do
    end do
    write(*,'(A,I0,A)') ' uniform velocity and pressure, curved composition, the ghost cells of the 105 faces (', ng, &
      ' of both layers):'
    write(*,'(A,ES10.3,A,ES10.3)') '   largest |u - u0| / |u0| ', du, ', largest |p - p0| / p0 ', dp
    ok = ng > 0 .and. du <= 1.0e-12_R8 .and. dp <= 1.0e-12_R8
  end subroutine Composition_Ghosts

  !> The stage's fill, inside a parallel region as in a stage
  subroutine Fill ( )
    !$omp parallel
    call Fill_Ghost_Cell ( dom )
    !$omp end parallel
  end subroutine Fill

  subroutine Keep ( f, g )
    type(field_type), intent(inout) :: f(:)
    type(pg_type), intent(inout)    :: g(:)
    integer :: bb, rr
    do bb = 1, dom % nb
      f(bb) % P = dom % blk(bb) % P
    end do
    do rr = 1, dom % nbound
      if ( allocated ( dom % bc(rr) % Pg ) ) g(rr) % Pg = dom % bc(rr) % Pg
    end do
  end subroutine Keep

  !> Counts of what differs, value by value, from the copy f, g: ghost cells, retired cells, other cells; records' Pg
  subroutine Changed ( f, g, ch, npg )
    type(field_type), intent(in) :: f(:)
    type(pg_type), intent(in)    :: g(:)
    integer, intent(out)         :: ch(3), npg
    integer :: bb, rr, ii, jj, kk, w, n(3)
    ch = 0
    npg = 0
    do bb = 1, dom % nb
      n = dom % blk(bb) % dim
      do kk = lbound ( f(bb) % P, 4 ), ubound ( f(bb) % P, 4 )
        do jj = lbound ( f(bb) % P, 3 ), ubound ( f(bb) % P, 3 )
          do ii = lbound ( f(bb) % P, 2 ), ubound ( f(bb) % P, 2 )
            if ( Same ( f(bb) % P(:,ii,jj,kk), dom % blk(bb) % P(:,ii,jj,kk) ) ) cycle
            if ( ii < 1 .or. jj < 1 .or. kk < 1 .or. ii > n(1) .or. jj > n(2) .or. kk > n(3) ) then
              w = 1
            else if ( Retired ( bb, ii, jj, kk ) ) then
              w = 2
            else
              w = 3
            end if
            ch(w) = ch(w) + 1
          end do
        end do
      end do
    end do
    do rr = 1, dom % nbound
      if ( .not. allocated ( dom % bc(rr) % Pg ) ) cycle
      if ( .not. Same ( reshape ( g(rr) % Pg, [ size(g(rr) % Pg) ] ), reshape ( dom % bc(rr) % Pg, [ size(g(rr) % Pg) ] ) ) ) &
        npg = npg + 1
    end do
  end subroutine Changed

  !> Two arrays equal value by value, two NaN taken as equal (a slot that no fill writes)
  logical function Same ( a, c )
    real(R8), intent(in) :: a(:), c(:)
    Same = all ( a == c .or. ( ieee_is_nan ( a ) .and. ieee_is_nan ( c ) ) )
  end function Same

end program cut_fill_check
