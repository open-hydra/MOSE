!> Known-answer check of the fluxes of a cut-overlap mesh (boundary codes 105 and 106; MOSE_IO_Cut, MOSE_Lib_Cut).
!>
!> Usage: cut_known_answer_check <directory> [read | publics], the directory holding ic.tec (the blocks), cut.txt (the
!> cut) and positions.txt (optional) of a cut-overlap pair, as test/checks/cut-overlap/known-answer/make_case.py writes
!> them. With read, the program stops once the cut file is read and checked, and says whether it is accepted (exit
!> status 0) or refused (the [ERROR] line, exit status not 0); the open fractions of the cut cells in no group are
!> printed in every mode. With publics, it checks what MOSE_Lib_Cut gives a coupling, cell by cell over every block,
!> and stops (exit status 0 when every cell agrees): before the cut file is read, Cut_Holder gives the cell itself and
!> Cut_Group_Volume the cell's volume; once it is read, against the lines of CELLS read again by the program itself:
!> 0 for a retired cell, the member of lowest (k, j, i) for both members of a group, the cell itself otherwise;
!> the sum of the two members' volumes of CELLS for a member of a group, the open volume of CELLS for a cut cell in no
!> group, the cell's volume otherwise (both exact); it prints the number of groups whose two members are cut cells (the
!> line " publics: <n> lines of CELLS, <g> groups, <c> of two cut cells"). Otherwise the cut file is read and checked
!> (Read_Cut_File) twice, the second reading giving the same, the least-squares cells are set up (Setup_Cut_Band), and
!> every cell takes the exact value of a field at the position it stands for: the closed form of positions.txt
!> (Cut_Cell_Position where the file is absent); the ghost cells of the owner across one face at the position
!> extrapolated from the two cells next to them. The gas: one species of constant cp, viscosity and conductivity
!> growing with the temperature (tables of one kelvin, linear between them). Then, on every piece and on every face of
!> the cut cells and of the groups (the faces between two members of one group left out, the closed ones carry nothing):
!>   1. viscous flux of a linear velocity at uniform temperature, against tau . S (a constant stress tensor), within 1e-10
!>      of |tau| |S| (the energy component: (tau . S) . u at the point where the flux takes its state, within 1e-10 of
!>      |tau| |S| |u|);
!>   2. viscous flux of a linear temperature (linear pressure, uniform density) at rest: the energy component against
!>      k(T) grad T . S, k at the temperature of that point, within 1e-10 of it;
!>   3. convective flux: of a uniform state, the sum over the faces (outward) and the pieces of each cut cell, within 1e-12
!>      of |F| h^2 per component (the closure of the cell through the flux); of a linear density at uniform velocity and
!>      pressure (a contact), every flux against the physical flux of the exact state at its centroid within 1e-12 of
!>      |F| |S| per component, with no variable limited by the least-squares limiter (|F|: per component, the norm over
!>      the three axes of the flux per unit area of the state at the centre of the box);
!>   4. a control: the viscous flux of a quadratic velocity must miss tau . S (at the point of the state) by more than 1e-6
!>      of |tau| |S| somewhere: the checks above compare something.
!>   5. the viscous flux of every piece with UNEQUAL gradients on its two sides (the linear velocity's plus two different
!>      perturbations): against tau(G') . S, G' the mean of the two gradients with its component along the line of the two
!>      cells replaced by the difference of their states over their distance, within 1e-10 of |tau| |S| (the correction
!>      of Cut_Viscous_Flux, which the linear fields above leave at zero);
!>   6. the positions: Cut_Cell_Position of every cell against positions.txt, within 1e-13 of the cube root of the volume
!>      of the cell.
!> The point where a flux takes its state: the centroid of a piece; on a face the mean of the positions of its two cells,
!> as the face takes the mean of their states.
program cut_known_answer_check
  use iso_fortran_env,         only: R8 => real64
  use MOSE_Global_m
  use MOSE_Advanced_Types_m
  use MOSE_Mod_Allocate_Data,  only: Setup_Data_Dimensions, Setup_Data_Fields
  use MOSE_Lib_Metrics,        only: Compute_Metric_Tensor, Compute_Norm_Area
  use MOSE_IO_Cut,             only: Read_Cut_File
  use MOSE_Lib_Cut
  use MOSE_Lib_Diffusive,      only: Visc_State
  use MOSE_Lib_Fluid,          only: Stress_Vector, Stress_Vector_Std
  use MOSE_Lib_Limiters,       only: rlimiter, rlimiter_VANLEER
  use MOSE_Mod_Riemann,        only: Riemann
  use MOSE_Lib_Riemann_HLL,    only: riemann_HLLC
  use FLINT_Lib_Thermodynamic, only: ns, Tmin, Tmax, wm_tab, Ri_tab, cp_tab, h_tab, s_tab, mi_tab, k_tab, Runiv, &
                                     build_transposed_tables, co_k_mi_lam_Wilke_expr
  use Lib_ORION_data
  use Lib_Tecplot,             only: tec_read_structured_multiblock
  implicit none
  real(R8), parameter :: tol_visc = 1.0e-10_R8, tol_inv = 1.0e-12_R8, ctl_min = 1.0e-6_R8, tol_pos = 1.0e-13_R8
  real(R8), parameter :: cp0 = 1004.5_R8, wm0 = 28.97_R8, mu0 = 1.8e-5_R8, T0 = 290.0_R8, Pr0 = 0.71_R8
  real(R8), parameter :: Sc = 0.7_R8, Sct = 0.9_R8, Prt = 0.9_R8, Prl = 0.0_R8
  ! the fields: velocity gradient, velocity, density and pressure
  real(R8), parameter :: Agrad(3,3) = reshape ( [ 0.3_R8, 0.05_R8, -0.1_R8,   -0.2_R8, 0.4_R8, 0.2_R8, &
                                                  0.1_R8, -0.3_R8, 0.25_R8 ], [3, 3] )      ! Agrad(i,j) = du_i/dx_j
  real(R8), parameter :: u0(3) = [ 30.0_R8, 15.0_R8, 7.5_R8 ]
  real(R8), parameter :: rho0 = 1.2_R8, p0 = 1.0e5_R8
  real(R8), parameter :: grho(3) = [ 0.3_R8, -0.2_R8, 0.25_R8 ], gp(3) = [ 0.1_R8, -0.05_R8, 0.08_R8 ]
  type(ORION_data)       :: IOfield
  type(MOSE_domain_type) :: domain
  character(len=1024)    :: dir
  character(len=16)      :: arg
  logical                :: read_only, publics
  character(len=:), allocatable :: msg
  integer  :: err, nfail, nact, field, n1st(5)
  real(R8) :: worst(10), wctl(2)
  character(len=60) :: what(10)
  real(R8), allocatable :: xcf(:,:,:,:,:)
  logical  :: have_pos

  read_only = .false.
  publics = .false.
  if ( command_argument_count() == 2 ) then
    call get_command_argument ( 2, arg )
    read_only = trim(arg) == 'read'
    publics = trim(arg) == 'publics'
  end if
  if ( command_argument_count() < 1 .or. command_argument_count() > 2 .or. &
       ( command_argument_count() == 2 .and. .not. ( read_only .or. publics ) ) ) then
    write(*,'(A)') 'usage: cut_known_answer_check <directory with ic.tec and cut.txt> [read | publics]'
    error stop 2
  end if
  call get_command_argument ( 1, dir )

  call Set_Gas ( )
  model = 1
  nrans = 0; nsoot = 0; npass = 0
  Stress_Vector => Stress_Vector_Std
  rlimiter => rlimiter_VANLEER
  Riemann => riemann_HLLC

  ! ---- the mesh and its metrics
  err = tec_read_structured_multiblock ( orion = IOfield, filename = trim(dir)//'/ic.tec' )
  if ( err /= 0 ) then
    write(*,'(2A)') 'CutKnownAnswer: cannot read ', trim(dir)//'/ic.tec'
    error stop 1
  end if
  call Setup_Data_Dimensions ( domain, IOfield )
  call Setup_Data_Fields ( domain, IOfield )
  call Metrics ( )

  if ( publics ) nfail = Publics_Leg ( .false. )

  ! ---- the cut
  call Read_Cut_File ( domain, trim(dir)//'/cut.txt', msg )
  if ( len(msg) > 0 ) then
    write(*,'(A)') msg
    write(*,'(A)') 'CutKnownAnswer: FAILED: the cut file is refused'
    error stop 1
  end if
  call Fractions ( )
  if ( publics ) then
    nfail = nfail + Publics_Leg ( .true. )
    if ( nfail > 0 ) then
      write(*,'(A,I0,A)') 'CutPublics: FAILED (', nfail, ' cells)'
      error stop 1
    end if
    write(*,'(A)') 'CutPublics: all checks passed'
    stop
  end if
  if ( read_only ) then
    write(*,'(A)') 'CutKnownAnswer: the cut file is accepted'
    stop
  end if
  n1st = Cut_Sizes ( )
  call Read_Cut_File ( domain, trim(dir)//'/cut.txt', msg )
  if ( len(msg) > 0 .or. any ( Cut_Sizes ( ) /= n1st ) ) then
    if ( len(msg) > 0 ) write(*,'(A)') msg
    write(*,'(A)') 'CutKnownAnswer: FAILED: a second reading of the cut file does not give the first'
    error stop 1
  end if
  write(*,'(A)') ' cut file read a second time: the same'
  call Setup_Cut_Band ( domain, msg )
  if ( len(msg) > 0 ) then
    write(*,'(A)') msg
    write(*,'(A)') 'CutKnownAnswer: FAILED: the least-squares cells cannot be set up'
    error stop 1
  end if
  call Counts ( )
  call Read_Positions ( )

  nfail = 0
  worst = 0.0_R8
  what(1) = 'viscous, linear velocity: pieces'
  what(2) = 'viscous, linear velocity: faces'
  what(3) = 'viscous, linear temperature: pieces'
  what(4) = 'viscous, linear temperature: faces'
  what(5) = 'convective, uniform state: closure of the cut cells'
  what(6) = 'convective, linear density: pieces'
  what(7) = 'convective, linear density: faces'
  what(8) = 'control, quadratic velocity: pieces and faces'
  what(9) = 'viscous, unequal gradients: correction along the line'
  what(10) = 'positions of the cells against the closed form'

  ! 1. linear velocity, uniform temperature
  field = 1
  call Sample ( field )
  call Viscous_Leg ( field, worst(1), worst(2) )
  ! 2. linear temperature at rest
  field = 2
  call Sample ( field )
  call Viscous_Leg ( field, worst(3), worst(4) )
  ! 3. uniform state, then a contact
  field = 3
  call Sample ( field )
  nact = 0
  call Convective_Leg ( field, worst(5), worst(6), worst(7) )
  field = 4
  call Sample ( field )
  nact = 0
  call Convective_Leg ( field, worst(5), worst(6), worst(7) )
  write(*,'(A,I0)') ' least-squares limiter: variables limited in the contact = ', nact
  if ( nact /= 0 ) nfail = nfail + 1
  ! 4. control: quadratic velocity
  field = 5
  wctl = 0.0_R8
  call Sample ( field )
  call Viscous_Leg ( field, wctl(1), wctl(2) )
  worst(8) = maxval ( wctl )
  ! 5. unequal gradients on the two sides of every piece
  call Correction_Leg ( worst(9) )
  ! 6. the positions
  if ( have_pos ) call Position_Leg ( worst(10) )

  call Verdict ( 1, tol_visc )
  call Verdict ( 2, tol_visc )
  call Verdict ( 3, tol_visc )
  call Verdict ( 4, tol_visc )
  call Verdict ( 5, tol_inv )
  call Verdict ( 6, tol_inv )
  call Verdict ( 7, tol_inv )
  if ( worst(8) > ctl_min ) then
    write(*,'(1X,A,T60,ES10.2,A,ES8.1,A)') trim(what(8)), worst(8), '  above', ctl_min, '  ok'
  else
    write(*,'(1X,A,T60,ES10.2,A,ES8.1,A)') trim(what(8)), worst(8), '  not above', ctl_min, '  FAILED'
    nfail = nfail + 1
  end if
  call Verdict ( 9, tol_visc )
  if ( have_pos ) then
    call Verdict ( 10, tol_pos )
  else
    write(*,'(1X,A,T60,A)') trim(what(10)), 'not compared: no positions.txt'
  end if

  if ( nfail == 0 ) then
    write(*,'(A)') 'CutKnownAnswer: all checks passed'
  else
    write(*,'(A,I0,A)') 'CutKnownAnswer: FAILED (', nfail, ' checks)'
    error stop 1
  end if

contains

  !> One species of constant cp, viscosity mu0 (T/T0)^0.7 and conductivity mu cp / Pr0, in tables of one kelvin
  subroutine Set_Gas ( )
    integer :: iT
    ns = 1; nsc = 1
    allocate ( wm_tab(1), Ri_tab(1) )
    wm_tab = wm0
    Ri_tab = Runiv / wm_tab
    Tmin = 0; Tmax = 5000
    allocate ( cp_tab(Tmin:Tmax, 1), h_tab(Tmin:Tmax, 1), s_tab(Tmin:Tmax, 1), mi_tab(Tmin:Tmax, 1), k_tab(Tmin:Tmax, 1) )
    do iT = Tmin, Tmax
      cp_tab(iT, 1) = cp0
      h_tab(iT, 1) = cp0 * iT
      mi_tab(iT, 1) = mu0 * ( real(iT, R8) / T0 )**0.7_R8
      k_tab(iT, 1) = mi_tab(iT, 1) * cp0 / Pr0
    end do
    s_tab = 0.0_R8
    call build_transposed_tables ( )
  end subroutine Set_Gas

  !> Metrics of the cells of every block (volume, metric, lengths) and its face areas; the ghost cells across one face take
  !> the lengths of the cell next to them (the index slopes of the owner read them)
  subroutine Metrics ( )
    type(MOSE_vector_3D_type) :: Nd(8)
    integer :: b, i, j, k, a1, a2, a3, d, n(3), c(3), q(3)
    do b = 1, domain % nb
      associate ( blk => domain % blk(b) )
        n = blk % dim
        do k = 1, n(3)
          do j = 1, n(2)
            do i = 1, n(1)
              do a1 = 0, 1
                do a2 = 0, 1
                  do a3 = 0, 1
                    Nd(1 + 4*a1 + 2*a2 + a3) % c = blk % node(i-1+a1, j-1+a2, k-1+a3) % c
                  end do
                end do
              end do
              call Compute_Metric_Tensor ( Nd(1), Nd(2), Nd(3), Nd(4), Nd(5), Nd(6), Nd(7), Nd(8), blk % M(i,j,k), &
                                           blk % dl(i,j,k), blk % vol(i,j,k) )
            end do
          end do
        end do
        do k = 1, n(3)
          do j = 1, n(2)
            do i = 1, n(1)
              c = [i, j, k]
              do d = 1, 3
                q = c
                if ( c(d) == 1 ) then
                  q(d) = 0
                  blk % dl(q(1), q(2), q(3)) = blk % dl(i,j,k)
                end if
                if ( c(d) == n(d) ) then
                  q(d) = n(d) + 1
                  blk % dl(q(1), q(2), q(3)) = blk % dl(i,j,k)
                end if
              end do
            end do
          end do
        end do
      end associate
      call Compute_Norm_Area ( domain % blk(b) )
    end do
  end subroutine Metrics

  subroutine Counts ( )
    integer :: c, nc(0:2), b
    nc = 0
    do b = 1, domain % nb
      nc(0) = nc(0) + count ( domain % blk(b) % cut_class == 0 )
      nc(1) = nc(1) + count ( domain % blk(b) % cut_class == 1 )
      nc(2) = nc(2) + count ( domain % blk(b) % cut_class == 2 )
    end do
    c = count ( [( norm2(domain % cut % fc(b) % S) == 0.0_R8, b = 1, size(domain % cut % fc) )] )
    write(*,'(A,3(1X,I0),A,I0,A,I0,A,I0,A,I0,A)') ' cells of every block active/cut/retired:', nc, '; groups ', &
      size(domain % cut % grp), &
      '; pieces ', size(domain % cut % pc), '; listed faces ', size(domain % cut % fc), ' (', c, ' closed)'
    do b = 1, domain % nb
      if ( allocated(domain % cut % blk(b) % band) ) &
        write(*,'(A,I0,A,I0)') ' block ', b, ': least-squares cells of the cut block ', size(domain % cut % blk(b) % band)
      if ( allocated(domain % cut % blk(b) % own) ) &
        write(*,'(A,I0,A,I0)') ' block ', b, ': owner cells with pieces ', size(domain % cut % blk(b) % own)
    end do
  end subroutine Counts

  !> The open fractions of the cut cells in no group, as the reader takes them: the open volume of the cut file over the
  !> volume of the cell
  subroutine Fractions ( )
    integer  :: c, nfree, nhalf
    real(R8) :: w, wmin
    nfree = 0
    nhalf = 0
    wmin = huge(1.0_R8)
    do c = 1, size(domain % cut % cl)
      associate ( cl => domain % cut % cl(c) )
        if ( cl % class /= 1 .or. cl % group /= 0 ) cycle
        w = cl % vol / domain % blk(cl % c(1)) % vol(cl % c(2), cl % c(3), cl % c(4))
        nfree = nfree + 1
        wmin = min ( wmin, w )
        if ( w == 0.5_R8 ) nhalf = nhalf + 1
      end associate
    end do
    write(*,'(A,I0,A,ES23.16,A,I0)') ' cut cells in no group: ', nfree, ', lowest open fraction ', wmin, &
      ', open fraction exactly 0.5: ', nhalf
  end subroutine Fractions

  !> Cut_Holder and Cut_Group_Volume on every cell of every block, against the cell itself and its volume (cut: the cut
  !> file not read) or against the lines of CELLS read again here (cut: read); the number of cells that disagree, the
  !> first three printed
  integer function Publics_Leg ( cut ) result ( nbad )
    logical, intent(in) :: cut
    integer, allocatable :: cb(:,:), cg(:), gid(:)
    real(R8), allocatable :: cv(:)
    integer  :: u, n, q, b, i, j, k, h(4), e(4), m, mm, nchk, ncc
    real(R8) :: v, ve
    character(len=512) :: line

    nbad = 0
    nchk = 0
    if ( cut ) then
      open ( newunit = u, file = trim(dir)//'/cut.txt', status = 'old', action = 'read' )
      do
        read ( u, '(A)' ) line
        if ( line(1:5) == 'CELLS' ) exit
      end do
      read ( line(6:), * ) n
      allocate ( cb(5, n), cg(n), cv(n) )
      do q = 1, n
        read ( u, * ) cb(:, q), cg(q), cv(q)
      end do
      close ( u )
      allocate ( gid(0) )
      do q = 1, n
        if ( cg(q) > 0 .and. .not. any ( gid == cg(q) ) ) gid = [ gid, cg(q) ]
      end do
      ! the groups whose two members are cut cells (class 1)
      ncc = 0
      do q = 1, size(gid)
        if ( count ( cg == gid(q) .and. cb(5, :) == 1 ) == 2 ) ncc = ncc + 1
      end do
      write(*,'(A,I0,A,I0,A,I0,A)') ' publics: ', n, ' lines of CELLS, ', size(gid), ' groups, ', ncc, &
        ' of two cut cells'
    end if
    do b = 1, domain % nb
      do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
          do i = 1, domain % blk(b) % dim(1)
            e = [ b, i, j, k ]
            ve = domain % blk(b) % vol(i, j, k)
            if ( cut ) then
              m = 0
              do q = 1, n
                if ( all ( cb(1:4, q) == e ) ) m = q
              end do
              if ( m > 0 ) then
                if ( cb(5, m) == 2 ) then
                  e = 0
                else if ( cg(m) > 0 ) then
                  ! the other member, and the one of the two of lowest (k, j, i)
                  do q = 1, n
                    if ( q /= m .and. cg(q) == cg(m) ) mm = q
                  end do
                  ve = cv(m) + cv(mm)
                  if ( Lower ( cb(1:4, mm), cb(1:4, m) ) ) e = cb(1:4, mm)
                else if ( cb(5, m) == 1 ) then
                  ve = cv(m)
                end if
              end if
            end if
            call Cut_Holder ( domain, b, i, j, k, h(1), h(2), h(3), h(4) )
            v = Cut_Group_Volume ( domain, b, i, j, k )
            nchk = nchk + 1
            if ( any ( h /= e ) .or. v /= ve ) then
              nbad = nbad + 1
              if ( nbad <= 3 ) write(*,'(A,4(1X,I0),A,4(1X,I0),A,4(1X,I0),2(A,ES23.16))') '   cell', b, i, j, k, &
                ': holder', h, ' (expected', e, '), volume ', v, ' (expected ', ve
            end if
          end do
        end do
      end do
    end do
    write(*,'(A,A,I0,A,I0,A)') ' publics ', merge ( 'with the cut file:   ', 'without the cut file:', cut ), nchk, &
      ' cells, ', nbad, ' disagree'
  end function Publics_Leg

  !> (k, j, i) of the cell a below that of the cell b (block, i, j, k)
  logical function Lower ( a, b )
    integer, intent(in) :: a(4), b(4)
    integer :: q
    Lower = .false.
    do q = 4, 2, -1
      if ( a(q) /= b(q) ) then
        Lower = a(q) < b(q)
        return
      end if
    end do
  end function Lower

  !> The sizes of what the cut file filled: lines of CELLS, FACES, PIECES and RETIRED, groups
  function Cut_Sizes ( ) result ( s )
    integer :: s(5)
    s = [ size(domain % cut % cl), size(domain % cut % fc), size(domain % cut % pc), size(domain % cut % ret), &
          size(domain % cut % grp) ]
  end function Cut_Sizes

  !> The closed-form positions of the cells, positions.txt (block i j k x y z, every cell of every block), if present
  subroutine Read_Positions ( )
    integer  :: u, ios, b, i, j, k, nl, nall, mx(3)
    real(R8) :: x(3)
    have_pos = .false.
    open ( newunit = u, file = trim(dir)//'/positions.txt', status = 'old', action = 'read', iostat = ios )
    if ( ios /= 0 ) return
    mx = 0
    nall = 0
    do b = 1, domain % nb
      mx = max ( mx, domain % blk(b) % dim )
      nall = nall + product ( domain % blk(b) % dim )
    end do
    allocate ( xcf(3, mx(1), mx(2), mx(3), domain % nb), source = huge(1.0_R8) )
    nl = 0
    do
      read ( u, *, iostat = ios ) b, i, j, k, x
      if ( ios /= 0 ) exit
      xcf(:, i, j, k, b) = x
      nl = nl + 1
    end do
    close ( u )
    if ( nl /= nall ) then
      write(*,'(A,I0,A,I0,A)') 'CutKnownAnswer: FAILED: positions.txt has ', nl, ' lines, not one per cell (', nall, ')'
      error stop 1
    end if
    have_pos = .true.
  end subroutine Read_Positions

  !> The position the cell (b, i, j, k) stands for: the closed form when positions.txt is read, Cut_Cell_Position otherwise
  function Pos ( b, i, j, k ) result ( x )
    integer, intent(in) :: b, i, j, k
    real(R8) :: x(3)
    if ( have_pos ) then
      x = xcf(:, i, j, k, b)
    else
      x = Cut_Cell_Position ( domain, b, i, j, k )
    end if
  end function Pos

  !> Cut_Cell_Position of every cell against the closed form, in units of the cube root of the volume of the cell
  subroutine Position_Leg ( w )
    real(R8), intent(inout) :: w
    integer :: b, i, j, k
    do b = 1, domain % nb
      do k = 1, domain % blk(b) % dim(3)
        do j = 1, domain % blk(b) % dim(2)
          do i = 1, domain % blk(b) % dim(1)
            w = max ( w, norm2 ( Cut_Cell_Position ( domain, b, i, j, k ) - xcf(:, i, j, k, b) ) &
                         / domain % blk(b) % vol(i,j,k)**(1.0_R8/3.0_R8) )
          end do
        end do
      end do
    end do
  end subroutine Position_Leg

  !> The viscous flux of every piece with unequal gradients on its two sides: the states of the linear velocity at the
  !> positions of the owner's cell (xL) and of the cut block's (xR), gradients Agrad + E1 and Agrad + E2; against
  !> tau(G') . S, G' row by row the mean gradient with its component along d = xR - xL replaced by (uR - uL) / |d|
  subroutine Correction_Leg ( w )
    real(R8), intent(inout) :: w
    real(R8), parameter :: E1(3,3) = reshape ( [ 0.05_R8, -0.02_R8, 0.03_R8,   0.01_R8, 0.04_R8, -0.03_R8, &
                                                 -0.02_R8, 0.02_R8, 0.06_R8 ], [3, 3] )
    real(R8), parameter :: E2(3,3) = reshape ( [ -0.03_R8, 0.04_R8, 0.01_R8,   0.02_R8, -0.05_R8, 0.02_R8, &
                                                 0.03_R8, -0.01_R8, -0.02_R8 ], [3, 3] )
    real(R8) :: PL(nprim), PR(nprim), QL(nprim), QR(nprim), gL(nprim,3), gR(nprim,3), xL(3), xR(3), S(3), Fv(nprim)
    real(R8) :: dh(3), dist, Gm(3,3), Gcor(3,3), tau(3,3), ts(3), Pm(nprim), mu, kl, rho, T, Tdiff, div
    integer  :: p, h(4), gcl(4), Tint(2), i
    do p = 1, size(domain % cut % pc)
      h = domain % cut % pc(p) % h(1:4)
      gcl = domain % cut % pc(p) % g
      S = domain % cut % pc(p) % S
      xL = domain % cut % blk(h(1)) % own(domain % cut % blk(h(1)) % own_at(h(2), h(3), h(4))) % xc
      xR = domain % cut % blk(gcl(1)) % band(domain % cut % blk(gcl(1)) % band_at(gcl(2), gcl(3), gcl(4))) % xc
      PL = State ( 1, xL )
      PR = State ( 1, xR )
      call Visc_State ( PL, QL )
      call Visc_State ( PR, QR )
      gL = 0.0_R8
      gR = 0.0_R8
      gL(nu:nw,:) = Agrad + E1
      gR(nu:nw,:) = Agrad + E2
      call Cut_Viscous_Flux ( PL, PR, QL, QR, gL, gR, xL, xR, S, 0.0_R8, 0.0_R8, Sc, Sct, Prt, Prl, .false., Fv )
      ! the closed form
      dist = norm2 ( xR - xL )
      dh = ( xR - xL ) / dist
      Gm = Agrad + 0.5_R8 * ( E1 + E2 )
      do i = 1, 3
        Gcor(i,:) = Gm(i,:) - dot_product ( Gm(i,:), dh ) * dh + ( ( QR(nu-1+i) - QL(nu-1+i) ) / dist ) * dh
      end do
      Pm = 0.5_R8 * ( PL + PR )
      rho = sum ( Pm(1:nsc) )
      T = Pm(np) / ( rho * Ri_tab(1) )
      Tint(1) = int(T)
      Tint(2) = Tint(1) + 1
      Tdiff = T - Tint(1)
      call co_k_mi_lam_Wilke_expr ( Pm(1:nsc), rho, Tint, Tdiff, mu, kl )
      div = Gcor(1,1) + Gcor(2,2) + Gcor(3,3)
      tau = mu * ( Gcor + transpose(Gcor) )
      do i = 1, 3
        tau(i,i) = tau(i,i) - 2.0_R8 / 3.0_R8 * mu * div
      end do
      ts = matmul ( tau, S )
      w = max ( w, maxval ( abs ( Fv(nu:nw) - ts ) ) / ( norm2(tau) * norm2(S) ) )
      w = max ( w, abs ( Fv(np) - dot_product ( ts, Pm(nu:nw) ) ) / ( norm2(tau) * norm2(S) * norm2(Pm(nu:nw)) ) )
    end do
  end subroutine Correction_Leg

  !> The exact primitive state of field f at x
  function State ( f, x ) result ( P )
    integer, intent(in)  :: f
    real(R8), intent(in) :: x(3)
    real(R8) :: P(nprim), xm(3)
    P(1) = rho0
    P(nu:nw) = 0.0_R8
    P(np) = p0
    select case ( f )
    case ( 1 )
      P(nu:nw) = u0 + matmul ( Agrad, x )
    case ( 2 )
      P(np) = p0 * ( 1.0_R8 + dot_product ( gp, x ) )
    case ( 3 )
      P(nu:nw) = u0
    case ( 4 )
      P(1) = rho0 * ( 1.0_R8 + dot_product ( grho, x ) )
      P(nu:nw) = u0
    case ( 5 )
      xm = x - 0.5_R8
      P(nu:nw) = u0 + matmul ( Agrad, x ) + [ 2.0_R8 * xm(1)**2, 1.5_R8 * xm(2) * xm(3), -1.0_R8 * xm(1) * xm(3) ]
    end select
  end function State

  !> The exact velocity gradient of field f at x, du_i/dx_j
  function Vel_Grad ( f, x ) result ( G )
    integer, intent(in)  :: f
    real(R8), intent(in) :: x(3)
    real(R8) :: G(3,3), xm(3)
    G = 0.0_R8
    if ( f == 1 .or. f == 5 ) G = Agrad
    if ( f == 5 ) then
      xm = x - 0.5_R8
      G(1,1) = G(1,1) + 4.0_R8 * xm(1)
      G(2,2) = G(2,2) + 1.5_R8 * xm(3)
      G(2,3) = G(2,3) + 1.5_R8 * xm(2)
      G(3,1) = G(3,1) - xm(3)
      G(3,3) = G(3,3) - xm(1)
    end if
  end function Vel_Grad

  !> Every cell of every block at its position, the ghost cells of a block across one face at the extrapolated position
  !> 2 x1 - x2; the viscous variables of the cells
  subroutine Sample ( f )
    integer, intent(in) :: f
    integer  :: b, i, j, k, d, n(3), c(3), q(3), r(3)
    real(R8) :: x1(3), x2(3)
    do b = 1, domain % nb
      associate ( blk => domain % blk(b) )
        n = blk % dim
        do k = 1, n(3)
          do j = 1, n(2)
            do i = 1, n(1)
              blk % P(:,i,j,k) = State ( f, Pos ( b, i, j, k ) )
              call Visc_State ( blk % P(:,i,j,k), blk % Visc(:,i,j,k) )
            end do
          end do
        end do
        do k = 1, n(3)
          do j = 1, n(2)
            do i = 1, n(1)
              c = [i, j, k]
              do d = 1, 3
                if ( n(d) < 2 ) cycle
                if ( c(d) /= 1 .and. c(d) /= n(d) ) cycle
                q = c
                r = c
                if ( c(d) == 1 ) then
                  q(d) = 0
                  r(d) = 2
                else
                  q(d) = n(d) + 1
                  r(d) = n(d) - 1
                end if
                x1 = Pos ( b, c(1), c(2), c(3) )
                x2 = Pos ( b, r(1), r(2), r(3) )
                blk % P(:,q(1),q(2),q(3)) = State ( f, 2.0_R8 * x1 - x2 )
              end do
            end do
          end do
        end do
      end associate
    end do
  end subroutine Sample

  !> State of the side of a piece in the owner, and the owner cell's entry: reconstructed at the piece's centroid
  subroutine Owner_Side ( p, PH, e )
    integer, intent(in)   :: p
    real(R8), intent(out) :: PH(nprim)
    integer, intent(out)  :: e
    real(R8) :: g(nprim,3)
    integer  :: h(4)
    h = domain % cut % pc(p) % h(1:4)
    e = domain % cut % blk(h(1)) % own_at(h(2), h(3), h(4))
    associate ( eo => domain % cut % blk(h(1)) % own(e) )
      call Cut_Owner_Gradient ( domain % blk(h(1)), h(2:4), eo, 1.0_R8, g )
      PH = Cut_Reconstruct ( domain % blk(h(1)) % P(:, h(2), h(3), h(4)), g, eo % xc, domain % cut % pc(p) % xp )
    end associate
  end subroutine Owner_Side

  !> State of the cell (b, c) of the cut block reconstructed at xt with its limited least-squares gradient, and its entry
  subroutine Band_Side ( b, c, xt, PG, e )
    integer, intent(in)   :: b, c(3)
    real(R8), intent(in)  :: xt(3)
    real(R8), intent(out) :: PG(nprim)
    integer, intent(out)  :: e
    real(R8) :: g(nprim,3)
    integer  :: lo(3)
    e = domain % cut % blk(b) % band_at(c(1), c(2), c(3))
    lo = [ lbound(domain % blk(b) % P, 2), lbound(domain % blk(b) % P, 3), lbound(domain % blk(b) % P, 4) ]
    associate ( eb => domain % cut % blk(b) % band(e) )
      call Cut_LS_Gradient ( eb, domain % blk(b) % P, lo, g )
      call Cut_Limit_Gradient ( eb, domain % blk(b) % P, lo, 1.0_R8, g, nact )
      PG = Cut_Reconstruct ( domain % blk(b) % P(:, eb % m(1,1), eb % m(2,1), eb % m(3,1)), g, eb % xc, xt )
    end associate
  end subroutine Band_Side

  !> Unlimited least-squares gradient of the viscous variables of the entry e of block b (band: cut block; own: owner)
  subroutine Visc_Grad ( b, e, own, g, xc, q )
    integer, intent(in)   :: b, e
    logical, intent(in)   :: own
    real(R8), intent(out) :: g(nprim,3), xc(3), q(nprim)
    integer :: lo(3)
    lo = [ lbound(domain % blk(b) % Visc, 2), lbound(domain % blk(b) % Visc, 3), lbound(domain % blk(b) % Visc, 4) ]
    if ( own ) then
      associate ( ee => domain % cut % blk(b) % own(e) )
        call Cut_LS_Gradient ( ee, domain % blk(b) % Visc, lo, g )
        xc = ee % xc
        q = domain % blk(b) % Visc(:, ee % m(1,1), ee % m(2,1), ee % m(3,1))
      end associate
    else
      associate ( ee => domain % cut % blk(b) % band(e) )
        call Cut_LS_Gradient ( ee, domain % blk(b) % Visc, lo, g )
        xc = ee % xc
        q = domain % blk(b) % Visc(:, ee % m(1,1), ee % m(2,1), ee % m(3,1))
      end associate
    end if
  end subroutine Visc_Grad

  !> Defect of a viscous flux Fl through S whose state is that of field fld at x: against tau . S (the velocity fields) or
  !> k(T) grad T . S (the temperature field), relative to |tau| |S| or to k |grad T| |S|
  real(R8) function Visc_Defect ( fld, x, S, Fl ) result ( dfc )
    integer, intent(in)  :: fld
    real(R8), intent(in) :: x(3), S(3), Fl(nprim)
    real(R8) :: G(3,3), tau(3,3), mu, kl, T, Pst(nprim), ts(3), gT(3), Tdiff, rho, Rg, div
    integer  :: Tint(2), i
    Pst = State ( fld, x )
    rho = sum ( Pst(1:nsc) )
    Rg = Ri_tab(1)
    T = Pst(np) / ( rho * Rg )
    Tint(1) = int(T)
    Tint(2) = Tint(1) + 1
    Tdiff = T - Tint(1)
    call co_k_mi_lam_Wilke_expr ( Pst(1:nsc), rho, Tint, Tdiff, mu, kl )
    if ( fld == 2 ) then
      gT = p0 * gp / ( rho * Rg )
      dfc = abs ( Fl(np) - kl * dot_product ( gT, S ) ) / ( kl * norm2(gT) * norm2(S) )
      return
    end if
    G = Vel_Grad ( fld, x )
    div = G(1,1) + G(2,2) + G(3,3)
    tau = mu * ( G + transpose(G) )
    do i = 1, 3
      tau(i,i) = tau(i,i) - 2.0_R8 / 3.0_R8 * mu * div
    end do
    ts = matmul ( tau, S )
    dfc = maxval ( abs ( Fl(nu:nw) - ts ) ) / ( norm2(tau) * norm2(S) )
    dfc = max ( dfc, abs ( Fl(np) - dot_product ( ts, Pst(nu:nw) ) ) / ( norm2(tau) * norm2(S) * norm2(Pst(nu:nw)) ) )
  end function Visc_Defect

  !> The viscous flux of every piece and of every face of the cut cells and the groups, field fld
  subroutine Viscous_Leg ( fld, wp, wf )
    integer, intent(in)     :: fld
    real(R8), intent(inout) :: wp, wf
    real(R8) :: PH(nprim), PG(nprim), gH(nprim,3), gG(nprim,3), xH(3), xG(3), qH(nprim), qG(nprim), Fv(nprim)
    real(R8) :: P1(nprim), P2(nprim), S(3), xf(3)
    integer  :: p, eo, eb, h(4), gc(4), c, d, side, fi(3), n1(3), n2(3), e1, e2, b
    ! pieces
    do p = 1, size(domain % cut % pc)
      h = domain % cut % pc(p) % h(1:4)
      gc = domain % cut % pc(p) % g
      call Owner_Side ( p, PH, eo )
      call Band_Side ( gc(1), gc(2:4), domain % cut % pc(p) % xp, PG, eb )
      call Visc_Grad ( h(1), eo, .true., gH, xH, qH )
      call Visc_Grad ( gc(1), eb, .false., gG, xG, qG )
      call Cut_Viscous_Flux ( PH, PG, qH, qG, gH, gG, xH, xG, domain % cut % pc(p) % S, 0.0_R8, 0.0_R8, &
                              Sc, Sct, Prt, Prl, .false., Fv )
      wp = max ( wp, Visc_Defect ( fld, domain % cut % pc(p) % xp, domain % cut % pc(p) % S, Fv ) )
    end do
    ! faces of the cut cells and of the members of groups
    do c = 1, size(domain % cut % cl)
      if ( domain % cut % cl(c) % class == 2 ) cycle
      b = domain % cut % cl(c) % c(1)
      do d = 1, 3
        do side = 0, 1
          if ( .not. Face_Cells ( b, domain % cut % cl(c) % c(2:4), d, side, fi, n1, n2 ) ) cycle
          call Cut_Face ( domain, b, d, fi, S, xf )
          if ( norm2(S) == 0.0_R8 ) cycle
          e1 = domain % cut % blk(b) % band_at(n1(1), n1(2), n1(3))
          e2 = domain % cut % blk(b) % band_at(n2(1), n2(2), n2(3))
          if ( e1 == e2 ) cycle
          P1 = domain % blk(b) % P(:, n1(1), n1(2), n1(3))
          P2 = domain % blk(b) % P(:, n2(1), n2(2), n2(3))
          call Visc_Grad ( b, e1, .false., gH, xH, qH )
          call Visc_Grad ( b, e2, .false., gG, xG, qG )
          call Cut_Viscous_Flux ( P1, P2, qH, qG, gH, gG, xH, xG, S, 0.0_R8, 0.0_R8, Sc, Sct, Prt, Prl, .false., Fv )
          wf = max ( wf, Visc_Defect ( fld, 0.5_R8 * ( Pos ( b, n1(1), n1(2), n1(3) ) + Pos ( b, n2(1), n2(2), n2(3) ) ), &
                                       S, Fv ) )
        end do
      end do
    end do
  end subroutine Viscous_Leg

  !> The face of direction d, side 0 (low) or 1 (high), of the cell c of block b: its face index fi and its two cells, n1
  !> below and n2 above; .false. on a boundary face of the block or next to a retired cell
  logical function Face_Cells ( b, c, d, side, fi, n1, n2 ) result ( ok )
    integer, intent(in)  :: b, c(3), d, side
    integer, intent(out) :: fi(3), n1(3), n2(3)
    fi = c
    fi(d) = c(d) - 1 + side
    n1 = fi
    n2 = fi
    n2(d) = fi(d) + 1
    ok = n1(d) >= 1 .and. n2(d) <= domain % blk(b) % dim(d)
    if ( .not. ok ) return
    ok = domain % blk(b) % cut_class(n1(1), n1(2), n1(3)) /= 2 .and. domain % blk(b) % cut_class(n2(1), n2(2), n2(3)) /= 2
  end function Face_Cells

  !> Physical convective flux of the state P through S
  function Phys_Flux ( P, S ) result ( F )
    real(R8), intent(in) :: P(nprim), S(3)
    real(R8) :: F(nprim), rho, un, H
    rho = sum ( P(1:nsc) )
    un = dot_product ( P(nu:nw), S )
    H = cp0 * P(np) / ( rho * Ri_tab(1) ) + 0.5_R8 * dot_product ( P(nu:nw), P(nu:nw) )
    F(1:nsc) = P(1:nsc) * un
    F(nu:nw) = rho * P(nu:nw) * un + P(np) * S
    F(np) = rho * H * un
  end function Phys_Flux

  !> The convective fluxes of field fld: closure of every cut cell (uniform state), or every piece and face against the
  !> physical flux of the exact state at its centroid (the contact)
  subroutine Convective_Leg ( fld, wc, wp, wf )
    integer, intent(in)     :: fld
    real(R8), intent(inout) :: wc, wp, wf
    real(R8) :: PH(nprim), PG(nprim), P1(nprim), P2(nprim), Fl(nprim), Fx(nprim), S(3), xf(3), R(nprim), ref(nprim)
    real(R8) :: h2
    integer  :: p, eo, eb, gc(4), c, d, side, fi(3), n1(3), n2(3), e1, e2, b, q, pp, v
    ! reference sizes of the flux per unit area, component by component: |F_c| over the three axes, of the state at the
    ! centre of the box (the contact is measured against them, component by component, times |S|)
    do v = 1, nprim
      ref(v) = 0.0_R8
    end do
    do q = 1, 3
      S = 0.0_R8
      S(q) = 1.0_R8
      Fx = Phys_Flux ( State ( fld, [0.5_R8, 0.5_R8, 0.5_R8] ), S )
      ref = ref + Fx**2
    end do
    ref = sqrt ( ref )
    ! pieces
    do p = 1, size(domain % cut % pc)
      gc = domain % cut % pc(p) % g
      call Owner_Side ( p, PH, eo )
      call Band_Side ( gc(1), gc(2:4), domain % cut % pc(p) % xp, PG, eb )
      call Cut_Interface_Flux ( PH, PG, domain % cut % pc(p) % S, 1.0_R8, 1.0_R8, 1.0_R8, Fl, where = 'piece' )
      if ( fld == 4 ) then
        Fx = Phys_Flux ( State ( fld, domain % cut % pc(p) % xp ), domain % cut % pc(p) % S )
        wp = max ( wp, maxval ( abs ( Fl - Fx ) / ref ) / norm2 ( domain % cut % pc(p) % S ) )
      end if
    end do
    ! faces, and the closure of each cut cell (uniform state)
    do c = 1, size(domain % cut % cl)
      if ( domain % cut % cl(c) % class == 2 ) cycle
      b = domain % cut % cl(c) % c(1)
      R = 0.0_R8
      do d = 1, 3
        do side = 0, 1
          if ( .not. Face_Cells ( b, domain % cut % cl(c) % c(2:4), d, side, fi, n1, n2 ) ) cycle
          call Cut_Face ( domain, b, d, fi, S, xf )
          call Band_Side ( b, n1, xf, P1, e1 )
          call Band_Side ( b, n2, xf, P2, e2 )
          call Cut_Interface_Flux ( P1, P2, S, 1.0_R8, 1.0_R8, 1.0_R8, Fl, where = 'face' )
          R = R + merge ( 1.0_R8, -1.0_R8, side == 1 ) * Fl
          if ( fld == 4 .and. norm2(S) > 0.0_R8 ) then
            Fx = Phys_Flux ( State ( fld, xf ), S )
            wf = max ( wf, maxval ( abs ( Fl - Fx ) / ref ) / norm2 ( S ) )
          end if
        end do
      end do
      if ( fld /= 3 .or. domain % cut % cl(c) % class /= 1 ) cycle
      do pp = domain % cut % pc_cell_first(c), domain % cut % pc_cell_first(c) + domain % cut % pc_cell_count(c) - 1
        q = domain % cut % pc_cell(pp)
        call Owner_Side ( q, PH, eo )
        gc = domain % cut % pc(q) % g
        call Band_Side ( gc(1), gc(2:4), domain % cut % pc(q) % xp, PG, eb )
        call Cut_Interface_Flux ( PH, PG, domain % cut % pc(q) % S, 1.0_R8, 1.0_R8, 1.0_R8, Fl, where = 'piece' )
        R = R - Fl
      end do
      h2 = domain % blk(b) % vol(domain % cut % cl(c) % c(2), domain % cut % cl(c) % c(3), domain % cut % cl(c) % c(4))
      h2 = h2**(2.0_R8/3.0_R8)
      wc = max ( wc, maxval ( abs ( R ) / ref ) / h2 )
    end do
  end subroutine Convective_Leg

  subroutine Verdict ( k, tol )
    integer, intent(in)  :: k
    real(R8), intent(in) :: tol
    if ( worst(k) <= tol ) then
      write(*,'(1X,A,T60,ES10.2,A,ES8.1,A)') trim(what(k)), worst(k), '  within', tol, '  ok'
    else
      write(*,'(1X,A,T60,ES10.2,A,ES8.1,A)') trim(what(k)), worst(k), '  above', tol, '  FAILED'
      nfail = nfail + 1
    end if
  end subroutine Verdict

end program cut_known_answer_check
