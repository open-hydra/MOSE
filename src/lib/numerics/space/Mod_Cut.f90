!> Cut-overlap meshes (boundary codes 105 and 106 of bc.txt, the cut file <prefix>cut.txt) in the solve: the set-up of a
!> grid level and the routines of a stage that the fills, the fluxes, the update and the time step call. A cut-overlap
!> pair joins an owner block H, whose 105 faces lie inside a cut block G, and G, whose cells under H are cut (open in
!> part: class 1) or retired (class 2: filled from H, not advanced). The kernels (positions, least squares, interface and
!> viscous fluxes) are in MOSE_Lib_Cut; the cut file is read by MOSE_IO_Cut.
module MOSE_Mod_Cut
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  public :: Setup_Cut, Check_Connections
  public :: Cut_Band_Fluxes, Cut_Piece_Fluxes, Cut_Piece_Residual_H, Cut_Piece_Residual_G
  public :: Cut_Group_Residuals, Cut_Group_Smoothed, Cut_Group_Ur, Cut_Cell_dt, Cut_Summary

  !> Barth-Jespersen limiter of the least-squares gradients of the cut blocks: the number of (variable, cell, stage)
  !> whose factor was below 1 since the start of the run (Cut_Summary)
  integer(8) :: limiter_count = 0

contains

  !> The cut-overlap set-up of a grid level, after its metrics and the initial state (Wrap_Setup): nothing on a mesh
  !> without 105/106 records and without a cut file. Otherwise the cut file is read and checked, the 105 and 106 records
  !> are checked against it, the pieces are listed by their 105 record, the least-squares cells are set up, the volumes
  !> of the cut cells and the areas of the faces the file lists are replaced by their open parts, the update volume of
  !> every cell is set (a group's, the open part's), the members of a group take one state, and domain % cut % active
  !> is set. error: .true. on a refusal, whose [ERROR] line the first process prints.
  subroutine Setup_Cut ( domain, error )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,    only: MOSE_phase_prefix
    use MOSE_IO_Cut,      only: Read_Cut_File
    use MOSE_Lib_Cut,     only: Setup_Cut_Band, Cut_Edge_List
    use MOSE_Mod_MPI,     only: mpi_is_root
    use MOSE_Config_Types_m, only: obj_space_scheme
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    logical, intent(inout)                :: error
    ! Local
    character(len=:), allocatable :: msg, path, bcname, cutname
    logical :: exists
    integer :: r, nrec, nedge

    path = 'INPUT/'//trim(MOSE_phase_prefix)//'cut.txt'
    bcname = trim(MOSE_phase_prefix)//'bc.txt'
    cutname = trim(MOSE_phase_prefix)//'cut.txt'
    nrec = 0
    do r = 1, domain % nbound
      if ( domain % bc(r) % type == 105 .or. domain % bc(r) % type == 106 ) nrec = nrec + 1
    end do
    inquire ( file = path, exist = exists )
    if ( nrec == 0 .and. .not. exists ) return

    msg = ''
    if ( .not. exists ) then
      msg = '[ERROR] MOSE: INPUT/'//bcname//' holds 105/106 records but INPUT/'//cutname//' is missing'
    else if ( nrec == 0 ) then
      msg = '[ERROR] MOSE: INPUT/'//cutname//' is present but INPUT/'//bcname//' holds no 105/106 record'
    else
      call Read_Cut_File ( domain, path, msg )
      if ( len(msg) == 0 ) call Check_Connections ( domain, bcname, msg )
      if ( len(msg) == 0 ) call Check_Region_Codes ( domain, bcname, msg )
      if ( len(msg) == 0 ) call Check_Retired_Faces ( domain, cutname, msg )
      if ( len(msg) == 0 ) call Check_Records ( domain, bcname, cutname, msg )
      domain % cut % linear_fill = trim(obj_space_scheme % cut_overlap_fill) == 'linear'
      if ( len(msg) == 0 ) call Setup_Cut_Band ( domain, msg )
      if ( len(msg) == 0 ) then
        call Open_Geometry ( domain )
        call Setup_Band_Faces ( domain )
        call Setup_Band_Ghosts ( domain )
        call Consolidate_Groups ( domain )
        call Wall_Distances ( domain )
        call Open_Wall_Distance ( domain )
        call Mark_Late_Records ( domain )
        call Setup_Cut_Quadratic ( domain )
        call Count_Lopsided ( domain )
        call Cut_Edge_List ( domain, nedge )
        if ( mpi_is_root .and. nedge > 0 ) write(*,'(4X,A,I0,A)') 'Cut-overlap: ', nedge, ' ghost cells across &
          &the edges and corners of the blocks in the least-squares stencils (mirror images through their symmetry &
          &faces)'
        domain % cut % active = .true.
        if ( mpi_is_root .and. domain % cut % linear_fill ) then
          write(*,'(4X,A,I0,A,I0,A)') 'Cut-overlap: the ghost cells of the 105 faces filled linearly from ', &
            domain % cut % fill_count(1), ' cells of the cut blocks (', domain % cut % fill_count(2), &
            ' of them outside the band)'
          if ( domain % cut % fill_count(3) > 0 ) &
            write(*,'(4X,A,I0,A)') '[WARNING] MOSE: cut-overlap: ', domain % cut % fill_count(3), ' retired cells or &
              &106 ghost cells take a donor in a ghost cell of a 105 face, whose value they read before its linear fill: &
              &next to them the fill is not exact for a linear field'
        else if ( mpi_is_root ) then
          write(*,'(4X,A)') 'Cut-overlap: the ghost cells of the 105 faces filled with the mean of their donors'' &
            &values (cut-overlap-fill = convex)'
        end if
      end if
    end if
    if ( len(msg) > 0 ) then
      if ( mpi_is_root ) write(*,'(4X,A)') msg
      error = .true.
    end if

  end subroutine Setup_Cut


  !> The connection and periodic records (101, 201) on a retired cell, on either side: the flux of a connection is
  !> computed once and given to both records, and a retired cell takes none, so the other side's share would be lost.
  !> The faces of a connection lie outside every owner (the preprocessor refuses it too); the set-up stops on one. On a
  !> 3-D mesh a 200 face joins its cell to the cell next to the opposite k face of the block (a sector turned by its
  !> angle, or translated), and the record of face 6 computes the flux of the pair once and gives it to both cells: a
  !> retired cell on one side only would leave the other cell's face without its flux or its share lost; the set-up stops
  !> on it too. A face of either kind that the cut file lists (a face of a cut cell that is not whole) stops the set-up as
  !> well: the flux of a connection, computed once, takes the open area of the face of its record's side (Open_Geometry)
  !> and gives it to both sides, whose open areas are equal only under an exact periodicity of the cut; and its index
  !> stencils (the reconstruction with the ghost cells, the central differences of the viscous flux) take the values of
  !> cut cells, which stand at their open centroids, as values at cell centres. For the same stencils a connection may
  !> not reach a cut cell at all, a whole face included (the partner of a group, a whole cell, may carry one), and a 200
  !> face of a 3-D mesh no cut, grouped or retired cell on either side; each with its own text, after those above.
  subroutine Check_Connections ( domain, bcname, msg )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: ndir
    implicit none
    type(MOSE_domain_type), intent(in)         :: domain
    character(len=*), intent(in)               :: bcname
    character(len=:), allocatable, intent(out) :: msg
    ! Local
    integer :: r, side, c(4), o(4), f

    msg = ''
    do r = 1, domain % nbound
      associate ( bc => domain % bc(r) )
        if ( bc % type == 200 ) then
          if ( ndir /= 3 .or. bc % b < 1 .or. bc % b > domain % nb ) cycle
          c = [ bc % b, bc % i, bc % j, bc % k ]
          o = [ bc % b, bc % i, bc % j, domain % blk(bc % b) % dim(3) - bc % k + 1 ]
          if ( Retired ( c ) .neqv. Retired ( o ) ) then
            if ( Retired ( c ) ) then
              o = c
              c(4) = domain % blk(bc % b) % dim(3) - bc % k + 1
            end if
            msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (200) joins the cell '//Cell_Str(c)// &
                  ' to the retired cell '//Cell_Str(o)//' across the k faces of a 3-D mesh: a retired cell takes no flux'
            return
          end if
          if ( Retired ( c ) ) then
            msg = Sector ( c, o )
            return
          end if
          if ( Listed ( c, bc % f ) ) then
            msg = Partly_Closed ( 200, c, bc % f )
            return
          end if
          if ( Listed ( o, 11 - bc % f ) ) then
            msg = Partly_Closed ( 200, o, 11 - bc % f )
            return
          end if
          if ( Cut_Region ( domain, c ) /= 0 ) then
            msg = Sector ( c, o )
            return
          end if
          if ( Cut_Region ( domain, o ) /= 0 ) then
            msg = Sector ( o, c )
            return
          end if
          cycle
        end if
        if ( bc % type /= 101 .and. bc % type /= 201 ) cycle
        do side = 1, 2
          if ( side == 1 ) then
            c = [ bc % b, bc % i, bc % j, bc % k ]
            f = bc % f
          else
            c = [ bc % bs, bc % is, bc % js, bc % ks ]
            f = bc % fs
          end if
          if ( Retired ( c ) ) then
            msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(bc % type)//') joins the retired '// &
                  'cell '//Cell_Str(c)//': the faces of a connection lie outside the owner'
            return
          end if
          if ( Listed ( c, f ) ) then
            msg = Partly_Closed ( bc % type, c, f )
            return
          end if
        end do
        do side = 1, 2
          if ( side == 1 ) then
            c = [ bc % b, bc % i, bc % j, bc % k ]
          else
            c = [ bc % bs, bc % is, bc % js, bc % ks ]
          end if
          if ( Cut_Region ( domain, c ) == 1 ) then
            msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(bc % type)//') joins the cut '// &
                  'cell '//Cell_Str(c)//': the cut region may not reach a connection of the cut block'
            return
          end if
        end do
      end associate
    end do

  contains

    !> The cell (b, i, j, k) = c4 is a retired cell (.false. outside the cells of the mesh)
    logical function Retired ( c4 )
      integer, intent(in) :: c4(4)
      Retired = .false.
      if ( c4(1) < 1 .or. c4(1) > domain % nb ) return
      if ( .not. allocated ( domain % blk(c4(1)) % cut_class ) ) return
      if ( any ( c4(2:4) < 1 ) .or. any ( c4(2:4) > domain % blk(c4(1)) % dim ) ) return
      Retired = domain % blk(c4(1)) % cut_class(c4(2), c4(3), c4(4)) == 2
    end function Retired

    !> Face ff (1 to 6) of the cell (b, i, j, k) = c4 is listed in FACES of the cut file (.false. outside the mesh)
    logical function Listed ( c4, ff )
      integer, intent(in) :: c4(4), ff
      integer :: d, fi(3)
      Listed = .false.
      if ( c4(1) < 1 .or. c4(1) > domain % nb .or. ff < 1 .or. ff > 6 ) return
      if ( .not. allocated ( domain % cut % blk ) ) return
      if ( any ( c4(2:4) < 1 ) .or. any ( c4(2:4) > domain % blk(c4(1)) % dim ) ) return
      d = ( ff + 1 ) / 2
      if ( .not. allocated ( domain % cut % blk(c4(1)) % face(d) % at ) ) return
      fi = c4(2:4)
      if ( mod ( ff, 2 ) == 1 ) fi(d) = fi(d) - 1
      Listed = domain % cut % blk(c4(1)) % face(d) % at(fi(1), fi(2), fi(3)) /= 0
    end function Listed

    !> A 200 record of a 3-D mesh whose cell c4 is cut, grouped or retired; o4 the cell across the k faces
    function Sector ( c4, o4 ) result ( str )
      integer, intent(in) :: c4(4), o4(4)
      character(len=:), allocatable :: str
      character(len=8), parameter :: word(3) = [ 'cut     ', 'retired ', 'grouped ' ]
      str = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (200) joins the '// &
            trim(word(Cut_Region ( domain, c4 )))//' cell '//Cell_Str(c4)//' to the cell '//Cell_Str(o4)// &
            ' across the k faces of a 3-D mesh: a 200 face of a cut, grouped or retired cell is not supported by '// &
            'this version'
    end function Sector

    function Partly_Closed ( code, c4, ff ) result ( str )
      integer, intent(in) :: code, c4(4), ff
      character(len=:), allocatable :: str
      str = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(code)//') lies on face '//Int_Str(ff)// &
            ' of the cut cell '//Cell_Str(c4)//', which the cut file lists (FACES): a connection gives both sides '// &
            'the flux through the open area of one side, from index stencils that read values at open centroids'
    end function Partly_Closed

    function Cell_Str ( c4 ) result ( str )
      integer, intent(in) :: c4(4)
      character(len=:), allocatable :: str
      str = '('//Int_Str(c4(1))//', '//Int_Str(c4(2))//', '//Int_Str(c4(3))//', '//Int_Str(c4(4))//')'
    end function Cell_Str

  end subroutine Check_Connections


  !> Where the cell (b, i, j, k) = c4 stands in the cut region: 1 a cut cell, 2 a retired cell, 3 the partner of a group
  !> (class 0 in a group), 0 any other cell, or one outside the cells of the mesh
  integer function Cut_Region ( domain, c4 )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: c4(4)
    Cut_Region = 0
    if ( c4(1) < 1 .or. c4(1) > domain % nb ) return
    if ( .not. allocated ( domain % blk(c4(1)) % cut_class ) ) return
    if ( any ( c4(2:4) < 1 ) .or. any ( c4(2:4) > domain % blk(c4(1)) % dim ) ) return
    Cut_Region = domain % blk(c4(1)) % cut_class(c4(2), c4(3), c4(4))
    if ( Cut_Region /= 0 .or. .not. allocated ( domain % blk(c4(1)) % cut_group ) ) return
    if ( domain % blk(c4(1)) % cut_group(c4(2), c4(3), c4(4)) /= 0 ) Cut_Region = 3
  end function Cut_Region


  !> The boundary records the cut region does not take: a coupler face (103, 104), an inflow or outflow face (401-408,
  !> 410, 420), a manifold (501) or a wall of 502-506 on a cut, grouped or retired cell. Their routines take the face's
  !> open area but nothing else of the cut (the coupler's flux, the inflow's tables and mass flow, the wall's injection),
  !> and no test runs one there; the set-up stops on the first.
  subroutine Check_Region_Codes ( domain, bcname, msg )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in)         :: domain
    character(len=*), intent(in)               :: bcname
    character(len=:), allocatable, intent(out) :: msg
    ! Local
    integer :: r, w
    character(len=8), parameter :: word(3) = [ 'cut     ', 'retired ', 'grouped ' ]

    msg = ''
    do r = 1, domain % nbound
      associate ( bc => domain % bc(r) )
        select case ( bc % type )
        case ( 103, 104, 401:408, 410, 420, 501:506 )
          w = Cut_Region ( domain, [ bc % b, bc % i, bc % j, bc % k ] )
          if ( w /= 0 ) then
            msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(bc % type)//') lies on the '// &
                  trim(word(w))//' cell ('//Int_Str(bc % b)//', '//Int_Str(bc % i)//', '//Int_Str(bc % j)//', '// &
                  Int_Str(bc % k)//'): boundary code '//Int_Str(bc % type)//' on a cut, grouped or retired cell '// &
                  'is not supported by this version'
            return
          end if
        end select
      end associate
    end do

  end subroutine Check_Region_Codes


  !> The ghost cells that bound the limiter of a least-squares cell of a cut block besides its stencil (e % gb): the first
  !> layer across each 106 face of its members, for the cells of the band and for the donors of the linear fill of the
  !> 105 ghosts (whose limiter and ghost bounds then match their band fluxes'). The 106 ghosts are filled from the owner,
  !> which holds the flow beyond that face; the stencil and the gradient leave them out (their position is the fill's,
  !> not a cell's of the block). On the owner's side nothing changes: its gradient is the regular limited slope along
  !> each index line, whose neighbour across a 105 face is that face's ghost cell already.
  subroutine Setup_Band_Ghosts ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Parameters_m, only: guide
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b

    do b = 1, domain % nb
      if ( allocated ( domain % cut % blk(b) % band ) ) &
        call Ghosts_Of ( b, domain % cut % blk(b) % band, domain % cut % blk(b) % band_at )
      if ( allocated ( domain % cut % blk(b) % fill ) ) &
        call Ghosts_Of ( b, domain % cut % blk(b) % fill, domain % cut % blk(b) % fill_at )
    end do

  contains

    !> gb of the entries ent of the block b, each found through its map at (a member of a group without an entry of its
    !> own through its holder's: the fill's entries name a group by its holder)
    subroutine Ghosts_Of ( b, ent, at )
      integer, intent(in)                     :: b
      type(MOSE_cut_band_type), intent(inout) :: ent(:)
      integer, intent(in)                     :: at(:,:,:)
      ! Local
      integer :: r, c(3), h(3), f, e, gq, pass
      integer, allocatable :: ng(:)

      allocate ( ng(size(ent)), source = 0 )
      do pass = 1, 2
        do r = 1, domain % nbound
          if ( domain % bc(r) % type /= 106 .or. domain % bc(r) % b /= b ) cycle
          c = [ domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k ]
          f = domain % bc(r) % f
          e = at(c(1), c(2), c(3))
          if ( e <= 0 .and. allocated ( domain % blk(b) % cut_group ) ) then
            gq = domain % blk(b) % cut_group(c(1), c(2), c(3))
            if ( gq > 0 ) then
              h = domain % cut % grp(gq) % holder(2:4)
              e = at(h(1), h(2), h(3))
            end if
          end if
          if ( e <= 0 ) cycle
          ng(e) = ng(e) + 1
          if ( pass == 2 ) ent(e) % gb(:, ng(e)) = c - guide(f,:)
        end do
        if ( pass == 1 ) then
          do e = 1, size(ng)
            if ( ng(e) > 0 ) allocate ( ent(e) % gb(3, ng(e)) )
          end do
          ng = 0
        end if
      end do
    end subroutine Ghosts_Of

  end subroutine Setup_Band_Ghosts


  !> The boundary records whose ghost cells Fill_Ghost_Cell fills after the retired cells, from their current fill: a
  !> record on a retired cell, and a record whose ghost fill (Ghost_Local_Record) reads one: the second cell along the
  !> direction of the face of a wall or of a linearly extrapolated face (103, 104, 301, 302, 400, 503-506), the second
  !> and the third of a face extrapolated to second order (502 and the codes of the default branch), the cell next to the
  !> opposite k face behind a 3-D axis face (200), the source cell one layer deep of a connection (101, 201). The mapped
  !> inlet (410) stays in the first loop, which its Pg pass follows: of its cell it reads only the quantities its table
  !> lacks, and no flux takes its ghost cells. The chimera and cut-overlap records (102, 105, 106) have loops of their own.
  subroutine Mark_Late_Records ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,     only: ndir
    use MOSE_Parameters_m, only: guide
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: r, b, c(3), f, bs, cs(3), fs, l, nl
    logical :: late

    if ( allocated ( domain % cut % late ) ) deallocate ( domain % cut % late )
    allocate ( domain % cut % late(domain % nbound), source = .false. )
    do r = 1, domain % nbound
      b = domain % bc(r) % b
      c = [ domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k ]
      f = domain % bc(r) % f
      late = Retired ( b, c )
      select case ( domain % bc(r) % type )
        case ( 102, 105, 106, 410 )
          late = .false.
        case ( 101, 201 )
          bs = domain % bc(r) % bs
          cs = [ domain % bc(r) % is, domain % bc(r) % js, domain % bc(r) % ks ]
          fs = domain % bc(r) % fs
          if ( domain % blk(bs) % dim((fs + 1) / 2) > 1 ) late = late .or. Retired ( bs, cs + guide(fs,:) )
        case ( 0, 300, 401:407, 420 )
          continue
        case ( 200 )
          if ( ndir == 3 ) late = late .or. Retired ( b, [ c(1), c(2), domain % blk(b) % dim(3) - c(3) + 1 ] )
        case ( 103, 104, 301, 302, 400, 503:506 )
          if ( domain % blk(b) % dim((f + 1) / 2) > 1 ) late = late .or. Retired ( b, c + guide(f,:) )
        case default
          nl = min ( 3, domain % blk(b) % dim((f + 1) / 2) )
          do l = 1, nl - 1
            late = late .or. Retired ( b, c + l * guide(f,:) )
          end do
      end select
      domain % cut % late(r) = late
    end do

  contains

    !> The cell (i, j, k) = cc of block bb is a retired cell (.false. outside the cells of the block)
    logical function Retired ( bb, cc )
      integer, intent(in) :: bb, cc(3)
      Retired = .false.
      if ( bb < 1 .or. bb > domain % nb ) return
      if ( .not. allocated ( domain % blk(bb) % cut_class ) ) return
      if ( any ( cc < 1 ) .or. any ( cc > domain % blk(bb) % dim ) ) return
      Retired = domain % blk(bb) % cut_class(cc(1), cc(2), cc(3)) == 2
    end function Retired

  end subroutine Mark_Late_Records


  !> The faces of the retired cells: a retired cell lies wholly inside the owner, so each of its faces lies inside the
  !> owner or on its boundary, where the pieces carry the flux. The file lists every face between a retired cell and a
  !> cell that is not retired, closed (a face it leaves out is read whole and open, and the cut cell's closure refuses
  !> it); the set-up stops on such a face listed open, and on a cell that is neither cut nor retired beside a retired
  !> cell: that cell holds no piece, so the face would be a wall inside the flow.
  subroutine Check_Retired_Faces ( domain, cutname, msg )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in)         :: domain
    character(len=*), intent(in)               :: cutname
    character(len=:), allocatable, intent(out) :: msg
    ! Local
    integer :: c, d, side, b, rc(3), nb(3), fi(3), ff

    msg = ''
    do c = 1, size(domain % cut % cl)
      if ( domain % cut % cl(c) % class /= 2 ) cycle
      b = domain % cut % cl(c) % c(1)
      rc = domain % cut % cl(c) % c(2:4)
      do d = 1, 3
        do side = -1, 1, 2
          nb = rc
          nb(d) = nb(d) + side
          if ( any ( nb < 1 ) .or. any ( nb > domain % blk(b) % dim ) ) cycle
          if ( domain % blk(b) % cut_class(nb(1), nb(2), nb(3)) == 2 ) cycle
          if ( domain % blk(b) % cut_class(nb(1), nb(2), nb(3)) == 0 ) then
            msg = '[ERROR] MOSE: '//cutname//': cell '//Cell_Str(b, nb)//' is neither cut nor retired but has a '// &
                  'face to the retired cell '//Cell_Str(b, rc)//' (an internal wall: the cut misses it)'
            return
          end if
          fi = rc
          fi(d) = max ( rc(d), nb(d) ) - 1
          ff = 0
          if ( allocated ( domain % cut % blk(b) % face(d) % at ) ) ff = domain % cut % blk(b) % face(d) % at(fi(1), fi(2), fi(3))
          if ( ff == 0 ) cycle
          if ( any ( domain % cut % fc(ff) % S /= 0.0_R8 ) ) then
            msg = '[ERROR] MOSE: '//cutname//': the face between cell '//Cell_Str(b, nb)//' and the retired cell '// &
                  Cell_Str(b, rc)//' is listed open in FACES: a face of a retired cell is closed'
            return
          end if
        end do
      end do
    end do

  contains

    function Cell_Str ( bb, x ) result ( str )
      integer, intent(in) :: bb, x(3)
      character(len=:), allocatable :: str
      str = '('//Int_Str(bb)//', '//Int_Str(x(1))//', '//Int_Str(x(2))//', '//Int_Str(x(3))//')'
    end function Cell_Str

  end subroutine Check_Retired_Faces


  !> The 105 and 106 records against the cut file: a donor of a 105 ghost cell is a cell of the cut block that is not
  !> retired and not the partner of a group (a group is named by its holder); a donor of a 106 ghost cell is a cell of
  !> its block or of that block's first layer of ghost cells across one face; the weights of each ghost layer sum to 1 to
  !> 1e-12, each in (0, 1] (105, a blend of the cells of G) or in [0, 1] (106, trilinear in the cells of H); every piece
  !> lies on a 105 face of the owner,
  !> and the pieces of each 105 face make it up: the sum of their area vectors (out of the owner) is the face's own, to
  !> 1e-9 h^2 (h the size of the owner's cell; it catches a piece filed under another cell or face of the owner, and a
  !> 105 face without pieces). Lists the pieces of each 105 record (pc_rec_first, pc_rec_count, pc_rec).
  subroutine Check_Records ( domain, bcname, cutname, msg )
    use MOSE_Advanced_Types_m
    use MOSE_IO_Cut, only: Cut_Size2
    implicit none
    type(MOSE_domain_type), intent(inout)      :: domain
    character(len=*), intent(in)               :: bcname, cutname
    character(len=:), allocatable, intent(out) :: msg
    ! Local
    type(MOSE_cut_map_type), allocatable :: rec_at(:,:)        ! (block, face): the 105 record of each cell of a face
    integer :: r, s, d(4), dm(3), nout, nbad, p, q, h(5), np, dd, fi(3), lay
    real(R8) :: ssum(3), h2, wv
    logical :: ok
    character(len=16) :: buf
    character(len=:), allocatable :: what

    msg = ''
    ! the donors
    do r = 1, domain % nbound
      associate ( bc => domain % bc(r) )
        if ( bc % type /= 105 .and. bc % type /= 106 ) cycle
        do s = 1, sum ( bc % ni )
          d = bc % donorID(s,1:4)
          what = Int_Str(d(1))//', '//Int_Str(d(2))//', '//Int_Str(d(3))//', '//Int_Str(d(4))
          if ( d(1) < 1 .or. d(1) > domain % nb ) then
            msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(bc % type)//'): donor ('//what// &
                  ') is not a cell of a block of the mesh'
            return
          end if
          dm = domain % blk(d(1)) % dim
          if ( bc % type == 105 ) then
            if ( any ( d(2:4) < 1 ) .or. any ( d(2:4) > dm ) ) then
              msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (105): donor ('//what//') is not a cell of '// &
                    'block '//Int_Str(d(1))
              return
            end if
            if ( Is_Retired_Or_Partner ( d ) ) then
              msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (105): donor ('//what//') is a retired '// &
                    'cell or a group partner (a group is named by its holder)'
              return
            end if
          else
            ! two indices outside 1..n, or one outside 0..n+1: not a cell of the block or of its first ghost layer
            nout = count ( d(2:4) < 1 .or. d(2:4) > dm )
            nbad = count ( d(2:4) < 0 .or. d(2:4) > dm + 1 )
            if ( nout > 1 .or. nbad > 0 ) then
              msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (106): donor ('//what//') is not a cell of '// &
                    'block '//Int_Str(d(1))//' or of its first ghost layer across one face'
              return
            end if
            ! not a retired cell (filled after the 106 ghosts) nor a ghost cell of the cut block, the record's
            if ( nout == 0 ) then
              if ( Is_Retired ( d ) ) then
                msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (106): donor ('//what//') is a retired cell'
                return
              end if
            else if ( d(1) == bc % b ) then
              msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' (106): donor ('//what//') is a ghost cell of '// &
                    'the cut block'
              return
            end if
          end if
        end do
        ! the weights, ghost layer by ghost layer
        q = 0
        do lay = 1, 2
          do s = q + 1, q + bc % ni(lay)
            wv = bc % volume_fraction(s)
            if ( bc % type == 105 ) then
              ok = wv > 0.0_R8 .and. wv <= 1.0_R8
            else
              ok = wv >= 0.0_R8 .and. wv <= 1.0_R8
            end if
            if ( .not. ok ) then
              write ( buf, '(ES9.2)' ) wv
              msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(bc % type)//'): weight '// &
                    Int_Str(s - q)//' of ghost layer '//Int_Str(lay)//' is '//trim(adjustl(buf))//', not in '// &
                    merge ( '(0, 1]', '[0, 1]', bc % type == 105 )
              return
            end if
          end do
          wv = sum ( bc % volume_fraction(q + 1:q + bc % ni(lay)) ) - 1.0_R8
          if ( .not. ( abs ( wv ) <= 1.0e-12_R8 ) ) then
            write ( buf, '(ES9.2)' ) wv
            msg = '[ERROR] MOSE: '//bcname//' record '//Int_Str(r)//' ('//Int_Str(bc % type)//'): the weights of '// &
                  'ghost layer '//Int_Str(lay)//' do not sum to 1: sum - 1 = '//trim(adjustl(buf))//' (tolerance 1e-12)'
            return
          end if
          q = q + bc % ni(lay)
        end do
      end associate
    end do

    ! the 105 record of each piece
    allocate ( rec_at(domain % nb, 6) )
    do r = 1, domain % nbound
      associate ( bc => domain % bc(r) )
        if ( bc % type /= 105 ) cycle
        if ( .not. allocated ( rec_at(bc % b, bc % f) % at ) ) then
          dm = domain % blk(bc % b) % dim
          allocate ( rec_at(bc % b, bc % f) % at(dm(1), dm(2), dm(3)), source = 0 )
        end if
        rec_at(bc % b, bc % f) % at(bc % i, bc % j, bc % k) = r
      end associate
    end do
    np = size(domain % cut % pc)
    allocate ( domain % cut % pc_rec_first(domain % nbound), domain % cut % pc_rec_count(domain % nbound), source = 0 )
    allocate ( domain % cut % pc_rec(np) )
    do p = 1, np
      h = domain % cut % pc(p) % h
      r = 0
      if ( h(5) >= 1 .and. h(5) <= 6 ) then
        if ( allocated ( rec_at(h(1), h(5)) % at ) ) r = rec_at(h(1), h(5)) % at(h(2), h(3), h(4))
      end if
      if ( r == 0 ) then
        msg = '[ERROR] MOSE: '//cutname//': piece '//Int_Str(p)//' lies on face '//Int_Str(h(5))//' of cell ('// &
              Int_Str(h(1))//', '//Int_Str(h(2))//', '//Int_Str(h(3))//', '//Int_Str(h(4))//'), which is not a '// &
              '105 record of '//bcname
        return
      end if
      domain % cut % pc_rec_count(r) = domain % cut % pc_rec_count(r) + 1
    end do
    q = 1
    do r = 1, domain % nbound
      domain % cut % pc_rec_first(r) = q
      q = q + domain % cut % pc_rec_count(r)
    end do
    domain % cut % pc_rec_count = 0
    do p = 1, np
      h = domain % cut % pc(p) % h
      r = rec_at(h(1), h(5)) % at(h(2), h(3), h(4))
      domain % cut % pc_rec(domain % cut % pc_rec_first(r) + domain % cut % pc_rec_count(r)) = p
      domain % cut % pc_rec_count(r) = domain % cut % pc_rec_count(r) + 1
    end do

    ! the pieces of each 105 face against the face's area vector (the metric's, along increasing index; out of the owner
    ! on a face 2, 4, 6, into it on a face 1, 3, 5)
    do r = 1, domain % nbound
      associate ( bc => domain % bc(r) )
        if ( bc % type /= 105 ) cycle
        dd = ( bc % f + 1 ) / 2
        fi = [ bc % i, bc % j, bc % k ]
        if ( mod ( bc % f, 2 ) == 1 ) fi(dd) = fi(dd) - 1
        associate ( face => domain % blk(bc % b) % dir(dd) % f(fi(1), fi(2), fi(3)) )
          ssum = - merge ( -1.0_R8, 1.0_R8, mod ( bc % f, 2 ) == 1 ) * face % A * face % N
        end associate
        do q = domain % cut % pc_rec_first(r), domain % cut % pc_rec_first(r) + domain % cut % pc_rec_count(r) - 1
          ssum = ssum + domain % cut % pc(domain % cut % pc_rec(q)) % S
        end do
        h2 = Cut_Size2 ( domain % blk(bc % b), [ bc % i, bc % j, bc % k ] )
        if ( .not. ( norm2 ( ssum ) <= 1.0e-9_R8 * h2 ) ) then
          write ( buf, '(ES9.2)' ) norm2 ( ssum ) / h2
          msg = '[ERROR] MOSE: '//cutname//': the pieces of 105 record '//Int_Str(r)//' (cell ('//Int_Str(bc % b)// &
                ', '//Int_Str(bc % i)//', '//Int_Str(bc % j)//', '//Int_Str(bc % k)//'), face '//Int_Str(bc % f)// &
                ') do not make up its face: '//trim(adjustl(buf))//' h^2 above 1e-9 h^2'
          return
        end if
      end associate
    end do

  contains

    logical function Is_Retired ( c4 )
      integer, intent(in) :: c4(4)
      Is_Retired = .false.
      if ( .not. allocated ( domain % blk(c4(1)) % cut_class ) ) return
      Is_Retired = domain % blk(c4(1)) % cut_class(c4(2), c4(3), c4(4)) == 2
    end function Is_Retired

    logical function Is_Retired_Or_Partner ( c4 )
      integer, intent(in) :: c4(4)
      integer :: g
      Is_Retired_Or_Partner = .false.
      if ( .not. allocated ( domain % blk(c4(1)) % cut_class ) ) return
      if ( domain % blk(c4(1)) % cut_class(c4(2), c4(3), c4(4)) == 2 ) then
        Is_Retired_Or_Partner = .true.
        return
      end if
      g = domain % blk(c4(1)) % cut_group(c4(2), c4(3), c4(4))
      if ( g > 0 ) Is_Retired_Or_Partner = any ( domain % cut % grp(g) % holder /= c4 )
    end function Is_Retired_Or_Partner

  end subroutine Check_Records


  !> The open geometry, after every reader of the whole cells and faces: the volume of a cut cell becomes its open
  !> volume (a retired cell keeps its own); a face the cut file lists takes the area and the normal of its open part (a
  !> closed one area 0, its normal kept); the update volume cut_uvol of every cell of every block: of its group, of its
  !> open part, its own otherwise
  subroutine Open_Geometry ( domain )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: c, f, g, b
    real(R8) :: a

    do c = 1, size(domain % cut % cl)
      associate ( cl => domain % cut % cl(c) )
        if ( cl % class == 1 ) domain % blk(cl % c(1)) % vol(cl % c(2), cl % c(3), cl % c(4)) = cl % vol
      end associate
    end do
    do f = 1, size(domain % cut % fc)
      associate ( fc => domain % cut % fc(f) )
        associate ( face => domain % blk(fc % b) % dir(fc % d) % f(fc % i, fc % j, fc % k) )
          a = norm2 ( fc % S )
          face % A = a
          if ( a > 0.0_R8 ) face % N = fc % S / a
        end associate
      end associate
    end do
    do b = 1, domain % nb
      if ( .not. allocated ( domain % blk(b) % cut_class ) ) cycle
      associate ( dm => domain % blk(b) % dim )
        allocate ( domain % blk(b) % cut_uvol(dm(1), dm(2), dm(3)) )
        domain % blk(b) % cut_uvol = domain % blk(b) % vol(1:dm(1), 1:dm(2), 1:dm(3))
      end associate
    end do
    do g = 1, size(domain % cut % grp)
      associate ( gr => domain % cut % grp(g) )
        domain % blk(gr % holder(1)) % cut_uvol(gr % holder(2), gr % holder(3), gr % holder(4)) = gr % vol
        domain % blk(gr % partner(1)) % cut_uvol(gr % partner(2), gr % partner(3), gr % partner(4)) = gr % vol
      end associate
    end do

  end subroutine Open_Geometry


  !> The walls (301, 302) and the symmetry faces (300) of the cut cells and of the members of the groups: the distance
  !> wy from the plane of the face (through the mean of its nodes, along its normal) of the point where the state of the
  !> cell stands, the centroid of the open part of a cut cell or the centroid of a group. Their viscous fluxes take the
  !> differences across the face over it (BC_Wall_Heat, BC_Wall_Temperature, BC_Symmetry_Visc; the wall state of
  !> Ghost_Wall), where the metric gives the distance of the whole cell's centre.
  subroutine Wall_Distances ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Lib_BC_Fluxes, only: Face_Index
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    type :: cell_line_type
      integer, allocatable :: c(:,:,:)
    end type cell_line_type
    type(cell_line_type), allocatable :: line(:)   ! per block: the line of CELLS of each cut cell
    integer  :: r, c, b, g, dir, fi, fj, fk, a1, a2, a3, lo1, lo2, lo3, hi1, hi2, hi3
    real(R8) :: xs(3), xf(3)

    allocate ( line(domain % nb) )
    do c = 1, size(domain % cut % cl)
      b = domain % cut % cl(c) % c(1)
      if ( domain % cut % cl(c) % class /= 1 ) cycle
      if ( .not. allocated ( line(b) % c ) ) then
        allocate ( line(b) % c(domain % blk(b) % dim(1), domain % blk(b) % dim(2), domain % blk(b) % dim(3)) )
        line(b) % c = 0
      end if
      line(b) % c(domain % cut % cl(c) % c(2), domain % cut % cl(c) % c(3), domain % cut % cl(c) % c(4)) = c
    end do
    do r = 1, domain % nbound
      if ( all ( domain % bc(r) % type /= [300, 301, 302] ) ) cycle
      b = domain % bc(r) % b
      if ( .not. allocated ( domain % blk(b) % cut_class ) ) cycle
      g = domain % blk(b) % cut_group(domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k)
      if ( g > 0 ) then
        xs = domain % cut % grp(g) % xc
      else if ( domain % blk(b) % cut_class(domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k) == 1 ) then
        xs = domain % cut % cl(line(b) % c(domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k)) % xc
      else
        cycle
      end if
      call Face_Index ( domain % bc(r) % f, dir, domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k, fi, fj, fk )
      ! the nodes of the face: the cell's nodes (i - 1 : i, j - 1 : j, k - 1 : k) on the node plane fi, fj or fk
      lo1 = domain % bc(r) % i - 1
      lo2 = domain % bc(r) % j - 1
      lo3 = domain % bc(r) % k - 1
      hi1 = domain % bc(r) % i
      hi2 = domain % bc(r) % j
      hi3 = domain % bc(r) % k
      select case ( dir )
        case ( 1 )
          lo1 = fi
          hi1 = fi
        case ( 2 )
          lo2 = fj
          hi2 = fj
        case default
          lo3 = fk
          hi3 = fk
      end select
      xf = 0.0_R8
      do a3 = lo3, hi3
        do a2 = lo2, hi2
          do a1 = lo1, hi1
            xf = xf + domain % blk(b) % node(a1,a2,a3) % c
          end do
        end do
      end do
      xf = 0.25_R8 * xf
      domain % bc(r) % wy = abs ( dot_product ( xs - xf, domain % blk(b) % dir(dir) % f(fi,fj,fk) % n ) )
    end do

  end subroutine Wall_Distances


  !> The wall distance yn of the turbulence model (Compute_Yn: at the mean of a cell's nodes) of the cut cells and of the
  !> members of the groups, moved to the point where the state of the cell stands (the centroid of the open part of a
  !> cut cell, the centroid of a group): yn + g . (x_s - x_c), g the gradient of yn at the cell from its index neighbours
  !> on either side (the cell itself at a face of the block; along a direction of one cell, none: g normal to the other
  !> two), exact where the nearest wall is a plane. All from the distances of the whole cells, then written. Without
  !> a turbulence model there is no distance (Setup_Metrics).
  subroutine Open_Wall_Distance ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,      only: model
    use MOSE_Lib_Metrics,   only: Yn_Centre, Yn_Point
    use MOSE_Lib_Diffusive, only: Inverse3
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: c, b, i, j, k, d, n, ns, d0, ip, jp, kp, im, jm, km, g
    real(R8) :: xs(3), xc(3), JT(3,3), dy(3), gr(3), a(3), e(3)
    real(R8), allocatable :: yn(:)
    integer,  allocatable :: at(:,:)

    if ( model < 2 ) return
    allocate ( yn(size(domain % cut % cl)), at(4, size(domain % cut % cl)) )
    n = 0
    do c = 1, size(domain % cut % cl)
      b = domain % cut % cl(c) % c(1)
      i = domain % cut % cl(c) % c(2)
      j = domain % cut % cl(c) % c(3)
      k = domain % cut % cl(c) % c(4)
      g = domain % cut % cl(c) % group
      if ( g > 0 ) then
        xs = domain % cut % grp(g) % xc
      else if ( domain % cut % cl(c) % class == 1 ) then
        xs = domain % cut % cl(c) % xc
      else
        cycle
      end if
      xc = Yn_Centre ( domain % blk(b), i, j, k )
      ns = 0
      d0 = 0
      do d = 1, 3
        ip = i
        jp = j
        kp = k
        im = i
        jm = j
        km = k
        select case ( d )
          case ( 1 )
            ip = min ( i + 1, domain % blk(b) % dim(1) )
            im = max ( i - 1, 1 )
          case ( 2 )
            jp = min ( j + 1, domain % blk(b) % dim(2) )
            jm = max ( j - 1, 1 )
          case default
            kp = min ( k + 1, domain % blk(b) % dim(3) )
            km = max ( k - 1, 1 )
        end select
        if ( ip == im .and. jp == jm .and. kp == km ) then
          ns = ns + 1
          d0 = d
          JT(:,d) = 0.0_R8
          dy(d) = 0.0_R8
        else
          JT(:,d) = Yn_Centre ( domain % blk(b), ip, jp, kp ) - Yn_Centre ( domain % blk(b), im, jm, km )
          dy(d) = domain % blk(b) % yn(ip, jp, kp) - domain % blk(b) % yn(im, jm, km)
        end if
      end do
      ! a direction of one cell: the normal to the other two, with no difference along it
      if ( ns > 1 ) cycle
      if ( ns == 1 ) then
        a = JT(:, mod(d0, 3) + 1)
        e = JT(:, mod(d0 + 1, 3) + 1)
        JT(:,d0) = [ a(2)*e(3) - a(3)*e(2), a(3)*e(1) - a(1)*e(3), a(1)*e(2) - a(2)*e(1) ]
      end if
      gr = matmul ( Inverse3 ( transpose ( JT ) ), dy )
      n = n + 1
      at(:,n) = [ b, i, j, k ]
      yn(n) = domain % blk(b) % yn(i, j, k) + dot_product ( gr, Yn_Point ( xs ) - xc )
    end do
    do c = 1, n
      domain % blk(at(1,c)) % yn(at(2,c), at(3,c), at(4,c)) = yn(c)
    end do

  end subroutine Open_Wall_Distance


  !> One state per group (an initial state or a restart from another mesh may differ in the two members): members
  !> whose states differ take the mean of their conserved variables weighted by their open volumes (the rows beyond the
  !> pressure, rho times a turbulence or soot variable, are conserved variables already); members with equal states are
  !> left as they are, bit for bit. Conserved variables, where the fills take primitive ones: the merge replaces the
  !> contents of two cells and keeps their mass, momentum and energy, while a fill interpolates a state and holds none
  subroutine Consolidate_Groups ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: nprim, np, nsc
    use FLINT_Lib_Thermodynamic, only: prim2cons, cons2prim, co_rotot_Rtot, EOS
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: g, m
    integer  :: c(4,2)
    real(R8) :: v(2), cons(nprim), consm(nprim), rho, Rgas, temperature
    real(R8) :: Pm(nprim,2)

    do g = 1, size(domain % cut % grp)
      c(:,1) = domain % cut % grp(g) % holder
      c(:,2) = domain % cut % grp(g) % partner
      do m = 1, 2
        Pm(:,m) = domain % blk(c(1,m)) % P(:, c(2,m), c(3,m), c(4,m))
        v(m) = domain % blk(c(1,m)) % vol(c(2,m), c(3,m), c(4,m))
      end do
      if ( all ( Pm(:,1) == Pm(:,2) ) ) cycle
      consm = 0.0_R8
      do m = 1, 2
        cons(1:np) = prim2cons ( Pm(1:np,m) )
        cons(np+1:nprim) = Pm(np+1:nprim,m)
        consm = consm + v(m) * cons
      end do
      consm = consm / ( v(1) + v(2) )
      call co_rotot_Rtot ( Pm(1:nsc,1), rho, Rgas )
      temperature = EOS ( Pm(np,1), rho, Rgas )
      Pm(1:np,1) = cons2prim ( consm(1:np), temperature )
      Pm(np+1:nprim,1) = consm(np+1:nprim)
      do m = 1, 2
        domain % blk(c(1,m)) % P(:, c(2,m), c(3,m), c(4,m)) = Pm(:,1)
      end do
    end do

  end subroutine Consolidate_Groups


  !> The band faces of every cut block (MOSE_cut_block_type) and the flags of the face loops, the gradient arrays of the
  !> least-squares cells and of the donors of the linear fill, the cells whose step is that of the cut; in a viscous run
  !> the position of the side of a band face that is no least-squares cell
  subroutine Setup_Band_Faces ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: nprim, model
    use MOSE_Lib_Cut,  only: Cut_Face, Cut_Cell_Position
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b, d, i, j, k, n, nf, nc, dm(3), c(3), cr(3), lo(3), hi(3)
    logical :: has

    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % own ) ) cycle
      do n = 1, size(domain % cut % blk(b) % own)
        allocate ( domain % cut % blk(b) % own(n) % g(nprim, 3), source = 0.0_R8 )
        if ( model > 0 ) allocate ( domain % cut % blk(b) % own(n) % gv(nprim, 3), source = 0.0_R8 )
      end do
    end do

    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % fill ) ) cycle
      do n = 1, size(domain % cut % blk(b) % fill)
        allocate ( domain % cut % blk(b) % fill(n) % g(nprim, 3), source = 0.0_R8 )
        allocate ( domain % cut % blk(b) % fill(n) % qb(nprim, 2), source = 0.0_R8 )
      end do
    end do

    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % band ) ) cycle
      associate ( cb => domain % cut % blk(b), blk => domain % blk(b) )
        dm = blk % dim
        do n = 1, size(cb % band)
          allocate ( cb % band(n) % g(nprim, 3), source = 0.0_R8 )
          if ( model > 0 ) allocate ( cb % band(n) % gv(nprim, 3), source = 0.0_R8 )
        end do
        ! the faces between two cells of the block with a least-squares cell on one side
        nf = 0
        do d = 1, 3
          lo = lbound ( blk % dir(d) % f )
          hi = ubound ( blk % dir(d) % f )
          allocate ( blk % cut_bandface(d) % f(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), source = .false. )
          allocate ( cb % bface_at(d) % at(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), source = 0 )
          do k = 1, dm(3)
            do j = 1, dm(2)
              do i = 1, dm(1)
                c = [i, j, k]
                if ( c(d) == dm(d) ) cycle
                cr = c
                cr(d) = c(d) + 1
                if ( cb % band_at(i,j,k) == 0 .and. cb % band_at(cr(1), cr(2), cr(3)) == 0 ) cycle
                nf = nf + 1
                blk % cut_bandface(d) % f(i,j,k) = .true.
                cb % bface_at(d) % at(i,j,k) = nf
              end do
            end do
          end do
        end do
        allocate ( cb % bface(4, nf), cb % bS(3, nf), cb % bxf(3, nf), cb % bflux(nprim, nf) )
        cb % bflux = 0.0_R8
        do d = 1, 3
          do k = 1, dm(3)
            do j = 1, dm(2)
              do i = 1, dm(1)
                n = cb % bface_at(d) % at(i,j,k)
                if ( n == 0 ) cycle
                cb % bface(:, n) = [d, i, j, k]
                call Cut_Face ( domain, b, d, [i, j, k], cb % bS(:, n), cb % bxf(:, n) )
              end do
            end do
          end do
        end do
        if ( model > 0 ) then
          allocate ( cb % bxo(3, nf), source = 0.0_R8 )
          do n = 1, nf
            d = cb % bface(1, n)
            c = cb % bface(2:4, n)
            if ( cb % band_at(c(1), c(2), c(3)) /= 0 ) c(d) = c(d) + 1
            if ( cb % band_at(c(1), c(2), c(3)) /= 0 ) cycle
            cb % bxo(:, n) = Cut_Cell_Position ( domain, b, c(1), c(2), c(3) )
          end do
        end if
        ! the cells, not retired, with a band face
        do nc = 0, 1
          n = 0
          do k = 1, dm(3)
            do j = 1, dm(2)
              do i = 1, dm(1)
                if ( blk % cut_class(i,j,k) == 2 ) cycle
                c = [i, j, k]
                has = .false.
                do d = 1, 3
                  cr = c
                  cr(d) = c(d) - 1
                  if ( c(d) > 1 ) has = has .or. cb % bface_at(d) % at(cr(1), cr(2), cr(3)) > 0
                  if ( c(d) < dm(d) ) has = has .or. cb % bface_at(d) % at(i, j, k) > 0
                end do
                if ( .not. has ) cycle
                n = n + 1
                if ( nc == 1 ) cb % bcell(:, n) = c
              end do
            end do
          end do
          if ( nc == 0 ) allocate ( cb % bcell(3, n) )
        end do
        ! the least-squares cells whose step is that of the cut: groups, cut cells
        n = count ( [( cb % band(i) % nm == 2 .or. &
                       blk % cut_class(cb % band(i) % m(1,1), cb % band(i) % m(2,1), cb % band(i) % m(3,1)) == 1, &
                       i = 1, size(cb % band) )] )
        allocate ( cb % dtc(n) )
        n = 0
        do i = 1, size(cb % band)
          if ( cb % band(i) % nm == 2 .or. &
               blk % cut_class(cb % band(i) % m(1,1), cb % band(i) % m(2,1), cb % band(i) % m(3,1)) == 1 ) then
            n = n + 1
            cb % dtc(n) = i
          end if
        end do
      end associate
    end do

  end subroutine Setup_Band_Faces


  !> Viscous runs: the quadratic least-squares fits (MOSE_Lib_Cut: Cut_Quadratic_Fit) of the viscous variables that the
  !> viscous fluxes of the band faces and of the pieces take: every least-squares cell of a cut block (one index ring, two
  !> where one does not span the quadratic), every cell beside an open band face that is no least-squares cell (vreg,
  !> the same rings) and every owner's cell that holds pieces (two rings: one holds only two layers of the owner along
  !> the normal of its 105 faces). A cell whose two rings do not span a quadratic in the directions of its block takes
  !> its linear least-squares gradient instead (Cut_Quadratic_Fit), counted in the log.
  subroutine Setup_Cut_Quadratic ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: nprim, model
    use MOSE_Lib_Cut,  only: Cut_Quadratic_Fit, Cut_Cell_Position, Cut_Boundary_Records
    use MOSE_Mod_MPI,  only: mpi_is_root
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    real(R8), parameter :: tol = 1.0e-3_R8   ! least over largest eigenvalue of the scaled normal matrix of a fit
    integer  :: b, n, d, s, k, q, nv, cnt(0:2), c(3), cl(3), cr(3), e(2), dm(3)
    real(R8) :: ratio, worst
    type(MOSE_cut_map_type), allocatable :: rec_at(:,:)   ! (block, face): the boundary record of each cell of the face

    if ( model == 0 ) return
    call Cut_Boundary_Records ( domain, rec_at )
    cnt = 0
    worst = huge ( 1.0_R8 )
    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % band ) ) cycle
      associate ( cb => domain % cut % blk(b) )
        dm = domain % blk(b) % dim
        do n = 1, size(cb % band)
          call Cut_Quadratic_Fit ( domain, rec_at, b, cb % band(n), 1, tol, nprim, ratio )
          cnt(cb % band(n) % qring) = cnt(cb % band(n) % qring) + 1
          worst = min ( worst, ratio )
        end do
        ! the cells beside an open band face that are no least-squares cell
        allocate ( cb % vreg_at(dm(1), dm(2), dm(3)), source = 0 )
        nv = 0
        do s = 0, 1
          do n = 1, size(cb % bface, 2)
            if ( all ( cb % bS(:,n) == 0.0_R8 ) ) cycle
            d = cb % bface(1,n)
            cl = cb % bface(2:4,n)
            cr = cl
            cr(d) = cl(d) + 1
            e = [ cb % band_at(cl(1), cl(2), cl(3)), cb % band_at(cr(1), cr(2), cr(3)) ]
            do k = 1, 2
              if ( e(k) > 0 ) cycle
              c = merge ( cl, cr, k == 1 )
              if ( s == 0 ) then
                if ( cb % vreg_at(c(1), c(2), c(3)) /= 0 ) cycle
                nv = nv + 1
                cb % vreg_at(c(1), c(2), c(3)) = nv
              else
                q = cb % vreg_at(c(1), c(2), c(3))
                if ( cb % vreg(q) % nm > 0 ) cycle
                cb % vreg(q) % nm = 1
                cb % vreg(q) % m(:,1) = c
                cb % vreg(q) % xc = Cut_Cell_Position ( domain, b, c(1), c(2), c(3) )
              end if
            end do
          end do
          if ( s == 0 ) allocate ( cb % vreg(nv) )
        end do
        do n = 1, nv
          call Cut_Quadratic_Fit ( domain, rec_at, b, cb % vreg(n), 1, tol, nprim, ratio )
          cnt(cb % vreg(n) % qring) = cnt(cb % vreg(n) % qring) + 1
          worst = min ( worst, ratio )
        end do
      end associate
    end do
    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % own ) ) cycle
      do n = 1, size(domain % cut % blk(b) % own)
        call Cut_Quadratic_Fit ( domain, rec_at, b, domain % cut % blk(b) % own(n), 2, tol, nprim, ratio )
        cnt(domain % cut % blk(b) % own(n) % qring) = cnt(domain % cut % blk(b) % own(n) % qring) + 1
        worst = min ( worst, ratio )
      end do
    end do
    if ( mpi_is_root ) then
      write(*,'(4X,A,I0,A,I0,A,ES9.2,A)') 'Cut-overlap: quadratic fits of the viscous variables for the viscous fluxes of the &
        &cut: ', cnt(1), ' over one index ring, ', cnt(2), ' over two (least eigenvalue ratio ', worst, ')'
      if ( cnt(0) > 0 ) write(*,'(4X,A,I0,A)') '[WARNING] MOSE: cut-overlap: ', cnt(0), ' cells whose neighbours within &
        &two index rings do not span a quadratic: their viscous fluxes take a linear least-squares gradient (first order)'
    end if

  end subroutine Setup_Cut_Quadratic


  !> The log line of the least-squares stencils of the band and of the donors of the linear fill (MOSE_Lib_Cut:
  !> Setup_Cut_Band): those complete (the linear least squares), those that leave out neighbours, by the kinds of the
  !> neighbours (one stencil can leave out several kinds) and by the terms of their quadratic fits (9: every
  !> second-order term; fewer: the points lie on one side of the cell along an axis), and those of them whose points
  !> do not support the fit (the linear least squares, a warning)
  subroutine Count_Lopsided ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Mod_MPI, only: mpi_is_root
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    integer :: b, n, k, nall, nmiss, nlin, kc(5), nt(3:9)

    nall = 0
    nmiss = 0
    nlin = 0
    kc = 0
    nt = 0
    do b = 1, domain % nb
      if ( allocated ( domain % cut % blk(b) % band ) ) then
        do n = 1, size(domain % cut % blk(b) % band)
          call Count_One ( domain % cut % blk(b) % band(n) )
        end do
      end if
      if ( allocated ( domain % cut % blk(b) % fill ) ) then
        do n = 1, size(domain % cut % blk(b) % fill)
          call Count_One ( domain % cut % blk(b) % fill(n) )
        end do
      end if
    end do
    if ( mpi_is_root .and. nall > 0 ) then
      write(*,'(4X,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A,I0,A)') 'Cut-overlap: least-squares cells of the &
        &band and donors of the linear fill: ', nall - nmiss, ' complete stencils (linear), ', nmiss, ' leaving out &
        &neighbours (across 400: ', kc(1), ', 105/106: ', kc(2), ', walls: ', kc(3), ', other faces: ', kc(4), &
        ', edges or corners: ', kc(5), '), whose quadratic fits take 9 terms: ', nt(9), ', 8: ', nt(8), ', 7: ', &
        nt(7), ', fewer: ', sum ( nt(3:6) ), ''
      if ( nlin > 0 ) write(*,'(4X,A,I0,A)') '[WARNING] MOSE: cut-overlap: ', nlin, ' least-squares cells leave out &
        &neighbours and their points do not support a quadratic fit: their gradients take a slope from the curvature &
        &of the field (the linear least squares)'
    end if

  contains

    subroutine Count_One ( e )
      type(MOSE_cut_band_type), intent(in) :: e
      nall = nall + 1
      if ( e % nmiss == 0 ) return
      nmiss = nmiss + 1
      do k = 1, 5
        if ( btest ( e % kmiss, k - 1 ) ) kc(k) = kc(k) + 1
      end do
      if ( e % lop > 0 ) then
        nt(e % lop) = nt(e % lop) + 1
      else
        nlin = nlin + 1
      end if
    end subroutine Count_One

  end subroutine Count_Lopsided


  !> The fluxes of the band faces of every cut block, after Internal_Fluxes (whose face loops leave them out), inside the
  !> parallel region of the stage: the limited least-squares gradient of every least-squares cell (of its quadratic fit
  !> where its stencil leaves out neighbours, MOSE_Lib_Cut: Cut_Lopsided_Weights; and in a viscous run
  !> the unlimited one of its viscous variables), then the flux of every band face (a least-squares side takes its state
  !> at the centroid of the face, P_c + g . (x_f - x_c); a regular side the state of the regular reconstruction,
  !> Reconstruction on its four cells along the index line; the viscous flux, Cut_Viscous_Flux, from the states of the two
  !> cells and their gradients, a regular side's by central differences), then each cell adds its band faces, direction
  !> by direction, the lower face first. No cell is written by two threads, and the order of the sums does not depend on
  !> the number of threads.
  subroutine Cut_Band_Fluxes ( domain )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b

    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % band ) ) cycle
      call Band_Fluxes_Blk ( b, domain % blk(b), domain % cut % blk(b) )
    end do

  end subroutine Cut_Band_Fluxes


  subroutine Band_Fluxes_Blk ( b, blk, cb )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,            only: nprim, model, nsc
    use MOSE_Config_Types_m,      only: obj_rans, obj_soot, obj_sim_param
    use MOSE_Lib_Cut,             only: Cut_LS_Gradient, Cut_Limit_Gradient, Cut_Reconstruct, Cut_Interface_Flux, &
                                        Cut_Viscous_Flux, Cut_Quadratic_Eval, Cut_Lopsided_Gradient
    use MOSE_Lib_Reconstruction,  only: Reconstruction
    implicit none
    integer, intent(in)                          :: b
    type(MOSE_block_type), intent(inout), target :: blk
    type(MOSE_cut_block_type), intent(inout)     :: cb
    ! Local
    integer  :: n, d, q, eL, eR, nact, lo(3), lov(3), cl(3), cr(3), cll(3), crr(3), m(3), dm(3), ev(2)
    integer  :: mL(3), mR(3), ci, cj, ck, si, sj, sk, cd, iv
    real(R8) :: gl(nprim,3), PL(nprim), PR(nprim), PrL(nprim), PrR(nprim), F(nprim), dl4(-1:2)
    real(R8) :: Fv(nprim), gvL(nprim,3), gvR(nprim,3), hvL(nprim,6), hvR(nprim,6), xL(3), xR(3)

    lo = [ lbound(blk % P, 2), lbound(blk % P, 3), lbound(blk % P, 4) ]
    dm = blk % dim
    if ( model > 0 ) lov = [ lbound(blk % Visc, 2), lbound(blk % Visc, 3), lbound(blk % Visc, 4) ]

    ! gradients (nact: a counter of this call, so that the threads share no counter)
    !$omp do schedule(static) private ( n, m, gl, nact ) reduction ( + : limiter_count )
    do n = 1, size(cb % band)
      m = cb % band(n) % m(:,1)
      if ( cb % band(n) % lop > 0 ) then
        call Cut_Lopsided_Gradient ( cb % band(n), blk % P, lo, gl )
      else
        call Cut_LS_Gradient ( cb % band(n), blk % P, lo, gl )
      end if
      if ( model == 2 ) cb % band(n) % gr = sum ( gl(1:nsc,:), dim = 1 )   ! the density's, unlimited, for the sources
      nact = 0
      call Cut_Limit_Gradient ( cb % band(n), blk % P, lo, blk % beta(m(1), m(2), m(3)), gl, nact )
      limiter_count = limiter_count + nact
      cb % band(n) % g = gl
      if ( model > 0 ) then
        call Cut_LS_Gradient ( cb % band(n), blk % Visc, lov, gl )
        cb % band(n) % gv = gl
        call Cut_Quadratic_Eval ( cb % band(n), blk % Visc, lov )
      end if
    end do
    if ( model > 0 ) then
      !$omp do schedule(static) private ( n )
      do n = 1, size(cb % vreg)
        call Cut_Quadratic_Eval ( cb % vreg(n), blk % Visc, lov )
      end do
    end if

    ! face fluxes
    !$omp do schedule(static) private ( n, d, cl, cr, cll, crr, eL, eR, PL, PR, PrL, PrR, F, dl4, ev, Fv, gvL, gvR, xL, xR, &
    !$omp&                              mL, mR, hvL, hvR, iv )
    do n = 1, size(cb % bface, 2)
      if ( all ( cb % bS(:,n) == 0.0_R8 ) ) then
        cb % bflux(:,n) = 0.0_R8
        cycle
      end if
      d = cb % bface(1,n)
      cl = cb % bface(2:4,n)
      cr = cl
      cr(d) = cl(d) + 1
      eL = cb % band_at(cl(1), cl(2), cl(3))
      eR = cb % band_at(cr(1), cr(2), cr(3))
      if ( eL == 0 .or. eR == 0 ) then
        cll = cl
        cll(d) = cl(d) - 1
        crr = cr
        crr(d) = cr(d) + 1
        dl4(-1) = blk % dl(cll(1), cll(2), cll(3)) % c(d)
        dl4( 0) = blk % dl(cl(1),  cl(2),  cl(3))  % c(d)
        dl4( 1) = blk % dl(cr(1),  cr(2),  cr(3))  % c(d)
        dl4( 2) = blk % dl(crr(1), crr(2), crr(3)) % c(d)
        call Reconstruction ( blk % P(:, cll(1), cll(2), cll(3)), blk % P(:, cl(1), cl(2), cl(3)), &
                              blk % P(:, cr(1), cr(2), cr(3)), blk % P(:, crr(1), crr(2), crr(3)), &
                              0.5_R8 * ( dl4(-1) + dl4(0) ), 0.5_R8 * ( dl4(0) + dl4(1) ), &
                              0.5_R8 * ( dl4(1) + dl4(2) ), 0.5_R8 * dl4(0), 0.5_R8 * dl4(1), &
                              blk % beta(cl(1), cl(2), cl(3)), PrL, PrR )
      end if
      if ( eL > 0 ) then
        PL = Cut_Reconstruct ( blk % P(:, cb % band(eL) % m(1,1), cb % band(eL) % m(2,1), cb % band(eL) % m(3,1)), &
                               cb % band(eL) % g, cb % band(eL) % xc, cb % bxf(:,n) )
      else
        PL = PrL
      end if
      if ( eR > 0 ) then
        PR = Cut_Reconstruct ( blk % P(:, cb % band(eR) % m(1,1), cb % band(eR) % m(2,1), cb % band(eR) % m(3,1)), &
                               cb % band(eR) % g, cb % band(eR) % xc, cb % bxf(:,n) )
      else
        PR = PrR
      end if
      ! a state that is not physical: the call again, with the face, stops the run
      ev = 0
      call Cut_Interface_Flux ( PL, PR, cb % bS(:,n), blk % beta(cl(1), cl(2), cl(3)), &
                                blk % Ur(cl(1), cl(2), cl(3)), blk % Ur(cr(1), cr(2), cr(3)), F, event = ev )
      if ( any ( ev /= 0 ) ) &
        call Cut_Interface_Flux ( PL, PR, cb % bS(:,n), blk % beta(cl(1), cl(2), cl(3)), &
                                  blk % Ur(cl(1), cl(2), cl(3)), blk % Ur(cr(1), cr(2), cr(3)), F, &
                                  where = 'band face of block '//Int_Str(b)//' between cell ('//Int_Str(cl(1))//', '// &
                                          Int_Str(cl(2))//', '//Int_Str(cl(3))//') and its +1 neighbour along '// &
                                          'direction '//Int_Str(d) )
      ! the viscous flux of an open face (none between the two members of a group, which add their residuals); the side
      ! of L takes -Fv, the side of R +Fv, and the sums below add bflux to L and take it from R. Each side: the viscous
      ! variables of the cell (a least-squares cell's holder) at its position and the gradient and second derivatives of
      ! its quadratic fit. The state of the face, which the viscosity and the conductivity take: the two states of the
      ! convective flux at its centroid
      if ( model > 0 .and. .not. ( eL > 0 .and. eL == eR ) .and. any ( cb % bS(:,n) /= 0.0_R8 ) ) then
        if ( eL > 0 ) then
          mL = cb % band(eL) % m(:,1)
          gvL = cb % band(eL) % qg
          hvL = cb % band(eL) % qh
          xL = cb % band(eL) % xc
        else
          iv = cb % vreg_at(cl(1), cl(2), cl(3))
          mL = cl
          gvL = cb % vreg(iv) % qg
          hvL = cb % vreg(iv) % qh
          xL = cb % bxo(:,n)
        end if
        if ( eR > 0 ) then
          mR = cb % band(eR) % m(:,1)
          gvR = cb % band(eR) % qg
          hvR = cb % band(eR) % qh
          xR = cb % band(eR) % xc
        else
          iv = cb % vreg_at(cr(1), cr(2), cr(3))
          mR = cr
          gvR = cb % vreg(iv) % qg
          hvR = cb % vreg(iv) % qh
          xR = cb % bxo(:,n)
        end if
        call Cut_Viscous_Flux ( PL, PR, blk % Visc(:, mL(1), mL(2), mL(3)), blk % Visc(:, mR(1), mR(2), mR(3)), &
                                gvL, gvR, xL, xR, cb % bS(:,n), &
                                0.5_R8 * ( blk % yn(cl(1), cl(2), cl(3)) + blk % yn(cr(1), cr(2), cr(3)) ), &
                                0.5_R8 * ( blk % k_rough(cl(1), cl(2), cl(3)) + blk % k_rough(cr(1), cr(2), cr(3)) ), &
                                obj_sim_param % Sc, obj_rans % Sct, obj_rans % Prt, obj_sim_param % Prl, obj_soot % enabled, &
                                Fv, hL = hvL, hR = hvR, xf = cb % bxf(:,n) )
        F = F - Fv
      end if
      cb % bflux(:,n) = F
    end do

    ! sums: each cell its band faces, d = 1..3, the lower face (the cell on its right) first
    ! scalar indices: ifx at -O2 -xHost can miscompile a private index array filled in this loop shape
    !$omp do schedule(static) private ( n, d, ci, cj, ck, si, sj, sk, cd, q )
    do n = 1, size(cb % bcell, 2)
      ci = cb % bcell(1,n)
      cj = cb % bcell(2,n)
      ck = cb % bcell(3,n)
      do d = 1, 3
        si = merge ( 1, 0, d == 1 )
        sj = merge ( 1, 0, d == 2 )
        sk = merge ( 1, 0, d == 3 )
        cd = si * ci + sj * cj + sk * ck
        if ( cd > 1 ) then
          q = cb % bface_at(d) % at(ci - si, cj - sj, ck - sk)
          if ( q > 0 ) blk % R(:, ci, cj, ck) = blk % R(:, ci, cj, ck) - cb % bflux(:,q)
        end if
        if ( cd < dm(d) ) then
          q = cb % bface_at(d) % at(ci, cj, ck)
          if ( q > 0 ) blk % R(:, ci, cj, ck) = blk % R(:, ci, cj, ck) + cb % bflux(:,q)
        end if
      end do
    end do

  end subroutine Band_Fluxes_Blk


  !> The fluxes of the pieces, F(:,1) inviscid and in a viscous run F(:,2) viscous (what each adds to its owner's cell;
  !> its cut cell takes the opposite), inside the parallel region of the stage, after Cut_Band_Fluxes (the gradients of
  !> the cut blocks): the gradient of every owner's cell that holds pieces (Cut_Owner_Gradient; in a viscous run also the
  !> least-squares gradient of its viscous variables, over cells of the owner only), then every piece, the owner's side at
  !> its centroid P_H + g_H . (x_p - x_H), the cut side P_G + g_G . (x_p - x_G); the viscous flux (Cut_Viscous_Flux)
  !> from these two states and the viscous variables and gradients of the two cells at their positions
  subroutine Cut_Piece_Fluxes ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,       only: nprim, model, nsc
    use MOSE_Config_Types_m, only: obj_rans, obj_soot, obj_sim_param
    use MOSE_Lib_Cut,        only: Cut_Owner_Gradient, Cut_Reconstruct, Cut_Interface_Flux, Cut_LS_Gradient, &
                                   Cut_Viscous_Flux, Cut_Quadratic_Eval
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: b, n, p, h(5), g(4), eo, eg, m(3), ev(2), lov(3), lo(3)
    real(R8) :: gl(nprim,3), PH(nprim), PG(nprim), F(nprim), Fv(nprim)

    do b = 1, domain % nb
      if ( .not. allocated ( domain % cut % blk(b) % own ) ) cycle
      if ( model > 0 ) lov = [ lbound(domain % blk(b) % Visc, 2), lbound(domain % blk(b) % Visc, 3), &
                               lbound(domain % blk(b) % Visc, 4) ]
      lo = [ lbound(domain % blk(b) % P, 2), lbound(domain % blk(b) % P, 3), lbound(domain % blk(b) % P, 4) ]
      !$omp do schedule(static) private ( n, m, gl )
      do n = 1, size(domain % cut % blk(b) % own)
        m = domain % cut % blk(b) % own(n) % m(:,1)
        call Cut_Owner_Gradient ( domain % blk(b), m, domain % cut % blk(b) % own(n), &
                                  domain % blk(b) % beta(m(1), m(2), m(3)), gl )
        domain % cut % blk(b) % own(n) % g = gl
        if ( model > 0 ) then
          call Cut_LS_Gradient ( domain % cut % blk(b) % own(n), domain % blk(b) % Visc, lov, gl )
          domain % cut % blk(b) % own(n) % gv = gl
          call Cut_Quadratic_Eval ( domain % cut % blk(b) % own(n), domain % blk(b) % Visc, lov )
        end if
        if ( model == 2 ) then   ! the density's, unlimited, on the same stencil, for the sources
          call Cut_LS_Gradient ( domain % cut % blk(b) % own(n), domain % blk(b) % P, lo, gl )
          domain % cut % blk(b) % own(n) % gr = sum ( gl(1:nsc,:), dim = 1 )
        end if
      end do
    end do

    ! ifx 2023.1 with -check bounds and OpenMP checks the sections passed to the assumed-shape dummy of Cut_Reconstruct
    ! below (P(:, h(2), h(3), h(4)) of block h(1), P(:, m(1), m(2), m(3)) of block g(1)) once at the entry of the
    ! worksharing loop, with the h, g and m of this routine in place of the private ones of the loop, and stops when
    ! these hold no index of blk or P. Hence valid indices here (block 1, cell 1, 1, 1): the loop never reads them.
    h = 1
    g = 1
    m = 1
    !$omp do schedule(static) private ( p, h, g, eo, eg, m, PH, PG, F, ev, Fv )
    do p = 1, size(domain % cut % pc)
      h = domain % cut % pc(p) % h
      g = domain % cut % pc(p) % g
      eo = domain % cut % blk(h(1)) % own_at(h(2), h(3), h(4))
      eg = domain % cut % blk(g(1)) % band_at(g(2), g(3), g(4))
      m = domain % cut % blk(g(1)) % band(eg) % m(:,1)
      PH = Cut_Reconstruct ( domain % blk(h(1)) % P(:, h(2), h(3), h(4)), domain % cut % blk(h(1)) % own(eo) % g, &
                             domain % cut % blk(h(1)) % own(eo) % xc, domain % cut % pc(p) % xp )
      PG = Cut_Reconstruct ( domain % blk(g(1)) % P(:, m(1), m(2), m(3)), domain % cut % blk(g(1)) % band(eg) % g, &
                             domain % cut % blk(g(1)) % band(eg) % xc, domain % cut % pc(p) % xp )
      ! a state that is not physical: the call again, with the piece, stops the run
      ev = 0
      call Cut_Interface_Flux ( PH, PG, domain % cut % pc(p) % S, domain % blk(h(1)) % beta(h(2), h(3), h(4)), &
                                domain % blk(h(1)) % Ur(h(2), h(3), h(4)), domain % blk(g(1)) % Ur(g(2), g(3), g(4)), F, &
                                event = ev )
      if ( any ( ev /= 0 ) ) &
        call Cut_Interface_Flux ( PH, PG, domain % cut % pc(p) % S, domain % blk(h(1)) % beta(h(2), h(3), h(4)), &
                                  domain % blk(h(1)) % Ur(h(2), h(3), h(4)), domain % blk(g(1)) % Ur(g(2), g(3), g(4)), F, &
                                  where = 'piece '//Int_Str(p)//' of the cut file, on face '//Int_Str(h(5))//' of the '// &
                                          'owner cell ('//Int_Str(h(1))//', '//Int_Str(h(2))//', '//Int_Str(h(3))//', '// &
                                          Int_Str(h(4))//') (L), in the cut cell ('//Int_Str(g(1))//', '// &
                                          Int_Str(g(2))//', '//Int_Str(g(3))//', '//Int_Str(g(4))//') (R)' )
      domain % cut % pc(p) % F(:,1) = F
      if ( model > 0 ) then
        ! the owner's side (L) takes -Fv
        call Cut_Viscous_Flux ( PH, PG, domain % blk(h(1)) % Visc(:, h(2), h(3), h(4)), &
                                domain % blk(g(1)) % Visc(:, m(1), m(2), m(3)), &
                                domain % cut % blk(h(1)) % own(eo) % qg, domain % cut % blk(g(1)) % band(eg) % qg, &
                                domain % cut % blk(h(1)) % own(eo) % xc, domain % cut % blk(g(1)) % band(eg) % xc, &
                                domain % cut % pc(p) % S, &
                                0.5_R8 * ( domain % blk(h(1)) % yn(h(2), h(3), h(4)) + &
                                           domain % blk(g(1)) % yn(g(2), g(3), g(4)) ), &
                                0.5_R8 * ( domain % blk(h(1)) % k_rough(h(2), h(3), h(4)) + &
                                           domain % blk(g(1)) % k_rough(g(2), g(3), g(4)) ), &
                                obj_sim_param % Sc, obj_rans % Sct, obj_rans % Prt, obj_sim_param % Prl, obj_soot % enabled, &
                                Fv, hL = domain % cut % blk(h(1)) % own(eo) % qh, hR = domain % cut % blk(g(1)) % band(eg) % qh, &
                                xf = domain % cut % pc(p) % xp )
        domain % cut % pc(p) % F(:,2) = - Fv
      end if
    end do

  end subroutine Cut_Piece_Fluxes


  !> The share of a 105 record r in the residual R of its owner's cell: the sum of the fluxes of its pieces (k = 1
  !> inviscid, 2 viscous), in the order of the cut file
  function Cut_Piece_Residual_H ( domain, r, k ) result ( s )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: nprim
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: r, k
    real(R8)                           :: s(nprim)
    ! Local
    integer :: q

    s = 0.0_R8
    do q = domain % cut % pc_rec_first(r), domain % cut % pc_rec_first(r) + domain % cut % pc_rec_count(r) - 1
      s = s + domain % cut % pc(domain % cut % pc_rec(q)) % F(:,k)
    end do

  end function Cut_Piece_Residual_H


  !> The share of the pieces in the residuals of the cut cells: each cut cell takes the opposite of the sum of the fluxes
  !> of its pieces (k = 1 inviscid, 2 viscous), after the boundary records (inside the parallel region)
  subroutine Cut_Piece_Residual_G ( domain, k )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in)                   :: k
    ! Local
    integer :: c, q, gb, gi, gj, gk

    ! scalar indices: ifx at -O2 -xHost can miscompile a private index array filled in this loop shape
    !$omp do schedule(static) private ( c, q, gb, gi, gj, gk )
    do c = 1, size(domain % cut % cl)
      if ( domain % cut % pc_cell_count(c) == 0 ) cycle
      gb = domain % cut % cl(c) % c(1)
      gi = domain % cut % cl(c) % c(2)
      gj = domain % cut % cl(c) % c(3)
      gk = domain % cut % cl(c) % c(4)
      do q = domain % cut % pc_cell_first(c), domain % cut % pc_cell_first(c) + domain % cut % pc_cell_count(c) - 1
        domain % blk(gb) % R(:, gi, gj, gk) = domain % blk(gb) % R(:, gi, gj, gk) &
                                           - domain % cut % pc(domain % cut % pc_cell(q)) % F(:,k)
      end do
    end do

  end subroutine Cut_Piece_Residual_G


  !> The two members of every group take the sum of their residuals (the update divides it by the volume of the group),
  !> first in the update of a stage (inside the parallel region)
  subroutine Cut_Group_Residuals ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: nprim
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: g, hb, hi, hj, hk, pb, pi, pj, pk
    real(R8) :: s(nprim)

    ! scalar indices: ifx at -O2 -xHost can miscompile a private index array filled in this loop shape
    !$omp do schedule(static) private ( g, hb, hi, hj, hk, pb, pi, pj, pk, s )
    do g = 1, size(domain % cut % grp)
      hb = domain % cut % grp(g) % holder(1)
      hi = domain % cut % grp(g) % holder(2)
      hj = domain % cut % grp(g) % holder(3)
      hk = domain % cut % grp(g) % holder(4)
      pb = domain % cut % grp(g) % partner(1)
      pi = domain % cut % grp(g) % partner(2)
      pj = domain % cut % grp(g) % partner(3)
      pk = domain % cut % grp(g) % partner(4)
      s = domain % blk(hb) % R(:, hi, hj, hk) + domain % blk(pb) % R(:, pi, pj, pk)
      domain % blk(hb) % R(:, hi, hj, hk) = s
      domain % blk(pb) % R(:, pi, pj, pk) = s
    end do

  end subroutine Cut_Group_Residuals


  !> After the residual smoothing: the two members of every group take the mean of their smoothed residuals weighted by
  !> their open volumes (inside the parallel region)
  subroutine Cut_Group_Smoothed ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: nprim
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: g, hb, hi, hj, hk, pb, pi, pj, pk
    real(R8) :: s(nprim), vh, vp

    ! scalar indices: ifx at -O2 -xHost can miscompile a private index array filled in this loop shape
    !$omp do schedule(static) private ( g, hb, hi, hj, hk, pb, pi, pj, pk, s, vh, vp )
    do g = 1, size(domain % cut % grp)
      hb = domain % cut % grp(g) % holder(1)
      hi = domain % cut % grp(g) % holder(2)
      hj = domain % cut % grp(g) % holder(3)
      hk = domain % cut % grp(g) % holder(4)
      pb = domain % cut % grp(g) % partner(1)
      pi = domain % cut % grp(g) % partner(2)
      pj = domain % cut % grp(g) % partner(3)
      pk = domain % cut % grp(g) % partner(4)
      vh = domain % blk(hb) % vol(hi, hj, hk)
      vp = domain % blk(pb) % vol(pi, pj, pk)
      s = ( vh * domain % blk(hb) % R(:, hi, hj, hk) + vp * domain % blk(pb) % R(:, pi, pj, pk) ) / ( vh + vp )
      domain % blk(hb) % R(:, hi, hj, hk) = s
      domain % blk(pb) % R(:, pi, pj, pk) = s
    end do

  end subroutine Cut_Group_Smoothed


  !> The two members of every group take the larger of their reference velocities of the preconditioning (inside the
  !> parallel region)
  subroutine Cut_Group_Ur ( domain )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer  :: g, hb, hi, hj, hk, pb, pi, pj, pk
    real(R8) :: u

    ! scalar indices: ifx at -O2 -xHost can miscompile a private index array filled in this loop shape
    !$omp do schedule(static) private ( g, hb, hi, hj, hk, pb, pi, pj, pk, u )
    do g = 1, size(domain % cut % grp)
      hb = domain % cut % grp(g) % holder(1)
      hi = domain % cut % grp(g) % holder(2)
      hj = domain % cut % grp(g) % holder(3)
      hk = domain % cut % grp(g) % holder(4)
      pb = domain % cut % grp(g) % partner(1)
      pi = domain % cut % grp(g) % partner(2)
      pj = domain % cut % grp(g) % partner(3)
      pk = domain % cut % grp(g) % partner(4)
      u = max ( domain % blk(hb) % Ur(hi, hj, hk), domain % blk(pb) % Ur(pi, pj, pk) )
      domain % blk(hb) % Ur(hi, hj, hk) = u
      domain % blk(pb) % Ur(pi, pj, pk) = u
    end do

  end subroutine Cut_Group_Ur


  !> Inviscid local time step of the least-squares cell e of the cut block b, a group or a cut cell:
  !> cfl 2 V / sum_f lambda_f |S_f| over its open faces (the face between the two members of a group left out) and its
  !> pieces, V its update volume, lambda_f = |u . n_f| + c at its state (with the preconditioning, the rule of Compute_dt).
  !> On a mesh of two directions (ndir = 2) the faces across the third, along which no wave limits the step, are left
  !> out, as Compute_dt sums over the ndir directions only. rate_v: the squared inverse width of the open cell for the
  !> viscous part of the step, (sum_f |S_f|)^2 / (4 ndir V^2) over the same faces and pieces, in the place of
  !> sum_d |grad xi_d|^2 of Compute_dt: equal on a square or cubic cell; on a cube open by one half across one direction
  !> 5.33 / h^2 against 6 / h^2
  function Cut_Cell_dt ( domain, b, e, cfl, rate_v ) result ( dt )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,           only: nsc, nu, nw, np, ndir
    use MOSE_Config_Types_m,     only: obj_prec
    use MOSE_Lib_Cut,            only: Cut_Face
    use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_ss
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: b, e
    real(R8), intent(in)               :: cfl
    real(R8), intent(out), optional    :: rate_v
    real(R8)                           :: dt
    ! Local
    integer  :: mm, d, side, fi(3), nb(3), cc, q
    real(R8) :: rho, Rgas, sound, alpha, beta, Ur, vel(3), S(3), xf(3), a, rate, sum_s, vol
    integer  :: m(3,2), nm

    nm = domain % cut % blk(b) % band(e) % nm
    m = domain % cut % blk(b) % band(e) % m
    call co_rotot_Rtot ( domain % blk(b) % P(1:nsc, m(1,1), m(2,1), m(3,1)), rho, Rgas )
    sound = f_ss ( domain % blk(b) % P(1:nsc, m(1,1), m(2,1), m(3,1)), domain % blk(b) % P(np, m(1,1), m(2,1), m(3,1)), &
                   rho, Rgas )
    vel = domain % blk(b) % P(nu:nw, m(1,1), m(2,1), m(3,1))
    Ur = domain % blk(b) % Ur(m(1,1), m(2,1), m(3,1))
    if ( obj_prec % enabled ) then
      beta = 1.0_R8 / sound**2
      alpha = 0.5_R8 * ( 1.0_R8 - beta * Ur**2 )
    end if
    rate = 0.0_R8
    sum_s = 0.0_R8
    do mm = 1, nm
      do d = 1, ndir
        do side = 0, 1
          ! the face of the member across which lies nb; the face between the two members is left out
          nb = m(:,mm)
          nb(d) = nb(d) - 1 + 2 * side
          if ( nm == 2 ) then
            if ( all ( nb == m(:, 3 - mm) ) ) cycle
          end if
          fi = m(:,mm)
          fi(d) = fi(d) - 1 + side
          call Cut_Face ( domain, b, d, fi, S, xf )
          rate = rate + Lambda ( S )
          sum_s = sum_s + norm2 ( S )
        end do
      end do
      cc = 0
      if ( allocated ( domain % cut % blk(b) % cell ) ) cc = domain % cut % blk(b) % cell(m(1,mm), m(2,mm), m(3,mm))
      if ( cc == 0 ) cycle
      do q = domain % cut % pc_cell_first(cc), domain % cut % pc_cell_first(cc) + domain % cut % pc_cell_count(cc) - 1
        rate = rate + Lambda ( domain % cut % pc(domain % cut % pc_cell(q)) % S )
        sum_s = sum_s + norm2 ( domain % cut % pc(domain % cut % pc_cell(q)) % S )
      end do
    end do
    vol = domain % blk(b) % cut_uvol(m(1,1), m(2,1), m(3,1))
    dt = huge ( 1.0_R8 )
    if ( rate > 0.0_R8 ) dt = cfl * 2.0_R8 * vol / rate
    if ( present ( rate_v ) ) rate_v = sum_s**2 / ( 4.0_R8 * ndir * vol**2 )

  contains

    !> lambda |S| of a face or piece of area vector S
    real(R8) function Lambda ( Sv )
      real(R8), intent(in) :: Sv(3)
      real(R8) :: area, un, c_star
      area = norm2 ( Sv )
      Lambda = 0.0_R8
      if ( area == 0.0_R8 ) return
      un = abs ( dot_product ( vel, Sv ) ) / area
      if ( obj_prec % enabled ) then
        c_star = sqrt ( alpha**2 * un**2 + Ur**2 )
        Lambda = ( un * ( 1.0_R8 - alpha ) + c_star ) * area
      else
        Lambda = ( un + sound ) * area
      end if
    end function Lambda

  end function Cut_Cell_dt


  !> The lines of the cut-overlap mesh in the summary at the end of a run: the limiter count, and the boundary records
  !> whose ghost cells are filled after the retired cells (Mark_Late_Records), on a retired cell or beside one
  subroutine Cut_Summary ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Mod_MPI, only: mpi_is_root
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    integer :: r, non, nbeside
    if ( .not. domain % cut % active .or. .not. mpi_is_root ) return
    write(*,'(A,I0)') ' Cut-overlap: limited least-squares gradients (variable, cell, stage): ', limiter_count
    non = 0
    nbeside = 0
    do r = 1, domain % nbound
      if ( .not. domain % cut % late(r) ) cycle
      if ( domain % blk(domain % bc(r) % b) % cut_class(domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k) &
           == 2 ) then
        non = non + 1
      else
        nbeside = nbeside + 1
      end if
    end do
    write(*,'(A,I0,A,I0,A)') ' Cut-overlap: boundary records filled after the retired cells: ', non, &
                             ' on a retired cell, ', nbeside, ' beside one'
  end subroutine Cut_Summary


  pure function Int_Str ( n ) result ( s )
    integer, intent(in) :: n
    character(len=:), allocatable :: s
    character(len=16) :: buf
    write ( buf, '(I0)' ) n
    s = trim(buf)
  end function Int_Str

end module MOSE_Mod_Cut
