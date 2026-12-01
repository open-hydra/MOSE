!> The cut file of a cut-overlap mesh (boundary codes 105 and 106 of bc.txt), INPUT/<prefix>cut.txt, which the
!> preprocessor writes beside bc.txt. Lines of blank-separated numbers, one record per line:
!>
!>   CUT 1                          format version
!>   # ...                          a free comment
!>   PAIRS np                       then np lines:  H G ratio n_coarser
!>   CELLS nc                       then nc lines:  block i j k class group volume xc yc zc
!>   FACES nf                       then nf lines:  block d i j k Sx Sy Sz xf yf zf
!>   PIECES npc                     then npc lines: Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp
!>   RETIRED nr                     then for each retired cell the line block i j k nd and nd lines Hb Hi Hj Hk weight
!>
!> (MOSE_cut_type in MOSE_Advanced_Types_m says what each field is.) Read_Cut_File reads it into domain % cut and into the
!> class and group arrays of the blocks, and checks it: the version; every block, cell and face index; that the cells a
!> piece or a retired line names have that class in CELLS; that every group is two face neighbours of one block, one with
!> less than half of its volume open and one with half or more; that every cut cell with less than half of its volume open
!> is in a group (the last two within 1e-9 of one half: an open fraction of 0.5 up to round-off is not small); that the
!> donors of a retired cell are cells of their block or of its first layer of ghost cells across one face; and that every
!> cut cell closes: the area vectors of its faces, outward (the open ones of the file, the whole ones of the mesh), minus
!> those of its pieces, which point out of the owner into the cell, sum to at most 1e-9 h^2, h the size of the whole cell
!> (Cut_Size2: the cube root of its volume on a 3-D mesh). It takes the volumes and the area vectors of the whole cells,
!> so it runs
!> after Setup_Metrics and before they are replaced by the open ones.
module MOSE_IO_Cut
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  integer, parameter :: I1 = selected_int_kind(2)   ! the kind of the class arrays of the blocks
  public :: Read_Cut_File, Cut_Size2

  real(R8), parameter :: closure_tol = 1.0e-9_R8      ! closure of a cut cell, in h^2
  ! The merging threshold of cut cells is an open fraction of 0.5 (the writer merges below 0.5 - 1e-12); the fraction is
  ! recomputed here from the printed volumes, so the checks that a fraction is not below it carry this band
  real(R8), parameter :: merge_band = 1.0e-9_R8
  integer,  parameter :: llen_cut = 1024

contains

  !> Read and check the cut file at path. msg is blank when the file is read and passes every check; otherwise it holds the
  !> [ERROR] line of the first error found, and domain % cut is left partly filled.
  subroutine Read_Cut_File ( domain, path, msg )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: MOSE_phase_prefix, nprim
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    character(len=*), intent(in)          :: path
    character(len=:), allocatable, intent(out) :: msg
    ! Local
    character(len=llen_cut) :: line
    character(len=16)       :: key
    character(len=:), allocatable :: name
    integer  :: u, ios, l, ver, n, p, c, f, r, q, b, d, i, j, k, nd, g, ng, m
    integer  :: ia(9), nbf(domain%nb), idx(3), lo(3), hi(3)
    real(R8) :: ra(6), w
    integer, allocatable :: fid(:), gl(:), gfile(:), gcount(:), gline(:,:)
    logical, allocatable :: has_ret(:)
    type(MOSE_cut_type)  :: empty

    msg = ''
    name = trim(MOSE_phase_prefix)//'cut.txt'

    ! ---- what an earlier reading left
    domain % cut = empty
    do b = 1, domain % nb
      if ( allocated(domain % blk(b) % cut_class) ) deallocate ( domain % blk(b) % cut_class )
      if ( allocated(domain % blk(b) % cut_group) ) deallocate ( domain % blk(b) % cut_group )
      if ( allocated(domain % blk(b) % cut_bface) ) deallocate ( domain % blk(b) % cut_bface )
    end do

    open ( newunit = u, file = path, status = 'old', action = 'read', iostat = ios )
    if ( ios /= 0 ) then
      msg = '[ERROR] MOSE: '//name//': cannot open '//trim(path)
      return
    end if
    l = 0

    ! ---- CUT <version>, then the comment line
    if ( .not. Next_Line ( ) ) return
    read ( line, *, iostat = ios ) key, ver
    if ( ios /= 0 .or. trim(key) /= 'CUT' ) then
      call Syntax ( 'the first line, CUT <version>' )
      return
    end if
    if ( ver /= 1 ) then
      msg = '[ERROR] MOSE: '//name//': format version '//Int_Str(ver)//' is not 1'
      close ( u )
      return
    end if
    if ( .not. Next_Line ( ) ) return
    if ( index(adjustl(line), '#') /= 1 ) then
      call Syntax ( 'the comment line, # ...' )
      return
    end if

    ! ---- PAIRS
    if ( .not. Section ( 'PAIRS', n ) ) return
    allocate ( domain % cut % pair(n) )
    do p = 1, n
      if ( .not. Next_Line ( ) ) return
      read ( line, *, iostat = ios ) ia(1:2), w, ia(3)
      if ( ios /= 0 ) then
        call Syntax ( 'a line of PAIRS, H G ratio n_coarser' )
        return
      end if
      if ( ia(1) < 1 .or. ia(1) > domain % nb .or. ia(2) < 1 .or. ia(2) > domain % nb .or. ia(1) == ia(2) ) then
        call Out_Of_Range ( [ia(1), ia(2), 0, 0] )
        return
      end if
      domain % cut % pair(p) = MOSE_cut_pair_type ( H = ia(1), G = ia(2), n_coarser = ia(3), ratio = w )
    end do

    ! ---- CELLS
    if ( .not. Section ( 'CELLS', n ) ) return
    allocate ( domain % cut % cl(n) )
    allocate ( domain % cut % blk(domain % nb) )
    do b = 1, domain % nb
      associate ( dm => domain % blk(b) % dim )
        allocate ( domain % blk(b) % cut_class(dm(1), dm(2), dm(3)), source = 0_I1 )
        allocate ( domain % blk(b) % cut_group(dm(1), dm(2), dm(3)), source = 0 )
      end associate
    end do
    allocate ( fid(n), source = 0 )
    do c = 1, n
      if ( .not. Next_Line ( ) ) return
      read ( line, *, iostat = ios ) ia(1:6), ra(1:4)
      if ( ios /= 0 ) then
        call Syntax ( 'a line of CELLS, block i j k class group volume xc yc zc' )
        return
      end if
      if ( .not. In_Block ( ia(1:4) ) .or. ia(5) < 0 .or. ia(5) > 2 ) then
        call Out_Of_Range ( ia(1:4) )
        return
      end if
      b = ia(1)
      if ( .not. allocated(domain % cut % blk(b) % cell) ) then
        associate ( dm => domain % blk(b) % dim )
          allocate ( domain % cut % blk(b) % cell(dm(1), dm(2), dm(3)), source = 0 )
        end associate
      end if
      if ( domain % cut % blk(b) % cell(ia(2), ia(3), ia(4)) /= 0 ) then
        call Inconsistent ( 'cell '//Cell_Str(ia(1:4))//' is listed twice in CELLS' )
        return
      end if
      domain % cut % blk(b) % cell(ia(2), ia(3), ia(4)) = c
      ! the group id of the file (0: none), numbered below
      if ( ia(6) < 0 ) then
        call Inconsistent ( 'group '//Int_Str(ia(6))//' is negative' )
        return
      end if
      fid(c) = ia(6)
      domain % cut % cl(c) = MOSE_cut_cell_type ( c = ia(1:4), class = ia(5), group = 0, vol = ra(1), xc = ra(2:4) )
      domain % blk(b) % cut_class(ia(2), ia(3), ia(4)) = int(ia(5), I1)
    end do
    ! Groups: the ids of the file (numbered over the whole mesh, so not 1..ng here) in increasing order, numbered 1..ng;
    ! gfile(g) the id of the file, gline(:,g) its first two lines of CELLS in file order, gcount(g) its number of lines
    gl = pack ( [( c, c = 1, n )], fid /= 0 )
    call Sort_Lines ( fid, gl )
    allocate ( gfile(size(gl)), gcount(size(gl)), gline(2,size(gl)), source = 0 )
    ng = 0
    do q = 1, size(gl)
      c = gl(q)
      if ( ng == 0 ) then
        ng = 1
        gfile(ng) = fid(c)
      else if ( fid(c) /= gfile(ng) ) then
        ng = ng + 1
        gfile(ng) = fid(c)
      end if
      gcount(ng) = gcount(ng) + 1
      if ( gcount(ng) <= 2 ) gline(gcount(ng), ng) = c
      domain % cut % cl(c) % group = ng
      associate ( cc => domain % cut % cl(c) % c )
        domain % blk(cc(1)) % cut_group(cc(2), cc(3), cc(4)) = ng
      end associate
    end do

    ! ---- FACES
    if ( .not. Section ( 'FACES', n ) ) return
    allocate ( domain % cut % fc(n) )
    nbf = 0
    do f = 1, n
      if ( .not. Next_Line ( ) ) return
      read ( line, *, iostat = ios ) ia(1:5), ra(1:6)
      if ( ios /= 0 ) then
        call Syntax ( 'a line of FACES, block d i j k Sx Sy Sz xf yf zf' )
        return
      end if
      b = ia(1)
      d = ia(2)
      idx = ia(3:5)
      if ( b < 1 .or. b > domain % nb .or. d < 1 .or. d > 3 ) then
        call Out_Of_Range ( [ia(1), ia(3:5)] )
        return
      end if
      lo = 1
      lo(d) = 0
      hi = domain % blk(b) % dim
      if ( any(idx < lo) .or. any(idx > hi) ) then
        call Out_Of_Range ( [ia(1), ia(3:5)] )
        return
      end if
      if ( .not. allocated(domain % cut % blk(b) % face(d) % at) ) then
        allocate ( domain % cut % blk(b) % face(d) % at(lo(1):hi(1), lo(2):hi(2), lo(3):hi(3)), source = 0 )
      end if
      if ( domain % cut % blk(b) % face(d) % at(idx(1), idx(2), idx(3)) /= 0 ) then
        call Inconsistent ( 'face '//Int_Str(d)//' '//Cell_Str([b, idx])//' is listed twice in FACES' )
        return
      end if
      domain % cut % blk(b) % face(d) % at(idx(1), idx(2), idx(3)) = f
      domain % cut % fc(f) = MOSE_cut_face_type ( b = b, d = d, i = idx(1), j = idx(2), k = idx(3), S = ra(1:3), &
                                                  xf = ra(4:6) )
      if ( idx(d) == 0 .or. idx(d) == hi(d) ) nbf(b) = nbf(b) + 1
    end do
    ! The boundary faces of the blocks among them
    do b = 1, domain % nb
      allocate ( domain % blk(b) % cut_bface(nbf(b)) )
    end do
    nbf = 0
    do f = 1, size(domain % cut % fc)
      associate ( fc => domain % cut % fc(f) )
        idx = [fc % i, fc % j, fc % k]
        if ( idx(fc % d) == 0 .or. idx(fc % d) == domain % blk(fc % b) % dim(fc % d) ) then
          nbf(fc % b) = nbf(fc % b) + 1
          domain % blk(fc % b) % cut_bface(nbf(fc % b)) = MOSE_cut_bface_type ( d = fc % d, i = fc % i, j = fc % j, &
                                                                                k = fc % k, xf = fc % xf )
        end if
      end associate
    end do

    ! ---- PIECES
    if ( .not. Section ( 'PIECES', n ) ) return
    allocate ( domain % cut % pc(n) )
    do p = 1, n
      if ( .not. Next_Line ( ) ) return
      read ( line, *, iostat = ios ) ia(1:9), ra(1:6)
      if ( ios /= 0 ) then
        call Syntax ( 'a line of PIECES, Hb Hi Hj Hk Hf Gb Gi Gj Gk Sx Sy Sz xp yp zp' )
        return
      end if
      if ( .not. In_Block ( ia(1:4) ) .or. ia(5) < 1 .or. ia(5) > 6 ) then
        call Out_Of_Range ( ia(1:4) )
        return
      end if
      ! The cell of the owner lies on its face Hf
      d = ( ia(5) + 1 ) / 2
      if ( ia(1+d) /= merge(1, domain % blk(ia(1)) % dim(d), mod(ia(5), 2) == 1) ) then
        call Out_Of_Range ( ia(1:4) )
        return
      end if
      if ( .not. In_Block ( ia(6:9) ) .or. ia(6) == ia(1) ) then
        call Out_Of_Range ( ia(6:9) )
        return
      end if
      if ( Class_Of ( ia(6:9) ) /= 1 ) then
        call Inconsistent ( 'the cell '//Cell_Str(ia(6:9))//' of a piece is not a cut cell of CELLS' )
        return
      end if
      domain % cut % pc(p) % h = ia(1:5)
      domain % cut % pc(p) % g = ia(6:9)
      domain % cut % pc(p) % S = ra(1:3)
      domain % cut % pc(p) % xp = ra(4:6)
      allocate ( domain % cut % pc(p) % F(nprim, 2), source = 0.0_R8 )
    end do

    ! ---- RETIRED
    if ( .not. Section ( 'RETIRED', n ) ) return
    allocate ( domain % cut % ret(n) )
    allocate ( has_ret(size(domain % cut % cl)), source = .false. )
    do r = 1, n
      if ( .not. Next_Line ( ) ) return
      read ( line, *, iostat = ios ) ia(1:5)
      if ( ios /= 0 ) then
        call Syntax ( 'a line of RETIRED, block i j k nd' )
        return
      end if
      if ( .not. In_Block ( ia(1:4) ) ) then
        call Out_Of_Range ( ia(1:4) )
        return
      end if
      if ( Class_Of ( ia(1:4) ) /= 2 ) then
        call Inconsistent ( 'the cell '//Cell_Str(ia(1:4))//' of RETIRED is not a retired cell of CELLS' )
        return
      end if
      nd = ia(5)
      if ( nd < 1 ) then
        call Syntax ( 'a line of RETIRED, block i j k nd with nd > 0' )
        return
      end if
      c = domain % cut % blk(ia(1)) % cell(ia(2), ia(3), ia(4))
      if ( has_ret(c) ) then
        call Inconsistent ( 'the retired cell '//Cell_Str(ia(1:4))//' has a second line in RETIRED' )
        return
      end if
      has_ret(c) = .true.
      domain % cut % ret(r) % c = ia(1:4)
      domain % cut % ret(r) % nd = nd
      domain % cut % ret(r) % xc = domain % cut % cl(c) % xc
      allocate ( domain % cut % ret(r) % donor(nd, 4), domain % cut % ret(r) % w(nd) )
      do q = 1, nd
        if ( .not. Next_Line ( ) ) return
        read ( line, *, iostat = ios ) ia(6:9), w
        if ( ios /= 0 ) then
          call Syntax ( 'a donor line of RETIRED, Hb Hi Hj Hk weight' )
          return
        end if
        if ( ia(6) < 1 .or. ia(6) > domain % nb ) then
          call Out_Of_Range ( ia(6:9) )
          return
        end if
        ! A cell of the block, or of its first layer of ghost cells across one face: not across an edge or a corner
        m = count ( ia(7:9) < 1 .or. ia(7:9) > domain % blk(ia(6)) % dim )
        if ( m > 1 .or. any(ia(7:9) < 0) .or. any(ia(7:9) > domain % blk(ia(6)) % dim + 1) ) then
          msg = '[ERROR] MOSE: '//name//' retired cell '//Cell_Str(ia(1:4))//': donor '//Cell_Str(ia(6:9))// &
                ' is not a cell of block '//Int_Str(ia(6))//' or of its first ghost layer across one face'
          close ( u )
          return
        end if
        ! not a retired cell (filled in the same pass, by another thread) nor a ghost cell of the cut block (filled
        ! from the retired cells, after them)
        if ( m == 0 ) then
          if ( domain % blk(ia(6)) % cut_class(ia(7), ia(8), ia(9)) == 2 ) then
            msg = '[ERROR] MOSE: '//name//' retired cell '//Cell_Str(ia(1:4))//': donor '//Cell_Str(ia(6:9))// &
                  ' is a retired cell'
            close ( u )
            return
          end if
        else if ( ia(6) == ia(1) ) then
          msg = '[ERROR] MOSE: '//name//' retired cell '//Cell_Str(ia(1:4))//': donor '//Cell_Str(ia(6:9))// &
                ' is a ghost cell of the cut block'
          close ( u )
          return
        end if
        domain % cut % ret(r) % donor(q,:) = ia(6:9)
        domain % cut % ret(r) % w(q) = w
      end do
      ! the weights: trilinear in the cells of the owner, each in [0, 1], their sum 1 to 1e-12
      do q = 1, nd
        w = domain % cut % ret(r) % w(q)
        if ( .not. ( w >= 0.0_R8 .and. w <= 1.0_R8 ) ) then
          msg = '[ERROR] MOSE: '//name//' retired cell '//Cell_Str(ia(1:4))//': weight '//Int_Str(q)//' is '// &
                Real_Str(w, '(ES9.2)')//', not in [0, 1]'
          close ( u )
          return
        end if
      end do
      w = sum ( domain % cut % ret(r) % w ) - 1.0_R8
      if ( .not. ( abs ( w ) <= 1.0e-12_R8 ) ) then
        msg = '[ERROR] MOSE: '//name//' retired cell '//Cell_Str(ia(1:4))//': its weights do not sum to 1: sum - 1 = '// &
              Real_Str(w, '(ES9.2)')//' (tolerance 1e-12)'
        close ( u )
        return
      end if
    end do
    close ( u )

    ! ---- every retired cell of CELLS has its RETIRED lines
    do c = 1, size(domain % cut % cl)
      if ( domain % cut % cl(c) % class == 2 .and. .not. has_ret(c) ) then
        msg = '[ERROR] MOSE: '//name//': retired cell '//Cell_Str(domain % cut % cl(c) % c)//' has no line in RETIRED'
        return
      end if
    end do

    ! ---- the member of a group that is not cut: its volume in the file is the cell's (the group's volume and centroid
    !      are built from the file's figures)
    do c = 1, size(domain % cut % cl)
      associate ( cl => domain % cut % cl(c) )
        if ( cl % class /= 0 .or. cl % group == 0 ) cycle
        w = domain % blk(cl % c(1)) % vol(cl % c(2), cl % c(3), cl % c(4))
        if ( .not. ( abs ( cl % vol - w ) <= 1.0e-9_R8 * w ) ) then
          msg = '[ERROR] MOSE: '//name//': cell '//Cell_Str(cl % c)//' of group '//Int_Str(Group_Id(cl % group))// &
                ' is not cut and its volume '//Real_Str(cl % vol, '(ES12.5)')//' is not the cell''s, '// &
                Real_Str(w, '(ES12.5)')//' (tolerance 1e-9 relative)'
          return
        end if
      end associate
    end do

    ! ---- groups: two face neighbours of one block, one with less than half of its volume open, one with half or more
    !      (within merge_band)
    allocate ( domain % cut % grp(ng) )
    do g = 1, ng
      if ( .not. Pair_Ok ( g ) ) then
        msg = '[ERROR] MOSE: '//name//': group '//Int_Str(Group_Id(g))//' is not a pair of face neighbours of one'// &
              ' block, one with an open fraction below 0.5 and one with 0.5 or more'
        return
      end if
    end do

    ! ---- a cut cell with less than half of its volume open (by more than merge_band) is in a group
    do c = 1, size(domain % cut % cl)
      associate ( cl => domain % cut % cl(c) )
        if ( cl % class /= 1 .or. cl % group /= 0 ) cycle
        w = cl % vol / domain % blk(cl % c(1)) % vol(cl % c(2), cl % c(3), cl % c(4))
        if ( w < 0.5_R8 - merge_band ) then
          msg = '[ERROR] MOSE: '//name//': cut cell '//Cell_Str(cl % c)//' has open fraction '//Real_Str(w, '(F12.10)')// &
                ' below 0.5 and no group'
          return
        end if
      end associate
    end do

    ! ---- the pieces of each cut cell
    n = size(domain % cut % cl)
    allocate ( domain % cut % pc_cell_first(n), domain % cut % pc_cell_count(n), source = 0 )
    allocate ( domain % cut % pc_cell(size(domain % cut % pc)) )
    do p = 1, size(domain % cut % pc)
      c = Line_Of ( domain % cut % pc(p) % g )
      domain % cut % pc_cell_count(c) = domain % cut % pc_cell_count(c) + 1
    end do
    q = 1
    do c = 1, n
      domain % cut % pc_cell_first(c) = q
      q = q + domain % cut % pc_cell_count(c)
    end do
    domain % cut % pc_cell_count = 0
    do p = 1, size(domain % cut % pc)
      c = Line_Of ( domain % cut % pc(p) % g )
      domain % cut % pc_cell(domain % cut % pc_cell_first(c) + domain % cut % pc_cell_count(c)) = p
      domain % cut % pc_cell_count(c) = domain % cut % pc_cell_count(c) + 1
    end do

    ! ---- closure of every cut cell
    do c = 1, n
      associate ( cl => domain % cut % cl(c) )
        if ( cl % class /= 1 ) cycle
        w = Closure ( c )
        if ( w > closure_tol ) then
          msg = '[ERROR] MOSE: '//name//': cut cell '//Cell_Str(cl % c)//' does not close: '//Real_Str(w, '(ES9.2)')// &
                ' h^2 above 1e-9 h^2'
          return
        end if
      end associate
    end do

  contains

    !> The next line of the file into line; .false. (and the message) at its end
    logical function Next_Line ( )
      read ( u, '(A)', iostat = ios ) line
      l = l + 1
      Next_Line = ( ios == 0 )
      if ( .not. Next_Line ) then
        msg = '[ERROR] MOSE: '//name//' line '//Int_Str(l)//': cannot read the line: the file ends before it'
        close ( u )
      end if
    end function Next_Line

    !> The header line of a section, <key> <count>: .false. (and the message) on another line
    logical function Section ( key_expected, count )
      character(len=*), intent(in) :: key_expected
      integer, intent(out)         :: count
      Section = Next_Line ( )
      if ( .not. Section ) return
      read ( line, *, iostat = ios ) key, count
      Section = ( ios == 0 .and. trim(key) == key_expected .and. count >= 0 )
      if ( .not. Section ) call Syntax ( 'the line '//key_expected//' <count>' )
    end function Section

    subroutine Syntax ( what )
      character(len=*), intent(in) :: what
      msg = '[ERROR] MOSE: '//name//' line '//Int_Str(l)//': cannot read '//what
      close ( u )
    end subroutine Syntax

    subroutine Out_Of_Range ( c4 )
      integer, intent(in) :: c4(4)
      msg = '[ERROR] MOSE: '//name//' line '//Int_Str(l)//': block, cell or face index out of range ('// &
            Int_Str(c4(1))//' '//Int_Str(c4(2))//' '//Int_Str(c4(3))//' '//Int_Str(c4(4))//')'
      close ( u )
    end subroutine Out_Of_Range

    subroutine Inconsistent ( what )
      character(len=*), intent(in) :: what
      msg = '[ERROR] MOSE: '//name//' line '//Int_Str(l)//': '//what
      close ( u )
    end subroutine Inconsistent

    logical function In_Block ( c4 )
      integer, intent(in) :: c4(4)
      In_Block = c4(1) >= 1 .and. c4(1) <= domain % nb
      if ( In_Block ) In_Block = all ( c4(2:4) >= 1 .and. c4(2:4) <= domain % blk(c4(1)) % dim )
    end function In_Block

    !> The line of CELLS of a cell, 0 if it is not listed
    integer function Line_Of ( c4 )
      integer, intent(in) :: c4(4)
      Line_Of = 0
      if ( allocated(domain % cut % blk(c4(1)) % cell) ) Line_Of = domain % cut % blk(c4(1)) % cell(c4(2), c4(3), c4(4))
    end function Line_Of

    !> The class of a cell in CELLS, -1 if it is not listed
    integer function Class_Of ( c4 )
      integer, intent(in) :: c4(4)
      integer :: cc
      cc = Line_Of ( c4 )
      Class_Of = -1
      if ( cc > 0 ) Class_Of = domain % cut % cl(cc) % class
    end function Class_Of

    !> The id of the file of the group numbered g here
    integer function Group_Id ( g )
      integer, intent(in) :: g
      Group_Id = gfile(g)
    end function Group_Id

    !> Group g: a pair as the file must give it; then its holder, partner, volume and centroid
    logical function Pair_Ok ( g )
      integer, intent(in) :: g
      integer  :: a1, a2, s, t(4), qq
      real(R8) :: fr(2)
      Pair_Ok = .false.
      if ( gcount(g) /= 2 ) return
      a1 = gline(1,g)
      a2 = gline(2,g)
      associate ( c1 => domain % cut % cl(a1), c2 => domain % cut % cl(a2) )
        if ( c1 % c(1) /= c2 % c(1) .or. sum(abs(c1 % c(2:4) - c2 % c(2:4))) /= 1 ) return
        if ( c1 % class == 2 .or. c2 % class == 2 ) return
        fr(1) = merge ( c1 % vol / domain % blk(c1 % c(1)) % vol(c1 % c(2), c1 % c(3), c1 % c(4)), 1.0_R8, c1 % class == 1 )
        fr(2) = merge ( c2 % vol / domain % blk(c2 % c(1)) % vol(c2 % c(2), c2 % c(3), c2 % c(4)), 1.0_R8, c2 % class == 1 )
        ! one cut cell below one half, the other at or above it within merge_band
        if ( .not. ( ( c1 % class == 1 .and. fr(1) < 0.5_R8 .and. fr(2) >= 0.5_R8 - merge_band ) .or. &
                     ( c2 % class == 1 .and. fr(2) < 0.5_R8 .and. fr(1) >= 0.5_R8 - merge_band ) ) ) return
        ! the holder: the lower (k, j, i)
        s = 1
        do qq = 4, 2, -1
          if ( c1 % c(qq) /= c2 % c(qq) ) then
            s = merge ( 1, 2, c1 % c(qq) < c2 % c(qq) )
            exit
          end if
        end do
        if ( s == 2 ) then
          t = c1 % c
          domain % cut % grp(g) % holder = c2 % c
          domain % cut % grp(g) % partner = t
        else
          domain % cut % grp(g) % holder = c1 % c
          domain % cut % grp(g) % partner = c2 % c
        end if
        domain % cut % grp(g) % vol = c1 % vol + c2 % vol
        domain % cut % grp(g) % xc = ( c1 % vol * c1 % xc + c2 % vol * c2 % xc ) / ( c1 % vol + c2 % vol )
      end associate
      Pair_Ok = .true.
    end function Pair_Ok

    !> Closure of the cut cell of line cc of CELLS, in h^2 (Cut_Size2)
    real(R8) function Closure ( cc )
      integer, intent(in) :: cc
      real(R8) :: s(3)
      integer  :: dd, cell(3), e(3), pp
      associate ( cl => domain % cut % cl(cc) )
        cell = cl % c(2:4)
        s = 0.0_R8
        do dd = 1, 3
          e = 0
          e(dd) = 1
          s = s + Face_S ( cl % c(1), dd, cell ) - Face_S ( cl % c(1), dd, cell - e )
        end do
        do pp = domain % cut % pc_cell_first(cc), domain % cut % pc_cell_first(cc) + domain % cut % pc_cell_count(cc) - 1
          s = s - domain % cut % pc(domain % cut % pc_cell(pp)) % S
        end do
        Closure = norm2 ( s ) / Cut_Size2 ( domain % blk(cl % c(1)), cell )
      end associate
    end function Closure

    !> Area vector, along increasing index, of the face of direction dd at face index fi of block bb: the open one of the
    !> file where it lists the face, the whole one of the mesh otherwise
    function Face_S ( bb, dd, fi ) result ( s )
      integer, intent(in) :: bb, dd, fi(3)
      real(R8) :: s(3)
      integer  :: ff
      ff = 0
      if ( allocated(domain % cut % blk(bb) % face(dd) % at) ) ff = domain % cut % blk(bb) % face(dd) % at(fi(1), fi(2), fi(3))
      if ( ff > 0 ) then
        s = domain % cut % fc(ff) % S
      else
        s = domain % blk(bb) % dir(dd) % f(fi(1), fi(2), fi(3)) % A * domain % blk(bb) % dir(dd) % f(fi(1), fi(2), fi(3)) % N
      end if
    end function Face_S

  end subroutine Read_Cut_File


  !> h^2 of the cell c = (i, j, k) of block blk, the scale of the closure tolerances of the cut file: h the cell size
  !> ATLAS's BCB scales its own closure stop with, V^(1/3) on a 3-D mesh, sqrt(V / t) on a mesh one cell across the third
  !> direction (ndir < 3: a plane or a wedge), t the mean length of the cell's four edges along k. On a thin extrusion
  !> V^(2/3) would be (t / h)^(2/3) h^2, a tolerance stricter than what the preprocessor may write
  real(R8) function Cut_Size2 ( blk, c )
    use MOSE_Advanced_Types_m, only: MOSE_block_type
    use MOSE_Global_m,         only: ndir
    implicit none
    type(MOSE_block_type), intent(in) :: blk
    integer, intent(in)               :: c(3)
    ! Local
    real(R8) :: t
    integer  :: a, b

    if ( ndir == 3 ) then
      Cut_Size2 = blk % vol(c(1), c(2), c(3)) ** ( 2.0_R8 / 3.0_R8 )
    else
      t = 0.0_R8
      do b = 0, 1
        do a = 0, 1
          t = t + norm2 ( blk % node(c(1)-1+a, c(2)-1+b, c(3)) % c - blk % node(c(1)-1+a, c(2)-1+b, c(3)-1) % c )
        end do
      end do
      Cut_Size2 = blk % vol(c(1), c(2), c(3)) / ( 0.25_R8 * t )
    end if

  end function Cut_Size2


  pure function Int_Str ( n ) result ( s )
    integer, intent(in) :: n
    character(len=:), allocatable :: s
    character(len=16) :: buf
    write ( buf, '(I0)' ) n
    s = trim(buf)
  end function Int_Str

  !> Sort the lines idx of CELLS by their group id key(idx), lines of one id in file order (heap sort on the pair)
  subroutine Sort_Lines ( key, idx )
    integer, intent(in)    :: key(:)
    integer, intent(inout) :: idx(:)
    integer :: n, i, last, t
    n = size(idx)
    do i = n / 2, 1, -1
      call Sift ( i, n )
    end do
    do last = n, 2, -1
      t = idx(1)
      idx(1) = idx(last)
      idx(last) = t
      call Sift ( 1, last - 1 )
    end do
  contains
    logical function Before ( a, b )
      integer, intent(in) :: a, b
      Before = key(a) < key(b) .or. ( key(a) == key(b) .and. a < b )
    end function Before
    subroutine Sift ( first, last )
      integer, intent(in) :: first, last
      integer :: root, child, tt
      root = first
      do while ( 2 * root <= last )
        child = 2 * root
        if ( child < last ) then
          if ( Before ( idx(child), idx(child+1) ) ) child = child + 1
        end if
        if ( .not. Before ( idx(root), idx(child) ) ) return
        tt = idx(root)
        idx(root) = idx(child)
        idx(child) = tt
        root = child
      end do
    end subroutine Sift
  end subroutine Sort_Lines

  pure function Real_Str ( x, fmt ) result ( s )
    real(R8), intent(in)         :: x
    character(len=*), intent(in) :: fmt
    character(len=:), allocatable :: s
    character(len=32) :: buf
    write ( buf, fmt ) x
    s = trim(adjustl(buf))
  end function Real_Str

  !> "(b, i, j, k)"
  pure function Cell_Str ( c4 ) result ( s )
    integer, intent(in) :: c4(4)
    character(len=:), allocatable :: s
    s = '('//Int_Str(c4(1))//', '//Int_Str(c4(2))//', '//Int_Str(c4(3))//', '//Int_Str(c4(4))//')'
  end function Cell_Str

end module MOSE_IO_Cut
