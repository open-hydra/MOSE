!> Cut-overlap meshes (boundary codes 105 and 106): the positions of the cells, the least-squares gradients and the fluxes
!> of the faces and pieces of the cut (MOSE_cut_type in MOSE_Advanced_Types_m, read by MOSE_IO_Cut).
!>
!> Positions. Near the cut the gradients and the reconstructed states take, for each cell, the point its value stands for:
!> for a cell that the cut file lists, its position there (the centroid of the open volume of a cut cell; for a member of a
!> group, the centroid of the group); for any other cell the centroid of its volume bounded by its faces, each split into
!> four triangles about the mean of its four nodes (Cell_Centroid24, the definition the preprocessor writes for the cells it
!> lists whole). The node mean of the regular scheme is not that centroid on a sheared, wedge or twisted cell.
!>
!> Least squares (Setup_Cut_Band). The cells of a cut block within one cell (across a face, an edge or a corner) of a cut
!> cell, of a retired cell or of a group, retired cells left out, take their gradient from weighted least squares over
!> their 26 neighbours (a group over the neighbours of its two members, as one cell), each at its position, a group once,
!> by its holder, with the weight 1/|x_n - x_c|^2: exact for a linear field. A neighbour across one boundary face of the
!> block (a face ghost) is in the stencil where its value is that of a point: across a connection (101, 201) the cell it
!> copies, at that cell's position moved by the offset between the two faces; behind a symmetry face (300) and in a
!> direction of one cell without boundary (0), the mirror image of the boundary cell's position through the plane of the
!> face; on the k faces of a wedge one cell thick (200), the cell turned by the wedge angle. A neighbour across an edge or
!> a corner of the block (an edge ghost) is in it where every face it crosses is 300 or 0: the cell of the block it
!> images, mirrored through the plane of each face crossed in turn, its velocity reflected through each 300 face (the
!> edge list of each block, Cut_Edge_List, filled at every stage by Fill_Cut_Edges of MOSE_Lib_Ghost): next to two
!> symmetry planes the stencil keeps the symmetry of the 26 neighbours, and a field that varies along the planes only
!> takes no slope across them. Other ghost cells (walls, inflow and outflow, 102, 105, 106, an edge or a corner across
!> any other face) are not in it, nor a point at the position of the cell. A stencil that leaves out a ghost cell is
!> not symmetric about the cell: its linear least squares take a slope from the curvature of the field (next to an
!> extrapolated face, a slope across the face from the curvature along it). A cell of the band or a donor of the linear
!> fill whose stencil leaves one out (nmiss, with its kinds kmiss) takes its gradient from a weighted quadratic fit
!> over the same points instead (Cut_Lopsided_Weights): the second-order terms that the points support, exact for a
!> field that varies along one axis only where its points lie on three planes normal to it. Only that gradient is
!> taken, limited as the linear one; a cell whose points do not support the fit keeps the linear least squares. The
!> cells of an owner that hold pieces take theirs, for the sources of Spalart-Allmaras, from least squares over the
!> cells of the owner around them and the same face and edge ghosts (on a wedge one cell thick the turned cells give
!> the third direction); never a ghost cell behind a 105 face, which holds a convex blend of the cut block, not exact
!> for a linear field.
!>
!> Viscous fits (Setup_Cut_Quadratic in MOSE_Mod_Cut, Cut_Quadratic_Fit). The viscous fluxes of the band faces and of the
!> pieces take each side's gradient at the centroid of the face or piece from a weighted quadratic least-squares fit of
!> the viscous variables of its cell: the least-squares cells, the cells beside an open band face that are none, the
!> owner's cells that hold pieces, over the same kinds of points (one or two index rings, the same face and edge ghosts
!> within one index, never one
!> behind a 105 face): second order in the flux. The linear gradients above stay those of the sources of
!> Spalart-Allmaras and of the symmetry faces.
!>
!> States. The convective flux of a face or piece takes the state of each side at its centroid, reconstructed with a
!> limited gradient: on the cut block the least-squares gradient limited by Barth and Jespersen (Cut_Limit_Gradient), on the
!> owner the limited slopes of the regular reconstruction along its index lines, each variable that must stay positive
!> scaled by a factor of its own so that its values at the pieces do (Cut_Owner_Gradient); the partial densities are
!> kept within [0, 2 rho_s] of the cell at every
!> point where the cell's state is taken (on the owner also the turbulence variables of a one- or two-equation model).
module MOSE_Lib_Cut
  use iso_fortran_env, only: R8 => real64

  implicit none
  private

  integer, parameter :: I1 = selected_int_kind(2)   ! the kind of the class arrays of the blocks
  public :: Cell_Centroid24, Cut_Cell_Position, Cut_Face, Setup_Cut_Band, Cut_LS_Gradient, Cut_Limit_Gradient
  public :: Cut_Owner_Gradient, Cut_Reconstruct
  public :: Cut_Interface_Flux, Cut_Viscous_Flux
  public :: Cut_Holder, Cut_Group_Volume
  public :: Ghost_Centroid24, Cut_Stencil_Bounds
  public :: Cut_Quadratic_Fit, Cut_Quadratic_Eval, Cut_Boundary_Records, Cut_Edge_List, Cut_Lopsided_Gradient

  ! least over largest eigenvalue of the normal matrix of the quadratic fit of a stencil that leaves out neighbours
  ! (Cut_Lopsided_Weights): the test of the viscous fits (MOSE_Mod_Cut: Setup_Cut_Quadratic)
  real(R8), parameter :: lop_tol = 1.0e-3_R8

  ! The corners of the six faces of a cell, each in a cyclic order that turns the same way about the outward normal, as
  ! node numbers of Compute_Metric_Tensor, 1 + 4 a + 2 b + c at the corner (a, b, c) along (i, j, k): i-, i+, j-, j+, k-, k+
  integer, parameter :: face_corners(4,6) = reshape ( [ 1, 2, 4, 3,   5, 7, 8, 6,   1, 5, 6, 2, &
                                                        3, 4, 8, 7,   1, 3, 7, 5,   2, 6, 8, 4 ], [4, 6] )

contains

  !> Volume V24 and centroid x24 of a hexahedral cell bounded by its six faces, each split into four triangles about the
  !> mean of its four nodes: the sum over the 24 tetrahedra between those triangles and the mean of the eight nodes. N(:,n):
  !> the nodes in the order of Compute_Metric_Tensor. The volume is that of Compute_Metric_Tensor (the integral of det J of
  !> the trilinear cell); the centroid is not the trilinear one on a cell with twisted faces. Computed from the nodes
  !> relative to their mean, so that its rounding is that of the size of the cell.
  pure subroutine Cell_Centroid24 ( N, x24, V24 )
    implicit none
    real(R8), intent(in)  :: N(3,8)
    real(R8), intent(out) :: x24(3), V24
    ! Local
    real(R8) :: c(3), r(3,8), m(3), a(3), b(3), v, s, mom(3)
    integer  :: f, e

    c = 0.125_R8 * ( N(:,1) + N(:,2) + N(:,3) + N(:,4) + N(:,5) + N(:,6) + N(:,7) + N(:,8) )
    do e = 1, 8
      r(:,e) = N(:,e) - c
    end do
    s = 0.0_R8
    mom = 0.0_R8
    do f = 1, 6
      m = 0.25_R8 * ( r(:,face_corners(1,f)) + r(:,face_corners(2,f)) + r(:,face_corners(3,f)) + r(:,face_corners(4,f)) )
      do e = 1, 4
        a = r(:,face_corners(e,f))
        b = r(:,face_corners(mod(e,4)+1,f))
        v = dot_product ( m, Cross ( a, b ) ) / 6.0_R8
        s = s + v
        mom = mom + v * ( m + a + b )
      end do
    end do
    V24 = abs ( s )
    x24 = c + 0.25_R8 * mom / s

  end subroutine Cell_Centroid24


  !> The position the cell (i, j, k) of block b of a cut-overlap mesh stands for (see the head of the module)
  function Cut_Cell_Position ( domain, b, i, j, k ) result ( x )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: b, i, j, k
    real(R8)                           :: x(3)
    ! Local
    real(R8) :: N(3,8), V
    integer  :: c, g, a1, a2, a3

    g = 0
    if ( allocated(domain % blk(b) % cut_group) ) g = domain % blk(b) % cut_group(i,j,k)
    if ( g > 0 ) then
      x = domain % cut % grp(g) % xc
      return
    end if
    c = 0
    if ( allocated(domain % cut % blk) ) then
      if ( allocated(domain % cut % blk(b) % cell) ) c = domain % cut % blk(b) % cell(i,j,k)
    end if
    if ( c > 0 ) then
      x = domain % cut % cl(c) % xc
      return
    end if
    do a1 = 0, 1
      do a2 = 0, 1
        do a3 = 0, 1
          N(:, 1 + 4*a1 + 2*a2 + a3) = domain % blk(b) % node(i-1+a1, j-1+a2, k-1+a3) % c
        end do
      end do
    end do
    call Cell_Centroid24 ( N, x, V )

  end function Cut_Cell_Position


  !> Position of the ghost cell of layer l (1 or 2) behind face f of the cell c of a block: the 24-tetrahedron centroid of
  !> the cell whose nodes continue the block's linearly along the index direction of the face (the preprocessor's
  !> ghost nodes and the target of its fill weights). The block holds no ghost node: they are extrapolated here.
  function Ghost_Centroid24 ( blk, c, f, l ) result ( x )
    use MOSE_Advanced_Types_m, only: MOSE_block_type
    use MOSE_Parameters_m,     only: guide
    implicit none
    type(MOSE_block_type), intent(in) :: blk
    integer, intent(in)               :: c(3), f, l
    real(R8)                          :: x(3)
    ! Local
    real(R8) :: N(3,8), V
    integer  :: g(3), q(3), d, a1, a2, a3, nd, s, q0(3), q1(3)

    d = ( f + 1 ) / 2
    nd = blk % dim(d)
    g = c - l * guide(f,:)
    do a1 = 0, 1
      do a2 = 0, 1
        do a3 = 0, 1
          q = g - 1 + [a1, a2, a3]
          if ( q(d) >= 0 .and. q(d) <= nd ) then
            N(:, 1 + 4*a1 + 2*a2 + a3) = blk % node(q(1), q(2), q(3)) % c
            cycle
          end if
          q0 = q
          q1 = q
          if ( q(d) < 0 ) then
            q0(d) = 0
            q1(d) = 1
            s = -q(d)
          else
            q0(d) = nd
            q1(d) = nd - 1
            s = q(d) - nd
          end if
          N(:, 1 + 4*a1 + 2*a2 + a3) = blk % node(q0(1), q0(2), q0(3)) % c + real(s, R8) &
                                     * ( blk % node(q0(1), q0(2), q0(3)) % c - blk % node(q1(1), q1(2), q1(3)) % c )
        end do
      end do
    end do
    call Cell_Centroid24 ( N, x, V )

  end function Ghost_Centroid24


  !> The least-squares cells of every block of a cut-overlap mesh (see the head of the module) with their positions,
  !> stencils, weights and the points where the fluxes take their states: domain % cut % blk(b) % band (the cut block) and
  !> % own (the owner), and the entry of each cell in them, band_at and own_at. msg: blank, or the [ERROR] line of a
  !> stencil that does not span three directions.
  subroutine Setup_Cut_Band ( domain, msg )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout)      :: domain
    character(len=:), allocatable, intent(out) :: msg
    ! Local
    integer :: b, i, j, k, n, ne, g, p, c, h(4), dm(3)
    logical, allocatable :: special(:,:,:), inband(:,:,:)
    integer, allocatable :: np_of(:)
    type(MOSE_cut_map_type), allocatable :: rec_at(:,:)   ! (block, face): the boundary record of each cell of the face

    msg = ''

    ! the boundary records, for the face ghosts of the stencils of the cut blocks
    call Cut_Boundary_Records ( domain, rec_at )

    ! ---- the cut blocks: cells within one cell of a cut cell, a retired cell or a group, not retired
    do b = 1, domain % nb
      if ( .not. allocated(domain % blk(b) % cut_class) ) cycle
      dm = domain % blk(b) % dim
      allocate ( special(dm(1), dm(2), dm(3)) )
      special = domain % blk(b) % cut_class /= 0_I1 .or. domain % blk(b) % cut_group /= 0
      if ( .not. any(special) ) then
        deallocate ( special )
        cycle
      end if
      allocate ( inband(dm(1), dm(2), dm(3)), source = .false. )
      do k = 1, dm(3)
        do j = 1, dm(2)
          do i = 1, dm(1)
            if ( .not. special(i,j,k) ) cycle
            inband(max(1,i-1):min(dm(1),i+1), max(1,j-1):min(dm(2),j+1), max(1,k-1):min(dm(3),k+1)) = .true.
          end do
        end do
      end do
      inband = inband .and. domain % blk(b) % cut_class /= 2_I1
      ! one entry per cell, a group once (its holder first)
      allocate ( domain % cut % blk(b) % band_at(dm(1), dm(2), dm(3)), source = 0 )
      allocate ( domain % cut % blk(b) % band(count(inband)) )
      ne = 0
      do k = 1, dm(3)
        do j = 1, dm(2)
          do i = 1, dm(1)
            if ( .not. inband(i,j,k) .or. domain % cut % blk(b) % band_at(i,j,k) /= 0 ) cycle
            ne = ne + 1
            associate ( e => domain % cut % blk(b) % band(ne) )
              g = domain % blk(b) % cut_group(i,j,k)
              if ( g > 0 ) then
                e % nm = 2
                e % m(:,1) = domain % cut % grp(g) % holder(2:4)
                e % m(:,2) = domain % cut % grp(g) % partner(2:4)
              else
                e % nm = 1
                e % m(:,1) = [i, j, k]
              end if
              do n = 1, e % nm
                domain % cut % blk(b) % band_at(e % m(1,n), e % m(2,n), e % m(3,n)) = ne
              end do
            end associate
          end do
        end do
      end do
      ! a group takes one entry for its two cells
      domain % cut % blk(b) % band = domain % cut % blk(b) % band(1:ne)
      do n = 1, ne
        call Stencil ( b, domain % cut % blk(b) % band(n), .true. )
        if ( len(msg) > 0 ) return
        call Targets ( b, domain % cut % blk(b) % band(n) )
      end do
      deallocate ( special, inband )
    end do

    ! ---- the linear fill of the 105 ghost cells: their positions, and their donors as least-squares cells
    if ( domain % cut % linear_fill ) then
      call Setup_Fill_Donors ( )
      if ( len(msg) > 0 ) return
    end if

    ! ---- the owners: the cells that hold pieces
    do b = 1, domain % nb
      if ( .not. allocated(domain % cut % blk) ) exit
      ne = count ( [( domain % cut % pc(p) % h(1) == b, p = 1, size(domain % cut % pc) )] )
      if ( ne == 0 ) cycle
      dm = domain % blk(b) % dim
      allocate ( domain % cut % blk(b) % own_at(dm(1), dm(2), dm(3)), source = 0 )
      ne = 0
      do p = 1, size(domain % cut % pc)
        h = domain % cut % pc(p) % h(1:4)
        if ( h(1) /= b ) cycle
        if ( domain % cut % blk(b) % own_at(h(2), h(3), h(4)) /= 0 ) cycle
        ne = ne + 1
        domain % cut % blk(b) % own_at(h(2), h(3), h(4)) = ne
      end do
      allocate ( domain % cut % blk(b) % own(ne) )
      do k = 1, dm(3)
        do j = 1, dm(2)
          do i = 1, dm(1)
            c = domain % cut % blk(b) % own_at(i,j,k)
            if ( c == 0 ) cycle
            domain % cut % blk(b) % own(c) % nm = 1
            domain % cut % blk(b) % own(c) % m(:,1) = [i, j, k]
          end do
        end do
      end do
      do c = 1, ne
        call Stencil ( b, domain % cut % blk(b) % own(c), .false. )
        if ( len(msg) > 0 ) return
      end do
      ! the centroids of the pieces of each cell
      allocate ( np_of(ne), source = 0 )
      do p = 1, size(domain % cut % pc)
        h = domain % cut % pc(p) % h(1:4)
        if ( h(1) /= b ) cycle
        c = domain % cut % blk(b) % own_at(h(2), h(3), h(4))
        np_of(c) = np_of(c) + 1
      end do
      do c = 1, ne
        allocate ( domain % cut % blk(b) % own(c) % xt(3, np_of(c)) )
      end do
      np_of = 0
      do p = 1, size(domain % cut % pc)
        h = domain % cut % pc(p) % h(1:4)
        if ( h(1) /= b ) cycle
        c = domain % cut % blk(b) % own_at(h(2), h(3), h(4))
        np_of(c) = np_of(c) + 1
        domain % cut % blk(b) % own(c) % xt(:, np_of(c)) = domain % cut % pc(p) % xp
      end do
      deallocate ( np_of )
    end do

  contains

    !> Position, stencil and weights of the entry e of block b; lop: the quadratic fit of a stencil that leaves out
    !> neighbours (a cell of the band, a donor of the fill)
    subroutine Stencil ( bb, e, lop )
      integer, intent(in) :: bb
      type(MOSE_cut_band_type), intent(inout) :: e
      logical, intent(in) :: lop
      integer  :: mm, a1, a2, a3, q(3), nn, gq, cnt, dmb(3), nout, keep, qe(3), nme
      integer  :: cells(3, 26*2)
      real(R8) :: pos(3, 26*2), dx(3), w, A(3,3), Ai(3,3), det, tr, xg(3), d2max, nte(3,3), lw(3, 26*2)
      integer  :: nt
      logical  :: seen, ok

      dmb = domain % blk(bb) % dim
      e % xc = Cut_Cell_Position ( domain, bb, e % m(1,1), e % m(2,1), e % m(3,1) )
      e % nmiss = 0
      e % kmiss = 0
      cnt = 0
      do mm = 1, e % nm
        do a3 = -1, 1
          do a2 = -1, 1
            do a1 = -1, 1
              q = e % m(:,mm) + [a1, a2, a3]
              nout = count ( q < 1 .or. q > dmb )
              if ( nout > 1 ) then
                ! an edge or a corner ghost
                call Cut_Edge_Ghost ( domain, rec_at, bb, q, xg, ok, qe, nme, nte )
                if ( .not. ok ) then
                  e % nmiss = e % nmiss + 1
                  e % kmiss = ior ( e % kmiss, CUT_MISS_EDGE )
                  cycle
                end if
              else if ( nout == 1 ) then
                ! a face ghost
                call Cut_Face_Ghost ( domain, rec_at, bb, q, xg, ok )
                if ( .not. ok ) then
                  e % nmiss = e % nmiss + 1
                  e % kmiss = ior ( e % kmiss, Miss_Kind ( bb, q ) )
                  cycle
                end if
              else
                ! not a member of the cell itself
                if ( any ( [( all(q == e % m(:,nn)), nn = 1, e % nm )] ) ) cycle
                ! a member of a group stands for the group: its holder
                gq = domain % blk(bb) % cut_group(q(1), q(2), q(3))
                if ( gq > 0 ) q = domain % cut % grp(gq) % holder(2:4)
              end if
              seen = .false.
              do nn = 1, cnt
                if ( all(cells(:,nn) == q) ) then
                  seen = .true.
                  exit
                end if
              end do
              if ( seen ) cycle
              cnt = cnt + 1
              cells(:,cnt) = q
              if ( nout >= 1 ) then
                pos(:,cnt) = xg
              else
                pos(:,cnt) = Cut_Cell_Position ( domain, bb, q(1), q(2), q(3) )
              end if
            end do
          end do
        end do
      end do
      ! no point at the position of the cell (a ghost copy of the cell where the image falls on it)
      d2max = 0.0_R8
      do nn = 1, cnt
        d2max = max ( d2max, sum ( ( pos(:,nn) - e % xc )**2 ) )
      end do
      keep = 0
      do nn = 1, cnt
        if ( sum ( ( pos(:,nn) - e % xc )**2 ) <= 1.0e-18_R8 * d2max ) cycle
        keep = keep + 1
        cells(:,keep) = cells(:,nn)
        pos(:,keep) = pos(:,nn)
      end do
      cnt = keep
      ! weighted least squares: minimise sum w_n (q_n - q_c - g . dx_n)^2, w_n = 1/|dx_n|^2
      A = 0.0_R8
      do nn = 1, cnt
        dx = pos(:,nn) - e % xc
        w = 1.0_R8 / dot_product ( dx, dx )
        A = A + w * Outer ( dx, dx )
      end do
      ! A is a sum of outer products of unit vectors: it spans three directions when det A is not small against (tr A / 3)^3
      det = A(1,1)*(A(2,2)*A(3,3) - A(2,3)*A(3,2)) - A(1,2)*(A(2,1)*A(3,3) - A(2,3)*A(3,1)) &
          + A(1,3)*(A(2,1)*A(3,2) - A(2,2)*A(3,1))
      tr = A(1,1) + A(2,2) + A(3,3)
      if ( .not. ( det > 1.0e-12_R8 * ( tr / 3.0_R8 )**3 ) ) then
        msg = '[ERROR] MOSE: cut-overlap: the least-squares stencil of cell ('//Int_Str(bb)//', '// &
              Int_Str(e % m(1,1))//', '//Int_Str(e % m(2,1))//', '//Int_Str(e % m(3,1))//') does not span three directions'
        return
      end if
      Ai = Inverse_Sym ( A )
      allocate ( e % nb(3, cnt), e % w(3, cnt) )
      do nn = 1, cnt
        dx = pos(:,nn) - e % xc
        w = 1.0_R8 / dot_product ( dx, dx )
        e % nb(:,nn) = cells(:,nn)
        e % w(:,nn) = matmul ( Ai, w * dx )
      end do
      ! a stencil that leaves out neighbours: the gradient of its quadratic fit, where the points support one
      e % lop = 0
      if ( lop .and. e % nmiss > 0 ) then
        call Cut_Lopsided_Weights ( cnt, pos(:, 1:cnt), e % xc, lop_tol, lw(:, 1:cnt), nt, ok )
        if ( ok ) then
          e % lop = nt
          e % lw = lw(:, 1:cnt)
        end if
      end if
    end subroutine Stencil

    !> The kind (CUT_MISS_*) of the face ghost q of block bb that a stencil leaves out, by the record of its face
    integer function Miss_Kind ( bb, q )
      integer, intent(in) :: bb, q(3)
      integer :: d, f, qc(3), dmb(3), rr, t
      dmb = domain % blk(bb) % dim
      d = maxloc ( merge ( 1, 0, q < 1 .or. q > dmb ), 1 )
      qc = min ( max ( q, 1 ), dmb )
      f = merge ( 2 * d - 1, 2 * d, q(d) < 1 )
      rr = 0
      if ( allocated(rec_at(bb, f) % at) ) rr = rec_at(bb, f) % at(qc(1), qc(2), qc(3))
      t = -1
      if ( rr > 0 ) t = domain % bc(rr) % type
      select case ( t )
      case ( 400 )
        Miss_Kind = CUT_MISS_400
      case ( 105, 106 )
        Miss_Kind = CUT_MISS_CUT
      case ( 301:399, 500:599 )
        Miss_Kind = CUT_MISS_WALL
      case default
        Miss_Kind = CUT_MISS_FACE
      end select
    end function Miss_Kind

    !> The points of a cell of the cut block where the fluxes take its state: the centroids of the open faces of its
    !> members (area not zero) and of their pieces
    subroutine Targets ( bb, e )
      integer, intent(in) :: bb
      type(MOSE_cut_band_type), intent(inout) :: e
      integer  :: mm, d, side, fi(3), cnt, cc, pp, npm
      real(R8) :: S(3), xf(3)
      real(R8), allocatable :: xt(:,:)
      npm = 0
      do mm = 1, e % nm
        cc = 0
        if ( allocated(domain % cut % blk(bb) % cell) ) cc = domain % cut % blk(bb) % cell(e % m(1,mm), e % m(2,mm), e % m(3,mm))
        if ( cc > 0 ) npm = npm + domain % cut % pc_cell_count(cc)
      end do
      allocate ( xt(3, 6 * e % nm + npm) )
      cnt = 0
      do mm = 1, e % nm
        do d = 1, 3
          do side = 0, 1
            fi = e % m(:,mm)
            fi(d) = fi(d) - 1 + side
            call Face_Of ( bb, d, fi, S, xf )
            if ( norm2(S) == 0.0_R8 ) cycle
            cnt = cnt + 1
            xt(:,cnt) = xf
          end do
        end do
        cc = 0
        if ( allocated(domain % cut % blk(bb) % cell) ) cc = domain % cut % blk(bb) % cell(e % m(1,mm), e % m(2,mm), e % m(3,mm))
        if ( cc == 0 ) cycle
        do pp = domain % cut % pc_cell_first(cc), domain % cut % pc_cell_first(cc) + domain % cut % pc_cell_count(cc) - 1
          cnt = cnt + 1
          xt(:,cnt) = domain % cut % pc(domain % cut % pc_cell(pp)) % xp
        end do
      end do
      e % xt = xt(:, 1:cnt)
    end subroutine Targets

    subroutine Face_Of ( bb, d, fi, S, xf )
      integer, intent(in)   :: bb, d, fi(3)
      real(R8), intent(out) :: S(3), xf(3)
      call Cut_Face ( domain, bb, d, fi, S, xf )
    end subroutine Face_Of

    !> The linear fill of the 105 ghost cells: the positions of the two ghost cells of every 105 record
    !> (Ghost_Centroid24), and one least-squares cell per donor (a group by its holder, as the record names it) with the
    !> stencil and the points of a cell of the band (Stencil, Targets), also where the donor lies outside the band. Counts
    !> (domain % cut % fill_count) the donors, those outside the band, and the retired cells and 106 ghost cells with a
    !> donor in a ghost cell of a 105 face: they are filled before the linear fill, from the convex fill there.
    subroutine Setup_Fill_Donors ( )
      integer :: rr, lay, cd, bs, q(3), gq, ee, ii, jj, kk, nout, ntot, ndep
      integer, allocatable :: nfill(:)

      allocate ( domain % cut % xg(3, 2, domain % nbound), source = 0.0_R8 )
      allocate ( nfill(domain % nb), source = 0 )
      ! one entry per donor cell
      do rr = 1, domain % nbound
        if ( domain % bc(rr) % type /= 105 ) cycle
        associate ( rc => domain % bc(rr) )
          do lay = 1, 2
            domain % cut % xg(:, lay, rr) = Ghost_Centroid24 ( domain % blk(rc % b), [rc % i, rc % j, rc % k], rc % f, lay )
          end do
          do cd = 1, sum ( rc % ni )
            bs = rc % donorID(cd,1)
            q = rc % donorID(cd,2:4)
            if ( .not. allocated(domain % cut % blk(bs) % fill_at) ) &
              allocate ( domain % cut % blk(bs) % fill_at(domain % blk(bs) % dim(1), domain % blk(bs) % dim(2), &
                                                          domain % blk(bs) % dim(3)), source = 0 )
            if ( domain % cut % blk(bs) % fill_at(q(1), q(2), q(3)) /= 0 ) cycle
            nfill(bs) = nfill(bs) + 1
            domain % cut % blk(bs) % fill_at(q(1), q(2), q(3)) = nfill(bs)
          end do
        end associate
      end do
      ! stencils and points
      nout = 0
      ntot = 0
      do bs = 1, domain % nb
        if ( nfill(bs) == 0 ) cycle
        allocate ( domain % cut % blk(bs) % fill(nfill(bs)) )
        do kk = 1, size(domain % cut % blk(bs) % fill_at, 3)
          do jj = 1, size(domain % cut % blk(bs) % fill_at, 2)
            do ii = 1, size(domain % cut % blk(bs) % fill_at, 1)
              ee = domain % cut % blk(bs) % fill_at(ii, jj, kk)
              if ( ee == 0 ) cycle
              associate ( e => domain % cut % blk(bs) % fill(ee) )
                gq = domain % blk(bs) % cut_group(ii, jj, kk)
                if ( gq > 0 ) then
                  e % nm = 2
                  e % m(:,1) = domain % cut % grp(gq) % holder(2:4)
                  e % m(:,2) = domain % cut % grp(gq) % partner(2:4)
                else
                  e % nm = 1
                  e % m(:,1) = [ii, jj, kk]
                end if
              end associate
            end do
          end do
        end do
        do ee = 1, nfill(bs)
          associate ( e => domain % cut % blk(bs) % fill(ee) )
            call Stencil ( bs, e, .true. )
            if ( len(msg) > 0 ) return
            call Targets ( bs, e )
            ntot = ntot + 1
            if ( .not. allocated(domain % cut % blk(bs) % band_at) ) then
              nout = nout + 1
            else if ( domain % cut % blk(bs) % band_at(e % m(1,1), e % m(2,1), e % m(3,1)) == 0 ) then
              nout = nout + 1
            end if
          end associate
        end do
      end do
      ! the retired cells and the 106 ghost cells whose donors hold a ghost cell of a 105 face
      ndep = 0
      do rr = 1, size(domain % cut % ret)
        if ( any ( [( Behind_105 ( domain % cut % ret(rr) % donor(cd,:) ), cd = 1, domain % cut % ret(rr) % nd )] ) ) &
          ndep = ndep + 1
      end do
      do rr = 1, domain % nbound
        if ( domain % bc(rr) % type /= 106 ) cycle
        if ( any ( [( Behind_105 ( domain % bc(rr) % donorID(cd,:) ), cd = 1, sum ( domain % bc(rr) % ni ) )] ) ) &
          ndep = ndep + 1
      end do
      domain % cut % fill_count = [ntot, nout, ndep]
    end subroutine Setup_Fill_Donors

    !> The cell c (block, i, j, k) is a ghost cell (of either layer) behind a 105 face of its block
    logical function Behind_105 ( c )
      integer, intent(in) :: c(4)
      integer :: dd, f, qc(3), dmb(3), rr
      Behind_105 = .false.
      dmb = domain % blk(c(1)) % dim
      if ( count ( c(2:4) < 1 .or. c(2:4) > dmb ) /= 1 ) return
      dd = maxloc ( merge ( 1, 0, c(2:4) < 1 .or. c(2:4) > dmb ), 1 )
      qc = c(2:4)
      if ( c(1+dd) < 1 ) then
        qc(dd) = 1
        f = 2 * dd - 1
      else
        qc(dd) = dmb(dd)
        f = 2 * dd
      end if
      if ( .not. allocated(rec_at(c(1), f) % at) ) return
      rr = rec_at(c(1), f) % at(qc(1), qc(2), qc(3))
      if ( rr > 0 ) Behind_105 = domain % bc(rr) % type == 105
    end function Behind_105

  end subroutine Setup_Cut_Band


  !> The boundary record of each cell of each face of each block: rec_at(block, face) % at(i, j, k), 0 where none
  subroutine Cut_Boundary_Records ( domain, rec_at )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in)                :: domain
    type(MOSE_cut_map_type), allocatable, intent(out) :: rec_at(:,:)
    ! Local
    integer :: r, dm(3)

    allocate ( rec_at(domain % nb, 6) )
    if ( allocated(domain % bc) ) then
      do r = 1, domain % nbound
        associate ( rb => domain % bc(r) % b, rf => domain % bc(r) % f )
          if ( rf < 1 .or. rf > 6 ) cycle
          if ( .not. allocated(rec_at(rb, rf) % at) ) then
            dm = domain % blk(rb) % dim
            allocate ( rec_at(rb, rf) % at(dm(1), dm(2), dm(3)), source = 0 )
          end if
          rec_at(rb, rf) % at(domain % bc(r) % i, domain % bc(r) % j, domain % bc(r) % k) = r
        end associate
      end do
    end if

  end subroutine Cut_Boundary_Records


  !> Position xg of the face ghost q of block bb (one index outside the block), by the record of its face (see the head
  !> of the module); ok false where it is not in a stencil
  subroutine Cut_Face_Ghost ( domain, rec_at, bb, q, xg, ok )
    use MOSE_Advanced_Types_m
    use MOSE_Lib_Metrics, only: delthe
    implicit none
    type(MOSE_domain_type), intent(in)  :: domain
    type(MOSE_cut_map_type), intent(in) :: rec_at(:,:)
    integer, intent(in)   :: bb, q(3)
    real(R8), intent(out) :: xg(3)
    logical, intent(out)  :: ok
    integer  :: d, f, qc(3), fi(3), rr, src(3), fs, ds, fis(3), dmb(3)
    real(R8) :: x1(3), xf(3), nrm(3), xs(3), xfs(3), cand(3,2), ang, sgn
    integer  :: s

    ok = .false.
    xg = 0.0_R8
    dmb = domain % blk(bb) % dim
    d = maxloc ( merge ( 1, 0, q < 1 .or. q > dmb ), 1 )
    qc = q
    fi = q
    if ( q(d) < 1 ) then
      qc(d) = 1
      f = 2 * d - 1
      fi(d) = 0
    else
      qc(d) = dmb(d)
      f = 2 * d
      fi(d) = dmb(d)
    end if
    if ( .not. allocated(rec_at(bb, f) % at) ) return
    rr = rec_at(bb, f) % at(qc(1), qc(2), qc(3))
    if ( rr == 0 ) return
    x1 = Cut_Cell_Position ( domain, bb, qc(1), qc(2), qc(3) )
    xf = Cut_Face_Centre ( domain, bb, d, fi )
    nrm = domain % blk(bb) % dir(d) % f(fi(1), fi(2), fi(3)) % N
    select case ( domain % bc(rr) % type )
    case ( 0, 300 )
      if ( domain % blk(bb) % dir(d) % f(fi(1), fi(2), fi(3)) % A <= 0.0_R8 ) return
      xg = x1 - 2.0_R8 * dot_product ( x1 - xf, nrm ) * nrm
      ok = .true.
    case ( 101, 201 )
      src = [domain % bc(rr) % is, domain % bc(rr) % js, domain % bc(rr) % ks]
      fs = domain % bc(rr) % fs
      ds = ( fs + 1 ) / 2
      fis = src
      if ( mod(fs, 2) == 1 ) fis(ds) = src(ds) - 1
      xs = Cut_Cell_Position ( domain, domain % bc(rr) % bs, src(1), src(2), src(3) )
      xfs = Cut_Face_Centre ( domain, domain % bc(rr) % bs, ds, fis )
      xg = xf + ( xs - xfs )
      ok = .true.
    case ( 200 )
      ! a wedge one cell thick: the cell turned about the x axis by the wedge angle, to the side of the face
      if ( d /= 3 .or. dmb(3) /= 1 ) return
      sgn = merge ( -1.0_R8, 1.0_R8, f == 5 )
      do s = 1, 2
        ang = merge ( delthe, -delthe, s == 1 )
        cand(:,s) = [ x1(1), x1(2) * cos(ang) - x1(3) * sin(ang), x1(2) * sin(ang) + x1(3) * cos(ang) ]
      end do
      if ( sgn * dot_product ( cand(:,1) - xf, nrm ) > 0.0_R8 ) then
        xg = cand(:,1)
      else
        xg = cand(:,2)
      end if
      ok = .true.
    end select
  end subroutine Cut_Face_Ghost

  !> Position xg of the edge or corner ghost q of block bb (two or three indices outside the block, one beyond each face
  !> it crosses): the cell qc of the block it images (each index outside brought back to the face) mirrored through the
  !> plane of each face crossed, in the order of the directions, where each is a symmetry face (300) or a direction of
  !> one cell without boundary (0) with an area; ok false otherwise. nm and nt(:,1:nm): the unit normals of the 300 faces
  !> crossed, through which the fill (Fill_Cut_Edges of MOSE_Lib_Ghost) reflects the velocity of qc (a 0 face copies it)
  subroutine Cut_Edge_Ghost ( domain, rec_at, bb, q, xg, ok, qc, nm, nt )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in)  :: domain
    type(MOSE_cut_map_type), intent(in) :: rec_at(:,:)
    integer, intent(in)   :: bb, q(3)
    real(R8), intent(out) :: xg(3), nt(3,3)
    logical, intent(out)  :: ok
    integer, intent(out)  :: qc(3), nm
    ! Local
    integer  :: d, f, fi(3), rr, dmb(3)
    real(R8) :: xf(3), nrm(3)

    ok = .false.
    nm = 0
    nt = 0.0_R8
    dmb = domain % blk(bb) % dim
    qc = min ( max ( q, 1 ), dmb )
    xg = Cut_Cell_Position ( domain, bb, qc(1), qc(2), qc(3) )
    do d = 1, 3
      if ( q(d) >= 1 .and. q(d) <= dmb(d) ) cycle
      fi = qc
      if ( q(d) < 1 ) then
        f = 2 * d - 1
        fi(d) = 0
      else
        f = 2 * d
        fi(d) = dmb(d)
      end if
      if ( .not. allocated(rec_at(bb, f) % at) ) return
      rr = rec_at(bb, f) % at(qc(1), qc(2), qc(3))
      if ( rr == 0 ) return
      if ( domain % bc(rr) % type /= 0 .and. domain % bc(rr) % type /= 300 ) return
      if ( domain % blk(bb) % dir(d) % f(fi(1), fi(2), fi(3)) % A <= 0.0_R8 ) return
      xf = Cut_Face_Centre ( domain, bb, d, fi )
      nrm = domain % blk(bb) % dir(d) % f(fi(1), fi(2), fi(3)) % N
      xg = xg - 2.0_R8 * dot_product ( xg - xf, nrm ) * nrm
      if ( domain % bc(rr) % type == 300 ) then
        nm = nm + 1
        nt(:,nm) = nrm
      end if
    end do
    ok = .true.
  end subroutine Cut_Edge_Ghost

  !> The edge list of every block (MOSE_cut_block_type % eg, egM, egN): the edge and corner ghosts that the stencils of
  !> its least-squares cells take (band, fill, own, vreg: nb of the linear least squares, qnb of the quadratic fits),
  !> each once, in the order of its indices, with the cell it images and the normals of its fill (Cut_Edge_Ghost);
  !> nedge: their number over the blocks. After every stencil is built.
  subroutine Cut_Edge_List ( domain, nedge )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(out)                  :: nedge
    ! Local
    type(MOSE_cut_map_type), allocatable :: rec_at(:,:)
    logical, allocatable :: seen(:,:,:)
    integer  :: b, i, j, k, n, ne, dm(3), qc(3), nm
    real(R8) :: xg(3), nt(3,3)
    logical  :: ok

    nedge = 0
    if ( .not. allocated ( domain % cut % blk ) ) return
    call Cut_Boundary_Records ( domain, rec_at )
    do b = 1, domain % nb
      dm = domain % blk(b) % dim
      allocate ( seen(0:dm(1)+1, 0:dm(2)+1, 0:dm(3)+1), source = .false. )
      associate ( cb => domain % cut % blk(b) )
        if ( allocated ( cb % band ) ) call Mark ( cb % band )
        if ( allocated ( cb % fill ) ) call Mark ( cb % fill )
        if ( allocated ( cb % own ) )  call Mark ( cb % own )
        if ( allocated ( cb % vreg ) ) call Mark ( cb % vreg )
        ne = count ( seen )
        if ( ne > 0 ) then
          allocate ( cb % eg(6, ne), cb % egM(ne), cb % egN(3, 3, ne) )
          n = 0
          do k = 0, dm(3) + 1
            do j = 0, dm(2) + 1
              do i = 0, dm(1) + 1
                if ( .not. seen(i,j,k) ) cycle
                n = n + 1
                call Cut_Edge_Ghost ( domain, rec_at, b, [i, j, k], xg, ok, qc, nm, nt )
                cb % eg(:,n) = [i, j, k, qc(1), qc(2), qc(3)]
                cb % egM(n) = nm
                cb % egN(:,:,n) = nt
              end do
            end do
          end do
          nedge = nedge + ne
        end if
      end associate
      deallocate ( seen )
    end do

  contains

    subroutine Mark ( ent )
      type(MOSE_cut_band_type), intent(in) :: ent(:)
      integer :: e, p, q(3)
      do e = 1, size(ent)
        if ( allocated ( ent(e) % nb ) ) then
          do p = 1, size(ent(e) % nb, 2)
            q = ent(e) % nb(:,p)
            if ( count ( q < 1 .or. q > dm ) > 1 ) seen(q(1), q(2), q(3)) = .true.
          end do
        end if
        if ( allocated ( ent(e) % qnb ) ) then
          do p = 1, ent(e) % nq
            q = ent(e) % qnb(:,p)
            if ( count ( q < 1 .or. q > dm ) > 1 ) seen(q(1), q(2), q(3)) = .true.
          end do
        end if
      end do
    end subroutine Mark

  end subroutine Cut_Edge_List

  !> The mean of the four nodes of the face of direction d at face index fi of block bb
  function Cut_Face_Centre ( domain, bb, d, fi ) result ( xf )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in) :: bb, d, fi(3)
    real(R8) :: xf(3)
    integer  :: t1(3), t2(3)
    t1 = 0
    t1(mod(d, 3) + 1) = 1
    t2 = 0
    t2(mod(d + 1, 3) + 1) = 1
    associate ( nd => domain % blk(bb) % node )
      xf = 0.25_R8 * ( nd(fi(1), fi(2), fi(3)) % c + nd(fi(1)-t1(1), fi(2)-t1(2), fi(3)-t1(3)) % c &
                     + nd(fi(1)-t2(1), fi(2)-t2(2), fi(3)-t2(3)) % c &
                     + nd(fi(1)-t1(1)-t2(1), fi(2)-t1(2)-t2(2), fi(3)-t1(3)-t2(3)) % c )
    end associate
  end function Cut_Face_Centre


  !> Area vector (along increasing index) and centroid of the face of direction d at face index fi of block b of a
  !> cut-overlap mesh: those of its open part where the cut file lists the face (S = 0: a closed face), otherwise those of
  !> the whole face, A N and the mean of its four nodes
  subroutine Cut_Face ( domain, b, d, fi, S, xf )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: b, d, fi(3)
    real(R8), intent(out)              :: S(3), xf(3)
    ! Local
    integer :: ff, t1(3), t2(3)

    ff = 0
    if ( allocated(domain % cut % blk(b) % face(d) % at) ) ff = domain % cut % blk(b) % face(d) % at(fi(1), fi(2), fi(3))
    if ( ff > 0 ) then
      S = domain % cut % fc(ff) % S
      xf = domain % cut % fc(ff) % xf
      return
    end if
    S = domain % blk(b) % dir(d) % f(fi(1), fi(2), fi(3)) % A * domain % blk(b) % dir(d) % f(fi(1), fi(2), fi(3)) % N
    ! the four nodes of the face: node fi, then one less along each of the two other directions
    t1 = 0
    t1(mod(d, 3) + 1) = 1
    t2 = 0
    t2(mod(d + 1, 3) + 1) = 1
    xf = 0.25_R8 * ( domain % blk(b) % node(fi(1), fi(2), fi(3)) % c &
                   + domain % blk(b) % node(fi(1)-t1(1), fi(2)-t1(2), fi(3)-t1(3)) % c &
                   + domain % blk(b) % node(fi(1)-t2(1), fi(2)-t2(2), fi(3)-t2(3)) % c &
                   + domain % blk(b) % node(fi(1)-t1(1)-t2(1), fi(2)-t1(2)-t2(2), fi(3)-t1(3)-t2(3)) % c )

  end subroutine Cut_Face


  !> Least-squares gradient g(:,1:3) of the quantities Q(:, i, j, k) in the cell e (Setup_Cut_Band), unlimited: exact for a
  !> linear field. Q is an array of the block with lower bounds lo; a group takes the values of its holder.
  pure subroutine Cut_LS_Gradient ( e, Q, lo, g )
    use MOSE_Advanced_Types_m, only: MOSE_cut_band_type
    implicit none
    type(MOSE_cut_band_type), intent(in) :: e
    integer, intent(in)                  :: lo(3)
    real(R8), intent(in)                 :: Q(:, lo(1):, lo(2):, lo(3):)
    real(R8), intent(out)                :: g(:,:)
    ! Local
    real(R8) :: dq(size(Q,1))
    integer  :: n

    g = 0.0_R8
    do n = 1, size(e % nb, 2)
      dq = Q(:, e % nb(1,n), e % nb(2,n), e % nb(3,n)) - Q(:, e % m(1,1), e % m(2,1), e % m(3,1))
      g(:,1) = g(:,1) + e % w(1,n) * dq
      g(:,2) = g(:,2) + e % w(2,n) * dq
      g(:,3) = g(:,3) + e % w(3,n) * dq
    end do

  end subroutine Cut_LS_Gradient


  !> Gradient g(:,1:3) of the quantities Q(:, i, j, k) in the cell e from the quadratic fit of its stencil (e % lop > 0,
  !> Cut_Lopsided_Weights), unlimited; the sums of Cut_LS_Gradient with the weights lw
  pure subroutine Cut_Lopsided_Gradient ( e, Q, lo, g )
    use MOSE_Advanced_Types_m, only: MOSE_cut_band_type
    implicit none
    type(MOSE_cut_band_type), intent(in) :: e
    integer, intent(in)                  :: lo(3)
    real(R8), intent(in)                 :: Q(:, lo(1):, lo(2):, lo(3):)
    real(R8), intent(out)                :: g(:,:)
    ! Local
    real(R8) :: dq(size(Q,1))
    integer  :: n

    g = 0.0_R8
    do n = 1, size(e % nb, 2)
      dq = Q(:, e % nb(1,n), e % nb(2,n), e % nb(3,n)) - Q(:, e % m(1,1), e % m(2,1), e % m(3,1))
      g(:,1) = g(:,1) + e % lw(1,n) * dq
      g(:,2) = g(:,2) + e % lw(2,n) * dq
      g(:,3) = g(:,3) + e % lw(3,n) * dq
    end do

  end subroutine Cut_Lopsided_Gradient


  !> The gradient weights lw(:,1:n) of the weighted quadratic least-squares fit of a cell whose stencil leaves out
  !> neighbours, over the points x(:,1:n) of its stencil about its position xc, its value there held, the weights
  !> 1/|x - xc|^2: g = sum_m lw(:,m) (q_m - q_c), exact for a field quadratic in the terms of the fit. The second-order
  !> terms: (x_a - xc_a)^2 only where the points lie on both sides of xc along the axis a, farther than a quarter of the
  !> nearest point's distance (points on one side cannot tell the slope from the curvature along a); (x_a - xc_a)
  !> (x_b - xc_b) where some point's product is above a tenth of the square of that distance. On points that lie on
  !> three planes normal to an axis the fit is exact for any field that varies along that axis alone (a function of
  !> three values is a quadratic), so it takes no slope across the axis. Coordinates scaled by the largest distance;
  !> where the extent of the points along an axis is below a tenth of the largest (a plane one cell thick, whose only
  !> points across the thickness are its ghost cells there), each axis by its own largest offset, as the viscous fits
  !> (Cut_Quadratic_Fit), the sides and the products then judged in those coordinates. nt the number of terms; ok
  !> false (lw not to be used) when the least over the largest eigenvalue of the normal matrix is not above tol.
  pure subroutine Cut_Lopsided_Weights ( n, x, xc, tol, lw, nt, ok )
    implicit none
    integer, intent(in)   :: n
    real(R8), intent(in)  :: x(3,n), xc(3), tol
    real(R8), intent(out) :: lw(3,n)
    integer, intent(out)  :: nt
    logical, intent(out)  :: ok
    ! Local
    integer, parameter :: pa(6) = [1, 2, 3, 1, 1, 2], pb(6) = [1, 2, 3, 2, 3, 3]   ! the terms 4 to 9 of Quadratic_Row
    real(R8) :: xi(3,n), wn(n), sc, sx(3), dmin, r2, bas(9), Nm(9,9), V(9,9), lam(9), Ninv(9,9)
    integer  :: m, k, idx(9)
    logical  :: iso

    ok = .false.
    lw = 0.0_R8
    nt = 0
    if ( n < 1 ) return
    sc = 0.0_R8
    dmin = huge ( 1.0_R8 )
    do m = 1, n
      r2 = sum ( ( x(:,m) - xc )**2 )
      sc = max ( sc, r2 )
      dmin = min ( dmin, r2 )
    end do
    sc = sqrt ( sc )
    do k = 1, 3
      sx(k) = maxval ( abs ( x(k,:) - xc(k) ) )
    end do
    iso = minval ( sx ) >= 0.1_R8 * maxval ( sx )
    if ( iso ) then
      dmin = sqrt ( dmin ) / sc
      do m = 1, n
        xi(:,m) = ( x(:,m) - xc ) / sc
        wn(m) = 1.0_R8 / dot_product ( xi(:,m), xi(:,m) )
      end do
    else
      if ( minval ( sx ) <= 0.0_R8 ) return
      dmin = huge ( 1.0_R8 )
      do m = 1, n
        xi(:,m) = ( x(:,m) - xc ) / sx
        wn(m) = 1.0_R8 / dot_product ( xi(:,m), xi(:,m) )
        dmin = min ( dmin, sqrt ( dot_product ( xi(:,m), xi(:,m) ) ) )
      end do
    end if
    nt = 3
    idx(1:3) = [1, 2, 3]
    do k = 1, 6
      if ( pa(k) == pb(k) ) then
        if ( .not. ( any ( xi(pa(k),:) > 0.25_R8 * dmin ) .and. any ( xi(pa(k),:) < -0.25_R8 * dmin ) ) ) cycle
      else
        if ( .not. any ( abs ( xi(pa(k),:) * xi(pb(k),:) ) > 0.1_R8 * dmin**2 ) ) cycle
      end if
      nt = nt + 1
      idx(nt) = 3 + k
    end do
    Nm = 0.0_R8
    do m = 1, n
      bas = Quadratic_Row ( xi(:,m) )
      Nm(1:nt,1:nt) = Nm(1:nt,1:nt) + wn(m) * Outer_N ( bas(idx(1:nt)), bas(idx(1:nt)) )
    end do
    call Jacobi_Sym ( Nm(1:nt,1:nt), lam(1:nt), V(1:nt,1:nt) )
    if ( .not. ( minval ( lam(1:nt) ) > tol * maxval ( lam(1:nt) ) ) ) return
    Ninv = 0.0_R8
    do k = 1, nt
      Ninv(1:nt,1:nt) = Ninv(1:nt,1:nt) + Outer_N ( V(1:nt,k), V(1:nt,k) ) / lam(k)
    end do
    do m = 1, n
      bas = Quadratic_Row ( xi(:,m) )
      if ( iso ) then
        lw(:,m) = matmul ( Ninv(1:3,1:nt), wn(m) * bas(idx(1:nt)) ) / sc
      else
        lw(:,m) = matmul ( Ninv(1:3,1:nt), wn(m) * bas(idx(1:nt)) ) / sx
      end if
    end do
    ok = .true.

  end subroutine Cut_Lopsided_Weights


  !> The quadratic least-squares fit of the cell e of block b for the viscous fluxes of the cut (viscous runs):
  !> q(x) = q_c + g . (x - x_c) + (x - x_c)^T H (x - x_c) / 2 over the cells within index distance ring of a member of e
  !> and the face and edge ghosts that the linear least squares takes, within one index of a member (Cut_Face_Ghost:
  !> across a connection, a symmetry face, a direction of one cell without boundary, the k faces of a wedge one cell
  !> thick, a block one cell thick getting its third direction from them; Cut_Edge_Ghost: across an edge or a corner of
  !> symmetry faces and directions of one cell), retired cells, the members and a point at the cell's
  !> position left out, a group by its holder at the group's position (Cut_Cell_Position). The coordinates are scaled by
  !> the largest distance, each axis by its own largest offset where the stencil's extent along an axis is below a tenth
  !> of the largest (the face ghosts of a block one cell thick and thin); weights 1 / |x - x_c|^2 in the scaled
  !> coordinates. ring = rmin, or 2 when the least eigenvalue of the scaled normal matrix is not above tol times the
  !> largest (the cells do not span the quadratic well) or when the cells do not span the directions of the block (a cut
  !> layer between a wall and the owner, whose cells across the layer are retired). If two rings do not span it either
  !> (e % qring = 0), the cell takes its linear least squares of Setup_Cut_Band (one ring, the face ghosts and the
  !> retired cells, whose fills are exact for a linear field); a cell without one (beside an open band face) the linear
  !> least squares over the same cells in the directions they span. In a block one cell thick, cells in its plane (no
  !> face ghost across the thin direction) take the fit in the plane, no derivative across it. Sets e % nq, qnb, qw,
  !> qring, and allocates qg (nprim, 3) and qh (nprim, 6); ratio: the eigenvalue ratio of the fit.
  subroutine Cut_Quadratic_Fit ( domain, rec_at, b, e, rmin, tol, nprim, ratio )
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_domain_type), intent(in)      :: domain
    type(MOSE_cut_map_type), intent(in)     :: rec_at(:,:)
    integer, intent(in)                     :: b, rmin, nprim
    type(MOSE_cut_band_type), intent(inout) :: e
    real(R8), intent(in)                    :: tol
    real(R8), intent(out)                   :: ratio
    ! Local
    integer, parameter :: nmax = 250
    integer  :: ring, mm, a1, a2, a3, q(3), gq, nn, cnt, keep, dm(3), nout, nd, nu, i, j, ij, nbd, qe(3), nme
    integer  :: cells(3, nmax)
    real(R8) :: pos(3, nmax), xi(3), xg(3), sc, sx(3), wn, d2max, Nm(9,9), V(9,9), lam(9), Ninv(9,9), cf(9), nte(3,3)
    real(R8) :: M3(3,3), mu(3), B3(3,3), Bk(3,3), eta(3), Hl(3,3), Hc(3,3)
    logical  :: skip, ok

    dm = domain % blk(b) % dim
    nbd = count ( dm > 1 )   ! the directions of the block
    ring = rmin
    nd = 0
    nu = 0
    do
      cnt = 0
      do mm = 1, e % nm
        do a3 = -ring, ring
          do a2 = -ring, ring
            do a1 = -ring, ring
              q = e % m(:,mm) + [a1, a2, a3]
              nout = count ( q < 1 .or. q > dm )
              if ( nout > 1 ) then
                ! an edge or a corner ghost of the first layer, within one index of the member
                if ( any ( abs ( [a1, a2, a3] ) > 1 ) ) cycle
                call Cut_Edge_Ghost ( domain, rec_at, b, q, xg, ok, qe, nme, nte )
                if ( .not. ok ) cycle
              else if ( nout == 1 ) then
                ! a face ghost of the first layer, within one index of the member (the reach of the linear least squares)
                if ( any ( abs ( [a1, a2, a3] ) > 1 ) ) cycle
                call Cut_Face_Ghost ( domain, rec_at, b, q, xg, ok )
                if ( .not. ok ) cycle
              else
                skip = .false.
                do nn = 1, e % nm
                  if ( all ( q == e % m(:,nn) ) ) skip = .true.
                end do
                if ( skip ) cycle
                if ( allocated ( domain % blk(b) % cut_class ) ) then
                  if ( domain % blk(b) % cut_class(q(1), q(2), q(3)) == 2 ) cycle
                end if
                gq = 0
                if ( allocated ( domain % blk(b) % cut_group ) ) gq = domain % blk(b) % cut_group(q(1), q(2), q(3))
                if ( gq > 0 ) q = domain % cut % grp(gq) % holder(2:4)
              end if
              skip = .false.
              do nn = 1, cnt
                if ( all ( cells(:,nn) == q ) ) skip = .true.
              end do
              if ( skip ) cycle
              cnt = cnt + 1
              cells(:,cnt) = q
              if ( nout >= 1 ) then
                pos(:,cnt) = xg
              else
                pos(:,cnt) = Cut_Cell_Position ( domain, b, q(1), q(2), q(3) )
              end if
            end do
          end do
        end do
      end do
      ! no point at the position of the cell (a ghost image that falls on it)
      d2max = 0.0_R8
      do nn = 1, cnt
        d2max = max ( d2max, sum ( ( pos(:,nn) - e % xc )**2 ) )
      end do
      keep = 0
      do nn = 1, cnt
        if ( sum ( ( pos(:,nn) - e % xc )**2 ) <= 1.0e-18_R8 * d2max ) cycle
        keep = keep + 1
        cells(:,keep) = cells(:,nn)
        pos(:,keep) = pos(:,nn)
      end do
      cnt = keep
      sc = sqrt ( d2max )
      ratio = 0.0_R8
      ! the directions the cells span: the eigenvectors of the sum of the outer products of the unit offsets whose
      ! eigenvalues are above 1e-6 of the largest; all three: the x, y, z axes
      nd = 0
      if ( cnt > 0 ) then
        M3 = 0.0_R8
        do nn = 1, cnt
          xi = ( pos(:,nn) - e % xc ) / sc
          M3 = M3 + Outer ( xi, xi ) / dot_product ( xi, xi )
        end do
        call Jacobi_Sym ( M3, mu, B3 )
        nd = count ( mu > 1.0e-6_R8 * maxval ( mu ) )
      end if
      Bk = 0.0_R8
      sx = sc
      if ( nd == 3 ) then
        do i = 1, 3
          Bk(i,i) = 1.0_R8
          sx(i) = maxval ( abs ( pos(i,1:cnt) - e % xc(i) ) )
        end do
        if ( minval ( sx ) >= 0.1_R8 * maxval ( sx ) ) sx = sc
      else
        do i = 1, nd
          Bk(:,i) = B3(:, maxloc ( mu, 1 ))
          mu(maxloc ( mu, 1 )) = - huge ( 1.0_R8 )
        end do
      end if
      nu = nd + nd * ( nd + 1 ) / 2
      if ( cnt < nu .or. nd == 0 .or. nd < nbd ) then
        if ( ring >= 2 ) exit
        ring = 2
        cycle
      end if
      Nm = 0.0_R8
      do nn = 1, cnt
        xi = ( pos(:,nn) - e % xc ) / sx
        wn = 1.0_R8 / dot_product ( xi, xi )
        eta(1:nd) = matmul ( ( pos(:,nn) - e % xc ) / sx, Bk(:,1:nd) )
        cf(1:nu) = Quadratic_Row ( eta(1:nd) )
        Nm(1:nu,1:nu) = Nm(1:nu,1:nu) + wn * Outer_N ( cf(1:nu), cf(1:nu) )
      end do
      call Jacobi_Sym ( Nm(1:nu,1:nu), lam(1:nu), V(1:nu,1:nu) )
      ratio = minval ( lam(1:nu) ) / maxval ( lam(1:nu) )
      if ( ratio > tol .or. ring >= 2 ) exit
      ring = 2
    end do

    e % qring = merge ( ring, 0, ratio > tol )
    if ( allocated ( e % qnb ) ) deallocate ( e % qnb, e % qw )
    if ( .not. allocated ( e % qg ) ) allocate ( e % qg(nprim, 3), e % qh(nprim, 6), source = 0.0_R8 )
    if ( e % qring == 0 .and. allocated ( e % w ) ) then
      ! the cell's linear least squares (Setup_Cut_Band)
      e % nq = size ( e % nb, 2 )
      allocate ( e % qnb(3, e % nq), e % qw(9, e % nq) )
      e % qnb = e % nb
      e % qw = 0.0_R8
      e % qw(1:3,:) = e % w
      return
    end if
    e % nq = cnt
    allocate ( e % qnb(3, cnt), e % qw(9, cnt) )
    e % qnb = cells(:, 1:cnt)
    e % qw = 0.0_R8
    if ( nd == 0 ) return
    if ( e % qring == 0 ) then
      ! the linear least squares in the directions the cells span
      nu = nd
      Nm = 0.0_R8
      do nn = 1, cnt
        xi = ( pos(:,nn) - e % xc ) / sx
        eta(1:nd) = matmul ( ( pos(:,nn) - e % xc ) / sx, Bk(:,1:nd) )
        Nm(1:nd,1:nd) = Nm(1:nd,1:nd) + Outer_N ( eta(1:nd), eta(1:nd) ) / dot_product ( xi, xi )
      end do
      call Jacobi_Sym ( Nm(1:nd,1:nd), lam(1:nd), V(1:nd,1:nd) )
    end if
    Ninv = 0.0_R8
    do nn = 1, nu
      Ninv(1:nu,1:nu) = Ninv(1:nu,1:nu) + Outer_N ( V(1:nu,nn), V(1:nu,nn) ) / lam(nn)
    end do
    do nn = 1, cnt
      xi = ( pos(:,nn) - e % xc ) / sx
      wn = 1.0_R8 / dot_product ( xi, xi )
      eta(1:nd) = matmul ( ( pos(:,nn) - e % xc ) / sx, Bk(:,1:nd) )
      if ( e % qring > 0 ) then
        cf(1:nu) = matmul ( Ninv(1:nu,1:nu), wn * Quadratic_Row ( eta(1:nd) ) )
      else
        cf(1:nu) = matmul ( Ninv(1:nu,1:nu), wn * eta(1:nd) )
      end if
      if ( nd == 3 ) then
        ! back to x, y, z: the coefficients over the scales of their axes
        e % qw(1:3,nn) = cf(1:3) / sx
        if ( e % qring > 0 ) e % qw(4:9,nn) = cf(4:9) / [ sx(1)**2, sx(2)**2, sx(3)**2, sx(1) * sx(2), sx(1) * sx(3), &
                                                          sx(2) * sx(3) ]
      else
        ! back to x, y, z from the directions the cells span: g = Bk c_lin, H = Bk Hl Bk^T
        e % qw(1:3,nn) = matmul ( Bk(:,1:nd), cf(1:nd) ) / sc
        if ( e % qring > 0 ) then
          Hl = 0.0_R8
          ij = 2 * nd
          do i = 1, nd
            Hl(i,i) = cf(nd + i)
            do j = i + 1, nd
              ij = ij + 1
              Hl(i,j) = cf(ij)
              Hl(j,i) = cf(ij)
            end do
          end do
          Hc = matmul ( Bk(:,1:nd), matmul ( Hl(1:nd,1:nd), transpose ( Bk(:,1:nd) ) ) )
          e % qw(4:9,nn) = [ Hc(1,1), Hc(2,2), Hc(3,3), Hc(1,2), Hc(1,3), Hc(2,3) ] / sc**2
        end if
      end if
    end do

  end subroutine Cut_Quadratic_Fit


  !> The gradient e % qg at the position of the cell e and its second derivatives e % qh (xx, yy, zz, xy, xz, yz) from its
  !> quadratic fit (Cut_Quadratic_Fit) of the quantities Q(:, i, j, k), an array of the block with lower bounds lo; a
  !> group takes the values of its holder
  subroutine Cut_Quadratic_Eval ( e, Q, lo )
    use MOSE_Advanced_Types_m, only: MOSE_cut_band_type
    implicit none
    type(MOSE_cut_band_type), intent(inout) :: e
    integer, intent(in)                     :: lo(3)
    real(R8), intent(in)                    :: Q(:, lo(1):, lo(2):, lo(3):)
    ! Local
    real(R8) :: dq(size(Q,1))
    integer  :: n, d

    e % qg = 0.0_R8
    e % qh = 0.0_R8
    do n = 1, e % nq
      dq = Q(:, e % qnb(1,n), e % qnb(2,n), e % qnb(3,n)) - Q(:, e % m(1,1), e % m(2,1), e % m(3,1))
      do d = 1, 3
        e % qg(:,d) = e % qg(:,d) + e % qw(d,n) * dq
      end do
      do d = 1, 6
        e % qh(:,d) = e % qh(:,d) + e % qw(3+d,n) * dq
      end do
    end do

  end subroutine Cut_Quadratic_Eval


  !> The terms of a quadratic fit at the scaled offset x of n = size(x) components: the n components, their squares over
  !> two, then their products x_i x_j, i < j (in three: x, y, z, x^2/2, y^2/2, z^2/2, xy, xz, yz)
  pure function Quadratic_Row ( x ) result ( a )
    real(R8), intent(in) :: x(:)
    real(R8) :: a(size(x) + size(x) * (size(x) + 1) / 2)
    ! the terms written out: ifx 2023.1 at -O3 miscompiles the loop over the products with a running index (wrong
    ! products, the last one zero)
    select case ( size(x) )
    case ( 1 )
      a = [ x(1), 0.5_R8 * x(1)**2 ]
    case ( 2 )
      a = [ x(1), x(2), 0.5_R8 * x(1)**2, 0.5_R8 * x(2)**2, x(1) * x(2) ]
    case default
      a = [ x(1), x(2), x(3), 0.5_R8 * x(1)**2, 0.5_R8 * x(2)**2, 0.5_R8 * x(3)**2, x(1) * x(2), x(1) * x(3), &
            x(2) * x(3) ]
    end select
  end function Quadratic_Row

  pure function Outer_N ( a, b ) result ( c )
    real(R8), intent(in) :: a(:), b(:)
    real(R8) :: c(size(a), size(b))
    integer  :: i
    do i = 1, size(b)
      c(:,i) = a * b(i)
    end do
  end function Outer_N

  !> Eigenvalues lam and eigenvectors V (columns) of the symmetric matrix A0 by cyclic Jacobi rotations
  pure subroutine Jacobi_Sym ( A0, lam, V )
    real(R8), intent(in)  :: A0(:,:)
    real(R8), intent(out) :: lam(:), V(:,:)
    ! Local
    real(R8) :: A(size(A0,1),size(A0,1)), th, t, c, s, off, tot, apq, app, aqq, akp, akq, vkp, vkq
    integer  :: p, q, k, sweep, n

    n = size(A0,1)
    A = A0
    V = 0.0_R8
    do p = 1, n
      V(p,p) = 1.0_R8
    end do
    tot = sum ( A**2 )
    do sweep = 1, 100
      off = 0.0_R8
      do p = 1, n - 1
        do q = p + 1, n
          off = off + A(p,q)**2
        end do
      end do
      if ( off <= 1.0e-30_R8 * tot ) exit
      do p = 1, n - 1
        do q = p + 1, n
          apq = A(p,q)
          if ( apq == 0.0_R8 ) cycle
          app = A(p,p)
          aqq = A(q,q)
          th = ( aqq - app ) / ( 2.0_R8 * apq )
          t = sign ( 1.0_R8, th ) / ( abs ( th ) + sqrt ( th**2 + 1.0_R8 ) )
          c = 1.0_R8 / sqrt ( t**2 + 1.0_R8 )
          s = t * c
          do k = 1, n
            akp = A(k,p)
            akq = A(k,q)
            A(k,p) = c * akp - s * akq
            A(k,q) = s * akp + c * akq
          end do
          do k = 1, n
            akp = A(p,k)
            akq = A(q,k)
            A(p,k) = c * akp - s * akq
            A(q,k) = s * akp + c * akq
          end do
          do k = 1, n
            vkp = V(k,p)
            vkq = V(k,q)
            V(k,p) = c * vkp - s * vkq
            V(k,q) = s * vkp + c * vkq
          end do
        end do
      end do
    end do
    do p = 1, n
      lam(p) = A(p,p)
    end do

  end subroutine Jacobi_Sym


  !> Limits the least-squares gradient g of the primitive variables P in the cell e for the convective flux (Barth and
  !> Jespersen): for each variable the largest factor in [0, 1] for which the value reconstructed at every point e % xt
  !> lies between the least and the largest value of the cell, of its stencil and of the ghost cells across its 106 faces
  !> (e % gb: a cut block's stencil holds no cell on that side, where the owner's state continues the flow, and without
  !> them the cell is an extremum of its stencil at every point facing the face); for the partial densities (1:nsc) also
  !> within [0, 2 rho_s] of the cell. Then times beta (the shock detector of the cell). nact: increased by the number of
  !> variables whose factor is below 1 and whose values over the stencil differ by more than round-off of their scale
  !> (1e-12 of the largest magnitude; for the velocity, of sqrt(p / rho) of the cell): the gradient of a uniform row is
  !> round-off, which the bounds may zero without limiting anything.
  subroutine Cut_Limit_Gradient ( e, P, lo, beta, g, nact )
    use MOSE_Advanced_Types_m, only: MOSE_cut_band_type
    use MOSE_Global_m, only: nsc, nu, nw, np
    implicit none
    type(MOSE_cut_band_type), intent(in) :: e
    integer, intent(in)                  :: lo(3)
    real(R8), intent(in)                 :: P(:, lo(1):, lo(2):, lo(3):)
    real(R8), intent(in)                 :: beta
    real(R8), intent(inout)              :: g(:,:)
    integer, intent(inout)               :: nact
    ! Local
    real(R8) :: pc(size(P,1)), pmin(size(P,1)), pmax(size(P,1)), alpha, proj, amax, sv, cs
    integer  :: v, n, t

    pc = P(:, e % m(1,1), e % m(2,1), e % m(3,1))
    cs = sqrt ( abs ( pc(np) ) / sum ( pc(1:nsc) ) )
    pmin = pc
    pmax = pc
    do n = 1, size(e % nb, 2)
      pmin = min ( pmin, P(:, e % nb(1,n), e % nb(2,n), e % nb(3,n)) )
      pmax = max ( pmax, P(:, e % nb(1,n), e % nb(2,n), e % nb(3,n)) )
    end do
    if ( allocated ( e % gb ) ) then
      do n = 1, size(e % gb, 2)
        pmin = min ( pmin, P(:, e % gb(1,n), e % gb(2,n), e % gb(3,n)) )
        pmax = max ( pmax, P(:, e % gb(1,n), e % gb(2,n), e % gb(3,n)) )
      end do
    end if
    do v = 1, size(P,1)
      alpha = 1.0_R8
      amax = 0.0_R8
      do t = 1, size(e % xt, 2)
        proj = dot_product ( g(v,:), e % xt(:,t) - e % xc )
        if ( proj > 0.0_R8 ) then
          alpha = min ( alpha, ( pmax(v) - pc(v) ) / proj )
        else if ( proj < 0.0_R8 ) then
          alpha = min ( alpha, ( pmin(v) - pc(v) ) / proj )
        end if
        amax = max ( amax, abs(proj) )
      end do
      if ( v <= nsc .and. amax > pc(v) ) alpha = min ( alpha, pc(v) / amax )
      alpha = max ( alpha, 0.0_R8 )
      sv = max ( abs ( pmin(v) ), abs ( pmax(v) ) )
      if ( v >= nu .and. v <= nw ) sv = cs
      if ( alpha < 1.0_R8 .and. pmax(v) - pmin(v) > 1.0e-12_R8 * sv ) nact = nact + 1
      g(v,:) = beta * alpha * g(v,:)
    end do

  end subroutine Cut_Limit_Gradient


  !> The least (qb(:,1)) and the largest (qb(:,2)) value of each primitive variable over the cell e, its stencil and the
  !> ghost cells across its 106 faces (e % gb): the bounds of Cut_Limit_Gradient
  pure subroutine Cut_Stencil_Bounds ( e, P, lo, qb )
    use MOSE_Advanced_Types_m, only: MOSE_cut_band_type
    implicit none
    type(MOSE_cut_band_type), intent(in) :: e
    integer, intent(in)                  :: lo(3)
    real(R8), intent(in)                 :: P(:, lo(1):, lo(2):, lo(3):)
    real(R8), intent(out)                :: qb(:,:)
    ! Local
    integer :: n

    qb(:,1) = P(:, e % m(1,1), e % m(2,1), e % m(3,1))
    qb(:,2) = qb(:,1)
    do n = 1, size(e % nb, 2)
      qb(:,1) = min ( qb(:,1), P(:, e % nb(1,n), e % nb(2,n), e % nb(3,n)) )
      qb(:,2) = max ( qb(:,2), P(:, e % nb(1,n), e % nb(2,n), e % nb(3,n)) )
    end do
    if ( allocated ( e % gb ) ) then
      do n = 1, size(e % gb, 2)
        qb(:,1) = min ( qb(:,1), P(:, e % gb(1,n), e % gb(2,n), e % gb(3,n)) )
        qb(:,2) = max ( qb(:,2), P(:, e % gb(1,n), e % gb(2,n), e % gb(3,n)) )
      end do
    end if

  end subroutine Cut_Stencil_Bounds


  !> Gradient g of the primitive variables in the cell c of an owner, for the states of its pieces: the limited slopes of
  !> the regular reconstruction along its three index lines (MOSE_Lib_Reconstruction: the slope between the cell and each
  !> neighbour per unit of length, limited with the bounds of the lengths of the cells), per index (times the length of the
  !> cell), mapped to Cartesian components with the metric of the cell, sum over d of s_d M(d,:). The partial densities and
  !> the turbulence variables of a one- or two-equation model (all positive; not the Reynolds stresses of the
  !> seven-equation one) are scaled so that their values reconstructed at the pieces of the cell (e % xt, about e % xc)
  !> stay within [0, 2 q] of the cell's value q. Then each of these variables and the pressure scaled by a factor of its
  !> own, the largest in [0, 1] for which it stays at least half the cell's value at every piece: the slopes keep the
  !> states of the faces of the cell within its neighbours along each index line, not at the pieces, where the three
  !> directions add up (a jump of pressure across the cut would reconstruct a negative pressure, a steep front of the
  !> turbulence variable or of a trace species a negative one). The pressure is a variable of the reconstruction, as the
  !> others: no factor depends on another variable, and the velocity is not touched. A variable that stays within half
  !> the cell's value at the pieces is not touched. Then times beta.
  subroutine Cut_Owner_Gradient ( blk, c, e, beta, g )
    use MOSE_Advanced_Types_m, only: MOSE_block_type, MOSE_cut_band_type
    use MOSE_Global_m, only: nsc, np, nt, nrans, model
    use MOSE_Lib_Limiters, only: rlimiter
    implicit none
    type(MOSE_block_type), intent(in)    :: blk
    integer, intent(in)                  :: c(3)
    type(MOSE_cut_band_type), intent(in) :: e
    real(R8), intent(in)                 :: beta
    real(R8), intent(out)                :: g(:,:)
    ! Local
    real(R8) :: dl(-1:1), l0, l1, dll, s0, s1, sd, amax, theta, dv
    integer  :: d, v, t, cm(3), cp(3)
    logical  :: pos(size(g,1))

    g = 0.0_R8
    do d = 1, 3
      cm = c
      cm(d) = c(d) - 1
      cp = c
      cp(d) = c(d) + 1
      dl(-1) = blk % dl(cm(1), cm(2), cm(3)) % c(d)
      dl(0)  = blk % dl(c(1),  c(2),  c(3))  % c(d)
      dl(1)  = blk % dl(cp(1), cp(2), cp(3)) % c(d)
      l0 = 0.5_R8 * ( dl(-1) + dl(0) )
      l1 = 0.5_R8 * ( dl(0) + dl(1) )
      dll = 0.5_R8 * dl(0)
      do v = 1, size(g, 1)
        s0 = ( blk % P(v, c(1), c(2), c(3)) - blk % P(v, cm(1), cm(2), cm(3)) ) / l0
        s1 = ( blk % P(v, cp(1), cp(2), cp(3)) - blk % P(v, c(1), c(2), c(3)) ) / l1
        sd = rlimiter ( s1, s0, l1/dll, l0/dll ) * dl(0)
        g(v,:) = g(v,:) + sd * blk % M(c(1), c(2), c(3)) % c(d,:)
      end do
    end do
    ! the variables that stay positive: the partial densities and the turbulence variables of a one- or two-equation
    ! model (MOSE_Lib_Newstate: Count_Negative_Turbulence)
    pos = .false.
    pos(1:nsc) = .true.
    if ( model == 2 .and. nrans <= 2 ) pos(nt:nt+nrans-1) = .true.
    do v = 1, size(g, 1)
      if ( .not. pos(v) ) cycle
      amax = 0.0_R8
      do t = 1, size(e % xt, 2)
        amax = max ( amax, abs ( dot_product ( g(v,:), e % xt(:,t) - e % xc ) ) )
      end do
      if ( amax > blk % P(v, c(1), c(2), c(3)) ) g(v,:) = g(v,:) * ( blk % P(v, c(1), c(2), c(3)) / amax )
    end do
    do v = 1, size(g, 1)
      if ( .not. ( pos(v) .or. v == np ) ) cycle
      theta = 1.0_R8
      do t = 1, size(e % xt, 2)
        dv = dot_product ( g(v,:), e % xt(:,t) - e % xc )
        if ( dv < -0.5_R8 * blk % P(v, c(1), c(2), c(3)) ) theta = min ( theta, -0.5_R8 * blk % P(v, c(1), c(2), c(3)) / dv )
      end do
      g(v,:) = theta * g(v,:)
    end do
    g = beta * g

  end subroutine Cut_Owner_Gradient


  !> The cell (hb, hi, hj, hk) that holds the state of the cell (b, i, j, k), for a coupling that reads and writes one cell
  !> per group: the holder of its group (of the two members, the one of lowest (k, j, i)) for a member of a group; the
  !> cell itself for any other cell, and on a mesh without a cut file; hb = hi = hj = hk = 0 for a retired cell, which
  !> holds no state of its own (it takes the owner's). (b, i, j, k): a cell of a block of this rank, 1 <= i, j, k <= dim;
  !> on a cut-overlap mesh a ghost index reads the class and group arrays out of their bounds.
  pure subroutine Cut_Holder ( domain, b, i, j, k, hb, hi, hj, hk )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: b, i, j, k
    integer, intent(out)               :: hb, hi, hj, hk
    ! Local
    integer :: g

    hb = b
    hi = i
    hj = j
    hk = k
    if ( .not. allocated ( domain % blk(b) % cut_class ) ) return
    if ( domain % blk(b) % cut_class(i, j, k) == 2 ) then
      hb = 0
      hi = 0
      hj = 0
      hk = 0
      return
    end if
    g = domain % blk(b) % cut_group(i, j, k)
    if ( g > 0 ) then
      hb = domain % cut % grp(g) % holder(1)
      hi = domain % cut % grp(g) % holder(2)
      hj = domain % cut % grp(g) % holder(3)
      hk = domain % cut % grp(g) % holder(4)
    end if

  end subroutine Cut_Holder


  !> The volume the update of the cell (b, i, j, k) divides by: for a member of a group, the volume of the group (the
  !> volumes of its two members as the cut file gives them: the open volume of a cut member); for a cut cell in no
  !> group, its open volume; for any other cell, and on a mesh without a cut file, the volume of the cell. A retired cell,
  !> which is not updated: the volume of the cell. (b, i, j, k): a cell of a block of this rank, 1 <= i, j, k <= dim; on
  !> a cut-overlap mesh a ghost index reads the class and group arrays out of their bounds.
  pure function Cut_Group_Volume ( domain, b, i, j, k ) result ( v )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer, intent(in)                :: b, i, j, k
    real(R8)                           :: v
    ! Local
    integer :: g

    v = domain % blk(b) % vol(i, j, k)
    if ( .not. allocated ( domain % blk(b) % cut_class ) ) return
    g = domain % blk(b) % cut_group(i, j, k)
    if ( g > 0 ) then
      v = domain % cut % grp(g) % vol
    else if ( domain % blk(b) % cut_class(i, j, k) == 1 ) then
      v = domain % cut % cl(domain % cut % blk(b) % cell(i, j, k)) % vol
    end if

  end function Cut_Group_Volume


  !> The state of a cell at the point xt: its value q at its position xc plus its gradient g (Cut_Limit_Gradient or
  !> Cut_Owner_Gradient, already limited) times xt - xc
  pure function Cut_Reconstruct ( q, g, xc, xt ) result ( s )
    implicit none
    real(R8), intent(in) :: q(:), g(:,:), xc(3), xt(3)
    real(R8)             :: s(size(q))

    s = q + matmul ( g, xt - xc )

  end function Cut_Reconstruct


  !> Convective flux through a face or piece of area vector S between the states PL, on the side S points from, and PR,
  !> both reconstructed at its centroid: the Riemann solver of the run along S/|S| times |S|, as Convective_Flux computes it
  !> after its reconstruction (beta, Ur_L, Ur_R: the shock detector and the reference velocities it passes). Flux leaves
  !> the side of PL. A closed face (S = 0) carries none. A state that is not physical (check_gas_state) stops the run with
  !> the lines of the two states and of where (the face or piece), unless the caller passes event: then no flux, the two
  !> error flags in event and the two states in state_lr, as Convective_Flux does.
  subroutine Cut_Interface_Flux ( PL, PR, S, beta, Ur_L, Ur_R, Flux, where, event, state_lr )
    use MOSE_Global_m
    use MOSE_Mod_Riemann
    use FLINT_Lib_Thermodynamic
    implicit none
    real(R8), intent(in)  :: PL(nprim), PR(nprim), S(3), beta, Ur_L, Ur_R
    real(R8), intent(out) :: Flux(nprim)
    character(len=*), intent(in), optional :: where
    integer, intent(inout), optional  :: event(2)
    real(R8), intent(inout), optional :: state_lr(nprim,2)
    ! Local
    real(R8), dimension(nprim) :: Prim1, Prim4
    real(R8) :: rotot1, Rtot1, rotot4, Rtot4, a1, a4, Area, normal(3)
    real(R8) :: F_r, F_u, F_v, F_w, F_E, su, sp, sm
    integer  :: error1, error4

    Flux = 0.0_R8
    Area = norm2 ( S )
    if ( Area == 0.0_R8 ) return
    normal = S / Area
    Prim1 = PL
    Prim4 = PR

    ! Non-physical states
    call check_gas_state ( Prim1(1:nsc), Prim1(np), error1 )
    call check_gas_state ( Prim4(1:nsc), Prim4(np), error4 )
    if (error1 /= 0 .or. error4 /= 0) then
      if (present(event)) then
        event = [error1, error4]
        if (present(state_lr)) then
          state_lr(:,1) = Prim1
          state_lr(:,2) = Prim4
        end if
        return
      end if
      write(*,*) '[ERROR] non-physical state detected at a cut-overlap face or piece.'
      if (error1 == 1 .or. error4 == 1) then
        write(*,*) '        Negative pressure'
      else
        write(*,*) '        Out-of-bounds temperature'
      end if
      if (present(where)) write(*,'(2A)') ' [ERROR]   ', trim(where)
      write(*,'(A,2(1X,I0))') ' [ERROR]   error flags L, R:', error1, error4
      write(*,'(A,*(1X,ES12.4))') ' [ERROR]   rho_s u v w p  L:', Prim1(1:np)
      write(*,'(A,*(1X,ES12.4))') ' [ERROR]   rho_s u v w p  R:', Prim4(1:np)
      ! stop 1, not mpi_abort_all: this runs inside OpenMP threads (Convective_Flux)
      stop 1
    end if

    call co_rotot_Rtot ( Prim1(1:nsc), rotot1, Rtot1 )
    call co_rotot_Rtot ( Prim4(1:nsc), rotot4, Rtot4 )
    a1 = f_ss ( Prim1(1:nsc), Prim1(np), rotot1, Rtot1 )
    a4 = f_ss ( Prim4(1:nsc), Prim4(np), rotot4, Rtot4 )

    call Riemann (prim1(1:nsc), prim1(nu), prim1(nv), prim1(nw), prim1(np), a1, rotot1, &
                  prim4(1:nsc), prim4(nu), prim4(nv), prim4(nw), prim4(np), a4, rotot4, &
                  beta, Ur_L, Ur_R, normal(1), normal(2), normal(3), F_r, F_u, F_v, F_w, F_E)

    ! Upwind partial densities and transported scalars, by the sign of the mass flux
    su = sign ( 0.5d0, F_r )
    sp = 0.5d0 + su
    sm = su - 0.5d0

    Flux(1:nsc) = F_r * Area * ( sp*(prim1(1:nsc)/rotot1) - sm*(prim4(1:nsc)/rotot4) )
    Flux(nu)    = F_u * Area
    Flux(nv)    = F_v * Area
    Flux(nw)    = F_w * Area
    Flux(np)    = F_E * Area
    if (nprim>np) then
      Flux(np+1:nprim) = F_r * Area * ( sp * Prim1(np+1:nprim)/rotot1 - sm * Prim4(np+1:nprim)/rotot4 )
    end if

  end subroutine Cut_Interface_Flux


  !> Viscous flux through a face or piece of area vector S between the cells L, on the side S points from, and R: the
  !> gradient is the mean of their gradients gL and gR of the viscous variables (Visc_State), corrected along the line
  !> between their positions xL and xR so that its component there is the difference of their viscous variables QL and QR
  !> at those positions, g + [(QR - QL) - g . d] d / |d|^2 with d = xR - xL; the state of the face is the mean of PL and PR,
  !> the states of the two sides at the point of the face where the flux is taken (its centroid);
  !> the flux is Compute_Diffusive_Flux's, along S: the side of L takes -Flux and the side of R +Flux, as in Diffusive_Flux.
  !> A closed face (S = 0) carries none. waldis, k_rough: the wall distance and roughness of the face.
  !> With the second derivatives hL and hR of the two sides (xx, yy, zz, xy, xz, yz) and the centroid xf of the face
  !> (quadratic fits, Cut_Quadratic_Fit): the mean of the two sides' gradients taken at xf, g_s + H_s (xf - x_s), and the
  !> correction along d with the mean of their gradients at the midpoint xm of the two positions: exact for a quadratic
  !> field (the correction is then zero), the linear formula above when hL = hR = 0.
  subroutine Cut_Viscous_Flux ( PL, PR, QL, QR, gL, gR, xL, xR, S, waldis, k_rough, Sc, Sct, Prt, Prl, soot_enabled, Flux, &
                                hL, hR, xf )
    use MOSE_Global_m, only: nprim
    use MOSE_Lib_Diffusive, only: Compute_Diffusive_Flux
    implicit none
    real(R8), intent(in)  :: PL(nprim), PR(nprim), QL(nprim), QR(nprim), gL(nprim,3), gR(nprim,3), xL(3), xR(3), S(3)
    real(R8), intent(in)  :: waldis, k_rough, Sc, Sct, Prt, Prl
    logical, intent(in)   :: soot_enabled
    real(R8), intent(out) :: Flux(nprim)
    real(R8), intent(in), optional :: hL(nprim,6), hR(nprim,6), xf(3)
    ! Local
    real(R8) :: Gradient(nprim,3), Prim(nprim), d(3), dd, area, corr, gm(3), dfL(3), dfR(3), dmL(3), dmR(3)
    integer  :: v

    Flux = 0.0_R8
    area = norm2 ( S )
    if ( area == 0.0_R8 ) return
    d = xR - xL
    dd = dot_product ( d, d )
    if ( present ( hL ) ) then
      dfL = xf - xL
      dfR = xf - xR
      dmL = 0.5_R8 * d
      dmR = - 0.5_R8 * d
      do v = 1, nprim
        Gradient(v,:) = 0.5_R8 * ( gL(v,:) + Hessian_Times ( hL(v,:), dfL ) + gR(v,:) + Hessian_Times ( hR(v,:), dfR ) )
        gm = 0.5_R8 * ( gL(v,:) + Hessian_Times ( hL(v,:), dmL ) + gR(v,:) + Hessian_Times ( hR(v,:), dmR ) )
        corr = ( QR(v) - QL(v) ) - dot_product ( gm, d )
        Gradient(v,:) = Gradient(v,:) + ( corr / dd ) * d
      end do
    else
      do v = 1, nprim
        Gradient(v,:) = 0.5_R8 * ( gL(v,:) + gR(v,:) )
        corr = ( QR(v) - QL(v) ) - dot_product ( Gradient(v,:), d )
        Gradient(v,:) = Gradient(v,:) + ( corr / dd ) * d
      end do
    end if
    Prim = 0.5_R8 * ( PL + PR )
    call Compute_Diffusive_Flux ( Prim, Gradient, area, S / area, waldis, k_rough, Flux, Sc, Sct, Prt, Prl, soot_enabled )

  end subroutine Cut_Viscous_Flux


  !> H x for the symmetric second derivatives h (xx, yy, zz, xy, xz, yz)
  pure function Hessian_Times ( h, x ) result ( y )
    real(R8), intent(in) :: h(6), x(3)
    real(R8) :: y(3)
    y = [ h(1) * x(1) + h(4) * x(2) + h(5) * x(3), h(4) * x(1) + h(2) * x(2) + h(6) * x(3), &
          h(5) * x(1) + h(6) * x(2) + h(3) * x(3) ]
  end function Hessian_Times

  pure function Cross ( a, b ) result ( c )
    real(R8), intent(in) :: a(3), b(3)
    real(R8) :: c(3)
    c = [ a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1) ]
  end function Cross

  pure function Outer ( a, b ) result ( c )
    real(R8), intent(in) :: a(3), b(3)
    real(R8) :: c(3,3)
    integer  :: i
    do i = 1, 3
      c(:,i) = a * b(i)
    end do
  end function Outer

  !> Inverse of a symmetric 3x3 matrix by its cofactors
  pure function Inverse_Sym ( A ) result ( B )
    real(R8), intent(in) :: A(3,3)
    real(R8) :: B(3,3), det
    B(1,1) = A(2,2)*A(3,3) - A(2,3)*A(3,2)
    B(1,2) = A(1,3)*A(3,2) - A(1,2)*A(3,3)
    B(1,3) = A(1,2)*A(2,3) - A(1,3)*A(2,2)
    B(2,1) = B(1,2)
    B(2,2) = A(1,1)*A(3,3) - A(1,3)*A(3,1)
    B(2,3) = A(1,3)*A(2,1) - A(1,1)*A(2,3)
    B(3,1) = B(1,3)
    B(3,2) = B(2,3)
    B(3,3) = A(1,1)*A(2,2) - A(1,2)*A(2,1)
    det = A(1,1)*B(1,1) + A(1,2)*B(2,1) + A(1,3)*B(3,1)
    B = B / det
  end function Inverse_Sym

  pure function Int_Str ( n ) result ( s )
    integer, intent(in) :: n
    character(len=:), allocatable :: s
    character(len=16) :: buf
    write ( buf, '(I0)' ) n
    s = trim(buf)
  end function Int_Str

end module MOSE_Lib_Cut
