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
!> block (a face ghost; not across an edge or a corner) is in the stencil where its value is that of a point: across a
!> connection (101, 201) the cell it copies, at that cell's position moved by the offset between the two faces; behind a
!> symmetry face (300) and in a direction of one cell without boundary (0), the mirror image of the boundary cell's
!> position through the plane of the face; on the k faces of a wedge one cell thick (200), the cell turned by the wedge
!> angle. Other ghost cells (walls, inflow and outflow, 102, 105, 106) are not in it, nor a point at the position of the
!> cell. The cells of an owner that hold pieces take theirs, for the viscous flux of the pieces, from least squares over
!> the cells of the owner around them and the same face ghosts (on a wedge one cell thick the turned cells give the third
!> direction); never a ghost cell behind a 105 face, which holds a convex blend of the cut block, not exact for a linear
!> field.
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
    integer :: b, i, j, k, n, ne, g, p, c, h(4), dm(3), r
    logical, allocatable :: special(:,:,:), inband(:,:,:)
    integer, allocatable :: np_of(:)
    type(MOSE_cut_map_type), allocatable :: rec_at(:,:)   ! (block, face): the boundary record of each cell of the face

    msg = ''

    ! the boundary records, for the face ghosts of the stencils of the cut blocks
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
        call Stencil ( b, domain % cut % blk(b) % band(n) )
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
        call Stencil ( b, domain % cut % blk(b) % own(c) )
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

    !> Position, stencil and weights of the entry e of block b
    subroutine Stencil ( bb, e )
      integer, intent(in) :: bb
      type(MOSE_cut_band_type), intent(inout) :: e
      integer  :: mm, a1, a2, a3, q(3), nn, gq, cnt, dmb(3), nout, keep
      integer  :: cells(3, 26*2)
      real(R8) :: pos(3, 26*2), dx(3), w, A(3,3), Ai(3,3), det, tr, xg(3), d2max
      logical  :: seen, ok

      dmb = domain % blk(bb) % dim
      e % xc = Cut_Cell_Position ( domain, bb, e % m(1,1), e % m(2,1), e % m(3,1) )
      cnt = 0
      do mm = 1, e % nm
        do a3 = -1, 1
          do a2 = -1, 1
            do a1 = -1, 1
              q = e % m(:,mm) + [a1, a2, a3]
              nout = count ( q < 1 .or. q > dmb )
              if ( nout > 1 ) cycle
              if ( nout == 1 ) then
                ! a face ghost
                call Face_Ghost ( bb, q, xg, ok )
                if ( .not. ok ) cycle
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
              if ( nout == 1 ) then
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
    end subroutine Stencil

    !> Position xg of the face ghost q of block bb (one index outside the block), by the record of its face (see the head
    !> of the module); ok false where it is not in a stencil
    subroutine Face_Ghost ( bb, q, xg, ok )
      use MOSE_Lib_Metrics, only: delthe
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
      xf = Face_Centre ( bb, d, fi )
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
        xfs = Face_Centre ( domain % bc(rr) % bs, ds, fis )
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
    end subroutine Face_Ghost

    !> The mean of the four nodes of the face of direction d at face index fi of block bb
    function Face_Centre ( bb, d, fi ) result ( xf )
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
    end function Face_Centre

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
            call Stencil ( bs, e )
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
  subroutine Cut_Viscous_Flux ( PL, PR, QL, QR, gL, gR, xL, xR, S, waldis, k_rough, Sc, Sct, Prt, Prl, soot_enabled, Flux )
    use MOSE_Global_m, only: nprim
    use MOSE_Lib_Diffusive, only: Compute_Diffusive_Flux
    implicit none
    real(R8), intent(in)  :: PL(nprim), PR(nprim), QL(nprim), QR(nprim), gL(nprim,3), gR(nprim,3), xL(3), xR(3), S(3)
    real(R8), intent(in)  :: waldis, k_rough, Sc, Sct, Prt, Prl
    logical, intent(in)   :: soot_enabled
    real(R8), intent(out) :: Flux(nprim)
    ! Local
    real(R8) :: Gradient(nprim,3), Prim(nprim), d(3), dd, area, corr
    integer  :: v

    Flux = 0.0_R8
    area = norm2 ( S )
    if ( area == 0.0_R8 ) return
    d = xR - xL
    dd = dot_product ( d, d )
    do v = 1, nprim
      Gradient(v,:) = 0.5_R8 * ( gL(v,:) + gR(v,:) )
      corr = ( QR(v) - QL(v) ) - dot_product ( Gradient(v,:), d )
      Gradient(v,:) = Gradient(v,:) + ( corr / dd ) * d
    end do
    Prim = 0.5_R8 * ( PL + PR )
    call Compute_Diffusive_Flux ( Prim, Gradient, area, S / area, waldis, k_rough, Flux, Sc, Sct, Prt, Prl, soot_enabled )

  end subroutine Cut_Viscous_Flux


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
