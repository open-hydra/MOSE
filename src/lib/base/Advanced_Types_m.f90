module MOSE_Advanced_Types_m
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Base_Types_m
  use MOSE_Parameters_m
  use MOSE_Series_Data_m
  use Lib_ORION_Data

  implicit none

  !! ------------------------------------------------------
  !! ------------------------------------------------------
  !! FUNDAMENTAL TYPES
  !> A boundary face of a cut cell that the cut file lists (cut-overlap mesh, boundary codes 105 and 106): its index
  !> direction d, its index along d (0 or the number of cells: a boundary face of the block), its two other cell indices,
  !> and the centroid of its open part
  type :: MOSE_cut_bface_type
    integer  :: d = 0, i = 0, j = 0, k = 0
    real(R8) :: xf(3) = 0.0_R8
  end type MOSE_cut_bface_type

  !> Flags of the faces of a block along one index direction, dir(d) % f's shape (cut-overlap mesh)
  type :: MOSE_cut_flags_type
    logical, allocatable :: f(:,:,:)
  end type MOSE_cut_flags_type

  type :: block_type
    integer                                :: dim(3)           ! Number of cells in i-j-k (ghost not included)
    real(R8), allocatable                  :: vol(:,:,:)       ! Cell volume
    type(MOSE_vector_3D_type), allocatable :: node(:,:,:)      ! Mesh grid points (including ghost)
    type(MOSE_tensor_3D_type), allocatable :: M(:,:,:)         ! Metric transformation tensor
    type(MOSE_tensor_3D_type), allocatable :: Ms(:,:,:)        ! Cell metric of the RANS source terms, diffusive-metric = stencil (velocity)
    type(MOSE_tensor_3D_type), allocatable :: Msc(:,:,:)       ! the same for the density
    type(MOSE_tensor_3D_type), allocatable :: Msa(:,:,:)       ! the same for the velocity gradients of SA-RC, with their ghost cells
    type(MOSE_tensor_3D_type), allocatable :: Mst(:,:,:)       ! the same for the turbulence variables, where it is not Ms (503-506 walls)
    type(MOSE_vector_3D_type), allocatable :: dl(:,:,:)        ! Average cell length (in i/j/k direction). eg: dl%c(1) is sqrt(dx**2+dy**2+dz**2) of the cell in the i direction
    type(MOSE_d_metrics_type)              :: dir(3)           ! Direction object. Contains: i-faces, j-faces, k-faces; eg: dir(1)%face(i,j,k)%n
    real(R8), allocatable                  :: yn(:,:,:)        ! Nearest wall distance
    real(R8), allocatable                  :: k_rough(:,:,:)   ! Sand-grain roughness height of the nearest wall face [m]
    ! Cut-overlap mesh only (MOSE_IO_Cut): class of each cell (0 active, 1 cut, 2 retired), its group (0: none), and the
    ! boundary faces of the cut cells of the block that the cut file lists
    integer(selected_int_kind(2)), allocatable :: cut_class(:,:,:)
    integer, allocatable                   :: cut_group(:,:,:)
    type(MOSE_cut_bface_type), allocatable :: cut_bface(:)
    real(R8), allocatable                  :: cut_uvol(:,:,:)  ! volume the update divides by: of the group, of the
                                                               ! open part of a cut cell, the cell's otherwise
    type(MOSE_cut_flags_type)              :: cut_bandface(3)  ! faces whose convective flux MOSE_Mod_Cut computes
  end type block_type

  type :: bc_type
    integer                    :: i, j, k, b, f                             ! ijk coordinates, block and face in which the boundary element is located
    integer                    :: type                                      ! BC type (1,9)
    integer                    :: bs, is, js, ks, fs, d11, d12, d21, d22    ! BC 1 (connection) specifications
    type(MOSE_tensor_3D_type)  :: Mg(2)                                     ! Ghost cell metric tensor
    type(MOSE_vector_3D_type)  :: dlg(2)                                    ! Ghost cell average cell length
    real(R8)                   :: volg(2)                                   ! Ghost cell volume
    real(R8), allocatable      :: Pg(:,:)                                   ! Ghost cell primitive stencil
    ! BC 101/201: record of the same face seen from the other block
    integer                    :: partner = 0
    logical                    :: owner = .false.                           ! BC 101/201: this record computes the flux of the face
    ! BC 101/201: residual of the face for this record's cell, (:,1) inviscid, (:,2) viscous
    real(R8), allocatable      :: Fc(:,:)
    integer                    :: ni(2)                                     ! BC chimera
    integer, allocatable       :: donorID(:,:)                              ! BC chimera
    real(R8), allocatable      :: volume_fraction(:)                        ! BC chimera
    real(R8), allocatable      :: ext_flux(:)                               ! Multi-Solver Coupling
  end type bc_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! ------------------------------------------------------
  ! PERFECT GAS EXTENSIONS
  type, extends(block_type) :: MOSE_block_type
    real(R8), dimension(:,:,:,:), allocatable :: P, PO                 ! Primitive variables at time n and n-1: { rho(s) vel p rho*r }, r generic RANS variable
    real(R8), dimension(:,:,:,:), allocatable :: R                     ! Residuals
    real(R8), dimension(:,:,:,:), allocatable :: Visc                  ! Viscous variables of the cells, once per stage
    real(R8), dimension(:,:,:,:), allocatable :: RS1, RS2              ! Implicit smoothing residuals (temporary storage)
    real(R8), dimension(:,:,:,:), allocatable :: fas_q0, fas_f         ! FAS coarse levels: restricted state, forcing term
    real(R8), dimension(:,:,:), allocatable   :: dtlocal               ! Local time step
    real(R8), dimension(:,:,:), allocatable   :: beta                  ! Shock detector flag
    real(R8), dimension(:,:,:), allocatable   :: Ur                    ! Preconditioning reference velocity
    type(MOSE_tensor_3D_type), allocatable    :: vel_gradient(:,:,:)   ! Gradient of velocity
    real(R8), allocatable                     :: rc_term1(:,:,:)       ! Spalart-Shur rotation/curvature correction terms
    real(R8), allocatable                     :: rc_term2(:,:,:)       ! Spalart-Shur rotation/curvature correction terms
    logical                                   :: no_chem = .false.     ! Per disattivare la chimica su un unico blocco
  end type MOSE_block_type

  type, extends(bc_type) :: MOSE_bc_type
    real(R8)                            :: qw, Tw, qrad                      ! BC viscous wall specifications   
    real(R8)                            :: T0, p0, alpha, beta, mach, pamb   ! BC 400 (inflow/outflow) specifications
    real(R8)                            :: mdot, un                          ! BC 400 (inflow/outflow) specifications
    real(R8)                            :: rel_fac                           ! BC 400 (inflow/outflow) specifications
    real(R8), allocatable               :: ci(:)                             ! BC 400 (inflow/outflow) specifications
    ! BC 501 (manifold): the group of the record, its role (1 outlet, 2 inlet), its index in domain % man, and the
    ! parameters of the group (rel_fac above): the loss K on the dynamic head of the outlet faces, the mass flow, total
    ! pressure and total enthalpy of the inlet faces against those of the outlet faces (Lib_BC_Fluxes_Manifold)
    integer                             :: man_gid = 0, man_role = 0, man_idx = 0
    real(R8)                            :: man_K = 0.0_R8, man_mratio = 1.0_R8, man_p0ratio = 1.0_R8, man_dh0 = 0.0_R8
    real(R8)                            :: k_rough  = 0.0_R8                 ! Surface roughness height [m]  (wall BCs 301-302)
    real(R8)                            :: sx       = 0.0_R8                 ! Walls and 400: l0/l1 of the MUSCL distances (Extrapolation_Ratio)
    real(R8)                            :: eps_wall = 0.0_R8                 ! Wall emissivity               (wall BCs 301-302. 503-506)
    real(R8)                            :: cp_wall  = 0.0_R8                 ! Material specific heat capacity   (GSI melting wall 503)
    real(R8)                            :: Ti_wall  = 0.0_R8                 ! Material initial temperature      (GSI melting wall 503)
    real(R8)                            :: dh_wall  = 0.0_R8                 ! Material heat of fusion           (GSI melting wall 503)
    integer                             :: GSI_surf_reac_id = 0              ! GSI reactions ID                  (GSI 505/506)
    integer                             :: GSI_pyro_model_id = 0             ! GSI pyrolysis model ID            (GSI 504)
    integer                             :: pyro_table = 0                    ! pyro_id: table of pyrolysis.dat   (GSI 506)
    real(R8)                            :: phi      = 0.0_R8                 ! mdot_pg/mdot_ch                   (GSI 506)
    real(R8)                            :: h_v0     = 0.0_R8                 ! Virgin-material enthalpy [J/kg]   (GSI 506)
    integer                             :: prop_line = 0                     ! Line of the property line in bc.txt (GSI 506)
    real(R8)                            :: aCoeff, n, pRef, Taf              ! SRM grain (BC 502): mdot_ref, n, p_ref, T_af
    logical                             :: srm_inflow = .false.              ! SRM grain of mode 2: applied as 404 (IO_BC)
    real(R8)                            :: g_srm = 0.0_R8                    ! SRM grain of mode 2: gas mass flux of the burn law at the
                                                                             ! pressure of the boundary cell [kg/(m2 s)], set at every flux
                                                                             ! evaluation (BC_Fluxes, BC_Flux_Record); mdot_ref until the first one (IO_BC)
    real(R8)                            :: u_face(3) = 0.0_R8                ! Inflow records 401-404 (a grain of mode 2 too) and 408: the gas
                                                                             ! velocity of the face state the flux takes [m/s], for the couplers
                                                                             ! (hydra-MI2), set at every flux evaluation (BC_Fluxes, BC_Flux_Record);
                                                                             ! 0 while the face is closed (a slip wall) and before the first one
    real(R8)                            :: psub     = 0.0_R8                 ! Nozzle subsonic  pressure     (nozzle BC 420)
    real(R8)                            :: psup     = 0.0_R8                 ! Nozzle supersonic pressure    (nozzle BC 420)
    real(R8)                            :: p_design   = 0.0_R8               ! Nozzle supersonic design exit pressure, set at set-up (nozzle BC 420)
    real(R8)                            :: rho_design = 0.0_R8               ! Nozzle supersonic design exit density, set at set-up  (nozzle BC 420)
    real(R8)                            :: p_shock    = 0.0_R8               ! Nozzle pressure behind an exit normal shock (BC 420)
    type(time_series_type)              :: p0time
    type(time_series_type), allocatable :: q2d_map(:)                        ! BC 667 (Q2D mapped) time-varying primitive data (one per primitive)
    character(len=llen)                 :: q2d_file = ' '                    ! BC 667 (Q2D mapped) Tecplot filename from bc.txt
    logical                             :: q2d_periodic = .false.            ! BC 667 (Q2D mapped) periodic time signal flag
    ! Wall faces with diffusive-metric = stencil (MOSE_Lib_Stencil_Metrics: Wall_Face_Stencils)
    logical                             :: wstencil = .false.                ! wM, wdT set for this wall face
    real(R8)                            :: wM(3,3) = 0.0_R8                  ! face metric of the wall gradient
    real(R8)                            :: wdT(2) = 0.0_R8                   ! tangential differences of T_w (302)
    ! A wall (301, 302) or a symmetry face (300) of a cut cell or of a group of a cut-overlap mesh: the distance from the
    ! face of the point where the state of the cell stands (MOSE_Mod_Cut: Wall_Distances); 0 on every other record
    real(R8)                            :: wy = 0.0_R8
    ! Faces of type 200 (MOSE_Lib_BC_Fluxes_Rotational): face metric of the viscous flux, set once (Setup_Metrics)
    real(R8)                            :: rM(3,3) = 0.0_R8                  ! Rotational_Periodic_Face_Metric
  end type MOSE_bc_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

  !! ------------------------------------------------------
  !! ------------------------------------------------------
  ! COMPUOND TYPES
  !> A manifold (BC 501): one group of faces joined by a lumped plenum, built from the records of a grid level
  !> (Manifold_Setup) and given the state its faces take at each stage (Manifold_Gather, Lib_BC_Fluxes_Manifold)
  type :: MOSE_manifold_type
    integer  :: gid = 0                                  ! the group id of the records
    integer  :: n_out = 0, n_in = 0                      ! records of each role in the whole domain
    integer  :: first = 0                                ! the first record of the group (its parameters)
    real(R8) :: K = 0.0_R8, rf = 1.0_R8                  ! loss on the dynamic head of the outlet faces; relaxation factor
    real(R8) :: mratio = 1.0_R8, p0ratio = 1.0_R8        ! mass flow and total pressure of the inlet faces over the outlet's
    real(R8) :: dh0 = 0.0_R8                             ! total enthalpy taken out between them [J/kg]
    logical  :: active = .false.                         ! gas leaves through the outlet faces at this stage
    real(R8) :: g_in = 0.0_R8, T0_in = 0.0_R8            ! mass flux and total temperature the inlet faces take
    real(R8) :: p_out = 0.0_R8                           ! static pressure the outlet faces take
    real(R8), allocatable :: ci_in(:)                    ! turbulence (1:nrans) and species (nrans+1:nrans+nsc) of the inlet faces
    real(R8) :: mdot_out = 0.0_R8, mdot_in = 0.0_R8      ! the line of the log: mass flow, total enthalpy and total pressure
    real(R8) :: h0_out = 0.0_R8, h0_in = 0.0_R8          !   of the two sides
    real(R8) :: p0_out = 0.0_R8, p0_in = 0.0_R8
    integer  :: last_line = -1                           ! the iteration of the last line written
  end type MOSE_manifold_type

  !> The cut-overlap data of a grid level (boundary codes 105 and 106), from INPUT/<prefix>cut.txt (MOSE_IO_Cut): one block
  !> H owns the region where it overlaps a block G; the cells of G wholly inside H are retired, those crossed by the
  !> boundary of H are cut (open volume, open faces), a cut cell with less than half of its volume open joins a face
  !> neighbour in a group, and the flux through the boundary of H is one flux per piece, the part of a boundary face of H
  !> (a 105 face) inside one cut cell of G, added to the cell of H and taken from the cell of G.
  !> A pair: the owner H, the cut block G, the mean ratio of their cell sizes at the cut, the number of cut faces of H
  !> where H is the coarser of the two
  type :: MOSE_cut_pair_type
    integer  :: H = 0, G = 0, n_coarser = 0
    real(R8) :: ratio = 0.0_R8
  end type MOSE_cut_pair_type

  !> A cell the cut file lists: block, i, j, k; class (1 cut, 2 retired, 0 the active partner of a group); group (0 none);
  !> volume (the open volume of a cut cell, the whole volume of a partner, 0 for a retired cell); position (the centroid
  !> of the open volume of a cut cell, the 24-tetrahedron centroid of a partner or of a retired cell)
  type :: MOSE_cut_cell_type
    integer  :: c(4) = 0, class = 0, group = 0
    real(R8) :: vol = 0.0_R8, xc(3) = 0.0_R8
  end type MOSE_cut_cell_type

  !> A face of a cut cell whose open part is not the whole face: block, index direction d, face index along d (between
  !> the cells of index n and n + 1), the two other cell indices; the area vector of the open part along increasing index
  !> (zero: a closed face) and its centroid
  type :: MOSE_cut_face_type
    integer  :: b = 0, d = 0, i = 0, j = 0, k = 0
    real(R8) :: S(3) = 0.0_R8, xf(3) = 0.0_R8
  end type MOSE_cut_face_type

  !> A group: two face neighbours of one block, advanced as one cell. holder: the member with the lowest (block, k, j, i),
  !> the cell that names the group in bc.txt; partner: the other one; vol: the sum of the volumes of the two; xc: their
  !> volume-weighted centroid
  type :: MOSE_cut_group_type
    integer  :: holder(4) = 0, partner(4) = 0
    real(R8) :: vol = 0.0_R8, xc(3) = 0.0_R8
  end type MOSE_cut_group_type

  !> A piece: the part of one 105 face of the owner inside one cut cell of the cut block. h: block, i, j, k and face of the
  !> owner's cell; g: block, i, j, k of the cut cell; S: area vector, out of the owner; xp: centroid. F(:,1) inviscid and
  !> F(:,2) viscous: what the piece adds to the residual of the owner's cell (the cut cell takes the opposite)
  type :: MOSE_cut_piece_type
    integer  :: h(5) = 0, g(4) = 0
    real(R8) :: S(3) = 0.0_R8, xp(3) = 0.0_R8
    real(R8), allocatable :: F(:,:)
  end type MOSE_cut_piece_type

  !> A retired cell: block, i, j, k, its position, and the nd cells of the owner (block, i, j, k) whose values, with the
  !> weights w, fill it
  type :: MOSE_cut_retired_type
    integer  :: c(4) = 0, nd = 0
    real(R8) :: xc(3) = 0.0_R8
    integer,  allocatable :: donor(:,:)
    real(R8), allocatable :: w(:)
  end type MOSE_cut_retired_type

  !> A cell whose gradient the cut-overlap fluxes take from least squares (MOSE_Lib_Cut: Setup_Cut_Band): a cell of a cut
  !> block next to the cut (a group as one cell), or a cell of an owner that holds pieces. nm members (2 for a group,
  !> the holder first) at m(:,1:nm); xc: the position of the cell; the n cells of its stencil at nb(:,1:n) (a group by its
  !> holder) with the weights w(:,1:n): gradient = sum over n of w(:,n) (q_n - q_c); xt(:,1:nt): the points where the
  !> fluxes take the state of the cell (centroids of its open faces and of its pieces), which bound the limiter; gb(:,1:ng):
  !> the ghost cells of the first layer across the 106 faces of its members, whose values bound the limiter too
  type :: MOSE_cut_band_type
    integer  :: nm = 0
    integer  :: m(3,2) = 0
    real(R8) :: xc(3) = 0.0_R8
    integer,  allocatable :: nb(:,:)
    integer,  allocatable :: gb(:,:)
    real(R8), allocatable :: w(:,:)
    real(R8), allocatable :: xt(:,:)
    real(R8), allocatable :: g(:,:)          ! the limited gradient of the current stage, (nprim, 3)
    real(R8), allocatable :: gv(:,:)         ! viscous runs: the gradient of the viscous variables, unlimited, (nprim, 3)
    real(R8) :: gr(3) = 0.0_R8               ! turbulence-model runs: the gradient of the density, unlimited
    real(R8) :: rt(2) = 0.0_R8               ! turbulence-model runs: the first turbulence row of the residual of each
                                             ! member before its source
    real(R8), allocatable :: qb(:,:)         ! a donor of the linear fill: the least and the largest value of the
                                             ! cell, of its stencil and of gb, (nprim, 2), of the current stage
    integer  :: nmiss = 0                    ! the neighbours of its members (of the 26 of each) that its stencil
    integer  :: kmiss = 0                    ! leaves out (a ghost cell across a face or an edge that is not in
                                             ! it), and their kinds, a sum of the bits CUT_MISS_* (Setup_Cut_Band)
    ! a cell of the band or a donor of the fill with nmiss > 0: lw(:, n) the weights of the gradient of its quadratic
    ! fit over the cells nb (MOSE_Lib_Cut: Cut_Lopsided_Weights), lop the number of terms of the fit (0: none, the
    ! linear least squares)
    integer  :: lop = 0
    real(R8), allocatable :: lw(:,:)
    ! viscous runs: the quadratic least-squares fit of the viscous variables that the viscous fluxes of the band faces
    ! and of the pieces take (MOSE_Lib_Cut: Cut_Quadratic_Fit): the nq cells of its stencil at qnb(:,1:nq) (a face
    ! ghost by its index outside the block), within index distance qring of a member (0: the fit is linear), with the
    ! weights qw(:,1:nq); qg the gradient at xc and qh the second derivatives (xx, yy, zz, xy, xz, yz) of the current
    ! stage, (nprim, 3) and (nprim, 6)
    integer :: nq = 0, qring = 0
    integer,  allocatable :: qnb(:,:)
    real(R8), allocatable :: qw(:,:), qg(:,:), qh(:,:)
  end type MOSE_cut_band_type

  !> The kinds of the neighbours a least-squares stencil leaves out (MOSE_cut_band_type % kmiss): a face ghost behind an
  !> extrapolated face (400), behind a 105 or a 106 face, behind a wall (301 to 399, 500 to 599), behind any other face
  !> (inflow, outflow, ...); an edge or a corner ghost across any face but 300 and 0
  integer, parameter :: CUT_MISS_400 = 1, CUT_MISS_CUT = 2, CUT_MISS_WALL = 4, CUT_MISS_FACE = 8, CUT_MISS_EDGE = 16

  type :: MOSE_cut_map_type
    integer, allocatable :: at(:,:,:)
  end type MOSE_cut_map_type

  !> The cut-overlap data of one block: the line of CELLS of each cell and of FACES of each face (0: not listed), the
  !> least-squares cells of the block as a cut block (band) and as an owner (own), and the entry of each cell in them.
  !> With the linear fill of the 105 ghost cells: the cells of the block that are their donors (fill, a group once by its
  !> holder), with the stencils, weights and points of the band, and their entry fill_at.
  !> Band faces: the faces between two cells of a cut block with a least-squares cell on one side at least, whose
  !> convective flux MOSE_Mod_Cut computes; bface(:,n) = direction, face index (i, j, k) (between the cells of index n and
  !> n + 1 along the direction), bS and bxf its area vector and centroid (Cut_Face), bflux its flux of the stage along
  !> increasing index, bface_at the line of bface of each face (0: none); bcell(:,n) the cells, not retired, with a band
  !> face; dtc the least-squares cells whose time step is that of the cut (groups, cut cells), by their entry in band.
  !> Edge list: the ghost cells across an edge or a corner of the block that the least-squares stencils take
  !> (MOSE_Lib_Cut: Cut_Edge_Ghost, Cut_Edge_List): eg(:,n) = i, j, k of the ghost cell, then i, j, k of the cell of the
  !> block whose state it takes; egM(n) the number of symmetry faces crossed and egN(:,1:egM(n),n) their unit normals,
  !> through which that state's velocity is reflected one face after the other (Ghost_Symmetry's rule; a face of a
  !> direction of one cell without boundary (0) reflects nothing)
  type :: MOSE_cut_block_type
    integer, allocatable                  :: cell(:,:,:)
    type(MOSE_cut_map_type)               :: face(3)
    integer, allocatable                  :: band_at(:,:,:), own_at(:,:,:), fill_at(:,:,:)
    type(MOSE_cut_band_type), allocatable :: band(:), own(:), fill(:)
    integer,  allocatable                 :: bface(:,:), bcell(:,:), dtc(:)
    real(R8), allocatable                 :: bS(:,:), bxf(:,:), bflux(:,:)
    real(R8), allocatable                 :: bxo(:,:)   ! viscous runs: the position of the side of a band face that is
                                                        ! no least-squares cell (its 24-tetrahedron centroid)
    type(MOSE_cut_map_type)               :: bface_at(3)
    integer,  allocatable                 :: eg(:,:), egM(:)
    real(R8), allocatable                 :: egN(:,:,:)
    ! viscous runs: the cells, no least-squares cell, beside an open band face, with their quadratic fits (vreg, only
    ! m, xc and the fit set), and the entry of each cell in vreg (vreg_at, 0: none)
    type(MOSE_cut_band_type), allocatable :: vreg(:)
    integer, allocatable                  :: vreg_at(:,:,:)
  end type MOSE_cut_block_type

  type :: MOSE_cut_type
    logical :: active = .false.                                 ! a cut-overlap mesh on this level
    ! The fill of the ghost cells of the 105 faces (cut-overlap-fill): each donor's value taken at the ghost cell with its
    ! least-squares gradient before the mean (linear), or the donors' values (convex). Linear only: xg(:,l,r) the
    ! position of the ghost cell of layer l of the 105 record r; fill_count the donor cells, those of them outside the
    ! band, and the retired cells and 106 ghost cells that take a donor in a ghost cell of a 105 face
    logical :: linear_fill = .false.
    real(R8), allocatable :: xg(:,:,:)
    integer :: fill_count(3) = 0
    type(MOSE_cut_pair_type),    allocatable :: pair(:)
    type(MOSE_cut_cell_type),    allocatable :: cl(:)           ! CELLS
    type(MOSE_cut_face_type),    allocatable :: fc(:)           ! FACES
    type(MOSE_cut_group_type),   allocatable :: grp(:)          ! by group id
    type(MOSE_cut_piece_type),   allocatable :: pc(:)           ! PIECES
    ! The pieces of each 105 record of the owner, pc_rec(pc_rec_first(r) : pc_rec_first(r) + pc_rec_count(r) - 1), and of
    ! each cut cell (by its line of CELLS), pc_cell(pc_cell_first(c) : pc_cell_first(c) + pc_cell_count(c) - 1)
    integer, allocatable :: pc_rec_first(:), pc_rec_count(:), pc_rec(:)
    integer, allocatable :: pc_cell_first(:), pc_cell_count(:), pc_cell(:)
    type(MOSE_cut_retired_type), allocatable :: ret(:)          ! RETIRED
    type(MOSE_cut_block_type),   allocatable :: blk(:)
    ! The boundary records whose ghost cells are filled after the retired cells: those on a retired cell and those whose
    ! fill reads one (MOSE_Mod_Cut: Mark_Late_Records)
    logical, allocatable :: late(:)
  end type MOSE_cut_type

  type :: MOSE_domain_type
    real(R8)                                         :: time             ! Solution time
    real(R8)                                         :: dtglobal         ! Global dt for time accurate simulation
    integer                                          :: iter, itermax    ! Iteration number
    integer                                          :: nb, nbound       ! Number of blocks, number of boundary faces
    integer, dimension(:,:), allocatable             :: n_bf             ! Number of bc elements per faces per block
    type(MOSE_block_type), dimension(:), allocatable :: blk              ! Allocatable block type
    type(MOSE_bc_type),    dimension(:), allocatable :: bc               ! Allocatable bc object
    ! MPI local BC indices (built by build_local_bc_index)
    integer                                          :: n_local_bc = 0
    integer, dimension(:), allocatable               :: local_bc_idx
    integer                                          :: n_local_bs = 0
    integer, dimension(:), allocatable               :: local_bs_idx
    ! The same local BC indices grouped by block and face, for BC_Fluxes: the records of face f
    ! of block b are local_bf_idx(local_bf_first(b,f) : local_bf_first(b,f) + local_bf_count(b,f) - 1)
    integer, dimension(:,:), allocatable             :: local_bf_first
    integer, dimension(:,:), allocatable             :: local_bf_count   ! 0 on blocks of other ranks
    integer, dimension(:), allocatable               :: local_bf_idx
    integer                                          :: mg_level = 1     ! Multigrid level of this domain (selects exchange schedules)
    logical                                          :: fas_forcing = .false. ! Coarse level of a multigrid cycle (forcing term on)
    ! The manifolds (501) of this grid level (Manifold_Setup)
    integer                                          :: nman = 0
    type(MOSE_manifold_type), dimension(:), allocatable :: man
    ! Cut-overlap mesh (boundary codes 105 and 106)
    type(MOSE_cut_type)                              :: cut
  end type MOSE_domain_type

  type :: MOSE_simulation_type
    type(MOSE_domain_type), dimension(:), allocatable  :: domain
    type(ORION_data), dimension(:), allocatable        :: IOfield
  end type MOSE_simulation_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

end module MOSE_Advanced_Types_m