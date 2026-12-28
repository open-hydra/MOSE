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
    logical                             :: blowing = .false.                 ! coupled face (103) blowing its solid partner's gas: hydra sets it, T_w in Tw, the mass flux in mdot
    real(R8)                            :: mdot_blown = 0.0_R8               ! the mass flux [kg/(m^2 s)] such a face passed in its last call (> 0 blown, < 0 sucked, 0: closed as a wall)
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
    real(R8)                            :: binder_vf = 1.0_R8                ! Binder volume fraction of the fuel (GSI 504): 1 an unloaded
                                                                             ! fuel; below 1 a fuel loaded with a condensed phase, of which
                                                                             ! the binder alone pyrolyses (the pyrolysis law is times it)
    real(R8)                            :: g_gsi = 0.0_R8                    ! GSI 504: gas mass flux the wall blows in [kg/(m2 s)], >= 0, for
                                                                             ! the couplers (hydra-MI2), set at every flux evaluation
                                                                             ! (BC_Fluxes); 0 while the surface is inert and before the first one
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
                                                                             ! 0 while the face is closed (a slip wall) and before the first one.
                                                                             ! A pyrolysing wall (504): its blowing velocity g_gsi/rho_wall along
                                                                             ! the normal, into the gas (BC_Fluxes); 0 while the surface is inert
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
  end type MOSE_domain_type

  type :: MOSE_simulation_type
    type(MOSE_domain_type), dimension(:), allocatable  :: domain
    type(ORION_data), dimension(:), allocatable        :: IOfield
  end type MOSE_simulation_type
  !! ------------------------------------------------------
  !! ------------------------------------------------------

end module MOSE_Advanced_Types_m