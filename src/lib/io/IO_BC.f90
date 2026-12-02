module MOSE_IO_BC
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none
  private
  public :: Setup_BC
  public :: Print_BC_Summary

  ! BC type counters — populated by Read_BCfile, consumed by Print_BC_Summary
  integer :: nconnect, nwall, ngsi, nSRM, nSRMin, nio, nsym, nper, nchimera, ncoupled, next, nKaffs, nstate
  integer :: ncut                           ! cut-overlap records (105, 106), at level 1
  integer :: nreac                          ! walls with the surface reactions of a carbon wall (505, 506)
  integer :: n506                           ! walls of the pyrolysing ablator (506), at level 1
  integer :: npyro                          ! records 506 with phi > 0, every level: INPUT/<prefix>pyrolysis.dat is read
  logical :: has_tdep_bc

  ! Empty fields of a property line. A null value of list-directed input (two commas with only blanks between) leaves
  ! its variable as it was: undefined for a field without a default value. Read_BCfile sets those fields to EMPTY
  ! (IEMPTY for integers, a blank token for a direction) before the read, and Need_R, Need_I and Need_Inlet stop the run
  ! on a field still EMPTY after it; a field with a default value keeps it (docs/user-guide/reference/boundary-conditions.md). Every
  ! number of a property line, required or with a default value, must be finite (Need_Finite, before the test of EMPTY):
  ! every comparison with a NaN is false, so a NaN passes the test of EMPTY, and with -ffast-math, an option of the
  ! RELEASE build, the compiler can take it for EMPTY.
  real(R8), parameter :: EMPTY  = -huge(1.0_R8)
  integer,  parameter :: IEMPTY = -huge(1)

  ! The name of the boundary file that Read_BCfile reads, for the messages that name a line of it: bc.txt, or
  ! bc<level>.txt on a coarse multigrid level, after the phase prefix (at most clen = 16 characters)
  character(len=32) :: bc_name = 'bc.txt'

  ! Check_BC refused the cut-overlap records of the finest level: the files of the coarse levels are not opened, the
  ! message stays the finest level's
  logical :: cut_refused = .false.

contains

  subroutine Setup_BC ( domain )
    use MOSE_Advanced_Types_m
    use FLINT_Lib_Thermodynamic, only: species_names
    use MOSE_Config_Types_m,     only: obj_multigrid, obj_io_bc
    use MOSE_Global_m,           only: model, MOSE_phase_prefix
    use MOSE_IO_BC_Q2D,          only: Setup_Q2D_BC_Data
    use MOSE_Lib_GSI,            only: GSI_Initialize
    use MOSE_Mod_MPI,            only: mpi_stop_all
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain(obj_multigrid%MGL)
    ! Local
    integer :: m, error
    character(len=:), allocatable :: missing   ! species of the surface reactions that the gas lacks (GSI_Initialize)

    do m = 1, obj_multigrid%MGL

      !! Phase 1: Allocate and check
      call Allocate_BC ( domain(m) )

      if (allocated(obj_io_bc%viscous_flag)) deallocate(obj_io_bc%viscous_flag)
      allocate ( obj_io_bc%viscous_flag( 6 * domain(m) % nb, 6 ) )
      obj_io_bc%viscous_flag = .false.

      if (allocated(obj_io_bc%coupling_flag)) deallocate(obj_io_bc%coupling_flag)
      allocate ( obj_io_bc%coupling_flag( 6 * domain(m) % nb, 6 ) )
      obj_io_bc%coupling_flag = .false.

      error = Check_BC ( domain(m) % nbound, m )
      if (error /= 0) cycle

      !! Phase 2: Read
      call Read_BCfile ( domain(m) % bc, domain(m) % n_bf, m )

      call Pair_Connections ( domain(m), m )

      ! A face of type 200 takes what lies beyond it from the other k face of its block
      call Check_Rotational_Faces ( domain(m) )

      if (m == 1) call Setup_Q2D_BC_Data ( domain(m) )

      if ((any(obj_io_bc%viscous_flag)) .and. (model==0)) then
        obj_io_bc%error_message = '[ERROR] Viscous wall BCs assigned with Eulerian model'
      end if

    end do

    !! Phase 3: Initialize BCs for specific models
    ! GSI BCs. The surface reactions of a carbon wall (505, 506: GSI_Carbon_Bradley) need their eight species in the gas:
    ! without one of them the run stops here, on every rank (every rank reads the same phase.txt and bc.txt)
    if (ngsi > 0) then
      call GSI_Initialize(species_names, missing)
      if ( nreac > 0 .and. len(missing) > 0 ) call mpi_stop_all ( '[ERROR] '//trim(MOSE_phase_prefix)//'bc.txt: the '// &
        'surface reactions of the walls 505 and 506 (Bradley) need the species O2, O, OH, H, H2, H2O, CO and CO2 in the '// &
        'gas (phase.txt); it has no '//missing )
    end if
    ! The pyrolysis-gas tables of the walls 506 that blow it (phi > 0): INPUT/<prefix>pyrolysis.dat, read once here on every
    ! rank, and only read afterwards (the boundary fluxes, in parallel)
    if (npyro > 0) call Load_Pyrolysis_Tables ( domain )

  end subroutine Setup_BC


  subroutine Allocate_BC ( domain )
    use MOSE_Advanced_Types_m
    implicit none
    class(MOSE_domain_type) :: domain
    ! Local
    integer :: b, n, ni, nj, nk

    n = 0
    do b = 1, domain % nb
      ni = domain % blk(b) % dim(1)
      nj = domain % blk(b) % dim(2)
      nk = domain % blk(b) % dim(3)
      n = n + 2*nj*nk + 2*ni*nk + 2*nj*ni
    enddo

    domain % nbound = n
    allocate ( domain % bc ( domain % nbound ) )
    allocate ( domain % n_bf ( domain % nb, 6 ) )
    
  end subroutine Allocate_BC


  function Check_BC (n, level) result(ios)
    use MOSE_Config_Types_m, only: obj_io_bc, obj_multigrid, obj_rot, obj_rans, obj_space_scheme, obj_soot, &
                                   obj_riemann
    use MOSE_Global_m,       only: MOSE_phase_prefix, model
    use MOSE_Mod_MPI,        only: mpi_size_
    use IR_Precision,        only: str
    implicit none
    integer, intent(in)  :: n, level
    integer              :: ios
    integer              :: di(5), ti, unitfile, n_proof
    integer              :: c, ci, cii
    integer              :: n102, n105                ! chimera and cut-overlap records
    character(len=:), allocatable :: cut_msg          ! why this version does not run the cut-overlap records

    ios = 0
    if (level == 1) cut_refused = .false.
    if (cut_refused) then
      ios = 1
      return
    endif

    ! Open file
    if (level == 1) then
      open(newunit=unitfile,file='INPUT/'//trim(MOSE_phase_prefix)//'bc.txt',status='old',iostat=ios,action='read')
    else
      open(newunit=unitfile,file='INPUT/'//trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt',status='old',iostat=ios,action='read')
    endif
    if (ios/=0) then
      obj_io_bc%error_message = '[ERROR] Boundary condition file not found for grid '//trim(str(.true.,level))
      return
    endif

    ! Cheak BC file consistency
    ios = 0; n_proof = -1
    n102 = 0; n105 = 0
    do while (ios==0)
      read( unitfile,*,iostat=ios ) di(1), di(2), di(3), di(4), di(5), ti
      ! Dispatch to skip the right number of extra lines.
      ! This list must stay in step with the property lines actually consumed by
      ! Read_BC below: if a type reads one there but is missing here, the scan
      ! mistakes its property line for a record and the whole file is rejected.
      ! IDs with ONE property line:
      !   101/103 = connection | 201 = periodic | 301,302 = wall | 401-410,420 = inlet/outlet
      !   501 = manifold | 502 = srm | 503-506 = gas-surface interaction
      ! IDs with NO property line:
      !   300 = symmetry | 400 = extrapolation | 409 = forced outlet
      ! IDs with VARIABLE-length property lines:
      !   102 = chimera | 104 = coupled multi-solver chimera | 105, 106 = cut-overlap (the grammar of 102)
      select case(ti)
      case(101, 103, 201, 301, 302, 401:408, 410, 420, 501:506)
        read( unitfile,*,iostat=ios )
      case(102, 104, 105, 106)
        if (ios == 0 .and. ti == 102) n102 = n102 + 1
        if (ios == 0 .and. ti >= 105) n105 = n105 + 1
        read( unitfile,*,iostat=ios ) ci, cii
        do c = 1, ci+cii
          read( unitfile,*,iostat=ios )
        enddo
      end select
      n_proof = n_proof + 1
    enddo

    if (n_proof /= n) then
      obj_io_bc%error_message = '[ERROR] Boundary conditions number ('//str(.true.,n_proof)//') is different than the one of the initial conditions ('//str(.true.,n)//')'
      close(unitfile)
      return
    endif

    ! Cut-overlap records (105, 106): what this version runs them with; refused exactly when a message is set
    if (n105 > 0) then
      cut_msg = ''
      if (n102 > 0) then
        cut_msg = '[ERROR] MOSE: '//trim(MOSE_phase_prefix)//'bc.txt holds 102 (chimera) records '// &
          'beside 105/106 (cut-overlap) records: a phase uses one of the two (104 is allowed beside either)'
      else if (obj_multigrid%MGL > 1) then
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) need one grid level: '// &
          '[MOSE-Multigrid] levels (or [HYDRA-Multigrid] levels) is '//trim(str(.true., obj_multigrid%MGL))
      else if (mpi_size_ > 1) then
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) run on one MPI process: '// &
          'this run has '//trim(str(.true., mpi_size_))
      else if (obj_rot%enabled) then
        ! the frame velocity of a face is taken at the mean of its nodes, not at the centroid of its open part
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) in a rotating frame are not '// &
          'supported by this version'
      else if (model == 2 .and. trim(obj_rans%model) /= 'SA') then
        ! the sources of the other models take central differences next to the cut (the rotation and curvature terms,
        ! the two-equation and Reynolds-stress models), or have no test on a cut mesh (SA-R, SAcomp)
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with turbulence = '//trim(obj_rans%model)// &
          ' are not supported by this version: a cut-overlap mesh runs the Euler equations, laminar Navier-Stokes '// &
          'or turbulence = SA'
      else if (trim(obj_space_scheme%description) /= 'MUSCL') then
        ! the cut and band cells reconstruct with their limited least-squares gradients whatever the scheme: the regular
        ! cells alone would be first order
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with a first-order reconstruction are not '// &
          'supported by this version: a cut-overlap mesh runs space-reconstruction = MUSCL'
      else if (obj_soot%enabled) then
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with soot-generation = '//trim(obj_soot%model)// &
          ' are not supported by this version'
      else if (trim(obj_riemann%description) == 'exact' .or. trim(obj_riemann%description) == 'Exact') then
        ! the exact solver's energy flux takes the total enthalpy with the normal speed only: in a uniform flow the
        ! missing tangential kinetic energy cancels between the opposite faces of a parallelepiped, not over the faces
        ! and pieces of a cut cell
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with riemann-solver = '// &
          trim(obj_riemann%description)//' are not supported by this version'
      else if (trim(obj_riemann%description) == 'LMRoe') then
        ! built with the release flags (fast floating point) the low-Mach Roe flux keeps a uniform flow only to 1e-8
        ! beside the owner's faces: no gate holds it on a cut-overlap mesh under the production compiler
        cut_msg = '[ERROR] MOSE: boundary codes 105/106 (cut-overlap) with riemann-solver = LMRoe are not '// &
          'supported by this version'
      endif
      if (len(cut_msg) > 0) then
        obj_io_bc%error_message = cut_msg
        cut_refused = .true.
        ios = 1
        close(unitfile)
        return
      endif
    endif

    ! Validation passed: reset ios (non-zero from EOF) to signal success
    ios = 0
    close(unitfile)

  end function Check_BC


  subroutine Read_BCfile ( bc, n_bf, level )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m, only: obj_io, obj_io_bc
    use MOSE_Global_m
    use IR_Precision
    implicit none
    type(MOSE_bc_type), dimension(:), intent(inout) :: bc
    integer, intent(in)                             :: level
    integer, dimension(1:,1:), intent(inout)        :: n_bf
    ! Local
    integer :: cc, i, s, nnozzle
    integer :: unitfile, ios, cios, ip
    integer :: nline                         ! lines of the file read so far (Next_Line)
    integer :: last420                       ! the last record of type 420 read (Nozzle_States), 0 before the first
    integer :: nzero_chim
    character(len=llen) :: p0file
    character(len=32) :: alpha_tok, beta_tok
    real(R8) :: srm_head(5)                  ! mdot_ref, n, p_ref, T_af, mode: the head of the line of a 502
    character(len=:), allocatable :: pline   ! a property line, read whole
    character(len=256) :: msg402
    character(len=256) :: q2d_line

    cios = 0

    ! Open file
    if (level == 1) then
      open(newunit=unitfile,file='INPUT/'//trim(MOSE_phase_prefix)//'bc.txt',status='old',iostat=ios,action='read')
    else
      open(newunit=unitfile,file='INPUT/'//trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt',status='old',iostat=ios,action='read')
    endif
    if (ios/=0) then
      obj_io_bc%error_message = '[ERROR] Boundary condition file not found for grid '//trim(str(.true.,level))
      return
    endif
    if (level == 1) then
      bc_name = trim(MOSE_phase_prefix)//'bc.txt'
    else
      bc_name = trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,level))//'.txt'
    endif

    ! Counters for specific BC types
    if (level == 1) then
      nconnect = 0
      nwall    = 0
      ngsi     = 0
      nreac    = 0
      n506     = 0
      npyro    = 0
      nSRM     = 0
      nSRMin   = 0
      nio      = 0
      nsym     = 0
      nper     = 0
      nchimera = 0
      ncut     = 0
      nnozzle  = 0
      ncoupled = 0
      next     = 0
      nKaffs   = 0
      nstate     = 0
      has_tdep_bc = .false.
    endif

    ! Counter for number of cells per face in each block
    n_bf = 0
    nzero_chim = 0

    ! Read file
    nline = 0
    last420 = 0
    do i = 1, size(bc)

      ! ── First line: block, ijk, face, ATLAS BC ID ─────────────────────────
      ! Every line is read whole (Next_Line, which counts the lines of the file and skips
      ! the blank ones as a list-directed read does), then as its values.
      call Next_Line ( unitfile, pline, ios, nline )
      if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%b, bc(i)%i, bc(i)%j, bc(i)%k, bc(i)%f, bc(i)%type
      if ( ios /= 0 ) call BC_Line_Error ( i, -1, nline, pline )

      ! n_bf update
      n_bf( bc(i) % b, bc(i) % f ) = n_bf( bc(i) % b, bc(i) % f ) + 1

      ! ── Second line: property data, BC-type dependent ────────────────────
      select case( bc(i) % type )

        ! ─────────────────────────────────────────────────────────────────────
        ! Connection and periodic BCs
        case(101, 201)
          if (level == 1) nconnect = nconnect + 1
          bc(i)%bs = IEMPTY ; bc(i)%is = IEMPTY ; bc(i)%js = IEMPTY ; bc(i)%ks = IEMPTY ; bc(i)%fs = IEMPTY
          bc(i)%d11 = IEMPTY ; bc(i)%d12 = IEMPTY ; bc(i)%d21 = IEMPTY ; bc(i)%d22 = IEMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%bs, bc(i)%is, bc(i)%js, bc(i)%ks, bc(i)%fs, bc(i)%d11, bc(i)%d12, bc(i)%d21, bc(i)%d22
          if ( ios == 0 ) call Need_I ( i, bc(i)%type, nline, [ bc(i)%bs, bc(i)%is, bc(i)%js, bc(i)%ks, bc(i)%fs, &
                                        bc(i)%d11, bc(i)%d12, bc(i)%d21, bc(i)%d22 ], 'bs is js ks fs d11 d12 d21 d22' )
          allocate ( bc(i) % Pg (nprim, 6) )
          allocate ( bc(i) % Fc (nprim, 2) )
          bc(i) % Fc = 0d0

        ! ─────────────────────────────────────────────────────────────────────
        ! Chimera overlap BC (102), coupled multi-solver chimera (104, donors are FUSS cells) and cut-overlap (105:
        ! a face of the owner, donors are cells of the cut block; 106: a face of the cut block inside the owner,
        ! donors are cells of the owner)
        case(102, 104, 105, 106)
          if (level == 1) then
            if (bc(i)%type <= 104) nchimera = nchimera + 1
            if (bc(i)%type >= 105) ncut = ncut + 1
          endif
          bc(i)%ni = IEMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) (bc(i)%ni(cc),cc=1,2)
          if ( ios /= 0 ) call BC_Line_Error ( i, bc(i)%type, nline, pline )
          call Need_I ( i, bc(i)%type, nline, bc(i)%ni, 'n1 n2' )
          allocate(bc(i)%donorID(1:sum(bc(i)%ni),1:4))
          allocate(bc(i)%volume_fraction(1:sum(bc(i)%ni)))
          bc(i)%donorID = IEMPTY
          bc(i)%volume_fraction = EMPTY
          do s = 1, bc(i)%ni(1)
            call Next_Line ( unitfile, pline, ios, nline )
            if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%donorID(s,1:4), bc(i)%volume_fraction(s)
            if ( ios /= 0 ) call BC_Line_Error ( i, bc(i)%type, nline, pline )
            if ( ios == 0 ) call Need_I ( i, bc(i)%type, nline, bc(i)%donorID(s,1:4), 'bD iD jD kD' )
            if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, bc(i)%volume_fraction(s:s), 'vol_frac' )
            if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%volume_fraction(s:s), 'vol_frac' )
          enddo
          do s = bc(i)%ni(1)+1, bc(i)%ni(1)+bc(i)%ni(2)
            call Next_Line ( unitfile, pline, ios, nline )
            if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%donorID(s,1:4), bc(i)%volume_fraction(s)
            if ( ios /= 0 ) call BC_Line_Error ( i, bc(i)%type, nline, pline )
            if ( ios == 0 ) call Need_I ( i, bc(i)%type, nline, bc(i)%donorID(s,1:4), 'bD iD jD kD' )
            if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, bc(i)%volume_fraction(s:s), 'vol_frac' )
            if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%volume_fraction(s:s), 'vol_frac' )
          enddo
          if (sum(bc(i)%volume_fraction(1:bc(i)%ni(1))) < 0.5d0 .or. &
              sum(bc(i)%volume_fraction(bc(i)%ni(1)+1:sum(bc(i)%ni))) < 0.5d0) then
            nzero_chim = nzero_chim + 1
          endif
          if (bc(i)%type /= 104) then
            allocate ( bc(i) % Pg (nprim, 6) )
          else
            if (level == 1) ncoupled = ncoupled + 1
            ! 104: coupled wall as for 103 (solid T stencil, coupling flux, wall output)
            obj_io_bc%coupling_flag( bc(i)%b , bc(i)%f ) = .true.
            allocate ( bc(i) % Pg (1, 6) )
            allocate ( bc(i) % ext_flux (nprim) )
            bc(i) % ext_flux = 0.0
          endif

        ! ─────────────────────────────────────────────────────────────────────
        ! Axisymmetry
        case(200)
          if (level == 1) nper = nper + 1

        ! ─────────────────────────────────────────────────────────────────────
        ! Euler symmetry
        case(300)
          if (level == 1) nsym = nsym + 1

        ! ─────────────────────────────────────────────────────────────────────
        ! Extrapolation
        case(400)
          if (level == 1) next = next + 1

        ! ─────────────────────────────────────────────────────────────────────
        ! Wall, prescribed heat flux
        ! Second line: q, roughness_ks, emissivity_eps  (comma-separated reals)
        case(301)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%qw = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%qw, bc(i)%k_rough, bc(i)%eps_wall
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%qw, bc(i)%k_rough, bc(i)%eps_wall ], &
                                             'q_wall k_rough eps_wall' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%qw ], 'q_wall' )

        ! ─────────────────────────────────────────────────────────────────────
        ! Wall, prescribed temperature
        ! Second line: T, roughness_ks, emissivity_eps
        case(302)
          if (level == 1) nwall = nwall + 1
          obj_io_bc%viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%Tw = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%Tw, bc(i)%k_rough, bc(i)%eps_wall
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%Tw, bc(i)%k_rough, bc(i)%eps_wall ], &
                                             'T_wall k_rough eps_wall' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%Tw ], 'T_wall' )

        ! ─────────────────────────────────────────────────────────────────────
        ! Inlet, stag. conditions (T0, p0)
        ! Second line: T0, p0, alpha, beta, rel_fac, massf(1:nsc), turb(1:nrans)
        case(401)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%T0 = EMPTY ; bc(i)%p0 = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          alpha_tok = ' ' ; beta_tok = ' '
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%T0, bc(i)%p0, alpha_tok, beta_tok, bc(i)%rel_fac, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) call Need_Inlet ( i, nline, bc(i), [ bc(i)%T0, bc(i)%p0 ], 'T0 p0', &
                                            alpha_tok, beta_tok )
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )

        ! ─────────────────────────────────────────────────────────────────────
        ! Inlet, time-varying p0
        ! Second line: T0, p0_time_file, alpha, beta, rel_fac, massf, turb
        case(402)
          if (level == 1) nio = nio + 1
          has_tdep_bc = .true.
          allocate( bc(i) % ci(1 : nsc+nrans) )
          ! Read as one line and split by hand (Read_Inlet_402): read as a list, a file
          ! name with a directory would end at its slash, and the values after it would be lost.
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) then
            call Read_Inlet_402 ( pline, bc(i), p0file, alpha_tok, beta_tok, ios, msg402 )
          else
            msg402 = 'the property line is missing'
          end if
          if ( ios /= 0 ) then
            block
              use MOSE_Mod_MPI, only: mpi_stop_all
              character(len=512) :: msg
              write(msg,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', i, ', type 402): '// &
                trim(msg402)
              call mpi_stop_all(trim(msg))
            end block
          end if
          ! Every number of the line is finite, as Need_Inlet checks for the other inlets
          call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%T0, bc(i)%rel_fac ], 'T0 rel_fac' )
          call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci(nrans+1:nrans+nsc), 'massf' )
          call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci(1:nrans), 'turb' )
          call bc(i)%p0time%initialize(file=trim(p0file))
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )

        ! ─────────────────────────────────────────────────────────────────────
        ! Inlet, mass-flux g + T0
        ! Second line: T0, g, alpha, beta, rel_fac, massf, turb
        case(403)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%T0 = EMPTY ; bc(i)%mdot = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          alpha_tok = ' ' ; beta_tok = ' '
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%T0, bc(i)%mdot, alpha_tok, beta_tok, bc(i)%rel_fac, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) call Need_Inlet ( i, nline, bc(i), [ bc(i)%T0, bc(i)%mdot ], 'T0 g', &
                                            alpha_tok, beta_tok )
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )
          if ( ios == 0 ) call Need_Inward ( i, bc(i)%type, nline, bc(i)%f, bc(i)%mdot, 'g' )

        ! ─────────────────────────────────────────────────────────────────────
        ! Inlet, mass-flux g + T (static)
        ! Second line: T, g, alpha, beta, rel_fac, massf, turb
        case(404)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%T0 = EMPTY ; bc(i)%mdot = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          alpha_tok = ' ' ; beta_tok = ' '
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%T0, bc(i)%mdot, alpha_tok, beta_tok, bc(i)%rel_fac, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) call Need_Inlet ( i, nline, bc(i), [ bc(i)%T0, bc(i)%mdot ], 'T g', &
                                            alpha_tok, beta_tok )
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )
          if ( ios == 0 ) call Need_Inward ( i, bc(i)%type, nline, bc(i)%f, bc(i)%mdot, 'g' )

        ! ─────────────────────────────────────────────────────────────────────
        ! Supersonic inlet, M + T (static) + p (static)
        ! Second line: mach, T, p, alpha, beta, rel_fac, massf, turb
        case(405)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%mach = EMPTY ; bc(i)%T0 = EMPTY ; bc(i)%pamb = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          alpha_tok = ' ' ; beta_tok = ' '
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%mach, bc(i)%T0, bc(i)%pamb, alpha_tok, beta_tok, bc(i)%rel_fac, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) call Need_Inlet ( i, nline, bc(i), [ bc(i)%mach, bc(i)%T0, bc(i)%pamb ], 'mach T p', &
                                            alpha_tok, beta_tok )
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )

        ! ─────────────────────────────────────────────────────────────────────
        ! Outlet, prescribed back pressure (if zero, extrapolation)
        ! Second line: p_back, rel_fac
        case(406)
          if (level == 1) nio = nio + 1
          bc(i)%pamb = EMPTY ; bc(i)%rel_fac = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%pamb, bc(i)%rel_fac
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%pamb, bc(i)%rel_fac ], 'p_back rel_fac' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%pamb, bc(i)%rel_fac ], 'p_back rel_fac' )

        ! ─────────────────────────────────────────────────────────────────────
        ! Ambient, T0 + p0 + back pressure
        ! Second line: T0, p0, p_back, alpha, beta, rel_fac, massf, turb
        case(407)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%T0 = EMPTY ; bc(i)%p0 = EMPTY ; bc(i)%pamb = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          alpha_tok = ' ' ; beta_tok = ' '
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%T0, bc(i)%p0, bc(i)%pamb, alpha_tok, beta_tok, bc(i)%rel_fac, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) call Need_Inlet ( i, nline, bc(i), [ bc(i)%T0, bc(i)%p0, bc(i)%pamb ], 'T0 p0 p_back', &
                                            alpha_tok, beta_tok )
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )

        ! ─────────────────────────────────────────────────────────────────────
        ! Inlet, mass-flux un + T (static)
        ! Second line: T, un, alpha, beta, rel_fac, massf, turb
        case(408)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%T0 = EMPTY ; bc(i)%un = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          alpha_tok = ' ' ; beta_tok = ' '
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%T0, bc(i)%un, alpha_tok, beta_tok, bc(i)%rel_fac, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) call Need_Inlet ( i, nline, bc(i), [ bc(i)%T0, bc(i)%un ], 'T un', &
                                            alpha_tok, beta_tok )
          if ( ios == 0 ) call Need_Direction ( i, bc(i)%type, nline, alpha_tok, beta_tok, bc(i)%alpha, bc(i)%beta )
          if ( ios == 0 ) call Need_Inward ( i, bc(i)%type, nline, bc(i)%f, bc(i)%un, 'un' )

        ! ─────────────────────────────────────────────────────────────────────
        ! Assigned state via time-varying file
        case(410)
          if (level == 1) nstate = nstate + 1
          allocate ( bc(i) % Pg (nprim, 6) )
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 .and. len_trim(pline) > len(q2d_line) ) ios = 1   ! a name that does not fit q2d_file
          q2d_line = pline
          q2d_line = adjustl(q2d_line)
          ip = index(trim(q2d_line), ',')
          if (ip > 0) then
            bc(i)%q2d_file = q2d_line(1:ip-1)
            if (index(q2d_line(ip:), 'periodic') > 0) bc(i)%q2d_periodic = .true.
          else
            bc(i)%q2d_file = trim(q2d_line)
          endif

        ! ─────────────────────────────────────────────────────────────────────
        ! Choked-nozzle BC
        ! Second line: T0, p0, psub, psup, g, rel_fac, yi, turb
        case(420)
          if (level == 1) nio = nio + 1
          allocate( bc(i) % ci(1 : nsc+nrans) )
          bc(i)%T0 = EMPTY ; bc(i)%p0 = EMPTY ; bc(i)%psub = EMPTY ; bc(i)%psup = EMPTY ; bc(i)%mdot = EMPTY
          bc(i)%rel_fac = EMPTY ; bc(i)%ci = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%T0, bc(i)%p0, bc(i)%psub, bc(i)%psup, bc(i)%mdot, bc(i)%rel_fac, &
            (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
          if ( ios == 0 ) then
            call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%T0, bc(i)%p0, bc(i)%psub, bc(i)%psup, bc(i)%mdot, &
                               bc(i)%rel_fac ], 'T0 p0 p_sub p_sup g rel_fac' )
            call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci(nrans+1:nrans+nsc), 'massf' )
            call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci(1:nrans), 'turb' )
            call Need_R ( i, bc(i)%type, nline, [ bc(i)%T0, bc(i)%p0, bc(i)%psub, bc(i)%psup ], 'T0 p0 p_sub p_sup' )
            call Need_R ( i, bc(i)%type, nline, [ bc(i)%mdot, bc(i)%rel_fac ], 'g rel_fac' )
            call Need_R ( i, bc(i)%type, nline, bc(i)%ci(nrans+1:nrans+nsc), 'massf' )
            call Need_R ( i, bc(i)%type, nline, bc(i)%ci(1:nrans), 'turb' )
            call Need_Inward ( i, bc(i)%type, nline, bc(i)%f, bc(i)%mdot, 'g' )
            ! The thresholds of the record, the supersonic design exit state of its nozzle and p_shock
            call Nozzle_States ( i, nline, bc, last420 )
            last420 = i
          end if

        ! ─────────────────────────────────────────────────────────────────────
        ! A type that MOSE does not apply: 409 (a forced outlet). No branch of the boundary fluxes applies it, so the face
        ! would get no flux: the run stops here, at the line of the record (Unapplied_Type).
        case(409)
          call Unapplied_Type ( i, bc(i)%type, nline )

        ! ─────────────────────────────────────────────────────────────────────
        ! Manifold (501): the faces of a group joined by a lumped plenum (Lib_BC_Fluxes_Manifold)
        ! Second line: gid, role, K, rel_fac, mdot_ratio, p0_ratio, dh0, as the boundary-condition builder of ATLAS writes
        !   them: the group id and the role of the face (1 outlet: the gas leaves the domain there; 2 inlet: it comes
        !   back), two integers; the loss K on the dynamic head of the outlet faces; the relaxation factor of the faces;
        !   the mass flow, total pressure and total enthalpy of the inlet faces against those of the outlet faces. The
        !   groups (the same parameters on every record, an outlet and an inlet face in each) are checked once every
        !   record of the level is read (Manifold_Setup).
        case(501)
          if (level == 1) nio = nio + 1
          bc(i)%man_gid = IEMPTY ; bc(i)%man_role = IEMPTY
          bc(i)%man_K = EMPTY ; bc(i)%rel_fac = EMPTY ; bc(i)%man_mratio = EMPTY ; bc(i)%man_p0ratio = EMPTY
          bc(i)%man_dh0 = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%man_gid, bc(i)%man_role, bc(i)%man_K, bc(i)%rel_fac, &
                                                       bc(i)%man_mratio, bc(i)%man_p0ratio, bc(i)%man_dh0
          if ( ios == 0 ) call Need_I ( i, bc(i)%type, nline, [ bc(i)%man_gid, bc(i)%man_role ], 'gid role' )
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%man_K, bc(i)%rel_fac, bc(i)%man_mratio, &
                                             bc(i)%man_p0ratio, bc(i)%man_dh0 ], 'K rel_fac mdot_ratio p0_ratio dh0' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%man_K, bc(i)%rel_fac, bc(i)%man_mratio, &
                                        bc(i)%man_p0ratio, bc(i)%man_dh0 ], 'K rel_fac mdot_ratio p0_ratio dh0' )
          if ( ios == 0 ) call Need_Manifold ( i, nline, bc(i) )

        ! ─────────────────────────────────────────────────────────────────────
        ! SRM grain boundary
        ! Second line: mdot_ref, n, p_ref, T_af, mode, massf(1:nsc) [, turb(1:nrans) in mode 2]
        !   mdot_ref is the mass flux of the propellant gas at p_ref [kg/(m^2 s)]: mdot = mdot_ref (p/p_ref)^n at the
        !   pressure of the boundary cell (Saint-Robert's law); the products enter with the total temperature T_af (the
        !   total enthalpy h(T_af), SRM_Static_Temperature) and the composition massf.
        !   mode 1: a wall that blows the gas in (BC_SRM). mode 2: an inflow, the record applied as the mass-flux inlet
        !   404 at the static temperature of total T_af along the face normal, with the mass flux of the law and the turbulence
        !   values of the line, and never closed by the gas of the boundary cell moving out (BC_Fluxes): from here on
        !   the record is of type 404, srm_inflow, for the fluxes, the ghost cells and the metrics of an inlet.
        ! The enthalpy of the injected products is not read: it is evaluated from T_af and the composition against the
        ! thermodynamic tables, as every state of the gas (it used to come from ATLAS and was left at zero when that
        ! output dropped it, which silently injected the propellant gas cold). Check_SRM_Head stops the run on a mode other
        ! than 1 and 2, on p_ref <= 0, on mdot_ref < 0 (0 in mode 2) and on T_af outside the tables of the gas.
        case(502)
          bc(i)%aCoeff = EMPTY ; bc(i)%n = EMPTY ; bc(i)%pRef = EMPTY ; bc(i)%Taf = EMPTY ; srm_head = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) srm_head
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, srm_head, 'mdot_ref n p_ref T_af mode' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, srm_head, 'mdot_ref n p_ref T_af mode' )
          if ( ios == 0 ) then
            bc(i)%aCoeff = srm_head(1) ; bc(i)%n = srm_head(2) ; bc(i)%pRef = srm_head(3) ; bc(i)%Taf = srm_head(4)
            call Check_SRM_Head ( i, nline, srm_head )
            if ( srm_head(5) == 1d0 ) then
              if (level == 1) nSRM = nSRM + 1
              allocate( bc(i) % ci(1 : nsc) )
              bc(i)%ci = EMPTY
              read( pline,*,iostat=ios ) srm_head, (bc(i)%ci(s), s = 1, nsc)
              if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci, 'massf' )
              if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%ci, 'massf' )
            else
              if (level == 1) nSRMin = nSRMin + 1
              allocate( bc(i) % ci(1 : nsc+nrans) )
              bc(i)%ci = EMPTY
              read( pline,*,iostat=ios ) srm_head, (bc(i)%ci(s), s = nrans+1, nrans+nsc), (bc(i)%ci(s), s = 1, nrans)
              if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci(nrans+1:nrans+nsc), 'massf' )
              if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, bc(i)%ci(1:nrans), 'turb' )
              if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%ci(nrans+1:nrans+nsc), 'massf' )
              if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%ci(1:nrans), 'turb' )
              if ( ios == 0 ) then
                bc(i)%type = 404 ; bc(i)%srm_inflow = .true.
                bc(i)%T0 = bc(i)%Taf ; bc(i)%mdot = bc(i)%aCoeff ; bc(i)%rel_fac = 1d0
                bc(i)%g_srm = bc(i)%aCoeff      ! the flux at p_ref until the first flux evaluation sets the one at the cell's p
                bc(i)%alpha = huge(1.0_R8) ; bc(i)%beta = huge(1.0_R8)      ! along the face normal (parse_dir_tok)
              end if
            end if
          end if

        ! ─────────────────────────────────────────────────────────────────────
        ! GSI - Melting
        ! Second line: specific_heat, temperature, initial_temperature, heat_of_fusion, radiative_flux, emissivity, mass fraction(1:nsc)
        case(503)
          if (level == 1) nwall  = nwall  + 1
          if (level == 1) ngsi   = ngsi   + 1
          allocate( bc(i) % ci(1 : nsc) )
          obj_io_bc%viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%Tw = EMPTY ; bc(i)%qrad = EMPTY ; bc(i)%ci = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%cp_wall, bc(i)%Tw, bc(i)%Ti_wall, bc(i)%dh_wall, bc(i)%qrad, bc(i)%eps_wall, (bc(i)%ci(s), s = 1, nsc)
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%cp_wall, bc(i)%Tw, bc(i)%Ti_wall, &
                                             bc(i)%dh_wall, bc(i)%qrad, bc(i)%eps_wall, bc(i)%ci ], &
                                             'cp_wall T_wall Ti_wall dh_wall q_rad eps_wall massf' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%Tw, bc(i)%qrad ], 'T_wall q_rad' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%ci, 'massf' )

        ! ─────────────────────────────────────────────────────────────────────
        ! GSI - Pyrolysis
        ! Second line: pyrolysis model id, radiative_flux, emissivity_eps, mass fraction(1:nsc)
        case(504)
          if (level == 1) nwall  = nwall  + 1
          if (level == 1) ngsi   = ngsi   + 1
          allocate( bc(i) % ci(1 : nsc) )
          obj_io_bc%viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%qrad = EMPTY ; bc(i)%ci = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%GSI_pyro_model_id, bc(i)%qrad, bc(i)%eps_wall, (bc(i)%ci(s), s = 1, nsc)
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%qrad, bc(i)%eps_wall, bc(i)%ci ], &
                                             'q_rad eps_wall massf' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%qrad ], 'q_rad' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, bc(i)%ci, 'massf' )

        ! ─────────────────────────────────────────────────────────────────────
        ! GSI - Surface reactions
        ! Second line: surface reaction id, radiative flux
        case(505)
          if (level == 1) nwall  = nwall  + 1
          if (level == 1) ngsi   = ngsi   + 1
          if (level == 1) nreac  = nreac  + 1
          obj_io_bc%viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%qrad = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%GSI_surf_reac_id, bc(i)%qrad
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%qrad ], 'q_rad' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%qrad ], 'q_rad' )

        ! ─────────────────────────────────────────────────────────────────────
        ! GSI - Pyrolysing ablator: the surface reactions of the char (as 505) and the pyrolysis gas blown through it
        ! Second line: pyro_id, reac_id, phi, h_v0, radiative flux, emissivity (docs/user-guide/reference/boundary-conditions.md)
        !   pyro_id: the table of INPUT/<prefix>pyrolysis.dat (from 1) of the gas blown, read when phi > 0 (0 with phi = 0);
        !   reac_id: 1, the surface reactions of Bradley; phi = mdot_pg/mdot_ch >= 0; h_v0: the enthalpy of the virgin
        !   material on the datum of the gas tables [J/kg]; eps_wall: read, not applied (as 504). All six are required, and
        !   Check_Ablator stops the run on a value out of its range and on a seventh value (the property line of type 506
        !   of an ATLAS before this boundary condition: the two ids, q_rad, eps_wall and the mass fractions).
        case(506)
          if (level == 1) nwall  = nwall  + 1
          if (level == 1) ngsi   = ngsi   + 1
          if (level == 1) nreac  = nreac  + 1
          if (level == 1) n506   = n506   + 1
          obj_io_bc%viscous_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%pyro_table = IEMPTY ; bc(i)%GSI_surf_reac_id = IEMPTY
          bc(i)%phi = EMPTY ; bc(i)%h_v0 = EMPTY ; bc(i)%qrad = EMPTY ; bc(i)%eps_wall = EMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          bc(i)%prop_line = nline
          if ( ios == 0 ) read( pline,*,iostat=ios ) bc(i)%pyro_table, bc(i)%GSI_surf_reac_id, bc(i)%phi, bc(i)%h_v0, &
                                                     bc(i)%qrad, bc(i)%eps_wall
          if ( ios == 0 ) call Need_Finite ( i, bc(i)%type, nline, [ bc(i)%phi, bc(i)%h_v0, bc(i)%qrad, bc(i)%eps_wall ], &
                                             'phi h_v0 q_rad eps_wall' )
          if ( ios == 0 ) call Need_I ( i, bc(i)%type, nline, [ bc(i)%pyro_table, bc(i)%GSI_surf_reac_id ], &
                                        'pyro_id reac_id' )
          if ( ios == 0 ) call Need_R ( i, bc(i)%type, nline, [ bc(i)%phi, bc(i)%h_v0, bc(i)%qrad, bc(i)%eps_wall ], &
                                        'phi h_v0 q_rad eps_wall' )
          if ( ios == 0 ) call Check_Ablator ( i, nline, bc(i), pline )
          if ( ios == 0 .and. bc(i)%phi > 0d0 ) npyro = npyro + 1

        ! ─────────────────────────────────────────────────────────────────────
        ! Coupled multi-solver wall
        case(103)
          if (level == 1) ncoupled = ncoupled + 1
          obj_io_bc%coupling_flag( bc(i)%b , bc(i)%f ) = .true.
          bc(i)%bs = IEMPTY ; bc(i)%is = IEMPTY ; bc(i)%js = IEMPTY ; bc(i)%ks = IEMPTY ; bc(i)%fs = IEMPTY
          bc(i)%d11 = IEMPTY ; bc(i)%d12 = IEMPTY ; bc(i)%d21 = IEMPTY ; bc(i)%d22 = IEMPTY
          call Next_Line ( unitfile, pline, ios, nline )
          if ( ios == 0 ) read( pline,*,iostat=ios ) &
            bc(i)%bs, bc(i)%is, bc(i)%js, bc(i)%ks, bc(i)%fs, bc(i)%d11, bc(i)%d12, bc(i)%d21, bc(i)%d22
          if ( ios == 0 ) call Need_I ( i, bc(i)%type, nline, [ bc(i)%bs, bc(i)%is, bc(i)%js, bc(i)%ks, bc(i)%fs, &
                                        bc(i)%d11, bc(i)%d12, bc(i)%d21, bc(i)%d22 ], 'bs is js ks fs d11 d12 d21 d22' )
          allocate(bc(i)%ext_flux(nprim))
          bc(i)%ext_flux = 0.0
          allocate ( bc(i) % Pg (1, 6) )

        ! ─────────────────────────────────────────────────────────────────────
        ! ! MOSE 999: Kaffs 1D–multi-D hybrid coupling (unchanged)
        ! case(999)
        !   if (level == 1) nKaffs = nKaffs + 1
        !   read(unitfile,*,iostat=ios) bc(i)%bs, bc(i)%fs

      end select

      ! A property line that cannot be read as the values of its type stops the run
      if ( ios /= 0 ) call BC_Line_Error ( i, bc(i)%type, nline, pline )

    enddo

    if (nwall > 0) obj_io % write_wall = .true.

    close( unitfile )

    if (nzero_chim > 0) then
      block
        use MOSE_Mod_MPI, only: mpi_abort_all
        character(len=256) :: msg
        write(msg,'(I0,A,I0,A)') nzero_chim, ' chimera entries in the level-', level, &
          ' BC file have donor volume fractions summing to ~0 (no donors found by the BC '// &
          'builder). Their ghost states would be garbage; fix the BC file before running.'
        call mpi_abort_all(trim(msg))
      end block
    endif

  end subroutine Read_BCfile


  !> Pairs the two records of each connection face (101, 201): the record of the
  !> same face seen from the other block (partner), and which of the two computes
  !> the flux of the face for both cells (owner, BC_Fluxes). The owner is the
  !> record whose face is the high-index one of its cell (2, 4, 6) when the
  !> other is a low-index one, as on an interior face, where the flux between
  !> cells n and n+1 uses the shock sensor of cell n. When the two faces have the
  !> same parity (blocks that meet with their index directions permuted), the
  !> owner is the record with the smaller (block, face, k, j, i): a choice that
  !> does not depend on the order of the records in bc.txt. A record whose
  !> partner does not point back at it, or that points at itself, is an error.
  !> The search goes through a map, per block face, from the two indices of the
  !> cell along the face to its connection record: one pass over the records,
  !> in any order.
  !> The gc ghost cells of a connection face are the first gc cells of the
  !> block across it (Ghost_Connection), and their metrics come from its first
  !> gc node planes past the face (BC_Connect_Metrics). When that block has
  !> fewer cells across its face, at a multigrid level (level), the deeper ghost
  !> cells repeat its last cell, state and metrics: the slope beyond that cell is
  !> zero, and the flux of the face is first order on its side. They are not the
  !> ghost cells of that block, which other records fill at the same time, or
  !> after the MPI buffers are packed. The run goes on with a warning that names
  !> the first such record and counts them; the directions along the face, and
  !> those of blocks with no connection, need nothing.
  subroutine Pair_Connections ( domain, level )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m, only: obj_io_bc
    use MOSE_Global_m,       only: gc
    use MOSE_Mod_MPI,        only: mpi_is_root
    use IR_Precision, only: str
    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    integer, intent(in)                   :: level
    ! Local
    type :: face_records_type
      integer, allocatable :: r(:,:)
    end type face_records_type
    type(face_records_type), allocatable :: rec(:,:)
    integer :: b, f, i, p, nt(2), t(2), n, nthin
    character(len=32) :: at_level
    character(len=:), allocatable :: first_thin

    allocate ( rec(domain % nb, 6) )

    ! Map of the connection records of each block face
    do i = 1, domain % nbound
      if ( domain % bc(i) % type /= 101 .and. domain % bc(i) % type /= 201 ) cycle
      b = domain % bc(i) % b
      f = domain % bc(i) % f
      if ( .not. allocated(rec(b,f) % r) ) then
        nt = Tangential ( f, domain % blk(b) % dim(1), domain % blk(b) % dim(2), domain % blk(b) % dim(3) )
        allocate ( rec(b,f) % r(nt(1), nt(2)) )
        rec(b,f) % r = 0
      end if
      t = Tangential ( f, domain % bc(i) % i, domain % bc(i) % j, domain % bc(i) % k )
      rec(b,f) % r(t(1), t(2)) = i
    end do

    ! Partner and owner of each connection record
    nthin = 0
    do i = 1, domain % nbound
      if ( domain % bc(i) % type /= 101 .and. domain % bc(i) % type /= 201 ) cycle
      b = domain % bc(i) % bs
      f = domain % bc(i) % fs
      p = 0
      if ( b >= 1 .and. b <= domain % nb .and. f >= 1 .and. f <= 6 ) then
        if ( allocated(rec(b,f) % r) ) then
          t = Tangential ( f, domain % bc(i) % is, domain % bc(i) % js, domain % bc(i) % ks )
          if ( all(t >= 1) .and. all(t <= shape(rec(b,f) % r)) ) p = rec(b,f) % r(t(1), t(2))
        end if
      end if
      if ( p == 0 ) then
        obj_io_bc % error_message = '[ERROR] Connection record '//trim(str(.true.,i))// &
                                    ': no connection record at the cell and face it points at'
        exit
      end if
      if ( p == i ) then
        obj_io_bc % error_message = '[ERROR] Connection record '//trim(str(.true.,i))// &
                                    ' points at its own cell and face'
        exit
      end if
      if ( domain % bc(p) % type /= domain % bc(i) % type .or. domain % bc(p) % bs /= domain % bc(i) % b .or. &
           domain % bc(p) % fs /= domain % bc(i) % f .or. domain % bc(p) % is /= domain % bc(i) % i .or. &
           domain % bc(p) % js /= domain % bc(i) % j .or. domain % bc(p) % ks /= domain % bc(i) % k ) then
        obj_io_bc % error_message = '[ERROR] Connection records '//trim(str(.true.,i))//' and '//trim(str(.true.,p))// &
                                    ' do not point at each other'
        exit
      end if
      n = domain % blk(b) % dim((f + 1) / 2)
      if ( n < gc ) then
        nthin = nthin + 1
        if ( nthin == 1 ) first_thin = 'Connection record '//trim(str(.true.,i))//' (block '// &
          trim(str(.true.,domain % bc(i) % b))//', face '//trim(str(.true.,domain % bc(i) % f))//'): block '// &
          trim(str(.true.,b))//' across it has '//trim(str(.true.,n))//' cell across its face '//trim(str(.true.,f))
      end if
      domain % bc(i) % partner = p
      if ( mod(domain % bc(i) % f, 2) == 0 .and. mod(domain % bc(p) % f, 2) == 1 ) then
        domain % bc(i) % owner = .true.
      else if ( mod(domain % bc(i) % f, 2) == 1 .and. mod(domain % bc(p) % f, 2) == 0 ) then
        domain % bc(i) % owner = .false.
      else
        domain % bc(i) % owner = Key_Less ( domain % bc(i) % b, domain % bc(i) % f, domain % bc(i) % k, &
                                            domain % bc(i) % j, domain % bc(i) % i, &
                                            domain % bc(p) % b, domain % bc(p) % f, domain % bc(p) % k, &
                                            domain % bc(p) % j, domain % bc(p) % i )
      end if
    end do

    if ( nthin > 0 .and. mpi_is_root ) then
      at_level = ''
      if ( level > 1 ) at_level = ' at multigrid level '//trim(str(.true.,level))
      write(*,'(A)') ' [WARNING] '//first_thin//trim(at_level)//', fewer than the '//trim(str(.true.,gc))// &
                     ' ghost cells of a connection: first order on its side of the face ('//trim(str(.true.,nthin))// &
                     ' records'//trim(at_level)//')'
    end if

    contains

      !> Whether the record (b1, f1, k1, j1, i1) comes before (b2, f2, k2, j2, i2):
      !> block, then face, then k, j, i. Every record has its own key, so the two
      !> records of a face always tell which of them is first, whatever their
      !> order in bc.txt.
      pure logical function Key_Less ( b1, f1, k1, j1, i1, b2, f2, k2, j2, i2 )
        implicit none
        integer, intent(in) :: b1, f1, k1, j1, i1, b2, f2, k2, j2, i2
        integer :: key1(5), key2(5), n

        key1 = [ b1, f1, k1, j1, i1 ]
        key2 = [ b2, f2, k2, j2, i2 ]
        Key_Less = .false.
        do n = 1, 5
          if ( key1(n) /= key2(n) ) then
            Key_Less = key1(n) < key2(n)
            return
          end if
        end do

      end function Key_Less

      !> The two indices of a cell (or the two dimensions of a block) along the face f
      pure function Tangential ( f, i, j, k ) result ( t )
        implicit none
        integer, intent(in) :: f, i, j, k
        integer :: t(2)

        select case ( f )
          case (1:2)
            t = [ j, k ]
          case (3:4)
            t = [ i, k ]
          case default
            t = [ i, j ]
        end select

      end function Tangential

  end subroutine Pair_Connections


  !> Checks the records of type 200 against the rule of the type, which joins the two k faces of one block. Beyond a
  !> face of type 200 lies the cell next to the other k face of the same block, in the same column (i, j), turned by
  !> the angle of the wedge or of the sector: on a 3-D sector the ghost cell and the flux of the face take the cell
  !> k' = dim(3) - k + 1 of that block, and the record of face 6 computes the face once, for its cell and for that one
  !> (Ghost_Axysimmetry, BC_Rotational_Periodic_Eul and _Visc); on a 2-D wedge, one cell in k, type 200 on faces 5 and
  !> 6 is what makes the mesh a wedge (docs/user-guide/reference/boundary-conditions.md). The record names no other block. Without
  !> this check a sector cut along k into blocks, a ring of several blocks closed by type 200 between the last block
  !> and the first, type 200 on one k face of a wedge or on a face 1 to 4 run with wrong fluxes, in silence (on a 3-D
  !> mesh a face 1 to 4 stops at the first flux, on the rank of its block alone). Every record of type
  !> 200 on face f of block b, cell (i, j, k), must lie on face 5 or 6 (R1), in a block of the mesh and inside it
  !> (R0), and have a record of type 200 on face 11 - f of block b in the same column (i, j) (R2); the first record
  !> of the file that does not writes the error, and the run stops at set-up on every rank (each rank reads every
  !> record: Check_BC and Stop_Together in Wrap_Setup). An error already written stays. The map holds the records of
  !> faces 5 and 6 of the blocks with type 200 there, of every type, inside their block: nothing is read or written
  !> outside an array. The numbers of the messages are written with I0, which keeps the sign of a negative index read
  !> from a wrong file.
  subroutine Check_Rotational_Faces ( domain )
    use MOSE_Advanced_Types_m, only: MOSE_domain_type
    use MOSE_Config_Types_m,   only: obj_io_bc
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    type :: kface_records_type
      integer, allocatable :: r(:,:)
    end type kface_records_type
    type(kface_records_type), allocatable :: rec(:,:)
    logical, allocatable :: closed(:)
    integer :: n, b, f, i, j, k, p
    character(len=512) :: msg
    ! The remedy of a record without its partner: where the other k face of its column is a face between blocks (101,
    ! 201), the block goes on in k beyond it, a sector or a ring cut along k; elsewhere (another type, no record) the
    ! block holds the wedge or the sector, and its other k face takes type 200 too
    character(len=*), parameter :: rule = ': type 200 joins the k faces of one block: '
    character(len=*), parameter :: cut = 'cut sectors along i or j; join rings by 101 at each junction'

    if ( index(obj_io_bc % error_message, 'ERROR') > 0 ) return

    ! The blocks of the mesh with a record of type 200 on face 5 or 6
    allocate ( closed(domain % nb) )
    closed = .false.
    do n = 1, domain % nbound
      b = domain % bc(n) % b
      f = domain % bc(n) % f
      if ( domain % bc(n) % type == 200 .and. ( f == 5 .or. f == 6 ) .and. b >= 1 .and. b <= domain % nb ) &
        closed(b) = .true.
    end do

    ! Map of the records of faces 5 and 6 of those blocks, from the indices (i, j) of their cell
    allocate ( rec(domain % nb, 5:6) )
    do b = 1, domain % nb
      if ( .not. closed(b) ) cycle
      do f = 5, 6
        allocate ( rec(b,f) % r(domain % blk(b) % dim(1), domain % blk(b) % dim(2)) )
        rec(b,f) % r = 0
      end do
    end do
    do n = 1, domain % nbound
      b = domain % bc(n) % b
      f = domain % bc(n) % f
      if ( b < 1 .or. b > domain % nb ) cycle
      if ( .not. closed(b) .or. ( f /= 5 .and. f /= 6 ) ) cycle
      i = domain % bc(n) % i
      j = domain % bc(n) % j
      if ( i < 1 .or. i > domain % blk(b) % dim(1) .or. j < 1 .or. j > domain % blk(b) % dim(2) ) cycle
      rec(b,f) % r(i,j) = n
    end do

    ! Every record of type 200, in the order of the file: R1, R0, R2
    do n = 1, domain % nbound
      if ( domain % bc(n) % type /= 200 ) cycle
      b = domain % bc(n) % b
      f = domain % bc(n) % f
      i = domain % bc(n) % i
      j = domain % bc(n) % j
      k = domain % bc(n) % k
      msg = ''
      if ( f /= 5 .and. f /= 6 ) then
        write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,1X,I0,A)') '[ERROR] ', trim(bc_name), ', record ', n, &
          ': type 200 on face ', f, ' of block ', b, ' at i, j, k = ', i, j, k, &
          ': type 200 is for the k faces (5 and 6) of a wedge or a sector only; declare symmetry (300) on the axis'
      else if ( b < 1 .or. b > domain % nb ) then
        ! Reached in builds without bound checks only: Read_BCfile counts the records of a block face (n_bf) first
        write(msg,'(3A,I0,A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ', record ', n, ': type 200 on face ', f, &
          ' of block ', b, ', but the mesh has ', domain % nb, ' blocks'
      else if ( any ( [ i, j, k ] < 1 ) .or. any ( [ i, j, k ] > domain % blk(b) % dim ) ) then
        write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,1X,I0,A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ', record ', n, &
          ': type 200 on face ', f, ' of block ', b, ' at i, j, k = ', i, j, k, ': the cell is outside the block, of ', &
          domain % blk(b) % dim(1), ' x ', domain % blk(b) % dim(2), ' x ', domain % blk(b) % dim(3), ' cells'
      else
        p = rec(b,11-f) % r(i,j)
        if ( p == 0 ) then
          write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,A,I0,3A,I0,A)') '[ERROR] ', trim(bc_name), ', record ', n, &
            ': type 200 on face ', f, ' of block ', b, ' at i, j = ', i, j, ', but face ', 11 - f, ' there has no record', &
            rule, 'give face ', 11 - f, ' there type 200 too'
        else if ( domain % bc(p) % type == 101 .or. domain % bc(p) % type == 201 ) then
          write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,A,I0,A,I0,2A)') '[ERROR] ', trim(bc_name), ', record ', n, &
            ': type 200 on face ', f, ' of block ', b, ' at i, j = ', i, j, ', but face ', 11 - f, ' there is of type ', &
            domain % bc(p) % type, rule, cut
        else if ( domain % bc(p) % type /= 200 ) then
          write(msg,'(3A,I0,A,I0,A,I0,A,I0,1X,I0,A,I0,A,I0,2A,I0,A)') '[ERROR] ', trim(bc_name), ', record ', n, &
            ': type 200 on face ', f, ' of block ', b, ' at i, j = ', i, j, ', but face ', 11 - f, ' there is of type ', &
            domain % bc(p) % type, rule, 'give face ', 11 - f, ' there type 200 too'
        end if
      end if
      if ( len_trim(msg) > 0 ) then
        obj_io_bc % error_message = msg
        exit
      end if
    end do

  end subroutine Check_Rotational_Faces


  subroutine Print_BC_Summary ()
    implicit none

    write(*,*)
    write(*,'(A)') ' Boundary conditions'
    if (nconnect > 0) write(*,'(A,T35,I0)') '   Connection', nconnect
    if (nwall > 0) write(*,'(A,T35,I0)') '   Viscous wall', nwall
    if (ngsi > 0) write(*,'(A,T35,I0)') '   GSI (inc. wall)', ngsi
    if (n506 > 0) write(*,'(A,T35,I0)') '   Pyrolysing ablator (506)', n506
    if (nio > 0) write(*,'(A,T35,I0)') '   Inflow/outflow', nio
    if (nsym > 0) write(*,'(A,T35,I0)') '   Symmetry', nsym
    if (nper > 0) write(*,'(A,T35,I0)') '   Periodicity', nper
    if (next > 0) write(*,'(A,T35,I0)') '   Extrapolation', next
    if (nchimera > 0) write(*,'(A,T35,I0)') '   Chimera', nchimera
    if (ncut > 0) write(*,'(A,T35,I0)') '   Cut-overlap', ncut
    if (ncoupled > 0) write(*,'(A,T35,I0)') '   Coupled wall', ncoupled
    if (nSRM > 0) write(*,'(A,T35,I0)') '   SRM wall', nSRM
    if (nSRMin > 0) write(*,'(A,T35,I0)') '   SRM inflow (as 404)', nSRMin
    !if (nKaffs > 0) write(*,'(A,T35,I0)') '   Coupled 1D-MultiD', nKaffs
    if (nstate > 0) write(*,'(A,T35,I0)') '   Q2D Mapped', nstate
    if (has_tdep_bc) write(*,'(A)') '   Time-dependent BC detected'

  end subroutine Print_BC_Summary


  !─────────────────────────────────────────────────────────────────────────────
  ! Next_Line: the next line of the boundary file that is not blank (Read_Line), as a list-directed read skips
  !   blank lines; nline counts every line read, blank ones included, so it is the line number in the file.
  subroutine Next_Line ( unit, line, ios, nline )
    implicit none
    integer, intent(in)                        :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out)                       :: ios
    integer, intent(inout)                     :: nline

    do
      call Read_Line ( unit, line, ios )
      if ( ios /= 0 ) exit
      nline = nline + 1
      if ( len_trim(line) > 0 ) exit
    end do

  end subroutine Next_Line


  !─────────────────────────────────────────────────────────────────────────────
  ! BC_Line_Error: stop the run on line nline of the boundary file, of record n, that cannot be read as the values it
  !   must hold (short, or a value that is not a number): its record line (btype < 0) or a property line of type btype;
  !   an empty line is the end of the file.
  subroutine BC_Line_Error ( n, btype, nline, line )
    use MOSE_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    character(len=*), intent(in) :: line
    ! Local
    character(len=160) :: head

    if ( len_trim(line) == 0 ) then
      write(head,'(3A,I0,A,I0)') '[ERROR] ', trim(bc_name), ' ends at line ', nline, ', before the end of record ', n
      call mpi_stop_all ( trim(head) )
    end if
    if ( btype < 0 ) then
      write(head,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, &
        '): the line is not block, i, j, k, face and type'
    else
      write(head,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
        '): the line is short or holds a value that is not a number'
    end if
    call mpi_stop_all ( trim(head)//': "'//trim(line(1:min(len(line),200)))//'"' )

  end subroutine BC_Line_Error


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_R, Need_I: stop the run (Empty_Field) on the first of the values v of record n, type btype, line nline of the
  !   file, still EMPTY after the read of its property line. names: their names, blank-separated, in the order of the
  !   line; the last name stands for the values after it (a list of mass fractions, say).
  subroutine Need_R ( n, btype, nline, v, names )
    implicit none
    integer, intent(in)          :: n, btype, nline
    real(R8), intent(in)         :: v(:)
    character(len=*), intent(in) :: names
    ! Local
    integer :: k

    do k = 1, size(v)
      if ( v(k) == EMPTY ) call Empty_Field ( n, btype, nline, Name_Of ( names, k ) )
    end do

  end subroutine Need_R


  subroutine Need_I ( n, btype, nline, v, names )
    implicit none
    integer, intent(in)          :: n, btype, nline
    integer, intent(in)          :: v(:)
    character(len=*), intent(in) :: names
    ! Local
    integer :: k

    do k = 1, size(v)
      if ( v(k) == IEMPTY ) call Empty_Field ( n, btype, nline, Name_Of ( names, k ) )
    end do

  end subroutine Need_I


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_Inlet: the fields of an inlet line, in its order: the leading values lead (names), alpha, beta, rel_fac, the
  !   mass fractions and the turbulence values: each one finite (Need_Finite; alpha and beta are read and checked by
  !   Need_Direction), then given (not empty).
  subroutine Need_Inlet ( n, nline, bc, lead, names, alpha_tok, beta_tok )
    use MOSE_Advanced_Types_m, only: MOSE_bc_type
    use MOSE_Global_m,         only: nsc, nrans
    implicit none
    integer, intent(in)            :: n, nline
    type(MOSE_bc_type), intent(in) :: bc
    real(R8), intent(in)           :: lead(:)
    character(len=*), intent(in)   :: names, alpha_tok, beta_tok

    call Need_Finite ( n, bc%type, nline, lead, names )
    call Need_Finite ( n, bc%type, nline, [ bc%rel_fac ], 'rel_fac' )
    call Need_Finite ( n, bc%type, nline, bc%ci(nrans+1:nrans+nsc), 'massf' )
    call Need_Finite ( n, bc%type, nline, bc%ci(1:nrans), 'turb' )
    call Need_R ( n, bc%type, nline, lead, names )
    if ( len_trim(alpha_tok) == 0 ) call Empty_Field ( n, bc%type, nline, 'alpha' )
    if ( len_trim(beta_tok) == 0 ) call Empty_Field ( n, bc%type, nline, 'beta' )
    call Need_R ( n, bc%type, nline, [ bc%rel_fac ], 'rel_fac' )
    call Need_R ( n, bc%type, nline, bc%ci(nrans+1:nrans+nsc), 'massf' )
    call Need_R ( n, bc%type, nline, bc%ci(1:nrans), 'turb' )

  end subroutine Need_Inlet


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_Manifold: the values of a manifold record (501), record n at line nline: the group id from 1, the role 1 (outlet)
  !   or 2 (inlet), K >= 0, 0 < rel_fac <= 1, mdot_ratio > 0 and p0_ratio > 0 (dh0 takes any value). The groups
  !   themselves -- the same parameters on every record, an outlet and an inlet face in each -- are checked once every
  !   record of the level is read (Manifold_Setup, Lib_BC_Fluxes_Manifold).
  subroutine Need_Manifold ( n, nline, bc )
    use MOSE_Advanced_Types_m, only: MOSE_bc_type
    use MOSE_Mod_MPI,          only: mpi_stop_all
    implicit none
    integer,            intent(in) :: n, nline
    type(MOSE_bc_type), intent(in) :: bc
    ! Local
    character(len=400) :: msg
    character(len=120) :: head

    write(head,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type 501):'
    if ( bc%man_gid < 1 ) then
      write(msg,'(A,I0,A)') trim(head)//' the group id is ', bc%man_gid, '; the ids of the manifolds start at 1'
    else if ( bc%man_role /= 1 .and. bc%man_role /= 2 ) then
      write(msg,'(A,I0,A)') trim(head)//' the role is ', bc%man_role, &
        '; it is 1 (outlet: the gas leaves the domain through the face) or 2 (inlet: it comes back)'
    else if ( bc%man_K < 0d0 ) then
      write(msg,'(A,ES12.5,A)') trim(head)//' K = ', bc%man_K, &
        ' is negative; the loss on the dynamic head of the outlet faces is 0 or positive'
    else if ( bc%rel_fac <= 0d0 .or. bc%rel_fac > 1d0 ) then
      write(msg,'(A,ES12.5,A)') trim(head)//' rel_fac = ', bc%rel_fac, ' is outside (0, 1]'
    else if ( bc%man_mratio <= 0d0 ) then
      write(msg,'(A,ES12.5,A)') trim(head)//' mdot_ratio = ', bc%man_mratio, &
        ' is not positive; it is the mass flow of the inlet faces over that of the outlet faces'
    else if ( bc%man_p0ratio <= 0d0 ) then
      write(msg,'(A,ES12.5,A)') trim(head)//' p0_ratio = ', bc%man_p0ratio, &
        ' is not positive; it is the total pressure of the inlet faces over that of the outlet faces'
    else
      return
    end if
    call mpi_stop_all ( trim(msg) )

  end subroutine Need_Manifold


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_Inward: the mass flux g of an inlet 403, 404 or 420, or the velocity un of an inlet 408 (v, named name), of
  !   record n, type btype, line nline of the file, on face face of its block, already finite and given (Need_Inlet, or
  !   Need_Finite and Need_R). v is positive into the domain on every face: an inlet only lets gas in, so zero, or a
  !   negative value on a face 1, 3 or 5, stops the run. On a face 2, 4 or 6 a negative value is taken as its
  !   magnitude: it is the component of a gas that enters along the face normal of the solver, which points toward
  !   growing index, out of the domain on those faces. The flux routines take -BC_Sign |v| along that normal.
  subroutine Need_Inward ( n, btype, nline, face, v, name )
    use MOSE_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline, face
    real(R8), intent(in)         :: v
    character(len=*), intent(in) :: name
    ! Local
    character(len=400) :: msg
    character(len=16)  :: what, val

    if ( btype == 408 ) then
      what = 'a velocity'
    else
      what = 'a mass flux'
    end if
    if ( v == 0d0 ) then
      write(msg,'(3A,I0,A,I0,A,I0,3A,I0,5A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', &
        btype, '): ', name, ' = 0 on face ', face, ': an inlet needs ', trim(what), ' into the domain (', name, &
        ' > 0 on every face)'
      call mpi_stop_all ( trim(msg) )
    else if ( v < 0d0 .and. mod(face, 2) == 1 ) then
      write(val,'(ES12.5)') v
      write(msg,'(3A,I0,A,I0,A,I0,5A,I0,3A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', &
        btype, '): ', name, ' = ', trim(adjustl(val)), ' on face ', face, &
        ' means gas leaving the domain: an inlet only lets gas in (', name, &
        ' > 0 into the domain on every face); give an outlet type (406, or 400) to a face where the gas leaves'
      call mpi_stop_all ( trim(msg) )
    end if

  end subroutine Need_Inward


  !─────────────────────────────────────────────────────────────────────────────
  ! Check_SRM_Head: the head of the property line of the SRM grain of record n (type 502, line nline of the file),
  !   mdot_ref, n, p_ref, T_af and mode. The run stops at set-up when the mode is neither 1 (a wall that blows the gas
  !   in) nor 2 (an inflow); when p_ref is not positive, the reference pressure of the law mdot_ref (p/p_ref)^n; when
  !   mdot_ref is negative (a grain blows gas into the domain; 0 is a surface that does not burn, a wall at T_af, which
  !   an inflow cannot be: mode 2 needs mdot_ref > 0); and when T_af does not lie on the tables of the gas, at or above
  !   their lowest temperature above 0 K and at or below Tmax - 1, one kelvin below their last row, where their
  !   interpolation ends: above it f_tabT holds the values of Tmax - 1, and the gas would enter with the enthalpy of
  !   Tmax - 1 while the wall stays at T_af. T_af = 0 is what the boundary-condition builder of ATLAS writes for a grain
  !   without eq-CEA-file.
  subroutine Check_SRM_Head ( n, nline, head5 )
    use MOSE_Mod_MPI,            only: mpi_stop_all
    use FLINT_Lib_Thermodynamic, only: Tmin, Tmax
    implicit none
    integer, intent(in)  :: n, nline
    real(R8), intent(in) :: head5(5)        ! mdot_ref, n, p_ref, T_af, mode
    ! Local
    character(len=120) :: head
    character(len=24)  :: txt
    character(len=12)  :: tk

    write(head,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type 502)'
    if ( head5(5) /= 1d0 .and. head5(5) /= 2d0 ) then
      write(txt,'(ES23.16)') head5(5)
      call mpi_stop_all ( trim(head)//': mode = '//trim(adjustl(txt))//' is neither 1 (a wall that blows the gas in) '// &
                          'nor 2 (an inflow)' )
    end if
    if ( .not. ( head5(3) > 0d0 ) ) then
      write(txt,'(ES23.16)') head5(3)
      call mpi_stop_all ( trim(head)//': p_ref = '//trim(adjustl(txt))//' is not positive: the reference pressure of '// &
                          'the burn rate law mdot_ref (p/p_ref)^n' )
    end if
    if ( head5(1) < 0d0 ) then
      write(txt,'(ES23.16)') head5(1)
      call mpi_stop_all ( trim(head)//': mdot_ref = '//trim(adjustl(txt))//' is negative: a grain blows gas into the '// &
                          'domain (mdot_ref > 0; 0 for a surface that does not burn, a wall in mode 1)' )
    end if
    if ( head5(5) == 2d0 .and. head5(1) == 0d0 ) then
      call mpi_stop_all ( trim(head)//': mdot_ref = 0 in mode 2: an inflow needs a mass flux (a surface that does not '// &
                          'burn is a wall, mode 1)' )
    end if
    write(txt,'(ES23.16)') head5(4)
    if ( .not. ( head5(4) > 0d0 ) ) then
      call mpi_stop_all ( trim(head)//': T_af = '//trim(adjustl(txt))//' is not positive: no flame temperature (the '// &
                          'boundary-condition builder of ATLAS writes 0 for a grain without eq-CEA-file)' )
    else if ( head5(4) < real(max(Tmin, 1), R8) ) then
      write(tk,'(I0)') max(Tmin, 1)
      call mpi_stop_all ( trim(head)//': T_af = '//trim(adjustl(txt))//' is below the lowest temperature of the '// &
                          'tables of the gas above 0 K, '//trim(tk)//' K: extend the tables to lower temperatures' )
    else if ( head5(4) > real(Tmax - 1, R8) ) then
      write(tk,'(I0)') Tmax - 1
      call mpi_stop_all ( trim(head)//': T_af = '//trim(adjustl(txt))//' is above '//trim(tk)//' K, one kelvin below '// &
                          'the last row of the tables of the gas, where their interpolation ends: extend the tables to '// &
                          'higher temperatures' )
    end if

  end subroutine Check_SRM_Head


  !─────────────────────────────────────────────────────────────────────────────
  ! Nozzle_States: the thresholds of the choked nozzle of record n (type 420, line nline of the file), its supersonic
  !   design exit state and the pressure p_shock behind a normal shock at that exit, below which, and below p_sub, its
  !   face takes the design state (Nozzle_Design_State). The run stops when the thresholds do not satisfy
  !   0 < p_sup <= p_sub < p0, the order of the exit pressures of the nozzle; when g is above
  !   the choked mass flux G* of the reservoir by more than 1e-9 of it (no exit of the reservoir has that mass flux;
  !   the boundary-condition builder of ATLAS writes G* for an exit at the throat); and, with a message that asks to
  !   extend the tables of the gas, when the critical state or the design state is at or below their lowest temperature
  !   above 0 K, or T0 above Tmax - 1, one kelvin below their last row, where their interpolation ends. A record with
  !   the T0, p0, g and mass fractions of the previous record of type 420, prev (0: none), takes its design state and
  !   its p_shock.
  subroutine Nozzle_States ( n, nline, bc, prev )
    use MOSE_Advanced_Types_m,            only: MOSE_bc_type
    use MOSE_Global_m,                    only: nsc, nrans
    use MOSE_Mod_MPI,                     only: mpi_stop_all
    use MOSE_Lib_BC_Fluxes_Inflow_Nozzle, only: Nozzle_Design_State
    use FLINT_Lib_Thermodynamic,          only: Tmin, Tmax
    implicit none
    integer, intent(in)                              :: n, nline, prev
    type(MOSE_bc_type), dimension(:), intent(inout) :: bc
    ! Local
    character(len=120) :: head
    character(len=480) :: msg
    character(len=24)  :: txt(4)
    real(R8) :: g, Gstar
    integer  :: status

    write(head,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type 420)'
    if ( .not. ( bc(n)%psup > 0d0 .and. bc(n)%psup <= bc(n)%psub .and. bc(n)%psub < bc(n)%p0 ) ) then
      write(txt(1),'(ES23.16)') bc(n)%psup
      write(txt(2),'(ES23.16)') bc(n)%psub
      write(txt(3),'(ES23.16)') bc(n)%p0
      call mpi_stop_all ( trim(head)//': p_sup = '//trim(adjustl(txt(1)))//', p_sub = '//trim(adjustl(txt(2)))//', p0 = '// &
                          trim(adjustl(txt(3)))//': the thresholds must satisfy 0 < p_sup <= p_sub < p0' )
    end if

    g = abs(bc(n)%mdot)
    if ( prev > 0 ) then
      if ( bc(prev)%T0 == bc(n)%T0 .and. bc(prev)%p0 == bc(n)%p0 .and. abs(bc(prev)%mdot) == g .and. &
           all ( bc(prev)%ci(nrans+1:nrans+nsc) == bc(n)%ci(nrans+1:nrans+nsc) ) ) then
        bc(n)%p_design = bc(prev)%p_design
        bc(n)%rho_design = bc(prev)%rho_design
        bc(n)%p_shock = bc(prev)%p_shock
        return
      end if
    end if

    call Nozzle_Design_State ( bc(n)%T0, bc(n)%p0, g, bc(n)%ci(nrans+1:nrans+nsc), Gstar, bc(n)%p_design, &
                               bc(n)%rho_design, bc(n)%p_shock, status )
    if ( status <= 1 ) return
    write(txt(1),'(ES23.16)') bc(n)%T0
    write(txt(2),'(ES23.16)') bc(n)%p0
    write(txt(3),'(ES23.16)') g
    write(txt(4),'(ES23.16)') Gstar
    select case ( status )
    case ( 2 )
      write(msg,'(6A,I0,A)') trim(head), ': T0 = ', trim(adjustl(txt(1))), ', p0 = ', trim(adjustl(txt(2))), &
        ': the critical state of the reservoir is at or below the lowest temperature of the tables of the gas, ', &
        max(Tmin, 1), ' K: extend the tables to lower temperatures'
    case ( 3 )
      write(msg,'(5A)') trim(head), ': g = ', trim(adjustl(txt(3))), ' is above the choked mass flux G* = ', &
        trim(adjustl(txt(4)))//' of T0, p0 and the gas: no nozzle exit has that mass flux'
    case ( 4 )
      write(msg,'(7A,I0,A)') trim(head), ': T0 = ', trim(adjustl(txt(1))), ', p0 = ', trim(adjustl(txt(2))), ', g = ', &
        trim(adjustl(txt(3)))//': the supersonic design exit state is at or below the lowest temperature of the '// &
        'tables of the gas, ', max(Tmin, 1), ' K: extend the tables to lower temperatures'
    case ( 6 )
      write(msg,'(4A,I0,A)') trim(head), ': T0 = ', trim(adjustl(txt(1))), ' is above ', Tmax - 1, &
        ' K, one kelvin below the last row of the tables of the gas, where their interpolation ends: extend the tables '// &
        'to higher temperatures'
    case default
      write(msg,'(7A)') trim(head), ': T0 = ', trim(adjustl(txt(1))), ', p0 = ', trim(adjustl(txt(2))), ', g = ', &
        trim(adjustl(txt(3)))//': the states of the nozzle did not converge'
    end select
    call mpi_stop_all ( trim(msg) )

  end subroutine Nozzle_States


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_Finite: stop the run on the first of the values v of record n, type btype, line nline of the file that is not
  !   finite (NaN or infinity): the numbers of a property line, required or with a default value. names as for Need_R.
  !   The test reads the bits of each value (Not_Finite), and comes before the test of EMPTY (Need_R): every comparison
  !   with a NaN is false, so that test lets a NaN through, and with -ffast-math, an option of the RELEASE build, the
  !   compiler can take a NaN for EMPTY (observed with ifx); a build that traps the invalid operations (the DEBUG build)
  !   would stop with SIGFPE at the first operation on the value.
  subroutine Need_Finite ( n, btype, nline, v, names )
    use MOSE_Finite_m, only: Not_Finite
    use MOSE_Mod_MPI,  only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    real(R8), intent(in)         :: v(:)
    character(len=*), intent(in) :: names
    ! Local
    integer :: k
    character(len=240) :: msg

    do k = 1, size(v)
      if ( Not_Finite ( v(k) ) ) then
        write(msg,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
          '): the value of '//trim(Name_Of ( names, k ))//' is not finite (NaN or infinity)'
        call mpi_stop_all ( trim(msg) )
      end if
    end do

  end subroutine Need_Finite


  !─────────────────────────────────────────────────────────────────────────────
  ! Empty_Field: stop the run on the field what of the property line of record n, type btype, line nline of the file,
  !   left empty.
  subroutine Empty_Field ( n, btype, nline, what )
    use MOSE_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    character(len=*), intent(in) :: what
    ! Local
    character(len=240) :: msg

    write(msg,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
      '): the value of '//trim(what)//' is empty (docs/user-guide/reference/boundary-conditions.md)'
    call mpi_stop_all ( trim(msg) )

  end subroutine Empty_Field


  !─────────────────────────────────────────────────────────────────────────────
  ! Check_Ablator: stop the run on the property line nline (line) of record n, of type 506 (rec), whose values are out of
  !   their range (docs/user-guide/reference/boundary-conditions.md): a seventh value (the property line of type 506 of an ATLAS before
  !   the pyrolysing ablator: the two ids, q_rad, eps_wall and mass fractions), reac_id other than 1 (the surface
  !   reactions of Bradley), phi < 0, pyro_id < 0, or pyro_id < 1 with phi > 0 (the tables of INPUT/<prefix>pyrolysis.dat
  !   count from 1; the last one is checked once the file is read, Load_Pyrolysis_Tables). Every rank reads every record,
  !   so every rank stops on the same one.
  subroutine Check_Ablator ( n, nline, rec, line )
    use MOSE_Advanced_Types_m, only: MOSE_bc_type
    use MOSE_Global_m,         only: MOSE_phase_prefix
    use MOSE_Mod_MPI,          only: mpi_stop_all
    implicit none
    integer, intent(in)            :: n, nline
    type(MOSE_bc_type), intent(in) :: rec
    character(len=*), intent(in)   :: line
    ! Local
    real(R8) :: v(7)
    integer  :: ios
    character(len=160) :: head
    character(len=400) :: msg

    write(head,'(3A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type 506):'
    msg = ''
    read( line,*,iostat=ios ) v
    if ( .not. is_iostat_end(ios) ) then
      msg = trim(head)//' the line holds more than the six values pyro_id, reac_id, phi, h_v0, q_rad, eps_wall: a line '// &
            'of type 506 of an older ATLAS, which wrote the ids, q_rad, eps_wall and mass fractions '// &
            '(docs/user-guide/reference/boundary-conditions.md)'
    else if ( rec % GSI_surf_reac_id /= 1 ) then
      write(msg,'(2A,I0,A)') trim(head), ' reac_id is ', rec % GSI_surf_reac_id, &
        ': the surface reactions of the wall 506 are those of Bradley, reac_id = 1'
    else if ( rec % phi < 0d0 ) then
      write(msg,'(2A,ES12.5,A)') trim(head), ' phi is ', rec % phi, ': the ratio phi = mdot_pg/mdot_ch is 0 or positive'
    else if ( rec % pyro_table < 0 .or. ( rec % phi > 0d0 .and. rec % pyro_table < 1 ) ) then
      write(msg,'(2A,I0,3A)') trim(head), ' pyro_id is ', rec % pyro_table, ': with phi > 0 the wall blows the gas of a '// &
        'table of INPUT/', trim(MOSE_phase_prefix), 'pyrolysis.dat, from 1 (with phi = 0, 0 or a table)'
    end if
    if ( len_trim(msg) > 0 ) call mpi_stop_all ( trim(msg) )

  end subroutine Check_Ablator


  !─────────────────────────────────────────────────────────────────────────────
  ! Load_Pyrolysis_Tables: read INPUT/<prefix>pyrolysis.dat (FLINT_Lib_PyrolysisGas), the tables of the walls 506 that blow
  !   the pyrolysis gas (phi > 0), print them (root), and check every such record of every multigrid level: its table
  !   exists (pyro_id at most the number of tables) and has no condensed-carbon column (treatment condensed, for the
  !   deferred soot evolution: the wall 506 blows the gas of a table whose rows sum to 1). Every rank reads the file and
  !   stops on the same record (mpi_stop_all); the message names the boundary file of the level of the record.
  subroutine Load_Pyrolysis_Tables ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Global_m,           only: MOSE_phase_prefix
    use MOSE_Mod_MPI,            only: mpi_stop_all, mpi_is_root
    use FLINT_Lib_Thermodynamic, only: species_names
    use FLINT_Lib_PyrolysisGas,  only: read_pyrolysis_tables, pyrolysis_table_count, pyrolysis_table_info
    use IR_Precision,            only: str
    implicit none
    type(MOSE_domain_type), intent(in) :: domain(:)
    ! Local
    integer  :: m, r, t, ntab
    logical  :: cond
    real(R8) :: pmin, pmax, Tmin, Tmax
    character(len=64)  :: tname, treat, file_m
    character(len=400) :: msg
    character(len=:), allocatable :: pyro_file

    pyro_file = 'INPUT/'//trim(MOSE_phase_prefix)//'pyrolysis.dat'
    if ( read_pyrolysis_tables ( pyro_file, species_names ) /= 0 ) call mpi_stop_all ( '[ERROR] '//pyro_file// &
      ': the pyrolysis-gas tables of the walls 506 with phi > 0 cannot be read (the message of FLINT above)' )
    ntab = pyrolysis_table_count ()
    if ( mpi_is_root ) then
      write(*,*)
      write(*,'(3A,I0,A)') ' Pyrolysis-gas tables: ', pyro_file, ', ', ntab, ' table(s)'
      do t = 1, ntab
        call pyrolysis_table_info ( t, tname, treat, cond, pmin, pmax, Tmin, Tmax )
        write(*,'(3X,I0,5A,ES11.4,A,ES11.4,A,ES11.4,A,ES11.4,A)') t, ' ', trim(tname), ' (', trim(treat), '): p ', pmin, &
          ' to ', pmax, ' Pa, T ', Tmin, ' to ', Tmax, ' K'
      end do
    end if
    do m = 1, size(domain)
      if ( m == 1 ) then
        file_m = trim(MOSE_phase_prefix)//'bc.txt'
      else
        file_m = trim(MOSE_phase_prefix)//'bc'//trim(str(.true.,m))//'.txt'
      end if
      do r = 1, domain(m) % nbound
        if ( domain(m) % bc(r) % type /= 506 ) cycle
        if ( .not. ( domain(m) % bc(r) % phi > 0d0 ) ) cycle
        t = domain(m) % bc(r) % pyro_table
        msg = ''
        if ( t > ntab ) then
          write(msg,'(3A,I0,A,I0,A,I0,3A,I0,A)') '[ERROR] ', trim(file_m), ' line ', domain(m) % bc(r) % prop_line, &
            ' (record ', r, ', type 506): pyro_id is ', t, ', but ', pyro_file, ' holds ', ntab, ' table(s)'
        else
          call pyrolysis_table_info ( t, tname, treat, cond, pmin, pmax, Tmin, Tmax )
          if ( cond ) write(msg,'(3A,I0,A,I0,A,I0,7A)') '[ERROR] ', trim(file_m), ' line ', domain(m) % bc(r) % prop_line, &
            ' (record ', r, ', type 506): table ', t, ' (', trim(tname), ') of ', pyro_file, &
            ' has a condensed-carbon column (treatment ', trim(treat), &
            '): the wall 506 blows the gas of a table of treatment gas-only or strip'
        end if
        if ( len_trim(msg) > 0 ) call mpi_stop_all ( trim(msg) )
      end do
    end do

  end subroutine Load_Pyrolysis_Tables
  !─────────────────────────────────────────────────────────────────────────────
  ! Unapplied_Type: stop the run on record n, of type btype, whose record line is line nline of the boundary file: a type
  !   that MOSE does not apply, 409 (a forced outlet), whose face would get no flux (for another btype the message names
  !   no model). Every rank reads every record of the file, so every rank stops on the same record (mpi_stop_all).
  subroutine Unapplied_Type ( n, btype, nline )
    use MOSE_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in) :: n, btype, nline
    ! Local
    character(len=400) :: msg
    character(len=40)  :: what
    character(len=120) :: advice

    select case ( btype )
    case ( 409 )
      what   = 'a forced outlet'
      advice = 'give the face an outlet type (406, or 400)'
    case default
      what   = 'a type with no boundary flux'
      advice = 'give the face a type of the user guide (docs/user-guide/reference/boundary-conditions.md)'
    end select
    write(msg,'(3A,I0,A,I0,A,I0,A,I0,4A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
      '): MOSE does not apply type ', btype, ' (', trim(what), '): the face would get no flux; ', trim(advice)
    call mpi_stop_all ( trim(msg) )

  end subroutine Unapplied_Type


  !─────────────────────────────────────────────────────────────────────────────
  ! Name_Of: the k-th blank-separated word of names, or the last one when there are fewer.
  pure function Name_Of ( names, k ) result ( w )
    implicit none
    character(len=*), intent(in) :: names
    integer, intent(in)          :: k
    character(len=len(names))    :: w
    ! Local
    integer :: p, q, m

    w = ' '
    p = 1
    m = 0
    do
      do while ( p <= len_trim(names) )
        if ( names(p:p) /= ' ' ) exit
        p = p + 1
      end do
      if ( p > len_trim(names) ) exit
      q = index ( names(p:), ' ' )
      if ( q == 0 ) then
        q = len(names) + 1
      else
        q = p + q - 1
      end if
      m = m + 1
      w = names(p:q-1)
      if ( m == k ) exit
      p = q
    end do

  end function Name_Of


  !─────────────────────────────────────────────────────────────────────────────
  ! Read_Line: the next line of a formatted file, whole, whatever its length (read in
  !   pieces without advancing). ios < 0 at the end of the file; a last line without its
  !   end-of-line mark is still a line.
  subroutine Read_Line ( unit, line, ios )
    implicit none
    integer, intent(in)                        :: unit
    character(len=:), allocatable, intent(out) :: line
    integer, intent(out)                       :: ios
    ! Local
    character(len=256) :: piece
    integer :: nread

    line = ''
    do
      read ( unit, '(A)', advance='no', iostat=ios, size=nread ) piece
      line = line // piece(1:nread)
      if ( ios /= 0 ) exit
    end do
    if ( is_iostat_eor(ios) ) ios = 0
    if ( is_iostat_end(ios) .and. len(line) > 0 ) ios = 0

  end subroutine Read_Line


  !─────────────────────────────────────────────────────────────────────────────
  ! Read_Inlet_402: the property line of an inlet 402 (time-varying p0), read as one line and split here into its
  !   values: T0, p0_file, alpha, beta, rel_fac, mass fractions (nsc), turbulence values (nrans). As in list-directed
  !   input, values are separated by a comma or by blanks (blanks around a comma included), and a value in quotes
  !   (' or ") is taken whole, separators included; unlike list-directed input, a slash is part of a value, so that
  !   the file name is taken as written: read as a list, a name with a directory (INPUT/p0.dat) would end at the slash,
  !   a separator that also ends the record, and the values after it would not be read. Values after the last one
  !   needed are ignored, as a list-directed read does. ios /= 0, with msg, when the line is short, a value is empty (two
  !   commas with only blanks between: a null value, which would leave the field as it was) or is not a number, or
  !   the file name does not fit p0file.
  subroutine Read_Inlet_402 ( line, bc, p0file, alpha_tok, beta_tok, ios, msg )
    use MOSE_Advanced_Types_m, only: MOSE_bc_type
    use MOSE_Global_m, only: nsc, nrans
    implicit none
    character(len=*), intent(in)       :: line
    type(MOSE_bc_type), intent(inout)  :: bc
    character(len=*), intent(out)      :: p0file, alpha_tok, beta_tok
    integer, intent(out)               :: ios
    character(len=*), intent(out)      :: msg
    ! Local
    character(len=len(line)) :: tok(5 + nsc + nrans)
    integer :: ntok, need, p, n, s
    character(len=1) :: q

    ios = 0
    msg = ' '
    need = 5 + nsc + nrans

    ! Split the line into values, up to the last one needed
    ntok = 0
    p = 1
    n = len_trim(line)
    do while ( ntok < need )
      ! blanks before a value
      do while ( p <= n )
        if ( line(p:p) /= ' ' .and. line(p:p) /= achar(9) ) exit
        p = p + 1
      end do
      if ( p > n ) exit
      ntok = ntok + 1
      tok(ntok) = ' '
      if ( line(p:p) == ',' ) then
        ios = 1
        write(msg,'(A,I0,A)') 'value ', ntok, ' is empty'
        return
      else if ( line(p:p) == '"' .or. line(p:p) == "'" ) then
        q = line(p:p)
        s = index ( line(p+1:n), q )
        if ( s == 0 ) then
          ios = 1
          write(msg,'(A,I0,A)') 'the quotes of value ', ntok, ' are not closed'
          return
        end if
        tok(ntok) = line(p+1:p+s-1)
        p = p + s + 1
      else
        s = p
        do while ( p <= n )
          if ( line(p:p) == ' ' .or. line(p:p) == ',' .or. line(p:p) == achar(9) ) exit
          p = p + 1
        end do
        tok(ntok) = line(s:p-1)
      end if
      ! blanks after the value, then at most one comma
      do while ( p <= n )
        if ( line(p:p) /= ' ' .and. line(p:p) /= achar(9) ) exit
        p = p + 1
      end do
      if ( p <= n ) then
        if ( line(p:p) == ',' ) p = p + 1
      end if
    end do

    if ( ntok < need ) then
      ios = 1
      write(msg,'(A,I0,A,I0,A)') 'it holds ', ntok, ' values, the inlet needs ', need, &
        ' (T0, p0 file, alpha, beta, rel_fac, mass fractions, turbulence values)'
      return
    end if

    read ( tok(1), *, iostat=ios ) bc % T0
    if ( ios /= 0 ) then
      msg = 'T0 is not a number: '//trim(tok(1))
      return
    end if
    if ( len_trim(tok(2)) > len(p0file) ) then
      ios = 1
      write(msg,'(A,I0,A)') 'the name of the p0 file is longer than ', len(p0file), ' characters'
      return
    end if
    p0file    = tok(2)
    alpha_tok = tok(3)
    beta_tok  = tok(4)
    read ( tok(5), *, iostat=ios ) bc % rel_fac
    if ( ios /= 0 ) then
      msg = 'rel_fac is not a number: '//trim(tok(5))
      return
    end if
    do s = 1, nsc
      read ( tok(5+s), *, iostat=ios ) bc % ci(nrans+s)
      if ( ios /= 0 ) then
        msg = 'a mass fraction is not a number: '//trim(tok(5+s))
        return
      end if
    end do
    do s = 1, nrans
      read ( tok(5+nsc+s), *, iostat=ios ) bc % ci(s)
      if ( ios /= 0 ) then
        msg = 'a turbulence value is not a number: '//trim(tok(5+nsc+s))
        return
      end if
    end do

  end subroutine Read_Inlet_402


  !─────────────────────────────────────────────────────────────────────────────
  ! Need_Direction: the flow directions alpha and beta of an inlet line (record n, type btype, line nline of the file)
  !   from their tokens; a token that is neither a number nor normal, or a number that is not finite (Need_Finite), stops
  !   the run.
  subroutine Need_Direction ( n, btype, nline, alpha_tok, beta_tok, alpha, beta )
    use MOSE_Mod_MPI, only: mpi_stop_all
    implicit none
    integer, intent(in)          :: n, btype, nline
    character(len=*), intent(in) :: alpha_tok, beta_tok
    real(R8), intent(out)        :: alpha, beta
    ! Local
    integer            :: ios
    character(len=200) :: msg

    call parse_dir_tok ( alpha_tok, alpha, ios )
    if ( ios /= 0 ) then
      write(msg,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
        "): alpha is neither a number nor normal: '"//trim(adjustl(alpha_tok))//"'"
      call mpi_stop_all ( trim(msg) )
    end if
    call parse_dir_tok ( beta_tok, beta, ios )
    if ( ios /= 0 ) then
      write(msg,'(3A,I0,A,I0,A,I0,A)') '[ERROR] ', trim(bc_name), ' line ', nline, ' (record ', n, ', type ', btype, &
        "): beta is neither a number nor normal: '"//trim(adjustl(beta_tok))//"'"
      call mpi_stop_all ( trim(msg) )
    end if
    call Need_Finite ( n, btype, nline, [ alpha, beta ], 'alpha beta' )

  end subroutine Need_Direction


  !─────────────────────────────────────────────────────────────────────────────
  ! parse_dir_tok: convert a direction token (read as character) to real.
  !   If the token contains 'normal', return huge (face-normal flag).
  !   Otherwise parse it as a floating-point number; ios /= 0 when it is not one (the caller then stops the run).
  pure subroutine parse_dir_tok ( tok, val, ios )
    implicit none
    character(len=*), intent(in) :: tok
    real(R8), intent(out)        :: val
    integer, intent(out)         :: ios
    character(len=len(tok)) :: tok_
    tok_ = adjustl(tok)
    ios = 0
    if (index(trim(tok_), 'normal') > 0) then
      val = huge(1.0_R8)
    else
      read(tok_, *, iostat=ios) val
      if (ios /= 0) val = 0.0_R8
    endif
  end subroutine parse_dir_tok

end module MOSE_IO_BC
