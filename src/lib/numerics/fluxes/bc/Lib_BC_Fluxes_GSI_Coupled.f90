module MOSE_Lib_BC_Fluxes_GSI_Coupled
  !< The coupled blowing wall: a multi-solver face (103) whose solid partner ablates.
  !<
  !< hydra couples a FUSS ablating wall (FUSS BC 307) to a MOSE 103 face. FUSS solves
  !< the surface energy balance and the flow of pyrolysis gas inside the solid, so the
  !< wall temperature and the mass flux of gas leaving the surface are FUSS's. hydra
  !< hands both to the face at every coupling step (bc%Tw, and in bc%mdot the flux leaving
  !< the solid in kg/(m^2 s), whatever the face orientation, < 0 when it draws gas in) and marks
  !< the face with bc%blowing. The face is then the blowing
  !< wall shared with the ablative boundary conditions (MOSE_Lib_BC_Fluxes_GSI_Core),
  !< driven as the solid rocket grain of BC 502 is: rate and wall temperature come from
  !< outside, the gas at the wall is the blown gas, whose composition is a property of
  !< the material ([MOSE-Coupled-Wall] pyrolysis-gas, or pyrolysis-gas-file: a composition
  !< for each wall temperature, Pyrolysis_Gas), and no wall temperature
  !< iteration runs here. The solid may also draw gas in (its pressure below the wall's,
  !< e.g. in a start-up pressure transient): the face then sucks that mass flux, the gas
  !< leaving the domain being the boundary cell's at T_w, so that what the solid takes
  !< is what the gas loses.
  !<
  !< hydra reads back, per face and without side effects, what the solid needs for its
  !< next step (Coupled_Wall_State): the wall pressure, which is the boundary cell's as
  !< on every ablative wall (boundary-layer assumption), and the conductive heat flux
  !< the gas puts into the wall at T_w; and the enthalpy of a gas composition
  !< (Mixture_Enthalpy), from the thermodynamic tables the blown enthalpy uses.

  use iso_fortran_env, only: I4 => int32, R8 => real64
  use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
  use MOSE_Advanced_Types_m
  use MOSE_Global_m
  use MOSE_Config_Types_m, only: obj_coupled_wall
  use FLINT_Lib_Thermodynamic, only: co_rotot_Rtot, f_tabT, h_tab, species_names
  use MOSE_Lib_BC_Fluxes_GSI_Core, only: wall_face_t, Get_Wall_Face, Wall_Gas_State, &
                                         Ablation_Wall_Fluxes, RANS_WALL_BLOWING

  implicit none
  private

  public :: BC_Coupled_Blowing, Coupled_Wall_State, Coupled_Face_Area, Mixture_Enthalpy, Pyrolysis_Gas_Is_Set
  public :: Pyrolysis_Gas, Load_Pyrolysis_Gas_File

contains

  subroutine BC_Coupled_Blowing ( Im, Jm, Km, Fm, Blk, T_w, mdot_in, y_pg, Ovar, blowing )
    !< Pass mdot_in (kg/(m^2 s)) through face Fm of cell (Im,Jm,Km) at the wall temperature T_w:
    !< > 0 blows gas of composition y_pg into the domain, < 0 sucks the boundary cell's gas out.
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(inout) :: Blk
    real(R8), intent(in) :: T_w                     !< wall temperature, from the solid
    real(R8), intent(in) :: mdot_in                 !< mass flux leaving the solid (< 0: entering it)
    real(R8), intent(in), dimension(1:nsc) :: y_pg  !< mass fractions of the blown gas
    real(R8), optional, dimension(8), intent(inout) :: Ovar
    logical,  intent(out), optional :: blowing      !< .false. if no mass crosses the face
    ! Local
    logical :: blows
    type(wall_face_t) :: face
    real(R8) :: Prim(nprim), rho, Rgas, T_cell
    real(R8) :: rho_wall, Prim_wall(nprim), mu_wall, k_wall
    real(R8) :: grad_T(3), q_conv, omega(nsc), mdot

    call Get_Wall_Face ( Im, Jm, Km, Fm, Blk, face )

    ! Boundary cell state
    Prim = Blk % P(:,Im,Jm,Km)
    call co_rotot_Rtot ( Prim(1:nsc), rho, Rgas )
    T_cell = Prim(np) / ( rho * Rgas )

    ! Signed by the face orientation first, as BC 502 and GSI_Source do: (-modfm2) is +1
    ! on a low face and -1 on a high one, so blown gas enters the domain on either side.
    mdot = mdot_in * (-face % modfm2)
    if ( mdot_in > 0d0 ) then
      ! Blowing: the wall gas is the blown gas at the solid's wall temperature (as BC 502's
      ! flame products at the flame temperature).
      call Wall_Gas_State ( face, Prim, rho, Rgas, T_cell, T_w, &
                            rho_wall, Prim_wall(1:nsc), mu_wall, k_wall, grad_T, q_conv, &
                            y_wall = y_pg )
      omega = mdot * y_pg
    else
      ! Suction: the gas the solid draws in is the boundary cell's, at T_w.
      call Wall_Gas_State ( face, Prim, rho, Rgas, T_cell, T_w, &
                            rho_wall, Prim_wall(1:nsc), mu_wall, k_wall, grad_T, q_conv )
      omega = mdot * Prim(1:nsc) / rho
    endif

    ! Nothing crosses the face (before the solid pyrolyses), or a failed state: leave the
    ! residual alone and let the caller close the face as an impermeable wall at T_w.
    blows = ( mdot_in /= 0d0 ) .and. ieee_is_finite ( mdot_in ) .and. ieee_is_finite ( T_w ) .and. ( T_w > 0d0 ) &
            .and. ieee_is_finite ( rho_wall )
    if ( present(blowing) ) blowing = blows
    if ( .not. blows ) return

    call Ablation_Wall_Fluxes ( Im, Jm, Km, face, Blk, Prim, rho, T_w, rho_wall, Prim_wall, &
                                mu_wall, grad_T, q_gas=q_conv, q_wall=q_conv, &
                                omega=omega, mdot=mdot, &
                                rans_wall_model=RANS_WALL_BLOWING, Ovar=Ovar )

  end subroutine BC_Coupled_Blowing


  subroutine Coupled_Wall_State ( Im, Jm, Km, Fm, Blk, T_w, q_in, p_w, y_wall )
    !< Without side effects: the conductive heat flux the gas puts INTO the wall at T_w
    !< (W/m^2, positive when the gas heats the wall) and the wall pressure, for face Fm
    !< of cell (Im,Jm,Km). y_wall is the wall gas composition (the blown gas while the
    !< face blows); absent, the boundary cell's, as on an impermeable wall.
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(in) :: Blk
    real(R8), intent(in)  :: T_w
    real(R8), intent(out) :: q_in, p_w
    real(R8), intent(in), dimension(1:nsc), optional :: y_wall
    ! Local
    type(wall_face_t) :: face
    real(R8) :: Prim(nprim), rho, Rgas, T_cell
    real(R8) :: rho_wall, roi_wall(nsc), mu_wall, k_wall
    real(R8) :: grad_T(3), q_conv

    call Get_Wall_Face ( Im, Jm, Km, Fm, Blk, face )
    Prim = Blk % P(:,Im,Jm,Km)
    call co_rotot_Rtot ( Prim(1:nsc), rho, Rgas )
    T_cell = Prim(np) / ( rho * Rgas )
    if ( present(y_wall) ) then
      call Wall_Gas_State ( face, Prim, rho, Rgas, T_cell, T_w, &
                            rho_wall, roi_wall, mu_wall, k_wall, grad_T, q_conv, y_wall = y_wall )
    else
      call Wall_Gas_State ( face, Prim, rho, Rgas, T_cell, T_w, &
                            rho_wall, roi_wall, mu_wall, k_wall, grad_T, q_conv )
    endif
    ! q_conv is k grad(T).n along the +index normal: into the wall on a low face, out of
    ! it on a high one.
    q_in = q_conv * (-face % modfm2)
    p_w  = Prim(np)

  end subroutine Coupled_Wall_State


  real(R8) function Coupled_Face_Area ( Im, Jm, Km, Fm, Blk ) result ( area )
    !< The area of face Fm of cell (Im,Jm,Km), the one the wall fluxes use.
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    type(MOSE_block_type), intent(in) :: Blk
    type(wall_face_t) :: face
    call Get_Wall_Face ( Im, Jm, Km, Fm, Blk, face )
    area = face % area
  end function Coupled_Face_Area


  pure function Mixture_Enthalpy ( T, y ) result ( h )
    !< Enthalpy [J/kg] of the gas of mass fractions y at temperature T, from the species
    !< tables of thermo.dat (the datum of those tables; Ablation_Wall_Fluxes values the
    !< blown enthalpy the same way).
    implicit none
    real(R8), intent(in) :: T
    real(R8), intent(in), dimension(1:nsc) :: y
    real(R8) :: h
    integer  :: s
    h = 0d0
    do s = 1, nsc
      h = h + y(s) * f_tabT ( T, s, h_tab )
    end do
  end function Mixture_Enthalpy


  logical function Pyrolysis_Gas_Is_Set ( y ) result ( ok )
    !< A usable blown-gas composition: every mass fraction >= 0 and their sum 1 to 1e-10.
    !< Unset, [MOSE-Coupled-Wall] pyrolysis-gas keeps its default -1.
    implicit none
    real(R8), intent(in), dimension(:) :: y
    ok = ( size(y) == nsc )
    if ( ok ) ok = all ( y >= 0d0 ) .and. ( abs ( sum(y) - 1d0 ) <= 1d-10 )
  end function Pyrolysis_Gas_Is_Set


  pure function Pyrolysis_Gas ( T ) result ( y )
    !< The mass fractions of the gas the coupled faces blow at the wall temperature T: those of
    !< [MOSE-Coupled-Wall] pyrolysis-gas, or with pyrolysis-gas-file the file's rows interpolated
    !< linearly in T (at a row's temperature, that row). Outside the file's temperatures, its first
    !< or last row, as the thermodynamic tables clamp T (f_tabT): hydra refuses at set-up a file
    !< that does not cover the gas table of the solid under the faces, and that solid stops when a
    !< face's T_w leaves its gas table, so a face that blows never gets there.
    implicit none
    real(R8), intent(in) :: T
    real(R8) :: y(nsc)
    ! Local
    integer  :: lo, hi, mid, n
    real(R8) :: w

    if ( .not. allocated ( obj_coupled_wall % pyrolysis_gas_T ) ) then
      y = obj_coupled_wall % pyrolysis_gas
      return
    endif
    associate ( Tr => obj_coupled_wall % pyrolysis_gas_T, Yr => obj_coupled_wall % pyrolysis_gas_y )
      n = size(Tr)
      if ( .not. ( T > Tr(1) ) ) then
        y = Yr(:,1)
      else if ( T >= Tr(n) ) then
        y = Yr(:,n)
      else
        ! Tr(lo) <= T < Tr(hi)
        lo = 1 ; hi = n
        do while ( hi - lo > 1 )
          mid = ( lo + hi ) / 2
          if ( Tr(mid) <= T ) then
            lo = mid
          else
            hi = mid
          endif
        enddo
        w = ( T - Tr(lo) ) / ( Tr(hi) - Tr(lo) )
        y = Yr(:,lo) + w * ( Yr(:,hi) - Yr(:,lo) )
      endif
    end associate
  end function Pyrolysis_Gas


  subroutine Load_Pyrolysis_Gas_File ( msg )
    !< Set-up, [MOSE-Coupled-Wall] pyrolysis-gas-file = <file>: INPUT/<phase prefix><file> into
    !< obj_coupled_wall, the composition the coupled faces blow against the wall temperature.
    !< Lines that start with # or // are comments. The first other line is "species" and the
    !< mixture's species in phase.txt order; then one row "T y_1 .. y_nsc" per temperature [K],
    !< T strictly increasing, every y >= 0 and their sum 1 to 1e-10 (Pyrolysis_Gas_Is_Set), at
    !< least two rows. msg is blank, or says what is wrong (the caller stops); pyrolysis-gas
    !< given as well is wrong too, the blown gas has one source. Not set ('none'): nothing is
    !< read, and the faces blow pyrolysis-gas. Every rank reads the file: the faces that blow
    !< may be on any of them.
    implicit none
    character(len=*), intent(out) :: msg
    ! Local
    character(len=:), allocatable :: path, names
    character(len=4096) :: line
    character(len=64)   :: where
    integer  :: u, ios, pass, n, s, lineno
    real(R8) :: T, T_last, y(nsc)
    logical  :: header

    msg = ''
    if ( trim(obj_coupled_wall % pyrolysis_gas_file) == 'none' ) return
    if ( any ( obj_coupled_wall % pyrolysis_gas /= -1d0 ) ) then
      msg = '[ERROR] input.ini, [MOSE-Coupled-Wall]: pyrolysis-gas and pyrolysis-gas-file are both set, '// &
            'and the blown gas has one source'
      return
    endif
    if ( index ( obj_coupled_wall % pyrolysis_gas_file, '/' ) > 0 ) then
      msg = '[ERROR] input.ini, [MOSE-Coupled-Wall] pyrolysis-gas-file = '// &
            trim(obj_coupled_wall % pyrolysis_gas_file)//': the value is the name of a file in INPUT/, without a folder'
      return
    endif
    path = 'INPUT/'//trim(MOSE_phase_prefix)//trim(obj_coupled_wall % pyrolysis_gas_file)
    open ( newunit=u, file=path, status='old', action='read', iostat=ios )
    if ( ios /= 0 ) then
      msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file: cannot open '//path
      return
    endif
    names = ''
    do s = 1, nsc
      names = names//' '//trim(adjustl(species_names(s)))
    enddo

    ! Pass 1 checks and counts the rows, pass 2 stores them
    do pass = 1, 2
      rewind ( u )
      header = .false. ; n = 0 ; lineno = 0 ; T_last = 0d0
      do
        read ( u, '(A)', iostat=ios ) line
        if ( ios /= 0 ) exit
        lineno = lineno + 1
        line = adjustl(line)
        if ( len_trim(line) == 0 ) cycle
        if ( line(1:1) == '#' .or. line(1:2) == '//' ) cycle
        write ( where, '(A,I0,A)' ) ', line ', lineno, ': '
        if ( .not. header ) then
          ! The species line: the mixture's species, in phase.txt order
          header = ( Token ( line, 1 ) == 'species' .and. Count_Tokens ( line ) == nsc + 1 )
          do s = 1, nsc
            if ( header ) header = ( Token ( line, s + 1 ) == trim(adjustl(species_names(s))) )
          enddo
          if ( .not. header ) then
            msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//trim(where)//' the first line that is not '// &
                  'a comment must be "species" and the species of the mixture in phase.txt order,'//names// &
                  '; it is: '//trim(line)
            close ( u )
            return
          endif
          cycle
        endif
        ios = 1
        if ( Count_Tokens ( line ) == nsc + 1 ) read ( line, *, iostat=ios ) T, y
        if ( ios /= 0 ) then
          msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//trim(where)//' a row is "T y_1 .. y_nsc", '// &
                'one temperature [K] and one mass fraction per species:'//names//'; it is: '//trim(line)
        else if ( .not. ( T > 0d0 .and. T <= huge(T) ) ) then
          msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//trim(where)//' T must be finite and > 0: '// &
                trim(line)
        else if ( n > 0 .and. .not. ( T > T_last ) ) then
          msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//trim(where)//' T must increase strictly '// &
                'from row to row: '//trim(line)
        else if ( .not. Pyrolysis_Gas_Is_Set ( y ) ) then
          msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//trim(where)//' the mass fractions of a row '// &
                'must be >= 0 and sum to 1 (to 1e-10): '//trim(line)
        endif
        if ( len_trim(msg) > 0 ) then
          close ( u )
          return
        endif
        n = n + 1 ; T_last = T
        if ( pass == 2 ) then
          obj_coupled_wall % pyrolysis_gas_T(n)   = T
          obj_coupled_wall % pyrolysis_gas_y(:,n) = y
        endif
      enddo
      if ( pass == 1 ) then
        if ( .not. header ) then
          msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//': no line "species" with the species of '// &
                'the mixture in phase.txt order,'//names
        else if ( n < 2 ) then
          msg = '[ERROR] [MOSE-Coupled-Wall] pyrolysis-gas-file '//path//': fewer than two rows "T y_1 .. y_nsc"'
        endif
        if ( len_trim(msg) > 0 ) then
          close ( u )
          return
        endif
        if ( allocated ( obj_coupled_wall % pyrolysis_gas_T ) ) &
          deallocate ( obj_coupled_wall % pyrolysis_gas_T, obj_coupled_wall % pyrolysis_gas_y )
        allocate ( obj_coupled_wall % pyrolysis_gas_T(n), obj_coupled_wall % pyrolysis_gas_y(nsc,n) )
      endif
    enddo
    close ( u )

  end subroutine Load_Pyrolysis_Gas_File


  pure integer function Count_Tokens ( line ) result ( n )
    !< The values of a list-directed line: the runs of characters other than blanks, tabs and commas.
    implicit none
    character(len=*), intent(in) :: line
    ! Local
    integer :: c
    logical :: inside

    n = 0 ; inside = .false.
    do c = 1, len_trim(line)
      if ( index ( ' ,'//achar(9), line(c:c) ) > 0 ) then
        inside = .false.
      else if ( .not. inside ) then
        n = n + 1 ; inside = .true.
      endif
    enddo
  end function Count_Tokens


  pure function Token ( line, k ) result ( tok )
    !< The k-th value of a list-directed line (Count_Tokens's runs); blank if there is none.
    implicit none
    character(len=*), intent(in) :: line
    integer, intent(in) :: k
    character(len=:), allocatable :: tok
    ! Local
    integer :: c, n, first
    logical :: inside

    tok = '' ; n = 0 ; inside = .false. ; first = 0
    do c = 1, len_trim(line) + 1
      if ( c > len_trim(line) .or. index ( ' ,'//achar(9), line(min(c, len(line)):min(c, len(line))) ) > 0 ) then
        if ( inside .and. n == k ) then
          tok = line(first:c-1)
          return
        endif
        inside = .false.
      else if ( .not. inside ) then
        n = n + 1 ; inside = .true. ; first = c
      endif
    enddo
  end function Token

end module MOSE_Lib_BC_Fluxes_GSI_Coupled
