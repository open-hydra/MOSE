module MOSE_Lib_BC_Fluxes_Inflow
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Advanced_Types_m
  use MOSE_Global_m
  use MOSE_Parameters_m
  use MOSE_Lib_BC_Fluxes, only: Face_Index, Compute_Modfm

  implicit none
  private

  public :: BC_Inlet_StagnCond, BC_Inlet_MassFlux_T0, BC_Inlet_MassFlux_T, BC_Inlet_Supersonic_Static, BC_Inlet_un_T
  public :: Stagn_Inflow, setup_inflow_geometry, Inflow_Direction, RF_Direction

contains

  !─────────────────────────────────────────────────────────────────────────────
  ! BC 401/402: Subsonic inlet — stagnation total temperature T0 and total
  ! pressure p0.  Flow direction from BC_alpha/BC_beta (or face-normal if specified).
  ! The gas enters when p0 is above the pressure that the gas of the cell reaches at rest
  ! (Stagn_Inflow); otherwise error = 1 and the caller makes the face a slip wall.
  subroutine BC_Inlet_StagnCond ( Bm, Im, Jm, Km, Fm, Blk, BC_T0, BC_p0, &
                                   BC_alpha, BC_beta, BC_ci, BC_RANS, BC_mdot, error, u_face )
    use MOSE_Config_Types_m, only: obj_rot
    use MOSE_Lib_RotatingFrame, only: RF_Convert_BC_Inflow
    use FLINT_Lib_Thermodynamic
    implicit none
    type(MOSE_block_type), intent(inout) :: Blk
    integer,  intent(in)    :: Bm, Im, Jm, Km, Fm
    real(R8), intent(in)    :: BC_T0, BC_p0, BC_alpha, BC_beta
    real(R8), intent(in)    :: BC_ci(nsc), BC_RANS(1:)
    real(R8), intent(out)   :: BC_mdot
    integer,  intent(inout) :: error
    real(R8), intent(out), optional :: u_face(3)   ! the velocity of the face state (0 when the face closes)
    ! Local
    integer  :: modfm, modfm1, modfm2, modfm3, Int_i, Int_j, Int_k
    real(R8) :: Normal(3), Area, t_Vec(3), BC_Sign, d(3)
    real(R8) :: Bound_Prim(nprim), Int_Prim(nprim)
    real(R8) :: Un, Bound_rho, Bound_Rgas, Bound_Sound, Bound_Gamma, Riem
    real(R8) :: T0_loc, p0_loc, alpha_loc, beta_loc, Face_Rgas_loc, Mach_rel_dummy
    real(R8) :: Flux(nprim)
    logical  :: enters

    error = 0

    call Setup_Inflow_Geometry ( Blk, Im, Jm, Km, Fm, modfm, modfm1, modfm2, modfm3, &
                                  Int_i, Int_j, Int_k, Normal, Area, t_Vec, BC_Sign,   &
                                  Bound_Prim, Int_Prim, Un, Bound_rho, Bound_Rgas,    &
                                  Bound_Sound, Bound_Gamma, Riem )

    T0_loc = BC_T0
    p0_loc = BC_p0
    d      = Inflow_Direction ( Normal, BC_alpha, BC_beta )

    if (obj_rot%enabled) then
      Face_Rgas_loc = f_Rtot(BC_ci)
      alpha_loc = 0d0   ! the absolute velocity is zero at BC_Mach_abs = 0: the angles given do not matter
      beta_loc  = 0d0
      call RF_Convert_BC_Inflow( Blk=Blk, Fm=Fm, Im=Im, Jm=Jm, Km=Km,     &
                                  BC_Mach_abs=0.0d0, gamma=Bound_Gamma,     &
                                  Rgas=Face_Rgas_loc, T0_or_Tstat=T0_loc,   &
                                  p0_or_pstat=p0_loc, alpha=alpha_loc,       &
                                  beta=beta_loc, Mach_rel=Mach_rel_dummy )
      d = RF_Direction ( alpha_loc, beta_loc )
    end if

    Flux = 0d0
    call Stagn_Inflow ( Bound_Prim, Bound_Sound, Bound_Gamma, Riem,          &
                               d, BC_ci, BC_RANS, T0_loc, p0_loc, &
                               BC_Sign, t_Vec, Normal, Area, Flux, BC_mdot, enters, u_face )

    ! The reservoir does not drive gas in: a pure inlet lets none out, the face is a slip wall
    if ( .not. enters ) then
      error = 1
      return
    end if

    Blk % r(:,Im,Jm,Km) = Blk % r(:,Im,Jm,Km) + modfm2 * Flux

  end subroutine BC_Inlet_StagnCond


  !─────────────────────────────────────────────────────────────────────────────
  ! BC 403: Inlet — total temperature T0 + prescribed mass flux g [kg/m2/s].
  ! Pressure is extrapolated from the interior. g is positive into the domain on every face
  ! (IO_BC.f90, Need_Inward).
  subroutine BC_Inlet_MassFlux_T0 ( Bm, Im, Jm, Km, Fm, Blk, BC_T0, BC_g, &
                                     BC_rel_fac, BC_alpha, BC_beta, BC_ci, BC_RANS, error, u_face )
    use FLINT_Lib_Thermodynamic
    implicit none
    type(MOSE_block_type), intent(inout) :: Blk
    integer,  intent(in)    :: Bm, Im, Jm, Km, Fm
    real(R8), intent(in)    :: BC_T0, BC_g, BC_rel_fac, BC_alpha, BC_beta
    real(R8), intent(in)    :: BC_ci(nsc), BC_RANS(1:)
    integer,  intent(inout) :: error
    real(R8), intent(out), optional :: u_face(3)   ! the velocity of the face state (0 when the face closes)
    ! Local
    integer  :: modfm, modfm1, modfm2, modfm3, Int_i, Int_j, Int_k, s
    real(R8) :: Normal(3), Area, t_Vec(3), BC_Sign, fmass, g
    real(R8) :: Bound_Prim(nprim), Int_Prim(nprim)
    real(R8) :: Un, Bound_rho, Bound_Rgas, Bound_Sound, Bound_Gamma, Riem
    real(R8) :: E1, E2, cp3, Rgas3, T3, rho3, p3, Un3, Ut3, Ub3
    real(R8) :: Face_Prim(nprim), Face_rho, Face_Rgas, Flux(nprim)
    real(R8) :: b_Vec(3)

    error = 0
    if (present(u_face)) u_face = 0d0

    call Setup_Inflow_Geometry ( Blk, Im, Jm, Km, Fm, modfm, modfm1, modfm2, modfm3, &
                                  Int_i, Int_j, Int_k, Normal, Area, t_Vec, BC_Sign,   &
                                  Bound_Prim, Int_Prim, Un, Bound_rho, Bound_Rgas,    &
                                  Bound_Sound, Bound_Gamma, Riem )

    if (BC_Sign * Un >= 0d0) then
      error = 1
      return
    end if

    call Inflow_Tangential ( Normal, t_Vec, Inflow_Direction ( Normal, BC_alpha, BC_beta ), b_Vec, E1, E2 )

    ! Gas properties from species composition
    cp3   = 0d0
    Rgas3 = 0d0
    do s = 1, nsc
      cp3   = cp3   + BC_ci(s) * f_tabT(BC_T0, s, cp_tab)
      Rgas3 = Rgas3 + BC_ci(s) * Ri_tab(s)
    end do

    ! The mass flux into the domain, |g|, as its component along Normal, which points toward growing index:
    ! out of the domain on the faces 2, 4, 6 (BC_Sign = +1), into it on the faces 1, 3, 5 (BC_Sign = -1)
    g = - BC_Sign * abs(BC_g)

    ! T0 is total temperature: recover static T3 iteratively
    !   T3 = T0 - u^2/(2*cp)  with u = g/rho = g*Rgas3*T3/p3
    p3  = Bound_Prim(np)   ! pressure extrapolated from interior
    T3  = (-cp3 + sqrt(cp3**2 + 2d0*cp3*BC_T0*(g*Rgas3/p3)**2)) * (p3 / (g*Rgas3))**2

    rho3 = p3 / (Rgas3 * T3)
    Un3  = g / rho3
    Ut3  = Un3 * E1
    Ub3  = Un3 * E2

    Face_Rgas      = Rgas3
    Face_rho       = rho3
    Face_Prim(1:nsc)  = Face_rho * BC_ci
    Face_Prim(nu:nw)  = Un3 * Normal + Ut3 * t_Vec + Ub3 * b_Vec
    if (present(u_face)) u_face = Face_Prim(nu:nw)   ! the velocity of the face state, for the couplers (hydra-MI2)
    Face_Prim(np)     = p3
    if (model==2) Face_Prim(nt:nprim) = BC_RANS * Face_rho  ! specific inputs (nuTilde, k, omega, Rij of ATLAS) times the inlet density

    call Compute_Flux_from_Face (Face_Prim, Face_rho, Face_Rgas, Area, Normal, Flux, fmass)
    Blk % r(:,Im,Jm,Km) = Blk % r(:,Im,Jm,Km) + modfm2 * Flux

  end subroutine BC_Inlet_MassFlux_T0


  !─────────────────────────────────────────────────────────────────────────────
  ! BC 404: Inlet — static temperature T + prescribed mass flux g [kg/m2/s].
  ! Pressure is extrapolated from the interior. g is positive into the domain on every face
  ! (IO_BC.f90, Need_Inward). An SRM grain in its inflow mode (502, mode 2) comes here with always_in
  ! (BC_Fluxes): the face is not closed when the gas of the cell is at rest or moves out.
  subroutine BC_Inlet_MassFlux_T ( Bm, Im, Jm, Km, Fm, Blk, BC_T, BC_g, &
                                    BC_rel_fac, BC_alpha, BC_beta, BC_ci, BC_RANS, error, always_in, u_face )
    use FLINT_Lib_Thermodynamic
    implicit none
    type(MOSE_block_type), intent(inout) :: Blk
    integer,  intent(in)    :: Bm, Im, Jm, Km, Fm
    real(R8), intent(in)    :: BC_T, BC_g, BC_rel_fac, BC_alpha, BC_beta
    real(R8), intent(in)    :: BC_ci(nsc), BC_RANS(1:)
    integer,  intent(inout) :: error
    logical,  intent(in), optional :: always_in   ! .true.: the gas enters whatever the gas of the cell does
    real(R8), intent(out), optional :: u_face(3)   ! the velocity of the face state (0 when the face closes)
    ! Local
    integer  :: modfm, modfm1, modfm2, modfm3, Int_i, Int_j, Int_k, s
    real(R8) :: Normal(3), Area, t_Vec(3), BC_Sign, fmass, g
    real(R8) :: Bound_Prim(nprim), Int_Prim(nprim)
    real(R8) :: Un, Bound_rho, Bound_Rgas, Bound_Sound, Bound_Gamma, Riem
    real(R8) :: E1, E2, Rgas3, rho3, p3, Un3, Ut3, Ub3
    real(R8) :: Face_Prim(nprim), Face_rho, Face_Rgas, Flux(nprim)
    real(R8) :: b_Vec(3)

    error = 0
    if (present(u_face)) u_face = 0d0

    call Setup_Inflow_Geometry ( Blk, Im, Jm, Km, Fm, modfm, modfm1, modfm2, modfm3, &
                                 Int_i, Int_j, Int_k, Normal, Area, t_Vec, BC_Sign,  &
                                 Bound_Prim, Int_Prim, Un, Bound_rho, Bound_Rgas,    &
                                 Bound_Sound, Bound_Gamma, Riem )

    ! Gas of the cell at rest or moving out: the inlet closes the face (error = 1), but for an SRM grain (always_in)
    if (BC_Sign * Un >= 0d0) then
      if ( .not. present(always_in) ) then
        error = 1
        return
      else if ( .not. always_in ) then
        error = 1
        return
      end if
    end if

    call Inflow_Tangential ( Normal, t_Vec, Inflow_Direction ( Normal, BC_alpha, BC_beta ), b_Vec, E1, E2 )

    Rgas3 = 0d0
    do s = 1, nsc
      Rgas3 = Rgas3 + BC_ci(s) * Ri_tab(s)
    end do

    p3   = Bound_Prim(np)      ! pressure extrapolated from interior
    rho3 = p3 / (Rgas3 * BC_T)
    ! The mass flux into the domain, |g|, as its component along Normal (as in BC_Inlet_MassFlux_T0)
    g = - BC_Sign * abs(BC_g)
    ! Relaxed value (partially non-reflecting acoustic channel).
    g = BC_rel_fac * g + (1d0 - BC_rel_fac) * Un * rho3
    Un3  = g / rho3
    Ut3  = Un3 * E1
    Ub3  = Un3 * E2

    Face_Rgas         = Rgas3
    Face_rho          = rho3
    Face_Prim(1:nsc)  = Face_rho * BC_ci
    Face_Prim(nu:nw)  = Un3 * Normal + Ut3 * t_Vec + Ub3 * b_Vec
    if (present(u_face)) u_face = Face_Prim(nu:nw)   ! the velocity of the face state, for the couplers (hydra-MI2)
    Face_Prim(np)     = p3
    if (model==2) Face_Prim(nt:nprim) = BC_RANS * Face_rho  ! specific inputs (nuTilde, k, omega, Rij of ATLAS) times the inlet density

    call Compute_Flux_from_Face (Face_Prim, Face_rho, Face_Rgas, Area, Normal, Flux, fmass)
    Blk % r(:,Im,Jm,Km) = Blk % r(:,Im,Jm,Km) + modfm2 * Flux

  end subroutine BC_Inlet_MassFlux_T


  !─────────────────────────────────────────────────────────────────────────────
  ! BC 408: Inlet — static temperature T + prescribed velocity un [m/s].
  ! Pressure is extrapolated from the interior. un is positive into the domain on every face
  ! (IO_BC.f90, Need_Inward).
  subroutine BC_Inlet_un_T ( Bm, Im, Jm, Km, Fm, Blk, BC_T, BC_un, &
                                    BC_rel_fac, BC_alpha, BC_beta, BC_ci, BC_RANS, error, u_face )
    use FLINT_Lib_Thermodynamic
    implicit none
    type(MOSE_block_type), intent(inout) :: Blk
    integer,  intent(in)    :: Bm, Im, Jm, Km, Fm
    real(R8), intent(in)    :: BC_T, BC_un, BC_rel_fac, BC_alpha, BC_beta
    real(R8), intent(in)    :: BC_ci(nsc), BC_RANS(1:)
    integer,  intent(inout) :: error
    real(R8), intent(out), optional :: u_face(3)   ! the velocity of the face state (0 when the face closes)
    ! Local
    integer  :: modfm, modfm1, modfm2, modfm3, Int_i, Int_j, Int_k, s
    real(R8) :: Normal(3), Area, t_Vec(3), BC_Sign, fmass
    real(R8) :: Bound_Prim(nprim), Int_Prim(nprim)
    real(R8) :: Un, Bound_rho, Bound_Rgas, Bound_Sound, Bound_Gamma, Riem
    real(R8) :: E1, E2, Rgas3, rho3, p3, Un3, Ut3, Ub3
    real(R8) :: Face_Prim(nprim), Face_rho, Face_Rgas, Flux(nprim)
    real(R8) :: b_Vec(3)

    error = 0
    if (present(u_face)) u_face = 0d0

    call Setup_Inflow_Geometry ( Blk, Im, Jm, Km, Fm, modfm, modfm1, modfm2, modfm3, &
                                 Int_i, Int_j, Int_k, Normal, Area, t_Vec, BC_Sign,  &
                                 Bound_Prim, Int_Prim, Un, Bound_rho, Bound_Rgas,    &
                                 Bound_Sound, Bound_Gamma, Riem )

    if (BC_Sign * Un >= 0d0) then
      error = 1
      return
    end if

    call Inflow_Tangential ( Normal, t_Vec, Inflow_Direction ( Normal, BC_alpha, BC_beta ), b_Vec, E1, E2 )

    Rgas3 = 0d0
    do s = 1, nsc
      Rgas3 = Rgas3 + BC_ci(s) * Ri_tab(s)
    end do

    p3   = Bound_Prim(np)      ! pressure extrapolated from interior
    rho3 = p3 / (Rgas3 * BC_T)
    ! The velocity into the domain, |un|, as its component along Normal (as in BC_Inlet_MassFlux_T0)
    Un3  = - BC_Sign * abs(BC_un)
    ! Relaxed value (partially non-reflecting acoustic channel).
    Un3  = BC_rel_fac * Un3 + (1d0 - BC_rel_fac) * Un
    Ut3  = Un3 * E1
    Ub3  = Un3 * E2

    Face_Rgas         = Rgas3
    Face_rho          = rho3
    Face_Prim(1:nsc)  = Face_rho * BC_ci
    Face_Prim(nu:nw)  = Un3 * Normal + Ut3 * t_Vec + Ub3 * b_Vec
    if (present(u_face)) u_face = Face_Prim(nu:nw)   ! the velocity of the face state, for the couplers (hydra-MI2)
    Face_Prim(np)     = p3
    if (model==2) Face_Prim(nt:nprim) = BC_RANS * Face_rho  ! specific inputs (nuTilde, k, omega, Rij of ATLAS) times the inlet density

    call Compute_Flux_from_Face (Face_Prim, Face_rho, Face_Rgas, Area, Normal, Flux, fmass)
    Blk % r(:,Im,Jm,Km) = Blk % r(:,Im,Jm,Km) + modfm2 * Flux

  end subroutine BC_Inlet_un_T


  !─────────────────────────────────────────────────────────────────────────────
  ! BC 405: Supersonic inlet — Mach, static temperature T and static pressure p. The flux of the face is that of the
  ! Riemann problem of the imposed state (Supersonic_Inflow: the static pressure and the Mach number blended with those
  ! of the cell by rel_fac, the direction from alpha and beta or along the normal of the face into the domain) with the
  ! boundary cell, through the 3-cell stencil.
  subroutine BC_Inlet_Supersonic_Static ( Bm, Im, Jm, Km, Fm, Blk, BC_Mach, BC_T, BC_p, &
                                           BC_rel_fac, BC_alpha, BC_beta, BC_ci, BC_RANS, BC_mdot, error )
    implicit none
    type(MOSE_block_type), intent(inout) :: Blk
    integer,  intent(in)    :: Bm, Im, Jm, Km, Fm
    real(R8), intent(in)    :: BC_Mach, BC_T, BC_p, BC_rel_fac, BC_alpha, BC_beta
    real(R8), intent(in)    :: BC_ci(nsc), BC_RANS(1:)
    real(R8), intent(out)   :: BC_mdot
    integer,  intent(inout) :: error
    ! Local
    integer  :: modfm, modfm1, modfm2, modfm3, Int_i, Int_j, Int_k
    real(R8) :: Normal(3), Area, t_Vec(3), BC_Sign
    real(R8) :: Bound_Prim(nprim), Int_Prim(nprim)
    real(R8) :: Un, Bound_rho, Bound_Rgas, Bound_Sound, Bound_Gamma, Riem
    real(R8) :: Flux(nprim)

    error = 0

    call Setup_Inflow_Geometry ( Blk, Im, Jm, Km, Fm, modfm, modfm1, modfm2, modfm3, &
                                  Int_i, Int_j, Int_k, Normal, Area, t_Vec, BC_Sign,   &
                                  Bound_Prim, Int_Prim, Un, Bound_rho, Bound_Rgas,    &
                                  Bound_Sound, Bound_Gamma, Riem )

    if (BC_Sign * Un >= 0d0) then
      error = 1
      return
    end if

    ! Supersonic_Inflow takes BC_p and BC_T as static values; the blending with the interior and the Riemann stencil are inside.
    Flux = 0d0
    call Supersonic_Inflow ( Bound_Prim, Int_Prim, modfm, modfm1, modfm2, BC_Mach, BC_p, &
                                 BC_T, BC_ci, BC_RANS, BC_rel_fac, BC_alpha, BC_beta,         &
                                 Normal, Area, Flux, BC_mdot )

    Blk % r(:,Im,Jm,Km) = Blk % r(:,Im,Jm,Km) + modfm2 * Flux

  end subroutine BC_Inlet_Supersonic_Static


  !! Low-level routines to be called from the high-level BC subroutines above.  These work on primitive arrays directly and are not aware of the block structure.


  !─────────────────────────────────────────────────────────────────────────────
  ! Supersonic_Inflow (low-level, works on primitive arrays directly). The imposed state: the static T (BC_T0), the
  ! static p (BC_p0) and the Mach number M, both blended with those of the cell by rel_fac, and the velocity M a d. With
  ! alpha and beta both normal, d = n = -modfm2 Normal, the unit normal of the face into the domain (Normal points
  ! toward growing index). Otherwise d = (cos alpha cos beta, sin alpha cos beta, sin beta), where an angle given as
  ! normal is that of n: alpha its azimuth, (cos, sin) = (n_x, n_y)/|(n_x, n_y)|, 0 when n is along z; beta its
  ! elevation, (cos, sin) = (|(n_x, n_y)|, n_z)/|n|.
  subroutine Supersonic_Inflow ( Prim2, Int_Prim, modfm, modfm1, modfm2, BC_Mach, BC_p0, BC_T0, BC_ci, & 
                                    BC_RANS, BC_rel_fac, BC_alpha, BC_beta, Normal, Area, Flux, Fmass )
    use MOSE_Lib_Limiters, only : rlimiter
    use MOSE_Mod_Riemann
    use FLINT_Lib_Thermodynamic
    implicit none
    integer, intent(in) :: modfm, modfm1, modfm2
    real(R8), intent(in) :: Prim2(nprim), Int_Prim(nprim), BC_Mach, BC_p0, BC_T0, BC_rel_fac
    real(R8), intent(in) :: BC_ci(nsc), BC_RANS(1:), BC_alpha, BC_beta, Normal(3), Area
    real(R8), intent(out) :: Flux(nprim), Fmass
    ! Local
    integer :: s
    real(R8) :: Sup_Prim(nprim), Sup_T, Sup_Rgas, Sup_rho, Sup_Sound, Prim1(nprim), Prim3(nprim)
    real(R8), dimension(nprim) :: Diff32, Diff21, Slope, Face_Prim, Prim_L, Prim_R
    real(R8) :: rho_L, rho_R, Rgas_L, Rgas_R, Sound_L, Sound_R, F_r, F_u, F_v, F_w, F_E
    real(R8) :: su, Sel_L, Sel_R
    real(R8) :: flow_Rgas, flow_Sound, flow_Mach, BC_Mach_local, BC_p0_local
    real(R8) :: n_in(3), h_xy, n_mod, cos_a, sin_a, cos_b, sin_b

    ! compute flow properties in the interior cell
    flow_Rgas = f_Rtot( Prim2(1:nsc) )
    flow_Sound = f_ss ( Prim2(1:nsc), Prim2(np), sum(Prim2(1:nsc)), flow_Rgas )
    flow_Mach = norm2( Prim2(nu:nw) ) / flow_Sound

    ! blended Mach number at the boundary
    BC_Mach_local = BC_rel_fac*BC_Mach + (1-BC_rel_fac)*flow_Mach
    ! blended p static at the boundary
    BC_p0_local = BC_rel_fac*BC_p0 + (1-BC_rel_fac)*Prim2(np)

    ! supersonic inflow. BC_Mach enforced at boundary, T0 and p0 are static
    Sup_Prim(np) = BC_p0_local
    Sup_T = BC_T0
    Sup_Rgas = sum ( BC_ci*Ri_Tab )
    Sup_rho = Sup_Prim(np) / ( Sup_Rgas * Sup_T )
    Sup_Prim(1:nsc) = Sup_rho * BC_ci
    Sup_Sound = f_ss ( Sup_Prim(1:nsc), Sup_Prim(np), Sup_rho, Sup_Rgas )
    n_in = - modfm2 * Normal
    if ( Is_Normal_Dir ( BC_alpha ) .and. Is_Normal_Dir ( BC_beta ) ) then
      Sup_Prim(nu:nw) = BC_Mach_local * Sup_Sound * n_in
    else
      if ( Is_Normal_Dir ( BC_alpha ) ) then
        h_xy = norm2 ( n_in(1:2) )
        cos_a = 1d0
        sin_a = 0d0
        if ( h_xy > 0d0 ) then
          cos_a = n_in(1) / h_xy
          sin_a = n_in(2) / h_xy
        end if
      else
        cos_a = cos ( BC_alpha )
        sin_a = sin ( BC_alpha )
      end if
      if ( Is_Normal_Dir ( BC_beta ) ) then
        n_mod = norm2 ( n_in )
        cos_b = 1d0
        sin_b = 0d0
        if ( n_mod > 0d0 ) then
          cos_b = norm2 ( n_in(1:2) ) / n_mod
          sin_b = n_in(3) / n_mod
        end if
      else
        cos_b = cos ( BC_beta )
        sin_b = sin ( BC_beta )
      end if
      Sup_Prim(nu) = BC_Mach_local * Sup_Sound * cos_a * cos_b
      Sup_Prim(nv) = BC_Mach_local * Sup_Sound * sin_a * cos_b
      Sup_Prim(nw) = BC_Mach_local * Sup_Sound * sin_b
    end if
    if (model==2) Sup_Prim(nt:nprim) = BC_RANS * Sup_rho  ! specific inputs (nuTilde, k, omega, Rij of ATLAS) times the inlet density

    ! building a 3 cell stencil to extrapolate the solution at the interface

    ! stencil cell 2: boundary cell

    ! stencil cell 1 is the ghost cell (odd faces) or the interior cell (even faces)
    Prim1 = modfm*Sup_Prim + modfm1*Int_Prim

    ! stencil cell 3 is the interior cell (odd faces) or the ghost cell (even faces)
    Prim3 = modfm*Int_Prim + modfm1*Sup_Prim
    
    ! The state at the interface from the interior side is reconstructed: (ro,u,p)
    Diff32 = Prim3 - Prim2
    Diff21 = Prim2 - Prim1
    ! Differences of index, as on a line of equal cells: the bounds of the limited slope are 2 and 2, and the face value stays
    ! between the cell and the ghost cell, with the limiter's own slope
    do s = 1, nprim
      Slope(s) = rlimiter ( Diff32(s), Diff21(s), 2d0, 2d0 )
    end do
    
    ! Extrapolation at the interface from the boundary cell
    Face_Prim = Prim2 + 0.5d0 * Slope * modfm2

    ! state L of riemann problem is the ghost state for even faces and boundary reconstructed state for odd faces
    Prim_L = modfm*Sup_Prim + modfm1*Face_Prim
    call co_rotot_Rtot ( Prim_L(1:nsc), rho_L, Rgas_L )
    Sound_L = f_ss ( Prim_L(1:nsc), Prim_L(np), rho_L, Rgas_L )

    ! state R of riemann problem is the boundary reconstructed state for odd faces and the ghost state for even faces
    Prim_R = modfm*Face_Prim + modfm1*Sup_Prim
    call co_rotot_Rtot ( Prim_R(1:nsc), rho_R, Rgas_R )
    Sound_R = f_ss ( Prim_R(1:nsc), Prim_R(np), rho_R, Rgas_R )

    call Riemann ( Prim_L(1:nsc), Prim_L(nu), Prim_L(nv), Prim_L(nw), Prim_L(np), Sound_L, rho_L, &
                   Prim_R(1:nsc), Prim_R(nu), Prim_R(nv), Prim_R(nw), Prim_R(np), Sound_R, rho_R, &
                   1d0, Sound_L, Sound_R, Normal(1), Normal(2), Normal(3), F_r, F_u, F_v, F_w, F_E)

    su = sign ( 1d0, F_r )
    Sel_L = ( 1d0+su ) / 2d0  ! state left selector
    Sel_R = ( su-1d0 ) / 2d0  ! state right selector

    ! Fluxes
    Fmass = F_r * Area
    Flux = 0.0d0
    Flux(1:nsc) = Fmass * ( Sel_L*Prim_L(1:nsc)/rho_L - Sel_R*Prim_R(1:nsc)/rho_R )
    Flux(nu) = F_u * Area
    Flux(nv) = F_v * Area
    Flux(nw) = F_w * Area
    Flux(np) = F_E * Area

    if (model==2) &
      Flux(nt:nprim) = Fmass * ( Sel_L*Prim_L(nt:nprim)/rho_L - Sel_R*Prim_R(nt:nprim)/rho_R )

  end subroutine Supersonic_Inflow

  !─────────────────────────────────────────────────────────────────────────────
  ! Subsonic inflow: prescribed stagnation conditions (T0, p0).
  ! Solves the characteristic equations to find the face state compatible with
  ! the interior Riemann invariant and the prescribed total conditions.
  ! The gas enters (enters = .true.) when p0 is above p_stop = p (Riem/a)**(2 gamma/(gamma-1)),
  ! the pressure that the gas of the cell reaches when the outgoing wave brings it to rest:
  ! with Riem > 0 that is YC < 0. With Riem <= 0 (the gas of the cell moving in at 2 a/(gamma-1)
  ! or faster) no pressure brings it to rest, p_stop = 0, and a reservoir with p0 > 0 and T0 > 0
  ! drives gas in. Otherwise Flux = 0 and the caller applies its own branch.
  ! When the inflow root would make the face supersonic across (w + a3 <= 0), or when no inflow
  ! root exists (Riem <= 0 with D Riem**2 > (g a0)**2), the face is choked.
  subroutine Stagn_Inflow ( Prim, Sound, Gamma, Riem, d, &
                                 BC_ci, BC_RANS, BC_T0, BC_p0, BC_Sign, &
                                 t_Vec, Normal, Area, Flux, Fmass, enters, u_face )
    use FLINT_Lib_Thermodynamic
    implicit none
    real(R8), intent(in)  :: Prim(nprim), Sound, Gamma, Riem, d(3)   ! direction of the entering gas (Inflow_Direction)
    real(R8), intent(in)  :: BC_ci(nsc), BC_RANS(1:), BC_T0, BC_p0
    real(R8), intent(in)  :: BC_Sign, t_Vec(3), Normal(3), Area
    real(R8), intent(out) :: Flux(nprim), Fmass
    logical,  intent(out) :: enters
    real(R8), intent(out), optional :: u_face(3)   ! the velocity of the face state (0 when nothing enters)
    ! Local
    integer  :: s
    real(R8) :: Face_Rgas, Sound0, Coef_D, Coef_C, YA, YB, YC, Discr, Un3, Sound3
    real(R8) :: p3, Ut3, Ub3
    real(R8) :: Face_T, Face_Sound, Face_Prim(nprim), Face_rho, Face_Enthalpy, Face_Un
    real(R8) :: E1, E2, b_Vec(3)
    logical  :: choked

    call Inflow_Tangential ( Normal, t_Vec, d, b_Vec, E1, E2 )

    ! Does the reservoir drive gas in? With Riem > 0, when YC < 0 (p0 > p_stop); then the quadratic
    ! below has the inflow root, since its discriminant is at least YB**2: p0 is used as given. With
    ! Riem <= 0, p_stop = 0: when the reservoir has a pressure and a speed of sound, p0 > 0 and
    ! a0 > 0 (with p0 <= 0 or T0 <= 0, which the reader takes, nothing enters, as with Riem > 0)
    Face_Rgas = sum ( BC_ci * Ri_tab )
    Sound0 = sqrt ( Gamma * Face_Rgas * BC_T0 )
    Coef_C = ( BC_p0 / Prim(np) )**( ( Gamma - 1d0 ) / Gamma )
    Coef_C = Coef_C * ( ( Sound / Sound0 )**2 )
    YC = Riem**2 - Coef_C * Sound0**2
    enters = ( Riem > 0d0 .and. YC < 0d0 ) .or. ( Riem <= 0d0 .and. BC_p0 > 0d0 .and. Sound0 > 0d0 )
    Flux  = 0d0
    Fmass = 0d0
    if (present(u_face)) u_face = 0d0
    if ( .not. enters ) return

    Coef_D = ( 1d0 + E1**2 + E2**2 ) * ( Gamma - 1d0 )/2d0
    YA = ( ( Gamma - 1d0 ) / 2d0 )**2 + Coef_C * Coef_D
    YB = BC_Sign * Riem * ( ( Gamma - 1d0 ) / 2d0 )
    Discr = YB**2 - YA * YC

    ! The quadratic joins the curve of the reservoir (total enthalpy, a3**2 = a0**2 - D w**2, and total
    ! pressure) to that of the cell, Riem = sqrt(C) a3 + g w, with g = (gamma-1)/2 and sqrt(C) a3 the speed
    ! of sound of the gas of the cell brought isentropically to p3. The relation of the cell holds whatever
    ! the sign of Riem: the wave of the family w - a links the cell to the face state, and the invariant is
    ! exact across a rarefaction (p3 < p) and the isentropic approximation across a shock (p3 > p), as for
    ! Riem > 0. With Riem <= 0 the two curves meet only if D Riem**2 < (g a0)**2: otherwise the gas of the
    ! cell, even expanded to vacuum, moves away at |Riem|/g, faster than the gas of the reservoir can follow
    ! (a0/sqrt(D) at most), no inflow state exists, and the face is choked.
    ! Where they meet, the smaller root of the quadratic in w = BC_Sign*Un3 is the inflow. The larger one is
    ! a spurious outflow (w = 4 a0/(gamma+1) with the cell at rest at the reservoir state), and the sign of the
    ! cell velocity cannot choose between them: at rest it would take the larger one on the faces 2, 4, 6.
    ! The max only takes the rounding next to the vacuum limit, where a3 -> 0 and the root is choked. The test of the
    ! vacuum, -Riem sqrt(D) > g a0, takes no product that the lines above take: it does not change their rounding
    if ( Riem <= 0d0 .and. - Riem * sqrt ( Coef_D ) > ( Gamma - 1d0 ) / 2d0 * Sound0 ) then
      choked = .true.
    else
      Un3 = ( YB - BC_Sign * sqrt( Discr ) ) / YA
      Sound3 = sqrt ( max ( 0d0, Sound0**2 - Coef_D * Un3**2 ) )
      ! Choked face. With w + a3 <= 0 the outgoing characteristic no longer reaches the face: every one
      ! enters, the face state depends on the reservoir alone, and the one that joins the subsonic state
      ! on w + a3 = 0 has normal Mach 1: from the total enthalpy, a3**2 = a0**2 - D a3**2
      choked = ( BC_Sign * Un3 + Sound3 <= 0d0 )
    end if
    if ( choked ) then
      Sound3 = Sound0 / sqrt ( 1d0 + Coef_D )
      Un3    = - BC_Sign * Sound3
    end if
    p3 = BC_p0 * ( Sound3 / Sound0 )**( 2d0 * Gamma / ( Gamma - 1d0 ) )
    Ut3 = Un3 * E1
    Ub3 = Un3 * E2
    Face_Sound = Sound3
    Face_Prim(np) = p3
    Face_rho = Gamma * Face_Prim(np) / Face_Sound**2
    Face_Prim(1:nsc) = BC_ci * Face_rho
    Face_Prim(nu:nw) = Un3 * Normal + Ut3 * t_Vec + Ub3 * b_Vec
    if (present(u_face)) u_face = Face_Prim(nu:nw)   ! the velocity of the face state, for the couplers (hydra-MI2)
    Face_Un = Un3
    if (model==2) Face_Prim(nt:nprim) = BC_RANS * Face_rho  ! specific inputs (nuTilde, k, omega, Rij of ATLAS) times the inlet density

    Face_Enthalpy = 0d0
    Face_T = Face_Prim(np) / ( Face_Rgas * Face_rho )
    Flux = 0.0d0
    do s = 1, nsc
      Face_Enthalpy = Face_Enthalpy + Face_Prim(s) / Face_rho * f_tabT( Face_T,s,h_tab )
      Flux(s) = Face_Prim(s) * Face_Un * Area
    end do
    Fmass = Face_rho * Face_Un * Area
    Flux(nu:nw) = Fmass * Face_Prim(nu:nw) + Face_Prim(np) * Area * Normal
    Flux(np) = Fmass * ( 0.5d0 * sum( Face_Prim(nu:nw)**2 ) + Face_Enthalpy )
    if (model==2) Flux(nt:nprim) = Face_Prim(nt:nprim) / Face_rho * Fmass 

  end subroutine Stagn_Inflow


  !! Common geometric/metric computations for every inflow BC. Called at the start of each per-type routine.


  pure function Inflow_Direction ( Normal, BC_alpha, BC_beta ) result ( d )
    ! Direction d of the gas entering an inlet face (not normalised): d = (1, tan alpha, tan beta), as the input
    ! reference defines the angles (v = u tan alpha, w = u tan beta). An angle given as normal is that of the face normal
    ! n, as for the supersonic inlet: both, d = n; alpha alone, the azimuth of n, (c, s) = (n_x, n_y)/|(n_x, n_y)| (1, 0
    ! when n is along z, which has no azimuth), and d = (c, s, c tan beta); beta alone, the elevation of n,
    ! (C, S) = (|(n_x, n_y)|, n_z)/|n|, and d = (C cos alpha, C sin alpha, S). Built from the components, not from
    ! angles: on a face without an x component (n_x = 0) the ratio of n_y to n_z is kept. The sign of d does not matter
    ! (Inflow_Tangential takes ratios).
    real(R8), intent(in) :: Normal(3), BC_alpha, BC_beta
    real(R8) :: d(3), h, c, s

    h = norm2 ( Normal(1:2) )
    if ( Is_Normal_Dir ( BC_alpha ) .and. Is_Normal_Dir ( BC_beta ) ) then
      d = Normal
    else if ( Is_Normal_Dir ( BC_alpha ) ) then
      c = 1d0
      s = 0d0
      if ( h > 0d0 ) then
        c = Normal(1) / h
        s = Normal(2) / h
      end if
      d = [ c, s, c * tan ( BC_beta ) ]
    else if ( Is_Normal_Dir ( BC_beta ) ) then
      c = h / norm2 ( Normal )
      s = Normal(3) / norm2 ( Normal )
      d = [ c * cos ( BC_alpha ), c * sin ( BC_alpha ), s ]
    else
      d = [ 1d0, tan ( BC_alpha ), tan ( BC_beta ) ]
    end if

  end function Inflow_Direction


  pure function RF_Direction ( alpha, beta ) result ( d )
    ! Direction of the relative velocity that RF_Convert_BC_Inflow returns as its angles: alpha the azimuth, beta the
    ! elevation (atan2 of w_z and |(w_x, w_y)|), not the angle of w = u tan beta
    real(R8), intent(in) :: alpha, beta
    real(R8) :: d(3)

    d = [ cos ( alpha ) * cos ( beta ), sin ( alpha ) * cos ( beta ), sin ( beta ) ]

  end function RF_Direction


  pure subroutine Inflow_Tangential ( Normal, t_Vec, d, b_Vec, E1, E2 )
    ! Tangential components of the face velocity per unit normal component: Normal + E1 t_Vec + E2 b_Vec is parallel to
    ! d, with b_Vec = Normal x t_Vec / |Normal x t_Vec|. Two rows of (Normal + E1 t_Vec + E2 b_Vec) x d = 0, those of
    ! the largest component d_k of d: d_k V_i - d_i V_k = 0, i /= k (k = 1 and d = (1, tan alpha, tan beta) give the
    ! two equations v = u tan alpha and w = u tan beta). A d parallel to the face gives the normal (E1 = E2 = 0).
    real(R8), intent(in)  :: Normal(3), t_Vec(3), d(3)
    real(R8), intent(out) :: b_Vec(3), E1, E2
    integer  :: k, i1, i2
    real(R8) :: XA, XB, XC, XD, XE, XF, check

    b_Vec(1) = Normal(2)*t_Vec(3) - Normal(3)*t_Vec(2)
    b_Vec(2) = Normal(3)*t_Vec(1) - Normal(1)*t_Vec(3)
    b_Vec(3) = Normal(1)*t_Vec(2) - Normal(2)*t_Vec(1)
    b_Vec = b_Vec / norm2 ( b_Vec )

    k  = maxloc ( abs ( d ), 1 )
    i1 = mod ( k, 3 ) + 1
    i2 = mod ( k + 1, 3 ) + 1
    XA = Normal(i1) * d(k) - Normal(k) * d(i1)
    XB =  t_Vec(i1) * d(k) -  t_Vec(k) * d(i1)
    XC =  b_Vec(i1) * d(k) -  b_Vec(k) * d(i1)
    XD = Normal(i2) * d(k) - Normal(k) * d(i2)
    XE =  t_Vec(i2) * d(k) -  t_Vec(k) * d(i2)
    XF =  b_Vec(i2) * d(k) -  b_Vec(k) * d(i2)
    ! A direction parallel to the face (within 1e-8 rad) cannot feed it: the gas enters along the normal
    if ( abs ( dot_product ( d, Normal ) ) <= 1d-8 * norm2 ( d ) * norm2 ( Normal ) ) then
      E1 = 0d0
      E2 = 0d0
      return
    end if
    check = XC * XE - XF * XB
    E1 = ( XF * XA - XC * XD ) / check
    E2 = ( XD * XB - XE * XA ) / check

  end subroutine Inflow_Tangential


  !─────────────────────────────────────────────────────────────────────────────
  ! Is_Normal_Dir: the flow angle x of an inlet record is the token normal, which parse_dir_tok (IO_BC.f90) reads as
  ! huge(1.0_R8).
  pure logical function Is_Normal_Dir ( x )
    implicit none
    real(R8), intent(in) :: x

    Is_Normal_Dir = x >= 0.5_R8 * huge(1.0_R8)

  end function Is_Normal_Dir


  !─────────────────────────────────────────────────────────────────────────────
  ! Setup_Inflow_Geometry: compute all geometric/metric quantities common to
  ! every inflow BC.  Called at the start of each per-type routine.
  pure subroutine Setup_Inflow_Geometry ( Blk, Im, Jm, Km, Fm,               &
                                     modfm, modfm1, modfm2, modfm3,      &
                                     Int_i, Int_j, Int_k,                &
                                     Normal, Area, t_Vec, BC_Sign,       &
                                     Bound_Prim, Int_Prim,               &
                                     Un, Bound_rho, Bound_Rgas,          &
                                     Bound_Sound, Bound_Gamma, Riem )
    use FLINT_Lib_Thermodynamic
    implicit none
    type(MOSE_block_type), intent(in)  :: Blk
    integer,  intent(in)               :: Im, Jm, Km, Fm
    integer,  intent(out)              :: modfm, modfm1, modfm2, modfm3
    integer,  intent(out)              :: Int_i, Int_j, Int_k
    real(R8), intent(out)              :: Normal(3), Area, t_Vec(3), BC_Sign
    real(R8), intent(out)              :: Bound_Prim(nprim), Int_Prim(nprim)
    real(R8), intent(out)              :: Un, Bound_rho, Bound_Rgas
    real(R8), intent(out)              :: Bound_Sound, Bound_Gamma, Riem
    ! Local
    integer  :: Dir, Face_i, Face_j, Face_k
    real(R8) :: t_Mod

    call Compute_Modfm ( Fm, modfm, modfm1, modfm2, modfm3 )

    Int_i = Im + guide(Fm,1)
    Int_j = Jm + guide(Fm,2)
    Int_k = Km + guide(Fm,3)

    call Face_Index ( Fm, Dir, Im, Jm, Km, Face_i, Face_j, Face_k )

    Bound_Prim = Blk % P(:,Im,Jm,Km)
    Int_Prim   = Blk % P(:,Int_i,Int_j,Int_k)

    Normal = Blk % dir(Dir) % f(Face_i,Face_j,Face_k) % n
    Area   = Blk % dir(Dir) % f(Face_i,Face_j,Face_k) % a

    select case ( Fm )
      case (1,2)
        t_Vec = Blk % node(Face_i,Face_j,Face_k) % c - &
                Blk % node(Face_i,Face_j-1,Face_k-1) % c
      case (3,4)
        t_Vec = Blk % node(Face_i,Face_j,Face_k) % c - &
                Blk % node(Face_i-1,Face_j,Face_k-1) % c
      case (5,6)
        t_Vec = Blk % node(Face_i,Face_j,Face_k) % c - &
                Blk % node(Face_i-1,Face_j-1,Face_k) % c
    end select
    t_Mod = norm2(t_Vec)
    t_Vec = t_Vec / t_Mod

    BC_Sign = real(modfm2)   ! -1 for faces 1,3,5 ; +1 for faces 2,4,6

    Un          = dot_product(Bound_Prim(nu:nw), Normal)
    call co_rotot_Rtot(Bound_Prim(1:nsc), Bound_rho, Bound_Rgas)
    Bound_Sound = f_ss   (Bound_Prim(1:nsc), Bound_Prim(np), Bound_rho, Bound_Rgas)
    Bound_Gamma = f_gamma(Bound_Prim(1:nsc), Bound_Prim(np), Bound_rho, Bound_Rgas)
    Riem        = Bound_Sound + BC_Sign * 0.5d0 * (Bound_Gamma - 1d0) * Un

  end subroutine Setup_Inflow_Geometry


  !─────────────────────────────────────────────────────────────────────────────
  ! Compute_Flux_from_Face: assemble the convective flux vector from a known
  ! face state.  Used by all inflow/outflow routines.
  pure subroutine Compute_Flux_from_Face ( Face_Prim, Face_rho, Face_Rgas, Area, Normal, Flux, Fmass )
    use FLINT_Lib_Thermodynamic
    implicit none
    real(R8), intent(in)  :: Face_Prim(nprim), Face_rho, Face_Rgas, Area, Normal(3)
    real(R8), intent(out) :: Flux(nprim), Fmass
    ! Local
    integer  :: s
    real(R8) :: Face_Un, Face_T, Face_Enthalpy

    Face_Un       = dot_product(Face_Prim(nu:nw), Normal)
    Face_T        = Face_Prim(np) / (Face_Rgas * Face_rho)
    Fmass         = Face_rho * Face_Un * Area
    Face_Enthalpy = 0d0
    Flux          = 0d0
    do s = 1, nsc
      Face_Enthalpy = Face_Enthalpy + Face_Prim(s)/Face_rho * f_tabT(Face_T,s,h_tab)
      Flux(s)       = Face_Prim(s) * Face_Un * Area
    end do
    Flux(nu:nw) = Fmass * Face_Prim(nu:nw) + Face_Prim(np) * Area * Normal
    Flux(np)    = Fmass * (0.5d0 * sum(Face_Prim(nu:nw)**2) + Face_Enthalpy)
    if (nprim > np) Flux(np+1:nprim) = Face_Prim(np+1:nprim) / Face_rho * Fmass

  end subroutine Compute_Flux_from_Face


end module MOSE_Lib_BC_Fluxes_Inflow