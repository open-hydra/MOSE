module MOSE_Lib_BC_Fluxes_Wall_Heat
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Advanced_Types_m
  use MOSE_Global_m
  use MOSE_Parameters_m
  use MOSE_Lib_BC_Fluxes, only: Face_Index, Compute_Modfm, Compute_Wall_Properties, Wall_State_Heat

  implicit none
  public

contains

  subroutine BC_Wall_Heat ( Im, Jm, Km, Fm, Blk, Heat_Flux, Ovar, w_wall, k_rough, rec, w_grad )
    use MOSE_Lib_Diffusive, only: Inverse3
    use MOSE_Lib_Fluid
    use MOSE_Lib_RANS
    use FLINT_Lib_Thermodynamic
    implicit none
    integer, intent(in) :: Im, Jm, Km, Fm
    real(R8), intent(in) :: Heat_Flux
    type(MOSE_block_type), intent(inout), target :: Blk
    real(R8), optional, dimension(8), intent(inout) :: Ovar
    real(R8), optional, dimension(3), intent(in) :: w_wall
    real(R8), optional, intent(in) :: k_rough   ! sand-grain roughness of the face (absent = smooth)
    ! the record of the face: its wall stencil (diffusive-metric = stencil)
    type(MOSE_bc_type), optional, intent(in), target :: rec
    real(R8), optional, dimension(3,3), intent(in) :: w_grad   ! with w_wall: its gradient, d w_wall(i) / d x(j)
    ! Local
    integer :: modfm, modfm1, modfm2, modfm3, Dir, Face_i, Face_j, Face_k, q
    real(R8) :: Normal(3), Area, Dist, Mi(3,3), Prim(nprim), rho, Rgas, temp, Gradient(nprim,3)
    real(R8) :: mil, kl, Stress(3), Flux(nprim)
    integer  :: vgrad_i
    real(R8) :: gvec1, gvec2, gvec3, VelGrad(3,3), Prim_Wall(nprim), rho_wall, Twall, dl
    real(R8) :: kr, mit, dT, yw
    real(R8), pointer, contiguous :: M(:,:), Mc(:,:)   ! metrics of the face and of the cell, read in place
    logical  :: wst


    kr = 0d0
    if ( present(k_rough) ) kr = k_rough

    call Compute_Modfm ( fm, modfm, modfm1, modfm2, modfm3 )
    call Face_Index ( Fm, dir, Im, Jm, Km, Face_i, Face_j, Face_k )

    ! Metric stuff
    Normal = Blk % dir(Dir) % f(Face_i,Face_j,Face_k) % n
    Area = Blk % dir(Dir) % f(Face_i,Face_j,Face_k) % a
    Dist = 1d-20 ! since the flux is computed at the wall
    M => Blk % M (Im,Jm,Km) % c
    Mc => M
    ! diffusive-metric = stencil: velocity and turbulence take the metric of the wall face (Wall_Face_Stencils in
    ! MOSE_Lib_Stencil_Metrics), with no difference of their wall values along the wall but for the velocity of a wall
    ! that moves (below): the velocity of a no-slip wall is uniform along it, while the turbulence values that vary
    ! along it (omega of the k-omega models, from the wall distance of the cell; nu~ on a rough wall) leave out their
    ! derivative along the wall (docs/theory/numerics.md); the wall temperature below is estimated with the metric of
    ! the cell
    wst = .false.
    if ( present(rec) ) wst = rec % wstencil
    if ( wst ) M => rec % wM

    ! boundary cell variables
    Prim = Blk % P(:,Im,Jm,Km)
    call co_rotot_Rtot ( Prim(1:nsc), rho, Rgas )

    ! Approximation: Twall==Tcell. Therefore, mil(wall) = mil(cell). The wall
    ! temperature is estimated with the laminar conductivity alone, also on a
    ! rough wall: exact when adiabatic, and the energy flux is Heat_Flux regardless.
    ! The same wall state as the ghost cells of the wall (Ghost_Wall in MOSE_Lib_Ghost).
    if ( present(rec) ) then
      call Wall_State_Heat ( Prim, rho, Rgas, Heat_Flux, Mc, normal, Dir, temp, mil, kl, dT, Twall, rho_wall, rec % wy )
    else
      call Wall_State_Heat ( Prim, rho, Rgas, Heat_Flux, Mc, normal, Dir, temp, mil, kl, dT, Twall, rho_wall )
    end if

    ! Initialization
    Gradient = 0d0

    ! Difference in Across-face direction: symmetry; tangential direction: null (below: on a wall that moves, the
    ! differences of its velocity)
    Gradient(nu:nw,Dir) = Prim(nu:nw) * modfm3                 ! Velocity
    if ( present(w_wall) ) then
      Gradient(nu:nw,Dir) = ( Prim(nu:nw) - w_wall ) * modfm3  ! Velocity relative to wall
    else
      Gradient(nu:nw,Dir) = Prim(nu:nw) * modfm3               ! Standard no-slip (w_wall=0)
    end if
    ! A wall that moves with a velocity linear in x (a stationary face of a rotating frame): the differences of the wall
    ! velocity along the position differences of the metric, the columns of M^-1 (the stencil of the wall face, or the
    ! edges of the cell), from its gradient
    if ( present(w_grad) ) then
      Mi = Inverse3 ( M )                                       ! columns: the position differences of M
      do q = 1, 3
        if ( q /= Dir ) Gradient(nu:nw,q) = matmul ( w_grad, Mi(:,q) )
      enddo
    end if
    Gradient(np,Dir) = dT

    ! Wall variables
    Prim_wall = Prim
    Prim_wall(1:nsc) = Prim(1:nsc) * rho_wall / rho

    if (model==2)  then
      dl = blk % yn(im,jm,km)
      call RANS_Set_Wall_Values( mil, Prim(nt:nprim) * rho_wall / rho, Prim_Wall(nt:nprim), dl, kr )
      Gradient(nt:nprim,Dir) = ( Prim(nt:nprim)/rho - Prim_Wall(nt:nprim)/rho_wall ) * modfm3 
    end if
    ! A wall of a cut cell or of a group (cut-overlap mesh): the differences across the wall over the distance rec % wy of
    ! the point where the state stands, not over that of the whole cell's centre, 1 / |modfm3 M(Dir,:) . n|, which the
    ! metric gives
    if ( present(rec) ) then
      if ( rec % wy > 0.0_R8 ) &
        Gradient(:,Dir) = Gradient(:,Dir) / ( rec % wy * abs ( modfm3 * dot_product ( M(Dir,:), Normal ) ) )
    end if
    

    !> Computational -> physical transform.  Explicit loop, not
    !> `Gradient = matmul(Gradient,M)`: Gradient aliases itself there, so the
    !> compiler would build the result in a temporary on every face.
    do vgrad_i = 1, nprim
      gvec1 = Gradient(vgrad_i,1) ; gvec2 = Gradient(vgrad_i,2) ; gvec3 = Gradient(vgrad_i,3)
      Gradient(vgrad_i,1) = gvec1*M(1,1) + gvec2*M(2,1) + gvec3*M(3,1)
      Gradient(vgrad_i,2) = gvec1*M(1,2) + gvec2*M(2,2) + gvec3*M(3,2)
      Gradient(vgrad_i,3) = gvec1*M(1,3) + gvec2*M(2,3) + gvec3*M(3,3)
    end do
    !> Contiguous copy of the velocity-gradient rows: passing the strided
    !> section directly makes each consumer build its own temporary.
    VelGrad(1,1)=Gradient(nu,1); VelGrad(1,2)=Gradient(nu,2); VelGrad(1,3)=Gradient(nu,3)
    VelGrad(2,1)=Gradient(nv,1); VelGrad(2,2)=Gradient(nv,2); VelGrad(2,3)=Gradient(nv,3)
    VelGrad(3,1)=Gradient(nw,1); VelGrad(3,2)=Gradient(nw,2); VelGrad(3,3)=Gradient(nw,3)

    ! Eddy viscosity at the wall. A smooth wall zeroes the turbulence variables
    ! there, so it is zero; a rough wall leaves nit_wall > 0 (SA-rough).
    mit = 0d0
    if ( model==2 .and. kr > 0d0 ) &
      call Eddy_Viscosity ( mut=mit, rans_variables=Prim_Wall(nt:nprim), mul=mil, rho=rho_wall, &
                            vel_gradient=VelGrad, walldist=0d0, k_rough=kr )

    ! Stress vector, with the turbulence variables of the wall (no Reynolds stress, no k)
    Stress = Stress_Vector ( VelGrad, Normal, mil, mit, Prim_Wall(nt:) )

    ! Fluxes
    Flux = 0.0d0
    Flux(nu:nw) = Stress * Area
    Flux(np) = Area * Heat_Flux * modfm2   ! k grad T . n: Heat_Flux on faces 2, 4, 6, -Heat_Flux on 1, 3, 5
    ! A wall that moves: the work of the wall stress on the wall velocity, (tau . n) . w_wall, as a face between cells
    ! carries (tau . n) . u of its velocity
    if ( present(w_wall) ) Flux(np) = Flux(np) + Area * dot_product ( Stress, w_wall )

    if (model==2) then
      call RANS_Diffusive_Flux ( flux=Flux(nt:nprim), &
                                 rans_variables=Prim_Wall(nt:nprim), &
                                 vel_gradient=VelGrad, &
                                 rans_gradient=Gradient(nt:nprim,:), &
                                 mul=mil, rho=rho_wall, &
                                 area=area, normal=normal, dist=dist )
      ! The ghost cells of the wall, turbulence variables included, are those of Fill_Ghost_Cell (Ghost_Wall), from the
      ! same wall values: one set of ghost cells for the fluxes and the source terms
    endif

    ! Residual update
    Blk % r (:,Im,Jm,Km) = Blk % r (:,Im,Jm,Km) - modfm2 * Flux

    ! qw given as k grad T . n along the face normal of the solver, as the other walls (Heat_Flux is positive into the
    ! gas): the wall output writes Heat_Flux itself on every face
    ! the distance of the wall output (y+): that of the point where the state stands on a cut cell or a group
    if (present(Ovar)) then
      yw = blk%dl(im,jm,km)%c(dir)*0.5d0
      if ( present(rec) ) then
        if ( rec % wy > 0.0_R8 ) yw = rec % wy
      end if
      call Compute_Wall_Properties(stress=Stress, pw=prim(np), into=-modfm2, &
                                   qw=modfm2 * Heat_Flux,                    &
                                   y=yw,                                     &
                                   Tw=Twall, rhow=rho_wall, mu=mil, exit_array=Ovar)
    end if

  end subroutine BC_Wall_Heat

end module MOSE_Lib_BC_Fluxes_Wall_Heat