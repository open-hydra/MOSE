!> @brief Module for Spalart-Allmaras constants and subroutines, see https://turbmodels.larc.nasa.gov/spalart.html. Note: no ft2 term.
!>
!> Rough walls follow the Boeing extension (Aupoix & Spalart, IJHFF 24, 2003; "SA-rough"
!> on the NASA TMR page). It switches on per cell wherever the nearest wall face has a
!> sand-grain height ks > 0, and a smooth wall (ks = 0) takes the original code path:
!>   * the wall distance becomes d + 0.03*ks,
!>   * chi = nitilde/nu + 0.5*ks/(d + 0.03*ks), in fv1 and so in the eddy viscosity,
!>   * fv2 = 1 - nitilde/(nu + nitilde*fv1), which chi alone no longer reproduces,
!>   * the wall condition nitilde = 0 becomes d(nitilde)/dn = nitilde/(0.03*ks).
module MOSE_Lib_Spalart
  use iso_fortran_env, only: I4 => int32, R8 => real64

  implicit none

  real(R8), parameter, private :: &
    cb1 = 0.1355d0, &
    cb2 = 0.622d0, &
    cw2 = 0.3d0, &
    cw3 = 2.0d0, &
    cv1 = 7.1d0, &
    cK = 0.41d0, &
    ct1 = 1.d0, &
    ct2 = 2.d0, &
    ct3 = 1.2d0, &
    ct4 = 0.5d0, &
    sigma = 2d0/3d0, &
    c2 = 0.7d0, &
    c3 = 0.9d0, &
    cr1 = 1.d0, &
    cr2 = 12.d0, &
    cr3 = 1.d0, &
    Crot = 2.d0, &
    cw1 = cb1/cK**2 + (1d0+cb2)/sigma, &
    C_cr1 = 0.3d0, &
    C_rough1 = 0.5d0, &   ! SA-rough: chi shift coefficient
    C_rough_d0 = 0.03d0, & ! SA-rough: wall displacement d0 = C_rough_d0 * ks
    tolerance = 1.d-2

contains

  subroutine Spalart_Source_Terms ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Config_Types_m, only: obj_rans, obj_time_scheme
    use MOSE_Lib_Fluid, only : Vorticity_Vector, Vorticity_Tensor
    use MOSE_Lib_SpalartShur, only : Compute_Velocity_Gradient, Compute_RC_Terms
    use MOSE_Mod_MPI, only: is_local_block
    use MOSE_Base_Types_m, only: MOSE_tensor_3D_type
    use MOSE_Lib_Stencil_Metrics, only: Source_Metrics

    implicit none
    type(MOSE_domain_type), intent(inout), target :: domain
    ! Local
    integer :: b
    logical :: SpalartShur, SAR, SAcomp, point_implicit
    logical :: ls   ! a block with least-squares cells of a cut-overlap mesh
    type(MOSE_tensor_3D_type), pointer :: Mi(:,:,:), Mc(:,:,:), Mt(:,:,:)   ! cell metrics of the sources (Source_Metrics)

    SpalartShur = obj_rans%SpalartShur
    SAR         = obj_rans%SAR
    SAcomp      = obj_rans%SAcomp
    ! The point-implicit factor serves steady runs only: in time-accurate runs the source is explicit and its
    ! stiffness enters the time step (Compute_dt)
    point_implicit = obj_rans%point_implicit .and. .not. obj_time_scheme%time_accurate

    if ( SpalartShur ) then
      call Compute_Velocity_Gradient ( domain )
      call Compute_RC_Terms ( domain )
    end if
    
    do b = 1, domain % nb
      if (.not. is_local_block(b)) cycle

      call Source_Metrics ( domain % blk(b), Mi, Mc, Mt=Mt )
      ! A cut-overlap mesh: the least-squares cells of the block take their source again from their least-squares
      ! gradients (SA_Source_Cut), from the row of the residual that SA_Cut_Save keeps before SA_Source_Blk
      ls = .false.
      if ( allocated ( domain % cut % blk ) ) ls = allocated ( domain % cut % blk(b) % band_at ) .or. &
                                                   allocated ( domain % cut % blk(b) % own_at )
      if ( ls ) call SA_Cut_Save ( domain % blk(b) % r, domain % blk(b) % dim, domain % cut % blk(b) )
      call SA_Source_Blk ( domain % blk(b) % P,            &
                           domain % blk(b) % r,            &
                           Mi, Mc, Mt,                     &
                           domain % blk(b) % yn,           &
                           domain % blk(b) % k_rough,      &
                           domain % blk(b) % vol,          &
                           domain % blk(b) % vel_gradient, &
                           domain % blk(b) % rc_term1,     &
                           domain % blk(b) % rc_term2,     &
                           domain % blk(b) % dtlocal,      &
                           domain % blk(b) % dim,          &
                           SpalartShur, SAR, SAcomp,       &
                           point_implicit                  )
      if ( ls ) call SA_Source_Cut ( domain % blk(b) % P,        &
                                     domain % blk(b) % r,        &
                                     domain % blk(b) % yn,       &
                                     domain % blk(b) % k_rough,  &
                                     domain % blk(b) % vol,      &
                                     domain % blk(b) % rc_term1, &
                                     domain % blk(b) % rc_term2, &
                                     domain % blk(b) % dtlocal,  &
                                     domain % blk(b) % dim,      &
                                     SpalartShur, SAR, SAcomp,   &
                                     point_implicit,             &
                                     domain % cut % blk(b)       )
    
    end do

  end subroutine Spalart_Source_Terms


  subroutine SA_Source_Blk ( Prim, Res, M, Mc, Mt, yn, k_rough, vol, gradv, rc1, rc2, dt, n, SpalartShur, SAR, SAcomp, &
                             point_implicit )
    use MOSE_Base_Types_m
    use MOSE_Global_m
    use FLINT_Lib_Thermodynamic
    use MOSE_Lib_Fluid
    use MOSE_Lib_RotatingFrame, only: obj_rot
    implicit none
    integer, intent(in) :: n(3)
    logical, intent(in) :: SpalartShur, SAR, SAcomp, point_implicit
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Prim
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(inout) :: Res
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: yn
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: k_rough
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: vol
    type(MOSE_tensor_3D_type), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: M    ! velocity
    type(MOSE_tensor_3D_type), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Mc   ! density
    type(MOSE_tensor_3D_type), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Mt   ! turbulence variable
    type(MOSE_tensor_3D_type), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: gradv
    real(R8), dimension(n(1), n(2), n(3)), intent(in) :: rc1, rc2
    real(R8), dimension(n(1), n(2), n(3)), intent(in) :: dt
    ! Local
    integer :: i, j, k
    real(R8) :: rho, Rgas, nit, mil, Gradvel(3,3), Gradnit(3), omega(3), Om, abs_Eij, Wij(3,3)
    real(R8) :: Eij(3,3), chi, Stilde, Sbar, fw, Gradnit2, r_Fun, g_Fun, fr1, D2, rtilde
    real(R8) :: Production, Diffusion, Destruction, Source, fnu, d, fv2_, Gradrho(3)

    !$omp do collapse (3) private ( rho, Rgas, nit, mil, Gradvel, Gradnit, omega, Om, abs_Eij, Wij, Gradrho ), &
    !$omp private ( Eij, chi, Stilde, Sbar, fw, Gradnit2, r_Fun, g_Fun, fr1, D2, rtilde ), &
    !$omp private ( Production, Diffusion, Destruction, Source, fnu, d, fv2_, i, j, k)
    
    do k = 1, n(3)
    do j = 1, n(2)
    do i = 1, n(1)

      call Co_rotot_Rtot ( Prim(1:nsc,i,j,k), rho, Rgas )
      mil = f_laminarViscosity ( Prim(1:nsc,i,j,k), Prim(np,i,j,k), rho, Rgas )
      nit = Prim (nt,i,j,k) / rho  ! note: its ni-tilde
      chi = Prim (nt,i,j,k) / mil  ! Spalart X variable

      ! Wall distance, displaced below a rough wall (SA-rough)
      d = yn(i,j,k)
      if ( k_rough(i,j,k) > 0d0 ) then
        d    = d + C_rough_d0 * k_rough(i,j,k)
        chi  = chi + C_rough1 * k_rough(i,j,k) / d
        fv2_ = 1d0 - nit / ( mil / rho + nit * fv1(chi) )
      else
        fv2_ = fv2 (chi)
      end if

      if ( SpalartShur ) then
        Gradvel = gradv(i,j,k) % c
      else 
        Gradvel(:,1) = ( Prim(nu:nw,i+1,j,k) - Prim(nu:nw,i-1,j,k) ) * 0.5d0
        Gradvel(:,2) = ( Prim(nu:nw,i,j+1,k) - Prim(nu:nw,i,j-1,k) ) * 0.5d0
        Gradvel(:,3) = ( Prim(nu:nw,i,j,k+1) - Prim(nu:nw,i,j,k-1) ) * 0.5d0
        Gradvel = Matmul ( Gradvel, M(i,j,k) % c )
      end if

      omega = Vorticity_Vector ( Gradvel )    ! vorticity vector (relative frame)
      ! Use absolute vorticity for SA: omega_abs = omega_rel + 2*Omega_frame.
      ! This ensures Om, Stilde, and D2 (SA-RC denominator) are physically correct.
      if (obj_rot%enabled) omega = omega + 2.0_R8 * obj_rot%Omega_vec
      Om    = Sqrt ( sum ( omega**2 ) )     ! vorticity module

      ! Production term computation
      Sbar = nit / ( cK**2 * d**2 ) * fv2_
      if ( Sbar >= (-c2*Om) ) then
        Stilde = Om + Sbar
      else
        Stilde = Om + Om * (c2**2*Om + c3*Sbar) / ((c3 - 2*c2)*Om - Sbar)
      endif
      if ( Stilde == 0d0 ) Stilde = 1d-40 ! Just to avoid division by zero
        
      Eij     = Strain_Tensor ( Gradvel ) ! Strain rate tensor
      abs_Eij = sqrt ( 2*sum (Eij**2) )

      if ( SpalartShur ) then

        Wij = Vorticity_Tensor ( omega )
        ! rc1 is 2 r*/(1 + r*) (Compute_RC_Terms); where strain and vorticity both vanish rc2 is zero, and so is rtilde
        D2 = 0.5d0*(abs_Eij**2 + Om**2)
        rtilde = 0d0
        if ( D2 > 0d0 ) rtilde = rc2(i,j,k) / D2**2
        fr1 = (1.d0 + cr1)*rc1(i,j,k)*(1.d0 - cr3*datan(cr2*rtilde)) - cr1
        Production = fr1 * cb1 * Stilde * nit

      elseif ( SAR ) then
          
        Production = cb1 * ( Stilde + Crot * Min(0d0, abs_Eij - Om) ) * nit

      else

        Production = cb1 * Stilde * nit
        
      end if

      ! finite differences for ni-tilde in computational reference frame
      Gradnit(1) = ( Prim(nt,i+1,j,k) / sum( Prim(1:nsc,i+1,j,k) ) - &
                     Prim(nt,i-1,j,k) / sum( Prim(1:nsc,i-1,j,k) ) ) * 0.5d0
      Gradnit(2) = ( Prim(nt,i,j+1,k) / sum( Prim(1:nsc,i,j+1,k) ) - &
                     Prim(nt,i,j-1,k) / sum( Prim(1:nsc,i,j-1,k) ) ) * 0.5d0
      Gradnit(3) = ( Prim(nt,i,j,k+1) / sum( Prim(1:nsc,i,j,k+1) ) - &
                     Prim(nt,i,j,k-1) / sum( Prim(1:nsc,i,j,k-1) ) ) * 0.5d0

      Gradnit = Matmul ( Gradnit, Mt(i,j,k) % c ) ! ni-tilde gradient

      Gradnit2 = Sum ( Gradnit**2 )              ! ni-tilde gradient squared

      ! Density gradient, same differences
      Gradrho(1) = ( sum( Prim(1:nsc,i+1,j,k) ) - sum( Prim(1:nsc,i-1,j,k) ) ) * 0.5d0
      Gradrho(2) = ( sum( Prim(1:nsc,i,j+1,k) ) - sum( Prim(1:nsc,i,j-1,k) ) ) * 0.5d0
      Gradrho(3) = ( sum( Prim(1:nsc,i,j,k+1) ) - sum( Prim(1:nsc,i,j,k-1) ) ) * 0.5d0
      Gradrho = Matmul ( Gradrho, Mc(i,j,k) % c )   ! behind a wall the density follows the temperature (Ghost_Wall)

      ! Diffusion terms outside the flux div((mu + rho nu~) grad nu~)/sigma: the cb2 term and, with variable density,
      ! -(nu + nu~) grad rho . grad nu~ / sigma, which makes this conservation form equal to the original equation
      ! (S. R. Allmaras, F. T. Johnson, P. R. Spalart, ICCFD7-1902, 2012, eq. 9). The source below is multiplied by
      ! rho, so the second term enters divided by rho.
      Diffusion = cb2 / sigma * Gradnit2 &
                - ( mil / rho + nit ) * Dot_Product ( Gradrho, Gradnit ) / ( sigma * rho )

      ! Destruction term computation
      r_Fun = nit / ( Stilde * cK**2 * d**2 )
      r_Fun = Min ( r_Fun, 10d0 )
      g_Fun = r_Fun + cw2 * ( r_Fun**6 - r_Fun )
      fw = g_Fun * ( ( 1d0 + cw3**6 ) / ( g_Fun**6 + cw3**6 ) )**(1.d0/6.d0)
      Destruction = cw1 * fw * ( nit / d )**2

      if ( SAcomp ) call Compressibility_Correction &
      ( nit, rho, chi, Prim(1:nsc,i,j,k), Prim(np,i,j,k), Rgas, Om, Production )

      ! Point-implicit factor of steady runs. It multiplies the whole increment of the row: the fluxes already in
      ! Res(nt) (Internal_Fluxes, BC_Fluxes) here, the source below. The steady state, zero residual, then does not
      ! depend on the step (point-implicit form of Bussing and Murman: H. C. Yee, J. L. Shinn, NASA TM-89415, 1986,
      ! eq. 3.1; T. H. Pulliam, AIAA Paper 93-3360, eq. 8)
      fnu = 1d0
      if ( point_implicit ) then
        fnu = 1d0 / ( 1d0 + dt(i,j,k) * 2d0 * cw1 * fw * nit / d**2 )
        Res(nt,i,j,k) = Res(nt,i,j,k) * fnu
      end if

      ! Source multiplied by rho since the SA equation is integrated in conservative form
      Source = rho * ( Production + Diffusion - Destruction ) * vol(i,j,k) * fnu
      Res(nt,i,j,k) = Res(nt,i,j,k) - Source

    enddo ; enddo ; enddo ! (i, j, k) loop

  end subroutine SA_Source_Blk


  !> The place of the cell (i, j, k) of the block of cut among its least-squares cells: (sw, se, sm) = (1, entry, member)
  !> in band (a cell of the cut block next to the cut; the two cells of a group share the entry, members 1 and 2),
  !> (2, entry, 1) in own (a cell of the owner that holds pieces), sw = 0 for any other cell. A cell in both takes its
  !> band entry.
  pure subroutine SA_Cut_Slot ( cut, i, j, k, sw, se, sm )
    use MOSE_Advanced_Types_m, only: MOSE_cut_block_type
    implicit none
    type(MOSE_cut_block_type), intent(in) :: cut
    integer, intent(in)  :: i, j, k
    integer, intent(out) :: sw, se, sm

    sw = 0
    se = 0
    sm = 0
    if ( allocated ( cut % band_at ) ) then
      if ( cut % band_at(i,j,k) > 0 ) then
        sw = 1
        se = cut % band_at(i,j,k)
        sm = 1
        if ( cut % band(se) % nm == 2 ) then
          if ( cut % band(se) % m(1,2) == i .and. cut % band(se) % m(2,2) == j .and. cut % band(se) % m(3,2) == k ) &
            sm = 2
        end if
        return
      end if
    end if
    if ( allocated ( cut % own_at ) ) then
      if ( cut % own_at(i,j,k) > 0 ) then
        sw = 2
        se = cut % own_at(i,j,k)
        sm = 1
      end if
    end if

  end subroutine SA_Cut_Slot


  !> A cut-overlap mesh: the first turbulence row of the residual of the least-squares cells of the block (SA_Cut_Slot)
  !> before the source, the fluxes of the stage, kept in their entries for SA_Source_Cut
  subroutine SA_Cut_Save ( Res, n, cut )
    use MOSE_Global_m,         only: nprim, nt, gc
    use MOSE_Advanced_Types_m, only: MOSE_cut_block_type
    implicit none
    integer, intent(in) :: n(3)
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Res
    type(MOSE_cut_block_type), intent(inout) :: cut
    ! Local
    integer :: i, j, k, sw, se, sm

    ! scalar indices: ifx at -O2 -xHost can miscompile a private index array filled in this loop shape
    !$omp do collapse (3) private ( sw, se, sm, i, j, k )
    do k = 1, n(3)
    do j = 1, n(2)
    do i = 1, n(1)
      call SA_Cut_Slot ( cut, i, j, k, sw, se, sm )
      if ( sw == 1 ) cut % band(se) % rt(sm) = Res(nt,i,j,k)
      if ( sw == 2 ) cut % own(se) % rt(sm) = Res(nt,i,j,k)
    enddo ; enddo ; enddo

  end subroutine SA_Cut_Save


  !> A cut-overlap mesh: the source of the least-squares cells of the block (SA_Cut_Slot) again, after SA_Source_Blk,
  !> which took central differences there through neighbours at their own positions or filled. The row of the residual
  !> before the source comes back (SA_Cut_Save); the velocity, nu~ per unit mass and density gradients are the
  !> least-squares gradients of the stage on the cell's stencil, unlimited (Cut_Band_Fluxes, Cut_Piece_Fluxes). The
  !> statements after those reads are those of the cell loop of SA_Source_Blk without its central differences
  !> (test/multirate/mr-common/verify_copies.py). The set-up refuses SA-RC, SA-R and SAcomp on a cut-overlap mesh.
  subroutine SA_Source_Cut ( Prim, Res, yn, k_rough, vol, rc1, rc2, dt, n, SpalartShur, SAR, SAcomp, point_implicit, &
                             cut )
    use MOSE_Base_Types_m
    use MOSE_Global_m
    use FLINT_Lib_Thermodynamic
    use MOSE_Lib_Fluid
    use MOSE_Lib_RotatingFrame, only: obj_rot
    use MOSE_Advanced_Types_m,  only: MOSE_cut_block_type
    implicit none
    integer, intent(in) :: n(3)
    logical, intent(in) :: SpalartShur, SAR, SAcomp, point_implicit
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Prim
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(inout) :: Res
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: yn
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: k_rough
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: vol
    real(R8), dimension(n(1), n(2), n(3)), intent(in) :: rc1, rc2
    real(R8), dimension(n(1), n(2), n(3)), intent(in) :: dt
    type(MOSE_cut_block_type), intent(in) :: cut
    ! Local
    integer :: i, j, k, sw, se, sm
    real(R8) :: rho, Rgas, nit, mil, Gradvel(3,3), Gradnit(3), omega(3), Om, abs_Eij, Wij(3,3)
    real(R8) :: Eij(3,3), chi, Stilde, Sbar, fw, Gradnit2, r_Fun, g_Fun, fr1, D2, rtilde
    real(R8) :: Production, Diffusion, Destruction, Source, fnu, d, fv2_, Gradrho(3)

    !$omp do collapse (3) private ( rho, Rgas, nit, mil, Gradvel, Gradnit, omega, Om, abs_Eij, Wij, Gradrho ), &
    !$omp private ( Eij, chi, Stilde, Sbar, fw, Gradnit2, r_Fun, g_Fun, fr1, D2, rtilde ), &
    !$omp private ( Production, Diffusion, Destruction, Source, fnu, d, fv2_, sw, se, sm, i, j, k)

    do k = 1, n(3)
    do j = 1, n(2)
    do i = 1, n(1)

      call SA_Cut_Slot ( cut, i, j, k, sw, se, sm )
      if ( sw == 0 ) cycle
      if ( sw == 1 ) then
        Res(nt,i,j,k) = cut % band(se) % rt(sm)
        Gradvel = cut % band(se) % gv(nu:nw,:)
        Gradnit = cut % band(se) % gv(nt,:)
        Gradrho = cut % band(se) % gr
      else
        Res(nt,i,j,k) = cut % own(se) % rt(sm)
        Gradvel = cut % own(se) % gv(nu:nw,:)
        Gradnit = cut % own(se) % gv(nt,:)
        Gradrho = cut % own(se) % gr
      end if

      call Co_rotot_Rtot ( Prim(1:nsc,i,j,k), rho, Rgas )
      mil = f_laminarViscosity ( Prim(1:nsc,i,j,k), Prim(np,i,j,k), rho, Rgas )
      nit = Prim (nt,i,j,k) / rho  ! note: its ni-tilde
      chi = Prim (nt,i,j,k) / mil  ! Spalart X variable

      ! Wall distance, displaced below a rough wall (SA-rough)
      d = yn(i,j,k)
      if ( k_rough(i,j,k) > 0d0 ) then
        d    = d + C_rough_d0 * k_rough(i,j,k)
        chi  = chi + C_rough1 * k_rough(i,j,k) / d
        fv2_ = 1d0 - nit / ( mil / rho + nit * fv1(chi) )
      else
        fv2_ = fv2 (chi)
      end if

      omega = Vorticity_Vector ( Gradvel )    ! vorticity vector (relative frame)
      ! Use absolute vorticity for SA: omega_abs = omega_rel + 2*Omega_frame.
      ! This ensures Om, Stilde, and D2 (SA-RC denominator) are physically correct.
      if (obj_rot%enabled) omega = omega + 2.0_R8 * obj_rot%Omega_vec
      Om    = Sqrt ( sum ( omega**2 ) )     ! vorticity module

      ! Production term computation
      Sbar = nit / ( cK**2 * d**2 ) * fv2_
      if ( Sbar >= (-c2*Om) ) then
        Stilde = Om + Sbar
      else
        Stilde = Om + Om * (c2**2*Om + c3*Sbar) / ((c3 - 2*c2)*Om - Sbar)
      endif
      if ( Stilde == 0d0 ) Stilde = 1d-40 ! Just to avoid division by zero

      Eij     = Strain_Tensor ( Gradvel ) ! Strain rate tensor
      abs_Eij = sqrt ( 2*sum (Eij**2) )

      if ( SpalartShur ) then

        Wij = Vorticity_Tensor ( omega )
        ! rc1 is 2 r*/(1 + r*) (Compute_RC_Terms); where strain and vorticity both vanish rc2 is zero, and so is rtilde
        D2 = 0.5d0*(abs_Eij**2 + Om**2)
        rtilde = 0d0
        if ( D2 > 0d0 ) rtilde = rc2(i,j,k) / D2**2
        fr1 = (1.d0 + cr1)*rc1(i,j,k)*(1.d0 - cr3*datan(cr2*rtilde)) - cr1
        Production = fr1 * cb1 * Stilde * nit

      elseif ( SAR ) then

        Production = cb1 * ( Stilde + Crot * Min(0d0, abs_Eij - Om) ) * nit

      else

        Production = cb1 * Stilde * nit

      end if

      Gradnit2 = Sum ( Gradnit**2 )              ! ni-tilde gradient squared

      ! Diffusion terms outside the flux, as in SA_Source_Blk
      Diffusion = cb2 / sigma * Gradnit2 &
                - ( mil / rho + nit ) * Dot_Product ( Gradrho, Gradnit ) / ( sigma * rho )

      ! Destruction term computation
      r_Fun = nit / ( Stilde * cK**2 * d**2 )
      r_Fun = Min ( r_Fun, 10d0 )
      g_Fun = r_Fun + cw2 * ( r_Fun**6 - r_Fun )
      fw = g_Fun * ( ( 1d0 + cw3**6 ) / ( g_Fun**6 + cw3**6 ) )**(1.d0/6.d0)
      Destruction = cw1 * fw * ( nit / d )**2

      if ( SAcomp ) call Compressibility_Correction &
      ( nit, rho, chi, Prim(1:nsc,i,j,k), Prim(np,i,j,k), Rgas, Om, Production )

      ! Point-implicit factor of steady runs, as in SA_Source_Blk: on the whole increment of the row
      fnu = 1d0
      if ( point_implicit ) then
        fnu = 1d0 / ( 1d0 + dt(i,j,k) * 2d0 * cw1 * fw * nit / d**2 )
        Res(nt,i,j,k) = Res(nt,i,j,k) * fnu
      end if

      ! Source multiplied by rho since the SA equation is integrated in conservative form
      Source = rho * ( Production + Diffusion - Destruction ) * vol(i,j,k) * fnu
      Res(nt,i,j,k) = Res(nt,i,j,k) - Source

    enddo ; enddo ; enddo ! (i, j, k) loop

  end subroutine SA_Source_Cut


  function func (yy,rr) result (result)
    implicit none
    real(R8), intent(in) :: yy, rr
    real(R8) :: result, ff
    ff = 0.44d0 / ( 1d0 + 14d0 * yy**5d0 ) + 0.56d0
    result = yy * yy * ff - rr
  end function func

  pure function fv1 (chi) result (result)
    implicit none
    real(R8), intent(in) :: chi
    real(R8) :: result
    result = ( chi**3 ) / ( chi**3 + cv1**3 )
  end function fv1

  function fv2 (chi) result (result)
    implicit none
    real(R8) :: result
    real(R8), intent(in) :: chi
    result = 1d0 - chi / ( 1d0 + chi * fv1(chi) )
  end function fv2


  ! Compressibility correction of Paciorri and Sabetta, J. Spacecraft Rockets 40(3), 2003, https://doi.org/10.2514/2.3967:
  ! the production is multiplied by f1(Mc) f2(Mc) (eqs. 5, 6, 10), with the local estimate Mc of the convective Mach
  ! number from Mc^2 f2(Mc) = nu_t |omega| / (4 tau_i a^2) (eq. 12), tau_i = 0.01 the incompressible shear-stress ratio of
  ! the model (so the constant 25), nu_t = nu~ fv1 the eddy viscosity, a the local speed of sound: both sides are numbers.
  ! Newton on c^2 f2(c) - staux (func), from c = 1, derivative by central differences. The paper fits mixing layers; it
  ! warns that the correction alters compressible boundary layers at high Mach number, and gives no switch.
  subroutine Compressibility_Correction ( nit, rho, chi, rhoi, p, Rgas, om, prod )
    use MOSE_Global_m
    use FLINT_Lib_Thermodynamic

    implicit none
    real(R8), intent(in) :: nit, rho, chi, rhoi(nsc), p, Rgas, om
    real(R8), intent(inout) :: prod
    real(R8) :: sound, c_mach, staux, err, deltamach
    real(R8) :: aux_num, aux_den, c_plus, c_minus, res, f_cor1, f_cor2, f_cor
    integer :: it

    sound = f_ss ( rhoi, p, rho, Rgas )
    c_mach = 1.d0
    staux = 25.d0*(om*nit*fv1(chi))/sound**2
    err = 1.d0
    it = 0
    do while (err>tolerance .and. it < 100)   ! c^2 f2(c) grows with c: one root; the cap guards a step of zero length
      deltamach=.1d0*c_mach
      aux_num=func(c_mach,staux)*2.*deltamach
      c_plus=c_mach+deltamach
      c_minus=c_mach-deltamach
      aux_den=func(c_plus,staux)-func(c_minus,staux)
      res=aux_num/aux_den
      err=dabs(res)
      c_mach=c_mach-res
      it = it + 1
    end do
    ! correction function
    f_cor1=0.6d0*(1.d0/(1.d0+9.d0*(c_mach)**6.))+0.4d0
    f_cor2=0.44d0*(1.d0/(1.d0+14.d0*(c_mach)**5.))+0.56d0
    f_cor=f_cor1*f_cor2
    prod=prod*f_cor

  end subroutine Compressibility_Correction


  subroutine Spalart_Set_Wall_Values ( mi_l, mitilde_cell, mitilde, dist, k_rough )
    use MOSE_Global_m

    implicit none
    real(R8), intent(in),  dimension(nRANS)  :: mitilde_cell     ! : rho_wall*nit at the boundary cell
    real(R8), intent(out), dimension(nRANS)  :: mitilde          ! : rho*nit at wall
    real(R8), intent(in)                     :: mi_l             ! : laminar viscosity at wall
    real(R8), intent(in)                     :: dist             ! : cell center distance wall
    real(R8), intent(in)                     :: k_rough          ! : sand-grain roughness of the wall face
    ! Local
    real(R8) :: d0

    mitilde = 0d0 ! Smooth solid surface condition

    ! Rough wall: d(nit)/dn = nit/d0 at the wall. nit grows linearly with the
    ! displaced distance (d + d0) across the first cell, so the wall value is
    ! the cell value scaled by d0/(dist + d0).
    if ( k_rough > 0d0 ) then
      d0 = C_rough_d0 * k_rough
      mitilde(1) = mitilde_cell(1) * d0 / ( dist + d0 )
    end if

  end subroutine Spalart_Set_Wall_Values


  subroutine Spalart_Set_Blowing_Wall ( rho, mil, tau, mitilde, mdot, dist )
    use MOSE_Global_m

    implicit none
    real(R8), intent(out), dimension(nRANS)  :: mitilde
    real(R8), intent(in)                     :: rho, mil, mdot, dist
    real(R8), dimension(3), intent(in)       :: tau
    
    mitilde = 0d0 ! Smooth solid surface condition

  end subroutine Spalart_Set_Blowing_Wall


  subroutine Spalart_Extrapolate_Wall ( prim, wall_prim, rho, wall_rho, ghost_prim )
    use MOSE_Global_m

    implicit none
    real(R8), intent(in),  dimension(nRANS) :: prim, wall_prim  ! : boundary cell and wall variables
    real(R8), intent(in) :: rho, wall_rho ! : boundary cell density and wall density
    real(R8), intent(out), dimension(nRANS) :: ghost_prim ! : ghost cell RANS variables

    ghost_prim(1) = rho * 2d0 * wall_prim(1)/wall_rho - prim(1) ! extrapolating from nit_wall (0 on a smooth wall)

  end subroutine Spalart_Extrapolate_Wall


  subroutine Spalart_Enforce_Realizability ( mitilde )

    implicit none
    real(R8), intent(inout),  dimension(:) :: mitilde
    if ( mitilde(1) < 1d-10 ) mitilde(1) = 1d-10

  end subroutine Spalart_Enforce_Realizability


  subroutine Spalart_Eddy_Viscosity ( mut, mitilde, milam, rho, Gradvel, dist, k_rough )
    use MOSE_Global_m

    implicit none
    real(R8), intent(in), dimension(nRANS) :: mitilde        ! : vector of RANS eqs variables in form (rho*nitilde in this case)
    real(R8), intent(in)                   :: milam          ! : Laminar viscosity
    real(R8), intent(in)                   :: rho            ! : Density
    real(R8), intent(in)                   :: dist           ! : wall distance (used only on rough walls)
    real(R8), intent(in)                   :: k_rough        ! : sand-grain roughness of nearest wall
    real(R8), intent(in), dimension(3,3)   :: Gradvel        ! : Velocity gradient
    real(R8), intent(out)                  :: mut            ! : Eddy viscosity
    real(R8) :: chi

    chi = mitilde(1)/milam
    if ( k_rough > 0d0 ) chi = chi + C_rough1 * k_rough / ( dist + C_rough_d0 * k_rough )
    mut = fv1( chi )*mitilde(1)

  end subroutine Spalart_Eddy_Viscosity


  !> Bound of the stiffness of the destruction term, cw1 fw (nu~/d)^2: its derivative with respect to nu~ at fixed fw
  !> is 2 cw1 fw nu~/d^2, and fw = g ((1 + cw3^6)/(g^6 + cw3^6))^(1/6) grows with g >= 0 towards (1 + cw3^6)^(1/6) =
  !> 2.005, so d <= 2 cw1 (1 + cw3^6)^(1/6) nu~/d^2: from the cell alone, exact where fw is near its limit (r at its cap
  !> of 10: nu~ far above its equilibrium), larger by 2.005/fw where fw is smaller (about 2 in an equilibrium boundary
  !> layer, r near 1). d is the wall distance of the source, moved below a rough wall (SA-rough).
  pure function Spalart_Stiffness_Bound ( rans_variables, rho, walldist, k_rough ) result ( stiff )
    use MOSE_Global_m
    implicit none
    real(R8), intent(in), dimension(nRANS) :: rans_variables  ! : rho nu~
    real(R8), intent(in)                   :: rho, walldist, k_rough
    real(R8)                               :: stiff
    ! Local
    real(R8) :: d

    d = walldist
    if ( k_rough > 0d0 ) d = d + C_rough_d0 * k_rough
    stiff = 2d0 * cw1 * ( 1d0 + cw3**6 )**(1d0/6d0) * max ( rans_variables(1) / rho, 0d0 ) / d**2

  end function Spalart_Stiffness_Bound


  subroutine Spalart_RANS_Diffusive_Flux (flux, mitilde, milam, gradvel, gradnit, rho, area, normal, dist)
    use MOSE_Global_m

    implicit none
    real(R8), intent(in), dimension(nrans)   :: mitilde               ! : vector of RANS eqs, in this case (rho*nitilde)
    real(R8), intent(in)                     :: milam                 ! : laminar viscosity
    real(R8), intent(in), dimension(3,3)     :: gradvel               ! : Velocity gradient (not used)
    real(R8), intent(in), dimension(nrans,3) :: gradnit               ! : Gradient in form dnitilde/dxj
    real(R8), intent(in)                     :: rho                   ! : Density
    real(R8), intent(in)                     :: area, normal(3), dist ! : Metrics
    real(R8), intent(out), dimension(nrans)  :: flux                  ! : Diffusive flux

    flux(1) = area*(milam + mitilde(1))*dot_product(gradnit(1,:), normal)/sigma

  end subroutine Spalart_RANS_Diffusive_Flux
  

end module MOSE_Lib_Spalart
