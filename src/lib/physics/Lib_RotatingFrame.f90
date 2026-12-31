!> @brief Single Rotating Frame (SRF) source terms for compressible Navier-Stokes.
!>
!> When activated, the full computational domain is assumed to rotate rigidly at
!> constant angular velocity omega [rad/s] about a fixed axis.  The velocity
!> stored in P(nu:nw) is the RELATIVE (rotating-frame) velocity
!>
!>   w = u_abs - Omega x r
!>
!> so that no changes are required to the convective or diffusive flux modules.
!>
!> --------------------------------------------------------------------------
!> GOVERNING EQUATIONS (source terms added to the RHS)
!> --------------------------------------------------------------------------
!>
!>   Continuity / species:  unchanged
!>
!>   Momentum (per unit volume):
!>     S_mom = -2 rho (Omega x w)         [Coriolis]
!>           + rho omega^2 r_perp          [centrifugal = -rho Omega x (Omega x r)]
!>     where  r_perp = r - (r.e) e  is the position vector perpendicular to the
!>     axis,  r = x_cell - x_origin.
!>
!>   Energy (per unit volume, E = cv T + 0.5 |w|^2):
!>     S_E = w . (rho omega^2 r_perp)
!>     [Coriolis does no work:  w . (-2 rho Omega x w) = 0 identically]
!>
!>   RANS equations: unchanged.
!>     For Spalart-Allmaras, activate the Spalart-Shur correction
!>     (turbulence-model = 'SA-RC') to remove spurious production due to
!>     solid-body rotation in the vorticity magnitude.
!>     SST / Wilcox k-omega use the strain-rate for production, which is
!>     already frame-invariant; no correction is needed.
!>
!> --------------------------------------------------------------------------
!> VISCOUS FLUXES
!> --------------------------------------------------------------------------
!>   tau = mu ( grad(w) + grad(w)^T - 2/3 div(w) I )
!>   Viscous energy flux = tau . w  ,  heat conduction q = -k grad(T)
!>   All quantities use the relative velocity w stored in P(nu:nw).
!>   Mod_Diffusive.f90 is ALREADY CORRECT; no changes required.
!>
!> --------------------------------------------------------------------------
!> BOUNDARY CONDITIONS
!> --------------------------------------------------------------------------
!>
!>   Inflow / outflow (type 4):
!>     T0, p0, alpha, beta and mach must be given as RELATIVE total conditions
!>     (rotating frame).  For inflow from a stationary region upstream:
!>
!>       w_inlet  = u_abs_inlet - Omega x r_inlet        (relative velocity)
!>       T0_rel   = T_static + |w_inlet|^2 / (2 cp)
!>       p0_rel   = p_static (T0_rel/T_static)^(gamma/(gamma-1))
!>       mach_rel = |w_inlet| / sqrt(gamma R T_static)
!>
!>     Outflow static-pressure (pamb) is frame-independent; no change needed.
!>
!>   Walls (type 5, 6, 8-14):
!>     No-slip condition w = 0 applies to the relative velocity.  The wall is
!>     stationary in the rotating frame, so the existing BC is correct.
!>
!>   Rotational periodicity (type 1 connection with pitch angle, or type 2):
!>     The relative velocity transforms between the two periodic faces by the
!>     same rotation matrix R(Dtheta) as the position vector.  For a sector with
!>     pitch angle Dtheta about the z-axis:
!>
!>       u_ghost = u_source cos(Dtheta) - v_source sin(Dtheta)
!>       v_ghost = u_source sin(Dtheta) + v_source cos(Dtheta)
!>       w_ghost = w_source   (axial)
!>
!>     This transformation must be embedded in the block connectivity (Mg tensor)
!>     when the mesh is generated.  The connection BC (type 1) then handles it
!>     automatically.  No code changes are needed provided the grid file encodes
!>     the correct rotational mapping between the two periodic faces.
!>
!> --------------------------------------------------------------------------
!> INITIALISATION (called from Read_Ini.f90 after loading input.ini)
!> --------------------------------------------------------------------------
!>   The input.ini section [MOSE-rotating-frame] is read via FiNeR.
!>   The raw fields of obj_rot are filled, then axis is normalised,
!>   Omega_vec computed, and the global flag obj_rot%enabled is set.
!>
!>   [MOSE-rotating-frame]
!>     active = .true.
!>     omega  = 1000.0        ! angular speed [rad/s]; sign follows right-hand rule
!>     axis   = 0.0 0.0 1.0   ! rotation-axis direction (need not be a unit vector)
!>     origin = 0.0 0.0 0.0   ! coordinates of one point on the axis [m]

!>   n-stationary-face  = 4
!>   stationary-face-1 = 1 4
!>   stationary-face-2 = 2 4
!>   stationary-face-3 = 3 4
!>   stationary-face-4 = 4 4
!>
module MOSE_Lib_RotatingFrame
  use iso_fortran_env, only: I4 => int32, R8 => real64
  use MOSE_Config_Types_m, only : obj_rot
  use MOSE_IO_Rows, only: MOSE_rows_type, Rows_Start, Row_Done, Rows_Close
  implicit none

  ! OUTPUT/torque.dat: open on the root from the first row of the run (RF_Torque_Walls) to the end of
  ! the run (RF_Close_Torque_File)
  integer, private :: unit_torque
  logical, private :: torque_open = .false.
  type(MOSE_rows_type), private :: torque_rows

contains


  ! ---------------------------------------------------------------------------
  !> @brief Finalise the rotating-frame configuration after registry values
  !>        have been loaded by Load_Ini.
  !>
  !> Actions:
  !>   1. Parse axis_str / origin_str into real(3) arrays; a value that is not
  !>      finite (NaN or infinity, which the read takes as numbers) stops the run.
  !>   2. Parse stationary_face_str(:) into stationary_face(2,N).
  !>   3. Normalise obj_rot%axis to a unit vector.
  !>   4. Compute obj_rot%Omega_vec = omega * axis.
  !>   5. Set the global flag obj_rot%enabled.
  !>   6. Print a summary to stdout (root only).
  !>
  !> Called from Read_Inifile after Load_Ini has populated the registry.
  !> No FiNeR dependency: all values come from the registry.

  subroutine Setup_RotatingFrame()
    use MOSE_Finite_m, only: Not_Finite
    use MOSE_Mod_MPI,  only: mpi_stop_all
    implicit none
    ! Local
    integer  :: k
    real(R8) :: norm

    ! The model of the set-up, against which input.ini read again during the run is checked (Reload_RotatingFrame)
    obj_rot%model_setup = obj_rot%model

    ! Off unless the model is rigid-body: none (the registry default) or empty. enabled has no
    ! default initialization, so every model must set it
    if ( obj_rot%model /= "rigid-body" ) then
      obj_rot%enabled = .false.
      return
    elseif ( obj_rot%model == "rigid-body" ) then
      if ( obj_rot%omega < 0.0_R8 ) then
        write(*,'(A)') '[ERROR] Rotational frame model "rigid-body" requires omega >= 0'
        stop 1
      end if
      obj_rot%enabled = .true.
    end if

    ! Parse axis and origin from registry strings
    read(obj_rot%axis_str, *)   obj_rot%axis
    read(obj_rot%origin_str, *) obj_rot%origin
    ! A value that is not finite stops the run: the test of the length below compares, and every comparison with a NaN
    ! is false. The test reads the bits (Not_Finite). Every rank parses the text of input.ini that rank 0 read
    ! (Load_Input_File in Read_Ini), so every rank takes the same decision
    if ( any(Not_Finite(obj_rot%axis)) ) &
      call mpi_stop_all ( '[ERROR] Rotating frame: a value of axis in input.ini is not finite (NaN or infinity)' )
    if ( any(Not_Finite(obj_rot%origin)) ) &
      call mpi_stop_all ( '[ERROR] Rotating frame: a value of origin in input.ini is not finite (NaN or infinity)' )

    ! Normalise axis
    norm = sqrt( sum(obj_rot%axis**2) )
    if ( norm < 1.0e-14_R8 ) then
      write(*,'(A)') '[ERROR] Rotation axis has zero length'
      stop 1
    end if
    obj_rot%axis      = obj_rot%axis / norm
    obj_rot%Omega_vec = obj_rot%omega * obj_rot%axis

    ! Parse stationary wall patches from registry strings
    if ( obj_rot%n_stationary > 0 ) then
      allocate( obj_rot%stationary_face(2, obj_rot%n_stationary) )
      do k = 1, obj_rot%n_stationary
        read(obj_rot%stationary_face_str(k), *) &
          obj_rot%stationary_face(1,k), obj_rot%stationary_face(2,k)
      end do
    end if

  end subroutine Setup_RotatingFrame


  !> input.ini read again during the run (Read_Inifile_Runtime, every ini-diter iterations): the omega, axis and origin
  !> read again enter every term of the frame together, as at set-up: the unit axis, the origin and Omega_vec, which the
  !> Coriolis and centrifugal sources, the velocity of the stationary walls and of the inlets and far field, and the power
  !> of the torque file read at each use. The same arithmetic as Setup_RotatingFrame, so values read again unchanged leave
  !> every bit as it was. The model and the stationary faces change the equations and the boundary conditions and cannot
  !> change during the run: a change of rotational-frame, or of the stationary faces, is an error of the reading. The
  !> registry holds the stationary-face-<k> keys of the set-up, and a key that the file read again leaves out keeps its
  !> face, as every value left out does (Load_Ini): the faces change only when a key up to the number of the set-up names
  !> another face, or when the file lists more keys than the set-up (n_file of them, counted as at set-up, up to the first
  !> missing: a key after a gap of the numbering is counted neither there nor here). A value of axis or origin that is
  !> not finite is an error of the reading too: read as a number, it would enter every term of the frame, and the test of
  !> the length of the axis compares, which a NaN passes as false (Not_Finite reads the bits); so are an axis of zero
  !> length and a value of axis, origin or of a stationary face that does not read as numbers (a read without IOSTAT
  !> would end the run there). On an error the frame is left as it was and taken is false: with warn (ini-error = warn)
  !> the caller does not take the reading and puts back every value it had before it (Read_Inifile_Runtime); without,
  !> every rank stops. Every rank checks the values that rank 0 read again and passed to it (Load_Input_File in
  !> Read_Ini), the same on every rank; the ranks take the decision together (the largest of a flag), so that every
  !> rank stops or none does (a rank that stopped alone would wait for the others in mpi_stop_all).
  subroutine Reload_RotatingFrame ( n_file, warn, taken, reason )
    use MOSE_Finite_m, only: Not_Finite
    use MOSE_Mod_MPI, only: mpi_is_root, mpi_allreduce_max_r8, mpi_stop_all
    implicit none
    integer,          intent(in)  :: n_file
    logical,          intent(in)  :: warn     !< ini-error = warn: an error leaves the frame as it was, with no stop
    logical,          intent(out) :: taken    !< The values read again are taken: no rank found an error
    character(len=*), intent(out) :: reason   !< The error this rank finds, blank if none
    ! Local
    integer  :: k, face(2), ios
    real(R8) :: axis(3), origin(3), norm, omega_vec(3), flag, flag_all
    character(len=12) :: kk

    reason = ''
    if ( obj_rot%model /= obj_rot%model_setup ) then
      reason = '[ERROR] Rotating frame: rotational-frame in input.ini read again is "'//trim(obj_rot%model)// &
               '", "'//trim(obj_rot%model_setup)//'" at set-up: the model cannot change during the run'
    else if ( obj_rot%enabled ) then
      if ( n_file > obj_rot%n_stationary ) &
        reason = '[ERROR] Rotating frame: input.ini read again lists stationary-face keys that the set-up does not'// &
                 ' have: the stationary faces cannot change during the run'
      do k = 1, obj_rot%n_stationary
        if ( len_trim(reason) > 0 ) exit
        read(obj_rot%stationary_face_str(k), *, iostat=ios) face(1), face(2)
        if ( ios /= 0 ) then
          write(kk, '(I0)') k
          reason = '[ERROR] Rotating frame: stationary-face-'//trim(kk)//' = '//trim(obj_rot%stationary_face_str(k))// &
                   ' in input.ini read again does not read as a block and a face'
        else if ( any ( face /= obj_rot%stationary_face(:,k) ) ) then
          reason = '[ERROR] Rotating frame: input.ini read again does not list the stationary-face keys of'// &
                   ' the set-up: the stationary faces cannot change during the run'
        end if
      end do
      if ( len_trim(reason) == 0 ) then
        read(obj_rot%axis_str, *, iostat=ios) axis
        if ( ios /= 0 ) then
          reason = '[ERROR] Rotating frame: axis = '//trim(obj_rot%axis_str)// &
                   ' in input.ini read again does not read as three numbers'
        else
          read(obj_rot%origin_str, *, iostat=ios) origin
          if ( ios /= 0 ) reason = '[ERROR] Rotating frame: origin = '//trim(obj_rot%origin_str)// &
                                   ' in input.ini read again does not read as three numbers'
        end if
      end if
      if ( len_trim(reason) == 0 ) then
        if ( any(Not_Finite(axis)) ) then
          reason = '[ERROR] Rotating frame: a value of axis in input.ini read again is not finite (NaN or infinity)'
        else if ( any(Not_Finite(origin)) ) then
          reason = '[ERROR] Rotating frame: a value of origin in input.ini read again is not finite (NaN or infinity)'
        else
          norm = sqrt( sum(axis**2) )
          if ( norm < 1.0e-14_R8 ) reason = '[ERROR] Rotation axis has zero length (input.ini read again)'
        end if
      end if
    end if
    flag = 0.0_R8
    if ( len_trim(reason) > 0 ) flag = 1.0_R8
    call mpi_allreduce_max_r8 ( flag, flag_all )
    taken = .not. ( flag_all > 0.0_R8 )
    if ( .not. taken ) then
      if ( warn ) return
      if ( len_trim(reason) > 0 ) call mpi_stop_all ( trim(reason) )
      call mpi_stop_all ( 'stopped with the ranks that found an error in input.ini read again (rotating frame)' )
    end if
    if ( .not. obj_rot%enabled ) return

    axis      = axis / norm
    omega_vec = obj_rot%omega * axis
    ! A value changed (two ordered comparisons: an exact test with no warning on real equality)
    if ( mpi_is_root .and. ( any ( omega_vec < obj_rot%Omega_vec .or. omega_vec > obj_rot%Omega_vec ) .or. &
                             any ( axis < obj_rot%axis .or. axis > obj_rot%axis ) .or.                 &
                             any ( origin < obj_rot%origin .or. origin > obj_rot%origin ) ) )          &
      write(*,'(A,ES14.7,A,3(1X,ES14.7),A,3(1X,ES14.7))') '   Rotating frame, input.ini read again: omega = ', &
        obj_rot%omega, ' rad/s, axis', axis, ', origin', origin
    obj_rot%axis      = axis
    obj_rot%origin    = origin
    obj_rot%Omega_vec = omega_vec

  end subroutine Reload_RotatingFrame


  ! ---------------------------------------------------------------------------
  !> @brief Add Coriolis and centrifugal source terms to the momentum and
  !>        energy residuals for all blocks in the domain.
  subroutine RotatingFrame_Source_Terms ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Mod_MPI, only: is_local_block

    implicit none
    type(MOSE_domain_type), intent(inout) :: domain
    ! Local
    integer :: b

    do b = 1, domain%nb
      if (.not. is_local_block(b)) cycle
      call RF_Source_Blk( domain%blk(b)%P,    &
                          domain%blk(b)%R,    &
                          domain%blk(b)%node, &
                          domain%blk(b)%vol,  &
                          domain%blk(b)%dim   )
    end do

  end subroutine RotatingFrame_Source_Terms


  ! ---------------------------------------------------------------------------
  !> @brief Block-level kernel: loops over interior cells and accumulates the
  !>        rotating-frame source terms into the residual array R.
  !>
  !> Residual sign convention (same as throughout MOSE):
  !>   V * dU/dt = -R(U)   with  R = CONV - DIFF - SOURCE
  !> => to add a physical source S, we do  R -= S * vol
  subroutine RF_Source_Blk ( Prim, Res, node, vol, n )
    use MOSE_Base_Types_m
    use MOSE_Global_m

    implicit none
    integer,  intent(in) :: n(3)
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: Prim
    real(R8), dimension(nprim, 1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(inout) :: Res
    type(MOSE_vector_3D_type), dimension(0:n(1), 0:n(2), 0:n(3)),  intent(in) :: node
    real(R8), dimension(1-gc:n(1)+gc, 1-gc:n(2)+gc, 1-gc:n(3)+gc), intent(in) :: vol
    ! Local
    integer  :: i, j, k
    real(R8) :: rho, w(3)
    real(R8) :: xc, yc, zc, r_vec(3), r_proj, r_perp(3)
    real(R8) :: Cor(3), Cen(3)
    ! Cache module-level data in local scalars to avoid repeated indirect lookups
    real(R8) :: Omega(3), ax(3), ox(3), omega2

    Omega  = obj_rot%Omega_vec
    ax     = obj_rot%axis
    ox     = obj_rot%origin
    omega2 = obj_rot%omega**2

    !$omp do collapse(3) &
    !$omp private( i, j, k, rho, w, xc, yc, zc, r_vec, r_proj, r_perp, Cor, Cen )
    do k = 1, n(3)
    do j = 1, n(2)
    do i = 1, n(1)

      rho = sum( Prim(1:nsc, i, j, k) )
      w   = Prim(nu:nw, i, j, k)            ! relative velocity in rotating frame

      ! ---- Cell centre (average of 8 hexahedral corner nodes) ----
      ! Node (i,j,k) in [0..ni,0..nj,0..nk]:
      ! cell (i,j,k) occupies the hexahedron with corners at i-1..i, j-1..j, k-1..k.
      xc = 0.125_R8 * ( node(i-1,j-1,k-1)%c(1) + node(i,j-1,k-1)%c(1) &
                       + node(i-1,j,  k-1)%c(1) + node(i,j,  k-1)%c(1) &
                       + node(i-1,j-1,k  )%c(1) + node(i,j-1,k  )%c(1) &
                       + node(i-1,j,  k  )%c(1) + node(i,j,  k  )%c(1) )
      yc = 0.125_R8 * ( node(i-1,j-1,k-1)%c(2) + node(i,j-1,k-1)%c(2) &
                       + node(i-1,j,  k-1)%c(2) + node(i,j,  k-1)%c(2) &
                       + node(i-1,j-1,k  )%c(2) + node(i,j-1,k  )%c(2) &
                       + node(i-1,j,  k  )%c(2) + node(i,j,  k  )%c(2) )
      zc = 0.125_R8 * ( node(i-1,j-1,k-1)%c(3) + node(i,j-1,k-1)%c(3) &
                       + node(i-1,j,  k-1)%c(3) + node(i,j,  k-1)%c(3) &
                       + node(i-1,j-1,k  )%c(3) + node(i,j-1,k  )%c(3) &
                       + node(i-1,j,  k  )%c(3) + node(i,j,  k  )%c(3) )

      ! ---- Position vector from axis origin to cell centre ----
      r_vec = [ xc - ox(1), yc - ox(2), zc - ox(3) ]

      ! ---- Component of r perpendicular to the rotation axis ----
      !   r_perp = r_vec - (r_vec . axis) * axis
      r_proj = dot_product( r_vec, ax )
      r_perp = r_vec - r_proj * ax

      ! ---- Coriolis force per unit volume:  -2 rho (Omega x w) ----
      Cor(1) = -2.0_R8 * rho * ( Omega(2)*w(3) - Omega(3)*w(2) )
      Cor(2) = -2.0_R8 * rho * ( Omega(3)*w(1) - Omega(1)*w(3) )
      Cor(3) = -2.0_R8 * rho * ( Omega(1)*w(2) - Omega(2)*w(1) )

      ! ---- Centrifugal force per unit volume:  rho omega^2 r_perp ----
      !   (= -rho Omega x (Omega x r)  via the vector triple-product identity)
      Cen = rho * omega2 * r_perp

      ! ---- Accumulate into residuals:  R -= source * vol ----
      !   Momentum equations
      Res(nu, i, j, k) = Res(nu, i, j, k) - ( Cor(1) + Cen(1) ) * vol(i,j,k)
      Res(nv, i, j, k) = Res(nv, i, j, k) - ( Cor(2) + Cen(2) ) * vol(i,j,k)
      Res(nw, i, j, k) = Res(nw, i, j, k) - ( Cor(3) + Cen(3) ) * vol(i,j,k)

      !   Energy equation:  only centrifugal does work on w
      !   w . Coriolis = w . (-2 rho Omega x w) = 0  identically

      Res(np, i, j, k) = Res(np, i, j, k) - dot_product( w, Cen ) * vol(i,j,k)

    end do ; end do ; end do
    !$omp end do

  end subroutine RF_Source_Blk


  ! ---------------------------------------------------------------------------
  !> @brief Return the velocity of a lab-stationary wall in the rotating frame.
  !>
  !> A point fixed in the lab frame moves at  v_frame = Omega x (r - origin)
  !> in the lab frame.  In the rotating frame, that point has velocity
  !> w_wall = -v_frame.
  !>
  !> @param[in]  r_face   Cartesian position of the wall face centre [m]
  !> @return     w_wall   Relative velocity of the stationary wall [m/s]
  function RF_Wall_Velocity(r_face) result(w_wall)
    implicit none
    real(R8), intent(in) :: r_face(3)
    real(R8) :: w_wall(3)
    ! Local
    real(R8) :: r(3)   ! r_face - origin

    r = r_face - obj_rot%origin
    ! w_wall = -(Omega_vec x r)
    w_wall(1) = -( obj_rot%Omega_vec(2)*r(3) - obj_rot%Omega_vec(3)*r(2) )
    w_wall(2) = -( obj_rot%Omega_vec(3)*r(1) - obj_rot%Omega_vec(1)*r(3) )
    w_wall(3) = -( obj_rot%Omega_vec(1)*r(2) - obj_rot%Omega_vec(2)*r(1) )

  end function RF_Wall_Velocity


  ! ---------------------------------------------------------------------------
  !> @brief Return the gradient of the velocity of a lab-stationary wall in the
  !>        rotating frame, G(i,j) = d w_wall(i) / d x(j).
  !>
  !> w_wall = -(Omega x (r - origin)) is linear in r (RF_Wall_Velocity), so its
  !> gradient is the constant matrix -[Omega x]. The wall routines take from it
  !> the differences of the wall velocity along the wall.
  !>
  !> @return     G        Gradient of the relative velocity of the stationary wall [1/s]
  function RF_Wall_Velocity_Gradient() result(G)
    implicit none
    real(R8) :: G(3,3)

    G(1,:) = [  0.0_R8,                obj_rot%Omega_vec(3), -obj_rot%Omega_vec(2) ]
    G(2,:) = [ -obj_rot%Omega_vec(3),  0.0_R8,                obj_rot%Omega_vec(1) ]
    G(3,:) = [  obj_rot%Omega_vec(2), -obj_rot%Omega_vec(1),  0.0_R8               ]

  end function RF_Wall_Velocity_Gradient


  ! ---------------------------------------------------------------------------
  !> @brief Compute the centre of a block face as the average of its 4 corner nodes.
  !>

  subroutine RF_Face_Center(node, Im, Jm, Km, Fm, r_face)
    use MOSE_Base_Types_m, only: MOSE_vector_3D_type

    implicit none
    type(MOSE_vector_3D_type), intent(in) :: node(0:,0:,0:)
    integer,  intent(in)  :: Im, Jm, Km, Fm
    real(R8), intent(out) :: r_face(3)
    ! Local
    integer :: Fi, Fj, Fk, d

    ! Face node index (same logic as Face_Index in Lib_BC.f90)
    select case (Fm)
    case(1,2)
      Fi = Im - mod(Fm,2) ; Fj = Jm ; Fk = Km
    case(3,4)
      Fi = Im ; Fj = Jm - mod(Fm,2) ; Fk = Km
    case(5,6)
      Fi = Im ; Fj = Jm ; Fk = Km - mod(Fm,2)
    end select

    ! 4-node average for each Cartesian component
    do d = 1, 3
      select case (Fm)
      case(1,2)   ! i-face: nodes span (Fi, Fj-1:Fj, Fk-1:Fk)
        r_face(d) = 0.25_R8 * ( node(Fi,Fj-1,Fk-1)%c(d) + node(Fi,Fj,Fk-1)%c(d) &
                               + node(Fi,Fj-1,Fk  )%c(d) + node(Fi,Fj,Fk  )%c(d) )
      case(3,4)   ! j-face: nodes span (Fi-1:Fi, Fj, Fk-1:Fk)
        r_face(d) = 0.25_R8 * ( node(Fi-1,Fj,Fk-1)%c(d) + node(Fi,Fj,Fk-1)%c(d) &
                               + node(Fi-1,Fj,Fk  )%c(d) + node(Fi,Fj,Fk  )%c(d) )
      case(5,6)   ! k-face: nodes span (Fi-1:Fi, Fj-1:Fj, Fk)
        r_face(d) = 0.25_R8 * ( node(Fi-1,Fj-1,Fk)%c(d) + node(Fi,Fj-1,Fk)%c(d) &
                               + node(Fi-1,Fj  ,Fk)%c(d) + node(Fi,Fj  ,Fk)%c(d) )
      end select
    end do

  end subroutine RF_Face_Center


  ! ---------------------------------------------------------------------------
  !> @brief Convert inflow BC conditions from the absolute frame to the
  !>        rotating (relative) frame.
  !>
  !> The operator specifies conditions in the lab frame.  This routine
  !> converts them to equivalent conditions in the rotating frame so that
  !> BC_Subsonic_Inflow / BC_Supersonic_Inflow receive relative quantities.
  !>
  !> @param[in]     r_face         Face centre position [m]
  !> @param[in]     BC_Mach_abs    Absolute Mach number (>0)
  !> @param[in]     gamma          Ratio of specific heats at inlet
  !> @param[in]     Rgas           Specific gas constant at inlet [J/(kg K)]
  !> @param[inout]  T0_or_Tstat    In: abs total T or T_static; Out: rel total T or T_static
  !> @param[inout]  p0_or_pstat    In: abs total p or p_static; Out: rel total p or p_static
  !> @param[inout]  alpha          In: abs flow angle (yz-plane); Out: rel flow angle [rad]
  !> @param[inout]  beta           In: abs flow angle (elevation); Out: rel flow angle [rad]
  !> @param[out]    Mach_rel       Relative Mach number
  subroutine RF_Convert_BC_Inflow(Blk, Fm, Im, Jm, Km, BC_Mach_abs, gamma, Rgas, &
                                   T0_or_Tstat, p0_or_pstat, alpha, beta, Mach_rel)
    use MOSE_Advanced_Types_m
    implicit none
    type(MOSE_block_type), intent(inout) :: Blk
    integer,  intent(in)    :: Fm, Im, Jm, Km
    real(R8), intent(in)    :: BC_Mach_abs, gamma, Rgas
    real(R8), intent(inout) :: T0_or_Tstat, p0_or_pstat, alpha, beta
    real(R8), intent(out)   :: Mach_rel
    ! Local
    integer  :: Face_i, Face_j, Face_k
    real(R8) :: v_frame(3), r(3), r_fc(3)
    real(R8) :: T_stat, p_stat, a_stat, u_abs(3), w_rel(3), w_norm, cp

    ! Face node index (same convention as Face_Index in Lib_BC.f90)
    select case (Fm)
    case(1,2) ; Face_i = Im - mod(Fm,2) ; Face_j = Jm             ; Face_k = Km
    case(3,4) ; Face_i = Im             ; Face_j = Jm - mod(Fm,2) ; Face_k = Km
    case(5,6) ; Face_i = Im             ; Face_j = Jm             ; Face_k = Km - mod(Fm,2)
    end select

    ! Face centre: 4-node average of the face corner nodes
    select case ( Fm )
        case(1,2)   ! i-face: nodes at (Face_i, Face_j-1:Face_j, Face_k-1:Face_k)
          r_fc(1) = 0.25d0*( Blk%node(Face_i,Face_j-1,Face_k-1)%c(1) + Blk%node(Face_i,Face_j,Face_k-1)%c(1) &
                            + Blk%node(Face_i,Face_j-1,Face_k  )%c(1) + Blk%node(Face_i,Face_j,Face_k  )%c(1) )
          r_fc(2) = 0.25d0*( Blk%node(Face_i,Face_j-1,Face_k-1)%c(2) + Blk%node(Face_i,Face_j,Face_k-1)%c(2) &
                            + Blk%node(Face_i,Face_j-1,Face_k  )%c(2) + Blk%node(Face_i,Face_j,Face_k  )%c(2) )
          r_fc(3) = 0.25d0*( Blk%node(Face_i,Face_j-1,Face_k-1)%c(3) + Blk%node(Face_i,Face_j,Face_k-1)%c(3) &
                            + Blk%node(Face_i,Face_j-1,Face_k  )%c(3) + Blk%node(Face_i,Face_j,Face_k  )%c(3) )
        case(3,4)   ! j-face: nodes at (Face_i-1:Face_i, Face_j, Face_k-1:Face_k)
          r_fc(1) = 0.25d0*( Blk%node(Face_i-1,Face_j,Face_k-1)%c(1) + Blk%node(Face_i,Face_j,Face_k-1)%c(1) &
                            + Blk%node(Face_i-1,Face_j,Face_k  )%c(1) + Blk%node(Face_i,Face_j,Face_k  )%c(1) )
          r_fc(2) = 0.25d0*( Blk%node(Face_i-1,Face_j,Face_k-1)%c(2) + Blk%node(Face_i,Face_j,Face_k-1)%c(2) &
                            + Blk%node(Face_i-1,Face_j,Face_k  )%c(2) + Blk%node(Face_i,Face_j,Face_k  )%c(2) )
          r_fc(3) = 0.25d0*( Blk%node(Face_i-1,Face_j,Face_k-1)%c(3) + Blk%node(Face_i,Face_j,Face_k-1)%c(3) &
                            + Blk%node(Face_i-1,Face_j,Face_k  )%c(3) + Blk%node(Face_i,Face_j,Face_k  )%c(3) )
        case(5,6)   ! k-face: nodes at (Face_i-1:Face_i, Face_j-1:Face_j, Face_k)
          r_fc(1) = 0.25d0*( Blk%node(Face_i-1,Face_j-1,Face_k)%c(1) + Blk%node(Face_i,Face_j-1,Face_k)%c(1) &
                            + Blk%node(Face_i-1,Face_j,  Face_k)%c(1) + Blk%node(Face_i,Face_j,  Face_k)%c(1) )
          r_fc(2) = 0.25d0*( Blk%node(Face_i-1,Face_j-1,Face_k)%c(2) + Blk%node(Face_i,Face_j-1,Face_k)%c(2) &
                            + Blk%node(Face_i-1,Face_j,  Face_k)%c(2) + Blk%node(Face_i,Face_j,  Face_k)%c(2) )
          r_fc(3) = 0.25d0*( Blk%node(Face_i-1,Face_j-1,Face_k)%c(3) + Blk%node(Face_i,Face_j-1,Face_k)%c(3) &
                            + Blk%node(Face_i-1,Face_j,  Face_k)%c(3) + Blk%node(Face_i,Face_j,  Face_k)%c(3) )
    end select

    ! Frame velocity at face centre: v_frame = Omega_vec x (r_fc - origin)
    r = r_fc - obj_rot%origin
    v_frame(1) = obj_rot%Omega_vec(2)*r(3) - obj_rot%Omega_vec(3)*r(2)
    v_frame(2) = obj_rot%Omega_vec(3)*r(1) - obj_rot%Omega_vec(1)*r(3)
    v_frame(3) = obj_rot%Omega_vec(1)*r(2) - obj_rot%Omega_vec(2)*r(1)

    ! Static conditions (frame-invariant)
    if ( BC_Mach_abs > 1.0_R8 ) then
      ! Supersonic: input T0_or_Tstat = T_static, p0_or_pstat = p_static
      T_stat = T0_or_Tstat
      p_stat = p0_or_pstat
    else
      ! Subsonic: input T0_or_Tstat = T0_abs, p0_or_pstat = p0_abs
      T_stat = T0_or_Tstat / ( 1.0_R8 + 0.5_R8*(gamma-1.0_R8)*BC_Mach_abs**2 )
      p_stat = p0_or_pstat * ( T_stat / T0_or_Tstat )**( gamma/(gamma-1.0_R8) )
    end if

    ! Speed of sound (same in both frames)
    a_stat = sqrt( gamma * Rgas * T_stat )

    ! Absolute velocity vector from Mach and flow angles
    !   u = M*a * [cos(alpha)*cos(beta), sin(alpha)*cos(beta), sin(beta)]
    u_abs(1) = BC_Mach_abs * a_stat * cos(alpha) * cos(beta)
    u_abs(2) = BC_Mach_abs * a_stat * sin(alpha) * cos(beta)
    u_abs(3) = BC_Mach_abs * a_stat * sin(beta)

    ! Relative velocity: w = u_abs - v_frame
    w_rel  = u_abs - v_frame
    w_norm = norm2( w_rel )

    ! Relative Mach number and new flow angles
    Mach_rel = w_norm / a_stat
    alpha    = atan2( w_rel(2), w_rel(1) )
    beta     = atan2( w_rel(3), sqrt(w_rel(1)**2 + w_rel(2)**2) )

    if ( BC_Mach_abs > 1.0_R8 ) then
      ! T_static and p_static unchanged (frame-invariant)
      ! Mach_rel and angles already updated above
    else
      ! Relative total conditions from relative velocity
      cp          = gamma * Rgas / ( gamma - 1.0_R8 )
      T0_or_Tstat = T_stat + 0.5_R8 * w_norm**2 / cp
      p0_or_pstat = p_stat * ( T0_or_Tstat / T_stat )**( gamma/(gamma-1.0_R8) )
    end if

  end subroutine RF_Convert_BC_Inflow


  ! ---------------------------------------------------------------------------
  !> @brief Return .true. if the wall patch (block b, face direction f) is
  !>        stationary in the lab frame (casing/hub).
  !>
  !> Called from Mod_BC.f90 for type-5/6 wall BCs when obj_rot%enabled is active.
  !> Patches listed in obj_rot%stationary_face receive w_wall = -(Omega x r);
  !> all other patches (blades) use the standard w_wall = 0.
  logical function RF_Is_Stationary_Face(b, f)
    implicit none
    integer, intent(in) :: b, f
    integer :: k

    RF_Is_Stationary_Face = .false.
    if ( .not. allocated(obj_rot%stationary_face) ) return
    do k = 1, size(obj_rot%stationary_face, 2)
      if ( obj_rot%stationary_face(1,k) == b .and. &
           obj_rot%stationary_face(2,k) == f ) then
        RF_Is_Stationary_Face = .true.
        return
      end if
    end do

  end function RF_Is_Stationary_Face


  !> At set-up, once bc.txt is read: every stationary-face-<k> = <block> <face> must name a face of the mesh with walls 301
  !> or 302, the only boundary conditions that take the velocity of a wall at rest in the laboratory, and with no record
  !> that would take it in part. The records fall in three classes by the points that read the stationary flag
  !> (RF_Is_Stationary_Face): the walls 301 and 302 read it everywhere (inviscid and viscous flux, ghost cells, wall output,
  !> torque); the types 0, 101, 102, 200, 201, 400, 407, 410 and 501 never read it, so their boundary condition is the
  !> same with or without the key (a face of a casing that is wall in part and connection in part); every other type reads
  !> it in part, in the inviscid flux of BC_Symmetry_Eul, which 103, 104 and 300 call always and 401-406, 408, 420 and
  !> 502-506 as a fallback (103 and 104 also in the ghost cells), so the face would be at rest in part only: that stops the
  !> run. A face with no wall 301 or 302, or with no record of the mesh, has no wall to put at rest: that stops the run too.
  !> A new type that never reads the flag must be added to the types skipped here; if it is not, it stops the run as one
  !> that reads it in part.
  subroutine Check_Stationary_Faces ( domain )
    use MOSE_Advanced_Types_m
    use MOSE_Mod_MPI, only: mpi_stop_all
    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    ! Local
    integer :: k, l, b, f, nrec, nwall
    character(len=256) :: msg

    if ( .not. obj_rot%enabled ) return
    if ( .not. allocated(obj_rot%stationary_face) ) return
    do k = 1, size(obj_rot%stationary_face, 2)
      b = obj_rot%stationary_face(1,k)
      f = obj_rot%stationary_face(2,k)
      nrec = 0
      nwall = 0
      do l = 1, domain % nbound
        if ( domain % bc(l) % b /= b .or. domain % bc(l) % f /= f ) cycle
        nrec = nrec + 1
        select case ( domain % bc(l) % type )
          case (301, 302)
            nwall = nwall + 1
          case (0, 101, 102, 200, 201, 400, 407, 410, 501)
            ! never reads the stationary flag
          case default
            write(msg,'(A,I0,A,I0,A,I0,A,I0,A,3(1X,I0),A)') '[ERROR] Rotating frame: stationary-face-', k, &
              ' covers a record of type ', domain % bc(l) % type, ' (block ', b, ', face ', f, ', cell', &
              domain % bc(l) % i, domain % bc(l) % j, domain % bc(l) % k, '), which reads the stationary flag in part:'// &
              ' the face would be at rest in part only'
            call mpi_stop_all ( trim(msg) )
        end select
      end do
      if ( nrec == 0 ) then
        write(msg,'(A,I0,A,I0,A,I0,A)') '[ERROR] Rotating frame: stationary-face-', k, ' names block ', b, ', face ', f, &
          ', which has no record in bc.txt: it is no wall of the mesh'
        call mpi_stop_all ( trim(msg) )
      else if ( nwall == 0 ) then
        write(msg,'(A,I0,A,I0,A,I0,A)') '[ERROR] Rotating frame: stationary-face-', k, ' names block ', b, ', face ', f, &
          ', which has no wall 301 or 302'
        call mpi_stop_all ( trim(msg) )
      end if
    end do

  end subroutine Check_Stationary_Faces


  ! ---------------------------------------------------------------------------
  !> @brief Estimate the pressure torque on the rotating wall surfaces.
  !>
  !> Loops over every BC entry that is a wall face (types 5,6,8-10,12,13) and
  !> is NOT listed in obj_rot%stationary_face (i.e., the rotating blade/helix
  !> surface).  The pressure force on each face is
  !>
  !>   F_wall = p * (outward-from-fluid unit normal) * area
  !>
  !> and the axial torque contribution is
  !>
  !>   dT = axis . ( (r_face - origin) x F_wall )
  !>
  !> Only pressure contributions are included; viscous shear is neglected
  !> (adequate for a first estimate on a turbine/propeller profile).
  !>
  !> Results are written to OUTPUT/torque.dat at each call, at the same
  !> frequency as the residual history (controlled by the caller).
  subroutine RF_Torque_Walls(domain, iter, time)
    use MOSE_Advanced_Types_m
    use MOSE_Global_m, only: np
    use MOSE_Lib_BC_Fluxes, only: Is_Wall
    use MOSE_Mod_MPI, only: is_local_block, mpi_is_root, mpi_reduce_sum_r8_array
    use MOSE_Config_Types_m, only: obj_sim_param

    implicit none
    type(MOSE_domain_type), intent(in) :: domain
    integer,  intent(in) :: iter
    real(R8), intent(in) :: time
    ! Local
    logical,  save :: first_call  = .true.
    logical  :: exists
    integer  :: ios
    integer  :: i, b, Bm, Im, Jm, Km, Fm, Dir, Fi, Fj, Fk
    real(R8) :: r_face(3), r_rel(3), F_wall(3), torque_vec(3)
    real(R8) :: T_axial, p_face, sign_fm
    real(R8) :: N_face(3), A_face
    real(R8) :: T_block(domain%nb)   ! torque of the walls of each block

    T_block = 0.0_R8

    do i = 1, domain%nbound

      ! Skip non-wall BC types
      if ( .not. Is_Wall(domain%bc(i)%type) ) cycle

      Bm = domain%bc(i)%b

      ! Skip blocks not owned by this rank
      if (.not. is_local_block(Bm)) cycle

      Fm = domain%bc(i)%f

      ! Skip faces that are stationary in the lab frame (casing / hub shroud)
      if ( RF_Is_Stationary_Face(Bm, Fm) ) cycle

      Im = domain%bc(i)%i
      Jm = domain%bc(i)%j
      Km = domain%bc(i)%k

      ! Direction index: 1 for i-faces (Fm=1,2), 2 for j-faces (3,4), 3 for k-faces (5,6)
      Dir = (Fm + 1) / 2

      ! Index of the boundary face in the precomputed metrics arrays
      select case (Fm)
      case (1,2) ; Fi = Im - mod(Fm,2) ; Fj = Jm             ; Fk = Km
      case (3,4) ; Fi = Im             ; Fj = Jm - mod(Fm,2) ; Fk = Km
      case (5,6) ; Fi = Im             ; Fj = Jm             ; Fk = Km - mod(Fm,2)
      end select

      ! Unit normal and area from precomputed face metrics.
      ! dir(d)%f%N always points in the direction of increasing index d.
      N_face = domain%blk(Bm)%dir(Dir)%f(Fi,Fj,Fk)%N
      A_face = domain%blk(Bm)%dir(Dir)%f(Fi,Fj,Fk)%A

      ! Outward-from-fluid sign:  -1 for min faces (Fm odd), +1 for max faces (Fm even)
      sign_fm = real(1 - 2 * mod(Fm, 2), R8)

      ! Pressure at the interior cell adjacent to the wall (zero-order extrapolation)
      p_face = domain%blk(Bm)%P(np, Im, Jm, Km)

      ! Face centre position (4-node average of corner nodes)
      call RF_Face_Center(domain%blk(Bm)%node, Im, Jm, Km, Fm, r_face)

      ! Pressure force on the wall from the fluid:
      !   F_wall = p * (outward-from-fluid normal) * A = p * sign_fm * N * A
      F_wall = p_face * sign_fm * N_face * A_face

      ! Torque contribution about the rotation axis origin:
      !   dT_axial = axis . ( (r_face - origin) x F_wall )
      r_rel        = r_face - obj_rot%origin
      torque_vec(1) = r_rel(2)*F_wall(3) - r_rel(3)*F_wall(2)
      torque_vec(2) = r_rel(3)*F_wall(1) - r_rel(1)*F_wall(3)
      torque_vec(3) = r_rel(1)*F_wall(2) - r_rel(2)*F_wall(1)
      T_block(Bm) = T_block(Bm) + dot_product(obj_rot%axis, torque_vec)

    end do

    ! The sum in a fixed order, the same for any number of ranks: the walls of each block in the order of their records, then
    ! the blocks in turn on the root; each entry of T_block comes from the one rank that holds the block, so its sum over the
    ! ranks is exact (blocking collective)
    call mpi_reduce_sum_r8_array(T_block, domain%nb)
    T_axial = 0.0_R8
    do b = 1, domain%nb
      T_axial = T_axial + T_block(b)
    end do

    ! Only root writes the output
    if (mpi_is_root) then
      if (first_call) then
        ! A restart goes on after the rows of the run it continues, as residual-history.dat and
        ! the probe files (Wrap_Setup first drops the rows written after the solution it reads);
        ! a new run, or a restart without the file, starts it with its header
        inquire(file='OUTPUT/torque.dat', exist=exists)
        if (obj_sim_param%newrun .or. .not. exists) then
          open(newunit=unit_torque, file='OUTPUT/torque.dat', &
               status='replace', form='formatted')
          write(unit_torque, '(A)', iostat=ios) &
            '#        iter              time   torque_axial (pressure, non-dim)' // &
            '         power (T*omega, non-dim)'
          call Rows_Start ( torque_rows, 'OUTPUT/torque.dat', fresh=.true. )
          call Row_Done ( torque_rows, unit_torque, 'OUTPUT/torque.dat', ios )
        else
          open(newunit=unit_torque, file='OUTPUT/torque.dat', &
               status='old', position='append', form='formatted')
          call Rows_Start ( torque_rows, 'OUTPUT/torque.dat', fresh=.false. )
        end if
        torque_open = .true.
        first_call = .false.
      end if

      write(unit_torque, '(I9,3E20.10)', iostat=ios) iter, time, T_axial, T_axial * obj_rot%omega
      call Row_Done ( torque_rows, unit_torque, 'OUTPUT/torque.dat', ios )
    end if

  end subroutine RF_Torque_Walls


  !> Close OUTPUT/torque.dat at the end of the run, on the root that opened it, before the ranks
  !> finalize MPI: a unit left open is closed by the Fortran run-time library only when the process
  !> ends, after MPI_FINALIZE. Every row is already in the file (RF_Torque_Walls flushes it).
  subroutine RF_Close_Torque_File()
    implicit none

    if (torque_open) then
      call Rows_Close ( torque_rows, unit_torque, 'OUTPUT/torque.dat' )
      torque_open = .false.
    end if

  end subroutine RF_Close_Torque_File


end module MOSE_Lib_RotatingFrame
