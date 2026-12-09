!> Unit check of the flux of the exact Riemann solver (riemann-solver = exact, riemann_exact of
!> MOSE_Lib_Riemann_Godunov) where the two sides have a tangential velocity, on two species of constant cp (gamma 1.4
!> and 1.3) mixed in other proportions on each side:
!>   1. Against the Euler flux of the exact solution of the Riemann problem at the face (x/t = 0), computed here apart
!>      (Toro, Riemann Solvers and Numerical Methods for Fluid Dynamics, 3rd ed., sec. 4.3-4.5: Newton on p* to
!>      round-off, a gamma for each side), on ten problems: the face state is, on each side of the contact, the state of
!>      the side (its wave a shock or a rarefaction, moving away from the face), the star state behind a shock and
!>      behind a rarefaction, and the sonic point of a rarefaction. The program requires each problem to sample the
!>      branch it is written for. Faces normal to x, oblique in a plane and oblique in space; the tangential velocities
!>      of the two sides differ, and the face state takes that of its side of the contact. The flux of the face state
!>      (rho, u = u_n n + u_t, p, mass fractions):
!>        rho u_n,   rho u_n u + p n,   rho u_n (h + |u|^2 / 2),
!>      each within TOL_EXACT of its scale, rho (a + |u|) for the mass, p + rho |u| (a + |u|) for the momentum,
!>      rho (a + |u|) (h + |u|^2 / 2) for the energy. The solver stops its Newton iteration at |1 - p2/p3| < 1e-5,
!>      which bounds the error of its face state; the largest error measured is 2.6e-7 (behind the shocks).
!>   2. The tangential velocity W = (0, 150, -80) m/s added to both sides of the same problems, the faces normal to x:
!>      the solver iterates on the normal velocities alone, so the mass flux stays, the momentum flux takes F_r W and
!>      the energy flux F_m . W + F_r |W|^2 / 2 (F_r, F_m the mass and momentum fluxes without W), within TOL_SHIFT of
!>      the scales: round-off, 1.3e-16 at most measured.
!> An energy flux that takes the total enthalpy of the normal velocity alone misses rho u_n |u_t|^2 / 2: 2.7e-3 to
!> 3.3e-2 of the energy scale in part 1, 2.9e-3 to 4.6e-2 in part 2.
program exact_riemann_flux_check
  use iso_fortran_env, only: R8 => real64
  use MOSE_Global_m, only: nsc
  use MOSE_Config_Types_m, only: obj_riemann
  use MOSE_Mod_Riemann, only: Riemann, Assign_Riemann_Solver
  use FLINT_Lib_Thermodynamic, only: ns, Tmin, Tmax, wm_tab, Ri_tab, cp_tab, h_tab, s_tab, Runiv, &
                                     build_transposed_tables, f_Rtot, f_ss
  implicit none
  ! the stopping rule of the solver, 38 times the largest error measured in part 1; 76 times that of part 2
  real(R8), parameter :: TOL_EXACT = 1.0e-5_R8, TOL_SHIFT = 1.0e-14_R8
  real(R8), parameter :: W(2) = [28.0134_R8, 44.0095_R8], gam(2) = [1.4_R8, 1.3_R8]
  ! problems of Toro's units (rho, u_n, p of the left and the right side) scaled to 1e5 Pa and 1 kg/m3: velocities
  ! times sqrt(1e5); each is written for a branch of the left side, its mirror image (sides swapped, u_n reversed) for
  ! the same branch of the right side
  integer, parameter :: nprob = 5
  real(R8), parameter :: prob(6,nprob) = reshape([ &
    1.0_R8, 0.0_R8,  1.0_R8, 0.125_R8, 0.0_R8,  0.1_R8, &   ! star state behind a rarefaction (Sod)
    1.0_R8, 0.75_R8, 1.0_R8, 0.125_R8, 0.0_R8,  0.1_R8, &   ! sonic point of a rarefaction
    1.0_R8, 2.5_R8,  1.0_R8, 0.5_R8,   2.5_R8,  0.5_R8, &   ! state of the side, rarefaction moving away
    1.0_R8, 1.0_R8,  1.0_R8, 1.0_R8,  -0.5_R8,  1.0_R8, &   ! star state behind a shock
    1.0_R8, 3.0_R8,  1.0_R8, 1.0_R8,   2.0_R8,  1.0_R8],&   ! state of the side, shock moving away
    [6, nprob])
  character(len=4), parameter :: branch(nprob) = [character(len=4) :: '*r', 'fan', 'r', '*s', 's']
  real(R8), parameter :: vscale = sqrt(1.0e5_R8), pscale = 1.0e5_R8
  ! tangential velocities (m/s, along the two tangents t1, t2 of the face) and mass fractions of the two sides
  real(R8), parameter :: tanL(2) = [120.0_R8, -60.0_R8], tanR(2) = [-90.0_R8, 200.0_R8]
  real(R8), parameter :: YL(2) = [1.0_R8, 0.0_R8], YR(2) = [0.3_R8, 0.7_R8]
  real(R8), parameter :: shift(3) = [0.0_R8, 150.0_R8, -80.0_R8]
  real(R8) :: normals(3,3), cp(2)
  real(R8) :: n(3), t1(3), t2(3), uL(3), uR(3), rL, rR, pL, pR, yA(2), yB(2)
  real(R8) :: F0(5), F1(5), Fx(5), sc(3), e1, e2, worst1, worst2, worst1E, worst2E
  character(len=5) :: label
  integer :: iT, ip, im, inrm
  logical :: ok

  ! Two species of constant cp: gamma = cp / (cp - R) at every temperature, h = cp T
  ns = 2; nsc = 2
  allocate(wm_tab(ns), Ri_tab(ns))
  wm_tab = W
  Ri_tab = Runiv / wm_tab
  cp = gam / (gam - 1.0_R8) * Ri_tab
  Tmin = 0; Tmax = 6000
  allocate(cp_tab(Tmin:Tmax, ns), h_tab(Tmin:Tmax, ns), s_tab(Tmin:Tmax, ns))
  do iT = Tmin, Tmax
    cp_tab(iT, :) = cp
    h_tab(iT, :) = cp * iT
  end do
  s_tab = 0.0_R8
  call build_transposed_tables()

  obj_riemann%Mco = 0.0_R8
  obj_riemann%description = 'exact'
  call Assign_Riemann_Solver()
  if (trim(obj_riemann%name) /= 'Exact Solver') then
    write(*,'(A)') ' FAIL: riemann-solver = exact gives '//trim(obj_riemann%name)
    error stop 1
  end if

  normals(:,1) = [1.0_R8, 0.0_R8, 0.0_R8]
  normals(:,2) = [0.6_R8, 0.8_R8, 0.0_R8]
  normals(:,3) = [2.0_R8, 3.0_R8, 6.0_R8] / 7.0_R8

  ok = .true.
  worst1 = 0; worst2 = 0; worst1E = 0; worst2E = 0
  write(*,'(A)') ' part 1: flux of the solver against the flux of the exact face state, errors over the scales'
  write(*,'(A)') '   problem  normal  branch    mass      momentum  energy'
  do ip = 1, nprob
    do im = 1, 2                                    ! 1: as written (left side sampled), 2: its mirror image
      do inrm = 1, 3
        n = normals(:,inrm)
        call tangents(n, t1, t2)
        call states(ip, im, n, t1, t2, [0.0_R8, 0.0_R8, 0.0_R8], rL, uL, pL, yA, rR, uR, pR, yB)
        call solver_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, F0)
        call exact_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, Fx, sc, label)
        if (trim(label) /= merge('L', 'R', im == 1)//trim(branch(ip))) then
          write(*,'(A,I0,A,I0,A)') ' FAIL: problem ', ip, ' (side ', im, ') samples '//trim(label)//', written for '// &
            merge('L', 'R', im == 1)//trim(branch(ip))
          ok = .false.
        end if
        e1 = max(abs(F0(1) - Fx(1)) / sc(1), maxval(abs(F0(2:4) - Fx(2:4))) / sc(2))
        e2 = abs(F0(5) - Fx(5)) / sc(3)
        write(*,'(3X,I2,A1,5X,I1,6X,A5,3ES10.2)') ip, merge(' ', 'm', im == 1), inrm, label, &
          abs(F0(1) - Fx(1)) / sc(1), maxval(abs(F0(2:4) - Fx(2:4))) / sc(2), e2
        worst1 = max(worst1, e1); worst1E = max(worst1E, e2)
      end do
    end do
  end do
  if (max(worst1, worst1E) > TOL_EXACT) ok = .false.
  write(*,'(A,ES9.2,A,ES9.2,A,ES9.2)') '   largest error: mass and momentum ', worst1, ', energy ', worst1E, &
    ', bound ', TOL_EXACT

  write(*,'(A)') ' part 2: W = (0, 150, -80) m/s added to both sides, faces normal to x, errors over the scales'
  write(*,'(A)') '   problem  mass      momentum  energy'
  n = normals(:,1)
  call tangents(n, t1, t2)
  do ip = 1, nprob
    do im = 1, 2
      call states(ip, im, n, t1, t2, [0.0_R8, 0.0_R8, 0.0_R8], rL, uL, pL, yA, rR, uR, pR, yB)
      call solver_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, F0)
      call states(ip, im, n, t1, t2, shift, rL, uL, pL, yA, rR, uR, pR, yB)
      call solver_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, F1)
      call exact_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, Fx, sc, label)
      ! the fluxes of the shifted problem expected from those without the shift
      Fx(1) = F0(1)
      Fx(2:4) = F0(2:4) + F0(1) * shift
      Fx(5) = F0(5) + dot_product(F0(2:4), shift) + 0.5_R8 * F0(1) * dot_product(shift, shift)
      e1 = max(abs(F1(1) - Fx(1)) / sc(1), maxval(abs(F1(2:4) - Fx(2:4))) / sc(2))
      e2 = abs(F1(5) - Fx(5)) / sc(3)
      write(*,'(3X,I2,A1,6X,3ES10.2)') ip, merge(' ', 'm', im == 1), abs(F1(1) - Fx(1)) / sc(1), &
        maxval(abs(F1(2:4) - Fx(2:4))) / sc(2), e2
      worst2 = max(worst2, e1); worst2E = max(worst2E, e2)
    end do
  end do
  if (max(worst2, worst2E) > TOL_SHIFT) ok = .false.
  write(*,'(A,ES9.2,A,ES9.2,A,ES9.2)') '   largest error: mass and momentum ', worst2, ', energy ', worst2E, &
    ', bound ', TOL_SHIFT

  if (.not. ok) then
    write(*,'(A)') ' FAIL: the exact solver is off the flux of the exact face state, or a tangential velocity added'// &
      ' to both sides changes its fluxes otherwise than by the Galilean shift (see the energy column: the kinetic'// &
      ' energy of the tangential velocity), or a problem does not sample its branch'
    error stop 1
  end if
  write(*,'(A)') ' PASS: the exact solver gives the flux of the exact face state on every branch, the tangential'// &
    ' velocity included, and shifts with a tangential velocity added to both sides'

contains

  !> Two unit tangents of the face of normal n
  subroutine tangents(n, t1, t2)
    real(R8), intent(in)  :: n(3)
    real(R8), intent(out) :: t1(3), t2(3)
    real(R8) :: e(3)
    e = [0.0_R8, 0.0_R8, 1.0_R8]
    if (abs(n(3)) > 0.5_R8) e = [1.0_R8, 0.0_R8, 0.0_R8]
    t1 = cross(n, e)
    t1 = t1 / norm2(t1)
    t2 = cross(n, t1)
  end subroutine tangents

  pure function cross(a, b) result(c)
    real(R8), intent(in) :: a(3), b(3)
    real(R8) :: c(3)
    c = [a(2)*b(3) - a(3)*b(2), a(3)*b(1) - a(1)*b(3), a(1)*b(2) - a(2)*b(1)]
  end function cross

  !> The two states of problem ip (im = 2: its mirror image) on the face of normal n and tangents t1, t2, plus the
  !> velocity s on both sides
  subroutine states(ip, im, n, t1, t2, s, rL, uL, pL, yA, rR, uR, pR, yB)
    integer, intent(in)   :: ip, im
    real(R8), intent(in)  :: n(3), t1(3), t2(3), s(3)
    real(R8), intent(out) :: rL, uL(3), pL, yA(2), rR, uR(3), pR, yB(2)
    real(R8) :: q(6)
    q = prob(:,ip)
    if (im == 2) q = [q(4), -q(5), q(6), q(1), -q(2), q(3)]
    rL = q(1); pL = q(3) * pscale
    rR = q(4); pR = q(6) * pscale
    uL = q(2) * vscale * n + tanL(1) * t1 + tanL(2) * t2 + s
    uR = q(5) * vscale * n + tanR(1) * t1 + tanR(2) * t2 + s
    yA = YL; yB = YR
    if (im == 2) then
      yA = YR; yB = YL
    end if
  end subroutine states

  !> Flux of the solver, as Convective_Flux calls it
  subroutine solver_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, F)
    real(R8), intent(in)  :: n(3), rL, uL(3), pL, yA(2), rR, uR(3), pR, yB(2)
    real(R8), intent(out) :: F(5)
    real(R8) :: dL(2), dR(2), aL, aR
    dL = rL * yA; dR = rR * yB
    aL = f_ss(dL, pL, rL, f_Rtot(dL))
    aR = f_ss(dR, pR, rR, f_Rtot(dR))
    call Riemann(dL, uL(1), uL(2), uL(3), pL, aL, rL, dR, uR(1), uR(2), uR(3), pR, aR, rR, 1.0_R8, 0.0_R8, 0.0_R8, &
                 n(1), n(2), n(3), F(1), F(2), F(3), F(4), F(5))
  end subroutine solver_flux

  !> Euler flux of the exact solution at x/t = 0 (Toro sec. 4.3-4.5, a gamma for each side), its scales and the branch
  !> it samples: L or R (side of the contact), then s or r (state of the side; its wave a shock or a rarefaction),
  !> *s or *r (star state behind a shock or a rarefaction), fan (sonic point)
  subroutine exact_flux(n, rL, uL, pL, yA, rR, uR, pR, yB, F, sc, label)
    real(R8), intent(in)  :: n(3), rL, uL(3), pL, yA(2), rR, uR(3), pR, yB(2)
    real(R8), intent(out) :: F(5), sc(3)
    character(len=5), intent(out) :: label
    real(R8) :: gL, gR, aL, aR, unL, unR, ps, us, fL, fR, dfL, dfR, dp, pn, r, un, p, g, a, q, sw, ast, Rm, cpm, h, u(3)
    real(R8) :: ut(3), y(2)
    integer :: it
    gL = sum(yA * cp) / (sum(yA * cp) - sum(yA * Ri_tab))
    gR = sum(yB * cp) / (sum(yB * cp) - sum(yB * Ri_tab))
    aL = sqrt(gL * pL / rL); aR = sqrt(gR * pR / rR)
    unL = dot_product(uL, n); unR = dot_product(uR, n)
    ! star pressure: Newton from the primitive-variable guess
    ps = max(1.0e-6_R8 * min(pL, pR), 0.5_R8 * (pL + pR) - 0.125_R8 * (unR - unL) * (rL + rR) * (aL + aR))
    do it = 1, 100
      call pfun(ps, rL, pL, aL, gL, fL, dfL)
      call pfun(ps, rR, pR, aR, gR, fR, dfR)
      dp = (fL + fR + unR - unL) / (dfL + dfR)
      pn = max(ps - dp, 1.0e-3_R8 * ps)
      if (abs(pn - ps) <= 4.0_R8 * epsilon(1.0_R8) * pn) then
        ps = pn
        exit
      end if
      ps = pn
    end do
    call pfun(ps, rL, pL, aL, gL, fL, dfL)
    call pfun(ps, rR, pR, aR, gR, fR, dfR)
    us = 0.5_R8 * (unL + unR) + 0.5_R8 * (fR - fL)
    ! sampling at x/t = 0
    if (us > 0.0_R8) then
      g = gL; ut = uL - unL * n; y = yA
      if (ps > pL) then
        q = sqrt((g + 1) / (2 * g) * ps / pL + (g - 1) / (2 * g))
        sw = unL - aL * q
        if (sw >= 0.0_R8) then
          r = rL; un = unL; p = pL; label = 'Ls'
        else
          r = rL * (ps / pL + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * ps / pL + 1); un = us; p = ps; label = 'L*s'
        end if
      else
        ast = aL * (ps / pL)**((g - 1) / (2 * g))
        if (unL - aL >= 0.0_R8) then
          r = rL; un = unL; p = pL; label = 'Lr'
        else if (us - ast < 0.0_R8) then
          r = rL * (ps / pL)**(1 / g); un = us; p = ps; label = 'L*r'
        else
          q = 2 / (g + 1) + (g - 1) / ((g + 1) * aL) * unL
          r = rL * q**(2 / (g - 1)); un = 2 / (g + 1) * (aL + (g - 1) / 2 * unL); p = pL * q**(2 * g / (g - 1))
          label = 'Lfan'
        end if
      end if
    else
      g = gR; ut = uR - unR * n; y = yB
      if (ps > pR) then
        q = sqrt((g + 1) / (2 * g) * ps / pR + (g - 1) / (2 * g))
        sw = unR + aR * q
        if (sw <= 0.0_R8) then
          r = rR; un = unR; p = pR; label = 'Rs'
        else
          r = rR * (ps / pR + (g - 1) / (g + 1)) / ((g - 1) / (g + 1) * ps / pR + 1); un = us; p = ps; label = 'R*s'
        end if
      else
        ast = aR * (ps / pR)**((g - 1) / (2 * g))
        if (unR + aR <= 0.0_R8) then
          r = rR; un = unR; p = pR; label = 'Rr'
        else if (us + ast > 0.0_R8) then
          r = rR * (ps / pR)**(1 / g); un = us; p = ps; label = 'R*r'
        else
          q = 2 / (g + 1) - (g - 1) / ((g + 1) * aR) * unR
          r = rR * q**(2 / (g - 1)); un = 2 / (g + 1) * (-aR + (g - 1) / 2 * unR); p = pR * q**(2 * g / (g - 1))
          label = 'Rfan'
        end if
      end if
    end if
    Rm = sum(y * Ri_tab); cpm = sum(y * cp)
    h = cpm * p / (r * Rm)
    a = sqrt(g * p / r)
    u = un * n + ut
    F(1) = r * un
    F(2:4) = F(1) * u + p * n
    F(5) = F(1) * (h + 0.5_R8 * dot_product(u, u))
    sc(1) = r * (a + norm2(u))
    sc(2) = p + r * norm2(u) * (a + norm2(u))
    sc(3) = sc(1) * (h + 0.5_R8 * dot_product(u, u))
  end subroutine exact_flux

  !> Pressure function of a side and its derivative (Toro eq. 4.6-4.7, 4.37)
  subroutine pfun(p, rk, pk, ak, g, f, df)
    real(R8), intent(in)  :: p, rk, pk, ak, g
    real(R8), intent(out) :: f, df
    real(R8) :: A, B
    if (p > pk) then
      A = 2 / ((g + 1) * rk); B = (g - 1) / (g + 1) * pk
      f = (p - pk) * sqrt(A / (p + B))
      df = sqrt(A / (p + B)) * (1 - 0.5_R8 * (p - pk) / (p + B))
    else
      f = 2 * ak / (g - 1) * ((p / pk)**((g - 1) / (2 * g)) - 1)
      df = 1 / (rk * ak) * (p / pk)**(-(g + 1) / (2 * g))
    end if
  end subroutine pfun

end program exact_riemann_flux_check
