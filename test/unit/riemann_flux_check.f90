!> Unit check of the Riemann solvers (the pointer Riemann, riemann-solver), on the gas of test/common/Air with one
!> species of constant cp (W = 28.970418, cp = 1004.5 J/(kg K), the real FLINT functions on tables filled from the
!> definition), on the face of normal n = (3, 2, 1)/sqrt(14): the unit normal in part 1, as MOSE passes it; (6, 4, 2)
!> in part 2, which the Roe solvers scale to unit length.
!>
!> 1. Consistency, every solver of riemann-solver: two equal states give the physical flux F(q) . n, so that a uniform
!>    flow stays uniform. At rest and in the flow (60, -40, 20) m/s, at 65 degrees from the normal, with the shock
!>    sensor switch 0 and 1, riemann-options-Mco = 0.1, the reference velocity of the preconditioning (HLLC-PC) the speed
!>    of sound. The outputs are 1e300 before the call, so one the routine leaves unwritten fails. The low-Mach Roe solver
!>    read |u|^2 of its Roe state undefined, and the exact solver took the kinetic energy of the normal velocity alone
!>    in its energy flux: both broke this in the oblique flow.
!>
!> 2. The low-Mach Roe flux (LMRoe) against the flux of docs/theory/numerics/riemann/roe.md written here:
!>   F = (F_L + F_R)/2 - 1/2 sum_k |lambda_k| alpha_k r_k on the Roe-averaged state (rho~, u~, H~, a~^2 =
!>   (gamma - 1)(H~ - |u~|^2/2)), the jump of the normal velocity in the two acoustic strengths times
!>   phi = max(Mco, min(1, (|u~_n| + |u~_t|)/a~)), Mco = 0.1 (riemann-options-Mco). The cases:
!>   uniform  a uniform state moving along (60, 40, 20) m/s: F = F(q), the dissipation vanishes
!>   contact  density 1.2 | 0.6 kg/m3 at the same pressure and velocity, the gas crossing the face either way: the
!>            upwind flux F(q_L) or F(q_R) (Roe's flux resolves an isolated contact exactly); only the entropy wave
!>            is present, whose energy entry is |u~|^2/2
!>   fast-t   a jump in every variable, the tangential speed of the Roe state above a~ and the normal speed below
!>            Mco a~: phi = 1, the plain Roe flux
!>   low      a jump in every variable at (|u~_n| + |u~_t|)/a~ = 0.23: phi is that Mach number
!>   floor    a jump in every variable near rest, (|u~_n| + |u~_t|)/a~ below Mco: phi = Mco
!>
!> Each row of the flux is compared with the reference relative to the scale of its row, rho (|u| + a), p + rho |u|^2
!> and (E + p)(|u| + a) of the left state: within tol. A NaN output fails the comparison only in builds without fast
!> math (-ffast-math lets the compiler assume no NaN).
program riemann_flux_check
  use iso_fortran_env, only: R8 => real64
  use MOSE_Global_m, only: nsc
  use MOSE_Config_Types_m, only: obj_riemann
  use MOSE_Mod_Riemann, only: Riemann, Assign_Riemann_Solver
  use FLINT_Lib_Thermodynamic, only: ns, Tmin, Tmax, wm_tab, Ri_tab, cp_tab, h_tab, s_tab, Runiv, &
                                     build_transposed_tables, f_Rtot, f_ss
  implicit none
  integer, parameter :: ncase = 6, nsolver = 15
  character(len=12), parameter :: solvers(nsolver) = [character(len=12) :: 'AUSM+', 'AUSM+M', 'exact', 'HLLE', &
    'HLLC-PC', 'HLLC', 'HLLC+Chen', 'HLLC+Tramel', 'HLLE++', 'HLLC Rotated', 'LLF', 'SLAU', 'SLAU2', 'LMRoe', 'MiczekRoe']
  real(R8), parameter :: cp = 1004.5_R8, mco = 0.1_R8, tol = 1.0e-13_R8
  real(R8), parameter :: nrm(3) = [6.0_R8, 4.0_R8, 2.0_R8]
  character(len=10) :: names(ncase)
  real(R8) :: R, gam, n(3), sl(5), sr(5), fl(5), fr(5), ref(5), scale(5), err(5), worst
  integer :: c, iT, s, st, isw
  logical :: ok, ok1

  ! One species of constant cp
  ns = 1; nsc = 1
  allocate(wm_tab(ns), Ri_tab(ns))
  wm_tab = 28.970418_R8
  Ri_tab = Runiv / wm_tab
  R = Ri_tab(1)
  gam = cp / (cp - R)
  Tmin = 0; Tmax = 5000
  allocate(cp_tab(Tmin:Tmax, ns), h_tab(Tmin:Tmax, ns), s_tab(Tmin:Tmax, ns))
  do iT = Tmin, Tmax
    cp_tab(iT, 1) = cp
    h_tab(iT, 1) = cp * iT
  end do
  s_tab = 0.0_R8
  call build_transposed_tables()

  obj_riemann%Mco = mco
  n = nrm / norm2(nrm)
  ok = .true.

  ! 1. Consistency of every solver
  worst = 0.0_R8
  do s = 1, nsolver
    obj_riemann%description = solvers(s)
    call Assign_Riemann_Solver()
    ok1 = .true.
    do st = 1, 2
      sl = [1.2_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.0e5_R8]
      if (st == 2) sl(2:4) = [60.0_R8, -40.0_R8, 20.0_R8]
      call physical(sl, ref)
      do isw = 0, 1
        call solver_flux(sl, sl, real(isw, R8), fl)
        err = abs(fl - ref) / row_scale(sl)
        if (any(.not. (err <= tol))) ok1 = .false.
        worst = max(worst, maxval(err))
      end do
    end do
    write(*,'(1X,A12,A,A)') solvers(s), ': F(q, q) = F(q) at rest and in the oblique flow, switch 0 and 1', &
      merge('  ok  ', '  FAIL', ok1)
    ok = ok .and. ok1
  end do
  write(*,'(A,ES10.3,A,ES9.2,A)') ' consistency: largest |F - F(q)|/scale = ', worst, ' (tol ', tol, ')'

  ! 2. The low-Mach Roe flux against the documentation
  obj_riemann%description = 'LMRoe'
  call Assign_Riemann_Solver()

  names = [character(len=10) :: 'uniform', 'contact +', 'contact -', 'fast-t', 'low', 'floor']
  worst = 0.0_R8
  do c = 1, ncase
    ! states: rho, u, v, w, p
    select case (c)
    case (1)
      sl = [1.2_R8, 60.0_R8, 40.0_R8, 20.0_R8, 1.0e5_R8];  sr = sl
    case (2)
      sl = [1.2_R8, 60.0_R8, 40.0_R8, 20.0_R8, 1.0e5_R8];  sr = sl;  sr(1) = 0.6_R8
    case (3)
      sl = [1.2_R8, -60.0_R8, -40.0_R8, -20.0_R8, 1.0e5_R8];  sr = sl;  sr(1) = 0.6_R8
    case (4)
      ! tangential to n: (2, -3, 0) and (1, 2, -7) directions; normal speed 20 m/s, tangential about 420 m/s
      sl = [1.20_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.00e5_R8]
      sl(2:4) = 20.0_R8 * n + 110.0_R8 * [2.0_R8, -3.0_R8, 0.0_R8]
      sr = [1.15_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.97e5_R8]
      sr(2:4) = 24.0_R8 * n + 105.0_R8 * [2.0_R8, -3.0_R8, 0.0_R8] + 3.0_R8 * [1.0_R8, 2.0_R8, -7.0_R8]
    case (5)
      sl = [1.20_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.00e5_R8]
      sl(2:4) = 20.0_R8 * n + 16.0_R8 * [2.0_R8, -3.0_R8, 0.0_R8]
      sr = [1.17_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.99e5_R8]
      sr(2:4) = 26.0_R8 * n + 15.0_R8 * [2.0_R8, -3.0_R8, 0.0_R8] + 2.0_R8 * [1.0_R8, 2.0_R8, -7.0_R8]
    case (6)
      sl = [1.20_R8, 0.0_R8, 0.0_R8, 0.0_R8, 1.000e5_R8]
      sl(2:4) = 1.0_R8 * n + 1.0_R8 * [2.0_R8, -3.0_R8, 0.0_R8]
      sr = [1.19_R8, 0.0_R8, 0.0_R8, 0.0_R8, 0.999e5_R8]
      sr(2:4) = 2.0_R8 * n + 0.5_R8 * [1.0_R8, 2.0_R8, -7.0_R8]
    end select

    call lmroe(sl, sr, fl)
    call roe_reference(sl, sr, ref)
    if (c <= 3) then
      ! the uniform state and the contact: the physical flux of the state the gas comes from
      fr = ref
      if (dot_product(sl(2:4), n) >= 0.0_R8) then
        call physical(sl, ref)
      else
        call physical(sr, ref)
      end if
      ! the reference flux of the documentation agrees with it
      if (any(abs(fr - ref) > tol * row_scale(sl))) then
        write(*,'(A,A)') ' reference flux off the physical flux in case ', trim(names(c))
        ok = .false.
      end if
    end if
    scale = row_scale(sl)
    err = abs(fl - ref) / scale
    if (any(.not. (err <= tol))) ok = .false.
    worst = max(worst, maxval(err))
    write(*,'(1X,A10,A,F7.4,A,5ES10.2,A)') names(c), ': (|u_n| + |u_t|)/a = ', mach(sl, sr), ', |F - F_ref|/scale = ', &
      err, merge('  ok  ', '  FAIL', all(err <= tol))
  end do
  write(*,'(A,ES10.3,A,ES9.2,A)') ' largest |F - F_ref|/scale = ', worst, ' (tol ', tol, ')'

  if (.not. ok) then
    write(*,'(A)') ' FAIL: a solver does not keep a uniform flow, or the LMRoe flux differs from the documentation'
    error stop 1
  end if
  write(*,'(A)') ' PASS: every solver keeps a uniform flow; the LMRoe flux is the Roe flux with the low-Mach factor of the documentation'

contains

  !> The flux of the solver, its five outputs 1e300 before the call
  subroutine lmroe(a, b, f)
    real(R8), intent(in)  :: a(5), b(5)
    real(R8), intent(out) :: f(5)
    real(R8) :: d1(1), d2(1), c1, c2
    d1 = a(1); d2 = b(1)
    c1 = f_ss(d1, a(5), a(1), f_Rtot(d1))
    c2 = f_ss(d2, b(5), b(1), f_Rtot(d2))
    f = 1.0e300_R8
    call Riemann(d1, a(2), a(3), a(4), a(5), c1, a(1), d2, b(2), b(3), b(4), b(5), c2, b(1), 1.0_R8, 0.0_R8, 0.0_R8, &
                 nrm(1), nrm(2), nrm(3), f(1), f(2), f(3), f(4), f(5))
  end subroutine lmroe

  !> The flux of the solver in use on the unit normal n, as MOSE passes it, the sensor switch sw, the reference velocity
  !> of the preconditioning the speed of sound; its five outputs 1e300 before the call
  subroutine solver_flux(a, b, sw, f)
    real(R8), intent(in)  :: a(5), b(5), sw
    real(R8), intent(out) :: f(5)
    real(R8) :: d1(1), d2(1), c1, c2
    d1 = a(1); d2 = b(1)
    c1 = f_ss(d1, a(5), a(1), f_Rtot(d1))
    c2 = f_ss(d2, b(5), b(1), f_Rtot(d2))
    f = 1.0e300_R8
    call Riemann(d1, a(2), a(3), a(4), a(5), c1, a(1), d2, b(2), b(3), b(4), b(5), c2, b(1), sw, c1, c2, &
                 n(1), n(2), n(3), f(1), f(2), f(3), f(4), f(5))
  end subroutine solver_flux

  !> F(q) . n of a state (rho, u, v, w, p)
  subroutine physical(a, f)
    real(R8), intent(in)  :: a(5)
    real(R8), intent(out) :: f(5)
    real(R8) :: un
    un = dot_product(a(2:4), n)
    f(1) = a(1) * un
    f(2:4) = a(1) * un * a(2:4) + a(5) * n
    f(5) = a(1) * un * h0(a)
  end subroutine physical

  real(R8) function h0(a)
    real(R8), intent(in) :: a(5)
    h0 = cp * a(5) / (a(1) * R) + 0.5_R8 * dot_product(a(2:4), a(2:4))
  end function h0

  !> Roe's flux of the documentation, with the low-Mach factor phi on the jump of the normal velocity of the acoustic
  !> strengths
  subroutine roe_reference(a, b, f)
    real(R8), intent(in)  :: a(5), b(5)
    real(R8), intent(out) :: f(5)
    real(R8) :: fa(5), fb(5), wl, wr, rt, ut(3), ht, q2, at, unt, utt, phi, dr, dp, dun, dv(3), dvt(3)
    real(R8) :: a1, a4, a5, l1, l4, l5, d(5)
    call physical(a, fa)
    call physical(b, fb)
    wl = sqrt(a(1)); wr = sqrt(b(1))
    rt = wl * wr
    ut = (wl * a(2:4) + wr * b(2:4)) / (wl + wr)
    ht = (wl * h0(a) + wr * h0(b)) / (wl + wr)
    q2 = dot_product(ut, ut)
    at = sqrt((gam - 1.0_R8) * (ht - 0.5_R8 * q2))
    unt = dot_product(ut, n)
    utt = sqrt(max(0.0_R8, q2 - unt * unt))
    phi = max(mco, min(1.0_R8, (abs(unt) + utt) / at))
    dr = b(1) - a(1); dp = b(5) - a(5)
    dv = b(2:4) - a(2:4); dun = dot_product(dv, n); dvt = dv - dun * n
    a4 = dr - dp / at**2
    a1 = 0.5_R8 * (dp / at**2 - rt * phi * dun / at)
    a5 = 0.5_R8 * (dp / at**2 + rt * phi * dun / at)
    l1 = abs(unt - at); l4 = abs(unt); l5 = abs(unt + at)
    d(1) = l1 * a1 + l5 * a5 + l4 * a4
    d(2:4) = l1 * a1 * (ut - at * n) + l5 * a5 * (ut + at * n) + l4 * a4 * ut + l4 * rt * dvt
    d(5) = l1 * a1 * (ht - at * unt) + l5 * a5 * (ht + at * unt) + l4 * a4 * 0.5_R8 * q2 + l4 * rt * dot_product(ut, dvt)
    f = 0.5_R8 * (fa + fb) - 0.5_R8 * d
  end subroutine roe_reference

  !> (|u~_n| + |u~_t|)/a~ of the Roe state of two states, for the lines
  real(R8) function mach(a, b)
    real(R8), intent(in) :: a(5), b(5)
    real(R8) :: wl, wr, ut(3), ht, q2, unt
    wl = sqrt(a(1)); wr = sqrt(b(1))
    ut = (wl * a(2:4) + wr * b(2:4)) / (wl + wr)
    ht = (wl * h0(a) + wr * h0(b)) / (wl + wr)
    q2 = dot_product(ut, ut)
    unt = dot_product(ut, n)
    mach = (abs(unt) + sqrt(max(0.0_R8, q2 - unt * unt))) / sqrt((gam - 1.0_R8) * (ht - 0.5_R8 * q2))
  end function mach

  !> rho (|u| + a), p + rho |u|^2 (three times), (E + p)(|u| + a) of a state
  function row_scale(a) result(s)
    real(R8), intent(in) :: a(5)
    real(R8) :: s(5), um, c, e
    um = norm2(a(2:4))
    c = sqrt(gam * a(5) / a(1))
    e = a(5) / (gam - 1.0_R8) + 0.5_R8 * a(1) * um**2
    s(1) = a(1) * (um + c)
    s(2:4) = a(5) + a(1) * um**2
    s(5) = (e + a(5)) * (um + c)
  end function row_scale

end program riemann_flux_check
