!> Unit check of the species and energy fluxes of a viscous face (Compute_Diffusive_Flux, MOSE_Lib_Diffusive), laminar,
!> at rest, for mixtures of CH4, H2O, N2 and O2 of constant cp, with heats of formation:
!>   1. the mass fluxes sum to zero, within 1e-13 of the largest;
!>   2. the energy flux less the conduction is sum_s h_s J_s, with the mass fluxes J_s of the species equations, within
!>      1e-12 of sum_s |h_s J_s|; the conduction is the energy flux of the same face without gradients of Y;
!>   3. the same constant, 1e7 J/kg, added to the enthalpy of every species changes no flux (the mass fluxes sum to
!>      zero, so the reference state of the enthalpies does not matter), within 1e-12 of 1e7 sum_s |J_s|;
!>   4. the parts 1-3 are run with the table of the binary coefficients (Sc = 0), whose D_s differ and whose mass fluxes
!>      are corrected by a large amount, which the program requires (above 1 % of the largest flux), and with Sc = 0.7;
!>   5. two species, Sc = 0: J_1 = rho D_12 dY_1/dn, the exact law of a binary mixture, D_12 scaled by p_ref/p, within
!>      1e-12. The mixture rule with the numerator 1 - X_s and grad Y_s has this property, the one with 1 - Y_s has not.
program diffusive_flux_check
  use iso_fortran_env, only: R8 => real64
  use MOSE_Global_m, only: nsc, nu, nv, nw, np, nt, nrans, nprim, model
  use MOSE_Lib_Diffusive, only: Compute_Diffusive_Flux
  use MOSE_Lib_Fluid, only: Stress_Vector, Stress_Vector_Std
  use FLINT_Lib_Thermodynamic
  implicit none
  real(R8), parameter :: W(4)  = [16.043_R8, 18.015_R8, 28.014_R8, 31.998_R8]
  real(R8), parameter :: c(4)  = [3500.0_R8, 2100.0_R8, 1100.0_R8, 1000.0_R8]
  real(R8), parameter :: hf(4) = [-4.65e6_R8, -1.34e7_R8, 0.0_R8, 0.0_R8]
  real(R8), parameter :: mu(4) = [2.4e-5_R8, 2.8e-5_R8, 3.5e-5_R8, 4.1e-5_R8]
  real(R8), parameter :: lam(4) = [0.11_R8, 0.07_R8, 0.055_R8, 0.058_R8]
  real(R8), parameter :: dij(6) = [2.0e-4_R8, 1.6e-4_R8, 1.65e-4_R8, 1.9e-4_R8, 1.95e-4_R8, 1.4e-4_R8]
  real(R8), parameter :: p = 3.0e5_R8, T = 812.4_R8, area = 0.37_R8, shift = 1.0e7_R8
  real(R8), parameter :: normal(3) = [0.6_R8, 0.0_R8, 0.8_R8]
  integer :: nfail = 0

  Stress_Vector => Stress_Vector_Std
  call mixture(0.0_R8, 'table')
  call mixture(0.7_R8, 'Sc = 0.7')
  call binary()

  if (nfail > 0) then
    write(*,'(A,I0,A)') ' DiffusiveFlux: ', nfail, ' check(s) failed'
    stop 1
  end if
  write(*,'(A)') ' DiffusiveFlux: all checks passed'

contains

  !> The first n species; h0 is added to the enthalpy of each
  subroutine set_gas(n, h0)
    integer, intent(in)  :: n
    real(R8), intent(in) :: h0
    integer :: i, j
    ns = n; nsc = n; model = 1
    nu = n + 1; nv = n + 2; nw = n + 3; np = n + 4; nt = np + 1; nrans = 0; nprim = np
    Tmin = 0; Tmax = 3000
    if (allocated(wm_tab)) deallocate(wm_tab, Ri_tab, cp_tab, h_tab, mi_tab, k_tab, dij_tab, Mi_Mj_pow_m025, inv_sqrt8_1p)
    allocate(wm_tab(n), Ri_tab(n), Mi_Mj_pow_m025(n,n), inv_sqrt8_1p(n,n))
    allocate(cp_tab(Tmin:Tmax,n), h_tab(Tmin:Tmax,n), mi_tab(Tmin:Tmax,n), k_tab(Tmin:Tmax,n))
    allocate(dij_tab(Tmin:Tmax, n*(n-1)/2))
    wm_tab = W(1:n); Ri_tab = Runiv / wm_tab
    do j = 1, n
      do i = 1, n
        Mi_Mj_pow_m025(i,j) = (W(i) / W(j))**(-0.25_R8)
        inv_sqrt8_1p(i,j)   = 1.0_R8 / sqrt(8.0_R8 * (1.0_R8 + W(i) / W(j)))
      end do
      do i = Tmin, Tmax
        h_tab(i,j) = h0 + hf(j) + c(j) * i
      end do
      cp_tab(:,j) = c(j); mi_tab(:,j) = mu(j); k_tab(:,j) = lam(j)
    end do
    do j = 1, size(dij_tab, 2)
      dij_tab(:,j) = dij(j)
    end do
    dij_pref = 101325.0_R8
    call build_transposed_tables()
  end subroutine set_gas

  !> Flux of a face at rest with the mass fractions Y, their normal gradients gY and the normal gradient gT
  subroutine face_flux(n, Y, gY, gT, Sc, Flux)
    integer, intent(in)   :: n
    real(R8), intent(in)  :: Y(n), gY(n), gT, Sc
    real(R8), intent(out) :: Flux(n+4)
    real(R8) :: Prim(n+4), Grad(n+4,3)
    integer  :: d
    Prim = 0.0_R8; Grad = 0.0_R8
    Prim(1:n) = Y * p / (T * sum(Y * Ri_tab))
    Prim(np)  = p
    do d = 1, 3
      Grad(1:n,d) = gY * normal(d)
      Grad(np,d)  = gT * normal(d)
    end do
    call Compute_Diffusive_Flux(Prim, Grad, area, normal, 1.0_R8, 0.0_R8, Flux, Sc, 0.9_R8, 0.9_R8, 0.0_R8, .false.)
  end subroutine face_flux

  subroutine mixture(Sc, tag)
    real(R8), intent(in)         :: Sc
    character(len=*), intent(in) :: tag
    real(R8), parameter :: Y(4) = [0.12_R8, 0.05_R8, 0.66_R8, 0.17_R8], gY(4) = [80.0_R8, -40.0_R8, -63.0_R8, 23.0_R8]
    real(R8) :: F(8), F0(8), Fs(8), h(4), Dm(4), rho, raw
    call set_gas(4, 0.0_R8)
    call face_flux(4, Y, gY, -3.0e5_R8, Sc, F)
    call face_flux(4, Y, 0.0_R8 * gY, -3.0e5_R8, Sc, F0)
    h = hf + c * T
    call check(tag//': sum of the mass fluxes', abs(sum(F(1:4))) / maxval(abs(F(1:4))), 1.0e-13_R8)
    call check(tag//': energy flux - conduction = sum h J', abs(F(8) - F0(8) - sum(h * F(1:4))) / sum(abs(h * F(1:4))), &
               1.0e-12_R8)
    if (Sc <= 0.0_R8) then
      rho = p / (T * sum(Y * Ri_tab))
      call co_DS_expr(rho * Y, rho, [int(T), int(T) + 1], T - int(T), p, Dm)
      raw = abs(sum(Dm * gY)) / maxval(abs(Dm * gY))
      write(*,'(A,ES10.3)') '        sum of the uncorrected mass fluxes, over the largest: ', raw
      call check(tag//': 0.01 / sum of the uncorrected mass fluxes', 0.01_R8 / raw, 1.0_R8)
    end if
    call set_gas(4, shift)
    call face_flux(4, Y, gY, -3.0e5_R8, Sc, Fs)
    call check(tag//': fluxes with shifted enthalpies', maxval(abs(Fs - F)) / (shift * sum(abs(F(1:4)))), 1.0e-12_R8)
  end subroutine mixture

  subroutine binary()
    real(R8), parameter :: Y(2) = [0.3_R8, 0.7_R8], gY(2) = [50.0_R8, -50.0_R8]
    real(R8) :: F(6), J1
    call set_gas(2, 0.0_R8)
    call face_flux(2, Y, gY, 0.0_R8, 0.0_R8, F)
    J1 = area * p / (T * sum(Y * Ri_tab)) * dij(1) * dij_pref / p * gY(1)
    call check('two species: J_1 = rho D_12 dY_1/dn', abs(F(1) - J1) / abs(J1), 1.0e-12_R8)
  end subroutine binary

  subroutine check(what, err, tol)
    character(len=*), intent(in) :: what
    real(R8), intent(in)         :: err, tol
    logical :: ok
    ok = err <= tol   ! false for a NaN
    write(*,'(3A,ES10.3,A,ES8.1,A)') merge(' [ok  ] ', ' [FAIL] ', ok), what, ': ', err, ' (tol ', tol, ')'
    if (.not. ok) nfail = nfail + 1
  end subroutine check

end program diffusive_flux_check
