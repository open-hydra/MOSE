!> Unit check of the position of a whole cell on a cut-overlap mesh, Cell_Centroid24 (MOSE_Lib_Cut): the centroid and the
!> volume of the cell bounded by its faces split into four triangles about the mean of their four nodes, the 24 tetrahedra
!> between those triangles and the mean of the eight nodes, which the preprocessor of the cut writes for the cells it
!> lists whole and the gradients of the cut take for every other cell.
!>   1. The four pinned cells of the preprocessor (cube, sheared, wedge, warped; nodes as it writes them): centroid within
!>      2e-13 h per component and volume within 5e-14 V of the exact values from the binary64 nodes (h = V^(1/3); 100 times
!>      the worst of four evaluation orders in double precision), in the order of Compute_Metric_Tensor and with the nodes
!>      mirrored along i (a left-handed cell: the same centroid and volume). The exact values are the rational sums of
!>      test/unit/cell_centroid_exact.py, which prints the data block below.
!>   2. The volume of Compute_Metric_Tensor (the integral of det J of the trilinear cell) is that volume, within 5e-14 V.
!>   3. Controls: the mean of the eight nodes misses the sheared and the wedge pins, the trilinear centroid (int x det J / V,
!>      two-point Gauss in each direction, exact for its integrand of degree 3) misses the warped one, each by more than the
!>      tolerance of 1.: the check tells the 24-tetrahedron centroid from both.
program cell_centroid_check
  use iso_fortran_env,   only: R8 => real64
  use MOSE_Base_Types_m, only: MOSE_vector_3D_type, MOSE_tensor_3D_type
  use MOSE_Lib_Metrics,  only: Compute_Metric_Tensor
  use MOSE_Lib_Cut,      only: Cell_Centroid24
  implicit none
  integer,  parameter :: ncell = 4
  real(R8), parameter :: tol_x = 2.0e-13_R8, tol_v = 5.0e-14_R8
  character(len=16)   :: names(ncell)
  real(R8) :: nodes(3,8,ncell), x24(3,ncell), v24(ncell), nm(3,8), x(3), v, h, ex, ev, vol, xm(3), xt(3)
  type(MOSE_vector_3D_type) :: nd(8), dl
  type(MOSE_tensor_3D_type) :: m
  integer  :: c, k, a, b, q, nfail
  logical  :: ok

  ! ---- data printed by test/unit/cell_centroid_exact.py
  names(1) = 'cube'
  nodes(:,1,1) = [ 0.0_R8, 0.0_R8, 0.0_R8 ]
  nodes(:,2,1) = [ 0.0_R8, 0.0_R8, 1.0_R8 ]
  nodes(:,3,1) = [ 0.0_R8, 1.0_R8, 0.0_R8 ]
  nodes(:,4,1) = [ 0.0_R8, 1.0_R8, 1.0_R8 ]
  nodes(:,5,1) = [ 1.0_R8, 0.0_R8, 0.0_R8 ]
  nodes(:,6,1) = [ 1.0_R8, 0.0_R8, 1.0_R8 ]
  nodes(:,7,1) = [ 1.0_R8, 1.0_R8, 0.0_R8 ]
  nodes(:,8,1) = [ 1.0_R8, 1.0_R8, 1.0_R8 ]
  x24(:,1) = [ 5.000000000000000000000000e-1_R8, 5.000000000000000000000000e-1_R8, 5.000000000000000000000000e-1_R8 ]
  v24(1) = 1.000000000000000000000000e+0_R8
  names(2) = 'sheared'
  nodes(:,1,2) = [ 0.0_R8, 0.0_R8, 0.0_R8 ]
  nodes(:,2,2) = [ 0.25_R8, 0.0_R8, 1.0_R8 ]
  nodes(:,3,2) = [ 0.5_R8, 1.0_R8, 0.0_R8 ]
  nodes(:,4,2) = [ 0.75_R8, 1.0_R8, 1.0_R8 ]
  nodes(:,5,2) = [ 1.0_R8, 0.0_R8, 0.0_R8 ]
  nodes(:,6,2) = [ 1.0_R8, 0.0_R8, 1.0_R8 ]
  nodes(:,7,2) = [ 1.0_R8, 1.0_R8, 0.0_R8 ]
  nodes(:,8,2) = [ 1.0_R8, 1.0_R8, 1.0_R8 ]
  x24(:,2) = [ 6.666666666666666666666667e-1_R8, 4.333333333333333333333333e-1_R8, 4.666666666666666666666667e-1_R8 ]
  v24(2) = 6.250000000000000000000000e-1_R8
  names(3) = 'wedge'
  nodes(:,1,3) = [ 0.0_R8, 0.9990482215818578_R8, -0.043619387365336_R8 ]
  nodes(:,2,3) = [ 0.0_R8, 0.9990482215818578_R8, 0.043619387365336_R8 ]
  nodes(:,3,3) = [ 0.0_R8, 1.9980964431637156_R8, -0.087238774730672_R8 ]
  nodes(:,4,3) = [ 0.0_R8, 1.9980964431637156_R8, 0.087238774730672_R8 ]
  nodes(:,5,3) = [ 1.0_R8, 0.9990482215818578_R8, -0.043619387365336_R8 ]
  nodes(:,6,3) = [ 1.0_R8, 0.9990482215818578_R8, 0.043619387365336_R8 ]
  nodes(:,7,3) = [ 1.0_R8, 1.9980964431637156_R8, -0.087238774730672_R8 ]
  nodes(:,8,3) = [ 1.0_R8, 1.9980964431637156_R8, 0.087238774730672_R8 ]
  x24(:,3) = [ 5.000000000000000000000000e-1_R8, 1.554075011349556575031746e+0_R8, 0.0_R8 ]
  v24(3) = 1.307336141214872659322279e-1_R8
  names(4) = 'warped'
  nodes(:,1,4) = [ 0.0_R8, 0.0_R8, 0.0_R8 ]
  nodes(:,2,4) = [ 0.0_R8, 0.0_R8, 1.0_R8 ]
  nodes(:,3,4) = [ 0.0_R8, 1.0_R8, 0.0_R8 ]
  nodes(:,4,4) = [ 0.0_R8, 1.0_R8, 1.0_R8 ]
  nodes(:,5,4) = [ 1.0_R8, 0.0_R8, 0.0_R8 ]
  nodes(:,6,4) = [ 1.0_R8, 0.0_R8, 1.0_R8 ]
  nodes(:,7,4) = [ 1.0_R8, 1.0_R8, 0.0_R8 ]
  nodes(:,8,4) = [ 1.0_R8, 1.0_R8, 1.5_R8 ]
  x24(:,4) = [ 5.185185185185185185185185e-1_R8, 5.185185185185185185185185e-1_R8, 5.682870370370370370370370e-1_R8 ]
  v24(4) = 1.125000000000000000000000e+0_R8
  ! ---- end of the data

  nfail = 0
  do c = 1, ncell
    h = v24(c)**(1.0_R8/3.0_R8)
    ! 1. the centroid and the volume, nodes in the order of Compute_Metric_Tensor, then mirrored along i
    call Cell_Centroid24 ( nodes(:,:,c), x, v )
    call Report ( 'centroid', x, v )
    do a = 0, 1
      do b = 0, 1
        do q = 0, 1
          nm(:, 1 + 4*a + 2*b + q) = nodes(:, 1 + 4*(1-a) + 2*b + q, c)
        end do
      end do
    end do
    call Cell_Centroid24 ( nm, x, v )
    call Report ( 'centroid, nodes mirrored along i', x, v )
    ! 2. the volume of Compute_Metric_Tensor
    do k = 1, 8
      nd(k) % c = nodes(:,k,c)
    end do
    call Compute_Metric_Tensor ( nd(1), nd(2), nd(3), nd(4), nd(5), nd(6), nd(7), nd(8), m, dl, vol )
    ev = abs ( vol - v24(c) ) / v24(c)
    ok = ev <= tol_v
    if ( .not. ok ) nfail = nfail + 1
    write(*,'(1X,A8,A,T52,A,ES9.2,2A)') names(c), ': volume of Compute_Metric_Tensor', '|V - V24|/V', ev, '  ', &
      merge('ok    ', 'FAILED', ok)
    ! 3. controls: each must miss the pin
    xm = sum ( nodes(:,:,c), dim = 2 ) / 8.0_R8
    ex = maxval ( abs ( xm - x24(:,c) ) ) / h
    if ( c == 2 .or. c == 3 ) then
      ok = ex > tol_x
      if ( .not. ok ) nfail = nfail + 1
      write(*,'(1X,A8,A,T52,A,ES9.2,2A)') names(c), ': control, the node mean misses', 'max|x - x24|/h', ex, '  ', &
        merge('ok    ', 'FAILED', ok)
    end if
    if ( c == 4 ) then
      xt = Trilinear_Centroid ( nodes(:,:,c) )
      ex = maxval ( abs ( xt - x24(:,c) ) ) / h
      ok = ex > tol_x
      if ( .not. ok ) nfail = nfail + 1
      write(*,'(1X,A8,A,T52,A,ES9.2,2A)') names(c), ': control, the trilinear centroid misses', 'max|x - x24|/h', ex, &
        '  ', merge('ok    ', 'FAILED', ok)
    end if
  end do

  if ( nfail == 0 ) then
    write(*,'(A)') 'CellCentroid: all checks passed'
  else
    write(*,'(A,I0,A)') 'CellCentroid: FAILED (', nfail, ' checks)'
    error stop 1
  end if

contains

  subroutine Report ( what, xc, vc )
    character(len=*), intent(in) :: what
    real(R8), intent(in) :: xc(3), vc
    ex = maxval ( abs ( xc - x24(:,c) ) ) / h
    ev = abs ( vc - v24(c) ) / v24(c)
    ok = ex <= tol_x .and. ev <= tol_v
    if ( .not. ok ) nfail = nfail + 1
    write(*,'(1X,A8,2A,T52,A,ES9.2,A,ES9.2,2A)') names(c), ': ', what, 'max|x - x24|/h', ex, ', |V - V24|/V', ev, '  ', &
      merge('ok    ', 'FAILED', ok)
  end subroutine Report

  !> int x det J / int det J of the trilinear map of the nodes, two-point Gauss-Legendre in each direction
  function Trilinear_Centroid ( N ) result ( xc )
    real(R8), intent(in) :: N(3,8)
    real(R8) :: xc(3), g(2), u(3), J(3,3), xp(3), w, vs, ms(3), f(0:1,3), df(0:1,3)
    integer  :: p1, p2, p3, a1, a2, a3, nn
    g = [ 0.5_R8 - 0.5_R8 / sqrt(3.0_R8), 0.5_R8 + 0.5_R8 / sqrt(3.0_R8) ]
    vs = 0.0_R8
    ms = 0.0_R8
    do p1 = 1, 2
      do p2 = 1, 2
        do p3 = 1, 2
          u = [ g(p1), g(p2), g(p3) ]
          f(0,:) = 1.0_R8 - u
          f(1,:) = u
          df(0,:) = -1.0_R8
          df(1,:) = 1.0_R8
          xp = 0.0_R8
          J = 0.0_R8
          do a1 = 0, 1
            do a2 = 0, 1
              do a3 = 0, 1
                nn = 1 + 4*a1 + 2*a2 + a3
                xp = xp + f(a1,1) * f(a2,2) * f(a3,3) * N(:,nn)
                J(:,1) = J(:,1) + df(a1,1) * f(a2,2) * f(a3,3) * N(:,nn)
                J(:,2) = J(:,2) + f(a1,1) * df(a2,2) * f(a3,3) * N(:,nn)
                J(:,3) = J(:,3) + f(a1,1) * f(a2,2) * df(a3,3) * N(:,nn)
              end do
            end do
          end do
          w = abs ( J(1,1)*(J(2,2)*J(3,3) - J(2,3)*J(3,2)) - J(1,2)*(J(2,1)*J(3,3) - J(2,3)*J(3,1)) &
                  + J(1,3)*(J(2,1)*J(3,2) - J(2,2)*J(3,1)) ) / 8.0_R8
          vs = vs + w
          ms = ms + w * xp
        end do
      end do
    end do
    xc = ms / vs
  end function Trilinear_Centroid

end program cell_centroid_check
