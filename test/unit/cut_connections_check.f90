!> Unit check of Check_Connections (src/lib/numerics/space/Mod_Cut.f90), the set-up refusal of the connection records of
!> a cut-overlap mesh that reach its cut region.
!>
!> One block of 2 x 1 x 3 cells, the classes of its cells set by hand, one record at a time. On a 3-D mesh (ndir = 3) a
!> 200 face joins its cell to the cell next to the opposite k face of the block, and the record of face 6 computes the
!> flux of the pair once for both: a retired cell on one side only is refused with its own text, whichever side the
!> record stands on; a face that the cut file lists (FACES: a face of a cut cell that is not whole) with its own text;
!> any other cut, grouped or retired cell on either side is refused too. On a wedge (ndir = 2) a 200 face is the cell's
!> own image, and passes. A 201 record on a retired cell, on either side, is refused (a connection's faces lie outside
!> the owner), then one on a listed face, then one on a cut cell; the partner of a group (a whole cell) passes.
!>   1. 200 on face 6 of (1, 1, 1, 3), cut; (1, 1, 1, 1) retired      -> refused, naming (1, 1, 1, 3) and (1, 1, 1, 1)
!>   2. 200 on face 5 of (1, 1, 1, 1), retired; (1, 1, 1, 3) cut      -> refused, the same two cells
!>   3. 200 on face 6 of (1, 2, 1, 3), both ends retired              -> refused, naming the retired (1, 2, 1, 3)
!>   4. 200 on face 6 of (1, 1, 1, 3), no end retired, both cut       -> refused, naming the cut (1, 1, 1, 3)
!>   5. case 1 on a wedge (ndir = 2)                                  -> passes
!>   6. 201 from (1, 1, 1, 3) face 6 to (1, 2, 1, 2), retired         -> refused, naming (1, 2, 1, 2)
!>   7. 201 from (1, 2, 1, 2), retired, to (1, 1, 1, 3)               -> refused, naming (1, 2, 1, 2)
!>   8. 200 on face 6 of (1, 1, 1, 3), that face listed               -> refused, naming face 6 of (1, 1, 1, 3)
!>   9. 200 on face 6 of (1, 1, 1, 3), face 5 of (1, 1, 1, 1) listed  -> refused, naming face 5 of (1, 1, 1, 1)
!>  10. 201 from (1, 1, 1, 3) face 6 to face 5 of (1, 2, 1, 1), listed -> refused, naming face 5 of (1, 2, 1, 1)
!>  11. case 9 with both ends retired                                 -> refused, naming the retired (1, 1, 1, 3)
!>  12. 201 from (1, 1, 1, 3) face 6 to (1, 2, 1, 1), both cut, no face listed
!>                                                                    -> refused, naming the cut (1, 1, 1, 3)
!>  13. 200 on face 6 of (1, 1, 1, 3), a group partner (class 0); (1, 1, 1, 1) not in the cut region
!>                                                                    -> refused, naming the grouped (1, 1, 1, 3)
!>  14. 201 from (1, 2, 1, 3) face 6 to that partner                   -> passes
program cut_connections_check
  use MOSE_Advanced_Types_m, only: MOSE_domain_type
  use MOSE_Global_m,         only: ndir
  use MOSE_Mod_Cut,          only: Check_Connections
  implicit none
  type(MOSE_domain_type) :: domain
  integer :: nfail
  character(len=*), parameter :: pre = '[ERROR] MOSE: bc.txt record 1 '
  character(len=*), parameter :: r200 = '(200) joins the cell (1, 1, 1, 3) to the retired cell (1, 1, 1, 1) across the '// &
                                        'k faces of a 3-D mesh: a retired cell takes no flux'
  character(len=*), parameter :: r201 = '(201) joins the retired cell (1, 2, 1, 2): the faces of a connection lie '// &
                                        'outside the owner'
  character(len=*), parameter :: listed = ', which the cut file lists (FACES): a connection gives both sides the '// &
                                           'flux through the open area of one side, from index stencils that read '// &
                                           'values at open centroids'
  character(len=*), parameter :: sector = ' across the k faces of a 3-D mesh: a 200 face of a cut, grouped or '// &
                                           'retired cell is not supported by this version'

  domain % nb = 1
  allocate ( domain % blk(1) )
  domain % blk(1) % dim = [2, 1, 3]
  allocate ( domain % blk(1) % cut_class(2, 1, 3) )
  domain % nbound = 1
  allocate ( domain % bc(1) )
  nfail = 0

  ndir = 3
  call classes ( retired = [1, 1, 1,  0, 0, 0] )
  call record ( 200, [1, 1, 3], 6 )
  call check ( 1, pre//r200 )
  call record ( 200, [1, 1, 1], 5 )
  call check ( 2, pre//r200 )
  call classes ( retired = [2, 1, 3,  2, 1, 1] )
  call record ( 200, [2, 1, 3], 6 )
  call check ( 3, pre//'(200) joins the retired cell (1, 2, 1, 3) to the cell (1, 2, 1, 1)'//sector )
  call classes ( retired = [0, 0, 0,  0, 0, 0] )
  call record ( 200, [1, 1, 3], 6 )
  call check ( 4, pre//'(200) joins the cut cell (1, 1, 1, 3) to the cell (1, 1, 1, 1)'//sector )
  ndir = 2
  call classes ( retired = [1, 1, 1,  0, 0, 0] )
  call record ( 200, [1, 1, 3], 6 )
  call check ( 5, '' )
  ndir = 3
  call classes ( retired = [0, 0, 0,  2, 1, 2] )
  call record ( 201, [1, 1, 3], 6, [2, 1, 2] )
  call check ( 6, pre//r201 )
  call record ( 201, [2, 1, 2], 5, [1, 1, 3] )
  call check ( 7, pre//r201 )
  ! the faces of block 1 along k that the cut file lists: face index 0 (below k = 1) to 3 (above k = 3)
  allocate ( domain % cut % blk(1) )
  allocate ( domain % cut % blk(1) % face(3) % at(1:2, 1:1, 0:3), source = 0 )
  call classes ( retired = [0, 0, 0,  0, 0, 0] )
  domain % cut % blk(1) % face(3) % at(1, 1, 3) = 1
  call record ( 200, [1, 1, 3], 6 )
  call check ( 8, pre//'(200) lies on face 6 of the cut cell (1, 1, 1, 3)'//listed )
  domain % cut % blk(1) % face(3) % at = 0
  domain % cut % blk(1) % face(3) % at(1, 1, 0) = 1
  call check ( 9, pre//'(200) lies on face 5 of the cut cell (1, 1, 1, 1)'//listed )
  domain % cut % blk(1) % face(3) % at = 0
  domain % cut % blk(1) % face(3) % at(2, 1, 0) = 1
  call record ( 201, [1, 1, 3], 6, [2, 1, 1] )
  call check ( 10, pre//'(201) lies on face 5 of the cut cell (1, 2, 1, 1)'//listed )
  domain % cut % blk(1) % face(3) % at = 0
  domain % cut % blk(1) % face(3) % at(1, 1, 0) = 1
  call classes ( retired = [1, 1, 1,  1, 1, 3] )
  call record ( 200, [1, 1, 3], 6 )
  call check ( 11, pre//'(200) joins the retired cell (1, 1, 1, 3) to the cell (1, 1, 1, 1)'//sector )
  domain % cut % blk(1) % face(3) % at = 0
  call classes ( retired = [0, 0, 0,  0, 0, 0] )
  call record ( 201, [1, 1, 3], 6, [2, 1, 1] )
  call check ( 12, pre//'(201) joins the cut cell (1, 1, 1, 3): the cut region may not reach a connection of the '// &
                   'cut block' )
  ! (1, 1, 1, 3) the partner of a group (class 0, group 1), the other cells neither cut nor retired
  domain % blk(1) % cut_class = 0
  allocate ( domain % blk(1) % cut_group(2, 1, 3), source = 0 )
  domain % blk(1) % cut_group(1, 1, 3) = 1
  call record ( 200, [1, 1, 3], 6 )
  call check ( 13, pre//'(200) joins the grouped cell (1, 1, 1, 3) to the cell (1, 1, 1, 1)'//sector )
  call record ( 201, [2, 1, 3], 6, [1, 1, 3] )
  call check ( 14, '' )

  if ( nfail == 0 ) then
    write(*,'(A)') 'CutConnections: all checks passed'
  else
    write(*,'(A,I0,A)') 'CutConnections: FAILED (', nfail, ' checks): a connection record is not refused as the rule says'
    error stop 1
  end if

contains

  !> The cells (1, i, 1, k) with i, j, k given as [i1 j1 k1 i2 j2 k2]: one cell retired (class 2) per triple whose k is
  !> not 0, the other cells cut (class 1); all cut when both k are 0
  subroutine classes ( retired )
    integer, intent(in) :: retired(6)
    integer :: t
    domain % blk(1) % cut_class = 1
    do t = 0, 1
      if ( retired(3*t+3) > 0 ) domain % blk(1) % cut_class(retired(3*t+1), retired(3*t+2), retired(3*t+3)) = 2
    end do
  end subroutine classes

  !> Record 1: type code on face f of cell c of block 1, its other side s on the face opposite f (connections)
  subroutine record ( code, c, f, s )
    integer, intent(in)           :: code, c(3), f
    integer, intent(in), optional :: s(3)
    domain % bc(1) % type = code
    domain % bc(1) % b = 1
    domain % bc(1) % i = c(1)
    domain % bc(1) % j = c(2)
    domain % bc(1) % k = c(3)
    domain % bc(1) % f = f
    domain % bc(1) % bs = 0
    domain % bc(1) % is = 0
    domain % bc(1) % js = 0
    domain % bc(1) % ks = 0
    domain % bc(1) % fs = 0
    if ( present(s) ) then
      domain % bc(1) % bs = 1
      domain % bc(1) % is = s(1)
      domain % bc(1) % js = s(2)
      domain % bc(1) % ks = s(3)
      domain % bc(1) % fs = 11 - f
    end if
  end subroutine record

  subroutine check ( n, expected )
    integer, intent(in)          :: n
    character(len=*), intent(in) :: expected
    character(len=:), allocatable :: msg
    call Check_Connections ( domain, 'bc.txt', msg )
    if ( msg == expected ) then
      write(*,'(A,I0,A)') '  case ', n, ': ok'
    else
      nfail = nfail + 1
      write(*,'(A,I0,A)') '  case ', n, ': FAILED'
      write(*,'(2A)') '    expected: ', expected
      write(*,'(2A)') '    got:      ', msg
    end if
  end subroutine check

end program cut_connections_check
