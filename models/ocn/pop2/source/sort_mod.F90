MODULE sort_mod
   
   implicit none
   integer, parameter, public :: i4=selected_int_kind(6)
	

   public :: MergeSort

   interface MergeSort
      module procedure Module_merge_sort
   end interface

CONTAINS

RECURSIVE SUBROUTINE Module_merge_sort (a, index, ascend)

  IMPLICIT NONE

  integer(i4), dimension(:), intent(inout) :: a
  integer(i4), dimension(:), intent(inout) :: index
  logical, intent(in), optional :: ascend
  logical :: up

  integer(i4) low, high, mid
  
  integer(i4), allocatable :: tmp(:),tmpi(:)

  ! If 'ascend' parameter is not specified, then default sort to ascending order
  IF (PRESENT(ascend)) THEN
    up = ascend
  ELSE
    up = .TRUE.
  ENDIF

  low=LBOUND(a,1)
  high=UBOUND(a,1)
  
  allocate(tmp(low:high),tmpi(low:high))
  IF (low<high) THEN
    mid=(low+high)/2
    CALL Module_merge_sort(a(low:mid),   index(low:mid), up)
    CALL Module_merge_sort(a(mid+1:high),index(mid+1:high), up)
    call Merge(a(low:mid), a(mid+1:high),tmp(low:high),index(low:mid),index(mid+1:high),tmpi(low:high), up)
    a(low:high) = tmp(low:high);  index(low:high) = tmpi(low:high)
  END IF
  deallocate(tmp,tmpi)

END SUBROUTINE Module_merge_sort


subroutine Merge (a, b, res, ai, bi, resi, up)

  integer(i4), dimension(:), intent(inout) :: a, b, res
  integer(i4), dimension(:), intent(inout) :: ai,bi,resi
  logical, intent(in) :: up

  integer(i4) a_ptr, a_high, a_low
  integer(i4) b_ptr, b_high, b_low
  integer(i4) c_ptr

  logical condition

  a_low=LBOUND(a,1)
  a_high=UBOUND(a,1)
  b_low=LBOUND(b,1)
  b_high=UBOUND(b,1)

  a_ptr=a_low
  b_ptr=b_low
  c_ptr=1

  DO WHILE (a_ptr<=a_high .AND. b_ptr<=b_high)

    IF (up) THEN
      condition= (a(a_ptr) <= b(b_ptr))
    ELSE
      condition= (a(a_ptr) >= b(b_ptr))
    END IF

    IF (condition) THEN
      res(c_ptr)=a(a_ptr); resi(c_ptr) = ai(a_ptr)
      a_ptr=a_ptr+1
    ELSE
      res(c_ptr)=b(b_ptr); resi(c_ptr) = bi(b_ptr)
      b_ptr=b_ptr+1
    END IF

    c_ptr = c_ptr + 1

  END DO

  IF (a_ptr>a_high) THEN
    res(c_ptr:) = b(b_ptr:b_high); resi(c_ptr:) = bi(b_ptr:b_high)
  ELSE
    res(c_ptr:) = a(a_ptr:a_high); resi(c_ptr:) = ai(a_ptr:a_high)
  END IF

END subroutine Merge

END MODULE sort_mod
