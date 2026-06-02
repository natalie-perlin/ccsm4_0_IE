!==============================================================================
! SVN $Id$
! SVN $URL$
!==============================================================================
!! Doxygen-compatible header
!>
!! Module seq_random_mod -- Module to provide random number generation
!!                          support
!!
!! This module provides random number generation functions independent
!! of the built-in Fortran 95 random_number and random_seed functions.
!! (Thus, these functions can be used without disturbing other parts of
!! the code that use the built-in generator.)
!!
!! For each random number generator, there are three components:
!!
!!   1. A type to encapsulate the state of a pseudo-random sequence
!!   2. An initialization function to construct the state
!!   3. A generator that updates the state and returns a pseudo-random number
!!
!! \author Nathan C. Hearn
!!
!! Revision History
!!     19-Nov-2009 - Nathan C. Hearn - File creation
!!
!! Random Number Generators
!!     ParkMiller32 - 32-bit linear-congruent generator (see Park & Miller,
!!                    1998, Communications of the ACM, 31, 1192)
!==============================================================================

module seq_random_mod

  use shr_kind_mod, only : SHR_KIND_I4, SHR_KIND_R4
  use shr_sys_mod, only : shr_sys_abort

  implicit none

  private

  public :: PM32_KIND_INT
  public :: PM32_KIND_REAL

  public :: seq_random_set_logunit

  public :: ParkMiller32_RandomState
  public :: ParkMiller32_init
  public :: ParkMiller32_current_random_num
  public :: ParkMiller32_next_random_num
  public :: ParkMiller32_read_state
  public :: ParkMiller32_write_state
  
  !! Atomic data types

  !> 32-bit Park-Miller integer type
  integer, parameter :: PM32_KIND_INT = SHR_KIND_I4

  !> 32-bit Park-Miller real type
  integer, parameter :: PM32_KIND_REAL = SHR_KIND_R4

  !> 32-bit Park-Miller State Type
  type ParkMiller32_RandomState
     integer(kind=PM32_KIND_INT) :: a
     integer(kind=PM32_KIND_INT) :: m
     integer(kind=PM32_KIND_INT) :: q
     integer(kind=PM32_KIND_INT) :: r

     real(kind=PM32_KIND_REAL) :: oneOver_m

     integer(kind=PM32_KIND_INT) :: state
  end type ParkMiller32_RandomState

  !> Min-standard a
  integer(kind=PM32_KIND_INT), parameter :: park_miller_32_minstd_a = 16807

  !> Min-standard m
  integer(kind=PM32_KIND_INT), parameter :: park_miller_32_minstd_m &
       = 2147483647

  !> Default state (seed)
  integer(kind=PM32_KIND_INT), parameter :: park_miller_32_default_seed = 1

  integer, parameter :: max_name_len = 80

  character(len=*), parameter :: park_miller_32_a_name = "PM32_a"
  character(len=*), parameter :: park_miller_32_m_name = "PM32_m"
  character(len=*), parameter :: park_miller_32_state_name = "PM32_state"

  !> Enumeration ID of name string for a
  integer, parameter :: park_miller_32_a_id = 1

  !> Enumeration ID of name string for m
  integer, parameter :: park_miller_32_m_id = 2

  !> Enumeration ID of state name string
  integer, parameter :: park_miller_32_state_id = 3

  !! Log unit setup

  integer, parameter :: initial_logunit = 6
  integer, save :: logunit = initial_logunit

contains

  !> Attribute setting function for logunit
  !!
  !! Changes the logunit used by this module to the one specified in the
  !! argument list.  (Best used to set logunit from seq_comm_mct after that
  !! module has been initialized.)

  subroutine seq_random_set_logunit(new_logunit)

    implicit none

    integer, intent(in) :: new_logunit

    logunit = new_logunit

  end subroutine seq_random_set_logunit

   
  !>
  !! Get Name ID
  !!
  !! Returns the ID number associated with the name string, as described by 
  !! the park_miller_32_*_name constants above.  Returns a negative value on 
  !! error.

  integer function ParkMiller32_get_name_id(name_str)

    implicit none

    character(len=*), intent(in) :: name_str

    integer :: ret_val

    ret_val = -1  !! Error state

    if (trim(name_str) == park_miller_32_a_name) then
       ret_val = park_miller_32_a_id
    else if (trim(name_str) == park_miller_32_m_name) then
       ret_val = park_miller_32_m_id
    else if (trim(name_str) == park_miller_32_state_name) then
       ret_val = park_miller_32_state_id
    end if

    ParkMiller32_get_name_id = ret_val

  end function ParkMiller32_get_name_id


  !>
  !! Initialize the state object for the 32-bit Park-Miller PRNG
  !!
  !! This function initializes rng_state using values for the current
  !! state (seed), the multiplier (a) and the modulus (m).  If a and/or
  !! m are not supplied, the "minimum-standard" values for a and/or m
  !! are used.  If the seed is not supplied, a value of 1 is used.
  !!
  !! All three values need to be positive, with a > m.  (And sensible
  !! values for this generator must be used.

 subroutine ParkMiller32_init(rng_state, seed, a, m)

    implicit none

    !> Structure for PRNG state
    type(ParkMiller32_RandomState), intent(out) :: rng_state

    !> Initial sequence value
    integer(kind=PM32_KIND_INT), intent(in), optional :: seed

    integer(kind=PM32_KIND_INT), intent(in), optional :: a    !< Multiplier
    integer(kind=PM32_KIND_INT), intent(in), optional :: m    !< Modulus

    if (present(seed)) then
       if (seed > 0) then
          rng_state%state = seed
       else
          rng_state%state = park_miller_32_default_seed
       end if
    else
       rng_state%state = park_miller_32_default_seed
    end if

    if (present(a)) then
       rng_state%a = a
    else
       rng_state%a = park_miller_32_minstd_a
    end if

    if (present(m)) then
       rng_state%m = m
    else
       rng_state%m = park_miller_32_minstd_m
    end if

    !! Error checking

    if (.not. (rng_state%a > 0)) then
       call shr_sys_abort("Park-Miller multiplier must be positive")
    end if

    if (.not. (rng_state%a < rng_state%m)) then
       call shr_sys_abort("Incompatible Park-Miller parameters")
    end if

    rng_state%oneOver_m = 1.0 / real(rng_state%m, kind=PM32_KIND_REAL)

    rng_state%q = rng_state%m / rng_state%a
    rng_state%r = mod(rng_state%m, rng_state%a)

  end subroutine ParkMiller32_init


  !>
  !! Compute the current pseudo-random number
  !!
  !! Computes the current random number in the range [0,1) from
  !! the random number state and returns it.  This function does not
  !! update the state.

  real(kind=PM32_KIND_REAL) function ParkMiller32_current_random_num(rng_state)

    implicit none

    type(ParkMiller32_RandomState), intent(in) :: rng_state

    real(kind=PM32_KIND_REAL) :: state_real

    !! Compute the random number in range [0,1)

    state_real = real(rng_state%state, kind=PM32_KIND_REAL)

    ParkMiller32_current_random_num = state_real * rng_state%oneOver_m

  end function ParkMiller32_current_random_num


  !>
  !! Compute the next pseudo-random number in the sequence
  !!
  !! Increments the state object rng_state.

  subroutine ParkMiller32_next_random_num(rng_state)

    !! Park-Miller random number generator with Schrage method

    implicit none

    type(ParkMiller32_RandomState), intent(inout) :: rng_state

    integer(kind=PM32_KIND_INT) :: lo, hi, test
    integer(kind=PM32_KIND_INT) :: state

    state = rng_state%state

    !! Update the seed using Schrage's method to prevent overflow

    hi = state / rng_state%q
    lo = mod(state, rng_state%q)

    test = (rng_state%a * lo) - (rng_state%r * hi)

    if (test > 0) then
       state = test
    else
       state = test + rng_state%m
    end if

    rng_state%state = state

  end subroutine ParkMiller32_next_random_num


  !>
  !! Read state for 32-bit Park-Miller PRNG
  !!
  !! File format is three lines of ASCII text, giving the values for a, m, 
  !! and state (seed) for the 32-bit Park-Miller PRNG.  Each line contains a 
  !! string label followed by a number corresponding to the label. (The 
  !! labels are specified in the preamble of this module.)  Example file 
  !! contents are as follows:
  !!
  !!     PM32_a     16807
  !!     PM32_m     2147483647
  !!     PM32_state 1
  !!
  !! If more than one occurance of an entry is present, only the first is used.
  !!
  !! This function returns 0 if no errors occur, 1 if the file is not 
  !! present, and -1 if an error occurred in reading the file.

  integer function ParkMiller32_read_state(filename, rng_state)

    use shr_file_mod, only : shr_file_getUnit, shr_file_freeUnit

    implicit none

    character(len=*), intent(in) :: filename
    type(ParkMiller32_RandomState), intent(out) :: rng_state

    logical :: file_exists
    integer :: file_unit, file_ios

    character(len=max_name_len) :: name_str
    integer :: pm32_name_id
    integer(kind=PM32_KIND_INT) :: value

    logical :: file_finished

    logical :: read_a, read_m, read_state
    integer(kind=PM32_KIND_INT) :: a, m, state

    integer :: ret_val  !! Return value

    ret_val = -1  !! Error state

    inquire(file=filename, exist=file_exists)

    if (.not. file_exists) then
       ret_val = 1  !! File does not exist
    else
       file_unit = shr_file_getUnit()

       open(unit=file_unit, file=filename, form="formatted", &
            access="sequential", iostat=file_ios, status="old", &
            action="read")

       if (file_ios > 0) then
          ret_val = -1  !! Error opening file
       else
          file_finished = .false.

          read_a = .false.
          read_m = .false.
          read_state = .false.

          do while (.not. file_finished)
             read(unit=file_unit, iostat=file_ios, fmt=*) name_str, value

             if (file_ios /= 0) then
                file_finished = .true.
             else
                pm32_name_id = ParkMiller32_get_name_id(name_str)

                select case (pm32_name_id)
                   case (park_miller_32_a_id)
                      if (.not. read_a) then
                         a = value
                         read_a = .true.
                      end if

                   case (park_miller_32_m_id)
                      if (.not. read_m) then
                         m = value
                         read_m = .true.
                      end if

                   case (park_miller_32_state_id)
                      if (.not. read_state) then
                         state = value
                         read_state = .true.
                      end if

                   case default
                      file_finished = .true.  !! Unrecognized name
                end select
             end if
          end do

          if ((.not. read_a) .or. (.not. read_m) .or. (.not. read_state)) then
             ret_val = -1  !! Error state
          else
             call ParkMiller32_init(rng_state, state, a, m)
             ret_val = 0  !! OK
          end if
       end if

       close(unit=file_unit)
       call shr_file_freeUnit(file_unit)
       file_unit = -1

    end if

    ParkMiller32_read_state = ret_val

  end function ParkMiller32_read_state


  !>
  !! Write state of 32-bit Park-Miller PRNG
  !!
  !! Saves the given random number generator state in file filename.  The
  !! output file is an ASCII text file with three lines, with each line
  !! having a label for one of the state components, followed by the 
  !! integer value.  (This format can be read by the ParkMiller32_read_state
  !! function.
  !!
  !! The returned value is zero if no error occurs, and negative if an error
  !! occurs or if the file already exists.  (This function will not over-write
  !! existing files

  integer function ParkMiller32_write_state(filename, rng_state)

    use shr_file_mod, only : shr_file_getUnit, shr_file_freeUnit

    implicit none

    character(len=*), intent(in) :: filename
    type(ParkMiller32_RandomState), intent(in) :: rng_state

    integer :: ret_val

    logical :: file_exists
    integer :: file_unit, file_ios

    character(len=*), parameter :: sub_name = "(PM32_write_state)"

    ret_val = -1  !! Error state

    inquire(file=filename, exist=file_exists)

    if (file_exists) then
       write(logunit,fmt=*) trim(sub_name) // " WARNING - Over-writing file " &
            // trim(filename)
    end if
    
    file_unit = shr_file_getUnit()

    open(unit=file_unit, file=filename, form="formatted", &
         access="sequential", iostat=file_ios, status="replace", &
         action="write")

    if (file_ios == 0) then
       write(unit=file_unit, fmt=*) park_miller_32_a_name, " ", rng_state%a
       write(unit=file_unit, fmt=*) park_miller_32_m_name, " ", rng_state%m
       write(unit=file_unit, fmt=*) park_miller_32_state_name, " ", &
             rng_state%state

       ret_val = 0  !! OK
    end if

    close(unit=file_unit)
    call shr_file_freeUnit(file_unit)
    file_unit = -1
 
    ParkMiller32_write_state = ret_val

  end function ParkMiller32_write_state

end module seq_random_mod
