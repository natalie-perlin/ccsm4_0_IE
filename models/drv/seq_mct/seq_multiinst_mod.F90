!=============================================================================
! SVN $Id$
! SVN $URL$
!=============================================================================
!BOP =========================================================================
!
! !MODULE: seq_multiinst_mod --- Module with utilities for multi-instance
!          component models
!
! !DESCRIPTION:
!
!     Utilities for dealing with multiple instances of a given component
!     (e.g., multiple atmospheres).  Component/instance ID creation routines.
!
! Typical usage:
!
!
! !REMARKS:
!
! !REVISION HISTORY:
!     12-Jan-2009 - Nathan C. Hearn - File creation
!     05-Mar-2009 - Nathan C. Hearn - Change from seq_multicomp_mod to
!                                     seq_multiinst_mod
!
! !INTERFACE: ----------------------------------------------------------------


!!! ========= Multi-Instance Definitions =============================

#ifndef NUM_COMP_INST_ATM
#define NUM_COMP_INST_ATM 1
#endif

#ifndef NUM_COMP_INST_ICE
#define NUM_COMP_INST_ICE 1
#endif

#ifndef NUM_COMP_INST_LND
#define NUM_COMP_INST_LND 1
#elif (NUM_COMP_INST_LND > 1)
#error "Multiple land instances not supported"
#endif

#ifndef NUM_COMP_INST_OCN
#define NUM_COMP_INST_OCN 1
#elif (NUM_COMP_INST_OCN > 1)
#error "Multiple ocean instances not supported"
#endif 

#define NUM_PHYS_COMP_INST (NUM_COMP_INST_ATM + NUM_COMP_INST_ICE \
                            + NUM_COMP_INST_LND + NUM_COMP_INST_OCN)

!!! ===================================================================


module seq_multiinst_mod

   use seq_random_mod, only : PM32_KIND_INT, ParkMiller32_RandomState

   implicit none

   private

   !! Public methods

   public :: seq_multiinst_set_logunit
   public :: seq_multiinst_init

   public :: random_inst_init
   public :: save_random_inst_states

   public :: atm_index_ok
   public :: lnd_index_ok
   public :: ocn_index_ok
   public :: ice_index_ok
   public :: comp_index_ok

   public :: get_num_comp_inst
   
   public :: get_GLOID
   public :: get_CPLID
   public :: get_ATMID
   public :: get_CPLATMID
   public :: get_LNDID
   public :: get_CPLLNDID
   public :: get_OCNID
   public :: get_CPLOCNID
   public :: get_ICEID
   public :: get_CPLICEID
   
   public :: get_global_name
   public :: get_coupler_name
   public :: get_atm_name
   public :: get_lnd_name
   public :: get_ocn_name
   public :: get_ice_name
   public :: get_comp_name
   public :: get_comp_prefix

   public :: get_comp_type
   public :: comp_type_ok

   public :: next_random_inst_all

   public :: next_random_atm_inst
   public :: next_random_ice_inst
   public :: next_random_lnd_inst
   public :: next_random_ocn_inst

   public :: current_random_atm_inst
   public :: current_random_ice_inst
   public :: current_random_lnd_inst
   public :: current_random_ocn_inst
   public :: current_random_comp_inst

   !! Private interface

   private :: strip_pos_int_string
   private :: build_random_file_suffix
   private :: log_random_states
   private :: random_comp_inst_init
   private :: save_random_comp_inst_state

   !! Log unit setup

   integer, parameter :: initial_logunit = 6
   integer, save :: logunit = initial_logunit

   !! Enumeration for specifying component type

   integer, parameter, public :: COMP_TYPE_ID_MIN = 0
   integer, parameter, public :: COMP_TYPE_ID_MAX = 4

   integer, parameter, public :: COMP_TYPE_ID_ERROR = -1  !! Out of range
   integer, parameter, public :: CPL_COMP_TYPE_ID = 0
   integer, parameter, public :: ATM_COMP_TYPE_ID = 1
   integer, parameter, public :: LND_COMP_TYPE_ID = 2
   integer, parameter, public :: OCN_COMP_TYPE_ID = 3
   integer, parameter, public :: ICE_COMP_TYPE_ID = 4

   !! Enumeration for specifying communicator type

   integer, parameter, public :: COMM_TYPE_ID_MIN = 0
   integer, parameter, public :: COMM_TYPE_ID_MAX = 9

   integer, parameter, public :: COMM_TYPE_ID_ERROR = -1  !! Out of range
   integer, parameter, public :: COMM_TYPE_ID_GLOBAL = 0
   integer, parameter, public :: COMM_TYPE_ID_CPL = 1
   integer, parameter, public :: COMM_TYPE_ID_ATM = 2
   integer, parameter, public :: COMM_TYPE_ID_CPLATM = 3
   integer, parameter, public :: COMM_TYPE_ID_LND = 4
   integer, parameter, public :: COMM_TYPE_ID_CPLLND = 5
   integer, parameter, public :: COMM_TYPE_ID_OCN = 6
   integer, parameter, public :: COMM_TYPE_ID_CPLOCN = 7
   integer, parameter, public :: COMM_TYPE_ID_ICE = 8
   integer, parameter, public :: COMM_TYPE_ID_CPLICE = 9

   !! Public data members

   integer, parameter, public :: max_inst_name_len = 13
   integer, parameter, public :: max_inst_index_len = 6  !< Max index digits
   character(len=*), parameter, public :: inst_index_format = '(I5)'
   
    !> Total physical component instances (atm + ice + ocn)
   integer, parameter, public :: num_inst_phys = NUM_PHYS_COMP_INST

   integer, parameter, public :: num_inst_atm = NUM_COMP_INST_ATM
   integer, parameter, public :: num_inst_ice = NUM_COMP_INST_ICE
   integer, parameter, public :: num_inst_lnd = NUM_COMP_INST_LND
   integer, parameter, public :: num_inst_ocn = NUM_COMP_INST_OCN

   !! Private data members
   
   integer, parameter, public :: max_prefix_len = 6

   character(len=max_prefix_len), target :: default_atm_name_prefix = 'atm'
   character(len=max_prefix_len), target :: default_ice_name_prefix = 'ice'
   character(len=max_prefix_len), target :: default_lnd_name_prefix = 'lnd'
   character(len=max_prefix_len), target :: default_ocn_name_prefix = 'ocn'
   character(len=max_prefix_len), target :: default_cpl_name = 'cpl'
   character(len=max_prefix_len), target :: default_global_name = 'global'

   !! MPI communicator IDs for components

   integer, save :: next_inst_id = 1  !< Counter for assigning IDs

   integer, save, public :: GLOID    !< Global ID
   integer, save, public :: CPLID    !< Coupler ID

   integer, save :: ATM_start_id     !< ATM instance start ID
   integer, save :: ATM_last_id      !< ATM instance end ID
   integer, save :: CPLATM_start_id
   integer, save :: CPLATM_last_id

   integer, dimension(num_inst_atm), save, public :: ATMID_list
   integer, dimension(num_inst_atm), save, public :: CPLATMID_list
   
   integer, save :: ICE_start_id
   integer, save :: ICE_last_id
   integer, save :: CPLICE_start_id
   integer, save :: CPLICE_last_id
      
   integer, dimension(num_inst_ice), save, public :: ICEID_list
   integer, dimension(num_inst_ice), save, public :: CPLICEID_list
   
   integer, save :: LND_start_id
   integer, save :: LND_last_id
   integer, save :: CPLLND_start_id
   integer, save :: CPLLND_last_id
      
   integer, dimension(num_inst_lnd), save, public :: LNDID_list
   integer, dimension(num_inst_lnd), save, public :: CPLLNDID_list
   
   integer, save :: OCN_start_id
   integer, save :: OCN_last_id
   integer, save :: CPLOCN_start_id
   integer, save :: CPLOCN_last_id
      
   integer, dimension(num_inst_ocn), save, public :: OCNID_list
   integer, dimension(num_inst_ocn), save, public :: CPLOCNID_list
   
   character(len=max_inst_name_len), save :: GLO_name
   character(len=max_inst_name_len), save :: CPL_name

   character(len=max_inst_index_len), dimension(num_inst_atm), save &
        :: ATM_index_string_list

   character(len=max_inst_name_len), dimension(num_inst_atm), save &
        :: ATM_name_list

   character(len=max_inst_name_len), dimension(num_inst_atm), save &
        :: CPLATM_name_list

   character(len=max_inst_index_len), dimension(num_inst_ice), save &
        :: ICE_index_string_list

   character(len=max_inst_name_len), dimension(num_inst_ice), save &
        :: ICE_name_list

   character(len=max_inst_name_len), dimension(num_inst_ice), save &
        :: CPLICE_name_list

   character(len=max_inst_index_len), dimension(num_inst_lnd), save &
        :: LND_index_string_list

   character(len=max_inst_name_len), dimension(num_inst_lnd), save &
        :: LND_name_list

   character(len=max_inst_name_len), dimension(num_inst_lnd), save &
        :: CPLLND_name_list
     
   character(len=max_inst_index_len), dimension(num_inst_ocn), save &
        :: OCN_index_string_list

   character(len=max_inst_name_len), dimension(num_inst_ocn), save &
        :: OCN_name_list

   character(len=max_inst_name_len), dimension(num_inst_ocn), save &
        :: CPLOCN_name_list

   character(len=*), parameter :: random_file_suffix_header = ".random."
   character(len=*), parameter :: random_file_suffix_format &
        = "(a,i4.4,a,i2.2,a,i2.2,a,i5.5)"
   integer, parameter :: random_file_suffix_len = 24
   integer, parameter :: random_filename_maxlen &
        = max_prefix_len + random_file_suffix_len

   integer(kind=PM32_KIND_INT), save :: mrg_atm_random_init_seed
   integer(kind=PM32_KIND_INT), save :: mrg_ice_random_init_seed
   integer(kind=PM32_KIND_INT), save :: mrg_lnd_random_init_seed
   integer(kind=PM32_KIND_INT), save :: mrg_ocn_random_init_seed

   type(ParkMiller32_RandomState), target, save :: random_atm_state
   type(ParkMiller32_RandomState), target, save :: random_ice_state
   type(ParkMiller32_RandomState), target, save :: random_lnd_state
   type(ParkMiller32_RandomState), target, save :: random_ocn_state

   integer, target, save :: random_atm_inst
   integer, target, save :: random_ice_inst
   integer, target, save :: random_lnd_inst
   integer, target, save :: random_ocn_inst

   logical, save :: initialized = .false.
   logical, save :: random_initialized = .false. !< True when PRNG initialized

!EOP

contains

   !> Utility function for stripping a string containing a positive integer
   !!
   !! Removes leading and trailing white space

   subroutine strip_pos_int_string(input_string, output_string)

      implicit none

      character(len=*), intent(in) :: input_string
      character(len=*), intent(out) :: output_string

      integer :: start_pos

      start_pos = scan(input_string, "0123456789")

      output_string = trim(input_string(start_pos:))
   
   end subroutine strip_pos_int_string


   !> Generator for common random parameter filename suffixes
   !!
   !! \param[in] year_month_day   Date in coded-date (yyyymmdd) format
   !! \param[in] time_of_day      Time (in seconds) since last midnight
   !! \param[out] filename_suffix Storage object for suffix
   !!
   !! Builds a filename suffix for random parameters using the current date

   subroutine build_random_file_suffix(year_month_day, time_of_day, &
                                       filename_suffix)

     use shr_cal_mod, only : shr_cal_date2ymd

     implicit none

     integer, intent(in) :: year_month_day  !< Date in coded-date (ymd) format
     integer, intent(in) :: time_of_day     !< Seconds since midnight
     character(len=random_file_suffix_len), intent(out) :: filename_suffix     

     integer :: year
     integer :: month
     integer :: day

     !! Build the filename suffix

     call shr_cal_date2ymd(year_month_day, year, month, day)

     write(unit=filename_suffix,fmt=random_file_suffix_format) &
          random_file_suffix_header, year, "-", month, "-", day, "-", &
          time_of_day

   end subroutine build_random_file_suffix
     
     
   !> Attribute setting function for logunit
   !!
   !! Changes the logunit used by this module to the one specified in the
   !! argument list.  (Best used to set logunit from seq_comm_mct after that
   !! module has been initialized.)

   subroutine seq_multiinst_set_logunit(new_logunit)

     implicit none

     integer, intent(in) :: new_logunit

     logunit = new_logunit

   end subroutine seq_multiinst_set_logunit

   
   !> Initialization routine
   !!
   !! Must be called before accessing component/instance ID numbers
   !! (e.g., as in seq_comm_mct)

   subroutine seq_multiinst_init(nmlfile)

      use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
      use seq_random_mod, only : PM32_KIND_INT
      use shr_file_mod, only : shr_file_getUnit, shr_file_freeUnit
   
      implicit none

      character(len=*), optional, intent(in) :: nmlfile  !< Namelist file

      character(len=*), parameter :: sub_name = '(seq_multiinst_init) '

      integer :: namelist_unit = -1

      integer(kind=PM32_KIND_INT) :: mrg_atm_random_inst_seed
      integer(kind=PM32_KIND_INT) :: mrg_ice_random_inst_seed
      integer(kind=PM32_KIND_INT) :: mrg_lnd_random_inst_seed
      integer(kind=PM32_KIND_INT) :: mrg_ocn_random_inst_seed

      integer :: inst_index
      character(len=max_inst_index_len) :: inst_index_string, temp_index_string

      integer :: err_code

      namelist /multiinst_params/ mrg_atm_random_inst_seed, &
                                  mrg_ice_random_inst_seed, &
                                  mrg_lnd_random_inst_seed, &
                                  mrg_ocn_random_inst_seed
      
      if (initialized) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : seq_multiinst_init already called"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      !! Read in the namelist parameters

      mrg_atm_random_inst_seed = 0  !! Use default
      mrg_ice_random_inst_seed = 0  !! Use default
      mrg_lnd_random_inst_seed = 0  !! Use default
      mrg_ocn_random_inst_seed = 0  !! Use default

      if (present(nmlfile)) then
         namelist_unit = shr_file_getUnit()

         open(namelist_unit, file=nmlfile, status="old", action="read")
         read(namelist_unit, nml=multiinst_params, iostat=err_code)

         close(namelist_unit)
         call shr_file_freeUnit(namelist_unit)
         namelist_unit = -1

         if (err_code > 0) then
            write(logunit, *) sub_name // " Error - Unable to read namelist " &
                                       // nmlfile // " code ", err_code
            call shr_sys_abort(sub_name // " : namelist read error")
         end if
      end if

      mrg_atm_random_init_seed = mrg_atm_random_inst_seed
      mrg_ice_random_init_seed = mrg_ice_random_inst_seed
      mrg_lnd_random_init_seed = mrg_lnd_random_inst_seed
      mrg_ocn_random_init_seed = mrg_ocn_random_inst_seed

      random_atm_inst = -1
      random_ice_inst = -1
      random_lnd_inst = -1
      random_ocn_inst = -1

      !! Set up the default communicator IDs

      GLOID = next_inst_id
      next_inst_id = next_inst_id + 1

      CPLID = next_inst_id
      next_inst_id = next_inst_id + 1
      
      !! Set up the atmosphere component instance IDs
      
      if (num_inst_atm > 0) then
         ATM_start_id = next_inst_id
         ATM_last_id = next_inst_id + (num_inst_atm - 1)
      
         do inst_index = 1, num_inst_atm
            ATMID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do

         CPLATM_start_id = next_inst_id
         CPLATM_last_id = next_inst_id + (num_inst_atm - 1)

         do inst_index = 1, num_inst_atm
            CPLATMID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do
      else
         ATM_start_id = 0
         ATM_last_id = 0

         CPLATM_start_id = 0
         CPLATM_last_id = 0
      end if

      !! Set up the sea-ice component instance IDs
      
      if (num_inst_ice > 0) then
         ICE_start_id = next_inst_id
         ICE_last_id = next_inst_id + (num_inst_ice - 1)
      
         do inst_index = 1, num_inst_ice
            ICEID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do

         CPLICE_start_id = next_inst_id
         CPLICE_last_id = next_inst_id + (num_inst_ice - 1)

         do inst_index = 1, num_inst_ice
            CPLICEID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do
      else
         ICE_start_id = 0
         ICE_last_id = 0

         CPLICE_start_id = 0
         CPLICE_last_id = 0
      end if

      !! Set up the land component instance IDs
      
      if (num_inst_lnd > 0) then
         LND_start_id = next_inst_id
         LND_last_id = next_inst_id + (num_inst_lnd - 1)
      
         do inst_index = 1, num_inst_lnd
            LNDID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do

         CPLLND_start_id = next_inst_id
         CPLLND_last_id = next_inst_id + (num_inst_lnd - 1)

         do inst_index = 1, num_inst_lnd
            CPLLNDID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do
      else
         LND_start_id = 0
         LND_last_id = 0

         CPLLND_start_id = 0
         CPLLND_last_id = 0
      end if

      !! Set up the ocean component instance IDs
      
      if (num_inst_ocn > 0) then
         OCN_start_id = next_inst_id
         OCN_last_id = next_inst_id + (num_inst_ocn - 1)
      
         do inst_index = 1, num_inst_ocn
            OCNID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do

         CPLOCN_start_id = next_inst_id
         CPLOCN_last_id = next_inst_id + (num_inst_ocn - 1)

         do inst_index = 1, num_inst_ocn
            CPLOCNID_list(inst_index) = next_inst_id
            next_inst_id = next_inst_id + 1
         end do
      else
         OCN_start_id = 0
         OCN_last_id = 0

         CPLOCN_start_id = 0
         CPLOCN_last_id = 0
      end if

      !! Build the atmosphere instance names

      if (num_inst_atm > 1) then
         do inst_index = 1, num_inst_atm
            write(unit=temp_index_string,fmt=inst_index_format) inst_index
            call strip_pos_int_string(temp_index_string, inst_index_string)

            ATM_index_string_list(inst_index) = trim(inst_index_string)
            
            ATM_name_list(inst_index) &
               = trim(default_atm_name_prefix) // "." &
                 // trim(inst_index_string)

            CPLATM_name_list(inst_index) &
               = trim(default_cpl_name) // trim(default_atm_name_prefix) &
                 // "." // trim(inst_index_string)
         end do
      else if (num_inst_atm == 1) then
         ATM_index_string_list(1) = ""
         ATM_name_list(1) = trim(default_atm_name_prefix)
         CPLATM_name_list(1) = trim(default_cpl_name) &
                               // trim(default_atm_name_prefix)
      end if

      !! Build the sea-ice instance names

      if (num_inst_ice > 1) then
         do inst_index = 1, num_inst_ice
            write(unit=temp_index_string,fmt=inst_index_format) inst_index
            call strip_pos_int_string(temp_index_string, inst_index_string)

            ICE_index_string_list(inst_index) = trim(inst_index_string)
            
            ICE_name_list(inst_index) &
               = trim(default_ice_name_prefix) // "." &
                 // trim(inst_index_string)

            CPLICE_name_list(inst_index) &
               = trim(default_cpl_name) // trim(default_ice_name_prefix) &
                 // "." // trim(inst_index_string)
         end do
      else if (num_inst_ice == 1) then
         ICE_index_string_list(1) = ""
         ICE_name_list(1) = trim(default_ice_name_prefix)
         CPLICE_name_list(1) = trim(default_cpl_name) &
                               // trim(default_ice_name_prefix)
      end if

      !! Build the land instance names

      if (num_inst_lnd > 1) then
         do inst_index = 1, num_inst_lnd
            write(unit=temp_index_string,fmt=inst_index_format) inst_index
            call strip_pos_int_string(temp_index_string, inst_index_string)

            LND_index_string_list(inst_index) = trim(inst_index_string)
            
            LND_name_list(inst_index) &
               = trim(default_lnd_name_prefix) // "." &
                 // trim(inst_index_string)

            CPLLND_name_list(inst_index) &
               = trim(default_cpl_name) // trim(default_lnd_name_prefix) &
                 // "." // trim(inst_index_string)
         end do
      else if (num_inst_lnd == 1) then
         LND_index_string_list(1) = ""
         LND_name_list(1) = trim(default_lnd_name_prefix)
         CPLLND_name_list(1) = trim(default_cpl_name) &
                               // trim(default_lnd_name_prefix)
      end if

      !! Build the ocean instance names

      if (num_inst_ocn > 1) then
         do inst_index = 1, num_inst_ocn
            write(unit=temp_index_string,fmt=inst_index_format) inst_index
            call strip_pos_int_string(temp_index_string, inst_index_string)

            OCN_index_string_list(inst_index) = trim(inst_index_string)
            
            OCN_name_list(inst_index) &
               = trim(default_ocn_name_prefix) // "." &
                 // trim(inst_index_string)

            CPLOCN_name_list(inst_index) &
               = trim(default_cpl_name) // trim(default_ocn_name_prefix) &
                 // "." // trim(inst_index_string)
         end do
      else if (num_inst_ocn == 1) then
         OCN_index_string_list(1) = ""
         OCN_name_list(1) = trim(default_ocn_name_prefix)
         CPLOCN_name_list(1) = trim(default_cpl_name) &
                               // trim(default_ocn_name_prefix)
      end if

      !! Set initialized flag

      initialized = .true.
      
   end subroutine seq_multiinst_init


   !> Logger for the random state for a given instance

   subroutine log_random_states_comp(rng_state, comp_name, comp_inst, verbose)

     use seq_random_mod, only : ParkMiller32_RandomState

     implicit none

     !> PRNG state object
     type(ParkMiller32_RandomState), intent(in) :: rng_state

     !> Name of component
     character(len=*), intent(in) :: comp_name

     !> Component instance index
     integer, intent(in) :: comp_inst

     !> Flag to add extra information in log
     logical, intent(in), optional :: verbose

     character(len=*), parameter :: sub_name = "(seq_multiinst_random_states)"

     character(len=*), parameter :: logfmt = "(A,I6)"
     character(len=*), parameter :: logfmtverb = "(A,I9,A,I,I,I,I,I)"

     logical :: use_verbose

     use_verbose = .false.

     if (present(verbose)) then
        use_verbose = verbose
     end if

     if (use_verbose) then
!        write(logunit,fmt=logfmtverb) trim(sub_name) &
!             // " Component " // trim(comp_name) &
!             // " random instance ", comp_inst, &
!             "PM32 a,m,q,r,state", rng_state%a, rng_state%m, & 
!             rng_state%q, rng_state%r, rng_state%state
!     else
!        write(logunit,fmt=logfmt) trim(sub_name) &
!             // " Component " // trim(comp_name) &
!             // " random instance ", comp_inst
!     end if

   end subroutine log_random_states_comp


   !> Logger for random instance states
   !!
   !! Writes information about random instance states to logunit


   subroutine log_random_states(verbose)

     use seq_random_mod, only : ParkMiller32_RandomState

     implicit none

     !> Add extra information to output
     logical, intent(in), optional :: verbose

     character(len=*), parameter :: sub_name = "(seq_multiinst_random_states)"

     type(ParkMiller32_RandomState), pointer :: rng_state
     integer, pointer :: comp_inst

     nullify(rng_state)
     nullify(comp_inst)

     if (num_inst_atm > 1) then
        rng_state => random_atm_state
        comp_inst => random_atm_inst

      !  call log_random_states_comp(rng_state, default_atm_name_prefix, &
                                    comp_inst, verbose=verbose)
     end if

     if (num_inst_ice > 1) then
        rng_state => random_ice_state
        comp_inst => random_ice_inst

      !  call log_random_states_comp(rng_state, default_ice_name_prefix, &
                                    comp_inst, verbose=verbose)
     end if

     if (num_inst_lnd > 1) then
        rng_state => random_lnd_state
        comp_inst => random_lnd_inst

       ! call log_random_states_comp(rng_state, default_lnd_name_prefix, &
                                    comp_inst, verbose=verbose)
     end if

     if (num_inst_ocn > 1) then
        rng_state => random_ocn_state
        comp_inst => random_ocn_inst

       ! call log_random_states_comp(rng_state, default_ocn_name_prefix, &
                                    comp_inst, verbose=verbose)
     end if

     nullify(comp_inst)
     nullify(rng_state)

   end subroutine log_random_states


   !> Initialization of random number generators for individual components
   !!
   !! If If given seed is less than one and
   !! a state file exists, the file is used to initialize the state (useful
   !! for restarts).  Otherwise, the default initialization is used.

   subroutine random_comp_inst_init(comp_type_id, filename_suffix, &
                                    init_seed_value, restart_mode, &
                                    save_state_file, log_state_info)

     use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
     use seq_random_mod, only : PM32_KIND_INT, PM32_KIND_REAL, &
                                ParkMiller32_RandomState, &
                                ParkMiller32_init, &
                                ParkMiller32_read_state, &
                                ParkMiller32_current_random_num

     implicit none

     integer, intent(in) :: comp_type_id
     character(len=random_file_suffix_len), intent(in), optional &
          :: filename_suffix
     integer(kind=PM32_KIND_INT), intent(in), optional :: init_seed_value
     logical, intent(in), optional :: restart_mode
     logical, intent(in), optional :: save_state_file
     logical, intent(in), optional :: log_state_info

     character(len=*), parameter :: sub_name &
          = "(seq_multiinst_random_comp_init)"
     
     type(ParkMiller32_RandomState), pointer :: rand_state
     character(len=max_prefix_len), pointer :: comp_prefix
     integer, pointer :: rand_comp_inst

     integer(kind=PM32_KIND_INT) :: init_seed
     real(kind=PM32_KIND_REAL) :: rand_value
     logical :: restart
     integer :: num_inst
     integer :: inst_index

     character(len=random_filename_maxlen) :: filename

     logical :: completed_init
     integer :: status

     logical :: save_state
     logical :: log_state

     nullify(rand_state)
     nullify(comp_prefix)
     nullify(rand_comp_inst)

     save_state = .false.

     if (present(save_state_file)) then
        save_state = save_state_file
     end if

     log_state = .false.

     if (present(log_state_info)) then
        log_state = log_state_info
     end if

     init_seed = 0

     if (present(init_seed_value)) then
        init_seed = init_seed_value
     end if

     restart = .false.

     if (present(restart_mode)) then
        restart = restart_mode

        if (.not. present(filename_suffix)) then
           write(logunit,fmt=*) trim(sub_name) &
                // " Warning : Restart mode set without providing a filename" &
                // " suffix"
           call shr_sys_flush(logunit)
        end if
     end if

     num_inst = 0

     select case (comp_type_id)
        case (ATM_COMP_TYPE_ID)
           rand_state => random_atm_state
           comp_prefix => default_atm_name_prefix
           rand_comp_inst => random_atm_inst
           num_inst = num_inst_atm

        case (ICE_COMP_TYPE_ID)
           rand_state => random_ice_state
           comp_prefix => default_ice_name_prefix
           rand_comp_inst => random_ice_inst
           num_inst = num_inst_ice

        case (LND_COMP_TYPE_ID)
           rand_state => random_lnd_state
           comp_prefix => default_lnd_name_prefix
           rand_comp_inst => random_lnd_inst
           num_inst = num_inst_lnd

        case (OCN_COMP_TYPE_ID)
           rand_state => random_ocn_state
           comp_prefix => default_ocn_name_prefix
           rand_comp_inst => random_ocn_inst
           num_inst = num_inst_ocn

        case default
           write(logunit,fmt=*) trim(sub_name) &
                // " Error : Improper component type for initialization", &
                comp_type_id
           call shr_sys_flush(logunit)
           call shr_sys_abort()
     end select

     inst_index = -1

     if (num_inst > 1) then
        completed_init = .false.

        if (present(filename_suffix)) then
           filename = trim(comp_prefix) // trim(filename_suffix)

           status = ParkMiller32_read_state(trim(filename), rand_state)

           if (status > 0) then
              if (log_state .or. (.not. present(log_state_info))) then
                 write(logunit,fmt=*) trim(sub_name) & 
                      // " Warning : Missing random init file " &
                      // trim(filename)
              end if
           else if (status < 0) then
              write(logunit,fmt=*) trim(sub_name) &
                   // " Error : Unable to read existing random state file " &
                   // trim(filename)
              call shr_sys_flush(logunit)
              call shr_sys_abort()
           else 
              if (log_state) then
                 write(logunit,fmt=*) trim(sub_name) &
                      // " Random instance for " // trim(comp_prefix) &
                      // " component loaded from PRNG file " // trim(filename)
              end if

              completed_init = .true.
           end if
        end if

        if (.not. completed_init) then
           if (init_seed > 0) then
              call ParkMiller32_init(rand_state, seed=init_seed)

              if (log_state) then
                 write(logunit,fmt=*) trim(sub_name) &
                      // " Random instance for " // trim(comp_prefix) &
                      // " component initialized with seed ", init_seed
              end if
           else
              call ParkMiller32_init(rand_state)

              if (log_state) then
                 write(logunit,fmt=*) trim(sub_name) &
                      // " Random instance for " // trim(comp_prefix) &
                      // " component initialized with default seed"
              end if
           end if

           !! Save current state if requested (only one task should request)

           if (save_state) then
              call save_random_comp_inst_state(comp_type_id, filename_suffix)
           end if

           completed_init = .true.
        end if

        rand_value = ParkMiller32_current_random_num(rand_state)

        inst_index = int(real(num_inst_atm) * rand_value) + 1

        if (inst_index < 1) then
           inst_index = 1
        else if (inst_index > num_inst) then
           inst_index = num_inst
        end if
     else if (num_inst > 0) then
        inst_index = 1
     end if

     rand_comp_inst = inst_index

     nullify(rand_comp_inst)
     nullify(comp_prefix)
     nullify(rand_state)

   end subroutine random_comp_inst_init


   !>
   !! Initialization routine for random instance index generators
   !!
   !! Initializes random number generators for random instance selection.  If
   !! a random seed (specified by mrg_*_random_init_seed set in 
   !! seq_multiinst_init) is positive, that seed is used as the initial
   !! random state.  Otherwise, if a state file exists, it is used to 
   !! initialize the state; if no state file exists, the default initiaization
   !! is used.

   subroutine random_inst_init(year_month_day, time_of_day, restart_mode, &
                               save_state_file, log_state_info)

      use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
      use seq_random_mod, only : seq_random_set_logunit

      implicit none

      !> Date in coded-date (ymd) format
      integer, intent(in) :: year_month_day

      !> Time (in seconds) since last midnight
      integer, intent(in) :: time_of_day

      !> Restart flag: True if running in restart mode
      logical, intent(in), optional :: restart_mode

      !> Save state flag: If true, writes an initial PRNG file for all 
      !! multi-instance components that do not already have one
      !!
      !! Must only be true for one task (e.g., the coupler root)
      logical, intent(in), optional :: save_state_file

      !> Log state flag: If true, writes information about the state to the log
      logical, intent(in), optional :: log_state_info

      character(len=*), parameter :: sub_name = '(random_inst_init) '

      character(len=random_file_suffix_len) :: filename_suffix

      logical :: restart

      restart = .false.

      if (present(restart_mode)) then
         restart = restart_mode
      end if

      if (.not. initialized) then
         write(logunit, fmt=*) trim(sub_name) &
              // " Error: seq_mulitinst_init not called"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      if (random_initialized) then
         write(logunit, fmt=*) trim(sub_name) &
              // " Error: seq_multiinst_random_init already called"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      !! Provide the logging unit to seq_random_mod

      call seq_random_set_logunit(logunit)

      !! Build the filename suffix

      call build_random_file_suffix(year_month_day, time_of_day, &
                                    filename_suffix)

      !! Initialize the component PRNGs

      call random_comp_inst_init(ATM_COMP_TYPE_ID, filename_suffix, &
                                 mrg_atm_random_init_seed, &
                                 restart_mode=restart_mode, &
                                 save_state_file=save_state_file, &
                                 log_state_info=log_state_info)

      call random_comp_inst_init(ICE_COMP_TYPE_ID, filename_suffix, &
                                 mrg_ice_random_init_seed, &
                                 restart_mode=restart_mode, &
                                 save_state_file=save_state_file, &
                                 log_state_info=log_state_info)

      call random_comp_inst_init(LND_COMP_TYPE_ID, filename_suffix, &
                                 mrg_lnd_random_init_seed, &
                                 restart_mode=restart_mode, &
                                 save_state_file=save_state_file, &
                                 log_state_info=log_state_info)

      call random_comp_inst_init(OCN_COMP_TYPE_ID, filename_suffix, &
                                 mrg_ocn_random_init_seed, &
                                 restart_mode=restart_mode, &
                                 save_state_file=save_state_file, &
                                 log_state_info=log_state_info)

      !! Finish up

      call log_random_states(verbose=.true.)

      random_initialized = .true.

   end subroutine random_inst_init


   !> Save random state for a given component to file
   !!
   !! \param[in] comp_type_id Component type id (must be a physical component)
   !! \param[in] filename_suffix File suffix (output will be comp_name.suffix)

   subroutine save_random_comp_inst_state(comp_type_id, filename_suffix)

     use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
     use seq_random_mod, only : ParkMiller32_RandomState, &
                                ParkMiller32_write_state

     implicit none

     integer, intent(in) :: comp_type_id
     character(len=random_file_suffix_len), intent(in) :: filename_suffix

     character(len=*), parameter :: sub_name &
          = '(seq_multiinst_save_random_comp_inst)'

     type(ParkMiller32_RandomState), pointer :: rand_state
     character(len=max_prefix_len), pointer :: comp_prefix
     integer :: num_inst

     character(len=random_filename_maxlen) :: filename

     integer :: status

     if (.not. initialized) then
        write(unit=logunit, fmt=*) trim(sub_name) &
             // " Error: seq_mulitinst_init not called"
        call shr_sys_flush(logunit)
        call shr_sys_abort()
     end if

     num_inst = 0

     select case (comp_type_id)
        case (ATM_COMP_TYPE_ID)
           rand_state => random_atm_state
           comp_prefix => default_atm_name_prefix
           num_inst = num_inst_atm

        case (ICE_COMP_TYPE_ID)
           rand_state => random_ice_state
           comp_prefix => default_ice_name_prefix
           num_inst = num_inst_ice

        case (LND_COMP_TYPE_ID)
           rand_state => random_lnd_state
           comp_prefix => default_lnd_name_prefix
           num_inst = num_inst_lnd

        case (OCN_COMP_TYPE_ID)
           rand_state => random_ocn_state
           comp_prefix => default_ocn_name_prefix
           num_inst = num_inst_ocn

        case default
           write(logunit,fmt=*) trim(sub_name) &
                // " Error : Improper component type for initialization", &
                comp_type_id
           call shr_sys_flush(logunit)
           call shr_sys_abort()
     end select

     if (num_inst > 1) then
        filename = trim(comp_prefix) // trim(filename_suffix)

        status = ParkMiller32_write_state(trim(filename), rand_state)

        if (status < 0) then
           write(unit=logunit, fmt=*) trim(sub_name) &
                // " Error: Problem saving random seed file " // trim(filename)
           call shr_sys_flush(logunit)
           call shr_sys_abort()
        else
           write(unit=logunit, fmt=*) trim(sub_name) &
              // " Saved " // trim(comp_prefix) // " component PRNG file " &
              // trim(filename)
        end if
     end if

   end subroutine save_random_comp_inst_state


   !> Save PRNG state function
   !!
   !! Writes random number states to files with names encoded with current
   !! date.  Files can be read by seq_multiinst_random_init.

   subroutine save_random_inst_states(year_month_day, time_of_day)

      use shr_sys_mod, only : shr_sys_flush, shr_sys_abort

      implicit none

      !> Date in coded-date (ymd) format
      integer, intent(in) :: year_month_day

      !> Time (in seconds) since last midnight
      integer, intent(in) :: time_of_day

      character(len=*), parameter :: sub_name = '(save_random_inst_states) '

      character(len=random_file_suffix_len) :: filename_suffix

      integer :: status

      if (.not. initialized) then
         write(unit=logunit, fmt=*) trim(sub_name) &
              // " Error: seq_mulitinst_init not called"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      if (.not. random_initialized) then
         write(unit=logunit, fmt=*) trim(sub_name) &
              // " Error: random_inst_init not called"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      !! Build the filename suffix

      call build_random_file_suffix(year_month_day, time_of_day, &
                                    filename_suffix)

      !! Save the component instance PRNG states

      call save_random_comp_inst_state(ATM_COMP_TYPE_ID, filename_suffix)
      call save_random_comp_inst_state(ICE_COMP_TYPE_ID, filename_suffix)
      call save_random_comp_inst_state(LND_COMP_TYPE_ID, filename_suffix)
      call save_random_comp_inst_state(OCN_COMP_TYPE_ID, filename_suffix)

   end subroutine save_random_inst_states


   !> Checking function for atmosphere index
   !!
   !! \return .true. if index is in proper range (1 through num_inst_atm)

   logical function atm_index_ok(inst_index)

      implicit none
         
      integer, optional, intent(in) :: inst_index

      atm_index_ok = .false.

      if (num_inst_atm > 0) then
         if (.not. present(inst_index)) then
            if (num_inst_atm == 1) atm_index_ok = .true.
         else if ((inst_index > 0) .and. (inst_index <= num_inst_atm)) then
            atm_index_ok = .true.           
         end if
      end if
      
   end function atm_index_ok

      
   !> Checking function for land index
   !!
   !! \return .true. if index is in proper range (1 through num_inst_lnd)

   logical function lnd_index_ok(inst_index)

      implicit none
         
      integer, optional, intent(in) :: inst_index

      lnd_index_ok = .false.

      if (num_inst_lnd > 0) then
         if (.not. present(inst_index)) then
            if (num_inst_lnd == 1) lnd_index_ok = .true.
         else if ((inst_index > 0) .and. (inst_index <= num_inst_lnd)) then
            lnd_index_ok = .true.
         end if
      end if
      
   end function lnd_index_ok


   !> Checking function for ocean index
   !!
   !! \return .true. if index is in proper range (1 through num_inst_ocn)

   logical function ocn_index_ok(inst_index)

      implicit none
         
      integer, optional, intent(in) :: inst_index

      ocn_index_ok = .false.

      if (num_inst_ocn > 0) then
         if (.not. present(inst_index)) then
            if (num_inst_ocn == 1) ocn_index_ok = .true.
         else if ((inst_index > 0) .and. (inst_index <= num_inst_ocn)) then
            ocn_index_ok = .true.
         end if
      end if
      
   end function ocn_index_ok

      
   !> Checking function for ice index
   !!
   !! \return .true. if index is in proper range (1 through num_inst_ice)

   logical function ice_index_ok(inst_index)

      implicit none
         
      integer, optional, intent(in) :: inst_index

      ice_index_ok = .false.

      if (num_inst_ice > 0) then
         if (.not. present(inst_index)) then
            if (num_inst_ice == 1) ice_index_ok = .true.
         else if ((inst_index > 0) .and. (inst_index <= num_inst_ice)) then
            ice_index_ok = .true.
         end if
      end if
      
   end function ice_index_ok


   !> Determine if instance index for a given component is valid
   !!
   !! Reports if the instance index is in the correct range for this 
   !! component type

   logical function comp_index_ok(comp_type_id, inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush

      implicit none

      integer, intent(in) :: comp_type_id
      integer, intent(in), optional :: inst_index

      logical :: index_ok
      
      character(len=*), parameter :: sub_name = '(seq_multiinst_comp_index_ok)'

      if (.not. comp_type_ok(comp_type_id)) then
         write(logunit,fmt=*) trim(sub_name) &
              // "Error : Unrecognized component type ID", comp_type_id
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      index_ok = .false.

      select case (comp_type_id)
         case (CPL_COMP_TYPE_ID)
            if (present(inst_index)) then
               if (inst_index > 1) then
                  write(logunit,fmt=*) trim(sub_name) &
                       // " Error : Only one instance of coupler allowed", &
                       inst_index
                  call shr_sys_flush(logunit)
                  call shr_sys_abort()
               end if
            end if

            index_ok = .true.

         case (ATM_COMP_TYPE_ID)
            index_ok = atm_index_ok(inst_index)

         case (ICE_COMP_TYPE_ID)
            index_ok = ice_index_ok(inst_index)

         case (LND_COMP_TYPE_ID)
            index_ok = lnd_index_ok(inst_index)

         case (OCN_COMP_TYPE_ID)
            index_ok = ocn_index_ok(inst_index)

         case default
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Unsupported component type ID", comp_type_id
            call shr_sys_flush(logunit)
            call shr_sys_abort()
      end select

      comp_index_ok = index_ok
      
   end function comp_index_ok


   !> Get the number of instances for a given component
   !!
   !! Returns the number of instances of the component specified by 
   !! comp_type_id

   integer function get_num_comp_inst(comp_type_id)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush

      implicit none

      integer, intent(in) :: comp_type_id

      character(len=*), parameter :: sub_name &
           = '(seq_multiinst_get_comp_num_inst)'

      if (.not. comp_type_ok(comp_type_id)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Unrecognized component type ID", comp_type_id
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      select case (comp_type_id)
         case (CPL_COMP_TYPE_ID)
            get_num_comp_inst = 1

         case (ATM_COMP_TYPE_ID)
            get_num_comp_inst = num_inst_atm

         case (ICE_COMP_TYPE_ID)
            get_num_comp_inst = num_inst_ice

         case (LND_COMP_TYPE_ID)
            get_num_comp_inst = num_inst_lnd

         case (OCN_COMP_TYPE_ID)
            get_num_comp_inst = num_inst_ocn

         case default
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Unsupported component type ID", comp_type_id
            call shr_sys_flush(logunit)
            call shr_sys_abort()
      end select
      
   end function get_num_comp_inst


   !> Component and instance index determination function
   !!
   !! Computes the communicator type and instnce communicator index from
   !! the communications ID number (see seq_comm_mct.F90).  The instance
   !! communicator index corresponds to the instance index for the physical
   !! component instances.

   subroutine get_comm_type_index(comm_id, communicator_type_index, &
                                  instance_communicator_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
                                  
      implicit none

      integer, intent(in) :: comm_id
      integer, optional, intent(out) :: communicator_type_index
      integer, optional, intent(out) :: instance_communicator_index

      character(len=*), parameter :: sub_name = '(get_comm_type_index)'
      
      integer :: local_comm_type_index
      integer :: local_inst_comm_index

      local_comm_type_index = -1
      local_inst_comm_index = -1

      if (comm_id == GLOID) then
         local_comm_type_index = COMM_TYPE_ID_GLOBAL
         local_inst_comm_index = 0  !! Hmmm....
      else if (comm_id == CPLID) then
         local_comm_type_index = COMM_TYPE_ID_CPL
         local_inst_comm_index = 0  !! Hmmm....
      else if ((comm_id >= ATM_start_id) &
               .and. (comm_id <= ATM_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_ATM
         local_inst_comm_index = comm_id - (ATM_start_id - 1)
      else if ((comm_id >= CPLATM_start_id) &
               .and. (comm_id <= CPLATM_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_CPLATM
         local_inst_comm_index = comm_id - (CPLATM_start_id - 1)
      else if ((comm_id >= LND_start_id) &
               .and. (comm_id <= LND_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_LND
         local_inst_comm_index = comm_id - (LND_start_id - 1)
      else if ((comm_id >= CPLLND_start_id) &
               .and. (comm_id <= CPLLND_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_CPLLND
         local_inst_comm_index = comm_id - (CPLLND_start_id - 1)
      else if ((comm_id >= OCN_start_id) &
               .and. (comm_id <= OCN_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_OCN
         local_inst_comm_index = comm_id - (OCN_start_id - 1)
      else if ((comm_id >= CPLOCN_start_id) &
               .and. (comm_id <= CPLOCN_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_CPLOCN
         local_inst_comm_index = comm_id - (CPLOCN_start_id - 1)
      else if ((comm_id >= ICE_start_id) &
               .and. (comm_id <= ICE_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_ICE
         local_inst_comm_index = comm_id - (ICE_start_id - 1)
      else if ((comm_id >= CPLICE_start_id) &
               .and. (comm_id <= CPLICE_last_id)) then
         local_comm_type_index = COMM_TYPE_ID_CPLICE
         local_inst_comm_index = comm_id - (CPLICE_start_id - 1)
      else
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Communications ID not recognized"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if
      
      if (present(communicator_type_index)) then
         communicator_type_index = local_comm_type_index
      end if
                  
      if (present(instance_communicator_index)) then
         instance_communicator_index = local_inst_comm_index
      end if
      
   end subroutine get_comm_type_index


   !> Global ID access function
   !!
   !! Returns unique ID for global MPI context (used in seq_comm_mct)

   integer function get_GLOID()

      implicit none
         
      get_GLOID = GLOID
      
   end function get_GLOID

   
   !> Coupler ID access function
   !!
   !! Returns unique ID for coupler component (used in seq_comm_mct)

   integer function get_CPLID()

      implicit none
         
      get_CPLID = CPLID
      
   end function get_CPLID


   !> Atmosphere ID access function
   !!
   !! Returns unique ID for atmosphere instance (used in seq_comm_mct)

   integer function get_ATMID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_atmid)"

      if (.not. present(inst_index)) then
         if (num_inst_atm > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Atmosphere instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. atm_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper atmosphere instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_ATMID = ATM_start_id + (work_inst_index - 1)
      
   end function get_ATMID


   !> Atmosphere-coupler ID access function
   !!
   !! Returns unique ID for atmosphere-coupler communicator (used in
   !! seq_comm_mct)

   integer function get_CPLATMID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_cplatmid)"

      if (.not. present(inst_index)) then
         if (num_inst_atm > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Atmosphere instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. atm_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper atmosphere instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_CPLATMID = CPLATM_start_id + (work_inst_index - 1)
      
   end function get_CPLATMID


   !> Land ID access function
   !!
   !! Returns unique ID for land instance (used in seq_comm_mct)

   integer function get_LNDID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index
   
      character(*), parameter :: sub_name = "(get_lndid)"

      if (.not. present(inst_index)) then
         if (num_inst_lnd > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Land instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. lnd_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper land instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_LNDID = LND_start_id + (work_inst_index - 1)
      
   end function get_LNDID


   !> Land-coupler ID access function
   !!
   !! Returns unique ID for land-coupler communicator (used in seq_comm_mct)

   integer function get_CPLLNDID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_cpllndid)"

      if (.not. present(inst_index)) then
         if (num_inst_lnd > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Land instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. lnd_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper land instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_CPLLNDID = CPLLND_start_id + (work_inst_index - 1)
      
   end function get_CPLLNDID


   !> Ocean ID access function
   !!
   !! Returns unique ID for ocean instance (used in seq_comm_mct)

   integer function get_OCNID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index
   
      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_ocnid)"

      if (.not. present(inst_index)) then
         if (num_inst_ocn > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Ocean instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. ocn_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper ocean instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_OCNID = OCN_start_id + (work_inst_index - 1)
      
   end function get_OCNID


   !> Ocean-coupler ID access function
   !!
   !! Returns unique ID for ocean-coupler communicator (used in seq_comm_mct)

   integer function get_CPLOCNID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_cplocnid)"

      if (.not. present(inst_index)) then
         if (num_inst_ocn > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Ocean instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. ocn_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper ocean instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_CPLOCNID = CPLOCN_start_id + (work_inst_index - 1)
      
   end function get_CPLOCNID


   !> Ice ID access function
   !!
   !! Returns unique ID for ice instance (used in seq_comm_mct)

   integer function get_ICEID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_iceid)"

      if (.not. present(inst_index)) then
         if (num_inst_ice > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Sea-ice instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. ice_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper ice instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_ICEID = ICE_start_id + (work_inst_index - 1)
      
   end function get_ICEID


   !> Ice-coupler ID access function
   !!
   !! Returns unique ID for ice-coupler communicator (used in seq_comm_mct)

   integer function get_CPLICEID(inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      integer, optional, intent(in) :: inst_index

      integer :: work_inst_index

      character(*), parameter :: sub_name = "(get_cpliceid)"

      if (.not. present(inst_index)) then
         if (num_inst_ice > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Ice instance index required"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         work_inst_index = 1
      else if (.not. ice_index_ok(inst_index)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Improper ice instance index", inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      else
         work_inst_index = inst_index
      end if
                     
      get_CPLICEID = CPLICE_start_id + (work_inst_index - 1)
      
   end function get_CPLICEID

                 
   !> Global name access function
   !!
   !! Copies the global name into name_string
   
   subroutine get_global_name(name_string)

      implicit none

      character(len=max_inst_name_len), intent(out) :: name_string

      name_string = DEFAULT_GLOBAL_NAME

   end subroutine get_global_name

   
   !> Coupler name access function
   !!
   !! Copies the coupler name into name_string

   subroutine get_coupler_name(name_string)

      implicit none

      character(len=max_inst_name_len), intent(out) :: name_string

      name_string = DEFAULT_CPL_NAME
   
   end subroutine get_coupler_name


   !> Atmosphere instance name access function
   !!
   !! Copies the specified atmosphere instance name into inst_name_string and
   !! the component-coupler name into cpl_inst_name_string

   subroutine get_atm_name(inst_name_string, cpl_inst_name_string, &
                           inst_index_string, inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      character(len=max_inst_name_len), optional, intent(out) &
           :: inst_name_string
      character(len=max_inst_name_len), optional, intent(out) &
           :: cpl_inst_name_string
      character(len=max_inst_index_len), optional, intent(out) &
           :: inst_index_string
      integer, optional, intent(in) :: inst_index

      character(*), parameter :: sub_name = '(seq_multiinst_atm_name)'
      integer :: local_index

      if (num_inst_atm < 1) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : No atmosphere instances present"
         call shr_sys_flush(logunit)
         call shr_sys_abort()

      else if (.not. present(inst_index)) then
         if (num_inst_atm > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Multiple atmosphere instances present"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         local_index = 1

      else
         if ((inst_index < 1) .or. (inst_index > num_inst_atm)) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Atmosphere instance index out of range", &
                 inst_index
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if
                     
         local_index = inst_index
      end if
                  
      if (present(inst_name_string)) then
         inst_name_string = trim(ATM_name_list(local_index))
      end if

      if (present(cpl_inst_name_string)) then
         cpl_inst_name_string = trim(CPLATM_name_list(local_index))
      end if

      if (present(inst_index_string)) then
         inst_index_string = trim(ATM_index_string_list(local_index))
      end if       

   end subroutine get_atm_name
      

   !> Land instance name access function
   !!
   !! Copies the specified land instance name into inst_name_string and
   !! the component-coupler name into cpl_inst_name_string

   subroutine get_lnd_name(inst_name_string, cpl_inst_name_string, &
                           inst_index_string, inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      character(len=max_inst_name_len), optional, intent(out) &
           :: inst_name_string
      character(len=max_inst_name_len), optional, intent(out) &
           :: cpl_inst_name_string
      character(len=max_inst_index_len), optional, intent(out) &
           :: inst_index_string
      integer, optional, intent(in) :: inst_index

      character(*), parameter :: sub_name = '(seq_multiinst_lnd_name)'
      integer :: local_index

      if (num_inst_lnd < 1) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : No land instances present"
         call shr_sys_flush(logunit)
         call shr_sys_abort()

      else if (.not. present(inst_index)) then
         if (num_inst_lnd > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Multiple land instances present"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         local_index = 1

      else
         if ((inst_index < 1) .or. (inst_index > num_inst_lnd)) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Land instance index out of range", inst_index
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if
                     
         local_index = inst_index
      end if
                  
      if (present(inst_name_string)) then
         inst_name_string = trim(LND_name_list(local_index))
      end if

      if (present(cpl_inst_name_string)) then
         cpl_inst_name_string = trim(CPLLND_name_list(local_index))
      end if

      if (present(inst_index_string)) then
         inst_index_string = trim(LND_index_string_list(local_index))
      end if       

   end subroutine get_lnd_name
   
      
   !> Ocean instance name access function
   !!
   !! Copies the specified ocean instance name into inst_name_string and
   !! the component-coupler name into cpl_inst_name_string

   subroutine get_ocn_name(inst_name_string, cpl_inst_name_string, &
                           inst_index_string, inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      character(len=max_inst_name_len), optional, intent(out) &
           :: inst_name_string
      character(len=max_inst_name_len), optional, intent(out) &
           :: cpl_inst_name_string
      character(len=max_inst_index_len), optional, intent(out) &
           :: inst_index_string
      integer, optional, intent(in) :: inst_index

      character(*), parameter :: sub_name = '(seq_multiinst_ocn_name)'
      integer :: local_index

      if (num_inst_ocn < 1) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : No ocean instances present"
         call shr_sys_flush(logunit)
         call shr_sys_abort()

      else if (.not. present(inst_index)) then
         if (num_inst_ocn > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Multiple ocean instances present"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         local_index = 1

      else
         if ((inst_index < 1) .or. (inst_index > num_inst_ocn)) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Ocean instance index out of range", inst_index
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if
                     
         local_index = inst_index
      end if
                  
      if (present(inst_name_string)) then
         inst_name_string = trim(OCN_name_list(local_index))
      end if

      if (present(cpl_inst_name_string)) then
         cpl_inst_name_string = trim(CPLOCN_name_list(local_index))
      end if

      if (present(inst_index_string)) then
         inst_index_string = trim(OCN_index_string_list(local_index))
      end if       

   end subroutine get_ocn_name
   
      
   !> Ice instance name access function
   !!
   !! Copies the specified ice instance name into inst_name_string and
   !! the component-coupler name into cpl_inst_name_string

   subroutine get_ice_name(inst_name_string, cpl_inst_name_string, &
                           inst_index_string, inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   
      implicit none

      character(len=max_inst_name_len), optional, intent(out) &
           :: inst_name_string
      character(len=max_inst_name_len), optional, intent(out) &
           :: cpl_inst_name_string
      character(len=max_inst_index_len), optional, intent(out) &
           :: inst_index_string
      integer, optional, intent(in) :: inst_index

      character(*), parameter :: sub_name = '(seq_multiinst_ice_name)'
      integer :: local_index

      if (num_inst_ice < 1) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : No ice instances present"
         call shr_sys_flush(logunit)
         call shr_sys_abort()

      else if (.not. present(inst_index)) then
         if (num_inst_ice > 1) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Multiple ice instances present"
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if

         local_index = 1

      else
         if ((inst_index < 1) .or. (inst_index > num_inst_ice)) then
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Ice instance index out of range", inst_index
            call shr_sys_flush(logunit)
            call shr_sys_abort()
         end if
                     
         local_index = inst_index
      end if
                  
      if (present(inst_name_string)) then
         inst_name_string = trim(ICE_name_list(local_index))
      end if

      if (present(cpl_inst_name_string)) then
         cpl_inst_name_string = trim(CPLICE_name_list(local_index))
      end if

      if (present(inst_index_string)) then
         inst_index_string = trim(ICE_index_string_list(local_index))
      end if

   end subroutine get_ice_name
   

   !> General component instance name access function
   !!
   !! \param[in] comp_type_id Enumerated component type ID
   !! \param[out] inst_name_string Full name of the instance (e.g., "atm.2")
   !! \param[out] cpl_inst_name_string Full name with coupler ("cplatm.2")
   !! \param[out] inst_index_string String form of the instance index ("2")
   !! \param[in] inst_index Instance index of component (required for multiple)
   !!
   !! Copies the specified component instance name into inst_name_string and
   !! the component-coupler name into cpl_inst_name_string

   subroutine get_comp_name(comp_type_id, inst_name_string, &
                            cpl_inst_name_string, inst_index_string, &
                            inst_index)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush

      implicit none

      integer, intent(in) :: comp_type_id
      
      character(len=max_inst_name_len), optional, intent(out) &
           :: inst_name_string
      character(len=max_inst_name_len), optional, intent(out) &
           :: cpl_inst_name_string
      character(len=max_inst_index_len), optional, intent(out) &
           :: inst_index_string
      integer, optional, intent(in) :: inst_index

      character(len=*), parameter :: sub_name = '(seq_multiinst_comp_name)'

      if (.not. comp_type_ok(comp_type_id)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Unrecognized component type ID", comp_type_id
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      select case (comp_type_id)
         case (CPL_COMP_TYPE_ID)
            if (present(inst_name_string)) then
               call get_coupler_name(inst_name_string)
            end if

            if (present(cpl_inst_name_string)) then
               cpl_inst_name_string = ""
            end if
            
            if (present(inst_index_string)) then
               inst_index_string = ""
            end if

         case (ATM_COMP_TYPE_ID)
            call get_atm_name(inst_name_string, cpl_inst_name_string, &
                              inst_index_string, inst_index)
         
         case (ICE_COMP_TYPE_ID)
            call get_ice_name(inst_name_string, cpl_inst_name_string, &
                              inst_index_string, inst_index)
         
         case (LND_COMP_TYPE_ID)
            call get_lnd_name(inst_name_string, cpl_inst_name_string, &
                              inst_index_string, inst_index)
         
         case (OCN_COMP_TYPE_ID)
            call get_ocn_name(inst_name_string, cpl_inst_name_string, &
                              inst_index_string, inst_index)

         case default
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Unsupported component type ID", comp_type_id
            call shr_sys_flush(logunit)
            call shr_sys_abort()
      end select
      
   end subroutine get_comp_name


   !> Retrieve base component name using enumerated component type ID
   !!
   !! \param[in] comp_type_id Enumerated ID of component
   !! \param[out] comp_prefix Returned base component name ("atm", "ice", etc.)
   
   subroutine get_comp_prefix(comp_type_id, comp_prefix)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush

      implicit none
     
      !> Enumerated component ID
      integer, intent(in) :: comp_type_id

      !> Base component name
      character(len=max_prefix_len), intent(out) :: comp_prefix

      character(len=*), parameter :: sub_name = '(seq_multiinst_comp_type)'

      select case (comp_type_id)
         case (CPL_COMP_TYPE_ID)
            comp_prefix = default_cpl_name

         case (ATM_COMP_TYPE_ID)
            comp_prefix = default_atm_name_prefix

         case (ICE_COMP_TYPE_ID)
            comp_prefix = default_ice_name_prefix

         case (LND_COMP_TYPE_ID)
            comp_prefix = default_lnd_name_prefix

         case (OCN_COMP_TYPE_ID)
            comp_prefix = default_ocn_name_prefix

         case default
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Unsupported component type ID", comp_type_id
            call shr_sys_flush(logunit)
            call shr_sys_abort()
      end select

   end subroutine get_comp_prefix


   !> Return enumerated component type ID from a base component name
   !!
   !! \param[in] comp_name Base name of component ("atm", "ice", etc.)
   !! \param[out] comp_type_id Enumerated component type ID

   subroutine get_comp_type(comp_name, comp_type_id)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush

      implicit none
     
      character(len=*), intent(in) :: comp_name
      integer, intent(out) :: comp_type_id

      character(len=*), parameter :: sub_name = '(seq_multiinst_comp_type)'

      !! SHOULD WE BE CONCERNED WITH INSTANCE INDEXES???

      if (comp_name == default_cpl_name) then
         comp_type_id = CPL_COMP_TYPE_ID
      else if (comp_name == default_atm_name_prefix) then
         comp_type_id = ATM_COMP_TYPE_ID
      else if (comp_name == default_ice_name_prefix) then
         comp_type_id = ICE_COMP_TYPE_ID
      else if (comp_name == default_lnd_name_prefix) then
         comp_type_id = LND_COMP_TYPE_ID
      else if (comp_name == default_ocn_name_prefix) then
         comp_type_id = OCN_COMP_TYPE_ID
      else
         write(logunit,fmt=*) sub_name &
              // " ERROR - Unrecognized component name " // comp_name
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

   end subroutine get_comp_type


   !> Checker for valid component type IDs
   !!
   !! \param[in] comp_type_id Component type ID
   !! \param[in] physical_only Set to true to ignore non-physical components
   !! \return True if comp_type_id is valid, False otherwise
   !!
   !! Determines if the value of comp_type_id corresponds to a valid 
   !! component type.  If the physical_only argument is set to .true.,
   !! flag non-physical components ("cpl", "global") as invalid.  (The
   !! default for physical_only is .false..)

   logical function comp_type_ok(comp_type_id, physical_only)

     implicit none

     integer, intent(in) :: comp_type_id
     logical, intent(in), optional :: physical_only

     logical :: phys_only

     comp_type_ok = .false.
     phys_only = .false.

     if (present(physical_only)) then
        phys_only = physical_only
     end if

     if ((comp_type_id >= COMP_TYPE_ID_MIN) &
          .and. (comp_type_id <= COMP_TYPE_ID_MAX)) then
        if (phys_only) then
           if (comp_type_id /= CPL_COMP_TYPE_ID) then
              comp_type_ok = .true.
           end if
        else
           comp_type_ok = .true.
        end if
     end if

   end function comp_type_ok


   !> Routine for updating all random component instance indexes
   !!
   !! Update the random instance states to their next values and send the
   !! settings to the log.  (Logging occurs whether or not the random
   !! instance merge routines are used.)

   subroutine next_random_inst_all

     call next_random_atm_inst()
     call next_random_ice_inst()
     call next_random_lnd_inst()
     call next_random_ocn_inst()

     call log_random_states(verbose=.true.)

   end subroutine next_random_inst_all


   !> Routine for updating current random atmosphere instance index

   subroutine next_random_atm_inst

     use seq_random_mod, only : PM32_KIND_REAL, ParkMiller32_next_random_num, &
                                ParkMiller32_current_random_num

     implicit none

     real(kind=PM32_KIND_REAL) :: rand_value
     integer :: inst_idx

     if (num_inst_atm > 1) then
        call ParkMiller32_next_random_num(random_atm_state)
        rand_value = ParkMiller32_current_random_num(random_atm_state)

        inst_idx = int(real(num_inst_atm) * rand_value) + 1

        if (inst_idx < 1) then
           inst_idx = 1
        else if (inst_idx > num_inst_atm) then
           inst_idx = num_inst_atm
        end if
     else if (num_inst_atm > 0) then
        inst_idx = 1
     else
        inst_idx = 0
     end if

     random_atm_inst = inst_idx

   end subroutine next_random_atm_inst


   !> Routine for updating current random sea ice instance index

   subroutine next_random_ice_inst

     use seq_random_mod, only : PM32_KIND_REAL, ParkMiller32_next_random_num, &
                                ParkMiller32_current_random_num

     implicit none

     real(kind=PM32_KIND_REAL) :: rand_value
     integer :: inst_idx

     if (num_inst_ice > 1) then
        call ParkMiller32_next_random_num(random_ice_state)
        rand_value = ParkMiller32_current_random_num(random_ice_state)

        inst_idx = int(real(num_inst_ice) * rand_value) + 1

        if (inst_idx < 1) then
           inst_idx = 1
        else if (inst_idx > num_inst_ice) then
           inst_idx = num_inst_ice
        end if
     else if (num_inst_ice > 0) then
        inst_idx = 1
     else
        inst_idx = 0
     end if

     random_ice_inst = inst_idx

   end subroutine next_random_ice_inst


   !> Routine for updating current random land instance index

   subroutine next_random_lnd_inst

     use seq_random_mod, only : PM32_KIND_REAL, ParkMiller32_next_random_num, &
                                ParkMiller32_current_random_num

     implicit none

     real(kind=PM32_KIND_REAL) :: rand_value
     integer :: inst_idx

     if (num_inst_lnd > 1) then
        call ParkMiller32_next_random_num(random_lnd_state)
        rand_value = ParkMiller32_current_random_num(random_lnd_state)

        inst_idx = int(real(num_inst_lnd) * rand_value) + 1

        if (inst_idx < 1) then
           inst_idx = 1
        else if (inst_idx > num_inst_lnd) then
           inst_idx = num_inst_lnd
        end if
     else if (num_inst_lnd > 0) then
        inst_idx = 1
     else
        inst_idx = 0
     end if

     random_lnd_inst = inst_idx

   end subroutine next_random_lnd_inst


   !> Routine for updating current random ocean instance index

   subroutine next_random_ocn_inst

     use seq_random_mod, only : PM32_KIND_REAL, ParkMiller32_next_random_num, &
                                ParkMiller32_current_random_num

     implicit none

     real(kind=PM32_KIND_REAL) :: rand_value
     integer :: inst_idx

     if (num_inst_ocn > 1) then
        call ParkMiller32_next_random_num(random_ocn_state)
        rand_value = ParkMiller32_current_random_num(random_ocn_state)

        inst_idx = int(real(num_inst_ocn) * rand_value) + 1

        if (inst_idx < 1) then
           inst_idx = 1
        else if (inst_idx > num_inst_ocn) then
           inst_idx = num_inst_ocn
        end if
     else if (num_inst_ocn > 0) then
        inst_idx = 1
     else
        inst_idx = 0
     end if

     random_ocn_inst = inst_idx

   end subroutine next_random_ocn_inst


   !> Accessor function for current random atmosphere instance index

   integer function current_random_atm_inst()

     current_random_atm_inst = random_atm_inst

   end function current_random_atm_inst


   !> Accessor function for current random sea ice instance index

   integer function current_random_ice_inst()

     current_random_ice_inst = random_ice_inst

   end function current_random_ice_inst


   !> Accessor function for current random land instance index

   integer function current_random_lnd_inst()

     current_random_lnd_inst = random_lnd_inst

   end function current_random_lnd_inst


   !> Accessor function for current random ocean instance index

   integer function current_random_ocn_inst()

     current_random_ocn_inst = random_ocn_inst

   end function current_random_ocn_inst


   !> General component random instance access function
   !!
   !! Copies the specified component instance name into inst_name_string and
   !! the component-coupler name into cpl_inst_name_string

   integer function current_random_comp_inst(comp_type_id)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush

      implicit none

      integer, intent(in) :: comp_type_id
      
      character(len=*), parameter :: sub_name &
           = '(seq_multiinst_current_random_inst)'

      if (.not. comp_type_ok(comp_type_id)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Unrecognized component type ID", comp_type_id
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      select case (comp_type_id)
         case (ATM_COMP_TYPE_ID)
            current_random_comp_inst = current_random_atm_inst()

         case (ICE_COMP_TYPE_ID)
            current_random_comp_inst = current_random_ice_inst()

         case (LND_COMP_TYPE_ID)
            current_random_comp_inst = current_random_lnd_inst()

         case (OCN_COMP_TYPE_ID)
            current_random_comp_inst = current_random_ocn_inst()

         case default
            write(logunit,fmt=*) trim(sub_name) &
                 // " Error : Unsupported component type ID", comp_type_id
            call shr_sys_flush(logunit)
            call shr_sys_abort()
      end select
      
   end function current_random_comp_inst
      

end module seq_multiinst_mod
