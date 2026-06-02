!===============================================================================
! SVN $Id$
! SVN $URL$
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: clm_multiinst_mod --- Module with utilities for multi-instance CLM models
!
! !DESCRIPTION:
!
!     Utilities for dealing with multiple instances of CLM (land) models
!
! Typical usage:
!
!
! !REMARKS:
!
! !REVISION HISTORY:
!     09-Feb-2009 - Nathan C. Hearn - File creation for CAM atm. model
!     15-Oct-2014 - Natalie Perlin - adapted for CLM:  ./lnd/clm/src/main/clm_multiinst_mod.F90
!
! !INTERFACE: ------------------------------------------------------------------


module clm_multiinst_mod

   use seq_multiinst_mod, only : max_inst_index_len, max_inst_name_len

   implicit none

   private

   !! Public methods

   public :: init_multiinst_mod

   !! Public data

   integer, save, public :: inst_index
   integer, save, public :: inst_count
   character(len=max_inst_index_len), save, public :: inst_index_string

   character(len=max_inst_name_len), save, public :: inst_input_nlfilename = "lnd_in"  !! Default

   !! Private data

   logical, save :: initialized = .false.

contains

   subroutine init_multiinst_mod(cdata_a)

      use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs

      implicit none

      type(seq_cdata), intent(in) :: cdata_a

      call seq_cdata_setptrs(cdata_a, comp_inst_index=inst_index, &
                             comp_inst_count=inst_count, &
                             comp_inst_index_string=inst_index_string)

      if (inst_count > 1) then
         inst_input_nlfilename = "lnd." // trim(inst_index_string) // "_in"
      end if
                             
      initialized = .true.
!VERBOSE      write(6,*) 'tcx init_multiinst_mod ',trim(inst_input_nlfilename),inst_count,inst_index,inst_index_string

   end subroutine init_multiinst_mod

end module clm_multiinst_mod
