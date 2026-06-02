!===============================================================================
! SVN $Id$
! SVN $URL$
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: cice_multiinst_mod --- Module with utilities for multi-instance CICe models
!
! !DESCRIPTION:
!
!     Utilities for dealing with multiple instances of the CICE component
!
! Typical usage:
!
!
! !REMARKS:
!
! !REVISION HISTORY:
!     11-Sep-2009 - Nathan C. Hearn - File creation
!
! !INTERFACE: ------------------------------------------------------------------


module cice_multiinst_mod

   use seq_multiinst_mod, only : max_inst_index_len, max_inst_name_len

   implicit none

   private

   !! Public methods

   public :: init_multiinst_mod

   !! Public data

   integer, save, public :: inst_index
   integer, save, public :: inst_count
   character(len=max_inst_index_len), save, public :: inst_index_string

   character(len=max_inst_name_len), save, public :: inst_input_nlfilename = "ice_in"  !! Default

   !! Private data

   logical, save :: initialized = .false.

contains

   subroutine init_multiinst_mod(cdata_i)

      use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs

      implicit none

      type(seq_cdata), intent(in) :: cdata_i

      call seq_cdata_setptrs(cdata_i, comp_inst_index=inst_index, &
                             comp_inst_count=inst_count, &
                             comp_inst_index_string=inst_index_string)

      if (inst_count > 1) then
         inst_input_nlfilename = "ice." // trim(inst_index_string) // "_in"
      end if
                             
      initialized = .true.

   end subroutine init_multiinst_mod

end module cice_multiinst_mod
