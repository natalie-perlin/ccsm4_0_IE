!===============================================================================
! SVN $Id: datm_diag.F90 9774 2008-05-15 01:33:03Z tcraig $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_diag.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_diag -- contains diagnostic routines
!
! !DESCRIPTION:
!    Contains diagnostic routines.
!
! !REVISION HISTORY:
!    2004-Dec-xx - B. Kauffman, initial placeholder
!
! !INTERFACE: ------------------------------------------------------------------

module datm_diag

   use shr_sys_mod    ! shared system calls

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle type and methods

   use datm_data      ! holds global/public data
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   implicit none

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_diag_doDiagnos ! do diagnostics

! !PUBLIC DATA MEMBERS:

  ! none

!EOP 

   integer(IN),parameter :: debug = 0 ! internal debug level

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_init_doDiagnos -- datm diagnostic routine
!
! !DESCRIPTION:
!    datm diagnostic routine.
!
! !REVISION HISTORY:
!    2004-Dec-xx - B. Kauffman, initial placeholder
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine datm_diag_doDiagnos()

   implicit none 

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_diag_doDiagnos) "
   character(*),parameter :: F00     = "('(datm_diag_doDiagnos) ',8a)"

!-------------------------------------------------------------------------------    
!
!-------------------------------------------------------------------------------    

   if (debug>0 .and. dloglevel > 0) write(dlogunit,F00) "No functionality in this rouitne."

end subroutine datm_diag_doDiagnos

!===============================================================================
end module datm_diag
