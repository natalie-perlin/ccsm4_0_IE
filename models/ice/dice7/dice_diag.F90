!===============================================================================
! SVN: $Id: dice_diag.F90 9779 2008-05-15 01:58:18Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_diag.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_diag -- contains diagnostic routines
!
! !DESCRIPTION:
!    Contains diagnostic routines.
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_diag

   use shr_sys_mod    ! shared system calls

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle type and methods

   use dice_data      ! holds global/public data
   use dice_data, only : dloglevel => dice_data_logLevel
   use dice_data, only : dlogunit  => dice_data_logUnit

   implicit none

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: dice_diag_doDiagnos ! do diagnostics

! !PUBLIC DATA MEMBERS:

  ! none

!EOP 

   integer(IN),parameter :: debug = 0 ! internal debug level

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_init_doDiagnos -- dice diagnostic routine
!
! !DESCRIPTION:
!    dice diagnostic routine.
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine dice_diag_doDiagnos()

   implicit none 

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(dice_diag_doDiagnos) "
   character(*),parameter :: F00     = "('(dice_diag_doDiagnos) ',8a)"

!-------------------------------------------------------------------------------    
!
!-------------------------------------------------------------------------------    

   if (debug>0 .and. dloglevel > 0) write(dlogunit,F00) "No functionality in this rouitne."

end subroutine dice_diag_doDiagnos

!===============================================================================
!===============================================================================

end module dice_diag

