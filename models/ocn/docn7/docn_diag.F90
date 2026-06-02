!===============================================================================
! SVN: $Id: docn_diag.F90 9781 2008-05-15 02:04:24Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_diag.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_diag -- contains diagnostic routines
!
! !DESCRIPTION:
!    Contains diagnostic routines.
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module docn_diag

   use shr_sys_mod    ! shared system calls

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle type and methods

   use docn_data      ! holds global/public data
   use docn_data, only : dloglevel => docn_data_logLevel
   use docn_data, only : dlogunit  => docn_data_logUnit

   implicit none

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: docn_diag_doDiagnos ! do diagnostics

! !PUBLIC DATA MEMBERS:

  ! none

!EOP 

   integer(IN),parameter :: debug = 0 ! internal debug level

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_init_doDiagnos -- docn diagnostic routine
!
! !DESCRIPTION:
!    docn diagnostic routine.
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine docn_diag_doDiagnos()

   implicit none 

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_diag_doDiagnos) "
   character(*),parameter :: F00     = "('(docn_diag_doDiagnos) ',8a)"

!-------------------------------------------------------------------------------    
!
!-------------------------------------------------------------------------------    

   if (debug>0 .and. dloglevel > 0) write(dlogunit,F00) "No functionality in this rouitne."

end subroutine docn_diag_doDiagnos

!===============================================================================
end module docn_diag
