!===============================================================================
! SVN: $Id: docn_final.F90 9781 2008-05-15 02:04:24Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_final.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_final -- contains driver for finalization phase
!
! !DESCRIPTION:
!     This module contains the driver for finalization phase of model execution
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module docn_final

   use shr_sys_mod   ! shared system calls
   use shr_date_mod  ! shared date type and methods
   use shr_cal_mod   ! shared calendar type and methods

   use dshr_kind     ! kinds for strong typing
   use dshr_domain   ! domain type and methods
   use dshr_bundle   ! bundle
   use dshr_hist     ! history module
   use dshr_rest     ! restart

   use docn_data     ! holds global/public data
   use docn_control  ! control logic/flags
   use docn_diag     ! diagnostics
   use docn_data, only : dloglevel => docn_data_logLevel
   use docn_data, only : dlogunit  => docn_data_logUnit

   implicit none 

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: docn_final_finalize ! final phase wrt init-run-finalize
   public :: docn_final_setDebug ! set internal debug level
   public :: docn_final_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

  ! none

!EOP 

   integer(IN),save :: debug = 0 ! internal debug level

!===============================================================================
contains
!===============================================================================
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_final_finalize -- encapsulates finalize phase of docn model
!
! !DESCRIPTION:
!    Encapsulates finalize phase of docn model
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine docn_final_finalize()

   implicit none 

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_final_finalize) "
   character(*),parameter :: F00     = "('(docn_final_finalize) ',8a)"

!------------------------------------------------------------------------------- 
! Note: 
! o this is the same funcionality as found in pre-advance part of run phase.
!   It must be duplicated here to allow the creation of restart files, etc.,
!   on the final date & time of a run.
!------------------------------------------------------------------------------- 

   !----------------------------------------------------------------------------
   if (debug>0.and.dloglevel > 0) write(dlogunit,F00) 'create restart, history, and/or diagnostic data'
   !----------------------------------------------------------------------------
   if (docn_control_diagNow) call docn_diag_doDiagnos()
   if (docn_control_histNow) call dshr_hist_write()
   if (docn_control_restNow) then
      if (dshr_bundle_checkInit(docn_data_bunM2M)) &
         call dshr_bundle_gather(docn_data_bunM2MG,docn_data_bunM2M,docn_data_comm)
      if (docn_data_commPID==0) &
      &  call dshr_rest_write(docn_data_bunM2MG,docn_data_stream, &
      &       docn_data_date,"docn7",docn_control_caseName,docn_control_caseDesc,&
      &       docn_control_restPFile)
   end if

end subroutine docn_final_finalize

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_final_setDebug -- Set module's internal debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call docn\_final\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_final_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(in) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_final_setDebug) "
   character(*),parameter :: F01     = "('(docn_final_setDebug) ',a,i4)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine docn_final_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_final_getDebug -- return internal debug level
!
! !DESCRIPTION:
!    Return local debug level, 0 = production
!    \newline
!    General Usage: call docn\_final\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_final_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_final_getDebug) "
   character(*),parameter :: F00     = "('(docn_final_getDebug) ',a)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine docn_final_getDebug

!===============================================================================

end module docn_final
