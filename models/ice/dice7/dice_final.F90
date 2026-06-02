!===============================================================================
! SVN: $Id: dice_final.F90 9779 2008-05-15 01:58:18Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_final.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_final -- contains driver for finalization phase
!
! !DESCRIPTION:
!     This module contains the driver for finalization phase of model execution
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_final

   use shr_sys_mod   ! shared system calls
   use shr_date_mod  ! shared date type and methods
   use shr_cal_mod   ! shared calendar type and methods

   use dshr_kind     ! kinds for strong typing
   use dshr_domain   ! domain type and methods
   use dshr_bundle   ! bundle
   use dshr_hist     ! history module
   use dshr_rest     ! restart

   use dice_data     ! holds global/public data
   use dice_control  ! control logic/flags
   use dice_diag     ! diagnostics
   use dice_data, only : dloglevel => dice_data_logLevel
   use dice_data, only : dlogunit  => dice_data_logUnit

   implicit none 

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: dice_final_finalize ! final phase wrt init-run-finalize
   public :: dice_final_setDebug ! set internal debug level
   public :: dice_final_getDebug ! get internal debug level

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
! !IROUTINE: dice_final_finalize -- encapsulates finalize phase of dice model
!
! !DESCRIPTION:
!    Encapsulates finalize phase of dice model
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine dice_final_finalize()

   implicit none 

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(dice_final_finalize) "
   character(*),parameter :: F00     = "('(dice_final_finalize) ',8a)"

!------------------------------------------------------------------------------- 
! Note: 
! o this is the same funcionality as found in pre-advance part of run phase.
!   It must be duplicated here to allow the creation of restart files, etc.,
!   on the final date & time of a run.
!------------------------------------------------------------------------------- 

   !----------------------------------------------------------------------------
   if (debug>0.and.dloglevel > 0) write(dlogunit,F00) 'create restart, history, and/or diagnostic data'
   !----------------------------------------------------------------------------
   if (dice_control_diagNow) call dice_diag_doDiagnos()
   if (dice_control_histNow) call dshr_hist_write()
   if (dice_control_restNow) then
      if (dshr_bundle_checkInit(dice_data_bunM2M)) &
         call dshr_bundle_gather(dice_data_bunM2MG,dice_data_bunM2M,dice_data_comm)
      if (dice_data_commPID==0) &
      &  call dshr_rest_write(dice_data_bunM2MG,dice_data_stream, &
      &       dice_data_date,"dice7",dice_control_caseName,dice_control_caseDesc,&
      &       dice_control_restPFile)
   end if

end subroutine dice_final_finalize

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_final_setDebug -- Set module's internal debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call dice\_final\_setDebug(1)
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_final_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(in) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(dice_final_setDebug) "
   character(*),parameter :: F01     = "('(dice_final_setDebug) ',a,i4)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine dice_final_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_final_getDebug -- return internal debug level
!
! !DESCRIPTION:
!    Return local debug level, 0 = production
!    \newline
!    General Usage: call dice\_final\_getDebug(level)
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_final_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(dice_final_getDebug) "
   character(*),parameter :: F00     = "('(dice_final_getDebug) ',a)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine dice_final_getDebug

!===============================================================================
!===============================================================================

end module dice_final

