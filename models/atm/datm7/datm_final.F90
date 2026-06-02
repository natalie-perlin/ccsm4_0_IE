!===============================================================================
! SVN: $Id: datm_final.F90 9774 2008-05-15 01:33:03Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_final.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_final -- contains driver for finalization phase
!
! !DESCRIPTION:
!     This module contains the driver for finalization phase of model execution
!
! !REVISION HISTORY:
!    2005-Jun-16 - B. Kauffman - first verion used in coupled mode
!
! !INTERFACE: ------------------------------------------------------------------

module datm_final

   use shr_sys_mod   ! shared system calls
   use shr_date_mod  ! shared date type and methods
   use shr_cal_mod   ! shared calendar type and methods

   use dshr_kind     ! kinds for strong typing
   use dshr_domain   ! domain type and methods
   use dshr_bundle   ! bundle
   use dshr_hist     ! history module
   use dshr_rest     ! restart

   use datm_data     ! holds global/public data
   use datm_control  ! control logic/flags
   use datm_diag     ! diagnostics
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   implicit none 

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_final_finalize ! final phase wrt init-run-finalize
   public :: datm_final_setDebug ! set internal debug level
   public :: datm_final_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

  ! none

!EOP 

   integer(IN),save :: debug = 0 ! internal debug level

   save

!===============================================================================
contains
!===============================================================================
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_final_finalize -- encapsulates finalize phase of datm model
!
! !DESCRIPTION:
!    Encapsulates finalize phase of datm model
!
! !REVISION HISTORY:
!    2005-Jun-17 - B. Kauffman - first functional version in coupled mode
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine datm_final_finalize()

   implicit none 

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_final_finalize) "
   character(*),parameter :: F00     = "('(datm_final_finalize) ',8a)"

!------------------------------------------------------------------------------- 
! Note: 
! o this is the same funcionality as found in pre-advance part of run phase.
!   It must be duplicated here to allow the creation of restart files, etc.,
!   on the final date & time of a run.
!------------------------------------------------------------------------------- 

   !----------------------------------------------------------------------------
   if (debug>0) write(dlogunit,F00) 'create restart, history, and/or diagnostic data'
   !----------------------------------------------------------------------------
   if (datm_control_diagNow) call datm_diag_doDiagnos()
   if (datm_control_histNow) call dshr_hist_write()
   if (datm_control_restNow) then
      if (dshr_bundle_checkInit(datm_data_bunM2M)) &
         call dshr_bundle_gather(datm_data_bunM2MG,datm_data_bunM2M,datm_data_comm)
      if (datm_data_commPID==0) &
      &  call dshr_rest_write(datm_data_bunM2MG,datm_data_stream, &
      &       datm_data_date,"datm7",datm_control_caseName,datm_control_caseDesc,&
      &       datm_control_restPFile)
   end if

end subroutine datm_final_finalize

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_final_setDebug -- Set module's internal debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call datm\_final\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_final_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(in) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_final_setDebug) "
   character(*),parameter :: F01     = "('(datm_final_setDebug) ',a,i4)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   write(dlogunit,F01) "debug level reset to ",level

end subroutine datm_final_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_final_getDebug -- return internal debug level
!
! !DESCRIPTION:
!    Return local debug level, 0 = production
!    \newline
!    General Usage: call datm\_final\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_final_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_final_getDebug) "
   character(*),parameter :: F00     = "('(datm_final_getDebug) ',a)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine datm_final_getDebug

!===============================================================================

end module datm_final
