!===============================================================================
! SVN: $Id: docn_control.F90 11580 2008-09-08 03:14:50Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_control.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_control -- handles control logic, defines and sets control flags
!
! !DESCRIPTION:
!    Define, set, or update control flags indicating when restart, history,
!    diagnostic data should be created, when the model should stop, etc.
!
! !REMARKS:
!   control flags may be set based on the the values of
!   o dshr namelist variables
!   o docn namelist variables
!   o control flags received from the cpl
!   o current model date
!   o other sources could be added
!
!   o This routine should be called every time any of it's input data is modified,
!   This would be after reading input namelist files (on startup only), and
!   every time the model date is advanced.
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------


module docn_control 

   use shr_sys_mod    ! shared system calls
   use shr_date_mod   ! date type and methods

   use dshr_kind      ! kinds for strong typing
   use dshr_nml       ! dshr namelist type & methods

   use docn_nml       ! docn namelist type & methods
   use docn_data      ! docn "global" data
   use docn_data, only : dloglevel => docn_data_logLevel
   use docn_data, only : dlogunit  => docn_data_logUnit

   implicit none

   private ! default private

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: docn_control_flagUpdate     ! update control flags
   public :: docn_control_tStampWrite    ! write tStamp to stdout
   public :: docn_control_log2int        ! converts logical to integer
   public :: docn_control_int2log        ! converts integer to logical
   public :: docn_control_setDebug       ! set internal debug level
   public :: docn_control_getDebug       ! get internal debug level

! !PUBLIC DATA MEMBERS:

   !----- the control flags -----
   logical      ,public,save :: docn_control_stopNow   ! T => stop model now
   logical      ,public,save :: docn_control_stopEOD   ! T => stop model at end of day
   logical      ,public,save :: docn_control_restNow   ! T => create restart data now
   logical      ,public,save :: docn_control_restEOD   ! T => create restart data at end of day
   logical      ,public,save :: docn_control_histNow   ! T => create history data now
   logical      ,public,save :: docn_control_histEOD   ! T => create history data at end of day
   logical      ,public,save :: docn_control_histTav   ! T => create time avg history data
   logical      ,public,save :: docn_control_diagNow   ! T => create diagnostic data now
   logical      ,public,save :: docn_control_diagEOD   ! T => create diagnostic data now

   character(CL),public,save :: docn_control_caseName  ! case name
   character(CL),public,save :: docn_control_caseDesc  ! case description
   character(CS),public,save :: docn_control_restType  ! restart type (initial xor continue)
   character(CL),public,save :: docn_control_mssDir    ! mss/archival dir for output files
   character(CL),public,save :: docn_control_restPFile ! restart pointer file name
   logical      ,public,save :: docn_control_mssRmLf   ! rm stream file after used/closed

   integer(IN)  ,public,save :: docn_control_debug     ! debug level (0 for a normal run)

   character(CL),public,save :: docn_control_dataMode  ! selects various physics options
   integer(IN)  ,public,save :: docn_control_nCpl      ! number of coupling intervals per day

!EOP

   integer(IN),save :: debug = 0 ! internal debug level

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_control_flagUpdate - Update flag values
!
! !DESCRIPTION:
!    Update control flag values based on
!    1) model date
!    2) docn namelist
!    3) dshr namelist
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_control_flagUpdate(rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   !--- input via module: use docn_data ---
   integer(IN),optional,intent(out) :: rc ! return code

!EOP

   !----- local -----
   type(shr_date)                 ,pointer :: date     ! model date 
   type(dshr_nml_nmlType)         ,pointer :: dshrNml  ! dshr namelist vars
   type(docn_nml_nmlType)         ,pointer :: docnNml  ! docn namelist varsa
   logical,save               :: firstCall = .true.    ! flags one-time inits

   !----- formats -----
   character(*),parameter :: subName = "(docn_control_flagUpdate)"
   character(*),parameter :: F00   = "('(docn_control_flagUpdate) ',6a)" 

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
   
   !--- pointers to input data available for use ---
   date    => docn_data_date
   dshrNml => docn_data_dshrNml
   docnNml => docn_data_docnNml

   !--- these flags never need to be updated ---
   if (firstCall) then
      if (debug>0.and.dloglevel>0) write(dlogunit,F00) "initializing control flags/info"
      docn_control_nCpl      = dshrNml%nCpl
      docn_control_caseName  = dshrNml%caseName 
      docn_control_caseDesc  = dshrNml%caseDesc 
      docn_control_mssDir    = dshrNml%mssDir   
      docn_control_mssRmLf   = dshrNml%mssRmLf  
      docn_control_restPFile = dshrNml%restPFile
      docn_control_restType  = dshrNml%restType 
      docn_control_debug     = dshrNml%infoDbug
      docn_control_dataMode  = dshrNml%dataMode

      firstCall = .false.
   else
      if (debug>0.and.dloglevel>0) write(dlogunit,F00) "updating control flags/info"
   end if

end subroutine docn_control_flagUpdate

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_control_tStampWrite -- write model and wall-clock date and time 
!            to stdout
!
! !DESCRIPTION:
!     Writes model and wall-clock date and time stamp to stdout
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_control_tStampWrite(str,year,month,day,sec,rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   character(*),intent(in)           :: str                ! additional text
   integer(IN) ,intent(in)           :: year,month,day,sec ! model date
   integer(IN) ,intent(out),optional :: rc                 ! return code

!EOP 

   !----- local -----
   character( 8) :: dstr   ! F90 intrinsic date string                              
   character(10) :: tstr   ! F90 intrinsic time string            

   !----- formats -----
   character(*),parameter :: subName = "(docn_control_tStampWrite)"
   character(*),parameter ::   F00 = "('(docn_control_tStampWrite) ',a,i6,a)" 
   character(*),parameter ::   F01 = "('(docn_control_tStampWrite) ',a,i6,L7)" 
   character(*),parameter ::   F10 = "('(docn_control_tStampWrite) ',a, &                    
   &    '  model date ', i4.4,2('-',i2.2),1x,i5.5,'s',  &
   &    '  wall clock ', a4  ,2('-',a2  ),1x,a2,2(':',a2))"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !--- get wall clock date/time and tic-count ---                              
   call date_and_time(dstr,tstr)              

   !--- write the time stamp ---                                                
   if (dloglevel > 0) then
      write(dlogunit,F10) trim(str),year,month,day,sec, &                                 
      &  dstr(1:4),dstr(5:6),dstr(7:8),  tstr(1:2),tstr(3:4),tstr(5:6)
   endif

end subroutine docn_control_tStampWrite

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE:  docn_control_int2log -- converts integer to logical
!
! !DESCRIPTION:
!    Converts integer to logical
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

logical function docn_control_int2log(integerValue)

! !INPUT/OUTPUT PARAMETERS: 

   integer(IN) :: integerValue  ! integer value

!EOP 

!-------------------------------------------------------------------------------
! converts "integer logicals" (0<=>false) to logicals
!-------------------------------------------------------------------------------

   if (integerValue == 0) then
      docn_control_int2log = .false.
   else
      docn_control_int2log = .true.
   endif

end function docn_control_int2log

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE:  docn_control_log2int -- converts logical to integer
!
! !DESCRIPTION:
!    Converts logical to integer
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

integer(IN) function docn_control_log2int(logicalValue)

! !INPUT/OUTPUT PARAMETERS: 

   logical :: logicalValue ! logical value

!EOP 

!-------------------------------------------------------------------------------
! converts logicals to "integer logicals" (0<=>false)
!-------------------------------------------------------------------------------

   if (logicalValue) then
      docn_control_log2int = 1
   else
      docn_control_log2int = 0
   endif

end function docn_control_log2int

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_control_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call docn\_control\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_control_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(docn_control_setDebug) "
   character(*),parameter :: F01     = "('(docn_control_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (debug > 0 .and. dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine docn_control_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_control_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call docn\_control\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_control_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_control_getDebug) "
   character(*),parameter :: F00     = "('(docn_control_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine docn_control_getDebug

!===============================================================================
!===============================================================================

end module docn_control
