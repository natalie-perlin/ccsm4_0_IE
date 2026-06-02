!===============================================================================
! SVN $Id: datm_control.F90 17351 2009-07-29 22:10:58Z kauff $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_control.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_control -- handles control logic, defines and sets control flags
!
! !DESCRIPTION:
!    Define, set, or update control flags indicating when restart, history,
!    diagnostic data should be created, when the model should stop, etc.
!
! !REMARKS:
!   control flags may be set based on the the values of
!   o dshr namelist variables
!   o datm namelist variables
!   o control flags received from the cpl
!   o current model date
!   o other sources could be added
!
!   o This routine should be called every time any of it's input data is modified,
!   This would be after reading input namelist files (on startup only), and
!   every time the model date is advance or a message is received from the hub.
!
! !REVISION HISTORY:
!     2008-Oct-02 - E. Kluzek - add getNextRadCDay and 2StepInit ooption
!     2005-Jun-27 - B. Kauffman - reworked as datm_control.F90
!     2004-Dec-15 - J. Schramm - first version (dshr_control.F90)
!
! !INTERFACE: ------------------------------------------------------------------


module datm_control 

   use shr_sys_mod    ! shared system calls
   use shr_date_mod   ! date type and methods

   use dshr_kind      ! kinds for strong typing
   use dshr_nml       ! dshr namelist type & methods
   use dshr_const     ! dshr constants

   use datm_nml       ! datm namelist type & methods
   use datm_data      ! datm "global" data
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   implicit none

   private ! default private

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_control_flagUpdate     ! update control flags
   public :: datm_control_tStampWrite    ! write tStamp to stdout
   public :: datm_control_log2int        ! converts logical to integer
   public :: datm_control_int2log        ! converts integer to logical
   public :: datm_control_getNextRadCDay ! get next radiation calendar day
   public :: datm_control_setDebug       ! set internal debug level
   public :: datm_control_getDebug       ! get internal debug level

! !PUBLIC DATA MEMBERS:

   !----- the control flags -----
   logical      ,public :: datm_control_stopNow   ! T => stop model now
   logical      ,public :: datm_control_stopEOD   ! T => stop model at end of day
   logical      ,public :: datm_control_restNow   ! T => create restart data now
   logical      ,public :: datm_control_restEOD   ! T => create restart data at end of day
   logical      ,public :: datm_control_histNow   ! T => create history data now
   logical      ,public :: datm_control_histEOD   ! T => create history data at end of day
   logical      ,public :: datm_control_histTav   ! T => create time avg history data
   logical      ,public :: datm_control_diagNow   ! T => create diagnostic data now
   logical      ,public :: datm_control_diagEOD   ! T => create diagnostic data now

   character(CL),public :: datm_control_caseName  ! case name
   character(CL),public :: datm_control_caseDesc  ! case description
   character(CS),public :: datm_control_restType  ! restart type (initial xor continue)
   character(CL),public :: datm_control_mssDir    ! mss/archival dir for output files
   character(CL),public :: datm_control_restPFile ! restart pointer file name
   logical      ,public :: datm_control_mssRmLf   ! rm stream file after used/closed

   integer(IN)  ,public :: datm_control_debug     ! debug level (0 for a normal run)

   character(CL),public :: datm_control_dataMode  ! selects various physics options
   integer(IN)  ,public :: datm_control_nCpl      ! number of coupling intervals per day
   logical      ,public :: datm_control_albIC     ! T => recompute & re-send IC's 
                                                  !      based on albedos from drv
   logical      ,public :: datm_control_albFB     ! recompute netSW based on sw-down & albedos
   real(R8)     ,public :: datm_control_swFactor  ! short-wave scaling factor
   character(CL),public :: datm_control_Ffn       ! correction factor file name
   integer(IN)  ,public :: datm_control_iradsw    ! used to determine time of next radiation computation

   real(R8)     ,public :: datm_control_orbObliqr = dshr_const_spval ! orbital obliquity    (radians)
   real(R8)     ,public :: datm_control_orbEccen  = dshr_const_spval ! orbital eccentricity (unit-less)
   real(R8)     ,public :: datm_control_orbLambm0 = dshr_const_spval ! orbital mean long of perhelion (radians)
   real(R8)     ,public :: datm_control_orbMvelpp = dshr_const_spval ! orbital moving vernal eq.  (radians)

   logical      ,public :: datm_control_scmMode   = .false.          ! scm mode
   real(R8)     ,public :: datm_control_scmLat    = dshr_const_spval ! scm latitude
   real(R8)     ,public :: datm_control_scmLon    = dshr_const_spval ! scm longitude

   real(R8)     ,public :: datm_control_currCalDay

   save   ! save everything

!EOP

   integer(IN) :: debug = 0

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_control_flagUpdate - Update flag values
!
! !DESCRIPTION:
!    Update control flag values based on
!    1) model date
!    2) datm namelist
!    3) dshr namelist
!
! !REVISION HISTORY:
!    2005-Jun-27 - B. Kauffman - reworked as datm_control
!    2004-Dec-16 - B. Kauffman - first version (dshr_control)
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_control_flagUpdate(rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   !--- input via module: use datm_data ---
   integer(IN),optional,intent(out) :: rc ! return code

!EOP

   !----- local -----
   type(shr_date)                 ,pointer :: date     ! model date 
   type(dshr_nml_nmlType)         ,pointer :: dshrNml  ! dshr namelist vars
   type(datm_nml_nmlType)         ,pointer :: datmNml  ! datm namelist varsa
   logical,save               :: firstCall = .true.    ! flags one-time inits

   !----- formats -----
   character(*),parameter :: subName = "(datm_control_flagUpdate)"
   character(*),parameter :: F00   = "('(datm_control_flagUpdate) ',6a)" 

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------
   
   !--- pointers to input data available for use ---
   date    => datm_data_date
   dshrNml => datm_data_dshrNml
   datmNml => datm_data_datmNml

   !--- these flags never need to be updated ---
   if (firstCall) then
      if (debug>0.and.dloglevel>0) write(dlogunit,F00) "initializing control flags/info"
      datm_control_nCpl      = dshrNml%nCpl
      datm_control_caseName  = dshrNml%caseName 
      datm_control_caseDesc  = dshrNml%caseDesc 
      datm_control_mssDir    = dshrNml%mssDir   
      datm_control_mssRmLf   = dshrNml%mssRmLf  
      datm_control_restPFile = dshrNml%restPFile
      datm_control_restType  = dshrNml%restType 
      datm_control_debug     = dshrNml%infoDbug
      datm_control_dataMode  = dshrNml%dataMode

      datm_control_albIC     = datmNml%flux_albIC
      datm_control_albFB     = datmNml%flux_albFB
      datm_control_swFactor  = datmNml%flux_swFact
      datm_control_Ffn       = datmNml%factorFn
      datm_control_iradsw    = datmNml%iradsw

      firstCall = .false.
   else
      if (debug>0.and.dloglevel>0) write(dlogunit,F00) "updating control flags/info"
   end if

end subroutine datm_control_flagUpdate

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_control_tStampWrite -- write model and wall-clock date and time 
!            to stdout
!
! !DESCRIPTION:
!     Writes model and wall-clock date and time stamp to stdout
!
! !REVISION HISTORY:
!     2005-Jan-03 - B. Kauffman, first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_control_tStampWrite(str,year,month,day,sec,rc)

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
   character(*),parameter :: subName = "(datm_control_tStampWrite)"
   character(*),parameter ::   F00 = "('(datm_control_tStampWrite) ',a,i6,a)" 
   character(*),parameter ::   F01 = "('(datm_control_tStampWrite) ',a,i6,L7)" 
   character(*),parameter ::   F10 = "('(datm_control_tStampWrite) ',a, &                    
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

end subroutine datm_control_tStampWrite

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE:  datm_control_int2log -- converts integer to logical
!
! !DESCRIPTION:
!    Converts integer to logical
!
! !REVISION HISTORY:
!     2005-May-20 - T. Craig, first version
!
! !INTERFACE: ------------------------------------------------------------------

logical function datm_control_int2log(integerValue)

! !INPUT/OUTPUT PARAMETERS: 

   integer(IN) :: integerValue  ! integer value

!EOP 

!-------------------------------------------------------------------------------
! converts "integer logicals" (0<=>false) to logicals
!-------------------------------------------------------------------------------

   if (integerValue == 0) then
      datm_control_int2log = .false.
   else
      datm_control_int2log = .true.
   endif

end function datm_control_int2log

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE:  datm_control_log2int -- converts logical to integer
!
! !DESCRIPTION:
!    Converts logical to integer
!
! !REVISION HISTORY:
!     2005-May-20 - T. Craig, first version
!
! !INTERFACE: ------------------------------------------------------------------

integer(IN) function datm_control_log2int(logicalValue)

! !INPUT/OUTPUT PARAMETERS: 

   logical :: logicalValue ! logical value

!EOP 

!-------------------------------------------------------------------------------
! converts logicals to "integer logicals" (0<=>false)
!-------------------------------------------------------------------------------

   if (logicalValue) then
      datm_control_log2int = 1
   else
      datm_control_log2int = 0
   endif

end function datm_control_log2int

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_control_getNextRadCDay -- get the next radiation calendar day
!
! !DESCRIPTION:
!    Return the calendar day of the next radiation time-step.
!    \newline
!    General Usage: nextswday = datm\_control\_getNextRadCDay(curr_date)
!
! !REVISION HISTORY:
!    2008-Oct-02  - E. Kluzek - first version
!
! !INTERFACE: ------------------------------------------------------------------

real(R8) function datm_control_getNextRadCDay( curr_date, stepno )
   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(shr_date), intent(IN)    :: curr_date
   integer, intent(IN)           :: stepno

!EOP

   !----- local -----
   integer  :: offset
   integer  :: dtime
   character(*),parameter :: subName =  '(datm_control_getNextRadCDay) '

   real(r8) :: nextsw_cday
   integer  :: iradsw

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   dtime  = int(dshr_const_cDay) / datm_control_nCpl
   iradsw = datm_control_iradsw  
   if (iradsw < 0) iradsw  = nint((-iradsw *3600._r8)/dtime)

   if (iradsw > 1) then
      if (mod(stepno+1,iradsw) ==0 .and. stepno > 0) then
         nextsw_cday = shr_date_getJulian( curr_date, shift=2*dtime )
      else
         nextsw_cday = -1._r8
      end if
   else 
      nextsw_cday = shr_date_getJulian( curr_date, shift=dtime )
   end if
   datm_control_getNextRadCDay = nextsw_cday

end function datm_control_getNextRadCDay

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_control_setDebug -- Set local datm_control debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call datm\_control\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_control_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(datm_control_setDebug) "
   character(*),parameter :: F01     = "('(datm_control_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (debug > 0 .and. dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine datm_control_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_control_getDebug -- get datm_control internal debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call datm\_control\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_control_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_control_getDebug) "
   character(*),parameter :: F00     = "('(datm_control_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine datm_control_getDebug

!===============================================================================
!===============================================================================

end module datm_control

