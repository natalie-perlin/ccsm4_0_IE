!===============================================================================
! SVN: $Id: atm_comp_esmf.F90 8953 2008-02-20 17:40:41Z erik $ 
! SVN: $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/branch_tags/drva_datm7_070824_tags/drva07_datm7_071129/atm_comp_esmf.F90 $
!===============================================================================

module atm_comp_esmf

   use shr_kind_mod, only: CS=>shr_kind_CS, IN=>shr_kind_IN, R8=>shr_kind_R8
   use shr_sys_mod   ! shared system calls
   use shr_date_mod  ! date data-type and methods
   use shr_file_mod  ! shared file utilities
   use shr_timer_mod ! timers
   use shr_const_mod ! constants	

   use dshr_domain   ! domain data types
   use dshr_bundle   ! bundle data types
   use dshr_rest

   use datm_data     ! holds global/public data
   use datm_init     ! initialize phase
   use datm_phys     ! model physics (advance model state)
   use datm_final    ! finalize phase
   use datm_control  ! control flags
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   use esmf_mod
   use seq_flds_mod
   use seq_flds_indices
   use seq_timemgr_mod
   use perf_mod

   use esmfshr_mod
   use dshr_esmf_mod

   implicit none

   public :: atm_init_esmf
   public :: atm_run_esmf
   public :: atm_final_esmf
   public :: atm_register_esmf

   private ! except

   character(8)   :: dstr       ! F90 wall clock date string yyyymmdd
   character(10)  :: tstr       ! F90 wall clock time string hhmmss.sss

   !----- handy pointers to data -----
   type(dshr_domain_domainType)   ,pointer :: domain   ! domain data
   type(dshr_domain_domainType)   ,pointer :: domainG  ! domain data (global domain)
   type(dshr_bundle_bundleType)   ,pointer :: bunM2C   ! bundle: model to cpl
   type(dshr_bundle_bundleType)   ,pointer :: bunC2M   ! bundle: cpl to model

   integer(IN)    :: timerAll   ! timer: all   phases
   integer(IN)    :: timerInit  ! timer: init  phase
   integer(IN)    :: timerRun   ! timer: run   phase
   integer(IN)    :: timerFinal ! timer: final phase
   integer(IN)    :: timerSnd   ! timer: sending data
   integer(IN)    :: timerRcv   ! timer: rcv'ing data
   integer(IN)    :: stepno     ! step number

   !----- formats -----
   character(*),parameter :: svnURL = "SVN " // &
   "$URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/branch_tags/drva_datm7_070824_tags/drva07_datm7_071129/atm_comp_esmf.F90 $"
   character(*),parameter :: subName =  "(atm_comp_esmf) "
   character(*),parameter :: F00    = "('(atm_comp_esmf) ',8a)"
   character(*),parameter :: F10    = "('(atm_comp_esmf) date & time:',1x, &
                                    &   a4,2('-',a2),2x,a2,2(':',a2))"
   character(*),parameter :: F98    = "('(atm_comp_esmf) ',72('=')/, &
                                    &   '(atm_comp_esmf) ',a/, &
                                    &   '(atm_comp_esmf) ',72('='))"
   character(*),parameter :: F99    = "('(atm_comp_esmf) ',72('-'))"

   save ! save everything
!
! Author: Fei Liu
! ESMF compliant data atmosphere component
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================
subroutine atm_register_esmf(comp, rc)
    type(ESMF_GridComp)  :: comp
    integer, intent(out) :: rc

    rc = ESMF_SUCCESS

    print *, "In atm register routine"
    ! Register the callback routines.

    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETINIT, &
      atm_init_esmf, ESMF_SINGLEPHASE, rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETRUN, &
      atm_run_esmf, ESMF_SINGLEPHASE, rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETFINAL, &
      atm_final_esmf, ESMF_SINGLEPHASE, rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

end subroutine

!===============================================================================
subroutine atm_init_esmf(comp, import_state, export_state, EClock, rc)

   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_GridComp)          :: comp
   type(ESMF_State)             :: import_state
   type(ESMF_State)             :: export_state
   type(ESMF_Clock)             :: EClock
   integer, intent(out)         :: rc
   
   !----- local -----
   integer(IN)                           :: mpicom_atm, mpicom_vm
   real(R8)                              :: nextsw_cday  ! calendar of next atm sw

   type(ESMF_DistGrid)                   :: distgrid
   type(ESMF_Array)                      :: a2x_a, x2a_a
   type(ESMF_VM)                         :: vm

   character(CS) :: calendar     ! Calendar type
   character(CS) :: caseName     ! case name
   character(CS) :: caseDesc     ! case description
   character(CS), save :: restType     ! run type: initial, continue, branch
   character(CS) :: starttype    ! start type from infodata
   integer(IN)   :: start_ymd    ! Start date (YYYYMMDD)
   integer(IN)   :: start_tod    ! Start time of day (sec)
   integer(IN)   :: curr_ymd     ! Current date (YYYYMMDD)
   integer(IN)   :: curr_tod     ! Current time of day (sec)
   integer(IN)   :: stop_ymd     ! Stop date (YYYYMMDD)
   integer(IN)   :: stop_tod     ! Stop time of day (sec)
   integer(IN)   :: rcode        ! Return code
   integer(IN),save :: dtime           ! run length
   integer(IN)   :: cDate,sec       ! model date (yyyymmdd) and seconds
   integer(IN)   :: year,month,day  ! model year, month, day
   type(shr_date):: date            ! model date 
   integer(IN)   :: shrlogunit,shrloglev ! old values
   integer(IN)   :: ngi,ngj         ! data array dimensions, global
   integer(IN)   :: phase           ! initialization phase we are on (1 or 2)
   logical       :: exists          ! true if file exists

   character(*),parameter :: subName = "(atm_init_esmf) "
   !----------------------------------------------------------
   
   rc = ESMF_SUCCESS

   !----------------------------------------------------------------------
   ! Establish intra-model comm & PID
   !----------------------------------------------------------------------

   ! duplicate the mpi communicator from the current VM 
   call ESMF_VMGetCurrent(vm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_VMGet(vm, mpiCommunicator=mpicom_vm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call MPI_Comm_dup(mpicom_vm, mpicom_atm, rc)
   if(rc /= 0) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call ESMF_AttributeGet(export_state, name="atm_phase", value=phase, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeGet(export_state, name="single_column", value=datm_control_scmMode, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeGet(export_state, name="scmlat", value=datm_control_scmlat, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeGet(export_state, name="scmlon", value=datm_control_scmLon, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   !--- define timers ---
   if ( phase == 1 )then
      call shr_timer_init()
      call shr_timer_get(timerAll  ,subName//'all   phases')
      call shr_timer_get(timerInit ,subName//'init  phase')
      call shr_timer_get(timerFinal,subName//'final phase')
      call shr_timer_get(timerRun  ,subName//'run   phase, ccsm_run')
      call shr_timer_get(timerRcv  ,subName//'ccsm_rcv')
      call shr_timer_get(timerSnd  ,subName//'ccsm_snd')
   end if

   call shr_timer_start(timerInit)

   !----------------------------------------------------------------------
   ! open log file only on phase 1
   !----------------------------------------------------------------------
   if (datm_data_commPID==0 .and. phase == 1) then
      inquire(file='atm_modelio.nml',exist=exists)
      if (exists) then
         dlogUnit = shr_file_getUnit()
         call shr_file_setIO('atm_modelio.nml',dlogUnit)
      end if
   end if
   write(dlogUnit,F00) "datm7: model initialization"

   !----------------------------------------------------------------------
   ! reset shr logging to my log file 
   !----------------------------------------------------------------------
   call shr_file_getLogUnit (shrlogunit)
   call shr_file_getLogLevel(shrloglev)
   call shr_file_setLogUnit (dlogUnit)
   
   if ( phase == 1)then

      call shr_timer_start(timerAll)
      write(dlogUnit,F00) "datm7: model initialization"

      !----------------------------------------------------------------------
      ! Establish intra-model comm & PID
      !----------------------------------------------------------------------

      datm_data_comm = mpicom_atm                                   ! model's internal MPI comm group
      call mpi_comm_rank(datm_data_comm, datm_data_commPID , rcode) ! PID wrt comm
      call mpi_comm_size(datm_data_comm, datm_data_commSize, rcode) ! number of tasks in comm
   
    
      !----------------------------------------------------------------------
      ! set local log level, higher is more output, should be in namelist 
      !----------------------------------------------------------------------
      if (datm_data_commPID == 0) then
         dlogLevel = 1
      else
         dlogLevel = 0
      endif
   
      !----------------------------------------------------------------------
      ! get data from state object - namelist values will be overwritten with these values
      !----------------------------------------------------------------------
      call ESMF_AttributeGet(export_state, name="case_desc", value=caseDesc, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      call ESMF_AttributeGet(export_state, name="case_name", value=caseName, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      call ESMF_AttributeGet(export_state, name="start_type", value=starttype, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      if (     trim(starttype) == trim(seq_start_type_start)) then
         restType = 'initial'
      else if (trim(starttype) == trim(seq_start_type_cont) ) then
         restType = 'continue'
      else if (trim(starttype) == trim(seq_start_type_brnch)) then
         restType = 'branch'
      else
         call shr_sys_abort(subname//' ERROR: unknown starttype')
      end if

      call ESMF_AttributeGet(export_state, name="orb_eccen", value=datm_control_orbEccen, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      call ESMF_AttributeGet(export_state, name="orb_mvelpp", value=datm_control_orbMvelpp, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      call ESMF_AttributeGet(export_state, name="orb_lambm0", value=datm_control_orbLambm0, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      call ESMF_AttributeGet(export_state, name="orb_obliqr", value=datm_control_orbObliqr, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      !----------------------------------------------------------------------
      ! initialize datm (read namelist flags)
      !----------------------------------------------------------------------
   
      call datm_init_initialize(caseName, caseDesc, restType) ! read namelist files
      call datm_control_flagUpdate()                          ! update control flags
   
      !----------------------------------------------------------------------
      ! set start date (as specified by sync clock) 
      !----------------------------------------------------------------------
      call seq_timemgr_EClockGetData(EClock, start_ymd=start_ymd, start_tod=start_tod)
      call seq_timemgr_EClockGetData(EClock, dtime=dtime, curr_ymd=curr_ymd, curr_tod=curr_tod, stepno=stepno)
      if (mod(86400,dtime) /= 0) then
         write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
         call shr_sys_abort(subname//' dtime error ')
      endif
      datm_control_nCpl = 86400/dtime
      datm_data_date = shr_date_initCDate( cdate=curr_ymd, ns=datm_control_nCpl, sec=curr_tod )
   
      if (dloglevel > 0) write(dlogunit,*)' datm7: initial cdate = ',curr_ymd,' sec = ',curr_tod,&
           ' ns = ',datm_control_ncpl, 'dtime = ',dtime
   
      ! Initialize distgrid and arrays associated with domains
      
      domain  => datm_data_domain
      domainG => datm_data_domainG
   
      distgrid = dshr_DistGrid_init(datm_data_domain, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      call dshr_domain_init(distgrid, datm_data_domain, export_state, "domain", rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      ! Import/Export arrays
      a2x_a = esmfshr_init(distgrid, attname=seq_flds_a2x_fields, nfields=nflds_a2x, value=shr_const_spval, &
        name="d2x", rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      x2a_a = esmfshr_init(distgrid, attname=seq_flds_x2a_fields, nfields=nflds_x2a, name="x2d", rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      call ESMF_StateAdd(export_state, a2x_a, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      call ESMF_StateAdd(import_state, x2a_a, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      !----------------------------------------------------------------------
      ! set time step of next radiation computation  
      !----------------------------------------------------------------------
      call ESMF_AttributeSet(export_state, name="atm_prognostic", value=.false., rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
      if ( trim(restType) == "initial")then
         call seq_timemgr_EClockGetData( EClock, curr_cday=nextsw_cday, stepno=stepno )
      else if ( (trim(restType) == "continue" .or. trim(restType) == "branch") ) then
         nextsw_cday = datm_control_getNextRadCDay( datm_data_date, stepno=stepno )
      end if
      call ESMF_AttributeSet(export_state, name="nextsw_cday", value=nextsw_cday, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

      call dshr_domain_getDims(datm_data_domainG,ngi,ngj)
      call ESMF_AttributeSet(export_state, name="atm_nx", value=ngi, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      call ESMF_AttributeSet(export_state, name="atm_ny", value=ngj, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    else
 
      call date_and_time(dstr,tstr)
 
      if ( dLogLevel > 0 )then
         write(dlogunit,F99)
         write(dlogunit,F00) 'datm7: CCSM data atm component model'
         write(dlogunit,F10) dstr(1:4),dstr(5:6),dstr(7:8),tstr(1:2),tstr(3:4),tstr(5:6)
         write(dlogunit,F00) svnURL
         write(dlogunit,F99)
         call shr_sys_flush(dlogunit)
      end if
 
      if ( trim(restType) == "initial" )then
         nextsw_cday = datm_control_getNextRadCDay( datm_data_date, stepno=stepno )
      else if ( trim(restType) == "continue" .or. trim(restType) == "branch" )then
         nextsw_cday = datm_control_getNextRadCDay( datm_data_date, stepno=stepno )
      end if
 
      !--- store next radiation calendar day ---
      call ESMF_AttributeSet(export_state, name="nextsw_cday", value=nextsw_cday, rc=rc)
      if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    endif

    !----------------------------------------------------------------------
    ! create export state - this will contain downward solar needed by the surface models 
    !----------------------------------------------------------------------
    call shr_date_getYMD  (datm_data_date,year,month,day,sec)                          
    if (sec==0 .or. datm_control_debug>1) call datm_control_tStampWrite("datm7",year,month,day,sec)
    call datm_phys_dataIn(datm_data_date) ! prep stream data (may not be necessary)
    call datm_phys_advance( )
    call ESMF_StateGet(export_state, itemName="d2x", array=a2x_a, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call datm_PutExport_esmf( datm_data_bunM2C, a2x_a, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   !----------------------------------------------------------------------
   ! reset shr logging to original values 
   !----------------------------------------------------------------------
   call shr_file_setLogUnit (shrlogunit)
   call shr_file_setLogLevel(shrloglev)
   call shr_sys_flush(dlogunit)

   call shr_timer_stop(timerInit)

end subroutine atm_init_esmf

!===============================================================================
subroutine atm_run_esmf(comp, import_state, export_state, EClock, rc)

  !----- arguments -----
  type(ESMF_GridComp)          :: comp
  type(ESMF_State)             :: import_state
  type(ESMF_State)             :: export_state
  type(ESMF_Clock)             :: EClock
  integer, intent(out)         :: rc

  !----- local -----
  integer(IN)    :: ymd                  ! coded date
  integer(IN)    :: tod                  ! elapsed seconds on date
  integer(IN)    :: ymd1                 ! Date (YYYYMMDD)
  integer(IN)    :: tod1                 ! Time of day
  real(R8)       :: nextsw_cday          ! calendar of next atm sw
  integer(IN)    :: shrlogunit,shrloglev ! old values
  integer(IN)    :: dtime                ! alarm run length
  integer(IN)    :: cDate,sec            ! model date (yyyymmdd) and seconds
  integer(IN)    :: year,month,day       ! model year, month, day
  type(shr_date) :: date                 ! model date 
  integer(IN)    :: stepno               ! step number at end of time step
  logical        :: restNow  

  type(ESMF_Array) :: a2x_a
  !----------------------------------------------------------------------------
  rc = ESMF_SUCCESS

  call shr_timer_start(timerRun)
  call t_startf('atm_run_mct')
  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
  call shr_file_getLogUnit (shrlogunit)
  call shr_file_getLogLevel(shrloglev)
  call shr_file_setLogUnit (dlogUnit)

  !----------------------------------------------------------------------
  ! set date from sync clock, no more advancing in this model
  !----------------------------------------------------------------------
  ! --- do not need to extract the import state at this point ---- 

  call seq_timemgr_EClockGetData(EClock, curr_ymd=ymd, curr_tod=tod)
  call seq_timemgr_EClockGetData(EClock, dtime=dtime, stepno=stepno)
  if (mod(86400,dtime) /= 0) then
     write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
     call shr_sys_abort(subname//' dtime error ')
  endif
  datm_control_nCpl = 86400/dtime
  datm_data_date = shr_date_initCDate( cdate=ymd, ns=datm_control_nCpl, sec=tod )
  
  if (dloglevel > 0) write(dlogunit,*)' datm7: current cdate = ',ymd,&
       ' sec = ',tod,' ns = ',datm_control_ncpl, 'dtime = ',dtime
  
  call shr_date_getYMD(datm_data_date,year,month,day,sec)                          
  if (sec==0.or.datm_control_debug > 1) call datm_control_tStampWrite("datm7",year,month,day,sec)
  restNow = seq_timemgr_RestartAlarmIsOn( EClock ) 
  if (restNow) then
     if (dshr_bundle_checkInit(datm_data_bunM2M)) then
        call dshr_bundle_gather(datm_data_bunM2MG,datm_data_bunM2M,datm_data_comm)
     end if
     if (datm_data_commPID==0) then
       call dshr_rest_write(datm_data_bunM2MG,datm_data_stream, &
            datm_data_date,"datm7",datm_control_caseName,datm_control_caseDesc, &
            datm_control_restPFile)
    end if
  end if

  !----------------------------------------------------------------------
  ! advance the model
  !----------------------------------------------------------------------

  call t_startf('datm_phys_dataIn')
  call datm_phys_dataIn(datm_data_date) ! prep stream data (may not be necessary)
  call t_stopf('datm_phys_dataIn')
  call datm_phys_advance()
  
  call shr_timer_start(timerSnd)
  call ESMF_StateGet(export_state, itemName="d2x", array=a2x_a, rc=rc)
  if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  call datm_PutExport_esmf(datm_data_bunM2C, a2x_a, rc=rc) 
  if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  call shr_timer_stop (timerSnd) 
  
  nextsw_cday = datm_control_getNextRadCDay( datm_data_date, stepno=stepno)
  call ESMF_AttributeSet(export_state, name="nextsw_cday", value=nextsw_cday, rc=rc)
  if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  datm_control_currCalDay = nextsw_cday

  !----------------------------------------------------------------------
  ! Check consistency of model time with sync clock
  !----------------------------------------------------------------------
  
  call shr_date_getCdate(datm_data_date,ymd,tod)
  if ( .not. seq_timemgr_EClockDateInSync( EClock, ymd, tod ) )then
     call seq_timemgr_EClockGetData( EClock, curr_ymd=ymd1, curr_tod=tod1 )
     write(dlogunit,*)'datm ymd=',ymd ,' datm tod= ',tod
     write(dlogunit,*)'sync ymd=',ymd1,' sync tod= ',tod1
     call shr_sys_abort( subname//': DATM clock is not in sync with driver EClock' )
  end if
  
  !----------------------------------------------------------------------------
  ! Reset shr logging to my original values
  !----------------------------------------------------------------------------
  call shr_file_setLogUnit (shrlogunit)
  call shr_file_setLogLevel(shrloglev)
  call shr_sys_flush(dlogunit)

  call shr_timer_stop(timerRun)
  call t_stopf('atm_run_mct')

end subroutine atm_run_esmf

!===============================================================================

subroutine atm_final_esmf(comp, import_state, export_state, EClock, rc)

  !----- arguments -----
  type(ESMF_GridComp)          :: comp
  type(ESMF_State)             :: import_state
  type(ESMF_State)             :: export_state
  type(ESMF_Clock)             :: EClock
  integer, intent(out)         :: rc

  ! local
  type(ESMF_Array)                 :: a2x_a, x2a_a
  type(ESMF_DistGrid)              :: distgrid_ref

  !----------------------------------------------------------------------------
  ! Finalize routine 
  !----------------------------------------------------------------------------
    rc = ESMF_SUCCESS

    ! Destroy ESMF objects
    call ESMF_StateGet(export_state, itemName="d2x", array=a2x_a, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(import_state, itemName="x2d", array=x2a_a, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy a2x_a and arrays associated with domain
    call ESMF_ArrayDestroy(a2x_a, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call esmfshr_domain_destroy(export_state, "domain", rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy x2a_a and its distgrid
    call ESMF_ArrayGet(x2a_a, distgrid=distgrid_ref, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_ArrayDestroy(x2a_a, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_DistGridDestroy(distgrid_ref, rc=rc)
    if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call shr_timer_start(timerFinal)
    call datm_final_finalize()       ! execute finalization phase
    call shr_timer_stop(timerFinal)

    call shr_timer_stop(timerAll)
    call shr_timer_print_all()

end subroutine atm_final_esmf

!===============================================================================
subroutine datm_PutExport_esmf( bun, array, rc )

   !----- arguments -----
   type(dshr_bundle_bundleType),intent(inout) :: bun       ! bundle to pack
   type(ESMF_Array)            ,intent(inout) :: array     ! Export state
   integer, intent(out)                       :: rc

   !----- local -----
   real(R8),pointer :: data2d(:,:)      ! pointer into    bundle data
   real(R8),pointer :: fptr(:,:)        ! pointer into    array data
   integer(IN)      :: ni,nj            ! size    of   2d bundle data
   integer(IN)      :: i,j              ! indicies for 2d bundle data
   integer(IN)      :: n                ! index into 1d buffer data
   integer(IN)      :: k                ! field index for bundle
   integer(IN)      :: kBun             ! field index in model's bundle
   integer(IN)      :: kBuf             ! field index in message buffer
   integer(IN)      :: nBun             ! size of data in model's bundle
   integer(IN)      :: nBuf             ! size of data in message buffer
   character(CS)    :: fldName          ! field name
   logical          :: required         ! T <=> field *must* be present
   logical          :: available        ! T <=> field is present
   logical, save    :: firstCall=.true. ! first pass logical

   integer(IN) ,parameter :: kFields = 35
   character(len=16),parameter :: fldNameMap(3,kFields) =         &
     reshape(                                                     &
     (/"Sa_z            ","z               ","required        " , &
       "Sa_u            ","u               ","required        " , &
       "Sa_v            ","v               ","required        " , &
       "Sa_tbot         ","tbot            ","required        " , &
       "Sa_ptem         ","ptem            ","required        " , &
       "Sa_shum         ","shum            ","required        " , &
       "Sa_dens         ","dens            ","required        " , &
       "Sa_pbot         ","pbot            ","required        " , &
       "Sa_pslv         ","pslv            ","required        " , &
       "Faxa_lwdn       ","lwdn            ","required        " , &
       "Faxa_rainc      ","rainc           ","required        " , &
       "Faxa_rainl      ","rainl           ","required        " , &
       "Faxa_snowc      ","snowc           ","required        " , &
       "Faxa_snowl      ","snowl           ","required        " , &
       "Faxa_swndr      ","swndr           ","required        " , &
       "Faxa_swvdr      ","swvdr           ","required        " , &
       "Faxa_swndf      ","swndf           ","required        " , &
       "Faxa_swvdf      ","swvdf           ","required        " , &
       "Faxa_swnet      ","swnet           ","required        " , &
       "Sa_co2prog      ","co2prog         ","optional        " , &
       "Sa_co2diag      ","co2diag         ","optional        " , &
       "Faxa_bcphidry   ","bcphidry        ","optional        " , &
       "Faxa_bcphodry   ","bcphodry        ","optional        " , &
       "Faxa_bcphiwet   ","bcphiwet        ","optional        " , &
       "Faxa_ocphidry   ","ocphidry        ","optional        " , &
       "Faxa_ocphodry   ","ocphodry        ","optional        " , &
       "Faxa_ocphiwet   ","ocphiwet        ","optional        " , &
       "Faxa_dstwet1    ","dstwet1         ","optional        " , &
       "Faxa_dstwet2    ","dstwet2         ","optional        " , & 
       "Faxa_dstwet3    ","dstwet3         ","optional        " , &
       "Faxa_dstwet4    ","dstwet4         ","optional        " , &
       "Faxa_dstdry1    ","dstdry1         ","optional        " , &
       "Faxa_dstdry2    ","dstdry2         ","optional        " , &
       "Faxa_dstdry3    ","dstdry3         ","optional        " , &
       "Faxa_dstdry4    ","dstdry4         ","optional        "/),&
    (/3,kFields/))

   !----- formats -----
   character(*),parameter :: subName = "(atm_esmf_PutExport) "
   character(*),parameter :: F00   = "('(atm_esmf_PutExport) ',8a)"
   character(*),parameter :: F01   = "('(atm_esmf_PutExport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: pack outgoing message export data with data in model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   rc = ESMF_SUCCESS
   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj

   call ESMF_ArrayGet(array, localDe=0, farrayPtr=fptr, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   nBuf = size(fptr, 2)   ! size of data
   kBuf = size(fptr, 1)  ! number of fields

   if (nBun /= nBuf) then
      write(dlogunit,F01) 'ERROR in data sizes: bundle size is ',nBun
      write(dlogunit,F01) 'ERROR in data sizes: buffer size is ',nBuf
      call shr_sys_abort(subName//'ERROR in data sizes')
   endif

   if (firstCall) then
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in model bundle: ',kBun
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in h->m  buffer: ',kBuf
      !--- document optional fields ---
      do k = 1,kFields ! document status of optional fields
         required = ( trim(fldNameMap(3,k)) == "required" ) 
         fldName  =   trim(fldNameMap(1,k)) 
         if (required) then
            kBuf = esmfshr_get_rattr_index(array, trim(fldName), rc=rc)
            if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in msg buffer')
            end if
         else
            kBuf = esmfshr_get_rattr_index(array, trim(fldName), rc=rc)
            available = ( kBuf > 0 )
            if (.not. available .and. dloglevel>0) write(dlogunit,F00) 'optional field absent : ',trim(fldName)
            if (      available .and. dloglevel>0) write(dlogunit,F00) 'optional field present: ',trim(fldName)
         end if
      end do
   endif

   !----------------------------------------------------------------------------
   ! copy data from buffer into bundle (uses fldNameMap defined above)
   !----------------------------------------------------------------------------
   do k = 1,kFields

      !--- locate data in model's bundle (must be available) ---
      fldName  = trim(fldNameMap(2,k)) 
      call dshr_bundle_getFieldIndex(bun,fldName,kBun)
      if (kBun < 1) & ! not available
      &   call shr_sys_abort(subName//'ERROR field not found in model: '//trim(fldName))

      !--- locate data in hub->model message buffer (data may be optional) ---
      fldName  =   trim(fldNameMap(1,k)) 
      required = ( trim(fldNameMap(3,k)) == "required" ) 
      kBuf = esmfshr_get_rattr_index(array, trim(fldName), rc=rc)
      available = ( kBuf > 0 )
      if (required .and. .not. available ) &
      &  call shr_sys_abort(subName//'ERROR field not found in msg: '//trim(fldName))

      !--- copy the data ---
      if (available) then
         call dshr_bundle_assignPtr(bun,kBun,data2d)
         n=0
         do j=1,nj
         do i=1,ni
            n = n + 1
            fptr(kBuf, n) = data2d(i,j)
         end do
         end do
      end if
   enddo

   firstCall = .false.

end subroutine datm_PutExport_esmf

!===============================================================================
subroutine datm_GetImport_esmf ( array, bun, rc)

   !----- arguments -----
   type(ESMF_Array), intent(inout) :: array            ! Export state
   type(dshr_bundle_bundleType),intent(inout) :: bun ! bundle to pack
   integer, intent(out)                       :: rc

   !----- local -----
   real(R8),pointer :: data2d(:,:)      ! pointer into    bundle data
   real(R8),pointer :: fptr(:,:)        ! pointer into    array data
   integer(IN)      :: ni,nj            ! size    of   2d bundle data
   integer(IN)      :: i,j              ! indicies for 2d bundle data
   integer(IN)      :: n                ! index into 1d buffer data
   integer(IN)      :: k                ! field index for bundle
   integer(IN)      :: kBun             ! field index in model's bundle
   integer(IN)      :: kBuf             ! field index in message buffer
   integer(IN)      :: nBun             ! size of data in model's bundle
   integer(IN)      :: nBuf             ! size of data in message buffer
   character(CS)    :: fldName          ! field name
   logical          :: required         ! T <=> field *must* be present
   logical          :: available        ! T <=> field is present
   logical, save    :: firstCall=.true. ! first pass logical

   integer(IN)  ,parameter :: kFields = 21
   character(16),parameter :: fldNameMap(3,kFields) =            &
     reshape(                                                    &
     (/"Sx_tref         ","tref            ","required        ", &
       "Sx_qref         ","qref            ","required        ", &
       "Sx_avsdr        ","avsdr           ","required        ", &
       "Sx_anidr        ","anidr           ","required        ", &
       "Sx_avsdf        ","avsdf           ","required        ", &
       "Sx_anidf        ","anidf           ","required        ", &
       "Sx_t            ","ts              ","required        ", &
       "So_t            ","to              ","required        ", &
       "Sx_snowh        ","snowh           ","required        ", &
       "Sx_lfrac        ","lfrac           ","required        ", &
       "Sx_ifrac        ","ifrac           ","required        ", &
       "Sx_ofrac        ","ofrac           ","required        ", &
       "Faxx_taux       ","taux            ","required        ", &
       "Faxx_tauy       ","tauy            ","required        ", &
       "Faxx_lat        ","lat             ","required        ", &
       "Faxx_sen        ","sen             ","required        ", &
       "Faxx_lwup       ","lwup            ","required        ", &
       "Faxx_evap       ","evap            ","required        ", &
       "Faxx_fco2_lnd   ","co2lnd          ","optional        ", &
       "Faxx_fco2_ocn   ","co2ocn          ","optional        ", &
       "Faxx_fdms       ","dms             ","optional        "/),&
    (/3,kFields/))

   !----- formats -----
   character(*),parameter :: subName = "(atm_esmf_GetImport) "
   character(*),parameter :: F00   = "('(atm_esmf_GetImport) ',8a)"
   character(*),parameter :: F01   = "('(atm_esmf_GetImport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: unpack incoming message data into model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------
   rc = ESMF_SUCCESS

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj                  

   call ESMF_ArrayGet(array, localDe=0, farrayPtr=fptr, rc=rc)
   if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   nBuf = size(fptr, 2)   ! size of data
   kBuf = size(fptr, 1)  ! number of fields

   if (nBun /= nBuf) then
      write(dlogunit,F01) 'ERROR in data sizes: bundle size is ',nBun
      write(dlogunit,F01) 'ERROR in data sizes: buffer size is ',nBuf
      call shr_sys_abort(subName//'ERROR in data sizes')
   endif

   if (firstCall) then
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in model bundle: ',kBun
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in h->m  buffer: ',kBuf
      !--- document optional fields ---
      do k = 1,kFields ! document status of optional fields
         required = ( trim(fldNameMap(3,k)) == "required" ) 
         fldName  =   trim(fldNameMap(1,k)) 
         if (required) then
            kBuf = esmfshr_get_rattr_index(array, trim(fldName), rc=rc)
            if (rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in x2a_a')
            end if
         else
            kBuf = esmfshr_get_rattr_index(array, trim(fldName), rc=rc)
            available = ( kBuf > 0 )
            if (.not. available .and. dloglevel>0) write(dlogunit,F00) 'optional field absent : ',trim(fldName)
            if (      available .and. dloglevel>0) write(dlogunit,F00) 'optional field present: ',trim(fldName)
         end if
      end do
   endif

   !----------------------------------------------------------------------------
   ! copy data from x2a_a into bundle (uses fldNameMap defined above)
   !----------------------------------------------------------------------------
   do k = 1,kFields

      !--- locate data in model's bundle (must be available) ---
      fldName  = trim(fldNameMap(2,k)) 
      call dshr_bundle_getFieldIndex(bun,fldName,kBun)
      if (kBun < 1) & ! not available
      &   call shr_sys_abort(subName//'ERROR field not found in model: '//trim(fldName))

      !--- locate data in model->drv message buffer (data may be optional) ---
      fldName  =   trim(fldNameMap(1,k)) 
      required = ( trim(fldNameMap(3,k)) == "required" ) 
      kBuf = esmfshr_get_rattr_index(array, trim(fldName), rc=rc)
      available = ( kBuf > 0 )
      if (required .and. .not. available ) &
      &  call shr_sys_abort(subName//'ERROR field not found in msg: '//trim(fldName))

      !--- copy the data ---
      if (available) then
         call dshr_bundle_assignPtr(bun,kBun,data2d)
         n=0
         do j=1,nj
         do i=1,ni
            n = n + 1
            data2d(i,j) = fptr(kBuf,n)
         enddo
         enddo
      end if
   enddo

   firstCall = .false.

end subroutine datm_GetImport_esmf

!===============================================================================
end module atm_comp_esmf


