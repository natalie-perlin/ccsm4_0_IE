!===============================================================================
! SVN: $Id: ocn_comp_esmf.F90 9228 2008-03-14 00:24:55Z tcraig $ 
! SVN: $URL: https://svn-ccsm-models.cgd.ucar.edu/docn7/branch_tags/drva_docn7_070824_tags/drva13_docn7_071129/ocn_comp_esmf.F90 $
!===============================================================================

module ocn_comp_esmf

   use shr_kind_mod, only:  R8=>SHR_KIND_R8, IN=>SHR_KIND_IN, CS=>SHR_KIND_CS
   use shr_sys_mod   ! shared system calls
   use shr_date_mod  ! date data-type and methods
   use shr_timer_mod ! timers
   use shr_const_mod ! constants
   use shr_file_mod  ! i/o stuff

   use dshr_domain   ! domain data types
   use dshr_bundle   ! bundle data types
   use dshr_rest

   use docn_data     ! holds global/public data
   use docn_init     ! initialize phase
   use docn_phys     ! model physics (advance model state)
   use docn_final    ! finalize phase
   use docn_control  ! control flags
   use docn_data, only : dloglevel => docn_data_logLevel
   use docn_data, only : dlogunit  => docn_data_logUnit

   use esmf_mod
   use seq_flds_mod
   use seq_flds_indices
   use seq_timemgr_mod

   use esmfshr_mod
   use dshr_esmf_mod

   use perf_mod

   implicit none

   public :: ocn_init_esmf
   public :: ocn_run_esmf
   public :: ocn_final_esmf
   public :: ocn_register_esmf

   private ! except

   character(8)   :: dstr       ! F90 wall clock date string yyyymmdd
   character(10)  :: tstr       ! F90 wall clock time string hhmmss.sss

   integer(IN)    :: timerAll   ! timer: all   phases
   integer(IN)    :: timerInit  ! timer: init  phase
   integer(IN)    :: timerRun   ! timer: run   phase
   integer(IN)    :: timerFinal ! timer: final phase
   integer(IN)    :: timerSnd   ! timer: sending data
   integer(IN)    :: timerRcv   ! timer: rcv'ing data

   !----- formats -----
   character(*),parameter :: subName =  "(ocn_comp_esmf) "
   character(*),parameter :: F00    = "('(ocn_comp_esmf) ',8a)"
   character(*),parameter :: F10    = "('(ocn_comp_esmf) date & time:',1x, &
                                    &   a4,2('-',a2),2x,a2,2(':',a2))"
   character(*),parameter :: F98    = "('(ocn_comp_esmf) ',72('=')/, &
                                    &   '(ocn_comp_esmf) ',a/, &
                                    &   '(ocn_comp_esmf) ',72('='))"
   character(*),parameter :: F99    = "('(ocn_comp_esmf) ',72('-'))"

   integer(IN) :: debug = 0 ! internal debug level

   save ! save everything

!
! Author: Fei Liu
! This module is ESMF compliant ocean data component 
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================

subroutine ocn_register_esmf(comp, rc)
    type(ESMF_GridComp)  :: comp
    integer, intent(out) :: rc

    rc = ESMF_SUCCESS

    print *, "In ocn register routine"
    ! Register the callback routines.

    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETINIT, &
      ocn_init_esmf, ESMF_SINGLEPHASE, rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETRUN, &
      ocn_run_esmf, ESMF_SINGLEPHASE, rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETFINAL, &
      ocn_final_esmf, ESMF_SINGLEPHASE, rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

end subroutine

  subroutine ocn_init_esmf(comp, import_state, export_state, EClock, rc)
   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_GridComp)          :: comp
   type(ESMF_State)             :: import_state
   type(ESMF_State)             :: export_state
   type(ESMF_Clock)             :: EClock
   integer, intent(out)         :: rc
   
   !----- local -----
   integer                               :: OCNID
   integer                               :: mpicom_ocn, mpicom_vm

   type(ESMF_DistGrid)                   :: distgrid
   type(ESMF_Array)                      :: d2x, x2d
   type(ESMF_VM)                         :: vm
   
   character(CS) :: caseName        ! case name
   character(CS) :: caseDesc        ! case description
   character(CS) :: restType        ! run type: initial, continue, branch
   character(CS) :: starttype       ! start type from infodata
   integer(IN)   :: start_ymd       ! Start date (YYYYMMDD)
   integer(IN)   :: start_tod       ! Start time of day (sec)
   integer(IN)   :: stop_ymd        ! Stop date (YYYYMMDD)
   integer(IN)   :: stop_tod        ! Stop time of day (sec)
   integer(IN)   :: rcode           ! Return code
   integer(IN)   :: current_ymd     ! Date (YYYYMMDD)
   integer(IN)   :: current_tod     ! Time of day
   integer(IN)   :: dtime           ! run length
   integer(IN)   :: cDate,sec       ! model date (yyyymmdd) and seconds
   integer(IN)   :: year,month,day  ! model year, month, day
   type(shr_date):: date            ! model date 
   integer(IN)   :: shrlogunit,shrloglev ! old values
   integer(IN)   :: ngi,ngj         ! data array dimensions, global

   character(*),parameter :: subName = "(ocn_init_esmf) "
   !----------------------------------------------------------
   
   rc = ESMF_SUCCESS

   ! duplicate the mpi communicator from the current VM 
   call ESMF_VMGetCurrent(vm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_VMGet(vm, mpiCommunicator=mpicom_vm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call MPI_Comm_dup(mpicom_vm, mpicom_ocn, rc)
   if(rc /= 0) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   ! Establish intra-model comm & PID
   
   docn_data_comm = mpicom_ocn                                   ! model's internal MPI comm group
   call mpi_comm_rank(docn_data_comm, docn_data_commPID , rcode) ! PID wrt comm
   call mpi_comm_size(docn_data_comm, docn_data_commSize, rcode) ! number of tasks in comm

   !--- set local log level, higher is more output, should be in namelist ---
   if (docn_data_commPID == 0) then
      dlogLevel = 1
   else
      dlogLevel = 0
   endif

   !--- open log file ---
   if (docn_data_commPID==0) then
      dlogUnit = shr_file_getUnit()
      call shr_file_setIO('ocn_modelio.nml',dlogUnit)
   end if

  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
   call shr_file_getLogUnit (shrlogunit)
   call shr_file_getLogLevel(shrloglev)
   call shr_file_setLogUnit (dlogUnit)
   
   call date_and_time(dstr,tstr)
   if (dloglevel > 0) then
      write(dlogunit,F99)
      write(dlogunit,F00) 'docn7: CCSM data ocean component model'
      write(dlogunit,F10) dstr(1:4),dstr(5:6),dstr(7:8),tstr(1:2),tstr(3:4),tstr(5:6)
      write(dlogunit,F99)
      call shr_sys_flush(dlogunit)
   endif

   !--- define timers ---
   call shr_timer_init()
   call shr_timer_get(timerAll  ,subName//'all   phases')
   call shr_timer_get(timerInit ,subName//'init  phase')
   call shr_timer_get(timerFinal,subName//'final phase')
   call shr_timer_get(timerRun  ,subName//'run   phase, ccsm_run')
   call shr_timer_get(timerRcv  ,subName//'ccsm_rcv')
   call shr_timer_get(timerSnd  ,subName//'ccsm_snd')

   call shr_timer_start(timerAll)
   call shr_timer_start(timerInit)

   ! Get data from state object - namelist values will be overwritten with these values

   call ESMF_AttributeGet(export_state, name="case_desc", value=caseDesc, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeGet(export_state, name="case_name", value=caseName, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeGet(export_state, name="start_type", value=starttype, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   if (     trim(starttype) == trim(seq_start_type_start)) then
      restType = 'initial'
   else if (trim(starttype) == trim(seq_start_type_cont) ) then
      restType = 'continue'
   else if (trim(starttype) == trim(seq_start_type_brnch)) then
      restType = 'branch'
   else
      call shr_sys_abort(subname//' ERROR: unknown starttype')
   end if

   ! Initialize docn (read namelist flags)

   call docn_init_initialize(caseName, caseDesc, restType) ! read namelist files
   call docn_control_flagUpdate()                          ! update control flags

   ! Set start date (as specified by sync clock)

   call seq_timemgr_EClockGetData(EClock, start_ymd=start_ymd, start_tod=start_tod)
   call seq_timemgr_EClockGetData(EClock, curr_ymd=current_ymd, curr_tod=current_tod)
   call seq_timemgr_EClockGetData(EClock, dtime=dtime)
   if (mod(86400,dtime) /= 0) then
      write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
      call shr_sys_abort(subname//' dtime error ')
   endif
   docn_control_nCpl = 86400/dtime
   docn_data_date = shr_date_initCDate( cdate=start_ymd, ns=docn_control_nCpl, sec=start_tod )

   current_ymd = 0
   current_tod = 0
   if (dloglevel > 0) write(dlogunit,*)' docn7: initial cdate = ',current_ymd,' sec = ',current_tod,&
        ' ns = ',docn_control_ncpl, 'dtime = ',dtime

   ! Initialize distgrid and arrays associated with domains
   distgrid = dshr_DistGrid_init(docn_data_domain, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call dshr_domain_init(distgrid, docn_data_domain, export_state, "domain", rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   d2x = esmfshr_init(distgrid, attname=seq_flds_o2x_fields, nfields=nflds_o2x, name="d2x", rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   x2d = esmfshr_init(distgrid, attname=seq_flds_x2o_fields, nfields=nflds_x2o, name="x2d", rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call ESMF_StateAdd(export_state, d2x, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call ESMF_StateAdd(import_state, x2d, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   ! Create export state

   call shr_date_getYMD  (docn_data_date,year,month,day,sec)                          
   if (sec==0 .or. docn_control_debug>1) call docn_control_tStampWrite("docn7",year,month,day,sec)
   call docn_phys_dataIn(docn_data_date) ! prep stream data (may not be necessary)
   call docn_phys_advance()
   call docn_PutExport_esmf( docn_data_bunM2C, d2x , rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeSet(export_state, name="ocn_prognostic", value=.true., rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeSet(export_state, name="ocnrof_prognostic", value=.false., rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call dshr_domain_getDims(docn_data_domainG,ngi,ngj)
   call ESMF_AttributeSet(export_state, name="ocn_nx", value=ngi, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_AttributeSet(export_state, name="ocn_ny", value=ngj, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

  !----------------------------------------------------------------------------
  ! Reset shr logging to original values
  !----------------------------------------------------------------------------
   call shr_file_setLogUnit (shrlogunit)
   call shr_file_setLogLevel(shrloglev)

   call shr_timer_stop(timerInit)
   call shr_sys_flush(dlogunit)

end subroutine ocn_init_esmf

!===============================================================================

subroutine ocn_run_esmf(comp, import_state, export_state, EClock, rc)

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
  integer(IN)    :: shrlogunit,shrloglev ! old values
  integer(IN)    :: dtime                ! alarm run length
  integer(IN)    :: cDate,sec            ! model date (yyyymmdd) and seconds
  integer(IN)    :: year,month,day       ! model year, month, day
  type(shr_date) :: date                 ! model date 
  logical        :: restNow
  type(ESMF_Array) :: d2x, x2d
  !----------------------------------------------------------------------------
  !
  !----------------------------------------------------------------------------

  rc = ESMF_SUCCESS
  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
  call shr_file_getLogUnit (shrlogunit)
  call shr_file_getLogLevel(shrloglev)
  call shr_file_setLogUnit (dlogUnit)
   
  !----------------------------------------------------------------------
  ! set date from sync clock, no more advancing in this model
  !----------------------------------------------------------------------

   call seq_timemgr_EClockGetData(EClock, curr_ymd=ymd, curr_tod=tod)
   call seq_timemgr_EClockGetData(EClock, dtime=dtime)
   if (mod(86400,dtime) /= 0) then
      write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
      call shr_sys_abort(subname//' dtime error ')
   endif
   docn_control_nCpl = 86400/dtime
   docn_data_date = shr_date_initCDate( cdate=ymd, ns=docn_control_nCpl, sec=tod )

   if (dloglevel > 0) write(dlogunit,*)' docn7: current cdate = ',ymd,&
        ' sec = ',tod,' ns = ',docn_control_ncpl, 'dtime = ',dtime
  
  !----------------------------------------------------------------------
  ! Run docn
  !----------------------------------------------------------------------
  
  call shr_timer_start(timerRcv)
  call ESMF_StateGet(import_state, itemName="x2d", array=x2d, rc=rc)
  if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  call docn_GetImport_esmf(x2d, docn_data_bunC2M, rc=rc)
  if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  call shr_timer_stop(timerRcv)
  
  call shr_timer_start(timerRun)
  call shr_date_getYMD(docn_data_date,year,month,day,sec)                          
  if (sec==0.or.docn_control_debug > 1) call docn_control_tStampWrite("docn7",year,month,day,sec)

  call docn_phys_dataIn(docn_data_date) ! prep stream data (may not be necessary)
  call docn_phys_advance()
  call shr_timer_stop(timerRun)
  
  call shr_timer_start(timerSnd)
  call ESMF_StateGet(export_state, itemName="d2x", array=d2x, rc=rc)
  if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  call docn_PutExport_esmf(docn_data_bunM2C, d2x, rc=rc) 
  if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  call shr_timer_stop (timerSnd) 
  
  restNow = seq_timemgr_RestartAlarmIsOn(EClock)
  if (restNow) then
     if (dshr_bundle_checkInit(docn_data_bunM2M)) then
        call dshr_bundle_gather(docn_data_bunM2MG,docn_data_bunM2M,docn_data_comm)
     end if
     if (docn_data_commPID==0) then
       call dshr_rest_write(docn_data_bunM2MG,docn_data_stream, &
            docn_data_date,"docn7",docn_control_caseName,docn_control_caseDesc, &
            docn_control_restPFile)
    end if
  end if

  !----------------------------------------------------------------------
  ! Check consistency of model time with sync clock
  !----------------------------------------------------------------------
  
  call shr_date_getCdate(docn_data_date,ymd,tod)
  if ( .not. seq_timemgr_EClockDateInSync( EClock, ymd, tod ) )then
     call seq_timemgr_EClockGetData( EClock, curr_ymd=ymd1, curr_tod=tod1 )
     write(dlogunit,*)'docn ymd=',ymd ,' docn tod= ',tod
     write(dlogunit,*)'sync ymd=',ymd1,' sync tod= ',tod1
     call shr_sys_abort( subname//': DOCN clock is not in sync with driver EClock' )
  end if

  !----------------------------------------------------------------------------
  ! Reset shr logging to my original values
  !----------------------------------------------------------------------------
  call shr_file_setLogUnit (shrlogunit)
  call shr_file_setLogLevel(shrloglev)

end subroutine ocn_run_esmf

!===============================================================================

subroutine ocn_final_esmf(comp, import_state, export_state, Eclock, rc)

  !----- arguments -----
  type(ESMF_GridComp)          :: comp
  type(ESMF_State)             :: import_state
  type(ESMF_State)             :: export_state
  type(ESMF_Clock)             :: EClock
  integer, intent(out)         :: rc

  ! local
  type(ESMF_Array)                 :: d2x, x2d
  type(ESMF_DistGrid)              :: distgrid_ref

  !----------------------------------------------------------------------------
  ! Finalize routine 
  !----------------------------------------------------------------------------
  
  ! Note that restart for final timestep was written in run phase.
    rc = ESMF_SUCCESS

    ! Destroy ESMF objects
    call ESMF_StateGet(export_state, itemName="d2x", array=d2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(import_state, itemName="x2d", array=x2d, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy d2x and arrays associated with domain
    call ESMF_ArrayDestroy(d2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call esmfshr_domain_destroy(export_state, "domain", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy x2d and its distgrid
    call ESMF_ArrayGet(x2d, distgrid=distgrid_ref, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_ArrayDestroy(x2d, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_DistGridDestroy(distgrid_ref, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call shr_sys_flush(dlogunit)
    close(dlogunit)
  
end subroutine ocn_final_esmf

!===============================================================================
! local/private routines
!===============================================================================
  
!===============================================================================
subroutine docn_PutExport_esmf( bun, array, rc )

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
   integer(IN)      :: nFields          ! number of fields in fldNameMap
   character(CS)    :: fldName          ! field name
   logical          :: required         ! T <=> field *must* be present
   logical          :: available        ! T <=> field is present
   logical, save    :: firstCall=.true. ! first pass logical

   !----- formats -----
   character(*),parameter :: subName = "(ocn_esmf_PutExport) "
   character(*),parameter :: F00   = "('(ocn_esmf_PutExport) ',8a)"
   character(*),parameter :: F01   = "('(ocn_esmf_PutExport) ',a,4i8)"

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
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   nBuf = size(fptr, 2)   ! size of data
   kBuf = size(fptr, 1)  ! number of fields
   nFields = size(docn_data_fldNameMap_m2c,2)

   if (nBun /= nBuf) then
      write(dlogunit,F01) 'ERROR in data sizes: bundle size is ',nBun
      write(dlogunit,F01) 'ERROR in data sizes: buffer size is ',nBuf
      call shr_sys_abort(subName//'ERROR in data sizes')
   endif

   if (firstCall) then
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in model bundle: ',kBun
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in h->m  buffer: ',kBuf
      !--- document optional fields ---
      do k = 1,nFields ! document status of optional fields
         required = ( trim(docn_data_fldNameMap_m2c(3,k)) == "required" ) 
         fldName  =   trim(docn_data_fldNameMap_m2c(1,k)) 
         if (required) then
            kBuf = esmfshr_get_rattr_index(array, trim(fldName))
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in msg buffer')
            end if
         else
            kBuf = esmfshr_get_rattr_index(array, trim(fldName))
            available = ( kBuf > 0 )
            if (.not. available .and. dloglevel > 0) write(dlogunit,F00) 'optional field absent : ',trim(fldName)
            if (      available .and. dloglevel > 0) write(dlogunit,F00) 'optional field present: ',trim(fldName)
         end if
      end do
   endif

   !----------------------------------------------------------------------------
   ! copy data from buffer into bundle (uses fldNameMap defined above)
   !----------------------------------------------------------------------------
   do k = 1,nFields

      !--- locate data in model's bundle (must be available) ---
      fldName  = trim(docn_data_fldNameMap_m2c(2,k)) 
      call dshr_bundle_getFieldIndex(bun,fldName,kBun)
      if (kBun < 1) & ! not available
      &   call shr_sys_abort(subName//'ERROR field not found in model: '//trim(fldName))

      !--- locate data in hub->model message buffer (data may be optional) ---
      fldName  =   trim(docn_data_fldNameMap_m2c(1,k)) 
      required = ( trim(docn_data_fldNameMap_m2c(3,k)) == "required" ) 
      kBuf = esmfshr_get_rattr_index(array, trim(fldName))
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

end subroutine docn_PutExport_esmf

!===============================================================================
subroutine docn_GetImport_esmf ( array, bun, rc)

   !----- arguments -----
   type(ESMF_Array), intent(inout)            :: array  ! Export state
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
   integer(IN)      :: nFields          ! number of fields in fldNameMap
   character(CS)    :: fldName          ! field name
   logical          :: required         ! T <=> field *must* be present
   logical          :: available        ! T <=> field is present
   logical, save    :: firstCall=.true. ! first pass logical

   !----- formats -----
   character(*),parameter :: subName = "(ocn_esmf_GetImport) "
   character(*),parameter :: F00   = "('(ocn_esmf_GetImport) ',8a)"
   character(*),parameter :: F01   = "('(ocn_esmf_GetImport) ',a,4i8)"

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
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   nBuf = size(fptr, 2)   ! size of data
   kBuf = size(fptr, 1)  ! number of fields
   nFields = size(docn_data_fldNameMap_c2m,2)

   if (nBun /= nBuf) then
      write(dlogunit,F01) 'ERROR in data sizes: bundle size is ',nBun
      write(dlogunit,F01) 'ERROR in data sizes: buffer size is ',nBuf
      call shr_sys_abort(subName//'ERROR in data sizes')
   endif

   if (firstCall) then
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in model bundle: ',kBun
      if (dloglevel > 0) write(dlogunit,F01) 'number of fields in h->m  buffer: ',kBuf
      !--- document optional fields ---
      do k = 1,nFields ! document status of optional fields
         required = ( trim(docn_data_fldNameMap_c2m(3,k)) == "required" ) 
         fldName  =   trim(docn_data_fldNameMap_c2m(1,k)) 
         if (required) then
            kBuf = esmfshr_get_rattr_index(array, trim(fldName))
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in x2o_o')
            end if
         else
            kBuf = esmfshr_get_rattr_index(array, trim(fldName))
            available = ( kBuf > 0 )
            if (.not. available .and. dloglevel > 0) write(dlogunit,F00) 'optional field absent : ',trim(fldName)
            if (      available .and. dloglevel > 0) write(dlogunit,F00) 'optional field present: ',trim(fldName)
         end if
      end do
   endif

   !----------------------------------------------------------------------------
   ! copy data from x2o_o into bundle (uses fldNameMap defined above)
   !----------------------------------------------------------------------------
   do k = 1,nFields

      !--- locate data in model's bundle (must be available) ---
      fldName  = trim(docn_data_fldNameMap_c2m(2,k)) 
      call dshr_bundle_getFieldIndex(bun,fldName,kBun)
      if (kBun < 1) & ! not available
      &   call shr_sys_abort(subName//'ERROR field not found in model: '//trim(fldName))

      !--- locate data in hub->model message buffer (data may be optional) ---
      fldName  =   trim(docn_data_fldNameMap_c2m(1,k)) 
      required = ( trim(docn_data_fldNameMap_c2m(3,k)) == "required" ) 
      kBuf = esmfshr_get_rattr_index(array, trim(fldName))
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

end subroutine docn_GetImport_esmf

!===============================================================================
!===============================================================================

end module ocn_comp_esmf
