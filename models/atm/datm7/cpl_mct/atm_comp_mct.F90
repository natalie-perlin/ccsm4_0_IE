!===============================================================================
! SVN: $Id: atm_comp_mct.F90 17778 2009-08-12 21:05:47Z erik $ 
! SVN: $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/cpl_mct/atm_comp_mct.F90 $
!===============================================================================

module atm_comp_mct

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
   use datm_data     ! holds global/public data
   use datm_control  ! control flags
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   use mct_mod
   use esmf_mod
   use seq_flds_mod
   use seq_flds_indices
   use seq_cdata_mod
   use seq_infodata_mod
   use seq_timemgr_mod
   use perf_mod

   implicit none

   public :: atm_init_mct
   public :: atm_run_mct
   public :: atm_final_mct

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

   !----- formats -----
   character(*),parameter :: svnURL = "SVN " // &
   "$URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/cpl_mct/atm_comp_mct.F90 $"
   character(*),parameter :: subName =  "(atm_comp_mct) "
   character(*),parameter :: F00    = "('(atm_comp_mct) ',8a)"
   character(*),parameter :: F10    = "('(atm_comp_mct) date & time:',1x,a4,2('-',a2),2x,a2,2(':',a2))"
   character(*),parameter :: F98    = "('(atm_comp_mct) ',72('=')/,'(atm_comp_mct) ',a/,'(atm_comp_mct) ',72('='))"
   character(*),parameter :: F99    = "('(atm_comp_mct) ',72('-'))"

   save ! save everything

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================

  subroutine atm_init_mct( EClock, cdata_a, x2a_a, a2x_a, NLFilename )

   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_Clock),intent(in)                 :: EClock
   type(seq_cdata), intent(inout)              :: cdata_a
   type(mct_aVect), intent(inout)              :: x2a_a
   type(mct_aVect), intent(inout)              :: a2x_a   
   character(len=*), optional,   intent(in)    :: NLFilename ! Namelist filename
   
   !----- local -----
   integer(IN)                           :: ATMID
   integer(IN)                           :: mpicom_a
   real(R8)                              :: nextsw_cday  ! calendar of next atm sw
   type(mct_gsMap)             , pointer :: gsMap_a
   type(mct_gGrid)             , pointer :: dom_a
   type(seq_infodata_type), pointer :: infodata
   integer(IN)                           :: lsize        ! Size of attribute vector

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
   integer(IN)   :: stepno          ! step number
   character(*),parameter :: subName = "(atm_init_mct) "
   !----------------------------------------------------------

   !----------------------------------------------------------------------
   ! Determine cdata points and get phase number
   !----------------------------------------------------------------------

   call seq_cdata_setptrs(cdata_a, ID=ATMID, mpicom=mpicom_a, &
        gsMap=gsMap_a, dom=dom_a, infodata=infodata)
   call seq_infodata_getData(infodata,atm_phase=phase)
   call seq_infodata_GetData(infodata,single_column=datm_control_scmMode, &
   &                         scmlat=datm_control_scmlat, scmlon=datm_control_scmLon)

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

      datm_data_comm = mpicom_a                                     ! model's internal MPI comm group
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
      ! get data from infodata object - namelist values will be overwritten with these values
      !----------------------------------------------------------------------
      call seq_infodata_GetData( infodata, case_desc=caseDesc, case_name=caseName) 
      call seq_infodata_GetData( infodata, start_type=starttype)

      if (     trim(starttype) == trim(seq_infodata_start_type_start)) then
         restType = 'initial'
      else if (trim(starttype) == trim(seq_infodata_start_type_cont) ) then
         restType = 'continue'
      else if (trim(starttype) == trim(seq_infodata_start_type_brnch)) then
         restType = 'branch'
      else
         call shr_sys_abort(subname//' ERROR: unknown starttype')
      end if

      call seq_infodata_GetData( infodata, orb_eccen=datm_control_orbEccen, &
                                 orb_mvelpp=datm_control_orbMvelpp,         &
                                 orb_lambm0=datm_control_orbLambm0,         &
                                 orb_obliqr=datm_control_orbObliqr )

      !----------------------------------------------------------------------
      ! initialize datm (read namelist flags)
      !----------------------------------------------------------------------

      call datm_init_initialize(caseName, caseDesc, restType) ! read namelist files
      call datm_control_flagUpdate()                          ! update control flags

      !----------------------------------------------------------------------
      ! set start date (as specified by sync clock) 
      !----------------------------------------------------------------------
      call seq_timemgr_EClockGetData(EClock, start_ymd=start_ymd, start_tod=start_tod)
      call seq_timemgr_EClockGetData(EClock, dtime=dtime, curr_ymd=curr_ymd, &
                                     curr_tod=curr_tod, stepno=stepno )
      if (mod(86400,dtime) /= 0) then
         write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
         call shr_sys_abort(subname//' dtime error ')
      endif
      datm_control_nCpl = 86400/dtime
      datm_data_date = shr_date_initCDate( cdate=curr_ymd, ns=datm_control_nCpl, sec=curr_tod )

      if (dloglevel > 0) write(dlogunit,*)' datm7: initial cdate = ',curr_ymd,' sec = ',curr_tod,&
           ' ns = ',datm_control_ncpl, 'dtime = ',dtime

      ! Initialize MCT gsMap 
   
      call datm_SetgsMap_mct( ATMID, gsMap_a )
      lsize = mct_gsMap_lsize(gsMap_a, datm_data_comm )
    
      call datm_domain_mct( lsize, gsMap_a, dom_a )

      call mct_aVect_init(a2x_a, rList=seq_flds_a2x_fields, lsize=lsize)
      call mct_aVect_zero(a2x_a)

      ! For now reset initial values to shr_const_spval
      a2x_a%RAttr(:,:) = shr_const_spval
   
      call mct_aVect_init(x2a_a, rList=seq_flds_x2a_fields, lsize=lsize) 
      call mct_aVect_zero(x2a_a)

      !----------------------------------------------------------------------
      ! set time step of next radiation computation  
      !----------------------------------------------------------------------
      call seq_infodata_PutData(infodata, atm_prognostic=.false.)

      if ( trim(restType) == "initial")then
         call seq_timemgr_EClockGetData( EClock, curr_cday=nextsw_cday, stepno=stepno )
      else if ( (trim(restType) == "continue" .or. trim(restType) == "branch") ) then
         nextsw_cday = datm_control_getNextRadCDay( datm_data_date, stepno=stepno )
      end if
      call seq_infodata_PutData(infodata, nextsw_cday=nextsw_cday )

      !--- Set dimension size of domain ---
      call dshr_domain_getDims(datm_data_domainG,ngi,ngj)
      call seq_infodata_PutData(infodata, atm_nx=ngi, atm_ny=ngj)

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
      call seq_infodata_PutData(infodata, nextsw_cday=nextsw_cday )

   end if

   !----------------------------------------------------------------------
   ! create export state - this will contain downward solar needed by the surface models 
   !----------------------------------------------------------------------
   call shr_date_getYMD  (datm_data_date,year,month,day,sec)                          
   if (sec==0 .or. datm_control_debug>1) call datm_control_tStampWrite("datm7",year,month,day,sec)
   call datm_phys_dataIn(datm_data_date) ! prep stream data (may not be necessary)
   call datm_phys_advance( )
   call datm_PutExport_mct( datm_data_bunM2C, a2x_a )
   
   !----------------------------------------------------------------------
   ! reset shr logging to original values 
   !----------------------------------------------------------------------
   call shr_file_setLogUnit (shrlogunit)
   call shr_file_setLogLevel(shrloglev)
   call shr_sys_flush(dlogunit)

   call shr_timer_stop(timerInit)

end subroutine atm_init_mct

!===============================================================================

subroutine atm_run_mct( EClock, cdata_a, x2a_a, a2x_a)

  !----- arguments -----
  type(ESMF_Clock)            ,intent(in)    :: EClock
  type(seq_cdata)             ,intent(inout) :: cdata_a
  type(mct_aVect)             ,intent(inout) :: x2a_a
  type(mct_aVect)             ,intent(inout) :: a2x_a

  !----- local -----
  integer(IN)    :: lsize                ! size of attribute vector
  integer(IN)    :: ymd                  ! coded date
  integer(IN)    :: tod                  ! elapsed seconds on date
  integer(IN)    :: ymd1                 ! Date (YYYYMMDD)
  integer(IN)    :: tod1                 ! Time of day
  integer(IN)    :: ier                  ! return code  
  real(R8)       :: nextsw_cday          ! calendar of next atm sw
  integer(IN)    :: shrlogunit,shrloglev ! old values
  integer(IN)    :: dtime                ! alarm run length
  integer(IN)    :: cDate,sec            ! model date (yyyymmdd) and seconds
  integer(IN)    :: year,month,day       ! model year, month, day
  type(shr_date) :: date                 ! model date 
  integer(IN)    :: stepno               ! step number at end of time step
  logical        :: restNow  
  type(seq_infodata_type), pointer :: infodata
  !----------------------------------------------------------------------------

  call shr_timer_start(timerRun)
  call t_startf('atm_run_mct')
  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
  call shr_file_getLogUnit (shrlogunit)
  call shr_file_getLogLevel(shrloglev)
  call shr_file_setLogUnit (dlogUnit)

  call seq_cdata_setptrs(cdata_a, infodata=infodata)
   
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
  call datm_PutExport_mct(datm_data_bunM2C, a2x_a) 
  call shr_timer_stop (timerSnd) 

  nextsw_cday = datm_control_getNextRadCDay( datm_data_date, stepno=stepno )
  call seq_infodata_PutData(infodata, nextsw_cday=nextsw_cday )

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

end subroutine atm_run_mct

!===============================================================================

subroutine atm_final_mct( )

  !----------------------------------------------------------------------------
  ! Finalize routine 
  !----------------------------------------------------------------------------
  
   call shr_timer_start(timerFinal)
   call datm_final_finalize()       ! execute finalization phase
   call shr_timer_stop(timerFinal)

   call shr_timer_stop(timerAll)
   call shr_timer_print_all()

end subroutine atm_final_mct

!===============================================================================
! local/private routines
!===============================================================================

!===============================================================================

subroutine datm_domain_mct( lsize, gsMap_a, dom_a )

  !----- arguments -----
  integer        , intent(in)   :: lsize
  type(mct_gsMap), intent(in)   :: gsMap_a
  type(mct_ggrid), intent(inout):: dom_a  

  !----- local -----
  integer(IN)          :: n,j,i      ! indices
  integer(IN)          :: ni,nj      ! sizes

  real(R8),allocatable :: lat  (:,:) ! domain data: latitude
  real(R8),allocatable :: lon  (:,:) ! domain data: longitude
  real(R8),allocatable :: area (:,:) ! domain data: area
  real(R8),allocatable :: mask (:,:) ! domain data: mask
  
  real(R8)   , pointer :: data(:)    ! temporary
  real(R8)   , pointer :: grid2d(:,:)! temporary
  integer(IN), pointer :: idata(:)   ! temporary
  
!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  ! Initialize mct atm domain
  
  call mct_gGrid_init( GGrid=dom_a, CoordChars=trim(seq_flds_dom_coord), &
     OtherChars=trim(seq_flds_dom_other), lsize=lsize )

  ! Allocate memory
  
  allocate(data(lsize))
  call dshr_domain_getDims(domain, ni, nj)
  allocate(grid2d(ni,nj))

  ! Initialize attribute vector with special value

  call mct_gsMap_orderedPoints(gsMap_a, datm_data_commPID, idata)
  call mct_gGrid_importIAttr(dom_a,'GlobGridNum',idata,lsize)

  ! Determine domain (numbering scheme is: West to East and South to North to South pole)
  ! Initialize attribute vector with special value

  data(:) = -9999.0_R8 
  call mct_gGrid_importRAttr(dom_a,"lat"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom_a,"lon"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom_a,"area" ,data,lsize) 
  call mct_gGrid_importRAttr(dom_a,"aream",data,lsize) 

  data(:) = 0.0_R8     
  call mct_gGrid_importRAttr(dom_a,"mask" ,data,lsize) 
  
  ! Fill in correct values for domain components

  call dshr_domain_getData(domain,grid2d,"lon"  )
  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     data(n) = grid2d(i,j)
  enddo
  enddo
  call mct_gGrid_importRAttr(dom_a,"lon",data,lsize) 

  call dshr_domain_getData(domain,grid2d  ,"lat"  )
  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     data(n) = grid2d(i,j)
  enddo
  enddo
  call mct_gGrid_importRAttr(dom_a,"lat",data,lsize) 

  call dshr_domain_getData(domain,grid2d,"area" )
  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     data(n) = grid2d(i,j)
  enddo
  enddo
  call mct_gGrid_importRAttr(dom_a,"area",data,lsize) 

  call dshr_domain_getData(domain,grid2d,"mask" )
  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     data(n) = grid2d(i,j)
  enddo
  enddo
  call mct_gGrid_importRAttr(dom_a,"mask"  ,data,lsize) 

   call dshr_domain_getData(domain,grid2d,"frac" )
   n=0
   do j=1,nj
   do i=1,ni
      n=n+1
      data(n) = grid2d(i,j)
   enddo
   enddo
   call mct_gGrid_importRAttr(dom_a,"frac" ,data,lsize)

  ! Deallocate dynamic memory
  
  deallocate(data, grid2d)

end subroutine datm_domain_mct

!===============================================================================

subroutine datm_SetgsMap_mct( ATMID, GSMap_a )


  !----- arguments -----
  integer        , intent(in)  :: ATMID
  type(mct_gsMap), intent(out) :: GSMap_a
  
  !----- local -----
  integer(IN)             :: n,i,j         ! indices 
  integer(IN)             :: ni,nj         ! data array dimensions, local
  integer(IN)             :: ngi,ngj       ! data array dimensions, global
  real(R8)   ,allocatable :: index(:,:)    ! domain data: cell index
  integer(IN),allocatable :: gindex(:)     ! data buffer: global index data

!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT global seg map
!-------------------------------------------------------------------------------


  domain  => datm_data_domain
  domainG => datm_data_domainG

  call dshr_domain_getDims(datm_data_domain ,ni ,nj )
  call dshr_domain_getDims(datm_data_domainG,ngi,ngj)

  allocate(index(ni,nj),gindex(ni*nj))

  call dshr_domain_getData(datm_data_domain,index,"index")

  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     gindex(n) = index(i,j)
  enddo  
  enddo  

  call mct_gsMap_init( gsMap_a, gindex, datm_data_comm, ATMID, ni*nj, ngi*ngj)
  
  deallocate(index,gindex)
  
end subroutine datm_SetgsMap_mct
  
!===============================================================================

subroutine datm_PutExport_mct( bun, a2x_a )

   !----- arguments -----
   type(dshr_bundle_bundleType),intent(inout) :: bun       ! bundle to pack
   type(mct_aVect)             ,intent(out)   :: a2x_a     ! Export state

   !----- local -----
   real(R8),pointer :: data2d(:,:)      ! pointer into    bundle data
   integer(IN)      :: ni,nj            ! size    of   2d bundle data
   integer(IN)      :: nf               ! # of flds in 2d bundle data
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
   character(*),parameter :: subName = "(atm_mct_PutExport) "
   character(*),parameter :: F00   = "('(atm_mct_PutExport) ',8a)"
   character(*),parameter :: F01   = "('(atm_mct_PutExport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: pack outgoing message export data with data in model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj
   nBuf = mct_aVect_lsize(a2x_a)   ! size of data
   kBuf = mct_aVect_nRAttr(a2x_a)  ! number of fields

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
            kBuf = mct_aVect_indexRA(a2x_a, trim(fldName), perrWith=subName)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in msg buffer')
            end if
         else
            kBuf = mct_aVect_indexRA(a2x_a, trim(fldName), perrWith='quiet')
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

      !--- locate data in model->drv message buffer (data may be optional) ---
      fldName  =   trim(fldNameMap(1,k)) 
      required = ( trim(fldNameMap(3,k)) == "required" ) 
      kBuf = mct_aVect_indexRA(a2x_a, trim(fldName), perrWith='quiet')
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
            a2x_a%Rattr(kBuf,n) = data2d(i,j) 
         end do
         end do
      end if
   enddo

   firstCall = .false.

end subroutine datm_PutExport_mct

!===============================================================================

subroutine datm_GetImport_mct ( x2a_a, bun )

   !----- arguments -----
   type(mct_aVect), intent(out) :: x2a_a             ! Export state
   type(dshr_bundle_bundleType),intent(inout) :: bun ! bundle to pack

   !----- local -----
   real(R8),pointer :: data2d(:,:)      ! pointer into    bundle data
   integer(IN)      :: ni,nj            ! size    of   2d bundle data
   integer(IN)      :: nf               ! # of flds in 2d bundle data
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
   character(*),parameter :: subName = "(atm_mct_GetImport) "
   character(*),parameter :: F00   = "('(atm_mct_GetImport) ',8a)"
   character(*),parameter :: F01   = "('(atm_mct_GetImport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: unpack incoming message data into model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj                  
   nBuf = mct_aVect_lsize(x2a_a)  ! size of data
   kBuf = mct_aVect_nRAttr(x2a_a) ! number of fields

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
            kBuf = mct_aVect_indexRA(x2a_a, trim(fldName), perrWith=subName)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in x2a_a')
            end if
         else
            kBuf = mct_aVect_indexRA(x2a_a, trim(fldName), perrWith='quiet')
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

      !--- locate data in drv->model message buffer (data may be optional) ---
      fldName  =   trim(fldNameMap(1,k)) 
      required = ( trim(fldNameMap(3,k)) == "required" ) 
      kBuf = mct_aVect_indexRA(x2a_a, trim(fldName), perrWith='quiet')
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
            data2d(i,j) = x2a_a%rAttr(kBuf,n)
         enddo
         enddo
      end if
   enddo

   firstCall = .false.

end subroutine datm_GetImport_mct

!===============================================================================
!===============================================================================

end module atm_comp_mct


