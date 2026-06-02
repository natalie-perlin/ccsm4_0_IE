module ice_comp_mct

   use shr_kind_mod, only:  R8=>SHR_KIND_R8, IN=>SHR_KIND_IN, CS=>SHR_KIND_CS
   use shr_sys_mod   ! shared system calls
   use shr_date_mod  ! date data-type and methods
   use shr_timer_mod ! timers
   use shr_const_mod ! constants
   use shr_file_mod  ! i/o stuff

   use dshr_domain   ! domain data types
   use dshr_bundle   ! bundle data types
   use dshr_rest

   use dice_data     ! holds global/public data
   use dice_init     ! initialize phase
   use dice_phys     ! physics to advance model state
   use dice_final    ! finalize phase
   use dice_control  ! control flags
   use dice_data, only : dloglevel => dice_data_logLevel
   use dice_data, only : dlogunit  => dice_data_logUnit

   use mct_mod
   use esmf_mod
   use seq_flds_mod
   use seq_flds_indices
   use seq_cdata_mod
   use seq_infodata_mod
   use seq_timemgr_mod

   use perf_mod

   implicit none

   public :: ice_init_mct
   public :: ice_run_mct
   public :: ice_final_mct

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
   character(*),parameter :: subName =  "(ice_comp_mct) "
   character(*),parameter :: F00    = "('(ice_comp_mct) ',8a)"
   character(*),parameter :: F10    = "('(ice_comp_mct) date & time:',1x, &
                                    &   a4,2('-',a2),2x,a2,2(':',a2))"
   character(*),parameter :: F98    = "('(ice_comp_mct) ',72('=')/, &
                                    &   '(ice_comp_mct) ',a/, &
                                    &   '(ice_comp_mct) ',72('='))"
   character(*),parameter :: F99    = "('(ice_comp_mct) ',72('-'))"

   save ! save everything

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================

 subroutine ice_init_mct( EClock, cdata_i, x2i_i, i2x_i, NLFilename )

   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_Clock)            , intent(in)    :: EClock
   type(seq_cdata)             , intent(inout) :: cdata_i
   type(mct_aVect)             , intent(inout) :: x2i_i, i2x_i
   character(len=*), optional  , intent(in)    :: NLFilename ! Namelist filename
   
   !----- local -----
   integer                               :: ICEID
   integer                               :: mpicom_ice
   type(mct_gsMap)             , pointer :: gsMap_i
   type(mct_gGrid)             , pointer :: dom_i
   type(seq_infodata_type)     , pointer :: infodata   ! Input init object
   integer                               :: lsize
   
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

   !----- formats -----
   character(*),parameter :: subName = '(ice_init_mct) '
   character(*),parameter :: F00   = "('(ice_init_mct) ',8a)"

!--------------------------------------------------------------------------------
!
!--------------------------------------------------------------------------------
   
   ! Set cdata pointers

   call seq_cdata_setptrs(cdata_i, ID=ICEID, mpicom=mpicom_ice, &
        gsMap=gsMap_i, dom=dom_i, infodata=infodata)

   ! Establish intra-model comm & PID
   
   dice_data_comm = mpicom_ice                                   ! model's internal MPI comm group
   call mpi_comm_rank(dice_data_comm, dice_data_commPID , rcode) ! PID wrt comm
   call mpi_comm_size(dice_data_comm, dice_data_commSize, rcode) ! number of tasks in comm

   !--- set local log level, higher is more output, should be in namelist ---
   if (dice_data_commPID == 0) then
      dlogLevel = 1
   else
      dlogLevel = 0
   endif

   !--- open log file ---
   if (dice_data_commPID==0) then
      dlogUnit = shr_file_getUnit()
      call shr_file_setIO('ice_modelio.nml',dlogUnit)
      call shr_sys_flush(dlogunit)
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
      write(dlogunit,F00) 'dice7: CCSM data ocean component model'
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

   ! Get data from infodata object - namelist values will be overwritten with these values

   call seq_infodata_GetData(infodata, case_desc=caseDesc, case_name=caseName) 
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

   ! Initialize dice (read namelist flags)

   call dice_init_initialize(caseName, caseDesc, restType) ! read namelist files
   call dice_control_flagUpdate()                          ! update control flags

   ! Set start date (as specified by sync clock)

   call seq_timemgr_EClockGetData(EClock, start_ymd=start_ymd, start_tod=start_tod)
   call seq_timemgr_EClockGetData(EClock, curr_ymd=current_ymd, curr_tod=current_tod)
   call seq_timemgr_EClockGetData(EClock, dtime=dtime)
   if (mod(86400,dtime) /= 0) then
      write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
      call shr_sys_abort(subname//' dtime error ')
   endif
   dice_control_nCpl = 86400/dtime
   dice_data_date = shr_date_initCDate( cdate=start_ymd, ns=dice_control_nCpl, sec=start_tod )

   if (dloglevel > 0) write(dlogunit,*) subName,'dice7: initial cdate = ',current_ymd, &
   &                 ' sec = ',current_tod,' ns = ',dice_control_ncpl, 'dtime = ',dtime

   ! Initialize MCT gsMap, domain, attribute vectors 

   call ice_SetGSMap_mct( mpicom_ice, ICEID, gsMap_i ) 
   lsize = mct_gsMap_lsize(gsMap_i, mpicom_ice)

   call ice_domain_mct( lsize, gsMap_i, dom_i )

   call mct_aVect_init(x2i_i, rList=seq_flds_x2i_fields, lsize=lsize)
   call mct_aVect_zero(x2i_i)

   call mct_aVect_init(i2x_i, rList=seq_flds_i2x_fields, lsize=lsize) 
   call mct_aVect_zero(i2x_i)

   ! Create export state

   call shr_date_getYMD  (dice_data_date,year,month,day,sec)                          
   if (sec==0 .or. dice_control_debug>1) call dice_control_tStampWrite("dice7",year,month,day,sec)
   call dice_phys_dataIn(dice_data_date) ! prep stream data (may not be necessary)
   call dice_phys_advance()
   call dice_PutExport_mct( dice_data_bunM2C, i2x_i )
   call seq_infodata_PutData(infodata, ice_prognostic=.true.)

   call dshr_domain_getDims(dice_data_domainG,ngi,ngj)
   call seq_infodata_PutData(infodata, ice_nx=ngi, ice_ny=ngj)

  !----------------------------------------------------------------------------
  ! Reset shr logging to original values
  !----------------------------------------------------------------------------
   call shr_file_setLogUnit (shrlogunit)
   call shr_file_setLogLevel(shrloglev)

   call shr_timer_stop(timerInit)
   call shr_sys_flush(dlogunit)

end subroutine ice_init_mct

!===============================================================================

subroutine ice_run_mct( EClock, cdata_i, x2i_i, i2x_i)

  !----- arguments -----
  type(ESMF_Clock)            , intent(in)    :: EClock
  type(seq_cdata)             , intent(inout) :: cdata_i
  type(mct_aVect)             , intent(inout) :: x2i_i
  type(mct_aVect)             , intent(inout) :: i2x_i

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

   !----- formats -----
   character(*),parameter :: subName = "(ice_run_mct) "
   character(*),parameter :: F00   = "('(ice_run_mct) ',8a)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (dloglevel > 0) write(dlogunit,F00) "enter"

  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
  call shr_file_getLogUnit (shrlogunit)
  call shr_file_getLogLevel(shrloglev)
  call shr_file_setLogUnit (dlogUnit)
   
  !----------------------------------------------------------------------
  ! set model date to incoming cpl sync clock date
  ! which will be the model's date at the END of this time step
  !----------------------------------------------------------------------

   call seq_timemgr_EClockGetData(EClock, curr_ymd=ymd, curr_tod=tod)
   call seq_timemgr_EClockGetData(EClock, dtime=dtime)
   if (mod(86400,dtime) /= 0) then
      write(dlogunit,*) subname,' dtime must divide a day evenly ',dtime
      call shr_sys_abort(subname//' dtime error ')
   endif
   dice_control_nCpl = 86400/dtime
   dice_data_date = shr_date_initCDate( cdate=ymd, ns=dice_control_nCpl, sec=tod )

   if (dloglevel > 0) write(dlogunit,*) subName,'target cdate = ',ymd,&
        ' sec = ',tod,' ncpl = ',dice_control_ncpl, 'dt = ',dtime
  
  !----------------------------------------------------------------------
  ! Run dice (advance to target date)
  !----------------------------------------------------------------------
  
  call shr_timer_start(timerRcv)
  call dice_GetImport_mct(x2i_i, dice_data_bunC2M)
  call shr_timer_stop(timerRcv)
  
  call shr_timer_start(timerRun)
  call dice_phys_dataIn(dice_data_date) ! prep stream data (may not be necessary)
  call dice_phys_advance()              ! advance to target date

  call shr_date_getYMD(dice_data_date,year,month,day,sec)                          
  if (sec==0 .or. dice_control_debug > 1) call dice_control_tStampWrite("dice7",year,month,day,sec)                         

  restNow = seq_timemgr_RestartAlarmIsOn(EClock) ! flags restart at target date
  if (restNow) then
     if (dshr_bundle_checkInit(dice_data_bunM2M)) then
        call dshr_bundle_gather(dice_data_bunM2MG,dice_data_bunM2M,dice_data_comm)
     end if
     if (dice_data_commPID==0) then
        call dshr_rest_write(dice_data_bunM2MG,dice_data_stream, &
             dice_data_date,"dice7",dice_control_caseName,dice_control_caseDesc,&
             dice_control_restPFile)
     end if
  end if
  call shr_timer_stop(timerRun)
  
  call shr_timer_start(timerSnd)
  call dice_PutExport_mct(dice_data_bunM2C, i2x_i) 
  call shr_timer_stop (timerSnd) 
  
  !----------------------------------------------------------------------
  ! Check consistency of model time with sync clock
  ! (shouldn't be necessary, model date was set to sync clock date)
  !----------------------------------------------------------------------
  
  call shr_date_getCdate(dice_data_date,ymd,tod)
  if ( .not. seq_timemgr_EClockDateInSync( EClock, ymd, tod ) )then
     call seq_timemgr_EClockGetData( Eclock, curr_ymd=ymd1, curr_tod=tod1 )
     write(dlogunit,*)'dice ymd=',ymd ,' dice tod= ',tod
     write(dlogunit,*)'sync ymd=',ymd1,' sync tod= ',tod1
     call shr_sys_abort( subname//': dice clock is not in sync with cpl EClock' )
  end if

  !----------------------------------------------------------------------------
  ! Reset shr logging to my original values
  !----------------------------------------------------------------------------
  call shr_file_setLogUnit (shrlogunit)
  call shr_file_setLogLevel(shrloglev)
  
end subroutine ice_run_mct

!===============================================================================

subroutine ice_final_mct( )

   !----- formats -----
   character(*),parameter :: subName = "(ice_final_mct) "
   character(*),parameter :: F00   = "('(ice_final_mct) ',8a)"

!------------------------------------------------------------------------------
! Finalize routine 
! Note that restart for final timestep was written in run phase.
!------------------------------------------------------------------------------

  call shr_sys_flush(dlogunit)
  close(dlogunit)
  
end subroutine ice_final_mct

!===============================================================================
! local/private routines
!===============================================================================

!===============================================================================

subroutine ice_domain_mct( lsize, gsMap_i, dom_i )

  !----- arguments -----
  integer        , intent(in)    :: lsize
  type(mct_gsMap), intent(in)    :: gsMap_i
  type(mct_ggrid), intent(inout) :: dom_i  

  !----- local -----
  integer(IN)          :: n,j,i      ! indices
  integer(IN)          :: ni,nj      ! sizes

  real(R8),allocatable :: lat  (:,:) ! domain data: latitude
  real(R8),allocatable :: lon  (:,:) ! domain data: longitude
  real(R8),allocatable :: area (:,:) ! domain data: area
  real(R8),allocatable :: mask (:,:) ! domain data: mask
  real(R8),allocatable :: frac (:,:) ! domain data: frac
  real(R8),allocatable :: index(:,:) ! domain data: cell index
  
  real(R8)   , pointer :: data(:)    ! temporary
  integer(IN), pointer :: idata(:)   ! temporary

!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  ! Initialize mct domain type
  ! lat/lon in degrees,  area in radians^2, mask is 1 (ocean), 0 (non-ocean)
  !
  call mct_gGrid_init( GGrid=dom_i, CoordChars=trim(seq_flds_dom_coord), &
     OtherChars=trim(seq_flds_dom_other), lsize=lsize )

  allocate(data(lsize))

  ! Determine global gridpoint number attribute, GlobGridNum, which is set automatically by MCT

  call mct_gsMap_orderedPoints(gsMap_i, dice_data_commPID, idata)
  call mct_gGrid_importIAttr(dom_i,'GlobGridNum',idata,lsize)
  call mct_gGrid_importIAttr(dom_i,'GlobGridNum',idata,lsize)

  ! Determine domain (numbering scheme is: West to East and South to North to South pole)
  ! Initialize attribute vector with special value

  data(:) = -9999.0_R8 
  call mct_gGrid_importRAttr(dom_i,"lat"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom_i,"lon"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom_i,"area" ,data,lsize) 
  call mct_gGrid_importRAttr(dom_i,"aream",data,lsize) 
  data(:) = 0.0_R8     
  call mct_gGrid_importRAttr(dom_i,"mask",data,lsize) 
  call mct_gGrid_importRAttr(dom_i,"frac",data,lsize) 

  ! Load domain info into domain

  call dshr_domain_getDims(dice_data_domain, ni, nj)
  allocate(lat(ni,nj))
  allocate(lon(ni,nj))
  allocate(mask(ni,nj))
  allocate(area(ni,nj))
  allocate(frac(ni,nj))
  call dshr_domain_getData(dice_data_domain,lat  ,"lat"  )
  call dshr_domain_getData(dice_data_domain,lon  ,"lon"  )
  call dshr_domain_getData(dice_data_domain,area ,"area" )
  call dshr_domain_getData(dice_data_domain,mask ,"mask" )
  call dshr_domain_getData(dice_data_domain,frac ,"frac" )

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = lon(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_i,"lon",data,lsize) 

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = lat(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_i,"lat",data,lsize) 

  ! Note that area read in from domain file is assumed to be in radians^2

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = area(i,j) 
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_i,"area",data,lsize) 

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = mask(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_i,"mask" ,data,lsize) 

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = frac(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_i,"frac" ,data,lsize) 

  deallocate(lat,lon,mask,area,frac,data,idata)

end subroutine ice_domain_mct

!===============================================================================

subroutine ice_SetGSMap_mct( mpicom_ice, ICEID, gsMap_i )

  !----- arguments -----
  integer        , intent(in)  :: mpicom_ice
  integer(IN)    , intent(in)  :: ICEID
  type(mct_gsMap), intent(out) :: gsMap_i
  
  !----- local -----
  integer(IN)             :: n,i,j         ! indices 
  integer(IN)             :: ni,nj         ! data array dimensions, local
  integer(IN)             :: ngi,ngj       ! data array dimensions, global
  real(R8)   ,allocatable :: index(:,:)    ! domain data: cell index
  integer(IN),allocatable :: gindex(:)     ! data buffer: global index data

!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT global seg map
!-------------------------------------------------------------------------------

  call dshr_domain_getDims(dice_data_domain ,ni ,nj )
  call dshr_domain_getDims(dice_data_domainG,ngi,ngj)
  allocate(index(ni,nj),gindex(ni*nj))
  call dshr_domain_getData(dice_data_domain,index,"index")

  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     gindex(n) = index(i,j)
  enddo  
  enddo  

  call mct_gsMap_init( gsMap_i, gindex, mpicom_ice, ICEID, ni*nj, ngi*ngj )

  deallocate(index,gindex)
  
end subroutine ice_SetgsMap_mct
  
!===============================================================================

subroutine dice_PutExport_mct( bun, i2x_i )

   !----- arguments -----
   type(dshr_bundle_bundleType),intent(inout) :: bun       ! bundle to pack
   type(mct_aVect)             ,intent(out)   :: i2x_i     ! Export state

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

   !----- formats -----
   character(*),parameter :: subName = "(ice_mct_PutExport) "
   character(*),parameter :: F00   = "('(ice_mct_PutExport) ',8a)"
   character(*),parameter :: F01   = "('(ice_mct_PutExport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: pack outgoing message export data with data in model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj
   nBuf = mct_aVect_lsize(i2x_i)   ! size of data
   kBuf = mct_aVect_nRAttr(i2x_i)  ! number of fields
   nFields = size(dice_data_fldNameMap_m2c,2)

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
         required = ( trim(dice_data_fldNameMap_m2c(3,k)) == "required" ) 
         fldName  =   trim(dice_data_fldNameMap_m2c(1,k)) 
         if (required) then
            kBuf = mct_aVect_indexRA(i2x_i, trim(fldName), perrWith=subName)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in msg buffer')
            end if
         else
            kBuf = mct_aVect_indexRA(i2x_i, trim(fldName), perrWith='quiet')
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
      fldName  = trim(dice_data_fldNameMap_m2c(2,k)) 
      call dshr_bundle_getFieldIndex(bun,fldName,kBun)
      if (kBun < 1) & ! not available
      &   call shr_sys_abort(subName//'ERROR field not found in model: '//trim(fldName))

      !--- locate data in hub->model message buffer (data may be optional) ---
      fldName  =   trim(dice_data_fldNameMap_m2c(1,k)) 
      required = ( trim(dice_data_fldNameMap_m2c(3,k)) == "required" ) 
      kBuf = mct_aVect_indexRA(i2x_i, trim(fldName), perrWith='quiet')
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
            i2x_i%Rattr(kBuf,n) = data2d(i,j) 
         end do
         end do
      end if
   enddo

   firstCall = .false.

end subroutine dice_PutExport_mct

!===============================================================================

subroutine dice_GetImport_mct ( x2i_i, bun )

   !----- arguments -----
   type(mct_aVect), intent(out) :: x2i_i             ! Export state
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

   !----- formats -----
   character(*),parameter :: subName = "(ice_mct_GetImport) "
   character(*),parameter :: F00   = "('(ice_mct_GetImport) ',8a)"
   character(*),parameter :: F01   = "('(ice_mct_GetImport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: unpack incoming message data into model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj                  
   nBuf = mct_aVect_lsize(x2i_i)  ! size of data
   kBuf = mct_aVect_nRAttr(x2i_i) ! number of fields
   nFields = size(dice_data_fldNameMap_c2m,2)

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
         required = ( trim(dice_data_fldNameMap_c2m(3,k)) == "required" ) 
         fldName  =   trim(dice_data_fldNameMap_c2m(1,k)) 
         if (required) then
            kBuf = mct_aVect_indexRA(x2i_i, trim(fldName), perrWith=subName)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in x2i_i')
            end if
         else
            kBuf = mct_aVect_indexRA(x2i_i, trim(fldName), perrWith='quiet')
            available = ( kBuf > 0 )
            if (.not. available .and. dloglevel > 0) write(dlogunit,F00) 'optional field absent : ',trim(fldName)
            if (      available .and. dloglevel > 0) write(dlogunit,F00) 'optional field present: ',trim(fldName)
         end if
      end do
   endif

   !----------------------------------------------------------------------------
   ! copy data from x2i_i into bundle (uses fldNameMap defined above)
   !----------------------------------------------------------------------------
   do k = 1,nFields

      !--- locate data in model's bundle (must be available) ---
      fldName  = trim(dice_data_fldNameMap_c2m(2,k)) 
      call dshr_bundle_getFieldIndex(bun,fldName,kBun)
      if (kBun < 1) & ! not available
      &   call shr_sys_abort(subName//'ERROR field not found in model: '//trim(fldName))

      !--- locate data in hub->model message buffer (data may be optional) ---
      fldName  =   trim(dice_data_fldNameMap_c2m(1,k)) 
      required = ( trim(dice_data_fldNameMap_c2m(3,k)) == "required" ) 
      kBuf = mct_aVect_indexRA(x2i_i, trim(fldName), perrWith='quiet')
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
            data2d(i,j) = x2i_i%rAttr(kBuf,n)
         enddo
         enddo
      end if
   enddo

   firstCall = .false.

end subroutine dice_GetImport_mct

!===============================================================================
!===============================================================================

end module ice_comp_mct
