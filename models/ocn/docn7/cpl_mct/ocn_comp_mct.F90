!===============================================================================
! SVN: $Id: ocn_comp_mct.F90 16799 2009-06-25 02:16:36Z mvertens $ 
! SVN: $URL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/cpl_mct/ocn_comp_mct.F90 $
!===============================================================================

module ocn_comp_mct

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

   use mct_mod
   use esmf_mod
   use seq_flds_mod
   use seq_flds_indices
   use seq_cdata_mod
   use seq_infodata_mod
   use seq_timemgr_mod

   use perf_mod

   implicit none

   public :: ocn_init_mct
   public :: ocn_run_mct
   public :: ocn_final_mct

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
   character(*),parameter :: subName =  "(ocn_comp_mct) "
   character(*),parameter :: F00    = "('(ocn_comp_mct) ',8a)"
   character(*),parameter :: F10    = "('(ocn_comp_mct) date & time:',1x, &
                                    &   a4,2('-',a2),2x,a2,2(':',a2))"
   character(*),parameter :: F98    = "('(ocn_comp_mct) ',72('=')/, &
                                    &   '(ocn_comp_mct) ',a/, &
                                    &   '(ocn_comp_mct) ',72('='))"
   character(*),parameter :: F99    = "('(ocn_comp_mct) ',72('-'))"

   integer(IN) :: debug = 0 ! internal debug level

   save ! save everything

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================

 subroutine ocn_init_mct( EClock, cdata_o, x2o_o, o2x_o, NLFilename )

   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_Clock)            , intent(in)    :: EClock
   type(seq_cdata)             , intent(inout) :: cdata_o
   type(mct_aVect)             , intent(inout) :: x2o_o, o2x_o
   character(len=*), optional  , intent(in)    :: NLFilename ! Namelist filename
   
   !----- local -----
   integer                               :: OCNID	
   integer                               :: mpicom_o
   type(mct_gsMap)             , pointer :: gsMap_o
   type(mct_gGrid)             , pointer :: dom_o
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

   character(*),parameter :: subName = "(ocn_init_mct) "
   !----------------------------------------------------------
   
   ! Set cdata pointers

   call seq_cdata_setptrs(cdata_o, ID=OCNID, mpicom=mpicom_o, &
        gsMap=gsMap_o, dom=dom_o, infodata=infodata)

   ! Establish intra-model comm & PID
   
   docn_data_comm = mpicom_o                                   ! model's internal MPI comm group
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

   ! Get data from infodata object - namelist values will be overwritten with these values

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

   if (dloglevel > 0) write(dlogunit,*)' docn7: initial cdate = ',current_ymd,' sec = ',current_tod,&
        ' ns = ',docn_control_ncpl, 'dtime = ',dtime

   ! Initialize MCT gsMap, domain, attribute vectors 

   call ocn_SetGSMap_mct( mpicom_o, OCNID, gsMap_o ) 	
   lsize = mct_gsMap_lsize(gsMap_o, mpicom_o)

   call ocn_domain_mct( lsize, gsMap_o, dom_o )

   call mct_aVect_init(x2o_o, rList=seq_flds_x2o_fields, lsize=lsize)
   call mct_aVect_zero(x2o_o)

   call mct_aVect_init(o2x_o, rList=seq_flds_o2x_fields, lsize=lsize) 
   call mct_aVect_zero(o2x_o)

   ! Create export state

   call shr_date_getYMD  (docn_data_date,year,month,day,sec)                          
   if (sec==0 .or. docn_control_debug>1) call docn_control_tStampWrite("docn7",year,month,day,sec)
   call docn_phys_dataIn(docn_data_date) ! prep stream data (may not be necessary)
   call docn_phys_advance()
   call docn_PutExport_mct( docn_data_bunM2C, o2x_o )
   call seq_infodata_PutData(infodata, ocn_prognostic=.true., ocnrof_prognostic=.false.)

   call dshr_domain_getDims(docn_data_domainG,ngi,ngj)
   call seq_infodata_PutData(infodata, ocn_nx=ngi, ocn_ny=ngj)

  !----------------------------------------------------------------------------
  ! Reset shr logging to original values
  !----------------------------------------------------------------------------
   call shr_file_setLogUnit (shrlogunit)
   call shr_file_setLogLevel(shrloglev)

   call shr_timer_stop(timerInit)
   call shr_sys_flush(dlogunit)

end subroutine ocn_init_mct

!===============================================================================

subroutine ocn_run_mct( EClock, cdata_o, x2o_o, o2x_o)

  !----- arguments -----
  type(ESMF_Clock)            , intent(in)    :: EClock
  type(seq_cdata)             , intent(inout) :: cdata_o
  type(mct_aVect)             , intent(inout) :: x2o_o
  type(mct_aVect)             , intent(inout) :: o2x_o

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
  !----------------------------------------------------------------------------
  !
  !----------------------------------------------------------------------------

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
  call docn_GetImport_mct(x2o_o, docn_data_bunC2M)
  call shr_timer_stop(timerRcv)
  
  call shr_timer_start(timerRun)
  call shr_date_getYMD(docn_data_date,year,month,day,sec)                          
  if (sec==0.or.docn_control_debug > 1) call docn_control_tStampWrite("docn7",year,month,day,sec)

  call docn_phys_dataIn(docn_data_date) ! prep stream data (may not be necessary)
  call docn_phys_advance()
  call shr_timer_stop(timerRun)
  
  call shr_timer_start(timerSnd)
  call docn_PutExport_mct(docn_data_bunM2C, o2x_o) 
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
  
end subroutine ocn_run_mct

!===============================================================================

subroutine ocn_final_mct( )

  !----------------------------------------------------------------------------
  ! Finalize routine 
  !----------------------------------------------------------------------------
  
  ! Note that restart for final timestep was written in run phase.

  call shr_sys_flush(dlogunit)
  close(dlogunit)
  
end subroutine ocn_final_mct

!===============================================================================
! local/private routines
!===============================================================================

!===============================================================================

subroutine ocn_domain_mct( lsize, gsMap_o, dom_o )

  !----- arguments -----
  integer        , intent(in)    :: lsize
  type(mct_gsMap), intent(in)    :: gsMap_o
  type(mct_ggrid), intent(inout) :: dom_o  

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
  call mct_gGrid_init( GGrid=dom_o, CoordChars=trim(seq_flds_dom_coord), &
     OtherChars=trim(seq_flds_dom_other), lsize=lsize )

  allocate(data(lsize))

  ! Determine global gridpoint number attribute, GlobGridNum, which is set automatically by MCT

  call mct_gsMap_orderedPoints(gsMap_o, docn_data_commPID, idata)
  call mct_gGrid_importIAttr(dom_o,'GlobGridNum',idata,lsize)
  call mct_gGrid_importIAttr(dom_o,'GlobGridNum',idata,lsize)

  ! Determine domain (numbering scheme is: West to East and South to North to South pole)
  ! Initialize attribute vector with special value

  data(:) = -9999.0_R8 
  call mct_gGrid_importRAttr(dom_o,"lat"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom_o,"lon"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom_o,"area" ,data,lsize) 
  call mct_gGrid_importRAttr(dom_o,"aream",data,lsize) 
  data(:) = 0.0_R8     
  call mct_gGrid_importRAttr(dom_o,"mask",data,lsize) 
  call mct_gGrid_importRAttr(dom_o,"frac",data,lsize) 

  ! Load domain info into domain

  call dshr_domain_getDims(docn_data_domain, ni, nj)
  allocate(lat(ni,nj))
  allocate(lon(ni,nj))
  allocate(mask(ni,nj))
  allocate(area(ni,nj))
  allocate(frac(ni,nj))
  call dshr_domain_getData(docn_data_domain,lat  ,"lat"  )
  call dshr_domain_getData(docn_data_domain,lon  ,"lon"  )
  call dshr_domain_getData(docn_data_domain,area ,"area" )
  call dshr_domain_getData(docn_data_domain,mask ,"mask" )
  call dshr_domain_getData(docn_data_domain,frac ,"frac" )

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = lon(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_o,"lon",data,lsize) 

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = lat(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_o,"lat",data,lsize) 

  ! Note that area read in from domain file is assumed to be in radians^2

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = area(i,j) 
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_o,"area",data,lsize) 

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = mask(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_o,"mask" ,data,lsize) 

  n=0                                                                                    
  do j=1,nj
     do i=1,ni
        n=n+1                                                                               
        data(n) = frac(i,j)
     enddo
  enddo
  call mct_gGrid_importRAttr(dom_o,"frac" ,data,lsize) 

  deallocate(lat,lon,mask,area,frac,data,idata)

end subroutine ocn_domain_mct

!===============================================================================

subroutine ocn_SetGSMap_mct( mpicom_o, OCNID, gsMap_o )

  !----- arguments -----
  integer        , intent(in)  :: mpicom_o
  integer(IN)    , intent(in)  :: OCNID
  type(mct_gsMap), intent(out) :: gsMap_o
  
  !----- local -----
  integer(IN)             :: n,i,j         ! indices 
  integer(IN)             :: ni,nj         ! data array dimensions, local
  integer(IN)             :: ngi,ngj       ! data array dimensions, global
  real(R8)   ,allocatable :: index(:,:)    ! domain data: cell index
  integer(IN),allocatable :: gindex(:)     ! data buffer: global index data

!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT global seg map
!-------------------------------------------------------------------------------

  call dshr_domain_getDims(docn_data_domain ,ni ,nj )
  call dshr_domain_getDims(docn_data_domainG,ngi,ngj)
  allocate(index(ni,nj),gindex(ni*nj))
  call dshr_domain_getData(docn_data_domain,index,"index")

  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     gindex(n) = index(i,j)
  enddo  
  enddo  

  call mct_gsMap_init( gsMap_o, gindex, mpicom_o, OCNID, ni*nj, ngi*ngj )

  deallocate(index,gindex)
  
end subroutine ocn_SetgsMap_mct
  
!===============================================================================

subroutine docn_PutExport_mct( bun, o2x_o )

   !----- arguments -----
   type(dshr_bundle_bundleType),intent(inout) :: bun       ! bundle to pack
   type(mct_aVect)             ,intent(out)   :: o2x_o     ! Export state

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
   character(*),parameter :: subName = "(ocn_mct_PutExport) "
   character(*),parameter :: F00   = "('(ocn_mct_PutExport) ',8a)"
   character(*),parameter :: F01   = "('(ocn_mct_PutExport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: pack outgoing message export data with data in model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj
   nBuf = mct_aVect_lsize(o2x_o)   ! size of data
   kBuf = mct_aVect_nRAttr(o2x_o)  ! number of fields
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
            kBuf = mct_aVect_indexRA(o2x_o, trim(fldName), perrWith=subName)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in msg buffer')
            end if
         else
            kBuf = mct_aVect_indexRA(o2x_o, trim(fldName), perrWith='quiet')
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
      kBuf = mct_aVect_indexRA(o2x_o, trim(fldName), perrWith='quiet')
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
            o2x_o%Rattr(kBuf,n) = data2d(i,j) 
         end do
         end do
      end if
   enddo

   firstCall = .false.

end subroutine docn_PutExport_mct

!===============================================================================

subroutine docn_GetImport_mct ( x2o_o, bun )

   !----- arguments -----
   type(mct_aVect), intent(out) :: x2o_o             ! Export state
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
   character(*),parameter :: subName = "(ocn_mct_GetImport) "
   character(*),parameter :: F00   = "('(ocn_mct_GetImport) ',8a)"
   character(*),parameter :: F01   = "('(ocn_mct_GetImport) ',a,4i8)"

!-------------------------------------------------------------------------------
! PURPOSE: unpack incoming message data into model's data type
! NOTE: only copies fields listed in fldNameMap (above), there may be others
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! confirm bundle and buffer have compatible dimensions & fields
   !----------------------------------------------------------------------------

   call dshr_bundle_getDims(bun,ni,nj,kBun)
   nBun = ni*nj                  
   nBuf = mct_aVect_lsize(x2o_o)  ! size of data
   kBuf = mct_aVect_nRAttr(x2o_o) ! number of fields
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
            kBuf = mct_aVect_indexRA(x2o_o, trim(fldName), perrWith=subName)
            available = ( kBuf > 0 )
            if (.not. available) then
               write(dlogunit,F00) 'ERROR field not found in msg buffer: ',trim(fldName)
               call shr_sys_abort(subName//'ERROR field not found in x2o_o')
            end if
         else
            kBuf = mct_aVect_indexRA(x2o_o, trim(fldName), perrWith='quiet')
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
      kBuf = mct_aVect_indexRA(x2o_o, trim(fldName), perrWith='quiet')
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
            data2d(i,j) = x2o_o%rAttr(kBuf,n)
         enddo
         enddo
      end if
   enddo

   firstCall = .false.

end subroutine docn_GetImport_mct

!===============================================================================
!===============================================================================

end module ocn_comp_mct
