!===============================================================================
! SVN $Id: datm_init.F90 17351 2009-07-29 22:10:58Z kauff $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_init.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_init -- contains driver for initialization phase
!
! !DESCRIPTION:
!    This module contains the driver for initialization phase of model execution
!    o read input parameter namelist file
!    o read coordinate grids and domain mask
!    o initialize bundles
!
! !REVISION HISTORY:
!    2005-May-05 - B. Kauffman - reworked wrt new data structures in datm_data.F90
!    2004-Dec-15 - J. Schramm - first version
!
! !INTERFACE: ------------------------------------------------------------------

module datm_init

   use shr_sys_mod    ! shared system calls
   use shr_date_mod   ! shared date type and methods
   use shr_cal_mod    ! shared calendar type and methods
   use shr_stream_mod ! stream type and methods
   use shr_string_mod ! string and list methods
   use shr_file_mod   ! file get/put methods
   use shr_mpi_mod    ! mpi layer
   use shr_map_mod    ! map methods

   use dshr_kind      ! kinds for strong typing
   use dshr_domain    ! domain type and methods
   use dshr_bundle    ! bundle type and methods
   use dshr_dataIn    ! data input
   use dshr_map       ! spatial mapping/regridding 
   use dshr_tInterp   ! time interpolation
   use dshr_nml       ! dshr namelist type and methods
   use dshr_rest      ! restart file reading/writing

   use datm_nml       ! datm namelist type and methods
   use datm_data      ! holds global/public data
   use datm_phys      ! model physics
   use datm_control   ! control flags
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit
 
   implicit none

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_init_initialize  ! initialization phase

! !PUBLIC DATA MEMBERS:

  ! none

!EOP 

   integer(IN),parameter :: debug = 0 ! internal debug level

!===============================================================================
contains
!===============================================================================
  
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_init_initialize -- driver for the initialization phase
!
! !DESCRIPTION:
!    Driver for the initialization phase of model execution
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from datm7 code
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine datm_init_initialize(caseName, caseDesc, restType)

   implicit none 

! !INPUT/OUTPUT PARAMETERS:
   character(CS), intent(in), optional :: caseName     ! case name
   character(CS), intent(in), optional :: caseDesc     ! case description
   character(CS), intent(in), optional :: restType     ! run type: initial, continue, branch

!EOP

   !----- local -----
   character(CL)      :: str         ! generic char string
   character(CL)      :: fileName    ! generic file name
   character(CL)      :: filePath    ! generic file path
   character(CL)      :: domName     ! name of a domain 
   character(CL)      :: bundleFn    ! bundle restart file name
   character(CL)      :: streamFn    ! stream restart file name
   integer(IN)        :: yearFirst   ! first year to use in data stream
   integer(IN)        :: yearLast    ! last  year to use in data stream
   integer(IN)        :: yearAlign   ! data year that aligns with yearFirst
   integer(IN)        :: nStreams    ! number of input data streams
   integer(IN)        :: n           ! loop index for streams
   integer(IN)        :: mVectors    ! number of input vector definitions
   integer(IN)        :: m           ! loop index for vectors
   integer(IN)        :: nu,nv       ! index to streams with u and v components
   character(CS)      :: uName,vName ! names of (u,v) vector fields
   integer(IN)        :: kFlds       ! number of fields in bundle/list
   integer(IN)        :: k           ! loop index for fields in field list
   integer(IN)        :: i           ! generic loop index
   integer(IN)        :: nwts        ! number of weights in map
   integer(IN)        :: rCode       ! return code

   integer(IN)        :: ngi,ngj     ! size of model domain, global
   integer(IN)        :: ni,nj       ! size of model domain, local  
   integer(IN)        :: i0,j0       ! start of local domain in global domain
   integer(IN)        :: ndi,ndj     ! size of 2D domain decomposition
   integer(IN)        :: PID         ! MPI process ID
   integer(IN)        :: comm        ! MPI communicator group

   character(CL)      :: fldList     ! list of fields in bundle
   character(CL)      :: tmpList     ! list of fields, temp var
   character(CS)      :: bunNameUB   ! Upper Bound bundle name
   character(CS)      :: bunNameLB   ! Lower Bound bundle name
   character(CL)      :: nmlDomainFn ! domain file name from dshr namelist

   character(CS)      :: timeName    ! domain file: time variable name
   character(CS)      ::  lonName    ! domain file: lon  variable name
   character(CS)      ::  latName    ! domain file: lat  variable name
   character(CS)      :: maskName    ! domain file: mask variable name
   character(CS)      :: areaName    ! domain file: area variable name

   real(R8),pointer   :: mask(:,:)   ! pointer to domain mask data
   real(R8),pointer   :: frac(:,:)   ! pointer to domain frac data

   type( shr_stream_streamType),pointer :: stream    ! data stream
   type(dshr_domain_domainType),pointer :: domain    ! domain
   type(dshr_domain_domainType),pointer :: domain1   ! domain
   type(dshr_domain_domainType),pointer :: domain2   ! domain
   type(dshr_domain_domainType),pointer :: domainG   ! domain, global
   type(dshr_domain_domainType),pointer :: domainL   ! domain, local
   type(dshr_domain_domainType),pointer :: domSrc    ! domain of source grid
   type(dshr_domain_domainType),pointer :: domDst    ! domain of dest   grid
   type(dshr_bundle_bundleType),pointer :: bundle    ! bundle
   type(dshr_bundle_bundleType),pointer :: bunSrc    ! bundle on src  domain
   type(dshr_bundle_bundleType),pointer :: bunDst    ! bundle on dest domain
   type(dshr_bundle_bundleType),pointer :: bunLB     ! LB bundle
   type(dshr_bundle_bundleType),pointer :: bunUB     ! UB bundle
   type(dshr_map_mapType)      ,pointer :: mapFill   ! ptr to fill map for stream
   type(dshr_map_mapType)      ,pointer :: mapScalar ! ptr to scalar map for stream
   type(dshr_map_mapType)      ,pointer :: mapVector ! ptr to vector map for stream
   type(dshr_nml_nmlType)      ,pointer :: dshrNml   ! dshr namelist vars

   !----- formats -----
   character(*),parameter :: subName = "(datm_init_initialize) "
   character(*),parameter :: F00   = "('(datm_init_initialize) ',8a)"
   character(*),parameter :: F01   = "('(datm_init_initialize) ',a,i3,2a)"
   character(*),parameter :: F91   = "('(datm_init_initialize) ',a,10i6)"
   character(*),parameter :: F02   = "('(datm_init_initialize) ',a,i3,3a,2i3,2a)"
   character(*),parameter :: F10   = "('(datm_init_initialize) ',60('-')/, &
                             &         '(datm_init_initialize) ',a,     /, &
                             &         '(datm_init_initialize) ',60('-'))"

!-------------------------------------------------------------------------------
! Notes:
! - all processors read the namelist files, but all other input is read by
!   master proc only (pid=0) and the broadcast to all procs, if necessary.
!-------------------------------------------------------------------------------

   !--- handy values & pointers ---
   comm    =  datm_data_comm
   PID     =  datm_data_commPID
   domainG => datm_data_domainG ! undecomposed/global model domain
   domainL => datm_data_domain  ! local model domain (a tile/subset of global domain)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel > 0) &
      write(dlogunit,F00) "read shared and model-specific namelist"
   !----------------------------------------------------------------------------

   filename = "datm_dshr_in"
   call dshr_nml_readNml(datm_data_dshrNml,fileName)

   fileName = "datm_in"
   call datm_nml_readNml(datm_data_datmNml,fileName,luni=dlogunit,llev=dloglevel)

   ! Overwrite input namelist with arguments, if they are present

   dshrNml => datm_data_dshrNml
   if (present(caseName)) dshrnml%caseName = trim(caseName)
   if (present(caseDesc)) dshrnml%caseDesc = trim(caseDesc)
   if (present(restType)) dshrnml%restType = trim(restType)

   !----------------------------------------------------------------------------
   ! set initial date values, restart file names
   !----------------------------------------------------------------------------
   datm_data_date = shr_date_initCDate(19411207,24) ! drv will provide value later
   call datm_control_flagUpdate()                   ! update wrt nml input 

   if ( trim(datm_control_restType) == "initial" ) then
      if (dloglevel > 0) &
           write(dlogunit,F00) "initial run => no restart files"
      streamFn = "null"
      bundleFn = "null"
   else if ( trim(datm_control_restType) == "continue" ) then
      if (dloglevel > 0) &
           write(dlogunit,F00) "continue run => restart files specified in rpointer file"
      call dshr_rest_readPointer(datm_control_restPFile,bundleFn,streamFn)
   else if ( trim(datm_control_restType) == "branch" ) then
      if (dloglevel > 0) &
           write(dlogunit,F00) "branch run => restart files specified in dshr namelist"
      bundleFn = datm_data_dshrNml%restBFile
      streamFn = datm_data_dshrNml%restSFile
   else 
      if (dloglevel > 0) &
           write(dlogunit,F00) "ERROR: unrecognized run type: ", trim(datm_control_restType)
      call shr_sys_abort(subName//" unrecognized run type")
   end if
   if (dloglevel > 0) then
      write(dlogunit,F00) "o bundle restart file name: ",trim(bundleFn)
      write(dlogunit,F00) "o stream restart file name: ",trim(streamFn)
   end if

   !----------------------------------------------------------------------------
   write(dlogunit,F10) "initialize streams"
   !----------------------------------------------------------------------------


 if (datm_data_commPID == 0) then !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

   if ( trim(streamFn) == "null" ) then

      if (dloglevel > 0) &
           write(dlogunit,F00) "parsing and initializing list of streams in dshr namelist"

      !--- determine how many streams there are ---
      nStreams=0
      do n=1,dshr_nml_nStreamsMax
         str = datm_data_dshrNml%streams(n)
         if (trim(str) == "null") exit
         nStreams=n
         if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "stream ",n," ",trim(str)
      end do
      if (nStreams > 0) then
         if (dloglevel > 0) &
              write(dlogunit,F01) "there are ",nStreams," input streams"
      else
         if (dloglevel > 0) &
              write(dlogunit,F00) "ERROR: there are no input streams"
         call shr_sys_abort(subName//": namelist read error")
      end if

      !--- allocate vectors of stream data ---
      allocate(datm_data_stream(nStreams)      )  ! stream file names, looping interval

      !--- initialize each stream ---
      do n=1,nStreams
         if (debug>1 .and. dloglevel>0) &
              write(dlogunit,F01) "initializing stream ",n," ------------------"
         stream => datm_data_stream(n) 
         str    =  datm_data_dshrNml%streams(n) ! fileName,yearAlign,yearFirst,yearLast
         call shr_stream_parseInput(str,fileName,yearAlign,yearFirst,yearLast)
         call shr_stream_init(stream,fileName,yearFirst,yearLast,yearAlign)
         if (debug>1) call shr_stream_dataDump(stream)
      end do

   else 

      !--- input the restart data (bundle and stream data) ---
      if (dloglevel>0) write(dlogunit,F00) "stream restart file = ",trim(streamFn)
      call dshr_rest_readStream(streamFn,datm_data_stream,rCode)

      !--- determine how many streams there are ---
      nStreams = size(datm_data_stream)
      if (nStreams > 0) then
         if (dloglevel>0) write(dlogunit,F01) "there are ",nStreams," input streams"
      else
         write(dlogunit,F00) "ERROR: there are no input streams"
         call shr_sys_abort(subName//": namelist read error")
      end if

   end if

   !--- document contents of streams ---
   if (debug>1) then
      do n=1,nStreams
         call shr_stream_dataDump(datm_data_stream(n))
      end do
   end if
   allocate(datm_data_tInterpAlgo(nStreams) )  ! time interpolattion alogrithm type
   !--- Get time Interpolation alogrithm ---
   do n=1,nStreams
      stream => datm_data_stream(n) 
      call shr_stream_getTInterpAlgo( stream, datm_data_tInterpAlgo(n) )
   end do

 end if !~~~~ end if (PID == 0)    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   
   call shr_mpi_bcast(nStreams,comm,subName)

   if (datm_data_commPID /= 0) allocate(datm_data_tInterpAlgo(nStreams) )

   call shr_mpi_bcast(datm_data_tInterpAlgo,comm,subName)
! tcx stream_bcast isn't working yet?  6/11/07
!   do n = 1,nStreams
!     call shr_stream_bcast(datm_data_stream(n),comm,rCode)
!   enddo

   !----------------------------------------------------------------------------
   if (dloglevel>0) write(dlogunit,F10) "initialize global model domain"  
   !----------------------------------------------------------------------------

   if (debug>0) call dshr_domain_setDebug(debug)

   nmlDomainFn = datm_data_dshrNml%domainFile

   !--- allocate & fill (read data from file) global model domain on master PID ---
   if (datm_data_commPID == 0) then
      domName = "domainGlobal"
      if (trim(nmlDomainFn) /= 'null') then
         !--- use model domain file specified by namelist vars ---
         fileName = nmlDomainFn
         if (dloglevel>0) &
            write(dlogunit,F00) "NOTE: domain file specified in dshr namelist: ",trim(fileName)
            if (      datm_control_scmMode) write(dlogunit,F00) "NOTE: SCM mode == TRUE"
            if (.not. datm_control_scmMode) write(dlogunit,F00) "NOTE: SCM mode == FALSE"
         if (.not. datm_control_scmMode) then
            call dshr_domain_readData(datm_data_domainG,domName,fileName)
         else
            call dshr_domain_readData(datm_data_domainG,domName,fileName, &
	    & scmMode=datm_control_scmMode,scmlat=datm_control_scmLat,scmlon=datm_control_scmLon)
         end if
      else
         !--- use domain file from first stream file ---
         stream => datm_data_stream(1)
         domain => datm_data_domainG
         call shr_stream_getDomainInfo(stream,filePath,fileName,timeName,lonName,latName,maskName,areaName)
         if (dloglevel>0) write(dlogunit,F00) "NOTE: domain file not specified in dshr namelist", &
         &            " => use domain from 1st stream: ",trim(fileName)
         call shr_stream_getFile(filePath,fileName)
         if (.not. datm_control_scmMode) then
            call dshr_domain_readData(domain,domName,fileName ,lonName,latName,maskName,areaName)
         else
            call dshr_domain_readData(domain,domName,fileName ,lonName,latName,maskName,areaName, &
	    & scmMode=datm_control_scmMode,scmlat=datm_control_scmLat,scmlon=datm_control_scmLon)
         end if
      end if
      !--- atm may have read in a lnd domain file, but atm domain must be global ---
      call dshr_domain_assignPtr(domainG,"mask",mask)
      call dshr_domain_assignPtr(domainG,"frac",frac)
      mask = 1.0_R8  
      frac = 1.0_R8
      call dshr_domain_print(domainG)
   end if

   !--- allocate & fill (bcast) global model domain on all PID's ---
   call               dshr_domain_bcastInfo(domainG,domName,ngi,ngj,comm,subName) ! info needed to create
   if (PID /= 0) call dshr_domain_create   (domainG,domName,ngi,ngj)              ! create (allocate)
   call               dshr_domain_bcastData(domainG,comm,subName)                 ! fill

   !----------------------------------------------------------------------------
   if (dloglevel>0) write(dlogunit,F10) "initialize local model domain and decomposition"  
   !----------------------------------------------------------------------------
   call shr_sys_flush(dlogunit)

   domName = "domainLocal"
   call dshr_domain_getDims      (domainG,ngi,ngj,rCode)               ! get global dims
   call dshr_domain_decomp2d(comm,PID, ngi,ngj, ndi,ndj, i0,j0, ni,nj) ! compute 2d decomp
   call dshr_domain_create       (domainL,domName,ni,nj,rCode)         ! create/alloc local domain
   call dshr_domain_putDecompInfo(domainL,i0,j0,ngi,ngj,ndi,ndj,rCode) ! put decomp info into domain
   call dshr_domain_extractLocal (domainG,domainL,rCode)               ! fill local domain with data
   call dshr_domain_print        (domainL,rCode)                       ! document resulting local domain
 
   !----------------------------------------------------------------------------
   if (dloglevel>0) write(dlogunit,F10) "init bounding data and raw-stream domains, bundles, maps "
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   !--- allocate vectors of raw data bundles and domains and maps---
   allocate(datm_data_domRaw   (nStreams)) ! raw data domain
   allocate(datm_data_bunRawLB (nStreams)) ! LB bundles on raw data domain
   allocate(datm_data_bunRawUB (nStreams)) ! UB bundles on raw data domain
   allocate(datm_data_bunLB    (nStreams)) ! LB bundles on raw model domain
   allocate(datm_data_bunUB    (nStreams)) ! UB bundles on raw model domain
   allocate(datm_data_mapfill  (nStreams)) ! fill map on raw data
   allocate(datm_data_mapscalar(nStreams)) ! scalar map on raw data
   allocate(datm_data_mapvector(nStreams)) ! vector map on raw data
   allocate(datm_data_doFill   (nStreams)) ! flags a map-fill
   allocate(datm_data_doMap    (nStreams)) ! flags a map-regrid

   !--- initialize each bounding-data streams (read in the stream data files) ---
   do n=1,nStreams
      if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "working on stream ",n
      call shr_sys_flush(dlogunit)

      !--- init LB/UB data bundles on input stream domain (raw data) -----------

      !--- assign pointers ---
      if (PID == 0) stream => datm_data_stream(n) ! only root has the array of stream data
      bunLB  => datm_data_bunRawLB(n)
      bunUB  => datm_data_bunRawUB(n)
      domain => datm_data_domRaw  (n)

      !--- init (alloc) & fill raw domain for this stream ---
      write(domName,'(a,i2.2)') "domainStream",n
      if (PID == 0) call shr_stream_getDomainInfo(stream,filePath,fileName,timeName,lonName,latName,maskName,areaName)
      if (PID == 0) call shr_stream_getFile      (       filePath,fileName)
      if (PID == 0) call dshr_domain_readData (domain,domName,    fileName         ,lonName,latName,maskName,areaName)
      call               dshr_domain_bcastInfo(domain,domName,ni,nj,comm,subName) ! info needed to create
      if (PID /= 0) call dshr_domain_create   (domain,domName,ni,nj)              ! create (allocate)
      call               dshr_domain_bcastData(domain,comm,subName)               ! fill

      !--- init (but don't fill) raw bundle for this stream ---
      if (PID==0) call shr_stream_getModelFieldList(stream,fldList)
      call shr_mpi_bcast(fldList,comm,subName)

      write(bunNameLB,'(a,i2.2)') "bunRawLB",n
      write(bunNameUB,'(a,i2.2)') "bunRawUB",n
      call dshr_bundle_create(bunLB,domain,bunNameLB,fldList)
      call dshr_bundle_create(bunUB,domain,bunNameUB,fldList)

      !--- init LB/UB data bundles on model domain (mapped data) ---------------

      !--- re-assign pointers wrt mapped data ---
      bunLB  => datm_data_bunLB(n)
      bunUB  => datm_data_bunUB(n)
      domain => datm_data_domain

      write(bunNameLB,'(a,i2.2)') "bunLB",n
      write(bunNameUB,'(a,i2.2)') "bunUB",n
      !--- for cosine of solar zenith angle scaling need to add extra field names ---
      if ( trim(datm_data_tInterpAlgo(n)) == "coszen" )then
         call dshr_bundle_create(bunLB,domain,bunNameLB, &
                                 trim(fldList)//trim(dshr_tInterp_cosZScaleList))
         call dshr_bundle_create(bunUB,domain,bunNameUB, &
                                 trim(fldList)//trim(dshr_tInterp_cosZScaleList))
      !--- otherwise just use standard field names ---
      else
         call dshr_bundle_create(bunLB,domain,bunNameLB,fldList)
         call dshr_bundle_create(bunUB,domain,bunNameUB,fldList)
      end if

      !--- init/generate the maps (if necessary) -------------------------------

      !--- assign pointers ---
      mapFill   => datm_data_mapFill  (n)  ! fill map
      mapScalar => datm_data_mapScalar(n)  ! scalar map
      mapVector => datm_data_mapVector(n)  ! vector map
      bunSrc    => datm_data_bunRawLB (n)  ! contains source domain
      bunDst    => datm_data_bunLB    (n)  ! contains dest   domain
      domSrc    => datm_data_domRaw   (n)  ! source domain (global)
      domDst    => datm_data_domainG       ! dest   domain (global)

      if  ( dshr_domain_compare(domDst,domSrc,dshr_domain_compareXYabs,0.01_R8)  &
      .and. dshr_domain_compare(domDst,domSrc,dshr_domain_compareMaskSubset)) then
         !--- don't need to map or fill -------
         datm_data_doMap (n) = .false.
         datm_data_doFill(n) = .false.
      else 
         !--- need to map? --------------------
         if ( dshr_domain_compare(domDst,domSrc,dshr_domain_compareXYabs,0.01_R8)) then
            datm_data_doMap (n) = .false.
         else
            datm_data_doMap (n) = .true.
            if (.not.dshr_map_checkFilled(mapScalar)) then
               if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "* map set: bilinear"
               call dshr_map_mapSet(mapScalar,bunSrc,bunDst,name='mapScalar', &
                    type='remap',algo='bilinear',mask='dstmask',vect='scalar')
               if (debug>1) call dshr_map_print(mapScalar)
               call shr_sys_flush(dlogunit)
            endif
            if (.not.dshr_map_checkFilled(mapVector)) then
               if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "* map set: vector"
               call dshr_map_mapSet(mapVector,bunSrc,bunDst,name='mapVector', &
                    type='remap',algo='bilinear',mask='dstmask',vect='vector')
               if (debug>1) call dshr_map_print(mapVector)
               call shr_sys_flush(dlogunit)
            endif
         end if
         !--- need to fill? --------------------
         if ( dshr_domain_compare(domDst,domSrc,dshr_domain_compareMaskSubset)) then
            datm_data_doFill(n) = .false. 
         else
            if (.not.dshr_map_checkFilled(mapFill)) then
               if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "* map set: mapFill"
               call dshr_map_mapSet(mapFill,bunSrc,name='mapFill',type='fill',algo='nn',mask='nomask')
               if (debug>1 .and. dloglevel>0) call dshr_map_print(mapFill)
               call shr_sys_flush(dlogunit)
            endif
            call dshr_map_get(mapFill,shr_map_fs_nwts,nwts)
            if (nwts  > 0) datm_data_doFill(n) = .true.
            if (nwts == 0) datm_data_doFill(n) = .false.
         end if
      end if
      !--- document map & fill flags --------
      if (dloglevel>0) then
         if (      datm_data_doMap (n)) write(dlogunit,F01) "stream number ",n," map : yes"
         if (.not. datm_data_doMap (n)) write(dlogunit,F01) "stream number ",n," map : no "
         if (      datm_data_doFill(n)) write(dlogunit,F01) "stream number ",n," fill: yes"
         if (.not. datm_data_doFill(n)) write(dlogunit,F01) "stream number ",n," fill: no"
      end if

      !--- if no model domain is specified, confirm all domains are the same ---
      if (trim(nmlDomainFn) == 'null') then
         if ( datm_data_doMap(n) .or. datm_data_doFill(n) ) then
            str = "ERROR: no nml domain specified => no mapping, all domains must be the same"
            write(dlogunit,F00) str
            write(dlogunit,F01) "ERROR: stream number ",n," needs mapping or filling" 
            call shr_sys_abort(subName//trim(str))
         end if
      end if

   end do

   !----------------------------------------------------------------------------
   if (dloglevel>0) write(dlogunit,F10) "initialize vector mapping data"
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   !--- count how many vectors were specified, check syntax ---
   mVectors=0
   do m=1,dshr_nml_nVectorsMax
      fldList = datm_data_dshrNml%vectors(m)
      if (trim(fldList) == "null") exit           ! end of list of vectors?
      if ( shr_string_listIsValid(fldList) ) then ! verify valid list format
         if (dloglevel>0) write(dlogunit,F01) "vector ",m,": ",trim(fldList)
      else
         if (dloglevel>0) write(dlogunit,F01) "ERROR: vector ",m,"  is invalid: ",trim(fldList)
         call shr_sys_abort(subName//": invalid namelist vector")
      end if
      k = shr_string_listGetNum(fldList) ! verify list has exactly 2 components
      if (k /= 2) then
         if (dloglevel>0) write(dlogunit,F00) "ERROR: vector ",trim(fldList)," does not define a 2D vector"
         call shr_sys_abort(subName//": invalid vector, not 2D ")
      end if
      mVectors=m
   end do
   if (dloglevel>0) then
      if (mVectors  < 1) write(dlogunit,F00) "there are no vectors defined, nothing will be vector mapped"
      if (mVectors == 1) write(dlogunit,F00) "there is only 1 vector defined"
      if (mVectors  > 1) write(dlogunit,F01) "there are",mVectors," vectors defined"
   end if

   !--- allocate arrays that are mVectors long ---
   allocate(datm_data_nuStream  (mVectors)) ! stream that u-component is in
   allocate(datm_data_nvStream  (mVectors)) ! stream that v-component is in
   allocate(datm_data_bunRawLBuv(mVectors)) ! bundle to hold raw LB (u,v) data
   allocate(datm_data_bunRawUBuv(mVectors)) ! bundle to hold raw UB (u,v) data
   allocate(datm_data_bunLBuv   (mVectors)) ! bundle to hold     LB (u,v) data
   allocate(datm_data_bunUBuv   (mVectors)) ! bundle to hold     UB (u,v) data

   !--- locate the streams that contain the vector components ---
   do m=1,mVectors
      !--- get component names ---
      fldList = datm_data_dshrNml%vectors(m)
      call shr_string_listGetName(fldList,1,uName)
      call shr_string_listGetName(fldList,2,vName)
      !--- search for streams that have these components ---
      !--- note: last occurance is the one that is used  ---
      nu = 0
      nv = 0
      do n=1,nStreams
         bunLB => datm_data_bunRawLB(n)
         call dshr_bundle_getFieldIndex(bunLB,uName,k)
         if (k>0) nu = n
         call dshr_bundle_getFieldIndex(bunLB,vName,k)
         if (k>0) nv = n
      end do
      if (nu == 0) then
         if (dloglevel>0) write(dlogunit,F00) "ERROR: vector ",trim(fldList)," -- no stream contains ",trim(uName)
         call shr_sys_abort(subName//": invalid vector uName")
      else if (nv == 0) then
         write(dlogunit,F00) "ERROR: vector ",trim(fldList)," -- no stream contains ",trim(vName)
         call shr_sys_abort(subName//": invalid vector vName")
      else
         if (dloglevel>0) write(dlogunit,F02) "vector ",m," = ",trim(fldList)," components taken from streams ",nu,nv
         datm_data_nuStream(m) = nu
         datm_data_nvStream(m) = nv
      end if
   end do

   !--- create special bundles that contain just the two vector components ---
   do m=1,mVectors
      !--- verify u:v component raw domains are the same ---
      nu = datm_data_nuStream(m)
      nv = datm_data_nvStream(m)
      domain1 => datm_data_domRaw(nu)
      domain2 => datm_data_domRaw(nv)
      if (.not. dshr_domain_compare(domain1,domain2,dshr_domain_compareXYabs,0.01_R8)) then
         write(dlogunit,F02) "ERROR: vector ",m," = ",trim(fldList)," taken from streams ",nu,nv
         write(dlogunit,F00) "ERROR: (u:v) streams do not have the same domains wrt x/y coords"
         call shr_sys_abort(subName//": invalid vector domain coords")
      else if (.not. dshr_domain_compare(domain1,domain2,dshr_domain_compareMaskZeros)) then
         write(dlogunit,F02) "ERROR: vector ",m," = ",trim(fldList)," taken from streams ",nu,nv
         write(dlogunit,F00) "ERROR: (u:v) streams do not have compatible masks"
         call shr_sys_abort(subName//"invalid vector domain masks")
      else 
         if (dloglevel>0) write(dlogunit,F02) "vector ",m," = ",trim(fldList),", verified streams ",nu,nv," have the same domain"
      end if

      !--- create the special u:v bundles ---
      fldList = datm_data_dshrNml%vectors(m)
      write(bunNameLB,'(a,i2.2)')           "rawLBuv",m
      write(bunNameUB,'(a,i2.2)')           "rawUBuv",m
      call dshr_bundle_create(datm_data_bunRawLBuv (m),domain1         ,trim(bunNameLB),fldList)
      call dshr_bundle_create(datm_data_bunRawUBuv (m),domain1         ,trim(bunNameUB),fldList)
      write(bunNameLB,'(a,i2.2)')           "LBuv"   ,m
      write(bunNameUB,'(a,i2.2)')           "UBuv"   ,m
      call dshr_bundle_create(datm_data_bunLBuv    (m),datm_data_domain,trim(bunNameLB),fldList)
      call dshr_bundle_create(datm_data_bunUBuv    (m),datm_data_domain,trim(bunNameUB),fldList)
   end do

   !----------------------------------------------------------------------------
   if (dloglevel>0) write(dlogunit,F10) "allocate data bundles used by end users"
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   !--- s2m field list is union of all stream lists - no duplicate fields ---
   datm_data_fieldsBunS2M = ""
   bunLB => datm_data_bunRawLB(1)
   call dshr_bundle_getFieldList(bunLB,fldList)
   datm_data_fieldsBunS2M = trim(fldList)
   do n=2,nStreams
      bunLB => datm_data_bunRawLB(n)
      call dshr_bundle_getFieldList(bunLB,fldList)
      call shr_string_listUnion(datm_data_fieldsBunS2M,fldList,tmpList)
      datm_data_fieldsBunS2M = tmpList
   end do

   call dshr_bundle_create(datm_data_bunS2M,datm_data_domain,"s2m",datm_data_fieldsBunS2M)
   call dshr_bundle_create(datm_data_bunC2M,datm_data_domain,"c2m",datm_data_fieldsBunC2M)
   call dshr_bundle_create(datm_data_bunM2C,datm_data_domain,"m2c",datm_data_fieldsBunM2C)

   if ( trim(bundleFn) == "null" ) then
      !--- if a specific dataMode/physics module needs restart data   ---
      !--- the associated phys module must create datm_data_bunM2M    ---
      !--- this must be done only once at the start of an initial run ---
      if (dloglevel>0) write(dlogunit,F00) "Note: the m2m bundle will be created by a physics module if it is needed"
   else 
      !--- on restart, datm_data_bunM2M is created as specified by a restart file ---
      write(dlogunit,F00) "reading bundle restart file: ",trim(bundleFn)
      call dshr_rest_readBundleFldList(bundleFn,"datm7",fldList)
      if ( fldList(1:5) == "null ") then
         if (dloglevel>0) write(dlogunit,F00) "restart data indicates no m2m bundle is needed"
         datm_data_fieldsBunM2M = "   "
      else if (.not. shr_string_listIsValid(fldList)) then
         if (dloglevel>0) write(dlogunit,F00) "ERROR: invalid restart field list = ",trim(fldList)
         call shr_sys_abort(subName//" ERROR: invalid restart m2m field list")
      else 
         if (dloglevel>0) &
              write(dlogunit,F00) "restart data indicates an m2m bundle is needed, field list = ",trim(fldList)
         datm_data_fieldsBunM2M = fldList
         if (PID==0) then
            call dshr_bundle_create(datm_data_bunM2MG,domainG,"m2m",datm_data_fieldsBunM2M)
            call dshr_rest_readBundle(bundleFn,datm_data_bunM2MG,rCode)
         end if
         call dshr_bundle_create (datm_data_bunM2M ,domainL,"m2m",datm_data_fieldsBunM2M)
         call dshr_bundle_scatter(datm_data_bunM2MG,datm_data_bunM2M,comm,subName,rCode)
      end if
   end if

   !----------------------------------------------------------------------------
   if (dloglevel>0) write(dlogunit,F10) "finished with initialization"
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

end subroutine datm_init_initialize

!===============================================================================
end module datm_init

