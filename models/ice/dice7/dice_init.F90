!===============================================================================
! SVN: $Id: dice_init.F90 11582 2008-09-08 03:15:47Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_init.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_init -- contains driver for initialization phase
!
! !DESCRIPTION:
!    This module contains the driver for initialization phase of model execution
!    o read input parameter namelist file
!    o read coordinate grids and domain mask
!    o initialize bundles
!
! !REVISION HISTORY:
!    2007-Apr-20 - B. Kauffman, mod for parallel version migrated from docn7
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_init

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

   use dice_nml       ! dice namelist type and methods
   use dice_data      ! holds global/public data
   use dice_phys      ! model physics
   use dice_control   ! control flags
   use dice_data, only : dloglevel => dice_data_logLevel
   use dice_data, only : dlogunit  => dice_data_logUnit
 
   implicit none

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: dice_init_initialize  ! initialization phase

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
! !IROUTINE: dice_init_initialize -- driver for the initialization phase
!
! !DESCRIPTION:
!    Driver for the initialization phase of model execution
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------    

subroutine dice_init_initialize(caseName, caseDesc, restType)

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
   character(CS)      :: bunName     ! bundle name
   character(CL)      :: nmlDomainFn ! domain file name from dshr namelist

   character(CS)      :: timeName    ! domain file: time variable name
   character(CS)      ::  lonName    ! domain file: lon  variable name
   character(CS)      ::  latName    ! domain file: lat  variable name
   character(CS)      :: maskName    ! domain file: mask variable name
   character(CS)      :: areaName    ! domain file: area variable name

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

   !----- formats -----
   character(*),parameter :: subName = "(dice_init_initialize) "
   character(*),parameter :: F00   = "('(dice_init_initialize) ',8a)"
   character(*),parameter :: F01   = "('(dice_init_initialize) ',a,i3,2a)"
   character(*),parameter :: F91   = "('(dice_init_initialize) ',a,10i6)"
   character(*),parameter :: F02   = "('(dice_init_initialize) ',a,i3,3a,2i3,2a)"
   character(*),parameter :: F10   = "('(dice_init_initialize) ',60('-')/, &
                             &         '(dice_init_initialize) ',a,     /, &
                             &         '(dice_init_initialize) ',60('-'))"

!-------------------------------------------------------------------------------
! Notes:
! - all processors read the namelist files, but all other input is read by
!   master proc only (pid=0) and the broadcast to all procs, if necessary.
!-------------------------------------------------------------------------------

   !--- handy values & pointers ---
   comm    =  dice_data_comm
   PID     =  dice_data_commPID
   domainG => dice_data_domainG ! undecomposed/global model domain
   domainL => dice_data_domain  ! local model domain (a tile/subset of global domain)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel>0) &
      write(dlogunit,F00) "read shared and model-specific namelist"
   !----------------------------------------------------------------------------

   filename = "dice_dshr_in"
   call dshr_nml_readNml(dice_data_dshrNml,fileName)

   fileName = "dice_in"
   call dice_nml_readNml(dice_data_diceNml,fileName,luni=dlogunit,llev=dloglevel)

   ! Overwrite input namelist with arguments, if they are present

   if (present(caseName)) dice_data_dshrNml%caseName = trim(caseName)
   if (present(caseDesc)) dice_data_dshrNml%caseDesc = trim(caseDesc)
   if (present(restType)) dice_data_dshrNml%restType = trim(restType)

   !----------------------------------------------------------------------------
   ! set initial date values, restart file names
   !----------------------------------------------------------------------------
   dice_data_date = shr_date_initCDate(19411207,24) ! drv will provide value later
   call dice_control_flagUpdate()                   ! update wrt nml input

   if ( trim(dice_control_restType) == "initial" ) then
      if (dloglevel > 0) &
         write(dlogunit,F00) "initial run => no restart files"
      streamFn = "null"
      bundleFn = "null"
   else if ( trim(dice_control_restType) == "continue" ) then
      if (dloglevel > 0) &
         write(dlogunit,F00) "continue run => restart files specified in rpointer file"
      call dshr_rest_readPointer(dice_control_restPFile,bundleFn,streamFn)
   else if ( trim(dice_control_restType) == "branch" ) then
      if (dloglevel > 0) &
         write(dlogunit,F00) "branch run => restart files specified in dshr namelist"
      bundleFn = dice_data_dshrNml%restBFile
      streamFn = dice_data_dshrNml%restSFile
   else 
      if (dloglevel > 0) &
         write(dlogunit,F00) "ERROR: unrecognized run type: ", trim(dice_control_restType)
      call shr_sys_abort(subName//" unrecognized run type")
   end if
   if (dloglevel > 0) then
      write(dlogunit,F00) "o bundle restart file name: ",trim(bundleFn)
      write(dlogunit,F00) "o stream restart file name: ",trim(streamFn)
   end if

   !----------------------------------------------------------------------------
   write(dlogunit,F10) "initialize streams"
   !----------------------------------------------------------------------------

 if (dice_data_commPID == 0) then !~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

   if ( trim(streamFn) == "null" ) then

      if (dloglevel > 0) &
         write(dlogunit,F00) "parsing and initializing list of streams in dshr namelist"

      !--- determine how many streams there are ---
      nStreams=0
      do n=1,dshr_nml_nStreamsMax
         str = dice_data_dshrNml%streams(n)
         if (trim(str) == "null") exit
         nStreams=n
         if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "stream ",n," ",trim(str)
      end do
      if (nStreams > 0) then
         if (dloglevel > 0) write(dlogunit,F01) "there are ",nStreams," input streams"
      else
         write(dlogunit,F00) "ERROR: there are no input streams"
         call shr_sys_abort(subName//": namelist read error")
      end if

      !--- allocate vectors of stream data ---
      allocate(dice_data_stream(nStreams)) ! stream file names, looping interval

      !--- initialize each stream ---
      do n=1,nStreams
         if (debug>1 .and. dloglevel>0) write(dlogunit,F01) "initializing stream ",n," ------------------"
         stream => dice_data_stream(n) 
         str    =  dice_data_dshrNml%streams(n) ! fileName,yearAlign,yearFirst,yearLast
         call shr_stream_parseInput(str,fileName,yearAlign,yearFirst,yearLast)
         call shr_stream_init(stream,fileName,yearFirst,yearLast,yearAlign)
         if (debug>1) call shr_stream_dataDump(stream)
      end do

   else 

      !--- input the restart data (bundle and stream data) ---
      if (dloglevel > 0) write(dlogunit,F00) "stream restart file = ",trim(streamFn)
      call dshr_rest_readStream(streamFn,dice_data_stream,rCode)

      !--- determine how many streams there are ---
      nStreams = size(dice_data_stream)
      if (nStreams > 0) then
         if (dloglevel > 0) write(dlogunit,F01) "there are ",nStreams," input streams"
      else
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: there are no input streams"
         call shr_sys_abort(subName//": namelist read error")
      end if

   end if

   !--- document contents of streams ---
   if (debug>1) then
      do n=1,nStreams
         call shr_stream_dataDump(dice_data_stream(n))
      end do
   end if

 end if !~~~~ end if (PID == 0)    ~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
   
   call shr_mpi_bcast(nStreams,comm,subName)

   !----------------------------------------------------------------------------
   if (dloglevel > 0) write(dlogunit,F10) "initialize global model domain"  
   !----------------------------------------------------------------------------

   if (debug>0) call dshr_domain_setDebug(debug)

   nmlDomainFn = dice_data_dshrNml%domainFile

   !--- allocate & fill (read data from file) global model domain on master PID ---
   if (dice_data_commPID == 0) then
      domName = "domainGlobal"
      if (trim(nmlDomainFn) /= 'null') then
         !--- use model domain file specified by namelist vars ---
         fileName = nmlDomainFn
         if (dloglevel > 0) write(dlogunit,F00) "NOTE: domain file specified in dshr namelist: ",trim(fileName)
         call dshr_domain_readData(dice_data_domainG,domName,trim(fileName),readfrac=.true.)
      else
         !--- use domain file from first stream file ---
         stream => dice_data_stream(1)
         domain => dice_data_domainG
         call shr_stream_getDomainInfo(stream,filePath,fileName,timeName,lonName,latName,maskName,areaName)
         if (dloglevel > 0) write(dlogunit,F00) "NOTE: domain file not specified in dshr namelist", &
         &            " => use domain from 1st stream: ",trim(fileName)
         call shr_stream_getfile(filePath,fileName)
         call dshr_domain_readData(domain,domName,fileName ,lonName,latName,maskName,areaName,readfrac=.true.)
      end if
   end if

   !--- allocate & fill (bcast) global model domain on all PID's ---
   call               dshr_domain_bcastInfo(domainG,domName,ngi,ngj,comm,subName) ! info needed to create
   if (PID /= 0) call dshr_domain_create   (domainG,domName,ngi,ngj)              ! create (allocate)
   call               dshr_domain_bcastData(domainG,comm,subName)                 ! fill

   !----------------------------------------------------------------------------
   if (dloglevel > 0) write(dlogunit,F10) "initialize local model domain and decomposition"  
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   domName = "domainLocal"
   call dshr_domain_getDims      (domainG,ngi,ngj,rCode)               ! get global dims
   call dshr_domain_decomp2d(comm,PID, ngi,ngj, ndi,ndj, i0,j0, ni,nj) ! compute 2d decomp
   call dshr_domain_create       (domainL,domName,ni,nj,rCode)         ! create/alloc local domain
   call dshr_domain_putDecompInfo(domainL,i0,j0,ngi,ngj,ndi,ndj,rCode) ! put decomp info into domain
   call dshr_domain_extractLocal (domainG,domainL,rCode)               ! fill local domain with data
   call dshr_domain_print        (domainL,rCode)                       ! document resulting local domain
 
   !----------------------------------------------------------------------------
   if (dloglevel > 0) write(dlogunit,F10) "init bounding data and raw-stream domains, bundles, maps "
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   !--- allocate vectors of raw data bundles and domains and maps---
   allocate(dice_data_domRaw   (nStreams)) ! raw data domain
   allocate(dice_data_bunRawLB (nStreams)) ! LB bundles on raw data domain
   allocate(dice_data_bunRawUB (nStreams)) ! UB bundles on raw data domain
   allocate(dice_data_bunLB    (nStreams)) ! LB bundles on raw model domain
   allocate(dice_data_bunUB    (nStreams)) ! UB bundles on raw model domain
   allocate(dice_data_mapfill  (nStreams)) ! fill map on raw data
   allocate(dice_data_mapscalar(nStreams)) ! scalar map on raw data
   allocate(dice_data_mapvector(nStreams)) ! vector map on raw data
   allocate(dice_data_doFill   (nStreams)) ! flags a map-fill
   allocate(dice_data_doMap    (nStreams)) ! flags a map-regrid

   !--- initialize each bounding-data streams (read in the stream data files) ---
   do n=1,nStreams
      if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "working on stream ",n
      call shr_sys_flush(dlogunit)

      !--- init LB/UB data bundles on input stream domain (raw data) -----------

      !--- assign pointers ---
      if (PID == 0) stream => dice_data_stream(n) ! only root has array of stream data
      bunLB  => dice_data_bunRawLB(n)
      bunUB  => dice_data_bunRawUB(n)
      domain => dice_data_domRaw  (n)

      !--- init (alloc) & fill raw domain for this stream ---
      write(domName,'(a,i2.2)') "domainStream",n
      if (PID == 0) call shr_stream_getDomainInfo(stream,filePath,fileName,timeName,lonName,latName,maskName,areaName)
      if (PID == 0) call shr_stream_getfile(filePath,fileName)
      if (PID == 0) call dshr_domain_readData (domain,domName,fileName    ,lonName,latName,maskName,areaName)
      call               dshr_domain_bcastInfo(domain,domName,ni,nj,comm,subName) ! info needed to create
      if (PID /= 0) call dshr_domain_create   (domain,domName,ni,nj)              ! create (allocate)
      call               dshr_domain_bcastData(domain,comm,subName)               ! fill

      !--- init (but don't fill) raw bundle for this stream ---
      if (PID==0) call shr_stream_getModelFieldList(stream,fldList)
      call shr_mpi_bcast(fldList,comm,subName)

      write(bunName,'(a,i2.2)') "bunRawLB",n
      call dshr_bundle_create(bunLB,domain,bunName,fldList)
      write(bunName,'(a,i2.2)') "bunRawUB",n
      call dshr_bundle_create(bunUB,domain,bunName,fldList)

      !--- init LB/UB data bundles on model domain (mapped data) ---------------

      !--- re-assign pointers wrt mapped data ---
      bunLB  => dice_data_bunLB(n)
      bunUB  => dice_data_bunUB(n)
      domain => dice_data_domain

      write(bunName,'(a,i2.2)') "bunLB",n
      call dshr_bundle_create(bunLB,domain,bunName,fldList)
      write(bunName,'(a,i2.2)') "bunUB",n
      call dshr_bundle_create(bunUB,domain,bunName,fldList)

      !--- init/generate the maps (if necessary) -------------------------------

      !--- assign pointers ---
      mapFill   => dice_data_mapFill  (n)  ! fill map
      mapScalar => dice_data_mapScalar(n)  ! scalar map
      mapVector => dice_data_mapVector(n)  ! vector map
      bunSrc    => dice_data_bunRawLB (n)  ! contains source domain
      bunDst    => dice_data_bunLB    (n)  ! contains dest   domain
      domSrc    => dice_data_domRaw   (n)  ! source domain (global)
      domDst    => dice_data_domainG       ! dest   domain (global)

      if  ( dshr_domain_compare(domDst,domSrc,dshr_domain_compareXYabs,0.01_R8)  &
      .and. dshr_domain_compare(domDst,domSrc,dshr_domain_compareMaskSubset)) then
         !--- don't need to map or fill -------
         dice_data_doMap (n) = .false.
         dice_data_doFill(n) = .false.
      else 
         !--- need to map? --------------------
         if ( dshr_domain_compare(domDst,domSrc,dshr_domain_compareXYabs,0.01_R8)) then
            dice_data_doMap (n) = .false.
         else
            dice_data_doMap (n) = .true.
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
            dice_data_doFill(n) = .false. 
         else
            if (.not.dshr_map_checkFilled(mapFill)) then
               if (debug>0 .and. dloglevel>0) write(dlogunit,F01) "* map set: mapFill"
               call dshr_map_mapSet(mapFill,bunSrc,name='mapFill',type='fill',algo='nn',mask='nomask')
               if (debug>1) call dshr_map_print(mapFill)
               call shr_sys_flush(dlogunit)
            endif
            call dshr_map_get(mapFill,shr_map_fs_nwts,nwts)
            if (nwts  > 0) dice_data_doFill(n) = .true.
            if (nwts == 0) dice_data_doFill(n) = .false.
         end if
      end if
      !--- document map & fill flags --------
      if (dloglevel > 0) then
         if (      dice_data_doMap (n)) write(dlogunit,F01) "stream number ",n," map : yes"
         if (.not. dice_data_doMap (n)) write(dlogunit,F01) "stream number ",n," map : no "
         if (      dice_data_doFill(n)) write(dlogunit,F01) "stream number ",n," fill: yes"
         if (.not. dice_data_doFill(n)) write(dlogunit,F01) "stream number ",n," fill: no"
      end if

      !--- if no model domain is specified, confirm all domains are the same ---
      if (trim(nmlDomainFn) == 'null') then
         if ( dice_data_doMap(n) .or. dice_data_doFill(n) ) then
            str = "ERROR: no nml domain specified => no mapping, all domains must be the same"
            if (dloglevel > 0) write(dlogunit,F00) str
            if (dloglevel > 0) write(dlogunit,F01) "ERROR: stream number ",n," needs mapping or filling" 
            call shr_sys_abort(subName//trim(str))
         end if
      end if

   end do

   !----------------------------------------------------------------------------
   if (dloglevel > 0) write(dlogunit,F10) "initialize vector mapping data"
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   !--- count how many vectors were specified, check syntax ---
   mVectors=0
   do m=1,dshr_nml_nVectorsMax
      fldList = dice_data_dshrNml%vectors(m)
      if (trim(fldList) == "null") exit           ! end of list of vectors?
      if ( shr_string_listIsValid(fldList) ) then ! verify valid list format
         if (dloglevel > 0) write(dlogunit,F01) "vector ",m,": ",trim(fldList)
      else
         if (dloglevel > 0) write(dlogunit,F01) "ERROR: vector ",m,"  is invalid: ",trim(fldList)
         call shr_sys_abort(subName//": invalid namelist vector")
      end if
      k = shr_string_listGetNum(fldList) ! verify list has exactly 2 components
      if (k /= 2) then
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: vector ",trim(fldList)," does not define a 2D vector"
         call shr_sys_abort(subName//": invalid vector, not 2D ")
      end if
      mVectors=m
   end do
   if (dloglevel > 0) then
      if (mVectors  < 1) write(dlogunit,F00) "there are no vectors defined, nothing will be vector mapped"
      if (mVectors == 1) write(dlogunit,F00) "there is only 1 vector defined"
      if (mVectors  > 1) write(dlogunit,F01) "there are",mVectors," vectors defined"
   end if

   !--- allocate arrays that are mVectors long ---
   allocate(dice_data_nuStream  (mVectors)) ! stream that u-component is in
   allocate(dice_data_nvStream  (mVectors)) ! stream that v-component is in
   allocate(dice_data_bunRawLBuv(mVectors)) ! bundle to hold raw LB (u,v) data
   allocate(dice_data_bunRawUBuv(mVectors)) ! bundle to hold raw UB (u,v) data
   allocate(dice_data_bunLBuv   (mVectors)) ! bundle to hold     LB (u,v) data
   allocate(dice_data_bunUBuv   (mVectors)) ! bundle to hold     UB (u,v) data

   !--- locate the streams that contain the vector components ---
   do m=1,mVectors
      !--- get component names ---
      fldList = dice_data_dshrNml%vectors(m)
      call shr_string_listGetName(fldList,1,uName)
      call shr_string_listGetName(fldList,2,vName)
      !--- search for streams that have these components ---
      !--- note: last occurance is the one that is used  ---
      nu = 0
      nv = 0
      do n=1,nStreams
         bunLB => dice_data_bunRawLB(n)
         call dshr_bundle_getFieldIndex(bunLB,uName,k)
         if (k>0) nu = n
         call dshr_bundle_getFieldIndex(bunLB,vName,k)
         if (k>0) nv = n
      end do
      if (nu == 0) then
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: vector ",trim(fldList)," -- no stream contains ",trim(uName)
         call shr_sys_abort(subName//": invalid vector uName")
      else if (nv == 0) then
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: vector ",trim(fldList)," -- no stream contains ",trim(vName)
         call shr_sys_abort(subName//": invalid vector vName")
      else
         if (dloglevel > 0) write(dlogunit,F02) "vector ",m," = ",trim(fldList)," components taken from streams ",nu,nv
         dice_data_nuStream(m) = nu
         dice_data_nvStream(m) = nv
      end if
   end do

   !--- create special bundles that contain just the two vector components ---
   do m=1,mVectors
      !--- verify u:v component raw domains are the same ---
      nu = dice_data_nuStream(m)
      nv = dice_data_nvStream(m)
      domain1 => dice_data_domRaw(nu)
      domain2 => dice_data_domRaw(nv)
      if (.not. dshr_domain_compare(domain1,domain2,dshr_domain_compareXYabs,0.01_R8)) then
         if (dloglevel > 0) write(dlogunit,F02) "ERROR: vector ",m," = ",trim(fldList)," taken from streams ",nu,nv
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: (u:v) streams do not have the same domains wrt x/y coords"
         call shr_sys_abort(subName//": invalid vector domain coords")
      else if (.not. dshr_domain_compare(domain1,domain2,dshr_domain_compareMaskZeros)) then
         if (dloglevel > 0) write(dlogunit,F02) "ERROR: vector ",m," = ",trim(fldList)," taken from streams ",nu,nv
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: (u:v) streams do not have compatible masks"
         call shr_sys_abort(subName//"invalid vector domain masks")
      else 
         if (dloglevel > 0) &
            write(dlogunit,F02) "vector ",m," = ",trim(fldList),", verified streams ",nu,nv," have the same domain"
      end if

      !--- create the special u:v bundles ---
      fldList = dice_data_dshrNml%vectors(m)
      write(bunName,'(a,i2.2)')           "rawLBuv",m
      call dshr_bundle_create(dice_data_bunRawLBuv (m),domain1         ,trim(bunName),fldList)
      write(bunName,'(a,i2.2)')           "rawUBuv",m
      call dshr_bundle_create(dice_data_bunRawUBuv (m),domain1         ,trim(bunName),fldList)
      write(bunName,'(a,i2.2)')           "LBuv"   ,m
      call dshr_bundle_create(dice_data_bunLBuv    (m),dice_data_domain,trim(bunName),fldList)
      write(bunName,'(a,i2.2)')           "UBuv"   ,m
      call dshr_bundle_create(dice_data_bunUBuv    (m),dice_data_domain,trim(bunName),fldList)
   end do

   !----------------------------------------------------------------------------
   if (dloglevel > 0) write(dlogunit,F10) "allocate data bundles used by end users"
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

   !--- s2m field list is union of all stream lists - no duplicate fields ---
   dice_data_fieldsBunS2M = ""
   bunLB => dice_data_bunRawLB(1)
   call dshr_bundle_getFieldList(bunLB,fldList)
   dice_data_fieldsBunS2M = trim(fldList)
   do n=2,nStreams
      bunLB => dice_data_bunRawLB(n)
      call dshr_bundle_getFieldList(bunLB,fldList)
      call shr_string_listUnion(dice_data_fieldsBunS2M,fldList,tmpList)
      dice_data_fieldsBunS2M = tmpList
   end do

   call dshr_bundle_create(dice_data_bunS2M,dice_data_domain,"s2m",dice_data_fieldsBunS2M)
   call dshr_bundle_create(dice_data_bunC2M,dice_data_domain,"c2m",dice_data_fieldsBunC2M)
   call dshr_bundle_create(dice_data_bunM2C,dice_data_domain,"m2c",dice_data_fieldsBunM2C)

   if ( trim(bundleFn) == "null" ) then
      !--- if a specific dataMode/physics module needs restart data   ---
      !--- the associated phys module must create dice_data_bunM2M    ---
      !--- this must be done only once at the start of an initial run ---
      if (dloglevel > 0) write(dlogunit,F00) "Note: the m2m bundle will be created by a physics module if it is needed"
   else 
      !--- on restart, dice_data_bunM2M is created as specified by a restart file ---
      if (dloglevel > 0) write(dlogunit,F00) "reading bundle restart file: ",trim(bundleFn)
      call dshr_rest_readBundleFldList(bundleFn,"dice7",fldList)
      if ( fldList(1:5) == "null ") then
         if (dloglevel > 0) write(dlogunit,F00) "restart data indicates no m2m bundle is needed"
         dice_data_fieldsBunM2M = "   "
      else if (.not. shr_string_listIsValid(fldList)) then
         if (dloglevel > 0) write(dlogunit,F00) "ERROR: invalid restart field list = ",trim(fldList)
         call shr_sys_abort(subName//" ERROR: invalid restart m2m field list")
      else 
         if (dloglevel > 0) write(dlogunit,F00) "restart data indicates an m2m bundle is needed, field list = ",trim(fldList)
         dice_data_fieldsBunM2M = fldList
         if (PID==0) then
            call dshr_bundle_create(dice_data_bunM2MG,domainG,"m2m",dice_data_fieldsBunM2M)
            call dshr_rest_readBundle(bundleFn,dice_data_bunM2MG,rCode)
         end if
         call dshr_bundle_create (dice_data_bunM2M ,domainL,"m2m",dice_data_fieldsBunM2M)
         call dshr_bundle_scatter(dice_data_bunM2MG,dice_data_bunM2M,comm,subName,rCode)
      end if
   end if

   !----------------------------------------------------------------------------
   if (dloglevel > 0) write(dlogunit,F10) "finished with initialization"
   call shr_sys_flush(dlogunit)
   !----------------------------------------------------------------------------

end subroutine dice_init_initialize

!===============================================================================
end module dice_init

