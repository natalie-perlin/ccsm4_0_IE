!===============================================================================
! SVN $Id: datm_phys.F90 16943 2009-07-08 03:48:37Z erik $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_phys.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_phys - do physics necessary to advance the model state
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  This includes reading in 
!    all data stream data, mapping, filling, and time-interpolation
!
! !REVISION HISTORY:
!     2008-Oct-02 - E. Kluzek   - add ability to set time-interpolation alogrithm
!     2007-Feb-01 - B. Kauffman - supports 2 run phases (data-stream-input & physics)
!     2005-Nov-14 - B. Kauffman - supports vector mapping with u & v in two streams
!     2005-Nov-11 - B. Kauffman - split out TN460 & CAM history mods
!     2005-Jul-15 - B. Kauffman - functional TN460 mode
!     2005-Jun-07 - B. Kauffman - functional CAM history mode
!     2005-May-06 - B. Kauffman, T. Craig - first (somewhat) functional version
!     2004-Dec-15 - B. Kauffman - initial place holder
!
! !INTERFACE: ------------------------------------------------------------------

module datm_phys

! !USES:

   use shr_sys_mod      ! shared system calls
   use shr_mpi_mod      ! mpi wrappers
   use shr_date_mod     ! date data type and methods
   use shr_stream_mod   ! stream data type and methods
   use shr_timer_mod    ! timers

   use dshr_kind        ! kinds for strong typing
   use dshr_const       ! constants
   use dshr_domain      ! domain data type and methods
   use dshr_bundle      ! bundle data type and methods
   use dshr_map         ! map data type and methods
   use dshr_tInterp     ! time interpolation
   use dshr_dataIn      ! data input  

   use datm_data        ! holds global/public data
   use datm_control     ! control flags/logic
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   use datm_physCPLHIST ! physics: assume input is cpl7 history data
   use datm_physTN460   ! physics: assume input is tn460 data
   use datm_physCORE2   ! physics: assume input is CORE2 data
   use datm_physCLMNCEP ! physics: assume input is CLM/NCEP data
   use datm_physTEST    ! physics: bogus physics for code testing
   use datm_physUSER    ! physics: user's non-standard calculations

   implicit none

   private

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_phys_dataIn   ! read, map, t-interp stream input data
   public :: datm_phys_advance  ! advance the model state
   public :: datm_phys_setDebug ! set internal debug level
   public :: datm_phys_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN) :: debug = 0  ! internal debug level

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_phys_dataIn(date) - read, map, t-interp stream bundle for date
!
! !DESCRIPTION:
!    Read, map, t-interp stream data bundle for the given model date
!
! !REVISION HISTORY:
!     2008-Oct-03 - E. Kluzek   - add ability to calculate normalization for cosz scaling
!     2007-Apr-16 - B. Kauffman - split phys_advance into two: read & advance
!     2005-Nov-14 - B. Kauffman - supports vector mapping with u & v in two streams
!     2005-May-06 - B. Kauffman, T. Craig - first functional version
!     2004-Dec-15 - B. Kauffman - initial place holder
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_phys_dataIn(date)

  implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(shr_date) :: date  ! prepare stream data that bounds this model date

!EOP

   !----- model date and LB/UB dates ------
   integer(IN) :: mDate  ,mSec   ! model    date
   integer(IN) :: sDate  ,sSec   ! bunS2M   date
   integer(IN) :: mDateLB,mSecLB ! LB model date
   integer(IN) :: mDateUB,mSecUB ! UB model date
   type(shr_date) :: sdateUB     ! UB model date      (share_date form)

   !----- pointers to user bundles ------
   type(dshr_bundle_bundleType),pointer :: bunS2M     ! ptr to s->m bundle

   !----- pointers to data arrays in user bundles ------
   real(R8),pointer                    :: data2d(:,:) ! 2d field in a bundle

   !----- pointers to input stream data vectors ------
   type(shr_stream_streamType) ,pointer :: stream     ! ptr to a stream
   type(dshr_bundle_bundleType),pointer :: bunRawLB   ! ptr to LB bundle, raw domain
   type(dshr_bundle_bundleType),pointer :: bunRawUB   ! ptr to UB bundle, raw domain
   type(dshr_bundle_bundleType),pointer :: bunLB      ! ptr to LB bundle, model domain
   type(dshr_bundle_bundleType),pointer :: bunUB      ! ptr to UB bundle, model domain
   type(dshr_map_mapType)      ,pointer :: mapFill    ! ptr to fill map for stream
   type(dshr_map_mapType)      ,pointer :: mapScalar  ! ptr to scalar map for stream
   type(dshr_map_mapType)      ,pointer :: mapVector  ! ptr to vector map for stream
   logical                     ,pointer :: doMap      ! ptr to do-map  flag
   logical                     ,pointer :: doFill     ! ptr to do-fill flag

   !----- data for use in vector mapping -----
   type(dshr_bundle_bundleType),pointer :: bunRawLBu  ! src of LB u field, unmapped
   type(dshr_bundle_bundleType),pointer :: bunRawLBv  ! src of LB v field, unmapped
   type(dshr_bundle_bundleType),pointer :: bunRawUBu  ! src of UB u field, unmapped
   type(dshr_bundle_bundleType),pointer :: bunRawUBv  ! src of UB v field, unmapped

   type(dshr_bundle_bundleType),pointer :: bunRawLBuv ! bun with LB u & v, unmapped
   type(dshr_bundle_bundleType),pointer :: bunRawUBuv ! bun with UB u & v, unmapped
   type(dshr_bundle_bundleType),pointer :: bunLBuv    ! bun with LB u & v, mapped
   type(dshr_bundle_bundleType),pointer :: bunUBuv    ! bun with UB u & v, mapped

   type(dshr_bundle_bundleType),pointer :: bunLBu     ! dest of mapped LB u field
   type(dshr_bundle_bundleType),pointer :: bunLBv     ! dest of mapped LB v field
   type(dshr_bundle_bundleType),pointer :: bunUBu     ! dest of mapped UB u field
   type(dshr_bundle_bundleType),pointer :: bunUBv     ! dest of mapped UB v field

   integer(IN)               :: nu,nv          ! index to streams with u and v components
   character(CL)             :: fldList        ! field list for vector bundle
   character(CS)             :: uName,vName    ! names for (u,v) fields in vector bundle field list
   integer(IN)               :: uDate,uSec     ! date & sec for u field
   integer(IN)               :: vDate,vSec     ! date & sec for v field

   logical,allocatable,save  :: newData(:)     ! for each stream: T <=> new raw data just read in
   logical                   :: newData2       ! for newData sanity check on PE 0
   integer(IN)               :: rc             ! return code

   !----- indicies for streams, vectors, & fields ------
   integer(IN)               :: n,nStreams=-1  ! stream loop index, number of streams
   integer(IN)               :: m,mVectors     ! vector pair loop index, number of vector pairs
   integer(IN)               :: k,kFlds        ! field loop index, number of fields
   character(CL)             :: fldName        ! name of a field in a bundle

   !----- timers -----
   integer(IN),save           :: t00=0                        ! timers
   integer(IN),save           :: t01,t01a,t01b,t01c,t01d,t01e ! timers
   integer(IN),save           :: t02,t02a,t03 ,t03a           ! timers

   !----- formats -----
   character(*),parameter :: subName =  "(datm_phys_dataIn) "
   character(*),parameter :: F00    = "('(datm_phys_dataIn) ',8a)"
   character(*),parameter :: F01    = "('(datm_phys_dataIn) ',a,i3,a)"
   character(*),parameter :: F02    = "('(datm_phys_dataIn) ',a,3(i8.8,1x,i5.5,'s  '))"
   character(*),parameter :: F10    = "('(datm_phys_dataIn) ',60('-')/, &
                             &          '(datm_phys_dataIn) ',a,     /, &
                             &          '(datm_phys_dataIn) ',60('-'))"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! initialize
   !----------------------------------------------------------------------------

   !--- initialize timers ---
   if (t00<1) then 
      call shr_timer_get(t00 ,subName//'everything')
      call shr_timer_get(t01 ,subName//'1 : read data & map scalar')
      call shr_timer_get(t01a,subName//'1a:   read  data')
      call shr_timer_get(t01b,subName//'1b:   bcast data')
      call shr_timer_get(t01c,subName//'1c:   map fill  ')
      call shr_timer_get(t01d,subName//'1d:   map scalar')
      call shr_timer_get(t01e,subName//'1e:   extract local')
      call shr_timer_get(t02 ,subName//'2 : map vector (all streams)')
      call shr_timer_get(t02a,subName//'2a:   map vector')
      call shr_timer_get(t03 ,subName//'3 : t-interp (all streams)')
      call shr_timer_get(t03a,subName//'3a:   t-interp')
   end if

   !--- determine nStreams, alloc newData(nStreams) ---
   if (nStreams == -1) then ! initialize
      if (datm_data_commPID == 0 ) nStreams = size(datm_data_stream)
      call shr_mpi_bcast(nStreams,datm_data_comm,subName)
      allocate(newData(nStreams)) ! assumes F95
   end if

   call shr_timer_start(t00)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel > 0) write(dlogunit,F10) 'determine if stream update is necessary'
   !----------------------------------------------------------------------------

   bunS2M => datm_data_bunS2M

   !--- get input date and bunS2M date ---
   sDate = -1
   sSec  = -1
   if (dshr_bundle_checkDate(bunS2M)) call dshr_bundle_getDate(bunS2M,sDate,sSec)
   call shr_date_getCDate(date,mDate,mSec)

   !--- (input arg date == bunS2M date) => there's nothing to do ---
   if (mDate == sDate  .and.  mSec == sSec) then
      if (debug>0 .and. dloglevel>0) &
           write(dlogunit,F02) "already have stream data for model date = ",mDate,mSec
      call shr_timer_stop(t00)
      return
   end if

   if (debug>0 .and. dloglevel>0) &
        write(dlogunit,F02) "get stream data for model date = ",mDate,mSec
   call dshr_bundle_putDate(bunS2M,mDate,mSec)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel>0) write(dlogunit,F00) "PASS #1: input data, do data fill & scalar map"
   !----------------------------------------------------------------------------
   call shr_timer_start(t01)
   do n=1,nStreams 

      if (debug>1 .and. dloglevel>0) write(dlogunit,F01) "----- working on stream number ",n," -----"

      !--- assign handy pointers ---
   !  stream    => datm_data_stream   (n)   ! n-th input stream, valid on root PE only
      bunRawLB  => datm_data_bunRawLB (n)   ! LB bundle on data file's domain
      bunRawUB  => datm_data_bunRawUB (n)   ! UB bundle on data file's domain
      bunLB     => datm_data_bunLB    (n)   ! LB bundle on model domain
      bunUB     => datm_data_bunUB    (n)   ! UB bundle on model domain
      mapFill   => datm_data_mapFill  (n)   ! fill map
      mapScalar => datm_data_mapScalar(n)   ! scalar map
      doFill    => datm_data_doFill   (n)   ! T => do a data fill
      doMap     => datm_data_doMap    (n)   ! T => do a data regrid

      !--- update LB & UB bundle data, if necessary ------------------------
      mDateUB = -1
      mSecUB  = -1
      if (dshr_bundle_checkDate(bunRawUB)) call dshr_bundle_getDate(bunRawUB,mDateUB,mSecUB)
      newData(n) = ( (mDateUB < mDate) .or. (mDateUB == mDate .and. mSecUB < mSec) )
      if ( newData(n) ) then
         if (datm_data_commPID == 0 ) then
            call shr_timer_start(t01a)
            stream => datm_data_stream(n) ! n-th input stream, valid on root PE only
            call dshr_dataIn_readLBUB(stream,mDate,mSec,bunRawLB,bunRawUB,newData2,datm_control_mssRmLf)
            call shr_timer_stop (t01a)
            if (.not. newData2) then
               write(dlogunit,F01) "ERROR: datm_phys & dshr_dataIn_readLBUB disagree about needing new data"
               call shr_sys_abort(subName//"disagreement about needing new data")
            end if
         end if
         call shr_timer_start(t01b)
         call dshr_bundle_bcastData(bunRawLB,datm_data_comm,subName)
         call dshr_bundle_bcastData(bunRawUB,datm_data_comm,subName)
         call shr_timer_stop (t01b)
      end if

      if (debug>1) then
         if (dloglevel>0) then
            if (      newData(n)) write(dlogunit,F00) "* read in new LB/UB"
            if (.not. newData(n)) write(dlogunit,F00) "* did not read in new LB/UB"
         end if
         call dshr_bundle_getDate(bunRawLB,mDateLB,mSecLB)
         call dshr_bundle_getDate(bunRawUB,mDateUB,mSecUB)
         if (dloglevel>0) &
              write(dlogunit,F02) '* Dates LB,model,UB: ',mDateLB,mSecLB,mDate,mSec,mDateUB,mSecUB
      end if

      !--- if new data was read in, then map & fill data -------------------
      if ( newData(n) ) then

         !--- fill the raw data ---
         if ( doFill ) then
            if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "* do mapping: fill"
            call shr_timer_start(t01c)
            call dshr_map_mapData(bunRawLB,bunRawLB,mapFill)
            call dshr_map_mapData(bunRawUB,bunRawUB,mapFill)
            call shr_timer_stop (t01c)
         end if

         !--- scalar map the data --- 
         if ( doMap ) then
            if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "* do mapping: scalar"
            call shr_timer_start(t01d)
            call dshr_map_mapData(bunRawLB,bunLB,mapScalar)
            call dshr_map_mapData(bunRawUB,bunUB,mapScalar)
            call shr_timer_stop (t01d)
         else
            if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "* do mapping: no scalar map => extract tile"
            call shr_timer_start(t01e)
            call dshr_bundle_extractLocal(bunRawLB,bunLB)
            call dshr_bundle_extractLocal(bunRawUB,bunUB)
            call shr_timer_stop (t01e)
         end if
         !--- if you want to use cosine of solar zenith angle scaling calculate the normal
         if ( trim(datm_data_tInterpAlgo(n)) == "coszen" )then
               call dshr_bundle_getDate(bunUB,mDateUB,mSecUB)
               sdateUB = shr_date_initCDate( cdate=mDateUB,        &
                                             ns=datm_control_nCpl, &
                                             sec=mSecUB )
               call dshr_tInterp_calcCosZenNorm( bunLB, sdateUB,      &
                                                 datm_control_orbEccen,  &
                                                 datm_control_orbMvelpp, &
                                                 datm_control_orbLambm0, &
                                                 datm_control_orbObliqr )
         end if

      end if

   end do
   call shr_timer_stop (t01)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel>0) write(dlogunit,F00) "PASS #2: redo mapping for vector maps"
   !----------------------------------------------------------------------------
   call shr_timer_start(t02)
   mVectors = size(datm_data_bunRawLBuv)
   do m=1,mVectors

      if (debug>1 .and. dloglevel>0) &
           write(dlogunit,F01) "----- working on vector pair number ",m," -----"

      !--- identify associate input streams ---
      nu = datm_data_nuStream(m) ! stream that contains u component
      nv = datm_data_nvStream(m) ! stream that contains v component

      !--- if new data and mapping is required then do vector map ---
      if ( newData(nu) .and. datm_data_doMap(nu) ) then

         !--- assign handy pointers ---
         mapVector => datm_data_mapVector (nu) ! vector map to use

         bunRawLBu => datm_data_bunRawLB  (nu) ! src of unmapped LB u data
         bunRawUBu => datm_data_bunRawUB  (nu) ! src of unmapped LB u data
         bunRawLBv => datm_data_bunRawLB  (nv) ! src of unmapped UB v data
         bunRawUBv => datm_data_bunRawUB  (nv) ! src of unmapped UB v data

         bunRawLBuv => datm_data_bunRawLBuv(m) ! unmapped LB uv data
         bunRawUBuv => datm_data_bunRawUBuv(m) ! unmapped UB uv data
         bunLBuv    => datm_data_bunLBuv   (m) !   mapped LB uv date
         bunUBuv    => datm_data_bunUBuv   (m) !   mapped UB uv date

         bunLBu     => datm_data_bunLB    (nu) ! dest of mapped LB u data
         bunUBu     => datm_data_bunUB    (nu) ! dest of mapped LB u data
         bunLBv     => datm_data_bunLB    (nv) ! dest of mapped UB v data
         bunUBv     => datm_data_bunUB    (nv) ! dest of mapped UB v data

         !--- verify dates from two input streams are identical ---
         call dshr_bundle_getDate(bunRawLBu,uDate,uSec)
         call dshr_bundle_getDate(bunRawLBv,vDate,vSec)
         if (uDate /= vDate .or. uSec /= vSec) then
            write(dlogunit,F01) "LB vector mapping t-coord mis-match"
            call shr_sys_abort(subName//"vector mapping t-coord mis-match")
         else
            if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "verified LB u:v time coords match"
         end if
         call dshr_bundle_getDate(bunRawUBu,uDate,uSec)
         call dshr_bundle_getDate(bunRawUBv,vDate,vSec)
         if (uDate /= vDate .or. uSec /= vSec) then
            write(dlogunit,F01) "UB vector mapping t-coord mis-match"
            call shr_sys_abort(subName//"vector mapping t-coord mis-match")
         else 
            if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "verified UB u:v time coords match"
         end if

         !--- get associated component names from vector field list ---
         call dshr_bundle_getFieldList(bunRawLBuv,fldList,rc) ! field list, eg. "u:v"
         call dshr_bundle_getFieldName(bunRawLBuv,1,uName,rc) ! name of u component
         call dshr_bundle_getFieldName(bunRawLBuv,2,vName,rc) ! name of v component

         !--- gather vector data into one bundle from their input stream bundles ---
         if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "get unmapped vector data"
         call dshr_bundle_assignPtr(bunRawLBu, uName,data2d)
         call dshr_bundle_putField (bunRawLBuv,data2d,uName,rc)
         call dshr_bundle_assignPtr(bunRawLBv, vName,data2d)
         call dshr_bundle_putField (bunRawLBuv,data2d,vName,rc)
         call dshr_bundle_getDate  (bunRawLBu ,uDate,uSec)
         call dshr_bundle_putDate  (bunRawLBuv,uDate,uSec)

         call dshr_bundle_assignPtr(bunRawUBu, uName,data2d)
         call dshr_bundle_putField (bunRawUBuv,data2d,uName,rc)
         call dshr_bundle_assignPtr(bunRawUBv, vName,data2d)
         call dshr_bundle_putField (bunRawUBuv,data2d,vName,rc)
         call dshr_bundle_getDate  (bunRawUBu ,uDate,uSec)
         call dshr_bundle_putDate  (bunRawUBuv,uDate,uSec)

         !--- map the data (the two component fields must be in the same bundle) --- 
         if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "* do mapping: vector"
         call shr_timer_start(t02a)
         call dshr_map_mapData(bunRawLBuv,bunLBuv,mapVector)
         call dshr_map_mapData(bunRawUBuv,bunUBuv,mapVector)
         call shr_timer_stop (t02a)

         !--- distribute vector data back into their stream bundles ---
         if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "put mapped vector data"
         call dshr_bundle_assignPtr(bunLBuv,uName,data2d,rc)
         call dshr_bundle_putField (bunLBu ,data2d,uName,rc)
         call dshr_bundle_assignPtr(bunLBuv,vName,data2d,rc)
         call dshr_bundle_putField (bunLBv ,data2d,vName,rc)

         call dshr_bundle_assignPtr(bunUBuv,uName,data2d,rc)
         call dshr_bundle_putField (bunUBu ,data2d,uName,rc)
         call dshr_bundle_assignPtr(bunUBuv,vName,data2d,rc)
         call dshr_bundle_putField (bunUBv ,data2d,vName,rc)

      end if
   end do
   call shr_timer_stop (t02)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel>0) write(dlogunit,F00) "PASS #3: do time interpolation"
   !----------------------------------------------------------------------------
   call shr_timer_start(t03)
   do n=1,nStreams
      call shr_timer_start(t03a)

      if (debug>1 .and. dloglevel>0) &
           write(dlogunit,F01) "----- working on stream number ",n," -----"

      !--- assign handy pointers ---
      bunLB     => datm_data_bunLB    (n)   ! LB bundle on model domain
      bunUB     => datm_data_bunUB    (n)   ! UB bundle on model domain
      doMap     => datm_data_doMap    (n)   ! T => data was mapped

      !--- time-interpolate UB/LB, collect all fields into bunS2M ----------
      if (debug>1 .and. dloglevel>0) &
           write(dlogunit,F00) "* do time interpolation (of mapped data)"
      call dshr_tInterp_data(bunLB   ,bunUB   ,bunS2M,algo=datm_data_tInterpAlgo(n) )

      call shr_timer_stop (t03a)
   end do
   call shr_timer_stop (t03)

   call shr_sys_flush(dlogunit)
   call shr_timer_stop(t00)

end subroutine datm_phys_dataIn

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_phys_advance - advance the model state to model date
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state to the model date.
!
! !REVISION HISTORY:
!     2005-Nov-14 - B. Kauffman - supports vector mapping with u & v in two streams
!     2005-May-06 - B. Kauffman, T. Craig - first functional version
!     2004-Dec-15 - B. Kauffman - initial place holder
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_phys_advance( )

  implicit none

! !INPUT/OUTPUT PARAMETERS:

!EOP

   !----- local -----
   integer(IN) :: mDate  ,mSec   ! model's date
   integer(IN) :: sDate  ,sSec   ! stream data's date
   
   type(dshr_bundle_bundleType),pointer :: bunS2M    ! ptr to s->m bundle
   type(dshr_bundle_bundleType),pointer :: bunM2C    ! ptr to m->c bundle
   type(dshr_bundle_bundleType),pointer :: bunM2M    ! ptr to m->m bundle
   type(dshr_bundle_bundleType),pointer :: bunC2M    ! ptr to c->m bundle

   real(R8),pointer :: data2d(:,:)    ! one 2d data field  in a bundle
   real(R8),pointer :: data3d(:,:,:)  ! all 2d data fields in a bundle

   character(CL)             :: dataMode       ! use this to select physics option
   integer(IN)               :: rc             ! return code
   integer(IN)               :: k,kFlds        ! field loop index, number of fields
   character(CL)             :: fldName        ! name of a field in a bundle

   !----- domain mask: used to verify all data has been updated ---
   integer(IN)                  ::  i, j       ! generic loop indicies
   integer(IN)                  :: ni,nj       ! model domain dimensions
   real   (R8),allocatable      :: rMask(:,:)  ! model domain mask as a real
   integer(IN),allocatable,save :: iMask(:,:)  ! model domain mask as an integer

   !----- timers -----
   integer(IN),save           :: t00=0         ! timers

   !----- formats -----
   character(*),parameter :: subName =  "(datm_phys_advance) "
   character(*),parameter :: F00    = "('(datm_phys_advance) ',8a)"
   character(*),parameter :: F10    = "('(datm_phys_advance) ',60('-')/, &
                             &          '(datm_phys_advance) ',a,     /, &
                             &          '(datm_phys_advance) ',60('-'))"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (t00<1) call shr_timer_get(t00,subName//'everything') ! initialize timer
   call shr_timer_start(t00)

   !----------------------------------------------------------------------------
   if (debug>0 .and. dloglevel>0) &
        write(dlogunit,F10) 'do calcs necessary to update bunM2'
   !----------------------------------------------------------------------------

   bunS2M => datm_data_bunS2M  ! everything coming in from streams
   bunC2M => datm_data_bunC2M  ! everything coming in from coupler
   bunM2M => datm_data_bunM2M  ! everything saved from previous timestep
   bunM2C => datm_data_bunM2C  ! everything to be sent to coupler

   !--- set bunM2C to spval ---------------------------------------------------
   if (debug>1 .and. dloglevel>0) write(dlogunit,F00) 'init all bunM2C data = special-value'
   call dshr_bundle_assignPtr(bunM2C,data3d)
   data3d = dshr_const_spval

   !--- fill bundle according to dataMode --------------------------------------
   dataMode = datm_control_dataMode
   if (debug>0 .and. dloglevel>0) write(dlogunit,F00) 'fill bunM2C as per dataMode = ',trim(dataMode)

   if      (dataMode(1:7) == "COPYALL" ) then
      !--- copy mode: assumes all bunM2C data is found in bunS2M ---
      call dshr_bundle_copyFields(bunS2M,bunM2C,rc)
   else if (dataMode(1:7) == "CPLHIST" ) then
      !--- cplhist mode: assume input is from a cpl7 history file ---
      call datm_physCPLHIST_adv(bunS2M,bunC2M,bunM2M,bunM2C)
   else if (dataMode(1:5) == "TN460"   ) then
      !--- NCAR Tech Note #460 mode ---
      call datm_physTN460_adv  (bunS2M,bunC2M,bunM2M,bunM2C)
   else if (dataMode(1:5) == "CORE2"   ) then
      !--- Large&Yeager(2008) or CORE2 mode ---
      call datm_physCORE2_adv  (bunS2M,bunC2M,bunM2M,bunM2C)
   else if (dataMode(1:7) == "CLMNCEP" ) then
      !--- CLM NCEP mode ---
      call datm_physCLMNCEP_adv(bunS2M,bunC2M,bunM2M,bunM2C)
   else if (dataMode(1:4) == "TEST"    ) then
      !--- test mode: bogus physics ---
      call datm_physTEST_adv   (bunS2M,bunC2M,bunM2M,bunM2C)
   else
      !--- unrecognized data mode: call end-user's phys routine ---
      call datm_physUSER_adv   (bunS2M,bunC2M,bunM2M,bunM2C)
   end if

   !--- verify all bunM2C fields have been set ---------------------------------
   if (debug>1 .and. dloglevel>0) write(dlogunit,F00) 'verify:    all bunM2C fields have been set'

   !--- allocate & get iMask for repeated usage ---
   if (.not. allocated(iMask))then
      call dshr_domain_getdims(datm_data_domain,ni,nj)
      allocate(iMask(ni,nj))
      allocate(rMask(ni,nj))
      call dshr_domain_getData(datm_data_domain, rMask, "mask")
      iMask = nint(rMask)
      deallocate(rMask)
   end if

   !--- confirm all bunM2C data in un-masked cells has been set ---
   if (dataMode(1:7) /= "CPLHIST") then
      call dshr_domain_getdims(datm_data_domain,ni,nj)
      call dshr_bundle_getNumFields(bunM2C,kFlds)
      do k=1,kFlds
         call dshr_bundle_assignPtr(bunM2C,k,data2d)
         do j=1,nj
         do i=1,ni
            if (iMask(i,j) /= 0 .and. data2d(i,j) == dshr_const_spval ) then
               call dshr_bundle_getFieldName(bunM2C,k,fldName)
               write(dlogunit,F00) "ERROR: bunM2C field not set, field = ",trim(fldName)
               call shr_sys_abort(subName//" bunM2C field not set")
            end if
         end do
         end do
      end do
   end if
   if (debug>1 .and. dloglevel>0) write(dlogunit,F00) "confirmed: all bunM2C fields have been set"

   call shr_timer_stop(t00)
   call shr_sys_flush(dlogunit)

end subroutine datm_phys_advance

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_phys_setDebug -- Set local datm_phys debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call datm\_phys\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_phys_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(datm_phys_setDebug) "
   character(*),parameter :: F01     = "('(datm_phys_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel>0) write(dlogunit,F01) "debug level reset to ",level

end subroutine datm_phys_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_phys_getDebug -- get datm_phys internal debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call datm\_phys\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_phys_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_phys_getDebug) "
   character(*),parameter :: F00     = "('(datm_phys_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine datm_phys_getDebug

!===============================================================================
!===============================================================================
end module datm_phys
