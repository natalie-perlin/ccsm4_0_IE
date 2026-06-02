!===============================================================================
! SVN $Id: dshr_tInterp.F90 11998 2008-09-30 05:47:54Z erik $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/csm_share/trunk_tags/share3_091026/dshr/dshr_tInterp.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dshr_tInterp -- time interpolation routines
!
! !DESCRIPTION:
!     dshr shared time interpolation routines
!
! !REVISION HISTORY:
!     2004-Dec-10 - J. Schramm - first version
!     2005-Apr-10 - T. Craig - updated for dshr bundles
!
! !INTERFACE: ------------------------------------------------------------------

module dshr_tInterp
 
! !USES:

   use shr_sys_mod     ! shared system calls
   use shr_cal_mod     ! shared calendar type and methods
   use shr_date_mod    ! shared date type and methods
   use shr_orb_mod     ! shared orbital methods
   use shr_tInterp_mod ! shared tInterp stuff
   use shr_string_mod  ! strings
   use shr_log_mod, only: s_loglev  => shr_log_Level
   use shr_log_mod, only: s_logunit => shr_log_Unit
   use dshr_kind       ! kinds for strong typing
   use dshr_const      ! constants
   use dshr_bundle     ! bundles
   use dshr_domain     ! domains

   implicit none

   private ! except

! !PUBLIC TYPES:

   ! no public types

! !PUBLIC MEMBER FUNCTIONS:

   public :: dshr_tInterp_data
   public :: dshr_tInterp_calcCosZenNorm
   public :: dshr_tInterp_setAbort
   public :: dshr_tInterp_setDebug

! !PUBLIC DATA MEMBERS:

   character(len=*), private, parameter :: cosZenNormName = "cosine_zenith_normalization"
   character(len=*), private, parameter :: latRName       = "latitude_radians"
   character(len=*), private, parameter :: lonRName       = "longitude_radians"

   !--- Fields that need to be on the end of the bundle that stores the cos_zen scaling ---
   character(len=*), public,  parameter :: dshr_tInterp_cosZScaleList = ":" // &
                                           cosZenNormName//":"//        &
                                           latRName      //":"//        &
                                           lonRName
   !--- create the bundle with these fields on the end and then call the
   !--- dshr_tInterp_calcCosZenNorm method to fill them with data.

!EOP

   real(R8),parameter :: c0 = dshr_const_c0
   real(R8),parameter :: c1 = dshr_const_c1
   real(R8),parameter :: eps = 1.0E-12_R8
   logical ,save      :: doabort = .true.
   integer ,save      :: debug = 0
   real(r8), parameter :: solZenThresh = 0.010_r8 ! threshold for small solar zenith angles
   real(r8), parameter :: solZenMin    = 0.001_r8 ! minimum solar zenith angle to consider

   ! Orbital characteristics (if doing a cosz scaling)
   ! NOTE: These should be moved as data saved on the bundle itself.
   !       They should also be in a data-type for shr_orb_mod to keep them
   !       as a single data-type.
 
   real(r8),       save :: eccen   ! Eccentricity                              (unitless)
   real(r8),       save :: obliqr  ! Earths obliquity                          (radians)
   real(r8),       save :: lambm0  ! Mean long of perihelion at vernal equinox (radians)
   real(r8),       save :: mvelpp  ! moving vernal equinox longitude plus pi   (radians)
   integer,        save :: tShift  ! time shift                                (seconds)
   type(shr_date), save :: sDateLB ! lower bound date
   type(shr_date), save :: sDateUB ! lower bound date

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_tInterp_data -- time interpolation of bundles
!
! !DESCRIPTION:
!     Returns time interpolated bundle from two bundle inputs
!     Legal algorithms are (algo):
!       lower   - sets bun to lb data
!       upper   - sets bun to ub data
!       nearest - sets bun to nearest data in time
!       linear  - sets bun to linear interpolation between lb and ub
!       cosz    - scales bun by cosine of solar zenith angle
!     \newline
!     call dshr\_tInterp\_data(bunlb,bunub,bun,algo='linear')
!     \newline
!     call dshr\_tInterp\_data(bunlb,bunub,bun,fsrc='a:b:c',fdst='d:e:f',algo='linear')
!     \newline
!     field dims of all bundles must be same (x,y)
!     field lists in bunlb and bunub are assumed to be be same
!     matches bun field names with bunlb/bunub field names
!     optional field list allows different field names to be related
!     time of ub >= time of lb  for all algos
!     time of ub >= time of model data >= time of lb  for linear
!     if fsrc is present then fdst must be present, must be same number of fields
!
! !REVISION HISTORY:
!     2005-Apr-10 - T. Craig - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_tInterp_data(bunlb,bunub,bun,fsrc,fdst,algo,rc)

   implicit none

! !USES:

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunlb    ! lower bound
   type(dshr_bundle_bundleType),intent(in)    :: bunub    ! upper bound
   type(dshr_bundle_bundleType),intent(inout) :: bun      ! output bundle
   character(*),optional       ,intent(in)    :: fsrc     ! input field list
   character(*),optional       ,intent(in)    :: fdst     ! output field list
   character(*),optional       ,intent(in)    :: algo     ! algorithm
   integer(IN) ,optional       ,intent(out)   :: rc       ! return code

!EOP

   !----- local  ------
   integer(IN) :: n                      ! counter
   integer(IN) :: k,ks,kd                ! field index: src & dest
   character(CS) :: fldName              ! field name
   integer(IN) :: nfs,nfd                ! number of fields
   integer(IN) :: nilb,njlb,nflb         ! ni,nj,nf for lower bound
   integer(IN) :: niub,njub,nfub         ! ni,nj,nf for upper bound
   integer(IN) :: ni,nj,nf               ! ni,nj,nf for model date
   integer(IN) :: cDatelb,seclb          ! date timestamp in yyyymmdd, seconds
   integer(IN) :: cDateub,secub          ! date timestamp in yyyymmdd, seconds
   integer(IN) :: cDate  ,sec            ! date timestamp in yyyymmdd, seconds
   character(CX) :: bunlbf,bunubf,bunf   ! field name lists
   character(CX) :: lfsrc,lfdst          ! field name lists
   real(R8),pointer :: Alb(:,:)          ! field data for lower bound
   real(R8),pointer :: Aub(:,:)          ! field data for upper bound
   real(R8),pointer :: A(:,:)            ! field data for model date
   real(R8)    :: flb,fub                ! factor for lb and ub
   character(CS) :: lalgo                ! local algo variable
   integer(IN) :: lrc, lrc1              ! local rc

   !----- formats -----
   character(*),parameter :: subName = "('dshr_tInterp_data')"
   character(*),parameter :: F00 = "('(dshr_tInterp_data) ',8a)" 
   character(*),parameter :: F01 = "('(dshr_tInterp_data) ',a,2f17.8)" 
   character(*),parameter :: F02 = "('(dshr_tInterp_data) ',a,3f17.8)" 
   character(*),parameter :: F03 = "('(dshr_tInterp_data) ',a,3i8)" 

!-------------------------------------------------------------------------------
! Computes time interpolation factors
!-------------------------------------------------------------------------------

   lrc = 0

   if (present(algo)) then
     lalgo = trim(algo)
   else
     lalgo = 'linear'
   endif

   !--- extract dates from bundles ---
   if (debug>0 .and. s_loglev > 0) write(s_logunit,F00) 'extract dates from bundles'
   call dshr_bundle_getDate(bunlb,cDatelb,seclb,rc=lrc)
   if ( lrc /= 0 ) call dshr_tInterp_abort(subName//' getting bunlb date failed')
   call dshr_bundle_getDate(bunub,cDateub,secub,rc=lrc1)
   lrc = max(lrc,lrc1)
   if ( lrc1 /= 0 ) call dshr_tInterp_abort(subName//' getting bunub date failed')
   call dshr_bundle_getDate(bun,cDate,sec,rc=lrc1)
   if ( lrc1 /= 0 ) call dshr_tInterp_abort(subName//' getting bun date failed')
   lrc = max(lrc,lrc1)

   if ( lrc /= 0 )then
      call dshr_tInterp_abort(subName//' ending early since dates aren`t valid')
      return
   end if

   !--- check that bundle sizes are mostly consistent ---
   if (debug>0 .and. s_loglev > 0) write(s_logunit,F00) 'check that bundle sizes'
   call dshr_bundle_getDims(bunlb,nilb,njlb,nflb)
   call dshr_bundle_getDims(bunub,niub,njub,nfub)
   call dshr_bundle_getDims(bun  ,ni  ,nj  ,nf  )
   if (nilb /= ni .or. niub /= ni) then
     write(s_logunit,F03) ' ERROR i index size ',nilb,ni,niub
     lrc = 1
     call dshr_tInterp_abort(subName//' i index size')
     if (present(rc)) rc = lrc
     return
   endif
   if (njlb /= nj .or. njub /= nj) then
     write(s_logunit,F03) ' ERROR j index size ',njlb,nj,njub
     lrc = 1
     call dshr_tInterp_abort(subName//' j index size')
     if (present(rc)) rc = lrc
     return
   endif
   call dshr_bundle_getFieldList(bunLB,bunLBf)
   call dshr_bundle_getFieldList(bunUB,bunUBf)
   if (trim(bunLBf) /= trim(bunUBf) ) then
      write(s_logunit,F03) "ERROR: ub,lb field lists don't match "
      write(s_logunit,F00) "ERROR: lb fields: ",trim(bunLBf)
      write(s_logunit,F00) "ERROR: ub fields: ",trim(bunUBf)
      lrc = 1
      call dshr_tInterp_abort(subName//"ub,lb field lists don't match")
      if (present(rc)) rc = lrc
      return
   endif
   if   (present(fdst) .and. .not. present(fsrc)) then
      write(s_logunit,F00) "ERROR: fdst is present and fsrc is not"
      call dshr_tInterp_abort(subName//"fdst is present and fsrc is not")
   endif
   if   (.not. present(fdst) .and. present(fsrc)) then
      write(s_logunit,F00) "ERROR: fdst is not present and fsrc is"
      call dshr_tInterp_abort(subName//"fdst is not present and fsrc is")
   endif

   if ( trim(lalgo) == "coszen" )then
      call dshr_tInterp_scaleByCosZen( bunlb, bun, lrc )
   else

      if (debug>0 .and. s_loglev > 0) write(s_logunit,F00) 'call shr_tInterp_getFactors'
      call shr_tInterp_getFactors(cDatelb,seclb,cDateub,secub,cDate,sec, &
        flb,fub,lalgo,lrc)
      if ( lrc /= 0 ) call dshr_tInterp_abort(subName//' shr_tInterp_getFactors failed')


      if (lrc == 0 .and. .not. present(fdst)) then
         !-------------------------------------------------------------------------
         ! interpolate all fields with matching names
         !-------------------------------------------------------------------------
         do n = 1,nf
            call dshr_bundle_getFieldName (bun,n,fldName)
            call dshr_bundle_getFieldIndex(bunUB,fldName,ks)
            if (ks > 0) then
               !--- get field data via pointer ---
               call dshr_bundle_assignPtr(bunlb,ks,Alb)
               call dshr_bundle_assignPtr(bunub,ks,Aub)
               call dshr_bundle_assignPtr(bun  ,n ,A  )
!dir$ concurrent
!cdir nodep
               A = Alb * flb + Aub * fub           
            end if
         enddo
      else if (lrc == 0 ) then
         !-------------------------------------------------------------------------
         ! interpolate fields as specified in optional input field lists
         !-------------------------------------------------------------------------
         nf = shr_string_listGetNum(fdst)
         do n = 1,nf
            !--- find src field ---
            call shr_string_listGetName   (fsrc,n,fldName)
            call dshr_bundle_getFieldIndex(bunLB ,fldName,ks)
            if (ks<1) then
               write(s_logunit,F00) 'ERROR: missing src field = ',trim(fldName)
               call dshr_tInterp_abort(subName//"missing src field = "//trim(fldName))
            end if
            !--- find dst field ---
            call shr_string_listGetName   (fdst,n,fldName)
            call dshr_bundle_getFieldIndex(bun   ,fldName,kd)
            if (kd<1) then
               write(s_logunit,F00) 'ERROR: missing src field = ',trim(fldName)
               call dshr_tInterp_abort(subName//"missing src field = "//trim(fldName))
            end if
            !--- interp ---
            call dshr_bundle_assignPtr(bunLB,ks,Alb)
            call dshr_bundle_assignPtr(bunUB,ks,Aub)
            call dshr_bundle_assignPtr(bun  ,kd,A  )
!dir$ concurrent
!cdir nodep
               A = Alb * flb + Aub * fub           
         enddo
      endif

      !--- clean up pointers ---
      nullify(Alb)
      nullify(Aub)
      nullify(A)
   
      if (debug > 0 .and. s_loglev > 0) then
        write(s_logunit,F01) ' algo,flb,fub === '//trim(lalgo),flb,fub
      endif
   end if

   if (present(rc)) rc = lrc

end subroutine dshr_tInterp_data

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_tInterp_calcCosZenNorm -- calculate the norm. factor for cos(solar-zen) scaling.
!
! !DESCRIPTION:
!
!          Calculate the cosine solar-zenith angle scaling normalization factor.
!          This requires that the bundle that will store this data have the
!          fields dshr_tInterp_cosZScaleList added to the end of it's own fields.
!          The fields are the normalization factor and the latitude and longitude 
!          in radians. The orbital parameters will also be stored locally in this
!          module and used later when the cos_zen scaling is actually applied.
!
! !REVISION HISTORY:
!     2008-Jun - E. Kluzek - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_tInterp_calcCosZenNorm( bun, DateUB, orb_eccen, orb_mvelpp, orb_lambm0, &
                                        orb_obliqr, shift, rc )

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(inout) :: bun        ! output bundle
   type(shr_date),              intent(IN)    :: DateUB     ! Last date bundle valid for
   real(r8),                    intent(in)    :: orb_eccen  ! Eccentricity
   real(r8),                    intent(in)    :: orb_obliqr ! Earths obliquity in radians
   real(r8),                    intent(in)    :: orb_lambm0 ! Mean long of perihelion at
                                                            ! vernal equinox (radians)
   real(r8),                    intent(in)    :: orb_mvelpp ! moving vernal equinox long.
   integer(IN) ,optional       ,intent(in)    :: shift      ! time shift (sec)
   integer(IN) ,optional       ,intent(out)   :: rc         ! return code

!EOP

  !--- local ---
   character(*),parameter :: subName = "('dshr_tInterp_calcCosZenNorm') "
   integer(IN) :: lrc               ! local return code
   integer(IN) :: kNorm             ! index of normalization factor
   integer(IN) :: cDateLB  ,secLB   ! lower-bound date timestamp in yyyymmdd, seconds
   integer(IN) :: cDateUB  ,secUB   ! upper-bound date timestamp in yyyymmdd, seconds
   integer(IN) :: cDate             ! current date timestamp in yyyymmdd
   integer(IN) :: eDateUB           ! upper-bound elapsed date
   integer(IN) :: eDate, sec        ! elapsed date, seconds
   real(r8), pointer :: Norm(:,:)   ! normalization factor for cosine solar zenith scaling
   real(r8), pointer :: latr(:,:)   ! latitude (radians)
   real(r8), pointer :: lonr(:,:)   ! longitude (radians)
   real(r8), pointer :: cosz(:,:)   ! cosine of solar zenith angle
   real(r8)          :: wt          ! weight for ending time-step
   type(shr_date)    :: sDate       ! current date
   real(r8) :: calday, caldayEnd    ! calendar day at start and end
   real(r8) :: declin               ! solar declination angle
   real(r8) :: eccf                 ! earth sun distance factor (not used)
   integer, parameter :: dtime = 90 ! Time step of 90 sec needed to reduce theoretical 
                                    ! error to ~< 5 W/m^2
   integer :: i, j, f, k, t         ! indices
   integer :: ni, nj                ! array size
   type(dshr_domain_domainType), pointer :: domainP  ! pointer to domain

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lrc = 0

   !-------------------------------------------------------------------------------
   ! Get lower bound and upper bound dates, and get the fields needed to calculate.
   !-------------------------------------------------------------------------------

   call dshr_bundle_getDate( bun, cDateLB, secLB, rc=lrc )
   if ( lrc /= 0 )then
      call dshr_tInterp_abort( subName//' getting bun date failed')
      if ( present(rc) ) rc = lrc
      return
   end if
   call shr_date_getCDate( DateUB, cDateUB, secUB )
   call dshr_bundle_assignPtr( bun, cosZenNormName, Norm, lrc )
   if ( lrc /= 0 )then
      call dshr_tInterp_abort( subName//' failed getting field:'//cosZenNormName)
      if ( present(rc) ) rc = lrc
      return
   end if
   call dshr_bundle_getFieldIndex( bun, latRName, k, rc )
   call dshr_bundle_assignPtr( bun, latRName,       latr, lrc )
   if ( lrc /= 0 )then
      call dshr_tInterp_abort( subName//' failed getting field:'//latRName)
      if ( present(rc) ) rc = lrc
      return
   end if
   call dshr_bundle_getFieldIndex( bun, lonRName, k, rc )
   call dshr_bundle_assignPtr( bun, lonRName,       lonr, lrc )
   if ( lrc /= 0 )then
      call dshr_tInterp_abort( subName//' failed getting field:'//lonRName)
      if ( present(rc) ) rc = lrc
      return
   end if

   !-------------------------------------------------------------------------------
   ! Make sure these are the last three fields on the bundle
   !-------------------------------------------------------------------------------

   call dshr_bundle_getFieldIndex( bun, cosZenNormName, k )
   call dshr_bundle_getNumFields(  bun, f )
   if ( f /= k+2 )then
      call dshr_tInterp_abort( subName//' fields needed for normalization scaling are NOT the last three on the bundle!' )
      lrc = 1
      if ( present(rc) ) rc = lrc
      return
   end if

   !--- Convert latitude and longitude to radians ---

   call dshr_bundle_domainPtr( bun, domainP )
   call dshr_domain_getData( domainP, latr, "lat" )
   call dshr_domain_getData( domainP, lonr, "lon" )
   nullify( domainP )
   latr = latr * DSHR_CONST_DEG2RAD
   lonr = lonr * DSHR_CONST_DEG2RAD

   !--- Store local copy of orbital information ---

   eccen  = orb_eccen
   lambm0 = orb_lambm0
   obliqr = orb_obliqr
   mvelpp = orb_mvelpp
   if ( present(shift) )then
      tShift = shift
   else
      tShift = 0
   end if
   sDateUB = DateUB

   ni = size( Norm, 1 )
   nj = size( Norm, 2 )

   allocate( cosz(ni,nj) )

   !-------------------------------------------------------------------------------
   ! Set up initial date and time-stepping intervals, and get current calendar day
   ! and calendar day to end on
   !-------------------------------------------------------------------------------

   sDate = shr_date_initCDate( cDateLB, 3600*24*2/dtime, secLB )
   sDateLB   = sDate
   calDayEnd = shr_date_getJulian( sDateUB, shift=tShift )
   calday    = shr_date_getJulian( sDate,   shift=tShift )

   if ( sDateUB < sDate .or. sDateUB == sDate )then
      call dshr_tInterp_abort( subName//' upper bound date is before or equal to lower bound date' )
      if ( present(rc) ) rc = 1
      return
   end if

   call shr_date_getCDate( sDate, cDate, sec )
   if ( sec /= secLB )then
      call dshr_tInterp_abort( subName//' initial integral date not quite the same as lower-bound date' )
      if ( present(rc) ) rc = 1
      return
   end if

   !-------------------------------------------------------------------------------
   ! Use Simpsons rule to integrate between the lower and upper bound dates
   !-------------------------------------------------------------------------------

   t = 0
   Norm = 0.0_r8
   do while( sDate < sDateUB )
      t = t + 1

      !--- Calculate cos(zenith angle) for first point if not already done ---

      if ( t == 1 ) then
         call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
         do j = 1, nj
         do i = 1, ni
            cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
            if ( cosz(i,j) < solZenThresh ) cosz(i,j) = solZenThresh
            if ( cosz(i,j) < solZenMin    ) cosz(i,j) = solZenMin
         end do
         end do
      end if
      !--- Add it to norm ---
      Norm = Norm + cosz

      !--- Now calculate it for the mid-point ---

      call shr_date_adv1step( sDate )
      calday = shr_date_getJulian( sDate, shift=tShift )
      call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
      do j = 1, nj
      do i = 1, ni
         cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
         if ( cosz(i,j) < solZenThresh ) cosz(i,j) = solZenThresh
         if ( cosz(i,j) < solZenMin    ) cosz(i,j) = solZenMin
      end do
      end do
      !--- Add 4X of it to norm ---
      Norm = Norm + 4.0_r8*cosz

      !--- Calculate the last point (which will be the 1st point of next) ---

      call shr_date_adv1step( sDate )
      calday = shr_date_getJulian( sDate, shift=tShift )
      call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
      do j = 1, nj
      do i = 1, ni
         cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
         if ( cosz(i,j) < solZenThresh ) cosz(i,j) = solZenThresh
         if ( cosz(i,j) < solZenMin    ) cosz(i,j) = solZenMin
      end do
      end do
      !--- Add it to norm ---
      Norm = Norm + cosz

   end do

   if ( sDate < sDateUB )then
      calday = shr_date_getJulian( sDateUB, shift=tShift )
      call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
      do j = 1, nj
      do i = 1, ni
         cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
         if ( cosz(i,j) < solZenThresh ) cosz(i,j) = solZenThresh
         if ( cosz(i,j) < solZenMin    ) cosz(i,j) = solZenMin
      end do
      end do
      !--- Add it to norm ---
      Norm = Norm + cosz
      !--- Figure out the weight ---
      call shr_date_getEDay( sDateUB, eDateUB, secUB )
      call shr_date_getEDay( sDate,   eDate,   sec )
      wt = real((eDateUB-eDate)*DSHR_CONST_CDAY+secUB-sec,r8)/ real(dtime,r8)
   else if ( sDate > sDateUB )then
      ! Subtract last point off
      calday = shr_date_getJulian( sDate, shift=tShift )
      call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
      do j = 1, nj
      do i = 1, ni
         cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
         if ( cosz(i,j) < solZenThresh ) cosz(i,j) = solZenThresh
         if ( cosz(i,j) < solZenMin    ) cosz(i,j) = solZenMin
      end do
      end do
      !--- Subtract it from the norm ---
      Norm = Norm - cosz
      !--- Get upper bound point ---
      calday = shr_date_getJulian( sDateUB, shift=tShift )
      call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf)
      do j = 1, nj
      do i = 1, ni
         cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
         if ( cosz(i,j) < solZenThresh ) cosz(i,j) = solZenThresh
         if ( cosz(i,j) < solZenMin    ) cosz(i,j) = solZenMin
      end do
      end do
      !--- Add it to norm ---
      Norm = Norm + cosz
      !--- Figure out the weight ---
      call shr_date_getEDay( sDateUB, eDateUB, secUB )
      call shr_date_getEDay( sDate,   eDate,   sec )
      wt = ((dtime-real((eDate-eDateUB)*DSHR_CONST_CDAY+sec-secUB,r8)) / &
           real(dtime,r8)) - 1.0_r8
   else
      wt = 0.0_r8
   end if

   nullify( latr )
   nullify( lonr )

   !-------------------------------------------------------------------------------
   ! Find the weighted average for the normalization factor
   ! This then is the inverse of the weighted average cos(zenith angle)
   ! Make it the inverse since mutiplying is more efficient than dividing when
   ! the norm is applied.
   !-------------------------------------------------------------------------------

   do j = 1, nj
   do i = 1, ni
      if ( Norm(i,j) /= 0.0_r8 ) Norm(i,j) = (6._r8 * real(t,r8)+wt) / Norm(i,j)
   end do
   end do

   deallocate( cosz )
   nullify( Norm )

   if ( present(rc) ) rc = lrc

end subroutine dshr_tInterp_calcCosZenNorm

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_tInterp_setAbort -- Set local dshr_tInterp abort flag
!
! !DESCRIPTION:
!     Set local dshr_tInterp abort flag, true = abort, false = print and continue
!     \newline
!     call dshr\_tInterp\_setAbort(.false.)
!
! !REVISION HISTORY:
!     2005-Apr-10  - T. Craig - first prototype
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_tInterp_setAbort(flag)

  implicit none

! !INPUT/OUTPUT PARAMETERS:

  logical,intent(in) :: flag

!EOP

  !--- local ---

  !--- formats ---
  character(*),parameter :: subName = "('dshr_tInterp_setAbort') "
  character(*),parameter :: F00     = "('(dshr_tInterp_setAbort) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

  doabort = flag
  call shr_tInterp_setAbort(doabort)

end subroutine dshr_tInterp_setAbort

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_tInterp_setDebug -- Set local dshr_tInterp debug level
!
! !DESCRIPTION:
!     Set local dshr_tInterp debug level, 0 = production
!     \newline
!     call dshr\_tInterp\_setDebug(2)
!
! !REVISION HISTORY:
!     2005-Apr-10  - T. Craig - first prototype
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_tInterp_setDebug(iflag)

  implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: iflag

!EOP

  !--- local ---

  !--- formats ---
  character(*),parameter :: subName = "('dshr_tInterp_setDebug') "
  character(*),parameter :: F00     = "('(dshr_tInterp_setDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

  debug = iflag
  call shr_tInterp_setDebug(debug)

end subroutine dshr_tInterp_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_tInterp_scaleByCosZen -- Scale bundle by cosine of solar zenith angle.
!
! !DESCRIPTION:
!        Scale the input bundle data by the current cosine of the solar zenith angle,
!        and the normalization factor kept on the input lower-bound bundle. The lower
!        bound bundle is assumed to have been ran through dshr_tInterp_calcCosZenNorm
!        above. It also is required to have three fields at the end of it's data: the
!        normalization factor mentioned, and latitude and longitude in radians.
!
! !REVISION HISTORY:
!     2008-Jun  - E. Kluzek - first prototype
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_tInterp_scaleByCosZen( bunlb, bun, rc )

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunlb  ! lower bound bundle
   type(dshr_bundle_bundleType),intent(inout) :: bun    ! output bundle
   integer(IN) ,optional       ,intent(out)   :: rc     ! return code

!EOP

  !--- local ---
   character(*),parameter :: subName = "('dshr_tInterp_scaleByCosZen') "
   integer(IN) :: cDate  ,sec             ! date timestamp in yyyymmdd, seconds
   integer :: lrc                         ! local return code
   real(r8), pointer :: data(:,:)         ! lower bound bundle data
   real(r8), pointer :: dataOUT(:,:)      ! output bundle data
   real(r8), pointer :: Norm(:,:)         ! normalization factor
   real(r8), pointer :: latr(:,:)         ! latitude (radians)
   real(r8), pointer :: lonr(:,:)         ! longitude (radians)
   real(r8), pointer :: cosz(:,:)         ! cosine of solar zenith angle
   real(r8) :: calday                     ! calendar day
   real(r8) :: declin                     ! solar declination angle
   real(r8) :: eccf                       ! earth sun distance factor
   integer :: i,j,f                       ! indices
   integer :: ni,nj,nf                    ! array sizes for each dimension
   type(shr_date)    :: sDate             ! current date
   character(CX) :: bunLBFields           ! list of source fields
   character(CX) :: bunFields             ! list of destination fields
   character(CX) :: bunIntersectFields    ! list of fields in both lists
   character(CS) :: field                 ! field name to operate on

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lrc = 0

   !-------------------------------------------------------------------------------
   ! Get date, pointers to date and array size
   !-------------------------------------------------------------------------------

   call dshr_bundle_getDate(   bun, cDate, sec )
   call dshr_bundle_assignPtr( bunlb, cosZenNormName, Norm )
   call dshr_bundle_assignPtr( bunlb, latrName,       latr )
   call dshr_bundle_assignPtr( bunlb, lonrName,       lonr )

   ni = size( Norm,   1 )
   nj = size( Norm,   2 )

   call dshr_bundle_getFieldList(bunlb, bunLBFields )
   call dshr_bundle_getFieldList(bun,   bunFields   )

   !--- determine list of fields to work on --------------------------------------
   call shr_string_listIntersect(bunLBFields, bunFields, bunIntersectFields )
   nf = shr_string_listGetNum( bunIntersectFields )

   !--- NOTE: Can we somehow keep this memory around somewhere? ---
   allocate( cosz(ni,nj) )

   !-------------------------------------------------------------------------------
   ! Calculate current solar zenith angle
   !-------------------------------------------------------------------------------

   if ( tShift == 0 )then
      sDate = shr_date_initCDate( cDate, 1, sec )
   else
      sDate = shr_date_initCDate( cDate, 3600*24*2/tShift, sec )
   end if
   if ( sDate < sDateLB )then
      call dshr_tInterp_abort( subName//' input date is less than normalization lower bound' )
      if ( present(rc) ) rc = 1
      return
   end if
   if ( sDate > sDateUB )then
      call dshr_tInterp_abort( subName//' input date is greater than normalization upper bound' )
      if ( present(rc) ) rc = 1
      return
   end if
   calday = shr_date_getJulian( sdate, shift=tShift )
   call shr_orb_decl( calday, eccen, mvelpp, lambm0, obliqr, declin, eccf )
   do j = 1, nj
   do i = 1, ni
      cosz(i,j) = shr_orb_cosz( calday, latr(i,j), lonr(i,j), declin )
      if ( cosz(i,j) <= solZenThresh ) cosz(i,j) = solZenThresh
      if ( cosz(i,j) <= solZenMin    ) cosz(i,j) = 0.0_r8
   end do
   end do

   !-------------------------------------------------------------------------------
   ! Apply normalization factor and current cosine solar-zenith angle to data
   !-------------------------------------------------------------------------------

   do f = 1, nf
      call shr_string_listGetName( bunIntersectFields, f, field )
      call dshr_bundle_assignPtr( bunlb, field, data    )
      call dshr_bundle_assignPtr( bun,   field, dataOUT )
      do j = 1, nj
      do i = 1, ni
         if ( cosz(i,j) > solZenMin )then
            dataOUT(i,j) = data(i,j)*cosz(i,j)*Norm(i,j)
         else
            dataOUT(i,j) = 0.0_r8
         end if
      end do
      end do
      nullify( data    )
      nullify( dataOUT )
   end do

   !--- deallocate memory and nullify pointers ---

   deallocate( cosz )
   nullify( Norm )
   nullify( latr )
   nullify( lonr )

   if ( present(rc) ) rc = lrc

end subroutine dshr_tInterp_scaleByCosZen

!===============================================================================
!===============================================================================
!XXBOP ===========================================================================
!
! !IROUTINE: dshr_tInterp_abort -- local interface for abort
!
! !DESCRIPTION:
!     Local interface for dshr\_tInterp abort calls
!     \newline
!     call dshr\_tInterp\_abort(subName//' ERROR illegal option')
!
! !REVISION HISTORY:
!     2005-Apr-10  - T. Craig - first prototype
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_tInterp_abort(string)

  implicit none

! !INPUT/OUTPUT PARAMETERS:

  character(*),optional,intent(in) :: string

!XXEOP

  !--- local ---

  !--- formats ---
  character(CL) :: lstring
  character(*),parameter :: subName = "('dshr_tInterp_abort') "
  character(*),parameter :: F00     = "('(dshr_tInterp_abort) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

  lstring = ''
  if (present(string)) lstring = string

  if (doabort) then
    call shr_sys_abort(lstring)
  else
    write(s_logunit,F00) trim(lstring)
  endif

end subroutine dshr_tInterp_abort

!===============================================================================
!===============================================================================

end module dshr_tInterp

