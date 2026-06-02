!===============================================================================
! SVN $Id: datm_physCLMNCEP.F90 15861 2009-05-02 21:46:28Z mvertens $
! SVN $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_physCLMNCEP.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_physCLMNCEP - do physics necessary to advance the model state
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  This routine/mode 
!    replicates code found in CLM (circa 2005) that assumes NCEP input data --
!    data is prepared for coupling in a way that is consistent with this CLM code.
!
! !REVISION HISTORY:
!    2006-Jan-30 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

module datm_physCLMNCEP

! !USES:

   use shr_sys_mod      ! shared system calls
   use shr_date_mod     ! date data type and methods
   use shr_string_mod   ! string methods

   use dshr_kind        ! kinds for strong typing
   use dshr_const       ! constants
   use dshr_domain      ! domain data type and methods
   use dshr_bundle      ! bundle data type and methods

   use datm_data        ! holds global/public data
   use datm_control     ! control flags/logic
   use datm_data, only : dloglevel => datm_data_logLevel
   use datm_data, only : dlogunit  => datm_data_logUnit

   implicit none

   private

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_physCLMNCEP_adv      ! advance the model state

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP
!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_physCLMNCEP_adv -- do whatever physics an end-user implements
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  This routine/mode 
!    replicates code found in CLM (circa 2005) that assumes NCEP input data --
!    data is prepared for coupling in a way that is consistent with this CLM code.
!
!    Routine datm_physCLMNCEP_adv is the entry point to this implementation.
!    All reading of data stream data, mapping, filling, and time-interpolation 
!    has already been done and is available for use here.
!
! !REVISION HISTORY:
!    2006-Jan-30 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_physCLMNCEP_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunS2M ! ptr to s->m bundle
   type(dshr_bundle_bundleType),intent(in)    :: bunC2M ! ptr to c->m bundle
   type(dshr_bundle_bundleType),intent(inout) :: bunM2M ! ptr to m->m bundle
   type(dshr_bundle_bundleType),intent(out)   :: bunM2C ! ptr to m->c bundle
   integer(IN),optional        ,intent(out)   :: rc     ! return code

!EOP

   !--- local ---
   integer(IN)   ,save:: rCode                      ! return code
   character(CS) ,save:: str                        ! generic char string
   logical       ,save:: firstCall = .true.         ! flags 1st call of this routine
   integer(IN)   ,save::  i, j                      ! generic spatial indices
   integer(IN)   ,save:: ni,nj                      ! generic spatial dimensions
   integer(IN)   ,save:: k                          ! generic  field  indices
   integer(IN)   ,save:: n                          ! generic  counter
   logical            :: flag                       ! generic  flag

   !--- local for physics calculations ---
   real(R8),parameter :: pstd   = dshr_const_pstd   ! standard pressure ~ Pa
   real(R8),parameter :: stebol = dshr_const_stebol ! Stefan-Boltzmann constant ~ W/m^2/K^4
   real(R8),parameter :: rdair  = dshr_const_rdair  ! dry air gas constant   ~ J/K/kg
   real(R8),parameter :: tkFrz  = dshr_const_tkFrz  ! freezing T of fresh water ~ K
   real(R8)      ,save:: frac                       ! fraction rain wrt total precip
   real(R8)      ,save:: qSat                       ! saturation vapor pressure
   real(R8)      ,save:: e                          ! vapor pressure ~ Pa
   real(R8)      ,save:: ea                         ! atm emissivity
   real(R8)      ,save:: vp                         ! vapor pressure
   real(R8)           :: ratio_rvrf                 ! temporary ratio of direct vs dir + diffuse

   !--- pointers to bunM2C data (all must be set in this routine) ---
   real(R8),pointer,save:: z     (:,:)  ! bottom layer height            ~  m
   real(R8),pointer,save:: u     (:,:)  ! wind, zonal                    ~  m/s
   real(R8),pointer,save:: v     (:,:)  ! wind, meridional               ~  m/s
   real(R8),pointer,save:: tbot  (:,:)  ! temperature                    ~  K
   real(R8),pointer,save:: ptem  (:,:)  ! potential temperature          ~  K
   real(R8),pointer,save:: shum  (:,:)  ! specific humidity              ~ kg/kg
   real(R8),pointer,save:: dens  (:,:)  ! density                        ~ kg/m3
   real(R8),pointer,save:: pbot  (:,:)  ! bottom pressure                ~  Pa  
   real(R8),pointer,save:: pslv  (:,:)  ! sea-level pressure             ~  Pa
   real(R8),pointer,save:: lwdn  (:,:)  ! long-wave, downward            ~  W/m2
   real(R8),pointer,save:: rainc (:,:)  ! precip, liquid, convective   ~ kg/s/m2
   real(R8),pointer,save:: rainl (:,:)  ! precip, liquid, large-scale  ~ kg/s/m2
   real(R8),pointer,save:: snowc (:,:)  ! precip, frozen, convective   ~ kg/s/m2
   real(R8),pointer,save:: snowl (:,:)  ! precip, frozen, large-scale  ~ kg/s/m2
   real(R8),pointer,save:: swndr (:,:)  ! short-wave, near-infra, direct  ~ W/m2
   real(R8),pointer,save:: swvdr (:,:)  ! short-wave, visible   , direct  ~ W/m2
   real(R8),pointer,save:: swndf (:,:)  ! short-wave, near-infra, diffuse ~ W/m2
   real(R8),pointer,save:: swvdf (:,:)  ! short-wave, visible   , diffuse ~ W/m2
   real(R8),pointer,save:: swnet (:,:)  ! short-wave, net (diagnostic)    ~ W/m2
   real(R8),pointer,save:: co2prog(:,:) ! flux: co2, prognostic
   real(R8),pointer,save:: co2diag(:,:) ! flux: co2, diagnostic

   real(R8),pointer,save :: bcphidry(:,:)
   real(R8),pointer,save :: bcphodry(:,:)
   real(R8),pointer,save :: bcphiwet(:,:)
   real(R8),pointer,save :: ocphidry(:,:)
   real(R8),pointer,save :: ocphodry(:,:)
   real(R8),pointer,save :: ocphiwet(:,:)
   real(R8),pointer,save :: dstwet1(:,:)
   real(R8),pointer,save :: dstwet2(:,:)
   real(R8),pointer,save :: dstwet3(:,:)
   real(R8),pointer,save :: dstwet4(:,:)
   real(R8),pointer,save :: dstdry1(:,:)
   real(R8),pointer,save :: dstdry2(:,:)
   real(R8),pointer,save :: dstdry3(:,:)
   real(R8),pointer,save :: dstdry4(:,:)

   !--- pointers to C2M data (data coming in from the hub) ---------------------
   real(R8),pointer,save:: anidr (:,:)  ! albedo, near-inf, direct
   real(R8),pointer,save:: anidf (:,:)  ! albedo, near-inf, diffuse
   real(R8),pointer,save:: avsdr (:,:)  ! albedo, visible,  direct
   real(R8),pointer,save:: avsdf (:,:)  ! albedo, visible,  diffuse

   !--- pointers to S2M data (data coming in from a data stream) ---------------
   real(R8),pointer,save:: wind  (:,:)  ! wind speed ~ m/s
   real(R8),pointer,save:: tDew  (:,:)  ! dew point 
   real(R8),pointer,save:: RH    (:,:)  ! relative humidity
   real(R8),pointer,save:: precn (:,:)  ! precip, net
   real(R8),pointer,save:: precc (:,:)  ! precip, convective
   real(R8),pointer,save:: precl (:,:)  ! precip, large-scale
   real(R8),pointer,save:: swdndr(:,:)  ! sw down, direct
   real(R8),pointer,save:: swdndf(:,:)  ! sw down, diffuse
   real(R8),pointer,save:: swdn  (:,:)  ! sw down, net (direct + diffuse)

   !--- flags that indicate which bunS2M fields are present ---
   logical ,save:: have_z      = .false.   ! true <=> field is present in bunS2M
   logical ,save:: have_wind   = .false.   ! 
   logical ,save:: have_tbot   = .false.   ! 
   logical ,save:: have_pbot   = .false.   ! 
   logical ,save:: have_shum   = .false.   ! 
   logical ,save:: have_tdew   = .false.   ! 
   logical ,save:: have_rh     = .false.   ! 
   logical ,save:: have_lwdn   = .false.   ! 
   logical ,save:: have_swdn   = .false.   ! 
   logical ,save:: have_swdndf = .false.   ! 
   logical ,save:: have_swdndr = .false.   ! 
   logical ,save:: have_precc  = .false.   ! 
   logical ,save:: have_precl  = .false.   ! 
   logical ,save:: have_precn  = .false.   ! 
   logical ,save:: have_co2diag= .false.   ! 
   logical ,save:: have_co2prog= .false.   ! 
   logical ,save:: have_bcphidry= .false.  ! 
   logical ,save:: have_bcphodry= .false.  ! 
   logical ,save:: have_bcphiwet= .false.  ! 
   logical ,save:: have_ocphidry= .false.  ! 
   logical ,save:: have_ocphodry= .false.  !
   logical ,save:: have_ocphiwet= .false.  ! 
   logical ,save:: have_dstwet1= .false.   ! 
   logical ,save:: have_dstwet2= .false.   ! 
   logical ,save:: have_dstwet3= .false.   ! 
   logical ,save:: have_dstwet4= .false.   ! 
   logical ,save:: have_dstdry1= .false.   ! 
   logical ,save:: have_dstdry2= .false.   ! 
   logical ,save:: have_dstdry3= .false.   ! 
   logical ,save:: have_dstdry4= .false.   ! 

   !--- pointers to M2M data (data saved from a previous timestep) -------------
   !--- Note: this mode currently has no bunM2M data ---

!   save  ! save everything

   !--- formats ---
   character(*),parameter :: subName =  "(datm_physCLMNCEP_adv) "
   character(*),parameter :: F00    = "('(datm_physCLMNCEP_adv) ',4a) "
   character(*),parameter :: F01    = "('(datm_physCLMNCEP_adv) ',a,i5,a)"
   character(*),parameter :: F02    = "('(datm_physCLMNCEP_adv) ',a,3e15.6)"

!-------------------------------------------------------------------------------
!  Notes:  
!  o  call dshr_bundle_assignPtr(bundle,"fieldName" ,dataArray ,rCode) 
!     This call will abort if the field is not in the bundle, thus a successful
!     return from this call confirms that the desired field is in fact present.
!  o  call dshr_bundle_copyFields(bunS2M,bunM2C,rCode)
!     This call will copy all fields from bunS2M to bunM2C that have matching 
!     names, possibilities include: z,tbot,pbot,shum,lwdn
!  o  This mode currently has no bunM2M data (data saved from a previous 
!     timestep), but it could be added later, if desired.
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0
   rCode = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel>0) write(dlogunit,F00) "Assume NCEP input data, replicate physics found in CLM3, circa 2005"

      call dshr_domain_getdims(datm_data_domain,ni,nj)

      !--- assign pointers to bunM2C data ---
      call dshr_bundle_assignPtr(bunM2C,"z"      ,z      ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"u"      ,u      ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"v"      ,v      ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"tbot"   ,tbot   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"ptem"   ,ptem   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"shum"   ,shum   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dens"   ,dens   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"pbot"   ,pbot   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"pslv"   ,pslv   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"lwdn"   ,lwdn   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"rainc"  ,rainc  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"rainl"  ,rainl  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"snowc"  ,snowc  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"snowl"  ,snowl  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swndr"  ,swndr  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swvdr"  ,swvdr  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swndf"  ,swndf  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swvdf"  ,swvdf  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swnet"  ,swnet  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"co2prog",co2prog,rCode)
      call dshr_bundle_assignPtr(bunM2C,"co2diag",co2diag,rCode)

      call dshr_bundle_assignPtr(bunM2C,"bcphidry",bcphidry,rCode)
      call dshr_bundle_assignPtr(bunM2C,"bcphodry",bcphodry,rCode)
      call dshr_bundle_assignPtr(bunM2C,"bcphiwet",bcphiwet,rCode)
      call dshr_bundle_assignPtr(bunM2C,"ocphidry",ocphidry,rCode)
      call dshr_bundle_assignPtr(bunM2C,"ocphodry",ocphodry,rCode)
      call dshr_bundle_assignPtr(bunM2C,"ocphiwet",ocphiwet,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstwet1" ,dstwet1 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstwet2" ,dstwet2 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstwet3" ,dstwet3 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstwet4" ,dstwet4 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstdry1" ,dstdry1 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstdry2" ,dstdry2 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstdry3" ,dstdry3 ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dstdry4" ,dstdry4 ,rCode)

      !--- assign pointers to bunC2M data (data from cpl )---
      call dshr_bundle_assignPtr(bunC2M,"anidr"  ,anidr  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"anidf"  ,anidf  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"avsdr"  ,avsdr  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"avsdf"  ,avsdf  ,rCode)

      !--- determine which optional fields are present in bunS2M ---
      call dshr_bundle_getFieldIndex(bunS2M,"tbot"   ,k) ; if (k>0) have_tbot    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"wind"   ,k) ; if (k>0) have_wind    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"z"      ,k) ; if (k>0) have_z       = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"pbot"   ,k) ; if (k>0) have_pbot    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"shum"   ,k) ; if (k>0) have_shum    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"tdew"   ,k) ; if (k>0) have_tdew    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"rh"     ,k) ; if (k>0) have_rh      = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"lwdn"   ,k) ; if (k>0) have_lwdn    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"swdn"   ,k) ; if (k>0) have_swdn    = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"swdndf" ,k) ; if (k>0) have_swdndf  = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"swdndr" ,k) ; if (k>0) have_swdndr  = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"precc"  ,k) ; if (k>0) have_precc   = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"precl"  ,k) ; if (k>0) have_precl   = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"precn"  ,k) ; if (k>0) have_precn   = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"co2prog",k) ; if (k>0) have_co2prog = .true.
      call dshr_bundle_getFieldIndex(bunS2M,"co2diag",k) ; if (k>0) have_co2diag = .true.

      !--- assign pointers to bunS2M data ---
      if (have_tdew  ) call dshr_bundle_assignPtr(bunS2M,"tdew"  ,tdew  ,rCode)
      if (have_rh    ) call dshr_bundle_assignPtr(bunS2M,"rh"    ,rh    ,rCode)
      if (have_swdn  ) call dshr_bundle_assignPtr(bunS2M,"swdn"  ,swdn  ,rCode) 
      if (have_swdndr) call dshr_bundle_assignPtr(bunS2M,"swdndr",swdndr,rCode) 
      if (have_swdndf) call dshr_bundle_assignPtr(bunS2M,"swdndf",swdndf,rCode) 
      if (have_precc ) call dshr_bundle_assignPtr(bunS2M,"precc" ,precc ,rCode) 
      if (have_precl ) call dshr_bundle_assignPtr(bunS2M,"precl" ,precl ,rCode) 
      if (have_precn ) call dshr_bundle_assignPtr(bunS2M,"precn" ,precn ,rCode) 
      if (have_wind  ) then
                       call dshr_bundle_assignPtr(bunS2M,"wind"  ,wind  ,rCode)
      else
         if (dloglevel>0) write(dlogunit,F00) "ERROR: must have wind in input stream"
         call shr_sys_abort(subName//"ERROR: must have wind in input stream")
      end if
      if (have_tbot  ) then
         !--- must have this field, but don't need a pointer to it ---
      else
         if (dloglevel>0) write(dlogunit,F00) "ERROR: must have tbot in input stream"
         call shr_sys_abort(subName//"ERROR: must have tbot in input stream")
      end if

   end if

   !----------------------------------------------------------------------------
   ! set values for all bunM2C fields
   !----------------------------------------------------------------------------

   !--- default bunM2C values (may get clobbered by bunS2M data) ---
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      bcphidry(:,:) = datm_const_aerodep
      bcphodry(:,:) = datm_const_aerodep
      bcphiwet(:,:) = datm_const_aerodep
      ocphidry(:,:) = datm_const_aerodep
      ocphodry(:,:) = datm_const_aerodep
      ocphiwet(:,:) = datm_const_aerodep
      dstwet1(:,:)  = datm_const_aerodep
      dstwet2(:,:)  = datm_const_aerodep
      dstwet3(:,:)  = datm_const_aerodep
      dstwet4(:,:)  = datm_const_aerodep
      dstdry1(:,:)  = datm_const_aerodep
      dstdry2(:,:)  = datm_const_aerodep
      dstdry3(:,:)  = datm_const_aerodep
      dstdry4(:,:)  = datm_const_aerodep
   end do
   end do

   !--- copy all fields with matching names from bunS2M to bunM2C ------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rCode)

   !--- default bunM2C values (may get clobbered by bunS2M data) ---
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      co2prog(i,j) = 0.0_R8
      co2diag(i,j) = 0.0_R8
   end do
   end do

   !--- copy all fields with matching names from bunS2M to bunM2C ------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rCode)

   !--- bottom layer height --------------------------------------------
   if (.not. have_z) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         z(i,j) = 30.0_R8          ! no z input data ?
      end do
      end do
   end if

   !--- temperature: bottom and potential ------------------------------
   if ( tbot(1,1) < 50.0_R8 ) tbot = tbot + tkFrz ! convert to K ?
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      ptem(i,j) = tbot(i,j)                    ! assume no ptem input data
   end do
   end do

   !--- pressure: bottom and sea-level ---------------------------------
   if (.not. have_pbot) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         pbot(i,j) = pstd                      ! no pbot input data ?
      end do
      end do
   end if
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      pslv(i,j) = pbot(i,j)                    ! assume no pslv input data
   end do
   end do

   !--- (u,v) wind velocity --------------------------------------------
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      u(i,j) = wind(i,j)/sqrt(2.0_R8)          ! assume no (u,v) input data
      v(i,j) =    u(i,j)
   end do
   end do

   !--- specific humidity ----------------------------------------------
   if ( have_shum ) then   ! fix input shum where shum > qsat 
      ! n = 0
      flag = .false.
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         e = eSat(tbot(i,j),tbot(i,j))
         qsat = (0.622_R8 * e)/(pbot(i,j) - 0.378_R8 * e)
         if ( qsat < shum(i,j) ) then
            shum(i,j) = qsat
            ! n = n + 1
            flag = .true.
         end if
      end do
      end do
      !if (n>0 .and. dloglevel>0) write(dlogunit,F01) "FYI: qsat < shum, corrected at ",n," points"
      if (flag .and. dloglevel>0) write(dlogunit,F01) "FYI: qsat < shum, corrected at all affected points"
   else if (have_rh ) then ! compute shum based on rh
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         e = rh(i,j) * 0.01_R8 * eSat(tbot(i,j),tbot(i,j))
         shum(i,j) = (0.622_R8 * e)/ (pbot(i,j) - 0.378_R8 * e)
      end do
      end do
   else if ( have_tdew ) then
      if ( tdew(1,1) < 50.0_R8 ) tdew = tdew + tkFrz ! convert to K ?
      flag = .false.
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         if ( tdew(i,j) > tbot(i,j) ) flag = .true.
         e = esat(tdew(i,j),tbot(i,j))
         shum(i,j) = (0.622_R8 * e)/ (pbot(i,j) - 0.378_R8 * e)
      end do
      end do
      if (flag .and. dloglevel>0) write(dlogunit,F00) "WARNING: tDew > tBot"
   else
      if (dloglevel>0) write(dlogunit,F00) "ERROR: must have either shum, rh, or tdew in input stream"
      call shr_sys_abort(subName//"ERROR: can't compute shum")
   end if

   !--- density --------------------------------------------------------
!  dens(:,:) = pbot(:,:)/(tbot(:,:)*rdair) ! calc from CAMHIST mode
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      vp        = (shum(i,j) * pbot(i,j)) / ( 0.622_R8 + 0.0378_R8 * shum(i,j) )
      dens(i,j) = (pbot(i,j) - 0.0378_R8 * vp ) / (tbot(i,j)*rdair)
   end do
   end do

   !--- downward longwave radiation ------------------------------------
   if (.not. have_lwdn) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         e  = pslv(i,j) * shum(i,j) / (0.622_R8 + 0.378_R8 * shum(i,j))
         ea = 0.70_R8 + 5.95e-05_R8 * 0.01_R8 * e * exp(1500.0_R8/tbot(i,j))
         lwdn(i,j) = ea * stebol * tbot(i,j)**4
      end do
      end do
   end if

   !--- shortwave radiation --------------------------------------------
   if ( have_swdndf .and. have_swdndr) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         swndr(i,j) = swdndr(i,j) * 0.50_R8
         swvdr(i,j) = swdndr(i,j) * 0.50_R8
         swndf(i,j) = swdndf(i,j) * 0.50_R8
         swvdf(i,j) = swdndf(i,j) * 0.50_R8
      end do
      end do
   else if ( have_swdn) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         ! relationship between incoming NIR or VIS radiation and ratio of
         ! direct to diffuse radiation calculated based on one year's worth of
         ! hourly CAM output from CAM version cam3_5_55
         swndr(i,j) =   swdn(i,j) * 0.50_R8
         ratio_rvrf =   min(0.99_R8,max(0.29548_R8 + 0.00504_R8*swndr(i,j)  &
         &                  -1.4957e-05_R8*swndr(i,j)**2 + 1.4881e-08_R8*swndr(i,j)**3,0.01_R8))
         swndr(i,j) =   ratio_rvrf*swndr(i,j)
         swndf(i,j) =   swdn(i,j) * 0.50_R8
         swndf(i,j) =   (1._R8 - ratio_rvrf)*swndf(i,j)

         swvdr(i,j) =   swdn(i,j) * 0.50_R8
         ratio_rvrf =   min(0.99_R8,max(0.17639_R8 + 0.00380_R8*swvdr(i,j)  &
         &                  -9.0039e-06_R8*swvdr(i,j)**2 + 8.1351e-09_R8*swvdr(i,j)**3,0.01_R8))
         swvdr(i,j) =   ratio_rvrf*swvdr(i,j)
         swvdf(i,j) =   swdn(i,j) * 0.50_R8 
         swvdf(i,j) =   (1._R8 - ratio_rvrf)*swvdf(i,j)
      end do
      end do
   else
      if (dloglevel>0) write(dlogunit,F00) "ERROR: must have sw down net or diffuse & direct"
      call shr_sys_abort(subName//"ERROR: can't compute short-wave down")
   end if

   !--- swnet: a diagnostic quantity ---
   if (anidr(1,1) /= dshr_const_spval) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         swnet(i,j) = (1.0_R8-anidr(i,j))*swndr(i,j) + (1.0_R8-avsdr(i,j))*swvdr(i,j) &
         &          + (1.0_R8-anidf(i,j))*swndf(i,j) + (1.0_R8-avsdf(i,j))*swvdf(i,j)
      end do
      end do
   else !--- no albedo data from hub ---
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         swnet(i,j) = 0.0_R8
      end do
      end do
   end if

   !--- rain & snow ----------------------------------------------------

   !--- split net precip between convective & large-scale ---
   if ( have_precc .and. have_precl) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         rainc(i,j) = precc(i,j)
         rainl(i,j) = precl(i,j)
      end do
      end do
   else if ( have_precn ) then
      do j=1,nj
!dir$ concurrent
!cdir nodep
      do i=1,ni
         rainc(i,j) = precn(i,j)*0.1_R8
         rainl(i,j) = precn(i,j)*0.9_R8
      end do
      end do
   else
      if (dloglevel>0) write(dlogunit,F00) "ERROR: must have either precc & precl or precn"
      call shr_sys_abort(subName//"ERROR: can't compute rain & snow")
   end if

   !--- split precip between rain & snow ---
   !--- note: aribitrarily small negative values cause CLM to crash ---
   do j=1,nj
!dir$ concurrent
!cdir nodep
   do i=1,ni
      frac = (tbot(i,j) - dshr_const_tkfrz)*0.5_R8  ! ramp near freezing
      frac = min(1.0_R8,max(0.0_R8,frac))           ! bound in [0,1]
      snowc(i,j) = max(0.0_R8, rainc(i,j)*(1.0_R8 - frac) )
      snowl(i,j) = max(0.0_R8, rainl(i,j)*(1.0_R8 - frac) )
      rainc(i,j) = max(0.0_R8, rainc(i,j)*(         frac) )
      rainl(i,j) = max(0.0_R8, rainl(i,j)*(         frac) )
   end do
   end do

   if (present(rc)) rc = rCode
   firstCall = .false.

end subroutine datm_physCLMNCEP_adv

!===============================================================================

real(R8) function eSat(tK,tKbot)

   !--- arguments ---
   real(R8),intent(in) :: tK    ! temp used in polynomial calculation
   real(R8),intent(in) :: tKbot ! bottom atm temp

   !--- local ---
   real(R8)           :: t     ! tK converted to Celcius
   real(R8),parameter :: tkFrz = dshr_const_tkFrz  ! freezing T of fresh water ~ K

   !--- coefficients for esat over water ---
   real(R8),parameter :: a0=6.107799961_R8
   real(R8),parameter :: a1=4.436518521e-01_R8
   real(R8),parameter :: a2=1.428945805e-02_R8
   real(R8),parameter :: a3=2.650648471e-04_R8
   real(R8),parameter :: a4=3.031240396e-06_R8
   real(R8),parameter :: a5=2.034080948e-08_R8
   real(R8),parameter :: a6=6.136820929e-11_R8

   !--- coefficients for esat over ice ---
   real(R8),parameter :: b0=6.109177956_R8
   real(R8),parameter :: b1=5.034698970e-01_R8
   real(R8),parameter :: b2=1.886013408e-02_R8
   real(R8),parameter :: b3=4.176223716e-04_R8
   real(R8),parameter :: b4=5.824720280e-06_R8
   real(R8),parameter :: b5=4.838803174e-08_R8
   real(R8),parameter :: b6=1.838826904e-10_R8

!----------------------------------------------------------------------------
! use polynomials to calculate saturation vapor pressure and derivative with
! respect to temperature: over water when t > 0 c and over ice when t <= 0 c
! required to convert relative humidity to specific humidity
!----------------------------------------------------------------------------

   t = min( 50.0_R8, max(-50.0_R8,(tK-tKfrz)) )
   if ( tKbot < tKfrz) then
      esat = 100.0_R8*(b0+t*(b1+t*(b2+t*(b3+t*(b4+t*(b5+t*b6))))))
   else
      esat = 100.0_R8*(a0+t*(a1+t*(a2+t*(a3+t*(a4+t*(a5+t*a6))))))
   end if

end function eSat

!===============================================================================
!===============================================================================
end module datm_physCLMNCEP
