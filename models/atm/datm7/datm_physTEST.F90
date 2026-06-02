!===============================================================================
! SVN $Id: datm_physTEST.F90 15861 2009-05-02 21:46:28Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_physTEST.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_physTEST - do bogus physics for code testing only
!
! !DESCRIPTION:
!    Do bogus physics for code testing only
!
! !REVISION HISTORY:
!     2005-Nov-17 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

module datm_physTEST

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

   public :: datm_physTEST_adv      ! advance the model state
   public :: datm_physTEST_setDebug ! set internal debug level
   public :: datm_physTEST_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN) :: debug = 1

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_physTEST_adv -- do bogus physics for code testing
!
! !DESCRIPTION:
!    Do bogus physics for code testing.
!
! !REVISION HISTORY:
!    2005-Nov-17 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_physTEST_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

   use shr_file_mod   ! file get/put methods
   use netCDF         ! netCDF lib interface

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunS2M ! ptr to s->m bundle
   type(dshr_bundle_bundleType),intent(in)    :: bunC2M ! ptr to c->m bundle
   type(dshr_bundle_bundleType),intent(inout) :: bunM2M ! ptr to m->m bundle
   type(dshr_bundle_bundleType),intent(out)   :: bunM2C ! ptr to m->c bundle
   integer(IN),optional        ,intent(out)   :: rc     ! return code

!EOP

   !--- local ---
   integer(IN)   :: rCode              ! return code
   logical,save  :: firstCall = .true. ! flags 1st envocation of this routine

   !--- pointers to bunM2C data (all must be set in this routine) ---
   real(R8),pointer,save:: z     (:,:)  ! bottom layer height
   real(R8),pointer,save:: u     (:,:)  ! wind, zonal
   real(R8),pointer,save:: v     (:,:)  ! wind, maridional
   real(R8),pointer,save:: tbot  (:,:)  ! temperature
   real(R8),pointer,save:: ptem  (:,:)  ! potential temperature
   real(R8),pointer,save:: shum  (:,:)  ! specific humidity
   real(R8),pointer,save:: dens  (:,:)  ! density
   real(R8),pointer,save:: pbot  (:,:)  ! bottom pressure
   real(R8),pointer,save:: pslv  (:,:)  ! sea-level pressure
   real(R8),pointer,save:: lwdn  (:,:)  ! long-wave, downward
   real(R8),pointer,save:: rainc (:,:)  ! precip, liquid, convective
   real(R8),pointer,save:: rainl (:,:)  ! precip, liquid, large-scale
   real(R8),pointer,save:: snowc (:,:)  ! precip, frozen, convective
   real(R8),pointer,save:: snowl (:,:)  ! precip, frozen, large-scale
   real(R8),pointer,save:: swndr (:,:)  ! short-wave, near-infra, direct
   real(R8),pointer,save:: swvdr (:,:)  ! short-wave, visible   , direct
   real(R8),pointer,save:: swndf (:,:)  ! short-wave, near-infra, diffuse
   real(R8),pointer,save:: swvdf (:,:)  ! short-wave, visible   , diffuse
   real(R8),pointer,save:: swnet (:,:)  ! short-wave, net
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

   !--- pointers to C2M data (data coming in from the hub) ---
   real(R8),pointer,save:: taux  (:,:)  ! wind stess, zonal
   real(R8),pointer,save:: tauy  (:,:)  ! wind stess, meridional

   !--- pointers to S2M data (data coming in from a data stream) ---
!  real(R8),pointer,save:: abc   (:,:)  ! ???

   !--- pointers to M2M data (other data only used within this model)
   real(R8),pointer,save:: u0    (:,:)  ! wind, zonal      from previous timestep
   real(R8),pointer,save:: v0    (:,:)  ! wind, maridional from previous timestep

!   save  ! save everything

   !--- formats ---
   character(*),parameter :: subName =  "(datm_physTEST_adv) "
   character(*),parameter :: F00    = "('(datm_physTEST_adv) ',4a) "
   character(*),parameter :: F01    = "('(datm_physTEST_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(datm_physTEST_adv) ',a,3e15.6)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel>0) write(dlogunit,F00) "non-standard/end-user implementation of physics"

      !--- handy pointers to bunM2C data ---
      call dshr_bundle_assignPtr(bunM2C,"z"     ,z     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"u"     ,u     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"v"     ,v     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"tbot"  ,tbot  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"ptem"  ,ptem  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"shum"  ,shum  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dens"  ,dens  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"pbot"  ,pbot  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"pslv"  ,pslv  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"lwdn"  ,lwdn  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"rainc" ,rainc ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"rainl" ,rainl ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"snowc" ,snowc ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"snowl" ,snowl ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swndr" ,swndr ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swvdr" ,swvdr ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swndf" ,swndf ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swvdf" ,swvdf ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swnet" ,swnet ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"co2prog",co2prog ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"co2diag",co2diag ,rCode)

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

      !--- handy pointers to bunC2M data ---
      call dshr_bundle_assignPtr(bunC2M,"taux"  ,taux  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"tauy"  ,tauy  ,rCode)

      !--- handy pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"abc"   ,abc   ,rCode)

      !--- create m2m bundle and pointers, if needed ---
      if ( trim(datm_control_restType) == "initial") then
         !--- create bundle only once at the start of an initial run ---
         !--- on restart this bundle will be initialized elsewhwere  ---
         datm_data_fieldsBunM2M = "u:v"
         call dshr_bundle_create(datm_data_bunM2M,datm_data_domain,"m2m",datm_data_fieldsBunM2M)
      end if
      call dshr_bundle_assignPtr(bunM2M,"u"     ,u0   ,rCode)
      call dshr_bundle_assignPtr(bunM2M,"v"     ,v0   ,rCode)

   end if

   !----------------------------------------------------------------------------
   ! set default value for everything
   !----------------------------------------------------------------------------
   z     (:,:)  =  55.0_R8 ! bottom level height        ~ m
   u     (:,:) =    2.0_R8 ! wind, zonal                ~ m/s
   v     (:,:) =    1.0_R8 ! wind, meridional           ~ m/s
   tbot  (:,:)  = 300.0_R8 ! temperature                ~ Kelvin
   ptem  (:,:)  = 301.0_R8 ! potential temperature      ~ Kelvin
   shum  (:,:)  = 1.e-2_R8 ! specific humidity          ~ kg/kg
   dens  (:,:)  =   1.0_R8 ! density                    ~ kg/m^3
   pbot  (:,:)  = 1.e+6_R8 ! pressure                   ~ Pa
   pslv  (:,:)  = 1.e+6_R8 ! pressure, sea level        ~ Pa
   lwdn  (:,:)  = 100.0_R8 ! longwave, downward         ~    W/m^2
   rainc (:,:)  = 1.e-6_R8 ! precip, liquid,convective  ~ kg/s/m^2
   rainl (:,:)  = 1.e-6_R8 ! precip, liquid,large-scale ~ kg/s/m^2
   snowc (:,:)  = 1.e-6_R8 ! precip, frozen,convective  ~ kg/s/m^2
   snowl (:,:)  = 1.e-6_R8 ! precip, frozen,large-scale ~ kg/s/m^2
   swndr (:,:)  = 100.0_R8 ! shortwave down, vis, dir   ~    W/m^2
   swvdr (:,:)  = 100.0_R8 ! shortwave down, vis, dir   ~    W/m^2
   swndf (:,:)  = 100.0_R8 ! shortwave down, vis, dif   ~    W/m^2
   swvdf (:,:)  = 100.0_R8 ! shortwave down, vis, dif   ~    W/m^2
   swnet (:,:)  = 100.0_R8 ! shortwave down, vis-dir    ~    W/m^2
   co2prog(:,:) =   0.0_R8 ! co2: prognostic
   co2diag(:,:) =   0.0_R8 ! co2: diagnostic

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

   !----------------------------------------------------------------------------
   ! copy all fields available in bunS2M (may clobber some default values)
   !----------------------------------------------------------------------------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rc)

   !----------------------------------------------------------------------------
   ! contrived physics the exercise bunM2M and restart functionality
   !----------------------------------------------------------------------------
   if ( firstCall .and. trim(datm_control_restType) == "initial" ) then
      !--- initial run => fabricate IC data ---
      u(:,:) = 2.0_R8 ! wind, zonal                ~ m/s
      v(:,:) = 1.0_R8 ! wind, meridional           ~ m/s
   else if ( firstCall ) then
      !--- restart run: restore state to current date, don't advance ---
      u(:,:) = u0  
      v(:,:) = v0     
   else
      !--- mid-integration: normal advance of state ---
      u(:,:) = u0*0.9_R8  ! note: uses bunM2M data
      v(:,:) = v0*0.9_R8
   end if
   u0(:,:) = u(:,:) ! save this data for use on the next time step
   v0(:,:) = v(:,:) ! save this data for use on the next time step

   if ( debug > 0 .and. dloglevel>0) then
      !--- for testing exact restart ---
      write(dlogunit,F02) "TEST: u min/max = ",minval(u),maxval(u)
      write(dlogunit,F02) "TEST: v min/max = ",minval(v),maxval(v)
   end if

   firstCall = .false.

end subroutine datm_physTEST_adv

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_physTEST_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call datm\_physTEST\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_physTEST_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(datm_physTEST_setDebug) "
   character(*),parameter :: F01     = "('(datm_physTEST_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel>0) write(dlogunit,F01) "debug level reset to ",level

end subroutine datm_physTEST_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_physTEST_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call datm\_physTEST\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_physTEST_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(datm_physTEST_getDebug) "
   character(*),parameter :: F00     = "('(datm_physTEST_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine datm_physTEST_getDebug

!===============================================================================
!===============================================================================
end module datm_physTEST
