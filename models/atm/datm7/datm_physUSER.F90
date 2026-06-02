!===============================================================================
! SVN $Id: datm_physUSER.F90 15861 2009-05-02 21:46:28Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_physUSER.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_physUSER - do physics necessary to advance the model state
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  This is a placeholder
!    for whatever physics implementation an end-user wishes to create.
!    Routine datm_physUSER_adv is the entry point to this implementation.
!    All reading of data stream data, mapping, filling, and time-interpolation 
!    has already been done and is available for use here.
!
! !REVISION HISTORY:
!     2005-Nov-17 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

module datm_physUSER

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

   public :: datm_physUSER_adv      ! advance the model state

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_physUSER_adv -- do whatever physics an end-user implements
!
! !DESCRIPTION:
!    This routine is a place-holder for end-user's non-standard physics.
!    The default implementation aborts a run.
!    All reading of data stream data, mapping, filling, and time-interpolation 
!    has already been done, resulting data is available for use here.
!
! !REVISION HISTORY:
!    2005-Nov-17 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_physUSER_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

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
   character(CS) :: str                ! generic char string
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

   !--- pointers to C2M data (data coming in from the hub) ---------------------
   ! o end-user must decide what data to define here, these are merely examples
   !----------------------------------------------------------------------------
   real(R8),pointer,save:: taux  (:,:)  ! wind stess, zonal
   real(R8),pointer,save:: tauy  (:,:)  ! wind stess, meridional

   !--- pointers to S2M data (data coming in from a data stream) ---------------
   ! o end-user must decide what data to define here
   !----------------------------------------------------------------------------
   real(R8),pointer,save:: abc   (:,:)  ! bogus example

   !--- pointers to M2M data (data saved from a previous timestep) -------------
   ! o end-user must decide what data to define here
   ! o M2M data is everything that needs to be saved from one timestep to the next
   ! o M2M data will be saved on a restart file and be available on restart
   !----------------------------------------------------------------------------
   real(R8),pointer,save:: u0    (:,:)  ! wind, zonal      from previous timestep
   real(R8),pointer,save:: v0    (:,:)  ! wind, maridional from previous timestep

!   save  ! save everything

   !--- formats ---
   character(*),parameter :: subName =  "(datm_physUSER_adv) "
   character(*),parameter :: F00    = "('(datm_physUSER_adv) ',4a) "
   character(*),parameter :: F01    = "('(datm_physUSER_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(datm_physUSER_adv) ',a,3e15.6)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel>0) write(dlogunit,F00) "non-standard/end-user implementation of physics"

      !--- assign pointers to bunM2C data ---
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

      !--- assign pointers to bunC2M data ---
      call dshr_bundle_assignPtr(bunC2M,"taux"  ,taux  ,rCode)

      !--- assign pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"abc"   ,abc   ,rCode)

      !--- create m2m bundle and pointers, if needed ---------------
      ! o create this bundle only once at start of an initial run 
      ! o on restart this bundle will be initialized elsewhwere
      ! o creating an M2M bundle is not required
      ! o end-user must decide bundle fields, this is just an example
      !-------------------------------------------------------------
      if ( trim(datm_control_restType) == "initial") then
         datm_data_fieldsBunM2M = "u:v"
         call dshr_bundle_create(datm_data_bunM2M,datm_data_domain,"m2m",datm_data_fieldsBunM2M)
      end if
      call dshr_bundle_assignPtr(bunM2M,"u"     ,u0   ,rCode)
      call dshr_bundle_assignPtr(bunM2M,"v"     ,v0   ,rCode)

   end if

   !----------------------------------------------------------------------------
   ! default bunM2C values (may get clobbered by bunS2M data)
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
   ! copy all fields with matching names from bunS2M to bunM2C
   !----------------------------------------------------------------------------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rCode)

   write(dlogunit,F00) "ERROR: physics in this routine have not been implemented"
   call shr_sys_abort(subName//"ERROR: physics not implemented")

   firstCall = .false.

end subroutine datm_physUSER_adv

!===============================================================================
!===============================================================================
end module datm_physUSER
