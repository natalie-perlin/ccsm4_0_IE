!===============================================================================
! SVN: $Id: dice_physTEST.F90 11582 2008-09-08 03:15:47Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_physTEST.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_physTEST - do bogus physics for code testing only
!
! !DESCRIPTION:
!    Do bogus physics for code testing only
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_physTEST

! !USES:

   use shr_sys_mod      ! shared system calls
   use shr_date_mod     ! date data type and methods
   use shr_string_mod   ! string methods

   use dshr_kind        ! kinds for strong typing
   use dshr_const       ! constants
   use dshr_domain      ! domain data type and methods
   use dshr_bundle      ! bundle data type and methods

   use dice_data        ! holds global/public data
   use dice_control     ! control flags/logic
   use dice_data, only : dloglevel => dice_data_logLevel
   use dice_data, only : dlogunit  => dice_data_logUnit

   implicit none

   private

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: dice_physTEST_adv      ! advance the model state
   public :: dice_physTEST_setDebug ! set internal debug level
   public :: dice_physTEST_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN) :: debug = 1

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physTEST_adv -- do bogus physics for code testing
!
! !DESCRIPTION:
!    Do bogus physics for code testing.
!
! !REVISION HISTORY:
!    2006-Jun-11 - B. Kauffman, add bogus/test physics
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physTEST_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunS2M ! ptr to s->m bundle
   type(dshr_bundle_bundleType),intent(in)    :: bunC2M ! ptr to c->m bundle
   type(dshr_bundle_bundleType),intent(inout) :: bunM2M ! ptr to m->m bundle
   type(dshr_bundle_bundleType),intent(out)   :: bunM2C ! ptr to m->c bundle
   integer(IN),optional        ,intent(out)   :: rc     ! return code

!EOP

   !--- local ---
   integer(IN)         :: rCode              ! return code
   logical,save        :: firstCall = .true. ! flags 1st call of this routine

   real(R8),parameter  :: pi    = dshr_const_pi      ! pi
   real(R8),parameter  :: spval = dshr_const_spval   ! flags invalid data
   real(R8),parameter  :: tFrz  = dshr_const_tkfrzsw ! temp of freezing salt-water

   !--- pointers to domain data ---
   integer(IN)         ,save:: ni,nj        ! i,j dimensions
   integer(IN)         ,save:: i,j          ! i,j loop indicies
   real(R8),pointer    ,save:: yc    (:,:)  ! latitude
   real(R8),pointer    ,save:: rMask (:,:)  ! domain mask
   integer(IN),pointer ,save:: iMask (:,:)  ! domain mask

   !--- pointers to bunM2C data (all must be set in this routine) ---
   real(R8),pointer,save:: t     (:,:)  ! temperature        ~ K
   real(R8),pointer,save:: tref  (:,:)  ! 2m air temperature ~ Kelvin
   real(R8),pointer,save:: qref  (:,:)  ! 2m air spec humid  ~ kg/kg
   real(R8),pointer,save:: iFrac (:,:)  ! ice fraction       ~ [0,1]
   real(R8),pointer,save:: avsdr (:,:)  ! albedo: vis-dir    ~ [0,1]
   real(R8),pointer,save:: anidr (:,:)  ! albedo: nir-dir    ~ [0,1]
   real(R8),pointer,save:: avsdf (:,:)  ! albedo: vis-diff   ~ [0,1]
   real(R8),pointer,save:: anidf (:,:)  ! albedo: nir-diff   ~ [0,1]
   real(R8),pointer,save:: index (:,:)  ! cell global index  ~ 1,2,3,...
   real(R8),pointer,save:: tauxa (:,:)  ! wind stress, zonal ~ N/m^2
   real(R8),pointer,save:: tauya (:,:)  ! wind stress, merid ~ N/m^2
   real(R8),pointer,save:: lat   (:,:)  ! latent             ~ W/m^2
   real(R8),pointer,save:: sen   (:,:)  ! sensible           ~ W/m^2
   real(R8),pointer,save:: lwup  (:,:)  ! longwave, upward   ~ W/m^2
   real(R8),pointer,save:: evap  (:,:)  ! evaporation        ~ kg/s/m^2
   real(R8),pointer,save:: swnet (:,:)  ! short-wave net     ~ W/m^2
   real(R8),pointer,save:: swpen (:,:)  ! penetrating sw     ~ W/m^2
   real(R8),pointer,save:: melth (:,:)  ! melt heat          ~ w/m^2
   real(R8),pointer,save:: meltw (:,:)  ! melt water         ~ kg/s/m^2 
   real(R8),pointer,save:: salt  (:,:)  ! salt flux          ~ kg/s/m^2 
   real(R8),pointer,save:: tauxo (:,:)  ! wind stress, zonal ~ N/m^2
   real(R8),pointer,save:: tauyo (:,:)  ! wind stress, merid ~ N/m^2

   !--- pointers to C2M data (data coming in from the hub) ---
   ! none

   !--- pointers to S2M data (data coming in from a data stream) ---
!  real(R8),pointer,save:: iFrac (:,:)  ! ice fraction

   !--- pointers to M2M data (other data only used within this model)
   real(R8),pointer,save:: water (:,:)  ! water accumulated wrt Q-flux

   !----- surface albedo constants ------
   real(R8),parameter  :: snwfrac = 0.286_R8 ! snow cover fraction ~ [0,1]
   real(R8),parameter  :: as_nidf = 0.950_R8 ! albedo: snow,near-infr,diffuse
   real(R8),parameter  :: as_vsdf = 0.700_R8 ! albedo: snow,visible  ,diffuse
   real(R8),parameter  :: as_nidr = 0.960_R8 ! albedo: snow,near-infr,direct
   real(R8),parameter  :: as_vsdr = 0.800_R8 ! albedo: snow,visible  ,direct
   real(R8),parameter  :: ai_nidf = 0.700_R8 ! albedo: ice, near-infr,diffuse
   real(R8),parameter  :: ai_vsdf = 0.500_R8 ! albedo: ice, visible  ,diffuse
   real(R8),parameter  :: ai_nidr = 0.700_R8 ! albedo: ice, near-infr,direct
   real(R8),parameter  :: ai_vsdr = 0.500_R8 ! albedo: ice, visible  ,direct
   real(R8),parameter  :: ax_nidf = ai_nidf*(1.0_R8-snwfrac) + as_nidf*snwfrac
   real(R8),parameter  :: ax_vsdf = ai_vsdf*(1.0_R8-snwfrac) + as_vsdf*snwfrac
   real(R8),parameter  :: ax_nidr = ai_nidr*(1.0_R8-snwfrac) + as_nidr*snwfrac
   real(R8),parameter  :: ax_vsdr = ai_vsdr*(1.0_R8-snwfrac) + as_vsdr*snwfrac

!   save  ! save everything

   !--- formats ---
   character(*),parameter :: subName =  "(dice_physTEST_adv) "
   character(*),parameter :: F00    = "('(dice_physTEST_adv) ',4a) "
   character(*),parameter :: F01    = "('(dice_physTEST_adv) ',a,2i5)"

!------------------------------------------------------------------------------- 
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! initialze pointers, other initializations
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel > 0) write(dlogunit,F00) "bogus physics for code testing"

      !--- pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"iFrac" ,iFrac ,rCode) ! from stream

      !--- pointers to bunC2M data ---
      ! none

      !--- pointers to bunM2C data ---
      call dshr_bundle_assignPtr(bunM2C,"t"     ,t     ,rCode) ! state
      call dshr_bundle_assignPtr(bunM2C,"tref"  ,tref  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"qref"  ,qref  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"ifrac" ,iFrac ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"avsdr" ,avsdr ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"anidr" ,anidr ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"avsdf" ,avsdf ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"anidf" ,anidf ,rCode)

      call dshr_bundle_assignPtr(bunM2C,"tauxa" ,tauxa ,rCode) ! a/i flux
      call dshr_bundle_assignPtr(bunM2C,"tauya" ,tauya ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"lat"   ,lat   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"sen"   ,sen   ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"lwup"  ,lwup  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"evap"  ,evap  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"swnet" ,swnet ,rCode)

      call dshr_bundle_assignPtr(bunM2C,"swpen" ,swpen ,rCode) ! i/o flux
      call dshr_bundle_assignPtr(bunM2C,"melth" ,melth ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"meltw" ,meltw ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"salt"  ,salt  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"tauxo" ,tauxo ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"tauyo" ,tauyo ,rCode)

      !--- domain data ---
      call dshr_domain_assignPtr(dice_data_domain,"lat" ,yc  ,rCode)
      call dshr_domain_assignPtr(dice_data_domain,"mask",rMask,rCode)
      call dshr_domain_getDims(dice_data_domain,ni,nj)
      allocate(iMask(ni,nj))
      iMask = nint(rMask)
   end if

   !----------------------------------------------------------------------------
   ! copy all matching fields: bunS2M -> bunS2M
   !----------------------------------------------------------------------------
!  call dshr_bundle_copyFields(bunS2M,bunM2C,rc) ! don't need any stream data

   !----------------------------------------------------------------------------
   ! all bunM2C fields must be set, computed, or copied from bunS2M or bunC2M
   !----------------------------------------------------------------------------
!  t    (:,:) =  260.0_R8 ! temperature        ~ K      ~ compute below
   tref (:,:) =  260.0_R8 ! 2m air temperature ~ Kelvin
   qref (:,:) =   0.01_R8 ! 2m air spec humid  ~ kg/kg
!  iFrac(:,:) =    .10_R8 ! ice fraction       ~ [0,1]  ~ compute below
   avsdr(:,:) =   ax_vsdr ! albedo: vis-dir    ~ [0,1]
   anidr(:,:) =   ax_nidr ! albedo: nir-dir    ~ [0,1]
   avsdf(:,:) =   ax_vsdf ! albedo: vis-diff   ~ [0,1]
   anidf(:,:) =   ax_nidf ! albedo: nir-diff   ~ [0,1]
!  index(:,:) =     .0_R8 ! cell global index  ~ {1,2,3,...} ~ copy from domain
   tauxa(:,:) =   -0.5_R8 ! wind stress, zonal ~ N/m^2
   tauya(:,:) =    0.0_R8 ! wind stress, merid ~ N/m^2
   lat  (:,:) =  -10.0_R8 ! latent             ~ W/m^2
   sen  (:,:) = -100.0_R8 ! sensible           ~ W/m^2
   lwup (:,:) = -400.0_R8 ! longwave, upward   ~ W/m^2
   evap (:,:) = -1.e-6_R8 ! evaporation        ~ kg/s/m^2
   swnet(:,:) =   25.0_R8 ! short-wave net     ~ W/m^2
   swpen(:,:) =    0.0_R8 ! penetrating sw     ~ W/m^2
   melth(:,:) =    0.0_R8 ! melt heat          ~ w/m^2
   meltw(:,:) =    0.0_R8 ! melt water         ~ kg/s/m^2 
   salt (:,:) =    0.0_R8 ! salt flux          ~ kg/s/m^2 
   tauxo(:,:) =   -0.5_R8 ! wind stress, zonal ~ N/m^2
   tauyo(:,:) =    0.0_R8 ! wind stress, merid ~ N/m^2

   !--- global index is part of every model->hub message ---
   !--- (this has-been/could-be used for msg data compression) ---
   call dshr_domain_getData(dice_data_domain,index,"index",rCode)

   !--- fabricate bogus ice temperature & fraction ---
   do j=1,nj
   do i=1,ni
      if (iMask(i,j) /= 0) then
         iFrac(i,j) = -cos( (2.2_R8*pi) * (yc(i,j)/180.0_R8) )
         iFrac(i,j) = min(1.0_R8,max(0.0_R8,iFrac(i,j))) 
         t    (i,j) = Tfrz - iFrac(i,j)*20.0_R8
      else
         iFrac(i,j) = spval
         t    (i,j) = spval
      endif
   end do
   end do

   firstCall = .false.

end subroutine dice_physTEST_adv

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physTEST_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call dice\_physTEST\_setDebug(1)
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physTEST_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(dice_physTEST_setDebug) "
   character(*),parameter :: F01     = "('(dice_physTEST_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine dice_physTEST_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physTEST_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call dice\_physTEST\_getDebug(level)
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physTEST_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(dice_physTEST_getDebug) "
   character(*),parameter :: F00     = "('(dice_physTEST_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine dice_physTEST_getDebug

!===============================================================================
!===============================================================================

end module dice_physTEST

