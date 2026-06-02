!===============================================================================
! SVN: $Id: dice_physUSER.F90 11582 2008-09-08 03:15:47Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_physUSER.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_physUSER - do physics necessary to advance the model state
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  This is a placeholder
!    for whatever physics implementation an end-user wishes to create.
!    Routine dice_physUSER_adv is the entry point to this implementation.
!    All reading of data stream data, mapping, filling, and time-interpolation 
!    has already been done and is available for use here.
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_physUSER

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

   public :: dice_physUSER_adv      ! advance the model state

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physUSER_adv -- do whatever physics an end-user implements
!
! !DESCRIPTION:
!    This routine is a place-holder for end-user's non-standard physics.
!    The default implementation aborts a run.
!    All reading of data stream data, mapping, filling, and time-interpolation 
!    has already been done, resulting data is available for use here.
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physUSER_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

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
   real(R8),pointer,save:: to    (:,:)  ! ocn temperature
   real(R8),pointer,save:: s     (:,:)  ! ocn salinity
   real(R8),pointer,save:: uo    (:,:)  ! ocn velocity, zonal
   real(R8),pointer,save:: vo    (:,:)  ! ocn velocity, meridional
   real(R8),pointer,save:: dhdx  (:,:)  ! ocn surface slope, zonal
   real(R8),pointer,save:: dhdy  (:,:)  ! ocn surface slope, meridional
   real(R8),pointer,save:: q     (:,:)  ! heat of fusion (q>0) melt pot (q<0)
   real(R8),pointer,save:: z     (:,:)  ! atm layer height
   real(R8),pointer,save:: ua    (:,:)  ! atm velocity, zonal
   real(R8),pointer,save:: va    (:,:)  ! atm velocity, meridional
   real(R8),pointer,save:: ptem  (:,:)  ! atm temperature, potential
   real(R8),pointer,save:: tbot  (:,:)  ! atm temperature, bottom
   real(R8),pointer,save:: shum  (:,:)  ! atm specific humidity
   real(R8),pointer,save:: dens  (:,:)  ! atm density
   real(R8),pointer,save:: swndr (:,:)  ! atm sw-down, near-inf, direct
   real(R8),pointer,save:: swvdr (:,:)  ! atm sw-down, visiable, direct
   real(R8),pointer,save:: swndf (:,:)  ! atm sw-down, near-inf, diffuse
   real(R8),pointer,save:: swvdf (:,:)  ! atm sw-down, visiable, diffuse
   real(R8),pointer,save:: lwdn  (:,:)  ! atm lw-down
   real(R8),pointer,save:: rain  (:,:)  ! atm precip, liquid
   real(R8),pointer,save:: snow  (:,:)  ! atm precip, frozen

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
   character(*),parameter :: subName =  "(dice_physUSER_adv) "
   character(*),parameter :: F00    = "('(dice_physUSER_adv) ',4a) "
   character(*),parameter :: F01    = "('(dice_physUSER_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(dice_physUSER_adv) ',a,3e15.6)"
   character(*),parameter :: F10    = "('(dice_physUSER_adv) ',a,2i6,3e15.6)"

!------------------------------------------------------------------------------- 
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      write(dlogunit,F00) "use iFrac from input data stream, compute all other fields"

      !--- pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"iFrac" ,iFrac ,rCode) ! from stream

      !--- pointers to bunC2M data ---
      call dshr_bundle_assignPtr(bunC2M,"to"    ,to    ,rCode) ! from ocn
      call dshr_bundle_assignPtr(bunC2M,"s"     ,s     ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"uo"    ,uo    ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"vo"    ,vo    ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"dhdx"  ,dhdx  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"dhdy"  ,dhdy  ,rCode)

      call dshr_bundle_assignPtr(bunC2M,"z"     ,z     ,rCode) ! from atm
      call dshr_bundle_assignPtr(bunC2M,"ua"    ,ua    ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"va"    ,va    ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"ptem"  ,ptem  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"tbot"  ,tbot  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"shum"  ,shum  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"dens"  ,dens  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"swndr" ,swndr ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"swvdr" ,swvdr ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"swndf" ,swndf ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"swvdf" ,swvdf ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"lwdn"  ,lwdn  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"rain"  ,rain  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"snow"  ,snow  ,rCode)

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
   ! SST is copied from input stream, set all other fields to a constant
   !----------------------------------------------------------------------------
!  t    (:,:) =  260.0_R8 ! temperature        ~ K           ~ compute below
   tref (:,:) =  260.0_R8 ! 2m air temperature ~ Kelvin
   qref (:,:) =   0.01_R8 ! 2m air spec humid  ~ kg/kg
!  iFrac(:,:) =    .10_R8 ! ice fraction       ~ [0,1]       ~ compute below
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

   write(dlogunit,F00) "ERROR: physics in this routine have not been implemented"
   call shr_sys_abort(subName//"ERROR: physics not implemented")

end subroutine dice_physUSER_adv

!===============================================================================
!===============================================================================

end module dice_physUSER

