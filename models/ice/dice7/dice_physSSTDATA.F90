!===============================================================================
! SVN: $Id: dice_physSSTDATA.F90 11582 2008-09-08 03:15:47Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_physSSTDATA.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_physSSTDATA -- use iFrac from SST/iFrac input stream
!
! !DESCRIPTION:
!    Use iFrac from SST/iFrac input stream
!
! !REVISION HISTORY:
!    2007-Apr-20 - B. Kauffman, add mods for parallel dice7
!    2006-Jun-11 - B. Kauffman, add physics from dice6
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_physSSTDATA

! !USES:

   use shr_sys_mod      ! shared system calls
   use shr_cal_mod      ! calendar module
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

   public :: dice_physSSTDATA_adv      ! advance the model state
   public :: dice_physSSTDATA_setDebug ! set internal debug level
   public :: dice_physSSTDATA_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN) :: debug = 0

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physSSTDATA_adv -- use iFrac from input stream
!
! !DESCRIPTION:
!    Use iFrac from input stream
!
! !REVISION HISTORY:
!    2006-Jul-10 - B. Kauffman, add mods to physics as per NCAR/OCE section
!    2006-Jun-11 - B. Kauffman, add same physics as found in standard dice6
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physSSTDATA_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunS2M ! ptr to s->m bundle
   type(dshr_bundle_bundleType),intent(in)    :: bunC2M ! ptr to c->m bundle
   type(dshr_bundle_bundleType),intent(inout) :: bunM2M ! ptr to m->m bundle
   type(dshr_bundle_bundleType),intent(out)   :: bunM2C ! ptr to m->c bundle
   integer(IN),optional        ,intent(out)   :: rc     ! return code

!EOP

   !--- local ---
   integer(IN),save    :: rCode              ! return code
   integer(IN),save    :: year,month,day,sec ! date info
   integer(IN),save    :: cDate              ! date, coded: yyyymmdd
   integer(IN),save    :: eDay,eDay0         ! elapsed days from reference date
   real(R8),save       :: cosArg             ! cosine argument wrt ice temperature calc
   logical,save        :: firstCall = .true. ! flags 1st call of this routine
   real(R8),save       :: Qmin               ! bounds melt rate (q<0 is melt potential)
   real(R8),save       :: Qmeltall           ! q that would melt all accumulated water
   real(R8),save       :: swpf               ! short-wave penatration factor
   real(R8),save       :: dt                 ! time step in seconds

   real(R8),parameter  :: pi     = dshr_const_pi      ! pi
   real(R8),parameter  :: spval  = dshr_const_spval   ! flags invalid data
   real(R8),parameter  :: tFrz   = dshr_const_tkfrzsw ! temp of freezing salt-water
   real(R8),parameter  :: latice = dshr_const_latice  ! latent heat of fusion
   real(R8),parameter  :: cDay   = dshr_const_cDay    ! sec in calendar day
   real(R8),parameter  :: waterMax = 1000.0_R8        ! wrt iFrac comp & frazil ice (kg/m^2)

   !--- pointers to domain data ---
   integer(IN)         ,save:: ni,nj        ! i,j dimensions
   integer(IN)         ,save:: i,j          ! i,j loop indicies
   real(R8),pointer    ,save:: yc    (:,:)  ! latitude
   real(R8),pointer    ,save:: rMask  (:,:) ! domain mask
   integer(IN),pointer ,save:: iMask  (:,:) ! domain mask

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
   real(R8),pointer,save:: iFrac0(:,:)  ! iFrac from previous time step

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
   character(*),parameter :: subName =  "(dice_physSSTDATA_adv) "
   character(*),parameter :: F00    = "('(dice_physSSTDATA_adv) ',4a) "
   character(*),parameter :: F01    = "('(dice_physSSTDATA_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(dice_physSSTDATA_adv) ',a,3e15.6)"
   character(*),parameter :: F10    = "('(dice_physSSTDATA_adv) ',a,2i6,3e15.6)"

!------------------------------------------------------------------------------- 
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel > 0) write(dlogunit,F00) "use iFrac from input data stream, compute all other fields"

      !--- pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"ifrac" ,iFrac ,rCode) ! from stream

      !--- pointers to bunC2M data ---
      call dshr_bundle_assignPtr(bunC2M,"to"    ,to    ,rCode) ! from ocn
      call dshr_bundle_assignPtr(bunC2M,"s"     ,s     ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"uo"    ,uo    ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"vo"    ,vo    ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"dhdx"  ,dhdx  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"dhdy"  ,dhdy  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"q"     ,q     ,rCode)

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

      !--- define & create bunM2M (on initial run only) ---
      if ( trim(dice_control_restType) == "initial") then
         dice_data_fieldsBunM2M = "water:iFrac"
         if (dloglevel > 0) write(dlogunit,F00) "create M2M bundle, field list = ",trim(dice_data_fieldsBunM2M)
         call dshr_bundle_create(bunM2M,dice_data_domain,"m2m",dice_data_fieldsBunM2M)
        if (dice_data_commPID==0) call dshr_bundle_create( &
        &           dice_data_bunM2MG,dice_data_domainG,"m2m",dice_data_fieldsBunM2M)
      else
         !--- assume bunM2M has been initialized & restart data has been read ---
      end if
      call dshr_bundle_assignPtr(bunM2M,"water",water ,rCode) ! accum water from previous step
      call dshr_bundle_assignPtr(bunM2M,"iFrac",iFrac0,rCode) ! iFrac       from previous step

      !--- domain data ---
      call dshr_domain_assignPtr(dice_data_domain,"lat" ,yc  ,rCode)
      call dshr_domain_assignPtr(dice_data_domain,"mask",rMask,rCode)
      call dshr_domain_getDims(dice_data_domain,ni,nj)
      allocate(iMask(ni,nj))
      iMask = nint(rMask)

      !--- get control/namelist data ---
      Qmin  = dice_control_Qmin
      swpf  = dice_control_swpf
      dt    = cDay/real(dice_control_ncpl,R8)

      !--- on 1st call, bunC2M is all unset, must fabricate data ---
      to    =  Tfrz      ! state  ocn: temperature
      s     =  36.0_R8   ! state  ocn: salinity
      uo    =   0.0_R8   ! state  ocn: velocity, zonal
      vo    =   0.0_R8   ! state  ocn: velocity, meridional
      z     =  10.0_R8   ! state  atm: bottom layer height
      ua    =   5.0_R8   ! state  atm: velocity, zonal
      va    =   5.0_R8   ! state  atm: velocity, meridional
      ptem  = 260.0_R8   ! state  atm: pot temperature
      tbot  = 260.0_R8   ! state  atm: temperature
      shum  = .0014_R8   ! state  atm: specific humidity
      dens  =   1.3_R8   ! state  atm: air density

      dhdx  =   0.0_R8   ! state  ocn: surface slope, dh/dx
      dhdy  =   0.0_R8   ! state  ocn: surface slope, dh/dy
      q     =   0.0_R8   ! heat  flux: ice-formed/melt-potential
      swndr =   0.0_R8   ! heat  flux: sw down, near-ir, dir
      swvdr =   0.0_R8   ! heat  flux: sw down, visible, dir
      swndf =   0.0_R8   ! heat  flux: sw down, near-ir, dif
      swvdf =   0.0_R8   ! heat  flux: sw down, visible, dif
      lwdn  = 140.0_R8   ! heat  flux: lw down
      rain  =   0.0_R8   ! water flux: precip, liquid
      snow  =   0.0_R8   ! water flux: precip, frozen
   end if

   !----------------------------------------------------------------------------
   ! copy all matching fields: bunS2M -> bunS2M
   !----------------------------------------------------------------------------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rc) ! assume iFrac data is available

   !----------------------------------------------------------------------------
   ! check for iFrac data errors
   !----------------------------------------------------------------------------
   if (debug > 1) then
      do j=1,nj
      do i=1,ni
         if (iMask(i,j) /= 0) then
            if (dloglevel > 0) then
               if ( iFrac(i,j) < 0.0_R8  .or.  iFrac(i,j) > 1.0_R8) &
               & write(dlogunit,F10) "WARNING: i,j,iFrac = ",i,j,iFrac(i,j)
            end if
         endif
      end do
      end do
   endif

   !----------------------------------------------------------------------------
   ! update the model state
   !----------------------------------------------------------------------------

   !--- start of initial run => fabricate previous-time-step data ---
   if ( firstCall .and. trim(dice_control_restType) == "initial") then
      iFrac0 = iFrac  ! previous step's ice fraction
      water  = 0.0_R8 ! previous step's water accumulation
      where (iFrac > 0.0_R8) water = dice_control_Qacc0 
   end if

   !--- phase of sine-wave function for fabricating ice surface T ---
   call dshr_bundle_getDate (bunS2M,cDate,sec,rc)
   call shr_cal_date2ymd(cDate,year,month,day)
   call shr_cal_ymd2eDay (0_IN,month,day,eDay)  ! elapsed days of model
   call shr_cal_date2eDay(0901_IN       ,eDay0) ! elapsed days of sept 1st
   cosArg = 2.0_R8*pi*(real(eDay,R8) + real(sec,R8)/cDay - real(eDay0,R8))/365.0_R8

   do j=1,nj
   do i=1,ni

      !--- fix erroneous iFrac ---
      iFrac(i,j) = min(1.0_R8,max(0.0_R8,iFrac(i,j))) 

      !--- fabricate ice surface T, fix erroneous iFrac ---
      if ( yc(i,j) > 0.0_R8) then 
         t(i,j) = 260.0_R8 + 10.0_R8*cos(cosArg)
      else
         t(i,j) = 260.0_R8 - 10.0_R8*cos(cosArg)
      end if

      !--- set albedos (constant) ---
      avsdr(i,j) = ax_vsdr 
      anidr(i,j) = ax_nidr 
      avsdf(i,j) = ax_vsdf 
      anidf(i,j) = ax_nidf 

      !--- swnet is sent to cpl as a diagnostic quantity only ---
      !--- newly recv'd swdn goes with previously sent albedo ---
      !--- but albedos are (currently) time invariant         ---
      swnet(i,j) = (1.0_R8 - avsdr(i,j))*swvdr(i,j) &
      &          + (1.0_R8 - anidr(i,j))*swndr(i,j) &
      &          + (1.0_R8 - avsdf(i,j))*swvdf(i,j) &
      &          + (1.0_R8 - anidf(i,j))*swndf(i,j)

      !--- compute melt/freeze water balance, adjust iFrac  -------------
      if ( .not. dice_control_Qacc ) then ! Q accumulation option is OFF
         melth(i,j) = min(    q(i,j),0.0_R8 ) ! q<0 => melt potential
         melth(i,j) = max(melth(i,j),Qmin   ) ! limit the melt rate
         meltw(i,j) =    -melth(i,j)/latice   ! corresponding water flux

      else                                 ! Q accumulation option is ON
         !--------------------------------------------------------------
         ! 1a) Q<0 & iFrac > 0  =>  infinite supply of water to melt
         ! 1b) Q<0 & iFrac = 0  =>  melt accumulated water only
         ! 2a) Q>0 & iFrac > 0  =>  zero-out accumulated water
         ! 2b) Q>0 & iFrac = 0  =>  accumulated water
         !--------------------------------------------------------------
         if ( Q(i,j) <  0.0_R8 ) then ! Q<0 => melt
            if (iFrac(i,j) > 0.0_R8 ) then
               melth(i,j) = iFrac(i,j)*max(Q(i,j),Qmin)
               meltw(i,j) =    -melth(i,j)/latice
            !  water(i,j) = < don't change this value >
            else
               Qmeltall   = -water(i,j)*latice/dt
               melth(i,j) = max( Q(i,j), Qmeltall, Qmin )
               meltw(i,j) = -melth(i,j)/latice
               water(i,j) =  water(i,j) - meltw(i,j)*dt
            end if
         else                       ! Q>0 => freeze
            if (iFrac(i,j) > 0.0_R8 ) then
               melth(i,j) = 0.0_R8
               meltw(i,j) = 0.0_R8
               water(i,j) = 0.0_R8
            else
               melth(i,j) = 0.0_R8
               meltw(i,j) = 0.0_R8
               water(i,j) = water(i,j) + dt*Q(i,j)/latice
            end if
         end if

         if (water(i,j) < 1.0e-16_R8 ) water(i,j) = 0.0_R8

         !--- non-zero water => non-zero iFrac ---
         if (iFrac(i,j) <= 0.0_R8  .and.  water(i,j) > 0.0_R8) then
            iFrac(i,j) = min(1.0_R8,water(i,j)/waterMax)
            ! T  (i,j) = Tfrz     ! T can be above freezing?!?
         end if

         !--- cpl multiplies melth & meltw by iFrac ---
         !--- divide by iFrac here => fixed quantity flux (not per area) ---
         if (iFrac(i,j) > 0.0_R8) then
            iFrac(i,j) = max( 0.01_R8, iFrac(i,j)) ! min iFrac
            melth(i,j) = melth(i,j)/iFrac(i,j)
            meltw(i,j) = meltw(i,j)/iFrac(i,j)
         else
            melth(i,j) = 0.0_R8
            meltw(i,j) = 0.0_R8
         end if
      end if

      !--- modify T wrt iFrac: (iFrac -> 0) => (T -> Tfrz) ---
      t(i,j) = Tfrz + iFrac(i,j)*(t(i,j)-Tfrz) 

   end do
   end do

   !----------------------------------------------------------------------------
   ! compute atm/ice surface fluxes
   !----------------------------------------------------------------------------
   call dice_SSTDATA_fluxai(iMask ,z     ,ua   ,va    ,ptem   &
   &                       ,shum  ,dens  ,tbot ,t     ,sen    &
   &                       ,lat   ,lwup  ,evap ,tauxa ,tauya  &
   &                       ,tref  ,qref                       )

   !----------------------------------------------------------------------------
   ! compute ice/oce surface fluxes (except melth & meltw, see above)
   !----------------------------------------------------------------------------
!  !$OMP PARALLEL DO PRIVATE(i,j)
   do j=1,nj
   do i=1,ni
      if (iMask(i,j) == 0) then
         swpen(i,j) = spval
         melth(i,j) = spval
         meltw(i,j) = spval
         salt (i,j) = spval
         tauxo(i,j) = spval
         tauyo(i,j) = spval
         iFrac(i,j) = 0.0_R8
      else
         !--- penetrating short wave ---
         swpen(i,j) = max(0.0_R8, swpf*swnet(i,j) ) ! must be non-negative

         !--- i/o surface stress ( = atm/ice stress) ---
         tauxo(i,j) = tauxa(i,j)
         tauyo(i,j) = tauya(i,j)

         !--- salt flux ---
         salt (i,j) = 0.0_R8
      end if

   end do
   end do

   !----------------------------------------------------------------------------
   ! save data into bunM2M
   !----------------------------------------------------------------------------
   iFrac0 = iFrac

   firstCall = .false.

end subroutine dice_physSSTDATA_adv

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physSSTDATA_fluxai -- computes atm/ice fluxes
!
! !DESCRIPTION:
!    Computes atm/ice fluxes
!
! !REVISION HISTORY:
!    2006-Jun-12 - B. Kauffman, first version, adapted from dice6 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_SSTDATA_fluxai(mask  ,zbot  ,ubot  ,vbot  ,thbot  &
               &              ,qbot  ,rbot  ,tbot  ,ts    ,sen    &
               &              ,lat   ,lwup  ,evap  ,taux  ,tauy   &
               &              ,tref  ,qref                        )

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   !--- input arguments --------------------------------
   integer(IN),intent(in)  :: mask (:,:)    ! 0 <=> cell NOT in model domain
   real(R8)   ,intent(in)  :: zbot (:,:)    ! atm level height  (m)
   real(R8)   ,intent(in)  :: ubot (:,:)    ! atm u wind     (m/s)
   real(R8)   ,intent(in)  :: vbot (:,:)    ! atm v wind     (m/s)
   real(R8)   ,intent(in)  :: thbot(:,:)    ! atm potential T   (K)
   real(R8)   ,intent(in)  :: qbot (:,:)    ! atm specific humidity (kg/kg)
   real(R8)   ,intent(in)  :: rbot (:,:)    ! atm air density   (kg/m^3)
   real(R8)   ,intent(in)  :: tbot (:,:)    ! atm T       (K) 
   real(R8)   ,intent(in)  :: ts   (:,:)    ! surface temperature

   !--- output arguments -------------------------------
   real(R8)   ,intent(out) :: sen  (:,:)    ! sensible      heat flux  (W/m^2)
   real(R8)   ,intent(out) :: lat  (:,:)    ! latent        heat flux  (W/m^2)
   real(R8)   ,intent(out) :: lwup (:,:)    ! long-wave upward heat flux  (W/m^2)
   real(R8)   ,intent(out) :: evap (:,:)    ! evaporative water flux ((kg/s)/m^2)
   real(R8)   ,intent(out) :: taux (:,:)    ! x surface stress (N)
   real(R8)   ,intent(out) :: tauy (:,:)    ! y surface stress (N)
   real(R8)   ,intent(out) :: tref (:,:)    ! 2m reference height temperature
   real(R8)   ,intent(out) :: qref (:,:)    ! 2m reference height humidity
 
!EOP

   !--- local constants --------------------------------
   real(R8),parameter :: umin   =  1.0_R8            ! minimum wind speed (m/s)
   real(R8),parameter :: zref   = 10.0_R8            ! ref height           ~ m
   real(R8),parameter :: ztref  =  2.0_R8            ! ref height for air T ~ m
   real(R8),parameter :: spval  = dshr_const_spval   ! special value
   real(R8),parameter :: g      = dshr_const_g       ! gravity
   real(R8),parameter :: cpdair = dshr_const_cpdair  ! spec heat of dry air
   real(R8),parameter :: cpvir  = dshr_const_cpvir   ! cpwv/cpdair - 1.0
   real(R8),parameter :: zvir   = dshr_const_zvir    ! rh2o/rair   - 1.0
   real(R8),parameter :: latvap = dshr_const_latvap  ! latent heat of evap
   real(R8),parameter :: latice = dshr_const_latice  ! latent heat of fusion
   real(R8),parameter :: stebol = dshr_const_stebol  ! Stefan-Boltzmann
   real(R8),parameter :: karman = dshr_const_karman  ! Von Karman constant
   real(R8),parameter :: zzsice = 0.0005_R8          ! ice surface roughness

   !--- local variables --------------------------------
   integer(IN) :: ni,nj=0  ! array dimensions
   integer(IN) :: i,j    ! array indicies
   real(R8)    :: vmag   ! surface wind magnitude   (m/s)
   real(R8)    :: thvbot ! virtual temperature      (K)
   real(R8)    :: ssq    ! sea surface humidity     (kg/kg)
   real(R8)    :: dssqdt ! derivative of ssq wrt Ts (kg/kg/K)
   real(R8)    :: delt   ! potential T difference   (K)
   real(R8)    :: delq   ! humidity difference      (kg/kg)
   real(R8)    :: stable ! stability factor
   real(R8)    :: rdn    ! sqrt of neutral exchange coefficient (momentum)
   real(R8)    :: rhn    ! sqrt of neutral exchange coefficient (heat)
   real(R8)    :: ren    ! sqrt of neutral exchange coefficient (water)
   real(R8)    :: rd     ! sqrt of exchange coefficient (momentum)
   real(R8)    :: rh     ! sqrt of exchange coefficient (heat)
   real(R8)    :: re     ! sqrt of exchange coefficient (water)      
   real(R8)    :: ustar  ! ustar
   real(R8)    :: qstar  ! qstar
   real(R8)    :: tstar  ! tstar
   real(R8)    :: hol    ! H (at zbot) over L
   real(R8)    :: xsq    ! temporary variable
   real(R8)    :: xqq    ! temporary variable
   real(R8)    :: psimh  ! stability function at zbot (momentum)
   real(R8)    :: psixh  ! stability function at zbot (heat and water)
   real(R8)    :: alz    ! ln(zbot/z10)
   real(R8)    :: ltheat ! latent heat for surface
   real(R8)    :: tau    ! stress at zbot
   real(R8)    :: cp     ! specific heat of moist air

   real(R8)    :: bn     ! exchange coef funct for interpolation
   real(R8)    :: bh     ! exchange coef funct for interpolation
   real(R8)    :: fac    ! interpolation factor
   real(R8)    :: ln0    ! log factor for interpolation
   real(R8)    :: ln3    ! log factor for interpolation

   !--- local functions --------------------------------
   real(R8)   :: Tk      ! temperature (K)
   real(R8)   :: qsat    ! the saturation humididty of air (kg/m^3)
   real(R8)   :: dqsatdt ! derivivative of qsat wrt surface temperature
   real(R8)   :: xd      ! dummy argument  
   real(R8)   :: psimhu  ! unstable part of psimh
   real(R8)   :: psixhu  ! unstable part of psimx

   qsat(Tk)    = 627572.4_R8 / exp(5107.4_R8/Tk)
   dqsatdt(Tk) = (5107.4_R8 / Tk**2) * 627572.4_R8 / exp(5107.4_R8/Tk)
   psimhu(xd)  = log((1.0_R8+xd*(2.0_R8+xd))*(1.0_R8+xd*xd)/8.0_R8) - 2.0_R8*atan(xd) + 1.571_R8
   psixhu(xd)  =  2.0_R8 * log((1.0_R8 + xd*xd)/2.0_R8)

   !--- formats ----------------------------------------
   character(*),parameter :: subName =  "(dice_physSSTDATA_fluxai) "

!-------------------------------------------------------------------------------
! PURPOSE:
!   using atm & ice state variables, compute atm/ice fluxes 
!   and diagnostic 10m air temperature and humidity
!
! NOTE: 
!   o all fluxes are positive downward
!   o net heat flux = net sw + lw up + lw down + sen + lat
!   o here, tstar = <WT>/U*, and qstar = <WQ>/U*.
!   o wind speeds should all be above a minimum speed (eg. 1.0 m/s)
! 
! ASSUME:
!   o The saturation humidity of air at T(K): qsat(T)  (kg/m^3)
!-------------------------------------------------------------------------------

   ni = size(tbot,1)
   nj = size(tbot,2)

   do j=1,nj
   do i=1,ni

     if (mask(i,j) == 0) then
        sen  (i,j) = spval
        lat  (i,j) = spval
        lwup (i,j) = spval
        evap (i,j) = spval
        taux (i,j) = spval
        tauy (i,j) = spval
        tref (i,j) = spval
        qref (i,j) = spval
     else
        !--- define some needed variables ---
        vmag   = max(umin, sqrt(ubot(i,j)**2+vbot(i,j)**2))
        thvbot = thbot(i,j)*(1.0_R8 + zvir * qbot(i,j)) ! virtual pot temp (K)
         ssq   =  qsat  (ts(i,j)) / rbot(i,j)           ! sea surf hum (kg/kg)
        dssqdt = dqsatdt(ts(i,j)) / rbot(i,j)           ! deriv of ssq wrt Ts 
        delt   = thbot(i,j) - ts(i,j)                   ! pot temp diff (K)
        delq   = qbot(i,j) - ssq                        ! spec hum dif (kg/kg)
        alz    = log(zbot(i,j)/zref) 
        cp     = cpdair*(1.0_R8 + cpvir*ssq) 
        ltheat = latvap + latice

        !----------------------------------------------------------
        ! first estimate of Z/L and ustar, tstar and qstar
        !----------------------------------------------------------

        !--- neutral coefficients, z/L = 0.0 ---
        rdn = karman/log(zref/zzsice)
        rhn = rdn
        ren = rdn

        !--- ustar,tstar,qstar ----
        ustar = rdn * vmag
        tstar = rhn * delt  
        qstar = ren * delq  

        !--- compute stability & evaluate all stability functions ---
        hol    = karman * g * zbot(i,j) &
        &     * (tstar/thvbot+qstar/(1.0_R8/zvir+qbot(i,j))) / ustar**2
        hol    = sign( min(abs(hol),10.0_R8), hol )
        stable = 0.5_R8 + sign(0.5_R8 , hol)
        xsq    = max(sqrt(abs(1.0_R8 - 16.0_R8*hol)) , 1.0_R8)
        xqq    = sqrt(xsq)
        psimh  = -5.0_R8*hol*stable + (1.0_R8-stable)*psimhu(xqq)
        psixh  = -5.0_R8*hol*stable + (1.0_R8-stable)*psixhu(xqq)

        !--- shift all coeffs to measurement height and stability ---
        rd = rdn / (1.0_R8+rdn/karman*(alz-psimh))
        rh = rhn / (1.0_R8+rhn/karman*(alz-psixh))
        re = ren / (1.0_R8+ren/karman*(alz-psixh))

        !--- update ustar, tstar, qstar w/ updated, shifted coeffs --
        ustar = rd * vmag 
        tstar = rh * delt 
        qstar = re * delq 

        !----------------------------------------------------------
        ! iterate to converge on Z/L, ustar, tstar and qstar
        !----------------------------------------------------------

        !--- compute stability & evaluate all stability functions ---
        hol    = karman * g * zbot(i,j) &
        &      * (tstar/thvbot+qstar/(1.0_R8/zvir+qbot(i,j))) / ustar**2
        hol    = sign( min(abs(hol),10.0_R8), hol )
        stable = 0.5_R8 + sign(0.5_R8 , hol)
        xsq    = max(sqrt(abs(1.0_R8 - 16.0_R8*hol)) , 1.0_R8)
        xqq    = sqrt(xsq)
        psimh  = -5.0_R8*hol*stable + (1.0_R8-stable)*psimhu(xqq)
        psixh  = -5.0_R8*hol*stable + (1.0_R8-stable)*psixhu(xqq)

        !--- shift all coeffs to measurement height and stability ---
        rd = rdn / (1.0_R8+rdn/karman*(alz-psimh)) 
        rh = rhn / (1.0_R8+rhn/karman*(alz-psixh)) 
        re = ren / (1.0_R8+ren/karman*(alz-psixh)) 

        !--- update ustar, tstar, qstar w/ updated, shifted coeffs --
        ustar = rd * vmag 
        tstar = rh * delt 
        qstar = re * delq 

        !----------------------------------------------------------
        ! compute the fluxes
        !----------------------------------------------------------

        tau = rbot(i,j) * ustar * ustar 
    
        !--- momentum flux ---
        taux(i,j) = tau * ubot(i,j) / vmag 
        tauy(i,j) = tau * vbot(i,j) / vmag 
     
        !--- heat flux ---
        sen (i,j) =   cp * tau * tstar / ustar 
        lat (i,j) =  ltheat * tau * qstar / ustar
        lwup(i,j) = -stebol * ts(i,j)**4 
     
        !--- water flux ---
        evap(i,j) = lat(i,j)/ltheat 

        !----------------------------------------------------------
        ! compute diagnostic: 2m reference height temperature
        !----------------------------------------------------------

        !--- Compute function of exchange coefficients. Assume that 
        !--- cn = rdn*rdn, cm=rd*rd and ch=rh*rd, and therefore 
        !--- 1/sqrt(cn(i,j))=1/rdn and sqrt(cm(i,j))/ch(i,j)=1/rh 
        bn = karman/rdn
        bh = karman/rh

        !--- Interpolation factor for stable and unstable cases
        ln0 = log(1.0_R8 + (ztref/zbot(i,j))*(exp(bn) - 1.0_R8))
        ln3 = log(1.0_R8 + (ztref/zbot(i,j))*(exp(bn - bh) - 1.0_R8))
        fac = (ln0 - ztref/zbot(i,j)*(bn - bh))/bh * stable &
        &   + (ln0 - ln3)/bh * (1.0_R8-stable)
        fac = min(max(fac,0.0_R8),1.0_R8)

        !--- actual interpolation
        tref(i,j) = ts(i,j) + (tbot(i,j) - ts(i,j))*fac
        qref(i,j) = qbot(i,j) - delq*fac

     endif
   enddo 
   enddo 

end subroutine dice_SSTDATA_fluxai
 
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physSSTDATA_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call dice\_physSSTDATA\_setDebug(1)
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physSSTDATA_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(dice_physSSTDATA_setDebug) "
   character(*),parameter :: F01     = "('(dice_physSSTDATA_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine dice_physSSTDATA_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_physSSTDATA_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call dice\_physSSTDATA\_getDebug(level)
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_physSSTDATA_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(dice_physSSTDATA_getDebug) "
   character(*),parameter :: F00     = "('(dice_physSSTDATA_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine dice_physSSTDATA_getDebug

!===============================================================================
!===============================================================================

end module dice_physSSTDATA

