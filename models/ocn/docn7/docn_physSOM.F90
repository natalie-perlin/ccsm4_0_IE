!===============================================================================
! SVN: $Id: docn_physSOM.F90 16817 2009-06-25 23:06:36Z kauff $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_physSOM.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_physSOM -- implements slab ocean model physics
!
! !DESCRIPTION:
!    Implements Slab Ocean Model (SOM) physics
!
! !REVISION HISTORY:
!    2005-Sep-12  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

module docn_physSOM

! !USES:
   use shr_sys_mod      ! shared system calls
   use shr_date_mod     ! date data type and methods
   use shr_string_mod   ! string methods

   use dshr_kind        ! kinds for strong typing
   use dshr_const       ! constants
   use dshr_domain      ! domain data type and methods
   use dshr_bundle      ! bundle data type and methods

   use docn_data        ! holds global/public data
   use docn_control     ! control flags/logic
   use docn_data, only : dloglevel => docn_data_logLevel
   use docn_data, only : dlogunit  => docn_data_logUnit

   implicit none

   private

! !PUBLIC TYPES:

   ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: docn_physSOM_adv      ! advance the model state
   public :: docn_physSOM_setDebug ! set internal debug level
   public :: docn_physSOM_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN),save :: debug = 0

!===============================================================================
contains
!===============================================================================
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physSOM_adv -- implements Slab Ocean Model physics 
!
! !DESCRIPTION:
!    Implements Slab Ocean Model (SOM) physics
!
! !REVISION HISTORY:
!    2005-Sep-12  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physSOM_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunS2M  ! s->m bundle
   type(dshr_bundle_bundleType),intent(in)    :: bunC2M  ! c->m bundle
   type(dshr_bundle_bundleType),intent(inout) :: bunM2M  ! m->m bundle
   type(dshr_bundle_bundleType),intent(out)   :: bunM2C  ! m->c bundle
   integer(IN),optional        ,intent(out)   :: rc      ! return code

!EOP

   !--- local ---
   integer(IN)        ::  i, j                    ! generic loop index
   integer(IN),save   :: ni,nj                    ! dimensions of model grid
   integer(IN)        :: rCode                    ! return code
   logical            :: firstCall = .true.       ! flags 1st envocation of this routine

   real(R8),parameter :: cpsw    = dshr_const_cpsw    ! specific heat of sea h2o ~ J/kg/K
   real(R8),parameter :: rhosw   = dshr_const_rhosw   ! density of sea water ~ kg/m^3
   real(R8),parameter :: TkFrz   = dshr_const_TkFrz   ! freezing point, fresh water (Kelvin)
   real(R8),parameter :: TkFrzSw = dshr_const_TkFrzSw ! freezing point, sea   water (Kelvin)
   real(R8),parameter :: latice  = dshr_const_latice  ! latent heat of fusion

   real(R8)               ,save :: dt        ! time step (seconds)
   character(CS)                :: fldList   ! bundle field list

   real   (R8),allocatable      :: temp(:,:) ! domain mask, real
   integer(IN),allocatable,save :: mask(:,:) ! domain mask, integer

   !--- pointers to bunM2C data: not in input stream, must be computed ---
   real(R8),pointer,save :: t     (:,:)  ! sst computed by this model
   real(R8),pointer,save :: q     (:,:)  ! heat flux wrt (ice formed) or (melt potential)

   !--- pointers to bunS2M data (from input streams) ---
   real(R8),pointer,save :: tf    (:,:)  ! sst from data File
   real(R8),pointer,save :: u     (:,:)  ! u-velocity
   real(R8),pointer,save :: v     (:,:)  ! v-velocity
   real(R8),pointer,save :: s     (:,:)  ! salinity
   real(R8),pointer,save :: dhdx  (:,:)  ! surface slope
   real(R8),pointer,save :: dhdy  (:,:)  ! surface slope
   real(R8),pointer,save :: h     (:,:)  ! layer depth
   real(R8),pointer,save :: qbot  (:,:)  ! flux at bottom

   !--- pointers to bunC2M data (used to compute bunM2C data) ---
   real(R8),pointer,save :: swnet (:,:)  ! sw net
   real(R8),pointer,save :: lwup  (:,:)  ! lw up 
   real(R8),pointer,save :: lwdn  (:,:)  ! lw down
   real(R8),pointer,save :: sen   (:,:)  ! sensible
   real(R8),pointer,save :: lat   (:,:)  ! latent
   real(R8),pointer,save :: melth (:,:)  ! heat used to melt ice
   real(R8),pointer,save :: snow  (:,:)  ! precip, snow  kg/s/m^2
   real(R8),pointer,save :: ioff  (:,:)  ! runoff, ice   kg/s/m^2

   !--- pointers to bunM2M data (from model's previous time step)
   real(R8),pointer,save :: tp    (:,:)  ! sst from previous step

   !--- formats ---
   character(*),parameter :: subName =  "(docn_phys_som) "
   character(*),parameter :: F00    = "('(docn_phys_som) ',4a) "
   character(*),parameter :: F02    = "('(docn_phys_som) ',a,2es15.6) "

!-------------------------------------------------------------------------------
! Notes:
! o on "first call" for an initial run: 
!   the goal is not to advance the model from a previous state, but rather to 
!   create an initial set of fields to send to the coupler.  
!   Subsequent calls will advance the model state from a previous state.
! o on "first call" for a restart run: 
!   the initial set of fields computed here and sent to the coupler are not 
!   actually used by the coupler, rather the coupler uses a set of fields for 
!   that date that were sent at the end of the previous run and saved on the 
!   coupler's restart file.  But the bunM2M fields do need to be accurately set 
!   because they will be used on subsequent calls to advance the model state.
!   bunM2M data is available on this model's restart file.
!-------------------------------------------------------------------------------

   !----------------------------------------------------------------------------
   ! one-time initializations
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel > 0) write(dlogunit,F00) "assuming input data stream is docn/som mode data"

      call dshr_domain_getdims(docn_data_domain,ni,nj,rCode)

      dt = dshr_const_cDay/float(docn_control_ncpl)

      !--- assign pointers to bunM2C data (sent to cpl) ---
      call dshr_bundle_assignPtr(bunM2C,"t"    ,t    ,rCode) ! sst sent to cpl
      call dshr_bundle_assignPtr(bunM2C,"q"    ,q    ,rCode) ! ice formed or melt pot

      !--- assign pointers to bunS2M data (from stream, not sent to cpl) ---
      call dshr_bundle_assignPtr(bunS2M,"t"    ,tf   ,rCode) ! SST from data file
      call dshr_bundle_assignPtr(bunS2M,"s"    ,s    ,rCode) ! salinity
      call dshr_bundle_assignPtr(bunS2M,"u"    ,u    ,rCode) ! u velocity
      call dshr_bundle_assignPtr(bunS2M,"v"    ,v    ,rCode) ! v velocity
      call dshr_bundle_assignPtr(bunS2M,"dhdx" ,dhdx ,rCode) ! surface slope
      call dshr_bundle_assignPtr(bunS2M,"dhdy" ,dhdy ,rCode) ! surface slope
      call dshr_bundle_assignPtr(bunS2M,"h"    ,h    ,rCode) ! layer depth
      call dshr_bundle_assignPtr(bunS2M,"qbot" ,qbot ,rCode) ! qflux at bottom

      !--- assign pointers to bunC2M data (from cpl) ---
      call dshr_bundle_assignPtr(bunC2M,"swnet",swnet,rCode) ! net sw
      call dshr_bundle_assignPtr(bunC2M,"lwup" ,lwup ,rCode) ! lw up
      call dshr_bundle_assignPtr(bunC2M,"lwdn" ,lwdn ,rCode) ! lw down
      call dshr_bundle_assignPtr(bunC2M,"sen"  ,sen  ,rCode) ! sensible
      call dshr_bundle_assignPtr(bunC2M,"lat"  ,lat  ,rCode) ! latent
      call dshr_bundle_assignPtr(bunC2M,"melth",melth,rCode) ! heat used to melt ice
      call dshr_bundle_assignPtr(bunC2M,"snow" ,snow ,rCode) ! frozen precip
      call dshr_bundle_assignPtr(bunC2M,"ioff" ,ioff ,rCode) ! frozen runoff

      !--- define & create bunM2M (on initial run only) --- 
      if ( trim(docn_control_restType) == "initial") then
         fldList = "t"
         if (dloglevel > 0) write(dlogunit,F00) "create M2M bundle, field list = ",trim(fldList)
         docn_data_fieldsBunM2M = fldList
         call dshr_bundle_create(bunM2M,docn_data_domain,"m2m",docn_data_fieldsBunM2M)
         if (docn_data_commPID==0) call dshr_bundle_create( &
         &           docn_data_bunM2MG,docn_data_domainG,"m2m",docn_data_fieldsBunM2M)
      else
         !--- assume bunM2M has been initialized & restart data has been read ---
      end if
      call dshr_bundle_assignPtr(bunM2M,"t",tp ,rCode) ! sst from previous step
       
      !--- get the domain mask ---
      allocate(temp(ni,nj),mask(ni,nj))
      call dshr_domain_getData(docn_data_domain, temp, "mask")
      mask = nint(temp)
      deallocate(temp)

   end if

   !----------------------------------------------------------------------------
   ! copy all matching fields from bunS2M into bunM2C
   ! goal is to copy these fields: s,u,v,dhdx,dhdy
   !----------------------------------------------------------------------------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rc)

   !----------------------------------------------------------------------------
   ! compute/correct/alter bunM2C fields as necessary
   ! need to compute these fields: t,q
   !----------------------------------------------------------------------------
   if (firstCall) then
      if ( trim(docn_control_restType) == "initial") then
         !--- don't apply fluxes ---
         t = tf + TkFrz ! convert T from input stream file to Kelvin
         q = 0.0_R8     ! reasonable IC in this context
      else
         t = tp         ! value from restart file
         q = 0.0_R8     ! doesn't need to be accurate on this step only
      end if
   else
      do j=1,nj
      do i=1,ni
         if (mask(i,j) /= 0) then
            !--- apply all fluxes ---
            t(i,j) =  tp(i,j)                          & ! previous value
                   + ( swnet(i,j)+lwup(i,j)+lwdn(i,j)  & ! short & long wave
                   +     sen(i,j)+ lat(i,j)            & ! sensible & latent
                   +   melth(i,j)-qbot(i,j)            & ! ice melt & flux at bottom
                   - (  snow(i,j)+ioff(i,j))*latice)   & ! latent implied by precip & runoff
                   *  dt/(cpsw*rhosw*h(i,j) )            ! convert watts to degrees
        
            !--- compute ice formed or melt potential ---
            q(i,j) = (TkFrzSw - t(i,j))*(cpsw*rhosw*h(i,j))/dt ! q > 0       => ice formed
            t(i,j) = max(TkFrzSw,t(i,j))                       ! t < TkFrzSW => ice formed
         end if 
      end do
      end do
   end if

   !--- save sst in bunM2M for use on next time step ---
   tp(:,:) = t(:,:) 

   firstCall = .false.

end subroutine docn_physSOM_adv

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physSOM_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call docn\_physSOM\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physSOM_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(docn_physSOM_setDebug) "
   character(*),parameter :: F01     = "('(docn_physSOM_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine docn_physSOM_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physSOM_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call docn\_physSOM\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physSOM_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_physSOM_getDebug) "
   character(*),parameter :: F00     = "('(docn_physSOM_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine docn_physSOM_getDebug

!===============================================================================
!===============================================================================
end module docn_physSOM
