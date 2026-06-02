!===============================================================================
! SVN: $Id: docn_physTEST.F90 9781 2008-05-15 02:04:24Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_physTEST.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_physTEST - do bogus physics for code testing only
!
! !DESCRIPTION:
!    Do bogus physics for code testing only
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module docn_physTEST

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

   public :: docn_physTEST_adv      ! advance the model state
   public :: docn_physTEST_setDebug ! set internal debug level
   public :: docn_physTEST_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN),save :: debug = 1

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physTEST_adv -- do bogus physics for code testing
!
! !DESCRIPTION:
!    Do bogus physics for code testing.
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physTEST_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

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
   logical       :: firstCall = .true. ! flags 1st envocation of this routine

   !--- pointers to bunM2C data (all must be set in this routine) ---
   real(R8),pointer,save :: t     (:,:)  ! temperature                      
   real(R8),pointer,save :: u     (:,:)  ! velocity, zonal                  
   real(R8),pointer,save :: v     (:,:)  ! velocity, meridional             
   real(R8),pointer,save :: s     (:,:)  ! salinity                         
   real(R8),pointer,save :: dhdx  (:,:)  ! surface slope, zonal             
   real(R8),pointer,save :: dhdy  (:,:)  ! surface slope, meridional        
   real(R8),pointer,save :: q     (:,:)  ! heat of fusion (q>0) melt pot (q<0)

   !--- pointers to C2M data (data coming in from the hub) ---
   real(R8),pointer,save :: taux  (:,:)  ! wind stess, zonal
   real(R8),pointer,save :: tauy  (:,:)  ! wind stess, meridional

   !--- pointers to S2M data (data coming in from a data stream) ---
!  real(R8),pointer,save :: abc   (:,:)  ! ???

   !--- pointers to M2M data (other data only used within this model)
   real(R8),pointer,save :: u0    (:,:)  ! wind, zonal      from previous timestep
   real(R8),pointer,save :: v0    (:,:)  ! wind, maridional from previous timestep

   !--- formats ---
   character(*),parameter :: subName =  "(docn_physTEST_adv) "
   character(*),parameter :: F00    = "('(docn_physTEST_adv) ',4a) "
   character(*),parameter :: F01    = "('(docn_physTEST_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(docn_physTEST_adv) ',a,3e15.6)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! copy all fields available in bunS2M
   !----------------------------------------------------------------------------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rc)

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel > 0) write(dlogunit,F00) "bogus physics for code testing"

      !--- handy pointers to bunM2C data ---
      call dshr_bundle_assignPtr(bunM2C,"t"     ,t     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"u"     ,u     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"v"     ,v     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"s"     ,s     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dhdx"  ,dhdx  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dhdy"  ,dhdy  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"q"     ,q     ,rCode)

      !--- handy pointers to bunC2M data ---
      call dshr_bundle_assignPtr(bunC2M,"taux"  ,taux  ,rCode)
      call dshr_bundle_assignPtr(bunC2M,"tauy"  ,tauy  ,rCode)

      !--- handy pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"abc"   ,abc   ,rCode)

      !--- create m2m bundle and pointers, if needed ---
      if ( trim(docn_control_restType) == "initial") then
         !--- create bundle only once at the start of an initial run ---
         !--- on restart this bundle will be initialized elsewhwere  ---
         docn_data_fieldsBunM2M = "u:v"
         call dshr_bundle_create(docn_data_bunM2M,docn_data_domain,"m2m",docn_data_fieldsBunM2M)
         if (docn_data_commPID==0) call dshr_bundle_create( &
         &                     docn_data_bunM2MG,docn_data_domainG,"m2m",docn_data_fieldsBunM2M)
      end if
      call dshr_bundle_assignPtr(bunM2M,"u"     ,u0   ,rCode)
      call dshr_bundle_assignPtr(bunM2M,"v"     ,v0   ,rCode)

   end if

   !----------------------------------------------------------------------------
   ! set default value for everything
   !----------------------------------------------------------------------------
   t   (:,:) =  300.0_R8 ! temperature                ~ K
   u   (:,:) =    2.0_R8 ! wind, zonal                ~ m/s
   v   (:,:) =    1.0_R8 ! wind, meridional           ~ m/s
   s   (:,:) =   34.7_R8 ! salinity                   ~ kg/m^3
   dhdx(:,:) =    0.0_R8 ! surface slope, zonal       ~ m/m 
   dhdy(:,:) =    0.0_R8 ! surface slope, meridional  ~ m/m 
   q   (:,:) =    0.0_R8 ! heat of fusion (q>0) melt pot (q<0)  W/m^2/s

   !----------------------------------------------------------------------------
   ! contrived physics the exercise bunM2M and restart functionality
   !----------------------------------------------------------------------------
   if ( firstCall .and. trim(docn_control_restType) == "initial" ) then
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

   if ( debug > 0 .and. dloglevel > 0) then
      !--- for testing exact restart ---
      write(dlogunit,F02) "TEST: u min/max = ",minval(u),maxval(u)
      write(dlogunit,F02) "TEST: v min/max = ",minval(v),maxval(v)
   end if

   firstCall = .false.

end subroutine docn_physTEST_adv

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physTEST_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call docn\_physTEST\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physTEST_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(docn_physTEST_setDebug) "
   character(*),parameter :: F01     = "('(docn_physTEST_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine docn_physTEST_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physTEST_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call docn\_physTEST\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physTEST_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_physTEST_getDebug) "
   character(*),parameter :: F00     = "('(docn_physTEST_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine docn_physTEST_getDebug

!===============================================================================
!===============================================================================
end module docn_physTEST
