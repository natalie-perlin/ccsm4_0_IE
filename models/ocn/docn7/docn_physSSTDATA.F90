!===============================================================================
! SVN: $Id: docn_physSSTDATA.F90 9781 2008-05-15 02:04:24Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_physSSTDATA.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_physSSTDATA -- use SST from input stream
!
! !DESCRIPTION:
!    Use SST from input stream, all other fields are constant.
!
! !REVISION HISTORY:
!    2005-Nov-28 - B. Kauffman, first version
!
! !INTERFACE: ------------------------------------------------------------------

module docn_physSSTDATA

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

   public :: docn_physSSTDATA_adv      ! advance the model state
   public :: docn_physSSTDATA_setDebug ! set internal debug level
   public :: docn_physSSTDATA_getDebug ! get internal debug level

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

   integer(IN),save :: debug = 0

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physSSTDATA_adv -- use SST from input stream
!
! !DESCRIPTION:
!    Use SST from input stream, all other fields are constant.
!
! !REVISION HISTORY:
!    2005-Nov-28 - B. Kauffman, first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physSSTDATA_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(dshr_bundle_bundleType),intent(in)    :: bunS2M ! ptr to s->m bundle
   type(dshr_bundle_bundleType),intent(in)    :: bunC2M ! ptr to c->m bundle
   type(dshr_bundle_bundleType),intent(inout) :: bunM2M ! ptr to m->m bundle
   type(dshr_bundle_bundleType),intent(out)   :: bunM2C ! ptr to m->c bundle
   integer(IN),optional        ,intent(out)   :: rc     ! return code

!EOP

   !--- local ---
   integer(IN)   :: rCode                ! return code
   logical,save  :: firstCall = .true.   ! flags 1st envocation of this routine

   !--- pointers to bunM2C data (all must be set in this routine) ---
   real(R8),pointer,save :: t     (:,:)  ! temperature                      
   real(R8),pointer,save :: u     (:,:)  ! velocity, zonal                  
   real(R8),pointer,save :: v     (:,:)  ! velocity, meridional             
   real(R8),pointer,save :: s     (:,:)  ! salinity                         
   real(R8),pointer,save :: dhdx  (:,:)  ! surface slope, zonal             
   real(R8),pointer,save :: dhdy  (:,:)  ! surface slope, meridional        
   real(R8),pointer,save :: q     (:,:)  ! heat of fusion (q>0) melt pot (q<0)

   !--- pointers to C2M data (data coming in from the hub) ---
   ! none

   !--- pointers to S2M data (data coming in from a data stream) ---
!  real(R8),pointer,save :: t     (:,:)  ! temperature

   !--- pointers to M2M data (other data only used within this model)
   ! none

   !--- formats ---
   character(*),parameter :: subName =  "(docn_physSSTDATA_adv) "
   character(*),parameter :: F00    = "('(docn_physSSTDATA_adv) ',4a) "
   character(*),parameter :: F01    = "('(docn_physSSTDATA_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(docn_physSSTDATA_adv) ',a,3e15.6)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then

      if (dloglevel > 0) write(dlogunit,F00) "use SST from input data stream, all other fields = 0"

      !--- pointers to bunS2M data ---
!     call dshr_bundle_assignPtr(bunS2M,"t"     ,t     ,rCode)

      !--- pointers to bunM2C data ---
      call dshr_bundle_assignPtr(bunM2C,"t"     ,t     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"u"     ,u     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"v"     ,v     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"s"     ,s     ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dhdx"  ,dhdx  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"dhdy"  ,dhdy  ,rCode)
      call dshr_bundle_assignPtr(bunM2C,"q"     ,q     ,rCode)

   end if

   !----------------------------------------------------------------------------
   ! copy all matching fields: bunS2M -> bunS2M
   !----------------------------------------------------------------------------
   call dshr_bundle_copyFields(bunS2M,bunM2C,rc) ! assume t field is copied

   !----------------------------------------------------------------------------
   ! SST is copied from input stream, set all other fields to a constant
   !----------------------------------------------------------------------------
   t   (:,:) = t(:,:) + dshr_const_tkfrz ! temperature                ~ K
   u   (:,:) = 0.0_R8                    ! wind, zonal                ~ m/s
   v   (:,:) = 0.0_R8                    ! wind, meridional           ~ m/s
   s   (:,:) = dshr_const_ocn_ref_sal    ! salinity                   ~ kg/m^3
   dhdx(:,:) = 0.0_R8                    ! surface slope, zonal       ~ m/m 
   dhdy(:,:) = 0.0_R8                    ! surface slope, meridional  ~ m/m 
   q   (:,:) = 0.0_R8                    ! heat of fusion (q>0) melt pot (q<0) W/m^2/s

   firstCall = .false.

end subroutine docn_physSSTDATA_adv

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physSSTDATA_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call docn\_physSSTDATA\_setDebug(1)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physSSTDATA_setDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
   character(*),parameter :: subName =   "(docn_physSSTDATA_setDebug) "
   character(*),parameter :: F01     = "('(docn_physSSTDATA_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   debug = level
   if (dloglevel > 0) write(dlogunit,F01) "debug level reset to ",level

end subroutine docn_physSSTDATA_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_physSSTDATA_getDebug -- return local debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call docn\_physSSTDATA\_getDebug(level)
!
! !REVISION HISTORY:
!    2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_physSSTDATA_getDebug(level)

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   integer,intent(out) :: level

!EOP

   !--- formats ---
   character(*),parameter :: subName =   "(docn_physSSTDATA_getDebug) "
   character(*),parameter :: F00     = "('(docn_physSSTDATA_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   level = debug

end subroutine docn_physSSTDATA_getDebug

!===============================================================================
!===============================================================================
end module docn_physSSTDATA
