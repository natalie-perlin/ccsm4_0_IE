!===============================================================================
! SVN $Id: datm_physCPLHIST.F90 15873 2009-05-05 02:28:37Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_physCPLHIST.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_physCPLHIST - do physics necessary to advance the model state
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  Assumes a standard set
!    of atm to cpl data from a CPL7 history file is provided as input.  
!    Note that some atm to cpl data is optional and might be missing from the 
!    input data stream.
!
! !REVISION HISTORY:
!     2007-Apr-18 - B. Kauffman - 1st version
!
! !INTERFACE: ------------------------------------------------------------------

module datm_physCPLHIST

! !USES:

   use shr_sys_mod      ! shared system calls

   use dshr_kind        ! kinds for strong typing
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

   public :: datm_physCPLHIST_adv      ! advance the model state

! !PUBLIC DATA MEMBERS:

   ! no public data members

!EOP

!===============================================================================
contains
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_physCPLHIST - do physics necessary to advance the model state
!
! !DESCRIPTION:
!    Do physics necessary to advance the model state.  Assumes a standard set
!    of atm to cpl data from a CPL7 history file is provided as input.  
!    Note that some atm to cpl data is optional and might be missing from the 
!    input data stream.  All non-optional fields are assumed to be available
!    from the input stream
!
! !REVISION HISTORY:
!     2007-Apr-18 - B. Kauffman - 1st version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_physCPLHIST_adv(bunS2M,bunC2M,bunM2M,bunM2C,rc)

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

   !--- pointers to optional bunM2C data ---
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

   !--- formats ---
   character(*),parameter :: subName =  '(datm_physCPLHIST_adv) '
   character(*),parameter :: F00    = "('(datm_physCPLHIST_adv) ',4a) "
   character(*),parameter :: F01    = "('(datm_physCPLHIST_adv) ',a,2i5)"
   character(*),parameter :: F02    = "('(datm_physCPLHIST_adv) ',a,3e15.6)"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   !----------------------------------------------------------------------------
   ! read required physical constants from netCDF file
   !----------------------------------------------------------------------------
   if (firstCall) then
      if (dloglevel>0) &
           write(dlogunit,F00) "advance atm state assuming cpl7 history data input stream"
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
   end if

   !----------------------------------------------------------------------------
   ! default bunM2C values for optional atm->cpl fields
   !----------------------------------------------------------------------------
   co2prog(:,:) = 0.0_R8 ! co2: prognostic
   co2diag(:,:) = 0.0_R8 ! co2: diagnostic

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

   firstCall = .false.

end subroutine datm_physCPLHIST_adv

!===============================================================================
!===============================================================================
end module datm_physCPLHIST
