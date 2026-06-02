!===============================================================================
! SVN $Id: datm_nml.F90 15861 2009-05-02 21:46:28Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/datm7/trunk_tags/datm7_090915/datm_nml.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: datm_nml -- defines and reads model-specific namelist variables
!
! !DESCRIPTION:
!   Defines and reads model-specific namelist variables
!
! !REVISION HISTORY:
!    2009-Mar-18 - M. Vertenstein - Remove step2Init and add iradsw
!    2008-Oct-02 - E. Kluzek - Add step2Init variable
!    2005-Jun-27 - B. Kauffman - first version, originally part of datm_data.F90 
!
! !INTERFACE: ------------------------------------------------------------------

module datm_nml 

   use shr_sys_mod    ! shared system calls
   use shr_file_mod   ! file utility functions

   use dshr_kind      ! kinds for strong typing

   implicit none

   private ! except

! !PUBLIC TYPES:

   public :: datm_nml_nmlType    ! model-specific namelist variables

   type datm_nml_nmlType              ! datm specific nml variables
      logical       :: flux_albic     ! T => do optional albedo initialization           
      logical       :: flux_albfb     ! T => do optional albedo feedback                 
      real(R8)      :: flux_swfact    ! Solar forcing factor       
      character(CL) :: factorFn       ! file containing tn460/core2 correction factors
      integer(IN)   :: iradsw         ! used to determine time of next radiation calc
                                      ! minus values implies hours
   end type datm_nml_nmlType

! !PUBLIC MEMBER FUNCTIONS:

   public :: datm_nml_readNml    ! read in model-specific nml variables

! !PUBLIC DATA MEMBERS:

   ! none

!EOP

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: datm_nml_readNml -- reads model specific namelist variables
!
! !DESCRIPTION:
!     Reads  model specific namelist variables
!
! !REVISION HISTORY:
!     2005-Jan-04 - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine datm_nml_readNml(nml,file,rc,luni,llev)

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   type(datm_nml_nmlType),intent(out) :: nml  ! namelist data data-type
   character(*)          ,intent(in)  :: file ! file to read namelist from
   integer(IN),optional  ,intent(out) :: rc   ! return code
   integer(IN),optional  ,intent(in)  :: luni ! log unit number
   integer(IN),optional  ,intent(in)  :: llev ! log level

!EOP 

   integer(IN):: rCode   ! return code
   integer(IN):: nUnit   ! fortran i/o unit number
   integer(IN):: myunit  ! my log unit number
   integer(IN):: mylev   ! my log level

   !----- temporary/local namelist vars to read int -----
   logical       :: flux_albic      ! T => do optional albedo initialization           
   logical       :: flux_albfb      ! T => do optional albedo feedback                 
   real(R8)      :: flux_swfact     ! Solar forcing factor       
   character(CL) :: factorFn        ! file containing tn460/core2 correction factors
   integer(IN)   :: iradsw          ! frequency of shortwave radiation - used to
                                    ! determine time of next radiation computation
                                    ! if irad is 0, then current date is used

   !----- define namelist -----
   namelist / datm_nml / &
        flux_albic       &
      , flux_albfb       &
      , flux_swfact      &
      , iradsw           &
      , factorFn   

   !----- formats -----
   character(*),parameter :: subName = "('datm_nml_readNml') " 
   character(*),parameter :: F00 = "('(datm_nml_readNml) ',8a)" 
   character(*),parameter :: F01 = "('(datm_nml_readNml) ',a,i6,a)" 
   character(*),parameter :: F90 = "('(datm_nml_readNml) ',58('-'))"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   myunit = 6
   mylev = 1
   if (present(luni)) myunit = luni
   if (present(llev)) mylev  = llev

   !----------------------------------------------------------------------------
   ! set default values for namelist vars
   !----------------------------------------------------------------------------
   flux_albic  = .false. 
   flux_albfb  = .false.
   flux_swfact = 1.0_R8   
   factorFn    = "null "
   iradsw      = 0           ! when irad

   !----------------------------------------------------------------------------
   ! document defalut namelist values
   !----------------------------------------------------------------------------
   if (mylev > 0) then
      write(myunit,F90)
      write(myunit,F00) "Namelist values BEFORE reading namelist file (default values)..."
      write(myunit,datm_nml)
      write(myunit,F90)
   end if

   !----------------------------------------------------------------------------
   ! read input namelist
   !----------------------------------------------------------------------------
   if (mylev > 0) write(myunit,F00) 'reading input namelist file: ',trim(file)
   nUnit = shr_file_getUnit() ! get unused unit number
   open (nUnit,file=trim(file),status="old",action="read")
   read (nUnit,nml=datm_nml,iostat=rCode)
   call shr_file_freeUnit(nUnit)
   if (rCode > 0) then
      write(myunit,F01) 'ERROR: reading input namelist, iostat=',rCode
      call shr_sys_abort(subName//": namelist read error")
   end if

   !----------------------------------------------------------------------------
   ! document namelist values
   !----------------------------------------------------------------------------
   if (mylev > 0) then
      write(myunit,F90)
      write(myunit,F00) "Namelist values AFTER reading namelist file..."
      write(myunit,datm_nml)
      write(myunit,F90)
   end if

   !----------------------------------------------------------------------------
   ! copy temporary/local namelist vars into data structure
   !----------------------------------------------------------------------------
   nml%flux_albic     = flux_albic        
   nml%flux_albfb     = flux_albfb       
   nml%flux_swfact    = flux_swfact       
   nml%factorFn       = factorFn
   nml%iradsw         = iradsw

end subroutine datm_nml_readNml

!===============================================================================

end module datm_nml

