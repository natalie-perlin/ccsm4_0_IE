!===============================================================================
! SVN: $Id: dice_nml.F90 9779 2008-05-15 01:58:18Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dice7/trunk_tags/dice7_090907/dice_nml.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dice_nml -- defines and reads model-specific namelist variables
!
! !DESCRIPTION:
!   Defines and reads model-specific namelist variables
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module dice_nml 

   use shr_sys_mod    ! shared system calls
   use shr_file_mod   ! file utility functions

   use dshr_kind      ! kinds for strong typing

   implicit none

   private ! except

! !PUBLIC TYPES:

   public :: dice_nml_nmlType     ! model-specific namelist variables

   type dice_nml_nmlType          ! dice specific nml variables
      real(R8)      :: flux_swpf  ! short-wave penatration factor
      real(R8)      :: flux_Qmin  ! bound on melt rate
      logical       :: flux_Qacc  ! activates water accumulation/melt wrt Q
      real(R8)      :: flux_Qacc0 ! initial water accumulation value
   end type dice_nml_nmlType

! !PUBLIC MEMBER FUNCTIONS:

   public :: dice_nml_readNml    ! read in model-specific nml variables

! !PUBLIC DATA MEMBERS:

   ! none

!EOP

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dice_nml_readNml -- reads model specific namelist variables
!
! !DESCRIPTION:
!     Reads  model specific namelist variables
!
! !REVISION HISTORY:
!    2006-Jun-10 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dice_nml_readNml(nml,file,rc,luni,llev)

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   type(dice_nml_nmlType),intent(out) :: nml  ! namelist data data-type
   character(CL)         ,intent(in)  :: file ! file to read namelist from
   integer(IN),optional  ,intent(out) :: rc   ! return code
   integer(IN),optional  ,intent(in)  :: luni ! log unit number
   integer(IN),optional  ,intent(in)  :: llev ! log level

!EOP 

   integer(IN):: rCode   ! return code
   integer(IN):: nUnit   ! fortran i/o unit number
   integer(IN):: myunit  ! my log unit number
   integer(IN):: mylev   ! my log level

   !----- temporary/local namelist vars to read int -----
   real(R8)      :: flux_swpf  ! short-wave penatration factor
   real(R8)      :: flux_Qmin  ! bound on melt rate
   logical       :: flux_Qacc  ! activates water accumulation/melt wrt Q
   real(R8)      :: flux_Qacc0 ! initial water accumulation value

   !----- define namelist -----
   namelist / dice_nml / &
      flux_swpf, flux_Qmin, flux_Qacc, flux_Qacc0

   !----- formats -----
   character(*),parameter :: subName = "('dice_nml_readNml') " 
   character(*),parameter ::    F00 = "('(dice_nml_readNml) ',8a)" 
   character(*),parameter ::    F01 = "('(dice_nml_readNml) ',a,i6,a)" 
   character(*),parameter ::    F90 = "('(dice_nml_readNml) ',58('-'))"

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
   flux_swpf  =     0.0_R8  ! no penetration
   flux_Qmin  =  -300.0_R8  ! kg/s/m^2
   flux_Qacc  = .false.     ! no accumulation 
   flux_Qacc0 =     0.0_R8  ! no water

   !----------------------------------------------------------------------------
   ! document defalut namelist values
   !----------------------------------------------------------------------------
   if (mylev > 0) then
      write(myunit,F90)
      write(myunit,F00) "Namelist values BEFORE reading namelist file (default values)..."
      write(myunit,dice_nml)
      write(myunit,F90)
   end if

   !----------------------------------------------------------------------------
   ! read input namelist
   !----------------------------------------------------------------------------
   if (mylev > 0) write(myunit,F00) 'reading input namelist file: ',trim(file)
   nUnit = shr_file_getUnit() ! get unused unit number
   open (nUnit,file=trim(file),status="old",action="read")
   read (nUnit,nml=dice_nml,iostat=rCode)
   close(nUnit)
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
      write(myunit,dice_nml)
      write(myunit,F90)
   end if

   !----------------------------------------------------------------------------
   ! copy temporary/local namelist vars into data structure
   !----------------------------------------------------------------------------
   nml%flux_swpf  = flux_swpf  
   nml%flux_Qmin  = flux_Qmin  
   nml%flux_Qacc  = flux_Qacc  
   nml%flux_Qacc0 = flux_Qacc0 

end subroutine dice_nml_readNml

!===============================================================================
!===============================================================================

end module dice_nml

