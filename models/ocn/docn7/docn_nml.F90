!===============================================================================
! SVN: $Id: docn_nml.F90 9781 2008-05-15 02:04:24Z tcraig $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/docn7/trunk_tags/docn7_090907/docn_nml.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: docn_nml -- defines and reads model-specific namelist variables
!
! !DESCRIPTION:
!   Defines and reads model-specific namelist variables
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

module docn_nml 

   use shr_sys_mod    ! shared system calls
   use shr_file_mod   ! file utility functions

   use dshr_kind      ! kinds for strong typing

   implicit none

   private ! except

! !PUBLIC TYPES:

   public :: docn_nml_nmlType    ! model-specific namelist variables

   type docn_nml_nmlType              ! docn specific nml variables
      character(CL) :: unused         ! to avoid errors wrt empty nml
   end type docn_nml_nmlType

! !PUBLIC MEMBER FUNCTIONS:

   public :: docn_nml_readNml    ! read in model-specific nml variables

! !PUBLIC DATA MEMBERS:

   ! none

!EOP

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: docn_nml_readNml -- reads model specific namelist variables
!
! !DESCRIPTION:
!     Reads  model specific namelist variables
!
! !REVISION HISTORY:
!    2005-Nov-21 - B. Kauffman, first version, adapted from docn7 code
!
! !INTERFACE: ------------------------------------------------------------------

subroutine docn_nml_readNml(nml,file,rc,luni,llev)

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   type(docn_nml_nmlType),intent(out) :: nml  ! namelist data data-type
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
   character(CL) :: unused          ! to avoid errors wrt empty nml

   !----- define namelist -----
   namelist / docn_nml / &
        unused

   !----- formats -----
   character(*),parameter :: subName = "('docn_nml_readNml') " 
   character(*),parameter :: F00 = "('(docn_nml_readNml) ',8a)" 
   character(*),parameter :: F01 = "('(docn_nml_readNml) ',a,i6,a)" 
   character(*),parameter :: F90 = "('(docn_nml_readNml) ',58('-'))"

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
   unused = "to avoid errors wrt empty nml "

   !----------------------------------------------------------------------------
   ! document defalut namelist values
   !----------------------------------------------------------------------------
   if (mylev > 0) then
      write(myunit,F90)
      write(myunit,F00) "Namelist values BEFORE reading namelist file (default values)..."
      write(myunit,docn_nml)
      write(myunit,F90)
   endif

   !----------------------------------------------------------------------------
   ! read input namelist
   !----------------------------------------------------------------------------
   if (mylev > 0) write(myunit,F00) 'reading input namelist file: ',trim(file)
   nUnit = shr_file_getUnit() ! get unused unit number
   open (nUnit,file=trim(file),status="old",action="read")
   read (nUnit,nml=docn_nml,iostat=rCode)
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
      write(myunit,docn_nml)
      write(myunit,F90)
   endif

   !----------------------------------------------------------------------------
   ! copy temporary/local namelist vars into data structure
   !----------------------------------------------------------------------------
   nml%unused = unused

end subroutine docn_nml_readNml

!===============================================================================

end module docn_nml

