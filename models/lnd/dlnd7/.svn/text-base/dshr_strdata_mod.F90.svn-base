!===============================================================================
! SVN: $Id: dshr_strdata.F90 11584 2008-09-08 03:16:24Z mvertens $
! SVN: $HeadURL: https://svn-ccsm-models.cgd.ucar.edu/dlnd7/trunk_tags/dlnd7_090320/dshr_strdata.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dshr_strdata_mod -- holds data and methods to advance data models
!
! !DESCRIPTION:
!    holds data and methods to advance data models
!
! !REVISION HISTORY:
!    2009-Apr-15 - T. Craig initial version
!
! !INTERFACE: ------------------------------------------------------------------

module dshr_strdata_mod

   use shr_kind_mod     , only: IN=>SHR_KIND_IN, R8=>SHR_KIND_R8, &
                                CS=>SHR_KIND_CS, CL=>SHR_KIND_CL, &
                                CX=>SHR_KIND_CX
   use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
   use shr_mpi_mod, only : shr_mpi_bcast
   use shr_file_mod, only : shr_file_getunit, shr_file_freeunit
   use shr_stream_mod  ! stream data type and methods
   use shr_string_mod
   use shr_map_mod

   use dshr_bundle     ! bundle data
   use dshr_domain     ! domain data
   use dshr_datain     ! data read
   use dshr_tinterp    ! time interpolation
   use dshr_map        ! mapping

   implicit none

   private

! !PUBLIC TYPES:

   public dshr_strdata_type

! !PUBLIC MEMBER FUNCTIONS:

   public dshr_strdata_readnml
   public dshr_strdata_bcastnml
   public dshr_strdata_print
   public dshr_strdata_init
   public dshr_strdata_advance
   public dshr_strdata_clean
   public dshr_strdata_setlogunit

! !PUBLIC DATA MEMBERS:


! !PRIVATE:

  integer(IN),parameter :: nStrMax = 30
  integer(IN),parameter :: nVecMax = 30
  character(len=*),public,parameter :: dshr_strdata_nullstr = 'null'
  integer(IN) :: logunit = 6

  type dshr_strdata_type
    ! --- set by input ---
    character(CL) :: dataMode          ! flags physics options wrt input data
    character(CL) :: domainFile        ! file   containing domain info
    character(CL) :: streams (nStrMax) ! stream description file names
    character(CL) :: vectors (nVecMax) ! define vectors to vector map
    character(CL) :: fillalgo(nStrMax) ! fill algorithm
    character(CL) :: fillmask(nStrMax) ! fill mask
    character(CL) :: mapalgo (nStrMax) ! scalar map algorithm
    character(CL) :: mapmask (nStrMax) ! scalar map mask
    character(CL) :: tintalgo(nStrMax) ! time interpolation algorithm
    ! --- internal ---
    integer(IN)   :: nstreams          ! number of streams
    integer(IN)   :: nvectors          ! number of vectors
    type(dshr_domain_domainType)   :: domain
    integer(IN)                    :: nxg
    integer(IN)                    :: nyg
    type(shr_stream_streamType)    :: stream(nStrMax)
    type(dshr_domain_domainType)   :: strdom(nStrMax)
    integer(IN)                    :: strnxg(nStrMax)
    integer(IN)                    :: strnyg(nStrMax)
    logical                        :: dofill(nStrMax)
    type(dshr_map_mapType)         :: mapf  (nStrMax)
    logical                        :: domaps(nStrMax)
    type(dshr_map_mapType)         :: maps  (nStrMax)
    type(dshr_bundle_bundleType)   :: bunRLB(nStrMax)
    type(dshr_bundle_bundleType)   :: bunRUB(nStrMax)
    type(dshr_bundle_bundleType)   :: bunFLB(nStrMax)
    type(dshr_bundle_bundleType)   :: bunFUB(nStrMax)
    type(dshr_bundle_bundleType)   :: bunFIN(nStrMax)
    integer(IN)                    :: ustrm (nVecMax)
    integer(IN)                    :: vstrm (nVecMax)
  end type

!===============================================================================
  contains
!===============================================================================
  subroutine dshr_strdata_init(SDAT,mpicom,name)

  implicit none

  type(dshr_strdata_type),intent(inout) :: SDAT
  integer(IN)            ,intent(in)    :: mpicom
  character(len=*)       ,intent(in),optional :: name

  integer(IN) :: n,m,k         ! generic index
  integer(IN) :: nu,nv         ! u,v index
  integer(IN) :: my_task,npes  ! my task, total pes
  integer(IN),parameter :: master_task = 0
  character(CS) :: lname       ! local name
  character(CL) :: filePath    ! generic file path
  character(CL) :: fileName    ! generic file name
  character(CS) :: timeName    ! domain file: time variable name
  character(CS) ::  lonName    ! domain file: lon  variable name
  character(CS) ::  latName    ! domain file: lat  variable name
  character(CS) :: maskName    ! domain file: mask variable name
  character(CS) :: areaName    ! domain file: area variable name
  character(CS) :: uname       ! u vector field name
  character(CS) :: vname       ! v vector field name
  character(CX) :: fldList     ! list of fields in bundle
  integer(IN)   :: yearFirst   ! first year to use in data stream
  integer(IN)   :: yearLast    ! last  year to use in data stream
  integer(IN)   :: yearAlign   ! data year that aligns with yearFirst
  integer :: ierr

  character(len=*),parameter :: subname = "(dshr_strdata_init) "

  !----------------------------

  lname = ""
  if (present(name)) then
     lname = "_"//trim(name)
  endif

  call MPI_COMM_SIZE(mpicom,npes,ierr)
  call MPI_COMM_RANK(mpicom,my_task,ierr)

  if (my_task == master_task) then

     ! --- initialize streams and stream domains ---

     do n = 1,SDAT%nstreams
        call shr_stream_parseInput(SDAT%streams(n),fileName,yearAlign,yearFirst,yearLast)
        call shr_stream_init(SDAT%stream(n),fileName,yearFirst,yearLast,yearAlign)
        call shr_stream_getDomainInfo(SDAT%stream(n),filePath,fileName,timeName,lonName, &
             latName,maskName,areaName)
        call shr_stream_getFile(filePath,fileName)
        call dshr_domain_readData(SDAT%strdom(n),'strdom'//trim(lname), &
             fileName,lonName,latName,maskName,areaName)
        call dshr_domain_getdims(SDAT%strdom(n),SDAT%strnxg(n),SDAT%strnyg(n))
     enddo

     ! --- initialize general domain ---

     if (trim(SDAT%domainfile) == trim(dshr_strdata_nullstr)) then
        if (SDAT%nstreams > 0) then
           call shr_stream_getDomainInfo(SDAT%stream(1),filePath,fileName,timeName,lonName, &
                   latName,maskName,areaName)
           call shr_stream_getFile(filePath,fileName)
           call dshr_domain_readData(SDAT%domain,'domain_main'//trim(lname), &
                fileName,lonName,latName,maskName,areaName)
        endif
     else
        call dshr_domain_readData(SDAT%domain,'domain_main'//trim(lname), &
             SDAT%domainfile,readFrac=.true.)
     endif
     call dshr_domain_getdims(SDAT%domain,SDAT%nxg,SDAT%nyg)

     do n = 1,SDAT%nstreams

        !--- initialize fill mapping ---

        if (dshr_domain_compare(SDAT%domain,SDAT%strdom(n),dshr_domain_compareMaskSubset)) then
           SDAT%dofill(n) = .false.
        else
           SDAT%dofill(n) = .true.
           if (dshr_map_checkFilled(SDAT%mapf(n))) call dshr_map_clean(SDAT%mapf(n))
           call dshr_map_mapSet(SDAT%mapf(n),SDAT%strdom(n),name='mapFill', &
                type='fill',algo=trim(SDAT%fillalgo(n)),mask=trim(SDAT%fillmask(n)))
        endif

        !--- initialize scalar mapping ---

        if (dshr_domain_compare(SDAT%domain,SDAT%strdom(n),dshr_domain_compareXYabs,0.01_r8)) then
           SDAT%domaps(n) = .false.
        else
           SDAT%domaps(n) = .true.
           if (dshr_map_checkFilled(SDAT%maps(n))) call dshr_map_clean(SDAT%maps(n))
           call dshr_map_mapSet(SDAT%maps(n),SDAT%strdom(n),SDAT%domain,name='mapScalar', &
                type='remap',algo=trim(SDAT%mapalgo(n)),mask=trim(SDAT%mapmask(n)),vect='scalar')
        endif

        !--- initialize bundles ---

        call shr_stream_getModelFieldList(SDAT%stream(n),fldList)
        call dshr_bundle_create(SDAT%bunRLB(n),SDAT%strdom(n),'bunRLB'//trim(lname),fldList)
        call dshr_bundle_create(SDAT%bunRUB(n),SDAT%strdom(n),'bunRUB'//trim(lname),fldList)
        if (SDAT%domaps(n)) then
           call dshr_bundle_create(SDAT%bunFLB(n),SDAT%domain,'bunFLB'//trim(lname),fldList)
           call dshr_bundle_create(SDAT%bunFUB(n),SDAT%domain,'bunFUB'//trim(lname),fldList)
        endif
        call dshr_bundle_create(SDAT%bunFIN(n),SDAT%domain   ,'bunFIN'//trim(lname),fldList)
     enddo

     ! --- check vectors and compute ustrm,vstrm ---

     do m = 1,SDAT%nvectors
        if (.not. shr_string_listIsValid(SDAT%vectors(m))) then
           write(logunit,*) trim(subname),' vec fldlist invalid m=',m,trim(SDAT%vectors(m))
           call shr_sys_abort(subname//': vec fldlist invalid:'//trim(SDAT%vectors(m)))
        endif
        if (shr_string_listGetNum(SDAT%vectors(m)) /= 2) then
           write(logunit,*) trim(subname),' vec fldlist ne 2 m=',m,trim(SDAT%vectors(m))
           call shr_sys_abort(subname//': vec fldlist ne 2:'//trim(SDAT%vectors(m)))
        endif
        call shr_string_listGetName(fldList,1,uname)
        call shr_string_listGetName(fldList,2,vname)
        nu = 0
        nv = 0
        do n = 1,SDAT%nstreams
           call dshr_bundle_getFieldIndex(SDAT%bunRLB(n),uname,k)
           if (k > 0) nu = n
           call dshr_bundle_getFieldIndex(SDAT%bunRLB(n),vname,k)
           if (k > 0) nv = n
        enddo
        if (nu == 0  .or. nv == 0) then
           write(logunit,*) trim(subname),' vec flds not found  m=',m,trim(SDAT%vectors(m))
           call shr_sys_abort(subname//': vec flds not found:'//trim(SDAT%vectors(m)))
        endif
        if (nu /= nv) then
           if ((.not. dshr_domain_compare(SDAT%strdom(nu),SDAT%strdom(nv), &
                                          dshr_domain_compareXYabs,0.01_R8)) .or. &
               (.not. dshr_domain_compare(SDAT%strdom(nu),SDAT%strdom(nv), &
                                          dshr_domain_compareMaskZeros))) then
              write(logunit,*) trim(subname),' vec fld doms not same m=',m,trim(SDAT%vectors(m))
              call shr_sys_abort(subname//': vec fld doms not same:'//trim(SDAT%vectors(m)))
           endif
        endif
        SDAT%ustrm(m) = nu
        SDAT%vstrm(m) = nv
     enddo

  endif

  call shr_mpi_bcast(SDAT%nxg       ,mpicom,'nxg')
  call shr_mpi_bcast(SDAT%nyg       ,mpicom,'nyg')
  call shr_mpi_bcast(SDAT%strnxg    ,mpicom,'strnxg')
  call shr_mpi_bcast(SDAT%strnyg    ,mpicom,'strnyg')

  end subroutine dshr_strdata_init

!===============================================================================

  subroutine dshr_strdata_advance(SDAT,ymd,tod,mpicom)

  implicit none

  type(dshr_strdata_type),intent(inout) :: SDAT
  integer(IN),intent(in) :: ymd
  integer(IN),intent(in) :: tod
  integer(IN),intent(in) :: mpicom

  integer(IN) :: n,m             ! generic index
  integer(IN) :: my_task,npes
  integer(IN),parameter :: master_task = 0
  logical :: mssrmlf
  logical,allocatable :: newData(:)
  integer(IN) :: ierr
  integer(IN) :: bDate,bSec
  type(dshr_bundle_bundletype) :: bunvecR,bunvecF
  integer(IN) :: nu,nv

  character(len=*),parameter :: subname = "(dshr_strdata_advance) "

  !--------------------

  call MPI_COMM_SIZE(mpicom,npes,ierr)
  call MPI_COMM_RANK(mpicom,my_task,ierr)

  mssrmlf = .false.

  if (my_task == master_task .and. SDAT%nstreams > 0) then
     allocate(newData(SDAT%nstreams))
     do n = 1,SDAT%nstreams

        call dshr_bundle_putDate(SDAT%bunFIN(n),ymd,tod)
        call dshr_dataIn_readLBUB(SDAT%stream(n),ymd,tod,SDAT%bunRLB(n),SDAT%bunRUB(n),newData(n),mssrmlf)

        if (newData(n)) then
           if (SDAT%doFill(n)) then
              call dshr_map_mapData(SDAT%bunRLB(n),SDAT%bunRLB(n),SDAT%mapf(n))
              call dshr_map_mapData(SDAT%bunRUB(n),SDAT%bunRUB(n),SDAT%mapf(n))
           endif
           if (SDAT%domaps(n)) then
              call dshr_map_mapData(SDAT%bunRLB(n),SDAT%bunFLB(n),SDAT%maps(n))
              call dshr_map_mapData(SDAT%bunRUB(n),SDAT%bunFUB(n),SDAT%maps(n))
           end if
        endif
     enddo
     do m = 1,SDAT%nvectors
        nu = SDAT%ustrm(m)
        nv = SDAT%vstrm(m)
        if ((SDAT%domaps(nu) .or. SDAT%domaps(nv)) .and. &
            (newdata(nu) .or. newdata(nv))) then

           !--- initialize temporary vector bundles and set map to vector ---
           call dshr_map_put(SDAT%maps(nu),shr_map_fs_vect,shr_map_fs_vector)
           call dshr_bundle_create(bunvecR,SDAT%strdom(nu),'bunvecR',SDAT%vectors(m))
           call dshr_bundle_create(bunvecF,SDAT%domain    ,'bunvecF',SDAT%vectors(m))

           !--- copy bunRLB fields into bunvecR for LB ---
           call dshr_bundle_copyFields(SDAT%bunRLB(nu),bunvecR)
           call dshr_bundle_getDate(SDAT%bunRLB(nu),bDate,bSec)
           call dshr_bundle_putDate(bunvecR,bDate,bSec)
           if (nv /= nu) call dshr_bundle_copyFields(SDAT%bunRLB(nv),bunvecR)

           !--- map bunvecR to bunvecF for LB ---
           call dshr_map_mapData(bunvecR,bunvecF,SDAT%maps(nu))

           !--- copy bunvecF LB fields to bunFLB ---
           call dshr_bundle_copyFields(bunvecF,SDAT%bunFLB(nu))
           call dshr_bundle_getDate(bunvecF,bDate,bSec)
           call dshr_bundle_putDate(SDAT%bunFLB(nu),bDate,bSec)
           if (nv /= nu) call dshr_bundle_copyFields(bunvecF,SDAT%bunFLB(nv))

           !--- copy bunRUB fields into bunvecR for UB ---
           call dshr_bundle_copyFields(SDAT%bunRUB(nu),bunvecR)
           call dshr_bundle_getDate(SDAT%bunRUB(nu),bDate,bSec)
           call dshr_bundle_putDate(bunvecR,bDate,bSec)
           if (nv /= nu) call dshr_bundle_copyFields(SDAT%bunRUB(nv),bunvecR)

           !--- map bunvecR to bunvecF for UB ---
           call dshr_map_mapData(bunvecR,bunvecF,SDAT%maps(nu))

           !--- copy bunvecF UB fields to bunFUB ---
           call dshr_bundle_copyFields(bunvecF,SDAT%bunFUB(nu))
           call dshr_bundle_getDate(bunvecF,bDate,bSec)
           call dshr_bundle_putDate(SDAT%bunFUB(nu),bDate,bSec)
           if (nv /= nu) call dshr_bundle_copyFields(bunvecF,SDAT%bunFUB(nv))

           !--- clean temporary vector bundles and reset map to scalar ---
           call dshr_bundle_clean(bunvecR)
           call dshr_bundle_clean(bunvecF)
           call dshr_map_put(SDAT%maps(nu),shr_map_fs_vect,shr_map_fs_scalar)
        endif
        
     enddo

     do n = 1,SDAT%nstreams
        if (trim(SDAT%tintalgo(n)) /= trim(dshr_strdata_nullstr)) then
           if (SDAT%domaps(n)) then
              call dshr_tInterp_data(SDAT%bunFLB(n),SDAT%bunFUB(n),SDAT%bunFIN(n),algo=trim(SDAT%tintalgo(n)))
           else
              call dshr_tInterp_data(SDAT%bunRLB(n),SDAT%bunRUB(n),SDAT%bunFIN(n),algo=trim(SDAT%tintalgo(n)))
           endif
        else
           call dshr_bundle_zero(SDAT%bunFIN(n))
        endif
     enddo

     deallocate(newData)

  endif
  
  end subroutine dshr_strdata_advance

!===============================================================================
  subroutine dshr_strdata_clean(SDAT)

  implicit none

  type(dshr_strdata_type),intent(inout) :: SDAT

  integer(IN) :: n

  ! ----------

  if (dshr_domain_checkInit(SDAT%domain)) call dshr_domain_clean(SDAT%domain)
  do n = 1,nStrMax
     ! need clean SDAT%stream(n) method
     if (dshr_bundle_checkInit(SDAT%bunRLB(n))) call dshr_bundle_clean(SDAT%bunRLB(n))
     if (dshr_bundle_checkInit(SDAT%bunRUB(n))) call dshr_bundle_clean(SDAT%bunRUB(n))
     if (dshr_bundle_checkInit(SDAT%bunFLB(n))) call dshr_bundle_clean(SDAT%bunFLB(n))
     if (dshr_bundle_checkInit(SDAT%bunFUB(n))) call dshr_bundle_clean(SDAT%bunFUB(n))
     if (dshr_bundle_checkInit(SDAT%bunFIN(n))) call dshr_bundle_clean(SDAT%bunFIN(n))
     if (dshr_domain_checkInit(SDAT%strdom(n))) call dshr_domain_clean(SDAT%strdom(n))
     if (dshr_map_checkInit(SDAT%mapf(n))) call dshr_map_clean(SDAT%mapf(n))
     if (dshr_map_checkInit(SDAT%maps(n))) call dshr_map_clean(SDAT%maps(n))
  enddo

  SDAT%nxg = 0
  SDAT%nyg = 0
  SDAT%strnxg = 0
  SDAT%strnyg = 0

  SDAT%nstreams = 0
  SDAT%nvectors = 0
  SDAT%ustrm = 0
  SDAT%vstrm = 0

  SDAT%dofill = .false.
  SDAT%domaps = .false.

  end subroutine dshr_strdata_clean

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_strdata_readnml -- read control strdata
!
! !DESCRIPTION:
!     Reads strdata common to all data models
!
! !REVISION HISTORY:
!     2004-Dec-15 - J. Schramm - first version
!     2009-Apr-16 - T. Craig - add minimal parallel support
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_strdata_readnml(SDAT,file,rc,mpicom)

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   type(dshr_strdata_type),intent(inout):: SDAT  ! strdata data data-type
   character(*)           ,intent(in)   :: file ! file to read strdata from
   integer(IN),optional   ,intent(out)  :: rc   ! return code
   integer(IN),optional   ,intent(in)   :: mpicom ! mpi comm

!EOP 

   integer(IN)    :: rCode         ! return code
   integer(IN)    :: nUnit         ! fortran i/o unit number
   integer(IN)    :: n             ! generic loop index
   integer(IN)    :: my_task       ! my task number, 0 is default
   integer(IN)    :: master_task   ! master task number, 0 is default

   !----- temporary/local namelist vars to read int -----
   character(CL) :: dataMode          ! flags physics options wrt input data
   character(CL) :: domainFile        ! file   containing domain info
   character(CL) :: streams(nStrMax)  ! stream description file names
   character(CL) :: vectors(nVecMax)  ! define vectors to vector map
   character(CL) :: fillalgo(nStrMax) ! fill algorithm
   character(CL) :: fillmask(nStrMax) ! fill mask
   character(CL) :: mapalgo(nStrMax)  ! scalar map algorithm
   character(CL) :: mapmask(nStrMax)  ! scalar map mask
   character(CL) :: tintalgo(nStrMax) ! time interpolation algorithm

   !----- define namelist -----
   namelist / dshr_strdata_nml / &
        dataMode        &
      , domainFile      &
      , streams         &
      , vectors         &
      , fillalgo        &
      , fillmask        &
      , mapalgo         &
      , mapmask         &
      , tintalgo

   !----- formats -----
   character(*),parameter :: subName = "(dshr_strdata_readnml) " 
   character(*),parameter ::   F00 = "('(dshr_strdata_readnml) ',8a)" 
   character(*),parameter ::   F01 = "('(dshr_strdata_readnml) ',a,i6,a)" 
   character(*),parameter ::   F02 = "('(dshr_strdata_readnml) ',a,es13.6)" 
   character(*),parameter ::   F03 = "('(dshr_strdata_readnml) ',a,l6)" 
   character(*),parameter ::   F04 = "('(dshr_strdata_readnml) ',a,i2,a,a)" 
   character(*),parameter ::   F20 = "('(dshr_strdata_readnml) ',a,i6,a)" 
   character(*),parameter ::   F90 = "('(dshr_strdata_readnml) ',58('-'))"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(rc)) rc = 0

   my_task = 0
   master_task = 0
   if (present(mpicom)) then
      call MPI_COMM_RANK(mpicom,my_task,rCode)
   endif

!--master--task--
   if (my_task == master_task) then

   !----------------------------------------------------------------------------
   ! set default values for namelist vars
   !----------------------------------------------------------------------------
   dataMode    = 'COPYALL'        
   domainFile  = dshr_strdata_nullstr        
   streams(:)  = dshr_strdata_nullstr
   vectors(:)  = dshr_strdata_nullstr
   fillalgo(:) = 'nn'
   fillmask(:) = 'nomask'
   mapalgo(:)  = 'bilinear'
   mapmask(:)  = 'dstmask'
   tintalgo(:) = 'linear'

   !----------------------------------------------------------------------------
   ! read input namelist
   !----------------------------------------------------------------------------
   write(logunit,F00) 'reading input namelist file: ',trim(file)
   nUnit = shr_file_getUnit() ! get unused fortran i/o unit number
   open (nUnit,file=trim(file),status="old",action="read")
   read (nUnit,nml=dshr_strdata_nml,iostat=rCode)
   close(nUnit)
   call shr_file_freeUnit(nUnit)
   if (rCode > 0) then
      write(logunit,F01) 'ERROR: reading input namelist, '//trim(file)//' iostat=',rCode
      call shr_sys_abort(subName//": namelist read error "//trim(file))
   end if

   !----------------------------------------------------------------------------
   ! copy temporary/local namelist vars into data structure
   !----------------------------------------------------------------------------
   SDAT%dataMode    = dataMode  
   SDAT%domainFile  = domainFile
   SDAT%streams(:)  = streams(:)    
   SDAT%vectors(:)  = vectors(:)    
   SDAT%fillalgo(:) = fillalgo(:)    
   SDAT%fillmask(:) = fillmask(:)    
   SDAT%mapalgo(:)  = mapalgo(:)    
   SDAT%mapmask(:)  = mapmask(:)    
   SDAT%tintalgo(:) = tintalgo(:)    
   SDAT%nstreams = 0
   do n=1,nStrMax
      if (trim(streams(n)) /= dshr_strdata_nullstr) SDAT%nstreams = n
   end do
   SDAT%nvectors = 0
   do n=1,nVecMax
      if (trim(vectors(n)) /= dshr_strdata_nullstr) SDAT%nvectors = n
   end do

   call dshr_strdata_print(SDAT,trim(file)//' NML_ONLY')

   endif   ! master_task
!--master--task--

   if (present(mpicom)) then
      call dshr_strdata_bcastnml(SDAT,mpicom)
   endif

end subroutine dshr_strdata_readnml

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_strdata_print -- read control strdata
!
! !DESCRIPTION:
!     Reads strdata common to all data models
!
! !REVISION HISTORY:
!     2004-Dec-15 - J. Schramm - first version
!     2009-Apr-16 - T. Craig - add minimal parallel support
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_strdata_print(SDAT,name)

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   type(dshr_strdata_type)  ,intent(in) :: SDAT  ! strdata data data-type
   character(len=*),optional,intent(in) :: name  ! just a name for tracking

!EOP 

   integer(IN)   :: n
   character(CL) :: lname

   !----- formats -----
   character(*),parameter :: subName = "(dshr_strdata_print) " 
   character(*),parameter ::   F00 = "('(dshr_strdata_print) ',8a)" 
   character(*),parameter ::   F01 = "('(dshr_strdata_print) ',a,i6,a)" 
   character(*),parameter ::   F02 = "('(dshr_strdata_print) ',a,es13.6)" 
   character(*),parameter ::   F03 = "('(dshr_strdata_print) ',a,l6)" 
   character(*),parameter ::   F04 = "('(dshr_strdata_print) ',a,i2,a,a)" 
   character(*),parameter ::   F05 = "('(dshr_strdata_print) ',a,i2,a,i6)" 
   character(*),parameter ::   F06 = "('(dshr_strdata_print) ',a,i2,a,l2)" 
   character(*),parameter ::   F20 = "('(dshr_strdata_print) ',a,i6,a)" 
   character(*),parameter ::   F90 = "('(dshr_strdata_print) ',58('-'))"

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lname = 'unknown'
   if (present(name)) then
      lname = trim(name)
   endif
   !----------------------------------------------------------------------------
   ! document datatype settings
   !----------------------------------------------------------------------------
   write(logunit,F90)
   write(logunit,F00) "name        = ",trim(lname)
   write(logunit,F00) "dataMode    = ",trim(SDAT%dataMode)
   write(logunit,F00) "domainFile  = ",trim(SDAT%domainFile)
   write(logunit,F01) "nxg         = ",SDAT%nxg
   write(logunit,F01) "nyg         = ",SDAT%nyg
   write(logunit,F01) "nstreams    = ",SDAT%nstreams
   do n=1, SDAT%nstreams
     write(logunit,F04) "  streams (",n,") = ",trim(SDAT%streams(n))
     write(logunit,F05) "  strnxg  (",n,") = ",SDAT%strnxg(n)
     write(logunit,F05) "  strnyg  (",n,") = ",SDAT%strnyg(n)
     write(logunit,F06) "  dofill  (",n,") = ",SDAT%dofill(n)
     write(logunit,F04) "  fillalgo(",n,") = ",trim(SDAT%fillalgo(n))
     write(logunit,F04) "  fillmask(",n,") = ",trim(SDAT%fillmask(n))
     write(logunit,F06) "  domaps  (",n,") = ",SDAT%domaps(n)
     write(logunit,F04) "  mapalgo (",n,") = ",trim(SDAT%mapalgo(n))
     write(logunit,F04) "  mapmask (",n,") = ",trim(SDAT%mapmask(n))
     write(logunit,F04) "  tintalgo(",n,") = ",trim(SDAT%tintalgo(n))
   end do
   write(logunit,F01) "nvectors    = ",SDAT%nvectors
   do n=1, SDAT%nvectors
     write(logunit,F04) "  vectors (",n,") = ",trim(SDAT%vectors(n))
   end do
   write(logunit,F90)
   call shr_sys_flush(logunit)

end subroutine dshr_strdata_print

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_strdata_bcastnml -- broadcast control strdata
!
! !DESCRIPTION:
!     Broadcast strdata
!
! !REVISION HISTORY:
!     2009-Apr-16 - T. Craig - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_strdata_bcastnml(SDAT,mpicom,rc)

   use shr_mpi_mod, only : shr_mpi_bcast

   implicit none

! !INPUT/OUTPUT PARAMETERS: 

   type(dshr_strdata_type),intent(inout) :: SDAT  ! strdata data data-type
   integer(IN)           ,intent(in)  :: mpicom ! mpi communicator
   integer(IN),optional  ,intent(out) :: rc   ! return code

!EOP 

!  local: 

   integer(IN) :: lrc
   character(*),parameter :: subName = "(dshr_strdata_bcastnml) " 

   !------------------------------------------

   lrc = 0

   call shr_mpi_bcast(SDAT%dataMode  ,mpicom,'dataMode')
   call shr_mpi_bcast(SDAT%domainFile,mpicom,'domainFile')
   call shr_mpi_bcast(SDAT%nstreams  ,mpicom,'nstreams')
   call shr_mpi_bcast(SDAT%nvectors  ,mpicom,'nvectors')
   call shr_mpi_bcast(SDAT%streams   ,mpicom,'streams')
   call shr_mpi_bcast(SDAT%vectors   ,mpicom,'vectors')
   call shr_mpi_bcast(SDAT%fillalgo  ,mpicom,'fillalgo')
   call shr_mpi_bcast(SDAT%fillmask  ,mpicom,'fillmask')
   call shr_mpi_bcast(SDAT%mapalgo   ,mpicom,'mapalgo')
   call shr_mpi_bcast(SDAT%mapmask   ,mpicom,'mapmask')
   call shr_mpi_bcast(SDAT%tintalgo  ,mpicom,'tintalgo')

   if (present(rc)) then
      rc = lrc
   endif

end subroutine dshr_strdata_bcastnml

!===============================================================================
!===============================================================================

subroutine dshr_strdata_setlogunit(nu)

  integer(IN),intent(in) :: nu

  logunit = nu

end subroutine dshr_strdata_setlogunit

!===============================================================================
!===============================================================================

end module dshr_strdata_mod

