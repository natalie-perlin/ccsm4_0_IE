module lnd_comp_mct

! !USES:

  use shr_sys_mod
  use shr_kind_mod     , only: IN=>SHR_KIND_IN, R8=>SHR_KIND_R8, &
                               CS=>SHR_KIND_CS, CL=>SHR_KIND_CL
  use shr_file_mod     , only: shr_file_getunit, shr_file_getlogunit, shr_file_getloglevel, &
                               shr_file_setlogunit, shr_file_setloglevel, shr_file_setio, &
                               shr_file_freeunit
  use shr_mpi_mod      , only: shr_mpi_bcast
  use mct_mod
  use esmf_mod
  use perf_mod

  use dshr_strdata_mod

!  use dshr_domain
!  use dshr_datain
!  use dshr_tinterp

  use seq_flds_mod
  use seq_cdata_mod
  use seq_infodata_mod
  use seq_timemgr_mod
  use seq_flds_indices , only: nflds_l2x, &
                               nflds_x2l, & 
                               nflds_r2x, &
                               nflds_x2s, & 
                               nflds_s2x 
  use seq_flds_mod     , only: seq_flds_l2x_fields, &
                               seq_flds_x2l_fields, &
                               seq_flds_r2x_fields, &
                               seq_flds_x2s_fields, &
                               seq_flds_s2x_fields
!
! !PUBLIC TYPES:
  implicit none
  private ! except

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: lnd_init_mct
  public :: lnd_run_mct
  public :: lnd_final_mct

!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

  !--- other ---
  character(CS) :: myModelName = 'lnd'   ! user defined model name
  integer(IN)   :: mpicom
  integer(IN)   :: my_task               ! my task in mpi communicator mpicom
  integer(IN)   :: npes                  ! total number of tasks
  integer(IN),parameter :: master_task=0 ! task number of master task
  integer(IN)   :: logunit               ! logging unit number

  character(CL) :: lnd_mode 
  character(CL) :: rof_mode 
  character(CL) :: sno_mode 
  integer(IN)   :: dbug = 0             ! debug level (higher is more)
  
  type(dshr_strdata_type),save :: ROF
  type(dshr_strdata_type),save :: LND
  type(dshr_strdata_type),save :: SNO

!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
CONTAINS
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: lnd_init_mct
!
! !DESCRIPTION:
!     initialize data lnd model
!
! !REVISION HISTORY:
!
! !INTERFACE: ------------------------------------------------------------------

  subroutine lnd_init_mct( EClock, cdata_l, x2l, l2x, cdata_r, r2x, &
                                   cdata_s, x2s, s2x, NLFilename )

! !INPUT/OUTPUT PARAMETERS:

    type(ESMF_Clock)            , intent(in)    :: EClock
    type(seq_cdata)             , intent(inout) :: cdata_l
    type(mct_aVect)             , intent(inout) :: x2l, l2x
    type(seq_cdata)             , intent(inout) :: cdata_r
    type(mct_aVect)             , intent(inout) ::      r2x
    type(seq_cdata)             , intent(inout) :: cdata_s
    type(mct_aVect)             , intent(inout) :: x2s, s2x
    character(len=*), optional  , intent(in)    :: NLFilename ! Namelist filename

!EOP

    !--- local variables ---
    integer(IN)   :: n,k         ! generic counters
    integer(IN)   :: ierr        ! error code
    integer(IN)   :: COMPID      ! comp id
    integer(IN)   :: gsize       ! global size
    integer(IN)   :: lsize_l, lsize_r, lsize_s  ! local size
    integer(IN)   :: shrlogunit, shrloglev ! original log unit and level
    integer(IN)   :: nunit       ! unit number
    logical       :: lnd_present    ! flag
    logical       :: lnd_prognostic ! flag
    logical       :: rof_present    ! flag
    logical       :: sno_present    ! flag
    logical       :: sno_prognostic ! flag

    type(seq_infodata_type), pointer :: infodata
    type(mct_gsMap)        , pointer :: gsMap_l
    type(mct_gGrid)        , pointer :: dom_l
    type(mct_gsMap)        , pointer :: gsMap_r
    type(mct_gGrid)        , pointer :: dom_r
    type(mct_gsMap)        , pointer :: gsMap_s
    type(mct_gGrid)        , pointer :: dom_s

    character(CL) :: filePath    ! generic file path
    character(CL) :: fileName    ! generic file name
    character(CS) :: timeName    ! domain file: time variable name
    character(CS) ::  lonName    ! domain file: lon  variable name
    character(CS) ::  latName    ! domain file: lat  variable name
    character(CS) :: maskName    ! domain file: mask variable name
    character(CS) :: areaName    ! domain file: area variable name
    character(CX) :: fldList     ! list of fields in bundle

    integer(IN)   :: yearFirst   ! first year to use in data stream
    integer(IN)   :: yearLast    ! last  year to use in data stream
    integer(IN)   :: yearAlign   ! data year that aligns with yearFirst

    character(CL) :: lnd_in      ! dshr lnd namelist
    character(CL) :: rof_in      ! dshr rof namelist
    character(CL) :: sno_in      ! dshr sno namelist
    character(CL) :: decomp      ! decomp strategy

    !----- define namelist -----
    namelist / dlnd_nml / &
        lnd_in, rof_in, sno_in, decomp

    !--- formats ---
    character(*), parameter :: F00   = "('(lnd_init_mct) ',8a)"
    character(*), parameter :: F01   = "('(lnd_init_mct) ',a,5i8)"
    character(*), parameter :: F02   = "('(lnd_init_mct) ',a,4es13.6)"
    character(*), parameter :: F03   = "('(lnd_init_mct) ',a,i8,a)"
    character(*), parameter :: F90   = "('(lnd_init_mct) ',73('='))"
    character(*), parameter :: F91   = "('(lnd_init_mct) ',73('-'))"
    character(*), parameter :: subName = "(lnd_init_mct) "
!-------------------------------------------------------------------------------


    call t_startf('DLND_INIT')

    ! Set cdata pointers

    call seq_cdata_setptrs(cdata_l, ID=COMPID, mpicom=mpicom, &
         gsMap=gsMap_l, dom=dom_l, infodata=infodata)

    call seq_cdata_setptrs(cdata_r, &
         gsMap=gsMap_r, dom=dom_r)

    call seq_cdata_setptrs(cdata_s, &
         gsMap=gsMap_s, dom=dom_s)

    ! Determine communicator groups and sizes

    call mpi_comm_rank(mpicom, my_task, ierr)
    call mpi_comm_size(mpicom, npes, ierr)

    !--- open log file ---
    if (my_task == master_task) then
       logUnit = shr_file_getUnit()
       call shr_file_setIO('lnd_modelio.nml',logUnit)
    else
       logUnit = 6
    endif

    !----------------------------------------------------------------------------
    ! Reset shr logging to my log file
    !----------------------------------------------------------------------------
    call shr_file_getLogUnit (shrlogunit)
    call shr_file_getLogLevel(shrloglev)
    call shr_file_setLogUnit (logUnit)

    !----------------------------------------------------------------------------
    ! Set a Few Defaults
    !----------------------------------------------------------------------------

    lnd_present = .false.
    lnd_prognostic = .false.
    rof_present = .false.
    sno_present = .false.
    sno_prognostic = .false.

    !----------------------------------------------------------------------------
    ! Read dlnd_in
    !----------------------------------------------------------------------------

    call t_startf('dlnd_readnml')

    filename = "dlnd_in"
    lnd_in = "unset"
    rof_in = "unset"
    sno_in = "unset"
    decomp = "1d"
    if (my_task == master_task) then
       nunit = shr_file_getUnit() ! get unused unit number
       open (nunit,file=trim(filename),status="old",action="read")
       read (nunit,nml=dlnd_nml,iostat=ierr)
       close(nunit)
       call shr_file_freeUnit(nunit)
       if (ierr > 0) then
          write(logunit,F01) 'ERROR: reading input namelist, '//trim(filename)//' iostat=',ierr
          call shr_sys_abort(subName//': namelist read error '//trim(filename))
       end if
       write(logunit,F00)' lnd_in = ',trim(lnd_in)
       write(logunit,F00)' rof_in = ',trim(rof_in)
       write(logunit,F00)' sno_in = ',trim(sno_in)
       write(logunit,F00)' decomp = ',trim(decomp)
    endif
    call shr_mpi_bcast(lnd_in,mpicom,'lnd_in')
    call shr_mpi_bcast(rof_in,mpicom,'rof_in')
    call shr_mpi_bcast(sno_in,mpicom,'sno_in')
    call shr_mpi_bcast(decomp,mpicom,'decomp')

    !----------------------------------------------------------------------------
    ! Read dshr namelist
    !----------------------------------------------------------------------------

    call dshr_strdata_setlogunit(logunit)
    call dshr_strdata_readnml(LND,trim(lnd_in),mpicom=mpicom)
    call dshr_strdata_readnml(ROF,trim(rof_in),mpicom=mpicom)
    call dshr_strdata_readnml(SNO,trim(sno_in),mpicom=mpicom)

    !----------------------------------------------------------------------------
    ! Validate mode
    !----------------------------------------------------------------------------

    lnd_mode = trim(LND%dataMode)
    rof_mode = trim(ROF%dataMode)
    sno_mode = trim(SNO%dataMode)

    ! check that we know how to handle the mode

    if (trim(lnd_mode) == 'NULL' .or. &
        trim(lnd_mode) == 'CPLHIST') then
      if (my_task == master_task) &
         write(logunit,F00) ' lnd mode = ',trim(lnd_mode)
    else
      write(logunit,F00) ' ERROR illegal lnd mode = ',trim(lnd_mode)
      call shr_sys_abort()
    endif

    if (trim(rof_mode) == 'NULL' .or. &
        trim(rof_mode) == 'CPLHIST' .or. &
        trim(rof_mode) == 'RX1') then
      if (my_task == master_task) &
         write(logunit,F00) ' rof mode = ',trim(rof_mode)
    else
      write(logunit,F00) ' ERROR illegal rof mode = ',trim(rof_mode)
      call shr_sys_abort()
    endif

    if (trim(sno_mode) == 'NULL') then
      if (my_task == master_task) &
         write(logunit,F00) ' sno mode = ',trim(sno_mode)
    else
      write(logunit,F00) ' ERROR illegal sno mode = ',trim(sno_mode)
      call shr_sys_abort()
    endif

    call t_stopf('dlnd_readnml')

    !----------------------------------------------------------------------------
    ! Initialize datasets
    !----------------------------------------------------------------------------

    call t_startf('dshr_strdata_init')

    if (trim(lnd_mode) /= 'NULL') then
       lnd_present = .true.
       call dshr_strdata_init(LND,mpicom,name='lnd')
    endif

    if (trim(rof_mode) /= 'NULL') then
       rof_present = .true.
       call dshr_strdata_init(ROF,mpicom,name='rof')
    endif          

    if (trim(sno_mode) /= 'NULL') then
       sno_present = .true.
       call dshr_strdata_init(SNO,mpicom,name='sno')
    endif

    if (my_task == master_task) then
       call dshr_strdata_print(LND,'LND data')
       call dshr_strdata_print(ROF,'ROF data')
       call dshr_strdata_print(SNO,'SNO data')
    endif

    call t_stopf('dshr_strdata_init')

    !----------------------------------------------------------------------------
    ! Set flag to specify data components
    !----------------------------------------------------------------------------

    call seq_infodata_PutData(infodata, &
      lnd_present=lnd_present, lnd_prognostic=lnd_prognostic, &
      rof_present=rof_present, sno_present=sno_present, sno_prognostic=sno_prognostic, &
      lnd_nx=LND%nxg, lnd_ny=LND%nyg, rof_nx=ROF%nxg, rof_ny=ROF%nyg, &
      sno_nx=SNO%nxg, sno_ny=SNO%nyg)

    !----------------------------------------------------------------------------
    ! Initialize MCT global seg map, 1d decomp
    !----------------------------------------------------------------------------

    call t_startf('dlnd_initgsmaps')
    if (my_task == master_task) write(logunit,F00) ' initialize gsmaps'
    call shr_sys_flush(logunit)

    call gsmap_create(gsmap_l,LND%nxg,LND%nyg,compid,mpicom,decomp)
    call gsmap_create(gsmap_r,ROF%nxg,ROF%nyg,compid,mpicom,decomp)
    call gsmap_create(gsmap_s,SNO%nxg,SNO%nyg,compid,mpicom,decomp)
    lsize_l = mct_gsmap_lsize(gsmap_l,mpicom)
    lsize_r = mct_gsmap_lsize(gsmap_r,mpicom)
    lsize_s = mct_gsmap_lsize(gsmap_s,mpicom)

    call t_stopf('dlnd_initgsmaps')

    !----------------------------------------------------------------------------
    ! Initialize MCT domain
    !----------------------------------------------------------------------------

    call t_startf('dlnd_initmctdom')
    if (my_task == master_task) write(logunit,F00) 'copy domains'
    call shr_sys_flush(logunit)

    call domain_to_dom(LND%domain, gsMap_l, dom_l)
    call domain_to_dom(ROF%domain, gsMap_r, dom_r)
    call domain_to_dom(SNO%domain, gsMap_s, dom_s)

    call t_stopf('dlnd_initmctdom')

    !----------------------------------------------------------------------------
    ! Initialize MCT attribute vectors
    !----------------------------------------------------------------------------

    call t_startf('dlnd_initmctavs')
    if (my_task == master_task) write(logunit,F00) 'allocate AVs'
    call shr_sys_flush(logunit)

    call mct_aVect_init(l2x, rList=seq_flds_l2x_fields, lsize=lsize_l)
    call mct_aVect_zero(l2x)

    call mct_aVect_init(x2l, rList=seq_flds_x2l_fields, lsize=lsize_l)
    call mct_aVect_zero(x2l)

    call mct_aVect_init(r2x, rList=seq_flds_r2x_fields, lsize=lsize_r)
    call mct_aVect_zero(r2x)

    call mct_aVect_init(x2s, rList=seq_flds_x2s_fields, lsize=lsize_s)
    call mct_aVect_zero(x2s)

    call mct_aVect_init(s2x, rList=seq_flds_s2x_fields, lsize=lsize_s)
    call mct_aVect_zero(s2x)
    call t_stopf('dlnd_initmctavs')

    !----------------------------------------------------------------------------
    ! Reset shr logging to original values
    !----------------------------------------------------------------------------

    if (my_task == master_task) write(logunit,F00) 'lnd_init_mct done'
    call shr_sys_flush(logunit)

    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)
    call shr_sys_flush(logunit)

    call t_stopf('DLND_INIT')

end subroutine lnd_init_mct

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: lnd_run_mct
!
! !DESCRIPTION:
!     run method for dead lnd model
!
! !REVISION HISTORY:
!
! !INTERFACE: ------------------------------------------------------------------

subroutine lnd_run_mct( EClock, cdata_l,  x2l, l2x, cdata_r, r2x, cdata_s, x2s, s2x)

! !INPUT/OUTPUT PARAMETERS:

   type(ESMF_Clock)            ,intent(in)    :: EClock
   type(seq_cdata)             ,intent(inout) :: cdata_l
   type(mct_aVect)             ,intent(inout) :: x2l        ! driver -> dead
   type(mct_aVect)             ,intent(inout) :: l2x        ! dead   -> driver
   type(seq_cdata)             ,intent(in)    :: cdata_r
   type(mct_aVect)             ,intent(inout) :: r2x
   type(seq_cdata)             ,intent(inout) :: cdata_s
   type(mct_aVect)             ,intent(inout) :: x2s
   type(mct_aVect)             ,intent(inout) :: s2x

!EOP

   !--- local ---
   type(mct_gsMap)        , pointer :: gsMap_l
   type(mct_gGrid)        , pointer :: dom_l
   type(mct_gsMap)        , pointer :: gsMap_r
   type(mct_gGrid)        , pointer :: dom_r
   type(mct_gsMap)        , pointer :: gsMap_s
   type(mct_gGrid)        , pointer :: dom_s

   integer(IN)   :: CurrentYMD        ! model date
   integer(IN)   :: CurrentTOD        ! model sec into model date
   integer(IN)   :: n                 ! indices
   integer(IN)   :: nf                ! fields loop index
   integer(IN)   :: nl                ! land frac index
   integer(IN)   :: kl                ! index of landfrac
   integer(IN)   :: lsize_l,lsize_r,lsize_s     ! size of attr vect
   integer(IN)   :: shrlogunit, shrloglev ! original log unit and level
   logical       :: glcrun_alarm      ! is glc going to run now
   logical       :: newdata           ! has newdata been read
   logical       :: mssrmlf           ! remove old data
   type(seq_infodata_type), pointer :: infodata

   character(*), parameter :: F00   = "('(lnd_run_mct) ',8a)"
   character(*), parameter :: F04   = "('(lnd_run_mct) ',2a,2i8,'s')"
   character(*), parameter :: subName = "(lnd_run_mct) "
!-------------------------------------------------------------------------------

   call t_startf('DLND_RUN')

   call t_startf('dlnd_run1')

  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
   call shr_file_getLogUnit (shrlogunit)
   call shr_file_getLogLevel(shrloglev)
   call shr_file_setLogUnit (logUnit)

   call seq_cdata_setptrs(cdata_l, gsMap=gsMap_l, dom=dom_l)
   call seq_cdata_setptrs(cdata_r, gsMap=gsMap_r, dom=dom_r)
   call seq_cdata_setptrs(cdata_s, gsMap=gsMap_s, dom=dom_s)

   call seq_cdata_setptrs(cdata_l, infodata=infodata)
   call seq_infodata_getData(infodata, glcrun_alarm=glcrun_alarm)

   call seq_timemgr_EClockGetData( EClock, curr_ymd=CurrentYMD, curr_tod=CurrentTOD)

   lsize_l = mct_avect_lsize(x2l)
   lsize_r = mct_avect_lsize(r2x)
   lsize_s = mct_avect_lsize(x2s)

   call t_stopf('dlnd_run1')

   !--------------------
   ! UNPACK
   !--------------------

   call t_startf('dlnd_unpack')

!   do nf=1,nflds_x2l
!   do n=1,lsize_l
!     ?? = x2l%rAttr(nf,n)
!   enddo
!   enddo

!   do nf=1,nflds_x2s
!   do n=1,lsize_s
!     ?? = x2s%rAttr(nf,n)
!   enddo
!   enddo

   call t_stopf('dlnd_unpack')

   !--------------------
   ! ADVANCE LAND
   !--------------------

   call t_startf('dlnd_advance_l')

   if (trim(lnd_mode) /= 'NULL') then
      call dshr_strdata_advance(LND,currentYMD,currentTOD,mpicom)
      call t_startf('dlnd_advance_l_scatter')
      do n = 1,LND%nstreams
         call scatter_bundle_to_av(LND%bunFIN(n),gsMap_l,l2x)
      enddo
      call t_stopf('dlnd_advance_l_scatter')
   else
      call mct_aVect_zero(l2x)
   endif

   call t_stopf('dlnd_advance_l')

   !--------------------
   ! ADVANCE ROF
   !--------------------

   call t_startf('dlnd_advance_r')

   if (trim(rof_mode) /= 'NULL') then
      call dshr_strdata_advance(ROF,currentYMD,currentTOD,mpicom)
      call t_startf('dlnd_advance_r_scatter')
      do n = 1,ROF%nstreams
         call scatter_bundle_to_av(ROF%bunFIN(n),gsMap_r,r2x)
      enddo
      call t_stopf('dlnd_advance_r_scatter')
      ! zero out "special values"
      do nf=1,nflds_r2x
      do n=1,lsize_r
         if (abs(r2x%rAttr(nf,n)) > 1.0e28) r2x%rAttr(nf,n) = 0.0_r8
      enddo
      enddo
   else
      call mct_aVect_zero(r2x)
   endif

   call t_stopf('dlnd_advance_r')

   !--------------------
   ! ADVANCE SNO
   !--------------------

   call t_startf('dlnd_advance_s')
   if (glcrun_alarm) then
      if (trim(sno_mode) /= 'NULL') then
         call dshr_strdata_advance(SNO,currentYMD,currentTOD,mpicom)
         call t_startf('dlnd_advance_s_scatter')
         do n = 1,SNO%nstreams
            call scatter_bundle_to_av(SNO%bunFIN(n),gsMap_s,s2x)
         enddo
         call t_stopf('dlnd_advance_s_scatter')
      else
         call mct_aVect_zero(s2x)
      endif
   endif
   call t_stopf('dlnd_advance_s')

   !----------------------------------------------------------------------------
   ! Log output for model date
   ! Reset shr logging to original values
   !----------------------------------------------------------------------------

   call t_startf('dlnd_run2')
   if (my_task == master_task) then
      write(logunit,F04) trim(myModelName),': model date ', CurrentYMD,CurrentTOD
      call shr_sys_flush(logunit)
   end if
      
   call shr_file_setLogUnit (shrlogunit)
   call shr_file_setLogLevel(shrloglev)
   call shr_sys_flush(logunit)
   call t_stopf('dlnd_run2')

   call t_stopf('DLND_RUN')

end subroutine lnd_run_mct

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: lnd_final_mct
!
! !DESCRIPTION:
!     finalize method for dead lnd model
!
! !REVISION HISTORY:
!
! !INTERFACE: ------------------------------------------------------------------
!
subroutine lnd_final_mct()

!EOP

   !--- formats ---
   character(*), parameter :: F00   = "('(lnd_final_mct) ',8a)"
   character(*), parameter :: F91   = "('(lnd_final_mct) ',73('-'))"
   character(*), parameter :: subName = "(lnd_final_mct) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call t_startf('DLND_FINAL')

   if (my_task == master_task) then
      write(logunit,F91) 
      write(logunit,F00) trim(myModelName),': end of main integration loop'
      write(logunit,F91) 
   end if
      
   call t_stopf('DLND_FINAL')

 end subroutine lnd_final_mct
!===============================================================================
subroutine gsmap_create(gsmap,nxg,nyg,compid,mpicom,decomp)

    implicit none

    type(mct_gsMap), intent(inout) :: gsmap
    integer(IN)    , intent(in)    :: nxg
    integer(IN)    , intent(in)    :: nyg
    integer(IN)    , intent(in)    :: compid
    integer(IN)    , intent(in)    :: mpicom
    character(len=*),intent(in)    :: decomp

    ! local

    integer(IN) :: gsize,k,n,npes,ierr
    integer(IN), pointer :: start(:)     ! for gsmap initialization
    integer(IN), pointer :: length(:)    ! for gsmap initialization
    integer(IN), pointer :: pe_loc(:)    ! for gsmap initialization
    character(*), parameter :: subname = '(gsmap_create) '
    character(*), parameter :: F00   = "('(gsmap_create) ',8a)"
    character(*), parameter :: F01   = "('(gsmap_create) ',a,5i8)"

    ! ---------------------------------------------

    call mpi_comm_size(mpicom,npes,ierr)
    allocate(start(npes),length(npes),pe_loc(npes))

    start = 0
    length = 0
    gsize = nxg*nyg
    if (gsize > 0) then
       do n = 1,npes
          if (trim(decomp) == '1d') then
             length(n)  = gsize/npes
             if (n <= mod(gsize,npes)) length(n) = length(n) + 1
          elseif (trim(decomp) == 'root') then
             length = 0
             length(1) = gsize
          else
             write(logunit,F00) ' ERROR: decomp not allowed, ',trim(decomp)
             call shr_sys_abort(subname//' ERROR decomp')
          endif
          if (n == 1) then
             start(n) = 1
          else
             start(n) = start(n-1) + length(n-1)
          endif
          pe_loc(n) = n-1
          if (dbug > 1 .and. my_task == master_task) &
             write(logunit,F01) 'gsmap: ',k,n,start(n),length(n),pe_loc(n)
       enddo
       call mct_gsMap_init( gsMap, COMPID, npes, gsize, start, length, pe_loc)
    endif

    deallocate(start,length,pe_loc)

end subroutine gsmap_create
!===============================================================================
!===============================================================================

subroutine domain_to_dom( domain, gsMap, dom )

  use dshr_domain

  !----- arguments -----
  type(dshr_domain_domainType), intent(in)    :: domain
  type(mct_gsMap), intent(in)    :: gsMap
  type(mct_ggrid), intent(inout) :: dom  

  !----- local -----
  integer(IN)          :: n,k,j,i    ! indices  
  integer(IN)          :: ni,nj      ! sizes
  integer(IN)          :: lsize      ! lsize
  integer(IN)          :: gsize      ! gsize

  real(R8),allocatable :: arr2d(:,:) ! dshr domain data
  
  real(R8)   , pointer :: data(:)    ! temporary
  integer(IN), pointer :: idata(:)   ! temporary
  type(mct_ggrid)      :: domG       ! global mct ggrid
  character(len=8)     :: str        ! local string

!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  ! Initialize mct domain type
  ! lat/lon in degrees,  area in radians^2, mask is 1 (ocean), 0 (non-ocean)

  if (my_task == master_task) then
     call dshr_domain_getDims(domain,ni,nj)
     gsize = ni*nj
  endif
  call shr_mpi_bcast(gsize,mpicom)
  if (gsize < 1) return

  lsize = mct_gsMap_lsize(gsMap, mpicom)
  call mct_gGrid_init( GGrid=dom, CoordChars=trim(seq_flds_dom_coord), &
     OtherChars=trim(seq_flds_dom_other), lsize=lsize )

  ! Determine global gridpoint number attribute, GlobGridNum, automatically in ggrid

  call mct_gsMap_orderedPoints(gsMap, my_task, idata)
  call mct_gGrid_importIAttr(dom,'GlobGridNum',idata,lsize)
  deallocate(idata)

  ! Initialize attribute vector with special value

  allocate(data(lsize))

  data(:) = -9999.0_R8 
  call mct_gGrid_importRAttr(dom,"lat"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom,"lon"  ,data,lsize) 
  call mct_gGrid_importRAttr(dom,"area" ,data,lsize) 
  call mct_gGrid_importRAttr(dom,"aream",data,lsize) 
  data(:) = 0.0_R8     
  call mct_gGrid_importRAttr(dom,"mask",data,lsize) 
  call mct_gGrid_importRAttr(dom,"frac",data,lsize) 

  deallocate(data)

  ! Load domain info into domG then scatter to dom

  if (my_task == master_task) then

     call dshr_domain_getDims(domain,ni,nj)
     gsize = ni*nj
     allocate(arr2d(ni,nj))
     allocate(data(gsize))
     call mct_gGrid_init(domG,dom,gsize)

     do k = 1,5
        if (k == 1) str = "lat"
        if (k == 2) str = "lon"
        if (k == 3) str = "area"
        if (k == 4) str = "mask"
        if (k == 5) str = "frac"
        call dshr_domain_getData(domain,arr2d,trim(str)  )
        n=0                                                                                    
        do j=1,nj
        do i=1,ni
           n=n+1                                                                               
           data(n) = arr2d(i,j)
        enddo
        enddo
        call mct_gGrid_importRAttr(domG,trim(str),data,gsize) 
     enddo

     deallocate(arr2d,data)

  endif

  call mct_gGrid_scatter(domG, dom, gsMap, master_task, mpicom)
  if (my_task == master_task) call mct_gGrid_clean(domG)

end subroutine domain_to_dom

!===============================================================================

subroutine scatter_bundle_to_av( bundle, gsMap, av )

  use dshr_bundle

  !----- arguments -----
  type(dshr_bundle_bundleType), intent(in) :: bundle
  type(mct_gsMap), intent(in)    :: gsMap
  type(mct_aVect), intent(inout) :: av  

  !----- local -----
  integer(IN)      :: n,k,ka,kb,j,i ! indices  
  integer(IN)      :: ni,nj      ! sizes
  integer(IN)      :: lsize      ! lsize
  integer(IN)      :: gsize      ! gsize
  integer(IN)      :: nflds      ! number of fields in av
  integer(IN)      :: kflds      ! number of fields in bundle

  real(R8),pointer :: arr2d(:,:) ! bundle data
  type(mct_aVect)  :: avG        ! global mct av
  type(mct_aVect)  :: avtemp     ! temporary mct av
  character(CL)    :: cfld       ! character field name
  character(CL)    :: dfld       ! character field name
  type(mct_string) :: sfld       ! string field

  integer(IN),parameter :: ktrans = 24
  character(12),parameter  :: avfld(1:ktrans) = &
     (/ "Forr_roff   ","Forr_ioff   ", &
        "Sl_t        ","Sl_tref     ","Sl_qref     ","Sl_avsdr    ","Sl_anidr    ", &
        "Sl_avsdf    ","Sl_anidf    ","Sl_snowh    ","Fall_taux   ","Fall_tauy   ", &
        "Fall_lat    ","Fall_sen    ","Fall_lwup   ","Fall_evap   ","Fall_swnet  ", &
        "Sl_landfrac ","Sl_fv       ","Sl_ram1     ", &
        "Fall_flxdst1","Fall_flxdst2","Fall_flxdst3","Fall_flxdst4"  /)
  character(12),parameter  :: bunfld(1:ktrans) = &
     (/ "roff        ","ioff        ", &
        "t           ","tref        ","qref        ","avsdr       ","anidr       ", &
        "avsdf       ","anidf       ","snowh       ","taux        ","tauy        ", &
        "lat         ","sen         ","lwup        ","evap        ","swnet       ", &
        "lfrac       ","fv          ","ram1        ", &
        "flddst1     ","flxdst2     ","flxdst3     ","flxdst4     "  /)

!-------------------------------------------------------------------------------
! PURPOSE:  Fill aVect from bundle
!-------------------------------------------------------------------------------

  ! Load bundle info into avG then scatter to av

  gsize = mct_gsMap_gsize(gsMap)
  if (gsize < 1) return

  if (my_task == master_task) then

     call dshr_bundle_getDims(bundle,ni,nj,kflds)
     gsize = ni*nj
     call mct_aVect_init(avG,av,gsize)
     nflds = mct_aVect_nRattr(av)

     do ka = 1,nflds
        call mct_aVect_getRList(sfld,ka,av)
        cfld = mct_string_toChar(sfld)
        call mct_string_clean(sfld)

        ! convert cfld to dfld (errr....)
        dfld = "unknown"
        do k = 1,ktrans
           if (trim(avfld(k)) == trim(cfld)) then
              dfld = trim(bunfld(k))
           endif
        enddo

        call dshr_bundle_getFieldIndex(bundle,trim(dfld),kb)

        if (kb > 0) then
           call dshr_bundle_assignPtr(bundle,kb,arr2d)
           n=0                                                                                    
           do j=1,nj
           do i=1,ni
              n=n+1
              if (abs(arr2d(i,j)) > 1.0e24) then
                 avG%rAttr(ka,n) = arr2d(i,j)
              else
                 avG%rAttr(ka,n) = arr2d(i,j)
              endif
           enddo
           enddo
        else
           avG%rAttr(ka,:) = 0.0_r8
        endif
     enddo

  endif

  call mct_aVect_scatter(avG, avtemp, gsMap, master_task, mpicom)
  call mct_aVect_copy(avtemp,av)
  call mct_aVect_clean(avtemp)

  if (my_task == master_task) then
     call mct_aVect_clean(avG)
  end if

end subroutine scatter_bundle_to_av

!===============================================================================


end module lnd_comp_mct
