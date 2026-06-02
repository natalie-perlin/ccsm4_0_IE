#ifdef AIX
@PROCESS ALIAS_SIZE(805306368)
#endif
!===============================================================================
! SVN: $Id: $
! SVN: $URL: $
!===============================================================================
module lnd_comp_esmf

  use shr_sys_mod
  use shr_kind_mod     , only: IN=>SHR_KIND_IN, R8=>SHR_KIND_R8, &
                               CS=>SHR_KIND_CS, CL=>SHR_KIND_CL
  use shr_file_mod     , only: shr_file_getunit, shr_file_getlogunit, shr_file_getloglevel, &
                               shr_file_setlogunit, shr_file_setloglevel, shr_file_setio, &
                               shr_file_freeunit
  use shr_mpi_mod      , only: shr_mpi_bcast
  use esmf_mod
  use perf_mod

  use dshr_strdata_mod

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
   use esmfshr_mod
   use dshr_esmf_mod

   implicit none

   public :: lnd_init_esmf
   public :: lnd_run_esmf
   public :: lnd_final_esmf
   public :: lnd_register_esmf

   private ! except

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

   save ! save everything

!
! Author: Fei Liu
! This module is ESMF compliant land data component
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================

subroutine lnd_register_esmf(comp, rc)
    type(ESMF_GridComp)  :: comp
    integer, intent(out) :: rc

    rc = ESMF_SUCCESS

    print *, "In lnd register routine"
    ! Register the callback routines.

    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETINIT, &
      lnd_init_esmf, ESMF_SINGLEPHASE, rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETRUN, &
      lnd_run_esmf, ESMF_SINGLEPHASE, rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompSetEntryPoint(comp, ESMF_SETFINAL, &
      lnd_final_esmf, ESMF_SINGLEPHASE, rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

end subroutine

!===============================================================================
subroutine lnd_init_esmf(comp, import_state, export_state, EClock, rc)
   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_GridComp)          :: comp
   type(ESMF_State)             :: import_state
   type(ESMF_State)             :: export_state
   type(ESMF_Clock)             :: EClock
   integer, intent(out)         :: rc
   
   !----- local -----
   integer                      :: mpicom_lnd, mpicom_vm

   type(ESMF_DistGrid)          :: distgrid, distgrid_r, distgrid_s
   type(ESMF_Array)             :: d2x, x2d, d2x_r, s2x, x2s
   type(ESMF_VM)                :: vm
   integer                      :: nfields

    !--- local variables ---
    integer(IN)   :: n,k         ! generic counters
    integer(IN)   :: ierr        ! error code
    integer(IN)   :: gsize_l, gsize_r, gsize_s  ! local size
    integer(IN)   :: shrlogunit, shrloglev ! original log unit and level
    integer(IN)   :: nunit       ! unit number
    logical       :: lnd_present    ! flag
    logical       :: lnd_prognostic ! flag
    logical       :: rof_present    ! flag
    logical       :: sno_present    ! flag
    logical       :: sno_prognostic ! flag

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
    character(*), parameter :: F00   = "('(lnd_init_esmf) ',8a)"
    character(*), parameter :: F01   = "('(lnd_init_esmf) ',a,5i8)"
    character(*), parameter :: F02   = "('(lnd_init_esmf) ',a,4es13.6)"
    character(*), parameter :: F03   = "('(lnd_init_esmf) ',a,i8,a)"
    character(*), parameter :: F90   = "('(lnd_init_esmf) ',73('='))"
    character(*), parameter :: F91   = "('(lnd_init_esmf) ',73('-'))"
    character(*), parameter :: subName = "(lnd_init_esmf) "
   !----------------------------------------------------------
   call t_startf('DLND_INIT')

   rc = ESMF_SUCCESS

   ! duplicate the mpi communicator from the current VM 
   call ESMF_VMGetCurrent(vm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_VMGet(vm, mpiCommunicator=mpicom_vm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call MPI_Comm_dup(mpicom_vm, mpicom_lnd, rc)
   if(rc /= 0) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   
   ! Establish intra-model comm & PID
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

   ! Initialize distgrid and arrays associated with domains

    ! distgrids
    call t_startf('dlnd_initdistgrid')
    if (my_task == master_task) write(logunit,F00) ' initialize distgrid'
    call shr_sys_flush(logunit)
    distgrid = distgrid_create(gsize_l,LND%nxg,LND%nyg,mpicom,decomp,rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    distgrid_r = distgrid_create(gsize_r,ROF%nxg,ROF%nyg,mpicom,decomp,rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    distgrid_s = distgrid_create(gsize_s,SNO%nxg,SNO%nyg,mpicom,decomp,rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call ESMF_AttributeSet(export_state, name="gsize_l", value=gsize_l, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="gsize_r", value=gsize_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="gsize_s", value=gsize_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call t_stopf('dlnd_initdistgrid')

    ! domains
    call t_startf('dlnd_initesmfdom')
    if (my_task == master_task) write(logunit,F00) 'copy domains'
    call shr_sys_flush(logunit)
    if(gsize_l > 0) call dshr_domain_init(distgrid, mpicom, master_task, LND%domain, export_state, "domain", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(gsize_r > 0) call dshr_domain_init(distgrid_r, mpicom, master_task, ROF%domain, export_state, "domain_r", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(gsize_s > 0) call dshr_domain_init(distgrid_s, mpicom, master_task, SNO%domain, export_state, "domain_s", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call t_stopf('dlnd_initesmfdom')

    ! arrays
    if (my_task == master_task) write(logunit,F00) 'allocate arrays'
    call shr_sys_flush(logunit)
    d2x = esmfshr_init(distgrid, attname=seq_flds_l2x_fields, nfields=nflds_l2x, name="d2x", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    x2d = esmfshr_init(distgrid, attname=seq_flds_x2l_fields, nfields=nflds_x2l, name="x2d", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    call ESMF_StateAdd(export_state, d2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    call ESMF_StateAdd(import_state, x2d, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    d2x_r = esmfshr_init(distgrid_r, attname=seq_flds_r2x_fields, nfields=nflds_r2x, name="d2x_r", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    call ESMF_StateAdd(export_state, d2x_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    nfields = esmfshr_get_rattr_nfields(seq_flds_s2x_fields, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    s2x = esmfshr_init(distgrid_s, attname=seq_flds_s2x_fields, nfields=nfields, name="d2x_s", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    nfields = esmfshr_get_rattr_nfields(seq_flds_x2s_fields, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    x2s = esmfshr_init(distgrid_s, attname=seq_flds_x2s_fields, nfields=nfields, name="x2d_s", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    call ESMF_StateAdd(export_state, s2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    call ESMF_StateAdd(import_state, x2s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    !----------------------------------------------------------------------------
    ! Set flag to specify data components
    !----------------------------------------------------------------------------

    call ESMF_AttributeSet(export_state, name="lnd_present", value=lnd_present, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="lnd_prognostic", value=lnd_prognostic, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="rof_present", value=rof_present, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="sno_present", value=sno_present, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="sno_prognostic", value=sno_prognostic, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="lnd_nx", value=LND%nxg, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="lnd_ny", value=LND%nyg, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="rof_nx", value=ROF%nxg, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="rof_ny", value=ROF%nyg, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="sno_nx", value=SNO%nxg, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeSet(export_state, name="sno_ny", value=SNO%nyg, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
    !----------------------------------------------------------------------------
    ! Reset shr logging to original values
    !----------------------------------------------------------------------------
 
    if (my_task == master_task) write(logunit,F00) 'lnd_init_esmf done'
    call shr_sys_flush(logunit)
 
    call shr_file_setLogUnit (shrlogunit)
    call shr_file_setLogLevel(shrloglev)
    call shr_sys_flush(logunit)
 
    call t_stopf('DLND_INIT')

end subroutine lnd_init_esmf

!===============================================================================
subroutine lnd_run_esmf(comp, import_state, export_state, EClock, rc)

  !----- arguments -----
  type(ESMF_GridComp)          :: comp
  type(ESMF_State)             :: import_state
  type(ESMF_State)             :: export_state
  type(ESMF_Clock)             :: EClock
  integer, intent(out)         :: rc

  !----- local -----
  type(ESMF_Array)                   :: d2x, d2x_r, d2x_s
  real(R8),pointer :: fptr(:,:)      ! pointer into    array data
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

  character(*), parameter :: F00   = "('(lnd_run_esmf) ',8a)"
  character(*), parameter :: F04   = "('(lnd_run_esmf) ',2a,2i8,'s')"
  character(*), parameter :: subName = "(lnd_run_esmf) "
  !----------------------------------------------------------------------------
  !
  !----------------------------------------------------------------------------

  rc = ESMF_SUCCESS
!-------------------------------------------------------------------------------

   call t_startf('DLND_RUN')

   call t_startf('dlnd_run1')

  !----------------------------------------------------------------------------
  ! Reset shr logging to my log file
  !----------------------------------------------------------------------------
   call shr_file_getLogUnit (shrlogunit)
   call shr_file_getLogLevel(shrloglev)
   call shr_file_setLogUnit (logUnit)

   call ESMF_AttributeGet(export_state, name="glcrun_alarm", value=glcrun_alarm, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call seq_timemgr_EClockGetData( EClock, curr_ymd=CurrentYMD, curr_tod=CurrentTOD)

   call t_stopf('dlnd_run1')

   !--------------------
   ! UNPACK
   !--------------------

   call t_startf('dlnd_unpack')
   call t_stopf('dlnd_unpack')

   !--------------------
   ! ADVANCE LAND
   !--------------------

   call t_startf('dlnd_advance_l')
   call ESMF_StateGet(export_state, itemName="d2x", array=d2x, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   if (trim(lnd_mode) /= 'NULL') then
      call dshr_strdata_advance(LND,currentYMD,currentTOD,mpicom)
      call t_startf('dlnd_advance_l_scatter')
      do n = 1,LND%nstreams
         call scatter_bundle_to_array(LND%bunFIN(n),LND%nxg*LND%nyg, my_task, master_task, d2x, rc)
         if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      enddo
      call t_stopf('dlnd_advance_l_scatter')
   else
      call esmfshr_ArrayZero(d2x, rc=rc)
      if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   endif

   call t_stopf('dlnd_advance_l')

   !--------------------
   ! ADVANCE ROF
   !--------------------

   call t_startf('dlnd_advance_r')
   call ESMF_StateGet(export_state, itemName="d2x_r", array=d2x_r, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_ArrayGet(d2x_r, localDe=0, farrayPtr=fptr, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   lsize_r = size(fptr, 2)

   if (trim(rof_mode) /= 'NULL') then
      call dshr_strdata_advance(ROF,currentYMD,currentTOD,mpicom)
      call t_startf('dlnd_advance_r_scatter')
      do n = 1,ROF%nstreams
         call scatter_bundle_to_array(ROF%bunFIN(n),ROF%nxg*ROF%nyg, my_task, master_task, d2x_r,rc)
         if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
      enddo
      call t_stopf('dlnd_advance_r_scatter')
      ! zero out "special values"
      do nf=1,nflds_r2x
      do n=1,lsize_r
         if (abs(fptr(nf,n)) > 1.0e28) fptr(nf,n) = 0.0_r8
      enddo
      enddo
   else
      call esmfshr_ArrayZero(d2x_r, rc=rc)
      if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   endif

   call t_stopf('dlnd_advance_r')

   !--------------------
   ! ADVANCE SNO
   !--------------------

   call t_startf('dlnd_advance_s')
   call ESMF_StateGet(export_state, itemName="d2x_s", array=d2x_s, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call ESMF_ArrayGet(d2x_s, localDe=0, farrayPtr=fptr, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   lsize_s = size(fptr, 2)

   if (glcrun_alarm) then
      if (trim(sno_mode) /= 'NULL') then
         call dshr_strdata_advance(SNO,currentYMD,currentTOD,mpicom)
         call t_startf('dlnd_advance_s_scatter')
         do n = 1,SNO%nstreams
            call scatter_bundle_to_array(SNO%bunFIN(n),SNO%nxg*SNO%nyg, my_task, master_task, d2x_s,rc)
            if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
         enddo
         call t_stopf('dlnd_advance_s_scatter')
      else
         call esmfshr_ArrayZero(d2x_s, rc=rc)
         if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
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

end subroutine lnd_run_esmf

!===============================================================================
subroutine lnd_final_esmf(comp, import_state, export_state, EClock, rc)
   type(ESMF_GridComp)          :: comp
   type(ESMF_State)             :: import_state
   type(ESMF_State)             :: export_state
   type(ESMF_Clock)             :: EClock
   integer, intent(out)         :: rc

   ! local
   type(ESMF_Array)                 :: d2x_a, x2d_a, r2x_r_a, s2x, x2s
   type(ESMF_DistGrid)              :: distgrid_ref, distgrid_ref_r, distgrid_ref_s
   integer                          :: gsize_l, gsize_r, gsize_s
   !--- formats ---
   character(*), parameter :: F00   = "('(lnd_final_esmf) ',8a)"
   character(*), parameter :: F91   = "('(lnd_final_esmf) ',73('-'))"
   character(*), parameter :: subName = "(lnd_final_esmf) "

  !----------------------------------------------------------------------------
  ! Finalize routine 
  !----------------------------------------------------------------------------
  
  ! Note that restart for final timestep was written in run phase.

    rc = ESMF_SUCCESS
    call t_startf('DLND_FINAL')

    ! Destroy ESMF objects
    call ESMF_StateGet(export_state, itemName="d2x", array=d2x_a, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(export_state, itemName="d2x_r", array=r2x_r_a, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(export_state, itemName="d2x_s", array=s2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(import_state, itemName="x2d", array=x2d_a, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(import_state, itemName="x2d_s", array=x2s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call ESMF_AttributeGet(export_state, name="gsize_l", value=gsize_l, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="gsize_r", value=gsize_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="gsize_s", value=gsize_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy domain related arrays
    if(gsize_l > 0) call esmfshr_domain_destroy(export_state, domain_name="domain", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(gsize_r > 0) call esmfshr_domain_destroy(export_state, domain_name="domain_r", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(gsize_s > 0) call esmfshr_domain_destroy(export_state, domain_name="domain_s", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy d2x_a and r2x_r_a
    call ESMF_ArrayDestroy(d2x_a, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call ESMF_ArrayGet(r2x_r_a, distgrid=distgrid_ref_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_ArrayDestroy(r2x_r_a, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_DistGridDestroy(distgrid_ref_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy x2d_a and its distgrid
    call ESMF_ArrayGet(x2d_a, distgrid=distgrid_ref, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_ArrayDestroy(x2d_a, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_DistGridDestroy(distgrid_ref, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy snow related objects
    call ESMF_ArrayGet(s2x, distgrid=distgrid_ref_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_ArrayDestroy(s2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_ArrayDestroy(x2s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_DistGridDestroy(distgrid_ref_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   if (my_task == master_task) then
      write(logunit,F91) 
      write(logunit,F00) trim(myModelName),': end of main integration loop'
      write(logunit,F91) 
   end if
   call t_stopf('DLND_FINAL')

end subroutine lnd_final_esmf

!===============================================================================

type(ESMF_DistGrid) function distgrid_create(gsize,nxg,nyg,mpicom,decomp,rc)

    implicit none

    integer(IN)    , intent(out)   :: gsize 
    integer(IN)    , intent(in)    :: nxg
    integer(IN)    , intent(in)    :: nyg
    integer(IN)    , intent(in)    :: mpicom
    character(len=*),intent(in)    :: decomp
    integer(IN)     ,intent(out)   :: rc

    ! local

    integer(IN) :: k,n,npes,ierr,i, my_task
    integer(IN), pointer :: start(:)     ! for gsmap initialization
    integer(IN), pointer :: length(:)    ! for gsmap initialization
    integer(IN), pointer :: pe_loc(:)    ! for gsmap initialization
    integer(IN), pointer :: arbIndex(:)  ! for gsmap initialization
    integer(IN), pointer :: deBlockList(:,:,:)  ! for gsmap initialization
    character(*), parameter :: subname = '(distgrid_create) '
    character(*), parameter :: F00   = "('(distgrid_create) ',8a)"
    character(*), parameter :: F01   = "('(distgrid_create) ',a,7i8)"
    character(*), parameter :: F02   = "('(distgrid_create) ',a,4i8)"

    ! ---------------------------------------------
    rc = ESMF_SUCCESS

    call mpi_comm_size(mpicom,npes,ierr)
    call mpi_comm_rank(mpicom,my_task,ierr)
    allocate(start(npes),length(npes),pe_loc(npes))

    start = 0
    length = 0
    gsize = nxg*nyg
    if (gsize > 0) then
       allocate(deBlockList(1,2,npes))
       do n = 1,npes
          if (trim(decomp) == '1d') then
             length(n)  = gsize/npes
             if (n <= mod(gsize,npes)) length(n) = length(n) + 1
          elseif (trim(decomp) == 'root') then
             length = 0
             length(1) = gsize
          else
             call shr_sys_abort(subname//' ERROR decomp not allowed')
          endif
          if (n == 1) then
             start(n) = 1
          else
             start(n) = start(n-1) + length(n-1)
          endif
          pe_loc(n) = n-1
          if (dbug > 1 .and. my_task == 0) then
             write(logunit,F01) 'gsmap: ',my_task,k,n,start(n),length(n),pe_loc(n), gsize
             call shr_sys_flush(logunit)
          endif
          deBlockList(:,1,n) = (/start(n)/)
          deBlockList(:,2,n) = (/start(n)+length(n)-1/)
       enddo
       distgrid_create = ESMF_DistGridCreate(minIndex=(/1/), maxIndex=(/gsize/), deBlockList=deBlockList, rc=rc)
       if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
       deallocate(deBlockList)
    else
       distgrid_create = ESMF_DistGridCreate(minIndex=(/0/), maxIndex=(/-1/), rc=rc)
       if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    endif

    deallocate(start,length,pe_loc)

end function distgrid_create

!===============================================================================

subroutine scatter_bundle_to_array( bundle, gsize, my_task, master_task, array, rc)

  use dshr_bundle

  !----- arguments -----
  type(dshr_bundle_bundleType), intent(in) :: bundle
  integer, intent(in)                      :: gsize, my_task, master_task
  type(ESMF_Array), intent(inout)          :: array
  integer, intent(out)                     :: rc

  !----- local -----
  integer(IN)      :: n,k,ka,kb,j,i ! indices  
  integer(IN)      :: ni,nj      ! sizes
  integer(IN)      :: lsize      ! lsize
  integer(IN)      :: nflds      ! number of fields in av
  integer(IN)      :: kflds      ! number of fields in bundle

  real(R8),pointer :: arr2d(:,:), fptr(:,:), aptr(:,:) ! bundle data and pointers
  character(CL)    :: cfld       ! character field name
  character(CL)    :: dfld       ! character field name
  character(CL)    :: attr       ! character field names
  character(CL), allocatable :: atts(:) ! tokenized field names in an array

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

  rc = ESMF_SUCCESS
  if (gsize < 1) return

  if (my_task == master_task) then

     call dshr_bundle_getDims(bundle,ni,nj,kflds)
     !gsize = ni*nj
     call ESMF_ArrayGet(array, farrayPtr=aptr, rc=rc)
     if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
     nflds = size(aptr, 1)
     allocate(atts(nflds), fptr(nflds, gsize), stat=rc)
     if(rc /= 0) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
     call ESMF_AttributeGet(array, name="mct_names", value=attr, rc=rc)
     if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
     call esmfshr_tokenize(attr, atts=atts, token=":", rc=rc)
     if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

     do ka = 1,nflds
        cfld = atts(ka)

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
                 fptr(ka,n) = arr2d(i,j)
              else
                 fptr(ka,n) = arr2d(i,j)
              endif
           enddo
           enddo
        else
           fptr(ka,:) = 0.0_r8
        endif
     enddo
     deallocate(atts)
  endif

  call ESMF_ArrayScatter(array, fptr, rootPet=master_task, rc=rc)
  if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

  if(associated(fptr)) deallocate(fptr)

end subroutine scatter_bundle_to_array

end module lnd_comp_esmf
