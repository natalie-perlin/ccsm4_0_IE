!===============================================================================
! SVN: $Id: lnd_comp_mct.F90 8953 2008-02-20 17:40:41Z erik $ 
! SVN: $URL: $
!===============================================================================
#ifdef AIX
@PROCESS ALIAS_SIZE(805306368)
#endif
module lnd_comp_mct

   use shr_kind_mod, only: CS=>shr_kind_CS, IN=>shr_kind_IN, R8=>shr_kind_R8
   use shr_file_mod, only: shr_file_getunit, shr_file_getlogunit, shr_file_getloglevel, &
                               shr_file_setlogunit, shr_file_setloglevel, shr_file_setio, &
                               shr_file_freeunit

   use mct_mod
   use esmf_mod
   use seq_cdata_mod
   use seq_infodata_mod
   use seq_flds_mod
   use dshr_strdata_mod

   use esmfshr_mod
   use lnd_comp_esmf
   use dshr_esmf_mod

   implicit none

   public :: lnd_init_mct
   public :: lnd_run_mct
   public :: lnd_final_mct
   public :: lnd_register

   private ! except

   type(ESMF_GridComp)     :: lnd_comp
   type(ESMF_State)        :: import_state, export_state

    integer                 :: logunit, my_task
    character(*), parameter :: F01   = "('(lnd_init_mct) ',a,2i8)"

   save

   type(dshr_strdata_type),save :: ROF
   type(dshr_strdata_type),save :: LND
   type(dshr_strdata_type),save :: SNO

!
! Author: Fei Liu
! This module is a wrapper layer between CCSM driver and ESMF data land component
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
contains
!~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

!===============================================================================

subroutine lnd_register(lnd_petlist)

    integer, pointer :: lnd_petlist(:)
    integer          :: rc

    lnd_comp = ESMF_GridCompCreate(name="lnd_comp", petList=lnd_petlist, rc=rc)
    if(rc /= ESMF_SUCCESS) call shr_sys_abort('failed to create lnd comp')
    call ESMF_GridCompSetServices(lnd_comp, lnd_register_esmf, rc=rc)
    if(rc /= ESMF_SUCCESS) call shr_sys_abort('failed to register lnd comp')
    import_state = ESMF_StateCreate("lnd import", ESMF_STATE_IMPORT, rc=rc)
    if(rc /= ESMF_SUCCESS) call shr_sys_abort('failed to create import lnd state')
    export_state = ESMF_StateCreate("lnd export", ESMF_STATE_EXPORT, rc=rc)
    if(rc /= ESMF_SUCCESS) call shr_sys_abort('failed to create export lnd state')

end subroutine

subroutine lnd_init_mct( EClock, cdata, x2d, d2x, cdata_r, d2x_r, &
                                  cdata_s, x2s_s, s2x_s, NLFilename )

   !----------------------------------------------------------
   
   !----- arguments -----
   type(ESMF_Clock)            , intent(inout) :: EClock
   type(seq_cdata)             , intent(inout) :: cdata
   type(mct_aVect)             , intent(inout) :: x2d, d2x
   type(seq_cdata)             , intent(inout) :: cdata_r
   type(mct_aVect)             , intent(inout) :: d2x_r
   type(seq_cdata)             , intent(inout) :: cdata_s
   type(mct_aVect)             , intent(inout) :: x2s_s, s2x_s
   character(len=*), optional  , intent(in)    :: NLFilename ! Namelist filename
   
   !----- local -----
   integer(IN)                           :: LNDID
   integer(IN)                           :: mpicom
   type(mct_gsMap)             , pointer :: gsMap
   type(mct_gGrid)             , pointer :: dom
   type(mct_gsMap)             , pointer :: gsMap_r
   type(mct_gsMap)             , pointer :: gsMap_s
   type(mct_gGrid)             , pointer :: dom_r
   type(mct_gGrid)             , pointer :: dom_s
   type(seq_infodata_type)     , pointer :: infodata  ! Input init object
   integer                               :: rc, urc

   type(ESMF_Array)                      :: x2da, d2xa, d2xa_r, x2da_s, d2xa_s
   type(ESMF_DistGrid)                   :: distgrid, distgrid_r, distgrid_s
   integer(IN),allocatable               :: gindex(:)     ! data buffer: global index data
   integer(IN),allocatable               :: gindex_r(:)   ! data buffer: global index data
   integer(IN),allocatable               :: gindex_s(:)   ! data buffer: global index data
   integer                               :: gsize_l, gsize_r, gsize_s, nx_l, ny_l, nx_r, ny_r, nx_s, ny_s

   character(*),parameter :: subName = "(lnd_init_mct) "
   !----------------------------------------------------------
   
   !----------------------------------------------------------------------
   ! Determine cdata points
   !----------------------------------------------------------------------

   call seq_cdata_setptrs(cdata, ID=LNDID, mpicom=mpicom, &
        gsMap=gsMap, dom=dom, infodata=infodata)
   call seq_cdata_setptrs(cdata_r, gsMap=gsMap_r, dom=dom_r) 
   call seq_cdata_setptrs(cdata_s, gsMap=gsMap_s, dom=dom_s) 

    call mpi_comm_rank(mpicom, my_task, rc)
    logUnit = 6

    ! Set up States
    import_state = generate_infodata_state(infodata, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    export_state = generate_infodata_state(infodata, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! call into ESMF init method
    call ESMF_GridCompInitialize(lnd_comp, importState=import_state, exportState=export_state, clock=EClock, userRc=urc, rc=rc)
    if(urc /= ESMF_SUCCESS) call ESMF_Finalize(rc=urc, terminationflag=ESMF_ABORT)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! copy export_state to infodata
    call state_to_infodata(export_state, infodata, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! extract esmf arrays
    call ESMF_StateGet(export_state, itemName="d2x", array=d2xa, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(export_state, itemName="d2x_r", array=d2xa_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(export_state, itemName="d2x_s", array=d2xa_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(import_state, itemName="x2d", array=x2da, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateGet(import_state, itemName="x2d_s", array=x2da_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   ! Initialize MCT gsMap 
    call ESMF_AttributeGet(export_state, name="gsize_l", value=gsize_l, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="gsize_r", value=gsize_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="gsize_s", value=gsize_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call ESMF_AttributeGet(export_state, name="lnd_nx", value=nx_l, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="lnd_ny", value=ny_l, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="rof_nx", value=nx_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="rof_ny", value=ny_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="sno_nx", value=nx_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_AttributeGet(export_state, name="sno_ny", value=ny_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! lnd
    call create_gsmap(d2xa, nx_l, ny_l, mpicom, LNDID, gsMap, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(nx_l*ny_l > 0) call esmf2mct_domain(export_state, mpicom, gsMap, dom, "domain", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    ! runoff
    call create_gsmap(d2xa_r, nx_r, ny_r, mpicom, LNDID, gsMap_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(nx_r*ny_r > 0) call esmf2mct_domain(export_state, mpicom, gsMap_r, dom_r, "domain_r", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    ! snow
    call create_gsmap(d2xa_s, nx_s, ny_s, mpicom, LNDID, gsMap_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    if(nx_s*ny_s > 0) call esmf2mct_domain(export_state, mpicom, gsMap_s, dom_s, "domain_s", rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! copy data from esmf to mct 
    call esmf2mct_init(d2xa, d2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call esmf2mct_copy(d2xa, d2x, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
  
    call esmf2mct_init(d2xa_r, d2x_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call esmf2mct_copy(d2xa_r, d2x_r, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    call esmf2mct_init(d2xa_s, s2x_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call esmf2mct_copy(d2xa_s, s2x_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)


    call esmf2mct_init(x2da, x2d, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call mct_aVect_zero(x2d)

    call esmf2mct_init(x2da_s, x2s_s, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call mct_aVect_zero(x2s_s)

end subroutine lnd_init_mct

!===============================================================================

subroutine lnd_run_mct( EClock, cdata, x2d, d2x, cdata_r, d2x_r, cdata_s, x2s_s, s2x_s)

  !----- arguments -----
   type(ESMF_Clock)            , intent(inout) :: EClock
   type(seq_cdata)             , intent(inout) :: cdata
   type(mct_aVect)             , intent(inout) :: x2d, d2x
   type(seq_cdata)             , intent(inout) :: cdata_r
   type(mct_aVect)             , intent(inout) :: d2x_r
   type(seq_cdata)             , intent(inout) :: cdata_s
   type(mct_aVect)             , intent(inout) :: x2s_s
   type(mct_aVect)             , intent(inout) :: s2x_s
 
   !----- local -----
   type(seq_infodata_type), pointer :: infodata
   type(ESMF_Array)                 :: d2xa, x2da, d2xa_r, d2xa_s
   integer                          :: rc, urc
   !----------------------------------------------------------------------------
 
   call seq_cdata_setptrs(cdata, infodata=infodata)
   call update_infodata_state(infodata, export_state, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
   call ESMF_GridCompRun(lnd_comp, importState=import_state, exportState=export_state, clock=EClock, userRc=urc, rc=rc)
   if(urc /= ESMF_SUCCESS) call ESMF_Finalize(rc=urc, terminationflag=ESMF_ABORT)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    
   ! convert state back to infodata, the new nextsw_cday is updated in infodata
   call state_to_infodata(export_state, infodata, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
   ! copy values back to d2x, d2x_r, and d2x_s
   call ESMF_StateGet(export_state, itemName="d2x", array=d2xa, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call esmf2mct_copy(d2xa, d2x, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
 
   call ESMF_StateGet(export_state, itemName="d2x_r", array=d2xa_r, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call esmf2mct_copy(d2xa_r, d2x_r, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

   call ESMF_StateGet(export_state, itemName="d2x_s", array=d2xa_s, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
   call esmf2mct_copy(d2xa_s, s2x_s, rc=rc)
   if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

end subroutine lnd_run_mct

!===============================================================================

subroutine lnd_final_mct( )

    integer             :: rc, urc
    !----------------------------------------------------------------------------
    ! Finalize routine 
    !----------------------------------------------------------------------------
    
    call ESMF_GridCompFinalize(lnd_comp, importState=import_state, exportState=export_state, userRc=urc, rc=rc)
    if(urc /= ESMF_SUCCESS) call ESMF_Finalize(rc=urc, terminationflag=ESMF_ABORT)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    ! destroy component and states
    call ESMF_StateDestroy(import_state, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_StateDestroy(export_state, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)
    call ESMF_GridCompDestroy(lnd_comp, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

end subroutine lnd_final_mct

!===============================================================================

subroutine create_gsmap(array, ni, nj, mpicom, COMPID, gsMap, rc)

    type(ESMF_Array), intent(inout)        :: array
    integer, intent(in)                    :: ni, nj, mpicom, COMPID
    type(mct_gsMap), intent(inout)         :: gsMap
    integer, intent(out)                   :: rc

    ! local
    integer              :: gsize, lsize, npes, ierr, count, n,k,i,j
    integer, allocatable :: start(:), length(:), pe_loc(:), minIndexPDimPDe(:,:), maxIndexPDimPDe(:,:)
    type(ESMF_DistGrid)  :: distgrid

    rc = ESMF_SUCCESS

    gsize = ni*nj
    ! don't do anything if gsize = 0, i.e. there is no grid
    if (gsize < 1) return

    call mpi_comm_size(mpicom,npes,ierr)
    allocate(start(npes),length(npes),pe_loc(npes))
    start = 0
    length = 0

    call ESMF_ArrayGet(array, distgrid=distgrid, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    allocate(minIndexPDimPDe(1,npes), maxIndexPDimPDe(1, npes))
    call ESMF_DistGridGet(distgrid, minIndexPDimPDe=minIndexPDimPDe, maxIndexPDimPDe=maxIndexPDimPDe, rc=rc)
    if(rc /= ESMF_SUCCESS) call ESMF_Finalize(rc=rc, terminationflag=ESMF_ABORT)

    do i = 1, npes
        start(i) = minIndexPDimPDe(1,i)
        length(i) = maxIndexPDimPDe(1,i) - minIndexPDimPDe(1,i) + 1
        pe_loc(i) = i - 1
    enddo
    deallocate(minIndexPDimPDe, maxIndexPDimPDe)
   
    ! create gsMap 
    call mct_gsMap_init( gsMap, COMPID, npes, gsize, start, length, pe_loc)

end subroutine create_gsmap

end module lnd_comp_mct
