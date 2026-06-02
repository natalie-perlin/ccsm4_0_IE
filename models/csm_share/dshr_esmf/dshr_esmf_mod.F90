module dshr_esmf_mod
#ifdef USE_ESMF_LIB

use ESMF_Mod
use dshr_domain
use dshr_bundle
use mct_mod

use shr_kind_mod, only: IN=>shr_kind_IN, R8=>shr_kind_R8
use shr_mpi_mod, only: shr_mpi_bcast
use shr_sys_mod, only: shr_sys_abort, shr_sys_flush
use shr_string_mod, only: shr_string_listGetName
use esmfshr_mod

implicit none

public dshr_DistGrid_init
!public dshr_domain_init
public dshr_domain_arr
public dshr_domain_arr_d

interface dshr_domain_init
    module procedure dshr_domain_init_d ! distributed
    module procedure dshr_domain_init_s ! single pe scatter
end interface dshr_domain_init

private

contains

!--------------------------------------------------------------------------
function dshr_DistGrid_init(domain, rc )

  implicit none

  !----- arguments -----
  type(dshr_domain_domainType), intent(in) :: domain   ! domain data
  integer, intent(out), optional           :: rc
  
  ! return
  type(ESMF_DistGrid)     :: dshr_DistGrid_init

  !----- local -----
  integer(IN)             :: n,i,j         ! indices 
  integer(IN)             :: ni,nj         ! data array dimensions, local
  real(R8)   ,allocatable :: index(:,:)    ! domain data: cell index
  integer(IN),allocatable :: gindex(:)     ! data buffer: global index data
  integer                 :: localrc

!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT global seg map
!-------------------------------------------------------------------------------

  if(present(rc)) rc = ESMF_SUCCESS

  call dshr_domain_getDims(domain ,ni ,nj )

  allocate(index(ni,nj),gindex(ni*nj), stat=localrc)
  if(localrc /= 0) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  call dshr_domain_getData(domain,index,"index")

  n=0                                                                                    
  do j=1,nj
  do i=1,ni
     n=n+1                                                                               
     gindex(n) = index(i,j)
  enddo  
  enddo  

  dshr_DistGrid_init = mct2esmf_init(gindex, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)
  
  deallocate(index,gindex)
  
  if(present(rc)) rc = ESMF_SUCCESS
end function dshr_DistGrid_init

!===============================================================================
subroutine dshr_domain_init_d(distgrid, domain, state, domain_name, rc)

  implicit none

  !----- arguments -----
  type(ESMF_DistGrid), intent(in)          :: distgrid
  type(dshr_domain_domainType), intent(in) :: domain
  type(ESMF_State), intent(inout)          :: state
  character(len=*), intent(in)             :: domain_name
  integer, intent(out), optional           :: rc

  !----- local -----
  integer(IN)          :: n,j,i      ! indices	
  integer(IN)          :: ni,nj      ! sizes

  real(R8),    pointer :: fptr (:,:)
  
  real(R8)   , pointer :: grid2d(:,:)! temporary
  integer, parameter   :: nf = 6
  character(len=5), dimension(nf)         :: gbuf_names = (/"lat  ", "lon  ", "area ", &
                                          "aream", "mask ", "frac "/)
  type(ESMF_Array), dimension(nf)         :: array_refs
  integer                                 :: localrc, ii
  type(ESMF_ArrayBundle)                  :: arraybundle
 
!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  if(present(rc)) rc = ESMF_SUCCESS
  
  call dshr_domain_getDims(domain, ni, nj)
  allocate(grid2d(ni,nj), stat=localrc)
  if(localrc /= 0) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  do ii = 1, nf
      array_refs(ii) = mct2esmf_init(distgrid, attname=trim(gbuf_names(ii)), rc=localrc)
      if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)
      call ESMF_ArrayGet(array_refs(ii), localDe=0, farrayPtr=fptr, rc=localrc)
      if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

      if(ii /= nf .and. ii /= nf-1) then
        fptr = -9999.0_R8
      else
        fptr = 0.0_R8
      endif

      ! no aream for dshr domain
      if(ii /= 4) then
          call dshr_domain_getData(domain, grid2d, trim(gbuf_names(ii))  )

          n=0                                                                                    
          do j=1,nj
          do i=1,ni
             n=n+1                                                                               
             fptr(1, n) = grid2d(i,j)
          enddo
          enddo
      endif
  enddo

  ! add the domain items to state
  arraybundle = ESMF_ArrayBundleCreate(array_refs, arrayCount=nf, name=domain_name, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  call ESMF_StateAdd(state, arraybundle, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  ! Deallocate dynamic memory
  
  deallocate(grid2d)

end subroutine dshr_domain_init_d

!===============================================================================
subroutine dshr_domain_init_s(distgrid, mpicom, master_task, domain, state, domain_name, rc)

  implicit none

  !----- arguments -----
  type(ESMF_DistGrid), intent(in)          :: distgrid
  integer, intent(in)                      :: mpicom, master_task
  type(dshr_domain_domainType), intent(in) :: domain
  type(ESMF_State), intent(inout)          :: state
  character(len=*), intent(in)             :: domain_name
  integer, intent(out), optional           :: rc

  !----- local -----
  integer(IN)          :: n,j,i      ! indices	
  integer(IN)          :: ni,nj      ! sizes

  real(R8),    pointer :: fptr (:,:)
  
  real(R8)   , pointer :: grid2d(:,:)! temporary
  integer, parameter   :: nf = 6
  character(len=5), dimension(nf)         :: gbuf_names = (/"lat  ", "lon  ", "area ", &
                                          "aream", "mask ", "frac "/)
  type(ESMF_Array), dimension(nf)         :: array_refs
  integer                                 :: localrc, ii, my_rank, gsize
  type(ESMF_ArrayBundle)                  :: arraybundle
 
!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  if(present(rc)) rc = ESMF_SUCCESS
  
  call mpi_comm_rank(mpicom, my_rank, localrc)
  if(my_rank == master_task) then
      call dshr_domain_getDims(domain, ni, nj)
  endif
  call shr_mpi_bcast(ni,mpicom)
  call shr_mpi_bcast(nj,mpicom)
  gsize = ni*nj
  if (gsize < 1) return

  allocate(grid2d(ni,nj), fptr(1, gsize), stat=localrc)
  if(localrc /= 0) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  do ii = 1, nf
      array_refs(ii) = mct2esmf_init(distgrid, attname=trim(gbuf_names(ii)), rc=localrc)
      if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

      ! no aream for dshr domain
      if(ii /= nf .and. ii /= nf-1) then
        fptr = -9999.0_R8
      else
        fptr = 0.0_R8
      endif

      ! no aream for dshr domain
      if(ii /= 4) then
          if(my_rank == master_task) then
              call dshr_domain_getData(domain, grid2d, trim(gbuf_names(ii))  )
              n=0                                                                                    
              do j=1,nj
              do i=1,ni
                 n=n+1                                                                               
                 fptr(1, n) = grid2d(i,j)
              enddo
              enddo
          endif
      endif
      call ESMF_ArrayScatter(array_refs(ii), farray=fptr, rootPet=0, rc=localrc)
      if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)
  enddo

  ! add the domain items to state
  arraybundle = ESMF_ArrayBundleCreate(array_refs, arrayCount=nf, name=domain_name, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  call ESMF_StateAdd(state, arraybundle, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  ! Deallocate dynamic memory
  
  deallocate(grid2d, fptr)

end subroutine dshr_domain_init_s

!===============================================================================
subroutine dshr_domain_arr(distgrid, mpicom, master_task, domain, state, domain_name, rc)

  implicit none

  !----- arguments -----
  type(ESMF_DistGrid), intent(in)          :: distgrid
  integer, intent(in)                      :: mpicom, master_task
  type(dshr_domain_domainType), intent(in) :: domain
  type(ESMF_State), intent(inout)          :: state
  character(len=*), intent(in)             :: domain_name
  integer, intent(out), optional           :: rc

  !----- local -----
  integer(IN)          :: n,j,i      ! indices	
  integer(IN)          :: ni,nj      ! sizes

  integer, parameter   :: nflds_dom = 7
  character(len=*), parameter :: seq_flds_dom_fields = 'lat:lon:area:aream:mask:frac:ascale'

  integer              :: localrc, ii, my_rank, gsize
  type(ESMF_Array)     :: array
  real(R8)   , pointer :: grid2d(:,:)! temporary
  real(R8),    pointer :: fptr (:,:)
  character(len=64) :: name
 
!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  if(present(rc)) rc = ESMF_SUCCESS
  
  call mpi_comm_rank(mpicom, my_rank, localrc)
  if(my_rank == master_task) then
      call dshr_domain_getDims(domain, ni, nj)
  endif
  call shr_mpi_bcast(ni,mpicom)
  call shr_mpi_bcast(nj,mpicom)
  gsize = ni*nj

  array = mct2esmf_init(distgrid,attname=seq_flds_dom_fields, name=trim(domain_name),rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  if (gsize > 0) then

     allocate(fptr(nflds_dom, gsize), stat=localrc)
     if(localrc /= 0) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

     do ii = 1, nflds_dom

        if(ii == 5 .or. ii == 6) then
           fptr(ii,:) = 0.0_R8
        else
           fptr(ii,:) = -9999.0_R8
        endif

        ! no aream for dshr domain
        if (my_rank == master_task) then
           call shr_string_listGetName(seq_flds_dom_fields,ii,name)
           if (trim(name) /= 'aream' .and. trim(name) /= 'ascale') then
              call dshr_domain_assignPtr(domain, trim(name), grid2d)
              n=0                                                                                    
              do j=1,nj
              do i=1,ni
                 n=n+1                                                                               
                 fptr(ii, n) = grid2d(i,j)
              enddo
              enddo
           endif
        endif
     enddo

     call ESMF_ArrayScatter(array, farray=fptr, rootPet=0, rc=localrc)
     if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

     deallocate(fptr)

  endif

  call ESMF_StateAdd(state, array, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

  ! Deallocate dynamic memory
  
end subroutine dshr_domain_arr
!===============================================================================
subroutine dshr_domain_arr_d(distgrid, domain, state, domain_name, rc)

  implicit none

  !----- arguments -----
  type(ESMF_DistGrid), intent(in)          :: distgrid
  type(dshr_domain_domainType), intent(in) :: domain
  type(ESMF_State), intent(inout)          :: state
  character(len=*), intent(in)             :: domain_name
  integer, intent(out), optional           :: rc

  !----- local -----
  integer(IN)          :: n,j,i      ! indices	
  integer(IN)          :: ni,nj      ! sizes

  integer, parameter   :: nflds_dom = 7
  character(len=*), parameter :: seq_flds_dom_fields = 'lat:lon:area:aream:mask:frac:ascale'

  integer              :: localrc, ii, gsize
  type(ESMF_Array)     :: array
  real(R8)   , pointer :: grid2d(:,:)! temporary
  real(R8),    pointer :: fptr (:,:)
  character(len=64) :: name
 
!-------------------------------------------------------------------------------
! PURPOSE:  Determine MCT domain
!-------------------------------------------------------------------------------

  if(present(rc)) rc = ESMF_SUCCESS
  
  call dshr_domain_getDims(domain, ni, nj)

  array = mct2esmf_init(distgrid,attname=seq_flds_dom_fields, name=trim(domain_name),rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)
  call ESMF_ArrayGet(array, localDe=0, farrayPtr=fptr, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

!!  if (gsize > 0) then

     do ii = 1, nflds_dom

        if(ii == 5 .or. ii == 6) then
           fptr(ii,:) = 0.0_R8
        else
           fptr(ii,:) = -9999.0_R8
        endif

        ! no aream for dshr domain
!!        if (my_rank == master_task) then
           call shr_string_listGetName(seq_flds_dom_fields,ii,name)
           if (trim(name) /= 'aream' .and. trim(name) /= 'ascale') then
              call dshr_domain_assignPtr(domain, trim(name), grid2d)
              n=0                                                                                    
              do j=1,nj
              do i=1,ni
                 n=n+1                                                                               
                 fptr(ii, n) = grid2d(i,j)
              enddo
              enddo
           endif
!!        endif
     enddo

!!     call ESMF_ArrayScatter(array, farray=fptr, rootPet=0, rc=localrc)
!!     if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

!!  endif

  call ESMF_StateAdd(state, array, rc=localrc)
  if (localrc /= ESMF_SUCCESS) call ESMF_Finalize(rc=localrc, terminationflag=ESMF_ABORT)

end subroutine dshr_domain_arr_d

#endif
end module dshr_esmf_mod
