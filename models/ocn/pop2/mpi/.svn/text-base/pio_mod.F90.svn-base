module pio_mod

#define _CHECK 1
    !--------------
    use kinds_mod
    !--------------
    use blocks
    !--------------
    use communicate
    !--------------
    use domain
    !--------------
    use constants
    !--------------
     use POP_IOUnitsMod, only: POP_stdout



#ifdef USEPIO

    !--------------
    use pio, only: PIO_init, PIO_initDecomp, &               ! _EXTERNAL
        PIO_OpenFile, PIO_CreateFile, PIO_CloseFile, &       ! _EXTERNAL
        PIO_write_darray, PIO_read_darray, PIO_setIOType, &  ! _EXTERNAL
	PIO_numToRead,PIO_numToWrite, &                      ! _EXTERNAL
        File_desc_t, IO_desc_t, Var_desc_t, iotype_pbinary, & ! _EXTERNAL
        PIO_rearr_none,PIO_double, PIO_real, PIO_int,iosystem_desc_t  ! _EXTERNAL
    !--------------
    use pioglobal, only: PIO_desc,IOdesc_r8,IOdesc_r4,IOdesc_i4

#endif

    !--------------
    use check_mod, only: checkpattern
    !--------------
    use sort_mod, only: MergeSort
    !--------------

    use domain_size
    
    implicit none
    include 'mpif.h'
    private
    save
    
    public :: init_pio
    public :: Copyto2D, Copyto1D
   
    public :: Copyto1D_real8, Copyto1D_real4,Copyto1D_int

    interface Copyto2D
       module procedure Copyto2D_real8, &
			Copyto2D_real4, &
			Copyto2D_int
    end interface

    interface Copyto1D
       module procedure Copyto1D_real8,   &
			Copyto1D_real8v2, &
			Copyto1D_real4,   &
			Copyto1D_int
    end interface

    interface SetInterior
       module procedure SetInterior_r8, &
			SetInterior_r4, &
			SetInterior_i4
    end interface

    public :: CheckInterior

    interface CheckInterior
       module procedure CheckInterior_r8
    end interface


#ifdef USEPIO
   integer (int_kind), parameter, public :: &
      max_blocks_land = (max_blocks_clinic/2) + 1
    integer(i4), parameter, public :: & ! size of linear buffer
       maxLinear = nx_block*ny_block*(max_blocks_clinic+max_blocks_land)
#else
    integer(i4), parameter, public :: & ! size of linear buffer
       maxLinear = nx_block*ny_block*(max_blocks_clinic)
#endif

    integer(i4), public :: numLinearR,numLinearW

    type, public :: index_t
       sequence
       integer(i4) :: ia(maxLinear)
       integer(i4) :: ja(maxLinear)
       integer(i4) :: ib(maxLinear)
    end type 

   type (index_t) :: indxR,indxW

!EOP    
!BOC    

contains 

   subroutine init_pio

#ifdef USEPIO
    type (Var_desc_t) :: testW_r8,testR_r8, &
			 testW_r4,testR_r4, &
			 testW_i4,testR_i4

    integer(i4), parameter :: BigValue = 1000

    integer(i4) :: stride
    character(len=80) :: fname_jmd

    real(r8), dimension(nx_block,ny_block,max_blocks_clinic) :: test_dbl,test_dbl_read
    real(r4), dimension(nx_block,ny_block,max_blocks_clinic) :: test_real,test_real_read
    integer(i4), dimension(nx_block,ny_block,max_blocks_clinic) :: test_int,test_int_read

    real(r8), allocatable     :: buf_dbl(:),  buf_dbl_read(:)
    real(r4), allocatable     :: buf_real(:), buf_real_read(:)
    integer(i4), allocatable  :: buf_int(:),  buf_int_read(:)

    integer(i4), allocatable :: compDOF(:)
    integer(i4), allocatable :: ioDofR(:),displaceR(:)
    integer(i4), allocatable :: ioDofW(:),displaceW(:)

    type (File_desc_t) :: File

    integer(i4) :: iostat
    integer(i4) :: ierr
    integer(i4) :: num_aggregator, base
    integer(i4) :: iotype, gLength, lLength, nprocs
    integer(i4) :: lenBLOCK
    integer(i4) :: startIO(2), cntIO(2),start(2),cnt(2), &
		   startCOMP(2), cntCOMP(2)

     real (r8) :: lsum,gsum

    integer(i4) :: dims(2)
    integer(i4) :: lLengthR,lLengthW

    logical(i4),parameter :: DoR8 = .TRUE.
    logical(i4),parameter :: DoR4 = .FALSE.
    logical(i4),parameter :: DoI4 = .FALSE.
   


   stride = 1
   nprocs = get_num_procs()
   num_aggregator = 8
   base = 0
   iotype = iotype_pbinary
   call PIO_init(my_task,MPI_COMM_OCN, nprocs,num_aggregator, stride,PIO_rearr_none,PIO_desc,base)
   fname_jmd = 'foo.bin'

   lLength = maxLinear
!   lenBLOCK = block_size_x
   lenBLOCK = 1

   allocate(ioDofR(lLength))
   allocate(displaceR(lLength/lenBLOCK))
   allocate(ioDofW(lLength))
   allocate(compDOF(lLength))
   allocate(displaceW(lLength/lenBLOCK))

   dims(1) = nx_global; dims(2) = ny_global
   !----------------------------
   call createGDOF(PIO_desc,dims,lenBLOCK,ioDofR,ioDofW)

   !---------------------------------------
   ! computational degrees of freedom equal 
   ! to the I/O DOFs for Read OP
   !---------------------------------------
   compDOF(:)=ioDofR(:)
   !--------------------------------------------
   ! The following is only for the binary files 
   !--------------------------------------------
   if(DoR8) call PIO_initDecomp(PIO_desc,PIO_double,  dims,lenBLOCK, compDOF(1:numLinearR), &
	ioDofR(1:numLinearR),ioDofW(1:numLinearW),IOdesc_r8)
   if(DoR4) call PIO_initDecomp(PIO_desc,PIO_real,  dims,lenBLOCK,compDOF(1:numLinearR), &
	ioDofR(1:numLinearR),ioDofW(1:numLinearW),IOdesc_r4)
   if(DoI4) call PIO_initDecomp(PIO_desc,PIO_int,dims,lenBLOCK,compDOF(1:numLinearR), &
	ioDofR(1:numLinearR),ioDofW(1:numLinearW),IOdesc_i4)

   deallocate(displaceR,displaceW,ioDofR,ioDofW,compDOF)

#ifdef _CHECK
   ierr = PIO_CreateFile(PIO_desc,File,iotype, fname_jmd)

   lLengthW = PIO_numToWrite(IODesc_r8)
   lLengthR = PIO_numToRead(IODesc_r8)

   !-----------------------------
   ! allocate all the 1D buffers
   !-----------------------------
   if(DoR8) allocate(buf_dbl(lLengthW), buf_dbl_read(lLengthR))
   if(DoI4) allocate(buf_int(lLengthW), buf_int_read(lLengthR))
   if(DoR4) allocate(buf_real(lLengthW),buf_real_read(lLengthR))

   !----------------------
   ! set the test pattern 
   !----------------------
   if(DoR8) then 
     test_dbl=real(BigValue,kind=r8);      
     call SetInterior(test_dbl,real(my_task,kind=r8))
     test_dbl_read=real(BigValue,kind=r8);
   endif

   if(DoR4) then 
     test_real=real(BigValue,kind=r4);      
     call SetInterior(test_real,real(my_task,kind=r4))
     test_real_read=real(BigValue,kind=r4);
   endif

   if(DoI4) then 
     test_int=BigValue;      
     call SetInterior(test_int,my_task)
     test_int_read=BigValue;
   endif


   if(DoR8) buf_dbl_read(:)  = real(BigValue,kind=r8)
   if(DoR4) buf_real_read(:) = real(BigValue,kind=r4)
   if(DoI4) buf_int_read(:)  = BigValue


   !----------------------
   ! write the fields out
   !----------------------
   if(DoR8) then 
      call CopyTo1D(test_dbl,buf_dbl);   call PIO_write_darray(File,testW_r8,IOdesc_r8,buf_dbl,iostat)
   endif
   if(DoR4) then
      call CopyTo1D(test_real,buf_real); call PIO_write_darray(File,testW_r4,IOdesc_r4,buf_real,iostat)
   endif
   if(DoI4) then 
       call CopyTo1D(test_int,buf_int);   call PIO_write_darray(File,testW_i4,IOdesc_i4,buf_int,iostat)
   endif

   call PIO_CloseFile(File)

   !-------------------------------------
   ! Open the file back up and check data
   !-------------------------------------
   call MPI_Barrier(MPI_COMM_OCN,ierr)
   ierr = PIO_OpenFile(PIO_desc,File,iotype, fname_jmd)
   if(DoR8) then 
      call PIO_read_darray(File,testR_r8,IOdesc_r8,buf_dbl_read,iostat); call CopyTo2D(buf_dbl_read,test_dbl_read)
   endif
   if(DoR4) then 
      call PIO_read_darray(File,testR_r4,IOdesc_r8,buf_real_read,iostat); call CopyTo2D(buf_real_read,test_real_read)
   endif
   if(DoI4) then 
      call PIO_read_darray(File,testR_i4,IOdesc_i4,buf_int_read,iostat); call CopyTo2D(buf_int_read,test_int_read) 
   endif

   !--------------------------------------
   ! Check the Pattern
   !--------------------------------------
   if(DoR8) call checkpattern(fname_jmd,test_dbl,  test_dbl_read)
   if(DoR4) call checkpattern(fname_jmd,test_real, test_real_read)
   if(DoI4) call checkpattern(fname_jmd,test_int,  test_int_read)

   call PIO_CloseFile(File)
   call MPI_Barrier(MPI_COMM_OCN,ierr)

   if(DoR8) deallocate(buf_dbl)
   if(DoR4) deallocate(buf_real)
   if(DOI4) deallocate(buf_int)

#endif
   if(my_task == master_task) then 
       write(POP_stdout,*) 'init_pio:  Using the Parallel I/O library (PIO) for binary disk IO'
   endif



!-----------------------------------------------------------------------
!EOC
#endif
 end subroutine init_pio


    subroutine CheckInterior_r8(message,wr_array,rd_array)

      character(len=*) :: message
      real(r8) :: wr_array(:,:,:)
      real(r8) :: rd_array(:,:,:)
      

      real(r8), pointer :: diff(:,:,:)
      real(r8) :: lsum,gsum
      type (block) :: thisblock
      integer(i4) :: iblock,ib,ie,jb,je
      
      integer(i4) :: ierr,cbad,rank
      integer(i4) :: len1,len2,len3
   
      len1 = SIZE(wr_array,dim=1)
      len2 = SIZE(wr_array,dim=2)
      len3 = SIZE(wr_array,dim=3)

      allocate(diff(len1,len2,len3))
      diff = 0.0d0 
      do iblock = 1,nblocks_clinic
         thisblock = get_block(blocks_clinic(iblock),iblock)
         ib = thisblock%ib;ie=thisblock%ie
         jb = thisblock%jb;je=thisblock%je
	 diff(ib:ie,jb:je,iblock) = wr_array(ib:ie,jb:je,iblock) - rd_array(ib:ie,jb:je,iblock)
       enddo
       lsum = SUM(diff)
       cbad = COUNT(diff .ne. 0.0)

       call MPI_Allreduce(lsum,gsum,1,MPI_REAL8,MPI_SUM,MPI_COMM_WORLD,ierr)
       if(gsum .ne. 0.0) then
           call MPI_COMM_rank(MPI_COMM_WORLD,rank,ierr)
           write(POP_stdout,*) 'IAM: ', rank,trim(message),' Error dected for correctness test(3D,R8): ',lsum,' # bad: ',cbad
       endif
       deallocate(diff)

    end subroutine  CheckInterior_r8
    
    subroutine SetInterior_r8(data,value)
       real(r8) ,intent(inout) :: data(:,:,:)
       real(r8) ,intent(in) :: value
   
       type (block) :: thisblock
       integer(i4) :: iblock,ib,ie,jb,je
  
       do iblock = 1,nblocks_clinic
	     thisblock = get_block(blocks_clinic(iblock),iblock)
             ib = thisblock%ib;ie=thisblock%ie
             jb = thisblock%jb;je=thisblock%je
	     call RANDOM_NUMBER(data(ib:ie,jb:je,iblock))
       enddo

    end subroutine SetInterior_r8

    subroutine SetInterior_r4(data,value)
       real(r4) ,intent(inout) :: data(:,:,:)
       real(r4) ,intent(in) :: value
   
       type (block) :: thisblock
       integer(i4) :: iblock,ib,ie,jb,je
  
       do iblock = 1,nblocks_clinic
	     thisblock = get_block(blocks_clinic(iblock),iblock)
             ib = thisblock%ib;ie=thisblock%ie
             jb = thisblock%jb;je=thisblock%je
	     call RANDOM_NUMBER(data(ib:ie,jb:je,iblock))
       enddo

    end subroutine SetInterior_r4

    subroutine SetInterior_i4(data,value)
       integer(i4) ,intent(inout) :: data(:,:,:)
       integer(i4) ,intent(in) :: value
   
       type (block) :: thisblock
       integer(i4) :: iblock,ib,ie,jb,je
  
       do iblock = 1,nblocks_clinic
	     thisblock = get_block(blocks_clinic(iblock),iblock)
             ib = thisblock%ib;ie=thisblock%ie
             jb = thisblock%jb;je=thisblock%je
	     data(ib:ie,jb:je,iblock) = value
       enddo

    end subroutine SetInterior_i4

#ifdef USEPIO
      subroutine createGDOF(PIO_desc,dims,bsize_x,ioDofR,ioDofW)

       implicit none

       type (iosystem_desc_t), intent(inout) :: PIO_desc
       integer(i4), intent(in) :: dims(:)
       integer(i4), intent(in) :: bsize_x
       integer(i4), intent(inout) :: ioDofR(:)
       integer(i4), intent(inout) :: ioDofW(:)

       integer(i4) :: nDofW,nDofR
       integer(i4) :: bid,one
       integer(i4) :: io_rank
       integer(i4) :: i,j,iiw,iir
       integer(i4) :: lenBLOCKS,numBLOCKS
       integer(i4) :: ib,ie,jb,je
       integer(i4) :: nx_global,ny_global,ndims
       type (block) :: thisblock
       integer(i4) :: count,dis
       integer(i4) :: iblock
       integer(i4) :: ig,jg
       integer(i4), allocatable :: indxOrderR(:),indxOrderW(:)
       integer(i4) :: dof_tmp, ierr

       logical :: Debug = .FALSE.
       type (index_t) :: indxTr,indxTw

       nx_global = dims(1);ny_global = dims(2)

       nDofR = SIZE(ioDofR)
       nDofW = SIZE(ioDofW)

       allocate(indxOrderR(nDofR))
       allocate(indxOrderW(nDofW))

       ioDofR=0; ioDofW=0

       iir = 1
       do iblock = 1,nblocks_clinic

          thisblock = get_block(blocks_clinic(iblock),iblock)

          !-------------------------
          ! Read in halo from disk
          !-------------------------
          do j=1,ny_block
             do i=1,nx_block

		ig = thisblock%i_glob(i);jg = thisblock%j_glob(j) 
	        if((ig .ge. 1) .and. (ig .le. nx_global) .and. &
		   (jg .ge. 1) .and. (jg .le. ny_global) ) then
                   dof_tmp = ig + (jg-1)*nx_global
                   indxTr%ia(iir)=i;indxTr%ja(iir)=j;indxTr%ib(iir)=iblock
                   ioDofR(iir) = dof_tmp;indxOrderR(iir)=iir
                   iir=iir+1
                endif
             enddo
          enddo
       enddo
       numLinearR=iir-1

       iiw = 1
       do iblock = 1,nblocks_clinic

          thisblock = get_block(blocks_clinic(iblock),iblock)
          ib = thisblock%ib;ie=thisblock%ie
          jb = thisblock%jb;je=thisblock%je

          !-------------------------------------
          ! create a global indexing for the IO
          ! degree of freedom
          !-------------------------------------
          do j=jb,je
             do i=ib,ie
                dof_tmp = thisblock%i_glob(i) + (thisblock%j_glob(j)-1)*nx_global
                indxTw%ia(iiw)=i;indxTw%ja(iiw)=j;indxTw%ib(iiw)=iblock
                ioDofW(iiw) = dof_tmp;indxOrderW(iiw)=iiw
                iiw=iiw+1
             enddo
          enddo
       enddo

!JMD       write(*,*) 'IAM: ',PIO_desc%comp_rank,' Number of land blocks: ',nblocks_land
       if(nblocks_land >0 ) then 
         !-------------------------
         ! Include the land blocks 
         !-------------------------
         do iblock = 1,nblocks_land
            thisblock = get_block(blocks_land(iblock),iblock)
            ib = thisblock%ib;ie=thisblock%ie
            jb = thisblock%jb;je=thisblock%je

            do j=jb,je
               do i=ib,ie
                  dof_tmp = thisblock%i_glob(i) + (thisblock%j_glob(j)-1)*nx_global
                  indxTw%ia(iiw)=i;indxTw%ja(iiw)=j;indxTw%ib(iiw)=-iblock
		  ioDofW(iiw) = dof_tmp;indxOrderW(iiw)=iiw
                  iiw=iiw+1
               enddo
            enddo

         enddo
       endif
       numLinearW=iiw-1

       call MergeSort(ioDofR(1:numLinearR),indxOrderR(1:numLinearR))
       call MergeSort(ioDofW(1:numLinearW),indxOrderW(1:numLinearW))

       !------------------------------
       ! Reorder the index for Read OP
       !------------------------------
       do i=1,numLinearR
          indxR%ia(i) = indxTr%ia(indxOrderR(i))
          indxR%ja(i) = indxTr%ja(indxOrderR(i))
          indxR%ib(i) = indxTr%ib(indxOrderR(i))
       enddo

       !--------------------------------
       ! Reorder the index for Write OP
       !--------------------------------
       do i=1,numLinearW
          indxW%ia(i) = indxTw%ia(indxOrderW(i))
          indxW%ja(i) = indxTw%ja(indxOrderW(i))
          indxW%ib(i) = indxTw%ib(indxOrderW(i))
       enddo

    end subroutine createGDOF
#endif

    subroutine Copyto1D_real8(src,dest)

       real(r8), intent(in) :: src(nx_block,ny_block,max_blocks_clinic)
       real(r8), intent(out) :: dest(:)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock

!       write(*,*) 'Copyto1D_real8: numLinearW: ',numLinearW
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
       do ii=1,numLinearW
          i=indxW%ia(ii);j=indxW%ja(ii);ib=indxW%ib(ii)
          if(ib > 0) dest(ii) = src(i,j,ib)
       enddo

    end subroutine Copyto1D_real8

    subroutine Copyto1D_real8v2(src,k,dest)

       real(r8), intent(in) :: src(:,:,:,:)
       integer(i4), intent(in) :: k
       real(r8), intent(out) :: dest(:)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock

!       write(*,*) 'Copyto1D_real8: numLinearW: ',numLinearW
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
       do ii=1,numLinearW
          i=indxW%ia(ii);j=indxW%ja(ii);ib=indxW%ib(ii)
          if(ib > 0) dest(ii) = src(i,j,k,ib)
       enddo

    end subroutine Copyto1D_real8v2

    subroutine Copyto1D_real4(src,dest)

       real(r4), intent(in) :: src(nx_block,ny_block,max_blocks_clinic)
       real(r4), intent(out) :: dest(:)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock

!       write(*,*) 'Copyto1D_real8: numLinearW: ',numLinearW
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
       do ii=1,numLinearW
          i=indxW%ia(ii);j=indxW%ja(ii);ib=indxW%ib(ii)
          if(ib > 0) dest(ii) = src(i,j,ib)
       enddo

    end subroutine Copyto1D_real4

    subroutine Copyto1D_int(src,dest)

       integer(i4), intent(in) :: src(nx_block,ny_block,max_blocks_clinic)
       integer(i4), intent(out) :: dest(:)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock

!       write(*,*) 'Copyto1D_real8: numLinearW: ',numLinearW
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
!       write(*,*) 'Copyto1D_real8: indxW%ia: ',indxW%ia(1:numLinearW)
       do ii=1,numLinearW
          i=indxW%ia(ii);j=indxW%ja(ii);ib=indxW%ib(ii)
          if(ib > 0) dest(ii) = src(i,j,ib)
       enddo

    end subroutine Copyto1D_int

    subroutine Copyto2D_real8(src,dest)

       real(r8), intent(in) :: src(:)
       real(r8), intent(out) :: dest(nx_block,ny_block,max_blocks_clinic)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock

!       write(*,*) 'Copyto2D_real8: numLinearR: ',numLinearR
!       write(*,*) 'Copyto2D_real8: indxR%ia: ',indxR%ia(1:numLinearR)
!       write(*,*) 'Copyto2D_real8: indxR%ja: ',indxR%ja(1:numLinearR)
!       stop 'Copyto2D:'
       do ii=1,numLinearR
          i=indxR%ia(ii);j=indxR%ja(ii);ib=indxR%ib(ii)
	  dest(i,j,ib) = src(ii)
       enddo

    end subroutine Copyto2D_real8

    subroutine Copyto2D_real4(src,dest)

       real(r4), intent(in) :: src(:)
       real(r4), intent(out) :: dest(nx_block,ny_block,max_blocks_clinic)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock

       do ii=1,numLinearR
          i=indxR%ia(ii);j=indxR%ja(ii);ib=indxR%ib(ii)
          dest(i,j,ib) = src(ii)
       enddo

    end subroutine Copyto2D_real4

    subroutine Copyto2D_int(src,dest)

       integer(i4), intent(in) :: src(:)
       integer(i4), intent(out) :: dest(nx_block,ny_block,max_blocks_clinic)

       type (block) :: thisblock
       integer(i4) :: i,j,is,ii,ib,ie,jb,je,iblock


       do ii=1,numLinearR
          i=indxR%ia(ii);j=indxR%ja(ii);ib=indxR%ib(ii)
          dest(i,j,ib) = src(ii)
       enddo

    end subroutine Copyto2D_int

end module pio_mod


