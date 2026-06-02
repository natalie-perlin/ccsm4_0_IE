!===============================================================================
! SVN $Id: $
! SVN $URL: $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: seq_io_mod -- reads and writes driver files
!
! !DESCRIPTION:
!    Writes attribute vectors to netcdf
!
! !REMARKS:
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig first version
!    2007-Dec-06 - T. Craig update and improve
!
! !INTERFACE: ------------------------------------------------------------------

module seq_io_mod
  
! !USES:

   use shr_kind_mod, only: r8 => shr_kind_r8, in=>shr_kind_in
   use shr_kind_mod, only: cl => shr_kind_cl
   use shr_sys_mod       ! system calls
   use seq_cdata_mod     ! cdata
   use seq_comm_mct, only : logunit
   use mct_mod           ! mct wrappers
   use netcdf

   implicit none
   private

! !PUBLIC TYPES:

   ! none

!PUBLIC MEMBER FUNCTIONS:

   public seq_io_wopen
   public seq_io_read
   public seq_io_write
   public seq_io_close

! !PUBLIC DATA MEMBERS

!EOP

  interface seq_io_read
    module procedure seq_io_read_av
    module procedure seq_io_read_int
    module procedure seq_io_read_int1d
    module procedure seq_io_read_r8
    module procedure seq_io_read_r81d
  end interface
  interface seq_io_write
    module procedure seq_io_write_av
    module procedure seq_io_write_int
    module procedure seq_io_write_int1d
    module procedure seq_io_write_r8
    module procedure seq_io_write_r81d
  end interface

   !----------------------------------------------------------------------------
   ! Local data
   !----------------------------------------------------------------------------

   character(*),parameter :: modName = "(seq_io_mod) "
   character(*),parameter :: prefix = "seq_io_"
   integer(in) ,parameter :: debug = 0 ! internal debug level
   integer(in) ,parameter :: iunset = -999
   integer(in)            :: wncid = iunset
   character(len=256)     :: wfilename = ''
   real(r8)    ,parameter :: fillvalue = -1.0e30_r8

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_write_av - write AV to netcdf file
!
! !DESCRIPTION:
!    Write AV to netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_write_av(filename,cdata,AV,dname,whead,wdata,nx,ny)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   type(mct_aVect) ,intent(in) :: AV       ! data to be written
   character(len=*),intent(in) :: dname    ! name of data
   logical,optional,intent(in) :: whead    ! write header
   logical,optional,intent(in) :: wdata    ! write data
   integer(in),optional,intent(in) :: nx   ! 2d grid size if available
   integer(in),optional,intent(in) :: ny   ! 2d grid size if available

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: nf,ns,ng
   integer(in) :: i,j,k,n
   integer(in) :: dimid(2),varid
   type(mct_string) :: mstring     ! mct char type
   character(CL)    :: itemc       ! string converted to char
   logical :: exists
   logical :: lwhead, lwdata
   integer(in) :: lnx,lny
   type(mct_aVect) :: AVf1         ! AV with 1 field
   type(mct_gsMap),pointer :: gsmap
   type(mct_aVect) :: AVroot
   real(r8),pointer :: fld1(:,:)  ! needed to convert AVroot ng rAttr to 2d nx,ny
   character(*),parameter :: subName = '(seq_io_write_av) '

   integer :: lbnum
!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------


   lnx = -1
   lny = -1
   lwhead = .true.
   lwdata = .true.
   if (present(whead)) lwhead = whead
   if (present(wdata)) lwdata = wdata

   if (.not.lwhead .and. .not.lwdata) then
      ! should we write a warning?
      return
   endif

   call seq_cdata_setptrs(cdata,mpicom=mpicom,gsmap=gsmap)
   call mpi_comm_rank(mpicom,iam,rcode)

   ns = mct_aVect_lsize(AV)
   nf = mct_aVect_nRattr(AV)
   if (nf < 1) then
      write(logunit,*) subname,' ERROR: nf = ',nf,trim(dname)
      call shr_sys_abort()
   endif

   call mct_aVect_init(AVf1,rList='varf1',lsize=ns)

   ! --- need to figure out global size, ng, do an avect_gather
   AVf1%rAttr(1,1:ns) = AV%rAttr(1,1:ns)
   call mct_aVect_gather(AVf1,AVroot,gsMap,0,mpicom,rcode)
   if (iam == 0) then
      ng = mct_aVect_lsize(AVroot)
      lnx = ng
      lny = 1
      if (present(nx)) then
         if (nx /= 0) lnx = nx
      endif
      if (present(ny)) then
         if (ny /= 0) lny = ny
      endif
      if (lnx*lny /= ng) then
         write(logunit,*) subname,' ERROR: grid2d size not consistent ',ng,lnx,lny,trim(dname)
         call shr_sys_abort()
      endif
      allocate(fld1(lnx,lny))
   endif
   call mct_aVect_clean(AVroot)

   if (lwhead) then
      if (iam == 0) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_redef(wncid)   ! don't check return code, might already be in def mode
!         call seq_io_handleErr(rcode, subname//"ERROR redef")
         rcode = nf90_def_dim(wncid,trim(prefix)//trim(dname)//'_nx',lnx,dimid(1))
         call seq_io_handleErr(rcode, subname//"ERROR def dim lnx")
         rcode = nf90_def_dim(wncid,trim(prefix)//trim(dname)//'_ny',lny,dimid(2))
         call seq_io_handleErr(rcode, subname//"ERROR def dim lny")
         do k = 1,nf
            call mct_aVect_getRList(mstring,k,AV)
            itemc = mct_string_toChar(mstring)
            call mct_string_clean(mstring)
            rcode = nf90_def_var(wncid,trim(prefix)//trim(dname)//'_'//trim(itemc),NF90_DOUBLE,dimid,varid)
            call seq_io_handleErr(rcode, subname//"ERROR def var")
            rcode = nf90_put_att(wncid,varid,"_fillvalue",fillvalue)
            call seq_io_handleErr(rcode, subname//"ERROR def fillvalue")
         enddo
      endif
   endif

   if (lwdata) then
      if (iam == 0) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_enddef(wncid)  ! don't check return code, might be enddef already
!         call seq_io_handleErr(rcode, subname//"ERROR enddef")
      endif
      do k = 1,nf
         AVf1%rAttr(1,1:ns) = AV%rAttr(k,1:ns)
         call mct_aVect_gather(AVf1,AVroot,gsMap,0,mpicom,rcode,rdefault=fillvalue)
         if (iam == 0) then
            call mct_aVect_getRList(mstring,k,AV)
            itemc = mct_string_toChar(mstring)
            call mct_string_clean(mstring)
            rcode = nf90_inq_varid(wncid,trim(prefix)//trim(dname)//'_'//trim(itemc),varid)
            call seq_io_handleErr(rcode, subname//"ERROR inq varid")

            n = 0
            do j = 1,lny
            do i = 1,lnx
               n = n + 1
               fld1(i,j) = AVroot%rAttr(1,n)
            enddo
            enddo

            rcode = nf90_put_var(wncid,varid,fld1)
            call seq_io_handleErr(rcode, subname//"ERROR put var")
            call mct_aVect_clean(AVroot)
         endif
      enddo
   endif

   call mct_aVect_clean(AVf1)
   if (iam == 0) then
      deallocate(fld1)
!      write(logunit,*) subname,' wrote AV ',trim(prefix)//trim(dname),lwhead,lwdata
!      call shr_sys_flush(logunit)
   endif

end subroutine seq_io_write_av

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_write_int - write AV to netcdf file
!
! !DESCRIPTION:
!    Write AV to netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_write_int(filename,cdata,idata,dname,whead,wdata)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   integer(in)     ,intent(in) :: idata    ! data to be written
   character(len=*),intent(in) :: dname    ! name of data
   logical,optional,intent(in) :: whead    ! write header
   logical,optional,intent(in) :: wdata    ! write data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: varid
   logical :: exists
   logical :: lwhead, lwdata
   character(*),parameter :: subName = '(seq_io_write_int) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lwhead = .true.
   lwdata = .true.
   if (present(whead)) lwhead = whead
   if (present(wdata)) lwdata = wdata

   if (.not.lwhead .and. .not.lwdata) then
      ! should we write a warning?
      return
   endif

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   if (iam == 0) then
      if (lwhead) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_redef(wncid)   ! don't check return code, might already be in def mode
!         call seq_io_handleErr(rcode, subname//"ERROR redef")
         rcode = nf90_def_var(wncid,trim(prefix)//trim(dname),NF90_INT,varid)
         call seq_io_handleErr(rcode, subname//"ERROR def var")
      endif

      if (lwdata) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_enddef(wncid)  ! don't check return code, might be enddef already
!         call seq_io_handleErr(rcode, subname//"ERROR enddef")

         rcode = nf90_inq_varid(wncid,trim(prefix)//trim(dname),varid)
         call seq_io_handleErr(rcode, subname//"ERROR inq varid")
         rcode = nf90_put_var(wncid,varid,idata)
         call seq_io_handleErr(rcode, subname//"ERROR put var")
      endif

!      write(logunit,*) subname,' wrote AV ',trim(prefix)//trim(dname),lwhead,lwdata
   endif

end subroutine seq_io_write_int

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_write_int1d - write AV to netcdf file
!
! !DESCRIPTION:
!    Write AV to netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_write_int1d(filename,cdata,idata,dname,whead,wdata)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   integer(in)     ,intent(in) :: idata(:) ! data to be written
   character(len=*),intent(in) :: dname    ! name of data
   logical,optional,intent(in) :: whead    ! write header
   logical,optional,intent(in) :: wdata    ! write data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: dimid(1),varid
   integer(in) :: lnx
   logical :: exists
   logical :: lwhead, lwdata
   character(*),parameter :: subName = '(seq_io_write_int1d) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lwhead = .true.
   lwdata = .true.
   if (present(whead)) lwhead = whead
   if (present(wdata)) lwdata = wdata

   if (.not.lwhead .and. .not.lwdata) then
      ! should we write a warning?
      return
   endif

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   lnx = size(idata)

   if (iam == 0) then
      if (lwhead) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_redef(wncid)   ! don't check return code, might already be in def mode
!         call seq_io_handleErr(rcode, subname//"ERROR redef")
         rcode = nf90_def_dim(wncid,trim(prefix)//trim(dname)//'_nx',lnx,dimid(1))
         call seq_io_handleErr(rcode, subname//"ERROR def dim lnx")
         rcode = nf90_def_var(wncid,trim(prefix)//trim(dname),NF90_INT,dimid,varid)
         call seq_io_handleErr(rcode, subname//"ERROR def var")
      endif

      if (lwdata) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_enddef(wncid)  ! don't check return code, might be enddef already
!         call seq_io_handleErr(rcode, subname//"ERROR enddef")

         rcode = nf90_inq_varid(wncid,trim(prefix)//trim(dname),varid)
         call seq_io_handleErr(rcode, subname//"ERROR inq varid")
         rcode = nf90_put_var(wncid,varid,idata)
         call seq_io_handleErr(rcode, subname//"ERROR put var")
      endif

!      write(logunit,*) subname,' wrote AV ',trim(prefix)//trim(dname),lwhead,lwdata
   endif

end subroutine seq_io_write_int1d

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_write_r8 - write AV to netcdf file
!
! !DESCRIPTION:
!    Write AV to netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_write_r8(filename,cdata,rdata,dname,whead,wdata)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   real(r8)        ,intent(in) :: rdata    ! data to be written
   character(len=*),intent(in) :: dname    ! name of data
   logical,optional,intent(in) :: whead    ! write header
   logical,optional,intent(in) :: wdata    ! write data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: varid
   logical :: exists
   logical :: lwhead, lwdata
   character(*),parameter :: subName = '(seq_io_write_r8) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lwhead = .true.
   lwdata = .true.
   if (present(whead)) lwhead = whead
   if (present(wdata)) lwdata = wdata

   if (.not.lwhead .and. .not.lwdata) then
      ! should we write a warning?
      return
   endif

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   if (iam == 0) then
      if (lwhead) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_redef(wncid)   ! don't check return code, might already be in def mode
!         call seq_io_handleErr(rcode, subname//"ERROR redef")
         rcode = nf90_def_var(wncid,trim(prefix)//trim(dname),NF90_DOUBLE,varid)
         call seq_io_handleErr(rcode, subname//"ERROR def var")
      endif

      if (lwdata) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_enddef(wncid)  ! don't check return code, might be enddef already
!         call seq_io_handleErr(rcode, subname//"ERROR enddef")

         rcode = nf90_inq_varid(wncid,trim(prefix)//trim(dname),varid)
         call seq_io_handleErr(rcode, subname//"ERROR inq varid")
         rcode = nf90_put_var(wncid,varid,rdata)
         call seq_io_handleErr(rcode, subname//"ERROR put var")
      endif

!      write(logunit,*) subname,' wrote AV ',trim(prefix)//trim(dname),lwhead,lwdata
   endif

end subroutine seq_io_write_r8

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_write_r81d - write AV to netcdf file
!
! !DESCRIPTION:
!    Write AV to netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_write_r81d(filename,cdata,rdata,dname,whead,wdata)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   real(r8)        ,intent(in) :: rdata(:) ! data to be written
   character(len=*),intent(in) :: dname    ! name of data
   logical,optional,intent(in) :: whead    ! write header
   logical,optional,intent(in) :: wdata    ! write data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: dimid(1),varid
   integer(in) :: lnx
   logical :: exists
   logical :: lwhead, lwdata
   character(*),parameter :: subName = '(seq_io_write_r81d) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lwhead = .true.
   lwdata = .true.
   if (present(whead)) lwhead = whead
   if (present(wdata)) lwdata = wdata

   if (.not.lwhead .and. .not.lwdata) then
      ! should we write a warning?
      return
   endif

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   lnx = size(rdata)

   if (iam == 0) then
      if (lwhead) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_redef(wncid)   ! don't check return code, might already be in def mode
!         call seq_io_handleErr(rcode, subname//"ERROR redef")
         rcode = nf90_def_dim(wncid,trim(prefix)//trim(dname)//'_nx',lnx,dimid(1))
         call seq_io_handleErr(rcode, subname//"ERROR def dim lnx")
         rcode = nf90_def_var(wncid,trim(prefix)//trim(dname),NF90_DOUBLE,dimid,varid)
         call seq_io_handleErr(rcode, subname//"ERROR def var")
      endif

      if (lwdata) then
         if (wncid == iunset) then
            write(logunit,*) subname,' ERROR: file must be opened first ',trim(dname)
            call shr_sys_abort()
         endif
         rcode = nf90_enddef(wncid)  ! don't check return code, might be enddef already
!         call seq_io_handleErr(rcode, subname//"ERROR enddef")

         rcode = nf90_inq_varid(wncid,trim(prefix)//trim(dname),varid)
         call seq_io_handleErr(rcode, subname//"ERROR inq varid")
         rcode = nf90_put_var(wncid,varid,rdata)
         call seq_io_handleErr(rcode, subname//"ERROR put var")
      endif

!      write(logunit,*) subname,' wrote AV ',trim(prefix)//trim(dname),lwhead,lwdata
   endif

end subroutine seq_io_write_r81d

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_read_av - read AV from netcdf file
!
! !DESCRIPTION:
!    Read AV from netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_read_av(filename,cdata,AV,dname)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   type(mct_aVect) ,intent(inout):: AV     ! data to be written
   character(len=*),intent(in) :: dname    ! name of data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: nf,ns,ng
   integer(in) :: i,j,k,n
   integer(in) :: ncid 
   integer(in) :: dimid(2),varid
   integer(in) :: lnx,lny
   type(mct_string) :: mstring     ! mct char type
   character(CL)    :: itemc       ! string converted to char
   logical :: exists
   type(mct_gsMap),pointer :: gsmap
   type(mct_aVect) :: AVroot
   type(mct_aVect) :: AVf1
   real(r8),pointer :: fld1(:,:)
   character(*),parameter :: subName = '(seq_io_read_av) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call seq_cdata_setptrs(cdata,mpicom=mpicom,gsmap=gsmap)
   call mpi_comm_rank(mpicom,iam,rcode)

   ns = mct_aVect_lsize(AV)
   nf = mct_aVect_nRattr(AV)

   if (iam == 0) then
      inquire(file=trim(filename),exist=exists)
      if (exists) then
         rcode = nf90_open(trim(filename),nf90_nowrite,ncid)
         call seq_io_handleErr(rCode, subname//"ERROR opening "//trim(filename))
         write(logunit,*) subname,' open file ',trim(filename)
      else
         write(logunit,*) subname,' ERROR: file invalid ',trim(filename),' ',trim(dname)
         call shr_sys_abort()
      endif
   endif

   do k = 1,nf
      if (iam == 0) then
         call mct_aVect_getRList(mstring,k,AV)
         itemc = mct_string_toChar(mstring)
         call mct_string_clean(mstring)
         rcode = nf90_inq_varid(ncid,trim(prefix)//trim(dname)//'_'//trim(itemc),varid)
         call seq_io_handleErr(rcode, subname//"ERROR inq varid")
         rcode = nf90_inquire_variable(ncid,varid,dimids=dimid)
         call seq_io_handleErr(rcode, subname//"ERROR inq variable")
         rcode = nf90_inquire_dimension(ncid,dimid(1),len=lnx)
         call seq_io_handleErr(rcode, subname//"ERROR inq dim lnx")
         rcode = nf90_inquire_dimension(ncid,dimid(2),len=lny)
         call seq_io_handleErr(rcode, subname//"ERROR inq dim lny")
         ng = lnx * lny
         if (k == 1) then
            call mct_aVect_init(AVroot,rList='varf1',lsize=ng)
            allocate(fld1(lnx,lny))
         endif
         rcode = nf90_get_var(ncid,varid,fld1)
         call seq_io_handleErr(rcode, subname//"ERROR get var")
         n = 0
         do j = 1,lny
         do i = 1,lnx
            n = n + 1
            AVroot%rAttr(1,n) = fld1(i,j)
         enddo
         enddo
      endif
      call mct_aVect_scatter(AVroot,AVf1,gsMap,0,mpicom,rcode)
      AV%rAttr(k,1:ns) = AVf1%rAttr(1,1:ns)
      call mct_aVect_clean(AVf1)
     !--- zero out fill value, this is somewhat arbitrary <==== new lines from here
     do n = 1,ns
        if (AV%rAttr(k,n) == fillvalue) then
            AV%rAttr(k,n) = 0.0_r8
        endif
     enddo
   enddo

   if (iam == 0) then
      rcode = nf90_close(ncid)
      call seq_io_handleErr(rCode, subname//"ERROR closing "//trim(filename))
   endif

   if (iam == 0) then
      deallocate(fld1)
      call mct_aVect_clean(AVroot)
!      write(logunit,*) subname,' read AV ',trim(prefix)//trim(dname)
   endif

end subroutine seq_io_read_av

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_read_int - read AV from netcdf file
!
! !DESCRIPTION:
!    Read AV from netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_read_int(filename,cdata,idata,dname)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   integer         ,intent(inout):: idata  ! integer data
   character(len=*),intent(in) :: dname    ! name of data

!EOP

   integer :: i1d(1)
   character(*),parameter :: subName = '(seq_io_read_int) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call seq_io_read_int1d(filename,cdata,i1d,dname)
   idata = i1d(1)

end subroutine seq_io_read_int

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_read_int1d - read AV from netcdf file
!
! !DESCRIPTION:
!    Read AV from netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_read_int1d(filename,cdata,idata,dname)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   integer(in)     ,intent(inout):: idata(:)  ! integer data
   character(len=*),intent(in) :: dname    ! name of data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: ncid 
   integer(in) :: varid
   logical :: exists
   character(*),parameter :: subName = '(seq_io_read_int1d) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   if (iam == 0) then
      inquire(file=trim(filename),exist=exists)
      if (exists) then
         rcode = nf90_open(trim(filename),nf90_nowrite,ncid)
         call seq_io_handleErr(rCode, subname//"ERROR opening "//trim(filename))
!         write(logunit,*) subname,' open file ',trim(filename)
      else
         write(logunit,*) subname,' ERROR: file invalid ',trim(filename),' ',trim(dname)
         call shr_sys_abort()
      endif

      rcode = nf90_inq_varid(ncid,trim(prefix)//trim(dname),varid)
      call seq_io_handleErr(rcode, subname//"ERROR inq varid")
      rcode = nf90_get_var(ncid,varid,idata)
      call seq_io_handleErr(rcode, subname//"ERROR get var")

      rcode = nf90_close(ncid)
      call seq_io_handleErr(rCode, subname//"ERROR closing "//trim(filename))

!      write(logunit,*) subname,' read int ',trim(prefix)//trim(dname)
   endif

   call shr_mpi_bcast(idata,mpicom,trim(prefix)//trim(dname),0)

end subroutine seq_io_read_int1d

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_read_r8 - read AV from netcdf file
!
! !DESCRIPTION:
!    Read AV from netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_read_r8(filename,cdata,rdata,dname)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   real(r8)        ,intent(inout):: rdata  ! integer data
   character(len=*),intent(in) :: dname    ! name of data

!EOP

   real(r8) :: r1d(1)
   character(*),parameter :: subName = '(seq_io_read_r8) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call seq_io_read_r81d(filename,cdata,r1d,dname)
   rdata = r1d(1)

end subroutine seq_io_read_r8

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_read_r81d - read AV from netcdf file
!
! !DESCRIPTION:
!    Read AV from netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_read_r81d(filename,cdata,rdata,dname)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(len=*),intent(in) :: filename ! file
   type(seq_cdata) ,intent(in) :: cdata    ! cdata associated with AV
   real(r8)        ,intent(inout):: rdata(:)  ! integer data
   character(len=*),intent(in) :: dname    ! name of data

!EOP

   integer(in) :: rcode
   integer(in) :: mpicom
   integer(in) :: iam
   integer(in) :: ncid 
   integer(in) :: varid
   logical :: exists
   character(*),parameter :: subName = '(seq_io_read_r81d) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   if (iam == 0) then
      inquire(file=trim(filename),exist=exists)
      if (exists) then
         rcode = nf90_open(trim(filename),nf90_nowrite,ncid)
         call seq_io_handleErr(rCode, subname//"ERROR opening "//trim(filename))
!         write(logunit,*) subname,' open file ',trim(filename)
      else
         write(logunit,*) subname,' ERROR: file invalid ',trim(filename),' ',trim(dname)
         call shr_sys_abort()
      endif

      rcode = nf90_inq_varid(ncid,trim(prefix)//trim(dname),varid)
      call seq_io_handleErr(rcode, subname//"ERROR inq varid")
      rcode = nf90_get_var(ncid,varid,rdata)
      call seq_io_handleErr(rcode, subname//"ERROR get var")

      rcode = nf90_close(ncid)
      call seq_io_handleErr(rCode, subname//"ERROR closing "//trim(filename))

!      write(logunit,*) subname,' read int ',trim(prefix)//trim(dname)
   endif

   call shr_mpi_bcast(rdata,mpicom,trim(prefix)//trim(dname),0)

end subroutine seq_io_read_r81d

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_wopen - open netcdf file
!
! !DESCRIPTION:
!    open netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_wopen(filename,cdata,clobber)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(*),intent(in) :: filename
   type(seq_cdata),intent(in) :: cdata
   logical,optional,intent(in):: clobber

!EOP

   logical :: exists
   logical :: lclobber
   integer :: mpicom
   integer :: iam
   integer :: rcode
   integer :: fillmode
   character(*),parameter :: subName = '(seq_io_wopen) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   lclobber = .false.
   if (present(clobber)) lclobber=clobber

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   if (iam == 0) then

   if (wncid == iunset) then
      ! filename not open
      inquire(file=trim(filename),exist=exists)
      if (exists) then
         if (lclobber) then
#ifdef _HIRES
            rcode = nf90_create(trim(filename),NF90_64BIT_OFFSET,wncid)
#else
            rcode = nf90_create(trim(filename),nf90_clobber,wncid)
#endif
            call seq_io_handleErr(rCode, subname//"ERROR opening "//trim(filename))
            write(logunit,*) subname,' create file ',trim(filename)
            rcode = nf90_set_fill(wncid,NF90_NOFILL,fillmode)
         else
            rcode = nf90_open(trim(filename),nf90_write,wncid)
            call seq_io_handleErr(rCode, subname//"ERROR opening "//trim(filename))
            write(logunit,*) subname,' open file ',trim(filename)
            rcode = nf90_set_fill(wncid,NF90_NOFILL,fillmode)
         endif
      else
#ifdef _HIRES
         rcode = nf90_create(trim(filename),NF90_64BIT_OFFSET,wncid)
#else
         rcode = nf90_create(trim(filename),nf90_noclobber,wncid)
#endif
         rcode = nf90_set_fill(wncid,NF90_NOFILL,fillmode)
         call seq_io_handleErr(rCode, subname//"ERROR opening "//trim(filename))
      endif
   elseif (trim(wfilename) /= trim(filename)) then
      ! filename is open, better match open filename
      write(logunit,*) subname,' different file currently open ',trim(filename)
      call shr_sys_abort()
   else
      ! filename is already open, just return
   endif

   endif

end subroutine seq_io_wopen

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_close - close netcdf file
!
! !DESCRIPTION:
!    close netcdf file
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_close(filename,cdata)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   character(*),intent(in) :: filename
   type(seq_cdata),intent(in) :: cdata

!EOP

   integer :: mpicom
   integer :: iam
   integer :: rcode
   character(*),parameter :: subName = '(seq_io_close) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   call seq_cdata_setptrs(cdata,mpicom=mpicom)
   call mpi_comm_rank(mpicom,iam,rcode)

   if (iam == 0) then

   if (wncid == iunset) then
      ! filename not open, just return
   elseif (trim(wfilename) /= trim(filename)) then
      ! filename matches, close it
      rcode = nf90_close(wncid)
      call seq_io_handleErr(rCode, subname//"ERROR closing "//trim(filename))
   else
      ! different filename is open, abort
      write(logunit,*) subname,' different file currently open ',trim(filename)
      call shr_sys_abort()
   endif

   endif

   wncid = iunset
   wfilename = ''

end subroutine seq_io_close

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_io_handleErr - netcdf error handling
!
! !DESCRIPTION:
!    Handles netcdf errors 
!
! !REVISION HISTORY:
!    2007-Oct-26 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine seq_io_handleErr(rCode, str)

! !INPUT/OUTPUT PARAMETERS:
   implicit none
   integer(in), intent(in) :: rcode
   character(*),intent(in) :: str

!EOP

   character(*),parameter :: subName = '(seq_io_handleErr) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (rCode /= nf90_noerr) then
      write(logunit,*) subname,"netCDF error: ",trim(nf90_strerror(rCode))
      call shr_sys_abort(str)
   end if

end subroutine seq_io_handleErr

!===============================================================================
end module seq_io_mod
