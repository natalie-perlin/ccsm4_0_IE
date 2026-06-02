!===============================================================================
! SVN $Id: dshr_dataIn.F90 16913 2009-07-06 20:11:58Z mvertens $
! SVN $URL: https://svn-ccsm-models.cgd.ucar.edu/csm_share/trunk_tags/share3_091026/dshr/dshr_dataIn.F90 $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: dshr_dataIn - reads upper and lower-bound data for a given stream
!
! !DESCRIPTION:
!
! !REVISION HISTORY:
!     2005-May-06 - B. Kauffman - first functional version
!     2004-Dec-15 - B. Kauffman - first proto-type version
!
! !INTERFACE: ------------------------------------------------------------------

module dshr_dataIn 

   use shr_sys_mod    ! shared system calls
!  use shr_date_mod   ! shared date type and methods
!  use shr_cal_mod    ! shared calendar type and methods
   use shr_stream_mod ! stream type and methods
   use shr_ncread_mod ! shared netCDF file reading module
   use shr_timer_mod  ! timer routines
   use shr_file_mod, only: shr_file_get, shr_file_queryPrefix, shr_file_noPrefix
   use shr_log_mod, only: s_loglev  => shr_log_Level
   use shr_log_mod, only: s_logunit => shr_log_Unit

   use dshr_kind      ! kinds for strong typing
   use dshr_const     ! constants
   use dshr_bundle    ! bundle type and methods

   implicit none

   private ! default private

! !PUBLIC TYPES:

  ! none

! !PUBLIC MEMBER FUNCTIONS:

   public :: dshr_dataIn_readLBUB  ! if necessary, read in new LB & UB data
   public :: dshr_dataIn_setDebug  ! set internal dshr_dataIn debug level
   public :: dshr_dataIn_getDebug  ! get internal dshr_dataIn debug level

! !PUBLIC DATA MEMBERS:

  ! none

!EOP

   real(R8)   ,parameter :: spd = DSHR_CONST_CDAY ! seconds per day
   integer(IN),save      :: debug  = 0            ! debug  level
   integer(IN),save      :: timing = 0            ! timing level

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_dataIn_readLBUB - update upper and lower bounding data
!
! !DESCRIPTION:
!    Update upper and lower bounding data, if necessary.
!
! !REVISION HISTORY:
!     2006-Oct-11 - B. Kauffman - add copy old UB to new LB functionality
!     2005-Nov-21 - B. Kauffman - add pre-fetch & remove old functionality
!     2005-May-06 - B. Kauffman - first functional version
!     2004-Dec-15 - B. Kauffman - first proto-typ version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_dataIn_readLBUB(stream,mDate,mSec,bunLB,bunUB,newData,rmOldFile,rc)


   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(shr_stream_streamType) ,intent(inout) :: stream      ! defines data file stream
   integer(IN)                 ,intent(in)    :: mDate,mSec  ! yymmdd & sec of model
   type(dshr_bundle_bundleType),intent(inout) :: bunLB,bunUB ! LB & UB data bundles
   logical                     ,intent(out)   :: newData     ! T => new data in bundles
   logical                     ,intent(in)    :: rmOldFile   ! T => rm old/unneeded file
   integer(IN),optional        ,intent(out)   :: rc          ! return code

!EOP

   integer(IN)       :: rCode                   ! local rc
   integer(IN)       :: mDateLB,dDateLB,mSecLB  ! yymmdd & sec of model,LB,UB data
   integer(IN)       :: mDateUB,dDateUB,mSecUB  ! yymmdd & sec of model,LB,UB data
   real(R8)          :: rDateM,rDateLB,rDateUB  ! model,LB,UB dates with fractional days
   character(CL)     :: fileName                ! file name (with file path prepended)
   logical           :: localCopy               ! true iff data file was copied into local dir
   character(CL)     :: fileLB,fileUB           ! UB & LB files to open
   character(CL)     :: fn_lb,fn_ub             ! UB & LB data files to read
   integer(IN)       ::  n_lb, n_ub             ! UB & LB time index in data files

   logical           :: newDataLB               ! true iff need new LB data
   logical           :: newDataUB               ! true iff need new UB data
   logical           :: newLBeqOldUB            ! true iff (new LB == old UB)
   integer(IN)       :: oDateLB,oSecLB          ! LB date *before* reading data ("old" LB)
   integer(IN)       :: oDateUB,oSecUB          ! UB date *before* reading data ("old" UB)

   integer(IN)       :: k,kFlds                 ! index to fields, number of fields
   character(CL)     :: sFldName                ! field name in data file
   character(CL)     :: bFldName                ! field name in data bundle
   real(R8),pointer  :: dataLB(:,:),dataUB(:,:) ! pointers to data in LB,UB bundles
   character(CL)     :: str                     ! temporary string var
   character(CL)     :: fn_prev,fn_next,path    ! file name: prev,next,path
   logical           :: fileExists              ! a file exists in directory?
   logical           :: newFile                 ! just opened a new file in list?
   integer(IN)       :: fid_lb, fid_ub          ! file ids

   integer,save      :: t00=-1,t01,t02,t03,t04,t05,t06,t07,t08 ! timers

   character(*),parameter :: subName =  '(dshr_dataIn_readLBUB) '
   character(*),parameter :: F00 =    "('(dshr_dataIn_readLBUB) ',8a)"
   character(*),parameter :: F01 =    "('(dshr_dataIn_readLBUB) ',a,3(i8.8,1x,i5.5,'s  '))"
   character(*),parameter :: F02 =    "('(dshr_dataIn_readLBUB) ',a,3f12.2)"

!-------------------------------------------------------------------------------
! PURPOSE: 
!    1) determine LB & UB input data that brackets the current model time
!    2) update the LB & UB data bundles, if necessary
! Notes:
! o  The newFile logic assumes that when the a stream advances into the next
!    file in the time series, the UB will be in that new file while the LB 
!    remains in the older file.  If this logic fails, the only consequence is 
!    that a new-file message will not be printed and the next file in the 
!    sequence will not be pre-fetched.
!-------------------------------------------------------------------------------

   if (timing > 0 .and. t00 == -1) then
      call shr_timer_get(t00,subname//'everything')
      call shr_timer_get(t01,subname//'init logic')
      call shr_timer_get(t02,subname//'stream findbounds')
      call shr_timer_get(t03,subname//'file fetch')
      call shr_timer_get(t04,subname//'flds loop init')
      call shr_timer_get(t05,subname//'copy LB')
      call shr_timer_get(t06,subname//'read LB')
      call shr_timer_get(t07,subname//'read UB')
      call shr_timer_get(t08,subname//'file prefetch & rm')
   endif

   if (timing > 0) call shr_timer_start(t00)

   !----------------------------------------------------------------------------
   ! determine LB & UB of input data that bracket the current model time
   !----------------------------------------------------------------------------
   if (timing > 0) call shr_timer_start(t01)

   newData = .false.  ! T => new data samples
   newFile = .false.  ! T => new data files
   rCode = 0

   if (dshr_bundle_checkDate(bunLB) .and. dshr_bundle_checkDate(bunUB)) then
      !--- form floating point dates for model, LB, UB dates ---
      call dshr_bundle_getDate(bunLB,mDateLB,mSecLB,rCode)
      call dshr_bundle_getDate(bunUB,mDateUB,mSecUB,rCode)
      rDateM  = real(mDate  ,R8) + real(mSec  ,R8)/spd
      rDateLB = real(mDateLB,R8) + real(mSecLB,R8)/spd
      rDateUB = real(mDateUB,R8) + real(mSecUB,R8)/spd
      !--- determine if new LB & UB are needed ---
      if ( rDateLB <= rDateM .and. rDateM <= rDateUB ) then
         newData = .false. ! existing LB/UB data already brackets the model date
      else
         newData = .true.  ! existing LB/UB data does not bracket the model date
      end if
      if (debug > 0 .and. s_loglev > 0) then
         write(s_logunit,F01) 'Dates LB,model,UB: ',mDateLB,mSecLB,mDate,mSec,mDateUB,mSecUB
         if (      newData) write(s_logunit,F00) "reading in new LB/UB data is required"
         if (.not. newData) write(s_logunit,F00) "reading in new LB/UB data is not required"
      endif
      !--- save LB & UB date *before* reading new data ("old" LB & UB) ---
      oDateLB = mDateLB 
       oSecLB =  mSecLB 
      oDateUB = mDateUB
       oSecUB =  mSecUB 
   else
      !--- model just starting => no data read in yet => bundle dates not set ---
      newData = .true.  ! must read in some new (initial) data
      newFile = .true.  ! must open new (initial) data files
      if (debug > 0 .and. s_loglev > 0) then
         write(s_logunit,F00) 'LB/UB bundle dates have not yet been set (model starting up)'
         write(s_logunit,F00) "must read in initial LB/UB data"
      endif
      !--- save LB & UB dates *before* reading new data (undefined in this case) ---
      oDateLB = -1
       oSecLB = -1
      oDateUB =  0
       oSecUB =  0
   endif
   if (timing > 0) call shr_timer_stop (t01)
   
   !----------------------------------------------------------------------------
   ! if new LB & UB data is needed, update the data bundles
   !----------------------------------------------------------------------------
   if (newData) then
      if (timing > 0) call shr_timer_start(t02)
      !--- determine what the bounding data is and where it is located ---
      call shr_stream_findBounds(stream,mDate,mSec,                 &
      &                          mDateLB,dDateLB,mSecLB,n_lb,fn_lb, &
      &                          mDateUB,dDateUB,mSecUB,n_ub,fn_ub  )
      if (timing > 0) call shr_timer_stop (t02)
      
      if (trim(fn_lb) /= trim(fn_ub)) newFile = .true. ! LB & UB not in same file

      !--- info to determine which data needs to be read from a file ---
      newDataLB    = (mDateLB /= oDateLB .or.  mSecLB /= oSecLB) ! newLB =? oldLB
      newDataUB    = (mDateUB /= oDateUB .or.  mSecUB /= oSecUB) ! newUB =? oldUB
      newLBeqOldUB = (mDateLB == oDateUB .and. mSecLB == oSecUB) ! newLB =? oldUB

      !--- document input data files ---
      if (s_loglev > 0) then
      if (newFile .and. oDateLB>0) then
         !--- just opened next file in sequence ---
         write(s_logunit,F00) "opened new     UB file: ",trim(fn_ub)
      else if (newFile .and. oDateLB<1) then
         !--- undefined old UB date => model just started up ---
         write(s_logunit,F00) "opened initial LB file: ",trim(fn_lb)
         write(s_logunit,F00) "opened initial UB file: ",trim(fn_ub)
      end if
      if (debug > 1) then 
         write(s_logunit,F00) "LB file = ",trim(fn_lb)
         write(s_logunit,F00) "UB file = ",trim(fn_ub)
      end if
      endif   ! s_loglev

      !--- acquire input data files ---
      if (timing > 0) call shr_timer_start(t03)
      call shr_stream_getFilePath(stream,path)
      localCopy = (shr_file_queryPrefix(path) /= shr_file_noPrefix ) ! T => acquire local copy of file
      if (newDataLB) then
	 if (localCopy) then  ! acquire a local copy of the data file
	    call shr_file_get(rCode,fn_lb,trim(path)//fn_lb)
            fileName = fn_lb
         else                 ! DON'T acquire a local copy of the data file
            fileName = trim(path)//fn_lb
         end if
         inquire(file=trim(fileName),exist=fileExists)
         if (.not. fileExists) then
             write(s_logunit,F00)          "ERROR: LB file does not exist: ", trim(fileName)
             call shr_sys_abort(subName//"ERROR: LB file does not exist: "//trim(fileName))
	 end if
      end if
      if (newDataUB) then
	 if (localCopy) then ! acquire a local copy of the data file
	    call shr_file_get(rCode,fn_ub,trim(path)//fn_ub)
            fileName = fn_ub
         else                ! DON'T acquire a local copy of the data file
            fileName = trim(path)//fn_ub
         end if
         inquire(file=trim(fileName),exist=fileExists)
         if (.not. fileExists) then
             write(s_logunit,F00)          "ERROR: UB file does not exist: ", trim(fileName)
             call shr_sys_abort(subName//"ERROR: UB file does not exist: "//trim(fileName))
	 end if
      end if
      if (timing > 0) call shr_timer_stop (t03)

      !--- open files once for all fields in stream, if necessary ---
      if (newDataLB .and. .not. newLBeqOldUB) then
	 if (.not. localCopy) fileName = trim(path)//fn_lb 
	 if (      localCopy) fileName =             fn_lb 
         call shr_ncread_open(fileName, fid_lb, rCode)
      end if
      if (newDataUB) then
	 if (.not. localCopy) fileName = trim(path)//fn_ub 
	 if (      localCopy) fileName =             fn_ub 
         call shr_ncread_open(fileName, fid_ub, rCode)
      end if

      !--- for each field, read data from file and put into bundle ---
      call dshr_bundle_getNumFields(bunLB,kFlds)
      do k=1,kFlds
         if (timing > 0) call shr_timer_start(t04)
         !--- get field name in data-stream & in bundle ---
         call shr_stream_getFileFieldName (stream,k,sFldName)
         call shr_stream_getModelFieldName(stream,k,bFldName)

         !--- debug info ---
         if (debug > 1 .and. s_loglev > 0) then
            write(s_logunit,F00) "read field: src, dest name = ",trim(sFldName),' ',trim(bFldName)
         end if
         if (timing > 0) call shr_timer_stop (t04)

         !--- read or copy new LB data directly into data array in bundle ---
         if (newDataLB) then
            if (newLBeqOldUB) then ! don't read data, just copy old UB data into new LB
               if (timing > 0) call shr_timer_start(t05)
               call dshr_bundle_assignPtr(bunLB,bFldName,dataLB)
               if (debug > 1 .and. k==1 .and. s_loglev > 0) &
                  write(s_logunit,F00) "copy UB to LB, don't read ",trim(fn_ub)
               call dshr_bundle_getField(bunUB,dataLB,bFldName,rc=rCode)
               if (timing > 0) call shr_timer_stop (t05)
            else
               if (timing > 0) call shr_timer_start(t06)
               call dshr_bundle_assignPtr(bunLB,bFldName,dataLB)
	       if (.not. localCopy) fileName = trim(path)//fn_lb 
	       if (      localCopy) fileName =             fn_lb 
               call shr_ncread_tField(fileName, n_lb, sfldName, dataLB, fidi=fid_lb, rc=rCode)
               if (rCode /= 0) then
                  write(str,'(a4)') "ERROR: reading field ",trim(sFldName)," from file ",trim(fn_lb)
                  write(s_logunit,F00) trim(str)
                  call shr_sys_abort(subName//trim(str))
               end if
               if (timing > 0) call shr_timer_stop (t06)
            end if
         end if

         !--- read new UB data directly into data array in bundle ---
         if (newDataUB) then
            if (timing > 0) call shr_timer_start(t07)
            call dshr_bundle_assignPtr(bunUB,bFldName,dataUB)
	    if (.not. localCopy) fileName = trim(path)//fn_ub 
	    if (      localCopy) fileName =             fn_ub 
            call shr_ncread_tField(fileName, n_ub, sfldName, dataUB, fidi=fid_ub, rc=rCode)
            if (rCode /= 0) then
               write(str,'(a4)') "ERROR: reading field ",trim(sFldName)," from file ",trim(fn_ub)
               write(s_logunit,F00) trim(str)
               call shr_sys_abort(subName//trim(str))
            end if
            if (timing > 0) call shr_timer_stop (t07)
         end if
      end do

      !--- close files that were opened ---
      if (newDataLB .and. .not. newLBeqOldUB) call shr_ncread_close(fid_lb, rCode)
      if (newDataUB) call shr_ncread_close(fid_ub, rCode)

      if (timing > 0) call shr_timer_start(t08)

      !--- assign the appropriate model date to the new LB & UB bundles ---
      if (newDataLB) call dshr_bundle_putDate(bunLB,mDateLB,mSecLB)
      if (newDataUB) call dshr_bundle_putDate(bunUB,mDateUB,mSecUB)

      !--- determine previous & next data files in list of files ---
      call shr_stream_getPrevFileName(stream,fn_lb,fn_prev,path)
      call shr_stream_getNextFileName(stream,fn_ub,fn_next,path)

      !--- pre-fetch the next file? (only if acquiring local copies) ---
      if ( newFile .and. localCopy) then ! just opened a new file 
         inquire(file=trim(fn_next),exist=fileExists)
         if ( trim(fn_next) == "unknown" ) then
            if (s_loglev > 0) write(s_logunit,F00) "not pre-fetching - couldn't determine next file"
         else if ( fileExists ) then
            if (s_loglev > 0) write(s_logunit,F00) "exists/don't pre-fetch: ",trim(fn_next)
         else 
            call shr_file_get(rCode,fn_next,trim(path)//fn_next,async=.true.)
            if (s_loglev > 0) write(s_logunit,F00) "pre-fetch         file: ",trim(fn_next)
         end if
      end if

      !---  remove the old file? (only if acquiring local copies) ---
      if ( rmOldFile .and. newFile .and. localCopy) then
         if ( fn_prev/=fn_lb .and. fn_prev/=fn_ub .and. fn_prev /= fn_next ) then 
            !--- previous file is not in use and is not next in list ---
            inquire(file=trim(fn_prev),exist=fileExists)
            if ( fileExists ) then
               call shr_sys_system(" rm "//trim(fn_prev),rCode)
               if (s_loglev > 0) write(s_logunit,F00) "remove previous   file: ",trim(fn_prev)
            end if
         end if
      end if

      if (timing > 0) call shr_timer_stop (t08)

   end if

   call shr_sys_flush(s_logunit)

   if (present(rc)) rc=rCode

   if (timing > 0) call shr_timer_stop (t00)

end subroutine dshr_dataIn_readLBUB

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_dataIn_setDebug -- Set local debug level
!
! !DESCRIPTION:
!    Set local debug level, 0 = production
!    \newline
!    General Usage: call dshr\_dataIn\_setDebug(2)
!
! !REVISION HISTORY:
!     2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_dataIn_setDebug(level)

  implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(in) :: level

!EOP

  !--- formats ---
  character(*),parameter :: subName =  "('dshr_dataIn_setDebug') "
  character(*),parameter :: F00     = "('(dshr_dataIn_setDebug) ',a) "
  character(*),parameter :: F01     = "('(dshr_dataIn_setDebug) ',a,i4) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

  debug = level
  if (s_loglev > 0) write(s_logunit,F01) "debug level reset to ",level

end subroutine dshr_dataIn_setDebug

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: dshr_dataIn_getDebug -- get dshr_dataIn internal debug level
!
! !DESCRIPTION:
!    Get local debug level, 0 = production
!    \newline
!    General Usage: call dshr\_dataIn\_getDebug(level)
!
! !REVISION HISTORY:
!     2005-May-10  - B. Kauffman - first version
!
! !INTERFACE: ------------------------------------------------------------------

subroutine dshr_dataIn_getDebug(level)

  implicit none

! !INPUT/OUTPUT PARAMETERS:

  integer,intent(out) :: level

!EOP

  !--- formats ---
  character(*),parameter :: subName =  "('dshr_dataIn_getDebug') "
  character(*),parameter :: F00     = "('(dshr_dataIn_getDebug) ',a) "

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

  level = debug

end subroutine dshr_dataIn_getDebug

!===============================================================================

end module dshr_dataIn
