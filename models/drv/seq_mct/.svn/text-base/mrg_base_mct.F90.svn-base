!=============================================================================
! SVN $Id$
! SVN $URL$
!=============================================================================
!BOP =========================================================================
!
! !MODULE: mrg_base_mct --- Module with utilities for multi-instance
!          component merging
!
! !DESCRIPTION:
!
!     General utilities for handling merging of multiple component instances
!
! Typical usage:
!
!
! !REMARKS:
!
! !REVISION HISTORY:
!     26-Aug-2011 - Nathan C. Hearn - File creation
!

module mrg_base_mct

   implicit none

   private
  
   !! Public methods

   public :: merge_type_ok
   public :: read_merge_type
   public :: get_merge_type_label
   public :: build_mergeinfo
   public :: compute_merged_comp_av

   !! Private methods

   private :: accumulate_real
   private :: compute_arith_avg_real

   !> Container type for component merge parameters

   type, public :: MergeInfo
      integer :: host_comp_type   !< Type code of the calling component
      integer :: host_inst_index  !< Index of host instance
      integer :: merge_comp_type  !< Type code of the merged component
      integer :: merge_type       !< Type code of the merge algorithm
      integer :: merge_inst       !< Parameter for merge type MRG_TYPE_SINGLE
   end type MergeInfo

   !! Enumeration for specifying merger type

   integer, parameter, public :: MRG_TYPE_CODE_MIN = 0  !< Lowest type code
   integer, parameter, public :: MRG_TYPE_CODE_MAX = 3  !< Highest type code

   integer, parameter, public :: MRG_TYPE_ERROR = -1    !< Out of range
   integer, parameter, public :: MRG_TYPE_SINGLE = 0
   integer, parameter, public :: MRG_TYPE_LINKED = 1
   integer, parameter, public :: MRG_TYPE_RANDOM = 2
   integer, parameter, public :: MRG_TYPE_ARITH_MEAN = 3

   !! Merger type labels

   integer, parameter, public :: max_mrg_type_label_len = 20

   character(len=max_mrg_type_label_len), parameter, public :: &
      MRG_TYPE_SINGLE_LABEL = "single"
   character(len=max_mrg_type_label_len), parameter, public :: &
      MRG_TYPE_LINKED_LABEL = "linked"
   character(len=max_mrg_type_label_len), parameter, public :: &
      MRG_TYPE_RANDOM_LABEL = "random"
   character(len=max_mrg_type_label_len), parameter, public :: &
      MRG_TYPE_ARITH_MEAN_LABEL = "arith-mean"
   
contains

   !> Check merge type
   !!
   !! Returns true if merge_type_code is within proper range for a merge type

   logical function merge_type_ok(merge_type_code)

      implicit none

      integer, intent(in) :: merge_type_code
      logical :: type_ok

      type_ok = .true.

      if ((merge_type_code < MRG_TYPE_CODE_MIN) &
          .or. (merge_type_code > MRG_TYPE_CODE_MAX)) then
         type_ok = .false.
      end if

      merge_type_ok = type_ok

   end function merge_type_ok


   !> Convert merge type string into a merge type code
   !!
   !! Returns the merge type code (or MRG_TYPE_ERROR if unrecognized string)

   integer function read_merge_type(merge_type_string)

      implicit none

      character(len=*), intent(in) :: merge_type_string
      integer :: mrg_type  !! Return value

      mrg_type = MRG_TYPE_ERROR  !! Error state
      
      select case (trim(merge_type_string))
         case (MRG_TYPE_SINGLE_LABEL)
            mrg_type = MRG_TYPE_SINGLE
            
         case (MRG_TYPE_LINKED_LABEL)
            mrg_type = MRG_TYPE_LINKED
            
         case (MRG_TYPE_RANDOM_LABEL)
            mrg_type = MRG_TYPE_RANDOM
            
         case (MRG_TYPE_ARITH_MEAN_LABEL)
            mrg_type = MRG_TYPE_ARITH_MEAN
      end select

      read_merge_type = mrg_type

   end function read_merge_type


   !> Get the label for the specified merge type
   !!
   !! Copies the name into the provided string

   subroutine get_merge_type_label(merge_type_code, merge_type_string)

      use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
      use seq_comm_mct, only : logunit

      implicit none

      integer, intent(in) :: merge_type_code
      character(len=max_mrg_type_label_len), intent(out) :: merge_type_string

      character(len=*), parameter :: sub_name &
           = "(mrg_base_get_merge_type_label)"

      logical :: merge_type_found

      merge_type_found = .false.

      select case (merge_type_code)
         case (MRG_TYPE_SINGLE)
            merge_type_string = trim(MRG_TYPE_SINGLE_LABEL)
            merge_type_found = .true.  !! OK
            
         case (MRG_TYPE_LINKED)
            merge_type_string = trim(MRG_TYPE_LINKED_LABEL)
            merge_type_found = .true.  !! OK
            
         case (MRG_TYPE_RANDOM)
            merge_type_string = trim(MRG_TYPE_RANDOM_LABEL)
            merge_type_found = .true.  !! OK
            
         case (MRG_TYPE_ARITH_MEAN)
            merge_type_string = trim(MRG_TYPE_ARITH_MEAN_LABEL)
            merge_type_found = .true.  !! OK
      end select
      
      if (.not. merge_type_found) then
         write(logunit,fmt=*) trim(sub_name) // " Error : Merge type", &
              merge_type_code, "not recognized"
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

   end subroutine get_merge_type_label


   !> MergeInfo generator
   !!
   !! Transfers values to a MergeInfo object
   !!
   !! \param[out] merge_info     The MergeInfo object
   !! \param[in] host_comp_type  The type ID for the calling component
   !! \param[in] host_inst_index The instance index of the calling component
   !! \param[in] merge_comp_type The type ID for the merging component
   !! \param[in] merge_type      The merge method type ID
   !! \param[in] merge_instance  Instance for merge types using single instance

   subroutine build_mergeinfo(merge_info, host_comp_type, host_inst_index, &
                              merge_comp_type, merge_type, merge_instance, &
                              report_settings)

      use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
      use seq_comm_mct, only : logunit
      use seq_multiinst_mod, only : comp_type_ok, comp_index_ok, &
                                    get_comp_name, get_comp_prefix, &
                                    max_inst_name_len, max_inst_index_len, &
                                    max_prefix_len, get_num_comp_inst

      implicit none

      !! It would be nice if namelists were more flexible so the user would
      !! only have to provide this routine with a filename ...

      type(MergeInfo), intent(inout) :: merge_info
      integer, intent(in) :: host_comp_type
      integer, intent(in) :: host_inst_index
      integer, intent(in) :: merge_comp_type
      integer, intent(in) :: merge_type
      integer, intent(in), optional :: merge_instance
      logical, intent(in), optional :: report_settings

      character(len=*), parameter :: sub_name &
           = "(mrg_base_build_mergeinfo)"

      character(len=max_prefix_len) :: host_comp_prefix
      character(len=max_inst_name_len) :: host_comp_name
      character(len=max_prefix_len) :: merge_comp_name
      character(len=max_mrg_type_label_len) :: merge_type_str
      character(len=max_inst_index_len) :: merge_comp_inst_str

      character(len=(max_inst_index_len + 11)) :: report_merge_inst_str

      if (.not. comp_type_ok(host_comp_type)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Unrecognized host component type ID", host_comp_type
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      if (.not. comp_index_ok(host_comp_type, host_inst_index)) then
         call get_comp_prefix(host_comp_type, host_comp_prefix)
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Host instance index out of range - " &
              // trim(host_comp_prefix) // " instance ", host_inst_index
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if
     
      if (.not. comp_type_ok(merge_comp_type)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Unrecognized merge component type ID", &
              merge_comp_type
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      if (.not. merge_type_ok(merge_type)) then
         write(logunit,fmt=*) trim(sub_name) &
              // " Error : Unrecognized merge type ID", merge_type
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      end if

      select case (merge_type)
         case (MRG_TYPE_SINGLE)
            if (.not. present(merge_instance)) then
               write(logunit,fmt=*) trim(sub_name) &
                    // " Error : Instance required for merge type " &
                    // trim(MRG_TYPE_SINGLE_LABEL)
               call shr_sys_flush(logunit)
               call shr_sys_abort()
            end if

            if (.not. comp_index_ok(merge_comp_type, merge_instance)) then
               write(logunit,fmt=*) trim(sub_name) &
                    // " Error - Merge type " // trim(MRG_TYPE_SINGLE_LABEL) &
                    // " instance out of range", merge_instance
               call shr_sys_flush(logunit)
               call shr_sys_abort()
            end if

         case (MRG_TYPE_LINKED)
            if (get_num_comp_inst(host_comp_type) &
                 /= get_num_comp_inst(merge_comp_type)) then
               write(logunit,fmt=*) trim(sub_name) // " Error - Merge type " &
                    // trim(MRG_TYPE_LINKED_LABEL) &
                    // " requires components with equal numbers of instances"
               call shr_sys_flush(logunit)
               call shr_sys_abort()
            end if
      end select

      !! Fill out the MergeInfo data

      merge_info%host_comp_type = host_comp_type
      merge_info%host_inst_index = host_inst_index
      merge_info%merge_comp_type = merge_comp_type
      merge_info%merge_type = merge_type

      select case (merge_type)
         case (MRG_TYPE_SINGLE)
            merge_info%merge_inst = merge_instance

         case (MRG_TYPE_LINKED)
            merge_info%merge_inst = host_inst_index

         case default
            merge_info%merge_inst = -1  !! Not used
      end select

      if (present(report_settings)) then
         if (report_settings) then
            call get_comp_name(merge_info%host_comp_type, &
                               inst_name_string=host_comp_name, &
                               inst_index=merge_info%host_inst_index)
            call get_comp_prefix(merge_info%merge_comp_type, merge_comp_name)
            call get_merge_type_label(merge_info%merge_type, merge_type_str)

            if (merge_info%merge_inst > 0) then
               call get_comp_name(merge_info%merge_comp_type, &
                                  inst_index_string=merge_comp_inst_str, &
                                  inst_index=merge_info%merge_inst)

               report_merge_inst_str = " instance " &
                                       // trim(merge_comp_inst_str)
            else
               report_merge_inst_str = ""
            end if

            write(logunit,fmt=*) trim(sub_name) &
                 // " Set up merge info for merge type " &
                 // trim(merge_type_str) // " with host component " &
                 // trim(host_comp_name) // " and merged component type " &
                 // trim(merge_comp_name) // trim(report_merge_inst_str)

            call shr_sys_flush(logunit)
         end if
      end if

   end subroutine build_mergeinfo


   subroutine compute_merged_comp_av(merge_info, m2x_c, use_vector, m2x_c_mrg)

     use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
     use seq_comm_mct, only : logunit
     use mct_mod, only : mct_avect, mct_avect_init, mct_avect_copy, &
                         mct_avect_lsize
     use seq_multiinst_mod, only : current_random_comp_inst

     implicit none

     type(MergeInfo), intent(in) :: merge_info
     type(mct_avect), intent(in) :: m2x_c(:)
     logical, intent(in) :: use_vector
     type(mct_avect), intent(inout) :: m2x_c_mrg

     integer :: mrg_type
     integer :: merge_inst  !! Instance index for merged component

     character(len=*), parameter :: sub_name = "(mrg_base_compute_merged_av)"

     mrg_type = merge_info%merge_type

     if ((mrg_type == MRG_TYPE_SINGLE) .or. (mrg_type == MRG_TYPE_LINKED)) then
        merge_inst = merge_info%merge_inst
        call mct_avect_copy(m2x_c(merge_inst), m2x_c_mrg, vector=use_vector)
     else if (mrg_type == MRG_TYPE_RANDOM) then
        merge_inst = current_random_comp_inst(merge_info%merge_comp_type)
        call mct_avect_copy(m2x_c(merge_inst), m2x_c_mrg, vector=use_vector)
     else if (mrg_type == MRG_TYPE_ARITH_MEAN) then
        call compute_arith_avg_real(m2x_c, m2x_c_mrg, use_vector=use_vector)
     else
        write(logunit,fmt=*) trim(sub_name) &
             // " Error - Unrecognized merge type ID", mrg_type
        call shr_sys_flush(logunit)
        call shr_sys_abort()
     end if

   end subroutine compute_merged_comp_av


   subroutine accumulate_real(avect_list, avect_result, use_vector)

     use mct_mod, only : mct_avect, mct_avect_lsize, mct_avect_nrattr, &
                         mct_avect_zero, mct_avect_copy

     implicit none

     type(mct_avect), intent(in), target :: avect_list(:)
     type(mct_avect), intent(inout) :: avect_result
     logical, intent(in), optional :: use_vector

     type(mct_avect), pointer :: current_avect

     integer :: num_avect
     integer :: avect_idx

     integer :: num_points
     integer :: point_idx

     integer :: num_real_attr
     integer :: attr_idx

     num_avect = size(avect_list)

     if (num_avect > 0) then
        call mct_avect_copy(avect_list(1), avect_result, vector=use_vector)

        if (num_avect > 1) then
           num_points = mct_avect_lsize(avect_result)
           num_real_attr = mct_avect_nrattr(avect_result)

           nullify(current_avect)

           do avect_idx = 2, num_avect
              current_avect => avect_list(avect_idx)

              do point_idx = 1, num_points
                 do attr_idx = 1, num_real_attr
                    avect_result%rattr(attr_idx, point_idx) &
                         = avect_result%rattr(attr_idx, point_idx) &
                           + current_avect%rattr(attr_idx, point_idx)
                 end do
              end do
           end do

           nullify(current_avect)
        end if
     else
        call mct_avect_zero(avect_result)  !! Clear the values in the vector
     end if

   end subroutine accumulate_real


   subroutine compute_arith_avg_real(avect_list, avect_result, use_vector)

     use mct_mod, only : mct_avect, mct_avect_avg, mct_avect_zero

     implicit none

     type(mct_avect), intent(in) :: avect_list(:)
     type(mct_avect), intent(inout) :: avect_result
     logical, intent(in), optional :: use_vector

     integer :: num_avect
     integer :: avect_idx

     integer :: lsize

     num_avect = size(avect_list)

     if (num_avect > 0) then
        call accumulate_real(avect_list, avect_result, use_vector=use_vector)

        call mct_avect_avg(avect_result, num_avect)
     else
        call mct_avect_zero(avect_result)  !! Empty AV
     end if

   end subroutine compute_arith_avg_real


end module mrg_base_mct
