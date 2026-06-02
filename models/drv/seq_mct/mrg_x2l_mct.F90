module mrg_x2l_mct

  use mrg_base_mct, only : MergeInfo, MRG_TYPE_SINGLE
  use seq_multiinst_mod, only : num_inst_lnd

  implicit none
  save
  private ! except

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: mrg_x2l_init_mct
  public :: mrg_x2l_run_mct
  public :: mrg_x2l_final_mct

!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

   integer, parameter :: default_atm_merge_type_id = MRG_TYPE_SINGLE
   integer, parameter :: default_atm_merge_instance = 1

   type(MergeInfo), dimension(num_inst_lnd), save :: atm_mrg_info

   logical, dimension(num_inst_lnd), save :: cpllnd_root

#ifdef CPP_VECTOR
   logical, parameter :: use_vector = .true.
#else
   logical, parameter :: use_vector = .false.
#endif

!==============================================================================
contains
!==============================================================================

  subroutine mrg_x2l_init_mct(lnd_inst_idx, cdata_l, a2x_l, nmlfile)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_avect_init, mct_avect_zero, mct_gsmap, &
                        mct_gsmap_lsize
    use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
    use seq_comm_mct, only : seq_comm_iamroot, logunit
    use shr_file_mod, only : shr_file_getunit, shr_file_freeunit
    use seq_flds_mod, only : seq_flds_a2x_fields
    use seq_multiinst_mod, only : num_inst_atm, atm_index_ok, &
                                  ATM_COMP_TYPE_ID, LND_COMP_TYPE_ID
    use mrg_base_mct, only : build_mergeinfo, MRG_TYPE_SINGLE_LABEL, &
                             MRG_TYPE_LINKED_LABEL,&
                             read_merge_type, max_mrg_type_label_len

    implicit none

    integer, intent(in) :: lnd_inst_idx  !! Current land instance
    type(seq_cdata) ,intent(in)     :: cdata_l
    type(mct_aVect), intent(inout)  :: a2x_l(num_inst_atm)
    character(len=*), optional, intent(in) :: nmlfile  !! Namelist file

    character(len=*), parameter     :: sub_name = "(mrg_x2l_init_mct)"

    type(mct_GsMap), pointer        :: GSMap_lnd
    integer                         :: mpicom
    integer                         :: atm_inst_idx

    character(len=max_mrg_type_label_len) :: atm_merge_type &
       = MRG_TYPE_SINGLE_LABEL

    integer :: atm_merge_instance
    integer :: atm_mrg_type_id
    integer :: atm_mrg_inst

    integer :: err_code
    integer :: namelist_unit

    logical :: current_root

    namelist /lnd_merge_params/ atm_merge_type, atm_merge_instance

    namelist_unit = -1

    atm_mrg_type_id = default_atm_merge_type_id
    atm_mrg_inst = default_atm_merge_instance

    !! Determine if this is the root component-coupler process

    current_root = seq_comm_iamroot(cdata_l%id)
    cpllnd_root(lnd_inst_idx) = current_root

    !! Read the namelist file

    if (present(nmlfile)) then
       namelist_unit = shr_file_getunit()
       
       open(namelist_unit, file=nmlfile, status="old", action="read")
       read(namelist_unit, nml=lnd_merge_params, iostat=err_code)

       close(namelist_unit)
       call shr_file_freeunit(namelist_unit)
       namelist_unit = -1

       if (err_code /= 0) then
          if (current_root) then
             write(logunit,fmt=*) sub_name &
                  // " Error : Unable to read namelist " // nmlfile &
                  // " code ", err_code
             call shr_sys_flush(logunit)
          end if

          call shr_sys_abort(sub_name // " : namelist read error")
       end if
                       
! nperlin 04/02/2015 add more options for merged components
! Needs to be set in env_run.xml (forming drv_in) input file: 
! atm_merge_type, atm_merge_instance
! If atm_merge_type='SINGLE', use the variable atm_merge_instance from drv_in;
! otherwise the variable atm_merge_instance is not used/needed
! 04/02/2015  "SINGLE" and "LINKED" cases: assign atm_mrg_inst
!
       atm_mrg_type_id = read_merge_type(atm_merge_type)
       if ( atm_merge_type == MRG_TYPE_SINGLE_LABEL ) then
          atm_mrg_inst = atm_merge_instance
       elseif ( atm_merge_type == MRG_TYPE_LINKED_LABEL ) then
          if ((num_inst_lnd > 1) .and.                    &
              (num_inst_lnd == num_inst_atm)) then
             atm_mrg_inst = lnd_inst_idx
          endif
       endif
    end if

    call build_mergeinfo(atm_mrg_info(lnd_inst_idx), LND_COMP_TYPE_ID, &
                         lnd_inst_idx, ATM_COMP_TYPE_ID, atm_mrg_type_id, &
                         merge_instance=atm_mrg_inst, &
                         report_settings=current_root)

    !! Set gsMap
    
    call seq_cdata_setptrs(cdata_l, gsMap=gsMap_lnd, mpicom=mpicom)

    !! Initialize av for atmosphere export state on lnd decomp

    do atm_inst_idx = 1, num_inst_atm
       call mct_aVect_init(a2x_l(atm_inst_idx), rList=seq_flds_a2x_fields, &
                           lsize=mct_gsMap_lsize(gsMap_lnd, mpicom))
       call mct_aVect_zero(a2x_l(atm_inst_idx))
    end do

  end subroutine mrg_x2l_init_mct

!==============================================================================

  subroutine mrg_x2l_run_mct(lnd_inst_idx, cdata_l, a2x_l, x2l_l)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect, mct_avect_lsize, mct_avect_init, &
                        mct_avect_zero, mct_avect_copy, mct_avect_clean
    use seq_multiinst_mod, only : num_inst_atm
    use mrg_base_mct, only : compute_merged_comp_av

    implicit none

    !----------------------------------------------------------------------- 
    !
    ! Arguments
    !
    integer, intent(in) :: lnd_inst_idx
    type(seq_cdata), intent(in) :: cdata_l
    type(mct_aVect), intent(in) :: a2x_l(num_inst_atm)
    type(mct_aVect), intent(inout) :: x2l_l  ! output
    !
    ! Local variables
    !
    integer :: atm_inst

    integer :: lsize
    type(mct_aVect) :: a2x_l_mrg
    
    
    !----------------------------------------------------------------------- 
    ! 
    ! Create input land state directly from atm output state
    !

    !! Initialize the merge AV

    if (num_inst_atm > 0) then
       call mct_avect_init(a2x_l_mrg, a2x_l(1), &
                           lsize=mct_avect_lsize(a2x_l(1)))
    else
       call mct_avect_init(a2x_l_mrg, x2l_l, lsize=mct_avect_lsize(x2l_l))
    end if

    call mct_avect_zero(a2x_l_mrg)

    !! Get the merged atmosphere attribute vector

    if (num_inst_atm > 0) then
       call compute_merged_comp_av(atm_mrg_info(lnd_inst_idx), a2x_l, &
                                   use_vector, a2x_l_mrg)
    end if

    !! Copy the data

    call mct_aVect_copy(aVin=a2x_l_mrg, aVout=x2l_l, vector=use_vector)

    call mct_aVect_clean(a2x_l_mrg)

  end subroutine mrg_x2l_run_mct
!
!==============================================================================
!
  subroutine mrg_x2l_final_mct
    ! ******************
    ! Do nothing for now
    ! ******************
  end subroutine mrg_x2l_final_mct

end module mrg_x2l_mct


