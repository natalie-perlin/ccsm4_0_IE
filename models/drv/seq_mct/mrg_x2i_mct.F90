module mrg_x2i_mct

  use mrg_base_mct, only : MergeInfo, MRG_TYPE_SINGLE
  use seq_multiinst_mod, only : num_inst_ice

  implicit none

  save
  private

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: mrg_x2i_init_mct
  public :: mrg_x2i_run_mct
  public :: mrg_x2i_final_mct

!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

  integer, parameter :: default_atm_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_atm_merge_instance = 1

  type(MergeInfo), dimension(num_inst_ice), save :: atm_mrg_info

  logical, dimension(num_inst_ice), save :: cplice_root

#ifdef CPP_VECTOR
  logical, parameter :: use_vector = .true.
#else
  logical, parameter :: use_vector = .false.
#endif

!==============================================================================
contains
!==============================================================================

  subroutine mrg_x2i_init_mct(ice_inst_idx, cdata_i, a2x_i, o2x_i, nmlfile)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_avect_init, mct_avect_zero, mct_gsmap, &
                        mct_gsmap_lsize
    use shr_sys_mod, only : shr_sys_abort, shr_sys_flush
    use seq_comm_mct, only : seq_comm_iamroot, logunit
    use shr_file_mod, only : shr_file_getunit, shr_file_freeunit
    use seq_flds_mod, only : seq_flds_a2x_fields, seq_flds_o2x_fields
    use seq_multiinst_mod, only : num_inst_atm, ATM_COMP_TYPE_ID, &
                                  ICE_COMP_TYPE_ID
    use mrg_base_mct, only : build_mergeinfo, MRG_TYPE_SINGLE_LABEL, &
                             MRG_TYPE_LINKED_LABEL, &
                             read_merge_type, max_mrg_type_label_len
                                 
    implicit none                            

    integer, intent(in) :: ice_inst_idx  !! Current sea-ice instance
    type(seq_cdata), intent(in)     :: cdata_i
    type(mct_avect), intent(inout)  :: a2x_i(num_inst_atm)
    type(mct_avect), intent(inout)  :: o2x_i
    character(len=*), optional, intent(in) :: nmlfile  !! Namelist file

    character(len=*), parameter :: sub_name = "(mrg_x2i_init_mct)"

    type(mct_gsMap), pointer        :: gsMap_ice
    integer                         :: mpicom
    integer                         :: atm_inst_idx
    integer :: lsize

    character(len=max_mrg_type_label_len) :: atm_merge_type &
       = MRG_TYPE_SINGLE_LABEL

    integer :: atm_merge_instance
    integer :: atm_mrg_type_id
    integer :: atm_mrg_inst

    integer :: err_code
    integer :: namelist_unit

    logical :: current_root

    namelist /ice_merge_params/ atm_merge_type, atm_merge_instance

    namelist_unit = -1

    atm_mrg_type_id = default_atm_merge_type_id
    atm_mrg_inst = default_atm_merge_instance

    !! Determine if this is the root component-coupler process

    current_root = seq_comm_iamroot(cdata_i%id)
    cplice_root(ice_inst_idx) = current_root

    !! Read the namelist file

    if (present(nmlfile)) then
       namelist_unit = shr_file_getunit()

       open(namelist_unit, file=nmlfile, status="old", action="read")
       read(namelist_unit, nml=ice_merge_params, iostat=err_code)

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
          if ((num_inst_atm > 1) .and.                    &
              (num_inst_atm == num_inst_ice)) then
             atm_mrg_inst = ice_inst_idx
          endif
       endif
    end if

    call build_mergeinfo(atm_mrg_info(ice_inst_idx), ICE_COMP_TYPE_ID, &
                         ice_inst_idx, ATM_COMP_TYPE_ID, atm_mrg_type_id, &
                         merge_instance=atm_mrg_inst, &
                         report_settings=current_root)

    !! Set gsMap
    
    call seq_cdata_setptrs(cdata_i, gsMap=gsMap_ice, mpicom=mpicom)

    !! Get the size of the GS map

    lsize = mct_gsMap_lsize(gsMap_ice, mpicom)

    !! Initialize av for atmosphere export state on ice decomp

    do atm_inst_idx = 1, num_inst_atm
       call mct_avect_init(a2x_i(atm_inst_idx), rList=seq_flds_a2x_fields, &
                           lsize=lsize)
       call mct_avect_zero(a2x_i(atm_inst_idx))
    end do

    !! Initialize av for ocn export state on ice decomp

    call mct_avect_init(o2x_i, rList=seq_flds_o2x_fields, lsize=lsize)
    call mct_avect_zero(o2x_i)

  end subroutine mrg_x2i_init_mct
        
!==============================================================================

  subroutine mrg_x2i_run_mct(ice_inst_idx, cdata_i, a2x_i, o2x_i, x2i_i)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_avect_init, mct_avect_zero, &
                        mct_avect_copy, mct_avect_lsize, mct_avect_clean
    use seq_multiinst_mod, only : num_inst_atm
    use seq_comm_mct, only : logunit, loglevel
    use mrg_base_mct, only : compute_merged_comp_av
    use seq_flds_indices
    use seq_infodata_mod, only : seq_infodata_type, seq_infodata_getdata
    use shr_kind_mod, only: r8 => shr_kind_r8, cl => shr_kind_cl
                                  
    implicit none
                            
    !----------------------------------------------------------------------- 
    !
    ! Arguments
    !
    integer, intent(in) :: ice_inst_idx
    type(seq_cdata), intent(in) :: cdata_i
    type(mct_aVect), intent(in) :: a2x_i(num_inst_atm)
    type(mct_aVect), intent(in) :: o2x_i
    type(mct_aVect), intent(out) :: x2i_i
    !
    ! Local variables
    !
    logical :: use_vector    ! use vector-friendly mct_copy
    integer :: i
    real(r8):: flux_epbalfact
    character(len=cl) :: flux_epbal
    type(seq_infodata_type), pointer :: infodata

    integer :: lsize
    type(mct_aVect) :: a2x_i_mrg
    
    !
    !----- formats -----
    character(*),parameter :: F01 =   "('(mrg_x2i_run_mct) ',a,3e11.3,a,f9.6)"
    !----------------------------------------------------------------------- 
    ! 
    ! Combine atm/ocn states to compute input ice state
    !

    !! Initialize the merge AV

    if (num_inst_atm > 0) then
       call mct_avect_init(a2x_i_mrg, a2x_i(1), &
                           lsize=mct_avect_lsize(a2x_i(1)))
    else
       call mct_avect_init(a2x_i_mrg, x2i_i, lsize=mct_avect_lsize(x2i_i))
    end if

    call mct_avect_zero(a2x_i_mrg)

    !! Get the merged atmosphere attribute vector

    if (num_inst_atm > 0) then
       call compute_merged_comp_av(atm_mrg_info(ice_inst_idx), a2x_i, &
                                   use_vector, a2x_i_mrg)
    end if

    !! Copy the data

    call seq_cdata_setptrs(cdata_i, infodata=infodata)
       
    call mct_aVect_copy(aVin=o2x_i, aVout=x2i_i, vector=use_vector)
    call mct_aVect_copy(aVin=a2x_i_mrg, aVout=x2i_i, vector=use_vector)

    ! Apply correction to precipitation of requested driver namelist

    call seq_infodata_GetData(infodata, flux_epbal=flux_epbal)

    flux_epbalfact = 1.0_r8

    if (trim(flux_epbal) == 'ocn') then 
       call seq_infodata_GetData(infodata, precip_fact=flux_epbalfact)
       flux_epbalfact = flux_epbalfact * 1.0e-6_r8
    end if

    if (flux_epbalfact <= 0.0_R8) then
       if (loglevel > 0) write(logunit,F01) 'WARNING: factor from ocn = ',flux_epbalfact
       if (loglevel > 0) write(logunit,F01) 'WARNING: resetting flux_epbalfact to 1.0'
       flux_epbalfact = 1.0_r8
    end if
    ! Merge total snow and precip for ice input

    do i = 1,mct_aVect_lsize(x2i_i)
       x2i_i%rAttr(index_x2i_Faxa_rain,i) = a2x_i_mrg%rAttr(index_a2x_Faxa_rainc,i) + &
	                                    a2x_i_mrg%rAttr(index_a2x_Faxa_rainl,i)
       x2i_i%rAttr(index_x2i_Faxa_snow,i) = a2x_i_mrg%rAttr(index_a2x_Faxa_snowc,i) + &
	                                    a2x_i_mrg%rAttr(index_a2x_Faxa_snowl,i)

       ! scale total precip and runoff by flux_epbalfact (TODO: note in cpl6 this was always 
       ! done over points where imask was > 0 - how does this translate here?)

       x2i_i%rAttr(index_x2i_Faxa_rain,i) = x2i_i%rAttr(index_x2i_Faxa_rain,i) * flux_epbalfact
       x2i_i%rAttr(index_x2i_Faxa_snow,i) = x2i_i%rAttr(index_x2i_Faxa_snow,i) * flux_epbalfact
       	
    end do

    call mct_aVect_clean(a2x_i_mrg)

  end subroutine mrg_x2i_run_mct
!
!==============================================================================
!
  subroutine mrg_x2i_final_mct
    ! ******************
    ! Do nothing for now
    ! ******************
  end subroutine mrg_x2i_final_mct

end module mrg_x2i_mct


