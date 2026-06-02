module mrg_x2a_mct

  use mrg_base_mct, only : MergeInfo, MRG_TYPE_SINGLE

  use seq_multiinst_mod, only : num_inst_atm

  implicit none

  save
  private ! except

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: mrg_x2a_init_mct
  public :: mrg_x2a_run_mct
  public :: mrg_x2a_final_mct 

!--------------------------------------------------------------------------
! Private interfaces
!--------------------------------------------------------------------------
!
!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

  integer, parameter :: default_ice_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_ice_merge_instance = 1

  integer, parameter :: default_lnd_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_lnd_merge_instance = 1

  type(MergeInfo), dimension(num_inst_atm), save :: ice_mrg_info
  type(MergeInfo), dimension(num_inst_atm), save :: lnd_mrg_info

  logical, dimension(num_inst_atm), save :: cplatm_root

#ifdef CPP_VECTOR
    logical, parameter :: use_vector = .true.
#else
    logical, parameter :: use_vector = .false.
#endif

!==============================================================================
contains
!==============================================================================
!
  subroutine mrg_x2a_init_mct(atm_inst_idx, cdata_a, l2x_a, i2x_a, &
                              xao_a, o2x_a, nmlfile)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_gsmap, mct_gsmap_lsize, &
                        mct_avect_init, mct_avect_zero
    use seq_comm_mct, only : seq_comm_iamroot, logunit
    use shr_file_mod, only : shr_file_getunit, shr_file_freeunit
    use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
    use seq_flds_mod, only : seq_flds_l2x_fields, seq_flds_o2x_fields, &
                             seq_flds_i2x_fields, seq_flds_xao_fields
    use seq_multiinst_mod, only : num_inst_ice, num_inst_lnd, &
                                  ATM_COMP_TYPE_ID, LND_COMP_TYPE_ID, &
                                  ICE_COMP_TYPE_ID
    use mrg_base_mct, only : build_mergeinfo, MRG_TYPE_SINGLE_LABEL, &
                             MRG_TYPE_LINKED_LABEL,&
                             read_merge_type, max_mrg_type_label_len

    implicit none

    !----------------------------------------------------------------------- 
    !
    ! Arguments
    !
    integer, intent(in) :: atm_inst_idx
    type(seq_cdata), intent(in)    :: cdata_a
    type(mct_avect), intent(inout) :: l2x_a(num_inst_lnd)
    type(mct_avect), intent(inout) :: o2x_a(num_inst_ice)
    type(mct_avect), intent(inout) :: i2x_a(num_inst_ice)
    type(mct_avect), intent(inout) :: xao_a
    character(len=*), intent(in), optional :: nmlfile
    !
    ! Locals
    !
    type(mct_gsmap), pointer :: gsMap_atm
    integer                  :: lsize
    integer                  :: mpicom

    integer :: ice_inst_idx, lnd_inst_idx

    integer :: err_code
    integer :: namelist_unit

    character(len=*), parameter :: sub_name = "(mrg_x2a_init_mct)"

    character(len=max_mrg_type_label_len) :: ice_merge_type &
       = MRG_TYPE_SINGLE_LABEL

    character(len=max_mrg_type_label_len) :: lnd_merge_type &
       = MRG_TYPE_SINGLE_LABEL

    integer :: ice_merge_instance
    integer :: ice_mrg_type_id
    integer :: ice_mrg_inst

    integer :: lnd_merge_instance
    integer :: lnd_mrg_type_id
    integer :: lnd_mrg_inst

    logical :: current_root

    namelist /atm_merge_params/ ice_merge_type, ice_merge_instance, &
             lnd_merge_type, lnd_merge_instance

!    write(6,*) 'cmb mrg_x2a_init_mct at start'
!         call shr_sys_flush(6)
    namelist_unit = -1

    ice_mrg_type_id = default_ice_merge_type_id
    ice_mrg_inst = default_ice_merge_instance
    lnd_mrg_type_id = default_lnd_merge_type_id
    lnd_mrg_inst = default_lnd_merge_instance

    !! Determine if this is the root component-coupler process

    current_root = seq_comm_iamroot(cdata_a%id)
    cplatm_root(atm_inst_idx) = current_root

    !! Read the namelist file

    if (present(nmlfile)) then
       namelist_unit = shr_file_getunit()

       open(namelist_unit, file=nmlfile, status="old", action="read")
       read(namelist_unit, nml=atm_merge_params, iostat=err_code)

       close(namelist_unit)
       call shr_file_freeunit(namelist_unit)
       namelist_unit = -1

       if (err_code /= 0) then
          if (current_root) then
             write(logunit,fmt=*) sub_name &
                  // " Error : Unable to read namelist " // trim(nmlfile) &
                  // " code ", err_code
             call shr_sys_flush(logunit)
          end if

          call shr_sys_abort(sub_name // " : namelist read error")
       end if
       
! nperlin 03/31/2015 add more options for merged components
! Needs to be set in env_run.xml (forming drv_in) input file: 
! ice_merge_type, ice_merge_instance, lnd_merge_type, lnd_merge_instance
! If xxx_merge_type='SINGLE', use the variables xxx_merge_instance from drv_in;
! otherwise the variable xxx_merge_instance is not used/needed
! 04/01/2015  "SINGLE" and "LINKED" cases 
!
       ice_mrg_type_id = read_merge_type(ice_merge_type)
       if ( ice_merge_type == MRG_TYPE_SINGLE_LABEL ) then
          ice_mrg_inst = ice_merge_instance
       elseif ( ice_merge_type == MRG_TYPE_LINKED_LABEL ) then
          if ((num_inst_atm > 1) .and.                    &
              (num_inst_atm == num_inst_ice)) then
             ice_mrg_inst = atm_inst_idx
          endif
       endif
!
       lnd_mrg_type_id = read_merge_type(lnd_merge_type)
       if ( lnd_merge_type == MRG_TYPE_SINGLE_LABEL ) then
          lnd_mrg_inst = lnd_merge_instance
       elseif ( lnd_merge_type == MRG_TYPE_LINKED_LABEL ) then
          if ((num_inst_atm > 1) .and.                    & 
              (num_inst_atm == num_inst_lnd)) then
             lnd_mrg_inst = atm_inst_idx
          endif
       endif
    end if

!    write(6,*) '(mrg_x2a_init_mct) ice_mrg_type_id',ice_mrg_type_id, ice_mrg_inst
!             call shr_sys_flush(6)

    call build_mergeinfo(ice_mrg_info(atm_inst_idx), ATM_COMP_TYPE_ID, &
                         atm_inst_idx, ICE_COMP_TYPE_ID, ice_mrg_type_id, &
                         merge_instance=ice_mrg_inst, &
                         report_settings=current_root)
!    write(6,*) '(mrg_x2a_init_mct) lnd_mrg_type_id',lnd_mrg_type_id, lnd_mrg_inst
!             call shr_sys_flush(6)
    call build_mergeinfo(lnd_mrg_info(atm_inst_idx), ATM_COMP_TYPE_ID, &
                         atm_inst_idx, LND_COMP_TYPE_ID, lnd_mrg_type_id, &
                         merge_instance=lnd_mrg_inst, &
                         report_settings=current_root)
    ! Get atmosphere gsMap

    call seq_cdata_setptrs(cdata_a, gsMap=gsMap_atm, mpicom=mpicom)

    !! Get the size of the GS map

    lsize = mct_GSMap_lsize(GSMap_atm, mpicom)

    ! Initialize av for land export state on atmosphere grid/ decomp

    do lnd_inst_idx = 1, num_inst_lnd
      call mct_aVect_init(l2x_a(lnd_inst_idx), rList=seq_flds_l2x_fields, lsize=lsize)
      call mct_aVect_zero(l2x_a(lnd_inst_idx))
    end do

    ! Initialize av for ice export state on atmosphere grid/decomp
    ! Initialize av for precalc of ocn export state on atmosphere grid/decomp CMB added

    do ice_inst_idx = 1, num_inst_ice
       call mct_aVect_init(i2x_a(ice_inst_idx), rList=seq_flds_i2x_fields,  &
                           lsize=lsize)
       call mct_aVect_zero(i2x_a(ice_inst_idx))

!CMB added
       call mct_aVect_init(o2x_a(ice_inst_idx), rList=seq_flds_o2x_fields, lsize=lsize)
       call mct_aVect_zero(o2x_a(ice_inst_idx))

    end do

    ! Initialize av for atm/ocn flux calculation on atmosphere grid/decomp

    call mct_aVect_init(xao_a, rList=seq_flds_xao_fields, lsize=lsize)
    call mct_aVect_zero(xao_a)

  end subroutine mrg_x2a_init_mct

!==============================================================================

  subroutine mrg_x2a_run_mct(atm_inst_idx, cdata_a, l2x_a,  o2x_a, xao_a, &
                             i2x_a, fractions_a, x2a_a )    

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect, mct_avect_lsize, mct_avect_init, &
                        mct_avect_zero, mct_avect_indexra, mct_avect_copy, &
                        mct_avect_clean
    use seq_flds_indices         
    use shr_kind_mod, only : r8 => shr_kind_r8
    use seq_multiinst_mod, only : num_inst_ice, num_inst_lnd, num_inst_ocn, num_inst_atm
    use mrg_base_mct, only : compute_merged_comp_av

    implicit none

    !----------------------------------------------------------------------- 
    !
    ! Arguments
    !
    integer, intent(in) :: atm_inst_idx
    type(seq_cdata), intent(in)     :: cdata_a
    type(mct_aVect), intent(in)     :: l2x_a(num_inst_lnd)
    type(mct_aVect), intent(in)     :: xao_a
    type(mct_aVect), intent(in)     :: i2x_a(num_inst_ice)  ! i2x_ax
    type(mct_aVect), intent(in)     :: o2x_a(num_inst_ice)  ! o2x_ax
    type(mct_aVect), intent(in)     :: fractions_a
    type(mct_aVect), intent(inout)  :: x2a_a                ! x2a_ax
    !----------------------------------------------------------------------- 
    !
    ! Local workspace
    !
    integer  :: n, ki, kl, ko  ! indices
    real(r8) :: frac         ! temporary
    integer  :: lsize        ! temporary

    type(mct_avect) :: i2x_a_mrg
    type(mct_avect) :: l2x_a_mrg
    type(mct_avect) :: o2x_a_mrg
    !-----------------------------------------------------------------------

    !! Initialize the merge AV

!    write(6,*) 'cmb mrg_x2a_run_mct at start'
!         call shr_sys_flush(6)
    if (num_inst_ocn > 0) then
       call mct_avect_init(o2x_a_mrg, o2x_a(1), &
                           lsize=mct_avect_lsize(o2x_a(1)))
    else
       call mct_avect_init(o2x_a_mrg, x2a_a, lsize=mct_avect_lsize(x2a_a))
    end if

    call mct_avect_zero(o2x_a_mrg)

!    write(6,*) 'cmb mrg_x2a_mct next step'
!         call shr_sys_flush(6)
    !! Get the merged ocn attribute vector

    if (num_inst_ice > 0) then
       call compute_merged_comp_av(ice_mrg_info(atm_inst_idx), o2x_a, &
                                   use_vector, o2x_a_mrg)
    end if
!    write(6,*) 'cmb mrg_x2a_mct got it'
!         call shr_sys_flush(6)
!cmb checks out, never prints this
!    lsize = mct_avect_lsize(o2x_a_mrg)
!    do n = 1,lsize
!      if (o2x_a_mrg%rAttr(index_o2x_So_t,n) /= o2x_a(atm_inst_idx)%rAttr(index_o2x_So_t,n)) &
!          write(6,*) 'mrg_x2a ocn bad = ',atm_inst_idx, o2x_a_mrg%rAttr(index_o2x_So_t,n)
!    end do
! call shr_sys_flush(6)  


    if (num_inst_ice > 0) then
       call mct_avect_init(i2x_a_mrg, i2x_a(1), &
                           lsize=mct_avect_lsize(i2x_a(1)))
    else
       call mct_avect_init(i2x_a_mrg, x2a_a, lsize=mct_avect_lsize(x2a_a))
    end if

    call mct_avect_zero(i2x_a_mrg)

    !! Get the merged sea-ice attribute vector

    if (num_inst_ice > 0) then
       call compute_merged_comp_av(ice_mrg_info(atm_inst_idx), i2x_a, &
                                   use_vector, i2x_a_mrg)
    end if
!cmb checks out, never prints this if not atm_inst_idx = 2
!    lsize = mct_avect_lsize(i2x_a_mrg)
!    do n = 1,lsize
!      if (i2x_a_mrg%rAttr(index_i2x_Si_t,n) /= i2x_a(1)%rAttr(index_i2x_Si_t,n)) &
!          write(6,*) 'mrg_x2a ok if 2 = ',atm_inst_idx
!    end do
!call shr_sys_flush(6)  

    !! Initialize the merge AV

    if (num_inst_lnd > 0) then
       call mct_avect_init(l2x_a_mrg, l2x_a(1), &
                           lsize=mct_avect_lsize(l2x_a(1)))
    else
       call mct_avect_init(l2x_a_mrg, x2a_a, lsize=mct_avect_lsize(x2a_a))
    end if

    call mct_avect_zero(l2x_a_mrg)

    !! Get the merged lnd attribute vector

    if (num_inst_lnd > 0) then
       call compute_merged_comp_av(lnd_mrg_info(atm_inst_idx), l2x_a, &
                                   use_vector, l2x_a_mrg)
    end if

    !
    ! Zero attribute vector
    !
    call mct_avect_zero(x2a_a)
    !
    ! Update surface fractions
    !
!    lSize = mct_avect_lSize(x2a_a)
    ki=mct_aVect_indexRA(fractions_a,"ifrac")
    kl=mct_aVect_indexRA(fractions_a,"lfrac")
    ko=mct_aVect_indexRA(fractions_a,"ofrac")
!    do n = 1,lSize
! tcx moved below (after the avect_copy) to reduce risk and improve cache use
!       x2a_a%rAttr(index_x2a_Sx_lfrac,n) = fractions_a%Rattr(kl,n)
!       x2a_a%rAttr(index_x2a_Sx_ifrac,n) = fractions_a%Rattr(ki,n)
!       x2a_a%rAttr(index_x2a_Sx_ofrac,n) = fractions_a%Rattr(ko,n)
!    end do
    !
    ! Copy attributes that do not need to be merged
    ! These are assumed to have the same name in 
    ! (o2x_a and x2a_a) and in (l2x_a and x2a_a), etc.
    !
    call mct_aVect_copy(aVin=l2x_a_mrg, aVout=x2a_a, vector=use_vector)
    call mct_aVect_copy(aVin=o2x_a_mrg, aVout=x2a_a, vector=use_vector)
    call mct_aVect_copy(aVin=i2x_a_mrg, aVout=x2a_a, vector=use_vector)
    call mct_aVect_copy(aVin=xao_a, aVout=x2a_a, vector=use_vector)
    ! 
    ! Merge based on fractional cell coverage
    !	
    lsize = mct_avect_lsize(x2a_a)

    do n = 1,lsize
       x2a_a%rAttr(index_x2a_Sx_lfrac,n) = fractions_a%Rattr(kl,n)
       x2a_a%rAttr(index_x2a_Sx_ifrac,n) = fractions_a%Rattr(ki,n)
       x2a_a%rAttr(index_x2a_Sx_ofrac,n) = fractions_a%Rattr(ko,n)

!cmb checks out
!    frac = x2a_a%rAttr(index_x2a_Sx_lfrac,n)+x2a_a%rAttr(index_x2a_Sx_ifrac,n)+x2a_a%rAttr(index_x2a_Sx_ofrac,n) 
!    if ((frac<0) .or. (frac>1.0001)) write(6,*) 'mrx_x2a_mct frac too large ',atm_inst_idx,frac

       frac = x2a_a%rAttr(index_x2a_Sx_lfrac,n)
       if (frac > 0._r8) then
          x2a_a%rAttr(index_x2a_Sx_avsdr,n)  = x2a_a%rAttr(index_x2a_Sx_avsdr,n)  + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_avsdr,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_avsdf,n)  = x2a_a%rAttr(index_x2a_Sx_avsdf,n)  + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_avsdf,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_anidr,n)  = x2a_a%rAttr(index_x2a_Sx_anidr,n)  + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_anidr,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_anidf,n)  = x2a_a%rAttr(index_x2a_Sx_anidf,n)  + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_anidf,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_tref,n)   = x2a_a%rAttr(index_x2a_Sx_tref,n)   + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_tref,n)   * frac
          x2a_a%rAttr(index_x2a_Sx_qref,n)   = x2a_a%rAttr(index_x2a_Sx_qref,n)   + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_qref,n)   * frac
          x2a_a%rAttr(index_x2a_Faxx_evap,n) = x2a_a%rAttr(index_x2a_Faxx_evap,n) + &
                                               l2x_a_mrg%rAttr(index_l2x_Fall_evap,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_lwup,n) = x2a_a%rAttr(index_x2a_Faxx_lwup,n) + &
                                               l2x_a_mrg%rAttr(index_l2x_Fall_lwup,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_sen,n)  = x2a_a%rAttr(index_x2a_Faxx_sen,n)  + &
                                               l2x_a_mrg%rAttr(index_l2x_Fall_sen,n)  * frac
          x2a_a%rAttr(index_x2a_Faxx_lat,n)  = x2a_a%rAttr(index_x2a_Faxx_lat,n)  + &
                                               l2x_a_mrg%rAttr(index_l2x_Fall_lat,n)  * frac
          x2a_a%rAttr(index_x2a_Faxx_taux,n) = x2a_a%rAttr(index_x2a_Faxx_taux,n) + &
                                               l2x_a_mrg%rAttr(index_l2x_Fall_taux,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_tauy,n) = x2a_a%rAttr(index_x2a_Faxx_tauy,n) + &
                                               l2x_a_mrg%rAttr(index_l2x_Fall_tauy,n) * frac
          x2a_a%rAttr(index_x2a_Sx_t,n)      = x2a_a%rAttr(index_x2a_Sx_t,n)      + &
                                               l2x_a_mrg%rAttr(index_l2x_Sl_t,n)      * frac
          !--- CO2 flux from lnd ---
          if ( (index_x2a_Faxx_fco2_lnd /=0) .and. (index_l2x_Fall_nee /=0)) then
             x2a_a%rAttr(index_x2a_Faxx_fco2_lnd,n) = l2x_a_mrg%rAttr(index_l2x_Fall_nee,n) * frac
          end if
       end if


       frac = x2a_a%rAttr(index_x2a_Sx_ifrac,n)
       if (frac > 0._r8) then
          x2a_a%rAttr(index_x2a_Sx_avsdr,n)  = x2a_a%rAttr(index_x2a_Sx_avsdr,n)  + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_avsdr,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_avsdf,n)  = x2a_a%rAttr(index_x2a_Sx_avsdf,n)  + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_avsdf,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_anidr,n)  = x2a_a%rAttr(index_x2a_Sx_anidr,n)  + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_anidr,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_anidf,n)  = x2a_a%rAttr(index_x2a_Sx_anidf,n)  + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_anidf,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_tref,n)   = x2a_a%rAttr(index_x2a_Sx_tref,n)   + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_tref,n)   * frac
          x2a_a%rAttr(index_x2a_Sx_qref,n)   = x2a_a%rAttr(index_x2a_Sx_qref,n)   + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_qref,n)   * frac
          x2a_a%rAttr(index_x2a_Faxx_evap,n) = x2a_a%rAttr(index_x2a_Faxx_evap,n) + &
                                               i2x_a_mrg%rAttr(index_i2x_Faii_evap,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_lwup,n) = x2a_a%rAttr(index_x2a_Faxx_lwup,n) + &
                                               i2x_a_mrg%rAttr(index_i2x_Faii_lwup,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_sen,n)  = x2a_a%rAttr(index_x2a_Faxx_sen,n)  + &
                                               i2x_a_mrg%rAttr(index_i2x_Faii_sen,n)  * frac
          x2a_a%rAttr(index_x2a_Faxx_lat,n)  = x2a_a%rAttr(index_x2a_Faxx_lat,n)  + &
                                               i2x_a_mrg%rAttr(index_i2x_Faii_lat,n)  * frac
          x2a_a%rAttr(index_x2a_Faxx_taux,n) = x2a_a%rAttr(index_x2a_Faxx_taux,n) + &
                                               i2x_a_mrg%rAttr(index_i2x_Faii_taux,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_tauy,n) = x2a_a%rAttr(index_x2a_Faxx_tauy,n) + &
                                               i2x_a_mrg%rAttr(index_i2x_Faii_tauy,n) * frac
          x2a_a%rAttr(index_x2a_Sx_t,n)      = x2a_a%rAttr(index_x2a_Sx_t,n) + &
                                               i2x_a_mrg%rAttr(index_i2x_Si_t,n) * frac
       end if

       frac = x2a_a%rAttr(index_x2a_Sx_ofrac,n)                                         
       if (frac > 0._r8) then                                                           
          x2a_a%rAttr(index_x2a_Sx_avsdr,n)  = x2a_a%rAttr(index_x2a_Sx_avsdr,n)  + &   
                                               xao_a%rAttr(index_xao_So_avsdr,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_avsdf,n)  = x2a_a%rAttr(index_x2a_Sx_avsdf,n)  + &   
                                               xao_a%rAttr(index_xao_So_avsdf,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_anidr,n)  = x2a_a%rAttr(index_x2a_Sx_anidr,n)  + &   
                                               xao_a%rAttr(index_xao_So_anidr,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_anidf,n)  = x2a_a%rAttr(index_x2a_Sx_anidf,n)  + &   
                                               xao_a%rAttr(index_xao_So_anidf,n)  * frac
          x2a_a%rAttr(index_x2a_Sx_tref,n)   = x2a_a%rAttr(index_x2a_Sx_tref,n)   + &   
                                               xao_a%rAttr(index_xao_So_tref,n)   * frac
          x2a_a%rAttr(index_x2a_Sx_qref,n)   = x2a_a%rAttr(index_x2a_Sx_qref,n)   + &   
                                               xao_a%rAttr(index_xao_So_qref,n)   * frac
          x2a_a%rAttr(index_x2a_Faxx_evap,n) = x2a_a%rAttr(index_x2a_Faxx_evap,n) + &   
                                               xao_a%rAttr(index_xao_Faox_evap,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_lwup,n) = x2a_a%rAttr(index_x2a_Faxx_lwup,n) + &   
                                               xao_a%rAttr(index_xao_Faox_lwup,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_sen,n)  = x2a_a%rAttr(index_x2a_Faxx_sen,n)  + &   
                                               xao_a%rAttr(index_xao_Faox_sen,n)  * frac
          x2a_a%rAttr(index_x2a_Faxx_lat,n)  = x2a_a%rAttr(index_x2a_Faxx_lat,n)  + &   
                                               xao_a%rAttr(index_xao_Faox_lat,n)  * frac
          x2a_a%rAttr(index_x2a_Faxx_taux,n) = x2a_a%rAttr(index_x2a_Faxx_taux,n) + &   
                                               xao_a%rAttr(index_xao_Faox_taux,n) * frac
          x2a_a%rAttr(index_x2a_Faxx_tauy,n) = x2a_a%rAttr(index_x2a_Faxx_tauy,n) + &   
                                               xao_a%rAttr(index_xao_Faox_tauy,n) * frac
          x2a_a%rAttr(index_x2a_Sx_t,n)      = x2a_a%rAttr(index_x2a_Sx_t,n)      + &   
                                               o2x_a_mrg%rAttr(index_o2x_So_t,n)      * frac
       end if
       !--- CO2 flux from ocn ---
       if ( (index_x2a_Faxx_fco2_ocn /=0) .and. (index_o2x_Faoo_fco2 /=0)) then
          x2a_a%rAttr(index_x2a_Faxx_fco2_ocn,n) = o2x_a_mrg%rAttr(index_o2x_Faoo_fco2,n)
       end if
! note that there is no land temp the first time this is called.        
!       if ( frac < 1.0) then
!         write(6,'(A,2I4,7F9.3)') 'cmb mrx_x2a_mct',atm_inst_idx,n, x2a_a%rAttr(index_x2a_Sx_t,n), &
!            x2a_a%rAttr(index_x2a_Sx_lfrac,n), &
!            x2a_a%rAttr(index_x2a_Sx_ifrac,n),x2a_a%rAttr(index_x2a_Sx_ofrac,n), &
!             l2x_a_mrg%rAttr(index_l2x_Sl_t,n), &
!             i2x_a_mrg%rAttr(index_i2x_Si_t,n),o2x_a_mrg%rAttr(index_o2x_So_t,n)            
!         call shr_sys_flush(6)
!       end if

       !--- DMS flux from ocn --- 
       if ( (index_x2a_Faxx_fdms /=0) .and. (index_o2x_Faoo_fdms /=0)) then
          x2a_a%rAttr(index_x2a_Faxx_fdms,n) = o2x_a_mrg%rAttr(index_o2x_Faoo_fdms,n)
       end if
    end do

    call mct_avect_clean(i2x_a_mrg)
    call mct_avect_clean(l2x_a_mrg)

  end subroutine mrg_x2a_run_mct
!
!===========================================================================================
!
  subroutine mrg_x2a_final_mct
    ! ******************
    ! Do nothing for now
    ! ******************
  end subroutine mrg_x2a_final_mct

end module mrg_x2a_mct

