module mrg_x2o_mct

  use mrg_base_mct, only : MergeInfo,MRG_TYPE_SINGLE

  use seq_multiinst_mod, only : num_inst_ocn

  implicit none

  save
  private ! except

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: mrg_x2o_init_mct
  public :: mrg_x2o_run_mct
  public :: mrg_x2o_final_mct

!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

   integer, parameter :: default_atm_merge_type_id = MRG_TYPE_SINGLE
   integer, parameter :: default_atm_merge_instance = 1

   type(MergeInfo), dimension(num_inst_ocn), save :: atm_mrg_info

   integer, parameter :: default_ice_merge_type_id = MRG_TYPE_SINGLE
   integer, parameter :: default_ice_merge_instance = 1

   type(MergeInfo), dimension(num_inst_ocn), save :: ice_mrg_info

   integer, parameter :: default_lnd_merge_type_id = MRG_TYPE_SINGLE
   integer, parameter :: default_lnd_merge_instance = 1

   type(MergeInfo), dimension(num_inst_ocn), save :: lnd_mrg_info

   logical, dimension(num_inst_ocn), save :: cplocn_root

#ifdef CPP_VECTOR
    logical, parameter :: use_vector = .true.
#else
    logical, parameter :: use_vector = .false.
#endif

!==============================================================================
contains
!==============================================================================

  subroutine mrg_x2o_init_mct(ocn_inst_idx, cdata_o, a2x_o, i2x_o, r2x_o, &
                              nmlfile)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_avect_init, mct_avect_zero, &
                        mct_gsmap, mct_gsmap_lsize
    use seq_comm_mct, only : seq_comm_iamroot
    use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
    use shr_file_mod, only : shr_file_getunit, shr_file_freeunit
    use seq_comm_mct, only : logunit
    use seq_flds_mod, only : seq_flds_a2x_fields, seq_flds_i2x_fields, &
                             seq_flds_r2x_fields
    use seq_multiinst_mod, only : num_inst_atm, num_inst_ice, num_inst_lnd, &
                                  ATM_COMP_TYPE_ID, ICE_COMP_TYPE_ID, &
                                  OCN_COMP_TYPE_ID, LND_COMP_TYPE_ID
    use mrg_base_mct, only : build_mergeinfo, MRG_TYPE_SINGLE_LABEL, &
                             MRG_TYPE_LINKED_LABEL,&
                             read_merge_type, max_mrg_type_label_len

    !----------------------------------------------------------------------- 
    integer, intent(in) :: ocn_inst_idx  !! Current ocean instance
    type(seq_cdata), intent(in)    :: cdata_o
    type(mct_aVect), intent(inout) :: a2x_o(num_inst_atm)
    type(mct_aVect), intent(inout) :: i2x_o(num_inst_ice)
    type(mct_aVect), intent(inout) :: r2x_o(num_inst_lnd)
    character(len=*), optional, intent(in) :: nmlfile  !! Namelist file

    type(mct_gsMap), pointer       :: gsMap_ocn
    integer                        :: mpicom
    integer :: lsize
    
    character(len=*), parameter     :: sub_name = "(mrg_x2o_init_mct)"

    integer :: atm_inst_idx
    integer :: ice_inst_idx
    integer :: lnd_inst_idx

    character(len=max_mrg_type_label_len) :: atm_merge_type &
       = MRG_TYPE_SINGLE_LABEL
    
    character(len=max_mrg_type_label_len) :: ice_merge_type &
       = MRG_TYPE_SINGLE_LABEL
    
    character(len=max_mrg_type_label_len) :: lnd_merge_type &
       = MRG_TYPE_SINGLE_LABEL
    
    integer :: atm_merge_instance
    integer :: atm_mrg_type_id
    integer :: atm_mrg_inst

    integer :: ice_merge_instance
    integer :: ice_mrg_type_id
    integer :: ice_mrg_inst

    integer :: lnd_merge_instance
    integer :: lnd_mrg_type_id
    integer :: lnd_mrg_inst

    integer :: err_code
    integer :: namelist_unit

    logical :: current_root

    namelist /ocn_merge_params/ atm_merge_type, atm_merge_instance, &
                                ice_merge_type, ice_merge_instance, &
                                lnd_merge_type, lnd_merge_instance

    !-----------------------------------------------------------------------

    namelist_unit = -1

    atm_mrg_type_id = default_atm_merge_type_id
    atm_mrg_inst = default_atm_merge_instance

    ice_mrg_type_id = default_ice_merge_type_id
    ice_mrg_inst = default_ice_merge_instance

    lnd_mrg_type_id = default_lnd_merge_type_id
    lnd_mrg_inst = default_lnd_merge_instance

    !! Determine if this is the root component-coupler process

    current_root = seq_comm_iamroot(cdata_o%id)
    cplocn_root(ocn_inst_idx) = current_root

    !! Read the name list file

    if (present(nmlfile)) then
       namelist_unit = shr_file_getunit()
       
       open(namelist_unit, file=nmlfile, status="old", action="read")
       read(namelist_unit, nml=ocn_merge_params, iostat=err_code)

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
       
! nperlin 04/01/2015 add more options for merged components
! Needs to be set in env_run.xml (forming drv_in) input file: 
! atm_merge_type, atm_merge_instance, lnd_merge_type, lnd_merge_instance,
! ice_merge_type, ice_merge_instance.
! If xxx_merge_type='SINGLE', use the variables xxx_merge_instance from drv_in;
! otherwise the variable xxx_merge_instance is not used/needed
! 04/02/2015  "SINGLE" and "LINKED" cases: assign xxx_mrg_inst 
                       
       atm_mrg_type_id = read_merge_type(atm_merge_type)
       if ( atm_merge_type == MRG_TYPE_SINGLE_LABEL ) then
          atm_mrg_inst = atm_merge_instance
       elseif ( atm_merge_type == MRG_TYPE_LINKED_LABEL ) then
          if ((num_inst_ocn > 1) .and.                    &
              (num_inst_ocn == num_inst_atm)) then
             atm_mrg_inst = ocn_inst_idx
          endif
       endif
!
       ice_mrg_type_id = read_merge_type(ice_merge_type)
       if ( ice_merge_type == MRG_TYPE_SINGLE_LABEL ) then
          ice_mrg_inst = ice_merge_instance
       elseif ( ice_merge_type == MRG_TYPE_LINKED_LABEL ) then
          if ((num_inst_ocn > 1) .and.                    &
              (num_inst_ocn == num_inst_ice)) then
             ice_mrg_inst = ocn_inst_idx
          endif
       endif
!
       lnd_mrg_type_id = read_merge_type(lnd_merge_type)
       if ( lnd_merge_type == MRG_TYPE_SINGLE_LABEL ) then
          lnd_mrg_inst = lnd_merge_instance
       elseif ( lnd_merge_type == MRG_TYPE_LINKED_LABEL ) then
          if ((num_inst_ocn > 1) .and.                    &
              (num_inst_ocn == num_inst_lnd)) then
             lnd_mrg_inst = ocn_inst_idx
          endif
       endif
    end if

    call build_mergeinfo(atm_mrg_info(ocn_inst_idx), OCN_COMP_TYPE_ID, &
                         ocn_inst_idx, ATM_COMP_TYPE_ID, atm_mrg_type_id, &
                         merge_instance=atm_mrg_inst, &
                         report_settings=current_root)

    call build_mergeinfo(ice_mrg_info(ocn_inst_idx), OCN_COMP_TYPE_ID, &
                         ocn_inst_idx, ICE_COMP_TYPE_ID, ice_mrg_type_id, &
                         merge_instance=ice_mrg_inst, &
                         report_settings=current_root)

    call build_mergeinfo(lnd_mrg_info(ocn_inst_idx), OCN_COMP_TYPE_ID, &
                         ocn_inst_idx, LND_COMP_TYPE_ID, lnd_mrg_type_id, &
                         merge_instance=lnd_mrg_inst, &
                         report_settings=current_root)

    !! Set gsMap
    
    call seq_cdata_setptrs(cdata_o, gsMap=gsMap_ocn, mpicom=mpicom)

    !! Get the size of the GS map

    lsize = mct_GSMap_lsize(GSMap_ocn, mpicom)

    !! Initialize av for atmosphere export state on ocn decomp

    do atm_inst_idx = 1, num_inst_atm
       call mct_aVect_init(a2x_o(atm_inst_idx), rList=seq_flds_a2x_fields, &
                           lsize=lsize)
       call mct_aVect_zero(a2x_o(atm_inst_idx))
    end do

    !! Initialize av for ice export state on ocn decomp

    do ice_inst_idx = 1, num_inst_ice
       call mct_aVect_init(i2x_o(ice_inst_idx), rList=seq_flds_i2x_fields, &
                           lsize=lsize)
       call mct_aVect_zero(i2x_o(ice_inst_idx))
    end do

    !! Initialize av for rof export state on ocn decomp

    do lnd_inst_idx = 1, num_inst_lnd
      call mct_aVect_init(r2x_o(lnd_inst_idx), rList=seq_flds_r2x_fields, lsize=lsize)
      call mct_aVect_zero(r2x_o(lnd_inst_idx))
    end do

  end subroutine mrg_x2o_init_mct

!==============================================================================

  subroutine mrg_x2o_run_mct(ocn_inst_idx, cdata_o, a2x_o, i2x_o, r2x_o, &
                             xao_o, x2o_o, fractions_i )

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_avect_init, mct_avect_zero, &
                        mct_avect_copy, mct_avect_lsize, mct_avect_indexra, &
                        mct_avect_clean
    use seq_infodata_mod, only : seq_infodata_type, seq_infodata_getdata
    use seq_multiinst_mod, only : num_inst_atm, num_inst_ice, num_inst_lnd
    use seq_comm_mct, only : logunit, loglevel
    use mrg_base_mct, only : compute_merged_comp_av
    use shr_kind_mod, only: r8 => shr_kind_r8, cl => shr_kind_cl
    use seq_flds_indices

    implicit none

    !----------------------------------------------------------------------- 
    !
    ! Arguments
    !
    integer, intent(in) :: ocn_inst_idx
    type(seq_cdata), intent(in)    :: cdata_o
    type(mct_aVect), intent(in)    :: a2x_o(num_inst_atm)
    type(mct_aVect), intent(in)    :: i2x_o(num_inst_ice)
    type(mct_aVect), intent(in)    :: r2x_o(num_inst_lnd)
    type(mct_aVect), intent(in)    :: xao_o(num_inst_atm)
    type(mct_aVect), intent(in)    :: fractions_i(num_inst_ice)
    type(mct_aVect), intent(inout) :: x2o_o
    !
    ! Local variables
    !
    integer  :: n, ki, ko, idx, iidx
    integer  :: lsize
    real(r8) :: ifrac
    real(r8) :: afrac
    logical  :: use_vector    ! use vector-friendly mct_copy
    real(r8) :: flux_epbalfact
    character(len=cl) :: flux_epbal
    type(seq_infodata_type),pointer :: infodata
    real(r8) :: avsdr, anidr, avsdf, anidf   ! albedos
    real(r8) :: fswabsv, fswabsi             ! sw

    type(mct_aVect) :: a2x_o_mrg
    type(mct_aVect) :: xao_o_mrg
    type(mct_aVect) :: i2x_o_mrg
    type(mct_aVect) :: r2x_o_mrg

    !----- formats -----
    character(*),parameter :: F01 =   "('(mrg_x2o_run_mct) ',a,3e11.3,a,f9.6)"
    character(*),parameter :: subName = '(mrg_x2o_run_mct) '
    !----------------------------------------------------------------------- 

    !! Initialize the merge AVs

    if (num_inst_atm > 0) then
       call mct_avect_init(a2x_o_mrg, a2x_o(1), &
                           lsize=mct_avect_lsize(a2x_o(1)))
       call mct_avect_init(xao_o_mrg, xao_o(1), &
                           lsize=mct_avect_lsize(xao_o(1)))
    else
       call mct_avect_init(a2x_o_mrg, x2o_o, lsize=mct_avect_lsize(x2o_o))
       call mct_avect_init(xao_o_mrg, x2o_o, lsize=mct_avect_lsize(x2o_o))
    end if

    call mct_avect_zero(a2x_o_mrg)
    call mct_avect_zero(xao_o_mrg)


    if (num_inst_ice > 0) then
       call mct_avect_init(i2x_o_mrg, i2x_o(1), &
                           lsize=mct_avect_lsize(i2x_o(1)))
    else
       call mct_avect_init(i2x_o_mrg, x2o_o, lsize=mct_avect_lsize(x2o_o))
    end if

    call mct_avect_zero(i2x_o_mrg)

    if (num_inst_lnd > 0) then
       call mct_avect_init(r2x_o_mrg, r2x_o(1), &
                           lsize=mct_avect_lsize(r2x_o(1)))
    else
       call mct_avect_init(r2x_o_mrg, x2o_o, lsize=mct_avect_lsize(x2o_o))
    end if

    call mct_avect_zero(r2x_o_mrg)

    !! Get the merged atmosphere attribute vectors

    if (num_inst_atm > 0) then
       call compute_merged_comp_av(atm_mrg_info(ocn_inst_idx), a2x_o, &
                                   use_vector, a2x_o_mrg)

       call compute_merged_comp_av(atm_mrg_info(ocn_inst_idx), xao_o, &
                                   use_vector, xao_o_mrg)
    end if

    !! Get the merged sea-ice attribute vectors

    if (num_inst_ice > 0) then
       call compute_merged_comp_av(ice_mrg_info(ocn_inst_idx), i2x_o, &
                                   use_vector, i2x_o_mrg)
    end if

    !! Get the merged runoff attribute vectors

    if (num_inst_lnd > 0) then
       call compute_merged_comp_av(lnd_mrg_info(ocn_inst_idx), r2x_o, &
                                   use_vector, r2x_o_mrg)
    end if

    !! Copy the data

    call seq_cdata_setptrs(cdata_o, infodata=infodata)

!CMB these are needed still since they fill in x2o_Si_ifrac, x2o_Sx_duu10n, x2o_Sa_pslv, x2o_Sa_co2prog, x2o_Forr_roff, x2o_Forr_ioff with simple means
!CMB would be nice if could just isolate to these variables but instead waist cpu
    call mct_aVect_copy(aVin=a2x_o_mrg, aVout=x2o_o, vector=use_vector)
    call mct_aVect_copy(aVin=i2x_o_mrg, aVout=x2o_o, vector=use_vector)
    call mct_aVect_copy(aVin=r2x_o_mrg, aVout=x2o_o, vector=use_vector)
    call mct_aVect_copy(aVin=xao_o_mrg, aVout=x2o_o, vector=use_vector)

    call seq_infodata_GetData(infodata,flux_epbal=flux_epbal)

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
!write(6,*) 'cmb mrg_x2o_mct before things get ugly'

! CMB now things get ugly, the simple means done by the compute_merged_comp_av routine are not
! correct when the fractions are changing. Redo correctly

       x2o_o%rAttr(index_x2o_Foxx_taux ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_tauy ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_swnet,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_lat  ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_sen  ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_evap ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_lwup ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_lwdn ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_snow ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_rain ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_melth,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_meltw,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_salt ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_prec ,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_bcphidry,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_bcphodry,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_bcphiwet,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_ocphidry,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_ocphodry,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_ocphiwet,:) = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstwet1,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstwet2,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstwet3,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstwet4,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstdry1,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstdry2,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstdry3,:)  = 0.
       x2o_o%rAttr(index_x2o_Foxx_dstdry4,:)  = 0.

      iidx = 1
      do idx = 1, num_inst_atm

        if (num_inst_ice == num_inst_atm) iidx = idx
        ki = mct_aVect_indexRa(fractions_i(iidx),"ifrac",perrWith=subName)
        ko = mct_aVect_indexRa(fractions_i(iidx),"ofrac",perrWith=subName)
        lsize = mct_aVect_lsize(x2o_o)
!write(6,*) 'cmb mrg_x2o_mct ki,ko',ki,ko

        do n = 1,lsize

         ifrac = fractions_i(iidx)%rAttr(ki,n) ! fraction in contact with ice
         afrac = fractions_i(iidx)%rAttr(ko,n) ! fraction in contact with atm

!write(6,'(A,2F9.3)') 'cmb mrg_x2o_mct prenorm',ifrac, afrac
         if ((ifrac + afrac) /= 0._r8) then
           ifrac = ifrac / (ifrac + afrac) / num_inst_atm 
           afrac = afrac / (ifrac + afrac) / num_inst_atm
         endif

!write(6,'(A,2F9.3)') 'cmb mrg_x2o_mct ',ifrac, afrac
       x2o_o%rAttr(index_x2o_Foxx_taux ,n) = x2o_o%rAttr(index_x2o_Foxx_taux ,n) + &
                                             xao_o(idx)%rAttr(index_xao_Faox_taux ,n) * afrac + &
                                             i2x_o(iidx)%rAttr(index_i2x_Fioi_taux ,n) * ifrac

       x2o_o%rAttr(index_x2o_Foxx_tauy ,n) = x2o_o%rAttr(index_x2o_Foxx_tauy ,n) + &
                                             xao_o(idx)%rAttr(index_xao_Faox_tauy ,n) * afrac + &
                                             i2x_o(iidx)%rAttr(index_i2x_Fioi_tauy ,n) * ifrac 

       ! --- was flux_solar:
       avsdr = xao_o(idx)%rAttr(index_xao_So_avsdr,n)  
       anidr = xao_o(idx)%rAttr(index_xao_So_anidr,n)
       avsdf = xao_o(idx)%rAttr(index_xao_So_avsdf,n)  
       anidf = xao_o(idx)%rAttr(index_xao_So_anidf,n)
       fswabsv  =  a2x_o(idx)%rAttr(index_a2x_Faxa_swvdr,n) * (1.0_R8 - avsdr) &
                 + a2x_o(idx)%rAttr(index_a2x_Faxa_swvdf,n) * (1.0_R8 - avsdf)
       fswabsi  =  a2x_o(idx)%rAttr(index_a2x_Faxa_swndr,n) * (1.0_R8 - anidr) &
                 + a2x_o(idx)%rAttr(index_a2x_Faxa_swndf,n) * (1.0_R8 - anidf)

       x2o_o%rAttr(index_x2o_Foxx_swnet,n) = x2o_o%rAttr(index_x2o_Foxx_swnet,n) + &
                                             (fswabsv + fswabsi)                 * afrac + &
                                             i2x_o(iidx)%rAttr(index_i2x_Fioi_swpen,n) * ifrac

       x2o_o%rAttr(index_x2o_Foxx_lat  ,n) = x2o_o%rAttr(index_x2o_Foxx_lat  ,n) + &
                                             xao_o(idx)%rAttr(index_xao_Faox_lat  ,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_sen  ,n) = x2o_o%rAttr(index_x2o_Foxx_sen  ,n) + &
                                             xao_o(idx)%rAttr(index_xao_Faox_sen  ,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_evap ,n) = x2o_o%rAttr(index_x2o_Foxx_evap ,n) + &
                                             xao_o(idx)%rAttr(index_xao_Faox_evap ,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_lwup ,n) = x2o_o%rAttr(index_x2o_Foxx_lwup ,n) + &
                                             xao_o(idx)%rAttr(index_xao_Faox_lwup ,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_lwdn ,n) = x2o_o%rAttr(index_x2o_Foxx_lwdn ,n) + &
                                             a2x_o(idx)%rAttr(index_a2x_Faxa_lwdn ,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_snow ,n) = x2o_o%rAttr(index_x2o_Foxx_snow ,n) + &
                                             a2x_o(idx)%rAttr(index_a2x_Faxa_snowc,n) * afrac + &
                                             a2x_o(idx)%rAttr(index_a2x_Faxa_snowl,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_rain ,n) = x2o_o%rAttr(index_x2o_Foxx_rain ,n) + &
                                             a2x_o(idx)%rAttr(index_a2x_Faxa_rainc,n) * afrac + &
                                             a2x_o(idx)%rAttr(index_a2x_Faxa_rainl,n) * afrac

       x2o_o%rAttr(index_x2o_Foxx_melth,n) = x2o_o%rAttr(index_x2o_Foxx_melth,n) + &
                                             i2x_o(iidx)%rAttr(index_i2x_Fioi_melth,n) * ifrac
       x2o_o%rAttr(index_x2o_Foxx_meltw,n) = x2o_o%rAttr(index_x2o_Foxx_meltw,n) + &
                                             i2x_o(iidx)%rAttr(index_i2x_Fioi_meltw,n) * ifrac
       x2o_o%rAttr(index_x2o_Foxx_salt ,n) = x2o_o%rAttr(index_x2o_Foxx_salt ,n) + &
                                             i2x_o(iidx)%rAttr(index_i2x_Fioi_salt ,n) * ifrac

       x2o_o%rAttr(index_x2o_Foxx_bcphidry,n) = x2o_o%rAttr(index_x2o_Foxx_bcphidry,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_bcphidry,n) * afrac
       x2o_o%rAttr(index_x2o_Foxx_bcphodry,n) = x2o_o%rAttr(index_x2o_Foxx_bcphodry,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_bcphodry,n) * afrac
       x2o_o%rAttr(index_x2o_Foxx_bcphiwet,n) = x2o_o%rAttr(index_x2o_Foxx_bcphiwet,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_bcphiwet,n) * afrac
       x2o_o%rAttr(index_x2o_Foxx_ocphidry,n) = x2o_o%rAttr(index_x2o_Foxx_ocphidry,n) + & 
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_ocphidry,n) * afrac
       x2o_o%rAttr(index_x2o_Foxx_ocphodry,n) = x2o_o%rAttr(index_x2o_Foxx_ocphodry,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_ocphodry,n) * afrac
       x2o_o%rAttr(index_x2o_Foxx_ocphiwet,n) = x2o_o%rAttr(index_x2o_Foxx_ocphiwet,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_ocphiwet,n) * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstwet1,n)  = x2o_o%rAttr(index_x2o_Foxx_dstwet1,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstwet1,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstwet2,n)  = x2o_o%rAttr(index_x2o_Foxx_dstwet2,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstwet2,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstwet3,n)  = x2o_o%rAttr(index_x2o_Foxx_dstwet3,n)  + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstwet3,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstwet4,n)  = x2o_o%rAttr(index_x2o_Foxx_dstwet4,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstwet4,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstdry1,n)  = x2o_o%rAttr(index_x2o_Foxx_dstdry1,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstdry1,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstdry2,n)  = x2o_o%rAttr(index_x2o_Foxx_dstdry2,n) + & 
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstdry2,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstdry3,n)  = x2o_o%rAttr(index_x2o_Foxx_dstdry3,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstdry3,n)  * afrac
       x2o_o%rAttr(index_x2o_Foxx_dstdry4,n)  = x2o_o%rAttr(index_x2o_Foxx_dstdry4,n) + &
                                                a2x_o(idx)%rAttr(index_a2x_Faxa_dstdry4,n)  * afrac


      enddo ! loop of n

!write(6,*) 'cmb mrg_x2o_mct idx loop done ',idx
      enddo ! loop of atm_inst


    do n = 1,lsize
       x2o_o%rAttr(index_x2o_Foxx_rain ,n) = x2o_o%rAttr(index_x2o_Foxx_rain ,n) * flux_epbalfact
       x2o_o%rAttr(index_x2o_Foxx_snow ,n) = x2o_o%rAttr(index_x2o_Foxx_snow ,n) * flux_epbalfact
       x2o_o%rAttr(index_x2o_Forr_roff ,n) = x2o_o%rAttr(index_x2o_Forr_roff ,n) * flux_epbalfact
       x2o_o%rAttr(index_x2o_Forr_ioff ,n) = x2o_o%rAttr(index_x2o_Forr_ioff ,n) * flux_epbalfact

       x2o_o%rAttr(index_x2o_Foxx_prec ,n) = x2o_o%rAttr(index_x2o_Foxx_rain ,n) + &
                                             x2o_o%rAttr(index_x2o_Foxx_snow ,n)
    enddo


    call mct_aVect_clean(a2x_o_mrg)
    call mct_aVect_clean(xao_o_mrg)
    call mct_aVect_clean(i2x_o_mrg)


  end subroutine mrg_x2o_run_mct
!
!===========================================================================================
!
  subroutine mrg_x2o_final_mct
    ! ******************
    ! Do nothing for now
    ! ******************
  end subroutine mrg_x2o_final_mct

end module mrg_x2o_mct


