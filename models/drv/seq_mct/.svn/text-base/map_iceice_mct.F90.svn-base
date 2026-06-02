module map_iceice_mct

!---------------------------------------------------------------------
!
! Purpose:
!
! Collect coupling routines for sequential coupling of icex - icei
!       
! Author: T. Craig
!
!---------------------------------------------------------------------

  use mct_mod, only : mct_rearr
  use seq_multiinst_mod, only : num_inst_ice

  implicit none

  save
  private  ! except

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: map_ice2ice_init_mct
  public :: map_icex2icei_mct
  public :: map_icei2icex_mct

  ! Note ccc is component, xxx is driver/coupler

  interface map_ice2ice_init_mct; module procedure &
    map_ccc2ccc_init_mct
  end interface
  interface map_icex2icei_mct; module procedure &
    map_xxx2ccc_mct
  end interface
  interface map_icei2icex_mct; module procedure &
    map_ccc2xxx_mct
  end interface

!--------------------------------------------------------------------------
! Public data
!--------------------------------------------------------------------------

!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

  type(mct_rearr), save :: re_xxx2ccc(num_inst_ice)
  type(mct_rearr), save :: re_ccc2xxx(num_inst_ice)

#ifdef CPP_VECTOR
    logical, parameter :: use_vector = .true.
#else
    logical, parameter :: use_vector = .false.
#endif

#ifdef SYSUNICOS
    logical, parameter :: use_alltoall = .true.
#else
    logical, parameter :: use_alltoall = .false.
#endif

  logical, save :: copyoption = .true.    ! copy AV if possible
  logical, save :: gsmapSame  = .false.    ! if gsmaps are same

  character(*), parameter :: subName = '(map_iceice_mct)'

!=======================================================================
   contains
!=======================================================================

  subroutine map_ccc2ccc_init_mct(ice_inst_idx, cdata_cc, x2c_cc, c2x_cc, &
                                  id_cc, cdata_cx, x2c_cx, c2x_cx, id_cx, &
                                  id_join, iamin_cx)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect
    use map_base_mct, only : setup_c2c_map

    implicit none

    !-----------------------------------------------------
    ! 
    ! Arguments
    !
    integer, intent(in) :: ice_inst_idx
    type(seq_cdata),intent(in)    :: cdata_cc(num_inst_ice)
    type(mct_aVect),intent(inout) :: x2c_cc(num_inst_ice)
    type(mct_aVect),intent(inout) :: c2x_cc(num_inst_ice)
    integer        ,intent(in)    :: id_cc(num_inst_ice)
    type(seq_cdata),intent(inout) :: cdata_cx
    type(mct_aVect),intent(inout) :: x2c_cx(num_inst_ice)
    type(mct_aVect),intent(inout) :: c2x_cx(num_inst_ice)
    integer        ,intent(in)    :: id_cx
    integer        ,intent(in)    :: id_join(num_inst_ice)
    logical, intent(in) :: iamin_cx(num_inst_ice)  !! if in ICE-CPL group
    !-----------------------------------------------------

    if (iamin_cx(ice_inst_idx)) then
       call setup_c2c_map(cdata_cc(ice_inst_idx), id_cc(ice_inst_idx), &
                          cdata_cx, id_cx, id_join(ice_inst_idx), &
                          re_ccc2xxx(ice_inst_idx), re_xxx2ccc(ice_inst_idx), &
                          x2c_cc=x2c_cc(ice_inst_idx), &
                          c2x_cc=c2x_cc(ice_inst_idx), &
                          x2c_cx=x2c_cx(ice_inst_idx), &
                          c2x_cx=c2x_cx(ice_inst_idx), &
                          gsmap_same=gsmapsame)
    end if

  end subroutine map_ccc2ccc_init_mct

!=======================================================================

  subroutine map_ccc2xxx_mct(cdata_cc, av_cc, cdata_cx, av_cx, fldlist)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect
    use map_base_mct, only : map_c2x

    implicit none

    !-----------------------------------------------------
    ! 
    ! Arguments
    !
    type(seq_cdata), intent(in) :: cdata_cc
    type(mct_aVect), intent(in) :: av_cc
    type(seq_cdata), intent(in) :: cdata_cx
    type(mct_aVect), intent(out):: av_cx
    character(len=*), intent(in), optional :: fldlist  ! this is an rList
    !-----------------------------------------------------

    integer :: ice_inst_idx

    call seq_cdata_setptrs(cdata_cc, comp_inst_index=ice_inst_idx)

    call map_c2x(cdata_cc, av_cc, cdata_cx, av_cx, re_ccc2xxx(ice_inst_idx), &
                 re_xxx2ccc(ice_inst_idx), use_vector, use_alltoall, &
                 gsmap_same=gsmapsame, copyoption=copyoption, &
                 field_list=fldlist)

  end subroutine map_ccc2xxx_mct

!=======================================================================

  subroutine map_xxx2ccc_mct(cdata_cx, av_cx, cdata_cc, av_cc, fldlist)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect
    use map_base_mct, only : map_x2c

    implicit none

    !-----------------------------------------------------
    ! 
    ! Arguments
    !
    type(seq_cdata), intent(in) :: cdata_cx
    type(mct_aVect), intent(in) :: av_cx
    type(seq_cdata), intent(in) :: cdata_cc
    type(mct_aVect), intent(out):: av_cc
    character(len=*), intent(in), optional :: fldlist
    !-----------------------------------------------------

    integer :: ice_inst_idx

    call seq_cdata_setptrs(cdata_cc, comp_inst_index=ice_inst_idx)

    call map_x2c(cdata_cx, av_cx, cdata_cc, av_cc, re_ccc2xxx(ice_inst_idx), &
                 re_xxx2ccc(ice_inst_idx), use_vector, use_alltoall, &
                 gsmap_same=gsmapsame, copyoption=copyoption, &
                 field_list=fldlist)

  end subroutine map_xxx2ccc_mct

!=======================================================================

end module map_iceice_mct
