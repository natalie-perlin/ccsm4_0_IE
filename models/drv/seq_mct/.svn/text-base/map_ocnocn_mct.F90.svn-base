module map_ocnocn_mct

!---------------------------------------------------------------------
!
! Purpose:
!
! Collect coupling routines for sequential coupling of ocnx - ocno
!       
! Author: T. Craig
!
!---------------------------------------------------------------------

  use mct_mod, only : mct_rearr

  implicit none

  save
  private  ! except

!--------------------------------------------------------------------------
! Public interfaces
!--------------------------------------------------------------------------

  public :: map_ocn2ocn_init_mct
  public :: map_ocnx2ocno_mct
  public :: map_ocno2ocnx_mct

  ! Note ccc is component, xxx is driver/coupler

  interface map_ocn2ocn_init_mct; module procedure &
    map_ccc2ccc_init_mct
  end interface
  interface map_ocnx2ocno_mct; module procedure &
    map_xxx2ccc_mct
  end interface
  interface map_ocno2ocnx_mct; module procedure &
    map_ccc2xxx_mct
  end interface

!--------------------------------------------------------------------------
! Public data
!--------------------------------------------------------------------------

!--------------------------------------------------------------------------
! Private data
!--------------------------------------------------------------------------

  type(mct_rearr), save :: re_xxx2ccc
  type(mct_rearr), save :: re_ccc2xxx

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

  character(*), parameter :: subName = '(map_ocnocn_mct)'

!=======================================================================
   contains
!=======================================================================

  subroutine map_ccc2ccc_init_mct(cdata_cc, x2c_cc, c2x_cc, id_cc, &
                                  cdata_cx, x2c_cx, c2x_cx, id_cx, id_join)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect
    use map_base_mct, only : setup_c2c_map

    implicit none
    !-----------------------------------------------------
    ! 
    ! Arguments
    !
    type(seq_cdata), intent(in)    :: cdata_cc
    type(mct_aVect), intent(inout) :: x2c_cc
    type(mct_aVect), intent(inout) :: c2x_cc
    integer        , intent(in)    :: id_cc
    type(seq_cdata), intent(inout) :: cdata_cx
    type(mct_aVect), intent(inout) :: x2c_cx
    type(mct_aVect), intent(inout) :: c2x_cx
    integer        , intent(in)    :: id_cx
    integer        , intent(in)    :: id_join
    !-----------------------------------------------------

    call setup_c2c_map(cdata_cc, id_cc, cdata_cx, id_cx, id_join, &
                       re_ccc2xxx, re_xxx2ccc, x2c_cc=x2c_cc, c2x_cc=c2x_cc, &
                       x2c_cx=x2c_cx, c2x_cx=c2x_cx, gsmap_same=gsmapsame)

  end subroutine map_ccc2ccc_init_mct

!=======================================================================

  subroutine map_ccc2xxx_mct(cdata_cc, av_cc, cdata_cx, av_cx, fldlist)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect
    use map_base_mct, only : map_c2x

    !-----------------------------------------------------
    ! 
    ! Arguments
    !
    type(seq_cdata), intent(in) :: cdata_cc
    type(mct_aVect), intent(in) :: av_cc
    type(seq_cdata), intent(in) :: cdata_cx
    type(mct_aVect), intent(out) :: av_cx
    character(len=*), intent(in), optional :: fldlist  ! this is an rList
    !-----------------------------------------------------

    call map_c2x(cdata_cc, av_cc, cdata_cx, av_cx, re_ccc2xxx, re_xxx2ccc, &
                 use_vector, use_alltoall, gsmap_same=gsmapsame, &
                 copyoption=copyoption, field_list=fldlist)

  end subroutine map_ccc2xxx_mct

!=======================================================================

  subroutine map_xxx2ccc_mct(cdata_cx, av_cx, cdata_cc, av_cc, fldlist)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect
    use map_base_mct, only : map_x2c

    implicit none

    !-----------------------------------------------------
    ! 
    ! Arguments
    !
    type(seq_cdata),intent(in) :: cdata_cx
    type(mct_aVect),intent(in) :: av_cx
    type(seq_cdata),intent(in) :: cdata_cc
    type(mct_aVect),intent(out):: av_cc
    character(len=*),intent(in), optional :: fldlist
    !-----------------------------------------------------

    call map_x2c(cdata_cx, av_cx, cdata_cc, av_cc, re_ccc2xxx, &
                 re_xxx2ccc, use_vector, use_alltoall, &
                 gsmap_same=gsmapsame, copyoption=copyoption, &
                 field_list=fldlist)

  end subroutine map_xxx2ccc_mct

!=======================================================================


end module map_ocnocn_mct
