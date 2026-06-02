!! Fortran 90 Module map_base_mct

!> Generic utility functions for mapping
!!
!! \author Nathan C. Hearn
!! \date September 3, 2011
!<


#if (1 == 0)
#define VERIFY_C2X
#endif


module map_base_mct

  implicit none

  save
  private

  public :: setup_c2c_map
  public :: map_c2x
  public :: map_x2c

contains

  subroutine setup_c2c_map(cdata_cc, id_cc, cdata_cx, id_cx, id_join, &
                           re_ccc2xxx, re_xxx2ccc, x2c_cc, c2x_cc, &
                           x2c_cx, c2x_cx, gsmap_same, reuse_cdata_cx)
  
    use mct_mod, only : mct_avect, mct_rearr, mct_gsmap
    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use seq_comm_mct, only : logunit, seq_comm_iamroot
    use seq_rearr_mod, only : seq_rearr_init, seq_rearr_gsmapidentical

    implicit none

    type(seq_cdata), intent(in) :: cdata_cc
    integer, intent(in) :: id_cc

    type(seq_cdata), intent(inout) :: cdata_cx
    integer, intent(in) :: id_cx
    integer, intent(in) :: id_join

    type(mct_rearr), intent(inout) :: re_ccc2xxx
    type(mct_rearr), intent(inout) :: re_xxx2ccc

    type(mct_avect), intent(inout), optional :: x2c_cc
    type(mct_avect), intent(inout), optional :: c2x_cc

    type(mct_avect), intent(inout), optional :: x2c_cx
    type(mct_avect), intent(inout), optional :: c2x_cx

    logical, intent(out), optional :: gsmap_same
    logical, intent(in), optional :: reuse_cdata_cx

    integer :: inst_index

    type(mct_gsmap), pointer :: gsmap_cc
    type(mct_gsmap), pointer :: gsmap_cx

    character(len=*), parameter :: sub_name = "(setup_c2c_map) "

    call seq_cdata_setptrs(cdata_cc, comp_inst_index=inst_index)

    call seq_rearr_init(cdata_cc, x2c_cc, c2x_cc, ID_cc, cdata_cx, x2c_cx, &
                        c2x_cx, id_cx, id_join, re_ccc2xxx, &
                        re_xxx2ccc, reuse_cdata_cx)

    call seq_cdata_setptrs(cdata_cc, gsmap=gsmap_cc)
    call seq_cdata_setptrs(cdata_cx, gsmap=gsmap_cx)

    if (seq_rearr_gsmapIdentical(gsmap_cc,gsmap_cx)) then
       if (present(gsmap_same)) then
          gsmap_same = .true.
       end if

       if (seq_comm_iamroot(id_join)) then
          write(logunit, fmt=*) sub_name // " " // cdata_cc%name &
               // ' instance index ', inst_index, " and " // cdata_cx%name &
               // " - gsmaps ARE IDENTICAL"
       end if
    else
       if (seq_comm_iamroot(ID_join)) then
          write(logunit, fmt=*) sub_name // " " // cdata_cc%name &
               // ' component index ', inst_index, " and " &
               // cdata_cx%name // ' - gsmaps are not identical'
       end if

       if (present(gsmap_same)) then
          gsmap_same = .false.
       end if
    end if

  end subroutine setup_c2c_map


  subroutine map_c2x(cdata_cc, av_cc, cdata_cx, av_cx, re_ccc2xxx, &
                     re_xxx2ccc, use_vector, use_alltoall, &
                     gsmap_same, copyoption, field_list)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect, mct_avect_copy, mct_rearr, &
                        mct_rearr_rearrange, mct_rearr_rearrange_fldlist

#ifdef VERIFY_C2X
    use mct_mod, only : mct_avect_init, mct_avect_nrattr, mct_avect_lsize, &
                        mct_avect_clean
    use seq_comm_mct, only : logunit
    use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
#endif

    implicit none

    type(seq_cdata), intent(in) :: cdata_cc
    type(mct_avect), intent(in) :: av_cc
    type(seq_cdata), intent(in) :: cdata_cx
    type(mct_avect), intent(inout) :: av_cx
    type(mct_rearr), intent(in) :: re_ccc2xxx
    type(mct_rearr), intent(in) :: re_xxx2ccc
    logical, intent(in) :: use_vector
    logical, intent(in) :: use_alltoall
    logical, intent(in), optional :: gsmap_same
    logical, intent(in), optional :: copyoption
    character(len=*), intent(in), optional :: field_list  ! this is an rList

    logical :: copy_avect

#ifdef VERIFY_C2X
    type(mct_avect) :: av_test
    integer :: k, n
#endif

    copy_avect = .false.

    if (present(copyoption) .and. present(gsmap_same)) then
       if (copyoption .and. gsmap_same) then
          copy_avect = .true.
       end if
    end if

    if (copy_avect) then
       call mct_avect_copy(av_cc, av_cx, rlist=field_list, vector=use_vector)

       !! Need a separate copy command if field_list or usevector not present?
    else
       if (present(field_list)) then
          call mct_rearr_rearrange_fldlist(av_cc, av_cx, re_ccc2xxx, &
                                           use_vector, use_alltoall, &
                                           field_list)
       else
          call mct_rearr_rearrange(av_cc, av_cx, re_ccc2xxx, &
                                   vector=use_vector, alltoall=use_alltoall)
       end if
    end if

#ifdef VERIFY_C2X
    call mct_avect_init(av_test, av_cc, mct_avect_lsize(av_cc))
    call mct_rearr_rearrange(av_cx, av_test, re_xxx2ccc, vector=use_vector, &
                             alltoall=use_alltoall)

    do k = 1, mct_avect_nrattr(av_cc)
       do n = 1, mct_avect_lsize(av_cc)
          if (av_cc%rattr(k, n) /= av_test%rattr(k, n)) then
             write(logunit, fmt=*) 'tcz r1 ', mct_avect_nrattr(av_cc), &
                  mct_avect_nrattr(av_test), mct_avect_lsize(av_cc), &
                  mct_avect_lsize(av_test), mct_avect_lsize(av_cx)

             write(logunit, fmt=*) 'tcz diff ', k, n, av_cc%rattr(k, n), &
                  av_test%rattr(k, n)
             
             call shr_sys_flush(logunit)
             call shr_sys_abort()
          end if
       end do
    end do

    call mct_avect_clean(av_test)
#endif  // VERIFY_C2X

  end subroutine map_c2x


  subroutine map_x2c(cdata_cx, av_cx, cdata_cc, av_cc, re_ccc2xxx, &
                     re_xxx2ccc, use_vector, use_alltoall, gsmap_same, &
                     copyoption, field_list)

    use seq_cdata_mod, only : seq_cdata
    use mct_mod, only : mct_avect, mct_rearr

    implicit none

    type(seq_cdata), intent(in) :: cdata_cx
    type(mct_avect), intent(in) :: av_cx
    type(seq_cdata), intent(in) :: cdata_cc
    type(mct_avect), intent(inout) :: av_cc
    type(mct_rearr), intent(in) :: re_ccc2xxx
    type(mct_rearr), intent(in) :: re_xxx2ccc
    logical, intent(in) :: use_vector
    logical, intent(in) :: use_alltoall
    logical, intent(in), optional :: gsmap_same
    logical, intent(in), optional :: copyoption
    character(len=*), intent(in), optional :: field_list  ! this is an rList

    !! Just reverse the order of the input and output data, as well as the
    !! rearrangers, and send through map_x2c

    call map_c2x(cdata_cx, av_cx, cdata_cc, av_cc, re_xxx2ccc, re_ccc2xxx, &
                 use_vector, use_alltoall, gsmap_same=gsmap_same, &
                 copyoption=copyoption, field_list=field_list)
    
  end subroutine map_x2c


end module map_base_mct
