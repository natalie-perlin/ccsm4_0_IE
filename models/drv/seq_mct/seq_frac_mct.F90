!===============================================================================
! SVN $Id: $
! SVN $URL: $
!===============================================================================
!BOP ===========================================================================
!
! !MODULE: seq_frac_mct -- handles surface fractions.
!
!  Fraction Notes: tcraig, august 2008
!
!  the fractions fields are now afrac, ifrac, ofrac, lfrac, and lfrin.
!    afrac = fraction of atm on a grid
!    lfrac = fraction of lnd on a grid
!    ifrac = fraction of ice on a grid
!    ofrac = fraction of ocn on a grid
!    lfrin = land fraction defined by the land model
!      afrac, lfrac, ifrac, and ofrac are the self-consistent values in the 
!      system.  lfrin is the fraction on the land grid and is allowed to
!      vary from the self-consistent value as descibed below.
!  the fractions fields are defined for each grid in the fraction bundles as 
!    needed as follows.
!    character(*),parameter :: fraclist_a = 'afrac:ifrac:ofrac:lfrac:lfrin'
!    character(*),parameter :: fraclist_o = 'afrac:ifrac:ofrac'
!    character(*),parameter :: fraclist_i = 'afrac:ifrac:ofrac'
!    character(*),parameter :: fraclist_l = 'afrac:lfrac:lfrin'
!
!  we assume ocean and ice are on the same grids, same masks
!  we assume ocn2atm and ice2atm are masked maps
!  we assume lnd2atm is a global map
!  we assume that the ice fraction evolves in time but that
!    the land model fraction does not.  the ocean fraction then
!    is just the complement of the ice fraction over the region
!    of the ocean/ice mask.
!  we assume that component domains are filled with the total 
!    potential mask/fraction on that grid, but that the fractions
!    sent at run time are always the relative fraction covered.
!    for example, if an ice cell can be up to 50% covered in 
!    ice and 50% land, then the ice domain should have a fraction
!    value of 0.5 at that grid cell.  at run time though, the ice
!    fraction will be between 0.0 and 1.0 meaning that grid cells
!    is covered with between 0.0 and 0.5 by ice.  the "relative" fractions 
!    sent at run-time are corrected by the model to be total fractions
!    such that
!  in general, on every grid,
!              fractions_*(afrac) = 1.0
!              fractions_*(ifrac) + fractions_*(ofrac) + fractions_*(lfrac) = 1.0
!  where fractions_* are a bundle of fractions on a particular grid and 
!    *frac (ie afrac) is the fraction of a particular component in the bundle.
!
!  the fractions are computed fundamentally as follows (although the 
!    detailed implementation might be slightly different)
!  initialization (frac_init):
!    afrac is set on all grids
!      fractions_a(afrac) = 1.0
!      fractions_o(afrac) = mapa2o(fractions_a(afrac))
!      fractions_i(afrac) = mapa2i(fractions_a(afrac))
!      fractions_l(afrac) = mapa2l(fractions_a(afrac))
!    initially assume ifrac on all grids is zero
!      fractions_*(ifrac) = 0.0
!    fractions/masks provided by surface components
!      fractions_o(ofrac) = dom_o(frac)  ! ocean "mask"
!      fractions_l(lfrin) = dom_l(frac)  ! land model fraction
!    then mapped to the atm model
!      fractions_a(ofrac) = mapo2a(fractions_o(ofrac))
!      fractions_a(lfrin) = mapl2a(fractions_l(lfrin))
!    and a few things are then derived
!      fractions_a(lfrac) = 1.0 - fractions_a(ofrac)
!        this is truncated to zero for very small values (< 0.001)
!        to attempt to preserve non-land gridcells.
!      fractions_l(lfrac) = mapa2l(fractions_a(lfrac))
!    one final term is computed
!      dom_a(ascale) = fractions_a(lfrac)/fractions_a(lfrin)
!      dom_l(ascale) = mapa2l(dom_a(ascale))
!        these are used to correct land fluxes in budgets and lnd2rtm coupling
!        and are particularly important when the land model is running on 
!        a different grid than the atm model.  in the old system, this term
!        was treated as effectively 1.0 since there was always a check that
!        fractions_a(lfrac) ~ fractions_a(lfrin), namely that the land model
!        provided a land frac that complemented the ocean grid.  this is
!        no longer a requirement in this new system and as a result, the
!        ascale term can be thought of as a rescaling of the land fractions
!        in the land model to be exactly complementary to the ocean model
!        on whatever grid it may be running.
!  run-time (frac_set):
!    update fractions on ice grid
!      fractions_i(ifrac) = i2x_i(Si_ifrac)  ! ice frac from ice model
!      fractions_i(ofrac) = 1.0 - fractions_i(ifrac)
!        note: the relative fractions are corrected to total fractions
!      fractions_o(ifrac) = mapi2o(fractions_i(ifrac)) ! CMB I see no use for this and wish it did not exist
!      fractions_o(ofrac) = mapi2o(fractions_i(ofrac))
!      fractions_a(ifrac) = mapi2a(fractions_i(ifrac))
!      fractions_a(ofrac) = mapi2a(fractions_i(ofrac))
! 
!  fractions used in merging are as follows
!    mrg_x2a uses fractions_a(lfrac,ofrac,ifrac)
!    mrg_x2o needs to use fractions_i(ofrac,ifrac) normalized to one
!      normalization happens in mrg routine
!
!  fraction corrections in mapping are as follows
!    mapo2a uses *fractions_o(ofrac) and /fractions_a(ofrac) ! CMB I see no use for this and wish it did not exist
!    mapi2a uses *fractions_i(ifrac) and /fractions_a(ifrac)
!    mapl2a uses *fractions_l(lfrin) and /fractions_a(lfrin)
!    mapa2* should use *fractions_a(afrac) and /fractions_*(afrac) but this
!      has been defered since the ratio always close to 1.0
!
!  budgets use the standard afrac, ofrac, ifrac, and lfrac to compute
!    quantities except in the land budget which uses lfrin multiplied
!    by the scale factor, dom_l(ascale) to compute budgets.
!
!  fraction and domain checks
!    initialization:
!      dom_i = mapo2i(dom_o)  ! lat, lon, mask, area
!      where fractions_a(lfrac) > 0.0, fractions_a(lfrin) is also > 0.0
!         this ensures the land will provide data everywhere the atm needs it
!         and allows the land frac to be subtlely different from the
!         land fraction specified in the atm.
!      dom_a = mapl2a(dom_l)  ! if atm/lnd same grids
!      dom_a = mapo2a(dom_o)  ! if atm/ocn same grids
!      dom_a = mapi2a(dom_i)  ! if atm/ocn same grids
!      0.0-eps < fractions_*(*) < 1.0+eps
!      fractions_l(lfrin) = fractions_l(lfrac) 
!        only if atm/lnd same grids (but this is not formally required)
!        this is needed until dom_l(ascale) is sent to the land model
!        as an additional field for use in l2r mapping.
!    run time:
!      fractions_a(lfrac) + fractions_a(ofrac) + fractions_a(ifrac) ~ 1.0
!      0.0-eps < fractions_*(*) < 1.0+eps
!    
!!
!
! !REVISION HISTORY:
!    2007-may-07 - M. Vertenstein - initial port to cpl7.
!
! !INTERFACE: ------------------------------------------------------------------

module seq_frac_mct

  use mct_mod, only : mct_avect
  use seq_multiinst_mod, only : num_inst_atm, num_inst_ice, num_inst_lnd, &
                                num_inst_ocn
  use mrg_base_mct, only : MergeInfo, MRG_TYPE_SINGLE, MRG_TYPE_LINKED
  use shr_kind_mod, only: r8 => shr_kind_r8, cl => shr_kind_cl

  implicit none

  private
  save

  !! Public member functions

  public :: seq_frac_init
  public :: seq_frac_set
  !! public :: get_atm_merged_fract_ice NOT USED BPK
  !! public :: get_atm_merged_fract_ocn NOT USED BPK

  !! Private member functions

  private :: seq_frac_check

  !! Public member data

  !---------------------------------------------------
  ! fractions, only defined on cpl pes, dependent only on ice fraction
  !---------------------------------------------------

  !> Fractions on atm grid (one for each atmosphere instance)
  type(mct_aVect), public, target, save :: fractions_ax(num_inst_atm)

  !> Fractions on ice grid (one for each sea-ice instance)
  type(mct_aVect), public, target, save :: fractions_ix(num_inst_ice)

  !> Fractions on lnd grid (one for each land instance)
  type(mct_aVect), public, target, save :: fractions_lx(num_inst_lnd)

!CMB redundant with fractions_ix and redundancy is risky
!CMB  !> Fractions on ocn grid (one for each ocean instance)
!CMB  type(mct_aVect), public, target, save :: fractions_ox(num_inst_ocn)  

  !! Private member data

! CMB try to never use these and instead hard wire into code 
! the following is how to average ice fractions for atm component
! we allow only single iff num_ice_inst = 1 and linked iff num_ice_inst = num_atm_inst
  integer, parameter :: default_atm_ice_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_atm_ice_merge_single_inst = 1

! we allow only single iff num_lnd_inst = 1 and linked iff num_lnd_inst = num_atm_inst
  integer, parameter :: default_atm_lnd_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_atm_lnd_merge_single_inst = 1

! CMB this makes no sense, there is only one ocn allowed and each atmosphere sees the one ocn
! weighted by fraction_ix(n)%ofrac where n=1 iff num_ice_inst = 1 and n=num_atm_inst iff num_ice_inst = num_atm_inst
! will try to make this never used and hardwired instead 
  integer, parameter :: default_atm_ocn_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_atm_ocn_merge_single_inst = 1

! we allow only single iff num_ice_inst = 1 and linked iff num_ice_inst = num_atm_inst
  integer, parameter :: default_ice_atm_merge_type_id = MRG_TYPE_SINGLE 
  integer, parameter :: default_ice_atm_merge_single_inst = 1

! I do not know what this is and I am pretty sure it is never used anywhere
  integer, parameter :: default_ice_ice_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_ice_ice_merge_single_inst = 1

! this is always single, since there is only one ocn
  integer, parameter :: default_ice_ocn_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_ice_ocn_merge_single_inst = 1

! we allow only single iff num_lnd_inst = 1 and linked iff num_lnd_inst = num_atm_inst
  integer, parameter :: default_lnd_atm_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_lnd_atm_merge_single_inst = 1

! I do not know what this is and I am pretty sure it is never used anywhere
  integer, parameter :: default_lnd_ice_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_lnd_ice_merge_single_inst = 1

! weighted by fraction_ix(n)%ofrac where n=1 iff num_ice_inst = 1 and n=num_atm_inst iff num_ice_inst = num_atm_inst
! will try to make this never used and hardwired instead
  integer, parameter :: default_ocn_atm_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_ocn_atm_merge_single_inst = 1

! weighted by fraction_ix(n)%ofrac 
! will try to make this never used and hardwired instead
  integer, parameter :: default_ocn_ice_merge_type_id = MRG_TYPE_SINGLE
  integer, parameter :: default_ocn_ice_merge_single_inst = 1

  type(MergeInfo), dimension(num_inst_atm), save :: atm_ice_mrg_info
  type(MergeInfo), dimension(num_inst_atm), save :: atm_lnd_mrg_info
  type(MergeInfo), dimension(num_inst_atm), save :: atm_ocn_mrg_info
  type(MergeInfo), dimension(num_inst_ice), save :: ice_atm_mrg_info 
  type(MergeInfo), dimension(num_inst_ice), save :: ice_ice_mrg_info
  type(MergeInfo), dimension(num_inst_ice), save :: ice_ocn_mrg_info
  type(MergeInfo), dimension(num_inst_lnd), save :: lnd_atm_mrg_info
  type(MergeInfo), dimension(num_inst_lnd), save :: lnd_ice_mrg_info
  type(MergeInfo), dimension(num_inst_ocn), save :: ocn_atm_mrg_info
  type(MergeInfo), dimension(num_inst_ocn), save :: ocn_ice_mrg_info

  logical, save :: cplice_root

#ifdef CPP_VECTOR
  logical :: use_vector = .true.
#else
  logical :: use_vector = .false.
#endif
  
#ifdef SYSUNICOS
  logical :: use_alltoall = .true.
#else
  logical :: use_alltoall = .false.
#endif

  integer, private :: seq_frac_debug = 1 ! CMB changed to 2 and back to 1
  logical, private :: seq_frac_abort = .true.
  logical, private :: seq_frac_dead

  !--- standard ---
  real(r8),parameter :: eps_fracsum = 1.0e-02   ! allowed error in sum of fracs 
  real(r8),parameter :: eps_fracval = 1.0e-02   ! allowed error in any frac +- 0,1
  real(r8),parameter :: eps_fraclim = 1.0e-03   ! truncation limit in fractions_a(lfrac)
  logical ,parameter :: atm_frac_correct = .false. ! turn on frac correction on atm grid
  !--- standard plus atm fraction consistency ---
!  real(r8),parameter :: eps_fracsum = 1.0e-12   ! allowed error in sum of fracs 
!  real(r8),parameter :: eps_fracval = 1.0e-02   ! allowed error in any frac +- 0,1
!  real(r8),parameter :: eps_fraclim = 1.0e-03   ! truncation limit in fractions_a(lfrac)
!  logical ,parameter :: atm_frac_correct = .true. ! turn on frac correction on atm grid
  !--- unconstrained and area conserving? ---
!  real(r8),parameter :: eps_fracsum = 1.0e-12   ! allowed error in sum of fracs 
!  real(r8),parameter :: eps_fracval = 1.0e-02   ! allowed error in any frac +- 0,1
!  real(r8),parameter :: eps_fraclim = 1.0e-20   ! truncation limit in fractions_a(lfrac)
!  logical ,parameter :: atm_frac_correct = .true. ! turn on frac correction on atm grid

!===============================================================================
contains
!===============================================================================

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_frac_init 
!
! !DESCRIPTION:
!    Initialize fraction attribute vectors and necessary ocn/ice domain
!    fraction input if appropriate
!
! !REVISION HISTORY:
!    2007-may-07 - M. Vertenstein - initial cpl7 version.
!
! !INTERFACE: ------------------------------------------------------------------

  subroutine seq_frac_init(cdata_a, cdata_i, cdata_l, cdata_o, &
                           atm_present, ice_present, ocn_present, &
                           lnd_present, dead_comps, nmlfile)

    use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
    use mct_mod, only : mct_avect, mct_avect_lsize, mct_avect_init, &
                        mct_avect_zero, mct_avect_indexra, mct_avect_clean, &
                        mct_ggrid
    use map_atmice_mct, only : map_ice2atm_mct
    use map_atmlnd_mct, only : map_lnd2atm_mct, map_atm2lnd_mct
    use map_atmocn_mct, only : map_ocn2atm_mct, map_atm2ocn_mct
    use map_iceocn_mct, only : map_ocn2ice_mct, map_ice2ocn_mct
    use seq_comm_mct, only : seq_comm_iamroot, logunit
    use shr_file_mod, only : shr_file_getunit, shr_file_freeunit
    use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
    use seq_multiinst_mod, only : get_cplid, num_inst_atm, num_inst_ice, &
                                  num_inst_lnd, num_inst_ocn, &
                                  ATM_COMP_TYPE_ID, ICE_COMP_TYPE_ID, &
                                  LND_COMP_TYPE_ID, OCN_COMP_TYPE_ID
    use mrg_base_mct, only : build_mergeinfo, compute_merged_comp_av, &
                             max_mrg_type_label_len, MRG_TYPE_SINGLE_LABEL, &
                             read_merge_type

    implicit none

    ! !INPUT/OUTPUT PARAMETERS:

    type(seq_cdata), intent(in)    :: cdata_a
    type(seq_cdata), intent(in)    :: cdata_i
    type(seq_cdata), intent(in)    :: cdata_l
    type(seq_cdata), intent(in)    :: cdata_o
    logical, intent(in) :: atm_present  ! .true. => atmosphere is present
    logical        , intent(in)    :: ice_present   !< .true. => ocean is present and not aqua_planet
    logical        , intent(in)    :: ocn_present   !< .true. => ocean is present
    logical        , intent(in)    :: lnd_present   !< .true. => land is present
    logical        , intent(in)    :: dead_comps    !< .true. => dead models present

    character(len=*), intent(in), optional :: nmlfile  !< Namelist file name
    !EOP

    !----- local -----
    integer :: j,n                      !< indices
    integer :: ka, ki, kl, ko, kf, kk   !< indices 
    integer :: lsize                    !< local size of ice av
    integer :: debug_old                !< old debug value
    type(mct_gGrid), pointer :: dom_a   !< pointer to component domain
    type(mct_gGrid), pointer :: dom_i   !< pointer to component domain
    type(mct_gGrid), pointer :: dom_l   !< pointer to component domain
    type(mct_gGrid), pointer :: dom_o   !< pointer to component domain

    integer :: atm_inst_idx
    integer :: ice_inst_idx
    integer :: lnd_inst_idx
    integer :: ocn_inst_idx

    type(mct_avect), pointer :: fract_a
    type(mct_avect), pointer :: fract_i
    type(mct_avect), pointer :: fract_l
!CMB    type(mct_avect), pointer :: fract_o

    type(mct_avect) :: fract_a_mrg
    type(mct_avect) :: fract_i_mrg
    type(mct_avect) :: fract_l_mrg
!CMB    type(mct_avect) :: fract_o_mrg

    character(*), parameter :: fraclist_a = 'afrac:ifrac:ofrac:lfrac:lfrin'
!CMB    character(*), parameter :: fraclist_o = 'afrac:ifrac:ofrac'
    character(*), parameter :: fraclist_i = 'afrac:ifrac:ofrac'
    character(*), parameter :: fraclist_l = 'afrac:lfrac:lfrin'

    integer :: namelist_unit = -1
    integer :: err_code

    !----- formats -----
    character(*), parameter :: sub_name = '(seq_frac_init) '

    !! Namelist variables

    integer :: atm_ice_single_merge_instance
    integer :: atm_ice_mrg_type_id
    integer :: atm_ice_mrg_single_inst

    character(len=max_mrg_type_label_len) :: atm_ice_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: atm_lnd_single_merge_instance
    integer :: atm_lnd_mrg_type_id
    integer :: atm_lnd_mrg_single_inst

    character(len=max_mrg_type_label_len) :: atm_lnd_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: atm_ocn_single_merge_instance
    integer :: atm_ocn_mrg_type_id
    integer :: atm_ocn_mrg_single_inst

    character(len=max_mrg_type_label_len) :: atm_ocn_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: ice_atm_single_merge_instance
    integer :: ice_atm_mrg_type_id 
    integer :: ice_atm_mrg_single_inst 
 
    character(len=max_mrg_type_label_len) :: ice_atm_merge_type & 
         = MRG_TYPE_SINGLE_LABEL 
 
    integer :: ice_ice_single_merge_instance
    integer :: ice_ice_mrg_type_id
    integer :: ice_ice_mrg_single_inst

    character(len=max_mrg_type_label_len) :: ice_ice_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: ice_ocn_single_merge_instance
    integer :: ice_ocn_mrg_type_id
    integer :: ice_ocn_mrg_single_inst

    character(len=max_mrg_type_label_len) :: ice_ocn_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: lnd_atm_single_merge_instance
    integer :: lnd_atm_mrg_type_id
    integer :: lnd_atm_mrg_single_inst

    character(len=max_mrg_type_label_len) :: lnd_atm_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: lnd_ice_single_merge_instance
    integer :: lnd_ice_mrg_type_id
    integer :: lnd_ice_mrg_single_inst

    character(len=max_mrg_type_label_len) :: lnd_ice_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: ocn_atm_single_merge_instance
    integer :: ocn_atm_mrg_type_id
    integer :: ocn_atm_mrg_single_inst

    character(len=max_mrg_type_label_len) :: ocn_atm_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    integer :: ocn_ice_single_merge_instance
    integer :: ocn_ice_mrg_type_id
    integer :: ocn_ice_mrg_single_inst

    character(len=max_mrg_type_label_len) :: ocn_ice_merge_type &
         = MRG_TYPE_SINGLE_LABEL

    namelist /fract_merge_params/ &
         atm_ice_merge_type, atm_ice_single_merge_instance, &
         atm_lnd_merge_type, atm_lnd_single_merge_instance, &
         atm_ocn_merge_type, atm_ocn_single_merge_instance, &
         ice_atm_merge_type, ice_atm_single_merge_instance, & 
         ice_ice_merge_type, ice_ice_single_merge_instance, &
         ice_ocn_merge_type, ice_ocn_single_merge_instance, &
         lnd_atm_merge_type, lnd_atm_single_merge_instance, &
         lnd_ice_merge_type, lnd_ice_single_merge_instance, &
         ocn_atm_merge_type, ocn_atm_single_merge_instance, &
         ocn_ice_merge_type, ocn_ice_single_merge_instance

    namelist_unit = -1

    atm_ice_mrg_type_id = default_atm_ice_merge_type_id
    atm_ice_mrg_single_inst = default_atm_ice_merge_single_inst

    atm_lnd_mrg_type_id = default_atm_lnd_merge_type_id
    atm_lnd_mrg_single_inst = default_atm_lnd_merge_single_inst

    atm_ocn_mrg_type_id = default_atm_ocn_merge_type_id
    atm_ocn_mrg_single_inst = default_atm_ocn_merge_single_inst

    ice_atm_mrg_type_id = default_ice_atm_merge_type_id 
    ice_atm_mrg_single_inst = default_ice_atm_merge_single_inst 
 
    ice_ice_mrg_type_id = default_ice_ice_merge_type_id
    ice_ice_mrg_single_inst = default_ice_ice_merge_single_inst

    ice_ocn_mrg_type_id = default_ice_ocn_merge_type_id
    ice_ocn_mrg_single_inst = default_ice_ocn_merge_single_inst

    lnd_atm_mrg_type_id = default_lnd_atm_merge_type_id
    lnd_atm_mrg_single_inst = default_lnd_atm_merge_single_inst

    lnd_ice_mrg_type_id = default_lnd_ice_merge_type_id
    lnd_ice_mrg_single_inst = default_lnd_ice_merge_single_inst

    ocn_atm_mrg_type_id = default_ocn_atm_merge_type_id
    ocn_atm_mrg_single_inst = default_ocn_atm_merge_single_inst

    ocn_ice_mrg_type_id = default_ocn_ice_merge_type_id
    ocn_ice_mrg_single_inst = default_ocn_ice_merge_single_inst

    !! Determine if this is the root component-coupler process

    cplice_root = seq_comm_iamroot(get_cplid())

    debug_old = seq_frac_debug
!    seq_frac_debug = 2

    seq_frac_dead = dead_comps

    if (present(nmlfile) .and. ice_present) then
       namelist_unit = shr_file_getunit()

       open(namelist_unit, file=nmlfile, status="old", action="read")
       read(namelist_unit, nml=fract_merge_params, iostat=err_code)

       close(namelist_unit)
       call shr_file_freeunit(namelist_unit)
       namelist_unit = -1

       if (err_code /= 0) then
          if (cplice_root) then
             write(logunit, *) sub_name &
                  // " ERROR - Unable to read namelist " // nmlfile &
                  // " code ", err_code
             call shr_sys_flush(logunit)
          end if

          call shr_sys_abort(sub_name // " : namelist read error")
       end if
       
       atm_ice_mrg_type_id = read_merge_type(atm_ice_merge_type)
       atm_ice_mrg_single_inst = atm_ice_single_merge_instance
       if ((num_inst_ice == 1) .and. (atm_ice_mrg_type_id == MRG_TYPE_LINKED)) then 
           atm_ice_mrg_type_id = MRG_TYPE_SINGLE
           atm_ice_mrg_single_inst = 1
           write(logunit, *) sub_name // "Warning atm_ice_merge_type must be single! Forcing merge instance to 1"
       end if
       
       atm_lnd_mrg_type_id = read_merge_type(atm_lnd_merge_type)
       atm_lnd_mrg_single_inst = atm_lnd_single_merge_instance
       if ((num_inst_lnd == 1) .and. (atm_lnd_mrg_type_id == MRG_TYPE_LINKED)) then 
           atm_lnd_mrg_type_id = MRG_TYPE_SINGLE
           atm_lnd_mrg_single_inst = 1
           write(logunit, *) sub_name // "Warning atm_lnd_merge_type must be single! Forcing merge instance to 1"
       end if
       
       atm_ocn_mrg_type_id = read_merge_type(atm_ocn_merge_type)
       atm_ocn_mrg_single_inst = atm_ocn_single_merge_instance
       if (atm_ocn_mrg_type_id /= MRG_TYPE_SINGLE) then
         write(logunit, *) sub_name // "Warning atm_ocn_merge_type is irrelevant, set to single to avoid this message"
         atm_ocn_mrg_type_id = MRG_TYPE_SINGLE
         atm_ocn_mrg_single_inst = 1
      endif
        
       ice_atm_mrg_type_id = read_merge_type(ice_atm_merge_type) 
       ice_atm_mrg_single_inst = ice_atm_single_merge_instance 
       if ((num_inst_ice == 1) .and. (ice_atm_mrg_type_id == MRG_TYPE_LINKED)) then 
           ice_atm_mrg_type_id = MRG_TYPE_SINGLE
           ice_atm_mrg_single_inst = 1
           write(logunit, *) sub_name // "Warning ice_atm_merge_type must be single! Forcing merge instance to 1"
       end if
        
       ice_ice_mrg_type_id = read_merge_type(ice_ice_merge_type)
       ice_ice_mrg_single_inst = ice_ice_single_merge_instance
! CMB I DO NOT THINK ice_ice_mrg  IS USED       

       ice_ocn_mrg_type_id = read_merge_type(ice_ocn_merge_type)
       ice_ocn_mrg_single_inst = ice_ocn_single_merge_instance
       if (ice_ocn_mrg_type_id /= MRG_TYPE_SINGLE) then
         write(logunit, *) sub_name // "Warning ice_ocn_merge_type is irrelevant, set to single to avoid this message"
         ice_ocn_mrg_type_id = MRG_TYPE_SINGLE
         ice_ocn_mrg_single_inst = 1
      endif
       
       lnd_atm_mrg_type_id = read_merge_type(lnd_atm_merge_type)
       lnd_atm_mrg_single_inst = lnd_atm_single_merge_instance
       if ((num_inst_lnd == 1) .and. (lnd_atm_mrg_type_id == MRG_TYPE_LINKED)) then 
           lnd_atm_mrg_type_id = MRG_TYPE_SINGLE
           lnd_atm_mrg_single_inst = 1
           write(logunit, *) sub_name // "Warning lnd_atm_merge_type must be single! Forcing merge instance to 1"
       end if
       
       lnd_ice_mrg_type_id = read_merge_type(lnd_ice_merge_type)
       lnd_ice_mrg_single_inst = lnd_ice_single_merge_instance
! CMB I DO NOT THINK ice_ice_mrg  IS USED       
       
       ocn_atm_mrg_type_id = read_merge_type(ocn_atm_merge_type)
       ocn_atm_mrg_single_inst = ocn_atm_single_merge_instance
       if (ocn_atm_mrg_type_id /= MRG_TYPE_SINGLE) then
         write(logunit, *) sub_name // "Warning ocn_atm_merge_type is irrelevant, set to single to avoid this message"
         ocn_atm_mrg_type_id = MRG_TYPE_SINGLE
         ocn_atm_mrg_single_inst = 1
      endif
       
       ocn_ice_mrg_type_id = read_merge_type(ocn_ice_merge_type)
       ocn_ice_mrg_single_inst = ocn_ice_single_merge_instance
       if (ocn_ice_mrg_type_id /= MRG_TYPE_SINGLE) then
         write(logunit, *) sub_name // "Warning ocn_ice_merge_type is irrelevant, set to single to avoid this message"
         ocn_ice_mrg_type_id = MRG_TYPE_SINGLE
         ocn_ice_mrg_single_inst = 1
      endif
    end if

    do atm_inst_idx = 1, num_inst_atm
! nperlin 04/09/2015: add an option for MRG_TYPE_LINKED,
! when atm_ice_mrg_single_inst= atm_inst_idx 
! and  atm_lnd_mrg_single_inst= atm_inst_idx 
       if ((atm_ice_mrg_type_id == MRG_TYPE_LINKED) .and.               &
           (num_inst_ice > 1) .and. (num_inst_ice == num_inst_atm)) then 
           atm_ice_mrg_single_inst = atm_inst_idx
       endif
       call build_mergeinfo(atm_ice_mrg_info(atm_inst_idx), ATM_COMP_TYPE_ID, &
                            atm_inst_idx, ICE_COMP_TYPE_ID, &
                            atm_ice_mrg_type_id, atm_ice_mrg_single_inst)

       if ((atm_lnd_mrg_type_id == MRG_TYPE_LINKED) .and.               &
           (num_inst_lnd > 1) .and. (num_inst_lnd == num_inst_atm)) then 
           atm_lnd_mrg_single_inst = atm_inst_idx
       endif
       call build_mergeinfo(atm_lnd_mrg_info(atm_inst_idx), ATM_COMP_TYPE_ID, &
                            atm_inst_idx, LND_COMP_TYPE_ID, &
                            atm_lnd_mrg_type_id, atm_lnd_mrg_single_inst)
! nperlin 04/09/2015: assume there is a single ocean and atm_ocn_merge_type='single'
       call build_mergeinfo(atm_ocn_mrg_info(atm_inst_idx), ATM_COMP_TYPE_ID, &
                            atm_inst_idx, OCN_COMP_TYPE_ID, &
                            atm_ocn_mrg_type_id, atm_ocn_mrg_single_inst)
    end do
       
! nperlin 04/09/2015: add an option for MRG_TYPE_LINKED,
! when ice_atm_mrg_single_inst= ice_inst_idx 
! and  ice_ice_mrg_single_inst= ice_inst_idx 
    do ice_inst_idx = 1, num_inst_ice
       if ((ice_atm_mrg_type_id == MRG_TYPE_LINKED) .and.               &
           (num_inst_atm > 1) .and. (num_inst_atm == num_inst_ice)) then 
           ice_atm_mrg_single_inst = ice_inst_idx
       endif
       call build_mergeinfo(ice_atm_mrg_info(ice_inst_idx), ICE_COMP_TYPE_ID, &
                            ice_inst_idx, ATM_COMP_TYPE_ID, & 
                            ice_atm_mrg_type_id, ice_atm_mrg_single_inst) 
 
       if ((ice_ice_mrg_type_id == MRG_TYPE_LINKED) .and.               &
           (num_inst_ice > 1)) then 
           ice_ice_mrg_single_inst = ice_inst_idx
       endif
       call build_mergeinfo(ice_ice_mrg_info(ice_inst_idx), ICE_COMP_TYPE_ID, &
                            ice_inst_idx, ICE_COMP_TYPE_ID, &
                            ice_ice_mrg_type_id, ice_ice_mrg_single_inst)

! nperlin 04/09/2015: assume there is a single ocean and ice_ocn_merge_type='single'
       call build_mergeinfo(ice_ocn_mrg_info(ice_inst_idx), ICE_COMP_TYPE_ID, &
                            ice_inst_idx, OCN_COMP_TYPE_ID, &
                            ice_ocn_mrg_type_id, ice_ocn_mrg_single_inst)
    end do
       
! nperlin 04/09/2015: add an option for MRG_TYPE_LINKED,
! when lnd_atm_mrg_single_inst= lnd_inst_idx 
! and  lnd_ice_mrg_single_inst= lnd_inst_idx 
    do lnd_inst_idx = 1, num_inst_lnd
       if ((lnd_atm_mrg_type_id == MRG_TYPE_LINKED) .and.               &
           (num_inst_atm > 1) .and. (num_inst_atm == num_inst_lnd)) then 
           lnd_atm_mrg_single_inst = lnd_inst_idx
       endif
       call build_mergeinfo(lnd_atm_mrg_info(lnd_inst_idx), LND_COMP_TYPE_ID, &
                            lnd_inst_idx, ATM_COMP_TYPE_ID, &
                            lnd_atm_mrg_type_id, lnd_atm_mrg_single_inst)

       if ((lnd_ice_mrg_type_id == MRG_TYPE_LINKED) .and.               &
           (num_inst_ice > 1) .and. (num_inst_ice == num_inst_lnd)) then 
           lnd_ice_mrg_single_inst = lnd_inst_idx
       endif
       call build_mergeinfo(lnd_ice_mrg_info(lnd_inst_idx), LND_COMP_TYPE_ID, &
                            lnd_inst_idx, ICE_COMP_TYPE_ID, &
                            lnd_ice_mrg_type_id, lnd_ice_mrg_single_inst)
    end do
       
    do ocn_inst_idx = 1, num_inst_ocn
       call build_mergeinfo(ocn_atm_mrg_info(ocn_inst_idx), OCN_COMP_TYPE_ID, &
                            ocn_inst_idx, ATM_COMP_TYPE_ID, &
                            ocn_atm_mrg_type_id, ocn_atm_mrg_single_inst)

       call build_mergeinfo(ocn_ice_mrg_info(ocn_inst_idx), OCN_COMP_TYPE_ID, &
                            ocn_inst_idx, ICE_COMP_TYPE_ID, &
                            ocn_ice_mrg_type_id, ocn_ice_mrg_single_inst)
    end do

    ! Initialize fractions on atm grid/decomp (initialize ice fraction to zero)

    if (atm_present) then
       call seq_cdata_setptrs(cdata_a, dom=dom_a)
       lsize = mct_avect_lsize(dom_a%data)

       do atm_inst_idx = 1, num_inst_atm
          fract_a => fractions_ax(atm_inst_idx)
          
          call mct_aVect_init(fract_a, rList=fraclist_a, lsize=lsize)
          call mct_aVect_zero(fract_a) 

          ka = mct_aVect_indexRa(fract_a, "afrac", perrWith=sub_name)
          fract_a%rAttr(ka,:) = 1.0_r8 
       end do
    end if

    ! Initialize fractions on land grid decomp, just an initial "guess", updated later

    if (lnd_present) then
       call seq_cdata_setptrs(cdata_l, dom=dom_l)
       lsize = mct_avect_lsize(dom_l%data)

!CMB kf = fraction of whole grid cell that could be ice/ocn?
       kf = mct_aVect_indexRA(dom_l%data ,"frac" ,perrWith=sub_name)

       do lnd_inst_idx = 1, num_inst_lnd
          fract_l => fractions_lx(lnd_inst_idx)

          call mct_aVect_init(fract_l, rList=fraclist_l, lsize=lsize)
          call mct_aVect_zero(fract_l)
      
          kk = mct_aVect_indexRA(fract_l, "lfrin", perrWith=sub_name)
          fract_l%rAttr(kk,:) = dom_l%data%rAttr(kf,:) ! makes it whole grid cell I think, so this is the guess
       end do

!CMB This is excessive but it is working so leave it alone
       if (atm_present) then
          call mct_avect_init(fract_l_mrg, fractions_lx(1), &
                              lsize=lsize)  !! Assume all fractions_lx are same
                       
          do atm_inst_idx = 1, num_inst_atm
             call mct_avect_zero(fract_l_mrg)

             call compute_merged_comp_av(atm_lnd_mrg_info(atm_inst_idx), &
                                         fractions_lx, use_vector, fract_l_mrg)
             
             call map_lnd2atm_mct(cdata_l, fract_l_mrg, cdata_a, &
                                  fractions_ax(atm_inst_idx), fluxlist='lfrin')
          end do

          call mct_avect_clean(fract_l_mrg)   

          call mct_avect_init(fract_a_mrg, fractions_ax(1), &
                              lsize=mct_avect_lsize(fractions_ax(1)))

          do lnd_inst_idx = 1, num_inst_lnd
             call mct_avect_zero(fract_a_mrg)
                          
             call compute_merged_comp_av(lnd_atm_mrg_info(lnd_inst_idx), &
                                         fractions_ax, use_vector, fract_a_mrg)

             call map_atm2lnd_mct(cdata_a, fract_a_mrg, cdata_l, &
                                  fractions_lx(lnd_inst_idx), fluxlist='afrac')
          end do

          call mct_avect_clean(fract_a_mrg)
       end if
    end if
      
    ! Initialize fractions on ice grid/decomp (initialize ice fraction to zero)

    if (ice_present) then
       call seq_cdata_setptrs(cdata_i, dom=dom_i)
       lSize = mct_aVect_lSize(dom_i%data)

!CMB kf is the fraction of whole grid cell that could be ice/ocn (ie the maximumum
!CMB possible of either ocn or ice)
       kf = mct_aVect_indexRA(dom_i%data ,"frac" ,perrWith=sub_name)

       do ice_inst_idx = 1, num_inst_ice
          fract_i => fractions_ix(ice_inst_idx)

          call mct_aVect_init(fract_i, rList=fraclist_i, lsize=lsize)
          call mct_aVect_zero(fract_i)  ! CMB zero all the fractions in fract_i to start
                                        ! CMB then make ocean ocean equal full max possible
          ko = mct_aVect_indexRa(fract_i, "ofrac", perrWith=sub_name)	
          fract_i%rAttr(ko,:) = dom_i%data%rAttr(kf,:)  
       end do

!CMB       call mct_avect_init(fract_i_mrg, fractions_ix(1), lsize=lsize)

       do atm_inst_idx = 1, num_inst_atm
!CMB          call mct_avect_zero(fract_i_mrg)

!CMB set up fract_i_mrg according to how ice fractions are merged into atm but use it for ocn frac, weird...
!CMB          call compute_merged_comp_av(atm_ice_mrg_info(atm_inst_idx), &
!CMB                                      fractions_ix, use_vector, fract_i_mrg)

!CMB this next bit only maps ofrac
          if (num_inst_ice==1) then
             call map_ice2atm_mct(cdata_i, fractions_ix(1), cdata_a, &
                               fractions_ax(atm_inst_idx), fluxlist='ofrac')
         elseif (num_inst_ice==num_inst_atm) then
! write(6,*) 'cmb seq_frac_init before ice2atm for ofrac'
             call map_ice2atm_mct(cdata_i, fractions_ix(atm_inst_idx), cdata_a, &
                               fractions_ax(atm_inst_idx), fluxlist='ofrac')
! write(6,*) 'cmb seq_frac_init after ice2atm for ofrac ',atm_inst_idx
          else
             write(logunit, *) sub_name &
                  // " ERROR - num_inst_ice must be 1 or num_inst_atm"
             call shr_sys_abort()
          endif
       end do

!CMB       call mct_avect_clean(fract_i_mrg)
    end if

    ! Initialize fractions on ocean grid/decomp (initialize ice fraction to zero)
    ! These are initialize the same as for ice

    if (ocn_present) then
!CMB       call seq_cdata_setptrs(cdata_o, dom=dom_o)
!CMB       lsize = mct_avect_lsize(dom_o%data)
!CMB
!CMB       kf = mct_aVect_indexRA(dom_o%data, "frac", perrWith=sub_name)
!CMB
!CMB       if (ice_present) then
!CMB          call mct_avect_init(fract_i_mrg, fractions_ix(1), &
!CMB                              lsize=mct_avect_lsize(fractions_ix(1)))
!CMB       end if
!CMB
!CMB       do ocn_inst_idx = 1, num_inst_ocn
!CMB          fract_o => fractions_ox(ocn_inst_idx)
!CMB          
!CMB          call mct_aVect_init(fract_o, rList=fraclist_o, lsize=lsize)
!CMB          call mct_aVect_zero(fract_o)
!CMB      
!CMB          if (ice_present) then
!CMB             call mct_avect_zero(fract_i_mrg)
!CMB
!CMB             call compute_merged_comp_av(ocn_ice_mrg_info(ocn_inst_idx), &
!CMB                                         fractions_ix, use_vector, fract_i_mrg)
!CMB
!CMB             call map_ice2ocn_mct(cdata_i, fract_i_mrg, cdata_o, fract_o, &
!CMB                                  fluxlist='ofrac')
!CMB          else
!CMB             ko = mct_aVect_indexRa(fract_o, "ofrac", perrWith=sub_name)
!CMB             fract_o%rAttr(ko,:) = dom_o%data%rAttr(kf,:)
!CMB          end if
!CMB       end do
!CMB
!CMB       if (ice_present) then
!CMB          call mct_avect_clean(fract_i_mrg)
!CMB       end if



!CMB how confusing. we already set up fractions_ax(ofrac) assuming ofrac was all of relative ice/ocn grid
!CMB try skipping
!CMB       if (ice_present) then
!CMB          call mct_avect_init(fract_o_mrg, fractions_ox(1), lsize=lsize)
!CMB
!CMB          do atm_inst_idx = 1, num_inst_atm
!CMB             call mct_avect_zero(fract_o_mrg)
!CMB
!CMB             call compute_merged_comp_av(atm_ocn_mrg_info(atm_inst_idx), &
!CMB                                         fractions_ox, use_vector, fract_o_mrg)
!CMB
! write(6,*) 'cmb seq_frac_init before ocn2atm for ofrac ', atm_inst_idx
!CMB             call map_ocn2atm_mct(cdata_o, fract_o_mrg, cdata_a, &
!CMB                                       fractions_ax(atm_inst_idx), fluxlist='ofrac')
! write(6,*) 'cmb seq_frac_init after ocn2atm for ofrac '
!CMB          end do
!CMB
!CMB          call mct_avect_clean(fract_o_mrg)
!CMB       end if
!CMB this is not needed because I no longer send fractions_ox to mrg_x2o
!CMB and instead send mrx_x2o the fractions_ix and do it right
!CMB       if (atm_present) then
!CMB          call mct_avect_init(fract_a_mrg, fractions_ax(1), &
!CMB                              lsize=mct_avect_lsize(fractions_ax(1)))
!CMB
!CMB          do ocn_inst_idx = 1, num_inst_ocn
!CMB             call mct_avect_zero(fract_a_mrg)
!CMB
!CMB             call compute_merged_comp_av(ocn_atm_mrg_info(ocn_inst_idx), &
!CMB                                         fractions_ax, use_vector, fract_a_mrg)
!CMB
! write(6,*) 'cmb seq_frac_init before atm2ocn for ofrac '
!CMB             call map_atm2ocn_mct(cdata_a, fract_a_mrg, cdata_o, &
!CMB                                  fractions_ox(ocn_inst_idx), fluxlist='afrac')
! write(6,*) 'cmb seq_frac_init after atm2ocn for ofrac '
!CMB          end do
!CMB
!CMB          call mct_avect_clean(fract_a_mrg)
!CMB       end if

       if (ice_present) then
!CMB          call mct_avect_init(fract_o_mrg, fractions_ox(1), lsize=lsize)

          do ice_inst_idx = 1, num_inst_ice
!CMB             call mct_avect_zero(fract_o_mrg)

!CMB             !! this should be an atm2ice call above, but atm2ice doesn't work
!CMB
!CMB             call compute_merged_comp_av(ice_ocn_mrg_info(ice_inst_idx), &
!CMB                                         fractions_ox, use_vector, fract_o_mrg)
!CMB
! write(6,*) 'cmb seq_frac_init before ocn2ice for afrac ', ice_inst_idx 
!CMB             call map_ocn2ice_mct(cdata_o, fract_o_mrg, cdata_i, &
!CMB                                  fractions_ix(ice_inst_idx), fluxlist='afrac')
! write(6,*) 'cmb seq_frac_init after ocn2ice for afrac ', ice_inst_idx 
!CMB prefer to do it this way
             call map_atm2ocn_mct(cdata_a, fractions_ax(ice_inst_idx), cdata_i, &
                                  fractions_ix(ice_inst_idx), fluxlist='afrac')
          end do

!CMB          call mct_avect_clean(fract_o_mrg)
       end if
    end if

    ! --- Set ofrac and lfrac on atm grid.  These should actually be mapo2a of
    !     ofrac and lfrac but we can't map lfrac from o2a due to masked mapping
    !     weights.  So we have to settle for a residual calculation that is
    !     truncated to zero to try to preserve "all ocean" cells.

    do atm_inst_idx = 1, num_inst_atm
       fract_a => fractions_ax(atm_inst_idx)

       ka = mct_aVect_indexRa(fract_a, "afrac", perrWith=sub_name)
       ki = mct_aVect_indexRa(fract_a, "ifrac", perrWith=sub_name)	
       kl = mct_aVect_indexRa(fract_a, "lfrac", perrWith=sub_name)
       ko = mct_aVect_indexRa(fract_a, "ofrac", perrWith=sub_name)	
       kk = mct_aVect_indexRa(fract_a, "lfrin", perrWith=sub_name)

       lsize = mct_aVect_lsize(fract_a)

! write(6,*) 'cmb seq_frac_init after lsize ',lsize
       if (ice_present .or. ocn_present) then
          do n = 1,lsize
             fract_a%rAttr(kl,n) = 1.0_r8 - fract_a%rAttr(ko,n)

             if (abs(fract_a%rAttr(kl,n)) < eps_fraclim) then
                fract_a%rAttr(kl,n) = 0.0_r8
                if (atm_frac_correct) fract_a%rAttr(ko,n) = 1.0_r8
             end if
          end do
       else if (lnd_present) then
          do n = 1,lsize
             fract_a%rAttr(kl,n) = fract_a%rAttr(kk,n)
             fract_a%rAttr(ko,n) = 1.0_r8 - fract_a%rAttr(kl,n)

             if (abs(fract_a%rAttr(ko,n)) < eps_fraclim) then
                fract_a%rAttr(ko,n) = 0.0_r8
                if (atm_frac_correct) fract_a%rAttr(kl,n) = 1.0_r8
             end if
          end do
       end if
    end do

    ! --- finally, set fractions_l(lfrac) from fractions_a(lfrac)
! write(6,*) 'cmb seq_frac_init set fractions_l'

    if (atm_present .and. lnd_present) then
       call mct_avect_init(fract_a_mrg, fractions_ax(1), &
            lsize=mct_avect_lsize(fractions_ax(1)))

       do lnd_inst_idx = 1, num_inst_lnd
          call mct_avect_zero(fract_a_mrg)

          call compute_merged_comp_av(lnd_atm_mrg_info(lnd_inst_idx), &
                                      fractions_ax, use_vector, fract_a_mrg)

          call map_atm2lnd_mct(cdata_a, fract_a_mrg, cdata_l, &
                               fractions_lx(lnd_inst_idx), fluxlist='lfrac')
       end do
    end if

! write(6,*) 'cmb seq_frac_init perform checks'
    !! Perform checks on the fractions

    do lnd_inst_idx = 1, num_inst_lnd
       call seq_frac_check(fractions_lx(lnd_inst_idx), 'lnd init',lnd_inst_idx)
    end do

    do ice_inst_idx = 1, num_inst_ice
       call seq_frac_check(fractions_ix(ice_inst_idx), 'ice init',ice_inst_idx)
    end do

!CMB    do ocn_inst_idx = 1, num_inst_ocn
!CMB       call seq_frac_check(fractions_ox(ocn_inst_idx), 'ocn init',ocn_inst_idx)
!CMB    end do

    if (atm_present .and. (lnd_present .or. ice_present .or. ocn_present)) then
       do atm_inst_idx = 1, num_inst_atm
          call seq_frac_check(fractions_ax(atm_inst_idx), 'atm init',atm_inst_idx)
       end do
    end if

!   seq_frac_debug = debug_old
 write(6,*) 'cmb seq_frac_init all done'

 end subroutine seq_frac_init

!CMB these were called in seq_ccsm_drv but caused tons of problems
!CMB they are hardwired now to link if num_ice_inst=num_atm_inst
!CMB or use single with atm 1 if unequal
!CMB !> Subroutine get_atm_merged_fract_ice
!CMB !!
!CMB !! Computes a merged-atmosphere fraction attribute vector for a sea-ice 
!CMB !! instance
!CMB !!
!CMB !! \param[in] ice_inst_idx Sea-ice instance index
!CMB !! \param[inout] fract_a_mrg Merged fractions attribute vector (initialized)
!CMB !!
!CMB !! \date 2011-Nov-03
!CMB !!   Initial version - \author Nathan C. Hearn
!CMB
!CMB subroutine get_atm_merged_fract_ice(ice_inst_idx, fract_a_mrg)
!CMB
!CMB   use mct_mod, only : mct_avect_zero
!CMB   use mrg_base_mct, only : compute_merged_comp_av
!CMB
!CMB   implicit none
!CMB
!CMB   integer, intent(in) :: ice_inst_idx
!CMB   type(mct_avect), intent(inout) :: fract_a_mrg
!CMB
!CMB   call mct_avect_zero(fract_a_mrg)
!CMB
!CMB   call compute_merged_comp_av(ice_atm_mrg_info(ice_inst_idx), &
!CMB                               fractions_ax, use_vector, fract_a_mrg)
!CMB
!CMB end subroutine get_atm_merged_fract_ice
!CMB
!CMB
!CMB these were called in seq_ccsm_drv but caused tons of problems
!CMB they are hardwired now to link if num_ice_inst=num_atm_inst
!CMB or use single with atm 1 if unequal
!CMB yes link to ocn frac even though there is one ocn comp if ice frac varies
!CMB !> Subroutine get_atm_merged_fract_ocn
!CMB !!
!CMB !! Computes a merged-atmosphere fraction attribute vector for an ocean 
!CMB !! instance
!CMB !!
!CMB !! \param[in] ocn_inst_idx Ocean instance index
!CMB !! \param[inout] fract_a_mrg Merged fractions attribute vector (initialized)
!CMB !!
!CMB !! \date 2011-Nov-03
!CMB !!   Initial version - \author Nathan C. Hearn
!CMB
!CMB subroutine get_atm_merged_fract_ocn(ocn_inst_idx, fract_a_mrg)
!CMB
!CMB   use mrg_base_mct, only : compute_merged_comp_av 
!CMB   use mct_mod, only :  mct_avect_lsize, mct_avect_init, &
!CMB                        mct_avect_zero, mct_avect_indexra, mct_avect_clean 
!CMB   implicit none
!CMB
!CMB   integer, intent(in) :: ocn_inst_idx 
!CMB   type(mct_avect), intent(inout) :: fract_a_mrg
!CMB
!CMB   call mct_avect_zero(fract_a_mrg)
!CMB
!CMB   call compute_merged_comp_av(ocn_atm_mrg_info(ocn_inst_idx), &
!CMB                               fractions_ax, use_vector, fract_a_mrg)
!CMB
!CMB
!CMB end subroutine get_atm_merged_fract_ocn


!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_frac_set
!
! !DESCRIPTION:
!    Update surface fractions
!
! !REVISION HISTORY:
!    2007-may-07 - M. Vertenstein - initial cpl7 version.
!
! !INTERFACE: ------------------------------------------------------------------

 subroutine seq_frac_set(i2x_i, cdata_a, cdata_i, cdata_l, cdata_o, &
                         atm_present, ice_present, ocn_present, lnd_present)

   use mct_mod, only : mct_avect, mct_avect_init, mct_avect_zero, &
                       mct_avect_copy, mct_avect_clean, mct_avect_indexra, &
                       mct_avect_lsize, mct_ggrid
   use seq_cdata_mod, only : seq_cdata, seq_cdata_setptrs
   use seq_multiinst_mod, only : num_inst_atm, num_inst_ice, num_inst_ocn
   use mrg_base_mct, only : compute_merged_comp_av
   use map_iceocn_mct, only : map_ice2ocn_mct
   use map_atmice_mct, only : map_ice2atm_mct
   use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
!CMB
   use seq_infodata_mod   

   implicit none

! !INPUT/OUTPUT PARAMETERS:

   type(mct_aVect), intent(in)    :: i2x_i(num_inst_ice)
   type(seq_cdata), intent(in)    :: cdata_a
   type(seq_cdata), intent(in)    :: cdata_i
   type(seq_cdata), intent(in)    :: cdata_l
   type(seq_cdata), intent(in)    :: cdata_o
   logical        , intent(in)    :: atm_present   !< true => atm is present
   logical        , intent(in)    :: ice_present   !< true => ice is present
   logical        , intent(in)    :: ocn_present   !< true => ocn is present
   logical        , intent(in)    :: lnd_present   !< true => lnd is present

!EOP

   !----- local -----
   integer         :: j, n
   integer         :: ki, kl, ka, ko, kf
   integer         :: lsize
   real(r8),allocatable :: fcorr(:)
   type(mct_gGrid), pointer :: dom_i   ! pointer to component domain

   integer :: atm_inst_idx
   integer :: ice_inst_idx
   integer :: ocn_inst_idx

   type(mct_avect), pointer :: fract_a, fract_i  !CMB, fract_o
   type(mct_avect) :: fract_i_mrg

   !----- formats -----
   character(*),parameter :: sub_name = '(seq_frac_set) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   nullify(fract_a)
   nullify(fract_i)
!CMB   nullify(fract_o)

   if (ice_present) then
      !----------------------------------------------------------------------
      ! Update fractions
      ! - Update ice fraction on ice grid first, normalize to total fraction 
      !   available for cover
      ! - Update ocn fraction on ice grid as residual
      ! - Map ice/ocn fractions from ice grid to ocean and atm grids
      !----------------------------------------------------------------------

      call seq_cdata_setptrs(cdata_i, dom=dom_i)

      do ice_inst_idx = 1, num_inst_ice
         fract_i => fractions_ix(ice_inst_idx)

         call mct_aVect_copy(i2x_i(ice_inst_idx), fract_i, &
                             "Si_ifrac", "ifrac")

         ki = mct_aVect_indexRA(fract_i, "ifrac") ! 0 to 1 or relative scale
         ko = mct_aVect_indexRA(fract_i, "ofrac")
         kf = mct_aVect_indexRA(dom_i%data, "frac", perrWith=sub_name) ! fraction of whole grid cell that could be either ice/ocn

         fract_i%rAttr(ki,:) = fract_i%rAttr(ki,:) * dom_i%data%rAttr(kf,:) ! time-varying ice fraction of whole cell 
         fract_i%rAttr(ko,:) = dom_i%data%rAttr(kf,:) - fract_i%rAttr(ki,:) ! time-varying ocn fraction of whole cell 

         call seq_frac_check(fract_i, 'ice set',ice_inst_idx)
      end do

     lsize = mct_aVect_lSize(fractions_ix(1))
     call mct_avect_init(fract_i_mrg, fractions_ix(1), lsize=lsize)

!CMB I hope fractions_ox is never used
!CMB      do ocn_inst_idx = 1, num_inst_ocn
!CMB         fract_o => fractions_ox(ocn_inst_idx)
!CMB
!CMB         call mct_avect_zero(fract_i_mrg)
!CMB         call compute_merged_comp_av(ocn_ice_mrg_info(ocn_inst_idx), &
!CMB                                    fractions_ix, use_vector, fract_i_mrg)
!CMB modified
!CMB        call map_ice2ocn_mct(cdata_i, fractions_ix(1), cdata_o, &
!CMB                              fract_o, fluxlist='ofrac:ifrac')
!CMB
!CMB        call seq_frac_check(fract_o, 'ocn set',ocn_inst_idx)
!CMB      end do

!write(6,*) 'seq_frac_set loop over atm'

      do atm_inst_idx = 1, num_inst_atm
         fract_a => fractions_ax(atm_inst_idx)

!CMB         call mct_avect_zero(fract_i_mrg)
!CMB         call compute_merged_comp_av(atm_ice_mrg_info(atm_inst_idx), &
!CMB                                     fractions_ix, use_vector, fract_i_mrg)

!CMB         call map_ice2atm_mct(cdata_i, fract_i_mrg, cdata_a, fract_a, &
!CMB                              fluxlist='ofrac:ifrac')

        if (num_inst_ice==1) then
            call mct_avect_zero(fract_i_mrg)
            call compute_merged_comp_av(atm_ice_mrg_info(atm_inst_idx), &
                        fractions_ix, use_vector, fract_i_mrg)
            call map_ice2atm_mct(cdata_i, fract_i_mrg, cdata_a, fract_a, &
                              fluxlist='ofrac:ifrac')
        else
            fract_i => fractions_ix(atm_inst_idx)
            call map_ice2atm_mct(cdata_i, fract_i, cdata_a, fract_a, &
                              fluxlist='ofrac:ifrac')

        endif
!tcx---  fraction correction, this forces the fractions_a to sum to 1.0_r8.  
!   ---  but it introduces a conservation error in mapping


         if (atm_frac_correct) then
            ki = mct_aVect_indexRA(fract_a, "ifrac")
            ko = mct_aVect_indexRA(fract_a, "ofrac")
            kl = mct_aVect_indexRA(fract_a, "lfrac")

            lSize = mct_aVect_lSize(fract_a)
            allocate(fcorr(lsize))

            do n = 1,lsize
               if ((fract_a%rAttr(ki,n) + fract_a%rAttr(ko,n)) > 0.0_r8) then
                  fcorr(n) = ((1.0_r8 - fract_a%rAttr(kl,n)) &
                              / (fract_a%rAttr(ki,n) + fract_a%rAttr(ko,n)))
               else
                  fcorr(n) = 0.0_r8
               end if
            end do

            fract_a%rAttr(ki,:) = fract_a%rAttr(ki,:) * fcorr(:)
            fract_a%rAttr(ko,:) = fract_a%rAttr(ko,:) * fcorr(:)
            deallocate(fcorr)
         endif
         call seq_frac_check(fract_a, 'atm set',atm_inst_idx)
      end do

      call mct_avect_clean(fract_i_mrg)

   end if
!        call shr_sys_abort()

 end subroutine seq_frac_set

!===============================================================================
!BOP ===========================================================================
!
! !IROUTINE: seq_frac_check
!
! !DESCRIPTION:
!    Check surface fractions
!
! !REVISION HISTORY:
!    2008-jun-11 - T. Craig - initial version
!
! !INTERFACE: ------------------------------------------------------------------

 subroutine seq_frac_check(fractions, string,inst_idx)

   use mct_mod, only : mct_avect, mct_avect_lsize, mct_avect_indexra
   use seq_comm_mct, only : logunit, seq_comm_setptrs
   use shr_sys_mod, only : shr_sys_flush, shr_sys_abort
    use seq_multiinst_mod, only : CPLID


! !INPUT/OUTPUT PARAMETERS:

   type(mct_aVect) , intent(in) :: fractions   !< Fractions datatype
   character(len=*), intent(in), optional :: string      !< character string
   integer, intent(in) :: inst_idx

!EOP

   !----- local -----
    logical      :: iamroot                  ! local masterproc
   integer  :: n, lsize
   integer  :: ncnt
   real(r8) :: sum,diff,maxerr
   real(r8) :: aminval,amaxval   !< used for lnd
   real(r8) :: lminval,lmaxval   !< used for lnd
   real(r8) :: ominval,omaxval   !< used for ocn
   real(r8) :: iminval,imaxval   !< used for ice
   real(r8) :: kminval,kmaxval   !< used for lnd
   real(r8) :: sminval,smaxval   !< used for sum
   integer  :: ka,kl,ki,ko,kk
   character(len=128) :: lstring
   logical :: error

   !----- formats -----
   character(*),parameter :: sub_name = '(seq_frac_check) '

!-------------------------------------------------------------------------------
!
!-------------------------------------------------------------------------------

   if (present(string)) then
      lstring=trim(sub_name)//':'//trim(string)
   else
      lstring=trim(sub_name)
   endif
    call seq_comm_setptrs(CPLID,iamroot=iamroot)

   ka = -1
   kl = -1
   ki = -1
   ko = -1
   kk = -1
   aminval = 0.0_r8
   amaxval = 0.0_r8
   lminval = 0.0_r8
   lmaxval = 0.0_r8
   iminval = 0.0_r8
   imaxval = 0.0_r8
   ominval = 0.0_r8
   omaxval = 0.0_r8
   kminval = 0.0_r8
   kmaxval = 0.0_r8
   sminval = 0.0_r8
   smaxval = 0.0_r8

   lsize = mct_avect_lsize(fractions)
   ka = mct_aVect_indexRA(fractions,"afrac",perrWith='quiet')
   kl = mct_aVect_indexRA(fractions,"lfrac",perrWith='quiet')
   ki = mct_aVect_indexRA(fractions,"ifrac",perrWith='quiet')
   ko = mct_aVect_indexRA(fractions,"ofrac",perrWith='quiet')
   kk = mct_aVect_indexRA(fractions,"lfrin",perrWith='quiet')

   if (ka > 0) then
      aminval = minval(fractions%rAttr(ka,:))
      amaxval = maxval(fractions%rAttr(ka,:))
   endif
   if (kl > 0) then
      lminval = minval(fractions%rAttr(kl,:))
      lmaxval = maxval(fractions%rAttr(kl,:))
   endif
   if (ko > 0) then
      ominval = minval(fractions%rAttr(ko,:))
      omaxval = maxval(fractions%rAttr(ko,:))
   endif
   if (ki > 0) then
      iminval = minval(fractions%rAttr(ki,:))
      imaxval = maxval(fractions%rAttr(ki,:))
   endif
   if (kk > 0) then
      kminval = minval(fractions%rAttr(kk,:))
      kmaxval = maxval(fractions%rAttr(kk,:))
   endif

   ncnt = 0
   maxerr = 0.0_r8
   if (kl > 0 .and. ko > 0 .and. ki > 0) then
      sminval =  9999._r8
      smaxval = -9999._r8
      do n = 1,lsize
         sum = fractions%rAttr(ko,n) + fractions%rAttr(kl,n) + fractions%rAttr(ki,n)
!          write(logunit,*) string,inst_idx,lsize,n,fractions%rAttr(ki,n)
         sminval = min(sum,sminval)
         smaxval = max(sum,smaxval)
         diff = abs(1.0_r8 - sum)
         if (diff > eps_fracsum) then
            ncnt = ncnt + 1
            maxerr = max(maxerr, diff)
!tcx debug            write(logunit,*) trim(lstring),' err# ',ncnt,n,lsize,fractions%rAttr(ko,n),fractions%rAttr(kl,n),fractions%rAttr(ki,n),sum
         endif
      enddo
   endif
         call shr_sys_flush(logunit)

   error = .false.
   if (ncnt > 0) error = .true.
   if (aminval < 0.0_r8-eps_fracval .or. amaxval > 1.0_r8+eps_fracval) error = .true.
   if (lminval < 0.0_r8-eps_fracval .or. lmaxval > 1.0_r8+eps_fracval) error = .true.
   if (ominval < 0.0_r8-eps_fracval .or. omaxval > 1.0_r8+eps_fracval) error = .true.
   if (iminval < 0.0_r8-eps_fracval .or. imaxval > 1.0_r8+eps_fracval) error = .true.
   if (kminval < 0.0_r8-eps_fracval .or. kmaxval > 1.0_r8+eps_fracval) error = .true.

   if (error .or. seq_frac_debug > 1) then
    write(logunit,*) 'cmb seq_frac_mct why am i here?',error, seq_frac_debug
      if (ka > 0) &
         write(logunit,*) trim(lstring),' afrac min/max   = ',aminval,amaxval
      if (kl > 0) &
         write(logunit,*) trim(lstring),' lfrac min/max   = ',lminval,lmaxval
      if (ko > 0) &
         write(logunit,*) trim(lstring),' ofrac min/max   = ',ominval,omaxval
      if (ki > 0) &
         write(logunit,*) trim(lstring),' ifrac min/max   = ',iminval,imaxval
      if (kk > 0) &
         write(logunit,*) trim(lstring),' lfrin min/max   = ',kminval,kmaxval
      if (kl > 0 .and. ko > 0 .and. ki > 0) then
         write(logunit,*) trim(lstring),' sum min/max     = ',sminval,smaxval
         write(logunit,*) trim(lstring),' sum ncnt/maxerr = ',ncnt,maxerr
      endif
      if (error .and. .not. seq_frac_dead .and. seq_frac_abort) then
         write(logunit,*) trim(lstring),' ERROR aborting '
         call shr_sys_flush(logunit)
         call shr_sys_abort()
      elseif (error) then
         write(logunit,*) trim(lstring),' ERROR but NOT aborting '
         call shr_sys_flush(logunit)
      endif
   endif

 end subroutine seq_frac_check

end module seq_frac_mct
