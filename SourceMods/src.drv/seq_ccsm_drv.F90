program seq_ccsm_drv
#define NEW_BUDGET
!-----------------------------------------------------------------------
!
! Purpose: Main program for NCAR sequential CCSM. Can have different
!          land, sea-ice, and ocean models plugged in at compile-time.
!          These models can be either: stub, dead, data, or active
!          components or some combination of the above.
!
!               stub -------- Do nothing.
!               dead -------- Send analytic data back.
!               data -------- Send data back interpolated from input files.
!               prognostic -- Prognostically simulate the given component.
!
! Method: Call appropriate initialization, time-stepping, and
!         finalization routines.
!
! CMB edited a lot to add multipld lands
! may have really messed up fractions since I do not understand them well
! they are defined in src/share/seq_frac_mct.F90
!
! BPK edited for multi-model interactive ensemble; atmospheric input from model
! other than CAM is treated like a read statement
!-----------------------------------------------------------------------
   use shr_kind_mod,      only: r8 => SHR_KIND_R8
   use shr_sys_mod,       only: shr_sys_abort, shr_sys_flush
   use shr_const_mod,     only: shr_const_cday
   use shr_file_mod,      only: shr_file_setLogLevel, shr_file_setLogUnit
   use shr_file_mod,      only: shr_file_setIO, shr_file_getUnit
   use shr_cal_mod,       only: shr_cal_date2ymd
   use shr_scam_mod,      only: shr_scam_checkSurface
   use shr_mem_mod,       only: shr_mem_getusage, shr_mem_init
   use perf_mod

   !! Multi-instance component settings

   use seq_multiinst_mod, only : seq_multiinst_init, &
                                 seq_multiinst_set_logunit, &
                                 random_inst_init, save_random_inst_states, &
                                 next_random_inst_all, &
                                 num_inst_atm, num_inst_ice, &
                                 num_inst_lnd, num_inst_ocn, &
                                 GLOID, CPLID, &
                                 ATMID_list, CPLATMID_list, &
                                 LNDID_list, CPLLNDID_list, &
                                 OCNID_list, CPLOCNID_list, &
                                 ICEID_list, CPLICEID_list, &
                                 max_inst_name_len, max_inst_index_len, &
                                 get_atm_name, get_cplatmid, &
                                 get_ice_name, get_cpliceid, &
                                 get_lnd_name
   
   ! MCT specific coupling types, decomposition

   use mct_mod
   use seq_flds_indices
   use seq_comm_mct     ! Sets mpi communicators, logunit and loglevel
   use seq_domain_mct
   use seq_flux_mct
   use seq_frac_mct
   use seq_cdata_mod
   use seq_diag_mct
   use seq_io_mod
   use seq_infodata_mod
   use seq_timemgr_mod

   ! MCT gridded components

   use atm_comp_mct, only: atm_init_mct, atm_run_mct, atm_final_mct
   use lnd_comp_mct, only: lnd_init_mct, lnd_run_mct, lnd_final_mct
   use ocn_comp_mct, only: ocn_init_mct, ocn_run_mct, ocn_final_mct
   use ice_comp_mct, only: ice_init_mct, ice_run_mct, ice_final_mct

   use mrg_x2a_mct      ! Atmosphere merge gridded component (merging, history)
   use mrg_x2l_mct      ! Land merge gridded component
   use mrg_x2o_mct      ! Ocean merge gridded component
   use mrg_x2i_mct      ! Sea-ice merge gridded component

   ! MCT couplers

   use map_atmlnd_mct   ! Atmosphere to Land coupler component
   use map_atmice_mct   ! Atmosphere to ice coupler component
   use map_atmocn_mct   ! Atmosphere to Ocean coupler component
   use map_iceocn_mct   ! Sea-ice to Ocean coupler component
   use map_rofocn_mct   ! Runoff to Ocean coupler component
   use map_ocnocn_mct   ! Ocean to Ocean coupler component
   use map_iceice_mct   ! Ice to Ice coupler component
   use map_lndlnd_mct   ! Lnd to Lnd coupler component
   use map_rofrof_mct   ! Lnd to Lnd coupler component
   use map_atmatm_mct   ! Atm to Atm coupler component

   use ESMF_Mod
   implicit none

   !---------------------------------------------------
   ! ESMF Clocks, valid on all pes
   !---------------------------------------------------

   type (seq_timemgr_type) :: seq_SyncClock

   type (ESMF_Clock) :: EClock_d    !< Driver clock
   type (ESMF_Clock) :: EClock_a    !< Atmosphere clock
   type (ESMF_Clock) :: EClock_l    !< Land clock
   type (ESMF_Clock) :: EClock_o    !< Ocean clock
   type (ESMF_Clock) :: EClock_i    !< Sea-ice clock

   !---------------------------------------------------
   ! Infodata, single instance for driver and all components
   !---------------------------------------------------

   type (seq_infodata_type) :: infodata

   !---------------------------------------------------
   ! cdata types
   !---------------------------------------------------

   type (seq_cdata) :: cdata_aa(num_inst_atm)    ! on component pes
   type (seq_cdata) :: cdata_ii(num_inst_ice)
   type (seq_cdata) :: cdata_ll(num_inst_lnd)
   type (seq_cdata) :: cdata_oo
   type (seq_cdata) :: cdata_rr(num_inst_lnd)

   type (seq_cdata) :: cdata_ax                  ! on cpl pes
   type (seq_cdata) :: cdata_lx
   type (seq_cdata) :: cdata_ox
   type (seq_cdata) :: cdata_ix
   type (seq_cdata) :: cdata_rx

   !---------------------------------------------------
   ! MCT Global Seg Maps
   !---------------------------------------------------

   type(mct_gsMap) :: gsMap_aa(num_inst_atm)    ! on component pes
   type(mct_gsMap) :: gsMap_ii(num_inst_ice)
   type(mct_gsMap) :: gsMap_ll(num_inst_lnd)
   type(mct_gsMap) :: gsMap_oo
   type(mct_gsMap) :: gsMap_rr(num_inst_lnd)

   type(mct_gsMap) :: gsMap_ax    ! on cpl pes
   type(mct_gsMap) :: gsMap_lx
   type(mct_gsMap) :: gsMap_ox
   type(mct_gsMap) :: gsMap_ix
   type(mct_gsMap) :: gsMap_rx

   !---------------------------------------------------
   ! MCT General Grids (domains)
   !---------------------------------------------------

   type(mct_gGrid) :: dom_aa(num_inst_atm)      !< atm domain on atm pes
   type(mct_gGrid) :: dom_ii(num_inst_ice)      !< ice domain
   type(mct_gGrid) :: dom_ll(num_inst_lnd)      !< lnd domain
   type(mct_gGrid) :: dom_oo      !< ocn domain
   type(mct_gGrid) :: dom_rr(num_inst_lnd)      !< runoff domain

   type(mct_gGrid) :: dom_ax      !< atm domain on cpl pes
   type(mct_gGrid) :: dom_ix      !< ice domain
   type(mct_gGrid) :: dom_lx      !< lnd domain
   type(mct_gGrid) :: dom_ox      !< ocn domain
   type(mct_gGrid) :: dom_rx      !< runoff domain

   !---------------------------------------------------
   ! area correction factors, only defined on coupler pes
   !---------------------------------------------------

   !> Storage of area correction factors for each component's set of instances
   type AreaCorrect
      real(r8), pointer :: drv2mdl(:), mdl2drv(:)
   end type AreaCorrect

   type(AreaCorrect) :: area_correct_aa(num_inst_atm) !< Atmosphere
   type(AreaCorrect) :: area_correct_ii(num_inst_ice) !< Sea-ice
   type(AreaCorrect) :: area_correct_ll(num_inst_lnd) !< land
   type(AreaCorrect) :: area_correct_rr(num_inst_lnd) !< Runoff
   
!   real(r8), pointer  :: drv2mdl_ll(:), mdl2drv_ll(:)  !< Only one land for now
   real(r8), pointer  :: drv2mdl_oo(:), mdl2drv_oo(:)  !< Only one ocean ...
!   real(r8), pointer  :: drv2mdl_rr(:), mdl2drv_rr(:)  !< Only one runoff ...

   !> Merged atmosphere fractions for mapping functions
   type(mct_avect) :: fract_a_mrg

   !---------------------------------------------------
   ! MCT States (Attribute vectors)
   !---------------------------------------------------

   !! Atmosphere attribute vectors

   type(mct_aVect) :: x2a_aa(num_inst_atm)    ! Atm import, atm grid, atm pes - defined in atm gc
   type(mct_aVect) :: x2a_gg(num_inst_atm)    ! Atm import, atm grid, atm pes - defined in atm gc
   type(mct_aVect) :: a2x_aa(num_inst_atm)    ! Atm export, atm grid, atm pes - defined in atm gc
   type(mct_aVect) :: a2x_gg(num_inst_atm)    ! Atm export, atm grid, atm pes - defined in atm gc
   type(mct_aVect) :: a2x_ll(num_inst_atm)    ! Atm export, atm grid, atm pes - defined in atm gc

   type(mct_aVect) :: x2a_ax(num_inst_atm)    ! Atm import, atm grid, cpl pes - defined in map_atmatm
   type(mct_aVect) :: a2x_ax(num_inst_atm)    ! Atm export, atm grid, cpl pes - defined in map_atmatm
   type(mct_aVect) :: a2x_lx(num_inst_atm)    ! Atm export, lnd grid, cpl pes - defined in map_atmlnd
   type(mct_aVect) :: a2x_ix(num_inst_atm)    ! Atm export, ice grid, cpl pes - defined in map_atmice
   type(mct_aVect) :: a2x_ox(num_inst_atm)    ! Atm export, ocn grid, cpl pes - defined in map_atmocn

   !! Sea-ice attribute vectors

   type(mct_aVect) :: x2i_ii(num_inst_ice)    ! Ice import, ice grid, ice pes - defined in ice gc
   type(mct_aVect) :: i2x_ii(num_inst_ice)    ! Ice export, ice grid, ice pes - defined in ice gc

   type(mct_aVect) :: x2i_ix(num_inst_ice)    ! Ice import, ice grid, cpl pes - defined in map_iceice
   type(mct_aVect) :: i2x_ix(num_inst_ice)    ! Ice export, ice grid, cpl pes - defined in map_iceice
   type(mct_aVect) :: i2x_ax(num_inst_ice)    ! Ice export, atm grid, cpl pes - defined in map_atmice
   type(mct_aVect) :: i2x_ox(num_inst_ice)    ! Ice export, ocn grid, cpl pes - defined in map_iceocn

   !! Land attribute vectors

   type(mct_aVect) :: x2l_ll(num_inst_lnd)    ! Lnd import, lnd grid, lnd pes - defined in lnd gc
   type(mct_aVect) :: l2x_ll(num_inst_lnd)    ! Lnd export, lnd grid, lnd pes - defined in lnd gc

   type(mct_aVect) :: x2l_lx(num_inst_lnd)    ! Lnd import, lnd grid, cpl pes - defined in map_lndlnd
   type(mct_aVect) :: l2x_lx(num_inst_lnd)    ! Lnd export, lnd grid, cpl pes - defined in map_lndlnd
   type(mct_aVect) :: l2x_ax(num_inst_lnd)   ! Lnd export, atm grid, cpl pes - defined in map_atmlnd

   !! Run-off attribute vectors

   type(mct_aVect) :: r2x_rr(num_inst_lnd) !< Rof export, rof grid, lnd pes - defined in lnd gc

   type(mct_aVect) :: r2x_rx(num_inst_lnd) !< Rof export, rof grid, cpl pes - defined in map_rofrof
   type(mct_aVect) :: r2x_ox(num_inst_lnd) !< Rof export, ocn grid, cpl pes - defined in map_rofocn

   !! Ocean attribute vectors

   type(mct_aVect) :: x2o_oo !< Ocn import, ocn grid, ocn pes - defined in ocn gc
   type(mct_aVect) :: o2x_oo !< Ocn export, ocn grid, ocn pes - defined in ocn gc

   type(mct_aVect) :: x2o_ox !< Ocn import, ocn grid, cpl pes - defined in map_ocnocn
   type(mct_accum) :: x2oacc_ox !< Ocn import, ocn grid, cpl pes - defined in driver
   type(mct_aVect) :: o2x_ox !< Ocn export, ocn grid, cpl pes - defined in map_ocnocn
!CMB made new o2x_ax with dims of num_inst_ice since map_ocn2atm involves multiplying by (1-ifrac)
   type(mct_aVect) :: o2x_ax(num_inst_ice) !< Ocn export, atm grid, cpl pes - defined in ...
!CMB   type(mct_aVect) :: o2x_ax !< Ocn export, atm grid, cpl pes - defined in map_atmocn
   type(mct_aVect) :: o2x_ix !< Ocn export, ice grid, cpl pes - defined in map_iceocn

   !! Combined ocean-atmosphere attribute vectors

   type(mct_aVect) :: xao_ox(num_inst_atm) !< Atm-ocn fluxes, ocn grid, cpl pes - defined in flux_ao gc
   type(mct_aVect) :: xao_ax(num_inst_atm) !< Atm-ocn fluxes, atm grid, cpl pes - defined in flux_ao gc

   !---------------------------------------------------
   ! Local variables
   !---------------------------------------------------

   character(len=SHR_KIND_CL) :: rest_file   !< Local path to restart filename
   character(len=SHR_KIND_CL) :: hist_file   !< Local path to history filename
   character(len=SHR_KIND_CL) :: case_name   !< case name

   character(len=*), parameter :: NLFileName = "drv_in"  !< Input namelist file

   character(len=*), parameter    :: subname = '(seq_mct_drv)'
   character(len=*), parameter    :: F00 = "('"//subname//" : ', 4A )"
   character(len=*), parameter    :: F01 = "('"//subname//" : ', A, i3 )"
   character(len=*), parameter    :: F03 = "('"//subname//" : ', A, 3i4 )"
   character(len=*), parameter    :: F0L = "('"//subname//" : ', A, L6 )"
   character(len=*), parameter    :: F0I = "('"//subname//" : ', A, 2i8 )"
   !! character(len=*), parameter    :: F0R = "('"//subname//" : ', A, 2g23.15 )"
   character(len=*), parameter    :: FormatA = '(A,": =============== ", A41,       " ===============")'
   character(len=*), parameter    :: FormatD = '(A,": =============== ", A20,2I8,5x," ===============")'
   character(len=*), parameter    :: FormatR = '(A,": =============== ", A31,F9.3, " ===============")'

   character(len=*), parameter :: fmt_memuse &
        = "(A, 2i8, A, f10.2, A, f10.2, A)"
   character(len=*), parameter :: fmt_memuse_inst &
        = "(A, I, A, 2I8, A, F10.2, A, F10.2, A)"


   !! General index variables

   integer :: i,j,n,k,k1,k2,k3,fk,n2    !< indices
   integer :: mmie_master
   logical :: mmie

   integer :: atm_inst_idx  !< Atmosphere instance index
   integer :: ice_inst_idx  !< Sea-ice instance index
   integer :: lnd_inst_idx  !< Land instance index
   integer :: ocn_inst_idx  !< Ocean instance index

   ! --- present flags ---
   logical :: atm_present    !< .true.  => atm is present
   logical :: lnd_present    !< .true.  => land is present
   logical :: rof_present    !< .true.  => land runoff is present
   logical :: ocn_present    !< .true.  => ocn is present
   logical :: ice_present    !< .true.  => ocn present (not aqua_planet mode)

   ! --- prognostic flags ---
   logical :: atm_prognostic      !< .true.  => atm comp expects input
   logical :: lnd_prognostic      !< .true.  => lnd comp expects input
   logical :: ice_prognostic      !< .true.  => ice comp expects input
   logical :: ocn_prognostic      !< .true.  => ocn comp expects input
   logical :: ocnrof_prognostic   !< .true.  => ocn comp expects runoff input

   ! --- time manager alarms ---
   logical :: restart_alarm          !< restart alarm
   logical :: history_alarm          !< history alarm
   logical :: stop_alarm             !< stop alarm
   logical :: atmrun_alarm           !< atm run alarm
   logical :: lndrun_alarm           !< lnd run alarm
   logical :: icerun_alarm           !< ice run alarm
   logical :: ocnrun_alarm           !< ocn run alarm
   logical :: ocnnext_alarm          !< ocn run alarm on next timestep

   ! --- component variables ---
   logical  :: single_column          !< scm mode logical
   real(r8) :: scmlon                 !< single column lon
   real(r8) :: scmlat                 !< single column lat
   logical  :: aqua_planet            !< aqua planet mode

   ! --- driver logicals ---
   logical :: dead_comps           !< .true.  => dead components
   logical :: domain_check         !< .true.  => check consistency of domains
   logical :: read_restart         !< local read restart flag
   logical :: skip_ocean_run       !< stop the ocean model first pass
   logical :: cpl2ocn_first        !< use to call initial cpl2ocn timer
   logical :: ocean_tight_coupling !< treat ocn model like lnd/ice in coupling
   logical :: do_budgets           !< heat/water budgets on
   logical :: drv_threading        !< driver threading control

   ! --- time/date variables ---
   integer  :: ymd                    !< Current date (YYYYMMDD)
   integer  :: tod                    !< Current time of day (seconds)
   integer  :: yy,mm,dd               !< year, month, day
   integer  :: begStep, endStep       !< Begining and ending step number
   integer  :: dtime                  !< Coupling time-step
   real(r8) :: simDays                !< Number of simulated days
   real(r8) :: SYPD                   !< Simulated years per day
   real(r8) :: Time_begin             !< Start time
   real(r8) :: Time_end               !< Ending time
   real(r8) :: Time_bstep             !< Start time
   real(r8) :: Time_estep             !< Ending time
   real(r8) :: dtstep                 !< delta time
   real(r8) :: dtstep_acc             !< dtstep accumulator
   integer  :: dtstep_cnt             !< dtstep counter
   character( 8) :: dstr              !< date string
   character(10) :: tstr              !< time string
   real(r8) :: days_per_year = 365.0  !< Days per year

   ! --- Memory stats ---
   real(r8)  :: msize                   !< memory size (high water)
   real(r8)  :: mrss                    !< resident size (current memory use)
   real(r8)  :: msize0,msize1           !< temporary size
   real(r8)  :: mrss0,mrss1,mrss2       !< temporary rss

   ! --- 2d grid sizes ---
   integer  :: atm_nx, atm_ny         !< nx, ny of 2d grid, if known
   integer  :: lnd_nx, lnd_ny         !< nx, ny of 2d grid, if known
   integer  :: rof_nx, rof_ny         !< nx, ny of 2d grid, if known
   integer  :: ice_nx, ice_ny         !< nx, ny of 2d grid, if known
   integer  :: ocn_nx, ocn_ny         !< nx, ny of 2d grid, if known

   ! --- comm variables ---
   integer  :: mpicom_GLOID           !< MPI global communicator
   logical  :: iamroot_GLOID          !< GLOID masterproc

   integer  :: mpicom_CPLID           !< MPI cpl communicator
   logical  :: iamroot_CPLID          !< CPLID masterproc

   logical  :: iamroot_ATMID(num_inst_atm)      !< ATMID masterproc       
   logical  :: iamroot_LNDID(num_inst_lnd)      !< LNDID masterproc
   logical  :: iamroot_ICEID(num_inst_ice)      !< ICEID masterproc
   logical  :: iamroot_OCNID(num_inst_ocn)      !< OCNID masterproc

   integer  :: mpicom_ATMID(num_inst_atm)    !< MPI atm communicator
   integer  :: mpicom_LNDID(num_inst_lnd)    !< MPI lnd communicator
   integer  :: mpicom_ICEID(num_inst_ice)    !< MPI ice communicator
   integer  :: mpicom_OCNID(num_inst_ocn)    !< MPI ocn communicator

   integer  :: mpicom_CPLATMID(num_inst_atm) !< MPI cpl-atm communicator
   integer  :: mpicom_CPLLNDID(num_inst_lnd) !< MPI cpl-lnd communicator
   integer  :: mpicom_CPLICEID(num_inst_ice) !< MPI cpl-ice communicator
   integer  :: mpicom_CPLOCNID(num_inst_ocn) !< MPI cpl-ocn communicator

   logical  :: iamin_ATMID(num_inst_atm)     !< pe associated with ATMID
   logical  :: iamin_LNDID(num_inst_lnd)     !< pe associated with LNDID
   logical  :: iamin_ICEID(num_inst_ice)     !< pe associated with ICEID
   logical  :: iamin_OCNID(num_inst_ocn)     !< pe associated with OCNID

   logical  :: iamin_CPLID                   !< pe associated with CPLID
   logical  :: iamin_CPLATMID(num_inst_atm)  !< pe associated with CPLATMID
   logical  :: iamin_CPLLNDID(num_inst_lnd)  !< pe associated with CPLLNDID
   logical  :: iamin_CPLICEID(num_inst_ice)  !< pe associated with CPLICEID
   logical  :: iamin_CPLOCNID(num_inst_ocn)  !< pe associated with CPLOCNID

   integer  :: nthreads_GLOID         !< OMP global number of threads
   integer  :: nthreads_CPLID         !< OMP cpl number of threads
   integer  :: nthreads_ATMID         !< OMP atm number of threads
   integer  :: nthreads_LNDID         !< OMP lnd number of threads
   integer  :: nthreads_ICEID         !< OMP ice number of threads
   integer  :: nthreads_OCNID         !< OMP ocn number of threads
   integer  :: nthreads_CPLATMID      !< OMP cpl-atm number of threads
   integer  :: nthreads_CPLLNDID      !< OMP cpl-lnd number of threads
   integer  :: nthreads_CPLICEID      !< OMP cpl-ice number of threads
   integer  :: nthreads_CPLOCNID      !< OMP cpl-ocn number of threads
   integer  :: pethreads_GLOID        !< OMP number of threads per task

   ! --- other ---
   integer  :: acc_cnt                ! accumulator counter
   integer  :: ocnrun_count           ! used for ocean startup logic
   logical  :: exists                 ! true if file exists
   logical  :: whead,wdata            ! for writing restart/history cdf files
   integer  :: lsize                  ! size of something
   integer  :: ierr                   ! MPI error return
   integer  :: info_debug = 0         ! local info_debug level
   integer  :: budget_inst            ! instantaneous budget flag
   integer  :: budget_daily           ! daily budget flag
   integer  :: budget_month           ! monthly budget flag
   integer  :: budget_ann             ! annual budget flag
   integer  :: budget_ltann           ! long term budget flag for end of year writing
   integer  :: budget_ltend           ! long term budget flag for end of run writing

   !< Temporary storage for component instance names
   character(len=max_inst_name_len) :: inst_name

   !< Temporary storage component instance index strings
   character(len=max_inst_index_len) :: inst_index_string

   !< Flag to skip incrementation of random instance generators
   logical :: skip_random_inst_inc 

#include <mpif.h>
!-----------------------------------------------------------------------

   !! Initialize the component IDs and multi-instance values
   !! ... do BEFORE seq_comm_init

   call seq_multiinst_init(NLFileName)

   !-----------------------------------------------------------------------------
   ! Initialize MCT and MPI communicators
   !-----------------------------------------------------------------------------

!   print*,'Before seq_comm_init(NLFilename), NLFilename = ',NLFilename
   call seq_comm_init(NLFileName)
!   print*,'After seq_comm_init(NLFilename) '

   !--- set task based threading counts ---
   call seq_comm_setptrs(GLOID,pethreads=pethreads_GLOID)
   call seq_comm_setnthreads(pethreads_GLOID)

   !--- get some general data ---
   call seq_comm_setptrs(GLOID,mpicom=mpicom_GLOID,iamroot=iamroot_GLOID,nthreads=nthreads_GLOID)
   call seq_comm_setptrs(CPLID,mpicom=mpicom_CPLID,iamroot=iamroot_CPLID,nthreads=nthreads_CPLID)

   iamin_CPLID    = seq_comm_iamin(CPLID)

   do atm_inst_idx = 1, num_inst_atm
      call seq_comm_setptrs(ATMID_list(atm_inst_idx), &
                            mpicom=mpicom_ATMID(atm_inst_idx), &
			    iamroot=iamroot_ATMID(atm_inst_idx), &
                            nthreads=nthreads_ATMID)

      iamin_ATMID(atm_inst_idx) = seq_comm_iamin(ATMID_list(atm_inst_idx))

      call seq_comm_setptrs(CPLATMID_list(atm_inst_idx), &
                            mpicom=mpicom_CPLATMID(atm_inst_idx), &
                            nthreads=nthreads_CPLATMID)

      iamin_CPLATMID(atm_inst_idx) &
           = seq_comm_iamin(CPLATMID_list(atm_inst_idx))
   end do
      
   do lnd_inst_idx = 1, num_inst_lnd
      call seq_comm_setptrs(LNDID_list(lnd_inst_idx), &
                            mpicom=mpicom_LNDID(lnd_inst_idx), &
			    iamroot=iamroot_LNDID(lnd_inst_idx), &
                            nthreads=nthreads_LNDID)

      iamin_LNDID(lnd_inst_idx) = seq_comm_iamin(LNDID_list(lnd_inst_idx))

      call seq_comm_setptrs(CPLLNDID_list(lnd_inst_idx), &
                            mpicom=mpicom_CPLLNDID(lnd_inst_idx), &
                            nthreads=nthreads_CPLLNDID)

      iamin_CPLLNDID(lnd_inst_idx) &
           = seq_comm_iamin(CPLLNDID_list(lnd_inst_idx))
   end do

   do ocn_inst_idx = 1, num_inst_ocn
      call seq_comm_setptrs(OCNID_list(ocn_inst_idx), &
                            mpicom=mpicom_OCNID(ocn_inst_idx), &
			    iamroot=iamroot_OCNID(ocn_inst_idx), &
                            nthreads=nthreads_OCNID)

      iamin_OCNID(ocn_inst_idx) = seq_comm_iamin(OCNID_list(ocn_inst_idx))

      call seq_comm_setptrs(CPLOCNID_list(ocn_inst_idx), &
                            mpicom=mpicom_CPLOCNID(ocn_inst_idx), &
                            nthreads=nthreads_CPLOCNID)

      iamin_CPLOCNID(ocn_inst_idx) &
           = seq_comm_iamin(CPLOCNID_list(ocn_inst_idx))
   end do

   do ice_inst_idx = 1, num_inst_ice
      call seq_comm_setptrs(ICEID_list(ice_inst_idx), &
                            mpicom=mpicom_ICEID(ice_inst_idx), &
			    iamroot=iamroot_ICEID(ice_inst_idx), &
                            nthreads=nthreads_ICEID)

      iamin_ICEID(ice_inst_idx) = seq_comm_iamin(ICEID_list(ice_inst_idx))

      call seq_comm_setptrs(CPLICEID_list(ice_inst_idx), &
                            mpicom=mpicom_CPLICEID(ice_inst_idx), &
                            nthreads=nthreads_CPLICEID)

      iamin_CPLICEID(ice_inst_idx) &
           = seq_comm_iamin(CPLICEID_list(ice_inst_idx))
   end do

   !-----------------------------------------------------------------------------
   ! Set logging parameters both for shr code and locally
   !-----------------------------------------------------------------------------

   if (iamroot_CPLID) then
      inquire(file='cpl_modelio.nml',exist=exists)
      if (exists) then
         logunit = shr_file_getUnit()
         call shr_file_setIO('cpl_modelio.nml',logunit)
         call shr_file_setLogUnit(logunit)
         loglevel = 1
         call shr_file_setLogLevel(loglevel)
      endif
   else
      loglevel = 0
      call shr_file_setLogLevel(loglevel)
   endif

   call seq_multiinst_set_logunit(logunit)

   !-----------------------------------------------------------------------------
   ! Initialize ESMF (time manager only)
   !-----------------------------------------------------------------------------

   call ESMF_Initialize()

   !-----------------------------------------------------------------------------
   ! Initialize coupled field indices
   !-----------------------------------------------------------------------------

   call seq_flds_set()
   call seq_flds_indices_set( )

   !-----------------------------------------------------------------------------
   ! Print Model heading and copyright message
   !-----------------------------------------------------------------------------

   if (iamroot_CPLID) call seq_ccsm_printlogheader()

   !-----------------------------------------------------------------------------
   ! Timer initialization (has to be after mpi init)
   !-----------------------------------------------------------------------------

   call t_initf(NLFileName, LogPrint=.false., mpicom=mpicom_GLOID, &
                MasterTask=iamroot_GLOID)

   call t_startf('DRIVER_INIT')

   !-----------------------------------------------------------------------------
   ! Memory test
   !-----------------------------------------------------------------------------
   call shr_mem_init()

   !-----------------------------------------------------------------------------
   ! Initialize infodata
   !-----------------------------------------------------------------------------

   call seq_infodata_init(infodata,nlfilename,GLOID)

   if (iamroot_CPLID) then
      write(logunit,*) ' '
      write(logunit,'(2A)') 'Status of infodata after seq_infodata_init'
      call seq_infodata_print( infodata )
      write(logunit,*) ' '
   endif

   call seq_infodata_GetData(infodata,read_restart=read_restart, restart_file=rest_file)

   call seq_infodata_GetData(infodata, info_debug=info_debug, atm_present=atm_present, &
        lnd_present=lnd_present, ice_present=ice_present, ocn_present=ocn_present, &
        single_column=single_column, aqua_planet=aqua_planet, &
        ocean_tight_coupling=ocean_tight_coupling, drv_threading=drv_threading)

   call seq_infodata_GetData(infodata, do_budgets=do_budgets, budget_inst=budget_inst, &
        budget_daily=budget_daily, budget_month=budget_month, budget_ann=budget_ann, &
        budget_ltann=budget_ltann, budget_ltend=budget_ltend)

   !-----------------------------------------------------------------------------
   ! Test Threading Setup in driver, happens to be valid on all pes for all IDs
   !-----------------------------------------------------------------------------

   if (drv_threading) then
      if (iamroot_GLOID) write(logunit,*) ' '
      if (iamroot_GLOID) write(logunit,'(2A)    ') subname,' Test Threading in driver'
      call seq_comm_setnthreads(nthreads_GLOID)
      if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_GLOID = ',nthreads_GLOID,seq_comm_getnthreads()
      call seq_comm_setnthreads(nthreads_CPLID)
      if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_CPLID = ',nthreads_CPLID,seq_comm_getnthreads()
      call seq_comm_setnthreads(nthreads_ATMID)
      if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_ATMID = ',nthreads_ATMID,seq_comm_getnthreads()
      call seq_comm_setnthreads(nthreads_LNDID)
      if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_LNDID = ',nthreads_LNDID,seq_comm_getnthreads()
      call seq_comm_setnthreads(nthreads_OCNID)
      if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_OCNID = ',nthreads_OCNID,seq_comm_getnthreads()
      call seq_comm_setnthreads(nthreads_ICEID)
      if (iamroot_GLOID) write(logunit,'(2A,2I4)') subname,'    nthreads_ICEID = ',nthreads_ICEID,seq_comm_getnthreads()
      if (iamroot_GLOID) write(logunit,*) ' '

      call seq_comm_setnthreads(nthreads_GLOID)
   endif

   !-----------------------------------------------------------------------------
   ! Setup cdata types, call on all pes so the ID is set on all pes even
   ! though other data may be invalid
   !-----------------------------------------------------------------------------

   call seq_cdata_init(cdata_ax, CPLID, dom_ax, gsMap_ax, infodata, name='cdata_ax' )

   call seq_cdata_init(cdata_lx, CPLID, dom_lx, gsMap_lx, infodata, name='cdata_lx' )
   call seq_cdata_init(cdata_rx, CPLID, dom_rx, gsMap_rx, infodata, name='cdata_rx' )
   call seq_cdata_init(cdata_ix, CPLID, dom_ix, gsMap_ix, infodata, name='cdata_ix' )
   call seq_cdata_init(cdata_ox, CPLID, dom_ox, gsMap_ox, infodata, name='cdata_ox' )

   do atm_inst_idx = 1, num_inst_atm
      call get_atm_name(inst_index_string=inst_index_string, &
                        inst_index=atm_inst_idx)

      call seq_cdata_init(cdata_aa(atm_inst_idx), ATMID_list(atm_inst_idx), &
                          dom_aa(atm_inst_idx), gsMap_aa(atm_inst_idx), &
                          infodata, atm_inst_idx, num_inst_atm, &
                          inst_index_string, &
                          name=('cdata_aa' // trim(inst_index_string)))
   end do

   do lnd_inst_idx = 1, num_inst_lnd
      call get_lnd_name(inst_index_string=inst_index_string, &
                        inst_index=lnd_inst_idx)

      call seq_cdata_init(cdata_ll(lnd_inst_idx), LNDID_list(lnd_inst_idx), &
                          dom_ll(lnd_inst_idx), gsMap_ll(lnd_inst_idx), &
                          infodata, lnd_inst_idx, num_inst_lnd, &
                          inst_index_string, &
                          name=('cdata_ll' // trim(inst_index_string)))
      call seq_cdata_init(cdata_rr(lnd_inst_idx), LNDID_list(lnd_inst_idx), &
                          dom_rr(lnd_inst_idx), gsMap_rr(lnd_inst_idx), &
                          infodata, lnd_inst_idx, num_inst_lnd, &
                          inst_index_string, &
                          name=('cdata_rr' // trim(inst_index_string)))
   end do

   do ice_inst_idx = 1, num_inst_ice
      call get_ice_name(inst_index_string=inst_index_string, &
                        inst_index=ice_inst_idx)

      call seq_cdata_init(cdata_ii(ice_inst_idx), ICEID_list(ice_inst_idx), &
                          dom_ii(ice_inst_idx), gsMap_ii(ice_inst_idx), &
                          infodata, ice_inst_idx, num_inst_ice, &
                          inst_index_string, &
                          name=('cdata_ii' // trim(inst_index_string)))
   end do

!   call seq_cdata_init(cdata_ll, LNDID_list(1), dom_ll, gsMap_ll, infodata, 1, num_inst_lnd, name='cdata_ll')
!   call seq_cdata_init(cdata_rr, LNDID_list(1), dom_rr, gsMap_rr, infodata, 1, num_inst_lnd, name='cdata_rr')
   call seq_cdata_init(cdata_oo, OCNID_list(1), dom_oo, gsMap_oo, infodata, 1, num_inst_ocn, name='cdata_oo')

   !-----------------------------------------------------------------------------
   ! Initialize time manager
   !-----------------------------------------------------------------------------

   call seq_timemgr_clockInit(seq_SyncClock,nlfilename,read_restart,rest_file,mpicom_gloid, &
      EClock_d, EClock_a, EClock_l, EClock_o, EClock_i)

   if (iamroot_CPLID) then
       call seq_timemgr_clockPrint(seq_SyncClock)
   endif

   call seq_infodata_putData(infodata,atm_phase=1,lnd_phase=1,ocn_phase=1,ice_phase=1)

   !--------------------------------------------------------------------------
   ! Initialize the random number generators for component instance selection
   !
   ! The random_inst_init subroutine requires the proper ymd code, and must 
   ! be called before any code that may use a randomly selected comopnent
   ! instance (such as the mrg_x2?_run_mct routines).
   !--------------------------------------------------------------------------

   call seq_timemgr_EClockGetData(EClock_d, curr_ymd=ymd, curr_tod=tod)

   call random_inst_init(ymd, tod, restart_mode=read_restart, &
                         save_state_file=.false., log_state_info=iamroot_gloid)

   !-----------------------------------------------------------------------------
   ! If in single column mode overwrite lnd,ocn,ice_present flags according to
   ! focndomain file in ocn_in namelist
   ! SCAM can reset the lnd_present, ice_present and ocn_present flags
   !-----------------------------------------------------------------------------

   if ((.not. aqua_planet) .and. single_column) then
      call seq_infodata_getData( infodata, scmlon=scmlon, scmlat=scmlat)
      call shr_scam_checkSurface(scmlon, scmlat, &
           lnd_present=lnd_present, ice_present=ice_present, ocn_present=ocn_present)
      call seq_infodata_putData( infodata, &
           lnd_present=lnd_present, ocn_present=ocn_present, ice_present=ocn_present)
   endif

   !-----------------------------------------------------------------------------
   ! Component Initialization
   ! Note that within each component initialization, the relevant x_pxresent flag
   ! part of CCSMInit (contained as a pointer in cdata_xc) can be modified
   ! By default, all these flags are set to true
   ! The atm can reset the lnd_present, ice_present and ocn_present flags based
   ! on aqua_planet, ideal_phys and adiabatic modes
   ! The stub components will reset the present flags to false, all other
   ! components will set them to true for the purposes of symmetry
   !-----------------------------------------------------------------------------

   call t_startf('driver_init_comps')

   if (iamroot_CPLID) then
      write(logunit,*) ' '
      write(logunit,F00) 'Initialize each component: atm, lnd, ocn, and ice'
      call shr_sys_flush(logunit)
   endif

   !-----------------------------------------------------------------------------
   ! Initialization atmospheric component
   !-----------------------------------------------------------------------------

   call t_adj_detailf(+2)

   do atm_inst_idx = 1, num_inst_atm
      if (iamin_CPLATMID(atm_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLATMID_list(atm_inst_idx), &
                                    'cpl2atm_init')
      end if
   end do

   if (atm_present) then
      do atm_inst_idx = 1, num_inst_atm
         if (iamin_ATMID(atm_inst_idx)) then
            if (iamroot_ATMID(atm_inst_idx)) then
               write(logunit,F00) 'Initialize atm component'
               call shr_sys_flush(logunit)
            end if

            if (drv_threading) call seq_comm_setnthreads(nthreads_ATMID)

            call atm_init_mct(EClock_a, cdata_aa(atm_inst_idx), &
                              x2a_aa(atm_inst_idx), a2x_aa(atm_inst_idx), &
                              NLFilename=NLFilename)

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
         end if
      end do
   end if

   do atm_inst_idx = 1, num_inst_atm
      if (iamin_CPLATMID(atm_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLATMID_list(atm_inst_idx), &
                                    'atm2cpl_init')
      end if
   end do

   ! Initialize mct fields for mmie
   do atm_inst_idx = 1, num_inst_atm
       if (iamin_ATMID(atm_inst_idx)) then
          if (iamroot_ATMID(atm_inst_idx)) then
             write(logunit,F00) 'Initialize mct for mmie'
             call shr_sys_flush(logunit)
          endif
       lsize = mct_gsMap_lsize(gsMap_aa(atm_inst_idx), &
                           mpicom_ATMID(atm_inst_idx))
       call mct_aVect_init(a2x_gg(atm_inst_idx),rList=seq_flds_a2x_fields, &
                           lsize=lsize)
       call mct_aVect_init(a2x_ll(atm_inst_idx),rList=seq_flds_a2x_fields, &
                           lsize=lsize)
       call mct_aVect_init(x2a_gg(atm_inst_idx),rList=seq_flds_x2a_fields, &
                           lsize=lsize)
       endif
   enddo

   !-----------------------------------------------------------------------------
   ! Initialization land component
   !-----------------------------------------------------------------------------

   do lnd_inst_idx = 1, num_inst_lnd
      if (iamin_CPLLNDID(lnd_inst_idx)) then
         call seq_infodata_exchange(infodata,CPLLNDID_list(lnd_inst_idx), &
                                    'cpl2lnd_init')
      end if
   end do
   
   if (lnd_present) then
      do lnd_inst_idx = 1, num_inst_lnd
         if (iamin_LNDID(lnd_inst_idx)) then
            if (drv_threading) call seq_comm_setnthreads(nthreads_LNDID)

            if (iamroot_LNDID(lnd_inst_idx)) then
               write(logunit,F0I) 'Initialize lnd component', lnd_inst_idx
               call shr_sys_flush(logunit)
            end if

!CMB attempted to make lnd_init_mct.F90 work it is in src.clm
            call lnd_init_mct( EClock_l, cdata_ll(lnd_inst_idx), x2l_ll(lnd_inst_idx), l2x_ll(lnd_inst_idx), &
                                   cdata_rr(lnd_inst_idx), r2x_rr(lnd_inst_idx), & 
                                   NLFilename=NLFilename )

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

            if (iamroot_LNDID(lnd_inst_idx)) then
               write(logunit,F0I) 'after lnd_init_mct ',lnd_inst_idx
               call shr_sys_flush(logunit)
            end if
         end if
      end do
   endif
   if(iamroot_CPLID) then 
      write(logunit,F00) 'seq_infodata_exchange: lnd2cpl_init' 
      call shr_sys_flush(logunit)
   endif

   do lnd_inst_idx = 1, num_inst_lnd
      if (iamin_CPLLNDID(lnd_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLLNDID_list(lnd_inst_idx), &
                                    'lnd2cpl_init')
      end if
   end do

   !-----------------------------------------------------------------------------
   ! Initialization ocean component
   !-----------------------------------------------------------------------------

!   print*,'(seq_mct_drv): Start ocean component initialization'
   if (iamin_CPLOCNID(1)) then
!      print*,'Before call seq_infodata_exchange(... cpl2ocn_init)'
      call seq_infodata_exchange(infodata, CPLOCNID_list(1), 'cpl2ocn_init')
!      print*,'After call seq_infodata_exchange(... cpl2ocn_init)'
   end if

   if (iamin_OCNID(1) .and. ocn_present) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_OCNID)

      if (iamroot_OCNID(1)) then
         write(logunit,F00) 'Initialize ocn component'
         call shr_sys_flush(logunit)
      end if

!      print*,'Before call ocn_init_mct'
      call ocn_init_mct(EClock_o, cdata_oo, x2o_oo, o2x_oo, &
                        NLFilename=NLFilename )
!      print*,'After call ocn_init_mct'
      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   end if

   if (iamin_CPLOCNID(1)) then
      call seq_infodata_exchange(infodata,CPLOCNID_list(1),'ocn2cpl_init')
   end if

   !-----------------------------------------------------------------------------
   ! Initialization ice component
   !-----------------------------------------------------------------------------

!   print*,'(seq_mct_drv): Start ice component initialization'
   do ice_inst_idx = 1, num_inst_ice
      if (iamin_CPLICEID(ice_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLICEID_list(ice_inst_idx), &
                                    'cpl2ice_init')
      end if
   end do

   if (ice_present) then
      do ice_inst_idx = 1, num_inst_ice
         if (iamin_ICEID(ice_inst_idx)) then
            if (drv_threading) call seq_comm_setnthreads(nthreads_ICEID)

            if (iamroot_ICEID(ice_inst_idx)) then
               write(logunit,F00) 'Initialize ice component'
               call shr_sys_flush(logunit)
            end if

!            print*,'Before call ice_init_mct'
            call ice_init_mct(EClock_i, cdata_ii(ice_inst_idx), &
                              x2i_ii(ice_inst_idx), i2x_ii(ice_inst_idx), &
                              NLFilename=NLFilename)
!            print*,'After call ice_init_mct'


            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

            if (iamroot_ICEID(ice_inst_idx)) then
               write(logunit,F00) 'after ice_init_mct'
               call shr_sys_flush(logunit)
            end if
         end if
      end do
   end if

   if(iamroot_CPLID) then 
      write(logunit,F00) 'seq_infodata_exchange: ice2cpl_init' 
      call shr_sys_flush(logunit)
   endif

   do ice_inst_idx = 1, num_inst_ice
      if (iamin_CPLICEID(ice_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLICEID_list(ice_inst_idx), &
                                    'ice2cpl_init')
      end if
   end do

   call t_adj_detailf(-2)

   call t_stopf  ('driver_init_comps')

   !-----------------------------------------------------------------------------
   ! Determine final settings for presence of land, ice and ocean and the prognostic flags
   !-----------------------------------------------------------------------------

   if(iamroot_CPLID) then
      write(logunit,F00) 'seq_infodata_exchange: cpl2atm_init' 
      call shr_sys_flush(logunit)
   endif

   do atm_inst_idx = 1, num_inst_atm
      if (iamin_CPLATMID(atm_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLATMID_list(atm_inst_idx), &
                                    'cpl2atm_init')
      end if
   end do

   if(iamroot_CPLID) then
      write(logunit,F00) 'seq_infodata_exchange: cpl2lnd_init' 
      call shr_sys_flush(logunit)
   end if

   do lnd_inst_idx = 1, num_inst_lnd
      if (iamin_CPLLNDID(lnd_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLLNDID_list(lnd_inst_idx), &
                                    'cpl2lnd_init')
      end if
   end do

   if(iamroot_CPLID) then
      write(logunit,F00) 'seq_infodata_exchange: cpl2locninit' 
      call shr_sys_flush(logunit)
   endif

   if (iamin_CPLOCNID(1)) then
      call seq_infodata_exchange(infodata,CPLOCNID_list(1),'cpl2ocn_init')
   endif

   if(iamroot_CPLID) then
      write(logunit,F00) 'seq_infodata_exchange: cpl2ice_init' 
      call shr_sys_flush(logunit)
   endif

   do ice_inst_idx = 1, num_inst_ice
      if (iamin_CPLICEID(ice_inst_idx)) then
         call seq_infodata_exchange(infodata, CPLICEID_list(ice_inst_idx), &
                                    'cpl2ice_init')
      end if
   end do

   if (iamroot_CPLID) then
      write(logunit,F00) &
           'Determine final settings for presence of surface components'
      call shr_sys_flush(logunit)
   end if

   call seq_infodata_getData(infodata, &
                             atm_present=atm_present, &
                             lnd_present=lnd_present, &
                             rof_present=rof_present, &
                             ice_present=ice_present, &
                             ocn_present=ocn_present, &
                             atm_prognostic=atm_prognostic, &
                             lnd_prognostic=lnd_prognostic, &
                             ice_prognostic=ice_prognostic, &
                             ocn_prognostic=ocn_prognostic, &
                             ocnrof_prognostic=ocnrof_prognostic, &
                             dead_comps=dead_comps, &
                             atm_nx=atm_nx, atm_ny=atm_ny, &
                             lnd_nx=lnd_nx, lnd_ny=lnd_ny, &
                             rof_nx=rof_nx, rof_ny=rof_ny, &
                             ice_nx=ice_nx, ice_ny=ice_ny, &
                             ocn_nx=ocn_nx, ocn_ny=ocn_ny)

!CMB used these for testing 
!   rof_present=.false.
!   ocnrof_prognostic=.false.

   if (.not. atm_present) then
      call shr_sys_abort('atm must be present')
   endif
   if (ocnrof_prognostic .and. .not.rof_present) then
      if (iamroot_CPLID) then
         write(logunit,F00) 'WARNING: ocnrof_prognostic is TRUE but rof_present is FALSE'
         call shr_sys_flush(logunit)
      endif
   endif
   if (ocn_prognostic .and. .not.ocn_present) then
      call shr_sys_abort('if prognostic ocn must also have ocn present')
   endif
   if (lnd_prognostic .and. .not.lnd_present) then
      call shr_sys_abort('if prognostic lnd must also have lnd present')
   endif
   if (ice_prognostic .and. .not.ice_present) then
      call shr_sys_abort('if prognostic ice must also have ice present')
   endif

   !-----------------------------------------------------------------------------
   ! Set domain check and other flag
   !-----------------------------------------------------------------------------

   domain_check = .true.

   if ((.not. lnd_present) .or. (.not. ocn_present) .or. (.not. ice_present)) &
        domain_check = .false.

   if (single_column         ) domain_check = .false.
   if (dead_comps            ) domain_check = .false.

   ! set skip_ocean_run flag, used primarily for ocn run on first timestep
   ! use reading a restart as a surrogate from whether this is a startup run

   skip_ocean_run = .true.
   if (read_restart) skip_ocean_run = .false.
   ocnrun_count = 0
   cpl2ocn_first = .true.

   !-----------------------------------------------------------------------------
   ! Write output
   ! NOTE- assume that runoff will only be mapped from land to ocean if
   !       prognostic ocean is true
   !-----------------------------------------------------------------------------

   if (iamroot_CPLID) then
      write(logunit,*  )' '
      write(logunit,F00)'After component initialization:'
      write(logunit,F0L)'atm model present     = ',atm_present
      write(logunit,F0L)'lnd model present     = ',lnd_present
      write(logunit,F0L)'ocn model present     = ',ocn_present
      write(logunit,F0L)'ice model present     = ',ice_present
      write(logunit,F0L)'atm model prognostic  = ',atm_prognostic
      write(logunit,F0L)'lnd model prognostic  = ',lnd_prognostic
      write(logunit,F0L)'ice model prognostic  = ',ice_prognostic
      write(logunit,F0L)'ocn model prognostic  = ',ocn_prognostic
      write(logunit,F0L)'lnd rof   present     = ',rof_present
      write(logunit,F0L)'ocn rof   prognostic  = ',ocnrof_prognostic
      write(logunit,F0L)'dead components       = ',dead_comps
      write(logunit,F0L)'domain_check          = ',domain_check
      write(logunit,F0I)'atm_nx,atm_ny         = ',atm_nx,atm_ny
      write(logunit,F0I)'lnd_nx,lnd_ny         = ',lnd_nx,lnd_ny
      write(logunit,F0I)'rof_nx,rof_ny         = ',rof_nx,rof_ny
      write(logunit,F0I)'ice_nx,ice_ny         = ',ice_nx,ice_ny
      write(logunit,F0I)'ocn_nx,ocn_ny         = ',ocn_nx,ocn_ny
      write(logunit,F0L)'skip init ocean run   = ',skip_ocean_run
      write(logunit,F0L)'ocean tight coupling  = ',ocean_tight_coupling
      write(logunit,*  )' '
      call shr_sys_flush(logunit)
   endif

   !-----------------------------------------------------------------------------
   ! Need to initialize aream, set it to area for now until maps are read
   !   in some cases, maps are not read at all !!
   ! Need to initialize ascale
   ! Entire domain must have reasonable values before calling xxx2xxx init
   ! NOTE (tcx) : use cdata%dom instead of dom% due to seg fault on bluevista I, why?
   !-----------------------------------------------------------------------------

   do atm_inst_idx = 1, num_inst_atm
      if (iamin_ATMID(atm_inst_idx) .and. atm_present) then
         if (drv_threading) call seq_comm_setnthreads(nthreads_ATMID)

         k1 = mct_aVect_indexRa(cdata_aa(atm_inst_idx)%dom%data, "area", &
                                perrWith='aa area ')
         k2 = mct_aVect_indexRa(cdata_aa(atm_inst_idx)%dom%data, "aream", &
                                perrWith='aa aream')
         k3 = mct_aVect_indexRa(cdata_aa(atm_inst_idx)%dom%data, "ascale", &
                                perrWith='aa ascale')

         cdata_aa(atm_inst_idx)%dom%data%rAttr(k2,:) &
              = cdata_aa(atm_inst_idx)%dom%data%rAttr(k1,:)
         cdata_aa(atm_inst_idx)%dom%data%rAttr(k3,:) = 1.0_r8

         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if
   end do

   do lnd_inst_idx = 1, num_inst_lnd
   if (iamin_LNDID(lnd_inst_idx) .and. lnd_present) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_LNDID)
      k1 = mct_aVect_indexRa(cdata_ll(lnd_inst_idx)%dom%data,"area"  ,perrWith='ll area ')
      k2 = mct_aVect_indexRa(cdata_ll(lnd_inst_idx)%dom%data,"aream" ,perrWith='ll aream')
      k3 = mct_aVect_indexRa(cdata_ll(lnd_inst_idx)%dom%data,"ascale",perrWith='ll ascale')
      cdata_ll(lnd_inst_idx)%dom%data%rAttr(k2,:) = cdata_ll(lnd_inst_idx)%dom%data%rAttr(k1,:)
      cdata_ll(lnd_inst_idx)%dom%data%rAttr(k3,:) = 1.0_r8
      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   endif

   if (iamin_LNDID(lnd_inst_idx) .and. rof_present) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_LNDID)
      k1 = mct_aVect_indexRa(cdata_rr(lnd_inst_idx)%dom%data,"area"  ,perrWith='rr area ')
      k2 = mct_aVect_indexRa(cdata_rr(lnd_inst_idx)%dom%data,"aream" ,perrWith='rr aream')
      k3 = mct_aVect_indexRa(cdata_rr(lnd_inst_idx)%dom%data,"ascale",perrWith='rr ascale')
      cdata_rr(lnd_inst_idx)%dom%data%rAttr(k2,:) = cdata_rr(lnd_inst_idx)%dom%data%rAttr(k1,:)
      cdata_rr(lnd_inst_idx)%dom%data%rAttr(k3,:) = 1.0_r8
      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   endif
   enddo
   if (iamin_OCNID(1) .and. ocn_present) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_OCNID)
      k1 = mct_aVect_indexRa(cdata_oo%dom%data,"area"  ,perrWith='oo area ')
      k2 = mct_aVect_indexRa(cdata_oo%dom%data,"aream" ,perrWith='oo aream')
      k3 = mct_aVect_indexRa(cdata_oo%dom%data,"ascale",perrWith='oo ascale')
      cdata_oo%dom%data%rAttr(k2,:) = cdata_oo%dom%data%rAttr(k1,:)
      cdata_oo%dom%data%rAttr(k3,:) = 1.0_r8
      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   endif

   if (ice_present) then
      do ice_inst_idx = 1, num_inst_ice
         if (iamin_ICEID(ice_inst_idx)) then
            if (drv_threading) call seq_comm_setnthreads(nthreads_ICEID)

            k1 = mct_aVect_indexRa(cdata_ii(ice_inst_idx)%dom%data, "area", &
                                   perrWith='ii area ')
            k2 = mct_aVect_indexRa(cdata_ii(ice_inst_idx)%dom%data, "aream", &
                                   perrWith='ii aream')
            k3 = mct_aVect_indexRa(cdata_ii(ice_inst_idx)%dom%data, "ascale", &
                                   perrWith='ii ascale')

            cdata_ii(ice_inst_idx)%dom%data%rAttr(k2,:) &
                 = cdata_ii(ice_inst_idx)%dom%data%rAttr(k1,:)
            cdata_ii(ice_inst_idx)%dom%data%rAttr(k3,:) = 1.0_r8

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
         end if
      end do
   end if

   !-----------------------------------------------------------------------------
   ! Initialize driver rearrangers and AVs on driver
   ! Initialize cdata_*x data
   ! Zero out x2*_** in case it never gets used then it'll produce zeros in diags
   !-----------------------------------------------------------------------------

   call t_startf('driver_init_xxx2xxx')

   if (atm_present) then
      do atm_inst_idx = 1, num_inst_atm
         if (iamin_CPLATMID(atm_inst_idx)) then

            call map_atm2atm_init_mct(atm_inst_idx, cdata_aa, x2a_aa, a2x_aa, &
                                      ATMID_list, cdata_ax, x2a_ax, &
                                      a2x_ax, CPLID, CPLATMID_list, &
                                      iamin_CPLATMID)

            call mct_avect_zero(x2a_aa(atm_inst_idx))

            call map_atma2atmx_mct(cdata_aa(atm_inst_idx), &
                                   x2a_aa(atm_inst_idx), cdata_ax, &
                                   x2a_ax(atm_inst_idx))
         end if
      end do
   end if

   if (lnd_present) then
      do lnd_inst_idx = 1, num_inst_lnd
         if (iamin_CPLLNDID(lnd_inst_idx)) then

            call map_lnd2lnd_init_mct(lnd_inst_idx,cdata_ll, x2l_ll, l2x_ll, LNDID_list, &
                                cdata_lx, x2l_lx, l2x_lx, CPLID, &
                                CPLLNDID_list,iamin_CPLLNDID)
            call mct_avect_zero(x2l_ll(lnd_inst_idx))

            call map_lndl2lndx_mct(cdata_ll(lnd_inst_idx), x2l_ll(lnd_inst_idx), &
                                cdata_lx, x2l_lx(lnd_inst_idx))

            if (rof_present) then
               call map_rof2rof_init_mct(lnd_inst_idx,cdata_rr, r2x_rr, LNDID_list, &
                                      cdata_rx, r2x_rx, CPLID, CPLLNDID_list, iamin_CPLLNDID)
            endif
        endif
      end do
   endif

   if (ice_present) then
      do ice_inst_idx = 1, num_inst_ice
         if (iamin_CPLICEID(ice_inst_idx)) then
            call map_ice2ice_init_mct(ice_inst_idx, cdata_ii, x2i_ii, i2x_ii, &
                                      ICEID_list, cdata_ix, x2i_ix, &
                                      i2x_ix, CPLID, CPLICEID_list, &
                                      iamin_CPLICEID)

            call mct_avect_zero(x2i_ii(ice_inst_idx))
            call map_icei2icex_mct(cdata_ii(ice_inst_idx), &
                                   x2i_ii(ice_inst_idx), &
                                   cdata_ix, x2i_ix(ice_inst_idx))
         end if
      end do
   end if

   if (iamin_CPLOCNID(1) .and. ocn_present) then
      call map_ocn2ocn_init_mct(cdata_oo, x2o_oo, o2x_oo, OCNID_list(1), &
                                cdata_ox, x2o_ox, o2x_ox, CPLID, CPLOCNID_list(1))
      call mct_avect_zero(x2o_oo)
      call map_ocno2ocnx_mct(cdata_oo, x2o_oo, cdata_ox, x2o_ox)
!      call mct_accum_init(x2oacc_ox, x2o_ox)
      call mct_avect_init(x2oacc_ox%data, x2o_ox, mct_aVect_lsize(x2o_ox))
      call mct_accum_zero(x2oacc_ox)
      acc_cnt = 0
   endif

   call t_stopf  ('driver_init_xxx2xxx')

   !-----------------------------------------------------------------------------
   ! Remainder of initialization
   !-----------------------------------------------------------------------------

   if (iamin_CPLID) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

      !-----------------------------------------------------------------------------
      ! Initialize atm/ocn flux component and compute ocean albedos
      !-----------------------------------------------------------------------------

      if (ocn_present) then
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing atm/ocn flux component'
         call seq_flux_init_mct(cdata_ox, xao_ox)
         do atm_inst_idx = 1, num_inst_atm
            ! note: albedo_only mode doesn't use a2x_ox or o2x_ox
            call seq_flux_atmocn_mct(cdata_ox, a2x_ox(atm_inst_idx), &
                                     o2x_ox, xao_ox(atm_inst_idx), &
                                     albedo_only=.true.)
         end do
      endif

      !-----------------------------------------------------------------------------
      ! Allocate attribute vectors for merge components
      !-----------------------------------------------------------------------------

      if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing merge components'

      if (atm_present) then
         do atm_inst_idx = 1, num_inst_atm
            if (iamin_CPLATMID(atm_inst_idx)) then
               call mrg_x2a_init_mct(atm_inst_idx, cdata_ax, l2x_ax,  &
                                     i2x_ax, xao_ax(atm_inst_idx), o2x_ax, &
                                     nmlfile=NLFileName)
            end if
         end do
      end if

      if (ice_present) then
         do ice_inst_idx = 1, num_inst_ice
            if (iamin_CPLICEID(ice_inst_idx)) then 
               call mrg_x2i_init_mct(ice_inst_idx, cdata_ix, a2x_ix, &
                                     o2x_ix, nmlfile=NLFileName)
            end if
         end do
      end if
      
      if (ocn_present) then
         do ocn_inst_idx = 1, num_inst_ocn
            if (iamin_CPLOCNID(ocn_inst_idx)) then
               call mrg_x2o_init_mct(ocn_inst_idx, cdata_ox, a2x_ox, &
                                     i2x_ox, r2x_ox, nmlfile=NLFileName)
            end if
         end do
      end if
      
      if (lnd_present) then
         do lnd_inst_idx = 1, num_inst_lnd
            if (iamin_CPLLNDID(lnd_inst_idx)) then
               call mrg_x2l_init_mct(lnd_inst_idx, cdata_lx, a2x_lx, &
                                     nmlfile=NLFileName)
            end if
         end do
      end if

      !-----------------------------------------------------------------------------
      ! Initialize mapping
      ! Read aream into domains!
      !-----------------------------------------------------------------------------

      call t_startf('driver_init_maps')

      if (ocn_present) then
         if ( seq_comm_iamroot(CPLID)) then
            write(logunit,F00) 'Initializing atm/ocn mapping'
         end if

         call map_atm2ocn_init_mct(cdata_ax, cdata_ox)
         call map_ocn2atm_init_mct(cdata_ox, cdata_ax)
      end if

      if (ice_present .and. ocn_present) then
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing ocn/ice mapping'
         call map_ocn2ice_init_mct(cdata_ox, cdata_ix)
         call map_ice2ocn_init_mct(cdata_ix, cdata_ox)
      endif

      if (ice_present) then
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing atm/ice mapping'
!         call map_atm2ice_init_mct(cdata_ax, cdata_ix)
         call map_ice2atm_init_mct(cdata_ix, cdata_ax)
      endif

      if (rof_present .and. ocnrof_prognostic) then
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing rof/ocn mapping'
         call map_rof2ocn_init_mct(cdata_rx, cdata_ox)
      endif

      if (lnd_present) then
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing atm/lnd mapping'
         call map_atm2lnd_init_mct(cdata_ax, cdata_lx)
         call map_lnd2atm_init_mct(cdata_lx, cdata_ax)
      endif

      call t_stopf  ('driver_init_maps')

      !-----------------------------------------------------------------------------
      ! Check domains if appropriate
      ! This must be done after the mappers are initialized since
      ! checking is done on each processor and not with a global gather
      !-----------------------------------------------------------------------------

      if (domain_check) then
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Performing domain checking'
         call seq_domain_check_mct(cdata_ax, cdata_ix, cdata_lx, cdata_ox)
      endif

      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   endif ! iamin_CPLID

   !-----------------------------------------------------------------------------
   ! Map  dom_*x to dom_** in case any domain fields have been updated on cpl pes
   ! Initialize area corrections based on aream (read in map_init) and area
   ! Area correct component initialization output fields
   ! Map initial component AVs from component to coupler pes
   !-----------------------------------------------------------------------------

   if (atm_present) then
      do atm_inst_idx = 1, num_inst_atm
         if (iamin_CPLATMID(atm_inst_idx)) then
         
            call map_atmx2atma_mct(cdata_ax, dom_ax%data, &
                                   cdata_aa(atm_inst_idx), &
                                   dom_aa(atm_inst_idx)%data)
                                   
            if (iamin_ATMID(atm_inst_idx)) then
               call domain_areafactinit_mct(cdata_aa(atm_inst_idx), &
                    area_correct_aa(atm_inst_idx)%mdl2drv, &
                    area_correct_aa(atm_inst_idx)%drv2mdl, &
                    'areafact_a')

               call mct_avect_vecmult(a2x_aa(atm_inst_idx), &
                                      area_correct_aa(atm_inst_idx)%mdl2drv, &
                                      seq_flds_a2x_fluxes)
            end if
                    
            call map_atma2atmx_mct(cdata_aa(atm_inst_idx), &
                                   a2x_aa(atm_inst_idx), cdata_ax, &
                                   a2x_ax(atm_inst_idx))
                    
         end if
      end do
   end if

 
   if (lnd_present) then
      do lnd_inst_idx = 1, num_inst_lnd
        if (iamin_CPLLNDID(lnd_inst_idx)) then

           call map_lndx2lndl_mct( cdata_lx, dom_lx%data, &
                                   cdata_ll(lnd_inst_idx), &
                                   dom_ll(lnd_inst_idx)%data)

           if (iamin_LNDID(lnd_inst_idx)) then
!where are area_correc stuff computed, right here maybe
             call domain_areafactinit_mct(cdata_ll(lnd_inst_idx), &
                    area_correct_ll(lnd_inst_idx)%mdl2drv, &
                    area_correct_ll(lnd_inst_idx)%drv2mdl, &
                   'areafact_l')
             call mct_avect_vecmult(l2x_ll(lnd_inst_idx), & 
                    area_correct_ll(lnd_inst_idx)%mdl2drv, &
                    seq_flds_l2x_fluxes)
           endif

           call map_lndl2lndx_mct(cdata_ll(lnd_inst_idx), &
                l2x_ll(lnd_inst_idx), cdata_lx, l2x_lx(lnd_inst_idx))



           if (rof_present) then
	       call map_rofx2rofr_mct( cdata_rx, dom_rx%data, &
                               cdata_rr(lnd_inst_idx), dom_rr(lnd_inst_idx)%data)
               if (iamin_LNDID(lnd_inst_idx)) then
                 call domain_areafactinit_mct(cdata_rr(lnd_inst_idx), &
                               area_correct_rr(lnd_inst_idx)%mdl2drv, &
                               area_correct_rr(lnd_inst_idx)%drv2mdl, &
                               'areafact_r')
                 call mct_avect_vecmult(r2x_rr(lnd_inst_idx),  &
                       area_correct_rr(lnd_inst_idx)%mdl2drv,  &
                      seq_flds_r2x_fluxes) 
              endif
	      call map_rofr2rofx_mct(cdata_rr(lnd_inst_idx), &
                      r2x_rr(lnd_inst_idx), cdata_rx, r2x_rx(lnd_inst_idx))
          endif


        endif
      enddo
   endif

   if (iamin_CPLOCNID(1) .and. ocn_present) then
      call map_ocnx2ocno_mct( cdata_ox, dom_ox%data, cdata_oo, dom_oo%data)
      if (iamin_OCNID(1)) then
         call domain_areafactinit_mct(cdata_oo,mdl2drv_oo,drv2mdl_oo,'areafact_o')
         if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Calling mct_avect_vecmult: o2x_oo'
         call mct_avect_vecmult(o2x_oo,mdl2drv_oo,seq_flds_o2x_fluxes)
      endif
      if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Calling map_ocno2ocnx for mapping o2x_oo to o2x_ox'
      call map_ocno2ocnx_mct(cdata_oo, o2x_oo, cdata_ox, o2x_ox)
   endif

   if (ice_present) then
      do ice_inst_idx = 1, num_inst_ice
         if (iamin_CPLICEID(ice_inst_idx)) then
            if (iamroot_CPLID) then
               write(logunit,F00) 'Calling map_icex2icei'
            end if

            call map_icex2icei_mct(cdata_ix, dom_ix%data, &
                                   cdata_ii(ice_inst_idx), &
                                   dom_ii(ice_inst_idx)%data)

            if (iamin_ICEID(ice_inst_idx)) then
               if (iamroot_ICEID(ice_inst_idx)) then
                  write(logunit,F00) &
                       'Calling domain_areafactinit_mct for: areafact_i'
               end if

               call domain_areafactinit_mct(cdata_ii(ice_inst_idx), &
                    area_correct_ii(ice_inst_idx)%mdl2drv, &
                    area_correct_ii(ice_inst_idx)%drv2mdl,'areafact_i')

               call mct_avect_vecmult(i2x_ii(ice_inst_idx), &
                                      area_correct_ii(ice_inst_idx)%mdl2drv, &
                                      seq_flds_i2x_fluxes)
            end if

            if (iamroot_CPLID) then
               write(logunit,F00) &
                    'Calling map_icei2icex for mapping i2x_ii to i2x_ix'
            end if

            call map_icei2icex_mct(cdata_ii(ice_inst_idx), &
                                   i2x_ii(ice_inst_idx), cdata_ix, &
                                   i2x_ix(ice_inst_idx))
         end if
      end do
   end if

   !-----------------------------------------------------------------------------
   ! global sum diagnostics for IC data
   !-----------------------------------------------------------------------------
   if (iamin_CPLID .and. (info_debug > 1)) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

      if (atm_present) then
         do atm_inst_idx = 1, num_inst_atm
            call get_atm_name(inst_name_string=inst_name, &
                              inst_index=atm_inst_idx)
            call seq_diag_avect_mct(cdata_ax, a2x_ax(atm_inst_idx), &
                                    'recv ' // trim(inst_name) // ' IC')
         end do
      end if

      if (ice_present) then
         do ice_inst_idx = 1, num_inst_ice
            call get_ice_name(inst_name_string=inst_name, &
                              inst_index=ice_inst_idx)
            call seq_diag_avect_mct(cdata_ix, i2x_ix(ice_inst_idx), &
                                    'recv ' // trim(inst_name) // ' IC')
         end do
      end if

      if (lnd_present) then
         do lnd_inst_idx = 1, num_inst_lnd
            call get_lnd_name(inst_name_string=inst_name, &
                              inst_index=lnd_inst_idx)
            call seq_diag_avect_mct(cdata_lx, l2x_lx(lnd_inst_idx), &
                                    'recv ' // trim(inst_name) // ' IC')
            if (rof_present) then
               call seq_diag_avect_mct(cdata_rx, r2x_rx(lnd_inst_idx), &
                                    'recv ' // trim(inst_name) // ' IC')
            end if
         end do
      end if


!      if (lnd_present) call seq_diag_avect_mct(cdata_lx,l2x_lx,'recv lnd IC')
!      if (rof_present) call seq_diag_avect_mct(cdata_rx,r2x_rx,'recv roff IC')
      if (ocn_present) call seq_diag_avect_mct(cdata_ox,o2x_ox,'recv ocn IC')

      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   end if

   !-----------------------------------------------------------------------------
   ! Initialize fractions
   !-----------------------------------------------------------------------------

   if (iamin_CPLID) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

      if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Initializing fractions'

!CMB added nmlfile=NLFileName to call list or none of the fract stuff
! is read in, not that it is working anyway
      call seq_frac_init(cdata_ax, cdata_ix, cdata_lx, cdata_ox, &
                         atm_present, ice_present, ocn_present, &
                         lnd_present, dead_comps, nmlfile=NLFileName)

      if ( seq_comm_iamroot(CPLID)) write(logunit,F00) 'Setting fractions '
      if ( seq_comm_iamroot(CPLID)) call shr_sys_flush(logunit)

      call seq_frac_set(i2x_ix, cdata_ax, cdata_ix, cdata_lx, cdata_ox, &
                        atm_present, ice_present, ocn_present, lnd_present)

      if ( seq_comm_iamroot(CPLID)) then
        write(logunit,F00) 'Done Setting fractions '
        call shr_sys_flush(logunit)
      endif

      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   endif

   !-----------------------------------------------------------------------------
   ! If atm component requests recalculation of initial solar (assume that datm will never request this)
   ! then merge atmosphere input state and run atmospheric radiation
   ! tcx - for initialization only?
   !-----------------------------------------------------------------------------

   call t_startf('driver_init_atminit')

   if (atm_prognostic) then
      if (iamin_CPLID) then

         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

         if (lnd_present) then
!            if (iamroot_CPLID) write(logunit,F00) 'Calling map_lnd2atm_mct'

            do lnd_inst_idx = 1, num_inst_lnd
               call map_lnd2atm_mct(cdata_lx, l2x_lx(lnd_inst_idx), &
                                    cdata_ax, l2x_ax(lnd_inst_idx))
            end do

         end if ! lnd_pres

         if (ocn_present) then
            if (iamroot_CPLID) then
               write(logunit,F00) &
                    'Calling map_ocn2atm_mct for mapping o2x_ox to o2x_ax'
            end if
 
            if (ice_present) then
 
             do ice_inst_idx = 1, num_inst_ice
!CMB mucked with this a lot, will fail if num_inst_ice > num_inst_atm
               call map_ocn2atm_mct( cdata_ox, o2x_ox, cdata_ax, o2x_ax(ice_inst_idx), &
                                  fractions_o=fractions_ix(ice_inst_idx), &
                                  fractions_a=fractions_ax(ice_inst_idx), &
                                  fluxlist=seq_flds_o2x_fluxes, &
                                  statelist=seq_flds_o2x_states)
              end do

            else

!CMB this may not work now
              call map_ocn2atm_mct( cdata_ox, o2x_ox, cdata_ax, o2x_ax(1), &
                                  fractions_o=fractions_ix(1), &
                                  fractions_a=fractions_ax(1), &
                                  fluxlist=seq_flds_o2x_fluxes, &
                                  statelist=seq_flds_o2x_states)

            endif

            if (iamroot_CPLID) then
               write(logunit,F00) &
                    'Calling map_ocn2atm_mct for mapping xao_ox to xao_ax'
            end if

            do atm_inst_idx = 1, num_inst_atm
               if (ice_present .and. (num_inst_ice == num_inst_atm)) then
!CMB mucked with this a lot
                   call map_ocn2atm_mct(cdata_ox, xao_ox(atm_inst_idx), &
                                       cdata_ax, xao_ax(atm_inst_idx), &
                                       fractions_o=fractions_ix(atm_inst_idx), &
                                       fractions_a=fractions_ax(atm_inst_idx), &
                                       fluxlist=seq_flds_xao_fluxes, &
                                       statelist=seq_flds_xao_states)
               else
! CMB this may be broken now
                  call map_ocn2atm_mct(cdata_ox, xao_ox(atm_inst_idx), &
                                    cdata_ax, xao_ax(atm_inst_idx), &
                                    fractions_o=fractions_ix(1), &
                                    fractions_a=fractions_ax(1), &
                                    fluxlist=seq_flds_xao_fluxes, &
                                    statelist=seq_flds_xao_states)
               end if
            end do

         end if ! ocn_present

         if (ice_present) then
            if (iamroot_CPLID) then
               write(logunit,F00) &
                    'Calling map_ice2atm_mct for mapping i2x_ix to i2x_ax'
               call shr_sys_flush(logunit)
            end if

            do ice_inst_idx = 1, num_inst_ice
!CMB this will die if num_inst_ice > num_inst_atm, but that would be weird anyway
                 call map_ice2atm_mct(cdata_ix, i2x_ix(ice_inst_idx), &
                                    cdata_ax, i2x_ax(ice_inst_idx), &
                                    fractions_i=fractions_ix(ice_inst_idx), &
                                    fractions_a=fractions_ax(ice_inst_idx), &
                                    fluxlist=seq_flds_i2x_fluxes, &
                                    statelist=seq_flds_i2x_states)
            end do

         end if

         if (lnd_present .or. ocn_present) then
            if (iamroot_CPLID) write(logunit,F00) 'Calling mrg_x2a_run_mct'

            do atm_inst_idx = 1, num_inst_atm
               if (iamin_CPLATMID(atm_inst_idx)) then
                  call mrg_x2a_run_mct(atm_inst_idx, cdata_ax, l2x_ax, &
                                       o2x_ax, xao_ax(atm_inst_idx), i2x_ax, &
                                       fractions_ax(atm_inst_idx), &
                                       x2a_ax(atm_inst_idx))
               end if
            end do
         end if

         if (info_debug > 1) then
            do atm_inst_idx = 1, num_inst_atm
               call get_atm_name(inst_name_string=inst_name, &
                                 inst_index=atm_inst_idx)
               call seq_diag_avect_mct(cdata_ax, x2a_ax(atm_inst_idx), &
                                       'send ' // trim(inst_name) // ' IC2')
            end do       
         end if
         
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if

      do atm_inst_idx = 1, num_inst_atm
         if (iamin_CPLATMID(atm_inst_idx)) then
            call map_atmx2atma_mct(cdata_ax, &
                                   x2a_ax(atm_inst_idx), &
                                   cdata_aa(atm_inst_idx), &
                                   x2a_aa(atm_inst_idx))

            call seq_infodata_exchange(infodata, CPLATMID_list(atm_inst_idx), &
                                       'cpl2atm_init')

         end if


         if (iamin_ATMID(atm_inst_idx)) then
            call t_adj_detailf(+2)

            if (drv_threading) then
               call seq_comm_setnthreads(nthreads_ATMID)
            end if

            call seq_infodata_putData(infodata,atm_phase=2)

            call mct_avect_vecmult(x2a_aa(atm_inst_idx), &
                                   area_correct_aa(atm_inst_idx)%drv2mdl, &
                                   seq_flds_x2a_fluxes)

            call atm_init_mct(EClock_a, cdata_aa(atm_inst_idx), &
                              x2a_aa(atm_inst_idx), a2x_aa(atm_inst_idx))

            call mct_avect_vecmult(a2x_aa(atm_inst_idx), &
                                   area_correct_aa(atm_inst_idx)%mdl2drv, &
                                   seq_flds_a2x_fluxes)

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

            call t_adj_detailf(-2)
         end if

         if (iamin_CPLATMID(atm_inst_idx)) then
            call map_atma2atmx_mct(cdata_aa(atm_inst_idx), &
                                   a2x_aa(atm_inst_idx), cdata_ax, &
                                   a2x_ax(atm_inst_idx))
            call seq_infodata_exchange(infodata, CPLATMID_list(atm_inst_idx), &
                                       'atm2cpl_init')
         end if
      end do

      if (iamin_CPLID) then
         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

         if (info_debug > 1) then
            do atm_inst_idx = 1, num_inst_atm
               call get_atm_name(inst_name_string=inst_name, &
                                 inst_index=atm_inst_idx)
               call seq_diag_avect_mct(cdata_ax, a2x_ax(atm_inst_idx), &
                                       'recv ' // trim(inst_name) // ' IC2')
            end do       
         end if 
      
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if

   end if  ! atm_prognostic

   call t_stopf  ('driver_init_atminit')

   !-----------------------------------------------------------------------------
   ! Read driver restart file, overwrite anything previously sent or computed
   !-----------------------------------------------------------------------------

   call t_startf('driver_init_readrestart')

   call seq_diag_zero_mct(mode='all')

   if ( read_restart) then
      if ( iamroot_CPLID ) then
        write(logunit,F00) 'read driver restart'
        call shr_sys_flush(logunit)
      endif
      call driver_read_restart()
   end if

   call t_stopf  ('driver_init_readrestart')

   if (iamroot_CPLID) then
      write(logunit,*) ' '
      write(logunit,F00) 'Model initialization complete '
      write(logunit,*) ' '
      call shr_sys_flush(logunit)
   end if

   !----------------------------------------------------------
   ! Beginning of basic time step loop
   !----------------------------------------------------------

   call seq_infodata_putData(infodata,atm_phase=1,lnd_phase=1,ocn_phase=1,ice_phase=1)
   call seq_timemgr_EClockGetData( EClock_d, stepno=begstep)
   Time_begin = mpi_wtime()
   Time_bstep = mpi_wtime()
   dtstep_acc = 0._r8
   dtstep_cnt = 0
   stop_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_stop)
   if (seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_datestop)) then
      if (iamroot_CPLID) then
          write(logunit,*) ' '
          write(logunit,103) subname,' NOTE: Stopping from alarm STOP DATE'
          write(logunit,*) ' '
      endif
      stop_alarm = .true.
   endif

   !! Do not increment random instances on first pass
   skip_random_inst_inc = .true.

   call t_stopf  ('DRIVER_INIT')
   call t_startf ('DRIVER_RUN_LOOP_BSTART')
   call mpi_barrier(mpicom_GLOID,ierr)
   call t_stopf ('DRIVER_RUN_LOOP_BSTART')
   call t_startf('DRIVER_RUN_LOOP')
   do while ( .not. stop_alarm)

      call t_drvstartf ('DRIVER_CLOCK_ADVANCE',cplrun=.true.)

      !----------------------------------------------------------
      ! Advance sync clock time (this is time that models should have before
      ! they return to the driver).  Write timestamp and run alarm status
      !----------------------------------------------------------

      call seq_timemgr_clockAdvance( seq_SyncClock)
      call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod )
      stop_alarm    = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_stop)
      atmrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_atmrun)
      lndrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_lndrun)
      icerun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_icerun)
      ocnrun_alarm  = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_ocnrun)
      ocnnext_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_ocnnext)
      restart_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_restart)
      history_alarm = seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_history)

      if (seq_timemgr_alarmIsOn(EClock_d,seq_timemgr_alarm_datestop)) then
         if (iamroot_CPLID) then
             write(logunit,*) ' '
             write(logunit,103) subname,' NOTE: Stopping from alarm STOP DATE'
             write(logunit,*) ' '
         endif
         stop_alarm = .true.
      endif

      !! Update the random component instance sequences, but not on first pass

      if (.not. skip_random_inst_inc) then
         if (tod == 0) then
            call next_random_inst_all()

            if (iamroot_CPLID) then
               write (logunit,*) subname, 'Updated random instance indexes'
            end if
         end if
      else
         skip_random_inst_inc = .false.
      end if

      ! override ocnrun_alarm and ocnnext_alarm for first ocn run
      ! skip_ocean_run is initialized above to true if it's a startup
      ! if it's not a startup, ignore all of this
      ! stop the overide on the second ocnrun_alarm

      if (ocnrun_alarm) ocnrun_count = ocnrun_count + 1
      if (ocnrun_count > 1) skip_ocean_run = .false.
      if (skip_ocean_run) then
         ocnrun_alarm = .false.
         ocnnext_alarm = .false.
      endif

      if (iamroot_CPLID) then
         if (loglevel > 1) then
            write(logunit,102) ' Alarm_state: model date = ',ymd,tod, &
               ' alio run alarms = ',  atmrun_alarm, lndrun_alarm, &
                                       icerun_alarm, ocnrun_alarm
            call shr_sys_flush(logunit)
         endif
      endif

      call t_drvstopf  ('DRIVER_CLOCK_ADVANCE',cplrun=.true.)

      !----------------------------------------------------------
      ! OCN/ICE PREP
      ! Map for ice prep and atmocn flux
      !----------------------------------------------------------

      if (iamin_CPLID .and. (ice_present .or. ocn_present)) then

         call t_drvstartf('DRIVER_OCNPREP', cplrun=.true., &
                          barrier=mpicom_CPLID)

         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

         call t_drvstartf('driver_ocnprep_atm2ocn', barrier=mpicom_CPLID)

         do atm_inst_idx = 1, num_inst_atm
            call map_atm2ocn_mct(cdata_ax, a2x_ax(atm_inst_idx), cdata_ox, &
                                 a2x_ox(atm_inst_idx), &
                                 fluxlist=seq_flds_a2x_fluxes, &
                                 statelist=seq_flds_a2x_states)
         end do

         call t_drvstopf('driver_ocnprep_atm2ocn')

         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

         call t_drvstopf('DRIVER_OCNPREP', cplrun=.true.)
      end if

      !----------------------------------------------------------
      ! OCN SETUP
      !----------------------------------------------------------

      if (ocn_present .and. ocnrun_alarm) then

         !----------------------------------------------------
         ! "startup" wait
         !----------------------------------------------------

         if (iamin_CPLOCNID(1) .and. cpl2ocn_first) then

            ! want to know the time the ocean pes waited for the cpl pes
            !   at the first ocnrun_alarm, min ocean wait is wait time
            ! do not use t_barrierf here since it can be "off", use mpi_barrier

            if (iamin_OCNID(1)) call t_drvstartf('DRIVER_C2O_INITWAIT')

            call mpi_barrier(mpicom_CPLOCNID(1),ierr)

            if (iamin_OCNID(1)) call t_drvstopf('DRIVER_C2O_INITWAIT')

            cpl2ocn_first = .false.
         endif

         !----------------------------------------------------
         ! ocn prep
         !----------------------------------------------------

         if (iamin_CPLID .and. ocn_prognostic) then
            call t_drvstartf('DRIVER_OCNPREP', cplrun=.true., &
                             barrier=mpicom_CPLID)

            if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

            call t_drvstartf('driver_ocnprep_avg', barrier=mpicom_CPLID)

            ! temporary formation of average
!           call mct_accum_average(x2oacc_ox)

            !!!!! HUH???  ISN'T acc_cnt ZERO (OR JUST NOISE) AT THIS POINT??

            x2oacc_ox%data%rAttr = x2oacc_ox%data%rAttr / (acc_cnt * 1.0_r8)

            acc_cnt = 0

            call t_drvstopf('driver_ocnprep_avg')

            if (info_debug > 1) then
               call t_drvstartf('driver_ocnprep_diagav', barrier=mpicom_CPLID)
               call seq_diag_avect_mct(cdata_ox, x2oacc_ox%data, 'send ocn')
               call t_drvstopf('driver_ocnprep_diagav')
            endif

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

            call t_drvstopf('DRIVER_OCNPREP', cplrun=.true.)
         endif

         !----------------------------------------------------
         ! cpl -> ocn
         !----------------------------------------------------

         if (iamin_CPLOCNID(1) .and. ocn_prognostic) then
            call t_drvstartf('DRIVER_C2O', barrier=mpicom_CPLOCNID(1))
            call t_drvstartf('driver_c2o_ocnx2ocno', barrier=mpicom_CPLOCNID(1))
            call map_ocnx2ocno_mct( cdata_ox, x2oacc_ox%data, cdata_oo, x2o_oo)
            call t_drvstopf  ('driver_c2o_ocnx2ocno')
            call t_drvstartf ('driver_c2o_infoexch',barrier=mpicom_CPLOCNID(1))
            call seq_infodata_exchange(infodata,CPLOCNID_list(1),'cpl2ocn_run')
            call t_drvstopf  ('driver_c2o_infoexch')
            call t_drvstopf  ('DRIVER_C2O')
         endif

      endif

      !----------------------------------------------------------
      ! LND SETUP
      !----------------------------------------------------------

      if (lnd_present .and. lndrun_alarm) then

         !----------------------------------------------------
         ! lnd prep
         !----------------------------------------------------

         if (iamin_CPLID .and. lnd_prognostic) then
            call t_drvstartf ('DRIVER_LNDPREP',cplrun=.true.,barrier=mpicom_CPLID)

            if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

            call t_drvstartf ('driver_lndprep_atm2lnd',barrier=mpicom_CPLID)

            do atm_inst_idx = 1, num_inst_atm
               call map_atm2lnd_mct(cdata_ax, a2x_ax(atm_inst_idx), cdata_lx, &
                                    a2x_lx(atm_inst_idx))
            end do       
            call t_drvstopf  ('driver_lndprep_atm2lnd')

            call t_drvstartf ('driver_lndprep_mrgx2l',barrier=mpicom_CPLID)

            do lnd_inst_idx = 1, num_inst_lnd
               if (iamin_CPLLNDID(lnd_inst_idx)) then
                  call mrg_x2l_run_mct(lnd_inst_idx, cdata_lx, &
                                       a2x_lx, x2l_lx(lnd_inst_idx))
               end if
            end do

            call t_drvstopf  ('driver_lndprep_mrgx2l')

            if (info_debug > 1) then
               call t_drvstartf ('driver_lndprep_diagav',barrier=mpicom_CPLID)
               do lnd_inst_idx = 1, num_inst_lnd
                  call get_lnd_name(inst_name_string=inst_name, &
                                    inst_index=lnd_inst_idx)
                  call seq_diag_avect_mct(cdata_ix, x2l_lx(lnd_inst_idx), &
                                          'send ' // trim(inst_name))
               end do
               call t_drvstopf  ('driver_lndprep_diagav')
            endif
            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
            call t_drvstopf  ('DRIVER_LNDPREP',cplrun=.true.)
         endif

         !----------------------------------------------------
         ! cpl -> lnd
         !----------------------------------------------------
         if (lnd_prognostic) then
          do lnd_inst_idx = 1, num_inst_lnd
           if (iamin_CPLLNDID(lnd_inst_idx)) then
            call t_drvstartf ('DRIVER_C2L',barrier=mpicom_CPLLNDID(lnd_inst_idx))
            call t_drvstartf ('driver_c2l_lndx2lndl',barrier=mpicom_CPLLNDID(lnd_inst_idx))
            call map_lndx2lndl_mct( cdata_lx, x2l_lx(lnd_inst_idx),&
                        cdata_ll(lnd_inst_idx), x2l_ll(lnd_inst_idx))
            call t_drvstopf  ('driver_c2l_lndx2lndl')
            call t_drvstartf ('driver_c2l_infoexch',barrier=mpicom_CPLLNDID(lnd_inst_idx))
            call seq_infodata_exchange(infodata,CPLLNDID_list(lnd_inst_idx),'cpl2lnd_run')
            call t_drvstopf  ('driver_c2l_infoexch')
            call t_drvstopf  ('DRIVER_C2L')
           end if
          end do
         endif
      endif

      !----------------------------------------------------------
      ! ICE SETUP
      ! Note that for atm->ice mapping below will leverage the assumption that the
      ! ice and ocn are on the same grid and that mapping of atm to ocean is
      ! done already for use by atmocn flux and ice model prep
      !----------------------------------------------------------

      if (ice_present .and. icerun_alarm) then

         !----------------------------------------------------
         ! ice prep
         !----------------------------------------------------

         if (iamin_CPLID .and. ice_prognostic) then
            call t_drvstartf('DRIVER_ICEPREP', cplrun=.true., &
                             barrier=mpicom_CPLID)

            if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

            call t_drvstartf('driver_iceprep_ocn2ice',barrier=mpicom_CPLID)

            call map_ocn2ice_mct(cdata_ox, o2x_ox, cdata_ix, o2x_ix)

            call t_drvstopf('driver_iceprep_ocn2ice')

            call t_drvstartf ('driver_iceprep_atm2ice', barrier=mpicom_CPLID)

            do atm_inst_idx = 1, num_inst_atm
               call map_ocn2ice_mct(cdata_ox, a2x_ox(atm_inst_idx), cdata_ix, &
                                    a2x_ix(atm_inst_idx))
            end do
!tcx fails            call map_atm2ice_mct( cdata_ax, a2x_ax, cdata_ix, a2x_ix )

            call t_drvstopf('driver_iceprep_atm2ice')

            call t_drvstartf('driver_iceprep_mrgx2i', barrier=mpicom_CPLID)

            do ice_inst_idx = 1, num_inst_ice
               if (iamin_CPLICEID(ice_inst_idx)) then
                  call mrg_x2i_run_mct(ice_inst_idx, cdata_ix, a2x_ix, &
                                       o2x_ix, x2i_ix(ice_inst_idx))
               end if
            end do

            call t_drvstopf  ('driver_iceprep_mrgx2i')

            if (info_debug > 1) then
               call t_drvstartf('driver_iceprep_diagav', barrier=mpicom_CPLID)
               do ice_inst_idx = 1, num_inst_ice
                  call get_ice_name(inst_name_string=inst_name, &
                                    inst_index=ice_inst_idx)
                  call seq_diag_avect_mct(cdata_ix, x2i_ix(ice_inst_idx), &
                                          'send ' // trim(inst_name))
               end do
               call t_drvstopf('driver_iceprep_diagav')
            end if

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
            call t_drvstopf  ('DRIVER_ICEPREP', cplrun=.true.)
         end if

         !----------------------------------------------------
         ! cpl -> ice
         !----------------------------------------------------

         if (ice_prognostic) then
            do ice_inst_idx = 1, num_inst_ice
               if (iamin_CPLICEID(ice_inst_idx)) then
                  call t_drvstartf('DRIVER_C2I', &
                                   barrier=mpicom_CPLICEID(ice_inst_idx))
                  call t_drvstartf('driver_c2i_icex2icei', &
                                   barrier=mpicom_CPLICEID(ice_inst_idx))

                  call map_icex2icei_mct(cdata_ix, x2i_ix(ice_inst_idx), &
                                         cdata_ii(ice_inst_idx), &
                                         x2i_ii(ice_inst_idx))

                  call t_drvstopf('driver_c2i_icex2icei')

                  call t_drvstartf('driver_c2i_infoexch', &
                                   barrier=mpicom_CPLICEID(ice_inst_idx))

                  call seq_infodata_exchange(infodata, &
                                             CPLICEID_list(ice_inst_idx), &
                                             'cpl2ice_run')

                  call t_drvstopf('driver_c2i_infoexch')
                  call t_drvstopf('DRIVER_C2I')
               end if
            end do
         end if
      end if

      !----------------------------------------------------------
      ! Run Ocn Model
      !----------------------------------------------------------

      if (ocn_present .and. ocnrun_alarm .and. iamin_OCNID(1)) then
         call t_drvstartf ('DRIVER_OCN_RUN',barrier=mpicom_OCNID(1))
         call mct_avect_vecmult(x2o_oo,drv2mdl_oo,seq_flds_x2o_fluxes)
         if (drv_threading) call seq_comm_setnthreads(nthreads_OCNID)
         call ocn_run_mct( EClock_o, cdata_oo, x2o_oo, o2x_oo)
         call mct_avect_vecmult(o2x_oo,mdl2drv_oo,seq_flds_o2x_fluxes)
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
         call t_drvstopf  ('DRIVER_OCN_RUN')
      endif

      !----------------------------------------------------------
      ! Run Ice Model
      !----------------------------------------------------------

      if (ice_present .and. icerun_alarm) then
         do ice_inst_idx = 1, num_inst_ice
            if (iamin_ICEID(ice_inst_idx)) then
               call t_drvstartf ('DRIVER_ICE_RUN', &
                                 barrier=mpicom_ICEID(ice_inst_idx))

               call mct_avect_vecmult(x2i_ii(ice_inst_idx), &
                                      area_correct_ii(ice_inst_idx)%drv2mdl, &
                                      seq_flds_x2i_fluxes)

               if (drv_threading) call seq_comm_setnthreads(nthreads_ICEID)

               call ice_run_mct(EClock_i, cdata_ii(ice_inst_idx), &
                                x2i_ii(ice_inst_idx), i2x_ii(ice_inst_idx))

               call mct_avect_vecmult(i2x_ii(ice_inst_idx), &
                                      area_correct_ii(ice_inst_idx)%mdl2drv, &
                                      seq_flds_i2x_fluxes)

               if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

               call t_drvstopf  ('DRIVER_ICE_RUN')
            end if
         end do
      end if

      !----------------------------------------------------------
      ! Run Land Model
      !----------------------------------------------------------

      if (lnd_present .and. lndrun_alarm) then
        do lnd_inst_idx = 1, num_inst_lnd
           if (iamin_LNDID(lnd_inst_idx)) then
  	       call t_drvstartf ('DRIVER_LND_RUN',  &
                                  barrier=mpicom_LNDID(lnd_inst_idx))
               call mct_avect_vecmult(x2l_ll(lnd_inst_idx),   &
                           area_correct_ll(lnd_inst_idx)%drv2mdl, &
                           seq_flds_x2l_fluxes)
               if (drv_threading) call seq_comm_setnthreads(nthreads_LNDID)

               call lnd_run_mct( EClock_l, cdata_ll(lnd_inst_idx),  &
                                x2l_ll(lnd_inst_idx), l2x_ll(lnd_inst_idx), &
                                cdata_rr(lnd_inst_idx),  r2x_rr(lnd_inst_idx))
               call mct_avect_vecmult(l2x_ll(lnd_inst_idx), &
                              area_correct_ll(lnd_inst_idx)%mdl2drv, &
                              seq_flds_l2x_fluxes)
               if (rof_present) then
                   call mct_avect_vecmult(r2x_rr(lnd_inst_idx), &
                              area_correct_rr(lnd_inst_idx)%mdl2drv, &
                              seq_flds_r2x_fluxes)
               endif
               if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
               call t_drvstopf  ('DRIVER_LND_RUN')
            end if
         end do
      endif

      !----------------------------------------------------------
      ! ocn -> cpl, tight coupling (sequential type mode)
      !----------------------------------------------------------

      if (ocean_tight_coupling) then
      if (ocn_present .and. ocnnext_alarm) then
         if (iamin_CPLOCNID(1)) then
            call t_drvstartf ('DRIVER_O2C',barrier=mpicom_CPLOCNID(1))
            call t_drvstartf ('driver_o2c_ocno2ocnx',barrier=mpicom_CPLOCNID(1))
            call map_ocno2ocnx_mct( cdata_oo, o2x_oo, cdata_ox, o2x_ox)
            call t_drvstopf  ('driver_o2c_ocno2ocnx')
            call t_drvstartf ('driver_o2c_infoexch',barrier=mpicom_CPLOCNID(1))
            call seq_infodata_exchange(infodata,CPLOCNID_list(1),'ocn2cpl_run')
            call t_drvstopf  ('driver_o2c_infoexch')
            call t_drvstopf  ('DRIVER_O2C')
         endif
         if (iamin_CPLID) then
            call t_drvstartf  ('DRIVER_OCNPOST',cplrun=.true.,barrier=mpicom_CPLID)
            if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
            if (info_debug > 1) then
               call t_drvstartf ('driver_ocnpost_diagav',barrier=mpicom_CPLID)
               call seq_diag_avect_mct(cdata_ox,o2x_ox,'recv ocn')
               call t_drvstopf  ('driver_ocnpost_diagav')
            endif
            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
            call t_drvstopf  ('DRIVER_OCNPOST',cplrun=.true.)
         endif
      endif
      endif

      !----------------------------------------------------------
      ! OCN PREP
      !----------------------------------------------------------

      if (ocn_present .and. iamin_CPLID) then
         call t_drvstartf ('DRIVER_ATMOCNP',cplrun=.true.,barrier=mpicom_CPLID)

         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

         if (ocn_prognostic) then

            ! Map ice to ocn
            if (ice_present) then
               call t_drvstartf('driver_atmocnp_ice2ocn', barrier=mpicom_CPLID)

               do ice_inst_idx = 1, num_inst_ice
                  call map_ice2ocn_mct(cdata_ix, i2x_ix(ice_inst_idx), &
                                       cdata_ox, i2x_ox(ice_inst_idx))
               end do

               call t_drvstopf('driver_atmocnp_ice2ocn')
            end if

            ! this should come before the lnd->cpl data movement for proper lagging
            if (rof_present .and. ocnrof_prognostic) then
               ! Map runoff to ocn
               call t_drvstartf ('driver_atmocnp_rof2ocn',barrier=mpicom_CPLID)
               do lnd_inst_idx=1, num_inst_lnd
                  call map_rof2ocn_mct( cdata_rx, r2x_rx(lnd_inst_idx), &
                                        cdata_ox, r2x_ox(lnd_inst_idx) )
               end do
               call t_drvstopf  ('driver_atmocnp_rof2ocn')
            endif

            ! Merge ocn inputs
            call t_drvstartf ('driver_atmocnp_mrgx2o',barrier=mpicom_CPLID)

            do ocn_inst_idx = 1, num_inst_ocn
            
               if (iamin_CPLOCNID(ocn_inst_idx)) then
! CMB hacked heavily will not work for multiple ocn
                  call mrg_x2o_run_mct(ocn_inst_idx, cdata_ox, a2x_ox, &
                                       i2x_ox, r2x_ox, xao_ox, &
                                       x2o_ox,fractions_ix)
               end if
            enddo

            call t_drvstopf  ('driver_atmocnp_mrgx2o')

            ! Accumulate ocn inputs
            ! Form partial sum of tavg ocn inputs (virtual "send" to ocn)
            call t_drvstartf ('driver_atmocnp_accum',barrier=mpicom_CPLID)
!     !         call mct_accum_accumulate(x2o_ox, x2oacc_ox)
            if (acc_cnt == 0) then
               x2oacc_ox%data%rAttr = x2o_ox%rAttr
            else
               x2oacc_ox%data%rAttr = x2oacc_ox%data%rAttr + x2o_ox%rAttr
            endif
            acc_cnt = acc_cnt + 1
            call t_drvstopf  ('driver_atmocnp_accum')
         endif

         ! Compute atm/ocn fluxes (virtual "recv" from ocn)

         call t_drvstartf('driver_atmocnp_flux', barrier=mpicom_CPLID)

!CMB why is this done twice? what happens with fractions - there are no fractions in this routine
         do atm_inst_idx = 1, num_inst_atm
            call seq_flux_atmocn_mct(cdata_ox, a2x_ox(atm_inst_idx), &
                                     o2x_ox, xao_ox(atm_inst_idx))
         end do

         call t_drvstopf('driver_atmocnp_flux')

         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

         call t_drvstopf('DRIVER_ATMOCNP', cplrun=.true.)
      endif

      !----------------------------------------------------------
      ! lnd -> cpl
      !----------------------------------------------------------

      if (lnd_present .and. lndrun_alarm) then
         do lnd_inst_idx = 1, num_inst_lnd  
            if (iamin_CPLLNDID(lnd_inst_idx)) then
              call t_drvstartf('DRIVER_L2C',barrier=mpicom_CPLLNDID(lnd_inst_idx))
              call t_drvstartf('driver_l2c_lndl2lndx',barrier=mpicom_CPLLNDID(lnd_inst_idx))
              call map_lndl2lndx_mct( cdata_ll(lnd_inst_idx), &
                           l2x_ll(lnd_inst_idx), cdata_lx, l2x_lx(lnd_inst_idx))
              call t_drvstopf  ('driver_l2c_lndl2lndx')
              if (rof_present) then
                call t_drvstartf ('driver_l2c_rofr2rofx',barrier=mpicom_CPLLNDID(lnd_inst_idx))
                call map_rofr2rofx_mct( cdata_rr(lnd_inst_idx), &
                    r2x_rr(lnd_inst_idx), cdata_rx, r2x_rx(lnd_inst_idx))
                call t_drvstopf  ('driver_l2c_rofr2rofx')
              endif
              call t_drvstartf ('driver_l2c_infoexch',barrier=mpicom_CPLLNDID(lnd_inst_idx))
              call seq_infodata_exchange(infodata,CPLLNDID_list(lnd_inst_idx),'lnd2cpl_run')
              call t_drvstopf  ('driver_l2c_infoexch')
              call t_drvstopf  ('DRIVER_L2C')
            endif

            if (iamin_CPLID) then
              call t_drvstartf  ('DRIVER_LNDPOST',cplrun=.true.,barrier=mpicom_CPLID)
              if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
              if (info_debug > 1) then
                call t_drvstartf ('driver_lndpost_diagav',barrier=mpicom_CPLID)

                call get_lnd_name(inst_name_string=inst_name, &
                                    inst_index=lnd_inst_idx)
                call seq_diag_avect_mct(cdata_lx,l2x_lx(lnd_inst_idx), &
                                           'recv ' // trim(inst_name))
                if (rof_present) then
                   call seq_diag_avect_mct(cdata_rx,r2x_rx(lnd_inst_idx), &
                                           'recv ' // trim(inst_name))
                endif
                call t_drvstopf  ('driver_lndpost_diagav')
              endif
              if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
              call t_drvstopf  ('DRIVER_LNDPOST',cplrun=.true.)
            endif
        enddo
      endif   ! run alarm, lnd_present

      !----------------------------------------------------------
      ! budget with old fractions
      !----------------------------------------------------------

#if (defined NEW_BUDGET)
      if (iamin_CPLID .and. do_budgets) then
         call t_drvstartf ('DRIVER_BUDGET1',cplrun=.true.,budget=.true.,barrier=mpicom_CPLID)
         do lnd_inst_idx = 1, num_inst_lnd  
           if (lnd_present) then
              call seq_diag_lnd_mct(dom_lx, fractions_lx(lnd_inst_idx), &
                     l2x_l=l2x_lx(lnd_inst_idx), x2l_l=x2l_lx(lnd_inst_idx))
           endif
           if (rof_present) then
              call seq_diag_rtm_mct(dom_rx, r2x_r=r2x_rx(lnd_inst_idx))
           endif
         end do

         if (ocn_present) then
            do atm_inst_idx = 1, num_inst_atm
               call seq_diag_ocn_mct(dom_ox, fractions_ix(atm_inst_idx), o2x_o=o2x_ox, &
                                     x2o_o=x2o_ox, &
                                     xao_o=xao_ox(atm_inst_idx))
            end do
         end if

         if (ice_present) then
            do ice_inst_idx = 1, num_inst_ice
               call seq_diag_ice_mct(dom_ix, fractions_ix(ice_inst_idx), &
                                     x2i_i=x2i_ix(ice_inst_idx))
            end do
         end if

         call t_drvstopf  ('DRIVER_BUDGET1',cplrun=.true.,budget=.true.)
      endif
#endif

      !----------------------------------------------------------
      ! ice -> cpl
      !----------------------------------------------------------

      if (ice_present .and. icerun_alarm) then
         do ice_inst_idx = 1, num_inst_ice
            if (iamin_CPLICEID(ice_inst_idx)) then
               call t_drvstartf('DRIVER_I2C', &
                                 barrier=mpicom_CPLICEID(ice_inst_idx))
               call t_drvstartf('driver_i2c_icei2icex', &
                                barrier=mpicom_CPLICEID(ice_inst_idx))

               call map_icei2icex_mct(cdata_ii(ice_inst_idx), &
                                      i2x_ii(ice_inst_idx), cdata_ix, &
                                      i2x_ix(ice_inst_idx))

               call t_drvstopf('driver_i2c_icei2icex')

               call t_drvstartf('driver_i2c_infoexch', &
                                barrier=mpicom_CPLICEID(ice_inst_idx))

               call seq_infodata_exchange(infodata, &
                                          CPLICEID_list(ice_inst_idx), &
                                          'ice2cpl_run')

               call t_drvstopf('driver_i2c_infoexch')
               call t_drvstopf('DRIVER_I2C')
            end if

            if (iamin_CPLID) then
               call t_drvstartf('DRIVER_ICEPOST', cplrun=.true., &
                                barrier=mpicom_CPLID)
               if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

               if (info_debug > 1) then
                  call t_drvstartf ('driver_icepost_diagav', &
                                    barrier=mpicom_CPLID)

                  call get_ice_name(inst_name_string=inst_name, &
                                    inst_index=ice_inst_idx)
                  call seq_diag_avect_mct(cdata_ix, i2x_ix(ice_inst_idx), &
                                          'recv ' // trim(inst_name))

                  call t_drvstopf  ('driver_icepost_diagav')
               end if

               if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

               call t_drvstopf  ('DRIVER_ICEPOST',cplrun=.true.)
            end if
         end do
      end if   ! run alarm, ice_present

      !----------------------------------------------------------
      ! Update fractions based on new ice fractions
      !----------------------------------------------------------

      if (iamin_CPLID) then
         call t_drvstartf ('DRIVER_FRACSET',cplrun=.true.,barrier=mpicom_CPLID)

         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

         call t_drvstartf ('driver_fracset_fracset',barrier=mpicom_CPLID)

         call seq_frac_set(i2x_ix, cdata_ax, cdata_ix, cdata_lx, cdata_ox, &
                           atm_present, ice_present, ocn_present, lnd_present)

         call t_drvstopf  ('driver_fracset_fracset')

         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

         call t_drvstopf  ('DRIVER_FRACSET',cplrun=.true.)
      end if

      !----------------------------------------------------------
      ! ATM SETUP
      !----------------------------------------------------------

      if (atm_present .and. atmrun_alarm) then

         !----------------------------------------------------------
         ! atm prep
         !----------------------------------------------------------

         if (iamin_CPLID .and. atm_prognostic) then
            call t_drvstartf ('DRIVER_ATMPREP',cplrun=.true.,barrier=mpicom_CPLID)
            if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
            if (ocn_present) then
               call t_drvstartf ('driver_atmprep_ocn2atm1',barrier=mpicom_CPLID)
               ! Note that SST is mapped differently in the ocn2atm routine (as is done in cpl6)

               if (ice_present) then
                 do ice_inst_idx = 1, num_inst_ice
!CMB this will fail if num_inst_ice > num_inst_atm
                     call map_ocn2atm_mct( cdata_ox, o2x_ox, cdata_ax, o2x_ax(ice_inst_idx), &
                                  fractions_o=fractions_ix(ice_inst_idx), &
                                  fractions_a=fractions_ax(ice_inst_idx), &
                                  fluxlist=seq_flds_o2x_fluxes, &
                                  statelist=seq_flds_o2x_states)

                  end do

               else
! CMB this may be broken now, what about o2x_ax?
                 call map_ocn2atm_mct(cdata_ox, o2x_ox, cdata_ax, o2x_ax(1), &
                                    fractions_o=fractions_ix(1), &
                                    fractions_a=fractions_ax(1), &
                                    fluxlist=seq_flds_o2x_fluxes, &
                                    statelist=seq_flds_o2x_states)
	       end if

               call t_drvstopf  ('driver_atmprep_ocn2atm1')
               call t_drvstartf ('driver_atmprep_ocn2atm2',barrier=mpicom_CPLID)
               do atm_inst_idx = 1, num_inst_atm
	         if (ice_present .and. (num_inst_ice == num_inst_atm)) then

                     call map_ocn2atm_mct(cdata_ox, xao_ox(atm_inst_idx), &
                                       cdata_ax, xao_ax(atm_inst_idx), &
                                       fractions_o=fractions_ix(atm_inst_idx), &
                                       fractions_a=fractions_ax(atm_inst_idx), &
                                       fluxlist=seq_flds_xao_fluxes, &
                                       statelist=seq_flds_xao_states)
                 else

                    call map_ocn2atm_mct(cdata_ox, xao_ox(atm_inst_idx), &
                                       cdata_ax, xao_ax(atm_inst_idx), &
                                       fractions_o=fractions_ix(1), &
                                       fractions_a=fractions_ax(1), &
                                       fluxlist=seq_flds_xao_fluxes, &
                                       statelist=seq_flds_xao_states)
                  end if
               end do

               call t_drvstopf  ('driver_atmprep_ocn2atm2')
            endif

            if (ice_present) then
               call t_drvstartf ('driver_atmprep_ice2atm',barrier=mpicom_CPLID)

               do ice_inst_idx = 1, num_inst_ice
!CMB this will die if num_inst_ice > num_inst_atm, but that would be weird anyway
                  call map_ice2atm_mct(cdata_ix, i2x_ix(ice_inst_idx), &
                                       cdata_ax, i2x_ax(ice_inst_idx), &
                                       fractions_i=fractions_ix(ice_inst_idx), &
                                       fractions_a=fractions_ax(ice_inst_idx), &
                                       fluxlist=seq_flds_i2x_fluxes, &
                                       statelist=seq_flds_i2x_states)
               end do

               call t_drvstopf  ('driver_atmprep_ice2atm')
            end if

            if (lnd_present) then
               call t_drvstartf ('driver_atmprep_lnd2atm',barrier=mpicom_CPLID)
	       do lnd_inst_idx = 1, num_inst_lnd
                 call map_lnd2atm_mct(cdata_lx, l2x_lx(lnd_inst_idx), &
                                  cdata_ax, l2x_ax(lnd_inst_idx) )
	       end do

               call t_drvstopf  ('driver_atmprep_lnd2atm')

            endif
            call t_drvstartf ('driver_atmprep_mrgx2a',barrier=mpicom_CPLID)

!CMB this looks like the place where all the fluxes and state vars are summed together
! before the cpl sends the bundle to the atm

            do atm_inst_idx = 1, num_inst_atm
               call mrg_x2a_run_mct(atm_inst_idx, cdata_ax, l2x_ax, &
                                    o2x_ax, xao_ax(atm_inst_idx), i2x_ax, &
                                    fractions_ax(atm_inst_idx), &
                                    x2a_ax(atm_inst_idx))
            end do
!CMB           call shr_sys_abort()
            call t_drvstopf  ('driver_atmprep_mrgx2a')

            if (info_debug > 1) then
               call t_drvstartf('driver_atmprep_diagav', barrier=mpicom_CPLID)

               do atm_inst_idx = 1, num_inst_atm
                  call get_atm_name(inst_name_string=inst_name, &
                                    inst_index=atm_inst_idx)
                  call seq_diag_avect_mct(cdata_ax, x2a_ax(atm_inst_idx), &
                                          'send ' // trim(inst_name))
               end do

               call t_drvstopf  ('driver_atmprep_diagav')
            end if

            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

            call t_drvstopf  ('DRIVER_ATMPREP',cplrun=.true.)
         end if

         !----------------------------------------------------------
         ! cpl -> atm
         !----------------------------------------------------------

         if (atm_prognostic) then
            do atm_inst_idx = 1, num_inst_atm
               if (iamin_CPLATMID(atm_inst_idx)) then
                  call t_drvstartf('DRIVER_C2A', &
                       barrier=mpicom_CPLATMID(atm_inst_idx))
                  call t_drvstartf('driver_c2a_atmx2atma', &
                                   barrier=mpicom_CPLATMID(atm_inst_idx))

                  call map_atmx2atma_mct(cdata_ax, x2a_ax(atm_inst_idx), &
                                         cdata_aa(atm_inst_idx), &
                                         x2a_aa(atm_inst_idx))

                  call t_drvstopf('driver_c2a_atmx2atma')

                  call t_drvstartf('driver_c2a_infoexch', &
                                   barrier=mpicom_CPLATMID(atm_inst_idx))

                  call seq_infodata_exchange(infodata, &
                                             CPLATMID_list(atm_inst_idx), &
                                             'cpl2atm_run')

                  call t_drvstopf('driver_c2a_infoexch')
                  call t_drvstopf('DRIVER_C2A')
               end if
            end do
         end if
      end if  !! atmrun_alarm

      !----------------------------------------------------------
      ! RUN atm model
      !----------------------------------------------------------

!      
      if (atm_present .and. atmrun_alarm) then
         do atm_inst_idx = 1, num_inst_atm
            if (atm_inst_idx .eq. num_inst_atm ) then
                mmie = .true. ! this instance is differenct from CAM
!                write(logunit,F00) 'mmie - true - Multi-Model on'
!                call shr_sys_flush(logunit)
            else
                mmie = .false.
            endif
            if (iamin_ATMID(atm_inst_idx)) then
               call t_drvstartf('DRIVER_ATM_RUN',&
                    barrier=mpicom_ATMID(atm_inst_idx))

               call mct_avect_vecmult(x2a_aa(atm_inst_idx), &
                                      area_correct_aa(atm_inst_idx)%drv2mdl, &
                                      seq_flds_x2a_fluxes)

               if (drv_threading) call seq_comm_setnthreads(nthreads_ATMID)

               call atm_run_mct(EClock_a, cdata_aa(atm_inst_idx), &
                                x2a_aa(atm_inst_idx), a2x_aa(atm_inst_idx))

!  BPK: Multi-Model IE here. Keep atm_run_mct call, but over_write a2x_aa data
!  and x2a provides boundary conditions for imported AGCM
               if (mmie) then
                 call mpi_barrier(mpicom_ATMID(atm_inst_idx),ierr)     
                 call mct_aVect_gather(a2x_aa(atm_inst_idx), &
                    a2x_gg(atm_inst_idx),gsMap_aa(atm_inst_idx), &
                    0,mpicom_ATMID(atm_inst_idx)) !gather to initialize
                                                  !a2x_gg with a2x_aa data
                 call mct_aVect_gather(x2a_aa(atm_inst_idx), &
                    x2a_gg(atm_inst_idx),gsMap_aa(atm_inst_idx), &
                    0,mpicom_ATMID(atm_inst_idx)) ! gather x2a_aa for
                                                  ! sending to remote agcm

!BPK: a2x_gg and x2a_gg have all (global) data on root pe for mmie_import

                 if (iamroot_ATMID(atm_inst_idx)) then
!nperlin 28Feb14
!                    print*,'In seq_ccsm_drv.F90, num_inst_atm = ', num_inst_atm
!                    print*,'In seq_ccsm_drv.F90, atm_inst_idx = ', atm_inst_idx
!                    print*,'In seq_ccsm_drv.F90, mmie         = ', mmie
!                    print*,'In seq_ccsm_drv.F90, iamroot_ATMID(atm_inst_idx) = ',  &
!                                     iamroot_ATMID(atm_inst_idx)
!                    print*,'In seq_ccsm_drv.F90, do not call mmie_importAGCM for now'
                
!                   call mmie_importAGCM(a2x_gg(atm_inst_idx), &
!                        x2a_gg(atm_inst_idx)) ! put remote agcm in a2x_gg
!                                              ! this over writes a2x_gg
!                                              ! x2a_gg is data to be sent to
!                                              ! remote agcm
                 endif 
                 call mpi_barrier(mpicom_ATMID(atm_inst_idx),ierr)     

!                 call mct_aVect_scatter(a2x_gg(atm_inst_idx), &
!                       a2x_ll(atm_inst_idx),gsMap_aa(atm_inst_idx), &
!                       0,mpicom_ATMID(atm_inst_idx))! scatter a2x_gg

!                 call mct_aVect_copy(a2x_ll(atm_inst_idx), &
!                                      a2x_aa(atm_inst_idx))

!                 call mct_aVect_clean(a2x_ll(atm_inst_idx))
!                 if (iamroot_ATMID(atm_inst_idx))then
!                   call mct_aVect_clean(a2x_gg(atm_inst_idx))
!                 endif
               endif

               call mct_avect_vecmult(a2x_aa(atm_inst_idx), &
                                      area_correct_aa(atm_inst_idx)%mdl2drv, &
                                      seq_flds_a2x_fluxes)

               if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

               call t_drvstopf('DRIVER_ATM_RUN')
            end if
         end do
      end if  !! atmrun_alarm

      !----------------------------------------------------------
      ! atm -> cpl
      !----------------------------------------------------------

      if (atm_present .and. atmrun_alarm) then
         do atm_inst_idx = 1, num_inst_atm
            if (iamin_CPLATMID(atm_inst_idx)) then
               call t_drvstartf('DRIVER_A2C', &
                                 barrier=mpicom_CPLATMID(atm_inst_idx))
               call t_drvstartf('driver_a2c_atma2atmx', &
                                barrier=mpicom_CPLATMID(atm_inst_idx))

               call map_atma2atmx_mct(cdata_aa(atm_inst_idx), &
                                      a2x_aa(atm_inst_idx), cdata_ax, &
                                      a2x_ax(atm_inst_idx))

               call t_drvstopf('driver_a2c_atma2atmx')
               call t_drvstartf('driver_a2c_infoexch', &
                                barrier=mpicom_CPLATMID(atm_inst_idx))

               call seq_infodata_exchange(infodata, &
                                          CPLATMID_list(atm_inst_idx), &
                                          'atm2cpl_run')

               call t_drvstopf  ('driver_a2c_infoexch')
               call t_drvstopf  ('DRIVER_A2C')
            end if

            if (iamin_CPLID) then
               call t_drvstartf ('DRIVER_ATMPOST', cplrun=.true., &
                                 barrier=mpicom_CPLID)

               if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

               if (info_debug > 1) then
                  call t_drvstartf ('driver_atmpost_diagav', &
                                    barrier=mpicom_CPLID)

                  call get_atm_name(inst_name_string=inst_name, &
                                    inst_index=atm_inst_idx)
                  call seq_diag_avect_mct(cdata_ax, a2x_ax(atm_inst_idx), &
                                          'recv ' // trim(inst_name))

                  call t_drvstopf  ('driver_atmpost_diagav')
               end if

               if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)

               call t_drvstopf  ('DRIVER_ATMPOST',cplrun=.true.)
            end if
         end do
      end if  !! atmrun_alarm

      !----------------------------------------------------------
      ! budget with new fractions
      !----------------------------------------------------------

#if (defined NEW_BUDGET)
      if (iamin_CPLID .and. do_budgets) then
         call t_drvstartf ('DRIVER_BUDGET2',cplrun=.true.,budget=.true.,barrier=mpicom_CPLID)

         do atm_inst_idx = 1, num_inst_atm
            call seq_diag_atm_mct(dom_ax, fractions_ax(atm_inst_idx), &
                                  a2x_a=a2x_ax(atm_inst_idx), &
                                  x2a_a=x2a_ax(atm_inst_idx))
         end do

         do ice_inst_idx = 1, num_inst_ice
            call seq_diag_ice_mct(dom_ix, fractions_ix(ice_inst_idx), &
                                  i2x_i=i2x_ix(ice_inst_idx))
         end do

         call t_drvstopf  ('DRIVER_BUDGET2',cplrun=.true.,budget=.true.)
      end if

      if (iamin_CPLID .and. do_budgets) then
         call t_drvstartf ('DRIVER_BUDGET3',cplrun=.true.,budget=.true.,barrier=mpicom_CPLID)






         call seq_diag_accum_mct()






         call t_drvstopf  ('DRIVER_BUDGET3',cplrun=.true.,budget=.true.)
      endif
      if (iamin_CPLID .and. do_budgets) then
         call t_drvstartf ('DRIVER_BUDGETF',cplrun=.true.,budget=.true.,barrier=mpicom_CPLID)
         if (.not. dead_comps) call seq_diag_print_mct(EClock_d,stop_alarm,budget_inst, &
            budget_daily, budget_month, budget_ann, budget_ltann, budget_ltend)
         call seq_diag_zero_mct(EClock=EClock_d)
         call t_drvstopf  ('DRIVER_BUDGETF',cplrun=.true.,budget=.true.)
      endif
#endif

      !----------------------------------------------------------
      ! ocn -> cpl, loose coupling (concurrent type mode)
      !----------------------------------------------------------

      if (.not.ocean_tight_coupling) then
      if (ocn_present .and. ocnnext_alarm) then
         if (iamin_CPLOCNID(1)) then
            call t_drvstartf ('DRIVER_O2C',barrier=mpicom_CPLOCNID(1))
            call t_drvstartf ('driver_o2c_ocno2ocnx',barrier=mpicom_CPLOCNID(1))
            call map_ocno2ocnx_mct( cdata_oo, o2x_oo, cdata_ox, o2x_ox)
            call t_drvstopf  ('driver_o2c_ocno2ocnx')
            call t_drvstartf ('driver_o2c_infoexch',barrier=mpicom_CPLOCNID(1))
            call seq_infodata_exchange(infodata,CPLOCNID_list(1),'ocn2cpl_run')
            call t_drvstopf  ('driver_o2c_infoexch')
            call t_drvstopf  ('DRIVER_O2C')
         endif
         if (iamin_CPLID) then
            call t_drvstartf  ('DRIVER_OCNPOST',cplrun=.true.,barrier=mpicom_CPLID)
            if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
            if (info_debug > 1) then
               call t_drvstartf ('driver_ocnpost_diagav',barrier=mpicom_CPLID)
               call seq_diag_avect_mct(cdata_ox,o2x_ox,'recv ocn')
               call t_drvstopf  ('driver_ocnpost_diagav')
            endif
            if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
            call t_drvstopf  ('DRIVER_OCNPOST',cplrun=.true.)
         endif
      endif
      endif

      !----------------------------------------------------------
      ! Save driver level restart information
      !----------------------------------------------------------

      if (restart_alarm .and. iamin_CPLID) then
         call t_drvstartf ('DRIVER_RESTART',cplrun=.true.,barrier=mpicom_CPLID)
         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

         if (iamroot_CPLID) then
            write(logunit,104) ' Write restart file at ',ymd,tod
            call shr_sys_flush(logunit)
         end if
 
         call driver_write_restart()

         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
         call t_drvstopf  ('DRIVER_RESTART',cplrun=.true.)
      end if

      !----------------------------------------------------------
      ! Write history file, only AVs on CPLID
      !----------------------------------------------------------

      if ( history_alarm .and. iamin_CPLID) then
         call t_drvstartf ('DRIVER_HISTORY',cplrun=.true.,barrier=mpicom_CPLID)
         if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
         if (iamroot_CPLID) then
            write(logunit,104) ' Write history file at ',ymd,tod
            call shr_sys_flush(logunit)
         endif
         call driver_write_history()
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
         call t_drvstopf  ('DRIVER_HISTORY',cplrun=.true.)
      endif

      ! --- End timestep clock/timing diagnostics
      call t_drvstartf ('DRIVER_TSTAMP_WRITE',cplrun=.true.)
      if (iamroot_CPLID) then
         if (tod == 0 .or. info_debug > 1) then
            call date_and_time(dstr,tstr)
            Time_estep = mpi_wtime()
            dtstep = time_estep-time_bstep
            dtstep_acc = dtstep_acc + dtstep
            dtstep_cnt = dtstep_cnt + 1
            write(logunit,101) ' tStamp_write: model date = ',ymd,tod, &
               ' wall clock = ',dstr(1:4),'-',dstr(5:6),'-',dstr(7:8),' ',&
                                tstr(1:2),':',tstr(3:4),':',tstr(5:6), &
               ' avg dt = ',dtstep_acc/dtstep_cnt,' dt = ',dtstep
            Time_bstep = mpi_wtime()
         endif
         call shr_sys_flush(logunit)
      endif
      if (tod == 0) then
         call shr_mem_getusage(msize,mrss)

         if (iamroot_CPLID) then 
            write(logunit,fmt=fmt_memuse) &
                 ' memory_write(CPLRoot): model date = ', ymd, tod, &
                 ' memory = ', msize, ' MB (highwater)    ', &
                 mrss, ' MB (usage)'
         end if

         if (ocn_present) then
            if (num_inst_ocn > 1) then
               do ocn_inst_idx = 1, num_inst_ocn
                  if (iamroot_OCNID(ocn_inst_idx)) then
                     write(logunit, fmt=fmt_memuse_inst) &
                          ' memory_write(OCNRoot.', ocn_inst_idx, &
                          '): model date = ', ymd, tod, &
                          ' memory = ', msize, ' MB (highwater)    ' , &
                          mrss, ' MB (usage)'
                  end if
               end do
            else if (iamroot_OCNID(1)) then
               write(logunit,fmt=fmt_memuse) &
                    ' memory_write(OCNRoot): model date = ', ymd, tod, &
                    ' memory = ', msize, ' MB (highwater)    ', &
                    mrss, ' MB (usage)'
            end if
         end if

         if (atm_present) then
            if (num_inst_atm > 1) then
               do atm_inst_idx = 1, num_inst_atm
                  if (iamroot_ATMID(atm_inst_idx)) then
                     write(logunit, fmt=fmt_memuse_inst) &
                          ' memory_write(ATMRoot.', atm_inst_idx, &
                          '): model date = ', ymd, tod, &
                          ' memory = ', msize, ' MB (highwater)    ' , &
                          mrss, ' MB (usage)'
                  end if
               end do
            else if (iamroot_ATMID(1)) then
               write(logunit,fmt=fmt_memuse) &
                    ' memory_write(ATMRoot): model date = ', ymd, tod, &
                    ' memory = ', msize, ' MB (highwater)    ', &
                    mrss, ' MB (usage)'
            end if
         end if

         if (lnd_present) then
            if (num_inst_lnd > 1) then
               do lnd_inst_idx = 1, num_inst_lnd
                  if (iamroot_LNDID(lnd_inst_idx)) then
                     write(logunit, fmt=fmt_memuse_inst) &
                          ' memory_write(LNDRoot.', lnd_inst_idx, &
                          '): model date = ', ymd, tod, &
                          ' memory = ', msize, ' MB (highwater)    ' , &
                          mrss, ' MB (usage)'
                  end if
               end do
            else if (iamroot_LNDID(1)) then
               write(logunit,fmt=fmt_memuse) &
                    ' memory_write(LNDRoot): model date = ', ymd, tod, &
                    ' memory = ', msize, ' MB (highwater)    ', &
                    mrss, ' MB (usage)'
            end if
         end if

         if (ice_present) then
            if (num_inst_ice > 1) then
               do ice_inst_idx = 1, num_inst_ice
                  if (iamroot_ICEID(ice_inst_idx)) then
                     write(logunit, fmt=fmt_memuse_inst) &
                          ' memory_write(ICERoot.', ice_inst_idx, &
                          '): model date = ', ymd, tod, &
                          ' memory = ', msize, ' MB (highwater)    ' , &
                          mrss, ' MB (usage)'
                  end if
               end do
            else if (iamroot_ICEID(1)) then
               write(logunit,fmt=fmt_memuse) &
                    ' memory_write(ICERoot): model date = ', ymd, tod, &
                    ' memory = ', msize, ' MB (highwater)    ', &
                    mrss, ' MB (usage)'
            end if
         end if
      end if  !! tod == 0

      call t_drvstopf  ('DRIVER_TSTAMP_WRITE',cplrun=.true.)

   end do   ! driver run loop

   call t_startf ('DRIVER_RUN_LOOP_BSTOP')

   call mpi_barrier(mpicom_GLOID,ierr)

   call t_stopf ('DRIVER_RUN_LOOP_BSTOP')
   call t_stopf  ('DRIVER_RUN_LOOP')

 101  format( A, 2i8, 12A, A, F8.2, A, F8.2 )
 102  format( A, 2i8, A, 4L3 )
 103  format( 5A )
 104  format( A, 2i8)


   call t_barrierf ('DRIVER_FINAL_BARRIER', mpicom_GLOID)
   call t_startf ('DRIVER_FINAL')

   call seq_timemgr_EClockGetData( EClock_d, stepno=endstep)
   Time_end = mpi_wtime()
   call shr_mem_getusage(msize,mrss)

   !----------------------------------------------------------
   ! Ending of basic time step loop
   !----------------------------------------------------------

   !------------------------------------------------------------------------
   ! Finalization of all models
   !------------------------------------------------------------------------

   ! TODO finalize routines need to be cleaned up

   do atm_inst_idx = 1, num_inst_atm
      if (iamin_ATMID(atm_inst_idx)) then
         if (drv_threading) call seq_comm_setnthreads(nthreads_ATMID)
         call atm_final_mct()
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if
   end do

   do lnd_inst_idx = 1, num_inst_lnd
      if (iamin_LNDID(lnd_inst_idx)) then
         if (drv_threading) call seq_comm_setnthreads(nthreads_LNDID)
         call lnd_final_mct()
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if
   end do

   do ice_inst_idx = 1, num_inst_ice
      if (iamin_ICEID(ice_inst_idx)) then
         if (drv_threading) call seq_comm_setnthreads(nthreads_ICEID)
         call ice_final_mct()
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if
   end do

   do ocn_inst_idx = 1, num_inst_ocn
      if (iamin_OCNID(ocn_inst_idx)) then
         if (drv_threading) call seq_comm_setnthreads(nthreads_OCNID)
         call ocn_final_mct()
         if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
      end if
   end do


   !------------------------------------------------------------------------
   ! End the run cleanly
   !------------------------------------------------------------------------

   call shr_mpi_min(mrss,mrss0,mpicom_GLOID,'driver mrss0')
   call shr_mpi_max(mrss,mrss1,mpicom_GLOID,'driver mrss1')
   call shr_mpi_min(msize,msize0,mpicom_GLOID,'driver msize0')
   call shr_mpi_max(msize,msize1,mpicom_GLOID,'driver msize1')
   if ( iamroot_CPLID )then
      call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod, dtime=dtime)
      write(logunit,'(//)')
      write(logunit,FormatA) subname, 'SUCCESSFUL TERMINATION OF Sequential-CCSM'
      write(logunit,FormatD) subname, '  at YMD,TOD = ',ymd,tod
      simDays = (endStep-begStep)*dtime/(24._r8*3600._r8)
      write(logunit,FormatR) subname, '# simulated days (this run) = ', simDays
      write(logunit,FormatR) subname, 'compute time (hrs)          = ', (Time_end-Time_begin)/3600._r8
      if ( (Time_end /= Time_begin) .and. (simDays /= 0.0_r8) )then
         SYPD = shr_const_cday*simDays/(days_per_year*(Time_end-Time_begin))
         write(logunit,FormatR) subname, '# simulated years / cmp-day = ', SYPD
      endif
      write(logunit,FormatR) subname,' min memory highwater  (MB)  = ',msize0
      write(logunit,FormatR) subname,' max memory highwater  (MB)  = ',msize1
      write(logunit,FormatR) subname,' min memory last usage (MB)  = ',mrss0
      write(logunit,FormatR) subname,' max memory last usage (MB)  = ',mrss1
      write(logunit,'(//)')
      close(logunit)
   endif

   call t_stopf('DRIVER_FINAL')
   call t_prf('ccsm_timing_all', mpicom_GLOID)
   call t_finalizef()
   call ESMF_Finalize()

!=======================================================================
contains
!=======================================================================

subroutine CompPrtMemory(mrss,msize,mb_blk,mpicom,iamroot,logunit,name)

   ! --- Memory stats ---
   integer  :: msize                   ! memory size (high water)
   integer  :: mrss                    ! resident size (current memory use)
   real(r8) :: mb_blk                  ! Mb per memory block
   integer  :: mpicom 
   logical  :: iamroot
   integer  :: logunit
   character(len=*) :: name
   character(len=*), parameter    :: FormatR = '(A,": =============== ", A31,F9.3, " ===============")'

   integer  :: msize0,msize1           ! temporary size
   integer  :: mrss0,mrss1,mrss2       ! temporary rss
     
   call shr_mpi_min(mrss,mrss0,mpicom,'driver mrss0')
   call shr_mpi_max(mrss,mrss1,mpicom,'driver mrss1')
   call shr_mpi_min(msize,msize0,mpicom,'driver msize0')
   call shr_mpi_max(msize,msize1,mpicom,'driver msize1')

   if(iamroot) then 
     write(logunit,FormatR) name,' min memory highwater  (MB)  = ',msize0*mb_blk
     write(logunit,FormatR) name,' max memory highwater  (MB)  = ',msize1*mb_blk
     write(logunit,FormatR) name,' min memory last usage (MB)  = ',mrss0*mb_blk
     write(logunit,FormatR) name,' max memory last usage (MB)  = ',mrss1*mb_blk
   endif

end subroutine CompPrtMemory

!=======================================================================

subroutine t_drvstartf(string,cplrun,budget,barrier)

   character(len=*),intent(in) :: string
   logical,intent(in),optional :: cplrun
   logical,intent(in),optional :: budget
   integer,intent(in),optional :: barrier

   character(len=128) :: strbar
   character(len=*),parameter :: strcpl = 'DRIVER_CPL_RUN'
   character(len=*),parameter :: strbud = 'DRIVER_BUDGET'
   logical :: lcplrun,lbudget

   lcplrun  = .false.
   lbudget  = .false.
   if (present(cplrun)) then
      lcplrun = cplrun
   endif
   if (present(budget)) then
      lbudget = budget
   endif

   if (present(barrier)) then
      strbar = trim(string)//'_BARRIER'
      call t_barrierf (trim(strbar), barrier)
   endif

   if (lcplrun) then
      call t_startf   (trim(strcpl))
   endif

   if (lbudget) then
      call t_startf   (trim(strbud))
   endif

   call t_startf   (trim(string))

end subroutine t_drvstartf

subroutine t_drvstopf(string,cplrun,budget)

   character(len=*),intent(in) :: string
   logical,intent(in),optional :: cplrun
   logical,intent(in),optional :: budget

   !! character(len=128) :: strbar
   character(len=*),parameter :: strcpl = 'DRIVER_CPL_RUN'
   character(len=*),parameter :: strbud = 'DRIVER_BUDGET'
   logical :: lcplrun,lbudget

   lcplrun = .false.
   lbudget = .false.
   if (present(cplrun)) then
      lcplrun = cplrun
   endif
   if (present(budget)) then
      lbudget = budget
   endif

!  strbar = trim(string)//'_BARRIER'

   call t_stopf   (trim(string))

   if (lbudget) then
      call t_stopf   (trim(strbud))
   endif

   if (lcplrun) then
      call t_stopf   (trim(strcpl))
   endif

end subroutine t_drvstopf


!=======================================================================

subroutine seq_ccsm_printlogheader()
  !-----------------------------------------------------------------------
  !
  ! Purpose: Print basic information on what this driver program is
  ! to the logfile.
  !
  !-----------------------------------------------------------------------
  !
  ! Local variables
  !
  character(len=8) :: cdate          ! System date
  character(len=8) :: ctime          ! System time
  integer          :: values(8)
  character        :: date*8, time*10, zone*5
  !-----------------------------------------------------------------------
  !
  call date_and_time (date, time, zone, values)
  cdate(1:2) = date(5:6)
  cdate(3:3) = '/'
  cdate(4:5) = date(7:8)
  cdate(6:6) = '/'
  cdate(7:8) = date(3:4)
  ctime(1:2) = time(1:2)
  ctime(3:3) = ':'
  ctime(4:5) = time(3:4)
  ctime(6:6) = ':'
  ctime(7:8) = time(5:6)
  write(logunit,F00) '------------------------------------------------------------'
  write(logunit,F00) '     NCAR Sequential Community Climate System Model (CCSM)  '
  write(logunit,F00) '------------------------------------------------------------'
  write(logunit,F00) '     (Online documentation is available on the CCSM         '
  write(logunit,F00) '      Models page: http://www.ccsm.ucar.edu/models/         '
  write(logunit,F00) '      License information is available as a link from above '
  write(logunit,F00) '------------------------------------------------------------'
  write(logunit,F00) '                DATE ',cdate, ' TIME ', ctime
  write(logunit,F00) '------------------------------------------------------------'
  write(logunit,*)' '
  write(logunit,*)' '
end subroutine seq_ccsm_printlogheader

!=======================================================================

subroutine driver_read_restart()

   use seq_multiinst_mod, only : get_atm_name, num_inst_atm, &
                                 get_ice_name, num_inst_ice, &
                                 get_lnd_name, num_inst_lnd, &
                                 max_inst_index_len

   use seq_infodata_mod, only : seq_infodata_GetData

   implicit none

   integer :: n,n1,n2,n3
   real(r8),allocatable :: ds(:)
   real(r8),allocatable :: ns(:)
   integer :: atm_inst_idx
   integer :: temp_num_inst_atm
   integer :: ice_inst_idx, lnd_inst_idx
   character(len=40) :: name_string
   character(len=max_inst_index_len) :: index_string
   logical :: restart_single_inst
   !! character(len=32) :: string

   if (iamin_CPLID) then

       call seq_infodata_GetData(infodata, &
                                 restart_single_inst=restart_single_inst)

       if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

       if (atm_present) then
          if ((num_inst_atm == 1) .or. restart_single_inst) then
             do atm_inst_idx = 1, num_inst_atm
                call seq_io_read(rest_file, cdata_ax, &
                                 fractions_ax(atm_inst_idx), "fractions_ax")

                call seq_io_read(rest_file, cdata_ax, a2x_ax(atm_inst_idx), &
                                 "a2x_ax")
             end do
          else
             do atm_inst_idx = 1, num_inst_atm
                call get_atm_name(inst_index_string=index_string, &
                                  inst_index=atm_inst_idx)

                name_string = "fractions_ax_" // trim(index_string)

                call seq_io_read(rest_file, cdata_ax, &
                                 fractions_ax(atm_inst_idx), trim(name_string))

                name_string = "a2x_ax_" // trim(index_string)

                call seq_io_read(rest_file, cdata_ax, a2x_ax(atm_inst_idx), &
                                 trim(name_string))
                write(101,*)'ax ',atm_inst_idx
             end do
          end if
       end if

      if (lnd_present) then
         if ((num_inst_lnd == 1) .or. restart_single_inst) then
            do lnd_inst_idx = 1, num_inst_lnd
              call seq_io_read(rest_file,cdata_lx,fractions_lx(lnd_inst_idx),'fractions_lx')
              call seq_io_read(rest_file,cdata_lx,l2x_lx(lnd_inst_idx),'l2x_lx')
            end do
         else
            do lnd_inst_idx = 1, num_inst_lnd
               write(101,*)'lx ',lnd_inst_idx
	       call get_lnd_name(inst_index_string=index_string, &
                                 inst_index=lnd_inst_idx)

               name_string = "fractions_lx_" // trim(index_string)

               call seq_io_read(rest_file, cdata_lx, &
                                fractions_lx(lnd_inst_idx), trim(name_string))

               name_string = "l2x_lx_" // trim(index_string)

               call seq_io_read(rest_file, cdata_lx, l2x_lx(lnd_inst_idx), &
                                trim(name_string))
               write(101,*)'lx ',lnd_inst_idx
            end do
         end if
      end if ! lnd_pres

      if (ocn_present) then
!         call seq_io_read(rest_file,cdata_ox,fractions_ox(1),'fractions_ox')
         call seq_io_read(rest_file,cdata_ox,o2x_ox,'o2x_ox')
         call seq_io_read(rest_file,cdata_ox,x2oacc_ox%data,'x2oacc_ox')
!         call seq_io_read(rest_file,cdata_ox,x2oacc_ox%steps_done,'x2oacc_ox_cnt')
         call seq_io_read(rest_file,cdata_ox,acc_cnt,'x2oacc_ox_cnt')

         if ((.not. atm_present) .or. (num_inst_atm == 1) &
              .or. restart_single_inst) then
            
            temp_num_inst_atm = num_inst_atm

            if (.not. atm_present) then
               temp_num_inst_atm = 1
            end if

            do atm_inst_idx = 1, temp_num_inst_atm
               call seq_io_read(rest_file, cdata_ox, xao_ox(atm_inst_idx), &
                                'xao_ox')
            end do
         else
            do atm_inst_idx = 1, num_inst_atm
               call get_atm_name(inst_index_string=index_string, &
                                 inst_index=atm_inst_idx)

               name_string = "xao_ox_" // trim(index_string)

               call seq_io_read(rest_file,cdata_ox,xao_ox(atm_inst_idx), &
                                name_string)
            end do
         end if
      end if

      if (ice_present) then
         if ((num_inst_ice == 1) .or. restart_single_inst) then
            do ice_inst_idx = 1, num_inst_ice
               call seq_io_read(rest_file, cdata_ix, &
                                fractions_ix(ice_inst_idx), "fractions_ix")

               call seq_io_read(rest_file, cdata_ix, i2x_ix(ice_inst_idx), &
                                "i2x_ix")
            end do
         else
            do ice_inst_idx = 1, num_inst_ice
               call get_ice_name(inst_index_string=index_string, &
                                 inst_index=ice_inst_idx)

               name_string = "fractions_ix_" // trim(index_string)

               call seq_io_read(rest_file, cdata_ix, &
                                fractions_ix(ice_inst_idx), trim(name_string))

               name_string = "i2x_ix_" // trim(index_string)

               call seq_io_read(rest_file, cdata_ix, i2x_ix(ice_inst_idx), &
                                trim(name_string))
            end do
         end if
      end if

      if (rof_present .and. ocnrof_prognostic) then
         if ((num_inst_lnd == 1) .or. restart_single_inst) then
            do lnd_inst_idx = 1, num_inst_lnd
	       call get_lnd_name(inst_index_string=index_string, &
                                inst_index=lnd_inst_idx)
            end do
         else
            do lnd_inst_idx = 1, num_inst_lnd
               name_string = "r2x_rx_" // trim(index_string)
               call seq_io_read(rest_file,cdata_rx,r2x_rx(lnd_inst_idx),  &
                                trim(name_string))
            end do
         end if
      end if

#if (defined NEW_BUDGET)
      n = size(budg_dataG)
      allocate(ds(n),ns(n))
      call seq_io_read(rest_file,cdata_ax,ds,'budg_dataG')
      call seq_io_read(rest_file,cdata_ax,ns,'budg_ns')

      n = 0
      do n1 = 1,size(budg_dataG,dim=1)
         do n2 = 1,size(budg_dataG,dim=2)
            do n3 = 1,size(budg_dataG,dim=3)
               n = n + 1
               budg_dataG(n1,n2,n3) = ds(n)
               budg_ns   (n1,n2,n3) = ns(n)
            end do
         end do
      end do

      deallocate(ds,ns)
#endif

      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   end if

end subroutine driver_read_restart

!=======================================================================

subroutine driver_write_restart()
   
   use seq_multiinst_mod, only : get_atm_name, num_inst_atm, &
                                 get_ice_name, num_inst_ice, &
                                 get_lnd_name, num_inst_lnd, &
                                 max_inst_index_len, &
                                 save_random_inst_states

   implicit none
   
   integer n,n1,n2,n3
   real(r8),allocatable :: ds(:)
   real(r8),allocatable :: ns(:)
   integer :: atm_inst_idx
   integer :: ice_inst_idx
   integer :: lnd_inst_idx
   character(len=40) :: name_string
   character(len=max_inst_index_len) :: index_string

   ! Write out infodata and time manager data to restart file

   call seq_infodata_GetData(infodata, case_name=case_name)

   call seq_timemgr_EClockGetData(EClock_d, curr_ymd=ymd, curr_tod=tod)
   call shr_cal_date2ymd(ymd,yy,mm,dd)

   write(rest_file,"(2a,i4.4,a,i2.2,a,i2.2,a,i5.5,a)") &
      trim(case_name), '.cpl.r.', yy,'-',mm,'-',dd,'-',tod,'.nc'

   call seq_infodata_Restart('write', infodata, rest_file, mpicom_cplid)
   call seq_timemgr_clockRestart('write', seq_SyncClock, rest_file, &
                                 mpicom_cplid)

   ! Write driver data to restart file

   if (iamin_CPLID) then

      if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)

#if (defined NEW_BUDGET)
      ! copy budg_dataG into 1d array
      n = size(budg_dataG)
      allocate(ds(n),ns(n))

      n = 0
      do n1 = 1,size(budg_dataG,dim=1)
      do n2 = 1,size(budg_dataG,dim=2)
      do n3 = 1,size(budg_dataG,dim=3)
         n = n + 1
         ds(n) = budg_dataG(n1,n2,n3)
         ns(n) = budg_ns(n1,n2,n3)
      enddo
      enddo
      enddo
#endif

      !! Save the random component selection states

      if (iamroot_CPLID) then
         call save_random_inst_states(ymd, tod)
      end if

      call seq_io_wopen(rest_file,cdata_ax)

      ! loop twice (for perf), first time write header, second time write data
      do fk = 1,2
         whead = .false.
         wdata = .false.
         if (fk == 1) whead = .true.
         if (fk == 2) wdata = .true.

#if (defined NEW_BUDGET)
         call seq_io_write(rest_file,cdata_ax,ds,'budg_dataG',whead=whead,wdata=wdata)
         call seq_io_write(rest_file,cdata_ax,ns,'budg_ns',whead=whead,wdata=wdata)
#endif

         if (atm_present) then
            if (num_inst_atm == 1) then
               call seq_io_write(rest_file, cdata_ax, fractions_ax(1), &
                                 "fractions_ax", whead=whead, wdata=wdata)

               call seq_io_write(rest_file, cdata_ax, a2x_ax(1), 'a2x_ax', &
                                 whead=whead, wdata=wdata)
            else
               do atm_inst_idx = 1, num_inst_atm
                  call get_atm_name(inst_index_string=index_string, &
                                    inst_index=atm_inst_idx)

                  name_string = "fractions_ax_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_ax, &
                                    fractions_ax(atm_inst_idx), &
                                    trim(name_string), whead=whead, &
                                    wdata=wdata)

                  name_string = "a2x_ax_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_ax, &
                                    a2x_ax(atm_inst_idx), name_string, &
                                    whead=whead, wdata=wdata)
               end do
            end if
         end if

         if (lnd_present) then
            if (num_inst_lnd == 1) then
               call seq_io_write(rest_file, cdata_lx, fractions_lx(1), &
                                 "fractions_lx", whead=whead, wdata=wdata)

               call seq_io_write(rest_file, cdata_lx, l2x_lx(1), 'l2x_lx', &
                                 whead=whead, wdata=wdata)
            else
               do lnd_inst_idx = 1, num_inst_lnd
                  call get_lnd_name(inst_index_string=index_string, &
                                    inst_index=lnd_inst_idx)

                  name_string = "fractions_lx_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_lx, &
                                    fractions_lx(lnd_inst_idx), &
                                    trim(name_string), whead=whead, &
                                    wdata=wdata)
 
                  name_string = "l2x_lx_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_lx, &
                                    l2x_lx(lnd_inst_idx), name_string, &
                                    whead=whead, wdata=wdata)
               end do
            end if
         endif

         if (ocn_present) then
!            call seq_io_write(rest_file,cdata_ox,fractions_ox(1),'fractions_ox',whead=whead,wdata=wdata)
            call seq_io_write(rest_file,cdata_ox,o2x_ox,'o2x_ox',whead=whead,wdata=wdata)
            call seq_io_write(rest_file,cdata_ox,x2oacc_ox%data,'x2oacc_ox',whead=whead,wdata=wdata)
!            call seq_io_write(rest_file,cdata_ox,x2oacc_ox%steps_done,'x2oacc_ox_cnt',whead=whead,wdata=wdata)
            call seq_io_write(rest_file,cdata_ox,acc_cnt,'x2oacc_ox_cnt',whead=whead,wdata=wdata)

            if ((.not. atm_present) .or. (num_inst_atm == 1)) then
               call seq_io_write(rest_file, cdata_ox, xao_ox(1), "xao_ox", &
                                 whead=whead, wdata=wdata)
            else
               do atm_inst_idx = 1, num_inst_atm
                  call get_atm_name(inst_index_string=index_string, &
                                    inst_index=atm_inst_idx)

                  name_string = "xao_ox_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_ox, &
                                    xao_ox(atm_inst_idx), name_string, &
                                    whead=whead, wdata=wdata)
               end do
            end if
         end if
         
         if (ice_present) then
            if (num_inst_ice == 1) then
               call seq_io_write(rest_file, cdata_ix, fractions_ix(1), &
                                 "fractions_ix", whead=whead, wdata=wdata)

               call seq_io_write(rest_file, cdata_ix, i2x_ix(1), "i2x_ix", &
                                 whead=whead, wdata=wdata)
            else
               do ice_inst_idx = 1, num_inst_ice
                  call get_ice_name(inst_index_string=index_string, &
                                    inst_index=ice_inst_idx)

                  name_string = "fractions_ix_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_ix, &
                                    fractions_ix(ice_inst_idx), &
                                    trim(name_string), &
                                    whead=whead, wdata=wdata)

                  name_string = "i2x_ix_" // trim(index_string)

                  call seq_io_write(rest_file, cdata_ix, &
                                    i2x_ix(ice_inst_idx), name_string, &
                                    whead=whead, wdata=wdata)
               end do
            end if
         end if
                  
         if (rof_present .and. ocnrof_prognostic) then
            if (num_inst_lnd == 1) then
              call seq_io_write(rest_file, cdata_rx, r2x_rx(1), 'r2x_rx', &
                              whead=whead, wdata=wdata)
            else
              do lnd_inst_idx = 1, num_inst_lnd
                  call get_lnd_name(inst_index_string=index_string, &
                                    inst_index=lnd_inst_idx)

                  name_string = "r2x_rx_" // trim(index_string)
                  call seq_io_write(rest_file, cdata_rx, r2x_rx(lnd_inst_idx), name_string, &
                              whead=whead, wdata=wdata)
			      
              end do
 	    endif
         endif

      enddo

      call seq_io_close(rest_file,cdata_ax)
#if (defined NEW_BUDGET)
      deallocate(ds,ns)
#endif

      if (drv_threading) &
           call seq_comm_setnthreads(nthreads_GLOID)
   endif

end subroutine driver_write_restart

!=======================================================================
subroutine driver_write_history()
   
   use seq_multiinst_mod, only : get_atm_name, num_inst_atm, &
                                 get_ice_name, num_inst_ice, &
                                 get_lnd_name, num_inst_lnd, &
                                 max_inst_index_len

   implicit none

   integer :: atm_inst_idx
   integer :: ice_inst_idx
   integer :: lnd_inst_idx
   character(len=40) :: name_string
   character(len=max_inst_index_len) :: index_string
   
   ! Get current date from clock needed to label the history pointer file

   call seq_infodata_GetData( infodata, case_name=case_name)
   call seq_timemgr_EClockGetData( EClock_d, curr_ymd=ymd, curr_tod=tod)
   call shr_cal_date2ymd(ymd,yy,mm,dd)
   write(hist_file,"(2a,i4.4,a,i2.2,a,i2.2,a,i5.5,a)") &
      trim(case_name), '.cpl.hi.', yy,'-',mm,'-',dd,'-',tod,'.nc'

   if (iamin_CPLID) then
      if (drv_threading) call seq_comm_setnthreads(nthreads_CPLID)
      call seq_io_wopen(hist_file,cdata_ax,clobber=.true.)

      ! loop twice, first time write header, second time write data for perf

      do fk = 1,2
         whead = .false.
         wdata = .false.
         if (fk == 1) whead = .true.
         if (fk == 2) wdata = .true.

         if (atm_present) then
            call seq_io_write(hist_file, cdata_ax, dom_ax%data, 'dom_ax', &
                              nx=atm_nx, ny=atm_ny, whead=whead, wdata=wdata)

            if (num_inst_atm == 1) then
               call seq_io_write(hist_file, cdata_ax, fractions_ax(1), &
                                 'fractions_ax', nx=atm_nx, ny=atm_ny, &
                                 whead=whead, wdata=wdata)

               call seq_io_write(hist_file, cdata_ax, x2a_ax(1), "x2a_ax", &
                                 nx=atm_nx, ny=atm_ny, whead=whead, &
                                 wdata=wdata)

               call seq_io_write(hist_file, cdata_ax, a2x_ax(1), 'a2x_ax', &
                                 nx=atm_nx, ny=atm_ny, whead=whead, &
                                 wdata=wdata)
            else
               do atm_inst_idx = 1, num_inst_atm
                  call get_atm_name(inst_index_string=index_string, &
                                    inst_index=atm_inst_idx)
                                 
                  name_string = "fractions_ax_" // trim(index_string)
                  
                  call seq_io_write(hist_file, cdata_ax, &
                                    fractions_ax(atm_inst_idx), &
                                    trim(name_string), nx=atm_nx, ny=atm_ny, &
                                    whead=whead, wdata=wdata)

                  name_string = "x2a_ax_" // trim(index_string)
                  
                  call seq_io_write(hist_file, cdata_ax, &
                                    x2a_ax(atm_inst_idx), name_string, &
                                    nx=atm_nx, ny=atm_ny, whead=whead, &
                                    wdata=wdata)
                                 
                  name_string = "a2x_ax_" // trim(index_string)
                    
                  call seq_io_write(hist_file, cdata_ax, &
                                    a2x_ax(atm_inst_idx), name_string, &
                                    nx=atm_nx, ny=atm_ny, whead=whead, &
                                    wdata=wdata)
               end do
            end if
         end if

         if (lnd_present) then
            call seq_io_write(hist_file,cdata_lx,dom_lx%data,'dom_lx', &
                              nx=lnd_nx,ny=lnd_ny,whead=whead,wdata=wdata)

            if (num_inst_lnd == 1) then
	       call seq_io_write(hist_file,cdata_lx,fractions_lx(1),'fractions_lx', &
                              nx=lnd_nx,ny=lnd_ny,whead=whead,wdata=wdata)
               call seq_io_write(hist_file,cdata_lx,l2x_lx(1),'l2x_lx', &
                              nx=lnd_nx,ny=lnd_ny,whead=whead,wdata=wdata)
! CMB not sure about this, but it is just history output so should be ok
               call seq_io_write(hist_file,cdata_lx,x2l_lx(1),'x2l_lx', &
                              nx=lnd_nx,ny=lnd_ny,whead=whead,wdata=wdata)
            else
               do lnd_inst_idx = 1, num_inst_lnd
                  call get_lnd_name(inst_index_string=index_string, &
                                    inst_index=lnd_inst_idx)

                  name_string = "fractions_lx_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_lx, &
                                    fractions_lx(lnd_inst_idx), &
                                    trim(name_string), nx=lnd_nx, ny=lnd_ny, &
                                    whead=whead, wdata=wdata)

                  name_string = "l2x_lx_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_lx, &
                                    l2x_lx(lnd_inst_idx), name_string, &
                                    nx=lnd_nx, ny=lnd_ny, whead=whead, &
                                    wdata=wdata)

                  name_string = "x2l_lx_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_lx, &
                                    x2l_lx(lnd_inst_idx), name_string, &
                                    nx=lnd_nx, ny=lnd_ny, whead=whead, &
                                    wdata=wdata)
               end do
	    endif
         endif

         if (rof_present .and. ocnrof_prognostic) then
            call seq_io_write(hist_file,cdata_rx,dom_rx%data,'dom_rx', &
                              nx=rof_nx,ny=rof_ny,whead=whead,wdata=wdata)

            if (num_inst_lnd == 1) then
              call seq_io_write(hist_file,cdata_rx,r2x_rx(1),'r2x_rx', &
                              nx=rof_nx,ny=rof_ny,whead=whead,wdata=wdata)
              call seq_io_write(hist_file,cdata_ox,r2x_ox(1),'r2x_ox', &
                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
!CMB not sure about this x2r_ox does not exist so do not keep
!              call seq_io_write(hist_file,cdata_ox,x2r_ox(1),'x2r_ox', &
!                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
            else
               do lnd_inst_idx = 1, num_inst_lnd
                  call get_lnd_name(inst_index_string=index_string, &
                                    inst_index=lnd_inst_idx)
                  name_string = "r2x_rx_" // trim(index_string)

                  call seq_io_write(hist_file,cdata_rx,r2x_rx(lnd_inst_idx),trim(name_string), &
                              nx=rof_nx,ny=rof_ny,whead=whead,wdata=wdata)
                  name_string = "r2x_ox_" // trim(index_string)

                  call seq_io_write(hist_file,cdata_ox,r2x_ox(lnd_inst_idx),name_string, &
                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
! CMB not sure about this
!                  name_string = "x2r_ox_" // trim(index_string)
!                  call seq_io_write(hist_file,cdata_ox,x2r_ox(lnd_inst_idx),name_string, &
!                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
               enddo
            end if
         endif
         
         if (ocn_present) then
            call seq_io_write(hist_file,cdata_ox,dom_ox%data,'dom_ox', &
                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
!            call seq_io_write(hist_file,cdata_ox,fractions_ox(1),'fractions_ox', &
!                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
            call seq_io_write(hist_file,cdata_ox,o2x_ox,'o2x_ox', &
                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
!CMB move            call seq_io_write(hist_file,cdata_ax,o2x_ax,'o2x_ax', &
!CMB move                              nx=atm_nx,ny=atm_ny,whead=whead,wdata=wdata)
!           call seq_io_write(hist_file,cdata_ox,x2o_ox,'x2o_ox', &
!                             nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
            call seq_io_write(hist_file,cdata_ox,x2oacc_ox%data,'x2oacc_ox', &
                              nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
!            call seq_io_write(hist_file,cdata_ox,x2oacc_ox%steps_done,'x2oacc_ox_cnt', &
!                                                  whead=whead,wdata=wdata)
            call seq_io_write(hist_file,cdata_ox,acc_cnt,'x2oacc_ox_cnt', &
                                                  whead=whead,wdata=wdata)
                                                  
            if ((.not. atm_present) .or. (num_inst_atm == 1)) then
               call seq_io_write(hist_file,cdata_ox,xao_ox(1),'xao_ox', &
                                 nx=ocn_nx,ny=ocn_ny,whead=whead,wdata=wdata)
            else
               do atm_inst_idx = 1, num_inst_atm
                  call get_atm_name(inst_index_string=index_string, &
                                    inst_index=atm_inst_idx)

                  name_string = "xao_ox_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_ox, &
                                    xao_ox(atm_inst_idx), name_string, &
                                    nx=ocn_nx,ny=ocn_ny, &
                                    whead=whead, wdata=wdata)
               end do
            end if
         end if
         
         if (ice_present) then
            call seq_io_write(hist_file, cdata_ix, dom_ix%data, 'dom_ix', &
                              nx=ice_nx, ny=ice_ny, whead=whead, wdata=wdata)

            if (num_inst_ice == 1) then
               call seq_io_write(hist_file, cdata_ix, fractions_ix(1), &
                                 'fractions_ix', nx=ice_nx, ny=ice_ny, &
                                 whead=whead, wdata=wdata)

               call seq_io_write(hist_file, cdata_ix, i2x_ix(1), 'i2x_ix', &
                                 nx=ice_nx, ny=ice_ny, whead=whead, &
                                 wdata=wdata)

               call seq_io_write(hist_file,cdata_ix,x2i_ix(1),'x2i_ix', &
                                 nx=ice_nx, ny=ice_ny, whead=whead, &
                                 wdata=wdata)

!CMB added
               call seq_io_write(hist_file,cdata_ax,o2x_ax(1),'o2x_ax', &
                                 nx=atm_nx,ny=atm_ny,whead=whead,wdata=wdata)

            else
               do ice_inst_idx = 1, num_inst_ice
                  call get_ice_name(inst_index_string=index_string, &
                                    inst_index=ice_inst_idx)

                  name_string = "fractions_ix_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_ix, &
                                    fractions_ix(ice_inst_idx), &
                                    trim(name_string), nx=ice_nx, ny=ice_ny, &
                                    whead=whead, wdata=wdata)

                  name_string = "i2x_ix_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_ix, &
                                    i2x_ix(ice_inst_idx), name_string, &
                                    nx=ice_nx, ny=ice_ny, whead=whead, &
                                    wdata=wdata)

                  name_string = "x2i_ix_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_ix, &
                                    x2i_ix(ice_inst_idx), name_string, &
                                    nx=ice_nx, ny=ice_ny, whead=whead, &
                                    wdata=wdata)

!CMB added
                  name_string = "o2x_ax_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_ax, &
                                    o2x_ax(ice_inst_idx), name_string, &
                                    nx=atm_nx, ny=atm_ny, whead=whead, &
                                    wdata=wdata)

                  name_string = "i2x_ax_" // trim(index_string)

                  call seq_io_write(hist_file, cdata_ax, &
                                    i2x_ax(ice_inst_idx), name_string, &
                                    nx=atm_nx, ny=atm_ny, whead=whead, &
                                    wdata=wdata)

               end do
            end if
         end if
      end do

      call seq_io_close(hist_file, cdata_ax)

      if (drv_threading) call seq_comm_setnthreads(nthreads_GLOID)
   endif

end subroutine driver_write_history
!=======================================================================

subroutine mmie_importAGCM(a2x_imp,x2a_imp)

        use mct_mod
!       use units,      only: getunit
!       use pmgrid,     only: plon,plat
        implicit none

! arguments : on entry a2x_imp is that CAM state that could be exported to cpl
!             on exit a2x_imp is the state from the "other" model for cpl

        type(mct_aVect), intent(inout) :: a2x_imp
        type(mct_aVect), intent(in) :: x2a_imp

! local
        integer ierrno,stat,stab(13),isize ! integer fields for exchange data
        integer izerosize,kBuf,iu_x2a,iu_a2x
        character(len=16) :: fldName 
        integer, parameter :: kFields = 35
        integer, parameter :: plon = 96 ! should get this from pmgrid
        integer, parameter :: plat = 48 ! should get this from pmgrid
        character(len=16),parameter :: fldNameMap(3,kFields) =    &
     reshape(                                                     &
     (/"Sa_z            ","z               ","required        " , &
       "Sa_u            ","u               ","required        " , &
       "Sa_v            ","v               ","required        " , &
       "Sa_tbot         ","tbot            ","required        " , &
       "Sa_ptem         ","ptem            ","required        " , &
       "Sa_shum         ","shum            ","required        " , &
       "Sa_dens         ","dens            ","required        " , &
       "Sa_pbot         ","pbot            ","required        " , &
       "Sa_pslv         ","pslv            ","required        " , &
       "Faxa_lwdn       ","lwdn            ","required        " , &
       "Faxa_rainc      ","rainc           ","required        " , &
       "Faxa_rainl      ","rainl           ","required        " , &
       "Faxa_snowc      ","snowc           ","required        " , &
       "Faxa_snowl      ","snowl           ","required        " , &
       "Faxa_swndr      ","swndr           ","required        " , &
       "Faxa_swvdr      ","swvdr           ","required        " , &
       "Faxa_swndf      ","swndf           ","required        " , &
       "Faxa_swvdf      ","swvdf           ","required        " , &
       "Faxa_swnet      ","swnet           ","required        " , &
       "Sa_co2prog      ","co2prog         ","optional        " , &
       "Sa_co2diag      ","co2diag         ","optional        " , &
       "Faxa_bcphidry   ","bcphidry        ","optional        " , &
       "Faxa_bcphodry   ","bcphodry        ","optional        " , &
       "Faxa_bcphiwet   ","bcphiwet        ","optional        " , &
       "Faxa_ocphidry   ","ocphidry        ","optional        " , &
       "Faxa_ocphodry   ","ocphodry        ","optional        " , &
       "Faxa_ocphiwet   ","ocphiwet        ","optional        " , &
       "Faxa_dstwet1    ","dstwet1         ","optional        " , &
       "Faxa_dstwet2    ","dstwet2         ","optional        " , & 
       "Faxa_dstwet3    ","dstwet3         ","optional        " , &
       "Faxa_dstwet4    ","dstwet4         ","optional        " , &
       "Faxa_dstdry1    ","dstdry1         ","optional        " , &
       "Faxa_dstdry2    ","dstdry2         ","optional        " , &
       "Faxa_dstdry3    ","dstdry3         ","optional        " , &
       "Faxa_dstdry4    ","dstdry4         ","optional        "/),&
    (/3,kFields/))

        real(r8) :: o_t(plon,plat)
        real(r8) :: x_ofrac(plon,plat)
        real(r8) :: rdata(kFields,plon,plat)

        kBuf=mct_aVect_indexRA(x2a_imp,'So_t',perrWith='quiet')
        write(777,*)'get o_t, kBuf = ',kBuf
        n=0
        do j=1,plat
        do i=1,plon
           n=n+1
           o_t(i,j)=x2a_imp%Rattr(kBuf,n) ! SST to be passed to import AGCM
        enddo
        enddo

        kBuf=mct_aVect_indexRA(x2a_imp,'Sx_ofrac',perrWith='quiet')
        write(777,*)'get x_ofrac, kBuf = ',kBuf
        n=0
        do j=1,plat
        do i=1,plon
           n=n+1
           x_ofrac(i,j)=x2a_imp%Rattr(kBuf,n) ! surface ocean franction
                                            ! to be passed to import AGCM
        enddo
        enddo
 
        iu_x2a = 778 ! should get this from getunit
        izerosize = 16
        do ! Need to reverse this process on the agcm "side"
           ierrno=stat('x2a_data',stab)
           if ((ierrno.eq.0).and.(stab(8).le.izerosize))then
              open(iu_x2a,file='x2a_data',form='unformatted')
              write(iu_x2a)o_t
              write(iu_x2a)x_ofrac
              close(iu_x2a)
              exit
           endif
        enddo

        iu_a2x = 779 ! should get this from getunit
        do ! Need to reverse this process on the agcm "side"
           ierrno=stat('a2x_data',stab)
           if ((ierrno.eq.0).and.(stab(8).gt.izerosize))then
              open(iu_a2x,file='a2x_data',form='unformatted')
              read(iu_a2x)rdata
              rewind(iu_a2x)
              write(iu_a2x)ierrno
              close(iu_a2x)
              exit
           endif
        enddo
        do k=1,kFields
           fldName=trim(fldNameMap(1,k)) 
           kBuf=mct_aVect_indexRA(a2x_imp,trim(fldName),perrWith='quiet')
           write(777,*)kBuf,k,trim(fldName)
           n=0
           do j=1,plat
           do i=1,plon
              n=n+1
              a2x_imp%Rattr(kBuf,n)=rdata(k,i,j)
           enddo
           enddo
        enddo
end subroutine mmie_importAGCM

end program seq_ccsm_drv
